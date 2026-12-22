#ifndef MakeMcResponseForDrf_h
#define MakeMcResponseForDrf_h
/* InterSpec: an application to analyze spectral gamma radiation data.

 Copyright 2018 National Technology & Engineering Solutions of Sandia, LLC
 (NTESS). Under the terms of Contract DE-NA0003525 with NTESS, the U.S.
 Government retains certain rights in this software.
 For questions contact William Johnson via email at wcjohns@sandia.gov, or
 alternative emails of interspec@sandia.gov.

 This library is free software; you can redistribute it and/or
 modify it under the terms of the GNU Lesser General Public
 License as published by the Free Software Foundation; either
 version 2.1 of the License, or (at your option) any later version.

 This library is distributed in the hope that it will be useful,
 but WITHOUT ANY WARRANTY; without even the implied warranty of
 MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU
 Lesser General Public License for more details.

 You should have received a copy of the GNU Lesser General Public
 License along with this library; if not, write to the Free Software
 Foundation, Inc., 51 Franklin Street, Fifth Floor, Boston, MA  02110-1301  USA
 */

#include "InterSpec_config.h"

#include <atomic>
#include <cstdint>
#include <chrono>
#include <memory>
#include <functional>
#include <string>
#include <vector>
#include <utility>

#include <Wt/WContainerWidget.h>

#include "InterSpec/AuxWindow.h"
#include "InterSpec/DetectorGeometryInput.h"

class DrfChart;
class InterSpec;
class SimpleDialog;
class DetectorPeakResponse;
class FileDragUploadResource;
namespace CeeLoUtils{ struct TransferAnchor; }

/** Measured Monte-Carlo throughput of a geometry (defined in the .cpp). */
struct McTimeCalibration;

/** What a running generation's worker reports after each node (defined in the .cpp). */
struct McProgressSnapshot;

namespace Wt
{
  class WText;
  class WTimer;
  class WCheckBox;
  class WTableRow;
  class WGroupBox;
  class WComboBox;
  class WLineEdit;
  class WPushButton;
  class WProgressBar;
}//namespace Wt

namespace ceelo
{
  class DetectorResponse;
  struct GroundingPoint;
  struct GenerationStats;
  struct GenerationOptions;
  struct GeometryDescriptor;
  enum class ResponseProfile : uint8_t;
}//namespace ceelo

/** Characterizes a detectors response over its geometry (CeeLo): the user
 enters/edits the detector geometry and picks how the response is built -
 full Monte-Carlo characterization, a quick MC-backbone efficiency transfer,
 or an instant (no-MC) transfer anchored on the DRF's measured efficiency
 curve; the parameterized response can then be attached to the current DRF
 ("Use Response") - all off-axis/near-field/uncertainty-aware efficiency
 queries then dispatch to it.

 If the seed DRF carries raw measured efficiency points (from "Make Detector
 Response"), a MC-generated response is grounded to them (k(E) + covariance);
 otherwise, if it has an efficiency curve, the curve is sampled as a
 lower-quality grounding anchor.  The measured-curve transfer method instead
 uses those same points/curve directly as the transfer anchor (the anchor IS
 the grounding), and rebuilds automatically as the geometry is edited.
 */
class MakeMcResponseForDrf : public Wt::WContainerWidget
{
public:
  /** How the response is built - the entries of the "Method" combo. */
  enum class Method : int
  {
    /** Full MC characterization over the selected profile (existing path). */
    FullMc = 0,

    /** EFFTRAN-style transfer from MC at only the on-axis energy backbone
     (plus optionally a few cos-theta anchors) - roughly a tenth the MC of a
     full characterization. */
    QuickMc = 1,

    /** EFFTRAN-style transfer anchored on the DRF's measured efficiency
     points/curve - deterministic, no MC, rebuilt automatically on geometry
     edits. */
    CurveTransfer = 2,

    /** The response the DRF was imported with from a .par efficiency grid (see
     DetEffG2kPar::isGridResponse), kept as it is.  Only offered for such a DRF; it has no CeeLo
     ProductionMethod of its own (CeeLo labels it CurveTransfer).

     Its full-energy-peak efficiency stays tied to the imported geometry, but the geometry form stays
     editable: it is the user's description of the detector, which a Monte Carlo of it uses to add
     a total efficiency (#startGeneration, DetEffG2kPar::attachTotalEfficiency). */
    ImportedGrid = 3
  };//enum class Method

  /** The geometry form is seeded from `seed_drf->storedGeometry()` when the DRF knows its shape (even
   one Flat Disk switched off), and otherwise guessed from its diameter - see
   DetectorGeometryInput::seedFromDrf. */
  MakeMcResponseForDrf( InterSpec *viewer,
                        std::shared_ptr<const DetectorPeakResponse> seed_drf );

  virtual ~MakeMcResponseForDrf() override;

  /** Pre-populates the geometry form from a physical descriptor (e.g. an
   imported ANGLE or GADRAS detector model), overriding the DRF-derived guess.
   Safe to call after construction to re-seed an already-open tool.

   `notes` are import warnings - what the source file could not express - shown
   beneath the geometry form, where the user can act on them.
   */
  void setGeometryFromDescriptor( const ceelo::GeometryDescriptor &geometry,
                                  const std::vector<std::string> &notes = {} );

  /** Emitted when a generated response becomes available/unavailable
   (enables the windows "Use Response" button).
   */
  Wt::Signal<bool> &validationChanged();

  /** Whether a generated response is ready to accept. */
  bool hasResult() const;

  /** The most recently generated (and grounded) response; may be nullptr. */
  std::shared_ptr<const ceelo::DetectorResponse> generatedResponse() const;

  /** Identifies the generation currently in flight (or the last one started); bumped by every new
   run, by #setState and by a method change.  An owner that wants to act when a *particular* run
   lands records this when it starts the run and compares on arrival - a run that fails, is
   cancelled, or is superseded never reports, so a bare "act on the next response" flag would stay
   armed and fire on an unrelated generation later.
   */
  int generationId() const;

  /** Emitted after every successful generation (before the user accepts) -
   e.g. so the Make Detector Response tool can attach the response to the
   DRF it assembles.  Deliberately non-const: the receiver may still need to
   ground the response to its own measured points.
   */
  Wt::Signal<std::shared_ptr<ceelo::DetectorResponse>> &responseGenerated();

  /** "Use Response": clones the seed DRF (or current foreground DRF),
   attaches the generated response, makes it the sessions detector, and
   emits #updatedDrf.
   */
  void acceptResponse();

  Wt::Signal<std::shared_ptr<DetectorPeakResponse>> &updatedDrf();

  /** Grounding anchors from a DRF: raw measured points when present
   (preferred), else the legacy efficiency curve as absolute efficiencies at
   the anchor CeeLoUtils::transferAnchorForDrf uses - the far field, or the
   stated distance of an absolute curve (lower quality: curve lack-of-fit leaks
   into k(E)).  Throws when the curve gives fewer than two usable points.
   Returns whether the points are curve-derived through `curve_derived`.
   Public/static so batch tools and the cascade-truth tests can ground a
   generated response to an existing DRF the same way this widget does.
   */
  static std::vector<ceelo::GroundingPoint> groundingPointsForDrf(
                            const std::shared_ptr<const DetectorPeakResponse> &drf,
                            const ceelo::GeometryDescriptor &geom,
                            bool &curve_derived );

  /** The currently selected build method. */
  Method selectedMethod() const;

  /** Row visibility, geometry editability and notes for the selected method. */
  void updateMethodRows();

  /** Selects the build method (as if the user picked it in the combo). */
  void setMethod( const Method method );
  
  /** The preset MC precision levels, in combo order.  "Custom" is deliberately absent: it takes a
   free-text per-node precision, so it is only reachable through the combo itself.
   */
  enum class Precision : int
  {
    Fast = 0,       //1% per node
    Normal = 1,     //0.3% per node
    Balanced = 2,   //0.3% base, relaxed at high energy
    Thorough = 3    //0.1% per node
  };//enum class Precision
  
  /** Selects the response profile - what positions the run covers (as if the user picked it in
   the combo).  Ignored by #Method::QuickMc, whose generation forces the far-field profile.
   */
  void setProfile( const ceelo::ResponseProfile profile );
  
  /** Selects one of the preset MC precision levels (as if the user picked it in the combo). */
  void setPrecision( const Precision precision );

  /** Installs a callback giving the highest energy (keV) of the spectra the response is for - one
   term of the automatic Monte-Carlo energy range (CeeLoUtils::monteCarloEnergyRange); consulted
   whenever the range is needed.  Without one (or with an empty function), the foreground's.
   */
  void setSpectrumMaxEnergyProvider( std::function<double()> provider );

  /** The energy range (keV) a Monte-Carlo generation runs over: the user's entries, where valid,
   else CeeLoUtils::monteCarloEnergyRange of the seed's measured points (or its curve's range) and
   the spectra's highest energy.  An imported grid's total is always made over the grid's range.
   */
  std::pair<double,double> selectedEnergyRange() const;
  
  /** For #Method::QuickMc: whether the run also simulates a few off-axis angles (the default), or
   stays on the on-axis energy backbone alone.  The off-axis anchors are what give the transfer a
   measured angular dependence rather than a purely ray-traced one.  Ignored by the other methods.
   */
  void setOffAxisAnchors( const bool use_off_axis );

  /** Makes a full Monte-Carlo characterization cover sources beside and behind the detector: side &
   back coverage of at least Coarse (as if the user picked it in the combo; Fine is left as is). */
  void requireSideBackCoverage();

  /** Hides (or shows) the response-preview chart section - for an owner that has its own chart. */
  void setChartHidden( const bool hidden );

  /** Emitted after any user edit of the geometry form (after this tool has reacted to it). */
  Wt::Signal<> &geometryChanged();

  /** Whether the geometry form currently describes a complete geometry (DetectorGeometryInput::isValid). */
  bool geometryValid() const;

  /** The geometry form's descriptor; throws std::runtime_error (with a user message) when invalid. */
  ceelo::GeometryDescriptor geometryDescriptor() const;

  /** The geometry the form stands for: while it is unedited since it was last seeded, the exact
   descriptor it was seeded from - the form rounds values and remaps materials, so it does not round
   trip one - else #geometryDescriptor.  For #Method::ImportedGrid, this (not the grid's own
   descriptor) is the detector's geometry for Monte Carlo; see DetectorPeakResponse::monteCarloGeometry.
   Throws like #geometryDescriptor.
   */
  std::shared_ptr<const ceelo::GeometryDescriptor> effectiveGeometry() const;

  /** The embedded geometry form. */
  DetectorGeometryInput *geometryInput();

  /** Replaces the seed DRF a future generation grounds/anchors to, and refreshes the anchor,
   grounding, chart and estimate rows that read it - WITHOUT re-running the DRF-derived geometry
   guess, resetting method/precision selections, or auto-generating.

   Used by an owner (e.g. DrfModifyWidget) that edits the DRF's measured points/uncertainty and then
   wants a regenerated response grounded to the live edits.  The seed must have any existing CeeLo
   response cleared, since an attached response overrides the manual points/covariance at query time.
   */
  void setSeedDrf( std::shared_ptr<const DetectorPeakResponse> seed_drf );

  /** Installs a callback that supplies the seed DRF, consulted at the start of EVERY generation -
   the owner's "Generate Response" button, and the automatic regeneration a geometry change triggers
   for #Method::CurveTransfer.

   An owner whose edits belong in the seed (DrfModifyWidget) must use this rather than #setSeedDrf:
   a seed pushed in once goes stale the moment the user edits anything, and the automatic
   regeneration would then rebuild the response from the pre-edit curve while looking current.  The
   callback must return a DRF with any CeeLo response detached, for the reason given on #setSeedDrf.
   Pass an empty function to go back to whatever #setSeedDrf last provided.
   */
  void setSeedProvider( std::function<std::shared_ptr<const DetectorPeakResponse>()> provider );

  /** Whether the geometry form currently holds enough real geometry to generate a response
   (delegates to DetectorGeometryInput::generationReady). */
  bool generationReady() const;

  /** Times a short, low-statistics Monte Carlo of the current geometry (a second or so, off the
   session thread) so the run-time estimate is measured rather than guessed.  Debounced, and
   skipped for the no-MC method, an invalid or already-measured geometry, a disabled or hidden
   tool, or while a generation runs.  Call when the tool comes into view (its tab is selected). */
  void scheduleTimeCalibration();

  /** Why the geometry form cannot generate right now - its validation error, or the note that the
   crystal length is still the diameter guess - or empty when #generationReady.  For an owner that
   shows the reason beside its own generate control (see DetectorGeometryInput::problemDescription). */
  std::string geometryProblem() const;

  /** Kicks off a response generation from the current geometry/method selections; a no-op (with a
   status message) when the geometry is not #generationReady.  Public so an owner can drive a
   regenerate-then-use flow.  Returns whether a generation was actually started, so an owner that
   means to act on the result does not arm itself for a run that never happens (see also
   #generationRunning). */
  bool startGeneration();

  /** Adds the near-field total-efficiency table to @p base - a Monte-Carlo characterization made
   before it was recorded (CeeLoUtils::needsNearFieldTotal) - in the background, with the run row's
   progress, estimate and cancel as for a generation (a few minutes, at the tool's precision
   setting).  The rest of the characterization, grounding included, is kept, and the result becomes
   #generatedResponse.  Returns whether a run was started: not while one is going, in imported-grid
   mode, or with nothing to add.
   */
  bool startNearFieldTotal( std::shared_ptr<const ceelo::DetectorResponse> base );

  /** Whether a generation posted by #startGeneration is still in flight.

   An owner that queues something to happen when the response lands (DrfModifyWidget's
   regenerate-then-use) needs this: #startGeneration can decline - an incomplete geometry, an anchor
   it cannot build - and a queued action left armed would then fire on some later, unrelated
   generation.
   */
  bool generationRunning() const;

  /** Hides (or shows) the tool's own "Generate Response" button in the Location Support section.
   An owner that embeds this tool and provides its own generate control (e.g. DrfModifyWidget's
   footer button, which first collects the owner's edits into the seed) hides the internal one to
   avoid a redundant control that would generate from the un-updated seed.  The run row's status,
   progress and cancel controls are unaffected. */
  void setGenerateButtonHidden( bool hidden );

  /** Whether the instant measured-curve transfer rebuilds itself on each geometry change (the
   default).  An owner that builds the transfer from its own fit when it assembles the DRF (Make
   Detector Response) turns this off: the rebuild runs before the owner re-fits, so it would anchor
   on a stale curve - or, for a first usable geometry, on no curve at all. */
  void setAutoBuildTransfer( const bool build );

  /** Hides the transfer-anchor summary and its reference-distance input, for an owner that anchors
   the transfer itself (Make Detector Response). */
  void setAnchorHidden( const bool hidden );

  /** A dialog to drop (or browse to) a detector file (DRF XML, ANGLE, Detector.dat) and take just
   its geometry; emits #geometryImported when it does.  While it shows, a dropped file goes to it,
   rather than being opened as a spectrum. */
  void showImportGeometryDialog();

  /** Emitted after a geometry is imported from a file (after the form change it makes). */
  Wt::Signal<> &geometryImported();


  /** A snapshot of this tools GUI state (plus the response it currently holds), for an owner that
   records undo/redo steps for the dialog this tool is a section of. */
  struct State
  {
    int method = 0, profile = 0, precision = 0, anchorAngles = 0, chartMode = 0, backCoverage = 1;
    bool groundToMeasured = true;
    std::string customPrecision, refDistance, chartDistance, energyMin, energyMax;
    std::shared_ptr<const ceelo::DetectorResponse> result;
    std::string status;
    DetectorGeometryInput::State geometry;
    std::shared_ptr<const ceelo::DetectorResponse> gridWithTotal;
    std::string totalGeometryKey;

    bool operator==( const State &rhs ) const;
    bool operator!=( const State &rhs ) const{ return !((*this) == rhs); }
  };//struct State

  State currentState() const;

  /** Restores a #currentState snapshot; abandons any in-flight generation, and does not emit
   #userChanged. */
  void setState( const State &state );

  /** Emitted when a user edit changes what #currentState would return - i.e. when an owner that
   records undo/redo for this tool should take a new snapshot. */
  Wt::Signal<> &userChanged();

  /** Like #userChanged, but for edits a generated response does NOT depend on - currently the
   Response-preview chart controls.  An owner should record its undo step for these but must not
   treat the response as out of date. */
  Wt::Signal<> &userChangedNoRegen();

  /** Whether a generation is in flight right now.  An owner with its own "Generate" button needs
   this: #generatedResponse is null for the whole duration of a run, so a button keyed on that
   alone re-enables itself mid-run. */
  bool isGenerating() const;

  /** Re-enabling (Flat Disk -> Geometry Modeled) is when the estimate starts to matter. */
  virtual void setDisabled( bool disabled ) override;
  
  /** Enables or disables everything the user could edit - the geometry form and the build
   settings - leaving the run row (its status, progress and Cancel) alone.
   
   Used to hold the inputs still while a generation is in flight.  A run captures its geometry and
   options by value at the start, and neither a settings change nor a geometry edit cancels it or
   marks its result stale, so without this the run finishes against the old inputs and is accepted
   while the form shows something else.  Not #setDisabled, which would take the Cancel button with
   it.
   */
  void setEditingEnabled( const bool enabled );

protected:
  virtual void render( Wt::WFlags<Wt::RenderFlag> flags ) override;

  /** The options a generation would run with right now (method, profile, precision, energy range) -
   shared by the estimate, the node plan and the run itself, so they cannot disagree.  With
   @p grid_geometry, also the energy grid a generation of it runs on (CeeLoUtils::setMonteCarloEnergyGrid,
   over #selectedEnergyRange); without, only the range's ends are set. */
  ceelo::GenerationOptions generationOptions( const ceelo::GeometryDescriptor *grid_geometry ) const;

  /** #selectedEnergyRange before the user's entries: what the energy-range fields show greyed. */
  std::pair<double,double> automaticEnergyRange() const;

  /** Shows the automatic range in the (blank) energy-range fields. */
  void updateEnergyRangePlaceholders();

  /** Drops a held response when a build option that is invisible to an owner's staleness test
   changes; see the comment on the definition. */
  void invalidateResultForOptionChange();

  void startTimeCalibration();
  void handleTimeCalibrationFinished( const McTimeCalibration &calib, const int calibration_id );

  /** Paints "n/N nodes - working on ... - x of ~y min" from #m_progressSnapshot; the 2 s
   #m_progressTimer and the worker's stage-change posts both land here. */
  void refreshProgressText();

  void handleGeometryChanged();
  void handleMethodChanged();

  /** Hides the import-geometry link for an imported grid, whose geometry comes with it. */
  void updateImportGeometryLink();

  /** Puts the geometry of an uploaded file in the form, or says why there is none; the form change
   is a user edit (one undo step for an owner listening to #userChanged).  Returns whether it did. */
  bool importGeometryFromUpload( const std::string &spool_file, const std::string &display_name );

  /** A file dropped on (or browsed to from) the import-geometry dialog: imports it, and closes the
   dialog if it had a geometry. */
  void handleImportGeometryUpload( const std::string &display_name, const std::string &spool_file );
  void handlePrecisionChanged();

  /** An option that only affects a future generation (profile, anchor angles, custom precision)
   changed: refresh the estimate, and tell any undo/redo owner. */
  void handleOptionChanged();

  /** A chart display option (mode, distance) changed: re-draw, and tell any undo/redo owner. */
  void handleChartOptionChanged();

  void updateEstimate();

  /** Refreshes the measured-curve anchor description row from the seed DRF and current geometry,
   and shows the reference-distance edit only where a typed distance changes the transfer. */
  void updateAnchorInfo();

  /** Whether #transferAnchor anchors on the seed's curve with its covariance
   (CeeLoUtils::curveAnchorWithCovarianceForDrf).  That carries the curve out through the same
   geometry kernel that defines it as intrinsic, so the reference distance cancels and none is
   offered. */
  bool anchorsOnCurveCovariance() const;

  /** The measured-curve transfer anchor for the seed DRF and `gd`: the DRF's fitted curve with
   its covariance when the curve carries one (CeeLoUtils::curveAnchorWithCovarianceForDrf), else
   its raw points / sampled curve (CeeLoUtils::transferAnchorForDrf).  Throws like those do. */
  CeeLoUtils::TransferAnchor transferAnchor( const ceelo::GeometryDescriptor &gd ) const;

  /** Refreshes the "ground to measured efficiency" row: what the DRF offers as an anchor (raw
   measured points, a sampled efficiency curve, or nothing), and whether the checkbox can be used. */
  void updateGroundingInfo();

  /** Whether the generated response should be corrected to the DRFs measured efficiency. */
  bool groundToMeasured() const;

  /** Refreshes the response-preview chart (per-angle efficiency curves) from
   the currently generated response, or hides it when there is none. */
  void updateResponseChart();

  void cancelGeneration();

  /** Called (on the session thread) when the worker reports a stage change or the last node. */
  void updateProgress( const int generation_id );

  /** `stats` is the per-node cost record of the run (null for the no-MC transfer); it feeds the
   next estimate for this geometry. */
  void handleGenerationFinished( std::shared_ptr<ceelo::DetectorResponse> result,
                                 const std::string &errmsg,
                                 const int generation_id,
                                 std::shared_ptr<const ceelo::GenerationStats> stats );

  /** Per-node MC FEP precision (base target) from the GUI selection. */
  double selectedPrecision() const;

  /** User-entered measured-curve anchor reference distance, in cm, or a
   non-positive value when empty/unparseable (meaning: use the automatic
   distance the curve is pinned at). */
  double refDistanceOverrideCm() const;

  /** True when the "Balanced" precision option is selected, i.e. use the
      graded relax_mild precision map (ceelo::PrecisionProfile::RelaxMild). */
  bool selectedRelaxMild() const;

  /** Sets the "Location Support" options to the ones `resp` was generated with, so regenerating
   repeats that run.  A choice the response does not record (one saved before it was) keeps its
   default.  Only sets the widgets - the caller updates the dependent rows and estimate. */
  void restoreGenerationChoices( const ceelo::DetectorResponse &resp );

  InterSpec *m_interspec;
  std::shared_ptr<const DetectorPeakResponse> m_seedDrf;

  /** See #setSeedProvider; when set, #refreshSeedFromProvider replaces #m_seedDrf from it before
   every generation. */
  std::function<std::shared_ptr<const DetectorPeakResponse>()> m_seedProvider;

  /** Pulls a fresh seed from #m_seedProvider, if one is installed. */
  void refreshSeedFromProvider();

  DetectorGeometryInput *m_geometry;

  Wt::WComboBox *m_method;      //Full MC | Quick MC (transfer) | From measured curve [| Imported grid]

  /** The seed DRF's imported-grid response, when it has one; see Method::ImportedGrid. */
  std::shared_ptr<const ceelo::DetectorResponse> m_gridResponse;

  /** Says the imported grid will be replaced, while another method is selected. */
  Wt::WText *m_gridNote;

  /** For #Method::ImportedGrid: the grid with no total efficiency (#m_gridResponse itself, unless
   that carries one - then made on first need), and the latest grid carrying a Monte-Carlo total,
   with the geometry (#effectiveGeometry, as XML) that total was generated for.  #syncGridResult
   picks between them, so a geometry edit drops a total that no longer describes it - and undoing
   the edit gets it back. */
  std::shared_ptr<const ceelo::DetectorResponse> m_gridFepOnly;
  std::shared_ptr<const ceelo::DetectorResponse> m_gridWithTotal;
  std::string m_totalGeometryKey;

  /** What the geometry form was last seeded from, and the form's state right after; see
   #effectiveGeometry. */
  std::shared_ptr<const ceelo::GeometryDescriptor> m_formBaseline;
  DetectorGeometryInput::State m_formBaselineState;

  /** Beneath the geometry form, for an imported grid whose geometry was edited: what that means,
   and a way back to the imported geometry. */
  Wt::WContainerWidget *m_gridGeomRow;
  Wt::WPushButton *m_revertGeomBtn;

  /** "Import geometry from file...", in the geometry form's DetectorGeometryInput::footerActions;
   see #updateImportGeometryLink. */
  Wt::WPushButton *m_importGeomBtn;

  /** The import-geometry dialog, while it is up, and where it uploads files to (made on first use).
   The upload outlives the dialog, so the rest of a several-file drop, still uploading after one of
   them closed the dialog, is ignored rather than refused. */
  Wt::Core::observing_ptr<SimpleDialog> m_importGeomDialog;
  FileDragUploadResource *m_importGeomUpload;

  /** Whether the imported grid has a (current) total efficiency. */
  Wt::WText *m_gridTotalInfo;
  Wt::WTableRow *m_gridTotalRow;

  /** The grid with no total efficiency; see #m_gridFepOnly. */
  std::shared_ptr<const ceelo::DetectorResponse> gridFepOnly();

  /** Records the form's current content as what it was seeded from (`seeded_from`). */
  void setFormBaseline( std::shared_ptr<const ceelo::GeometryDescriptor> seeded_from );

  /** For #Method::ImportedGrid: makes #m_result the grid with the total efficiency that matches the
   current geometry (if any), and refreshes the grid's geometry/total rows. */
  void syncGridResult();

  void revertToImportedGeometry();
  Wt::WComboBox *m_profile;     //Far-field | General | Contact
  Wt::WComboBox *m_precision;   //Fast (1%) | Normal (0.3%) | Balanced (relax_mild) | Thorough (0.1%) | Custom
  Wt::WLineEdit *m_customPrecision;
  Wt::WComboBox *m_anchorAngles;    //On-axis only | 3 cos-theta anchors
  Wt::WComboBox *m_backCoverage;    //Side & back incidence: None | Coarse | Fine (Full MC only)

  /** The Monte-Carlo energy range, keV; blank is the automatic value (#automaticEnergyRange). */
  Wt::WLineEdit *m_energyMin, *m_energyMax;
  Wt::WTableRow *m_energyRangeRow;

  /** See #setSpectrumMaxEnergyProvider. */
  std::function<double()> m_spectrumMaxProvider;

  /** Says the side & back response will see a bare crystal back, when the geometry describes
   nothing behind the crystal. */
  Wt::WText *m_backInfo;

  /** Whether the generated response is corrected (k(E) + covariance) to the DRFs measured
   efficiency; disabled, and forced off, for a DRF that has none. */
  Wt::WCheckBox *m_groundCb;
  Wt::WText *m_groundInfo;          //what the response would be grounded on
  Wt::WTableRow *m_groundRow, *m_groundInfoRow;
  Wt::WText *m_anchorInfo;          //measured-curve anchor source description
  Wt::WLineEdit *m_refDistance;     //measured-curve anchor reference distance
  Wt::WText *m_estimate;

  //Rows of the Characterization table, shown/hidden per selected method:
  Wt::WTableRow *m_profileRow;
  Wt::WTableRow *m_precRow;
  Wt::WTableRow *m_anchorAnglesRow;
  Wt::WTableRow *m_backCoverageRow;
  Wt::WTableRow *m_backInfoRow;
  Wt::WTableRow *m_anchorInfoRow;   //full-width description of the measured-curve anchor
  Wt::WTableRow *m_anchorRow;       //the anchor reference-distance input

  Wt::WPushButton *m_generate;
  /** When true, m_generate stays hidden regardless of method/geometry (an embedding owner drives
      generation with its own control) - see setGenerateButtonHidden(). */
  bool m_hideGenerateButton;
  /** See #setAutoBuildTransfer. */
  bool m_autoBuildTransfer;
  /** See #setAnchorHidden. */
  bool m_anchorHidden;
  Wt::WPushButton *m_cancelBtn;
  Wt::WProgressBar *m_progress;
  Wt::WText *m_status;

  //Response-preview chart (per-angle efficiency curves), shown once a response
  // has been generated.
  Wt::WGroupBox *m_chartBox;
  DrfChart *m_chart;
  Wt::WComboBox *m_chartMode;       //Absolute | Intrinsic
  Wt::WLineEdit *m_chartDistance;   //source distance for the absolute curves

  /** Whether the charts initial energy range has been set; only the first time
   the chart is shown picks a range, so later re-draws (mode/distance changes)
   dont undo the users zooming. */
  bool m_chartRangeSet;

  /** Identifies the current generation; results/progress from stale runs
   (user re-started or changed things) are discarded.  Only touched from the
   session thread.
   */
  int m_generationId;

  /** Cooperative cancel flag shared with the worker thread. */
  std::shared_ptr<std::atomic<bool>> m_cancelFlag;

  std::shared_ptr<const ceelo::DetectorResponse> m_result;

  /** Set while #setState is restoring, so the widget changes it makes dont each look like an edit. */
  bool m_restoringState;

  /** Set while the constructor is seeding from the DRF, so the measured-curve method's automatic
   rebuild does not fire on top of a response the DRF already carries. */
  bool m_seedingFromDrf;

  Wt::Signal<bool> m_validationChanged;
  Wt::Signal<> m_userChanged;
  Wt::Signal<> m_geometryChanged;
  Wt::Signal<> m_geometryImported;
  Wt::Signal<> m_userChangedNoRegen;
  bool m_hideChart;
  Wt::Signal<std::shared_ptr<ceelo::DetectorResponse>> m_responseGenerated;
  Wt::Signal<std::shared_ptr<DetectorPeakResponse>> m_updatedDrf;

  // --- Time estimate: a short calibration Monte Carlo of the current geometry -------------------
  /** Measured throughput for the geometry it names; null until a probe (or a real run) measured
   one.  See McTimeCalibration in the .cpp. */
  std::shared_ptr<const McTimeCalibration> m_calibration;

  /** Identifies the current probe; a result from a stale one is dropped.  Session thread only. */
  int m_calibrationId;
  bool m_calibrating;

  /** Set by the first full render - i.e. once the tool has actually been looked at (a hidden tab
   is not rendered until shown); until then no probe runs, so a tab never opened costs nothing. */
  bool m_shown;

  /** Debounces #scheduleTimeCalibration (1.5 s single-shot). */
  std::unique_ptr<Wt::WTimer> m_calibTimer;

  // --- Progress of a running generation ----------------------------------------------------------
  /** Whether a Monte-Carlo generation is in flight (the run row shows its progress): true from the
   moment a worker is posted until that run finishes, is cancelled, or is abandoned by a change
   that invalidates it.  Exposed as #generationRunning, and what the one-run-at-a-time guard in
   #startGeneration tests. */
  bool m_generating;

  /** What the worker fills in after every node; read by #refreshProgressText. */
  std::shared_ptr<McProgressSnapshot> m_progressSnapshot;

  /** Repaints the progress text every 2 s while generating, so the elapsed time and the ETA keep
   moving through a long node. */
  std::unique_ptr<Wt::WTimer> m_progressTimer;
  std::chrono::steady_clock::time_point m_generationStart;

  /** The geometry (as XML) the current run is characterizing, keying the calibration derived
   from its per-node costs. */
  std::string m_runGeometryKey;

  /** The planned node count, and the predicted cumulative wall-seconds after each node (size
   count + 1, [0] = 0): the prior the ETA blends the measured rate into. */
  int m_nodesTotal;
  std::vector<double> m_priorCumulative;

  /** Whether the current run's stage-2 nodes are transfer-mode angle anchors (for the phrase). */
  bool m_transferAnchors;

  /** Whether the current (or last) run is a #startNearFieldTotal, for its "done" message. */
  bool m_nearFieldTotalRun;
};//class MakeMcResponseForDrf


/** AuxWindow holding a MakeMcResponseForDrf tool; create only via
 AuxWindow::make<MakeMcResponseForDrfWindow>( seed_drf ) (see
 InterSpec::showMcResponseWindow).
 */
class MakeMcResponseForDrfWindow : public AuxWindow
{
  friend class AuxWindow;

public:
  MakeMcResponseForDrf *tool();

protected:
  // Constructor is protected; use AuxWindow::make<MakeMcResponseForDrfWindow>().
  explicit MakeMcResponseForDrfWindow(
                std::shared_ptr<const DetectorPeakResponse> seed_drf );

  MakeMcResponseForDrf *m_tool;
};//class MakeMcResponseForDrfWindow

#endif //MakeMcResponseForDrf_h
