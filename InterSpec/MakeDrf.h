#ifndef MakeDrf_h
#define MakeDrf_h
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

#include <map>
#include <atomic>
#include <memory>
#include <string>
#include <vector>
#include <optional>

#include <Wt/WContainerWidget.h>
#include <Wt/Core/observing_ptr.hpp>

#include "InterSpec/AuxWindow.h"
#include "InterSpec/GroupBox.h"
#include "InterSpec/MakeDrfFit.h"
#include "InterSpec/MakeDrfCalc.h"
#include "InterSpec/PeakFitUtils.h"
#include "InterSpec/MakeDrfSumming.h"
#include "InterSpec/DetectorEfficiency.h"

namespace ceelo{ class DetectorResponse; }

class PeakDef;
class InterSpec;
class MaterialDB;
class DrfChart;
class SwitchCheckbox;
class DetectorPeakResponse;
class PeakFitDetPrefsGui;
class MakeMcResponseForDrf;
struct FitSkewSpectrumInput;

namespace Wt
{
  class WText;
  class WLabel;
  class WPanel;
  class WComboBox;
  class WTimer;
  class WLineEdit;
  class WCheckBox;
  class WTabWidget;
  class WProgressBar;
  class WFormWidget;
  class WGridLayout;
  class WDoubleSpinBox;
  class WSuggestionPopup;
}

namespace { class DrfPeak; class DrfSpecFileSample; }

class MakeDrf;
struct SrcLibLineInfo;

/** Create a AuxWindow with the MakeDrf widget as the primary content. */
class MakeDrfWindow : public AuxWindow
{
  friend class AuxWindow;

public:
  MakeDrf *tool();

protected:
  // Constructor is protected; use AuxWindow::make<MakeDrfWindow>() to create.
  MakeDrfWindow( InterSpec *viewer );

  MakeDrf *m_tool;
};//class MakeDrfWindow


class MakeDrf : public Wt::WContainerWidget
{
public:
  MakeDrf( InterSpec *viewer );
  
  virtual ~MakeDrf();
  
  
  /** Creates a "Save As..." dialog.  If the current DRF is not valid, the
     dialog that will pop up will state as such.
   */
  void startSaveAs();

  /** What the "Store/Export..." button does: #startSaveAs, unless a Monte-Carlo method is selected
   for the detector geometry but its response has not been generated (or is still generating) - the
   DRF would then silently use the instant curve transfer instead.  In that case asks whether to
   generate (or wait) and store when done, or store without it.
   */
  void requestStoreExport();
  
  /** Returns whether it is worthwhile to call #startSaveAs */
  bool isIntrinsicEfficiencyValid();
  
  /** Signal emitted whenever the intrinsic efficiency becomes valid, or
     invalid.  Intended for enabling/disabling save button.
   */
  Wt::Signal<bool> &farFieldIntrinsicEfficiencyIsValid();
  
  /** Assembles a SpecMeas with a single (summed, if need be) spectrum for
   each sample number that has a peak being used; has peaks as well, the sources as entered
   (recorded as the file's measured items, see MakeDrfCalc::assembleCalFile; and as GADRAS-style
   "Source: ..." remarks, for other programs), and the assembled DRF (see #assembleDrf) embedded.
   
   Will return nullptr on error.
   */
  std::shared_ptr<SpecMeas> assembleCalFile( const std::string &drfname,
                                             const std::string &drfdescrip );
  
  /** Creates a DRF from current fit parameters, and gui inputs..
   
   Will throw exception if cant create; otherwise will always return a valid DRF.
   */
  std::shared_ptr<DetectorPeakResponse> assembleDrf( const std::string &drfname,
                                                    const std::string &drfdescrip ) const;
  
  /** Writes fit parameters and input data to a CSV-style file.  Tries to
     capture most of the relevant information in a the user can reference later.
     The import tab of Detector Select tool should also be able to import the
     DRF from this CSV (although at the moment its a little brittle)
   */
  void writeCsvSummary( std::ostream &output,
                        std::string drfname,
                        std::string drfdescription );
  
  /** Writes a 3x5 style reference card in HTML to print on detectors. */
  void writeRefSheet( std::ostream &output,
                       std::string drfname,
                       std::string drfdescription );
  
  
  /** Access the user input widget to check if equation is in MeV or keV. */
  bool isEffEqnInMeV() const;
  
  /** The detector diameter: the entered one in diameter mode, or the geometry's transverse
   extent in geometry mode.  Will throw if user input is invalid.
   */
  double detectorDiameter() const;

  /** The detector setback - the distance from the detector face to the crystal: the entered one in
   diameter mode, or the geometry's endcap offset in geometry mode (what the DRF is assembled with).
   Returns 0.0 if the input is empty or invalid.
   */
  double detectorSetback() const;

  /** How the detector is currently described - see MakeDrfCalc::GeometryChoice.  Throws
   std::runtime_error with a user message when the description is incomplete/invalid. */
  MakeDrfCalc::GeometryChoice geometryChoice() const;
  
  /** Called when user drag-n-drops a Source.lib onto app.
   
   Auto-populates all sources to the first matching nuclide in the library.
   */
  void useSourceLibrary( const std::vector<std::shared_ptr<const SrcLibLineInfo>> &srcs,
                         const bool auto_populate );

  /** The spectra, and their peaks, the DRF is being made from - one entry per sample(s) with peaks, of
   each file; for fitting the peak skew across all the calibration spectra (see FitSkewParamsTool).
   */
  std::vector<FitSkewSpectrumInput> skewFitSpectra();

  /** Replaces peaks (e.g., refit with a new peak skew) with the ones they map to in `old_to_new`, both in
   this tool and in the spectrum files, then re-fits the efficiency and FWHM.  The keys are peaks from
   #skewFitSpectra.
   */
  void replacePeaks( const std::map<std::shared_ptr<const PeakDef>,std::shared_ptr<const PeakDef>> &old_to_new );

  /** Keeps a detector response that was made - by this tool, or by another (e.g., the DRF tools of
   the LLM interface): adds it to the user's stored responses (`addToLibrary`; one already there,
   by its hash, is only marked as used now - see DrfSelect::updateLastUsedTimeOrAddToDb), and/or
   makes it the session's current one (`makeActive`).

   Throws std::runtime_error if there is no response or session, or the database could not be
   written (the user has then been told why).
   */
  static void storeDrf( InterSpec *interspec, std::shared_ptr<DetectorPeakResponse> drf,
                        const bool addToLibrary, const bool makeActive );

protected:
  /** Recomputes the fits from the current source/peak inputs.

   Does nothing while #m_blockSourceUpdates is set, so a bulk change to the source widgets (e.g.
   #handleFixedGeometryChanged) isnt seen part-applied; the caller re-fits once it is done.
   */
  void handleSourcesUpdates();
  void handleEffEqnOrderChange();
  void handleSqrtEqnOrderChange();
  void handleFwhmTypeChanged();
  void handleShowFwhmPointsToggled();
  void handleFixedGeometryChanged();

  /** "Diameter only" <-> "Detector geometry" toggle: seeds the geometry form from the diameter the
   first time, back-fills the diameter from the geometry, and re-fits. */
  void handleGeometryModeChanged();

  /** What the three handlers above do, but for the re-fit: shows the inputs that go with the
   choice made. */
  void applyFwhmTypeChoice();
  void applyFixedGeometryChoice();
  void applyGeometryModeChoice();

  /** Sets the detector description and the fit options to those of the response embedded in a
   characterization file - one with its sources recorded, see MakeDrfCalc::assembleCalFile - so
   opening such a file picks the work up where it was left.  Does not re-fit.  Does nothing for
   any other file.
   */
  void seedFromCharacterization( const SpecMeas &file );

  /** Sets the sidebars width: wider when the full geometry form is showing.  Width is only ever set
   from here, never in CSS - Wt's layout measures its items off-screen, so CSS sizes confuse it. */
  void updateSidebarWidth();

  /** Something the user should fix (or know about), listed under the chart. */
  struct StatusItem
  {
    /** XHTML; anything user-entered in it is already escaped. */
    std::string html;
    /** The same, as plain text - for the CSV summary. */
    std::string plain;
    /** The input to take the user to when the item is clicked; may be null. */
    Wt::Core::observing_ptr<Wt::WFormWidget> field;
    /** An error stops something being used; otherwise it is a warning. */
    bool isError = true;
  };//struct StatusItem

  /** A status item for a plain-text message (escaped for the XHTML). */
  static StatusItem makeStatusItem( const Wt::WString &message, Wt::WFormWidget *field,
                                    const bool is_error );

  /** Checks the detector diameter and setback (or the geometry form, in geometry mode), marking
   the inputs at fault; returns what is wrong. */
  std::vector<StatusItem> validateDetectorInputs();

  /** A warning if the peak-fit preferences' detector type plainly disagrees with the detector being
   characterized (e.g. "HPGe" for a NaI crystal); empty otherwise. */
  std::vector<StatusItem> detectorTypeMismatch() const;

  /** Re-draws the status area under the chart from #m_inputProblems and #m_fitProblems. */
  void updateStatusDisplay();

  /** Takes the user to an input from a status item: switches phone tab, expands panels, focuses. */
  void focusProblemField( Wt::WFormWidget *field );

  /** The foreground's peak-fit preferences changed (here, or elsewhere): refreshes the controls and
   the one-line summary in the collapsed section title. */
  void handlePeakFitPrefsChanged();
  
  void peakPreviewShown( DrfPeak *peak );

  /** Opens the dialog to adjust the peaks of a sample (see MakeDrfPeakEditWindow). */
  void showSamplePeakEditor( DrfSpecFileSample *sample );

  /** The peaks of a sample were edited: redraws them in the main chart if it is shown there, and
   brings the sample's peak rows, and so the fit, up to date. */
  void handleSamplePeaksEdited( DrfSpecFileSample *sample );
  
  void fitFwhmEqn( std::vector< std::shared_ptr<const PeakDef> > peaks );
  void updateFwhmEqn( std::vector<float> coefs, std::vector<float> uncerts,
                      const double chi2,
                      const int functionalForm, //see DetectorPeakResponse::ResolutionFnctForm
                      const int fitid );
  
  /** What a fit needs to also correct the points for coincidence summing (see MakeDrfSumming.h);
   defined in MakeDrf.cpp. */
  struct SummingJob;

  /** What the summing correction of a fit gave; defined in MakeDrf.cpp. */
  struct SummingOutcome;

  /** Fits the efficiency equation to `data` on a worker thread.  With `summing`, the fit is to the
   points as measured, the summing factors are computed with the DRF it gives, and the equation is
   fit again to the points with them divided out (#applySummingOutcome then takes the corrected
   points). */
  void fitEffEqn( std::vector<MakeDrfFit::EffFitPoint> data,
                  std::shared_ptr<const SummingJob> summing = nullptr );

  /** Takes the corrected points of a summing correction, before its fit is shown. */
  void applySummingOutcome( const SummingOutcome &outcome );

  /** Sets #m_dataFitPoints from the points given to the fit, by #m_dataFitKeys. */
  void assignDataFitPoints( const std::vector<MakeDrfFit::EffFitPoint> &effpoints );

  /** The summing correction as chosen: off, or on with the resolving time fit or entered. */
  MakeDrfCalc::SummingOptions summingOptions() const;

  /** The summing checkbox or its resolving-time inputs changed. */
  void handleSummingOptionsChanged();

  /** The user typed a resolving time. */
  void handleSummingTauEdited();

  /** Whether the resolving time is being fit: there are sum peaks to fit it to, and "Fit" is checked. */
  bool summingTauIsFit() const;

  /** Shows, in the resolving-time box, the time fit (while it is fit; empty until there is one), or
   else the one entered - and lets it be edited only then. */
  void updateSummingTauBox();

  /** Shows what the last summing correction did, or why there is none. */
  void updateSummingStatus();
  
  /** Error message is not empty, only when there is an error. */
  void updateEffEqn( MakeDrfFit::EffFitResult result,
                    const float lowestEnergy, const float highestEnergy,
                    const int fitid, const std::string errormsg );

  /** Pushes the current fit (as a preview DRF) and data points to the chart, and re-seeds the
   embedded geometry/MC tool with it. */
  void updateChartDetector();

  /** Sends #m_dataPoints (with their residuals, once there is a curve) to the chart;
   `fitPending` when a fit, and so new residuals, will follow. */
  void updateChartPoints( const bool fitPending );

  /** The DRF the current fit describes, WITHOUT a CeeLo response or geometry attached - the
   chart preview and the MC tool's seed.  Throws when there is no valid fit. */
  std::shared_ptr<DetectorPeakResponse> assembleLegacyDrf() const;

  /** Everything the fits produced, packaged for MakeDrfCalc::assembleDrf. */
  MakeDrfCalc::FitResults currentFitResults() const;

  /** A hint at the detector type ("HPGe", "NaI", ...) from the loaded spectra's instrument, else
   their fitted peak widths, for seeding the crystal material of the geometry form. */
  std::string detectorTypeHint() const;

  
  InterSpec *m_interspec;
  
  Wt::Signal<bool> m_intrinsicEfficiencyIsValid;
  
  /** Signal emitted when the user saves the DRF (or in the future otherwise
   indicates they are done with the tool) and the widget should now be deleted.
   */
  Wt::Signal<> m_finished;
  
  DrfChart *m_chart;
  
  Wt::WContainerWidget *m_files;

  /** The left column: what the detector is, how the equations are fit, and the peak-fit
   preferences - in sections, scrolling on its own.  A tab on phones (see #m_phoneTabs). */
  Wt::WContainerWidget *m_sidebar;

  /** The "Detector" section, and its body (hidden for fixed geometries, which dont use it). */
  GroupBox *m_detSection;
  Wt::WContainerWidget *m_detSectionBody;
  Wt::WText *m_detNotUsedTxt;

  /** In the detector section: the diameter-only / full-geometry toggle, then either the diameter
   inputs or the embedded geometry + location-support tool. */
  SwitchCheckbox *m_geomMode;
  Wt::WText *m_geomGuidance;
  Wt::WContainerWidget *m_diameterDiv;
  MakeMcResponseForDrf *m_mcTool;

  /** Whether the geometry form has been seeded from the diameter yet (only done once). */
  bool m_geomSeeded;

  /** On phones the sidebar, chart and peaks are each a tab; null otherwise. */
  Wt::WTabWidget *m_phoneTabs;

  /** Set while updating all the source widgets, to keep the sources' "updated" signals from
   re-entering #handleSourcesUpdates() while only some of them have been updated.
   */
  bool m_blockSourceUpdates;
  
  Wt::WLineEdit *m_detDiameter;
  Wt::WLineEdit *m_detSetback;

  /** The efficiency scalar multiple (DetectorPeakResponse::efficiencyMultiple): the detector is
   this many identical elements, combined into one spectrum, of the one described; empty means 1. */
  Wt::WLineEdit *m_efficiencyMultiple;

  Wt::WComboBox *m_geometry;
  
  Wt::WCheckBox *m_showFwhmPoints;
  
  GroupBox *m_fwhmOptionGroup;
  
  Wt::WComboBox *m_fwhmEqnType;
  
  Wt::WComboBox *m_sqrtEqnOrder;
  Wt::WLabel *m_sqrtEqnOrderLabel;
  
  Wt::WComboBox *m_effEqnOrder;
  
  Wt::WComboBox *m_effEqnUnits;
  
  GroupBox *m_effOptionGroup;
  
  Wt::WCheckBox *m_airAttenuate;

  /** "Correct for coincidence summing" (MakeDrfSumming.h), and its resolving-time row: the entered
   time (in microseconds; optional), and - shown only when the spectra have sum peaks that can be fit
   - whether to fit it to them instead (the entered time is then not used, and disabled). */
  Wt::WCheckBox *m_summingCb;
  Wt::WContainerWidget *m_summingTauRow;
  Wt::WLineEdit *m_summingTauEdit;
  Wt::WCheckBox *m_summingTauFit;

  /** The resolving time the user entered (the text of #m_summingTauEdit while they can edit it): while
   the time is fit, the box shows the fit value instead, and gets this back when it is not. */
  std::string m_summingTauEntered;

  /** What the summing correction did (resolving time, factor range), or why it was not made. */
  Wt::WText *m_summingStatus;

  /** The summing correction of the fit shown - the resolving time the DRF then carries; empty when
   there is none.  And why the last one asked for could not be made (empty if it was). */
  std::optional<MakeDrfCalc::SummingResult> m_summingResult;
  std::string m_summingError;

  /** Whether a fit that corrects for summing is being made. */
  bool m_summingPending;

  /** A quick Monte Carlo response of the described geometry, made in the background whenever the
   geometry changes and no response has been generated with the geometry tool: for the summing
   correction's total efficiency, and the chart's dashed "Monte Carlo (uncorrected)" curve.  A
   response generated with the tool (any MC method) is used instead, and stops it being made.
   */
  struct BackgroundMcProgress;
  std::shared_ptr<ceelo::DetectorResponse> m_bgMcResponse;
  std::string m_bgMcKey;            ///< What #m_bgMcResponse is of (see #mcGeometryKey)
  std::string m_bgMcRunKey;         ///< What the run in progress (or waiting to start) is of; empty if none
  std::string m_bgMcError;          ///< Why the last run failed, for #m_bgMcRunKey's geometry
  int m_bgMcRunId;
  bool m_bgMcRunning;
  std::shared_ptr<std::atomic<bool>> m_bgMcCancel;
  std::shared_ptr<BackgroundMcProgress> m_bgMcProgress;
  Wt::WTimer *m_bgMcDelay;          ///< Waits for the geometry to stop changing before a run starts
  Wt::WContainerWidget *m_bgMcRow;
  Wt::WProgressBar *m_bgMcProgressBar;
  Wt::WText *m_bgMcText;

  /** The dashed curve's DRF, and what it was drawn from. */
  std::shared_ptr<const DetectorPeakResponse> m_mcCurveDrf;
  std::string m_mcCurveKey;   ///< What #m_mcCurveDrf was drawn from (response, geometry, distance); empty if nothing

  /** What identifies a Monte Carlo response's detector: the geometry and efficiency multiple of
   `geom`; empty if it has no full geometry. */
  static std::string mcGeometryKey( const MakeDrfCalc::GeometryChoice &geom );

  /** What a background run for `geom` is of: its #mcGeometryKey and the energy range it has to cover
   (CeeLoUtils::monteCarloEnergyRange of the measured points and the spectra), which `eMin`/`eMax`
   (keV) are set to; empty if there is no full geometry. */
  std::string backgroundMcRunKey( const MakeDrfCalc::GeometryChoice &geom, double &eMin, double &eMax ) const;

  /** The Monte Carlo response for `geom`: one generated with the geometry tool, else the background
   one if it is of `geom`; null if there is none. */
  std::shared_ptr<const ceelo::DetectorResponse> mcResponseFor( const MakeDrfCalc::GeometryChoice &geom ) const;

  /** Starts, schedules, or cancels the background Monte Carlo for `geom` as needed, and updates its
   row and the dashed curve. */
  void updateBackgroundMc( const MakeDrfCalc::GeometryChoice &geom );
  void startBackgroundMc();
  void backgroundMcProgressed( const int runId );
  void backgroundMcFinished( const int runId, std::shared_ptr<ceelo::DetectorResponse> response,
                             const std::string &error );
  void cancelBackgroundMc();
  void updateBackgroundMcRow();

  /** Sets the chart's dashed curve to the Monte Carlo response for `geom`, without its correction to
   the points; clears it if there is none. */
  void updateMcCurve( const MakeDrfCalc::GeometryChoice &geom );

  /** "Select peaks..." hint in the fit sections, shown until there are data points to fit. */
  Wt::WText *m_fitNeedsDataTxt;

  /** The collapsible "Peak Fit Prefs" section; its title carries a one-line summary. */
  Wt::WPanel *m_pfpPanel;

  /** Whether the chart's x-range has been set from the data yet (only the first time; later
   re-fits keep the users zoom). */
  bool m_chartRangeSet;
  
  /** Under the chart: a one-line summary, the list of problems (each one clickable, to go to the
   input at fault), and the fitted equation. */
  Wt::WContainerWidget *m_statusArea;
  Wt::WText *m_statusSummary;
  Wt::WContainerWidget *m_problemList;
  Wt::WText *m_intrinsicEffAnswer;

  /** Problems with the detector or source inputs, from #handleSourcesUpdates. */
  std::vector<StatusItem> m_inputProblems;

  /** Problems or warnings from the last efficiency fit; cleared when a new fit starts. */
  std::vector<StatusItem> m_fitProblems;

  /** How many peaks are selected for use (not counting background), and how many of those could
   actually be used, as of the last #handleSourcesUpdates. */
  size_t m_numPeaksSelected, m_numPeaksUsed;

  /** The kind of detector the widths of the used peaks suggest, for #detectorTypeMismatch. */
  PeakFitUtils::CoarseResolutionType m_peaksResolutionType;

  /** The MC tool generation (MakeMcResponseForDrf::generationId) that, once it delivers its response,
   opens the Store/Export dialog - see #requestStoreExport; -1 when none. */
  int m_storeAfterGenerationId;

  /** That response's arrival started a re-fit (to correct for summing with it), so the Store/Export
   dialog waits for the fit: it opens once the efficiency fit next completes (or does not start). */
  bool m_storeAfterFit;

  /** The open Store/Export dialog, if any.  Its download resources point at this widget, so it is
   closed in the destructor (e.g. a phone rotation closes the tool under it). */
  Wt::Core::observing_ptr<AuxWindow> m_saveAsWindow;

  /** The open dialog to adjust a sample's peaks, if any; closed in the destructor, as it edits the
   peaks of samples of this widget. */
  Wt::Core::observing_ptr<AuxWindow> m_peakEditWindow;
  
  /** Identifies current fit for FWHM.  Fits are done in an auxiliary thread,
   and the user may change things before the fit is done, and some fits take a
   lot longer than others, so to make sure the the correct one is displayed,
   we will use this variable (which is only touched from main Wt thread).
   */
  int m_fwhmFitId;
  int m_effEqnFitId;
  
  double m_fwhmEqnChi2;
  std::vector<float> m_fwhmCoefs, m_fwhmCoefUncerts;
  
  double m_effEqnChi2;
  /** Degrees of freedom of the efficiency fit (fit points minus coefficients). */
  int m_effEqnDof;

  /** The number of terms the user picked for the efficiency equation, and for the sqrt-series FWHM;
   -1 until they pick one, and until then the term counts follow the number of points. */
  int m_effEqnUserTerms;
  int m_sqrtEqnUserTerms;
  float m_effLowerEnergy; ///< The lowest energy peak used for eff calculation
  float m_effUpperEnergy; ///< The highest energy peak used for eff calculation
  std::vector<float> m_effEqnCoefs, m_effEqnCoefUncerts;

  /** Row-major coefficient covariance of the efficiency fit (Birge-inflated), the energy it is for (see
   MakeDrfFit::EffFitResult::covEnergy), and the inflation. */
  std::vector<double> m_effEqnCov;
  double m_effEqnCovEnergy;
  double m_effBirgeScale;

  /** The per-peak data behind the chart, CSV summary and reference sheet, and the (flat-disk)
   diameter it was computed with. */
  std::vector<MakeDrfCalc::EffDataPoint> m_dataPoints;
  double m_dataDiameter;

  /** Parallel to #m_dataPoints: the point each gave the efficiency fit (intrinsic, per element, in the
   equation's energy units), if it gave one - what the curve, and the residuals, are computed on. */
  std::vector<std::optional<MakeDrfFit::EffFitPoint>> m_dataFitPoints;

  /** Parallel to #m_dataPoints: the source key and energy (keV) of the point each gave, which find it
   among the points given to the fit; an empty key for a peak that gave none.  And the index of its
   point among those #handleSourcesUpdates made, before they were sorted (-1 if none). */
  std::vector<std::pair<std::string,float>> m_dataFitKeys;
  std::vector<int> m_dataRawPointIndex;

  /** The efficiency multiple (MakeDrfCalc::GeometryChoice::efficiencyMultiple) #m_dataPoints were fit
   with: the fitted equation is one element's, so everything shown for the detector is this times it. */
  double m_dataEfficiencyMultiple;

  /** The raw per-peak efficiency points (absolute, at each source's own distance) and the sources
   they came from - what the fit is derived from, and what the DRF stores for provenance and for
   grounding a Monte-Carlo response.  Rebuilt by #handleSourcesUpdates.
   */
  MeasuredDrfPoints m_measuredPoints;

  /** A Monte-Carlo-parameterized response generated (via the
   "Characterize by MC" tool) while this tool was open; attached - grounded
   to #m_measuredEffPoints - to the DRF #assembleDrf creates.
   */
  std::shared_ptr<ceelo::DetectorResponse> m_generatedMcResponse;

public:
  /** Receives the response from the characterize-by-MC tool. */
  void setGeneratedMcResponse( std::shared_ptr<ceelo::DetectorResponse> response );

private:
  /** The setback typed into the diameter-mode field (PhysicalUnits; 0.0 if empty or invalid) -
   #detectorSetback is what the DRF is actually assembled with. */
  double enteredSetback() const;

  /** #m_efficiencyMultiple's value, 1 when empty; throws std::runtime_error when not a positive number. */
  double enteredEfficiencyMultiple() const;

  /** Optional peak fitting preferences to embed in the created DRF. */
  PeakFitDetPrefsGui *m_peakFitDetPrefsGui;

  friend class MakeDrfWindow;
};//class MakeDrf

#endif //MakeDrf_h
