#ifndef CeeLoUtils_h
#define CeeLoUtils_h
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

#include <memory>
#include <string>
#include <vector>

#include "io/DetectorResponse.h"
#include "io/EfficiencyTransfer.h"

struct Material;
struct GadrasDetectorDat;
struct AngleMaterial;
struct AngleOutxContents;
class DetectorPeakResponse;
struct MeasuredEffPoint;

namespace ceelo{ struct GenerationOptions; }
namespace SandiaDecay{ class SandiaDecayDataBase; }
namespace PeakFitUtils{ enum class CoarseResolutionType : int; }

/** Small shared helpers for mapping InterSpec objects onto the CeeLo
 Monte-Carlo library's types.  Used by the detector-geometry MC UI
 (DetectorGeometryInput / MakeMcResponseForDrf), the fixed-geometry response
 builder, and the cascade-summing truth-generation tests.
 */
namespace CeeLoUtils
{
  /** The fractional 1-sigma assumed for an efficiency anchor point when the DRF carries no
   uncertainty information at all, and the floor applied when it does: a fitted curve's tiny
   statistical sigma must not claim the anchor is exact.  The only such defaults on the
   InterSpec side, kept here so they cannot multiply.

   sm_default_anchor_frac_sigma - MEASURED.  The canonical "states no uncertainty" case is a
   GADRAS Detector.dat + Efficiency.csv, and `gadras_efficiency_cross_validation` measures how
   far that stated curve sits from Monte-Carlo truth for the geometry the file describes - 160
   points over 20 detectors, 60 keV to 2 MeV, giving median |MC/stated - 1| of 2.3% (LaBr3),
   2.6% (NaI), 3.0% (CZT) and 5.8% (HPGe).  Converting those medians to an equivalent one-sigma
   (x1.48 for a half-normal) spans about 3.4% to 8.6%, and 0.05 sits inside that - generous for
   LaBr3 and NaI, about 1.7x thin for HPGe.  Note this deliberately includes GEOMETRY-description
   error, because that is part of how wrong such a DRF is, which is what an anchor sigma covers.
   Note also it is a median-to-sigma conversion, a different statistic from the RMS-pull
   calibration behind `ceelo::model_sigma`.

   sm_min_anchor_frac_sigma - NOT DERIVED, and the question is not its size.  It exists to stop a
   fitted curve's tiny statistical sigma claiming an anchor is exact; since
   `curveAnchorWithCovarianceForDrf` carries the curve's full covariance rather than a per-point
   sigma, the guard may have less to do.  Deciding that needs a look at what covariances
   MakeDrfFit actually produces, not a corpus measurement.
   */
  constexpr double sm_default_anchor_frac_sigma = 0.05;
  constexpr double sm_min_anchor_frac_sigma = 0.01;

  /** Converts an InterSpec MaterialDB material to a self-contained CeeLo
   material spec (per-element mass fractions; nuclide fractions folded into
   their element).  Throws for elements CeeLo has no data for (Z > ceelo::kMaxZ,
   i.e. above californium).
   */
  ceelo::MaterialSpec to_ceelo_material( const Material &mat );

  /** Builds a CeeLo material straight from an ANGLE inline material definition
   (a density plus `<elements>`, `<compound>` or `<compounds>`), with no
   `MaterialDB` involved - ANGLE files routinely define their own materials, and
   those definitions are more authoritative than any name lookup.

   `<compound>` atom counts are converted to mass fractions using SandiaDecay's
   natural atomic masses (CeeLo's own weights above uranium, where the masses are
   conventions), and `<compounds>` are merged mass-weighted.

   Throws std::runtime_error if `mat` has no usable composition or density, or
   names an element outside Z in [1,ceelo::kMaxZ] (which the Monte Carlo has no
   cross-sections for). */
  ceelo::MaterialSpec toCeeloMaterial( const AngleMaterial &mat,
                                       const SandiaDecay::SandiaDecayDataBase *db );

  /** The single-position absolute-efficiency curve a DRF pins to data, ready
   to anchor an EFFTRAN-style efficiency transfer (see
   external_libs/CeeLo/src/io/EfficiencyTransfer.h).
   */
  struct TransferAnchor
  {
    /** Absolute full-energy-peak efficiency at the reference position,
     in-vacuum, strictly ascending in energy. */
    ceelo::AnchorCurve curve;

    /** On-axis source distance of the anchor, in cm, from the DETECTOR FACE (the
     endcap front - InterSpec's one distance convention; see #sourcePositionFromFace),
     NOT the crystal face, whatever the descriptor's reference point says. */
    double ref_distance_cm = 0.0;

    /** True when the anchor was sampled from the DRF's fitted efficiency
     curve rather than taken from raw measured points. */
    bool curve_derived = false;
  };//struct TransferAnchor

  /** Builds the efficiency-transfer anchor for a DRF.

   Prefers the DRF's raw measured points when they exist: points taken at
   different distances are transferred to one reference distance (the most
   common measurement distance, or `override_ref_distance_cm` when > 0) with
   the geometry kernel ratio K(E,d_ref)/K(E,d_i) - see #GeometryKernel; the
   per-point uncertainty is sqrt(stat^2 + cert^2) (the source-certificate
   correlation is conservatively flattened onto the diagonal).  Otherwise the fitted intrinsic curve is
   sampled at 16 log-spaced energies - plus flanking samples just either side
   of each crystal K-edge, since the transfer's eta interpolant is segmented at
   the edges but gets nodes only at anchor energies - and converted to absolute
   efficiency at `override_ref_distance_cm` (or, when <= 0, the distance the
   curve is pinned at: absoluteEfficiencyDistance() for far-field-absolute
   DRFs, else max( 50cm, 10 * transverse-half-extent )).

   Throws std::runtime_error for fixed-geometry DRFs, or when fewer than two
   usable anchor points can be constructed.

   TODO: only per-point sigmas are kept - the curve covariance's diagonal, or a per-node
   #sm_default_anchor_frac_sigma when the DRF states none - so a common-mode efficiency error
   averages down over a multi-peak fit.  Carry the full covariance, as
   #curveAnchorWithCovarianceForDrf does (the assumed part needs a measured correlation first).
   */
  TransferAnchor transferAnchorForDrf(
                      const std::shared_ptr<const DetectorPeakResponse> &drf,
                      const ceelo::GeometryDescriptor &geom,
                      const double override_ref_distance_cm );

  /** The transfer anchor for an imported efficiency grid (DetEffG2kPar::isGridResponse): the
   grid's own absolute efficiency, on-axis at `ref_distance_cm` (<= 0 for
   DetEffG2kPar::gridReferenceDistanceCm, i.e. 50 cm or more) - see DetEffG2kPar::groundingPoints.

   #transferAnchorForDrf and #curveAnchorWithCovarianceForDrf use this for a DRF carrying a grid:
   its legacy curve is sampled tens of metres out, and reconstructing an absolute efficiency from
   it discards everything the grid knows about the near field.  `curve_derived` is true.
   */
  TransferAnchor gridTransferAnchor( const ceelo::DetectorResponse &grid,
                                     const double ref_distance_cm );

  /** Samples the DRF's total-efficiency curve (when it has one) at the FEP
   anchor's energies and reference distance, for use as the transfer's
   total-efficiency anchor - transferred measured totals (endcap/dead-layer
   effects included) beat the bare-crystal fallback tier for cascade-summing.
   Without a curve, a total the attached response characterizes (e.g., a Monte-Carlo total on an
   imported grid) is sampled instead.
   Returns an empty curve when the DRF has no total-efficiency information.
   */
  ceelo::AnchorCurve totalTransferAnchorForDrf(
                      const std::shared_ptr<const DetectorPeakResponse> &drf,
                      const TransferAnchor &anchor );

  /** Packages an anchored efficiency curve as a CeeLo efficiency-transfer
   DetectorResponse: the anchor is held fixed and every (energy, position)
   query is transferred through the ray-traced kernel ratio - so evaluations at
   other distances (and mildly off-axis) are geometry-correct, with the
   attached SigmaTransferModel inflating the reported uncertainty off-axis and
   near-field.  `tot_curve` (from #totalTransferAnchorForDrf; may be empty)
   becomes the total-efficiency anchor when it has at least two points, else
   the bare-crystal kernel-exact total tier is used.

   The anchors are the whole detector's efficiency (what a DRF's evaluators give); the response is
   made carrying `efficiency_scale` - the DRF's DetectorPeakResponse::efficiencyMultiple - with the
   one modeled element's efficiency being the anchor divided by it.

   Touches nothing but its arguments (in particular, no DetectorPeakResponse),
   so it may run on a worker thread with value-captured inputs.  No Monte
   Carlo is run - this is deterministic and sub-second.
   */
  /** Gives `drf` off-axis and near-field support, for free, when it already has everything the
   support needs: a stated geometry (#DetectorPeakResponse::geometry) and a measured efficiency to
   anchor on.  Builds the measured-curve transfer (#makeTransferResponse - no Monte Carlo, sub-
   second) and attaches it with #DetectorPeakResponse::setCeeloResponse.

   Without this, a detector imported from a `Detector.dat` plus its `Efficiency.csv` answers every
   query with the flat-disk solid angle and cannot answer off-axis at all, despite the import having
   handed us both halves of a proper transfer.

   Once attached, the DRF is put on the response's active crystal face (#restateOnActiveFace): its
   curve is re-quoted onto that disk and its diameter, setback and hash change, while every far-field
   efficiency stays what it was.

   A no-op (returning false) when the DRF already carries a response, states no geometry, is
   fixed-geometry, or cannot produce a usable anchor.  Never throws.
   */
  bool attachCurveTransferResponse( DetectorPeakResponse &drf );

  /** The detector cascade summing evaluates `drf` as (its full-energy and total efficiencies, and
   the photon directions, at the source position): `drf` itself, unless it states a
   geometry (#DetectorPeakResponse::geometry - so not one Flat Disk switched off) but carries no
   response; then a copy with the curve-transfer response #attachCurveTransferResponse gives it -
   the response the Activity/Shielding fit models such a detector with - so every tool models the
   detector the same way.

   `drf` itself when it has a response, states no geometry, is fixed-geometry or invalid, or no
   transfer can be made.  Cached on the DRF's hash (the last few), so repeated calls are cheap.
   Thread-safe; never throws.
   */
  std::shared_ptr<const DetectorPeakResponse> geometryModeledDrf(
                                        const std::shared_ptr<const DetectorPeakResponse> &drf );

  std::shared_ptr<ceelo::DetectorResponse> makeTransferResponse(
                      const ceelo::GeometryDescriptor &geom,
                      const TransferAnchor &anchor,
                      const ceelo::AnchorCurve &tot_curve,
                      const std::string &detector_name,
                      const double efficiency_scale );

  /** MC-free full-energy-peak kernel K(E, position) of a detector geometry - the attenuation-weighted
   effective solid angle the EFFTRAN transfer is built on (see external_libs/CeeLo/src/io/EfficiencyTransfer.h).

   Used to put measurements taken at different source distances onto one footing: the absolute
   efficiency at distance d is eta(E)*K(E,d), so dividing a measured point by
   #intrinsicFactor(E, d) puts points taken at different distances on one far-field footing,
   whatever distance each was taken at.

   That footing is a disk the caller names - the one the efficiency curve in question is (or will
   be) quoted against, i.e. the DRF's stated #DetectorPeakResponse::detectorDiameter, which the
   flat-disk model multiplies back in - defaulting to the active crystal face (#activeFaceRadius),
   which is what Make Detector Response states for a geometry it fits, and what
   DetectorPeakResponse::intrinsicEfficiencyEval quotes against.  Quoting a curve against one disk
   and reading it back with another scales every efficiency by the ratio of the two.  A curve
   transfer anchors on the DRF's own stated disk, whatever it is, since it must preserve the
   ABSOLUTE efficiency, which is what a measurement sees, rather than agree about a convention.
   Pinned in test_CeeLoDrfIntegration's `curve_anchor_covariance_flows_to_drf`.

   Sub-millisecond per evaluation; the ray quadrature is built once
   per distinct distance.  Not thread-safe (build one per thread); the geometry is copied in.
   */
  class GeometryKernel
  {
  public:
    /** @param footing_diameter_cm The disk (cm) #intrinsicFactor quotes the far field against; <= 0
     for the active crystal face, 2*#activeFaceRadius. */
    explicit GeometryKernel( const ceelo::GeometryDescriptor &geom, int n_rays = 2048,
                             double footing_diameter_cm = -1.0 );
    ~GeometryKernel();

    /** K(E) for an on-axis point source `face_dist_cm` from the detector face. */
    double kernel( double energy_keV, double face_dist_cm );

    /** The on-axis distance (cm, from the face) the far-field intrinsic efficiency is defined at:
     max(1000*a, 100 cm), with `a` the transverse half-extent - as intrinsicEfficiencyEval uses. */
    double farFieldDistanceCm() const;

    /** g(E,d) = K(E,d) * Omega_disk(d_far,a) / K(E,d_far), `a` the footing disk's radius:
     absolute efficiency at `face_dist_cm` divided by this is the far-field intrinsic efficiency on
     that footing (see above) - DetectorPeakResponse::intrinsicEfficiencyEval's, with the default
     (active-face) footing.  Reduces to the footing disk's solid angle fraction far from the detector. */
    double intrinsicFactor( double energy_keV, double face_dist_cm );

    /** d ln(g)/d(d) at `face_dist_cm`, per cm (central difference) - about -2/d far from the
     detector; multiply by a distance uncertainty (cm) for the fractional efficiency uncertainty
     it induces. */
    double intrinsicFactorDistanceSlope( double energy_keV, double face_dist_cm );

  private:
    struct Impl;
    std::unique_ptr<Impl> m_impl;
  };//class GeometryKernel

  /** Convenience over #GeometryKernel::intrinsicFactor for parallel vectors of energies (keV) and
   face distances (cm). */
  std::vector<double> farFieldIntrinsicFactors( const ceelo::GeometryDescriptor &geom,
                                                const std::vector<double> &energies_keV,
                                                const std::vector<double> &face_dist_cm,
                                                int n_rays = 2048 );

  /** Convenience over #GeometryKernel::intrinsicFactorDistanceSlope (per cm). */
  std::vector<double> farFieldIntrinsicFactorDistanceSlopes( const ceelo::GeometryDescriptor &geom,
                                                const std::vector<double> &energies_keV,
                                                const std::vector<double> &face_dist_cm,
                                                int n_rays = 2048 );

  /** The transfer anchor a fitted DRF should carry: the DRF's efficiency CURVE, densely sampled
   (24 log-spaced energies plus flanks either side of each crystal K-edge), converted to absolute
   efficiency at `ref_distance_cm` (or, when <= 0, at #GeometryKernel::farFieldDistanceCm) with the
   geometry kernel, together with the curve's full fractional covariance (a fitted equation's
   coefficient covariance propagated to the sample energies, or its node covariance) as
   `AnchorCurve::frac_cov` - so correlations between energies survive into the response - and the
   raw measured points, when the DRF has them, as provenance.

   Unlike #transferAnchorForDrf this never anchors on the raw points themselves: a smooth fitted
   curve is the better estimate of the efficiency between measured energies, and its covariance
   is the right uncertainty for it.  Reads the DRF's curve directly, so it is unaffected by any
   response the DRF may already carry.  `curve_derived` is true in the returned anchor.

   Throws std::runtime_error for an invalid or fixed-geometry DRF.
   */
  TransferAnchor curveAnchorWithCovarianceForDrf(
                      const std::shared_ptr<const DetectorPeakResponse> &drf,
                      const ceelo::GeometryDescriptor &geom,
                      const double ref_distance_cm );

  /** InterSpec measures every source-to-detector distance from the DETECTOR FACE - the endcap
   front, the surface a user can put a ruler against.  That is the only convention the user ever
   sees.  CeeLo's `GeometryDescriptor::reference_point` is a convention internal to the library that
   InterSpec never consults: every query position is formed HERE, face-referenced, and handed to the
   position-taking CeeLo API (`eps_fep_at`, `eps_total_at`, `make_quadrature`, the position forms of
   `frac_covariance`).  Nothing in InterSpec may call the distance-taking `eps_fep` / `eps_total` /
   `frac_covariance(energies, theta, phi, dist)` / `query_position` / `reference_point_position`,
   which would silently re-interpret the distance in whatever convention
   the descriptor happens to carry (a CrystalFace descriptor would put the source one endcap offset
   too close).  The flat-disk model lives in the same convention: `DetectorPeakResponse::efficiency`
   adds the detector setback to the face distance to reach the crystal.

   Returns the source position in CeeLo's crystal-face frame (cm; z = 0 at the crystal face, the
   source in front at negative z) for a source `dist_from_face_cm` from the detector face along the
   (theta, phi) direction, theta measured from the detector axis.
   */
  Eigen::Vector3d sourcePositionFromFace( const ceelo::GeometryDescriptor &gd,
                                          double theta_rad, double phi_rad,
                                          double dist_from_face_cm );

  /** Grounds `response` to `points` - CeeLo's level-1 k(E) fit,
   ceelo::ResponseGenerator::ground_to_points - where each point's `distance_cm` is an InterSpec
   distance, from the DETECTOR FACE.  ground_to_points evaluates any point that arrives without a
   `model_eff` through the descriptor's own reference point, which for a CrystalFace descriptor puts
   the source one endcap offset too close; so here every point's model efficiency is formed
   face-referenced (#sourcePositionFromFace), on the UNGROUNDED response (an existing grounding is
   cleared first - k(E) is a ratio to the ungrounded model).  Points whose model efficiency is zero
   (nothing reaches the crystal there) are dropped; throws std::runtime_error if none remain.  The
   one way InterSpec grounds a response.  Touches nothing but its arguments, so it may run on a
   worker thread.
   */
  void groundResponseToFacePoints( ceelo::DetectorResponse &response,
                                   std::vector<ceelo::GroundingPoint> points,
                                   const bool curve_derived,
                                   const ceelo::GroundingOptions &options = ceelo::GroundingOptions() );

  /** How InterSpec grounds a response to measured (peak-fit) efficiencies: the points' scatter beyond
   their counting and certificate uncertainties is estimated from the points themselves (REML, see
   ceelo::GroundingOptions), and kept within 0.25% - for a calibration with too few lines to show
   it, about what emission probabilities and peak areas carry for strong lines - and 2.5%, so a set
   still holding outliers is not weighted flat.
   */
  ceelo::GroundingOptions measuredPointGroundingOptions();

  /** The points of a detector characterization (Make Detector Response) as grounding points: those
   with a distance and an efficiency, each from the detector face, on its axis. */
  std::vector<ceelo::GroundingPoint> groundingPoints( const std::vector<MeasuredEffPoint> &points );

  /** THE far-field on-axis query InterSpec's intrinsic (solid-angle-free) views of a response use:
   DetectorPeakResponse::intrinsicEfficiencyEval, its no-geometry efficiencyFracCovariance, and
   setLegacyEfficiencyFromResponse all evaluate at this one position, so the stored curve, the
   live query and its covariance cannot come from different places.  The distance from the face is
   max(1000*a, 100 cm), `a` the transverse half-extent - well beyond every near-field term.
   */
  double farFieldDistanceCm( const ceelo::GeometryDescriptor &gd );
  Eigen::Vector3d farFieldSourcePosition( const ceelo::GeometryDescriptor &gd );

  /** The solid-angle fraction of the active crystal face's disk (#activeFaceRadius) at
   #farFieldDistanceCm: what a response's far-field absolute efficiency is divided by to give its
   intrinsic efficiency - the one definition intrinsicEfficiencyEval and
   setLegacyEfficiencyFromResponse share.
   */
  double farFieldActiveFaceSolidAngle( const ceelo::GeometryDescriptor &gd );

  /** Worker threads for a detector Monte Carlo run from the GUI: all but two cores with 8 or more,
   all but one with 2-7, so the session and the rest of the machine stay responsive.
   */
  unsigned monteCarloThreadCount();

  /** The energy range (keV, {low, high}) a detector Monte Carlo is generated over, so the response
   is modeled - not clamped - wherever it is likely to be asked:
   - low:  min(20 keV, 0.9 x the lowest calibration energy), but not below 10 keV;
   - high: max(3 MeV, 1.25 x the highest calibration energy, 1.1 x `spectrum_max_keV`), but not
           above 10 MeV.
   The bounds are those of the attenuation tables a response stores (ceelo::MuTable::sample).
   Non-positive and non-finite energies are ignored; a `spectrum_max_keV` <= 0 means no spectrum.
   */
  std::pair<double,double> monteCarloEnergyRange( const std::vector<double> &point_energies_keV,
                                                  const double spectrum_max_keV );

  /** Above this energy (keV) a Monte Carlo is coarse: only the on-axis energy backbone runs, at
   about 3 energies per e-fold and 1% per node, and the angular and near-field shapes are held
   from the highest shape energy at or below it (no precision measurement is expected up there).
   */
  constexpr double sm_monteCarloCoarseAboveKeV = 3000.0;

  /** Sets `opts` to generate over [e_min_keV, e_max_keV], keeping - whatever the range - the
   energy density the generator's default 35-3000 keV grids have (rather than spreading their
   fixed counts thinner):
   - the energy backbone at 8.76 energies per e-fold, up to #sm_monteCarloCoarseAboveKeV, and
     3 per e-fold (at 1% precision) above it; plus seven points from 0.3 to 5% above each crystal
     K-edge, where eta can change fast (e.g., behind a dead layer of the crystal's own material);
   - angular / near-field shape energies 1.744x apart up to #sm_monteCarloCoarseAboveKeV, plus one
     just above each crystal K-edge;
   - the total-efficiency curve's knots at their default spacing;
   - no Monte Carlo where under 1e-3 of the photons reach the crystal (the response holds there),
     the shape interpolation guarded at K-edges and where the kernel misses the physics, and
     tight edge flanks on the stored attenuation tables.
   Call it after the precision settings.  Throws on an invalid range.
   */
  void setMonteCarloEnergyGrid( ceelo::GenerationOptions &opts, const ceelo::GeometryDescriptor &gd,
                                const double e_min_keV, const double e_max_keV );

  /** The detector face (endcap front) in the crystal-face frame, (0, 0, -endcap_front_offset_cm):
   the point InterSpec's distances are measured to, and the point a source-side ray aims at.
   */
  Eigen::Vector3d detectorFacePosition( const ceelo::GeometryDescriptor &gd );

  /** Converts a distance CeeLo quotes from the crystal-face origin (`Provenance::min_distance_cm`,
   `EvalCommon::d_cm`, ...) into the on-axis distance from the detector face that InterSpec shows the
   user; clamped at zero.
   */
  double faceDistanceFromCrystalOrigin( const ceelo::GeometryDescriptor &gd, double d_crystal_cm );

  /** Maps the physical detector model parsed from an ANGLE file (see
   InterSpec/AngleOutxImport.h) onto a CeeLo geometry descriptor - used to seed
   the Make MC Response tool ("generic detector" import mode).

   Materials are resolved in three steps: an inline ANGLE definition is used
   directly (see #toCeeloMaterial - no `MaterialDB` needed); otherwise the name
   is mapped through ANGLE's 19 predefined materials onto a `MaterialDB` entry,
   with a chemical-formula fallback; anything still unresolved becomes a
   near-transparent spacer that preserves the layer's physical extent but not
   its attenuation, and a human-readable note is appended to `warnings`.  A thin
   implanted contact is folded into the dead layer; `contactPin` is dropped with a
   warning, plates behind the crystal (optical coupling, PMT window) become back
   plates directly behind it, and the PMT wall is dropped, each with a warning.  The crystal's front-edge bulletization and
   the core's rounded tip are carried through (`bullet_radius_cm` /
   `BoreHoleConfig::rounded_tip`), and dropped with a warning only when they
   violate a CeeLo geometry precondition (see #relaxGeometryFeatures).  The
   vacuum gap becomes a near-transparent spacer layer, so the crystal's recess
   behind the endcap is preserved.  Lengths in `contents` are PhysicalUnits and
   converted to cm here.  `reference_point` is set to EndcapFront (ANGLE's
   convention).

   Throws std::runtime_error when `contents.hasGeometry` is false, the crystal
   dimensions are non-positive, or the parts do not fit together (e.g., a bore
   wider than the crystal).
   */
  ceelo::GeometryDescriptor buildAngleGeometry( const AngleOutxContents &contents,
                                                std::vector<std::string> &warnings );

  /** Maps a `ceelo::GeometryProblem` onto the MakeMcResponseForDrf.xml message
   id ("dgi-err-...") that explains it to the user.

   Kept here rather than in CeeLo so the library stays free of InterSpec and Wt
   string resources; `ceelo::to_string()` is the developer-facing counterpart.
   */
  const char *geometryProblemMsgId( const ceelo::GeometryProblem problem );

  /** Drops the optional CeeLo crystal-shape features `gd` cannot legally carry
   - the front-edge fillet and/or the rounded bore tip - so `build_geometry()`
   and `configure_calculator()` cannot trip a (debug-only) precondition and
   trace garbage in a release build.  Each drop appends a note to `warnings`.

   Features are dropped, never clamped: a clamped fillet is a silently wrong
   number, whereas a dropped one is the sharp-edged approximation InterSpec
   shipped before the fillet was modeled at all.  The crystal, bore and dead
   layer are never modified - those are the file's primary content, and a
   descriptor still reporting problems() afterwards is a hard error for the
   caller.

   For IMPORTED geometry only.  User-entered geometry is validated in
   DetectorGeometryInput::toDescriptor(), which rejects rather than silently
   rewrites what was typed.
   */
  void relaxGeometryFeatures( ceelo::GeometryDescriptor &gd,
                              std::vector<std::string> &warnings );

  /** Builds a far-field-absolute seed DRF from an ANGLE file's measured
   reference efficiency points, pinned at `contents.referenceDistanceCm`.  The
   points are also attached as raw measured points, so #transferAnchorForDrf
   can anchor an EFFTRAN-style transfer directly on them.

   Throws std::runtime_error when fewer than two positive reference points are
   present, or the crystal diameter / reference distance are non-positive.
   */
  std::shared_ptr<DetectorPeakResponse> buildAngleSeedDrf(
                      const AngleOutxContents &contents );


  //=========================== GADRAS Detector.dat ===========================
  // A GADRAS `Detector.dat` describes the same thing an ANGLE file does - a
  //  physical detector - so it maps onto a CeeLo geometry the same way (see
  //  #buildAngleGeometry).  The differences are all in what GADRAS does NOT
  //  record: no bore geometry, attenuators given only as an effective atomic
  //  number plus an areal density, and (usually) no crystal material at all.

  /** Builds a `ceelo::MaterialSpec` from a GADRAS stoichiometric formula, e.g.
   "Bi4Ge3O12", "CsI", "Cd0.96Zn0.04Te", "C14[H2]12".

   The subscripts are ATOM COUNTS (fractional counts allowed; a missing count
   means 1), converted to mass fractions through the natural atomic masses
   (CeeLo's own weights above uranium, where the masses are conventions).
   `[H2]`-style isotope brackets are folded onto their element.

   Deliberately NOT `MaterialDB::materialFromChemicalFormula`, whose
   `Material::parseChemicalFormula` treats the subscripts as MASS FRACTIONS and
   requires an explicit count on every element - it would read "Bi4Ge3O12" as
   masses 4:3:12 and would throw outright on "CsI".

   Throws std::runtime_error on an unparseable formula, an unknown element, a
   non-positive density, or an element the Monte Carlo has no data for
   (Z > ceelo::kMaxZ).
   */
  ceelo::MaterialSpec materialFromGadrasFormula( const std::string &formula,
                                                 const double density_g_per_cm3,
                                                 const std::string &name );

  /** The crystal material for a GADRAS material-table name (e.g. "NaI", "BGO").

   Prefers the CeeLo built-ins - whose names match the GADRAS table spellings
   exactly - so the geometry form's crystal combo matches by `.name`; otherwise
   builds from the table's formula and density via #materialFromGadrasFormula.

   Throws std::runtime_error when the name is empty or not in the table.
   */
  ceelo::MaterialSpec gadrasCrystalMaterial( const std::string &gadras_material_name );

  /** The crystal materials a detector can be made of: the GADRAS material-table names that
   #gadrasCrystalMaterial can actually build, in table order.

   Driven by the table rather than hand-listed, so any crystal a `Detector.dat` can name is one the
   geometry form offers, and an imported descriptor matches an entry by name.
   */
  const std::vector<std::string> &crystalMaterialNames();

  /** The crystal a DRF's free text names - an entry of #crystalMaterialNames, or empty.

   A DRF seeded from a GADRAS `Detector.dat` records the crystal in its description ("GADRAS
   geometry, LaBr3; ..."), and shipped detectors carry it in their name ("LaBr 10%").  Matched on
   the table names, longest first, and only on whole tokens - so "Si" does not match inside
   "Since", and "LaBr3" wins over any shorter prefix.
   */
  std::string crystalNameFromText( const std::string &text );

  /** The crystal a DRF's own evidence implies - an entry of #crystalMaterialNames, or empty when
   nothing usable says.  Does not look at the DRF's free text for a crystal name (see
   #crystalNameFromText) or at its geometry.

   In order: a detector model named in its name/description (SpecUtils::DetectorType names); its
   own FWHM at 661 keV (below 5 keV is HPGe; above only vetoes an HPGe answer below); its recorded
   peak-fit detector type.  Never guesses among scintillators the evidence does not separate.
   */
  std::string crystalNameFromDrfEvidence( const DetectorPeakResponse &drf );

  /** The crystal a coarse detector class stands for - HPGe, LaBr3, CZT, or NaI for the low-resolution
   class - or empty for the classes that do not say (medium resolution, unknown).
   */
  std::string crystalNameForResolutionType( const PeakFitUtils::CoarseResolutionType type );

  /** A stand-in material for a GADRAS attenuator, which is specified only as an
   effective atomic number and an areal density (g/cm2) - never a composition or
   a thickness.

   CeeLo has no generic areal-density attenuator (`Geometry::add_attenuator`
   takes a real material plus thicknesses), so one is synthesized: the two
   elements bracketing `atomic_number`, mass-weighted so the mixture's mass
   attenuation coefficient interpolates between them, at the density
   `areal_density_g_cm2 / thickness_cm` that makes the layer's areal density
   come out exactly right.

   Mass-weighting is what makes this correct: a mixture's mu/rho is the
   mass-weighted sum of its components' mu/rho, which is the same quantity
   InterSpec's own `MassAttenuation::massAttenuationCoefficientFracAN`
   interpolates across atomic number.

   Throws std::runtime_error unless `areal_density_g_cm2` and `thickness_cm` are
   both positive and `atomic_number` is within [1,ceelo::kMaxZ].
   */
  ceelo::MaterialSpec genericAttenuatorMaterial( const double atomic_number,
                                                 const double areal_density_g_cm2,
                                                 const double thickness_cm );

  /** Maps a parsed GADRAS `Detector.dat` onto a CeeLo geometry descriptor - the
   counterpart of #buildAngleGeometry, and the basis of the "generic detector"
   import mode.

   The crystal material comes from `GadrasDetectorDat::materialName()`; when the
   file names none, a stand-in is used and noted in `warnings` rather than
   failing the import - the geometry form lets the user set it.

   The crystal shape and dimensions come from `GadrasDetectorDat::inferShape()`,
   the dead layer from param 51 (applied to the front AND sides - the file gives
   one thickness with no direction), and the inner/outer attenuators become
   synthesized generic layers (#genericAttenuatorMaterial) whose thicknesses
   divide the GADRAS setback in proportion to their areal densities, so that
   `endcap_front_offset_cm()` reproduces `setbackCm()` exactly and
   `reference_point` can be EndcapFront - GADRAS's own convention.

   Everything GADRAS cannot express is dropped with a note in `warnings`, never
   silently defaulted: the coaxial bore (absent from the format), the side
   shield when its per-face coverage is partial (CeeLo layers are concentric,
   with no azimuthal coverage), and the back shield (CeeLo models no attenuator
   behind the crystal).

   Throws std::runtime_error when the crystal dimensions are non-positive (e.g.
   the shipped "HPGe 40%", whose length is 0), the dead layer is thicker than the
   crystal, or the crystal material cannot be resolved.
   */
  ceelo::GeometryDescriptor buildGadrasGeometry( const GadrasDetectorDat &dat,
                                                 std::vector<std::string> &warnings );


  //====================== MC response -> legacy DRF curve =====================

  /** The radius, in cm, of the disk with the area of the ACTIVE crystal's front face: for a cylinder
   the crystal radius less the side dead layer; for a box the equal-area radius of its active face,
   `sqrt( (2*half_x - 2*side) * (2*half_y - 2*side) / pi )`.  Falls back to the un-thinned crystal
   when the dead layer would leave nothing, and to `transverse_half_extent()` when the descriptor
   gives no crystal dimensions.  A rounded (bulletized) front edge and a bore hole do not enter:
   they lower the intrinsic efficiency quoted against this disk, which is what they physically do.

   This is the disk every INTRINSIC efficiency of a geometry-modeled detector is quoted against -
   `DetectorPeakResponse::intrinsicEfficiencyEval`, a curve sampled from a response, and the
   diameter Make Detector Response records for a geometry it fits - so the "intrinsic" efficiency
   is per photon arriving at the detector face over the active crystal: the far-field full-energy
   efficiency divided by this disk's solid angle.  End-cap, gap, and dead-layer losses are in it.

   Deliberately NOT `ceelo::GeometryDescriptor::transverse_half_extent()`, whose own header
   says not to use it as a physical radius: it sums the side dead layer, every endcap layer
   and the collimator onto the crystal, and for a box it is the half-DIAGONAL.
   `transverse_half_extent()` remains the right scale for a far-field DISTANCE, which is
   about the whole object rather than the crystal.
   */
  double activeFaceRadius( const ceelo::GeometryDescriptor &descriptor );

  /** The distance, in cm, from the detector face to the ACTIVE crystal's front face: the attenuator
   shells' front thicknesses (`endcap_front_offset_cm()`) plus the front dead layer.  The setback
   that pairs with #activeFaceRadius.

   Not where a source is placed (`endcap_front_offset_cm()` is, correctly, since the dead layer is
   inside the crystal solid) - only what a flat-disk solid angle, or splitting an efficiency into
   "solid angle x intrinsic", measures distance to.
   */
  double activeFaceSetback( const ceelo::GeometryDescriptor &descriptor );

  /** Puts @p drf on its attached response's active crystal face (#activeFaceRadius,
   #activeFaceSetback), if it is not already: re-quotes the stored curves against that disk with
   DetectorPeakResponse::restateReferenceDisk, which leaves the response itself unchanged, and every
   far-field efficiency of an intrinsic curve (an absolute curve, and its total, stay exact at the
   distance it was measured at instead).  Called wherever a response is attached to a detector whose stated
   diameter came from somewhere else (a GADRAS Efficiency.csv, a diameter-only characterization, an
   import), so that one disk serves the response, the stored curve, and the flat-disk model.

   Setback differences under 0.02 mm (e.g. the 0.01 mm minimum layer a GADRAS geometry with no
   setback is given) are left alone.  Only for a far-field (intrinsic or absolute) DRF with a
   response attached; otherwise, or on any failure, does nothing.  Returns whether @p drf was
   changed (its hash then changes too).  Never throws.
   */
  bool restateOnActiveFace( DetectorPeakResponse &drf );


  /** Fills @p drf's ordinary (non-CeeLo) intrinsic efficiency curve by sampling
   @p response - the "backbone" efficiency points a Monte-Carlo characterization
   produces.

   Needed because a DRF built from geometry alone has no measured curve of its
   own: without this it carries the placeholder `setIntrinsicEfficiencyFormula("1.0")`
   and is not valid, serializable or exportable on its own, even though every
   #DetectorPeakResponse::EffEval query would have answered correctly through the
   attached response.

   Sampling reproduces `intrinsicEfficiencyEval`'s CeeLo branch exactly - on
   axis, at the response's own far field, divided by the same disk solid angle -
   so the curve and the CeeLo dispatch cannot disagree.  Points span the response's validated
   energy range: a log grid of @p num_points per 35 - 3000 keV, a pair 1e-4 either side of every
   material's K and L absorption edges so the interpolated curve never bridges one, and, where
   the curve through those misses the response by more than 0.2%, midpoints until it does not
   (at most 600 points).  The grid's and the edge points' MC sigma is carried into
   `EnergyEffPoint::efficiencyUncert` (the grid's thinned, should they exceed
   DetectorEfficiencyUncert::sm_maxCovarianceNodes).

   The detector diameter and setback (the active crystal face's - #activeFaceRadius,
   #activeFaceSetback), geometry type and
   energy range are taken from the response, so the flat-disk model places the crystal where the
   response does; @p drf's DRF-source is preserved across the call.

   The curve is the one modeled element's - the response's efficiency divided by its
   `efficiency_scale` - as a DRF's stored curves are (DetectorPeakResponse::efficiencyMultiple); so
   @p drf must carry the same multiple, which attaching @p response gives it.

   Throws std::runtime_error for a null response, or if fewer than two positive
   points can be sampled.

   TODO: the carried sigma is the response's total, so the DRF then "states" an uncertainty even
   when it was only assumed - see DetectorPeakResponse::statesOwnEfficiencyUncert.
   */
  void setLegacyEfficiencyFromResponse( DetectorPeakResponse &drf,
                      const std::shared_ptr<const ceelo::DetectorResponse> &response,
                      const size_t num_points = 48 );


  /** Whether @p resp carries a Monte-Carlo efficiency of its own (a full or quick-MC scan), and so
   is still a valid detector with its grounding removed.  A curve transfer (which includes an
   imported grid) builds its efficiency *from* the anchor curve, so there is nothing under it.
   */
  bool responseHasMcBackbone( const ceelo::DetectorResponse &resp );


  /** A deep copy of @p resp with its grounding (the k(E) that pins it to measured or curve-derived
   points) removed, so it answers with the bare Monte-Carlo efficiency.  The model-transfer, floor
   and per-node sigma terms are kept: they describe the Monte Carlo's own uncertainty.

   Only meaningful for a response with #responseHasMcBackbone.  Throws on a copy failure.
   */
  std::shared_ptr<const ceelo::DetectorResponse> withoutGrounding( const ceelo::DetectorResponse &resp );


  /** Whether @p resp is a Monte-Carlo characterization made before its total efficiency carried a
   near-field table (generated before 2026-10-02): it has the FEP near-field table, a characterized
   total, and no near-field total, so close in its total efficiency is the far-field value carried
   inward - low by a few percent at contact (2.6-5.5% at 0.5 cm for a coaxial HPGe), which
   under-states cascade summing-out there.  #withNearFieldTotal adds the table.
   */
  bool needsNearFieldTotal( const ceelo::DetectorResponse &resp );

  /** A copy of @p resp with the near-field total-efficiency table added
   (ceelo::ResponseGenerator::add_near_field_total - a few minutes of Monte Carlo; its precision,
   cancel flag and progress callbacks come from @p options).  Everything else, grounding included,
   is kept.  Throws ceelo::GenerationCancelled when cancelled, std::runtime_error if
   #needsNearFieldTotal is false or the copy fails.
   */
  std::shared_ptr<ceelo::DetectorResponse> withNearFieldTotal( const ceelo::DetectorResponse &resp,
                                                               const ceelo::GenerationOptions &options );


  /** What a use of a detector asks of its Monte-Carlo characterization - see #assessMcForUse. */
  struct McUseNeeds
  {
    /** Total (any-deposit) efficiency is used: cascade summing. */
    bool total_efficiency = false;

    /** The nearest a source comes to the detector face (PhysicalUnits); negative when there is no
     source, or it is not known. */
    double nearest_distance = -1.0;

    /** A source reaches beside or behind the plane of the detector face. */
    bool beside_or_behind = false;

    /** Combines two uses of the same detector (e.g. the Activity/Shielding fit and the reference
     lines' cascade sums): what either needs. */
    void merge( const McUseNeeds &other );
  };//struct McUseNeeds

  /** Where a detector's Monte-Carlo characterization falls short of a use, in the order
   #assessMcForUse checks: the first needs a new characterization, the last only an addition. */
  enum class McShortfall : int
  {
    None,              ///< it covers the use, or there is nothing a Monte-Carlo run can add
    NoBackCoverage,    ///< a source beside or behind the detector, and no side & back coverage
    NoTotal,           ///< total efficiency used, and none characterized (nor a total curve)
    NoNearField,       ///< close in, and a far-field-only or transfer response (no near-field tables)
    NoResponse,        ///< a modelled geometry but no Monte-Carlo response, and a use that needs one
    NoNearFieldTotal   ///< close in with total efficiency, and no near-field total (#needsNearFieldTotal)
  };//enum class McShortfall

  /** The verdict of #assessMcForUse, with what the Monte-Carlo run that covers the use needs. */
  struct McAssessment
  {
    McShortfall shortfall = McShortfall::None;

    /** For NoNearFieldTotal: add the table (#withNearFieldTotal, minutes) - nothing else changes.
     For an imported efficiency grid's NoTotal: generate its total (the grid is kept).
     Otherwise a full Monte-Carlo characterization of the detector's geometry, with: */
    bool contact_profile = false;   ///< the contact profile (a source within ~quarter a radius, or the response has it)
    bool back_coverage = false;     ///< side & back coverage
  };//struct McAssessment

  /** Whether @p drf's Monte-Carlo characterization covers @p use, and if not, the run that would.
   Only for a detector CeeLo models - an attached response, or a stated geometry that is switched
   on; a fixed-geometry or flat-disk detector gets McShortfall::None (no run can help it).  An
   imported efficiency grid is the detector's measured characterization, so only its total is ever
   offered.  "Close in" is within about two crystal radii of the face for the near-field tables, and
   one radius for the near-field total (where each moves cascade summing by of order a percent).
   */
  McAssessment assessMcForUse( const DetectorPeakResponse &drf, const McUseNeeds &use );

  /** One English sentence on @p shortfall and its fix, for fit warnings and logs (empty for None). */
  std::string mcShortfallDescription( const McShortfall shortfall );


  /** A copy of @p drf whose ordinary efficiency curve reproduces the attached Monte-Carlo
   response's ABSOLUTE full-energy efficiency for an on-axis point source at @p distance -
   a "flat-disk equivalent" of the detector, valid at that one position.

   Why: `DetectorPeakResponse::efficiency` dispatches to the response, and a Monte-Carlo
   query traces an aperture quadrature - ~1.7 ms, versus ~1 us for a curve interpolation.
   A caller sweeping many energies at one fixed source position (an MDA profile scan, a
   nuclide-ID candidate sweep, a CAM efficiency export) pays that per call.  This samples
   the response ONCE - a single traced quadrature shared across the whole energy grid - and
   quotes the result against the flat-disk solid angle at @p distance, so that afterwards
   `snapshot->efficiency( energy, distance )` gives the Monte-Carlo answer through plain
   Akima interpolation.  Worth it above roughly 80 evaluations at one position.

   Returns @p drf ITSELF - not a copy - when there is nothing to snapshot: no attached
   response, a fixed-geometry DRF (distance is meaningless), an invalid DRF, or a
   non-positive @p distance.  So a call site needs no branch and no special case.

   Three things to know before using one:

    - It is valid at @p distance only.  Evaluating it at another distance silently
      re-extrapolates by the flat-disk solid-angle ratio, i.e. reintroduces exactly the
      approximation this exists to avoid.  The distance is recorded on the returned object
      (`DetectorPeakResponse::flatDiskSnapshotDistance`) and `efficiency` asserts on the
      mismatch under PERFORM_DEVELOPER_CHECKS.
    - It launders the response's provenance flag.  A snapshot reports EffFlag::Ok where the
      response would have said NearFieldUnmodeled or OutOfRangeClamped, because a curve has
      nowhere to carry a flag.  A snapshot is a substitute for `efficiency()`, which returns
      a bare double and drops flags anyway - never use one where an `EffEval`'s flag is
      consumed (the Act/Shield fit, `peakDrfEffFlags`, `responseAngleSeriesJSON`).
    - It is a transient.  It has its own hash and is NOT the user's detector: never store
      one in a SpecMeas, hand it to a setter, or let it reach the "Previous" DRF database.
      Its name is suffixed so one that escapes is recognizable.
    - TODO: its curve carries the response's total sigma, so `statesOwnEfficiencyUncert()` is
      true on it even when the original DRF states none - classify on the original.

   Interpolation between the sampled points makes it an approximation to the response, to
   0.2% - the same adaptive sampling, edge flanking and per-point Monte-Carlo sigma that
   #setLegacyEfficiencyFromResponse uses.  Throws nothing: any failure to sample returns
   @p drf unchanged, since every caller's fallback is simply the slower exact path.
   */
  std::shared_ptr<const DetectorPeakResponse> flatDiskSnapshotAt(
                      const std::shared_ptr<const DetectorPeakResponse> &drf,
                      const double distance,
                      const size_t num_points = 48 );

  /** The canonical text for a generic attenuator - one specified only by an
   effective atomic number and an areal density, as GADRAS does.  Used as the
   material name in a #genericAttenuatorMaterial and shown in the geometry
   form's layer rows, where it reads as an editable value rather than a material
   name nothing can resolve.
   */
  std::string genericAttenuatorName( const double atomic_number,
                                     const double areal_density_g_cm2 );

  /** Reads #genericAttenuatorName back.  The areal density may also be in mg/cm2 or kg/m2, and is
   in g/cm2 if no unit is given.  Returns false (leaving the outputs untouched) when @p text is not
   in that form - including when it has any other unit - so a caller can fall through to
   resolving it as an ordinary material name.
   */
  bool parseGenericAttenuatorName( const std::string &text, double &atomic_number,
                                   double &areal_density_g_cm2 );

  /** Whether a layer-material text means "nothing there": empty, or one of the
   spellings of a vacuum gap ("void", "vacuum", "galactic", "galactic vacuum",
   "none"), compared trimmed and case-insensitively.  The geometry form treats
   such a layer as a gap that keeps its thickness.
   */
  bool isVacuumMaterialName( const std::string &name );

  /** The near-transparent spacer that stands in for a vacuum gap (rho ~ 1e-25
   g/cm3, single H): preserves a layer's physical extent - and so the crystal
   recess - while attenuating ~nothing.  MaterialDB-independent; the same
   spacer the ANGLE import uses for cryostat gaps.  Named "vacuum", which
   #isVacuumMaterialName recognizes, so it round-trips through the geometry form.
   */
  ceelo::MaterialSpec vacuumMaterialSpec();
}//namespace CeeLoUtils

#endif //CeeLoUtils_h
