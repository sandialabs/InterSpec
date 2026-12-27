#ifndef RelActCalcAuto_h
#define RelActCalcAuto_h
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

#include <set>
#include <map>
#include <array>
#include <atomic>
#include <chrono>
#include <cstdint>
#include <limits>
#include <string>
#include <memory>
#include <vector>
#include <ostream>
#include <variant>
#include <optional>
#include <functional>

#include "InterSpec/PeakDef.h" //for PeakContinuum::OffsetType and PeakDef::SkewType
#include "InterSpec/RelActCalc.h"
#include "InterSpec/DetectorPeakResponse.h"

namespace PeakFitUtils{ enum class CoarseResolutionType : int; }

/** When 1, ROI channel bounds (`first_channel` / `last_channel`) inside
    `RelActAutoCostFcn::peaks_for_energy_range_imp` are computed once
    from the spectrum's native energy calibration and do NOT drift as
    fit parameters change. Peak means still shift with the energy-cal
    parameters — just the integration window stays put. This removes
    the 1-channel discrete slide that otherwise occurs at sub-ppm
    EneOffset steps when the adjusted energy crosses a 0.5-fractional
    channel threshold; those slides produce O(1) cost jumps (one
    boundary-channel residual enters/leaves the sum) and break the LM
    solver's trust-region model.

    Set to 0 to restore the legacy behavior (bounds recomputed from
    `apply_energy_cal_adjustment`-shifted energies every eval) for A/B
    comparison while this change is being validated.

    The `#define` lives in the public header so any future code that
    ends up depending on the bound-drift semantics sees a consistent
    value across TUs. At the moment only `src/RelActCalcAuto.cpp` acts
    on it.
 */
#ifndef ROI_CHANNELS_DEFINED_BY_INITIAL_ENERGY_CAL
#define ROI_CHANNELS_DEFINED_BY_INITIAL_ENERGY_CAL 1
#endif

// Forward declarations
struct PeakFitDetPrefs;
struct Material;
class MaterialDB;

namespace rapidxml
{
  template<class Ch> class xml_node;
}

namespace SpecUtils
{
  class Measurement;
  struct EnergyCalibration;
}//namespace SpecUtils

namespace SandiaDecay
{
  struct Nuclide;
}

namespace RelActCalc
{
  enum class PuCorrMethod : int;
  enum class RelEffEqnForm : int;
  struct PhysicalModelShieldInput;
  template<typename T> struct Pu242ByCorrelationOutput;
}//namespace RelActCalc

namespace RelActCalcAutoImp
{
  struct RelActAutoCostFcn;
  struct ProfileConditionalHost;
}

/*
 Further things to consider:
 - For the relative efficiency chart, currently all markers for peaks info fall exactly on the
    RelEff line. What we should do is, after finding the solution, cluster the peaks together
    (similar to Act/Shield fit), and then make a template for each clustered peak (sum all peaks into
    a channel count array, with separate array for each clustered peak), with some threshold (like
    99% detection threshold) that if the clustered peaks area is less than, it just gets subtracted
    from the data, unless its the only peak for that ROI.
    Then fit the templates to data, and use the fit values to make the markers on the RelEff plot.
    I think the plotting JS can handle showing info for multiple nuclides in a single plots
    mouse-over.  We will need to create new variable that is analogous to
    #RelActAutoSolution::m_fit_peaks, but maps multiple source nuclides to a single peak.
 - Sum peaks - not totally sure how to handle - can there just be one parameter that controls
    strength of peak random summing, and then another for cascade?  For cascades we dont have
    gamma-x-ray coincidences (or is it the case we can just assume constant fraction between any
    gamma and any nuclide?), so we might need two parameters, one for gamams, one for gamma-neutrons
    and I guess maybe xray-xray?
 */

namespace RelActCalcAuto
{

int run_test();

#if( PERFORM_DEVELOPER_CHECKS )
/** For tests: how many Jacobian passes restricted to branching-ratio parameters (see
 `Options::additional_br_uncert`) the developer checks have compared with a complete pass, and how many of those
 differed, in this process so far. */
std::pair<size_t,size_t> restricted_br_pass_check_counts();
#endif

/** A typdef for passing either Nuclide, Element, or Reaction to functions.
 
 Note that it also includes using a monostate, because we would like to semi-enforse that if a pointer is
 used, then it is valid; if we didnt include the monostate, then default construction of the variant would
 use a nullptr for the first pointer type.
*/
typedef std::variant<std::monostate,const SandiaDecay::Nuclide *, const SandiaDecay::Element *, const ReactionGamma::Reaction *> SrcVariant;

/** Returns the #SandiaDecay::Nuclide from the #SrcVariant, returning nullptr if not a #SandiaDecay::Nuclide. */
const SandiaDecay::Nuclide *nuclide( const SrcVariant &src );

/** Returns the #SandiaDecay::Element from the #SrcVariant, returning nullptr if not a #SandiaDecay::Element. */
const SandiaDecay::Element *element( const SrcVariant &src );

/** Returns the #ReactionGamma::Reaction from the #SrcVariant, returning nullptr if not a #ReactionGamma::Reaction. */
const ReactionGamma::Reaction *reaction( const SrcVariant &src );

/** Returns true if the pointer in the #SrcVariant is a nullptr. */
bool is_null( const SrcVariant &src );

/** Returns a string name for the #SrcVariant. 
   Either SandiaDecay::Nuclide::symbol, SandiaDecay::Element::symbol, or ReactionGamma::Reaction::name(). 
   
   Throws exception if monostate applicable pointer is nullptr.
*/
std::string to_name( const SrcVariant &src );

/** Returns a #SrcVariant from a string name.
 * 
   If a Nuclide, Element, or Reaction can not be found for name, return monostate.
*/
SrcVariant source_from_string( const std::string &name );


/** How far a (non-`Fixed`) ROI extends past the gamma line that bounds it on one side.

 The ROI edge is placed where only `tail_fraction` of that line's peak area (including any skew
 tail) lies beyond it, plus a continuum-only `sideband_fwhm` (in units of the FWHM at the line),
 so the same specification gives appropriate ROIs for any detector resolution.
 */
struct RoiEdge
{
  /** Fraction of the bounding line's peak area allowed to lie outside the ROI on this side. */
  double tail_fraction = 1.0E-3;

  /** Continuum margin beyond the coverage limit, in FWHM at the bounding line's energy. */
  double sideband_fwhm = 1.0;

  bool operator==( const RoiEdge &rhs ) const;
  bool operator!=( const RoiEdge &rhs ) const { return !(*this == rhs); }
};//struct RoiEdge


/** How far a (non-`Fixed`) ROI extends below (if `lower`), or above, its bounding gamma line, unless
 the ROI overrides it (see `RoiRange::lower_edge` / `RoiRange::upper_edge`); depends on the detector
 type, e.g., CZT covers less of the peak below the line, where its long tail is.
 */
RoiEdge default_roi_edge( const PeakFitUtils::CoarseResolutionType det_type, const bool lower );


/** Struct to specify an energy range to consider for doing relative-efficiency/activity calc.

 The ROI actually fit is derived from this specification by `RelActCalcAutoRoi::resolve(...)`; see
 #RangeLimitsType for how the energies are interpreted.
 */
struct RoiRange
{
  double lower_energy = -1.0;
  double upper_energy = -1.0;

  /** The continuum type to use, or if #auto_continuum is true, the type to start from. */
  PeakContinuum::OffsetType continuum_type = PeakContinuum::OffsetType::Quadratic;

  /** If true, after an initial fit the continuum type is chosen from a set of candidates (starting
   from #continuum_type) by how well each describes the data with the model peaks held fixed.
   */
  bool auto_continuum = false;

  /** Specifies how the energy range limits should be interpreted during fitting.

   This controls whether the ROI boundaries are strictly enforced, or derived from the gamma lines
   to be fit and the detector's peak shape.
   */
  enum class RangeLimitsType : int
  {
    /** The lower and upper energies are strictly enforced - the ROI will not be
     adjusted or broken up based on peak locations.
     */
    Fixed = 0,

    /** Deprecated - use #LineAnchored or #CanBeBrokenUp.

     Treated like #CanBeBrokenUp, except the ROIs made around the significant lines are not
     limited to the lower and upper energies.
     */
    CanExpandForFwhm = 1,

    /** The ROI can be broken up into multiple smaller ROIs based on expected significant peaks.

     Each significant gamma line within the lower and upper energy gets a window extending past it
     the same way as a #LineAnchored ROI (overlapping windows are handled as described for
     `RelActCalcAutoRoi::resolve(...)`), limited to the lower and upper energies.  For the first
     fit, the lines at peaks found in the spectrum are significant (or every line, if none are);
     the ROIs are then re-made around the lines that fit predicts to be statistically significant,
     and the problem re-fit.
     */
    CanBeBrokenUp = 2,

    /** The lower and upper energies are the energies of the lowest and highest gamma lines the ROI
     is to include (they may be equal, for a single line), and the ROI extends past each of these
     lines according to #lower_edge / #upper_edge (see #RoiEdge), using the detector's peak shape.
     */
    LineAnchored = 3
  };//enum class RangeLimitsType

  /** Specifies how the ROI limits should be interpreted. */
  RangeLimitsType range_limits_type = RangeLimitsType::CanBeBrokenUp;

  /** Per-ROI overrides of the #RoiEdge values; an unset value uses `default_roi_edge(...)` for the
   detector type.  Not used for #RangeLimitsType::Fixed ROIs.
   */
  struct EdgeOverride
  {
    std::optional<double> tail_fraction;
    std::optional<double> sideband_fwhm;

    bool empty() const { return !tail_fraction.has_value() && !sideband_fwhm.has_value(); }
    RoiEdge apply_to( RoiEdge defaults ) const;
    bool operator==( const EdgeOverride &rhs ) const;
    bool operator!=( const EdgeOverride &rhs ) const { return !(*this == rhs); }
  };//struct EdgeOverride

  EdgeOverride lower_edge, upper_edge;

  /** Returns string representation of the RangeLimitsType.
   String returned is a static string, so do not delete it.
   */
  static const char *to_str( const RangeLimitsType type );

  /** Converts from the string representation of RangeLimitsType to enumerated value.

   Throws exception if invalid string (i.e., any string not returned by to_str(RangeLimitsType) ).
   */
  static RangeLimitsType range_limits_type_from_str( const char *str );

  /** Version 1 (from 0): adds #auto_continuum, #RangeLimitsType::LineAnchored, and the edge
   overrides.  Version 0 is still written when none of these are used, along with the legacy
   `<ForceFullRange>` and `<AllowExpandForPeakWidth>` elements, so older builds can read it.
   */
  static const int sm_xmlSerializationVersion = 1;
  void toXml( ::rapidxml::xml_node<char> *parent ) const;
  void fromXml( const ::rapidxml::xml_node<char> *parent );

  /** Whether any of the version 1 features are used; edge overrides do not count for a `Fixed` ROI,
   which does not use them (and does not write them to XML). */
  bool uses_v1_features() const;

  bool operator==( const RoiRange &rhs ) const;
  bool operator!=( const RoiRange &rhs ) const;

#if( PERFORM_DEVELOPER_CHECKS )
  static void equalEnough( const RoiRange &lhs, const RoiRange &rhs );
#endif
};//struct RoiRange


/** How one of the ROIs actually fit (see `RelActAutoSolution::m_final_roi_ranges`) was derived
 from the input `Options::rois`.
 */
struct RoiResolutionInfo
{
  /** Indices into the input `Options::rois` this ROI came from; more than one if ROIs were merged. */
  std::vector<size_t> input_roi_indices;

  /** The lowest and highest gamma line (or floating peak) energies the ROI was sized around.
   NaN for a ROI that came from an input `Fixed` ROI (which is used as given).
   */
  double lower_anchor_energy = std::numeric_limits<double>::quiet_NaN();
  double upper_anchor_energy = std::numeric_limits<double>::quiet_NaN();

  /** Whether the ROI's continuum type is chosen automatically (`RoiRange::auto_continuum`). */
  bool auto_continuum = false;

  bool operator==( const RoiResolutionInfo &rhs ) const;
  bool operator!=( const RoiResolutionInfo &rhs ) const { return !(*this == rhs); }
};//struct RoiResolutionInfo


/** Struct to specify a nuclide to use for doing relative-efficiency/activity calc.
 
 TODO: min/max rel act to be a constraint
 */
struct NucInputInfo
{
  SrcVariant source;
  
  /** Age in units of PhysicalUnits (i.e., 1.0 == second), for the nuclide.
   
   If the age is being fit, this will be used as the initial age to start with.
   
   Must not be negative if this is a nuclide, but must be zero or negative for element or reaction.
   */
  double age = -1.0;
  
  /** If nuclide age should be fit.  Must be false for x-ray or reaction. */
  bool fit_age = false;

  /** Minimum age to fit; if specified, must be zero or greater. 
   
   In units of PhysicalUnits (i.e., 1.0 == second).
   
   May not be specified if `fit_age` is false, or a x-ray or reaction.
  */
  std::optional<double> fit_age_min;
  
  /** Maximum age to fit; if specified, must be greater than #fit_age_min (if specified). 
  
   In units of PhysicalUnits (i.e., 1.0 == second).

   May not be specified if `fit_age` is false, or a x-ray or reaction.
  */
  std::optional<double> fit_age_max;

  /** Minimum relative activity to fit; if specified, must be zero or greater. 
   
   May not be specified if this nuclide is subject to a ActRatioConstraint (as the controlled nuclide).

   Setting #min_rel_act equal to #max_rel_act will cause the fit to be constrained to that value (
   and if #starting_rel_act is set, it must be exactly equal to that value).
  */
  std::optional<double> min_rel_act;
  
  /** Maximum relative activity to fit; if specified, must be greater than #min_rel_act (if specified). 
   
   May not be specified if this nuclide is subject to a ActRatioConstraint (as the controlled nuclide).

   Setting #min_rel_act equal to #max_rel_act will cause the fit to be constrained to that value (
   and if #starting_rel_act is set, it must be exactly equal to that value).
  */
  std::optional<double> max_rel_act;

  /** Starting relative activity; if specified, must be zero or greater. 
   
   May not be specified if this nuclide is subject to a ActRatioConstraint (as the controlled nuclide).
  */
  std::optional<double> starting_rel_act;

  /** Energy corresponding to SandiaDecay::EnergyRatePair::energy, or equivalent for x-ray or reactions. */
  std::vector<double> gammas_to_exclude;
  
  /** CSS color string (e.g. "rgb(255,0,0)") for this source's peaks.
   
   Must be set for relative efficiency chart data points to render correctly: RelActCalcAuto uses
   this to set PeakDef::lineColor() on the internally-fit free-amplitude peaks stored in
   RelActAutoSolution::m_obs_eff_for_each_curve, and RelEffChart::jsonForData() uses those peak
   colors to populate the relActsColors map — without which src_counts comes out zero and data
   points are silently skipped.
   **/
  std::string peak_color_css;

  /** Request a profile-likelihood interval for this nuclide's reported within-element mass
   fraction, even when the local covariance appears well conditioned.  Kept at the tail of this
   aggregate so legacy aggregate initializers preserve their field mapping. */
  bool force_profile_mass_fraction = false;
  
  const std::string name() const;

  bool operator==( const NucInputInfo &rhs ) const;

  /** v1 adds the optional `<ForceMassFractionProfile>` post-fit inference request. */
  static const int sm_xmlSerializationVersion = 1;
  void toXml( ::rapidxml::xml_node<char> *parent ) const;
  void fromXml( const ::rapidxml::xml_node<char> *parent );

#if( PERFORM_DEVELOPER_CHECKS )
  static void equalEnough( const NucInputInfo &lhs, const NucInputInfo &rhs );
#endif
};//struct NucInputInfo


/** A peak at a specific energy, that has a free-floating amplitude, and may also have a floating
 FWHM.
 */
struct FloatingPeak
{
  /** Whether #FloatingPeak::energy represents a known true gamma energy, or an energy observed
   in the spectrum.

   When energy calibration is being fit, this determines whether the energy cal correction is
   applied to this peak's mean during fitting:
   - Known: the energy is a true gamma energy (e.g., 511 keV annihilation); the fitting will
     apply energy cal adjustment to convert from true energy to observed position, the same
     as for source gamma peaks.
   - ObservedInSpectrum: the energy was read from the spectrum (e.g., a bystander peak from a
     prior peak fit); it is already in the spectrum's calibration and no correction is applied.

   Only has an effect when the energy calibration is being fit for as well.
   */
  enum class EnergyType : int
  {
    /** Energy is a known true gamma energy. Energy cal correction will be applied during fitting. */
    Known = 0,
    /** Energy was observed in the spectrum. No energy cal correction is applied during fitting. */
    ObservedInSpectrum = 1
  };//enum class EnergyType

  /** Energy (in keV) of the peak.

   The interpretation of this value depends on #energy_origin:
   - If #EnergyType::Known, this is the true gamma energy, and the fitting process will apply
     energy calibration adjustment (same as source gamma peaks).
   - If #EnergyType::ObservedInSpectrum, this is the observed position in the spectrum's
     original energy calibration, and no energy cal correction is applied during fitting.
   */
  double energy = -1.0;

  /** If true, the FWHM of the peak will be allowed to freely vary from 0.25 to 4.0 times (both
   numbers arbitrarily chosen) the FWHM that would be predicted by the functional FWHM
   for the energy.
   */
  bool release_fwhm = false;

  /** Whether #energy represents a known true gamma energy or an observed spectrum position.

   Only has an effect when the energy calibration is being fit for as well.

   @sa EnergyType
   */
  EnergyType energy_origin = EnergyType::Known;
  
  // TODO: should maybe have a max-width in FloatingPeak
  
  static const int sm_xmlSerializationVersion = 0;
  void toXml( ::rapidxml::xml_node<char> *parent ) const;
  void fromXml( const ::rapidxml::xml_node<char> *parent );

  bool operator==( const FloatingPeak &rhs ) const;
  bool operator!=( const FloatingPeak &rhs ) const;

#if( PERFORM_DEVELOPER_CHECKS )
  static void equalEnough( const FloatingPeak &lhs, const FloatingPeak &rhs );
#endif
};//struct FloatingPeak


/** The FWHM functional form to use.
 
 See #DetectorPeakResponse::ResolutionFnctForm for details.
 
 
 See #DetectorPeakResponse::Polynomial for details
 
 FWHM = sqrt( Sum_i{A_i*pow(x/1000,i)} );
 */
enum class FwhmForm : int
{
  /** See #DetectorPeakResponse::peakResolutionFWHM implementation for details.
   Will use three parameters to fit FWHM as a function of energy.
   */
  Gadras,
  
  /** The equation `FWHM = sqrt( A_0 + A_1*Energy + A_2/Energy )`.
   This is what FRAM uses.
   */
  SqrtEnergyPlusInverse,
  
  /** The equation `FWHM = A_0 + A_1*sqrt(Energy)`
   This is what some commercial applications use - but should probably only be used for cases of interfacing to the.
   */
  ConstantPlusSqrtEnergy,
  
  /** The linear polynomial: e.g. FWHM = sqrt(A_0 + A_1*1*0.001*Energy)
   The "2" refers to how many parameters are being fit
   */
  Polynomial_2,
  
  /** The quadratic polynomial: e.g. FWHM = sqrt(A_0 + A_1*0.001*Energy + A_2*0.000001*Energy*Energy */
  Polynomial_3,
  Polynomial_4,
  Polynomial_5,
  Polynomial_6,
  
  /** Berstein polynomial with 2 coefficients (order 1) */
  Berstein_2,
  
  /** Berstein polynomial with 3 coefficients (order 2) */
  Berstein_3,
  
  /** Berstein polynomial with 4 coefficients (order 3) */
  Berstein_4,
  
  /** Berstein polynomial with 5 coefficients (order 4) */
  Berstein_5,
  
  /** Berstein polynomial with 6 coefficients (order 5) */
  Berstein_6,

  /** An electronic-noise floor added in quadrature to a power law whose log-log slope may vary
   across the fitted range:

     `FWHM(E)^2 = w0^2 + (w1 * (E/661 keV)^s(E))^2`,

   where the slope `s` of `ln(w1 * (E/661)^s)` against `ln(E)` varies linearly in `ln(E)` from
   `s_lo` at the lower end of the fitted energy range to `s_hi` at its upper end, and is held at
   those end values beyond it.  Parameters: `{w0, w1, s_lo, s_hi, lower_energy, upper_energy}`
   (keV), the last two constant.

   With `w0 >= 0` and both slopes `>= 0` the curve is positive and never decreases with energy,
   by construction, so its bounds are physical statements rather than envelopes on coefficients:
   the noise floor, the width at 661 keV within the detector class's range, and slopes in
   [0, 1.5].  Fit to the resolution curves of 35 GADRAS detector models (HPGe, NaI, LaBr3, CZT) it
   was within 1.6 % (median worst case; 0.5 % median RMS), against 3.9 % for Berstein_4, which came
   out non-monotone on 8 of them.
   */
  NoisePlusCurvedPower,

  /** Do not fit the FWHM equation - use the FWHM from the detector efficiency function.
   
   #Options::fwhm_estimation_method must be set to FwhmEstimationMethod::FixedToDetectorEfficiency,
   and you must provide a DetectorPeakResponse, with FWHM information, to `RelActCalcAuto::solve(...)`.
  */
  NotApplicable
};//enum FwhmForm


/** Returns string representation of the #FwhmForm.
 String returned is a static string, so do not delete it.
 */
const char *to_str( const FwhmForm form );

/** Converts from the string representation of #FwhmForm to enumerated value.
 
 Throws exception if invalid string (i.e., any string not returned by #to_str(FwhmForm) ).
 */
FwhmForm fwhm_form_from_str( const char *str );


/** How the FWHM of peaks should be determined.
 
 We could add in ability to specify parameters and the ranges they can vary over, but for now
 we'll keep it simple - it isnt clear complicating things will actually be useful to users.
 */
enum class FwhmEstimationMethod : int
{
  /** Will use the FWHM of the DetectorPeakResponse, if available, or if not will fit the
   peaks in the spectrum, and use the derived FWHM to start with, refining it in the non-linear
   fit for the relative activities.
   */
  StartFromDetEffOrPeaksInSpectrum,

  /** Use the FWHM equation fit from all peaks in the spectrum, 
    but further refine this during the non-linear fit for the relative activities. 
  */
  StartingFromAllPeaksInSpectrum,
  
  /** Use the FWHM equation fit from all peaks in the spectrum, 
    and do not further refine this during the non-linear fit for the relative activities. 
   */
  FixedToAllPeaksInSpectrum,

  /** Use the detector efficiency function to estimate the FWHM,
    but further refine this during the non-linear fit for the relative activities. 

    Will throw exception if detector efficiency function does not have a FWHM
   */
  StartingFromDetectorEfficiency,
  
  /** Use the detector efficiency function to estimate the FWHM,
    and do not further refine this during the non-linear fit for the relative activities. 

    Options::fwhm_form
   */
  FixedToDetectorEfficiency
};//enum FwhmEstimationMethod


/** Returns string representation of the #FwhmEstimationMethod.
 String returned is a static string, so do not delete it.
 */
const char *to_str( const FwhmEstimationMethod form );


/** Converts from the string representation of #FwhmEstimationMethod to enumerated value.
 
 Throws exception if invalid string (i.e., any string not returned by #to_str(FwhmEstimationMethod) ).
 */
FwhmEstimationMethod fwhm_estimation_method_from_str( const char *str );


/** Type of energy calibration fitting to perform.

 Controls whether and how energy calibration is adjusted during the fit.
 */
enum class EnergyCalFitType : int
{
  /** Do not fit any energy calibration corrections. */
  NoFit,

  /** Fit linear energy calibration corrections (offset and gain adjustments). */
  LinearFit,

  /** Fit non-linear energy calibration corrections using deviation pairs.

   Requires at least 3 ROIs; if less than 3 ROIs, will use linear fit instead.
   Each ROI gets an anchor point at its largest peak (or midpoint 
   if no peaks).  The first and last ROIs have their deviation offsets fixed to zero.  Middle
   ROIs have their deviation offsets fitted.  The deviation pairs are interpolated using a
   cubic spline to provide smooth energy corrections.
   */
  NonLinearFit
};//enum class EnergyCalFitType


/** Returns string representation of the #EnergyCalFitType.
 String returned is a static string, so do not delete it.
 */
const char *to_str( const EnergyCalFitType type );


/** Converts from the string representation of #EnergyCalFitType to enumerated value.

 Throws exception if invalid string (i.e., any string not returned by #to_str(EnergyCalFitType) ).
 */
EnergyCalFitType energy_cal_fit_type_from_str( const char *str );


size_t num_parameters( const FwhmForm eqn_form );

/** The FWHM (keV) at `energy` (keV) for the given form and parameters.  Not valid for
 `FwhmForm::NotApplicable`, which needs a detector response.
 */
double eval_fwhm( const double energy, const FwhmForm form, const std::vector<double> &pars );

/** Least-squares fit (in log space) of the #FwhmForm::NoisePlusCurvedPower parameters to FWHM
 values (keV) at the given energies (keV), for the energy range [lower_energy, upper_energy].
 Returns the six parameters.  Throws when fewer than four usable points are given.
 */
std::vector<double> fit_noise_plus_curved_power( const std::vector<double> &energies,
                                                 const std::vector<double> &fwhms,
                                                 const double lower_energy,
                                                 const double upper_energy );


struct RelEffCurveInput
{
  RelEffCurveInput();

  /** The name of the relative efficiency curve. 
   
   This value is not used within calculations, but is used for the reporting and 
   display of results.
  */
  std::string name;

  /** The nuclides that apply to this relative efficiency curve.
   * You may specify the same nuclide for multiple different RelEffCurveInput inputs,
   * but becareful of degeneracies in the problem.
   */
  std::vector<NucInputInfo> nuclides;
  
  /** If true, all nuclides of a given element will be constrained to be the same age.
   
   If true, all #NucInputInfo::age of nuclides of the same element must be the same, or an exception
   will be thrown (even if age is being fit, this is .
   */
  bool nucs_of_el_same_age;
  
  /** The functional form of the relative efficiency equation to use.
   */
  RelActCalc::RelEffEqnForm rel_eff_eqn_type;
  
  /** The number of energy dependent terms to use for the relative efficiency equation.  I.e., the
   number of terms fit for will be one more than this value.
   
   Not used for `RelEffEqnForm::FramPhysicalModel`; see `phys_model_self_atten_an`
   and `phys_model_ext_atten_an`
   */
  size_t rel_eff_eqn_order;

  /** Only used for `RelEffEqnForm::FramPhysicalModel` - shielding definitions for self-attenuating sources.
   
   May be nullptr if physical model.
   */
  std::shared_ptr<const RelActCalc::PhysicalModelShieldInput> phys_model_self_atten;
  
  /** Only used for `RelEffEqnForm::FramPhysicalModel` - shielding definitions for external attenuators. */
  std::vector<std::shared_ptr<const RelActCalc::PhysicalModelShieldInput>> phys_model_external_atten;

  /** The indices of other Physical Model Rel. Eff. curves, whose self-attenuation and external attuators act as external shieldings for
   this Rel. Eff. curve.  If any indices are provided, a number of requirements must be met.
   - The indices provided must be for Physical Model defined rel. eff. curves, and the indix of this curve may not be provided.
   - The `Options::same_external_shielding_for_all_rel_eff_curves` option must be false.
   - The curve(s) shielding this curve may not also be shielded by this curve, either directly or through a chain of
     other curves.

   The indices are not transitive: if this curve is behind curve B, which is behind curve C, then both B and C must be
   listed for C's shieldings to also attenuate this curve.
   */
  std::set<size_t> shielded_by_other_phys_model_curve_shieldings;

  /** Physical-Model empirical-correction options (currently just the correction form).  Ignored unless
   `RelActCalc::RelEffEqnForm::FramPhysicalModel`.

   When multiple physical-model curves share the correction (`Options::same_corr_fcn_for_all_rel_eff_curves`),
   the FIRST physical-model curve's `phys_model_corr` is used for all of them. */
  struct PhysModelCorrInput
  {
    /** The empirical correction form.  None disables the correction (its value is a constant 1.0).
     Default Hoerl (matches the legacy `phys_model_use_hoerl == true`). */
    RelActCalc::PhysModelCorrFcn corr_fcn = RelActCalc::PhysModelCorrFcn::Hoerl;

    // Note: the per-shield areal-density biasing priors live on each shield
    //  (`RelActCalc::PhysicalModelShieldInput::ad_bias`), not here.

    bool uses_correction() const { return corr_fcn != RelActCalc::PhysModelCorrFcn::None; }

    bool operator==( const PhysModelCorrInput &rhs ) const;
    bool operator!=( const PhysModelCorrInput &rhs ) const { return !(*this == rhs); }
  };//struct PhysModelCorrInput

  PhysModelCorrInput phys_model_corr;

  /** Convenience: whether any empirical correction is applied (replaces the legacy `phys_model_use_hoerl`). */
  bool uses_phys_model_correction() const { return phys_model_corr.uses_correction(); }

  /** True-coincidence (cascade) summing correction, for a Physical Model curve.

   Gammas emitted together in one decay can be detected together, which removes counts from each of their
   full-energy peaks (and adds them at the sum of their energies); the nearer the source, the larger the effect.
   When enabled, each line of the curve's nuclides is corrected for it, and the coincidence-sum peaks that land
   in the ROIs are added to the model.  The magnitude is set by one quantity, the distance from the detector's
   face to the near side of the source: fitted (the default), or held at the given value.  It is computed for
   the source the Physical Model describes - the self-attenuating material, behind the external attenuators -
   with the detector response's efficiencies (see `RelActCalcCascade`), not from the fitted relative efficiency
   curve.

   A fitted distance is an effective one: that of a point source in front of the detector that would sum
   like the actual source.  It is as good as the detector response's total efficiency is, so treat it as an
   indication.

   The correction is computed for the nuclides' starting ages (a fitted age does not change it), and has
   been developed and tested for problems with one relative efficiency curve.
   */
  struct CascadeSummingInput
  {
    bool enabled = false;

    /** Fit the distance (starting from far away, where there is no summing); otherwise `distance` is used
     as given. */
    bool fit_distance = true;

    /** Distance from the detector's face to the near side of the source (PhysicalUnits); only used if
     `fit_distance` is false. */
    double distance = 100.0;   //10 cm, in the mm PhysicalUnits are in

    /** Radius of the source's face, if it is a disk (PhysicalUnits); zero for a source that is small beside
     its distance.  Lets a known `distance` be used for a wide source; with a fitted distance it only changes
     the distance reported for the solid angle that was fit.
     */
    double source_radius = 0.0;

    bool operator==( const CascadeSummingInput &rhs ) const;
    bool operator!=( const CascadeSummingInput &rhs ) const { return !(*this == rhs); }
  };//struct CascadeSummingInput

  CascadeSummingInput cascade_summing;

  /** The method to use for Pu-242 mass-enrichment estimation (all methods use correlation to other
   Pu isotopics).
   
   When specified #RelActAutoSolution::m_corrected_pu will be filled-out (unless an error occurred
   while doing the correction - which shouldnt really ever happen).
   
   Defaults to #PuCorrMethod::NotApplicable; if any other value is specified, and sufficient
   plutonium isotopes for that method are not in the problem, then finding the solution will
   fail.
   */
  RelActCalc::PuCorrMethod pu242_correlation_method;

  /** A constraint on the activity of a nuclide, relative to another nuclide. 
   
   TODO: move controlled/constrained nuclide to be `SrcVariant` (i.e., `std::variant<Nuc,El,Rctn>`)
   TODO: currently this constraint only applies to a single Rel. Eff. curve; see TODO note in
        MassFractionConstraint, and do similar for this.
  */
  struct ActRatioConstraint
  {
    /** The source whose relative activity is varied in the fit. */
    SrcVariant controlling_source;

    /** The source that is fixed to the `controlling_source`. */
    SrcVariant constrained_source;

    /** The ratio of the activity of the `constrained_source` to the `controlling_source`. 
     
     e.g., `act(constrained_source) = constrained_to_controlled_activity_ratio * act(controlling_source)`
    */
    double constrained_to_controlled_activity_ratio = 0.0;
    
    static ActRatioConstraint from_mass_ratio( const SandiaDecay::Nuclide *constrained, 
                                              const SandiaDecay::Nuclide *controlling, 
                                            const double mass_ratio_constrained_to_controlling );

    // TODO: add ability to specify an uncertainty.
    //double constrained_to_controlled_activity_ratio_uncertainty = 0.0;

  static const int sm_xmlSerializationVersion = 0;
  void toXml( ::rapidxml::xml_node<char> *parent ) const;
  void fromXml( const ::rapidxml::xml_node<char> *constraint_node );

  bool operator==( const ActRatioConstraint &rhs ) const;
  bool operator!=( const ActRatioConstraint &rhs ) const;

#if( PERFORM_DEVELOPER_CHECKS )
  static void equalEnough( const ActRatioConstraint &lhs, const ActRatioConstraint &rhs );
#endif
  };//struct ActRatioConstraint

  /** Constraints on nuclide activities. 
    
    All input nuclides must be valid, and be found in `nuclides`.

    The constrained nuclides must not be cyclical; e.g., if Nuc1 is constrained to Nuc2, 
    then there can not be a constraint that Nuc2 is constrained to Nuc1.
  */
  std::vector<ActRatioConstraint> act_ratio_constraints;


  /** A constraint on the mass fraction of an nuclide within an element.

   Fixed (lower == upper) constraints pin the fraction exactly; range constraints fit it within
   [lower, upper] through an exact per-element "sigma-block" reparameterization (see
   RelActCalc::MassFracBlockSpec in RelActCalc_imp.hpp): the elements total constrained fraction
   is one hard-bounded parameter, so the constrained sum can never exceed 1, with every in-window
   position exactly reachable.

   Note: for Plutonium with a Pu242-by-correlation method active, the windows bind the
   PRE-correction fractions (the correlation correction is applied downstream when reporting).

   TODO: currently this constraint only applies to a single Rel. Eff. curve; if you have multiple
          curves with same constraint/nuclide, then each constraint will be applied seperately.
          We should add in a `set<size_t>` that specifies the indexes of all the Rel. Eff. curves
          that this constraint applies to (if only single curve, then allow it to be empty), and
          then move the constraint up a level to the `Options` struct.
  */
  struct MassFractionConstraint
  {
    const SandiaDecay::Nuclide *nuclide = nullptr;
    double lower_mass_fraction = 0.0;
    double upper_mass_fraction = 0.0;

    static const int sm_xmlSerializationVersion = 0;
    void toXml( ::rapidxml::xml_node<char> *parent ) const;
    void fromXml( const ::rapidxml::xml_node<char> *parent );

  bool operator==( const MassFractionConstraint &rhs ) const;
  bool operator!=( const MassFractionConstraint &rhs ) const;

#if( PERFORM_DEVELOPER_CHECKS )
  static void equalEnough( const MassFractionConstraint &lhs, const MassFractionConstraint &rhs );
#endif
  };//struct MassFractionConstraint

  /** Constraints on nuclide mass fractions. 
    
    All input nuclides must be valid, and be found in `nuclides`.

    The constrained nuclides must not be a controlled nuclide by ActRatioConstraint,
    or have the min or max relative activity specified.

    If the constrained nuclide controlls the activity of another nuclide, then that other nuclide
    must be of a different element.
    (this could be changed in the future, but for the initial implementation, we'll enforce this)

    For an element that still has at least one unconstrained nuclide, the constrained lower mass
    fractions must sum to less than 1.0 (the unconstrained nuclides need a positive mass remainder).

    ALL of an elements nuclides may be constrained: then the windows must be able to sum to
    exactly 1 (sum of lowers <= 1 <= sum of uppers), and the elements total relative mass is fit
    (the first range-constrained nuclides parameter slot carries it - see the sigma-block note on
    #MassFractionConstraint); if every constraint is fixed, the fractions must sum to 1 and only
    the element total is fit.
  */
  std::vector<MassFractionConstraint> mass_fraction_constraints;


  /** Checks that the nuclide constraints are valid.

   Checks for cyclical constraints, and that all constrained nuclides are found in #nuclides.
   
   Throws an exception if they are not valid.
   */
  void check_nuclide_constraints() const;


  /** Version 1 (from 0): the physical-model empirical correction gained a `<CorrectionFcnType>` element
   (content None/Hoerl/Chebyshev), and each shield gained an optional areal-density `<ArealDensityBias>`
   regularization prior.  To stay readable by v0 builds, a curve is written as v0 -- carrying the legacy
   boolean `<PhysModelUseHoerl>` *and* the new elements -- whenever its correction is v0-representable (None
   or Hoerl) and no areal-density biasing is enabled; Chebyshev or any enabled AD biasing forces v1 (new
   elements only).  Reading prefers `<CorrectionFcnType>` and falls back to the legacy `<PhysModelUseHoerl>`
   (a plain bool: true => Hoerl, false/absent => None).

   Version 2 adds `<CascadeSumming>` to `<PhysicalModelOptions>`; it is only written (and the version only
   raised to 2) for a curve with cascade summing enabled. */
  static const int sm_xmlSerializationVersion = 2;

  /** Puts this object to XML
   * 
   * @param parent The parent node to add this object to.
   * @param into_parent_node If true, this objects fields will be added to the parent node, otherwise a new node will be created.
   * @returns The node the fields were written into (so the added node, or the parent node passed in).
   */
  rapidxml::xml_node<char> *toXml( ::rapidxml::xml_node<char> *parent ) const;
  void fromXml( const ::rapidxml::xml_node<char> *parent );

  bool operator==( const RelEffCurveInput &rhs ) const;
  bool operator!=( const RelEffCurveInput &rhs ) const;

#if( PERFORM_DEVELOPER_CHECKS )
  static void equalEnough( const RelEffCurveInput &lhs, const RelEffCurveInput &rhs );
#endif
};//struct RelEffCurveInput



struct Options
{
  Options();

  /** Type of energy calibration fitting to perform.

   Controls whether and how energy calibration is adjusted during the fit.
   */
  EnergyCalFitType energy_cal_type;

  /** The functional form of the FWHM equation to use.  The coefficients of this equation will
   be fit for across all energy ranges.
   */
  FwhmForm fwhm_form;
  
  /** How the FWHM of peaks should be determined. */
  FwhmEstimationMethod fwhm_estimation_method;

  /** Optional starting resolution curve, as `DetectorPeakResponse::peakResolutionFWHM` evaluates
   it.  Used with #FwhmEstimationMethod::StartFromDetEffOrPeaksInSpectrum when the detector
   response carries no resolution information: the solve then starts from (and refines) this curve
   instead of fitting one to the peaks in the spectrum itself, so a caller that already estimated
   the widths (e.g. FitPeaksForNuclides) and the solve agree about them.  Leave the coefficients
   empty (the default) to keep the fit-from-peaks behaviour.
   */
  DetectorPeakResponse::ResolutionFnctForm starting_fwhm_form;
  std::vector<float> starting_fwhm_coefficients;

  /** Optional title of the spectrum; used as title in HTML and text summaries. */
  std::string spectrum_title;

  /** Optional filename (no path) of the spectrum file the foreground was loaded from.
   Used in reports.  Empty if not known. */
  std::string foreground_filename;

  /** Optional filename (no path) of the spectrum file the background was loaded from.
   Used in reports.  Empty if no background, or filename not known. */
  std::string background_filename;

  /** Sample numbers within `foreground_filename` that make up the foreground.

   Reports use this to disambiguate which samples were summed for the foreground.  Convention:
   leave empty when the sample structure is trivial (the file has only one sample, or the
   foreground + background together cover every sample in the file).  Reports omit the
   "Samples: {…}" annotation when this is empty.  See `set_input_spec_info(...)` for the
   helper that applies this rule.
   */
  std::set<int> foreground_sample_numbers;

  /** Sample numbers within `background_filename` that make up the background.  Same
   non-empty-iff-non-trivial convention as `foreground_sample_numbers`. */
  std::set<int> background_sample_numbers;
  
  
  /** Peak skew to apply to the entire spectrum.
   
   If the peaks found in the ROIs span less than 100 keV, all peaks share the same skew (except a parameter given
   fixed values at both ends, which is always interpolated between them).  Otherwise a linear energy
   dependence is fit, whose parameters are the values at the lower and upper edges of the fitted energy range (so their
   allowed ranges apply where the peaks are); values given in, or reported from, the options are instead at the
   spectrum's first-channel lower and last-channel upper energies (see `RelActAutoSolution::SkewParResult`).  Not
   all skew parameters are allowed to vary with energy; e.g., the Crystal Ball power law is not (see
   `PeakDef::is_energy_dependent(...)`).
   */
  PeakDef::SkewType skew_type;

  /** Optional fixed skew parameter values for the lower energy end of the spectrum.
   If a value is set, that skew parameter will be held constant during fitting
   (not optimized), using the specified value.
   A parameter with neither a fixed nor a starting value (#start_lower_skew) is fit from its default
   starting value - unless it is not fit by default (see `PeakDef::skew_parameter_fit_by_default`;
   e.g., the GADRAS powers and extents), in which case it is held at that default.
   Index 0..5 correspond to SkewPar0..SkewPar5.
   */
  std::optional<double> fixed_lower_skew[6];

  /** Optional fixed skew parameter values for the upper energy end of the spectrum.
   Only meaningful for energy-dependent skew parameters (see `PeakDef::is_energy_dependent`).
   If nullopt for an energy-dependent parameter, the upper value will match the lower
   (i.e., no energy dependence for that parameter).  Only held fixed if #fixed_lower_skew is also
   given; on its own it is used as a starting value.
   */
  std::optional<double> fixed_upper_skew[6];

  /** Optional starting values of the skew parameters, at the lower and upper energy end of the
   spectrum (see #fixed_lower_skew / #fixed_upper_skew); unlike those, these parameters are fit -
   including ones not fit by default.
   A value outside the parameter's allowed range is moved into it.  An unset upper value, for an
   energy-dependent parameter, starts from the lower value.
   */
  std::optional<double> start_lower_skew[6];
  std::optional<double> start_upper_skew[6];

  /** If true, the skew is taken from the peak-fit preferences (`PeakFitDetPrefs`) of the spectrum (or
   else of the detector response) when the solve is done - see #apply_peak_fit_prefs, and the
   `peak_fit_prefs` argument of #solve.  #skew_type and the fixed/starting values above are then only
   used if there are no preferences.
   */
  bool skew_from_peak_fit_prefs;

  /** If #skew_from_peak_fit_prefs, sets the skew from `prefs` - see #set_skew_from_prefs, with
   `prefs->m_peak_skew_type` (so preferences without skew mean no skew).  Does nothing if `prefs` is
   null.

   Lorentzian x-rays are turned off if the preferences' skew type is incompatible with them.
   */
  void apply_peak_fit_prefs( const PeakFitDetPrefs * const prefs, const PeakFitDetPrefs * const drf_prefs );

  /** Sets #skew_type to `type`, and gives every one of its parameters a fixed or starting value, so
   the options describe exactly the skew that will be fit:
   - parameters `prefs` gives values for (when they are for this skew type, and not ROI-independent)
     are held fixed at them (moved into the allowed range, if needed);
   - otherwise, parameters fit by default start from `skew_starting_value(...)` (the detector's own
     value, if it has one, else the default), and the others are held fixed at it.
   Either prefs may be null.
   */
  void set_skew_from_prefs( const PeakDef::SkewType type, const PeakFitDetPrefs * const prefs,
                            const PeakFitDetPrefs * const drf_prefs );

  /** Sets #skew_type explicitly - so no longer from the peak-fit preferences - clearing fixed/starting
   values if they were for another skew type (its parameters then start from their defaults).
   */
  void set_skew_type( const PeakDef::SkewType type );

  /** Whether to use Lorentzian (Voigt) peak shapes for x-ray peaks.
   *
   * When true, x-ray peaks will use VoigtPlusBortel skew type with the
   * Lorentzian HWHM set to the natural x-ray linewidth.
   *
   * Only compatible with skew_type == NoSkew or skew_type == GaussPlusBortel (see
   * #lorentzian_xrays_compatible).
   * If set to true with an incompatible skew_type, then the problem will fail to setup (an exception
   * in `check_same_corr_fcn_and_external_shielding_specifications()` will be thrown)
   */
  bool lorentzian_xrays;

  /** Whether #lorentzian_xrays can be used with the skew type. */
  static bool lorentzian_xrays_compatible( const PeakDef::SkewType skew_type );

  /** Model the iodine K x-ray escape peaks of a NaI or CsI detector.

   Each source line above the iodine K edge gets two companion peaks,
   `PeakFitUtils::sm_iodine_kalpha_escape_kev` and `sm_iodine_kbeta_escape_kev` below it, whose areas
   are fixed fractions of the line's own (`PeakFitUtils::nai_iodine_escape_fractions`), so no fit
   parameters are added.  The companions are returned with no source assigned, and a user label
   starting with #sm_iodine_escape_label_prefix that names their parent line.
   */
  bool iodine_escape_peaks;
  static constexpr const char *sm_iodine_escape_label_prefix = "I-escape of ";

  /** Coincidence (cascade) sum peaks of a nuclide (see RelEffCurveInput::CascadeSummingInput) come back in
   RelActAutoSolution::m_fit_peaks with no source assigned, and a user label starting with this, that names the
   nuclide and the sum energy. */
  static constexpr const char *sm_cascade_sum_label_prefix = "Cascade sum of ";

  /** Random-sum (pile-up) peaks (see #random_sum_peaks) come back in RelActAutoSolution::m_fit_peaks with
   no source assigned, and a user label starting with this, that names the two energies summed. */
  static constexpr const char *sm_random_sum_label_prefix = "Random sum of ";

  /** Whether a source line outside the energy span the ROIs cover (below the lowest ROI's lower
   edge or above the highest's upper edge) is modelled for the tail it puts into an edge ROI.  Such a
   line's efficiency is an extrapolation no data constrains, and with the curve still unsettled at the
   start of a solve it can predict orders of magnitude too much: Hg L x-rays at 14 keV, below an ROI
   starting at 23 keV, began a Tl201 solve at a chi2 of 8e13, and the optimizer escaped it only by
   zeroing every activity.  Default true (model them).
   */
  bool model_lines_outside_roi_span;

  /** An additional uncertainty applied to each roughly independent peak.
   * 
   * Contributing gammas are clustered into roughly independent peaks based on their energy and the 
   * initially estimated FWHM from the spectrum.  Then for each clustered energy range, the gammas 
   * within that range are allowed to vary in amplitude, with the deviation from nominally predicted
   * amplitude punished according to this uncertanty.
   * 
   * Its not perfect, but its something.
   */
  double additional_br_uncert;

  /** The smallest multiple of its nominal yield an `additional_br_uncert` peak range may be fit to.
   At the default of 0 a range can be switched off entirely, which costs only (1/additional_br_uncert)^2
   in chi2 - nothing against the model-shape residuals of a high-statistics scintillator ROI, where
   solves zeroed lines the data show at z of 50-170 (SAM Eagle Co57_Sh's 136 keV, Eu154_Unsh's
   1002 keV).  Must be in [0, 1). */
  double additional_br_min_yield_fraction;

  /** Whether to model random-sum (pile-up) peaks: two photons of different decays detected within the
   detector's pulse-pair resolving time, giving a count at the sum of their energies.

   Their areas go as the product of the two lines' areas, so they matter at high count rates, and where a
   strong line's sum lands on a weak one - notably uranium's 163.4 keV + U K-alpha2 at 258.0 keV, and
   143.8 keV + U K-beta, under U-238's 258.3 keV line: for highly enriched uranium these can exceed that
   line.  Two things are fit:
   - the pulse-pair resolving time, which with the fitted line areas gives every gamma + gamma sum (e.g.,
     185.7 + 185.7 at 371.4 keV);
   - the scale of the sums of gammas with the fluorescence K x-rays of the sources' element (which are
     usually below the ROIs, so their areas are not known): one number, with the K lines' ratios taken
     from their intensities and the fitted relative efficiency curve - so the peak under 258.3 keV is tied
     to its companions at 238.4, 242.2, 255.1 and 261.8 keV (and 280.4 and 284.2 keV, if a ROI has them).
   Only sums of each nuclide's strongest lines are modeled (not those of x-ray or reaction sources).  The
   x-rays are those of one element - the one most of the nuclides are of, the material's own fluorescence
   being the case this is for - and are left out if that element is itself a source, whose x-rays are then
   fit as lines.  Sums with the x-rays a decay itself emits are not random sums: they belong to the
   cascade-summing correction (`RelEffCurveInput::CascadeSummingInput`).

   The peaks come back with no source assigned, and a label starting with #sm_random_sum_label_prefix.
   */
  bool random_sum_peaks;

  /** With the #FwhmForm::NoisePlusCurvedPower form fit from a starting curve (see
   #starting_fwhm_form): when above 1, the fit's width stays under this multiple of the starting
   curve everywhere in the fitted range, through box bounds on the form's own parameters (its
   width at 661 keV and both slopes near the start's, the noise floor at most this times the
   start's).  The detector-class bounds alone let low-energy x-ray blobs and scatter humps pull a
   scintillator's widths to 1.6-3x its resolution (IdentiFINDER NaI: 25 of 104 R500 and 41 of 103
   NGH solves above 1.6x at 55-100 keV, where the caller's starting curve matched the true widths).
   0 (the default) for no limit. */
  double fwhm_max_ratio_to_start;

  /** With #FwhmForm::NoisePlusCurvedPower, the noise floor of the width - the narrowest width the fit
   may give any peak - is at least this many times the widest channel in the ROIs.  At the default
   1.25, on a coarsely binned detector (SAM-Eagle's 12.5 keV channels) every line below ~150 keV is
   held to ~16 keV wide where its true width is ~8 keV and most of it falls in one channel: Am241's
   59.5 keV peak was fit to a third of its channel's counts.  1.25 by default. */
  double fwhm_channel_floor_factor;

  /** Automatically compute bounded profile-likelihood intervals for mass fractions whose local
   Gaussian covariance is missing or demonstrably unreliable.  Explicit per-nuclide requests are
   honored even when this global automatic mode is disabled.

   Only consulted when `robust_solve` is set; see that field for why. */
  bool auto_profile_weak_mass_fractions;

  /** Spend substantially more computation to defend the result against a bad local minimum.

   A default solve is meant to be interactive: it fits the configured problem once (with ROI
   refinement and automatic model simplification) and reports it.  A robust solve additionally
   runs the deterministic multi-start basin search and computes automatic bounded
   profile-likelihood intervals for weak mass fractions.

   Note profile-triggered baseline reselection is NOT gated on this flag: it is gated on a
   profile having run at all.  An explicitly forced per-nuclide profile therefore can still trigger
   it in a non-robust solve, which is deliberate - having discovered that the retained baseline is
   not optimal, silently keeping it would be worse than spending a reselection (up to
   `ProfileLikelihood::sm_max_baseline_restarts` of them; see `baseline_discovery_disposition`).

   A default solve still runs the narrow EM-attribution rescue pair: that is the known remedy for a
   degeneracy in all-physical multi-curve fits sharing sources, not exploratory breadth.

   Each of those multiplies the work by roughly the number of named candidates or conditional fits
   involved, which routinely takes a solve from seconds to many minutes - far past what an
   interactive user will wait for.  It is therefore opt-in rather than on by default.

   Turning this off never makes a result *dishonest*, only less precise: covariance-quality
   classification is cheap and always runs, so a mass fraction whose local Gaussian uncertainty is
   unusable is still reported as unusable rather than as a meaningless symmetric interval.  What a
   non-robust solve cannot supply is the bounded 68%/95% interval that replaces it.

   Explicit per-nuclide profile requests (`NucInputInfo::force_profile_mass_fraction`) are honored
   regardless: those are a deliberate user request for a specific expensive quantity. */
  bool robust_solve;

  /** The most Levenberg-Marquardt iterations the main fit (and each of its restarts) may take; zero for the
   default (50000, with a wall-clock backstop).  A caller that can fall back when a fit does not converge -
   e.g., an optional refinement of an accepted solution - can give it a deterministic budget, so a fit that
   stalls fails quickly instead of running to the backstop.  A solve-time setting: not saved to XML. */
  size_t max_solve_iterations;


  /** The relative efficiency curves to use.
   */
  std::vector<RelActCalcAuto::RelEffCurveInput> rel_eff_curves;


  std::vector<RelActCalcAuto::RoiRange> rois;


  /** Settings for how automatic continua are chosen (how far ROIs extend past their lines is
   per-ROI; see `RoiRange::lower_edge` and `default_roi_edge(...)`).

   A data-tuned default; serialized (as `<RoiSettings>`) only when not the default.
   */
  struct RoiSettings
  {
    /** A ROI with `RoiRange::auto_continuum` switches away from its starting continuum type only
     if another candidate improves the (AICc-like) score by more than this. */
    double continuum_switch_min_improvement = 2.0;

    bool is_default() const;
    bool operator==( const RoiSettings &rhs ) const;
    bool operator!=( const RoiSettings &rhs ) const { return !(*this == rhs); }
  };//struct RoiSettings

  RoiSettings roi_settings;


  std::vector<RelActCalcAuto::FloatingPeak> floating_peaks;


  /** If true, use the same empirical-correction function (form + coefficients) for all relative
   * efficiency curves.
   *
   * If false, each relative efficiency curve fits its own correction (if applicable).
   *
   * If true, and you do not have at least two physical-model curves that use a correction
   * (`RelEffCurveInput::uses_phys_model_correction()`), then an exception will be thrown.
   */
  bool same_corr_fcn_for_all_rel_eff_curves;

  /** If true, use the same external shielding for all relative efficiency curves.
   *
   * If true, you must have multiple physical models defined, each with the same 
   * external shielding defined for each relative efficiency curve - or an exception 
   * will be thrown.
   * 
   * If the initial starting solution for the AutoRelEff curve is to be determined using
   * the ManualRelEff method, then the first RelEffCurveInput estimate will be what is 
   * used.
   */
  bool same_external_shielding_for_all_rel_eff_curves;

  /** Auto-simplify the model.

   When true, after the normal fit `solve()` performs deterministic backward elimination.  In each
   round every eligible one-degree-of-freedom removal is warm-solved from the same parent point and
   scored with the complete configured objective.  Removals within `auto_simplify_max_dchi2` are
   eligible; the lowest objective wins, with a stable semantic tie-break, and the process repeats.
   Candidates include physical-model correction coefficients, optional external-attenuator areal
   densities, successively lower polynomial/empirical orders, and peak-skew nuisance coefficients.
   Self-attenuation and sources are never removed (source degeneracy is surfaced as a warning).

   The intent: when the data can't distinguish the physical attenuation from an extra empirical knob, that
   knob is redundant and distorts the answer (and its uncertainty); dropping it gives a more robust, more
   accurate result.  Each removal appends a plain-language `m_warnings` entry naming what was dropped.  Off
   by default.

   Serialized as the optional `<AutoRemoveDegeneraciesChi2Delta>` element (content = the chi2 tolerance,
   optional `enabled` attribute, default true; absent element => disabled). */
  bool auto_simplify_model;

  /** The chi2 increase a single DOF removal may cost and still be accepted by `auto_simplify_model`.

   A small positive value (~1) treats DOFs that change chi2 by less than this as redundant ("a unit or two
   of chi2 is not physically meaningful"); exactly 0 makes near-equivalent choices a numerical coin-flip, so
   a small positive default is used. */
  double auto_simplify_max_dchi2;

  /** Names one quantity a post-fit profile-likelihood scan can be run over.

   A pure descriptor: which source, which curve, which kind of quantity.  It carries no numeric
   target, because the engine does not impose an equality residual on the reported quantity - it
   reparameterizes so that one fit PARAMETER *is* the reported (pre-Pu242-correction) coordinate
   (see `ProfileConditionalHost::install_carrier_reparam`), restricts that slot with a
   `ceres::SubsetManifold`, and reads back the achieved reported value at each conditional point.
   The pinned statistic is therefore the exact profile `min over {q_pre == q0}`; a target for which
   no slot can scan the reported coordinate exactly reports a structured `Failed` rather than an
   approximate interval.

   The exactness is measured rather than assumed, by unit tests that refit with the quantity
   held fixed at each claimed endpoint and check the objective lands on the threshold.

   Every kind has an exact executor: `MassFraction` through the carrier chart above,
   `RelativeActivity` and `Age` through identity charts (the reported quantity is exactly linear
   in one existing slot), and `ActivityRatio` through a slot-driven ratio reparameterization of
   the numerator (`ProfileConditionalHost::install_ratio_reparam`).  A target no chart can scan
   exactly still reports a structured `Failed` with the reason.
   */
  struct ProfileTarget
  {
    /** Which reported quantity is profiled.

     `MassFraction` is the historical behaviour, and the only kind that means anything for an
     element carrying two or more fitted isotopes.  The others exist because a fit whose elements
     each have a single isotope (Cs-137 plus I-131, say) has no isotopics at all - every mass
     fraction is identically one - so the only quantities carrying information are activities,
     their ratios, and fitted ages.
     */
    enum class Kind : int
    {
      /** Mass fraction of `source` within its own element, in the reported coordinate: after
       Pu-242-by-correlation, age correction, and renormalization. */
      MassFraction = 0,

      /** The fitted relative activity of `source` on curve `rel_eff_curve_index`.

       GAUGE CAVEAT: a relative activity is defined only against the relative-efficiency curve's
       normalization.  `EmpiricalBasisTransform` pins the curve at `f(E_pivot) == 1` and carries the
       removed scale on the activities, so an individual relative activity is well defined *given
       that gauge* but its numeric value is a convention - which is exactly why a gauge change moved
       one regression baseline's `rel_activity` from 25.46 to 23.396 with no physical change.  The
       gauge is fixed for the life of a cost functor (the pivot derives only from frozen ROI bounds,
       and the leading coefficient is a constant parameter), so *differences* and *relative*
       uncertainties across one scan are meaningful even though the absolute value is not.  Reports
       must not present a profiled single activity as if it were gauge-free. */
      RelativeActivity = 1,

      /** `source`'s relative activity divided by `denominator`'s, on ONE curve.

       Gauge invariant when both sources sit on the same curve (the shared normalization cancels),
       and therefore the physically meaningful choice whenever the question is "how do these two
       compare".

       A cross-curve ratio is NOT gauge invariant - each curve carries its own normalization, so
       the number would be a convention rather than a measurement - and is therefore REJECTED:
       `why_not_usable` refuses `denominator_curve_index != rel_eff_curve_index`, and because an
       explicit request that cannot be honored fails `Options::why_not_usable()`, naming one
       rejects the whole solve rather than silently profiling something else.  Compare two curves
       through their own reported activities instead. */
      ActivityRatio = 2,

      /** The fitted age of `source`, in PhysicalUnits (1.0 == second).

       Only meaningful when the age is actually a free parameter of the fit.  Where an element's
       nuclides share one age (`RelEffCurveInput::nucs_of_el_same_age`), naming ANY of them is
       equivalent - the fit has a single age parameter and `age()` resolves every isotope of the
       element to it - so there is no age-controlling nuclide the caller has to identify.

       The scan coordinate is linear in age, so `value_scale` matters more here than for any other
       kind: ages are commonly O(1e9) seconds while a mass fraction is O(1). */
      Age = 3
    };//enum class Kind

    /** String form of `Kind`; returns a static string, so do not delete it. */
    static const char *to_str( const Kind kind );

    Kind kind = Kind::MassFraction;

    /** The source whose quantity is constrained; the numerator for `ActivityRatio`. */
    SrcVariant source;

    /** `ActivityRatio` only: the denominator source.  Left null for every other kind. */
    SrcVariant denominator;

    /** Curve `source` lives on. */
    size_t rel_eff_curve_index = 0;

    /** `ActivityRatio` only: curve `denominator` lives on; a ratio may deliberately span curves. */
    size_t denominator_curve_index = 0;

    /** Checks the descriptor is self-consistent and coherent with `options`.

     Covers invariant 9 of the profile design: `MassFraction` needs an element with at least two
     fitted isotopes, `ActivityRatio` needs a distinct denominator that is actually present, and
     `Age` needs a source whose age is fitted and which is its own age-controlling nuclide.
     Also rejects, per kind, every constraint shape knowable from the OPTIONS alone that leaves no
     slot scanning the reported quantity exactly (e.g. a same-element mass-fraction window for
     `MassFraction`, a rigid ratio link between numerator and denominator for `ActivityRatio`) -
     so callers can warn BEFORE solving.  Conditions only knowable from a solved model (a slot
     held constant by model selection, a degenerate carrier) still surface as a structured
     `Failed` profile at scan time.

     @returns An empty string when usable, otherwise a short untranslated reason why not. */
    std::string why_not_usable( const Options &options ) const;

    /** How this target is named to the user - "U235 MassFraction", "Cs137 RelativeActivity",
     "U235/U238 ActivityRatio".  The ONE composer of that label: warnings, reports, JSON, and the
     text summary all quote it, so a target never reads as a different quantity than it is. */
    std::string display_name() const;

    /** Serialized as a `<ProfileTarget>` element (kind, source, curve index, and for ratios the
     denominator and its curve). */
    static const int sm_xmlSerializationVersion = 0;
    rapidxml::xml_node<char> *toXml( ::rapidxml::xml_node<char> *parent ) const;
    void fromXml( const ::rapidxml::xml_node<char> *parent );

    bool operator==( const ProfileTarget &rhs ) const;
    bool operator!=( const ProfileTarget &rhs ) const;
  };//struct ProfileTarget

  /** Explicitly requested profile-likelihood scans, run after the final ROI/model/basin solve.

   The request surface for every `ProfileTarget::Kind`, mirroring the manual engine's
   `RelEffInput::profile_targets`.  Entries must name sources explicitly in the input (a target
   `why_not_usable` rejects fails the solve's options check), and duplicate the per-nuclide
   `NucInputInfo::force_profile_mass_fraction` sugar, which is folded into this list at solve
   time.  An empty list plus no forced/automatic profiling means the solve does not retain its
   optimizer problem.

   Serialized (v6) as an optional `<ProfileTargets>` element; absent means empty, so configs that
   do not use it keep their lower version. */
  std::vector<ProfileTarget> profile_targets;

  /** Changes to these options that are made only for the kind of spectrum they suit - e.g., a pile-up
   model and the ROIs that pin it down for highly enriched uranium, which do nothing for (or hurt) a fit of
   low-enriched material.

   A rule has conditions on quantities the fit itself reports (a mass fraction, an activity ratio, an
   age), and a list of changes.  `solve()` tests the rules in order against its initial estimate of those
   quantities - made before any fitting, so choosing costs little - and applies the changes of the first
   rule whose conditions all hold; no more than one rule is applied, and the options are used as they are
   if none holds.  The initial estimate can be rough, so the choice is checked against the fit's answer:
   if that selects a different rule (or none), the problem is solved once more with that choice.

   The solution says what was done (`RelActAutoSolution::m_applied_option_rule`), and its `m_options` are
   the options that were fit - the changes made, and no rules - so solving those again repeats the fit.

   The changes are steps from these options (remove these ROIs, add those, turn this on) rather than a
   second complete set of options, so they keep working when the options they came with are edited.  What
   a rule can change is what has been found to need changing; add members as more is.
   */
  struct OptionRule
  {
    /** Shown to the user when the rule is applied; e.g., "Highly enriched uranium". */
    std::string name;

    /** A range a quantity of the fit must be in. */
    struct Condition
    {
      /** The quantity.  Any kind but `RelativeActivity`, whose value depends on the normalization of the
       relative efficiency curve; an `ActivityRatio` must be of two sources of one curve. */
      ProfileTarget quantity;

      /** The condition holds when the quantity is at least `lower` and below `upper`, for whichever of
       them is given (at least one must be).  A mass fraction is a fraction of its element (0.2 for 20 %);
       an age is in PhysicalUnits. */
      std::optional<double> lower, upper;

      bool holds( const double value ) const;

      bool operator==( const Condition &rhs ) const;
      bool operator!=( const Condition &rhs ) const { return !(*this == rhs); }
    };//struct Condition

    /** All must hold for the rule to be applied; there must be at least one. */
    std::vector<Condition> conditions;

    // ---- The changes; one left empty, or unset, changes nothing ----

    /** ROIs lying entirely within one of these energy ranges (keV; lower then upper) are removed. */
    std::vector<std::pair<double,double>> remove_rois;

    /** ROIs added (after the removals); one overlapping a ROI already there is not added. */
    std::vector<RoiRange> add_rois;

    /** Sets #random_sum_peaks. */
    std::optional<bool> random_sum_peaks;

    /** Changes to one relative efficiency curve; ignored if the curve is not a Physical Model one. */
    struct CurveChange
    {
      size_t rel_eff_curve_index = 0;

      /** Sets `RelEffCurveInput::phys_model_corr`s correction function. */
      std::optional<RelActCalc::PhysModelCorrFcn> phys_model_corr_fcn;

      /** Sets `RelEffCurveInput::cascade_summing`. */
      std::optional<RelEffCurveInput::CascadeSummingInput> cascade_summing;

      bool operator==( const CurveChange &rhs ) const;
      bool operator!=( const CurveChange &rhs ) const { return !(*this == rhs); }
    };//struct CurveChange

    std::vector<CurveChange> curve_changes;

    /** Makes the changes to `options`; its `option_rules` are not touched. */
    void apply( Options &options ) const;

    /** Checks the rule against the options it is a rule of: that its conditions name quantities those
     options have, and that the options are still usable with its changes made.

     @returns An empty string when usable, otherwise a short untranslated reason why not. */
    std::string why_not_usable( const Options &options ) const;

    /** Serialized as an `<OptionRule>` element. */
    static const int sm_xmlSerializationVersion = 0;
    rapidxml::xml_node<char> *toXml( ::rapidxml::xml_node<char> *parent ) const;
    void fromXml( const ::rapidxml::xml_node<char> *parent );

    bool operator==( const OptionRule &rhs ) const;
    bool operator!=( const OptionRule &rhs ) const { return !(*this == rhs); }
  };//struct OptionRule

  /** See #OptionRule.  Serialized (v8) as an optional `<OptionRules>` element. */
  std::vector<OptionRule> option_rules;

  /** If using the same Hoerl function, or external shielding for all relative efficiency curves,
   * this will check that the specifications are consistent.
   *
   * Throws an exception if they are not consistent.
   */
  void check_same_corr_fcn_and_external_shielding_specifications() const;

  /** Checks the options define enough of a problem to actually be solved.

   That is, at least one relative efficiency curve, at least one nuclide on each of those curves,
   and at least one energy range.  A `RelActAutoGuiState` serialized from a freshly opened (but
   never configured) GUI satisfies none of these, yet is a perfectly valid state to store - so
   callers that hand options off to `solve(...)` need a cheap way to reject it up front.

   @returns An empty string if the options are complete enough to run; otherwise a short
            reason why not.  The text is untranslated English, intended for logs, reports, and
            exception messages - GUI callers that show it to the user are interpolating it into a
            localized wrapper, so keep it short and factual.
   */
  std::string why_not_usable() const;

  /** Version history:
   - 20250117: incremented to 1 to handle FramPhysicalModel; if not this model, will still write version 0.
   - 20250130: incremented to 2 to handle multiple rel eff curves; can read backward compatible, but not write.
   */
  /** XML serialization version. v3 (2026-04-27) added `foreground_filename`,
   `background_filename`, `foreground_sample_numbers`, and `background_sample_numbers`. v2
   XML still parses (the new fields default to empty / no samples). v4 adds
   `auto_profile_weak_mass_fractions` and permits v1 `NucInputInfo` children.  v5 adds
   `robust_solve`.  v6 adds `profile_targets`.  v7 adds `roi_settings`, and permits v1 `RoiRange`
   children (line-anchored ROIs, automatic continua, and edge overrides).  v8 adds `random_sum_peaks`
   and `option_rules`.

   Serialization writes the lowest version a reader actually needs, so a config that leaves the
   newer options at their defaults stays byte-identical and keeps parsing in older builds. */
  static const int sm_xmlSerializationVersion = 8;
  rapidxml::xml_node<char> *toXml( ::rapidxml::xml_node<char> *parent ) const;
  
  /** Sets the member variables from an XML element created by `toXml(...)`.
   @param parent An XML element with name "Options".
   Uses `MaterialDB::instance()` to retrieve materials for #PhysicalModelShieldInput;
   for other equation types, or for AN/AD defined shields, the material DB isnt used/required.
   `same_corr_fcn_for_all_rel_eff_curves` and `same_external_shielding_for_all_rel_eff_curves`
   were also added, and are optional.
   */
  void fromXml( const ::rapidxml::xml_node<char> *parent );

  bool operator==( const Options &rhs ) const;
  bool operator!=( const Options &rhs ) const;

#if( PERFORM_DEVELOPER_CHECKS )
  static void equalEnough( const Options &lhs, const Options &rhs );
#endif
};//struct Options


/** The profile-likelihood quantities that actually carry information for `source` on curve
 `rel_eff_curve_index`, most informative first.

 The point of this rule is that "profile the mass fraction" is only meaningful where there ARE
 isotopics.  A fit of Cs-137 plus I-131 has none - each element's normalized fraction is identically
 one - so offering a mass-fraction interval there would be an artifact, and the quantity that
 carries the information is the activity.  A source may legitimately offer two kinds (an isotopic
 fraction and a fitted age); both are returned.

 `ActivityRatio` is never returned: it needs a denominator only the caller can choose.  It is also
 the one gauge-invariant kind, so a caller comparing two sources should prefer it over two separate
 `RelativeActivity` profiles - see `Options::ProfileTarget::Kind`.

 @returns An empty vector when nothing about `source` can be profiled on that curve (it is not a
          source there, its age is fixed, and its element has no second isotope).
 */
std::vector<Options::ProfileTarget::Kind> profilable_quantity_kinds(
                                                  const Options &options,
                                                  const SrcVariant &source,
                                                  const size_t rel_eff_curve_index );


/** How many input nuclides of `curve` are isotopes of `nuclide`'s element (counting `nuclide`).

 The ONE definition of "sole isotope of its element" - a count below two means the within-element
 mass fraction is identically one, so it cannot be profiled and a forced request is honored
 through the source's relative activity instead.  The eligibility check, the GUI checkbox, and
 both profile passes must answer that question identically or the checkbox promises what the
 solve refuses (or vice versa), so they all call this.

 @returns 0 when `nuclide` is null or is not itself an input of the curve. */
size_t same_element_input_count( const RelEffCurveInput &curve,
                                 const SandiaDecay::Nuclide * const nuclide );


/** Walks `source` up its activity-ratio constraint chain and returns the chain's root - the one
 source whose own slot actually scales the whole rigid group.

 A constrained source's activity slot is inert (`activity_multiple == -1`), so anything reasoning
 about "which parameter moves this source" - the eligibility rules, the identity chart, the
 carrier install's circularity check - must ask this, and must agree.  Terminates on the chain
 length even if the input contained a cycle (`check_nuclide_constraints()` rejects those).

 @returns `source` itself when it is not ratio constrained. */
SrcVariant ratio_chain_root( const RelEffCurveInput &curve, const SrcVariant &source );


/** Populates `opts.foreground_filename / foreground_sample_numbers` (and the background equivalents)
 with the trivial-omit rule applied for sample numbers.

 Sample-number fields are left empty when "the file's sample structure is trivial":
   - the foreground uses every sample in its file (single-sample file falls into this case), or
   - the foreground and background share the same file and together use every sample in it.
 In either case reports omit the "Samples: {…}" annotation.

 Background fields are skipped entirely when `background_filename` is empty.

 @param opts                       Options to fill.  Existing `spectrum_title` and other fields are unchanged.
 @param foreground_filename        File the foreground was loaded from (basename, no path); empty if unknown.
 @param foreground_total_samples   Every sample number present in the foreground file (i.e. `SpecMeas::sample_numbers()`).
 @param foreground_samples         Sample numbers actually used to produce the foreground spectrum.
 @param background_filename        File the background was loaded from; empty if no background.
 @param background_total_samples   Every sample number present in the background file.
 @param background_samples         Sample numbers actually used to produce the background spectrum.
 */
void set_input_spec_info( Options &opts,
                          const std::string &foreground_filename,
                          const std::set<int> &foreground_total_samples,
                          const std::set<int> &foreground_samples,
                          const std::string &background_filename,
                          const std::set<int> &background_total_samples,
                          const std::set<int> &background_samples );

/** Struct to a sources fit relative activity.*/
struct NuclideRelAct
{
  SrcVariant source;
  
  std::string name() const;

  double age = -1.0;
  double age_uncertainty = -1.0;
  bool age_was_fit = false;

  /** Set if the fitted age is only a lower limit: the peaks used can't distinguish it from older ages,
   past about this age.  `age` stays the numeric fitted value; display like "60+ y" (see
   `AgeSensitivity::lower_limit_age_str`). */
  std::optional<double> age_lower_limit;
  
  double rel_activity = -1.0;
  double rel_activity_uncertainty = -1.0;
  
  /** The energy and its respective number of gammas per decay for this nuclide, at its age. 
   Note: this has not had the branching ratio uncertainty correction applied (if they were fit for).
  */
  std::vector<std::pair<double,double>> gamma_energy_br;
};//struct NuclideRelAc


struct FloatingPeakResult
{
  /** The energy as specified in #FloatingPeak::energy.

   For #FloatingPeak::EnergyType::Known peaks, this is the true gamma energy.
   For #FloatingPeak::EnergyType::ObservedInSpectrum peaks, this is the observed
   position in the original spectrum calibration.
   */
  double energy;

  /** The energy in the original spectrum's energy calibration — i.e., where this peak
   appears in the (uncorrected) spectrum.

   For #FloatingPeak::EnergyType::Known peaks, this is the result of applying the
   energy calibration adjustment to the true energy (i.e., the observed position).
   For #FloatingPeak::EnergyType::ObservedInSpectrum peaks, this equals #energy.
   */
  double original_spectrum_cal_energy;

  double amplitude;
  double amplitude_uncert;

  /** The fit peak FWHM, in keV.

   Note: even when #FloatingPeak::release_fwhm is true (where the fit parameter is a
   dimensionless multiplier on the functional FWHM), this value is the resulting FWHM in keV.
   */
  double fwhm;

  /** The uncertainty of #fwhm, in keV; a value of -1 indicates it was not evaluated. */
  double fwhm_uncert;
};//struct FloatingPeakResult


/** This struct hold the `RelActAutoGui` state, but is defined here because we may want to use the XML
 from the GUI for batch processing, or whatever.
*/
struct RelActAutoGuiState
{
  RelActAutoGuiState();

  std::string note;

  /** Description field for this configuration. Not currently exposed in GUI. */
  std::string description;

  RelActCalcAuto::Options options;
  
    
  bool background_subtract;
  
  bool show_ref_lines;
  double lower_display_energy;
  double upper_display_energy;
  
  /** Returns XML node added; i.e., will have name "RelActCalcAuto" */
  ::rapidxml::xml_node<char> *serialize( ::rapidxml::xml_node<char> *parent ) const;
  void deSerialize( const rapidxml::xml_node<char> *base_node );

  bool operator==( const RelActAutoGuiState &rhs ) const;
  bool operator!=( const RelActAutoGuiState &rhs ) const;

#if( PERFORM_DEVELOPER_CHECKS )
  static void equalEnough( const RelActAutoGuiState &lhs, const RelActAutoGuiState &rhs );
#endif
};//struct RelActAutoGuiState
  
  
struct RelActAutoSolution
{
  struct ObsEff; //forward decleration
  
  RelActAutoSolution();
  
  std::ostream &print_summary( std::ostream &strm ) const;
  
  void print_html_report( std::ostream &strm ) const;
  
  /** Prints the txt version of relative eff eqn. */
  std::string rel_eff_txt( const bool html_format, const size_t rel_eff_index ) const;

  enum class MassFractionCovarianceQuality : int
  {
    Usable,
    Unavailable,
    LocallyUnreliable,
    SpansFeasibleRange
  };

  enum class MassFractionProfileReason : int
  {
    AutomaticWeak,
    Forced
  };

  enum class MassFractionProfileStatus : int
  {
    NotRequested,
    Complete,
    BoundaryLimited,
    NonIdentifiable,
    Failed
  };

  enum class MassFractionProfileEndpointKind : int
  {
    LikelihoodCrossing,
    PhysicalLimit,
    InputConstraintLimit,
    /** The scan stopped at its own synthetic range cap, which is NOT a feasibility statement.

     Only quantities whose fit parameter has no upper bound (a relative activity or an activity
     ratio with no `max_rel_act`) can reach this: the scan needs a finite range, so it caps the
     excursion at ten times the parameter's natural scale - far outside any plausible crossing,
     but an arbitrary choice rather than a limit the data or the input imposes.  Quoting such an
     endpoint as a `PhysicalLimit` would assert a bound that does not exist. */
    ScanRangeLimit
  };

  /** String form of the enums above; returns a static string, so do not delete it.  Report, LLM,
   and text surfaces all quote these, so the spellings are a wire format - do not reword them. */
  static const char *to_str( const MassFractionProfileStatus status );
  static const char *to_str( const MassFractionProfileEndpointKind kind );

  /** Overall usability of the reported mass-fraction uncertainty. */
  enum class MassFractionStatus : int
  {
    Complete,
    BoundaryLimited,
    NonIdentifiable,
    Failed
  };

  struct MassFractionProfileInterval
  {
    double confidence_level = 0.0;
    double delta_chi2 = 0.0;
    double lower = 0.0;
    double upper = 1.0;
    MassFractionProfileEndpointKind lower_kind = MassFractionProfileEndpointKind::PhysicalLimit;
    MassFractionProfileEndpointKind upper_kind = MassFractionProfileEndpointKind::PhysicalLimit;
  };

  struct MassFractionProfileResult
  {
    MassFractionProfileStatus status = MassFractionProfileStatus::NotRequested;
    MassFractionProfileReason reason = MassFractionProfileReason::AutomaticWeak;
    std::vector<MassFractionProfileInterval> intervals;
    size_t num_fits = 0;
    std::string message;
    /** Diagnostic `(fraction, delta-chi2)` samples.  Reports may omit this potentially verbose field. */
    std::vector<std::pair<double,double>> sampled_delta_chi2;
  };

  struct MassFractionResult
  {
    double fraction = -1.0;
    MassFractionStatus status = MassFractionStatus::Failed;
    std::optional<double> covariance_one_sigma;
    MassFractionCovarianceQuality covariance_quality = MassFractionCovarianceQuality::Unavailable;
    std::optional<MassFractionProfileResult> profile;
    bool pu242_correlation_extrapolated = false;
    std::optional<double> uncorrected_fraction;
    /** Human-readable detail explaining the covariance/profile classification. */
    std::string diagnostic;
    /** Compatibility alias retained for callers developed against the initial structured draft. */
    std::string message;
  };
  
  /** Returns the fractional amount of an element (by mass), the nuclide composes, as well as (hopefully) the uncertainty.
   
   @param nuclide The nuclide of interest.
   @param rel_eff_index The relative efficiency index for the nuclide
   @returns The fraction of mass (so between 0.0 and 1.0), the input nuclide is responsible for
            in the solution, as well as the uncertainty, if the covariance matrix is defined.
            Ex., if Eu152 is passed in, and that was the only europium isotope
            then 1.0 will be returned.  If it was a natural uranium problem, and U235 was passed
            in, then the returned value would likely be something like 0.0072
   
   Note: if input is a Pu nuclide, and a Pu242-by-correlation is being applied, the returned value will take this into account; however,
   the uncertainty in Pu242 amount will not be accounted for (currently).
   
   Throws exception if \c nuclide was not in the specified relative efficiency curve, or other errors encountered.
   */
  std::pair<double,std::optional<double>> mass_enrichment_fraction( const SandiaDecay::Nuclide *nuclide,
                                                                   const size_t rel_eff_index ) const;

  /** Rich, bounded uncertainty result for a within-element mass fraction.  Unlike the legacy
   `mass_enrichment_fraction`, this can distinguish a local Gaussian approximation from a
   profile-likelihood interval and can explicitly report non-identifiability. */
  MassFractionResult mass_enrichment_result( const SandiaDecay::Nuclide *nuclide,
                                             const size_t rel_eff_index ) const;

  /** Delta-method gradient of a within-element mass fraction with respect to every fit parameter.

   This is the `u` that `mass_enrichment_result` squares against the covariance to get its one-sigma
   (`sigma^2 = u^T C u`).  It is exposed because comparing two mass fractions FROM THE SAME FIT
   needs their covariance, `u_a^T C u_b`, not just the two variances - see
   `compute_curve_separation_metrics`, where treating two curves' enrichments as independent
   inflated the separation z.

   Returns an empty vector when no covariance is available.  Throws on the same conditions as
   `mass_enrichment_result`. */
  std::vector<double> mass_enrichment_gradient( const SandiaDecay::Nuclide *nuclide,
                                                const size_t rel_eff_index ) const;

  /** Returns the mass ratio of two nuclides.
   
   Throws exception if either input \c nuclide is nullptr, or was not in the problem.
   
   TODO: add uncertainty, via returning pair<double,double>
   */
  double mass_ratio( const SandiaDecay::Nuclide *numerator, const SandiaDecay::Nuclide *denominator, const size_t rel_eff_index ) const;
  

  const NuclideRelAct &nucinfo( const SrcVariant src, const size_t rel_eff_index ) const;
  

  /** Returns the activity ratio of two nuclides, and if possible, the uncertainty of the ratio.

   The uncertainty will not be provided if covariance matrix is empty, or if it is Inf or NaN.

   Throws exception if either input \c nuclide is nullptr, or was not in the problem.
   */
  std::pair<double,std::optional<double>> activity_ratio( const SrcVariant &numerator, const size_t num_rel_eff_index,
                                              const SrcVariant &denominator, const size_t denom_rel_eff_index ) const;


  /** Walks the chain of activity ratio constraints to find the controlling source.

   @param [in,out] src The source to start from.
   @param [in] rel_eff_index The relative efficiency curve index to use.
   @param [out] multiple The multiple to multiply the activity ratio by.
   @returns True if a controlling source was found, false otherwise.
  
   throws exception if \c rel_eff_index or \c src is invalid.
  */
  bool walk_to_controlling_nuclide( SrcVariant &src, const size_t rel_eff_index, double &multiple ) const;

  /** Returns the uncertainty on the activity ratio of two nuclides.
  
  Throws exception if:
  - covariance was not able to be fit
  - either source passed in was not in the problem
  */
  double activity_ratio_uncertainty( SrcVariant numerator, size_t numerator_rel_eff_index, 
                                      SrcVariant denominator, size_t denominator_rel_eff_index ) const;
  
  /** Returns the relative activity of a nuclide.
  
  Please note that the interpretation of this value is a little tortured, as it depends on the relative efficiency curve.

  Throws exception if \c nuclide is nullptr, or was not in the problem.
  
  TODO: add uncertainty, via returning pair<double,double>
  */
  double rel_activity( const SrcVariant &src, const size_t rel_eff_index ) const;

  std::pair<double,double> rel_activity_with_uncert( const SrcVariant &src, const size_t rel_eff_index ) const;


  /** Returns the counts in all peaks for a source in the relative efficency curve.

  Note: it actually returns the sum of peak amplitudes, for all gammas within `m_final_roi_ranges`.

  Throws exception if \c src is nullptr, or was not in the problem, or any counts were inf or NaN.
  */
  double nuclide_counts( const SrcVariant &src, const size_t rel_eff_index ) const;

  /**  Gives the relative efficiency for a given energy. 
  */
  double relative_efficiency( const double energy, const size_t rel_eff_index ) const;
  
  /** Gives the relative efficiency for a given energy, as well as the uncertainty.
   
   Throws exception if covariance matrix is invalid.
   */
  std::pair<double,double> relative_efficiency_with_uncert( const double energy, const size_t rel_eff_index,
                                                            double *unfloored_uncert = nullptr ) const;


  /** A skew parameter's value from the fit, at the spectrum's first-channel lower and last-channel upper
   energies (the same value, for a parameter without an energy dependence) - the convention of
   `Options::fixed_lower_skew` etc. and the peak-fit preferences.

   The fit itself parameterizes an energy-dependent skew parameter by its values at the edges of the
   fitted energy range; these are that line's values at the spectrum's ends, limited to the parameter's
   allowed range (see `clamped`).
   */
  struct SkewParResult
  {
    double lower = 0.0;
    double upper = 0.0;
    bool was_fit = false;

    /** If the parameter was free, but auto-simplify held it (see `m_parameter_fixed_by_model_selection`). */
    bool simplified = false;

    /** If auto-simplify kept the parameter but removed its energy dependence, so it has one value at all
     energies. */
    bool energy_dependence_simplified = false;

    /** If the fitted line left the parameter's allowed range before the spectrum's first or last channel,
     so `lower`/`upper` were limited to that range, and the line through them is not the fitted one. */
    bool clamped = false;
  };

  /** The skew parameters (of `m_options.skew_type`) the fit ended with; empty if there was no skew, or
   no successful fit.
   */
  std::vector<SkewParResult> skew_parameters() const;


  /** Floors a derived-quantity uncertainty when the linearized covariance is known to under-state it.

   The Ceres covariance is over-confident in two situations this catches: the fit is rank-deficient
   and the quantity depends on a dropped near-degenerate direction, so its variance was zeroed (giving an
   absurdly tiny uncertainty / huge pull); and a significant fraction of the quantity's sensitivity
   rides on a parameter pinned at a fit bound, whose variance Ceres reports as ~0 (bounds are ignored by
   the covariance).  In either case the returned uncertainty is floored to a wide fraction of `value`,
   and `m_enrichment_uncert_unreliable` is set.  Otherwise `uncert` is returned unchanged.

   @param value     The nominal derived quantity (e.g. enrichment fraction, rel-eff value).
   @param uncert    Its linearized 1-sigma from `J^T Cov J` (already non-negative).
   @param jacobian  d(value)/d(parameter) in the full/ambient parameter space (same index space as
                    `m_final_parameters` and `m_param_at_bound`).
   @param plausibility_scale  The magnitude an "implausibly small" uncertainty is judged against;
                    <= 0 means use `fabs(value)`.  Needed for quantities whose information content is
                    not proportional to their own value: an enrichment is a mass fraction, so for a
                    nearly-pure component (value ~ 1) the informative scale is the distance to the
                    bound, `1 - value`.  Judging it against `value` instead makes the SAME absolute
                    uncertainty "implausible" for the major isotope while being accepted for the
                    minor one, even though the two are complementary - which produced a fit reporting
                    U238 = 99.3 +- 99 wt% beside U235 = 0.69 +- 0.0089 wt%.
   */
  double reliability_floored_uncert( const double value, const double uncert,
                                     const std::vector<double> &jacobian,
                                     const double plausibility_scale = -1.0 ) const;


  /** Adds one plain-language message per fit parameter that ended at a limit (see `m_param_at_bound`),
   saying which limit, and how much that parameter matters to the main results' uncertainties - and one
   message per main result whose uncertainty `reliability_floored_uncert` actually widened.  Called at
   the end of the solve; idempotent (replaces the messages a previous call added). */
  void compute_bound_limit_messages();




  /** Get the index of specified nuclide within #m_rel_activities and #m_nonlin_covariance. */
  size_t nuclide_index( const SrcVariant &src, const size_t rel_eff_index ) const;

  /** Returns the index of the source activity within `m_final_parameters`.
   
   Age is +1.
  */
  size_t fit_parameters_index_for_source( const SrcVariant &src, const size_t rel_eff_index ) const;
  
  /** Returns result of `RelActCalc::rel_eff_eqn_js_function(...)` or
   `RelActCalc::physical_model_rel_eff_eqn_js_function(...)`
   */
  std::string rel_eff_eqn_js_function( const size_t rel_eff_index ) const;
  
  /** Returns JS function that represents the error bars of RelEffEqn, or "null" string if they arent avaiable. */
  std::string rel_eff_eqn_js_uncert_fcn( const size_t rel_eff_index ) const;
  
  /** Returns the updated energy calibration.
   
   Note: You could instead call `m_spectrum->energy_calibration()` to avoid computing from scratch.
   
   Will throw exception if runs into any issues.
   */
  std::shared_ptr<SpecUtils::EnergyCalibration> get_adjusted_energy_cal() const;

#if( PERFORM_DEVELOPER_CHECKS )
  /** For tests: the chi2 the solve minimized, evaluated at `parameters` (laid out as `m_final_parameters`),
   and, if `num_modelled_peaks` is non-null, how many peaks the ROIs model there - each ROI's own lines, plus
   the lines outside it that it models.  Throws if the solution has no cost function. */
  double objective_chi2( const std::vector<double> &parameters, size_t *num_modelled_peaks = nullptr ) const;
#endif
  
  static std::vector<std::vector<RelActCalcAuto::RelActAutoSolution::ObsEff>>
  fit_free_peak_amplitudes( const RelActCalcAuto::Options &options,
                            const RelActCalcAutoImp::RelActAutoCostFcn *cost_functor,
                            const std::vector<double> &parameters,
                           const RelActCalcAuto::RelActAutoSolution &solution );
  
  enum class Status : int
  {
    Success = 0,
    NotInitiated = 1,
    FailedToSetupProblem = 2,
    FailToSolveProblem = 3,
    UserCanceled = 4,
    /** A finite, feasible, independently stationary result for which the underlying solver did
     not claim normal convergence.  Results are available, but every first-party surface must
     display the accompanying warning. */
    UsableWithWarnings = 5
  };//

  static bool is_usable_status( const Status status )
  {
    return (status == Status::Success) || (status == Status::UsableWithWarnings);
  }
  
  RelActAutoSolution::Status m_status;
  std::string m_error_message;
  std::vector<std::string> m_warnings;
  
  /** True when Ceres reported convergence but rejected every trial step, so this solution is the
   seed it started from rather than a minimum (see the `FunctionToleranceReached` discussion in
   `solve_ceres`).  Callers that re-solve from an incumbent must not accept such a result over the
   incumbent - a warm start that lands on a flat spot would otherwise silently replace a good fit
   with its own starting point. */
  bool m_optimizer_returned_seed = false;
  
  Options m_options;
  
  std::shared_ptr<const RelActCalcAutoImp::RelActAutoCostFcn> m_cost_functor;

  /** The converged `ceres::Problem` this solution came out of, kept alive so a post-fit profile scan
   can run its conditional optimizations in place rather than rebuilding the whole problem for every
   point of every scan.

   Only populated when the solve was told it might profile (see `solve_may_profile`), and cleared
   again before the solution is handed back to a public caller - a returned solution never carries a
   live optimizer problem.  Null at every other time.  Pinning within this problem is the only
   conditional mechanism, so a profile requested with no host reports a structured failed profile
   rather than running some slower engine.
   */
  std::shared_ptr<RelActCalcAutoImp::ProfileConditionalHost> m_profile_host;

  /** The original foreground passed into `solve_ceres(...)`. */
  std::shared_ptr<const SpecUtils::Measurement> m_foreground;
  
  /** The original background passed into `solve_ceres(...)`.

   TODO: right now always using live-time normalization - should account for user-set normalization (e.g., bad or unknown live times)
   */
  std::shared_ptr<const SpecUtils::Measurement> m_background;
  
  /** The final optimizer parameters.  Empirical relative-efficiency blocks use an internal
   fixed-gauge QR basis; use `m_rel_eff_coefficients` for legacy/display/XML coefficients. */
  std::vector<double> m_final_parameters;
  
  /** The uncertainties on the final fit parameters; the sqrt of covariance matrix diagonal.
   Will be empty if covariance matrix failed to compute; otherwise same ordering as
   `m_final_parameters`.
   */
  std::vector<double> m_final_uncertainties;

  /** The scale factors used between what was fit for, and and the physical values (e.g., activity, age, etc.).
   
   If a paramater isnt used (e.g., age of nuclide when age isnt fit), then the scale factor may be 0.0; however,
   the scale factor may not be zero for these cases - (e.g., for energy calibration the scale factor that would 
   be used is returned, event if it is not fit for).
   */
  std::vector<double> m_parameter_scale_factors;
  
  /** The covariance matrix of the fit.
 
   Will be empty if computation of the covariance failed.
   the rows/columns have same size and ordering as `m_final_parameters`.

   Indexed as `m_covariance[row][col]`, by convention.
   */
  std::vector<std::vector<double>> m_covariance;

  /** The covariance matrix, converted to physical units - i.e., multiplied by parameter scale factors, or converted to physical units.

   Will be empty if computation of the covariance failed.

   Indexed as `m_phys_units_cov[row][col]`, by convention.
   */
  std::vector<std::vector<double>> m_phys_units_cov;

  /** Number of near-degenerate Jacobian directions DROPPED from the
   reported covariance (singular-value ratio below the 1e-7 conditioning floor) - i.e.
   `num_free_parameters - effective_parameters` from the post-fit SVD.  Zero for a full-rank fit.  When
   non-zero, a derived quantity (enrichment, rel-eff band) whose variance came out implausibly small is
   depending on a dropped direction and its linearized uncertainty is not trustworthy (it was zeroed,
   not inflated). */
  size_t m_num_rank_deficient_dirs = 0;

  /** Scale-aware tangent-to-ambient map retained from the covariance SVD.

   This is `B = PlusJacobian * D`, stored by ambient row, where `D` is the inverse
   objective-Jacobian column norm.  A genuinely zero Jacobian column receives a
   finite parameter-characteristic diagnostic scale (while still contributing
   zero to the covariance).  A derived quantity with ambient gradient `g` therefore
   has its unit-independent local sensitivity in `B^T g`.  Empty when the
   scale-invariant covariance diagnostic could not be constructed. */
  std::vector<std::vector<double>> m_covariance_equilibrated_tangent_basis;

  /** Ambient forms `B*v` of every right-singular direction omitted by the
   truncated covariance pseudo-inverse.  Projecting a quantity gradient onto
   these vectors determines whether that quantity, rather than merely some
   unrelated fit parameter, depends on the discarded null space. */
  std::vector<std::vector<double>> m_covariance_dropped_directions;

  /** Ambient `B*v` direction belonging to the weakest equilibrated Jacobian
   singular value (or an exact null-space vector).  Its sign is canonicalized by
   the largest ambient component, making it deterministic.  Production basin
   search uses this direction for its weak-direction candidate. */
  std::vector<double> m_weakest_jacobian_direction;

  /** Singular-value ratio for `m_weakest_jacobian_direction`; zero for an exact
   rectangular/null direction, NaN when the SVD diagnostic was unavailable. */
  double m_weakest_jacobian_singular_value_ratio
      = std::numeric_limits<double>::quiet_NaN();

  /** Whether the weakest direction was below the covariance truncation floor. */
  bool m_weakest_jacobian_direction_was_dropped = false;

  /** Per-parameter flag, non-zero if the fitted parameter sits within tolerance of a lower or
   upper bound.  Ceres' covariance ignores active bounds, so a pinned parameter's reported variance is
   meaningless (usually too small).  Size `m_final_parameters.size()`, or empty.  Same (ambient) index
   space as `m_final_parameters`, so a derived quantity's parameter-space Jacobian can be projected onto
   it directly. */
  std::vector<char> m_param_at_bound;

  /** For each parameter flagged in `m_param_at_bound`, the bound it is at: -1 lower, +1 upper, 0 when
   it is flagged without being at a bound (a nuclide judged not present, a little above zero). */
  std::vector<signed char> m_param_bound_side;

  /** Set true when any reported enrichment / derived uncertainty was floored because the quantity
   depends substantially on a dropped rank-deficient direction or a bound-pinned parameter,
   so its linearized uncertainty was under-stated.  Consumers should treat such uncertainties as a wide
   lower bound ("unreliable").  Mutable: set lazily by the const derived-uncertainty accessors. */
  mutable bool m_enrichment_uncert_unreliable = false;


  /** The messages `compute_bound_limit_messages()` placed in `m_warnings`. */
  std::vector<std::string> m_bound_limit_messages;

  /** The short names of the parameters. */
  std::vector<std::string> m_parameter_names;

  std::vector<bool> m_parameter_were_fit;

  /** Per-parameter flag for degrees of freedom removed by selected-basin backward elimination.

   Unlike parameters fixed intrinsically by the input options, these constants are not encoded by
   `m_options`.  Profile-likelihood conditional solves therefore snapshot their canonical names
   and exact values and replay this selected-model policy.  Same ambient ordering as
   `m_final_parameters`; empty until a solve reaches final bookkeeping. */
  std::vector<char> m_parameter_fixed_by_model_selection;
  
  /** This is a spectrum that will be background subtracted and energy calibrated, if those options
   where wanted.
   */
  std::shared_ptr<SpecUtils::Measurement> m_spectrum;
  
  std::vector<float> m_channel_counts;
  std::vector<float> m_channel_counts_uncerts;
  
  /** These are the peaks passed into the #solve function, or if no peaks were passed in, the
   auto-search peaks from the (potentially background subtracted) foreground.
   */
  std::vector<std::shared_ptr<const PeakDef>> m_spectrum_peaks;
  
  std::vector<RelActCalc::RelEffEqnForm> m_rel_eff_forms;
  
  /** The coefficients for the relative efficiency curve(s).

   Empirical curves are always exposed in the legacy equation basis, with their normalization fixed
   to one at the solve's data-independent ROI pivot.  Their absorbed scale is carried analytically by
   the corresponding relative activities; internal QR optimizer coordinates are never persisted.
   * 
   * If Hoerl or external shieldings were shared between Physical Model curves, then the
   * coefficents fit for these values will be copied from the first physical model curve
   * to all the others.
   */
  std::vector<std::vector<double>> m_rel_eff_coefficients;

  /** The covariance matrix of the relative efficiency curve(s), in the same coefficient basis as
   `m_rel_eff_coefficients` (including the exact QR-to-legacy covariance map for empirical curves).
   * 
   * If Hoerl or external shieldings were shared between Physical Model curves, then the
   * covariance matrix entries these values will NOT have been copied from the first 
   * physical model curve to all the others - since I dont think this makes sense.
   */
  std::vector<std::vector<std::vector<double>>> m_rel_eff_covariance;
  
  /** The relative activities of each of the input nuclides.
   
   If a Pu242 correlation method was specified in #Options::pu242_correlation_method, then Pu242
   will NOT be in this variable, see #m_corrected_pu.

   Note: the gamma yields are nominal for the activity/age, and have not had the branching ratio
   uncertainty correction applied (if they were fit for).
   */
  std::vector<std::vector<NuclideRelAct>> m_rel_activities;

  /** Per-curve covariance of the relative-activity parameters (outer index = rel-eff curve index),
   mirroring `m_rel_eff_covariance`.  In raw fit-parameter space (scale factor not applied). */
  std::vector<std::vector<std::vector<double>>> m_rel_act_covariance;
  
  FwhmForm m_fwhm_form;
  std::vector<double> m_fwhm_coefficients;
  std::vector<std::vector<double>> m_fwhm_covariance;
  
  std::vector<FloatingPeakResult> m_floating_peaks;

  /** What the random-sum (pile-up) model (`Options::random_sum_peaks`) came to. */
  struct RandomSumInfo
  {
    /** Effective pulse-pair resolving time (seconds): a line of area `A` and one of area `B` give a sum peak
     of `2*A*B*time/live_time` counts (`A*A*time/live_time` for a line with itself).

     Fit only if a ROI holds a sum of two strong lines (`pileup_time_was_fit`); otherwise this is a typical
     value that was assumed.  The uncertainty is given only for a fitted value, and only if the fit gave one.
     */
    double pileup_time = 0.0;
    bool pileup_time_was_fit = false;
    std::optional<double> pileup_time_uncert;

    /** Counts in the sum peak of a gamma with the strongest fluorescence K x-ray, per count in the gamma's
     own peak.  Fit only if a ROI holds such a sum (`xray_fraction_was_fit`); otherwise zero - the sums with
     x-rays are then not modeled.
     */
    double xray_fraction = 0.0;
    bool xray_fraction_was_fit = false;
    std::optional<double> xray_fraction_uncert;

    /** The element whose K x-rays are summed; null if none. */
    const SandiaDecay::Element *xray_element = nullptr;

    struct Peak
    {
      double energy = 0.0;
      /** The energies summed; the second is an x-ray if `with_xray`. */
      double energy_a = 0.0, energy_b = 0.0;
      bool with_xray = false;
      double counts = 0.0;
    };//struct Peak

    /** The modeled random-sum peaks, largest first. */
    std::vector<Peak> peaks;
  };//struct RandomSumInfo

  std::optional<RandomSumInfo> m_random_sums;

  /** The #Options::OptionRule whose changes were made to the options before they were fit (they are the
   options of #m_options); see #Options::option_rules.  Not set if no rule's conditions held, or none were
   given. */
  struct AppliedOptionRule
  {
    /** Index into the `Options::option_rules` the solve was given. */
    size_t rule_index = 0;

    std::string name;

    /** This solution's values of the rule's conditions' quantities, in the order of the conditions. */
    std::vector<double> condition_values;
  };//struct AppliedOptionRule

  std::optional<AppliedOptionRule> m_applied_option_rule;

  /** The fit peaks.
   
   If energy calibration fitting was selected, these peaks will have been adjusted back to "true" energy.
   
   You would use these peaks for `m_spectrum`.
   
   Will include free-floating peaks (they will have nullptr sources).
   */
  std::vector<PeakDef> m_fit_peaks;
  
  /** Same as `m_fit_peaks`, but with the peaks seperated by relative efficiency curve (they will share peak continua between curves).
   Will not include free-floating peaks.
   */
  std::vector<std::vector<PeakDef>> m_fit_peaks_for_each_curve;
  
  /** The fit peaks, in the energy calibration of the spectrum (i.e., what you would display,
   if you are not updating the displayed spectrum for the adjusted energy cal).
   
   You would use these peaks for `m_foreground`.

   Note: if background subtraction is used, and you want to display the peaks on 
     non-background-subtracted data, please use `m_peaks_without_back_sub`.
   You would use these peaks for `m_foreground - m_background` (i.e., if you do background subtraction, then the continuums would not be correct,
   unless you background subtract from `m_foreground`).
   */
  std::vector<PeakDef> m_fit_peaks_in_spectrums_cal;
  
  /** Same as `m_fit_peaks_in_spectrums_cal`, but seperated by rel eff curve, and not including free-floating peaks. */
  std::vector<std::vector<PeakDef>> m_fit_peaks_in_spectrums_cal_for_each_curve;
  
  /** The fit peaks, in the spectrums cal, but with the continuums adjusted to display the peaks in 
   non-background-subtracted data.  If background subtraction wasnt used to do the fit, then these
   peaks will be the same as `m_fit_peaks_in_spectrums_cal`.
  */
  std::vector<PeakDef> m_peaks_without_back_sub;

  /** The measured rel. eff. for a energy; these are determined after the fit finishes, peaks are clustered (peaks within 1.5 sigma of
   each other are combined), then holding all other things (FWHM, energy cal, etc) constant, the amplitudes are allowed to freely float;
   then the relative efficieciency is determined from this.
   */
  struct ObsEff
  {
    /** Why a point is not trustworthy enough to plot; set by `show_obs_eff_point(...)`.

     The user-facing wording of each reason lives in "InterSpec_resources/app_text/RelEffChart.xml",
     under the ids "obs-eff-excl-...", and is shown in the chart's "omitted points" panel:
      - NoCountsForCurve: this rel. eff. curve has no gammas in this cluster.
      - NonPositiveEff:   the free amplitude fit went negative, so there is no efficiency to plot.
      - Insignificant:    this curve's share of the fit area is not significant compared to its uncertainty.
      - TailLeakage:      most of the counts under this point come from neighboring peaks' tails and the
                          continuum, so a small peak-shape (skew) mismatch would dominate the value.
      - OutsideRoi:       the peak is not fully contained within the ROI, so its area is not fully measured.
     */
    enum class ExclusionReason : int
    {
      NotExcluded,
      NoCountsForCurve,
      NonPositiveEff,
      Insignificant,
      TailLeakage,
      OutsideRoi
    };//enum class ExclusionReason

    /** The effective mean of all the peaks clutered. */
    double energy = 0.0;
    /** The relative efficiency, as determined by the full solution to the problem. */
    double orig_solution_eff = 0.0;
    /** The relative efficiency from the amplitude-unconstrained fit. */
    double observed_efficiency = 0.0;
    /** Uncertainty on #observed_efficiency: the free-fit area (statistical) uncertainty only.  The unmeasurable
     split between rel. eff. curves (see #curve_model_fraction) is deliberately _not_ folded in here - the chart
     conveys that split via point opacity instead, so both curves' points at a shared cluster carry the same
     (statistical) error bar.
     */
    double observed_efficiency_uncert = 0.0;
    /** The scale factor to multiply the peak amplitude fit in the solution, to get what was freely fit for. */
    double observed_scale_factor = 0.0;
    /** The unconstrained fit peak area, over its uncertainty.  This is a cluster-wide (all rel. eff. curves)
     quantity; use #curve_num_sigma_significance to decide if _this_ curve's point should be shown.
     */
    double num_sigma_significance = 0.0;
    double cluster_lower_energy = 0.0, cluster_upper_energy = 0.0;
    double roi_lower_energy = 0.0, roi_upper_energy = 0.0;
    /** The unconstrained fit peak amplitude.  This amplitude includes contributions from all peaks, and all relative efficiency curves. */
    double fit_clustered_peak_amplitude = 0.0;
    double fit_clustered_peak_amplitude_uncert = 0.0;
    /** The starting amplitude */
    double initial_clustered_peak_amplitude = 0.0;
    /** The effective sigma, after clustering all the input peaks together that are within 1.5 sigma of each other.
     This is a second moment (it includes the spread of the clustered peak means), so it is the width used to fit a
     single Gaussian to the blend - it is _not_ the detector resolution; see #resolution_sigma for that.
     */
    double effective_sigma = 0.0;
    /** The amplitude-weighted mean of the clustered peaks' sigmas - i.e., the detector resolution at this energy,
     without the spread of the clustered means folded in.  Used to decide if the peak is contained in the ROI.
     */
    double resolution_sigma = 0.0;
    /** This clusters fraction of all the fit peak counts in the ROI; informational only (see #neighbor_leak_fraction
     for the criteria actually used to reject tail-riding peaks).  A cluster-wide (all curves) quantity.
     */
    double fraction_roi_counts = 0.0;
    /** This rel. eff. curves model share of the cluster: (this curves model counts)/(all curves model counts).

     Will be 1.0 when this curve owns the cluster outright, and smaller when another curve also has gammas here.
     The per-point split between curves is _not_ measurable (co-located lines are perfectly degenerate in the fit),
     so this fraction comes from the model.  The chart uses it to fade a shared point's opacity, roughly showing
     how much each curve contributes at this energy.
     */
    double curve_model_fraction = 1.0;
    /** This curve's share of the freely-fit cluster area: `curve_model_fraction*fit_clustered_peak_amplitude`. */
    double curve_fit_amplitude = 0.0;
    /** Statistical significance of the signal attributed to this curve: #curve_fit_amplitude over the (statistical)
     area uncertainty, i.e. #curve_model_fraction * #num_sigma_significance.  Should be at least a few before we
     bother showing this curve's point on the chart - so a small share of a strong peak is still shown, but a small
     share of a weak peak is dropped.
     */
    double curve_num_sigma_significance = 0.0;
    /** Fraction of the _peak_ counts over this clusters mean +- 1.5*#resolution_sigma that come from neighboring
     fit peaks (their tails), rather than from this cluster; i.e. leak/(own + leak).

     Near 1.0 means the "peak" is mostly somebody else's tail, so a tiny peak-shape (skew) mismatch would swamp
     its area - these are the points we do not want to plot.

     Note the continuum is deliberately _not_ counted as leakage: a well measured peak sitting on a large Compton
     continuum is still a good measurement, and the continuums uncertainty is already carried by
     #fit_clustered_peak_amplitude_uncert, and so by #curve_num_sigma_significance.
     */
    double neighbor_leak_fraction = 0.0;
    /* The mean +- 1-sigma is fully within the ROI */
    bool within_roi = false;
    /** Why this point is not shown; set by `RelActAutoSolution::show_obs_eff_point(...)`. */
    ExclusionReason exclusion_reason = ExclusionReason::NotExcluded;

    /** The peaks, who have had their amplitudes scaled to the unconstrined fit value, who where clustered together.
     Ordered by largest peak first.  Only the peaks belonging to this rel. eff. curve.
     */
    std::vector<PeakDef> fit_peaks;
  };//struct ObsEff

  /** The fit efficiencies for the peaks fit to data, allowing the amplitudes to freely float.
   Each `ObsEff` may be from one to a number of peaks that have been clustered together because they were effectively
   indistiguishable (means within 1.5 sigma is the criteria used).

   Peaks are clustered together (e.g., peaks less than 1.5 sigma from each other are combined), then the amplitudes and continuums
   are re-fit to the data, with all other parameters fixed at thier final fit values.  These peaks give a measure of how far off from the
   relative efficiency curve the data is from the actual solution.

   Will be empty if re-fitting process fails.

   These peaks are seperated by rel eff curve, do not include free-floating peaks, an are in "true" energy calibration of the spectrum.
   */
  std::vector<std::vector<ObsEff>> m_obs_eff_for_each_curve;

  /** Whether an `ObsEff` point is trustworthy enough to plot on the rel. eff. chart, or include in a report.

   Sets `obs_eff.exclusion_reason` to say why, when returning false.

   The intent is to leave out points whose value would be dominated by something other than the peak itself -
   most notably minor gammas riding the tail of a much larger neighboring peak, where a tiny peak-shape (skew)
   mismatch produces a wildly wrong efficiency, ruining the scale of the chart and misleading the user.

   Note: this is applied per-relative-efficiency-curve, using this curve's share of each cluster; a cluster that is
   only a small part of its ROI, but which is well measured and not sitting on a neighbor's tail, _is_ shown.
   */
  static bool show_obs_eff_point( ObsEff &obs_eff );

  /** The minimum `ObsEff::curve_num_sigma_significance` for a point to be plotted. */
  static const double sm_min_obs_eff_significance;

  /** The maximum `ObsEff::neighbor_leak_fraction` for a point to be plotted; above this, most of the counts under
   the point come from neighboring peaks' tails and the continuum, rather than from the peak itself.
   */
  static const double sm_max_obs_eff_leak_fraction;


  /** The ROIs as the caller specified them (i.e., `Options::rois` passed to #solve), before being
   resolved into the fit ROIs of #m_final_roi_ranges.

   #m_options holds the options the final fit actually used, so its `rois` are the resolved ROIs.
   */
  std::vector<RoiRange> m_input_rois;

  /** The ROIs used to compute the final answer: the input ROIs resolved (see
   `RelActCalcAutoRoi::resolve(...)`) into sorted, non-overlapping, `Fixed` ROIs.  An input `Fixed` ROI
   is used exactly as given; the others are sized from the fitted peak shape, and a
   `CanBeBrokenUp` ROI is reduced to its statistically significant lines.
   If computation is not successful, this variable may, or may not, be empty.

   Note: these ROIs are in true energy, not the energy of the spectrum.
   */
  std::vector<RoiRange> m_final_roi_ranges;

  /** How each of #m_final_roi_ranges was derived from #m_input_rois; same size and order as
   #m_final_roi_ranges (when that is filled out). */
  std::vector<RoiResolutionInfo> m_final_roi_info;

  /** The number of times the problem was re-fit because the ROIs sized from the fit peak shape, or the
   automatically chosen continua, differed materially from those of the previous fit.  Always zero if
   every input ROI is `Fixed`, without `RoiRange::auto_continuum`.
   */
  size_t m_num_roi_refits = 0;

  /** These ROIs are in the energy of the spectrum. */
  std::vector<RoiRange> m_final_roi_ranges_in_spectrum_cal;

  /** Deterministic fingerprints of the frozen optimization problem.

   `m_frozen_gamma_membership_hash` covers the canonical curve/source identities, the exact
   gamma-line set each source contributes, and every ROI's energy bounds and fixed
   native-calibration channel window.  Which of those lines a given ROI integrates is a function
   of the fitted parameters (peak-coverage limits), not of the problem, so it is not hashed.  `m_frozen_layout_hash` additionally covers the residual/parameter
   layout, which parameters were held constant and their exact fixed values, every ROI's continuum
   basis (continuum type and channel count - the separable LLS solve is a deterministic function of
   that basis and the fit parameters), and the exact branching-ratio nuisance
   range endpoints and semantic gamma membership.  `m_frozen_model_policy_hash` covers the exact
   canonical name/value policy selected by backward elimination; it remains stable when a profile
   adds its transient equality residual.  The gamma/layout hashes intentionally exclude fitted
   values, pointer addresses, thread count, and caller source ordering.  Equal hashes let
   tests and diagnostics establish that two derivative probes or semantic permutations
   evaluated the same mathematical problem; zero means setup did not progress far enough
   to freeze that part of the problem. */
  std::uint64_t m_frozen_gamma_membership_hash = 0;
  std::uint64_t m_frozen_layout_hash = 0;
  std::uint64_t m_frozen_model_policy_hash = 0;
  
  
  /** This DRF will be the input DRF you passed in, if it was valid and had energy resolution info.
     
   If you passed in a valid DRF, but no energy resolution info, this DRF will have
   the resolution info added.
   
   If you didnt pass in a valid detector, then this will be a generic detector, with rough
   energy resolution derived from the spectrum, or at least the best we could do, before
   the fit.
   
   It may be useful to re-use the DRF on subsequent calls to  avoid the overhead of searching
   for all the peaks and such (although this isnt a garuntee this wont need to be done).
   */
  std::shared_ptr<const DetectorPeakResponse> m_drf;
  
  
  /** If #Options::pu242_correlation_method is not #PuCorrMethod::NotApplicable, then
   the result of the correction for Pu242 will be stored here.
   
   Note: this is a shared ptr just to avoid creating a copy constructor that would be needed
         if we make it a unique ptr...
   */
  std::vector<std::shared_ptr<const RelActCalc::Pu242ByCorrelationOutput<double>>> m_corrected_pu;
  
  /** Provides the input to Pu242 corrections, so you can compare against corrected values.
   
   Note that `mass_enrichment_fraction(...)` returns the corrected Pu fractions, so this is the only way to
   access the uncorrected mass fractions (unless you manually compute from relative activities)
   */
  std::vector<std::shared_ptr<const RelActCalc::Pu242ByCorrelationInput<double>>> m_uncorrected_pu;

  /** One profile-likelihood result, keyed by its full target descriptor so every
   `ProfileTarget::Kind` (and, for ratios, the denominator) is expressible.  The scan payload is
   kind-agnostic: `MassFractionProfileResult` carries the intervals/status/message for whatever
   reported quantity the target names. */
  struct ProfileResultEntry
  {
    Options::ProfileTarget target;
    MassFractionProfileResult profile;
  };

  /** Profile-likelihood results, filled only for automatically weak or explicitly requested
   quantities, after the final ROI/model/basin solve.  Mass-fraction entries also surface through
   `mass_enrichment_result`. */
  std::vector<ProfileResultEntry> m_profile_results;

  /** The entry whose target matches exactly, or nullptr. */
  const ProfileResultEntry *profile_result( const Options::ProfileTarget &target ) const;
  
  /** We will allow corrections to the first following number of energy calibration coefficients.
 
   Implemented for values of 2 or 3; lower channel energy calibration will only ever use up to 2.
   */
  enum : size_t { sm_num_energy_cal_pars = 2 };
  
  /** It seems parameters centered around zero maybe don't work quite as well, we'll center the energy calibration
   parameters at 1, and allow to vary between 0 and 2.
   */
  constexpr static double sm_energy_par_offset = 1.0;
  
  /** We will allow the energy offset to vary by the minimum of +-10 keV, or the maximum of
   `sm_energy_offset_range_floor_keV` and `sm_energy_offset_range_fwhm` times the lower-energy FWHM.
   The +-10 keV cap balances two concerns: a much larger offset lets the fit shift the energy calibration
   far enough to line peaks up with a nuclide that isn't actually in the spectrum (biasing toward fitting
   the wrong nuclide), but too tight a cap won't cover real low-resolution-detector calibration drift.
   (For HPGe this cap is well above the FWHM-based limit, so it only constrains low-res detectors.) */
  constexpr static double sm_energy_offset_range_keV = 10.0;  // Allow +-10 keV offset adjust
  /** If we are off by more than a couple FWHM on the offset, we are likely to be falling into some
   false minima - this has not been investigated. */
  constexpr static double sm_energy_offset_range_fwhm = 2.0;
  /** A floor on the offset allowance: for high-resolution detectors 2 FWHM can be sub-keV, which is
   less than routine field calibration drift, so never allow less than this many keV of offset. */
  constexpr static double sm_energy_offset_range_floor_keV = 2.0;
  
  /** We will allow the energy gain to vary by +-20 keV, or 4 FWHM - whichever is less, at the right side of the spectrum.
   This is arbitrarily chosen.
   */
  constexpr static double sm_energy_gain_range_keV   = 20.0; // Allow up to 20 keV energy range gain adjust
  constexpr static double sm_energy_gain_range_fwhm  = 4.0; //Allow up to 4 FWHM range gain adjust
  
  /** If `sm_num_energy_cal_pars == 3` we will allow up to 5 keV adjustment to quadratic energy range, at the right-hand
   side of the spectrum.
   */
  constexpr static double sm_energy_quad_range_keV   = 10.0;  // Allow 10 keV energy range quad correction
  
  /** With numeric differentiation, we run into an issue where the initial small delta use (e.x. 1.0E-6 of parameter value)
   isnt quite enough to actually have a change (and might even get lost in float precision of energy cal pars) - so we will "fix" this by
   multiplying the change of the value away from `sm_energy_par_offset`, by a multiple like 100, so this way the parameter will
   actually fit.
   We then adjust the limits of the parameter (`sm_energy_offset_range_keV` and `sm_energy_gain_range_keV`) to take
   this into account, so the gain parameter will go between 0.8 and 1.2, for +- 20 keV effect on the spectrum
   */
  constexpr static double sm_energy_cal_multiple    = 100.0;
  
  /** The fit energy calibration adjustments.
   
   To get the effect, in keV to the spectrum (e.g., on right-hand side of spectrum), you would do:
     `(m_energy_cal_adjustments[i]/sm_energy_par_offset - 1)*sm_energy_cal_multiple`
   */
  std::array<double,sm_num_energy_cal_pars> m_energy_cal_adjustments;
  
  /** Whether each energy cal parameter was fit.
   Which parameters are fit are subject to number and energy range of ROIs.
   */
  std::array<bool,sm_num_energy_cal_pars> m_fit_energy_cal;

  size_t m_num_deviations_fit = 0;
  
  /** The fitted deviation pair offsets for non-linear energy calibration.

   Each entry is (anchor_energy_keV, offset_keV).  The offset at lower and upper ROIs is fixed to 0.
   Entries are sorted by anchor energy.

   Only valid if `Options::energy_cal_type` is `EnergyCalFitType::NonLinearFit`.
   */
  std::vector<std::pair<double, double>> m_deviation_pair_offsets;

  /** The index of the first parameter that will be used to adjust the peak amplitude. 
   
   Will be valid only if `m_options.additional_br_uncert > 0.0`.
  */
  size_t m_add_br_uncert_start_index = (std::numeric_limits<size_t>::max)();
  
  /** The energy ranges cooresponding to the additional peak amplitude uncertainty paramaters.
   
   Will only be valid/filled-out if `m_options.additional_br_uncert > 0.0`.
   
   \sa m_add_br_uncert_start_index
   */
  std::vector<std::pair<double,double>> m_peak_ranges_with_uncert;
  
  /** The full *physical* chi-square: sum of squares of all configured data and prior residual rows.

   Twice the objective minimized by Ceres.  The report/GUI display the data-only
   `m_chi2_data`/`m_dof_data` goodness-of-fit instead. */
  double m_chi2;

  /** The number of degrees of freedom in the fit for equation parameters.

   Note: this is the number of physical residual rows (data channels plus the non-data prior rows that
   `m_chi2` sums), minus the number of (estimated effective) fit paramaters - i.e. the DOF matching
   `m_chi2`.  For the data-only goodness-of-fit use `m_dof_data`.
   */
  size_t m_dof;

  /** The data-only chi-square: sum of squares of just the spectrum-channel residual rows (excludes the
   rel-eff anchor, peak-range-uncertainty, and physical-model parameter-prior rows that `m_chi2` includes).
   This is the chi2/dof shown in the report and GUI, and the statistic used to rescale the reported
   covariance/uncertainties by `m_cov_scale`. */
  double m_chi2_data = 0.0;

  /** Degrees of freedom for `m_chi2_data`: number of data channels used, minus the (estimated effective)
   number of fit parameters. */
  size_t m_dof_data = 0;

  /** The data chi-square of each fit ROI - the part of `m_chi2_data` from that ROI's channels - and the
   number of channels it has; same order as `m_final_roi_ranges`.  Both are empty if the fit did not
   get to its final bookkeeping.  There is no per-ROI DOF, since the fit parameters are shared by ROIs.
   */
  std::vector<double> m_roi_chi2_data;
  std::vector<size_t> m_roi_num_channels;

  /** The covariance inflation factor applied to every reported covariance/uncertainty:
   `max(1.0, m_chi2_data/m_dof_data)`.  A value of 1.0 means no inflation (a good or over-fit).
   Variances are multiplied by this; standard deviations by its square root. */
  double m_cov_scale = 1.0;

  /** Number of objective evaluations that occupied the empirical-curve exponential continuation.
   Zero means every evaluated exponent remained in the native exp region. */
  size_t m_exp_continuation_evaluations = 0;

  /** Weighted coefficient of determination: R2 = 1 - m_chi2_data / SS_tot, where SS_tot is the
   inverse-variance-weighted total sum of squares of the data about its weighted mean, taken over the
   same spectrum channels that contribute to `m_chi2_data` (so SS_res and SS_tot are consistent).

   Interpretation - fraction of the (inverse-variance-weighted) variation in the channel counts that
   the fitted model explains, relative to a flat (weighted-mean) baseline.  Range <= 1.0:
     - 1.0  = the model passes through every channel (perfect).
     - For gamma spectra it is normally very close to 1 (the peaks dominate the weighted variance),
       so judge it on the trailing digits: >0.999 excellent, 0.99-0.999 good, <0.99 the model is
       missing real structure.
     - < 0  = the fit is worse than a constant (a failed fit).
   It complements - does not replace - chi2/dof and the p-value (it is less discriminating than they
   are for this kind of data).  NaN if it could not be computed. */
  double m_r2 = std::numeric_limits<double>::quiet_NaN();

  /** 2-norm condition number of the COLUMN-EQUILIBRATED fit Jacobian,
   kappa(J~) = sigma_max / sigma_min with J~ = J * diag(1/||col||) (van der Sluis scaling), from the
   post-fit singular-value decomposition - the same SVD used for the reported covariance
   (equilibrated truncated pseudo-inverse), the rank-deficiency count, and the effective-DOF
   estimate, so all four tell one consistent story.

   Equilibration removes the many decades of spread the raw Jacobian gets from unit choices alone
   (a unit step in an activity parameter moves thousands of Poisson-weighted counts; a nuisance
   parameter moves O(1)), so this kappa measures GENUINE collinearity/degeneracy, independent of
   parameter scaling.

   Interpretation - how well-determined the fit parameters are / how near the inverted normal matrix
   (J~^T J~) is to singular.  Range >= 1.0 (1 = perfectly conditioned); roughly log10(kappa) decimal
   digits of precision are lost in the solution:
     - <~1e4      : well-conditioned.
     - ~1e5-1e6   : some parameters weakly constrained or strongly correlated.
     - >~1e7      : near-degenerate - at least one parameter direction is essentially unconstrained by
                    the data; its uncertainty (and any derived enrichment / rel-eff band that depends
                    on it) is unreliable, and the "rank-deficient" warning fires (cf.
                    `m_num_rank_deficient_dirs`).
     - -> infinity: singular (infinitely many solutions along that direction, or a parameter with no
                    gradient at all - a zero-norm Jacobian column).
   -1.0 if it could not be computed (the SVD failed). */
  double m_jacobian_condition_number = -1.0;

  //-------------------------------------------------------------------------------------------
  // BEGIN: members and functions for MULTIPLE relative-efficiency curves only
  //
  // Everything between here and the "END multi-curve-only" marker below exists solely to describe
  // how well a fit with MORE THAN ONE rel-eff curve separates those curves from each other (the
  // object-inside-an-object case).  For the usual single-curve fit none of it applies:
  // `m_curve_separation_status` stays `NotApplicable`, the vectors stay empty,
  // `m_merged_single_curve_comparison` stays unset, and no separation text is produced on any
  // surface.  If you only care about single-curve relative efficiency, skip to "END
  // multi-curve-only" below.
  //-------------------------------------------------------------------------------------------

  /** How well the data separates the multiple relative-efficiency curves from each other - i.e.
   whether per-curve quantities (activities, enrichments) are individually meaningful, or only their
   combination is.  Decided from the combination of `m_num_rank_deficient_dirs`,
   `m_jacobian_condition_number`, `m_cross_curve_max_corr`, the per-curve aggregation of
   `m_evidence_purity` (a curve is "unanchored" when NO source on it has attributed share >= 0.3 -
   a single blocked source on an otherwise-anchored curve is expected physics and only earns a
   per-source note), and the `m_merged_single_curve_comparison` likelihood-ratio result (a merged
   single curve fitting the data about as well is the most direct "the data does not demand multiple
   curves" signal) - see `finalize_curve_separation_status()` for the exact rule.

   IMPORTANT (2026-07 review grid lesson): high cross-curve correlation ALONE must not be read as
   non-separation - stacked same-nuclide problems show max|corr| >= 0.94 even when the within-curve
   ratios (enrichments) are well determined; the correlation measures the normalization trade, which
   the (already-widened) uncertainties account for. */
  enum class CurveSeparationStatus : int
  {
    /** Single-curve fit, or the metrics could not be computed. */
    NotApplicable,

    /** The curves are constrained relatively independently; per-curve quantities are usable with
     their reported uncertainties.  Includes the "detected distinct" cases (any tier of
     `curves_distinct_basis()`: a clear z >= 3, a marginal z corroborated by the merged single-curve
     fit being rejected, or a decisively large merged-curve delta-chi2 alone) and the benign "a
     single curve would also describe the data, but per-curve values are individually anchored"
     case (see `curve_separation_verdict()`, which words each). */
    WellSeparated,

    /** Some per-curve values are model-mediated: an unanchored curve (no source on it with
     attributed share >= 0.3), and/or a normalization trade on a rank-deficient fit.  NOTE: strong
     detection evidence routes here, never to Degenerate - the verdict must not contradict the
     detection tier.  The apportionment of shared peaks follows from the fitted attenuation
     physics / curve shapes; no statistical prior is involved (the only priors, the opt-in
     "Bias AD" pulls, are off by default). */
    PoorlySeparated,

    /** The data does not distinguish the curves: the merged single curve fits about as well AND the
     split between curves is unmeasured (rank-deficiency, blended evidence, or |corr| > 0.95); or,
     when the merged comparison is unavailable, rank-deficiency together with blended evidence.
     For stacked geometries this is the expected signature of a single material of one enrichment
     (homogeneous slab self-attenuation composes exactly, so stacked same-material layers are
     identical to one thicker layer) - reported as "consistent with a single curve", not as an
     error.  Unreachable when detection evidence is strong. */
    Degenerate,
  };//enum class CurveSeparationStatus

  CurveSeparationStatus m_curve_separation_status = CurveSeparationStatus::NotApplicable;

  /** One cross-curve parameter correlation: between the activities of a source present on two curves,
   or between two curves' shielding areal-density parameters, computed from the off-diagonal blocks of
   `m_covariance` (which nothing previously read).

   Interpretation of |correlation| (also in `compute_curve_separation_metrics()`):
     - < 0.7      : well-separated.
     - 0.7 - 0.95 : caution - quote joint quantities, not per-curve ones.
     - > 0.95     : effectively one normalization degree of freedom between the curves; per-curve
                    activities are not independently meaningful (within-curve *ratios* may still be
                    constrained - see the class doc of `CurveSeparationStatus`). */
  struct CrossCurveCorrelation
  {
    size_t curve_a = 0, curve_b = 0;
    std::string param_a, param_b;  ///< e.g. "Act(U238)", "SelfAttenAD", "ExtAttenAD[0]"
    double correlation = 0.0;      ///< Pearson rho, in [-1,+1]
  };//struct CrossCurveCorrelation

  /** All computed cross-curve correlation pairs (empty for single-curve fits, or if covariance
   was not available). */
  std::vector<CrossCurveCorrelation> m_cross_curve_correlations;

  /** The entry of `m_cross_curve_correlations` with the largest |correlation| (unset when none). */
  std::optional<CrossCurveCorrelation> m_cross_curve_max_corr;

  /** The "attributed share" per (curve, source): the model-counts-weighted mean of the
   energy-cluster ownership fraction (`ObsEff::curve_model_fraction`) over ALL clusters the source
   contributes model counts to - including clusters excluded from the rel-eff chart (an excluded
   shared cluster is exactly the "no independent evidence" situation this must reflect).

   User-facing wording (keep tooltips/legends verbatim with this): for each energy region containing
   the source's peaks, the fraction of that region's counts the fit assigns to this curve, averaged
   weighted by counts.
     - > 0.8     : this source has peaks that are effectively its own on this curve.
     - 0.3 - 0.8 : its peak regions are shared with the other curve(s).
     - < 0.3     : the other curve(s) dominate the regions where this source's peaks fall
                   (counts-weighted), so its amount is determined by the fitted attenuation
                   physics / curve shapes rather than by individually resolved peaks.
   (Same ranges in `compute_curve_separation_metrics()`.  The member keeps its historical name -
   "evidence purity" - for source/JSON compatibility; user-facing text says "attributed share".)
   Empty for single-curve fits or when `m_obs_eff_for_each_curve` was not filled. */
  std::vector<std::map<SrcVariant,double>> m_evidence_purity;

  /** Total modeled peak counts per (curve, source): the sum, over ALL of this curve's obs-eff
   energy clusters, of the source's fit-scaled model peak amplitudes (the weight denominator of
   `m_evidence_purity`).  These are DETECTED counts - peak areas in the measured spectrum, i.e.
   after attenuation and detector efficiency - NOT emitted source counts: two objects emitting
   U238 equally, one shielded by the other, do NOT attribute 50/50; the shielded one gets the
   smaller share, reflecting its actual contribution to the spectrum (source-side quantities are
   the relative activities, reported elsewhere).  For a source present on multiple curves,
   `counts[re] / sum_over_curves(counts)` is the fit's apportionment of that source's detected
   peak counts between the curves - see `source_count_attributions()`.  Same fill conditions as
   `m_evidence_purity`. */
  std::vector<std::map<SrcVariant,double>> m_source_model_counts;

  /** The fit's apportionment of one source's modeled peak counts between the curves it appears on.

   TODO: no uncertainty is quoted on the fractions yet.  A first-order estimate is derivable from
   the cross-curve activity covariance (delta method on f = c_a/(c_a+c_b)), but the counts also
   depend on the shielding/curve-shape parameters, so an honest number needs the full Jacobian
   rows - deferred. */
  struct SourceCountAttribution
  {
    SrcVariant source;
    double total_counts = 0.0;  ///< summed modeled peak counts of the source over all curves
    /** {rel-eff curve index, fraction of `total_counts` on that curve}; fractions sum to 1. */
    std::vector<std::pair<size_t,double>> curve_fractions;
  };//struct SourceCountAttribution

  /** The per-source count apportionment table, from `m_source_model_counts` - only sources present
   on two or more curves (empty otherwise).  Ordered by source name for stable output. */
  std::vector<SourceCountAttribution> source_count_attributions() const;

  /** Detection statistic: for each nuclide present on two curves, the significance of the difference
   of its mass-enrichment fraction between the curves, z = |e_a - e_b| / sqrt(sigma_a^2 + sigma_b^2)
   (sigmas are the D2/D3-widened ones, which the 2026-07 review grid showed are honest).
   z >= ~3 : the data clearly supports the curves having different isotopic compositions;
   1.5 - 3 : marginal;  < 1.5 : not distinguished (which is also the honest answer when a curve's
   enrichment is simply unconstrained - the huge sigma drives z to ~0). */
  struct EnrichmentDiffZ
  {
    size_t curve_a = 0, curve_b = 0;
    SrcVariant nuclide;
    double enrichment_a = 0.0, enrichment_b = 0.0;  ///< mass fractions, in [0,1]
    double sigma_a = 0.0, sigma_b = 0.0;            ///< 1-sigma uncertainties of the above
    double z = 0.0;

    /** False when either fitted enrichment is pinned essentially at the 0 or 1 limit: a bound-pinned
     value carries an understated sigma (Ceres' covariance ignores active bounds), so its z can be
     wildly inflated - e.g. a trace isotope fit to ~1e-10 +- 3e-10 against a well-measured 0.2 %
     produced z = 93 on data where the true compositions were identical.  Also false when either
     value's 1-sigma band reaches 0 or 1: the Gaussian is then cut off by the limit (typically a curve
     whose U238 fit to ~zero, leaving U235 at 97-100 %), which made homogeneous single disks read as
     z = 3-8 detections.  Unreliable entries are shown in the z table (annotated) but never drive
     `curves_detected_distinct()` or the verdict. */
    bool reliable = true;
  };//struct EnrichmentDiffZ

  std::vector<EnrichmentDiffZ> m_enrichment_diff_z;

  /** Result of automatically re-fitting the same data/ROIs with all sources merged onto a single
   rel-eff curve, as a likelihood-ratio-style check of whether the data actually demands multiple
   curves: `delta_chi2 = merged_chi2_data - multi_chi2_data` gained by the multi-curve model's
   `extra_dof_of_multi` additional free curve parameters (counted from the configurations, so a
   parameter that ends at a limit still counts).  Rough reading: delta_chi2 >> extra_dof
   (e.g. by several times sqrt(2*extra_dof)) - the data clearly supports multiple curves;
   delta_chi2 ~ extra_dof or less - a single curve describes the data as well.
   Both chi2 are the data-only chi2 over identical fixed ROIs, so they are directly comparable. */
  struct MergedCurveComparison
  {
    bool valid = false;      ///< merged model built, solved to Success, and chi2/DOF comparable
    std::string message;     ///< why not valid, and/or notes (e.g. constraints dropped in the merge)
    double multi_chi2_data = 0.0, merged_chi2_data = 0.0;
    size_t multi_dof_data = 0, merged_dof_data = 0;
    double delta_chi2 = 0.0;
    int extra_dof_of_multi = 0;

    /** True when `delta_chi2` is within statistical expectation of the multi-curve model's extra
     free parameters, i.e. a single merged curve describes the data about as well.  The
     comparison threshold is scaled by max(1, multi chi2/dof) - the same model-error inflation the
     covariance rescale applies - so a fit sitting on an irreducible model-error floor is not
     misread as demanding multiple curves.  Set by `finalize_curve_separation_status()`; only
     meaningful when `valid`.  (Note: for stacked same-material objects a single summed-areal-density
     slab is EXACTLY equivalent - homogeneous slab attenuation composes - so this being true there
     means "consistent with a single homogeneous object/enrichment".) */
    bool single_curve_adequate = false;

    /** The merged fit's own relative activities, i.e. the composition of the single material that
     best describes the whole spectrum.  Kept because `TiedEnrichmentComparison` needs a candidate
     COMMON composition to tie the curves at, and this is the only estimate of one that does not
     come from the multi-curve fit's own (possibly degenerate) split - which is exactly the case
     where the tied test matters.  Empty when the merged fit did not succeed. */
    std::vector<NuclideRelAct> merged_activities;
  };//struct MergedCurveComparison

  /** Only attempted for multi-curve fits that reach Status::Success; unset otherwise. */
  std::optional<MergedCurveComparison> m_merged_single_curve_comparison;

  /** Result of re-fitting the SAME multi-curve model with the curves' enrichments tied to one
   common value - the direct likelihood-ratio test of "do these objects have different
   compositions?", and the primary detection statistic when the curves share an element.

   Why this exists alongside `MergedCurveComparison`.  The merged null collapses the curves to a
   single rel-eff curve, so it forces one curve SHAPE and one COMPOSITION at the same time.  The
   two-curve alternative then wins partly just by having a second efficiency shape available to
   absorb peak-shape / continuum / efficiency model error, and at high statistics that absorption
   dominates: on the 2026-09 240-min stacked grid the merged Δχ² of physically IDENTICAL disks ran
   7, 144, 230, 377 as the count rate rose, against a 3-sigma bar of ~15.  The tied null keeps every
   curve, every shielding and every shape parameter the alternative has and constrains only the
   enrichment, so both models absorb the same model error and what is left is the composition
   difference.  Measured on the same four identical-disk cases, the tied Δχ² was 2.9, −1.5, 95, 125,
   while a genuinely heterogeneous 3.3/90 pair stayed at 9687.

   Which isotopes are tied: exactly those whose per-curve mass fraction the data actually
   determines on EVERY curve (`MassFractionCovarianceQuality::Usable`).  Tying the rest is actively
   harmful - U234's fitted per-curve values differ by eight orders of magnitude because nothing
   constrains them, so pinning it punishes the null for a parameter the data never measured (tying
   all isotopics gave 123.5 where tying only U235/U238 gave −1.5 on the same spectrum). */
  struct TiedEnrichmentComparison
  {
    bool valid = false;      ///< tied model built, solved to Success, and chi2/DOF comparable
    std::string message;     ///< why not valid, and/or notes (which isotopes were tied, and at what)
    double free_chi2_data = 0.0, tied_chi2_data = 0.0;
    size_t free_dof_data = 0, tied_dof_data = 0;
    double delta_chi2 = 0.0;
    int extra_dof_of_free = 0;

    /** The sources whose cross-curve ratio was tied, and the controlling source they were tied to. */
    std::vector<SrcVariant> tied_sources;
    SrcVariant controlling_source;

    /** True when `delta_chi2` is within statistical expectation of the free model's extra effective
     parameters, i.e. one common enrichment describes the data about as well.  Same
     `max(1, chi2/dof)` model-error scaling as `MergedCurveComparison::single_curve_adequate`; set by
     `finalize_curve_separation_status()` and only meaningful when `valid`. */
    bool common_enrichment_adequate = false;

    /** Set when the tied fit could not even reach the chi2 the MERGED single-curve fit achieved.
     The merged model is essentially a point of the tied model (merged composition on both curves,
     the base curve carrying the activity), so this cannot happen at a proper solution: it means the
     tied fit is not at its own optimum, and since `delta_chi2` is measured from the free fit, the
     shortfall is indistinguishable from - and gets reported as - a composition difference.

     When set, `valid` is false AND no detection is claimed on any other evidence either: the same
     failure to optimize undermines the free fit's per-curve compositions, which is what the
     enrichment-difference z is computed from.  Measured on the 2026-09 corpus: 48 of 154 files
     violated the inequality, 24 of them while reporting a detection - including a single 93 % disk
     whose tied chi2 sat 110 above the merged fit. */
    bool inconsistent_with_merged = false;
  };//struct TiedEnrichmentComparison

  /** Only attempted for multi-curve fits that reach Status::Success and share a determined element
   across curves; unset otherwise. */
  std::optional<TiedEnrichmentComparison> m_tied_enrichment_comparison;

  /** Computes `m_cross_curve_correlations`/`m_cross_curve_max_corr`, `m_evidence_purity`, and
   `m_enrichment_diff_z` from the already-filled `m_covariance`, `m_obs_eff_for_each_curve`, and
   layout accessors; called at the end of `solve_ceres` for multi-curve fits (a no-op for
   single-curve).  The combined status is decided later, by `finalize_curve_separation_status()`. */
  void compute_curve_separation_metrics();

  /** Decides `m_curve_separation_status` from the metrics above plus (when available)
   `m_merged_single_curve_comparison`, and appends the user-facing warning to `m_warnings` when the
   status is PoorlySeparated or Degenerate.  Idempotent (removes its own previous warning first);
   `solve(...)` invokes it on every return path, after the merged single-curve comparison was
   attempted. */
  void finalize_curve_separation_status();

  /** Which evidence tier established that the curves are genuinely distinct (None when not
   established).  See `curves_distinct_basis()` for the three-tier rule. */
  enum class CurveDistinctBasis : int
  {
    None,                   ///< distinctness not established by the data
    /** The tied-enrichment likelihood ratio rejected one common composition (3-sigma-scaled bar).
     Preferred over every tier below whenever `m_tied_enrichment_comparison` is valid: it is the
     only one of them that isolates the composition difference from model error - see
     `TiedEnrichmentComparison`.  A MARGINAL rejection (below the 5-sigma-scaled bar) additionally
     requires the merged single-curve comparison to reject at its own 5-sigma bar, since a two-curve
     fit of a single disk clears the 3-sigma tied bar on noise alone.

     Note this gates only THIS basis, not detection as a whole: a marginal uncorroborated tie declines
     the Tier-0 accept and falls through, so for a non-stacked geometry `ZCorroboratedByMerged` can
     still detect at its own (3-sigma) bar given a reliable marginal z.  That is intended - it is
     separate evidence - but it means "requires 5 sigma" is true of the basis, not of the verdict.
     (For a stacked geometry the short-circuit ends the question first, so it cannot arise there;
     zero occurrences in the validation corpus.) */
    TiedEnrichment,
    ZScore,                 ///< a reliable enrichment-difference z >= 3 (not overruled by the merged fit)
    ZCorroboratedByMerged,  ///< marginal z (>= 1.5) + single-curve fit rejected at the 3-sigma-scaled bar
    MergedOnly,             ///< single-curve fit decisively worse (5-sigma-scaled bar); z table silent or absent
  };//enum class CurveDistinctBasis

  /** The detection tier showing the curves differ; drives `curves_detected_distinct()` and the
   verdict wording (single source, so headline and details cannot disagree):
     - `ZScore`: max reliable `m_enrichment_diff_z` >= 3, unless `merged_overrules_z_detection()`.
     - `ZCorroboratedByMerged`: the merged single-curve fit is rejected (delta-chi2 above the same
       3-sigma-scaled bar `single_curve_adequate` uses) AND a reliable z >= 1.5 points the same way.
       The merged fit forces one curve and one composition, so its delta-chi2 is the proper
       likelihood-ratio combination of all the evidence; the marginal z confirms the direction.
       (Multiple marginal z's are deliberately NOT combined: enrichment z's of the same curve pair
       are strongly anti-correlated - one signal, not several.)
     - `MergedOnly`: delta-chi2 above ~5 sigma of the extra-DOF expectation (scaled by
       max(1, chi2/dof)) with no corroborating z - e.g. configurations with no shared nuclide.
   This evidence takes priority in the separation verdict: it can never be contradicted by an
   "indistinguishable" headline. */
  CurveDistinctBasis curves_distinct_basis() const;

  /** Convenience: `curves_distinct_basis() != CurveDistinctBasis::None`. */
  bool curves_detected_distinct() const;

  /** True when curve `rel_eff_index` has a fitted self-attenuation areal density railed to an
   unphysically large fraction of the ceiling it was actually fit against.  Genuine
   two-curve detections keep self-atten AD <= ~10 g/cm2; a railed value is the fit absorbing a free
   composition degree of freedom in an unconstrained shield rather than describing a real second
   curve.  Value-based on purpose: the solver's at-bound tolerance works out to ~0.5 g/cm2 against the
   default [0, 500] bounds, so a shield that flattens the objective well short of the ceiling (376 of
   500 on the one real single-disk false positive) is not flagged at-bound yet is equally unphysical -
   and this test needs no fit layout, so it also holds on a merged/tied re-fit and in unit tests.

   The ceiling is the curve's own `phys_model_self_atten->upper_fit_areal_density` when the caller set
   one, else `PhysicalModelShieldInput::sm_upper_allowed_areal_density_in_g_per_cm2` (which is what the
   solver itself falls back to when both bounds are left at zero).  Comparing against the global value
   unconditionally would never flag a fit railed against a tighter user bound, and would flag a
   legitimately thick shield in a config whose ceiling really is the global one. */
  bool self_atten_ad_railed( const size_t rel_eff_index ) const;

  /** True when ANY curve's self-atten AD is railed (`self_atten_ad_railed`).  A detection resting on
   such a fit is not evidence of a second curve, so `curves_distinct_basis()` returns None. */
  bool detection_rests_on_railed_self_atten() const;

  /** True when the tied-enrichment comparison rejected one common composition only MARGINALLY (above
   its 3-sigma-scaled bar but below the 5-sigma one) and the merged single-curve comparison did not
   also reject at its own 5-sigma-scaled bar.

   With the usual 2 extra DOF the 3-sigma tied bar sits at delta-chi2 ~8, which a two-curve fit of a
   single object clears on counting noise alone (it has two spare composition DOF and Poisson
   fluctuations to spend them on), so in that marginal band the tied statistic is not informative by
   itself.  The merged comparison tests a DIFFERENT null (one curve AND one composition) and in that
   band it discriminates where the tied statistic does not.

   Not a statistically independent test, and deliberately not described as one: both deltas are
   measured against the same free-fit chi2 on the same data, and across the validation corpus they
   correlate at Pearson r ~ 0.65 (Spearman ~ 0.53).  The rule's value is empirical - requiring the
   second, differently-nulled view removed 3 of 4 false positives at a cost of 1 true detection in a
   80-file corpus - not an appeal to independence.  False when either comparison is missing/invalid,
   and when the merged delta is negative (a bad fit, not evidence of sameness - see
   `merged_overrules_z_detection`): a tie with nothing usable to corroborate it is left to stand,
   since it is then the only evidence available.

   Single source for both the Tier-0 accept in `curves_distinct_basis()` and the reason/verdict text,
   so the decision and its explanation cannot disagree. */
  bool tie_marginal_and_uncorroborated() const;

  /** One machine-readable line for why `curves_distinct_basis()` is None: a railed self-atten AD, a
   tied fit inconsistent with the merged fit that the independent merged/z evidence did not rescue, an
   uncorroborated marginal tie, or (stacked geometry only) a tied fit that was not rejected at all.
   Empty when the curves WERE detected as distinct, and for a None with none of these causes.

   Reported next to the merged delta-chi2, which can be large while the verdict is still None; without
   the reason the two read as a contradiction.  Single source for the CSV/report reason column.

   @param html see `curve_label(...)`. */
  std::string distinct_basis_none_reason( const bool html = false ) const;

  /** Short display label for `m_curve_separation_status`, chosen so the equal-enrichment /
   single-material outcome does not read as an error, and so that the label always states what was
   CONCLUDED rather than only how well-determined the split is: "Distinct curves - per-curve values
   usable", "Distinct curves - see per-nuclide notes", "Not distinguished (per-curve values still
   individually anchored)", "Poorly separated", "Not distinguished (consistent with a single
   curve)", or "NotApplicable".

   Both `WellSeparated` labels describe the same status - the per-curve values are individually
   anchored either way - and differ only in whether `curves_detected_distinct()` fired. */
  const char *curve_separation_display() const;

  /** Display name for a rel-eff curve: the user-assigned quoted name (e.g. "'Inner'") when one is
   set, else "curve N".  Single source for every surface, so warnings/summaries/verdicts all name
   curves the same way.

   @param html if true, special characters of the name, which can be any text, are escaped to be put in HTML. */
  std::string curve_label( const size_t rel_eff_index, const bool html = false ) const;

  /** The per-source caveat for sources whose attributed share is < 0.3 while their curve is still
   anchored by another source's resolved evidence - the expected-physics case (e.g. an inner
   object's low-energy U235 lines absorbed by the outer object).  Names each such source, its
   attributed share, and the fit's count apportionment; empty when no such source exists (or when a
   whole curve is unanchored - then `curve_separation_trigger_text()` carries the message instead).
   Appended by `curve_separation_verdict()`; shared so surfaces cannot drift. */
  std::string blended_source_caveat_text( const bool html ) const;

  /** The tier-1 plain-language separation verdict - the SINGLE source of the verdict wording for
   `print_summary`, the in-code HTML report, and the report templates (exported by
   RelActAutoReport as `curve_separation_verdict`/`_html`).  Data-driven: names the triggering
   source/number, distinguishes stacked ("consistent with a single material of one enrichment -
   stacked layers of the same material are identical to one thicker layer") from side-by-side
   geometry, and always disambiguates "the model" (the fitted attenuation physics / curve shapes -
   never a statistical prior; none is applied unless a shield's opt-in "Bias AD" is checked). */
  std::string curve_separation_verdict( const bool html ) const;

  /** The shared "what the per-curve split actually rests on" clause, used by both the warning text
   and `curve_separation_verdict()`.  One function so the two cannot drift: they were separate copies
   once, and only one of them got the stacked-vs-co-located distinction.

   @param sentence_start capitalizes the leading word; callers supply surrounding punctuation.
   */
  std::string curve_split_basis_text( const bool sentence_start ) const;

  /** Names why the curves are not cleanly separated (blended evidence / trading normalizations /
   rank deficiency / a fit that does not describe the data).  Shared by the warning text and
   `curve_separation_verdict()` for the same anti-drift reason as `curve_split_basis_text()`.

   @param html see `curve_label(...)`.
   */
  std::string curve_separation_trigger_text( const bool html = false ) const;

  /** True when the model is not reproducing the data's structure (weighted R^2 below a floor), so no
   confident statement about the curves is supportable.  Uses R^2 rather than chi2/dof because
   chi2/dof grows with counts - a hotter measurement of the same source is not a worse fit.
   */
  bool poor_fit_quality() const;

  /** True when a usable z >= 3 exists but the single-vs-merged comparison says one curve describes
   the data about as well, so `curves_detected_distinct()` does not claim a detection.

   Surfaces MUST annotate the affected rows: the z table's own legend says "z >= 3 clearly
   different", so leaving a large z unmarked under a "not distinguished" headline reproduces exactly
   the headline-versus-evidence contradiction this reporting exists to prevent.
   */
  bool z_detection_vetoed_by_merged() const;

  /** True when the single-vs-merged comparison is good enough to overrule a z >= 3 composition
   detection.  Deliberately stricter than `MergedCurveComparison::single_curve_adequate` (which is a
   wording flag) - see the implementation comment.
   */
  bool merged_overrules_z_detection() const;

  /** The bracketed note to print after a z value, or empty when the z is used as-is.  Explains the
   ACTUAL reason (pinned at a limit -> understated sigma and inflated z; unconstrained composition ->
   deflated z; overruled by the merged-curve comparison), since one generic sentence for all three
   states a false reason for two of them.
   */
  std::string z_row_annotation( const EnrichmentDiffZ &diff ) const;

  //-------------------------------------------------------------------------------------------
  // END: multi-curve-only members and functions
  //-------------------------------------------------------------------------------------------

  /** A struct to hold information about the Physical Model result of the fit. */
  struct PhysicalModelFitInfo
  {
    /** Info on an individual shielding. */
    struct ShieldInfo
    {
      std::shared_ptr<const Material> material;
      std::optional<double> atomic_number;        /// Will not be present if material
      std::optional<double> atomic_number_uncert; /// Only present if not a material, and AN was fit; sqrt of diagonal of covariance matrix
      bool atomic_number_was_fit;                 /// If AN was fit
      double areal_density;                       /// In PhysicalUnits units
      std::optional<double> areal_density_uncert; /// Only present if AD was fit; sqrt of diagonal of covariance matrix
      bool areal_density_was_fit;                 /// If AD was fit
    };//struct ShieldInfo
    
    /** Self attenuator info will only be present if was input into fit. */
    std::optional<ShieldInfo> self_atten;
    std::vector<ShieldInfo> ext_shields;

    /** If `RelEffCurveInput::shielded_by_other_phys_model_curve_shieldings` was specified, the "outer" curves shieldings
     (both self-atten and external atten) will copied to this variable.
     */
    std::vector<ShieldInfo> shields_from_other_curves;

    /** The empirical-correction form that was fit (None/Hoerl/Chebyshev).  Determines how to interpret
     `hoerl_b`/`hoerl_c` and whether the `corr_*_energy` frame applies.  Must be passed to the
     `RelActCalc::eval_physical_model_eqn`/`..._text`/`..._js_function` calls so the reported/plotted
     correction matches the form that was fit. */
    RelActCalc::PhysModelCorrFcn corr_fcn = RelActCalc::PhysModelCorrFcn::Hoerl;

    // Empirical correction coefficients; only present if a correction (Hoerl or Chebyshev) was fit.
    //  Uncertainties are just sqrt of covariance diagonal.  For `corr_fcn == Chebyshev`, `hoerl_b`/`hoerl_c`
    //  instead carry the two pivot-anchored basis coefficients a1,a2 (and `corr_*_energy` below give the
    //  basis energy reference frame).
    std::optional<double> hoerl_b, hoerl_b_uncert;
    std::optional<double> hoerl_c, hoerl_c_uncert;

    /** Energy reference frame for the basis empirical-correction term (only meaningful when
     `corr_fcn == Chebyshev`): the fit range [lower, upper] and the pivot (log-midpoint) where
     `correction(pivot) == 1`.  Needed to evaluate/plot the correction the same way it was fit. */
    double corr_lower_energy = 0.0;
    double corr_upper_energy = 0.0;
    double corr_pivot_energy = 0.0;

    /** What the cascade-summing correction (`RelEffCurveInput::CascadeSummingInput`) came to. */
    struct CascadeSummingInfo
    {
      /** Distance from the detector's face to the near side of the source (PhysicalUnits). */
      double distance = 0.0;
      bool distance_was_fit = false;

      /** One-sigma range of a fitted distance, from the covariance of the fit; equal to `distance` if not fit,
       or if the uncertainty could not be had.  The upper end is 10 m when the data do not exclude "far away".
       */
      double distance_lower = 0.0, distance_upper = 0.0;

      /** Fraction of all directions in which the source's front sees the detector - what is actually fit. */
      double solid_angle = 0.0;
      std::optional<double> solid_angle_uncert;

      /** The source face radius used to turn the solid angle into a distance (PhysicalUnits; zero for none). */
      double source_radius = 0.0;

      /** False if the detector response had no usable total efficiency, and a generic one was used. */
      bool total_efficiency_from_response = true;

      /** The correction to a line: the factor its full-energy counts were multiplied by. */
      struct LineFactor
      {
        SrcVariant source;
        double energy = 0.0;
        double factor = 1.0;

        /** True if the factor is from the level scheme of the decay that emits the line.  False if that
         decay has no level scheme the calculation could use (its intensities do not balance), and the
         factor is from the pairwise coincidence fractions tabulated with the decay data instead - an
         approximation; on uranium's Pa-234 lines it gives about the measured change with distance, perhaps
         somewhat more.  (For an x-ray line, the pairwise form is for such a decay's capture and conversion
         vacancies.)
         */
        bool from_level_scheme = true;
      };//struct LineFactor

      /** The lines the correction changed, strongest correction first. */
      std::vector<LineFactor> lines;

      /** For each source with any: how many of its corrected lines have `LineFactor::from_level_scheme` false.
       These are weak lines as a rule (for uranium: Pa-234's and Th-231's).
       */
      std::vector<std::pair<SrcVariant,size_t>> num_pairwise_lines;

      /** A coincidence-sum peak in the model. */
      struct SumPeak
      {
        SrcVariant source;
        double energy = 0.0;
        /** Counts of the sum peak. */
        double counts = 0.0;
        /** If the sum lands on a line of the source (adding to it), that line's energy; else zero. */
        double on_line_energy = 0.0;
      };//struct SumPeak

      std::vector<SumPeak> sum_peaks;
    };//struct CascadeSummingInfo

    std::optional<CascadeSummingInfo> cascade_summing;
  };//struct PhysicalModelFitInfo
  
  /** The curve information for Physical Model curves.
   */
  std::vector<std::optional<PhysicalModelFitInfo>> m_phys_model_results;
  
  
  /** The number of evaluation calls it took L-M to reach a solution.
   Only useful for debugging and curiosity.
   */
  int m_num_function_eval_solution;
  
  /** The number of evaluation calls it took to reach a solution, and compute final covariance. */
  int m_num_function_eval_total;
  
  /** This is the total time spent solving the problem; 64 bits, as a slow fit can take longer than an int of
   microseconds holds (36 minutes). */
  std::int64_t m_num_microseconds_eval;
  
  /** This is the total time spent in the `eval(...)` function. */
  std::int64_t m_num_microseconds_in_eval;
};//struct RelActAutoSolution


/** The best point found so far by a `solve(...)` that is still running; see `SolveProgress::provisional`.

 This is NOT a result: it has no uncertainties, the fit may still move a long way from it, and it may come
 from a fit whose answer is later replaced (e.g., by a model comparison).  It is only for showing the user
 where the fit is heading.
 */
struct ProvisionalSolution
{
  /** The chi2 (twice the Ceres cost) at this point; see `SolveProgress::chi2`. */
  double chi2 = std::numeric_limits<double>::quiet_NaN();
  /** See `SolveProgress::dof`. */
  size_t dof = 0;

  /** The peaks of every ROI, sorted by mean, in the foreground's original energy calibration - as
   `RelActAutoSolution::m_fit_peaks_in_spectrums_cal` - so fit to the background-subtracted data, if
   there is a background.
   */
  std::vector<PeakDef> fit_peaks;

  /** If there is a background, `fit_peaks` with their continua re-fit to the foreground (as
   `RelActAutoSolution::m_peaks_without_back_sub`), for showing on the foreground; empty otherwise.
   */
  std::vector<PeakDef> fit_peaks_without_back_sub;

  struct Curve
  {
    std::string name;
    RelActCalc::RelEffEqnForm form = RelActCalc::RelEffEqnForm::LnX;

    /** The relative activities and ages; uncertainties and `gamma_energy_br` are not set. */
    std::vector<NuclideRelAct> rel_activities;

    /** As `RelActAutoSolution::rel_eff_eqn_js_function(...)`; empty if it could not be made. */
    std::string rel_eff_js_fcn;

    /** The mass fraction, within its element, of each uranium and plutonium nuclide of the curve (with the
     Pu-242 correlation correction applied, if one is selected); nuclides it could not be computed for are
     left out.
     */
    std::vector<std::pair<const SandiaDecay::Nuclide *,double>> mass_fractions;
  };//struct Curve

  std::vector<Curve> curves;
};//struct ProvisionalSolution


/** Progress of a `solve(...)`, passed to its optional `progress_fcn`.

 Reports are made synchronously, on the thread calling `solve(...)`, whenever a major step starts and
 after every Ceres iteration of the reported fits - so possibly many times a second; a consumer
 wanting a GUI cadence must throttle itself.  The fit of each phase (and the re-fits a model
 comparison may trigger) report their steps and iterations, but not the trial fits within a step;
 the profile-likelihood scans only report that their phase started (with `step` empty).
 */
struct SolveProgress
{
  /** What `solve(...)` as a whole is doing. */
  enum class Phase : int
  {
    InitialFit,
    /** Re-fitting with ROIs re-sized from the previous fit; `phase_index` of `phase_count`. */
    RoiRefinement,
    /** Comparing against the model without a source that fit to near-zero activity. */
    NestedSourceCheck,
    /** Comparing a multiple rel. eff. curve fit against a single merged curve. */
    MergedCurveComparison,
    /** Comparing a multiple rel. eff. curve fit against one with the same isotopics on every curve. */
    TiedEnrichmentComparison,
    ProfileLikelihood
  };

  /** What the current primary fit is doing. */
  enum class Step : int
  {
    Setup,
    PeakSearch,
    InitialEstimate,
    /** Fits with some parameters held fixed, to get near the solution. */
    PreFit,
    MainFit,
    /** Re-fits from alternate starting points; `step_index` of `step_count`. */
    AlternateStarts,
    /** Backward elimination of unneeded parameters; `step_index` is the round. */
    ModelSimplification,
    Uncertainties
  };

  Phase phase = Phase::InitialFit;
  /** One-based pass within `phase`, or zero if not applicable. */
  size_t phase_index = 0;
  /** Planned number of passes of `phase`, or zero if not applicable. */
  size_t phase_count = 0;

  /** Reset when `phase` changes. */
  std::optional<Step> step;
  size_t step_index = 0;
  /** Zero if unknown or not applicable. */
  size_t step_count = 0;

  /** Ceres iterations so far within `step`, summed over the minimizations it has done. */
  size_t num_iterations = 0;
  /** Lowest chi2 (twice the Ceres cost) seen within `step`, or NaN if none yet.
   This includes the branching-ratio and physical-model prior terms, so is not the data-only chi2
   reported for the final answer.  For PreFit and MainFit it follows the fit converging (the PreFit
   stages hold some parameters fixed); for AlternateStarts and ModelSimplification it comes from
   trial fits that may be discarded, so is not that of the fit being reported.
   */
  double chi2 = std::numeric_limits<double>::quiet_NaN();
  /** Nominal degrees of freedom of the fit `chi2` is from - its residual rows (including the prior rows
   `chi2` includes) less its fit parameters - or zero if not known.  The PreFit stages and
   ModelSimplification hold a few more parameters fixed than this accounts for.
   */
  size_t dof = 0;

  /** When `solve(...)` was entered. */
  std::chrono::steady_clock::time_point start_time;
  /** When this report was made. */
  std::chrono::steady_clock::time_point report_time;

  /** The best point of the current fit, or null if none yet; carried by every report until replaced.

   Only made of the primary fit of the InitialFit and RoiRefinement phases (never of trial fits, comparison
   models, or the profile likelihood): during its PreFit and MainFit steps when it improves, at most about
   once a second (less often if making it is slow); then once more when it finishes, if it improved since;
   and when an alternate start replaces it.  A new pointer means a new snapshot.
   */
  std::shared_ptr<const ProvisionalSolution> provisional;
};//struct SolveProgress

/** The callback must be cheap, and must not throw. */
typedef std::function<void(const SolveProgress &)> SolveProgressFcn;


/**

 @param rel_eff_order The number of energy dependent terms to have in the relative efficiency
        equation (e.g., one more parameter than this will be fit for).
 @param peak_fit_prefs The peak-fit preferences of the spectrum (e.g., `SpecMeas::peakFitDetPrefs()`);
        if null, those of `drf` are used, if any.  Their skew is used if
        `Options::skew_from_peak_fit_prefs` is set.
 @param progress_fcn If non-null, called with the progress of the solve; see `SolveProgress`.

 TODO: right now live-time normalization is always used for background - but users may have overriden this for e.g., bad or unknown live-times
 */
RelActAutoSolution solve( const Options options,
                         std::shared_ptr<const SpecUtils::Measurement> foreground,
                         std::shared_ptr<const SpecUtils::Measurement> background,
                         std::shared_ptr<const DetectorPeakResponse> drf,
                         std::vector<std::shared_ptr<const PeakDef>> all_peaks,
                         const PeakFitUtils::CoarseResolutionType det_type,
                         std::shared_ptr<std::atomic_bool> cancel_calc = nullptr,
                         std::shared_ptr<const PeakFitDetPrefs> peak_fit_prefs = nullptr,
                         const SolveProgressFcn &progress_fcn = nullptr
                         );



}//namespace RelActCalcAuto

#endif //RelActCalcAuto_h
