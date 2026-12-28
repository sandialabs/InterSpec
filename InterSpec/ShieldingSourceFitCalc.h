#ifndef ShieldingSourceFitCalc_h
#define ShieldingSourceFitCalc_h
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
#include <mutex>
#include <memory>
#include <vector>
#include <optional>

#include <boost/function.hpp>

#if( INCLUDE_ANALYSIS_TEST_SUITE || PERFORM_DEVELOPER_CHECKS || BUILD_AS_UNIT_TEST_SUITE )
#include <boost/optional.hpp>
#endif

#include "SpecUtils/DateTime.h"

#include "InterSpec/DetectionLimitCalc.h"


/** Whether the Act/Shield chi/mult chart also shows the peaks NOT used in the fit (only for nuclides
 that are fit sources; drawn hollow and faint, with off-scale ones as a marker at the plot edge), and
 lets the user click a point to toggle whether its peak is used in the fit.  The chart JS draws such
 points whenever the data has them; this decides whether they are computed, and whether clicks toggle.
 */
#ifndef SHIELD_SOURCE_FIT_SHOW_UNUSED_SRC_PEAKS
#define SHIELD_SOURCE_FIT_SHOW_UNUSED_SRC_PEAKS 1
#endif


//Forward declarations
struct Material;

class PeakDef;
class MaterialDB;
class PopupDivMenu;
class DetectorPeakResponse;

namespace SandiaDecay
{
  struct Nuclide;
  struct Element;
}//namespace SandiaDecay

namespace rapidxml
{
  template<class Ch> class xml_node;
  template<class Ch> class xml_document;
}//namespace rapidxml

namespace GammaInteractionCalc
{
  enum class GeometryType : int;
  enum class TraceActivityType : int;
  
  struct PeakDetail;
  struct ShieldingDetails;
  struct SourceDetails;
  struct EffectiveShieldingInfo;
  
  struct PeakResultPlotInfo;
  class ShieldingSourceChi2Fcn;
}//namespace GammaInteractionCalc

namespace ShieldSourcePullTrend
{
  struct TrendResult;
}//namespace ShieldSourcePullTrend

namespace AgeSensitivity
{
  struct AgeConstraint;
}//namespace AgeSensitivity


/** This namespace is structs that represent the data users input in the `ShieldingSelect` class, and the inputs of
 ShieldingSourceDisplay.h/.cpp
 */
namespace ShieldingSourceFitCalc
{

/** Description of one activity/shielding fit parameter.

 Parameter names carry meaning - the fit code and `ShieldingSourceDisplay` both read results
 back by name, and suffixes such as "_FIXED", "_AN", "_thickness" and "_dx"/"_dy"/"_dz" select
 behaviour - so do not rename parameters without updating those readers.
 */
struct FitParameter
{
  std::string name;
  double value = 0.0;

  /** Initial step size: how large a change in this parameter is meaningful.  Zero for
   constant parameters.  This is NOT a fit uncertainty.
   */
  double step = 0.0;

  /** True when the parameter is held constant rather than fitted. */
  bool is_const = true;

  bool has_lower = false, has_upper = false;
  double lower = 0.0, upper = 0.0;
};//struct FitParameter


/** The set of parameters describing an activity/shielding fit.

 Built by `GammaInteractionCalc::ShieldingSourceChi2Fcn::create()` and handed to `fit_model()`.
 Parameter order is meaningful: it matches the order the chi2 function expects its argument
 vector in, and `ModelFitResults::paramValues` comes back in the same order.

 This replaces ROOT::Minuit2::MnUserParameters, which was the interface type while Minuit2
 was the fitter.
 */
class FitParameters
{
public:
  /** Adds a constant (not fitted) parameter. */
  void add( const std::string &name, const double value );

  /** Adds a fitted parameter with an initial step size, and no limits. */
  void add( const std::string &name, const double value, const double step );

  /** Adds a fitted parameter with an initial step size and two-sided limits. */
  void add( const std::string &name, const double value, const double step,
            const double lower, const double upper );

  /** Puts a lower limit on an already-added parameter; throws if the name is not present. */
  void setLowerLimit( const std::string &name, const double lower );

  const std::vector<FitParameter> &parameters() const;

  /** The parameter values, in order. */
  std::vector<double> values() const;

  /** The initial step sizes, in order.  These are not fit uncertainties. */
  std::vector<double> stepSizes() const;

  /** The number of parameters that are fitted (i.e. not constant). */
  size_t numVariable() const;

private:
  std::vector<FitParameter> m_pars;
};//class FitParameters

  /** Enum that classifies the type of source. */
  enum class ModelSourceType : int
  {
    /** A point source at the center of the shielding. */
    Point,
      
    /** A nuclide in the material itself is the source; e.g., a self-attenuating source like U, Pu, Th, etc. */
    Intrinsic,
      
    /** A trace source in a shielding.  Does not effect transport of gammas through the material, but is just a source term. */
    Trace
  };//enum class ModelSourceType
  
  
  struct SourceFitDef
  {
    const SandiaDecay::Nuclide *nuclide = nullptr;
    
    /** The source activity, in units of PhysicalUnits.
     
     Note: for trace-sources, the activity will be retrieved from the shielding definition, as we actually fit for the
          trace-source type quantity (i.e., total OR per cm3, OR per m2, OR per gram).
     
     TODO: right now when fitting from the GUI, we set this activity to the trace source type activity, but when fitting from file, we may have it in total activity - need to rectify this ambigutity, or over-specification that leads to inconsistencies
     */
    double activity;
    
    /** If the activity is fit for.
     
     Note: if source type is `ShieldingSourceFitCalc::ModelSourceType::Intrinsic`, then this value will be false,
     even if a shielding dimension is being fit for.
     */
    bool fitActivity;
    
    //age: in units of PhysicalUnits::second
    double age;
    bool fitAge;
    
    //ageDefiningNuc: specifies if the age of nuclide should be tied to the age
    //  a different nuclide instead.  Will be NULL if this is not the case.
    const SandiaDecay::Nuclide *ageDefiningNuc;
        
    ModelSourceType sourceType;
    
    /** 1-sigma activity uncertainty (only set when representing fit results). */
    std::optional<double> activityUncertainty;
    
    /** 1-sigma age uncertainty (only set when representing fit results). */
    std::optional<double> ageUncertainty;

    /** Set (only for fit results) when the fitted age is only a lower limit: the peaks used can't
     distinguish the fitted age from any older age, past about this age.  `age` stays the numeric
     fitted value; display this as, e.g., "60+ y" (see `AgeSensitivity::lower_limit_age_str`). */
    std::optional<double> ageLowerLimit;
    
#if( INCLUDE_ANALYSIS_TEST_SUITE || PERFORM_DEVELOPER_CHECKS || BUILD_AS_UNIT_TEST_SUITE )
      boost::optional<double> truthActivity, truthActivityTolerance;
      boost::optional<double> truthAge, truthAgeTolerance;
#endif
    
    SourceFitDef();
    
#if( PERFORM_DEVELOPER_CHECKS || BUILD_AS_UNIT_TEST_SUITE )
    static void equalEnough( const SourceFitDef &lhs, const SourceFitDef &rhs );
#endif
    
    virtual void deSerialize( const ::rapidxml::xml_node<char> *parent_node );
    virtual ::rapidxml::xml_node<char> *serialize( rapidxml::xml_node<char> *parent_node ) const;
    
    static const int sm_xmlSerializationMajorVersion;
    static const int sm_xmlSerializationMinorVersion;
  };//struct SourceFitDef
    
  /** Struct holding information corresponding to the `TraceSrcDisplay` class defined in ShieldingSelect.cpp;
   represents information about a trace-source in a shielding (e.g., a volumetric source distributed unifrmly in a shielding
   material, but does not effect the attenuation or density of that material.
   */
  struct TraceSourceInfo
  {
    GammaInteractionCalc::TraceActivityType m_type;
    bool m_fitActivity;
    const SandiaDecay::Nuclide *m_nuclide;
    double m_activity; //units are according to #m_type
    float m_relaxationDistance; //only applicable to #TraceActivityType::ExponentialDistribution
    
    TraceSourceInfo();
    void serialize( rapidxml::xml_node<char> *parent_node ) const;
    void deSerialize( const rapidxml::xml_node<char> *shield_node );
    
#if( PERFORM_DEVELOPER_CHECKS || BUILD_AS_UNIT_TEST_SUITE )
    static void equalEnough( const TraceSourceInfo &lhs, const TraceSourceInfo &rhs );
#endif
  };//struct TraceSourceInfo

  
  /** Holds the information corresponding to the `ShieldingSelect` widget. */
  struct ShieldingInfo
  {
    /** The geometry of the shielding.
     If a generic material, then must be #GammaInteractionCalc::GeometryType::NumGeometryType.
     */
    GammaInteractionCalc::GeometryType m_geometry;
    
    /** Wether is a generic shielding (i.e., no physical extent, but specified by atomic number and areal density),
     or a physical shielding, that should have a valid material.
     */
    bool m_isGenericMaterial;
    
    /** A kinda vestigial variable that indicates if the user input that made this info was Shielding/Source fit tool,
     or somewhere else where fitting the material dimensions or AN/AD wasnt intended.
     */
    bool m_forFitting;
    
    /** Material shielding is made out of; will be nullptr if generic material. */
    std::shared_ptr<const Material> m_material;
    
    /** Dimensions of this shielding; the meaning of the entries differs depending on the geometry,
     or if a generic material.
     
     Spherical: ['Thickness', n/a, n/a]
     Cylinder:  ['Radius','Length',n/a]
     Rectangle: ['Width','Height','Depth']
     Generic:   ['AtomicNumber','ArealDensity',n/a]
     
     Note that Length, Width, Height above refer to thicknesses, not absolute dimensions - i.e., for the first (inner-most) layer, it would
     be the half-Length, half-Length, etc.  For subsequent layers, its the thickness in the respective dimensions.
     */
    double m_dimensions[3];
    bool m_fitDimensions[3];
    
#if( INCLUDE_ANALYSIS_TEST_SUITE || PERFORM_DEVELOPER_CHECKS || BUILD_AS_UNIT_TEST_SUITE )
    boost::optional<double> m_truthDimensions[3];
    boost::optional<double> m_truthDimensionsTolerances[3];
    std::map<const SandiaDecay::Element *,std::map<const SandiaDecay::Nuclide *,std::pair<double,double>>> m_truthFitMassFractions;
#endif
    
    // Self-atten source stuff
    
    /** Nuclide mass-fractions are only fit within the same element, and they are constrained to be the sum fraction
     of all the nuclides, for that element, that are being fit.
     
     That is, if you have {{I131, 0.1}, {I124,0.01},{Cs131,0.01},{Cs137,0.02}} (and 0.89 stable I127, and 0.97 Cs133), then
     if you fit mass fractions, I131+I124 will always sum to be 0.11 fraction of the Iodine, and Cs137+Cs131 will always
     sum to be 0.03 of the Cesium.
     
     We will map from Element to nuclides to reinforce that the mass fractions are per-element, not for the whole material.
     
     A nuclide with a value of nullptr, indicates the fraction of other nuclides is being varied.
     
     TODO: move away from using the `tuple`, and make a proper struct
     */
    std::map<const SandiaDecay::Element *,std::vector<std::tuple<const SandiaDecay::Nuclide *,double,bool>>> m_nuclideFractions_;
    
    /** The elements whose nuclides added up to more than 101% of the element in the XML read by #deSerialize, and what they added
     up to (e.g., 1.13); they were scaled to add up to one.  What uses the shielding should tell the user, as activities are lower
     than when it was saved.  Only happens for XML from before version 0.4; not written by #serialize.
     */
    std::map<const SandiaDecay::Element *,double> m_scaledFractionSums;
    
    // Trace-source stuff
    std::vector<TraceSourceInfo> m_traceSources;
    
    
    ShieldingInfo();
    
    rapidxml::xml_node<char> *serialize( rapidxml::xml_node<char> *parent_node ) const;
    
    /** Reads what #serialize wrote.
     
     @param scaled_nuclides If non-null, the self-attenuating source nuclides whose mass fractions had to be scaled down are
            added to it, with the factor they were scaled by.  This only happens for XML from before version 0.4, whose fractions
            could come to more than all of the element; an activity saved with that XML must be scaled the same.
     */
    void deSerialize( const rapidxml::xml_node<char> *shield_node,
                      std::map<const SandiaDecay::Nuclide *,double> *scaled_nuclides = nullptr );
    
    /** Encodes current tool state to app-url format.  Returned string is just the query portion of URL;
     so will look something like "V=1&G=S&D1=1.2cm", and it will not be url-encoded.
     
     TODO: Currently does not encode self-attenuating source, trace-source information, or "truth" values.
     */
    std::string encodeStateToUrl() const;
    
    void handleAppUrl( std::string query_str );
    
#if( PERFORM_DEVELOPER_CHECKS || BUILD_AS_UNIT_TEST_SUITE )
    /** Throws exception if the two shieldings are not equal. */
    static void equalEnough( const ShieldingInfo &lhs, const ShieldingInfo &rhs );
#endif
    
    static const int sm_xmlSerializationMajorVersion;
    static const int sm_xmlSerializationMinorVersion;
  };//struct ShieldingInfo
  
  
  /** Struct to capture uncertainties associated with fi*/
  struct FitShieldingInfo : ShieldingInfo
  {
    /** 1-sigma uncertainties of fit dimensions or AN/AD. */
    double m_dimensionUncerts[3];
    
    /** 1-sigma uncertainties for fit mass fractions.
     nullptr nuclide indicates the "other" non-source component of the element.
     */
    std::map<const SandiaDecay::Element *,std::map<const SandiaDecay::Nuclide *,double>> m_nuclideFractionUncerts;
    
    /** 1-sigma uncertainties for fit trace source activities (duplicate information available within #SourceFitDef when populated with fit results) */
    std::map<const SandiaDecay::Nuclide *,double> m_traceSourceActivityUncerts;
    
    FitShieldingInfo();
  };//struct FitShieldingInfo : ShieldingInfo
  
  
  /** Which detector-efficiency model to apply during the activity/shielding fit - to the
   VOLUMETRIC (trace and self-attenuating) sources' per-element efficiency, AND to the point
   sources at the assembly centre: one resolution picks one response for every emitter in the
   problem (see `ShieldingSourceChi2Fcn::resolveVolumetricEffMethod` and `pointSourceFepEff`).

   Historically the volumetric integrand only ever used the flat-disk solid angle (times the
   intrinsic efficiency), the far-field approximation - wrong at short standoff and inconsistent
   with the point path, which was already evaluating the DRF's CeeLo response per angle when it had
   one.  The name is historical; the choice governs both source kinds.
   */
  enum class VolumetricEffMethod : int
  {
    /** Pick the highest-fidelity method the DRF supports: MC transfer if the
     DRF carries a full-MC CeeLo response, else EFFTRAN transfer if a transfer
     anchor can be built from it, else flat-disk. */
    Auto,

    /** Evaluate the DRF's stored full-MC `ceelo::DetectorResponse` per element
     (`eps_fep_at` at the face-referenced position, CeeLoUtils::sourcePositionFromFace): near-field
     distance factor and
     off-axis eta.  Falls back to FlatDisk (with a calc-log note) if the DRF
     has no MC response. */
    MCTransfer,

    /** Build a deterministic EFFTRAN-style transfer response anchored on the
     DRF's measured (or curve-sampled) efficiency, and evaluate it per element.
     Falls back to FlatDisk (with a calc-log note) if no transfer anchor can be
     built. */
    EffTran,

    /** Legacy behavior: flat-disk fractional solid angle times the intrinsic
     efficiency; bit-for-bit unchanged from before this option existed. */
    FlatDisk,

    /** Evaluate the full-energy-peak efficiency grid imported from a Genie/ISOCS .par file
     (see `DetEffG2kPar::isGridResponse`) as-is.  The grid carries no total efficiency of its own;
     it has one only if a Monte-Carlo total was attached (`DetEffG2kPar::attachTotalEfficiency`).
     What `Auto` picks for such a DRF; for any other DRF falls back to what `Auto` would pick, with
     an error. */
    ImportedGrid
  };//enum class VolumetricEffMethod

  /** The detector-efficiency model the POINT sources of a fit were evaluated with.  The same
   resolution that picks #VolumetricEffMethod picks this (one model per fit - see
   `ShieldingSourceChi2Fcn::pointSourceFepEff`), so the two are reported side by side in the
   calc log.
   */
  enum class PointEffModel : int
  {
    /** No usable detector response: the solid angle of a 1 cm disk stands in (legacy). */
    NoDetector,

    /** Fixed-geometry DRF: the intrinsic curve already is the whole answer. */
    FixedGeomIntrinsic,

    /** The resolved CeeLo response - the DRF's own MC / transfer, or an EFFTRAN transfer built for
     this fit - evaluated at the source position through a ray fan traced once per fit. */
    Response,

    /** Intrinsic curve times the flat-disk solid angle (an explicit Flat-disk request, or a DRF
     that carries neither a response nor a geometry). */
    FlatDisk
  };//enum class PointEffModel

  /** How the detector-efficiency uncertainty is used by the Activity/Shielding fit.

   The DRF may carry efficiency-uncertainty information (a Monte-Carlo-parameterized
   response's covariance, or a #DetectorEfficiencyUncert), giving a fractional efficiency
   covariance among the fit peaks that is typically strongly correlated between nearby
   energies.  This enum selects whether, and how, that band is used.  See
   #ShieldingSourceFitOptions::drf_uncert_method.
   */
  enum class DrfUncertaintyMethod : int
  {
    /** State 1: statistics-only fit.  Only per-peak counting uncertainty is used; the
     efficiency band is ignored entirely.  Reported covariance and chart pulls are
     stat-only.  Bit-identical to before any efficiency-uncertainty option existed. */
    None = 0,

    /** State 2 (default): the central (best-fit) values are bit-identical to #None, but the
     reported parameter uncertainties are inflated by the efficiency band via a numeric
     eigen-mode delta/sandwich method (re-solving the stat-only fit under per-mode efficiency
     perturbations and accumulating the parameter scatter).  Chart pulls stay stat-only, so
     the residual chart still straddles zero.  This is what most users want: the efficiency
     uncertainty widens the answer's error bar without moving the answer. */
    ErrorPropagation = 1,

    /** State 3: fold the correlated efficiency covariance into the fit likelihood (GLS),
     whitening the residuals by the Cholesky factor of the TOTAL per-peak covariance
        Sigma = diag(peak-stat^2) + diag(counts) . C_eff . diag(counts),
     rebuilt from EXPECTED (model) counts via an iterated-GLS fixed point to avoid Peelle's
     Pertinent Puzzle.  A common-mode efficiency error then maps ~1:1 onto activity (it is
     NOT averaged down by sqrt(Npeaks)).  The central value MAY legitimately move when peaks
     are mutually inconsistent under the band, and the marginal chart pulls sit coherently
     off-zero; the chart annotates the coherent shift. */
    Likelihood = 2
  };//enum class DrfUncertaintyMethod


  /** Which detector-efficiency uncertainty a fit actually used - for reports and the GUI, so it is
   visible whether one was, and what kind.  See #ModelFitResults::drf_uncert_used.
   */
  enum class DrfUncertUsed : int
  {
    /** Statistics only: #DrfUncertaintyMethod::None, or the DRF reports no uncertainty here. */
    None = 0,

    /** The uncertainty the DRF states of its own, plus any geometry-model envelope. */
    Stated = 1,

    /** The DRF states none, so only the geometry-model envelope of its response was used; the
     assumed uncertainty it also reports was left out (see
     #ShieldingSourceFitOptions::drf_uncert_include_assumed). */
    GeometryModelOnly = 2,

    /** The DRF states none, and the assumed uncertainty it reports was used, as requested. */
    IncludesAssumed = 3
  };//enum class DrfUncertUsed

  /** Stable identifier for a #DrfUncertUsed value (e.g. "GeometryModelOnly"), as batch JSON gives it. */
  const char *drfUncertUsedName( const DrfUncertUsed used );

  /** Stable identifier for a #DrfUncertaintyMethod value ("None", "ErrorPropagation", "Likelihood"). */
  const char *drfUncertMethodName( const DrfUncertaintyMethod method );

  /** A time - nominally before the measurement - that fitted activities are additionally quoted at;
   e.g., the end of an irradiation, a release time, or the time of another measurement.

   Does not affect the fit itself; see #compute_back_decay for what is computed.
   */
  struct BackDecaySpec
  {
    enum class Mode : int
    {
      /** `duration` before the measurement start (a negative duration is after it). */
      DurationBeforeMeas,

      /** The absolute time `date`, in the same time base as the spectrum file start time. */
      DateTime
    };//enum class Mode

    bool enabled = false;
    Mode mode = Mode::DurationBeforeMeas;

    /** How long before the measurement start the reference time is, in PhysicalUnits; only used for
     #Mode::DurationBeforeMeas.
     */
    double duration = 0.0;

    /** The reference time for #Mode::DateTime; "special" (see SpecUtils::is_special) when not set. */
    SpecUtils::time_point_t date{};

    /** How long before `meas_start` the reference time is (negative if after it), in PhysicalUnits.

     Throws std::runtime_error, with a user-facing message, in #Mode::DateTime if `date` or
     `meas_start` is not a valid time.
     */
    double time_before_meas( const SpecUtils::time_point_t &meas_start ) const;

    /** The reference time; special if it can not be determined (e.g., #Mode::DurationBeforeMeas with
     an unknown `meas_start`).
     */
    SpecUtils::time_point_t reference_time( const SpecUtils::time_point_t &meas_start ) const;

    /** True if nothing has been entered, in which case it is not serialized. */
    bool is_default() const;

    bool operator==( const BackDecaySpec &rhs ) const;
    bool operator!=( const BackDecaySpec &rhs ) const;

    /** Writes a <BackDecay> node under `parent_node`, unless #is_default. */
    void serialize( rapidxml::xml_node<char> *parent_node ) const;

    /** Reads the <BackDecay> node under `parent_node`; resets to default (not enabled) if there is
     not one, or it can not be read (it is skipped, rather than failing the whole model, since this
     option does not affect the fit). */
    void deSerialize( const rapidxml::xml_node<char> *parent_node );

  private:
    /** Reads `base_node`, the <BackDecay> node; throws if it is invalid. */
    void deSerializeNode( const rapidxml::xml_node<char> *base_node );
  };//struct BackDecaySpec


  /** How well the activity at a #BackDecaySpec reference time could be determined. */
  enum class BackDecayStatus : int
  {
    /** The activity at the reference time was determined. */
    Ok,

    /** So many half-lives separate the reference time from the measurement, that the nuclide's
     activity then has no measurable effect now; see
     DecayBatchCalc::sm_min_back_decay_surviving_fraction.
     */
    DecayedAway,

    /** A fitted ancestor of this nuclide is #DecayedAway, and that ancestor's unknown amount at the
     reference time would have grown into this nuclide, so this nuclide's activity then is not
     determined by the measurement either.
     */
    DependsOnUndetermined
  };//enum class BackDecayStatus

  /** Stable identifier for a #BackDecayStatus (e.g., "DecayedAway"), as JSON gives it. */
  const char *backDecayStatusName( const BackDecayStatus status );


  /** The activity of one fitted source at a #BackDecaySpec reference time. */
  struct BackDecaySourceResult
  {
    const SandiaDecay::Nuclide *nuclide = nullptr;

    BackDecayStatus status = BackDecayStatus::Ok;

    /** The source's activity at the measurement start (`SourceFitDef::activity`, as total activity). */
    double activity_now = 0.0;

    /** The source's own share of activity at the reference time - i.e., the same split the fit uses,
     where a nuclide's activity excludes what other fitted sources grow into it.  Zero unless
     `status` is #BackDecayStatus::Ok; may be negative when in-growth from a fitted ancestor exceeds
     the fitted activity (see `note`).
     */
    double activity = 0.0;

    /** Uncertainty of `activity`, if the input activity (or age) had an uncertainty. */
    std::optional<double> activity_uncertainty;

    /** `activity / activity_now`; zero if `activity_now` is zero or `status` is not Ok.  Multiplies
     any other expression of the source's activity (e.g., a trace sources per-volume activity).
     */
    double ratio = 0.0;

    /** Half-lives of this nuclide from the reference time to the measurement (negative if after). */
    double half_lives = 0.0;

    /** The source's age at the reference time, as the calculation pairs it with `activity` (zero when
     the source is taken as pure then): `activity` of #nuclide aged this long (as
     SandiaDecay::NuclideMixture::addAgedNuclideByActivity takes them) is the source at the
     reference time, and decaying the sources from there reproduces what was fit (e.g., to show
     the decay in the decay tool).  The age at the measurement is `age_at_ref + time_before_meas`.
     */
    double age_at_ref = 0.0;

    /** Whether another fitted source is an ancestor of this nuclide (so their values are coupled). */
    bool has_fitted_ancestor = false;

    /** A user-facing note; the reason, if `status` is not Ok, otherwise any caveat (empty if none). */
    std::string note;
  };//struct BackDecaySourceResult


  /** Activities of fitted sources at a #BackDecaySpec reference time; see #compute_back_decay. */
  struct BackDecayResults
  {
    BackDecaySpec spec;

    /** The measurement (spectrum) start time; special if unknown. */
    SpecUtils::time_point_t meas_start{};

    /** The reference time; special if it can not be determined. */
    SpecUtils::time_point_t ref_time{};

    /** How long before the measurement start the reference time is (negative if after), in PhysicalUnits. */
    double time_before_meas = 0.0;

    /** One entry per source, in the order given to #compute_back_decay; empty if `error` is set. */
    std::vector<BackDecaySourceResult> sources;

    /** Caveats that apply to the result as a whole. */
    std::vector<std::string> warnings;

    /** Set if nothing could be computed (e.g., a reference date/time with an unknown spectrum start). */
    std::string error;

    /** Returns the entry for `nuc`, or nullptr if there is not one. */
    const BackDecaySourceResult *source( const SandiaDecay::Nuclide *nuc ) const;
  };//struct BackDecayResults


  /** Computes each source's activity at the `spec` reference time, from the activities and ages in
   `sources` (which, for trace sources, must be total activities) at the measurement start `meas_start`.

   Each fitted source is a parent nuclide with its own progeny in-grown over its age.  Moving the
   reference time later than the measurement just decays each source on its own.  Moving it earlier
   must account for fitted sources that are descendants of other fitted sources (e.g., Te132 and
   I132): when an ancestor's age is shorter than the back-decay time, it is taken as pure at the
   reference time, and the in-growth it has made since is subtracted from the descendant rather than
   being scaled up with it.  These are solved together with DecayBatchCalc::solve_past_activities.

   `interference_correction` is #ShieldingSourceFitOptions::multiple_nucs_contribute_to_peaks: when
   true a source's fitted activity excludes what other sources grow into that nuclide (that in-growth
   is modeled separately), and when false it is taken to be all of the nuclide's activity - so the
   other fitted sources are taken as pure at the reference time (or, for a later reference time, at
   the measurement), and their in-growth in between is subtracted (or added).

   Uncertainties are propagated from each source's activity and age uncertainties, neglecting
   correlations between them (only the diagonal of the fit covariance is available).

   Does not throw; a whole-calculation failure is put in BackDecayResults::error, and per-nuclide
   problems (e.g., too many half-lives) in each source's status and note.  Does not look at
   `spec.enabled`.
   */
  BackDecayResults compute_back_decay( const std::vector<SourceFitDef> &sources,
                                       const BackDecaySpec &spec,
                                       const SpecUtils::time_point_t &meas_start,
                                       const bool interference_correction );

  /** Formats a back-decay reference (or measurement) time as "2019-12-28 12:00:00" (fractional
   seconds only if non-zero), which SpecUtils::time_from_string reads back; empty if `t` is special.
   */
  std::string back_decay_time_str( const SpecUtils::time_point_t &t );


  /** The random-summing (pile-up) correction of #ShieldingSourceFitOptions::random_sum.

   With a pulse-pair resolving time tau, and a true (input) pulse rate n, each full-energy event is
   lost to summing with another pulse with probability 1 - exp(-2 tau n); n comes from the recorded
   rate R = n exp(-tau n) (pulses that pile up are recorded as one).  Two lines of observed rates R1
   and R2 sum into a peak at E1+E2 at about 2 tau R1 R2 (a line with itself at tau R1^2), times
   SumPeakUtils::pileup_sum_in_factor, which makes it exact at high rates.  The loss is
   nearly the same for every peak, so it can not be told from a lower activity: tau is only
   determined by sum peaks (PeakDef::isSumPeak) in the fit, or else must be entered.
   */
  struct RandomSumSpec
  {
    /** Whether to correct for random summing: expected peak counts are reduced by the loss,
     random sums of the peaks' photons are added to the peaks they land in, and sum peaks marked
     for the fit (PeakDef::useForShieldingSourceFitAsSumPeak) are fit too.
     */
    bool enabled = false;

    /** Whether to fit #resolving_time; possible only with at least one usable sum peak in the fit,
     otherwise #resolving_time is used as is. */
    bool fit_time = true;

    /** The pile-up resolving time, PhysicalUnits; the starting value when fit, and updated with the
     fit value by the GUI.  Zero (or less) is "not known": no correction unless it is fit. */
    double resolving_time = 0.0;

    /** True if nothing has been entered, in which case it is not serialized. */
    bool is_default() const;

    bool operator==( const RandomSumSpec &rhs ) const;
    bool operator!=( const RandomSumSpec &rhs ) const;

    /** Writes a <RandomSumming> node under `parent_node`, unless #is_default. */
    void serialize( rapidxml::xml_node<char> *parent_node ) const;

    /** Reads the <RandomSumming> node under `parent_node`, or resets to default if none. */
    void deSerialize( const rapidxml::xml_node<char> *parent_node );
  };//struct RandomSumSpec


  /** What a fit that corrects for random summing found; see #RandomSumSpec. */
  struct RandomSumResults
  {
    /** The resolving time used (PhysicalUnits), whether it was fit, and its uncertainty if so. */
    double resolving_time = 0.0;
    double resolving_time_uncert = 0.0;
    bool time_was_fit = false;

    /** The upper bound the fit held the time under (dead time per recorded count, or 50 us). */
    double resolving_time_upper = 0.0;

    /** The total recorded count rate, per live-time second (PhysicalUnits), and the fraction of
     full-energy events lost to summing, 1 - exp(-2 tau n) (n the true rate R implies), with its
     uncertainty. */
    double total_rate = 0.0;
    double loss_fraction = 0.0;
    double loss_fraction_uncert = 0.0;

    /** A sum peak used in the fit. */
    struct SumPeak
    {
      double mean = 0.0;           ///< keV
      double energies[2] = { 0.0, 0.0 };
      std::string label;           ///< the peak's source label, if any
      double observed_counts = 0.0, observed_uncert = 0.0;
      double expected_counts = 0.0;
      double random_counts = 0.0;  ///< tau*K
      double cascade_counts = 0.0; ///< from the fit nuclides' decay cascades
      double line_counts = 0.0;    ///< from real lines of the fit nuclides at its energy
      double num_sigma_off = 0.0;

      /** The resolving time that would make random summing account for what the peak has beyond
       its cascade and line counts (PhysicalUnits); negative if it can not be given. */
      double implied_resolving_time = -1.0;
    };//struct SumPeak

    std::vector<SumPeak> sum_peaks;

    /** Notes on the sum peaks: those marked for the fit that could not be used, and why, cautions
     about those used that may not be modelled well, and (after the fit) those that disagree with
     the rest, or are mostly cascade summing.  These are also in ModelFitResults::warnings. */
    std::vector<std::string> notes;
  };//struct RandomSumResults


  struct ShieldingSourceFitOptions
  {
    bool multiple_nucs_contribute_to_peaks = true;
    bool attenuate_for_air = true;
    
    /** If true, account for decay of nuclide during measurement - see `ShieldingSourceChi2Fcn::cluster_peak_activities` */
    bool account_for_decay_during_meas = false;
    
    /** Wether to use SpecUtilsAsync::ThreadPool to calculate self-attenuation peak values.
     
     \sa GammaInteractionCalc::ShieldingSourceChi2Fcn::setSelfAttMultiThread
     */
    bool multithread_self_atten = true;
    
    /** if >=0.0 then not just the photpeak the fit peak is assigned to will be used, but also other photopeaks within
     `photopeak_cluster_sigma` of the fit peaks sigma will be used to calc expected as well.
     The only place this variable is currently referenced is in `ShieldingSourceChi2Fcn::energy_chi_contributions`.
     
     Note that if this value is large then there is the possibility of double counting the expected contributions from neighboring peaks.
     */
    double photopeak_cluster_sigma = 1.25;
    
    /** Background peaks will only be subtracted if present. */
    bool background_peak_subtract = true;
    
    /** If nuclides of the same element, should all have the same age.  */
    bool same_age_isotopes = true;

    /** Compute the effective (attenuation-weighted) shielding each sources gammas
     traverse, after the fit - see #GammaInteractionCalc::EffectiveShieldingInfo;
     results go in #ModelFitResults::effective_shielding.  Used for (future)
     cascade-summing corrections via the GADRAS shield-scatter model.
     */
    bool compute_effective_shielding = false;

    /** How the detector-efficiency uncertainty is used by the fit - see #DrfUncertaintyMethod
     for the full description of each of the three states.

     Default #DrfUncertaintyMethod::ErrorPropagation: when the DRF carries efficiency-uncertainty
     information the reported activity/shielding uncertainties are inflated by the efficiency band
     while the central (best-fit) values are left bit-identical to a statistics-only fit.  #None
     ignores the band entirely (the historical statistics-only behavior); #Likelihood folds the
     correlated band into the (iterated-GLS) fit so it can also move the central value.

     Back-compat: this replaces the former `bool account_for_drf_uncert`.  A serialized
     `AccountForDrfUncert` = 1 deserializes to #ErrorPropagation (the new safe default) and 0 to
     #None; see `deSerialize`.
     */
    DrfUncertaintyMethod drf_uncert_method = DrfUncertaintyMethod::ErrorPropagation;

    /** Whether #drf_uncert_method also uses an ASSUMED efficiency uncertainty.

     A DRF that states no uncertainty of its own (`DetectorPeakResponse::statesOwnEfficiencyUncert`
     is false - e.g., every GADRAS detector) still reports one when a response is attached: the
     flat `CeeLoUtils::sm_default_anchor_frac_sigma` standing in for the anchor's, plus the
     response's geometry-model envelope.  When false (the default), only the geometry-model part is
     used for such a DRF; a DRF that states its own uncertainty is unaffected either way.

     Back-compat: absent from serialized state written before this option existed, which reads as
     true - those fits used the assumed part.
     */
    bool drf_uncert_include_assumed = false;

    /** Correct expected peak counts for true-coincidence (cascade) summing.

     Requires the detector response to carry total-efficiency information
     (an explicit total-efficiency curve, or an attached CeeLo MC response) -
     see DetectorPeakResponse::hasAnyTotalEfficiencyInfo().  Creating the
     chi2 function with this option set but no such info throws.

     Default false: the historical (uncorrected) behavior.
     */
    bool correct_for_cascade_summing = false;

    /** The detector-efficiency model applied to EVERY emitter in the fit - point sources and
     volumetric (trace / self-attenuating) sources alike; see #VolumetricEffMethod and
     #PointEffModel.  Default #VolumetricEffMethod::Auto: the best response the DRF carries (its
     attached MC / transfer response, else an EFFTRAN transfer through its geometry, else flat-disk).
     Absent from serialized XML (older files) also resolves to Auto - note the historical numerical
     behavior for volumetric sources was flat-disk, so Auto can change results relative to
     pre-option files for DRFs that carry a response or a geometry.  An explicit FlatDisk forces the
     far-field solid-angle model for point sources too, so the control is a usable escape hatch. */
    VolumetricEffMethod volumetric_eff_method = VolumetricEffMethod::Auto;

    /** An optional time the fitted activities are additionally quoted at.  Does not affect the fit;
     when enabled, a successful fit fills in #ModelFitResults::back_decay.
     */
    BackDecaySpec back_decay;

    /** Correction for random (pile-up) summing; see #RandomSumSpec. */
    RandomSumSpec random_sum;


    void serialize( rapidxml::xml_node<char> *parent_node ) const;
    void deSerialize( const rapidxml::xml_node<char> *parent_node );
    
#if( PERFORM_DEVELOPER_CHECKS || BUILD_AS_UNIT_TEST_SUITE )
    static void equalEnough( const ShieldingSourceFitOptions &lhs, const ShieldingSourceFitOptions &rhs );
#endif
  };//struct ShieldingSourceFitOptions
  
  
  struct ModelFitResults;


  /** A struct to share progress of fitting a model; gives current best chi2 (and parameters giving that),
   as well as  elapsed time, and number of function calls.
   
   Use the mutex to access any member variables.
   
   You will usually create a shared pointer to this object, and pass it to the `fit_model` function, as
   capture the pointer for your `progress_fcn` passed to `fit_model`.
   */
  struct ModelFitProgress
  {
    std::mutex m_mutex;
    double chi2;
    double elapsedTime;
    size_t numFcnCalls;
    std::vector<double> parameters;

    /** The most often `fit_model(...)` calls its `progress_fcn`; set before calling it.  Defaults to
     `sm_model_update_frequency_ms`.
     */
    size_t update_period_ms;

    /** Set before calling `fit_model(...)` to have `provisional` filled in; costs about one model
     evaluation each time it is (adaptively throttled to at most ~10% of the fit time).
     */
    bool want_provisional;

    /** If `want_provisional`, the sources, shieldings, and chart data (without uncertainties) of the
     best parameters so far, with status `ModelFitResults::FitStatus::InterMediate`; null until the
     first is made.  Only the parameter search contributes - not the uncertainty calculations.
     */
    std::shared_ptr<const ModelFitResults> provisional;

    ModelFitProgress();
  };//struct ModelFitProgress
  
  
  /** Per-peak information that supplements the fit itself, computed after a successful fit by
   evaluating the fitted model - held at its nominal answer - against every peak that was given to
   `GammaInteractionCalc::ShieldingSourceChi2Fcn::create(...)`, not just the peaks the fit used.

   Two questions are answered:
   - "Is there a detectable signal in this peaks region?" - a Currie-style detection limit check,
     made for every peak.  For a peak that was fit this is a quality check: a peak can pass the
     peak-fit significance tests and still sit below the level at which a signal can be reliably
     claimed.
   - "What activity would this peak imply on its own?" - for peaks that were fit but were _not_
     used in the activity/shielding fit.  The useful reading is whether the unused peaks agree with
     the answer the used peaks gave; a systematic offset across all of them means something
     different (efficiency, shielding, branching ratio) than scatter does.

   The model quantities come from the same forward model that produced the fit, so interference
   between sources, self-attenuating and trace source geometry, and decay during the measurement are
   all accounted for.
   */
  struct SupplementalPeakInfo
  {
    /** The peak this entry is for; an entry of
     `GammaInteractionCalc::ShieldingSourceChi2Fcn::allForegroundPeaks()`.
     */
    std::shared_ptr<const PeakDef> peak;

    /** Whether this peak was used in the activity/shielding fit (i.e., had
     `PeakDef::useForShieldingSourceFit()` set).
     */
    bool used_for_fit = false;

    /** Whether this peak stands in for a peak that was not actually observed; see
     `GammaInteractionCalc::ShieldingSourceChi2Fcn::ShieldSourceInput::synthetic_peaks`.

     Its observed area is meaningless, so no implied activity is derived for it - but
     `counts_per_bq` is, which is what turns a counts-based detection limit into an activity.
     */
    bool synthetic = false;

    /** The Currie-style detection limit check for this peaks region. */
    DetectionLimitCalc::PeakCurrieCheck currie;

    /** Whether the fitted model was evaluated for this peak.  False when the peaks nuclide was not
     one of the fitted sources, or it has no source gamma assigned; see `not_evaluated_reason`.
     */
    bool model_evaluated = false;
    std::string not_evaluated_reason;

    /** The counts the model predicts for this peak, from all fitted sources together. */
    double expected_counts = 0.0;

    /** The part of `expected_counts` this peaks own nuclide contributes, and the part all other
     fitted sources contribute.  Splitting them out is the interference correction.
     */
    double nuclide_expected_counts = 0.0;
    double other_srcs_expected_counts = 0.0;

    /** Whether a fitted source other than this peaks nuclide contributes to this peak. */
    bool shared_with_other_sources = false;

    /** Counts this peak receives per becquerel of its nuclides activity; i.e.
     `nuclide_expected_counts` divided by the fitted activity.

     This is the counts-to-activity conversion, and it accounts for the branching ratio at the
     fitted age, live time, shielding and air attenuation, detector efficiency, source geometry, and
     decay during the measurement.
     */
    double counts_per_bq = 0.0;

    /** Pieces of the conversion above, for reporting; the detector efficiency at this energy, and
     the shielding and air transmission fractions.  For volumetric sources these are effective
     values averaged over the source, rather than a single line-of-sight.
     */
    double det_efficiency = 0.0;
    double shield_transmission = 1.0;
    double air_transmission = 1.0;

    /** Whether this peaks nuclide is a self-attenuating or trace (i.e. volumetric) source. */
    bool is_volumetric_source = false;

    /** The activity this peak alone implies, holding everything else at the nominal fitted answer.

     Only derived for peaks that were fit, were not used in the fit, and whose nuclide was fitted;
     see `has_implied_activity`.  Any contribution other fitted sources make to the peak is removed
     before scaling, so this is the activity of `peak->parentNuclide()`.
     */
    bool has_implied_activity = false;
    double fit_activity = 0.0;
    double fit_activity_uncert = 0.0;
    double implied_activity = 0.0;
    double implied_activity_uncert = 0.0;

    /** Observed counts divided by model-expected counts, and how many sigma the peak sits from the
     model.  These are the same quantities the chi2 chart shows for the used peaks.
     */
    double ratio_to_fit = 0.0;
    double ratio_to_fit_uncert = 0.0;
    double num_sigma_off = 0.0;

    /** A table-cell sized summary, a sentence or two with the numbers in it, notes about anything
     that makes the comparison less reliable, and the three assembled into one paragraph (with the
     caveats last).
     */
    std::string short_description;
    std::string result_summary;
    std::string caveats;
    std::string description;
  };//struct SupplementalPeakInfo


  /** A struct to store the results of the model fit.

   */
  struct ModelFitResults
  {
    std::mutex m_mutex;
    
    enum class FitStatus{ UserCancelled, TimedOut, InvalidOther, InterMediate, Final };
    /** Default-initialized: callers build a stack `ModelFitResults` for the live (pre-fit) chart
     (see ShieldingSourceDisplay::updateChi2ChartActual) and only fill some fields, so every scalar
     must read as a defined "nothing computed yet" rather than whatever was on the stack. */
    FitStatus successful = FitStatus::InvalidOther;

    double chi2 = -1.0;
    int num_fcn_calls = 0;
    /** Number of peaks fit, minus `numFitParameters` (clamped to zero). */
    unsigned int numDOF = 0;
    /** Number of parameters varied in the fit. */
    unsigned int numFitParameters = 0;
    std::vector<double> paramValues;
    std::vector<double> paramErrors;

    /** Parameter uncertainties from peak counting statistics alone - i.e., without any detector
     efficiency uncertainty, even when `drf_uncert_method` included it in `paramErrors` - evaluated
     at the final fit parameters.  Same layout as `paramErrors`; empty if not computed.
     Used to break the activity uncertainties into their parts, for reporting.
     */
    std::vector<double> paramErrorsStatOnly;

    /** Like `paramErrorsStatOnly`, but each uncertainty is with every other varied parameter held
     fixed at its fit value (i.e., from just the diagonal of the Fisher information matrix).
     */
    std::vector<double> paramErrorsStatFixedOthers;

    std::vector<std::string> errormsgs;

    /** Non-fatal warnings about a completed fit, suitable for display to the user and inclusion in
     reports (e.g. a large average peak deviation, or x-ray peaks being used), plus any problems
     encountered computing `supplemental_peak_info`.  Populated for Final fits by
     `fill_fit_results(...)`, curated fit warnings first.  Distinct from `errormsgs`, which are
     lower-level fit problems.  Add new warning conditions about the *fit* in the
     warning-detection helper, not at call sites. */
    std::vector<std::string> warnings;

    double distance;
    GammaInteractionCalc::GeometryType geometry;
    /** The source's offsets perpendicular to the detector axis (ShieldSourceConfig::source_offsets). */
    double source_offsets[2] = { 0.0, 0.0 };
    std::vector<PeakDef> foreground_peaks;
    /**  Note: these have been scaled by live time normalization factor (or user could have set thier own scale factor) - see `ShieldingSourceChi2Fcn::setBackgroundPeaks(...)`.
     So if you are going to plot these peaks, you need to un-scale the area and area uncert
     */
    std::vector<PeakDef> background_peaks;
    double background_normalization_factor = -1.0;

    std::vector<ShieldingSourceFitCalc::ShieldingInfo> initial_shieldings;
    std::vector<ShieldingSourceFitCalc::FitShieldingInfo> final_shieldings;

    // Need to add: foreground spectrum, background spectrum,

    /** Start time of the foreground spectrum that was fit; special if unknown.  The fit activities
     are at this time. */
    SpecUtils::time_point_t foreground_start_time{};

    std::vector<ShieldingSourceFitCalc::SourceFitDef> fit_src_info;

    /** The fit activities at the `options.back_decay` reference time; set for successful fits when
     that option is enabled (computed from `fit_src_info`, after the fit).
     */
    std::optional<BackDecayResults> back_decay;

    /** Set for successful fits that correct for random summing (`options.random_sum.enabled`). */
    std::optional<RandomSumResults> random_sum;
    
    std::unique_ptr<const std::vector<GammaInteractionCalc::PeakResultPlotInfo>> peak_comparisons;

    /** The GLS whitening matrix L^{-1} (row-major n x n, n = number of peaks in `peak_comparisons`)
     used to fold the detector-efficiency covariance into the fit and into the displayed pulls -
     see `ShieldingSourceChi2Fcn::expected_observed_chis`.  Empty when detector-efficiency
     uncertainty was not accounted for, or the covariance was unusable (statistics-only pulls). */
    std::vector<double> efficiency_whitening;

    /** Diagnosis of the per-peak pull ("chi") trend vs energy - fitted trend curve(s) and an
     interpretation (too much/little shielding, wrong effective atomic number).  May be null if
     the analysis could not be run.  See ShieldSourcePullTrend.h.
     */
    std::shared_ptr<const ShieldSourcePullTrend::TrendResult> pull_trend;

    /** The volumetric-source detector-efficiency method actually used, after `Auto` (or a request
     the DRF cannot honor) was resolved against the DRF - never `VolumetricEffMethod::Auto`.
     Only meaningful when the model has a volumetric (self-attenuating or trace) source.
     See `ShieldingSourceChi2Fcn::resolvedVolumetricEffMethod`. */
    VolumetricEffMethod volumetric_eff_method = VolumetricEffMethod::FlatDisk;

    /** The model the POINT sources were evaluated with - from the same resolution, so it names the
     response above when one was resolved.  See `ShieldingSourceChi2Fcn::pointSourceEffModel`. */
    PointEffModel point_eff_model = PointEffModel::FlatDisk;

    /** Which detector-efficiency uncertainty the fit used. */
    DrfUncertUsed drf_uncert_used = DrfUncertUsed::None;

    /** Why `volumetric_eff_method` came out the way it did (e.g. "Auto -> MC transfer", or
     "EFFTRAN transfer unavailable (...)"); empty when the requested method was used as-is.
     Surfaced in the reports so a silent fallback is visible. */
    std::string volumetric_eff_note;

    std::unique_ptr<const std::vector<GammaInteractionCalc::PeakDetail>> peak_calc_details;
    std::unique_ptr<const std::vector<GammaInteractionCalc::ShieldingDetails>> shield_calc_details;
    std::unique_ptr<const std::vector<GammaInteractionCalc::SourceDetails>> source_calc_details;

    /** Only filled out when #ShieldingSourceFitOptions::compute_effective_shielding is set. */
    std::unique_ptr<const std::vector<GammaInteractionCalc::EffectiveShieldingInfo>> effective_shielding;

    /** Per-peak detection limit checks, and the activities that peaks not used in the fit imply;
     one entry per peak given to `ShieldingSourceChi2Fcn::create(...)`, in that order.

     Empty when the fit did not reach `FitStatus::Final`, when
     `ShieldingSourceChi2Fcn::SupplementalInfoOptions::compute` is false, or if the computation
     failed (in which case a message is added to `warnings`).
     \sa SupplementalPeakInfo
     */
    std::vector<SupplementalPeakInfo> supplemental_peak_info;

    /** For the chi/mult chart only: the model compared to the peaks NOT used in the fit whose
     nuclide is one of the fit sources, evaluated at the same parameters as `peak_comparisons`.
     Parallel vectors (like `peak_comparisons` and `peak_calc_details`); null when not computed.
     \sa compute_unused_peak_comparisons, SHIELD_SOURCE_FIT_SHOW_UNUSED_SRC_PEAKS
     */
    std::unique_ptr<const std::vector<GammaInteractionCalc::PeakResultPlotInfo>> unused_peak_comparisons;
    std::unique_ptr<const std::vector<GammaInteractionCalc::PeakDetail>> unused_peak_calc_details;

    ShieldingSourceFitOptions options;
  };//struct ModelFitResults
    
  
  /** Function that does the actual model fitting; does not need to be in the main GUI thread.
   
      \param wtsession The Wt session id of the current WApplication.
             If an empty string, then the `progress_fcn` and `finished_fcn`
             function will be called from the current thread; otherwise will
             post the calls of these functions to the Wt a
      \param chi2Fcn The initialized ShieldingSourceChi2Fcn object
      \param inputPrams The fit input parameters as filled out by #shieldingFitnessFcn
      \param progress Pointer to location to put the intermediate status of the
             fit (if desired)
      \param progress_fcn The function that will get called at most every `ModelFitProgress::update_period_ms`
             milliseconds (or after each evaluation, if they take longer than that).  The `progress` object
             will be updated, then this function will be called, according to
             `wtsession`.  If using with the Wt GUI, you should wrap this function by WApplication::bind() in case this
             widget gets deleted (and hence why the pointer to ModelFitProgress
             must be passed separately, so you can have that in the WApplication
             bind call which must be done before calling this function).
      \param Pointer to location to put the results.  Should have
             #ModelFitResults::shieldings shielding already filled out
      \param finished_fcn Function to call to post to the WServer so the GUI can
             be updated in the main thread; should be wrapped by
             WApplication::bind() in case this widget gets deleted
             (the wrapped call is #updateGuiWithModelFitResults).
             If the fit is canceled via #ShieldingSourceChi2Fcn::cancelFitWithNoUpdate, then
             this function wont be called.
   */
  void fit_model( const std::string wtsession,
                  std::shared_ptr<GammaInteractionCalc::ShieldingSourceChi2Fcn> chi2Fcn,
                  std::shared_ptr<FitParameters> inputPrams,
                  std::shared_ptr<ModelFitProgress> progress,
                  std::function<void()> progress_fcn,
                  std::shared_ptr<ModelFitResults> results,
                  std::function<void()> finished_fcn );


  /** Computes the per-peak supplemental information; see `SupplementalPeakInfo`.

   `fit_model(...)` calls this itself, so both the GUI and batch analyses pick it up; it is exposed
   for testing, and for callers that want to evaluate a model they did not fit.

   The fitted model is evaluated - held at `results.paramValues` - against a peak list that also
   includes the peaks the fit did not use, by building a second function object from
   `chi2Fcn.createInput()` with those peaks flagged.  Only peaks whose nuclide is already one of the
   fitted sources may be added: the parameter layout is derived from the nuclide set, so a peak with
   a new nuclide would silently shift every parameter.  That the layout is unchanged is asserted
   before anything is evaluated.

   Never throws; problems are appended to `warnings`, and the affected entries carry a reason.

   @param chi2Fcn The function object the fit was performed with.
   @param results The fit results; `paramValues`, `fit_src_info`, `peak_calc_details` and
          `source_calc_details` are used.  Nothing is computed unless the fit reached
          `FitStatus::Final`.
   @param warnings Non-fatal problems are appended here.
   */
  std::vector<SupplementalPeakInfo> compute_supplemental_peak_info(
                  const GammaInteractionCalc::ShieldingSourceChi2Fcn &chi2Fcn,
                  const ModelFitResults &results,
                  std::vector<std::string> &warnings );

  /** Evaluates the model, held at `params`, for the peaks `chi2Fcn` did not use whose nuclide is one
   of its sources (excluding sum and synthetic peaks, and peaks without a source gamma), and sets
   `results.unused_peak_comparisons` and `results.unused_peak_calc_details` (to empty vectors if
   there are no such peaks).  Uses the same augmented evaluation as `compute_supplemental_peak_info`.

   Throws on failure, leaving `results` unchanged.
   */
  void compute_unused_peak_comparisons( const GammaInteractionCalc::ShieldingSourceChi2Fcn &chi2Fcn,
                                        const std::vector<double> &params,
                                        const std::vector<double> &errors,
                                        ModelFitResults &results );

  /** The nuclide that defines the (possibly shared) age of `src`: `src.ageDefiningNuc` if set, else `src.nuclide`. */
  const SandiaDecay::Nuclide *age_definer( const SourceFitDef &src );

  /** Makes sure every age-defining nuclide in `sources` is itself one of `sources`, and defines its own age; without this
   the age of the others can not be looked up.  Call after removing sources.

   If the nuclide that defined a shared age is missing, the first of those sharing it takes over, with the age, and age fit
   flag, the missing one has in `previous` (or else its own).
   */
  void reassign_age_definers( std::vector<SourceFitDef> &sources, const std::vector<SourceFitDef> &previous );

  /** How well the age shared by the sources whose age `definer` defines can be determined from the
   peaks (those with `useForShieldingSourceFit()`) of those sources.

   Peak weights are their squared significance (area / area uncertainty)^2; chain lines are attributed
   to peaks as the fit does (within `cluster_sigma` peak sigmas, or by exact energy if <= 0).
   Ages are considered from the plausible minimum age (or lower, for a young starting age), up to
   `max_age` (no limit, if <= 0).
   */
  AgeSensitivity::AgeConstraint shared_age_constraint( const SandiaDecay::Nuclide *definer,
                                                       const std::vector<SourceFitDef> &sources,
                                                       const std::vector<const PeakDef *> &peaks,
                                                       const double cluster_sigma,
                                                       const double max_age );

  /** Makes the ages and age fits requested in `sources` consistent with what can be set and fit:
   - a nuclide whose age can't be set (`PeakDef::ageSetNotAllowed`) gets `AgeSensitivity::fixed_age`,
     and no longer defines the age of other nuclides;
   - a shared-age group whose defining nuclide's age can't be fit (`PeakDef::ageFitNotAllowed`), but
     that has a member whose age can, gets that member as its age-defining nuclide;
   - age fitting is turned off for a group with no nuclide whose age can be set, or whose peaks all
     have the same age dependence (so age is degenerate with activity).
   Returns an English note for each change, and a caution for each age fit the statistics of the
   peaks are unlikely to support.
   */
  std::vector<std::string> sanitize_age_fits( std::vector<SourceFitDef> &sources,
                                              const std::vector<const PeakDef *> &peaks,
                                              const double cluster_sigma );

  /** The maximum time (in milliseconds) a model fit can take before the fit is
      aborted.  This generally will only ever be applicable to fits with
      self-attenuators, where there is a ton of peaks, or things go really
      haywire.
   
      Initialized to 120 seconds (e.g., 120*1000)
   */
#ifdef NDEBUG
  // Give up after five minutes for release builds
  const size_t sm_max_model_fit_time_ms = 300*1000;
#else
  // For debug builds we'll let it go 7 times longer, which is about the debug slow down
  const size_t sm_max_model_fit_time_ms = 7*300*1000;
#endif

  
  /** How often (in milliseconds) to update the GUI during a model fit.
      This generally will only ever be applicable to fits with self-attenuators.
      
      Initialized to 2000 (e.g., every two seconds)
   */
  const size_t sm_model_update_frequency_ms = 2000;
}//namespace ShieldingSourceFitCalc

#endif //ShieldingSourceFitCalc_h
