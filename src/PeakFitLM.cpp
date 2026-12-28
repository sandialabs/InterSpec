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


#ifdef _MSC_VER
#undef isinf
#undef isnan
#undef isfinite
#undef isnormal
#endif

#include <numeric>

#include "ceres/ceres.h"

/** How a ROI is fit by Poisson maximum likelihood - by default only the sparse ones (see
 `sm_sparse_data_likelihood_threshold`), or every ROI with `PeakFitLMOptions::ForcePoissonLikelihood`:
   0: IRLS - after the chi2 fit, its solve is repeated with each channel's variance frozen at the
      previous model, with a deviance line search, until the peaks stop changing.
   1: all-in-Ceres - amplitudes and continuum become Ceres parameters, and the Poisson deviance is
      minimized starting from the chi2 fit.  Only applies through `fit_peaks_in_roi_LM(...)`, and not
      to an External continuum; a joint fit of several ROIs (`fit_peaks_in_spectrum_LM(...)` with a
      skew type) still uses IRLS.
 The two give the same areas and calibrated uncertainties for peaks of significance z >= 2 (2026-10
 evaluation); all-in-Ceres takes ~1.5x chi2's CPU against IRLS's 2-4x, while IRLS has the smaller
 tail of poor fits, is better for the weakest peaks, and stays closer to chi2 when the peak model
 does not describe the data.
 */
#define SPARSE_DATA_LIKELIHOOD_USE_CERES 0

#include "InterSpec/PeakDef.h"
#include "InterSpec/PeakFit.h"
#include "SpecUtils/SpecFile.h"
#include "InterSpec/PeakDists.h"
#include "InterSpec/PeakFitLM.h"

#if( PEAK_FIT_LM_PARALLEL_ROIS )
#include <future>
#include <boost/asio/post.hpp>
#include <boost/asio/thread_pool.hpp>
#include "SpecUtils/SpecUtilsAsync.h"
#endif
#include "InterSpec/PeakFitUtils.h"
#include "InterSpec/PeakFitDetPrefs.h"
#include "InterSpec/PeakFitSpecImp.h"
#include "SpecUtils/EnergyCalibration.h"
#include "InterSpec/DetectorPeakResponse.h"

#include "InterSpec/PeakFit_imp.hpp"
#include "InterSpec/PeakDists_imp.hpp"
#include "InterSpec/RelActCalcAuto_imp.hpp"
#include "InterSpec/PeakFitLMObjective_imp.hpp"

// Undefine isnan and isinf macros
#undef isnan
#undef isinf


using namespace std;

namespace
{
/** Ceres iteration callback that aborts the solve when the cancellation token
 flips to true.  Holds a `shared_ptr` to the atomic so the flag is kept alive
 even if the originating `SpecMeas` is destroyed mid-fit.
 */
class CancelIterationCallback : public ceres::IterationCallback
{
  std::shared_ptr<const std::atomic<bool>> m_cancel_flag;

public:
  explicit CancelIterationCallback( std::shared_ptr<const std::atomic<bool>> flag )
    : m_cancel_flag( std::move(flag) )
  {
  }

  ceres::CallbackReturnType operator()( const ceres::IterationSummary & ) override
  {
    if( m_cancel_flag && m_cancel_flag->load( std::memory_order_relaxed ) )
      return ceres::SOLVER_ABORT;
    return ceres::SOLVER_CONTINUE;
  }
};//class CancelIterationCallback


/** To make the code of `PeakFitDiffCostFunction` work with either `PeakDef`
 or `RelActCalcAuto::PeakDefImp<T>`, we'll add in a few interface functions
 */
template<typename T>
struct PeakContinuumImp : public RelActCalcAuto::PeakContinuumImp<T>
{
  std::shared_ptr<const SpecUtils::Measurement> m_external_continuum;
  std::shared_ptr<const SpecUtils::Measurement> externalContinuum() const { return m_external_continuum; }
  void setExternalContinuum( const std::shared_ptr<const SpecUtils::Measurement> &data ){ m_external_continuum = data; }
};

template<typename T>
struct PeakDefImpWithCont : public RelActCalcAuto::PeakDefImp<T>
{
  std::shared_ptr<PeakContinuumImp<T>> m_continuum;
  std::shared_ptr<PeakContinuumImp<T>> getContinuum(){ return m_continuum; }
  void setContinuum( const std::shared_ptr<PeakContinuumImp<T>> &continuum ) { m_continuum = continuum;}
  void setMeanUncert( const T &mean_uncert ){ }
  void setAmplitudeUncert( const T &amp_uncert ){ }
  void setSigmaUncert( const T &sigma_uncert ){ }
  void inheritUserSelectedOptions( const PeakDef &parent, const bool inheritNonFitForValues [[maybe_unused]] )
  {
    //We dont really need this function, since we never use any of this info, but whatever.
    this->m_parent_nuclide = parent.parentNuclide();
    this->m_transition = parent.nuclearTransition();
    this->m_rad_particle_index = parent.decayParticleIndex();
    this->m_xray_element = parent.xrayElement();
    this->m_reaction = parent.reaction();
    this->m_src_energy = (this->m_parent_nuclide || this->m_xray_element || this->m_reaction
                          || parent.isSumPeak()) ? parent.gammaParticleEnergy() : 0.0f;
    this->m_gamma_type = parent.sourceGammaType();
    //m_rel_eff_index = ...
  }

  static bool lessThanByMean( const PeakDefImpWithCont<T> &lhs, const PeakDefImpWithCont<T> &rhs )
  {
    return (lhs.m_mean < rhs.m_mean);
  }
};//struct PeakDefImpWithCont


/** Replaces contents of input peaks vector with completely new peaks, that crucually have had new continuums allocated. */
void local_unique_copy_continuum( vector<shared_ptr<const PeakDef>> &input_peaks )
{
  // Use group_peaks_by_roi for deterministic ordering (sorted by lowerEnergy)
  std::vector<std::pair<const PeakContinuum *, std::vector<std::shared_ptr<const PeakDef>>>> groups
    = group_peaks_by_roi( input_peaks );

  input_peaks.clear();
  for( auto &group : groups )
  {
    std::shared_ptr<PeakDef> first_copy = make_shared<PeakDef>( *group.second[0] );
    first_copy->makeUniqueNewContinuum();
    std::shared_ptr<PeakContinuum> newcont = first_copy->continuum();
    input_peaks.push_back( first_copy );

    for( size_t i = 1; i < group.second.size(); ++i )
    {
      std::shared_ptr<PeakDef> copy = make_shared<PeakDef>( *group.second[i] );
      copy->setContinuum( newcont );
      input_peaks.push_back( copy );
    }
  }
  std::sort( begin(input_peaks), end(input_peaks), &PeakDef::lessThanByMeanShrdPtr );
}//unique_copy_continuum(...)


/** The detection significance of each of a fit's peaks, all evaluated on the whole fit, so a gate that
 removes peaks does not depend on the order it visits them.  A peak with nothing to judge it by (no
 detection z and no uncertainty) gets 999, i.e., is kept.
 */
vector<double> detection_significances( const vector<shared_ptr<const PeakDef>> &peaks,
                                        const shared_ptr<const SpecUtils::Measurement> &data,
                                        const bool chi2_weights )
{
  vector<double> answer( peaks.size(), 999.0 );
  for( size_t i = 0; i < peaks.size(); ++i )
  {
    const double z = PeakFitLM::peak_detection_significance( *peaks[i], peaks, data, chi2_weights );
    if( (z > 0.0) || (peaks[i]->amplitudeUncert() > 0.0) )
      answer[i] = z;
  }
  return answer;
}//detection_significances(...)


/** A skew coefficient's starting value: NaN/Inf, or out of range while being fit, restart at
 `default_start`; a fixed value outside the range is moved to the nearest limit, rather than
 discarded (e.g., one saved before a range changed).
 */
double skew_start_in_range( const double val, const double default_start,
                            const double lower, const double upper, const bool is_fit )
{
  if( IsInf(val) || IsNan(val) || (is_fit && ((val < lower) || (val > upper))) )
    return default_start;
  return (std::min)( (std::max)( val, lower ), upper );
}//skew_start_in_range(...)


/** Bounds for a skew coefficient restricted to near its starting value: a window centred on it,
 floored at a quarter of the parameter's full range so a zero starting value doesnt collapse it to
 a point - see `LinearProblemSubSolveChi2Fcn::addSkewParameters`.

 Expressed as an OFFSET from the starting value rather than a multiple of it: scaling by the value
 silently inverts for a negative parameter (lower bound above upper bound, i.e. an infeasible
 starting point handed to Ceres) - and the GADRAS tail extents can be negative.
 */
pair<double,double> restricted_skew_bounds( const double start, const double lower, const double upper )
{
  const double half_window = (std::max)( 0.125*(upper - lower), 0.5*fabs(start) );
  return { (std::max)( lower, start - half_window ), (std::min)( upper, start + half_window ) };
}//restricted_skew_bounds(...)
}//namespace


namespace PeakFitLM
{

/** The statistic `PeakFitDiffCostFunction` minimizes.  IRLS is not an objective of its own: it is the
 chi2 objective with per-channel variances set between solves (see `run_ceres_fit(...)`).
 */
enum class FitObjective : int
{
  NeymanChi2,

  /** All-in-Ceres Poisson maximum likelihood (`SPARSE_DATA_LIKELIHOOD_USE_CERES`): amplitudes and
   continuum are Ceres parameters, and the residuals are the signed-root Poisson deviance. */
  PoissonAllInCeres
};//enum class FitObjective


static thread_local FitObjectiveDiagnostics tl_fit_objective_diagnostics;

FitObjectiveDiagnostics take_fit_objective_diagnostics()
{
  const FitObjectiveDiagnostics answer = tl_fit_objective_diagnostics;
  tl_fit_objective_diagnostics = FitObjectiveDiagnostics();
  return answer;
}


/** Adds the work of one `ceres::Solve(...)` to the calling thread's diagnostics. */
static void record_solve_diagnostics( const ceres::Solver::Summary &summary )
{
  const auto count = []( const int value ) -> size_t {
    return (value > 0) ? static_cast<size_t>(value) : size_t(0);
  };

  FitObjectiveDiagnostics &diag = tl_fit_objective_diagnostics;
  diag.num_solves += 1;
  diag.num_successful_steps += count( summary.num_successful_steps );
  diag.num_unsuccessful_steps += count( summary.num_unsuccessful_steps );
  diag.num_residual_evals += count( summary.num_residual_evaluations );
  diag.num_jacobian_evals += count( summary.num_jacobian_evaluations );
  diag.num_line_search_steps += count( summary.num_line_search_steps );
  if( summary.total_time_in_seconds > 0.0 )
    diag.solver_seconds += summary.total_time_in_seconds;
}//record_solve_diagnostics(...)


/** The options to actually fit with: when the data has a negative channel (e.g., a
 background-subtracted spectrum), where Poisson statistics do not apply, the likelihood is turned off.
 Idempotent.  Throws if both `ForcePoissonLikelihood` and `NoSparseDataLikelihood` are given.
 */
static Wt::WFlags<PeakFitLMOptions> effective_options( Wt::WFlags<PeakFitLMOptions> options,
                                                       const std::shared_ptr<const SpecUtils::Measurement> &data )
{
  const bool forced = options.test( PeakFitLMOptions::ForcePoissonLikelihood );
  if( options.test( PeakFitLMOptions::NoSparseDataLikelihood ) )
  {
    if( forced )
      throw std::logic_error( "PeakFitLM: ForcePoissonLikelihood and NoSparseDataLikelihood are exclusive." );
    return options;
  }

  const std::shared_ptr<const std::vector<float>> counts = data ? data->gamma_counts() : nullptr;
  const bool has_negative = counts && std::any_of( begin(*counts), end(*counts), []( const float c ){ return c < 0.0f; } );
  if( !has_negative )
    return options;

  options.clear( PeakFitLMOptions::ForcePoissonLikelihood );
  options |= PeakFitLMOptions::NoSparseDataLikelihood;
  if( forced )
    tl_fit_objective_diagnostics.fell_back_to_chi2 = true;

  return options;
}//effective_options(...)


/** `effective_options(...)` over every spectrum of a joint fit: a negative channel in any of them turns
 the likelihood off for the whole fit, so the joint fit and its per-spectrum polish fits agree.
 */
static Wt::WFlags<PeakFitLMOptions> effective_options( Wt::WFlags<PeakFitLMOptions> options,
                                                       const std::vector<SpectrumPeaks> &spectra )
{
  for( const SpectrumPeaks &spectrum : spectra )
    options = effective_options( options, spectrum.data );
  return options;
}//effective_options( options, spectra )


/** `options` for a plain chi2 fit: the likelihood off. */
static Wt::WFlags<PeakFitLMOptions> chi2_only_options( Wt::WFlags<PeakFitLMOptions> options )
{
  options.clear( PeakFitLMOptions::ForcePoissonLikelihood );
  return options | PeakFitLMOptions::NoSparseDataLikelihood;
}


/** For the Poisson-deviance residuals: expected counts below this fraction of the ROI's mean counts
 per channel (or of one count, if larger) are smoothly floored; as `min_expected_channel_counts(...)`
 in DetectionLimitCalc.
 */
const double sm_deviance_min_expected_frac = 1.0E-8;


/** A ROI is refit by Poisson maximum likelihood, by default, when
   sqrt( SUM 1/max(model,1) )
 over the channels of its peak region (within 1.5 FWHM of a peak mean) exceeds this; see
 `sparse_data_statistic(...)`.  The modified-Neyman chi2 is biased by about one count per channel, so
 for a level fit over N channels of mu counts the bias, in units of its uncertainty, is about
 sqrt(N/mu) - which is what the statistic estimates, channel by channel.

 Chosen with target/peak_fit_improve_ai's peak_fit_objective_eval (2026-10):
  - synthetic spectra with exact truth (26650 paired fits): below 1.5 the chi2 and maximum-likelihood
    areas differ systematically by less than 0.1 sigma and both are unbiased; above it chi2's bias
    grows to over 1 sigma while the likelihood fit stays unbiased.
  - GADRAS-inject HPGe spectra (~46k fits), against truth: the likelihood fit's median area error is
    the smaller from about 1 up, but below ~2.5 it also follows the (mild) peak-shape mismatch
    further than chi2 does, so its mean bias there is a little worse; above 2.5 it is better on both.
 2.0 takes the likelihood fit where both data sets favour it; about a third of the synthetic grid
 and half the inject fits (both deliberately low-statistics heavy) are above it.
 */
const double sm_sparse_data_likelihood_threshold = 2.0;


/** The sparse-data statistic described at `sm_sparse_data_likelihood_threshold`, for one ROI.
 `energies` holds `nchannel + 1` channel edges, `model` the fitted counts of each channel, and
 `mean_fwhms` the (mean, FWHM) of the ROI's peaks.
 */
static double sparse_data_statistic( const float * const energies, const double * const model, const size_t nchannel,
                                     const std::vector<std::pair<double,double>> &mean_fwhms )
{
  double sum_inverse = 0.0;
  for( size_t ch = 0; ch < nchannel; ++ch )
  {
    const double energy = 0.5*(static_cast<double>(energies[ch]) + static_cast<double>(energies[ch+1]));
    bool in_peak_region = false;
    for( const std::pair<double,double> &mf : mean_fwhms )
      in_peak_region |= (fabs( energy - mf.first ) <= 1.5*mf.second);
    if( in_peak_region )
      sum_inverse += 1.0 / std::max( model[ch], 1.0 );
  }
  return std::sqrt( sum_inverse );
}//sparse_data_statistic(...)


/** The model counts (continuum + peaks) of the `nchannel` channels starting at `ch0`, for peaks that
 share one continuum.
 */
static std::vector<double> roi_model_counts( const std::vector<std::shared_ptr<const PeakDef>> &peaks,
                                             const std::shared_ptr<const SpecUtils::Measurement> &data,
                                             const size_t ch0, const size_t nchannel )
{
  const float * const energies = data->channel_energies()->data() + ch0;
  std::vector<const PeakDef *> roi_peaks;
  for( const std::shared_ptr<const PeakDef> &p : peaks )
    roi_peaks.push_back( p.get() );

  std::vector<double> model( nchannel, 0.0 );
  peaks.front()->continuum()->offset_integral( energies, model.data(), nchannel, data,
                                               roi_peaks.data(), roi_peaks.size() );
  for( const std::shared_ptr<const PeakDef> &p : peaks )
    p->gauss_integral( energies, model.data(), nchannel );

  return model;
}//roi_model_counts(...)


/** `sparse_data_statistic(...)` for fitted peaks that share one continuum, from their model. */
static double sparse_data_statistic( const std::vector<std::shared_ptr<const PeakDef>> &peaks,
                                     const std::shared_ptr<const SpecUtils::Measurement> &data )
{
  if( peaks.empty() || !data || !data->channel_energies() )
    return 0.0;

  const std::shared_ptr<const PeakContinuum> cont = peaks.front()->continuum();
  const size_t ch0 = data->find_gamma_channel( static_cast<float>( cont->lowerEnergy() ) );
  const size_t ch1 = data->find_gamma_channel( static_cast<float>( cont->upperEnergy() ) );
  if( ch1 < ch0 )
    return 0.0;

  const size_t nchannel = ch1 - ch0 + 1;
  const std::vector<double> model = roi_model_counts( peaks, data, ch0, nchannel );
  std::vector<std::pair<double,double>> mean_fwhms;
  for( const std::shared_ptr<const PeakDef> &p : peaks )
    mean_fwhms.emplace_back( p->mean(), p->fwhm() );

  return sparse_data_statistic( data->channel_energies()->data() + ch0, model.data(), nchannel, mean_fwhms );
}//sparse_data_statistic( peaks )


/** Smallest per-channel variance the reweighted (IRLS) objective uses, so a channel whose model is
 essentially zero cannot dominate the fit; relative to the ROI's mean counts per channel.
 */
const double sm_irls_min_variance_frac = 1.0E-3;

/** Maximum number of reweighted (IRLS) passes after the initial chi2 fit. */
const size_t sm_max_irls_passes = 12;

/** Maximum number of rounds of a joint fit's solve - each finds the parameters a bound blocks, then
 solves with them held (or without, if there are none) - see `solve` in `run_ceres_fit(...)`.
 */
const size_t sm_max_active_set_rounds = 6;

/** A reweighted pass that lowers the Poisson deviance by less than this has converged: a deviance
 change of 1E-4 corresponds to moving the parameters by about 0.01 of their uncertainty.
 */
const double sm_irls_deviance_tolerance = 1.0E-4;

/** A likelihood refit of a ROI already at its likelihood minimum gets back there by way of the chi2
 solution, so its deviance can come back above the input's by about `sm_irls_deviance_tolerance`;
 `refitPeaksThatShareROI_LM(...)` only counts a refit as worse than its input beyond this.
 */
const double sm_refit_deviance_tolerance = 10.0*sm_irls_deviance_tolerance;


/** Info about a single ROI (region of interest), used internally by PeakFitDiffCostFunction.
 A ROI is defined by peaks that share the same PeakContinuum pointer.
*/
struct RoiInfo
{
  std::vector<std::shared_ptr<const PeakDef>> peaks;  // sorted by mean
  double lower_energy;
  double upper_energy;
  size_t lower_channel;
  size_t upper_channel;
  double ref_energy;
  PeakContinuum::OffsetType offset_type;
  bool use_lls_for_cont;

  /** Whether the chi2 fit would solve this ROI's continuum by LLS; equal to `use_lls_for_cont`
   except for the all-in-Ceres objective, whose DOF and stamped Chi2DOF follow the chi2 fit's
   convention (see `dof_for_roi(...)`), so they mean the same whichever way the ROI is fit.
   */
  bool chi2_uses_lls_for_cont;
  double max_initial_sigma;   // max sigma across peaks in this ROI
  size_t num_fit_sigmas;      // number of peaks with fitFor(Sigma)==true

  /** Natural scale of a peak-CDF step coefficient for this ROI, in keV^-1.

   The Ceres variable is the dimensionless `step_coeff / cdf_step_scale`, which is the step's
   continuum-density change divided by the continuum level itself - O(0.01..1) for every ROI and
   detector, so a bound of +-2 means "the step may not move the continuum by more than twice its
   own level".  Without this the raw coefficient is O(1e-3..1e-6) and sits in the same parameter
   vector as means (~1) and continuum densities (~1e2), which invites premature termination
   against Ceres' parameter_tolerance.

   Computed once from the input peak amplitudes and the data, never from live fit parameters, so
   it is a constant and the Jet derivatives stay exact.  Left at 1.0 (a no-op) for every
   non-CDF-step ROI.
   */
  double cdf_step_scale = 1.0;

  /** Total counts in the ROI's channels; used to size a peak-amplitude parameter when the peak's
   own amplitude has not been fit yet (see `roi_amp_par_scale`).
   */
  double data_area = 0.0;

  /** The spectrum this ROI is fit to, and its index in the spectra given to the fit - a joint fit
   may span the ROIs of several spectra (see `fit_peaks_in_spectra_LM(...)`).
   */
  std::shared_ptr<const SpecUtils::Measurement> data;
  size_t spectrum_index = 0;

  /** The continuum spectrum of an `External` continuum ROI; null for other continuum types. */
  std::shared_ptr<const SpecUtils::Measurement> external_continuum;

  /** Whether the mean or width of any of the ROI's peaks is being fit. */
  bool fits_peak_shape = false;
};//struct RoiInfo


/** Whether the continuum can be put about another reference energy without changing what is pinned.

 `PeakContinuum::translate_offset_polynomial(...)` adds, to each coefficient, a multiple of the higher-order
 ones of the same polynomial (or step).  If one of those is being fit, a pinned lower-order coefficient would
 end up held to a value that depends on what the fit happened to start from.
 */
bool pins_allow_moving_reference( const PeakContinuum &cont )
{
  const size_t num_leading = PeakContinuum::num_leading_polynomial_pars( cont.type() );
  const vector<bool> fit_for = cont.fitForParameter();

  for( size_t i = 0; i < fit_for.size(); ++i )
  {
    const size_t end = (i < num_leading) ? (std::min)( num_leading, fit_for.size() ) : fit_for.size();
    for( size_t j = i + 1; !fit_for[i] && (j < end); ++j )
    {
      if( fit_for[j] )
        return false;
    }
  }//for( loop over coefficients )

  return true;
}//bool pins_allow_moving_reference( const PeakContinuum & )


/** Natural scale of the k-th peak-CDF step coefficient, in keV^-(1+k).

 `cdf_step_scale` is the scale of the constant term, which is in keV^-1.  Coefficient k multiplies
 `E'^k`, and `E'` spans the ROI, so its natural magnitude is smaller by `range^k` - without this,
 BiLinearStepCDF's keV^-2 slope would be scaled and bounded as though it were keV^-1, and the +-2
 bound would let it swing the step by `2*range` times the continuum level at the ROI's edge.
 */
double cdf_step_par_scale( const RoiInfo &roi, const size_t order )
{
  const double range = roi.upper_energy - roi.lower_energy;

  double scale = roi.cdf_step_scale;
  for( size_t i = 0; i < order; ++i )
    scale /= ((range > 0.0) ? range : 1.0);

  return scale;
}//double cdf_step_par_scale( const RoiInfo &, const size_t )


/** Natural scale of peak `i`'s amplitude parameter, so the Ceres variable is O(1). */
double roi_amp_par_scale( const RoiInfo &roi, const size_t peak_index )
{
  const double amp = roi.peaks[peak_index]->amplitude();
  if( std::isfinite(amp) && (amp > 1.0) )
    return amp;

  // A peak that has not been fit yet - or one that came back from the very defect this parameter
  //  block exists to fix, whose amplitude is exactly 1 - needs a scale from the data instead, or
  //  the parameter is in raw counts and its ceiling would sit absurdly low.
  const double sigma = roi.peaks[peak_index]->sigma();
  const double range = roi.upper_energy - roi.lower_energy;
  const double roi_counts = roi.data_area;
  const double frac = ((range > 0.0) && std::isfinite(sigma) && (sigma > 0.0))
                      ? (std::min)( 1.0, (2.0*sigma)/range ) : 1.0;

  const double est = frac * roi_counts;

  return (std::isfinite(est) && (est > 1.0)) ? est : 1.0;
}//double roi_amp_par_scale( const RoiInfo &, const size_t )


/** Number of peak-amplitude parameters this ROI contributes to the Ceres parameter vector.

 Normally zero: the amplitudes are linear in the model, so the least-squares solve inside
 `fit_amp_and_offset_imp(...)` recovers them for free and far more robustly than Ceres would.
 But that solve also solves the continuum polynomial, so it cannot be used when the caller has
 asked for a continuum coefficient to be held fixed - in that case the amplitudes have to be
 Ceres parameters like everything else, or they never get solved at all.
 */
size_t roi_amp_parameter_count( const RoiInfo &roi )
{
  if( roi.use_lls_for_cont )
    return 0;

  size_t nfit = 0;
  for( const std::shared_ptr<const PeakDef> &p : roi.peaks )
    nfit += p->fitFor( PeakDef::GaussAmplitude ) ? 1 : 0;

  return nfit;
}//size_t roi_amp_parameter_count( const RoiInfo &roi )


/** Number of continuum parameters this ROI contributes to the Ceres parameter vector.

 When the LLS solves the continuum, the polynomial terms are not Ceres parameters at all; only the
 peak-CDF step coefficients remain, because they are bilinear with the peak amplitudes and so
 cannot be part of the linear solve.  When it does not (any coefficient held fixed), every
 continuum parameter is a Ceres parameter.

 They occupy the first `roi_cont_parameter_count(roi)` slots of the ROI's parameter block.
 */
size_t roi_cont_parameter_count( const RoiInfo &roi )
{
  return roi.use_lls_for_cont ? PeakContinuum::num_cdf_step_pars( roi.offset_type )
                              : PeakContinuum::num_parameters( roi.offset_type );
}//size_t roi_cont_parameter_count( const RoiInfo &roi )


/** Computes `RoiInfo::cdf_step_scale` - the natural keV^-1 scale of a peak-CDF step coefficient.

 The step contributes `step_coeff * SUM_j(amp_j * CDF_j) * dx` counts to a channel, so
 `step_coeff * SUM(amp)` is a continuum count density.  Dividing the continuum's own density by
 the ROI peak area therefore gives a scale in the same units as `step_coeff`, and the ratio
 `step_coeff / scale` is the fractional change the step makes to the continuum.

 Both estimates deliberately fail toward being *too large*: overestimating the scale only loosens
 the parameter bound, whereas underestimating it would clamp a real step.  The result is always
 finite and strictly positive.
 */
double cdf_step_scale_for_roi( const RoiInfo &roi,
                               const std::shared_ptr<const SpecUtils::Measurement> &data )
{
  const double roi_width = roi.upper_energy - roi.lower_energy;
  if( !data || (roi.upper_channel < roi.lower_channel) || (roi_width <= 0.0) )
    return 1.0;

  const size_t nchan = 1 + roi.upper_channel - roi.lower_channel;

  // Continuum level from the ROI's edge channels - mostly continuum, little peak.
  const size_t nedge = std::max( size_t(1), std::min( size_t(4), nchan/4 ) );
  double low_sum = 0.0, up_sum = 0.0, low_width = 0.0, up_width = 0.0, roi_sum = 0.0;
  for( size_t i = 0; i < nchan; ++i )
  {
    const size_t channel = roi.lower_channel + i;
    const double counts = data->gamma_channel_content( channel );
    const double width = data->gamma_channel_width( channel );
    roi_sum += counts;

    if( i < nedge )
    {
      low_sum += counts;
      low_width += width;
    }

    if( (i + nedge) >= nchan )
    {
      up_sum += counts;
      up_width += width;
    }
  }//for( size_t i = 0; i < nchan; ++i )

  double density = 0.0;
  if( (low_width > 0.0) && (up_width > 0.0) )
    density = 0.5*((low_sum/low_width) + (up_sum/up_width));

  if( !std::isfinite(density) || (density <= 0.0) )
    density = roi_sum / roi_width;               // includes the peaks; an over-estimate

  if( !std::isfinite(density) || (density <= 0.0) )
    density = 1.0 / roi_width;                   // "one count across the ROI"; never zero

  // Total peak area in the ROI, including peaks whose amplitude is not being fit - the evaluator
  //  sums over all of them.
  double total_amp = 0.0;
  for( const std::shared_ptr<const PeakDef> &p : roi.peaks )
    total_amp += std::max( p->amplitude(), 0.0 );

  if( !std::isfinite(total_amp) || (total_amp < 1.0) )
  {
    // Fresh candidate peaks can still have zero amplitude; estimate it from the data so the
    //  resulting bound stays meaningful rather than becoming vacuous.
    total_amp = std::max( 1.0, roi_sum - (density * roi_width) );
  }

  const double scale = density / total_amp;

  return (!std::isfinite(scale) || (scale <= 0.0)) ? 1.0 : scale;
}//double cdf_step_scale_for_roi( const RoiInfo &, data )


/** PeakFitDiffCostFunction fits peaks from one or more ROIs simultaneously using Ceres.
 Equivalent of the MultiPeakFitChi2Fcn class, but using Levenberg-Marquardt differentiation.

 When multiple ROIs are present, skew parameters may be energy-dependent (interpolated between
 anchor energies at the spectrum lower/upper bounds), if the ROIs span more than 100 keV and
 the skew type has energy-dependent parameters.

 Parameter layout (default / shared-skew mode):
   [skew_lower_pars (num_skew values) | skew_upper_pars* (M values, only energy-dep params)]
   | ROI_0_cont | ROI_0_sigma | ROI_0_mean | ROI_0_amp** | ROI_1_cont | ... 
   * only present when m_fit_skew_energy_dependence == true

 Parameter layout (IndependentSkewValues option):
   ROI_0_cont | ROI_0_sigma | ROI_0_mean | ROI_0_amp** | ROI_0_skew (num_skew values)
   | ROI_1_cont | ROI_1_sigma | ROI_1_mean | ROI_1_amp** | ROI_1_skew | ...
   There is no shared skew block; each ROI carries its own num_skew parameters at the end of
   its per-ROI block.

   ** ROI_i_amp is present ONLY when that ROI's continuum is not being solved by the linear
      least-squares (i.e. a polynomial coefficient is pinned) - normally the amplitudes are
      recovered by the LLS and cost no Ceres parameters at all.  See roi_amp_parameter_count().
      Anything that indexes past the mean block must add it; see roi_skew_ptr / skew_base_idx.

 This whole-vector layout is what the solve's results (parameters, uncertainties, covariance) are in.
 One ROI is given to Ceres as one parameter block of it; several ROIs as a block of the shared skew's
 free values and one of each ROI's (see `JointFitBlocks`), each ROI's residuals depending only on its
 own block and the skew's.  `roi_to_peaks(...)` evaluates one ROI.
*/
struct PeakFitDiffCostFunction
{
  /** A struct with the info to feed into Ceres. */
  struct ProblemSetup
  {
    /** The starting parameters to use. */
    vector<double> m_parameters;
    /** The indexes of paramters that need to be held constant in the fit.  E.g. if a mean is held constant for a peak whose FWHM/amp is being fit. */
    vector<int> m_constant_parameters;
    /** Lower bounds parameters should be allowed to go to; will not have a value if it shouldnt be restricted. Will be same size as `m_parameters`. */
    vector<std::optional<double>> m_lower_bounds;
    /** Upper bounds parameters should be allowed to go to; will not have a value if it shouldnt be restricted. Will be same size as `m_parameters`. */
    vector<std::optional<double>> m_upper_bounds;
  };//struct ProblemSetup


  /** Build the vector of RoiInfo structs from the starting peaks of each spectrum.
   Groups each spectrum's peaks by shared PeakContinuum pointer, fills channel bounds, sigma, etc.
   The ROIs are ordered by spectrum, then by lower energy within each spectrum.
   Static so it can be called from the constructor initializer list.
  */
  static std::vector<RoiInfo> make_rois( const std::vector<SpectrumPeaks> &spectra,
                                         const FitObjective objective )
  {
    std::vector<RoiInfo> rois;

    for( size_t spectrum_index = 0; spectrum_index < spectra.size(); ++spectrum_index )
    {
      const std::shared_ptr<const SpecUtils::Measurement> &data = spectra[spectrum_index].data;
      if( !data || !data->gamma_counts() || data->gamma_counts()->empty() )
        throw runtime_error( "PeakFitDiffCostFunction: !data or !gamma_counts() for spectrum "
                             + std::to_string(spectrum_index) );

      // Group peaks by continuum pointer - within this spectrum only, so the ROIs of two spectra are
      //  never merged, even if they share PeakContinuum objects.
      std::map<std::shared_ptr<const PeakContinuum>, std::vector<std::shared_ptr<const PeakDef>>> cont_to_peaks;
      for( const auto &p : spectra[spectrum_index].peaks )
        cont_to_peaks[p->continuum()].push_back( p );

      const size_t first_roi_index = rois.size();
      add_spectrum_rois( data, spectrum_index, cont_to_peaks, objective, rois );

      // Sort this spectrum's ROIs by lower energy (`cont_to_peaks` is in order of address, which differs from
      //  run to run, so ties must be broken by something else)
      std::sort( rois.begin() + first_roi_index, rois.end(), []( const RoiInfo &a, const RoiInfo &b ){
        if( a.lower_energy != b.lower_energy )
          return a.lower_energy < b.lower_energy;
        if( a.upper_energy != b.upper_energy )
          return a.upper_energy < b.upper_energy;
        return (!a.peaks.empty() && !b.peaks.empty()) && (a.peaks.front()->mean() < b.peaks.front()->mean());
      } );
    }//for( loop over spectra )

    return rois;
  }//make_rois(...)


  /** Appends a RoiInfo to `rois` for each continuum of `cont_to_peaks`, all fit to `data`. */
  static void add_spectrum_rois( const std::shared_ptr<const SpecUtils::Measurement> &data,
      const size_t spectrum_index,
      const std::map<std::shared_ptr<const PeakContinuum>, std::vector<std::shared_ptr<const PeakDef>>> &cont_to_peaks,
      const FitObjective objective,
      std::vector<RoiInfo> &rois )
  {
    for( const auto &kv : cont_to_peaks )
    {
      RoiInfo roi;
      roi.peaks = kv.second;
      std::sort( roi.peaks.begin(), roi.peaks.end(), &PeakDef::lessThanByMeanShrdPtr );

      const std::shared_ptr<const PeakContinuum> &cont = kv.first;
      roi.data = data;
      roi.spectrum_index = spectrum_index;
      roi.lower_energy = cont->lowerEnergy();
      roi.upper_energy = cont->upperEnergy();
      roi.lower_channel = data->find_gamma_channel( static_cast<float>( roi.lower_energy ) );
      roi.upper_channel = data->find_gamma_channel( static_cast<float>( roi.upper_energy ) );
      roi.offset_type = cont->type();
      if( roi.offset_type == PeakContinuum::OffsetType::External )
        roi.external_continuum = cont->externalContinuum();

      const double prev_ref = cont->referenceEnergy();
      const bool ref_in_roi = ((prev_ref >= roi.lower_energy) && (prev_ref <= roi.upper_energy));
      const bool keep_ref = ref_in_roi || (std::isfinite(prev_ref) && !pins_allow_moving_reference( *cont ));
      roi.ref_energy = keep_ref ? prev_ref : roi.lower_energy;

      // Use LLS for continuum if all continuum params are being fit (or NoOffset/External)
      if( (roi.offset_type == PeakContinuum::OffsetType::NoOffset)
          || (roi.offset_type == PeakContinuum::OffsetType::External) )
      {
        roi.use_lls_for_cont = true;
      }
      else
      {
        // Only a pinned *polynomial* coefficient forces us off the LLS path.  The peak-CDF step
        //  coefficients are Ceres parameters either way, so pinning one of those is honoured by
        //  simply marking it constant - see setup_roi_parameters(...).
        const size_t num_poly = PeakContinuum::num_linear_fit_pars( roi.offset_type );
        const vector<bool> cont_fit_for = cont->fitForParameter();

        roi.use_lls_for_cont = true;
        for( size_t i = 0; (i < num_poly) && (i < cont_fit_for.size()); ++i )
        {
          if( !cont_fit_for[i] )
          {
            roi.use_lls_for_cont = false;
            break;
          }
        }
      }

      // The all-in-Ceres objective makes every parameter a Ceres parameter (an External continuum
      //  is not one, so never gets that objective - see `fit_peaks_in_roi_imp(...)`).
      assert( (objective != FitObjective::PoissonAllInCeres)
              || (roi.offset_type != PeakContinuum::OffsetType::External) );
      roi.chi2_uses_lls_for_cont = roi.use_lls_for_cont;
      if( objective == FitObjective::PoissonAllInCeres )
        roi.use_lls_for_cont = false;


      // Max sigma across all peaks in this ROI
      roi.max_initial_sigma = 1.0;
      for( const auto &p : roi.peaks )
      {
        const double s = p->sigma();
        if( !isinf(s) && !isnan(s) && (s > 0.01) )
          roi.max_initial_sigma = std::max( roi.max_initial_sigma, s );
      }

      // Count how many peaks have Sigma being fit
      roi.num_fit_sigmas = 0;
      for( const auto &p : roi.peaks )
      {
        roi.num_fit_sigmas += p->fitFor( PeakDef::Sigma ) ? 1 : 0;
        roi.fits_peak_shape |= (p->fitFor( PeakDef::Sigma ) || p->fitFor( PeakDef::Mean ));
      }

      roi.data_area = 0.0;
      if( data && (roi.upper_channel >= roi.lower_channel) )
      {
        for( size_t ch = roi.lower_channel; ch <= roi.upper_channel; ++ch )
          roi.data_area += std::max( 0.0, static_cast<double>( data->gamma_channel_content(ch) ) );
      }

      // Scale that makes the peak-CDF step coefficient a dimensionless O(1) quantity; see the
      //  `RoiInfo::cdf_step_scale` documentation.
      if( PeakContinuum::num_cdf_step_pars( roi.offset_type ) )
        roi.cdf_step_scale = cdf_step_scale_for_roi( roi, data );

      rois.push_back( std::move(roi) );
    }//for( auto &kv : cont_to_peaks )
  }//add_spectrum_rois(...)


  /** The lowest and highest energies of the spectra - the anchors energy-dependent skew is linear
   between (see #roi_skew_frac).  For a single spectrum, its own energy range.
   */
  static double spectra_lower_energy( const std::vector<SpectrumPeaks> &spectra )
  {
    double answer = std::numeric_limits<double>::infinity();
    for( const SpectrumPeaks &spectrum : spectra )
    {
      if( spectrum.data && spectrum.data->num_gamma_channels() )
        answer = (std::min)( answer, static_cast<double>( spectrum.data->gamma_channel_lower( 0 ) ) );
    }
    return answer;
  }//spectra_lower_energy(...)


  static double spectra_upper_energy( const std::vector<SpectrumPeaks> &spectra )
  {
    double answer = -std::numeric_limits<double>::infinity();
    for( const SpectrumPeaks &spectrum : spectra )
    {
      const size_t nchannel = spectrum.data ? spectrum.data->num_gamma_channels() : size_t(0);
      if( nchannel )
        answer = (std::max)( answer, static_cast<double>( spectrum.data->gamma_channel_upper( nchannel - 1 ) ) );
    }
    return answer;
  }//spectra_upper_energy(...)


  /** Fits the ROIs of one spectrum (the `roi_lower_energy`, `roi_upper_energy`, and
   `continuum_ref_energy` arguments are kept for API compatibility, and ignored - the ROIs come from
   the peaks).
   */
  PeakFitDiffCostFunction( const std::shared_ptr<const SpecUtils::Measurement> data,
                           const std::vector<std::shared_ptr<const PeakDef>> &starting_peaks,
                           const double roi_lower_energy,
                           const double roi_upper_energy,
                           const double continuum_ref_energy,
                           const PeakDef::SkewType skew_type,
                           const PeakFitUtils::CoarseResolutionType det_type,
                           const Wt::WFlags<PeakFitLM::PeakFitLMOptions> options,
                           const FitObjective objective = FitObjective::NeymanChi2 )
  : PeakFitDiffCostFunction( std::vector<SpectrumPeaks>{ SpectrumPeaks{ data, starting_peaks } },
                             skew_type, det_type, options, objective )
  {
  }


  /** Fits the ROIs of one or more spectra (e.g., of the same detector) together: each ROI is fit to
   its own spectrum, but the skew is shared (or related) across all of them.
   */
  PeakFitDiffCostFunction( const std::vector<SpectrumPeaks> &spectra,
                           const PeakDef::SkewType skew_type,
                           const PeakFitUtils::CoarseResolutionType det_type,
                           const Wt::WFlags<PeakFitLM::PeakFitLMOptions> options,
                           const FitObjective objective = FitObjective::NeymanChi2 )
  : m_num_spectra( spectra.size() ),
    m_skew_type( skew_type ),
    m_det_type( det_type ),
    m_options( effective_options( options, spectra ) ),
    m_objective( objective ),
    m_ncalls( 0 ),
    m_rois( make_rois( spectra, m_objective ) ),
    m_total_num_peaks( ([this]() -> size_t {
      size_t n = 0;
      for( const RoiInfo &r : m_rois )
        n += r.peaks.size();
      return n;
    })() ),
    m_fit_skew_energy_dependence( ([this, &skew_type]() -> bool {
      // IndependentSkewValues uses per-ROI skew blocks, not a shared energy-dependent block
      if( m_options.test( PeakFitLM::PeakFitLMOptions::IndependentSkewValues ) )
        return false;
      if( m_rois.size() <= 1 )
        return false;
      if( PeakDef::num_skew_parameters( skew_type ) == 0 )
        return false;
      // Check if any skew parameters are energy-dependent
      bool any_energy_dep = false;
      for( size_t i = 0; i < PeakDef::num_skew_parameters( skew_type ); ++i )
      {
        const auto ct = PeakDef::CoefficientType( static_cast<int>(PeakDef::SkewPar0) + static_cast<int>(i) );
        if( PeakDef::is_energy_dependent( skew_type, ct ) )
        {
          any_energy_dep = true;
          break;
        }
      }
      if( !any_energy_dep )
        return false;
      // Only energy-dependent if ROIs span more than 100 keV (the ROIs are only sorted within each
      //  spectrum, so take the extremes over all of them)
      double lower = m_rois.front().lower_energy, upper = m_rois.front().upper_energy;
      for( const RoiInfo &roi : m_rois )
      {
        lower = (std::min)( lower, roi.lower_energy );
        upper = (std::max)( upper, roi.upper_energy );
      }
      return (upper - lower) >= 100.0;
    })() ),
    m_skew_anchor_lower_energy( spectra_lower_energy( spectra ) ),
    m_skew_anchor_upper_energy( spectra_upper_energy( spectra ) ),
    m_num_parameters( number_parameters() ),
    m_num_residuals( number_residuals() )
#if( PEAK_FIT_LM_PARALLEL_ROIS )
    , m_thread_pool( (m_rois.size() > 2)
        ? std::make_unique<boost::asio::thread_pool>(
            std::min( m_rois.size(),
                      static_cast<size_t>( std::max( 1, SpecUtilsAsync::num_physical_cpu_cores() ) ) ) )
        : nullptr )
#endif
  {
    if( m_rois.empty() )
      throw runtime_error( "PeakFitDiffCostFunction: no ROIs to fit" );

    for( const RoiInfo &roi : m_rois )
    {
      // The data was checked valid in `make_rois(...)`
      const std::vector<float> &counts = *roi.data->gamma_counts();
      const std::shared_ptr<const vector<float>> &energies = roi.data->channel_energies();
      const string where = (m_num_spectra > 1) ? (" (spectrum " + std::to_string(roi.spectrum_index) + ")") : string();

      if( roi.lower_energy >= roi.upper_energy )
        throw runtime_error( "PeakFitDiffCostFunction: ROI lower_energy >= upper_energy" + where );
      if( roi.upper_channel < roi.lower_channel )
        throw runtime_error( "PeakFitDiffCostFunction: ROI upper_channel < lower_channel" + where );
      if( roi.upper_channel >= counts.size() )
        throw runtime_error( "PeakFitDiffCostFunction: ROI upper_channel >= counts.size()" + where );
      if( !energies || (roi.upper_channel >= energies->size()) )
        throw runtime_error( "PeakFitDiffCostFunction: ROI upper_channel >= energies.size()" + where );
      if( roi.peaks.empty() )
        throw runtime_error( "PeakFitDiffCostFunction: ROI has no peaks" + where );
      if( roi.peaks.size() >= (roi.upper_channel - roi.lower_channel) )
        throw runtime_error( "PeakFitDiffCostFunction: too many peaks for ROI channel range" + where );

      if( (roi.offset_type == PeakContinuum::OffsetType::External)
          && (!roi.external_continuum
              || (roi.external_continuum->num_gamma_channels() < 7)
              || !roi.external_continuum->energy_calibration()
              || !roi.external_continuum->energy_calibration()->valid()) )
        throw runtime_error( "PeakFitDiffCostFunction: external continuum wanted but not valid" + where );
    }//for( const RoiInfo &roi : m_rois )

    // Check all ROIs have positive DOF
    m_roi_dofs.resize( m_rois.size() );
    for( size_t i = 0; i < m_rois.size(); ++i )
    {
      m_roi_dofs[i] = dof_for_roi( i );
      if( m_roi_dofs[i] <= 0.0 )
        throw runtime_error( "PeakFitDiffCostFunction: not enough data channels to fit parameters in ROI"
                     + ((m_num_spectra > 1) ? (" (spectrum " + std::to_string(m_rois[i].spectrum_index) + ")") : string()) );
    }
  }//PeakFitDiffCostFunction constructor


  // Returns count of sigma parameters for one ROI
  size_t roi_sigma_parameter_count( const RoiInfo &roi ) const
  {
    if( m_options.test( PeakFitLM::PeakFitLMOptions::AllPeakFwhmIndependent ) )
      return roi.num_fit_sigmas;
    else
      return std::min( roi.num_fit_sigmas, size_t(2) );
  }

  // Returns total parameter count for one ROI (cont + sigma + mean params, plus per-ROI skew
  // when IndependentSkewValues is set).
  size_t roi_parameter_count( const RoiInfo &roi ) const
  {
    const size_t cont_pars = roi_cont_parameter_count( roi );
    size_t n = cont_pars + roi_sigma_parameter_count( roi ) + roi.peaks.size()
               + roi_amp_parameter_count( roi );
    if( m_options.test( PeakFitLM::PeakFitLMOptions::IndependentSkewValues ) )
      n += PeakDef::num_skew_parameters( m_skew_type );
    return n;
  }

  // Returns total residual count for one ROI (data channels + punishment residuals)
  size_t roi_residual_count( const RoiInfo &roi ) const
  {
    const size_t n_chan = roi.upper_channel - roi.lower_channel + 1;
    const bool punish_close = !m_options.test( PeakFitLM::PeakFitLMOptions::DoNotPunishForBeingToClose );
#if( ENABLE_PUNISH_STAT_INSIG_PEAKS )
    const bool punish_insig = m_options.test( PeakFitLM::PeakFitLMOptions::PunishForPeakBeingStatInsig );
#else
    const bool punish_insig = false;
#endif
    size_t n = n_chan;
    if( (punish_close || punish_insig) && roi.peaks.size() > 1 )
      n += roi.peaks.size() - 1;
    if( punish_insig )
      n += 1;
    return n;
  }

  // Returns count of shared skew parameters (doubles for energy-dep params when multi-ROI).
  // Returns 0 when IndependentSkewValues is set, since skew params are folded into each ROI block.
  size_t skew_parameter_count() const
  {
    if( m_options.test( PeakFitLM::PeakFitLMOptions::IndependentSkewValues ) )
      return 0;

    const size_t num_skew = PeakDef::num_skew_parameters( m_skew_type );
    if( !m_fit_skew_energy_dependence )
      return num_skew;

    // Layout: [sp0..spN-1 (lower/base values)] [upper values for energy-dep params only]
    size_t num_energy_dep = 0;
    for( size_t i = 0; i < num_skew; ++i )
    {
      const auto ct = PeakDef::CoefficientType( static_cast<int>(PeakDef::SkewPar0) + static_cast<int>(i) );
      if( PeakDef::is_energy_dependent( m_skew_type, ct ) )
        num_energy_dep += 1;
    }
    return num_skew + num_energy_dep;
  }

  // Returns degrees of freedom for a single ROI.
  // Shared skew parameters are not counted here (they span all ROIs).
  // When IndependentSkewValues is set, per-ROI skew parameters are counted here.
  //
  // KNOWN DISCREPANCY, pre-existing and deliberately left alone (2026-09): on the LLS path
  //  `roi_cont_parameter_count(roi)` returns only `num_cdf_step_pars(type)`, which is zero for
  //  every non-CDF continuum type, so the 1-4 polynomial coefficients that
  //  `PeakFit::fit_amp_and_offset_imp(...)` solves never reduce DOF.  They are fit, so they do
  //  consume it, and this overstates DOF by `num_linear_fit_pars(type)` for every ROI on this
  //  path (it is decided by `chi2_uses_lls_for_cont`, so the all-in-Ceres objective stamps the
  //  same convention).  `get_chi2_and_dof_for_roi(...)` in src/PeakFit.cpp counts every free continuum
  //  parameter and is the correct convention; see the long note there for why the fix has not been
  //  applied (the stamped chi2/DOF gates automated peak acceptance) and for the other, deliberate,
  //  divergences between the two.  If you fix this, count `continuum()->fitForParameter()`
  //  directly - do NOT change `roi_cont_parameter_count()`, which also sizes and indexes the Ceres
  //  parameter blocks.
  double dof_for_roi( const size_t roi_index ) const
  {
    assert( roi_index < m_rois.size() );
    const RoiInfo &roi = m_rois[roi_index];
    const double num_channels = static_cast<double>( 1 + roi.upper_channel - roi.lower_channel );
    const size_t num_fit_cont = roi.chi2_uses_lls_for_cont ? PeakContinuum::num_cdf_step_pars( roi.offset_type )
                                                           : PeakContinuum::num_parameters( roi.offset_type );

    size_t num_fixed = 0;
    for( const auto &p : roi.peaks )
    {
      num_fixed += p->fitFor( PeakDef::GaussAmplitude ) ? 0 : 1;
      num_fixed += p->fitFor( PeakDef::Mean ) ? 0 : 1;
    }
    {
      // Continuum coefficients the caller pinned do not consume a degree of freedom.  On the LLS
      //  path only the peak-CDF step coefficients are ours to count (the polynomial terms are not
      //  in `num_fit_cont` there); off it, every continuum parameter is.
      const vector<bool> cont_fit_for = roi.peaks[0]->continuum()->fitForParameter();
      const size_t first = roi.chi2_uses_lls_for_cont
                           ? PeakContinuum::num_linear_fit_pars( roi.offset_type ) : size_t(0);
      for( size_t i = first; i < cont_fit_for.size(); ++i )
        num_fixed += cont_fit_for[i] ? 0 : 1;
    }

    // Count fitted per-ROI skew parameters when IndependentSkewValues is active.
    // Mirrors setup_roi_parameters exactly: a parameter is counted as fitted if ANY
    // matching-type peak in the ROI has fitFor==true for it (OR semantics).
    size_t num_fit_skew = 0;
    if( m_options.test( PeakFitLM::PeakFitLMOptions::IndependentSkewValues ) )
    {
      const size_t num_skew_pars = PeakDef::num_skew_parameters( m_skew_type );
      if( num_skew_pars > 0 )
      {
        vector<bool> fit_skew( num_skew_pars, false );
        for( const auto &p : roi.peaks )
        {
          if( p->skewType() != m_skew_type )
            continue;
          for( size_t i = 0; i < num_skew_pars; ++i )
          {
            const auto ct = PeakDef::CoefficientType( static_cast<int>(PeakDef::SkewPar0) + static_cast<int>(i) );
            if( p->fitFor( ct ) )
              fit_skew[i] = true;
          }
        }
        for( const bool fit : fit_skew )
          num_fit_skew += fit ? 1 : 0;
      }
    }

    return num_channels
           - 2.0*static_cast<double>( roi.peaks.size() )
           + static_cast<double>( num_fixed )
           - static_cast<double>( roi_sigma_parameter_count( roi ) )
           - static_cast<double>( num_fit_cont )
           - static_cast<double>( num_fit_skew );
  }

  // Returns all starting peaks flattened across all ROIs (for skew param initialization)
  std::vector<std::shared_ptr<const PeakDef>> all_starting_peaks() const
  {
    std::vector<std::shared_ptr<const PeakDef>> all;
    for( const RoiInfo &roi : m_rois )
      for( const auto &p : roi.peaks )
        all.push_back( p );
    return all;
  }

  /** Splits peaks from `parametersToPeaks(...)` - each ROI's peaks, in `m_rois` order - by the
   spectrum their ROI is from; the result has `m_num_spectra` entries.
   */
  std::vector<std::vector<PeakDef>> peaks_by_spectrum( std::vector<PeakDef> &&peaks ) const
  {
    if( peaks.size() != m_total_num_peaks )
      throw std::logic_error( "PeakFitDiffCostFunction::peaks_by_spectrum: wrong number of peaks" );

    std::vector<std::vector<PeakDef>> answer( m_num_spectra );
    size_t peak_index = 0;
    for( const RoiInfo &roi : m_rois )
    {
      assert( roi.spectrum_index < m_num_spectra );
      for( size_t i = 0; i < roi.peaks.size(); ++i, ++peak_index )
        answer[roi.spectrum_index].push_back( std::move( peaks[peak_index] ) );
    }

    return answer;
  }//peaks_by_spectrum(...)

  // Computes total parameter count from scratch (called from initializer list)
  size_t number_parameters() const
  {
    size_t n = skew_parameter_count();
    for( const RoiInfo &roi : m_rois )
      n += roi_parameter_count( roi );
    return n;
  }

  // Computes total residual count from scratch (called from initializer list)
  size_t number_residuals() const
  {
    size_t n = 0;
    for( const RoiInfo &roi : m_rois )
      n += roi_residual_count( roi );
    return n;
  }


  //
  template<typename T>
  static std::shared_ptr<T> create_continuum( const std::shared_ptr<T> &other_cont [[maybe_unused]]) {
      return std::make_shared<T>();
  }

  /** Where between the skew anchor energies a ROI's energy-dependent skew is evaluated: the ROI's
   center.  Every peak in a ROI gets this one skew, as the linear amplitude solve takes a single skew
   for all of a ROI's peaks - so the model fit, and the peaks returned, are the same.
   */
  double roi_skew_frac( const RoiInfo &roi ) const
  {
    const double energy = 0.5*(roi.lower_energy + roi.upper_energy);
    return (energy - m_skew_anchor_lower_energy) / (m_skew_anchor_upper_energy - m_skew_anchor_lower_energy);
  }


  /** The skew values for a ROI: `params[0..num_skew-1]`, with the energy-dependent ones interpolated
   to `skew_frac` when the skew is energy dependent - see #roi_skew_frac and #apply_skew_to_peaks.
   */
  template<typename T>
  vector<T> skew_values( const T * const params, const double skew_frac ) const
  {
    const size_t num_skew = PeakDef::num_skew_parameters( m_skew_type );
    vector<T> values( params, params + num_skew );
    if( !m_fit_skew_energy_dependence )
      return values;

    size_t upper_offset = num_skew;
    for( size_t i = 0; i < num_skew; ++i )
    {
      const auto ct = PeakDef::CoefficientType( static_cast<int>(PeakDef::SkewPar0) + static_cast<int>(i) );
      if( PeakDef::is_energy_dependent( m_skew_type, ct ) )
      {
        values[i] = params[i] + T(skew_frac) * (params[upper_offset] - params[i]);
        upper_offset += 1;
      }
    }
    return values;
  }//skew_values(...)


  /** Whether a peak's "mean" parameter is where the peak is seen to be, see `RefineHalfMaxLocation`. */
  bool par_is_half_max_location( const PeakDef &src_peak ) const
  {
    // (the VoigtPlusBortel exception's peaks do not have the fit's skew type)
    return m_options.test( PeakFitLM::PeakFitLMOptions::RefineHalfMaxLocation )
           && PeakDists::has_exgauss_tail( m_skew_type )
           && (src_peak.skewType() == m_skew_type)
           && src_peak.fitFor( PeakDef::Mean );
  }//par_is_half_max_location(...)


  /** Where a peak is seen to be - see `PeakDists::half_max_mean_offset(...)`. */
  static double half_max_location( const PeakDef &peak )
  {
    const double * const skew = peak.coefficients() + PeakDef::CoefficientType::SkewPar0;
    return peak.mean() - PeakDists::half_max_mean_offset( peak.skewType(), skew, peak.sigma() );
  }//half_max_location(...)


  /** The uncertainty of a peak's mean when its parameter is its half-maximum location: that of the
   location, sigma, and the skew, propagated through `mean = location + half_max_mean_offset(...)`.

   @param location_gradient The location's parameter, by index in the whole parameter vector, and the
          derivative of the location with respect to it.
   @param sigma_gradient The same for each parameter that sigma depends on.
   */
  double half_max_mean_uncert( const pair<size_t,double> &location_gradient,
                               const vector<pair<size_t,double>> &sigma_gradient,
                               const double sigma,
                               const double * const skew_params,
                               const size_t skew_params_offset,
                               const double skew_frac,
                               const double * const uncertainties,
                               const double * const covariance,
                               const size_t num_total_pars ) const
  {
    // The derivatives of the offset with respect to sigma, and the skew values
    typedef ceres::Jet<double,4> Jet;
    const size_t num_skew = PeakDef::num_skew_parameters( m_skew_type );
    assert( num_skew <= 3 );
    const vector<double> skew_vals = skew_values( skew_params, skew_frac );
    Jet skew[3];
    for( size_t i = 0; i < num_skew; ++i )
      skew[i] = Jet( skew_vals[i], static_cast<int>(1 + i) );
    const Jet offset = PeakDists::half_max_mean_offset( m_skew_type, skew, Jet( sigma, 0 ) );

    // ...and so of the mean with respect to the fit parameters
    vector<pair<size_t,double>> gradient{ location_gradient };
    for( const pair<size_t,double> &par : sigma_gradient )
      gradient.emplace_back( par.first, offset.v[0]*par.second );

    size_t upper_offset = num_skew;
    for( size_t i = 0; i < num_skew; ++i )
    {
      const auto ct = PeakDef::CoefficientType( static_cast<int>(PeakDef::SkewPar0) + static_cast<int>(i) );
      const double deriv = offset.v[1 + i];
      if( m_fit_skew_energy_dependence && PeakDef::is_energy_dependent( m_skew_type, ct ) )
      {
        gradient.emplace_back( skew_params_offset + i, (1.0 - skew_frac)*deriv );
        gradient.emplace_back( skew_params_offset + upper_offset, skew_frac*deriv );
        upper_offset += 1;
      }else
      {
        gradient.emplace_back( skew_params_offset + i, deriv );
      }
    }//for( loop over skew parameters )

    double variance = 0.0;
    for( const pair<size_t,double> &lhs : gradient )
    {
      if( !covariance )
      {
        variance += pow( lhs.second*uncertainties[lhs.first], 2.0 );
        continue;
      }

      for( const pair<size_t,double> &rhs : gradient )
        variance += lhs.second * rhs.second * covariance[lhs.first*num_total_pars + rhs.first];
    }//for( loop over the parameters the mean depends on )

    return (variance > 0.0) ? sqrt( variance ) : 0.0;
  }//half_max_mean_uncert(...)


  /** Apply the shared skew parameters to all peaks in the given vector.
   For single-ROI (or no energy dependence), all peaks get the same skew values.
   For multi-ROI with energy-dependent params, the skew is interpolated between
   the lower and upper anchor energies, to `skew_frac` (the ROI's #roi_skew_frac).

   Skew parameter layout in params[0..skew_block_size-1]:
     params[0..num_skew-1]:        base (lower-anchor) values for all skew params
     params[num_skew..num_skew+M-1]: upper-anchor values for energy-dep params only (M = count of energy-dep params)

   uncertainties: if non-null, has the same layout as params (diagonal of covariance); used to
     set skew uncertainty on each peak for non-energy-dependent params.
   covariance: if non-null, the full num_total_pars x num_total_pars row-major covariance matrix
     for the entire parameter vector; needed for proper error propagation of interpolated
     energy-dependent skew params.  The indices in this matrix correspond to the global parameter
     array, so params[0] corresponds to covariance[0][0], etc.
   params_offset: the index of params[0] in the global parameter array (needed to index covariance).
  */
  template<typename PeakType, typename T>
  void apply_skew_to_peaks( vector<PeakType> &peaks, const T * const params, const double skew_frac,
                            const T * const uncertainties = nullptr,
                            const double * const covariance = nullptr,
                            const size_t num_total_pars = 0,
                            const size_t params_offset = 0 ) const
  {
    const size_t num_skew = PeakDef::num_skew_parameters( m_skew_type );
    if( num_skew == 0 )
      return;

    for( PeakType &peak : peaks )
    {
      peak.setSkewType( m_skew_type );

      if( !m_fit_skew_energy_dependence )
      {
        // Single ROI or no energy dependence: all peaks share the same skew values
        for( size_t i = 0; i < num_skew; ++i )
        {
          const auto ct = PeakDef::CoefficientType( static_cast<int>(PeakDef::SkewPar0) + static_cast<int>(i) );
          peak.set_coefficient( params[i], ct );
          if( uncertainties )
            peak.set_uncertainty( uncertainties[i], ct );
        }
      }
      else
      {
        // Multi-ROI with energy dependence: interpolate to the ROI's evaluation energy
        const T frac = T( skew_frac );

        size_t upper_offset = num_skew; // index of first upper-anchor param
        for( size_t i = 0; i < num_skew; ++i )
        {
          const auto ct = PeakDef::CoefficientType( static_cast<int>(PeakDef::SkewPar0) + static_cast<int>(i) );
          T val;
          if( PeakDef::is_energy_dependent( m_skew_type, ct ) )
          {
            // Interpolate between lower (params[i]) and upper (params[upper_offset])
            val = params[i] + frac * (params[upper_offset] - params[i]);
            peak.set_coefficient( val, ct );

            // Uncertainty propagation only applies when T=double (post-solve), not during Jet-based solve.
            if constexpr ( std::is_same_v<T, double> )
            {
              // Proper error propagation: val = (1-f)*p_lower + f*p_upper
              // sigma^2 = (1-f)^2*Var[lower] + f^2*Var[upper] + 2*(1-f)*f*Cov[lower,upper]
              if( covariance && (num_total_pars > 0) )
              {
                const double f = frac;
                const double one_minus_f = 1.0 - f;
                const size_t gi = params_offset + i;              // global index of lower-anchor param
                const size_t gu = params_offset + upper_offset;   // global index of upper-anchor param
                const double var_lower = covariance[gi * num_total_pars + gi];
                const double var_upper = covariance[gu * num_total_pars + gu];
                const double cov_lu    = covariance[gi * num_total_pars + gu];
                const double variance  = one_minus_f*one_minus_f*var_lower
                                         + f*f*var_upper
                                         + 2.0*one_minus_f*f*cov_lu;
                if( variance > 0.0 )
                  peak.set_uncertainty( sqrt(variance), ct );
              }
              else if( uncertainties )
              {
                // Fallback: propagate in quadrature ignoring correlation
                const double f = frac;
                const double sigma_lower = uncertainties[i];
                const double sigma_upper = uncertainties[upper_offset];
                const double sigma = sqrt( (1.0-f)*(1.0-f)*sigma_lower*sigma_lower
                                           + f*f*sigma_upper*sigma_upper );
                if( sigma > 0.0 )
                  peak.set_uncertainty( sigma, ct );
              }
            }//if constexpr T==double

            upper_offset += 1;
          }
          else
          {
            val = params[i];
            peak.set_coefficient( val, ct );
            if( uncertainties )
              peak.set_uncertainty( uncertainties[i], ct );
          }
        }
      }
    }//for( PeakType &peak : peaks )
  }//apply_skew_to_peaks(...)


  /** The peaks, and residuals, for the given fit parameters.

   @param residuals_only The peaks returned will not be used (i.e., only `residuals` is wanted), so
          what the starting peaks pass on to them - the user's options, sources, and so on - is
          skipped.
   */
  template<typename PeakType,typename T>
  vector<PeakType> parametersToPeaks( const T * const params, const T * const uncertainties, T *residuals,
                                      const double * const covariance = nullptr,
                                      const size_t num_total_pars = 0,
                                      std::vector<std::vector<double>> * const roi_models = nullptr,
                                      const bool residuals_only = false ) const
  {
    // Each ROI writes only its own entry, so the ROIs may be processed concurrently.
    if( roi_models )
      roi_models->assign( m_rois.size(), std::vector<double>() );

    if constexpr ( std::is_same_v<T, double> )
      tl_fit_objective_diagnostics.num_double_evals += 1;
    else
      tl_fit_objective_diagnostics.num_jet_evals += 1;

    std::unique_ptr<vector<T>> local_residuals;
    if( !residuals )
    {
      local_residuals.reset( new vector<T>( number_residuals(), T(0.0) ) );
      residuals = local_residuals->data();
    }
    else
    {
      const size_t nresids = number_residuals();
      for( size_t i = 0; i < nresids; ++i )
        residuals[i] = T(0.0);
    }

    const size_t skew_block_size = skew_parameter_count();

    // Pre-compute per-ROI parameter and residual offsets so we can launch ROIs in parallel.
    const size_t nrois = m_rois.size();
    vector<size_t> roi_param_offsets( nrois ), roi_residual_offsets( nrois );
    {
      size_t poff = skew_block_size, roff = 0;
      for( size_t i = 0; i < nrois; ++i )
      {
        roi_param_offsets[i]    = poff;
        roi_residual_offsets[i] = roff;
        poff += roi_parameter_count( m_rois[i] );
        roff += roi_residual_count( m_rois[i] );
      }
    }

    // Collect all peaks from all ROIs into the final result
    vector<PeakType> all_peaks;
    all_peaks.reserve( m_total_num_peaks );

#if( PEAK_FIT_LM_PARALLEL_ROIS )
    // For >2 ROIs, evaluate each ROI on a thread from m_thread_pool.
    // The pool is sized to physical cores and lives for the lifetime of this cost function,
    // so thread creation cost is paid once at construction, not per Ceres evaluation.
    // SpecUtilsAsync::ThreadPool (GCD backend) is deliberately avoided: creating pools
    // nested inside another pool's workers causes severe delays on macOS (see PeakFit_imp.hpp).
    // Applies to both double and Jet instantiations: Jet arithmetic is ~8x more expensive
    // per channel than double, so it benefits at least as much from parallelism.
    if( nrois > 2 )
    {
      // Per-ROI residual buffers — each thread writes to its own buffer, eliminating races.
      vector<vector<T>> roi_residual_bufs( nrois );
      for( size_t i = 0; i < nrois; ++i )
        roi_residual_bufs[i].assign( roi_residual_count( m_rois[i] ), T(0.0) );

      // One promise/future pair per ROI carries the peak vector (and any exception).
      vector<std::promise<vector<PeakType>>> promises( nrois );
      vector<std::future<vector<PeakType>>>  futures;
      futures.reserve( nrois );
      for( size_t i = 0; i < nrois; ++i )
        futures.push_back( promises[i].get_future() );

      for( size_t i = 0; i < nrois; ++i )
      {
        boost::asio::post( *m_thread_pool,
          [&, i]()
          {
            try
            {
              promises[i].set_value(
                roi_to_peaks<PeakType,T>( i, params, params + roi_param_offsets[i], roi_param_offsets[i],
                                          uncertainties, covariance, num_total_pars,
                                          roi_residual_bufs[i].data(),
                                          roi_models ? &((*roi_models)[i]) : nullptr, residuals_only ) );
            }
            catch( ... )
            {
              promises[i].set_exception( std::current_exception() );
            }
          } );
      }

      // Collect results in ROI order (preserves peak ordering)
      for( size_t i = 0; i < nrois; ++i )
      {
        vector<PeakType> roi_peaks = futures[i].get(); // re-throws any stored exception
        for( PeakType &p : roi_peaks )
          all_peaks.push_back( std::move(p) );

        // Copy ROI residuals into the shared output array (sequential, no race)
        const size_t roff = roi_residual_offsets[i];
        const size_t rcount = roi_residual_count( m_rois[i] );
        for( size_t j = 0; j < rcount; ++j )
          residuals[roff + j] = roi_residual_bufs[i][j];
      }
    }else
#endif //PEAK_FIT_LM_PARALLEL_ROIS
    {
      // Serial path: used when PEAK_FIT_LM_PARALLEL_ROIS==0 or nrois<=2.
      // Each ROI writes directly into the correct slice of `residuals`.
      for( size_t roi_idx = 0; roi_idx < nrois; ++roi_idx )
      {
        T * const roi_res = residuals + roi_residual_offsets[roi_idx];
        vector<PeakType> roi_peaks = roi_to_peaks<PeakType,T>( roi_idx, params, params + roi_param_offsets[roi_idx],
                                              roi_param_offsets[roi_idx], uncertainties, covariance, num_total_pars,
                                              roi_res, roi_models ? &((*roi_models)[roi_idx]) : nullptr,
                                              residuals_only );
        for( PeakType &p : roi_peaks )
          all_peaks.push_back( std::move(p) );
      }
    }


#if( !defined(NDEBUG) && PERFORM_DEVELOPER_CHECKS && defined(CERES_PUBLIC_JET_H_) )
    const size_t nresids = number_residuals();
    for( size_t i = 0; i < nresids; ++i )
    {
      if constexpr ( std::is_same_v<T, double> )
      {
        assert( !isnan(residuals[i]) && !isinf(residuals[i]) );
      }
      else
      {
        check_jet_for_NaN( residuals[i] );
      }
    }
#endif

    return all_peaks;
  }//parametersToPeaks(...)


  /** One ROI's peaks, and its residuals, for the given fit parameters - the work of
   `parametersToPeaks(...)` for a single ROI, so a ROI can be evaluated on its own.

   @param roi_idx The ROI, in `m_rois`.
   @param shared_skew The shared skew block (`skew_parameter_count()` values); not used with
          `IndependentSkewValues`, where the skew is in the ROI's own block.
   @param roi_params The ROI's own block (`roi_parameter_count(roi)` values).
   @param param_offset Where the ROI's block starts in the whole parameter vector, which `uncertainties`
          and `covariance` (when given) are laid out as.
   @param roi_residuals The ROI's `roi_residual_count(roi)` residuals; written to.
   @param roi_model If non-null, set to the model counts of the ROI's channels.
   @param residuals_only See `parametersToPeaks(...)`.

   Reads nothing but its arguments and constant members (and `m_irls_variances` /
   `m_fisher_variances`, which only change between solves), so ROIs may be evaluated concurrently.
   */
  template<typename PeakType,typename T>
  vector<PeakType> roi_to_peaks( const size_t roi_idx,
                                 const T * const shared_skew,
                                 const T * const roi_params,
                                 const size_t param_offset,
                                 const T * const uncertainties,
                                 const double * const covariance,
                                 const size_t num_total_pars,
                                 T * const roi_residuals,
                                 std::vector<double> * const roi_model,
                                 const bool residuals_only ) const
  {
    const RoiInfo &roi = m_rois[roi_idx];
    const size_t num_roi_peaks = roi.peaks.size();
    const size_t num_sigmas_fit = roi_sigma_parameter_count( roi );
    const size_t num_fit_cont = roi_cont_parameter_count( roi );
    const size_t num_amps_fit = roi_amp_parameter_count( roi );
    const size_t nchannel = roi.upper_channel - roi.lower_channel + 1;
    const double range = roi.upper_energy - roi.lower_energy;

    vector<PeakType> peaks, fixed_amp_peaks;
    peaks.reserve( num_roi_peaks );

    // In IndependentSkewValues mode the skew params are at the tail of this ROI's own block;
    // otherwise they are the shared (or energy-dependent) block, which starts the whole parameter
    // vector.  `skew_params_offset` is where they are in the whole vector.
    const T *roi_skew_ptr;
    size_t skew_params_offset = 0;
    if( m_options.test( PeakFitLM::PeakFitLMOptions::IndependentSkewValues ) )
    {
      const size_t local_offset = num_fit_cont + num_sigmas_fit + num_roi_peaks + num_amps_fit;
      roi_skew_ptr = roi_params + local_offset;
      skew_params_offset = param_offset + local_offset;
    }else
    {
      roi_skew_ptr = shared_skew;
    }
    const double skew_frac = roi_skew_frac( roi );
    const vector<T> roi_skew = skew_values( roi_skew_ptr, skew_frac );  //as the peaks will get

    // The VoigtPlusBortel exception (see `fit_peaks_in_spectra_LM(...)`): with a Bortel or
    //  GaussPlusBortel skew, a starting peak of VoigtPlusBortel type is fit (and reported) as
    //  VoigtPlusBortel - its Lorentzian width (and, with a Bortel skew, its R) held at its starting
    //  value, its tail (and R) the skew's.  For those, the input peak each of `peaks` and
    //  `fixed_amp_peaks` was made from (only filled when the ROI has one).
    const bool voigt_exception_type = (m_skew_type == PeakDef::SkewType::Bortel)
                                      || (m_skew_type == PeakDef::SkewType::GaussPlusBortel);
    const bool any_voigt = voigt_exception_type
          && std::any_of( begin(roi.peaks), end(roi.peaks), []( const std::shared_ptr<const PeakDef> &p ){
               return p->skewType() == PeakDef::SkewType::VoigtPlusBortel; } );
    vector<const PeakDef *> peak_sources, fixed_amp_sources;

    // Compute min/max means across this ROI for sigma interpolation
    T min_mean = T( std::numeric_limits<double>::infinity() );
    T max_mean = T( -std::numeric_limits<double>::infinity() );
    for( size_t i = 0; i < num_roi_peaks; ++i )
    {
      const size_t mean_par_index = num_fit_cont + num_sigmas_fit + i;
      const T frac = roi_params[mean_par_index] - T(0.5);
      const T mean = T(roi.lower_energy) + frac * T(range);
      min_mean = min( min_mean, mean );
      max_mean = max( max_mean, mean );
    }

    size_t fit_sigma_num = 0, fit_amp_num = 0;
    for( size_t i = 0; i < num_roi_peaks; ++i )
    {
      const std::shared_ptr<const PeakDef> &src_peak = roi.peaks[i];
      const size_t mean_par_index = num_fit_cont + num_sigmas_fit + i;
      assert( mean_par_index < roi_parameter_count( roi ) );

      const bool fit_amp = src_peak->fitFor( PeakDef::GaussAmplitude );

      // (the mean, or where the peak is seen to be; the widths between the first and last peak's are
      //  by this too)
      const T frac = roi_params[mean_par_index] - T(0.5);
      const T location = T(roi.lower_energy) + frac * T(range);

      // With the LLS in play the amplitude is a placeholder it will solve for; without it, the
      //  amplitude is a Ceres parameter of its own (scaled so the variable is O(1)).
      T amp = T(1.0), amp_uncert = T(0.0);
      if( !fit_amp )
      {
        amp = T( src_peak->amplitude() );
      }else if( num_amps_fit )
      {
        const size_t amp_index = num_fit_cont + num_sigmas_fit + num_roi_peaks + fit_amp_num;
        assert( amp_index < roi_parameter_count( roi ) );

        const double amp_scale = roi_amp_par_scale( roi, i );
        amp = roi_params[amp_index] * T(amp_scale);
        if( uncertainties )
          amp_uncert = uncertainties[param_offset + amp_index] * T(amp_scale);
      }

      T sigma, sigma_uncert;
      vector<pair<size_t,double>> sigma_gradient; //only filled for `half_max_mean_uncert(...)`
      const bool half_max_par = par_is_half_max_location( *src_peak );

      if( !src_peak->fitFor( PeakDef::Sigma ) || (num_sigmas_fit == 0) )
      {
        sigma = T( src_peak->sigma() );
        sigma_uncert = T( src_peak->sigmaUncert() );
      }
      else if( m_options.test( PeakFitLM::PeakFitLMOptions::AllPeakFwhmIndependent ) )
      {
        assert( fit_sigma_num < roi.num_fit_sigmas );
        const size_t sigma_index = num_fit_cont + fit_sigma_num;
        assert( sigma_index < roi_parameter_count( roi ) );

        sigma = roi_params[sigma_index] * T(roi.max_initial_sigma);
        sigma_uncert = uncertainties
                       ? (uncertainties[param_offset + sigma_index] * T(roi.max_initial_sigma))
                       : T(0.0);

        if( half_max_par && uncertainties )
          sigma_gradient.emplace_back( param_offset + sigma_index, roi.max_initial_sigma );

        if( isnan(sigma) || isinf(sigma) )
          throw runtime_error( "Inf or NaN sigma (AllPeakFwhmIndependent)" );
      }
      else
      {
        // First sigma param = absolute sigma for lowest-energy peak;
        // second sigma param (if present) = relative multiplier for highest-energy peak.
        const size_t sigma_index = num_fit_cont;
        sigma = roi_params[sigma_index] * T(roi.max_initial_sigma);
        sigma_uncert = uncertainties
                       ? (uncertainties[param_offset + sigma_index] * T(roi.max_initial_sigma))
                       : T(0.0);
        if( half_max_par && uncertainties )
          sigma_gradient.emplace_back( param_offset + sigma_index, roi.max_initial_sigma );

        if( (i > 0) && (num_sigmas_fit > 1) )
        {
          T frac_dist;
          const T mean_dists = max_mean - min_mean;
          if( mean_dists > T(1.0E-6) )
            frac_dist = (location - min_mean) / mean_dists;
          else
            frac_dist = T(0.5);

          const T first_sigma = sigma;
          const T last_sigma  = sigma * roi_params[sigma_index + 1];
          sigma = first_sigma + frac_dist * (last_sigma - first_sigma);

          if( uncertainties )
          {
            // sigma = M*p0*(1 + f*(p1 - 1)), with M = max_initial_sigma, p0 the width parameter, p1 the
            //  high-end multiplier and f this peak's fraction of the way across the peaks; propagate
            //  the (p0, p1) covariance (f is taken as known).
            const T d_p0 = T(roi.max_initial_sigma) * (T(1.0) + frac_dist*(roi_params[sigma_index + 1] - T(1.0)));
            const T d_p1 = T(roi.max_initial_sigma) * roi_params[sigma_index] * frac_dist;
            const size_t g0 = param_offset + sigma_index, g1 = g0 + 1;
            T variance = d_p0*d_p0*uncertainties[g0]*uncertainties[g0] + d_p1*d_p1*uncertainties[g1]*uncertainties[g1];
            if( covariance && (g1 < num_total_pars) )
              variance += T(2.0) * d_p0 * d_p1 * T(covariance[g0*num_total_pars + g1]);
            sigma_uncert = (variance > T(0.0)) ? sqrt( variance ) : T(0.0);

            if( half_max_par )
              sigma_gradient = { {g0, PeakFit::scalar_value(d_p0)}, {g1, PeakFit::scalar_value(d_p1)} };
          }
        }//if( (i > 0) && (num_sigmas_fit > 1) )

        if( isnan(sigma) || isinf(sigma) )
          throw runtime_error( "Inf or NaN sigma (shared sigma)" );
      }//sigma selection

      // Protect against sigma smaller than one channel width (only when fitting sigma)
      if( (sigma < 0.2) && src_peak->fitFor( PeakDef::Sigma ) && (num_sigmas_fit != 0) )
      {
        const float left_val  = roi.data->gamma_channel_lower( roi.lower_channel );
        const float upper_val = roi.data->gamma_channel_upper( roi.upper_channel );
        const double avrg_chnl_width = (upper_val - left_val) / static_cast<double>( nchannel );
        const double min_reasonable = (0.42*0.99) * avrg_chnl_width;

        double sigma_d;
        if constexpr ( std::is_same_v<T, double> )
          sigma_d = sigma;
        else
          sigma_d = sigma.a;

        if( (sigma_d <= min_reasonable) || (sigma_d < 0.00025) )
          throw runtime_error( "peak sigma (" + std::to_string(sigma_d)
                               + ") smaller than reasonable ("
                               + std::to_string( min_reasonable ) + ")" );
      }

      if( src_peak->fitFor( PeakDef::Sigma ) )
        fit_sigma_num += 1;
      if( fit_amp )
        fit_amp_num += 1;

      T mean = location;
      if( half_max_par )
        mean += PeakDists::half_max_mean_offset( m_skew_type, roi_skew.data(), sigma );

      PeakType peak;
      peak.setMean( mean );
      peak.setSigma( sigma );
      peak.setAmplitude( amp );
      // Skew applied later via apply_skew_to_peaks
      peak.setSkewType( m_skew_type );

      if( uncertainties )
      {
        // The parameter is the mean's fraction of the way through the ROI; back to keV.
        T mean_uncert = uncertainties[param_offset + mean_par_index] * T(range);
        if( !src_peak->fitFor( PeakDef::Mean ) )
          mean_uncert = T( src_peak->meanUncert() );
        if constexpr ( std::is_same_v<T, double> )
        {
          if( half_max_par )
            mean_uncert = half_max_mean_uncert( {param_offset + mean_par_index, range}, sigma_gradient,
                                                sigma, roi_skew_ptr, skew_params_offset, skew_frac,
                                                uncertainties, covariance, num_total_pars );
        }
        if( mean_uncert > 0.0 )
          peak.setMeanUncert( mean_uncert );
        if( sigma_uncert > 0.0 )
          peak.setSigmaUncert( sigma_uncert );
      }

      if( fit_amp )
      {
        if( num_amps_fit && (amp_uncert > 0.0) )
          peak.setAmplitudeUncert( amp_uncert );
        peaks.push_back( peak );
        if( any_voigt )
          peak_sources.push_back( src_peak.get() );
      }
      else
      {
        peak.setAmplitudeUncert( T( src_peak->amplitudeUncert() ) );
        fixed_amp_peaks.push_back( peak );
        if( any_voigt )
          fixed_amp_sources.push_back( src_peak.get() );
      }
    }//for( size_t i = 0; i < num_roi_peaks; ++i )

    assert( fit_sigma_num == roi.num_fit_sigmas );
    if( !any_voigt )
    {
      std::sort( begin(peaks), end(peaks), &PeakType::lessThanByMean );
    }else
    {
      // Sort the peaks and their sources together
      vector<size_t> order( peaks.size() );
      std::iota( begin(order), end(order), size_t(0) );
      std::stable_sort( begin(order), end(order), [&peaks]( const size_t lhs, const size_t rhs ){
        return PeakType::lessThanByMean( peaks[lhs], peaks[rhs] );
      } );
      vector<PeakType> sorted_peaks;
      vector<const PeakDef *> sorted_sources;
      for( const size_t index : order )
      {
        sorted_peaks.push_back( peaks[index] );
        sorted_sources.push_back( peak_sources[index] );
      }
      peaks = std::move( sorted_peaks );
      peak_sources = std::move( sorted_sources );
    }//if( no VoigtPlusBortel exception ) / else

    // The skew must be on the peaks before any model is computed from them: the non-LLS branch
    //  below, and the fixed-amplitude peaks in the LLS, evaluate `gauss_integral(...)` directly
    //  (without it a skewed peak is evaluated with unset skew parameters - NaN).  Applied again,
    //  with uncertainties, once the peaks are complete.
    apply_skew_to_peaks<PeakType, T>( peaks, roi_skew_ptr, skew_frac );
    apply_skew_to_peaks<PeakType, T>( fixed_amp_peaks, roi_skew_ptr, skew_frac );

    // The VoigtPlusBortel exception's peaks get their own shape before any model is computed, so the
    //  fit is of the shape they are reported with (until 2026-11 they were fit as the skew type, then
    //  relabelled); and the linear solve is told each peak's shape.
    vector<std::pair<PeakDef::SkewType,vector<T>>> per_peak_skews;
    if( any_voigt )
    {
      const auto voigt_pars = [&]( const PeakDef &source ) -> vector<T> {
        const bool bortel = (m_skew_type == PeakDef::SkewType::Bortel);
        // VoigtPlusBortel: SkewPar0 = gamma_lor, SkewPar1 = R, SkewPar2 = tau;
        //  Bortel: SkewPar0 = tau;  GaussPlusBortel: SkewPar0 = R, SkewPar1 = tau.
        return { T( source.coefficient( PeakDef::SkewPar0 ) ),
                 bortel ? T( source.coefficient( PeakDef::SkewPar1 ) ) : roi_skew[0],
                 bortel ? roi_skew[0] : roi_skew[1] };
      };
      const auto make_voigt = [&]( PeakType &peak, const PeakDef &source ) {
        const vector<T> pars = voigt_pars( source );
        peak.setSkewType( PeakDef::SkewType::VoigtPlusBortel );
        for( size_t k = 0; k < pars.size(); ++k )
          peak.set_coefficient( pars[k], PeakDef::CoefficientType( static_cast<int>(PeakDef::SkewPar0) + static_cast<int>(k) ) );
      };

      for( size_t i = 0; i < peaks.size(); ++i )
      {
        const bool voigt = (peak_sources[i]->skewType() == PeakDef::SkewType::VoigtPlusBortel);
        if( voigt )
          make_voigt( peaks[i], *peak_sources[i] );
        per_peak_skews.emplace_back( voigt ? PeakDef::SkewType::VoigtPlusBortel : m_skew_type,
                                     voigt ? voigt_pars( *peak_sources[i] ) : roi_skew );
      }
      for( size_t i = 0; i < fixed_amp_peaks.size(); ++i )
      {
        if( fixed_amp_sources[i]->skewType() == PeakDef::SkewType::VoigtPlusBortel )
          make_voigt( fixed_amp_peaks[i], *fixed_amp_sources[i] );
      }
    }//if( any_voigt )
    const vector<std::pair<PeakDef::SkewType,vector<T>>> * const peak_skews = any_voigt ? &per_peak_skews : nullptr;

    // --- Compute predicted channel counts for this ROI ---
    const shared_ptr<const vector<float>> &energies_ptr = roi.data->channel_energies();
    const vector<float> &counts_vec = *roi.data->gamma_counts();
    const float * const energies       = energies_ptr->data() + roi.lower_channel;
    const float * const channel_counts = counts_vec.data()    + roi.lower_channel;

    assert( !peaks.empty() || !fixed_amp_peaks.empty() );
    auto continuum = create_continuum( (!peaks.empty())
                                       ? peaks.front().getContinuum()
                                       : fixed_amp_peaks.front().getContinuum() );
    continuum->setRange( T(roi.lower_energy), T(roi.upper_energy) );
    continuum->setType( roi.offset_type );

    vector<T> peak_counts( nchannel, T(0.0) );

    // For a ROI being refit by IRLS, each channel's variance (see `m_irls_variances`); null for the
    //  chi2 fit, including the first pass of the IRLS fit.
    const bool irls_roi = (roi_idx < m_irls_variances.size()) && !m_irls_variances[roi_idx].empty();
    assert( !irls_roi || (m_irls_variances[roi_idx].size() == nchannel) );
    const double * const irls_variances = irls_roi ? m_irls_variances[roi_idx].data() : nullptr;

    const bool nonneg_amps = m_nonneg_amplitudes && roi.fits_peak_shape;

    if( roi.offset_type == PeakContinuum::OffsetType::External )
    {
      const shared_ptr<const SpecUtils::Measurement> &external_continuum = roi.external_continuum;
      assert( external_continuum );
      continuum->setExternalContinuum( external_continuum );

      if( !peaks.empty() && irls_variances )
      {
        // The external continuum is a fixed part of the model; nothing is subtracted or clipped.
        vector<double> external_counts( nchannel );
        for( size_t i = 0; i < nchannel; ++i )
          external_counts[i] = external_continuum->gamma_integral( energies[i], energies[i+1] );

        vector<T> means, sigmas;
        for( const auto &p : peaks )
        {
          means.push_back( p.mean() );
          sigmas.push_back( p.sigma() );
        }

        vector<T> amplitudes, cont_coeffs, amp_uncerts, cont_uncerts;
        PeakFitLMObjective::fit_amp_and_offset_weighted<PeakType,T>( energies, channel_counts,
                                    irls_variances, external_counts.data(), nchannel,
                                    roi.offset_type, nullptr, T(roi.ref_energy),
                                    means, sigmas, fixed_amp_peaks, m_skew_type, roi_skew.data(),
                                    amplitudes, cont_coeffs, amp_uncerts, cont_uncerts, &peak_counts[0],
                                    nonneg_amps, peak_skews );

        assert( peaks.size() == amplitudes.size() );
        for( size_t pi = 0; pi < peaks.size(); ++pi )
        {
          peaks[pi].setAmplitude( amplitudes[pi] );
          peaks[pi].setAmplitudeUncert( amp_uncerts[pi] );
        }
      }
      else if( !peaks.empty() )
      {
        // Subtract external continuum from data for amplitude fitting
        vector<float> data_copy( channel_counts, channel_counts + nchannel );
        vector<float> data_variances( channel_counts, channel_counts + nchannel );
        for( size_t i = 0; i < nchannel; ++i )
        {
          data_copy[i] -= external_continuum->gamma_integral( energies[i], energies[i+1] );
          data_copy[i] = std::max( 0.0f, data_copy[i] );
          if( data_variances[i] < PEAK_FIT_MIN_CHANNEL_UNCERT )
            data_variances[i] = PEAK_FIT_MIN_CHANNEL_UNCERT;
        }

        vector<T> means, sigmas;
        for( const auto &p : peaks )
        {
          means.push_back( p.mean() );
          sigmas.push_back( p.sigma() );
        }

        vector<T> amplitudes, cont_coeffs, amp_uncerts, cont_uncerts;
        {
          // An External continuum has no CDF step coefficients, so there is nothing to pass.
          assert( !PeakContinuum::num_cdf_step_pars( roi.offset_type ) );
          PeakFit::fit_amp_and_offset_imp( energies, &data_copy[0], &data_variances[0], nchannel,
                                           roi.offset_type, nullptr, T(roi.ref_energy),
                                           means, sigmas, fixed_amp_peaks, m_skew_type, roi_skew.data(),
                                           amplitudes, cont_coeffs, amp_uncerts, cont_uncerts,
                                           &peak_counts[0], peak_skews, nonneg_amps );
        }

        assert( peaks.size() == amplitudes.size() );
        for( size_t pi = 0; pi < peaks.size(); ++pi )
        {
          peaks[pi].setAmplitude( amplitudes[pi] );
          if( !amp_uncerts.empty() )
            peaks[pi].setAmplitudeUncert( amp_uncerts[pi] );
        }
      }
      else
      {
        for( PeakType &fp : fixed_amp_peaks )
          fp.gauss_integral( energies, &peak_counts[0], nchannel );
      }

      if( peaks.empty() || !irls_variances )  //else the model already includes it
      {
        for( size_t i = 0; i < nchannel; ++i )
          peak_counts[i] += T( external_continuum->gamma_integral( energies[i], energies[i+1] ) );
      }
    }
    else if( !roi.use_lls_for_cont )
    {
      // Non-LLS continuum: continuum parameters are in roi_params[0..num_fit_cont-1].  Their
      //  uncertainties are only passed on for the all-in-Ceres objective, leaving the default
      //  fit's behaviour unchanged.
      //  (A NoOffset continuum - on this branch only for that objective - has no parameters.)
      const bool set_cont_uncerts = uncertainties && (m_objective == FitObjective::PoissonAllInCeres);
      if( num_fit_cont )
        continuum->setParameters( T(roi.ref_energy), roi_params,
                                  set_cont_uncerts ? (uncertainties + param_offset) : nullptr );

      for( PeakType &p : peaks )
        p.gauss_integral( energies, &peak_counts[0], nchannel );
      for( PeakType &fp : fixed_amp_peaks )
        fp.gauss_integral( energies, &peak_counts[0], nchannel );

      if( PeakContinuum::is_peak_cdf_step_continuum( roi.offset_type ) )
      {
        // A CDF step continuum's step term is defined by the ROI's peaks, so it needs the
        //  peak-aware integrator; the peaks-less one throws for these types.
        vector<const PeakType *> all_peaks;
        all_peaks.reserve( peaks.size() + fixed_amp_peaks.size() );
        for( const PeakType &p : peaks )
          all_peaks.push_back( &p );
        for( const PeakType &fp : fixed_amp_peaks )
          all_peaks.push_back( &fp );

        PeakDists::offset_integral( *continuum, energies, &peak_counts[0], nchannel, roi.data,
                                    all_peaks.data(), all_peaks.size() );
      }else
      {
        PeakDists::offset_integral( *continuum, energies, &peak_counts[0], nchannel, roi.data );
      }
    }
    else
    {
      // LLS continuum: fit continuum coefficients simultaneously with amplitudes
      vector<T> means, sigmas;
      means.reserve( peaks.size() );
      sigmas.reserve( peaks.size() );
      for( const auto &p : peaks )
      {
        means.push_back( p.mean() );
        sigmas.push_back( p.sigma() );
      }

      // Ceres holds the step coefficients in dimensionless form; convert each back to its own
      //  physical units (keV^-1 for the constant term, keV^-2 for the energy slope).
      vector<T> step_coeffs( num_fit_cont );
      for( size_t k = 0; k < num_fit_cont; ++k )
        step_coeffs[k] = roi_params[k] * T(cdf_step_par_scale( roi, k ));

      vector<T> amplitudes, cont_coeffs, amp_uncerts, cont_uncerts;
      if( irls_variances )
      {
        PeakFitLMObjective::fit_amp_and_offset_weighted<PeakType,T>( energies, channel_counts,
                                      irls_variances, nullptr, nchannel,
                                      roi.offset_type, step_coeffs.empty() ? nullptr : step_coeffs.data(),
                                      T(roi.ref_energy), means, sigmas, fixed_amp_peaks, m_skew_type,
                                      roi_skew.data(), amplitudes, cont_coeffs, amp_uncerts, cont_uncerts,
                                      &peak_counts[0], nonneg_amps, peak_skews );
      }else
      {
        PeakFit::fit_amp_and_offset_imp( energies, channel_counts, nullptr, nchannel,
                                         roi.offset_type,
                                         step_coeffs.empty() ? nullptr : step_coeffs.data(),
                                         T(roi.ref_energy),
                                         means, sigmas, fixed_amp_peaks, m_skew_type, roi_skew.data(),
                                         amplitudes, cont_coeffs, amp_uncerts, cont_uncerts,
                                         &peak_counts[0], peak_skews, nonneg_amps );
      }
      assert( peaks.size() == amplitudes.size() );
      for( size_t pi = 0; pi < peaks.size(); ++pi )
      {
        peaks[pi].setAmplitude( amplitudes[pi] );
        if( !amp_uncerts.empty() )
          peaks[pi].setAmplitudeUncert( amp_uncerts[pi] );
      }

      if( (roi.offset_type != PeakContinuum::OffsetType::NoOffset)
          && (roi.offset_type != PeakContinuum::OffsetType::External) )
      {
        // fit_amp_and_offset_imp returns only the polynomial coefficients, but the continuum
        //  expects the step coefficients appended.  The rescale is linear, so the uncertainties
        //  scale by exactly the same factor.
        for( size_t k = 0; k < num_fit_cont; ++k )
        {
          cont_coeffs.push_back( step_coeffs[k] );
          cont_uncerts.push_back( uncertainties
                      ? (T(uncertainties[param_offset + k]) * T(cdf_step_par_scale( roi, k )))
                      : T(0.0) );
        }

        continuum->setParameters( T(roi.ref_energy), cont_coeffs.data(), cont_uncerts.data() );
      }
    }//continuum handling

    // Merge fixed-amp peaks back into peaks
    if( !fixed_amp_peaks.empty() )
    {
      for( PeakType &fp : fixed_amp_peaks )
        peaks.push_back( fp );
      std::sort( begin(peaks), end(peaks), &PeakType::lessThanByMean );
    }

    // Set continuum and apply skew parameters to all peaks in this ROI.
    for( PeakType &p : peaks )
      p.setContinuum( continuum );

    // Pass uncertainties at the same offset as the skew params, so uncertainties are set too.
    const T *roi_skew_uncert_ptr = uncertainties ? (uncertainties + skew_params_offset) : nullptr;
    apply_skew_to_peaks<PeakType, T>( peaks, roi_skew_ptr, skew_frac, roi_skew_uncert_ptr,
                                      covariance, num_total_pars, skew_params_offset );

    // --- Compute residuals for this ROI ---
    const double deviance_floor = sm_deviance_min_expected_frac
                                 * std::max( 1.0, roi.data_area / static_cast<double>(nchannel) );

    // `chi2` is always the modified-Neyman chi2, which is what gets stamped as Chi2DOF, however
    //  the ROI is fit; see the notes on the fit statistic in `PeakFitLMOptions`.
    //  (Summed as plain numbers: nothing is differentiated with respect to it.)
    double chi2 = 0.0;
    for( size_t ch = 0; ch < nchannel; ++ch )
    {
      const double ndata = channel_counts[ch];
      if( ndata >= PEAK_FIT_MIN_CHANNEL_UNCERT )
        roi_residuals[ch] = (ndata - peak_counts[ch]) * (1.0 / sqrt(ndata));
      else
        roi_residuals[ch] = peak_counts[ch]; // ad-hoc, follows PeakFitChi2Fcn
      chi2 += PeakFit::scalar_value( roi_residuals[ch] ) * PeakFit::scalar_value( roi_residuals[ch] );

      if( irls_variances )
      {
        roi_residuals[ch] = (ndata - peak_counts[ch]) * (1.0 / sqrt(irls_variances[ch]));
      }else if( m_objective == FitObjective::PoissonAllInCeres )
      {
        if( !m_fisher_variances.empty() )
          roi_residuals[ch] = (ndata - peak_counts[ch]) * (1.0 / sqrt(m_fisher_variances[roi_idx][ch]));
        else
          roi_residuals[ch] = PeakFitLMObjective::poisson_deviance_residual( std::max( ndata, 0.0 ),
                                                              peak_counts[ch], deviance_floor );
      }
    }

    if( roi_model )
    {
      vector<double> &model = *roi_model;
      model.resize( nchannel );
      for( size_t ch = 0; ch < nchannel; ++ch )
      {
        if constexpr ( std::is_same_v<T, double> )
          model[ch] = peak_counts[ch];
        else
          model[ch] = peak_counts[ch].a;
      }
    }//if( roi_model )

    const double dof_val = m_roi_dofs[roi_idx];
    assert( dof_val == dof_for_roi( roi_idx ) );
    const T chi2_dof( (dof_val > 0.0) ? (chi2 / dof_val) : 0.0 );
    for( PeakType &p : peaks )
      p.set_coefficient( chi2_dof, PeakDef::Chi2DOF );

    // --- Punishment residuals (within this ROI only) ---
    // Punishment residuals immediately follow the channel residuals for this ROI.
    // Indexing: roi_residuals[nchannel + i - 1] for peaks[i] vs peaks[i-1].
    const double punishment_factor = 0.25 * static_cast<double>(nchannel) / static_cast<double>(num_roi_peaks);

    for( size_t i = 1; i < peaks.size(); ++i )
    {
      T avg_sigma;
      if constexpr ( !std::is_same_v<T, double> )
      {
        avg_sigma = T(0.5) * (peaks[i-1].sigma() + peaks[i].sigma());
      }
      else
      {
        const double s0 = peaks[i-1].gausPeak() ? peaks[i-1].sigma() : 0.25*peaks[i-1].roiWidth();
        const double s1 = peaks[i].gausPeak()   ? peaks[i].sigma()   : 0.25*peaks[i].roiWidth();
        avg_sigma = 0.5 * (s0 + s1);
      }

      if( !m_options.test( PeakFitLM::PeakFitLMOptions::DoNotPunishForBeingToClose ) )
      {
        const T dist = abs( peaks[i-1].mean() - peaks[i].mean() );
        T reldist = dist / avg_sigma;
        if( (reldist < 0.01) || isinf(reldist) || isnan(reldist) )
        {
          if constexpr ( !std::is_same_v<T, double> )
          {
            // Floor the *value* so the 1/reldist barrier in peaks_too_close_punishment stays
            //  finite, but keep the true derivative of reldist = |mean_i - mean_{i-1}|/sigma the
            //  division above already produced, so the fit still feels a gradient pushing the
            //  peaks apart.  If sigma->0 made reldist non-finite there is no usable derivative,
            //  so pin to a constant.
            if( isinf(reldist) || isnan(reldist) )
              reldist = T(0.01);
            else
              reldist.a = 0.01;
          }
          else
          {
            reldist = 0.01;
          }
        }

        const size_t punish_idx = nchannel + i - 1;
        assert( punish_idx < roi_residual_count( roi ) );
        // Punish peaks for being too close together; continuous + compact-support so Ceres' L-M
        //  trust region stays well-behaved (see `peaks_too_close_punishment`).
        roi_residuals[punish_idx] = peaks_too_close_punishment( reldist, punishment_factor );
      }//if( punish for peaks too close )
    }//for( size_t i = 1; i < peaks.size(); ++i )

#if( ENABLE_PUNISH_STAT_INSIG_PEAKS )
    // Punish statistically-insignificant peaks.  Lifted OUT of the proximity loop above so it runs
    //  exactly once per ROI -- it has its own peak loop; nested in the proximity loop it
    //  accumulated (npeaks-1)x via += and never ran for single-peak ROIs.  Off by default: the
    //  punishment magnitudes are heuristic and untested -- only the residual-slot layout is correct.
    if( m_options.test( PeakFitLM::PeakFitLMOptions::PunishForPeakBeingStatInsig ) )
    {
      // Use last slot of punishment residuals for the insignificance penalty
      const size_t last_punish_idx = nchannel + peaks.size() - 1;
      assert( last_punish_idx < roi_residual_count( roi ) );
      roi_residuals[last_punish_idx] = T(0.0);  // initialized once; summed below

      for( size_t pi = 0; pi < peaks.size(); ++pi )
      {
        const PeakType &pk = peaks[pi];

        if( m_options.test( PeakFitLM::PeakFitLMOptions::DoNotPunishForBeingToClose ) )
        {
          const size_t idx = nchannel + pi;
          assert( idx < roi_residual_count( roi ) );
          roi_residuals[idx] = T(0.0);
        }

        double pk_mean, pk_sigma, pk_amp;
        if constexpr ( std::is_same_v<T, double> )
        {
          pk_mean  = pk.mean();
          pk_sigma = pk.sigma();
          pk_amp   = pk.amplitude();
        }
        else
        {
          pk_mean  = pk.mean().a;
          pk_sigma = pk.sigma().a;
          pk_amp   = pk.amplitude().a;
        }

        const float lower_energy = static_cast<float>( pk_mean - 1.75*pk_sigma );
        const float upper_energy = static_cast<float>( pk_mean + 1.75*pk_sigma );
        const size_t lower_ch = std::max( roi.lower_channel, roi.data->find_gamma_channel(lower_energy) );
        const size_t upper_ch = std::min( roi.upper_channel, roi.data->find_gamma_channel(upper_energy) );

        double dataarea = 0.0;
        for( size_t bin = lower_ch; (bin < counts_vec.size()) && (bin <= upper_ch); ++bin )
          dataarea += counts_vec[bin];

        const double punishment_chi2 = 2.0 * static_cast<double>( 1 + upper_ch - lower_ch );
        const size_t this_punish_idx = nchannel + pi;

        if( pk_amp < std::max( 2.0*sqrt(dataarea), 1.0 ) )
        {
          if( pk_amp <= 1.0 )
          {
            if constexpr ( std::is_same_v<T, double> )
            {
              roi_residuals[this_punish_idx] += 100.0 * punishment_chi2;
            }
            else
            {
              T punish( 1.0 );
              // Normalize the Jet derivative by the amplitude value; floor the denominator so it
              //  stays finite when amp.a is ~0 (or <0) in this branch.
              const double amp_den = std::max( pk.amplitude().a, 1.0E-6 );
              punish.v = pk.amplitude().v / amp_den;
              punish *= 100.0 * punishment_chi2;
              roi_residuals[this_punish_idx] += punish;
            }
          }
          else
          {
            roi_residuals[this_punish_idx] += (T(-1.0) + 2.0*sqrt(dataarea)/pk.amplitude()) * T(punishment_chi2);
          }
        }//if( amp < 2*sqrt(dataarea) )
      }//for( size_t pi = 0; pi < peaks.size(); ++pi )
    }//if( PunishForPeakBeingStatInsig )
#endif //( ENABLE_PUNISH_STAT_INSIG_PEAKS )

    if( residuals_only )
      return peaks;

    // --- Inherit user-selected options from matching starting peaks ---
    assert( roi.peaks.size() == peaks.size() );
    map<size_t,size_t> old_to_new;

    // Fixed-mean peaks keep their original index
    for( size_t idx = 0; idx < roi.peaks.size(); ++idx )
    {
      if( !roi.peaks[idx]->fitFor( PeakDef::Mean ) )
        old_to_new[idx] = idx;
    }

    for( size_t new_idx = 0; new_idx < peaks.size(); ++new_idx )
    {
      bool already = false;
      for( const auto &kv : old_to_new )
        already = (already || (kv.second == new_idx));
      if( already )
        continue;

      // (by where they are seen to be, when that is what was refined: a new tail can move the means by
      //  more than the peaks are apart)
      const PeakType &new_peak = peaks[new_idx];
      const auto distance = [&]( const PeakDef &orig ) -> double {
        const double new_mean = PeakFit::scalar_value( new_peak.mean() );
        if( !par_is_half_max_location( orig ) )
          return std::abs( new_mean - orig.mean() );

        const T offset = PeakDists::half_max_mean_offset( m_skew_type, roi_skew.data(), T( new_peak.sigma() ) );
        return std::abs( new_mean - PeakFit::scalar_value( offset ) - half_max_location( orig ) );
      };//distance

      int closest = -1;
      for( size_t orig_idx = 0; orig_idx < roi.peaks.size(); ++orig_idx )
      {
        if( old_to_new.count( orig_idx ) )
          continue;
        if( closest < 0 )
        {
          closest = static_cast<int>( orig_idx );
        }
        else
        {
          if( distance( *roi.peaks[orig_idx] ) < distance( *roi.peaks[static_cast<size_t>(closest)] ) )
            closest = static_cast<int>( orig_idx );
        }
      }
      assert( closest >= 0 );
      old_to_new[static_cast<size_t>(closest)] = new_idx;
    }

    assert( old_to_new.size() == peaks.size() );
    for( const auto &mapping : old_to_new )
    {
      assert( mapping.first < peaks.size() );
      assert( mapping.second < peaks.size() );
      peaks[mapping.second].inheritUserSelectedOptions( *roi.peaks[mapping.first], true );
    }

    // VoigtPlusBortel exception (see `any_voigt` above): the peaks were fit as VoigtPlusBortel, but
    //  `apply_skew_to_peaks(...)` (for the uncertainties) has just given them the skew type's values;
    //  put back their shape.  The Lorentzian width (and, with a Bortel skew, R) is the input peak's -
    //  it is not fit; the tail (and R) are the skew's values at this ROI, with their uncertainties.
    if( any_voigt )
    {
      // A fitted peak's skew value `k`, and its uncertainty (zero for a `ceres::Jet` peak, which has none)
      const auto skew_value = []( const PeakType &peak, const size_t k ) -> T {
        if constexpr ( std::is_same_v<PeakType, PeakDef> )
          return T( peak.coefficient( PeakDef::CoefficientType( static_cast<int>(PeakDef::SkewPar0) + static_cast<int>(k) ) ) );
        else
          return peak.skew_parameters()[k];
      };
      const auto skew_uncert = []( const PeakType &peak, const size_t k ) -> T {
        if constexpr ( std::is_same_v<PeakType, PeakDef> )
          return T( peak.uncertainty( PeakDef::CoefficientType( static_cast<int>(PeakDef::SkewPar0) + static_cast<int>(k) ) ) );
        else
          return T( 0.0 );
      };

      const bool bortel = (m_skew_type == PeakDef::SkewType::Bortel);
      for( const auto &mapping : old_to_new )
      {
        const std::shared_ptr<const PeakDef> &orig = roi.peaks[mapping.first];
        PeakType &fitted = peaks[mapping.second];

        if( orig->skewType() != PeakDef::SkewType::VoigtPlusBortel )
          continue;

        // Bortel: SkewPar0 = tau;  GaussPlusBortel: SkewPar0 = R, SkewPar1 = tau;
        //  VoigtPlusBortel: SkewPar0 = gamma_lor, SkewPar1 = R, SkewPar2 = tau.
        const T tau = skew_value( fitted, bortel ? 0 : 1 );
        const T tau_uncert = skew_uncert( fitted, bortel ? 0 : 1 );
        const T R = bortel ? T( orig->coefficient( PeakDef::SkewPar1 ) ) : skew_value( fitted, 0 );
        const T R_uncert = bortel ? T( 0.0 ) : skew_uncert( fitted, 0 );

        fitted.setSkewType( PeakDef::SkewType::VoigtPlusBortel );
        fitted.set_coefficient( T( orig->coefficient( PeakDef::SkewPar0 ) ), PeakDef::SkewPar0 );
        fitted.set_coefficient( R, PeakDef::SkewPar1 );
        fitted.set_coefficient( tau, PeakDef::SkewPar2 );
        if( uncertainties )
        {
          fitted.set_uncertainty( T( 0.0 ), PeakDef::SkewPar0 );
          fitted.set_uncertainty( R_uncert, PeakDef::SkewPar1 );
          fitted.set_uncertainty( tau_uncert, PeakDef::SkewPar2 );
        }
      }//for( const auto &mapping : old_to_new )
    }//if( any_voigt )

    return peaks;
  }//roi_to_peaks(...)


  /** The model counts (continuum + peaks) of every ROI's channels, at the given parameters. */
  std::vector<std::vector<double>> roi_models( const double * const params ) const
  {
    std::vector<std::vector<double>> models;
    std::vector<double> residuals( number_residuals(), 0.0 );
    parametersToPeaks<PeakDef,double>( params, nullptr, residuals.data(), nullptr, 0, &models );
    return models;
  }//roi_models(...)


  /** The statistic the IRLS passes minimize, for the given per-ROI models: the Poisson deviance of
   the ROIs being refit (`reweight`), plus the modified-Neyman chi2 of the others (which a joint fit
   with shared skew still fits by chi2).  Safeguards the IRLS passes in `run_ceres_fit(...)`.
   */
  double irls_merit( const std::vector<std::vector<double>> &models, const std::vector<bool> &reweight ) const
  {
    assert( (models.size() == m_rois.size()) && (reweight.size() == m_rois.size()) );
    double merit = 0.0;
    for( size_t r = 0; r < m_rois.size(); ++r )
    {
      const RoiInfo &roi = m_rois[r];
      const vector<float> &counts = *roi.data->gamma_counts();
      for( size_t i = 0; i < models[r].size(); ++i )
      {
        const double n = static_cast<double>( counts[roi.lower_channel + i] );
        const double m = models[r][i];
        if( reweight[r] )
          merit += PeakFitLMObjective::poisson_deviance_term( std::max( 0.0, n ), std::max( m, 1.0E-12 ) );
        else
          merit += (n >= PEAK_FIT_MIN_CHANNEL_UNCERT) ? ((n - m)*(n - m)/n) : (m*m);  //as the residuals
      }
    }
    return merit;
  }//irls_merit(...)


  /** For the reweighted (IRLS) fit: sets each channel's variance to the given per-ROI model,
   floored at `sm_irls_min_variance_frac` of the ROI's mean counts per channel (but at least that
   fraction of a count), for the ROIs `reweight` marks; the others keep the chi2 weighting.
   Must not be called while the functor is being evaluated.
   */
  void set_irls_variances( const std::vector<std::vector<double>> &models, const std::vector<bool> &reweight )
  {
    assert( models.size() == m_rois.size() );
    assert( reweight.size() == m_rois.size() );

    m_irls_variances = models;
    for( size_t r = 0; r < m_rois.size(); ++r )
    {
      if( !reweight[r] )
      {
        m_irls_variances[r].clear();
        continue;
      }

      const RoiInfo &roi = m_rois[r];
      const size_t nchannel = roi.upper_channel - roi.lower_channel + 1;
      assert( m_irls_variances[r].size() == nchannel );
      const double min_variance = sm_irls_min_variance_frac
                                  * std::max( 1.0, roi.data_area / static_cast<double>(nchannel) );
      for( double &v : m_irls_variances[r] )
      {
        if( !(v >= min_variance) )  //also catches NaN
          v = min_variance;
      }
    }//for( size_t r = 0; r < m_rois.size(); ++r )
  }//set_irls_variances(...)


  /** Back to the chi2 weighting for every ROI.  Must not be called while the functor is being evaluated. */
  void clear_irls_variances()
  {
    m_irls_variances.clear();
  }


  /** Per ROI, whether its peak region is sparse enough, at the given parameters, for the Poisson
   likelihood to matter; see `sm_sparse_data_likelihood_threshold`.
   */
  std::vector<bool> sparse_rois( const double * const params ) const
  {
    std::vector<std::vector<double>> models;
    std::vector<double> residuals( number_residuals(), 0.0 );
    const std::vector<PeakDef> peaks = parametersToPeaks<PeakDef,double>( params, nullptr, residuals.data(),
                                                                           nullptr, 0, &models );
    std::vector<bool> answer( m_rois.size(), false );
    if( (models.size() != m_rois.size()) || (peaks.size() != m_total_num_peaks) )
      return answer;

    size_t peak_index = 0;
    for( size_t r = 0; r < m_rois.size(); ++r )
    {
      const RoiInfo &roi = m_rois[r];
      const float * const energies = roi.data->channel_energies()->data();
      std::vector<std::pair<double,double>> mean_fwhms;
      for( size_t i = 0; i < roi.peaks.size(); ++i, ++peak_index )
        mean_fwhms.emplace_back( peaks[peak_index].mean(), peaks[peak_index].fwhm() );

      const double stat = sparse_data_statistic( energies + roi.lower_channel, models[r].data(),
                                                 models[r].size(), mean_fwhms );
      answer[r] = (stat > sm_sparse_data_likelihood_threshold);
    }

    return answer;
  }//sparse_rois(...)


  /** Adds, to the uncertainty of every quantity the linear sub-solve provides - the peak amplitudes,
   and the polynomial continuum coefficients - the part due to the non-linear parameters' own
   uncertainty, so the reported uncertainties are marginal rather than conditional on the fitted
   means, widths and skew.

   With x the linear and theta the non-linear parameters, the block inverse of the full
   Gauss-Newton covariance gives
     Cov(x) = Cov(x | theta) + G Cov(theta) G^T,   G = dx/dtheta,
   where Cov(x | theta) is what the linear solve reports, and Cov(theta) is what Ceres computes from
   the residuals with x solved out (variable projection).  G is the derivative of the linear solution with respect to theta,
   obtained by evaluating with Jets (seeded eight parameters at a time).

   The propagation is linear, so it is only as good as Cov(theta).  Ceres' covariance knows nothing
   of the parameter bounds, and for a degenerate fit (e.g., an insignificant peak whose width sits at
   a bound, or a step coefficient with nothing to step) it can be enormous; each parameter's standard
   deviation is therefore capped at that of a uniform distribution over its allowed range,
   (upper - lower)/sqrt(12), keeping the correlations.

   `peaks` must be the `parametersToPeaks<PeakDef,double>(...)` output for `params`; amplitudes that
   are Ceres parameters (a ROI off the LLS path) already have marginal uncertainties and are left
   alone, as are the peak-CDF step coefficients.

   Done a ROI at a time: what a ROI's linear solve gives depends only on the shared skew and the ROI's
   own parameters, so only those rows and columns of the covariance enter.
   */
  void add_nonlinear_uncertainty_to_linear_pars( const double * const params,
                                                 const std::vector<double> &row_major_covariance,
                                                 const ProblemSetup &prob_setup,
                                                 std::vector<PeakDef> &peaks ) const
  {
    using Jet8 = ceres::Jet<double,8>;
    const size_t npar = m_num_parameters;
    if( row_major_covariance.size() != npar*npar )
      return;

    // Only quantities the linear sub-solve provides need this.
    if( std::none_of( begin(m_rois), end(m_rois), []( const RoiInfo &r ){ return r.use_lls_for_cont; } ) )
      return;

    if( peaks.size() != m_total_num_peaks )
      return;

    const size_t skew_block_size = skew_parameter_count();
    const size_t max_cont = 5;  // PeakContinuumImp holds up to five parameters

    // The updated uncertainties; applied to the peaks only once nothing can throw.
    std::vector<std::optional<double>> new_amp_uncerts( peaks.size() );
    std::vector<std::vector<std::optional<double>>> new_cont_uncerts( m_rois.size() );

    std::vector<Jet8> jet_skew( skew_block_size ), jet_roi, jet_residuals;
    size_t peak_index = 0, param_offset = skew_block_size;
    for( size_t roi_index = 0; roi_index < m_rois.size(); ++roi_index )
    {
      const RoiInfo &roi = m_rois[roi_index];
      const size_t roi_size = roi_parameter_count( roi );
      const size_t first_peak = peak_index;
      peak_index += roi.peaks.size();
      const size_t roi_offset = param_offset;
      param_offset += roi_size;

      if( !roi.use_lls_for_cont )
        continue;

      // The parameters this ROI depends on, that were fit: the shared skew block, then its own block.
      std::vector<size_t> free_pars;
      for( size_t k = 0; k < skew_block_size; ++k )
      {
        if( row_major_covariance[k*npar + k] > 0.0 )
          free_pars.push_back( k );
      }
      for( size_t k = roi_offset; k < (roi_offset + roi_size); ++k )
      {
        if( row_major_covariance[k*npar + k] > 0.0 )
          free_pars.push_back( k );
      }

      const size_t nfree = free_pars.size();
      if( !nfree )
        continue;

      std::vector<double> cov( nfree*nfree );
      for( size_t a = 0; a < nfree; ++a )
        for( size_t b = 0; b < nfree; ++b )
          cov[a*nfree + b] = row_major_covariance[free_pars[a]*npar + free_pars[b]];

      // Cap each standard deviation at the spread of a uniform distribution over the bounds.
      for( size_t a = 0; a < nfree; ++a )
      {
        const size_t k = free_pars[a];
        if( (k >= prob_setup.m_lower_bounds.size()) || !prob_setup.m_lower_bounds[k].has_value()
           || !prob_setup.m_upper_bounds[k].has_value() )
          continue;
        const double max_sd = (*prob_setup.m_upper_bounds[k] - *prob_setup.m_lower_bounds[k]) / std::sqrt( 12.0 );
        const double sd = std::sqrt( cov[a*nfree + a] );
        if( (max_sd > 0.0) && (sd > max_sd) )
        {
          const double factor = max_sd / sd;
          for( size_t j = 0; j < nfree; ++j )
          {
            cov[a*nfree + j] *= factor;
            cov[j*nfree + a] *= factor;
          }
        }
      }//for( size_t a = 0; a < nfree; ++a )

      std::vector<std::vector<double>> amp_grad( roi.peaks.size(), std::vector<double>( nfree, 0.0 ) );
      std::vector<std::vector<std::vector<double>>> cont_grad( roi.peaks.size(),
                       std::vector<std::vector<double>>( max_cont, std::vector<double>( nfree, 0.0 ) ) );

      jet_roi.resize( roi_size );
      jet_residuals.resize( roi_residual_count( roi ) );
      for( size_t first = 0; first < nfree; first += 8 )
      {
        for( size_t k = 0; k < skew_block_size; ++k )
          jet_skew[k] = Jet8( params[k] );
        for( size_t k = 0; k < roi_size; ++k )
          jet_roi[k] = Jet8( params[roi_offset + k] );
        for( size_t j = first; (j < nfree) && (j < first + 8); ++j )
        {
          if( free_pars[j] < skew_block_size )
            jet_skew[free_pars[j]].v[j - first] = 1.0;
          else
            jet_roi[free_pars[j] - roi_offset].v[j - first] = 1.0;
        }

        std::fill( begin(jet_residuals), end(jet_residuals), Jet8(0.0) );
        tl_fit_objective_diagnostics.num_jet_evals += 1;
        const std::vector<PeakDefImpWithCont<Jet8>> jet_peaks
            = roi_to_peaks<PeakDefImpWithCont<Jet8>,Jet8>( roi_index, jet_skew.data(), jet_roi.data(), roi_offset,
                                       nullptr, nullptr, 0, jet_residuals.data(), nullptr, false );
        if( jet_peaks.size() != roi.peaks.size() )
          return;

        for( size_t i = 0; i < jet_peaks.size(); ++i )
        {
          const PeakDefImpWithCont<Jet8> &jp = jet_peaks[i];
          for( size_t j = first; (j < nfree) && (j < first + 8); ++j )
          {
            amp_grad[i][j] = jp.amplitude().v[j - first];
            if( jp.m_continuum )
            {
              for( size_t c = 0; c < max_cont; ++c )
                cont_grad[i][c][j] = jp.m_continuum->parameters()[c].v[j - first];
            }
          }
        }//for( peaks )
      }//for( blocks of eight free parameters )

      // g^T Cov(theta) g, over the free parameters.
      const auto propagated_variance = [&]( const std::vector<double> &g ) -> double {
        double var = 0.0;
        for( size_t a = 0; a < nfree; ++a )
        {
          if( g[a] == 0.0 )
            continue;
          for( size_t b = 0; b < nfree; ++b )
            var += g[a] * cov[a*nfree + b] * g[b];
        }
        return (var > 0.0) ? var : 0.0;
      };

      const bool amps_from_lls = (roi_amp_parameter_count( roi ) == 0);
      const size_t num_lls_cont = PeakContinuum::num_linear_fit_pars( roi.offset_type );

      for( size_t n = 0; n < roi.peaks.size(); ++n )
      {
        const PeakDef &peak = peaks[first_peak + n];
        if( amps_from_lls )
        {
          const double extra = propagated_variance( amp_grad[n] );
          if( extra > 0.0 )
          {
            const double cond = std::max( peak.amplitudeUncert(), 0.0 );
            new_amp_uncerts[first_peak + n] = std::sqrt( cond*cond + extra );
          }
        }

        // The ROI's peaks share one continuum; update it once, from its first peak.
        if( (n == 0) && num_lls_cont )
        {
          const std::vector<double> uncerts = peak.continuum()->uncertainties();
          std::vector<std::optional<double>> &cont_uncerts = new_cont_uncerts[roi_index];
          for( size_t c = 0; (c < num_lls_cont) && (c < max_cont) && (c < uncerts.size()); ++c )
          {
            const double extra = propagated_variance( cont_grad[n][c] );
            cont_uncerts.push_back( (extra > 0.0) ? std::optional<double>( std::sqrt( uncerts[c]*uncerts[c] + extra ) )
                                                  : std::optional<double>() );
          }
        }
      }//for( peaks in this ROI )
    }//for( ROIs )

    peak_index = 0;
    for( size_t roi_index = 0; roi_index < m_rois.size(); ++roi_index )
    {
      const size_t first_peak = peak_index;
      peak_index += m_rois[roi_index].peaks.size();
      for( size_t i = first_peak; i < peak_index; ++i )
      {
        if( new_amp_uncerts[i].has_value() )
          peaks[i].setAmplitudeUncert( *new_amp_uncerts[i] );
      }

      const std::vector<std::optional<double>> &cont_uncerts = new_cont_uncerts[roi_index];
      if( cont_uncerts.empty() || (first_peak == peak_index) )
        continue;
      const std::shared_ptr<PeakContinuum> cont = peaks[first_peak].getContinuum();
      for( size_t c = 0; c < cont_uncerts.size(); ++c )
      {
        if( cont_uncerts[c].has_value() )
          cont->setPolynomialUncert( c, *cont_uncerts[c] );
      }
    }//for( ROIs )
  }//add_nonlinear_uncertainty_to_linear_pars(...)


  /** Sets (or, with an empty argument, clears) `m_fisher_variances` from per-ROI models, floored as
   the deviance residuals floor the model.  Must not be called while the functor is being evaluated.
   */
  void set_fisher_variances( const std::vector<std::vector<double>> &models )
  {
    m_fisher_variances = models;
    for( size_t r = 0; r < m_fisher_variances.size(); ++r )
    {
      const RoiInfo &roi = m_rois[r];
      const size_t nchannel = roi.upper_channel - roi.lower_channel + 1;
      const double floor = sm_deviance_min_expected_frac
                           * std::max( 1.0, roi.data_area / static_cast<double>(nchannel) );
      for( double &v : m_fisher_variances[r] )
      {
        if( !(v >= floor) )
          v = floor;
      }
    }
  }//set_fisher_variances(...)


  template<typename T>
  bool operator()( T const *const *parameters, T *residuals ) const
  {
    m_ncalls += 1;

    try
    {
      T const * const pars = parameters[0];
      const T * const uncertainties = nullptr;
      const bool residuals_only = true;
      if constexpr ( std::is_same_v<T, double> )
      {
        parametersToPeaks<PeakDef,double>( pars, uncertainties, residuals, nullptr, 0, nullptr, residuals_only );
      }else
      {
        parametersToPeaks<PeakDefImpWithCont<T>,T>( pars, uncertainties, residuals, nullptr, 0, nullptr,
                                                    residuals_only );
      }
    }catch( std::exception &e )
    {
      cerr << "PeakFitDiffCostFunction: caught exception: '" << e.what() << "'" << endl;
      return false;
    }

    return true;
  }//operator()


  static PeakDef::SkewType skew_type_from_prev_peaks( const vector<shared_ptr<const PeakDef> > &inpeaks )
  {
    PeakDef::SkewType skew_type = PeakDef::SkewType::NoSkew;

    for( const auto &p : inpeaks )
    {
      // PeakDef::SkewType is defined roughly in order of how we should prefer them.
      //  However, if one of the peaks in the ROI required a higher-level of skew function
      //  to describe it, we will use that skew for the entire ROI.
      // Here we will use the skew value of the first peak we encounter, with the higher-level
      //  of skew function, as the starting value, and wether we should fit for the parameter
      //  at all.
      if( p->skewType() > skew_type )
        skew_type = p->skewType();
    }//for( const auto &p : inpeaks )

    return skew_type;
  }//void skew_type_from_prev_peaks(...)


  /** Set up the shared skew parameter block (params[0..skew_block_size-1]).
   Skew params are at the front of the global parameter vector.
   Layout:
     params[0..num_skew-1]:        base (lower-anchor) values for all skew params
     params[num_skew..num_skew+M-1]: upper-anchor values for energy-dep params only
       (only present when m_fit_skew_energy_dependence == true)
   When IndependentSkewValues is set, this function is a no-op (skew is per-ROI).
  */
  void setup_skew_parameters( double *pars,
                              vector<int> &constant_parameters,
                              vector<std::optional<double>> &lower_bounds,
                              vector<std::optional<double>> &upper_bounds,
                              const vector<shared_ptr<const PeakDef>> &inpeaks ) const
  {
    // With IndependentSkewValues, there is no shared skew block; each ROI sets up its own.
    if( m_options.test( PeakFitLM::PeakFitLMOptions::IndependentSkewValues ) )
      return;

    const size_t num_skew_pars = PeakDef::num_skew_parameters( m_skew_type );

    if( num_skew_pars == 0 )
      return;

    vector<bool> fit_parameter( num_skew_pars, true );
    vector<double> starting_value( num_skew_pars, 0.0 );
    vector<double> default_start( num_skew_pars, 0.0 );
    vector<double> lower_values( num_skew_pars, 0.0 );
    vector<double> upper_values( num_skew_pars, 0.0 );

    for( size_t i = 0; i < num_skew_pars; ++i )
    {
      const auto ct = PeakDef::CoefficientType( static_cast<int>(PeakDef::SkewPar0) + static_cast<int>(i) );
      double lower, upper, start, dx;
      const bool use = PeakDef::skew_parameter_range( m_skew_type, ct, lower, upper, start, dx );
      assert( use );
      if( !use )
        throw logic_error( "Inconsistent skew par val" );
      starting_value[i] = start;
      default_start[i]  = start;
      lower_values[i]   = lower;
      upper_values[i]   = upper;
    }

    // For where a refinement starts the anchors of the energy-dependent values: the sums of a straight
    //  line fit, through the values the peaks came with, against where each is between the anchors
    const double anchor_span = m_skew_anchor_upper_energy - m_skew_anchor_lower_energy;
    size_t num_matching_peaks = 0;
    double sum_frac = 0.0, sum_frac2 = 0.0, min_frac = 1.0, max_frac = 0.0;
    vector<double> sum_val( num_skew_pars, 0.0 ), sum_frac_val( num_skew_pars, 0.0 );

    // Use values from the matching peaks (matching global skew type); the last one wins
    for( const auto &p : inpeaks )
    {
      if( p->skewType() != m_skew_type )
        continue;

      // (a ROI's skew is the one at its center - see #roi_skew_frac)
      const shared_ptr<const PeakContinuum> continuum = p->continuum();
      const double energy = (continuum && continuum->energyRangeDefined())
                            ? 0.5*(continuum->lowerEnergy() + continuum->upperEnergy()) : p->mean();
      const double frac = (anchor_span > 0.0) ? ((energy - m_skew_anchor_lower_energy) / anchor_span) : 0.0;
      num_matching_peaks += 1;
      sum_frac += frac;
      sum_frac2 += frac*frac;
      min_frac = std::min( min_frac, frac );
      max_frac = std::max( max_frac, frac );

      for( size_t i = 0; i < num_skew_pars; ++i )
      {
        const auto ct = PeakDef::CoefficientType( static_cast<int>(PeakDef::SkewPar0) + static_cast<int>(i) );
        fit_parameter[i] = p->fitFor( ct );
        double val = skew_start_in_range( p->coefficient( ct ), default_start[i],
                                          lower_values[i], upper_values[i], fit_parameter[i] );

        // Sanity-clamp Crystal Ball power-law params that can drift high
        switch( m_skew_type )
        {
          case PeakDef::NumSkewType:
            assert( 0 );
            // Fall through to NoSkew for non-debug builds
          case PeakDef::NoSkew:   case PeakDef::Bortel:
          case PeakDef::DoubleBortel: case PeakDef::GaussPlusBortel:
          case PeakDef::GaussExp: case PeakDef::ExpGaussExp:
          case PeakDef::GadrasGeneric: case PeakDef::GadrasCZT:
            break;

          case PeakDef::CrystalBall:
          case PeakDef::DoubleSidedCrystalBall:
          {
            switch( ct )
            {
              case PeakDef::Mean:           case PeakDef::Sigma:
              case PeakDef::GaussAmplitude: case PeakDef::NumCoefficientTypes:
              case PeakDef::Chi2DOF:
              case PeakDef::SkewPar4:       case PeakDef::SkewPar5:
              case PeakDef::SkewPar0:
              case PeakDef::SkewPar2:
                if( (val > 3.0) && fit_parameter[i] )
                  val = starting_value[i];
                break;
              case PeakDef::SkewPar1:
              case PeakDef::SkewPar3:
                if( (val > 6.0) && fit_parameter[i] )
                  val = starting_value[i];
                break;
            }
            break;
          }

          case PeakDef::VoigtPlusBortel:
            break;
        }//switch( m_skew_type )

        starting_value[i] = val;
        sum_val[i] += val;
        sum_frac_val[i] += frac*val;
      }
    }//for( const auto &p : inpeaks )

    // For small/medium refinement, restrict skew range near starting value to prevent large shifts;
    // otherwise allow the full parameter range so fitting from default starting values can succeed.
    const bool restrict_skew_range = m_options.test( PeakFitLM::PeakFitLMOptions::SmallAmplitudeRefinementOnly )
                                     || m_options.test( PeakFitLM::PeakFitLMOptions::MediumAmplitudeRefinementOnly );

    // ...except the skew shared by the ROIs of a joint fit, which gets its full range: a window kept it
    //  short of where the fit of all the ROIs puts it (the fit then ended on the window's edge,
    //  wherever that was), and made where it ended depend on how the fit got there.  On JRC and other
    //  HPGe spectra, joint fits without the window ended lower than with it in most cases, the others
    //  mostly within ~1 chi2 (2026-11; worse: some ExGauss fits, and one GADRAS Make DRF fit by 48).
    //  Values not fit by default (`skew_parameter_fit_by_default( type, coef )`: the GADRAS powers and
    //  tail extents) keep the window: fit over their full range together with the rest, they can end
    //  in a worse local minimum (a noise-free GADRAS spectrum: extent 15.3 instead of the true 4.0),
    //  where moving the shape a window at a time (as Make Detector Response does) finds the truth.
    //  The peaks' own refinement limits are unchanged; so is where the skew starts.
    const auto restrict_skew_bounds = [this, restrict_skew_range]( const PeakDef::CoefficientType ct ) -> bool {
      return restrict_skew_range
             && ((m_rois.size() < 2) || !PeakDef::skew_parameter_fit_by_default( m_skew_type, ct ));
    };

    // A refinement keeps the given values (tails that really are zero shouldnt restart each refit)
    if( !restrict_skew_range )
      PeakDef::avoid_stationary_skew_start( m_skew_type, starting_value, fit_parameter );

    // A refinement of peaks that already have an energy dependence starts on it - the line through
    //  their values - so refining again goes on from the dependence found, rather than from one value
    //  (the last peak's) at both anchors.  (When the skew was windowed, the other end of a steep
    //  dependence could be outside of that one value's window.)  Peaks that all have one value (those
    //  not fit before) start as they always did.
    // Values that are held keep the energy dependence they came with, whatever the kind of fit; they have
    //  no bounds, so may be out of range at the anchors (the ends of the spectra), if not at any peak.
    vector<double> upper_anchor_start = starting_value;
    if( m_fit_skew_energy_dependence && (num_matching_peaks > 1) )
    {
      const double num = static_cast<double>( num_matching_peaks );
      const double denom = num*sum_frac2 - sum_frac*sum_frac;
      for( size_t i = 0; (denom > 1.0E-6*num*num) && (i < num_skew_pars); ++i )
      {
        const auto ct = PeakDef::CoefficientType( static_cast<int>(PeakDef::SkewPar0) + static_cast<int>(i) );
        if( (fit_parameter[i] && !restrict_skew_range) || !PeakDef::is_energy_dependent( m_skew_type, ct ) )
          continue;

        const double slope = (num*sum_frac_val[i] - sum_frac*sum_val[i]) / denom;
        const double at_lower = (sum_val[i] - slope*sum_frac) / num;
        starting_value[i] = at_lower;
        upper_anchor_start[i] = at_lower + slope;

        const auto in_range = [&]( const double val ) -> bool {
          return (val >= lower_values[i]) && (val <= upper_values[i]);
        };
        if( fit_parameter[i] || !in_range( at_lower + slope*min_frac ) || !in_range( at_lower + slope*max_frac ) )
        {
          starting_value[i] = std::clamp( starting_value[i], lower_values[i], upper_values[i] );
          upper_anchor_start[i] = std::clamp( upper_anchor_start[i], lower_values[i], upper_values[i] );
        }
      }//for( loop over the skew parameters )
    }//if( the skew depends on energy )

    // DoubleBortel, where the second tail is as long as the first (SkewPar1 is zero) and has none of the
    //  area (SkewPar2 is zero): the shape does not change with either, so a fit that got there could not
    //  leave.  With the lengths kept from being the same, it can; and no shape is lost by it, as one
    //  tail is still had with none of the area in the second.
    if( (m_skew_type == PeakDef::SkewType::DoubleBortel) && fit_parameter[1] && fit_parameter[2]
        && ((m_rois.size() > 1) || m_options.test( PeakFitLM::PeakFitLMOptions::RefineHalfMaxLocation )) )
    {
      lower_values[1] = sm_min_second_tail_extra;
      starting_value[1] = std::max( starting_value[1], sm_min_second_tail_extra );
      upper_anchor_start[1] = std::max( upper_anchor_start[1], sm_min_second_tail_extra );
    }

    // Set up the base (lower-anchor) skew parameters at params[0..num_skew_pars-1]
    for( size_t skew_index = 0; skew_index < num_skew_pars; ++skew_index )
    {
      pars[skew_index] = starting_value[skew_index];

      if( fit_parameter[skew_index] )
      {
        if( restrict_skew_bounds( PeakDef::CoefficientType( static_cast<int>(PeakDef::SkewPar0) + static_cast<int>(skew_index) ) ) )
        {
          const pair<double,double> bounds = restricted_skew_bounds( starting_value[skew_index],
                                                        lower_values[skew_index], upper_values[skew_index] );
          lower_bounds[skew_index] = bounds.first;
          upper_bounds[skew_index] = bounds.second;
        }else
        {
          lower_bounds[skew_index] = lower_values[skew_index];
          upper_bounds[skew_index] = upper_values[skew_index];
        }

        assert( lower_bounds[skew_index] < upper_bounds[skew_index] );
      }
      else
      {
        constant_parameters.push_back( static_cast<int>(skew_index) );
      }
    }

    // For energy-dependent multi-ROI fitting, set up upper-anchor params
    if( m_fit_skew_energy_dependence )
    {
      size_t upper_idx = num_skew_pars;
      for( size_t i = 0; i < num_skew_pars; ++i )
      {
        const auto ct = PeakDef::CoefficientType( static_cast<int>(PeakDef::SkewPar0) + static_cast<int>(i) );
        if( !PeakDef::is_energy_dependent( m_skew_type, ct ) )
          continue;

        // The upper-anchor starts at the lower-anchor's value, unless refining an energy dependence
        pars[upper_idx] = upper_anchor_start[i];
        if( fit_parameter[i] )
        {
          if( restrict_skew_bounds( ct ) )
          {
            const pair<double,double> bounds = restricted_skew_bounds( upper_anchor_start[i],
                                                                       lower_values[i], upper_values[i] );
            lower_bounds[upper_idx] = bounds.first;
            upper_bounds[upper_idx] = bounds.second;
          }else
          {
            lower_bounds[upper_idx] = lower_bounds[i];
            upper_bounds[upper_idx] = upper_bounds[i];
          }
        }
        else
        {
          constant_parameters.push_back( static_cast<int>(upper_idx) );
        }
        upper_idx += 1;
      }
    }//if( m_fit_skew_energy_dependence )
  }//setup_skew_parameters(...)


  /** The least a DoubleBortel's second tail is longer than the first, in keV, when a fit shares the skew
   between ROIs: too short to see, but enough that the fit can tell the tails apart.  (On JRC HPGe
   spectra anything from 0.01 to 0.6 keV did.)
   */
  static constexpr double sm_min_second_tail_extra = 0.1;


  /** How many times its starting width `SmallFwhmRefinementOnly` lets a peak get to. */
  static constexpr double sm_small_refine_max_widening = 1.15;


  /** Bound on the dimensionless peak-CDF step coefficients.

   The Ceres variable is the step's continuum-density change divided by the continuum level, so
   +-2 says the step may not move the continuum by more than twice its own level.  A fit that
   wants more than that has gone wrong, not found a steeper step.
   */
  static constexpr double sm_cdf_step_bound = 2.0;


  /** Pre-solves this ROI's peak-CDF step coefficients by least-squares, and overwrites `seeds`
   (in dimensionless units) if it succeeds.

   With every peak amplitude held at its input value the step coefficients are linear, so
   `PeakFit::fit_continuum(...)` can solve them directly.  Failure - a singular design matrix, say
   - is a legitimate "the data says nothing about the step here" outcome, so we quietly keep the
   incoming seeds.
   */
  void warm_start_cdf_step( const RoiInfo &roi, vector<double> &seeds ) const
  {
    if( !roi.data || !roi.data->num_gamma_channels() || (roi.upper_channel <= roi.lower_channel) )
      return;

    try
    {
      const shared_ptr<const vector<float>> channel_energies = roi.data->channel_energies();
      const shared_ptr<const vector<float>> gamma_counts = roi.data->gamma_counts();
      if( !channel_energies || !gamma_counts
         || ((roi.upper_channel + 1) >= channel_energies->size())
         || (roi.upper_channel >= gamma_counts->size()) )
        return;

      // Note the "+ 1": the basis must sit on exactly the channel grid the residual uses, or the
      //  seed is anchored differently from the fit.
      const size_t nchannel = 1 + roi.upper_channel - roi.lower_channel;
      const float * const energies = &((*channel_energies)[roi.lower_channel]);
      const float * const counts = &((*gamma_counts)[roi.lower_channel]);

      vector<PeakDef> fixed_amp_peaks;
      fixed_amp_peaks.reserve( roi.peaks.size() );
      for( const shared_ptr<const PeakDef> &p : roi.peaks )
        fixed_amp_peaks.push_back( *p );

      const size_t num_cont_pars = PeakContinuum::num_parameters( roi.offset_type );
      const size_t num_poly = PeakContinuum::num_linear_fit_pars( roi.offset_type );
      vector<double> cont_coeffs( num_cont_pars, 0.0 );
      vector<double> dummy_peak_counts( nchannel, 0.0 );

      // `roi.ref_energy`, not the continuum's own reference energy - make_rois may have moved it,
      //  and a step paired with a polynomial about a different origin is not the same step.
      PeakFit::fit_continuum( energies, counts, static_cast<const float *>(nullptr),
                              nchannel, roi.offset_type, roi.ref_energy,
                              fixed_amp_peaks, false,
                              cont_coeffs.data(), dummy_peak_counts.data() );

      for( size_t k = 0; (k < seeds.size()) && ((num_poly + k) < cont_coeffs.size()); ++k )
      {
        const double solved = cont_coeffs[num_poly + k] / cdf_step_par_scale( roi, k );
        if( std::isfinite(solved) )
          seeds[k] = solved;
      }
    }catch( std::exception & )
    {
      // Keep the incoming seeds.
    }
  }//void warm_start_cdf_step( const RoiInfo &roi, vector<double> &seeds ) const


  /** Set up parameters for a single ROI at param_offset in the global parameter array. */
  void setup_roi_parameters( const RoiInfo &roi,
                             const size_t param_offset,
                             double *pars,
                             vector<int> &constant_parameters,
                             vector<std::optional<double>> &lower_bounds,
                             vector<std::optional<double>> &upper_bounds ) const
  {
    const size_t num_fit_cont = roi_cont_parameter_count( roi );
    const size_t num_sigmas_fit = roi_sigma_parameter_count( roi );
    const size_t num_amps_fit = roi_amp_parameter_count( roi );
    const double range = roi.upper_energy - roi.lower_energy;

    // Peak-CDF step coefficients occupy the first slots of this ROI's parameter block, held in
    //  dimensionless form (see RoiInfo::cdf_step_scale).
    if( roi.use_lls_for_cont && num_fit_cont )
    {
      const shared_ptr<const PeakContinuum> initial_continuum = roi.peaks.front()->continuum();
      const vector<double> &cont_pars = initial_continuum->parameters();
      const size_t num_poly = PeakContinuum::num_linear_fit_pars( roi.offset_type );

      // make_rois may have moved the reference energy, and BiLinearStepCDF's step is a function of
      //  E' - so translate the stored coefficients into the ROI's frame before using them:
      //    s0 + s1*(E - old_ref) == (s0 + s1*(new_ref - old_ref)) + s1*(E - new_ref)
      vector<double> stored_pars( num_fit_cont, 0.0 );
      for( size_t k = 0; k < num_fit_cont; ++k )
        stored_pars[k] = ((num_poly + k) < cont_pars.size()) ? cont_pars[num_poly + k] : 0.0;

      const double d_ref = roi.ref_energy - initial_continuum->referenceEnergy();
      if( (num_fit_cont > 1) && std::isfinite(d_ref) && (d_ref != 0.0) )
        stored_pars[0] += stored_pars[1] * d_ref;

      vector<double> seeds( num_fit_cont, 0.0 ), stored_seeds( num_fit_cont, 0.0 );
      bool need_warm_start = false;
      for( size_t k = 0; k < num_fit_cont; ++k )
      {
        const double stored = stored_pars[k];
        seeds[k] = stored / cdf_step_par_scale( roi, k );
        stored_seeds[k] = seeds[k];

        // A stored value of exactly zero means nobody has fit this step yet - e.g. the user just
        //  switched continuum type.  chi2 is shallow in this parameter, so starting from zero
        //  usually *ends* near zero, turning a FlatStepCDF into a plain Constant.
        need_warm_start |= (!std::isfinite(seeds[k]) || (seeds[k] == 0.0)
                            || (seeds[k] < -sm_cdf_step_bound) || (seeds[k] > sm_cdf_step_bound));
      }

      if( need_warm_start )
        warm_start_cdf_step( roi, seeds );

      const vector<bool> cont_fit_for = initial_continuum->fitForParameter();

      for( size_t k = 0; k < num_fit_cont; ++k )
      {
        // Ceres rejects an infeasible starting point outright, so clamp rather than widen - the
        //  whole value of the bound is that it is physically meaningful.
        pars[param_offset + k] = std::max( -sm_cdf_step_bound,
                                           std::min( sm_cdf_step_bound, seeds[k] ) );

        // A step coefficient the caller pinned stays where it started; the polynomial terms are
        //  still LLS-solved, so a pinned step does not cost us the LLS path.
        if( ((num_poly + k) < cont_fit_for.size()) && !cont_fit_for[num_poly + k] )
        {
          // The caller's value, not whatever the warm start solved for.
          pars[param_offset + k] = std::isfinite(stored_seeds[k]) ? stored_seeds[k] : 0.0;
          constant_parameters.push_back( static_cast<int>(param_offset + k) );
          continue;
        }

        lower_bounds[param_offset + k] = -sm_cdf_step_bound;
        upper_bounds[param_offset + k] = sm_cdf_step_bound;
      }
    }
    // Continuum parameters (if not LLS)
    else if( !roi.use_lls_for_cont )
    {
      const shared_ptr<const PeakContinuum> initial_continuum = roi.peaks.front()->continuum();
      assert( initial_continuum );
      vector<double> cont_pars = initial_continuum->parameters();
      const vector<bool> par_fit_for = initial_continuum->fitForParameter();
      assert( cont_pars.size() == num_fit_cont );

      // make_rois moves the reference energy to the ROI's lower edge when the stored one lies outside
      //  the ROI, and the fit evaluates these parameters about `roi.ref_energy` - so express the stored
      //  continuum in that frame first, or a pinned coefficient describes a different continuum.
      const double d_ref = roi.ref_energy - initial_continuum->referenceEnergy();
      if( num_fit_cont && std::isfinite(d_ref) && (d_ref != 0.0) )
        PeakContinuum::translate_offset_polynomial( cont_pars.data(), cont_pars.data(), roi.offset_type,
                                                    roi.ref_energy, initial_continuum->referenceEnergy() );

      for( size_t i = 0; i < num_fit_cont; ++i )
      {
        pars[param_offset + i] = cont_pars[i];
        if( !par_fit_for[i] )
          constant_parameters.push_back( static_cast<int>(param_offset + i) );
      }

      // Bound the step coefficients here too - on this path they are raw Ceres parameters handed
      //  straight to `setParameters(...)`, so they stay in keV^-1 rather than being rescaled.
      //  Same +-2 meaning as the LLS path, just expressed in physical units.
      const size_t num_poly = PeakContinuum::num_linear_fit_pars( roi.offset_type );
      for( size_t k = 0; (num_poly + k) < num_fit_cont; ++k )
      {
        const size_t index = param_offset + num_poly + k;
        if( !par_fit_for[num_poly + k] )
          continue;   // a pinned parameter is constant; bounding it would only risk infeasibility

        double limit = sm_cdf_step_bound * cdf_step_par_scale( roi, k );
        // The first is the step at the reference energy; if that had to stay outside of the ROI, leave room
        //  for what the step's slope adds on the way there.
        if( (k == 0) && (PeakContinuum::num_cdf_step_pars( roi.offset_type ) > 1) && (range > 0.0) )
        {
          const double outside = (std::max)( roi.lower_energy - roi.ref_energy, roi.ref_energy - roi.upper_energy );
          limit *= 1.0 + (std::max)( 0.0, outside ) / range;
        }
        pars[index] = std::max( -limit, std::min( limit, pars[index] ) );
        lower_bounds[index] = -limit;
        upper_bounds[index] = limit;
      }
    }

    // Compute mean range bin width for sigma constraints
    const size_t midbin = roi.data->find_gamma_channel( static_cast<float>(0.5*(roi.lower_energy + roi.upper_energy)) );
    const float binwidth = roi.data->gamma_channel_width( midbin );
    const double avrg_bin_width = [&](){
      const double left_energy  = roi.data->gamma_channel_lower( roi.lower_channel );
      const double right_energy = roi.data->gamma_channel_upper( roi.upper_channel );
      return (right_energy - left_energy) / static_cast<double>( 1 + roi.upper_channel - roi.lower_channel );
    }();

    double minsigma = binwidth, max_input_sigma = binwidth, min_input_sigma = binwidth;
    double maxsigma = 0.5*range;
    // The input widths themselves - the two above are floored at a channel width, which made the
    //  Small/Medium FWHM refinement's lower bound (relative to the narrowest input) a fraction of a
    //  channel for any peak wider than one, so a width could shrink without limit (a NaI line at
    //  2 MeV refit to a third of the resolution).  HPGe keeps the historical bounds until the change
    //  is measured and accepted there (on Detective-X it moved 52 of 192 fits, one moderate line lost).
    const bool width_bounds_from_input = (m_det_type != PeakFitUtils::CoarseResolutionType::High);
    double narrowest_input_sigma = std::numeric_limits<double>::infinity(), widest_input_sigma = 0.0;

    // Mean parameters and compute minsigma/maxsigma
    for( size_t i = 0; i < roi.peaks.size(); ++i )
    {
      const std::shared_ptr<const PeakDef> &peak = roi.peaks[i];
      // (the mean, or where the peak is seen to be if that is what the parameter is)
      const double mean  = par_is_half_max_location( *peak ) ? half_max_location( *peak ) : peak->mean();
      const double sigma = peak->sigma();
      const size_t mean_par_index = param_offset + num_fit_cont + num_sigmas_fit + i;

      const double rel_mean = 0.5 + (mean - roi.lower_energy) / range;
      pars[mean_par_index] = rel_mean;

      if( !peak->fitFor( PeakDef::Mean ) )
      {
        constant_parameters.push_back( static_cast<int>(mean_par_index) );
      }
      else
      {
        lower_bounds[mean_par_index] = 0.5;
        upper_bounds[mean_par_index] = 1.5;

        if( m_options.test( PeakFitLM::PeakFitLMOptions::MediumAmplitudeRefinementOnly ) )
        {
          lower_bounds[mean_par_index] = 0.5 + (mean - 0.5*sigma - roi.lower_energy) / range;
          upper_bounds[mean_par_index] = 0.5 + (mean + 0.5*sigma - roi.lower_energy) / range;
          assert( rel_mean >= *lower_bounds[mean_par_index] );
          assert( rel_mean <= *upper_bounds[mean_par_index] );
        }

        if( m_options.test( PeakFitLM::PeakFitLMOptions::SmallAmplitudeRefinementOnly ) )
        {
          lower_bounds[mean_par_index] = 0.5 + (mean - 0.15*sigma - roi.lower_energy) / range;
          upper_bounds[mean_par_index] = 0.5 + (mean + 0.15*sigma - roi.lower_energy) / range;
          assert( rel_mean >= *lower_bounds[mean_par_index] );
          assert( rel_mean <= *upper_bounds[mean_par_index] );
        }

        if( rel_mean <= *lower_bounds[mean_par_index] )
          lower_bounds[mean_par_index] = rel_mean - std::max( 0.1, fabs(0.25*rel_mean) );
        if( rel_mean >= *upper_bounds[mean_par_index] )
          upper_bounds[mean_par_index] = 1.2*rel_mean;

        assert( rel_mean >= *lower_bounds[mean_par_index] );
        assert( rel_mean <= *upper_bounds[mean_par_index] );
      }

      min_input_sigma = std::min( min_input_sigma, sigma );
      max_input_sigma = std::max( max_input_sigma, sigma );
      narrowest_input_sigma = std::min( narrowest_input_sigma, sigma );
      widest_input_sigma = std::max( widest_input_sigma, sigma );

      if( !peak->fitFor( PeakDef::Sigma ) )
      {
        minsigma = std::min( minsigma, sigma );
        maxsigma = std::max( maxsigma, sigma );
      }
      else
      {
        float lowersigma, uppersigma;
        expected_peak_width_limits( mean, m_det_type, roi.data, lowersigma, uppersigma );
        if( i == 0 )
          minsigma = lowersigma;
        if( i == (roi.peaks.size() - 1) )
          maxsigma = uppersigma;
      }
    }//for each peak

    // Peak amplitude parameters; only present when the LLS is not solving them (see
    //  roi_amp_parameter_count).  Scaled by the input amplitude so the variable starts at 1.
    if( num_amps_fit )
    {
      size_t fit_amp_num = 0;
      for( size_t i = 0; i < roi.peaks.size(); ++i )
      {
        if( !roi.peaks[i]->fitFor( PeakDef::GaussAmplitude ) )
          continue;

        const size_t amp_index = param_offset + num_fit_cont + num_sigmas_fit
                                 + roi.peaks.size() + fit_amp_num;
        const double amp_scale = roi_amp_par_scale( roi, i );

        // The all-in-Ceres objective lets a peak's area go negative where the LLS would for every
        //  other objective (see `m_nonneg_amplitudes`), so a peak consistent with zero is not clipped
        //  (which biases it up); the deviance residuals stay finite where the model dips below zero.
        //  Otherwise a peak area cannot be negative.  The bound's magnitude just keeps a runaway in
        //  check.
        const bool allow_negative = (m_objective == FitObjective::PoissonAllInCeres)
                                    && !(m_nonneg_amplitudes && roi.fits_peak_shape);
        pars[amp_index] = roi.peaks[i]->amplitude() / amp_scale;
        if( !std::isfinite(pars[amp_index]) || (!allow_negative && (pars[amp_index] < 0.0)) )
          pars[amp_index] = 0.0;

        upper_bounds[amp_index] = std::max( 100.0, 10.0*fabs(pars[amp_index]) );
        lower_bounds[amp_index] = allow_negative ? -upper_bounds[amp_index].value() : 0.0;

        fit_amp_num += 1;
      }//for( size_t i = 0; i < roi.peaks.size(); ++i )
    }//if( num_amps_fit )

    // Sigma parameters
    //  (an ExGauss tail widens a peak, so one with a new tail may need a much smaller sigma)
    const bool half_max_pars = std::any_of( begin(roi.peaks), end(roi.peaks),
      [this]( const std::shared_ptr<const PeakDef> &p ){ return par_is_half_max_location( *p ); } );
    const double small_refine_lower = half_max_pars ? (1.0/3.0) : 0.85;

    if( num_sigmas_fit == 0 )
    {
      // No sigma parameters to set up
    }
    else if( m_options.test( PeakFitLM::PeakFitLMOptions::AllPeakFwhmIndependent ) )
    {
      // One parameter per peak with fitted sigma
      size_t fit_sigma_index = 0;
      for( const std::shared_ptr<const PeakDef> &peak : roi.peaks )
      {
        if( !peak->fitFor( PeakDef::Sigma ) )
          continue;

        const double sigma = peak->sigma();
        const size_t sigma_par_idx = param_offset + num_fit_cont + fit_sigma_index;

        pars[sigma_par_idx] = sigma / roi.max_initial_sigma;
        lower_bounds[sigma_par_idx] = (0.5*std::min(minsigma,min_input_sigma)) / roi.max_initial_sigma;
        upper_bounds[sigma_par_idx] = (1.5*std::max(maxsigma,max_input_sigma)) / roi.max_initial_sigma;

        if( m_options.test( PeakFitLM::PeakFitLMOptions::MediumFwhmRefinementOnly ) )
        {
          lower_bounds[sigma_par_idx] = 0.5 * sigma / roi.max_initial_sigma;
          upper_bounds[sigma_par_idx] = 1.5 * sigma / roi.max_initial_sigma;
        }
        if( m_options.test( PeakFitLM::PeakFitLMOptions::SmallFwhmRefinementOnly ) )
        {
          lower_bounds[sigma_par_idx] = small_refine_lower * sigma / roi.max_initial_sigma;
          upper_bounds[sigma_par_idx] = sm_small_refine_max_widening * sigma / roi.max_initial_sigma;
        }

        assert( pars[sigma_par_idx] >= *lower_bounds[sigma_par_idx] );
        assert( pars[sigma_par_idx] <= *upper_bounds[sigma_par_idx] );
        fit_sigma_index += 1;
      }
      assert( fit_sigma_index == num_sigmas_fit );
    }
    else
    {
      // One or two shared sigma parameters.
      // The parameter represents sigma / roi.max_initial_sigma.
      // roi.max_initial_sigma has a 1.0 keV floor, so the starting value may be
      // less than 1.0 when the actual peak sigmas are smaller than 1.0 keV.
      const size_t fit_sigma_idx = param_offset + num_fit_cont;
      pars[fit_sigma_idx] = max_input_sigma / roi.max_initial_sigma;

      lower_bounds[fit_sigma_idx] = (0.5*std::min(minsigma, 0.75*min_input_sigma)) / roi.max_initial_sigma;
      upper_bounds[fit_sigma_idx] = (1.5*std::max(maxsigma, 1.25*max_input_sigma)) / roi.max_initial_sigma;

      assert( pars[fit_sigma_idx] >= *lower_bounds[fit_sigma_idx] );
      assert( pars[fit_sigma_idx] <= *upper_bounds[fit_sigma_idx] );

      const double refine_min_sigma = width_bounds_from_input ? narrowest_input_sigma : min_input_sigma;
      const double refine_max_sigma = width_bounds_from_input ? widest_input_sigma : max_input_sigma;
      if( m_options.test( PeakFitLM::PeakFitLMOptions::MediumFwhmRefinementOnly ) )
      {
        lower_bounds[fit_sigma_idx] = (0.5*refine_min_sigma) / roi.max_initial_sigma;
        upper_bounds[fit_sigma_idx] = (1.5*refine_max_sigma) / roi.max_initial_sigma;
        if( width_bounds_from_input )
          pars[fit_sigma_idx] = std::min( pars[fit_sigma_idx], *upper_bounds[fit_sigma_idx] );
        assert( pars[fit_sigma_idx] >= *lower_bounds[fit_sigma_idx] );
        assert( pars[fit_sigma_idx] <= *upper_bounds[fit_sigma_idx] );
      }
      if( m_options.test( PeakFitLM::PeakFitLMOptions::SmallFwhmRefinementOnly ) )
      {
        lower_bounds[fit_sigma_idx] = (small_refine_lower*refine_min_sigma) / roi.max_initial_sigma;
        upper_bounds[fit_sigma_idx] = (sm_small_refine_max_widening*refine_max_sigma) / roi.max_initial_sigma;
        if( width_bounds_from_input )
          pars[fit_sigma_idx] = std::min( pars[fit_sigma_idx], *upper_bounds[fit_sigma_idx] );
        assert( pars[fit_sigma_idx] >= *lower_bounds[fit_sigma_idx] );
        assert( pars[fit_sigma_idx] <= *upper_bounds[fit_sigma_idx] );
      }

      // Enforce minimum of 0.525 channels per sigma (narrowest commercially observed detector)
      bool any_peak_fixed_narrow = false, all_widths_fixed = true;
      for( const auto &peak : roi.peaks )
      {
        const bool fit_width = peak->fitFor( PeakDef::Sigma );
        any_peak_fixed_narrow |= (!fit_width && (peak->sigma() < 0.525*avrg_bin_width));
        all_widths_fixed = (all_widths_fixed && !fit_width);
      }

      if( !any_peak_fixed_narrow )
      {
        const double rel_bin_width = avrg_bin_width / roi.max_initial_sigma;
        lower_bounds[fit_sigma_idx] = std::max( 0.525*rel_bin_width, lower_bounds[fit_sigma_idx].value() );
        upper_bounds[fit_sigma_idx] = std::max( 0.525*rel_bin_width, upper_bounds[fit_sigma_idx].value() );
        pars[fit_sigma_idx]         = std::max( 0.525*rel_bin_width, pars[fit_sigma_idx] );
      }

      assert( pars[fit_sigma_idx] >= *lower_bounds[fit_sigma_idx] );
      assert( pars[fit_sigma_idx] <= *upper_bounds[fit_sigma_idx] );
      assert( all_widths_fixed || any_peak_fixed_narrow || (lower_bounds[fit_sigma_idx].has_value()
              && (lower_bounds[fit_sigma_idx].value() >= 0.525*(avrg_bin_width/roi.max_initial_sigma))) );

      if( num_sigmas_fit > 1 )
      {
        // Second sigma param = multiplier for the high-energy end; range +-20%
        const size_t upper_sigma_idx = fit_sigma_idx + 1;
        pars[upper_sigma_idx] = 1.0;
        lower_bounds[upper_sigma_idx] = 0.8;
        upper_bounds[upper_sigma_idx] = 1.2;
        assert( pars[upper_sigma_idx] >= *lower_bounds[upper_sigma_idx] );
        assert( pars[upper_sigma_idx] <= *upper_bounds[upper_sigma_idx] );
      }
    }//sigma parameter setup

    // Per-ROI skew parameters (only when IndependentSkewValues option is set)
    if( m_options.test( PeakFitLM::PeakFitLMOptions::IndependentSkewValues ) )
    {
      const size_t num_skew_pars = PeakDef::num_skew_parameters( m_skew_type );
      if( num_skew_pars > 0 )
      {
        // Determine default ranges and starting values for each skew parameter
        vector<bool>   fit_parameter( num_skew_pars, false ); // OR'd across matching peaks below
        vector<double> starting_value( num_skew_pars, 0.0 );
        vector<double> default_start( num_skew_pars, 0.0 );
        vector<double> lower_values( num_skew_pars, 0.0 );
        vector<double> upper_values( num_skew_pars, 0.0 );

        for( size_t i = 0; i < num_skew_pars; ++i )
        {
          const auto ct = PeakDef::CoefficientType( static_cast<int>(PeakDef::SkewPar0) + static_cast<int>(i) );
          double lower, upper, start, dx;
          const bool use = PeakDef::skew_parameter_range( m_skew_type, ct, lower, upper, start, dx );
          assert( use );
          if( !use )
            throw logic_error( "Inconsistent skew par val (IndependentSkewValues)" );
          starting_value[i] = start;
          default_start[i]  = start;
          lower_values[i]   = lower;
          upper_values[i]   = upper;
        }

        // A skew parameter is fitted if ANY matching-type peak in the ROI has fitFor==true for it;
        // it is held constant only when ALL matching peaks agree it should be fixed.
        // fit_parameter[] starts false; we OR in each matching peak's fitFor flag.
        // Initial coefficient values come from the first matching peak.
        bool found_first = false;
        for( const auto &p : roi.peaks )
        {
          if( p->skewType() != m_skew_type )
            continue;

          for( size_t i = 0; i < num_skew_pars; ++i )
          {
            const auto ct = PeakDef::CoefficientType( static_cast<int>(PeakDef::SkewPar0) + static_cast<int>(i) );

            // OR across peaks: mark as fit if any peak requests it
            if( p->fitFor( ct ) )
              fit_parameter[i] = true;

            if( !found_first )
            {
              // Coefficient starting value: use first matching peak only (range-checked below, once
              //  `fit_parameter` is final)
              double val = p->coefficient( ct );

              // Sanity-clamp Crystal Ball power-law params that can drift high
              switch( m_skew_type )
              {
                case PeakDef::NumSkewType:
                  assert( 0 );
                  // Fall through to NoSkew for non-debug builds
                case PeakDef::NoSkew:   case PeakDef::Bortel:
                case PeakDef::DoubleBortel: case PeakDef::GaussPlusBortel:
                case PeakDef::GaussExp: case PeakDef::ExpGaussExp:
                case PeakDef::GadrasGeneric: case PeakDef::GadrasCZT:
                  break;

                case PeakDef::CrystalBall:
                case PeakDef::DoubleSidedCrystalBall:
                {
                  switch( ct )
                  {
                    case PeakDef::Mean:           case PeakDef::Sigma:
                    case PeakDef::GaussAmplitude: case PeakDef::NumCoefficientTypes:
                    case PeakDef::Chi2DOF:
                    case PeakDef::SkewPar4:       case PeakDef::SkewPar5:
                    case PeakDef::SkewPar0:
                    case PeakDef::SkewPar2:
                      if( val > 3.0 )
                        val = starting_value[i];
                      break;
                    case PeakDef::SkewPar1:
                    case PeakDef::SkewPar3:
                      if( val > 6.0 )
                        val = starting_value[i];
                      break;
                  }
                  break;
                }

                case PeakDef::VoigtPlusBortel:
                  break;
              }//switch( m_skew_type )

              starting_value[i] = val;
            }//if( !found_first )
          }//for( size_t i = 0; i < num_skew_pars; ++i )

          found_first = true;
        }//for( const auto &p : roi.peaks )

        const bool restrict_skew_range = m_options.test( PeakFitLM::PeakFitLMOptions::SmallAmplitudeRefinementOnly )
                                         || m_options.test( PeakFitLM::PeakFitLMOptions::MediumAmplitudeRefinementOnly );

        for( size_t i = 0; i < num_skew_pars; ++i )
          starting_value[i] = skew_start_in_range( starting_value[i], default_start[i],
                                                   lower_values[i], upper_values[i], fit_parameter[i] );

        // A refinement keeps the given values (tails that really are zero shouldnt restart each refit)
        if( !restrict_skew_range )
          PeakDef::avoid_stationary_skew_start( m_skew_type, starting_value, fit_parameter );

        // Write the per-ROI skew params into the global parameter array
        // Must match process_one_roi's `roi_skew_ptr`: the skew block sits after the amplitude
        //  block, which is only present when the LLS is not solving the amplitudes.
        const size_t skew_base_idx = param_offset + num_fit_cont + num_sigmas_fit
                                     + roi.peaks.size() + num_amps_fit;
        for( size_t skew_index = 0; skew_index < num_skew_pars; ++skew_index )
        {
          const size_t abs_idx = skew_base_idx + skew_index;
          pars[abs_idx] = starting_value[skew_index];

          if( fit_parameter[skew_index] )
          {
            if( restrict_skew_range )
            {
              const pair<double,double> bounds = restricted_skew_bounds( starting_value[skew_index],
                                                        lower_values[skew_index], upper_values[skew_index] );
              lower_bounds[abs_idx] = bounds.first;
              upper_bounds[abs_idx] = bounds.second;
            }else
            {
              lower_bounds[abs_idx] = lower_values[skew_index];
              upper_bounds[abs_idx] = upper_values[skew_index];
            }

            assert( lower_bounds[abs_idx] < upper_bounds[abs_idx] );
          }
          else
          {
            constant_parameters.push_back( static_cast<int>(abs_idx) );
          }
        }
      }//if( num_skew_pars > 0 )
    }//if( IndependentSkewValues )
  }//setup_roi_parameters(...)


  ProblemSetup get_problem_setup() const
  {
    const size_t num_fit_pars = number_parameters();

    vector<int> constant_parameters;
    vector<double> parameters( num_fit_pars, 0.0 );
    vector<std::optional<double>> lower_bounds( num_fit_pars );
    vector<std::optional<double>> upper_bounds( num_fit_pars );

    // Shared skew parameters at the front
    setup_skew_parameters( &parameters[0], constant_parameters, lower_bounds, upper_bounds,
                           all_starting_peaks() );

    if( !m_skew_block_start.empty() && (m_skew_block_start.size() == skew_parameter_count()) )
    {
      for( size_t i = 0; i < m_skew_block_start.size(); ++i )
      {
        double value = m_skew_block_start[i];
        if( lower_bounds[i].has_value() )
          value = (std::max)( value, *lower_bounds[i] );
        if( upper_bounds[i].has_value() )
          value = (std::min)( value, *upper_bounds[i] );
        parameters[i] = value;
      }
    }//if( m_skew_block_start )

    // Per-ROI parameters following the skew block
    size_t param_offset = skew_parameter_count();
    for( const RoiInfo &roi : m_rois )
    {
      setup_roi_parameters( roi, param_offset, &parameters[0], constant_parameters,
                            lower_bounds, upper_bounds );
      param_offset += roi_parameter_count( roi );
    }

    assert( param_offset == num_fit_pars );

    ProblemSetup prob_setup;
    prob_setup.m_parameters         = parameters;
    prob_setup.m_constant_parameters = constant_parameters;
    prob_setup.m_lower_bounds        = lower_bounds;
    prob_setup.m_upper_bounds        = upper_bounds;

    return prob_setup;
  }//get_problem_setup()

public:
  // NOTE: declaration order must match initialization dependency order.
  //  m_rois depends on m_objective; m_fit_skew_energy_dependence depends on m_options and m_rois;
  //  m_num_parameters depends on m_fit_skew_energy_dependence; m_thread_pool depends on m_rois.
  /** The number of spectra the ROIs are from; each ROI's own spectrum is `RoiInfo::data`. */
  const size_t m_num_spectra;
  const PeakDef::SkewType m_skew_type;
  const PeakFitUtils::CoarseResolutionType m_det_type;
  const Wt::WFlags<PeakFitLMOptions> m_options;
  const FitObjective m_objective;

  mutable std::atomic<unsigned int> m_ncalls;

  /** For a ROI being refit by IRLS: per channel, the variance each channel's residual (and the
   linear solve) is weighted by - the model of the previous fit pass, floored.  Empty for a ROI fit by
   chi2, and for the first pass, which is the chi2 fit.  Only changed between solves
   (`set_irls_variances`), never during an evaluation, so concurrent evaluations of the ROIs stay safe.
   */
  std::vector<std::vector<double>> m_irls_variances;

  /** For `FitObjective::PoissonAllInCeres`: when not empty (per ROI, per channel), the channel
   residuals are `(data - model)/sqrt(variance)` instead of the signed root deviance - set to the
   fitted model while Ceres computes the covariance, so `J^T J` is the expected Fisher information
   (the root-deviance residuals' `J^T J` gives empty channels half their information).  Like
   `m_irls_variances`, only changed between solves.
   */
  std::vector<std::vector<double>> m_fisher_variances;

  /** No peak may have a negative amplitude, in a ROI where the mean or width of a peak is being fit
   (`RoiInfo::fits_peak_shape`); see `PeakFitLMOptions::AllowNegativeAmplitudes`.
   */
  const bool m_nonneg_amplitudes = !m_options.test( PeakFitLM::PeakFitLMOptions::AllowNegativeAmplitudes );

  /** When `skew_parameter_count()` long, the starting values of the shared skew block, in place of
   those taken from the input peaks (clamped to the bounds) - so a joint fit can be restarted from a
   previous solution's skew relation, both anchors included.
   */
  std::vector<double> m_skew_block_start;

  const std::vector<RoiInfo> m_rois;

  /** `dof_for_roi(...)` of each ROI (it does not change, and is asked for at every evaluation). */
  std::vector<double> m_roi_dofs;
  const size_t m_total_num_peaks;
  const bool m_fit_skew_energy_dependence;
  const double m_skew_anchor_lower_energy;
  const double m_skew_anchor_upper_energy;
  const size_t m_num_parameters;
  const size_t m_num_residuals;

#if( PEAK_FIT_LM_PARALLEL_ROIS )
  // Non-null only when m_rois.size() > 2; sized to min(nrois, physical_cores).
  const std::unique_ptr<boost::asio::thread_pool> m_thread_pool;
#endif
};//struct PeakFitDiffCostFunction


/** Results of solving a PeakFitDiffCostFunction: the fitted peaks, and the raw fit
 parameter/uncertainty/covariance data.
 */
struct CeresFitResult
{
  vector<PeakDef> final_peaks;
  vector<double> parameters;
  vector<double> uncertainties;
  vector<double> row_major_covariance;
  size_t num_fit_pars = 0;

  /** Some ROI was fit by Poisson likelihood (refit by IRLS, or the all-in-Ceres objective). */
  bool by_likelihood = false;

  /** The solve was aborted by the cancel flag; nothing else is valid. */
  bool cancelled = false;

  /** For a joint fit with the active set: the parameters (whole-vector indices) on a bound at the
   reported point, with the gradient pointing out of it (those its last solve held).  Empty otherwise. */
  vector<int> held_parameters;
};


static CeresFitResult run_ceres_fit( PeakFitDiffCostFunction &cost_functor, const size_t total_num_peaks,
                                     const std::shared_ptr<const std::atomic<bool>> &cancel_flag = nullptr,
                                     const bool active_set = true );


/** Evaluates the model at the starting parameters, for a problem where every Ceres parameter is held
 constant - e.g., a Peak Editor refit with centroid and FWHM fixed, where only the amplitudes and
 continuum vary, and the linear least-squares in `parametersToPeaks(...)` solves those directly.
 Ceres would have nothing to minimize, and rejects the zero initial trust-region radius such a
 problem gives it.  Zero uncertainties/covariance are what Ceres reports for constant parameters, and
 they make `parametersToPeaks(...)` keep the input peaks' mean/FWHM uncertainties.
 */
static CeresFitResult evaluate_without_free_parameters( const PeakFitDiffCostFunction &cost_functor,
                                         const PeakFitDiffCostFunction::ProblemSetup &prob_setup )
{
  const size_t num_fit_pars = prob_setup.m_parameters.size();
  assert( prob_setup.m_constant_parameters.size() == num_fit_pars );

  CeresFitResult result;
  result.num_fit_pars = num_fit_pars;
  result.parameters = prob_setup.m_parameters;
  result.uncertainties.resize( num_fit_pars, 0.0 );
  result.row_major_covariance.resize( num_fit_pars * num_fit_pars, 0.0 );

  vector<double> residuals( cost_functor.number_residuals(), 0.0 );
  result.final_peaks = cost_functor.parametersToPeaks<PeakDef,double>( result.parameters.data(),
                         result.uncertainties.data(), residuals.data(),
                         result.row_major_covariance.data(), num_fit_pars );

  return result;
}//evaluate_without_free_parameters(...)


/** `fit_peaks_in_roi_LM(...)`, also setting `by_likelihood` to whether the ROI was fit by Poisson
 likelihood.
 */
static vector<shared_ptr<const PeakDef>> fit_peaks_in_roi_imp( const vector<shared_ptr<const PeakDef>> &coFitPeaks,
                                                      const std::shared_ptr<const SpecUtils::Measurement> &dataH,
                                                      const PeakFitUtils::CoarseResolutionType det_type,
                                                      const Wt::WFlags<PeakFitLM::PeakFitLMOptions> fit_options,
                                                      const std::shared_ptr<const std::atomic<bool>> &cancel_flag,
                                                      bool &by_likelihood )
{
  by_likelihood = false;

  /** For this first go, we will have Ceres fit for things.

   This is only tested to the "seems to work, for simple cases" level.

   In the future:
     - Need to deal with errors during solving, and during Covariance computation
     - Deal with setting number of threads reasonably.
     - Try out using a ceres::LossFunction
     - Optimize/pcik the Ceres-based paramaters to get reasonable fits.
   */

  if( coFitPeaks.empty() )
    throw runtime_error( "fit_peaks_in_roi_LM: empty input peaks." );

  // Early bail-out: if cancellation has already been signaled before we set up
  //  the Ceres problem, don't waste time building it just to abort on the
  //  first iteration.
  if( cancel_flag && cancel_flag->load( std::memory_order_relaxed ) )
    return {};

  // Lets make sure all coFitPeaks share a continuum.
  for( size_t i = 1; i < coFitPeaks.size(); ++i )
  {
    if( coFitPeaks[i]->continuum() != coFitPeaks[0]->continuum() )
      throw runtime_error( "fit_peak_for_user_click_LM: input peaks all must share a single continuum" );
  }//for( size_t i = 1; i < coFitPeaks.size(); ++i )

  try
  {
    // TODO: check that repeaded calls to this function wont cause adding/removing channels due to find_gamma_channel(...) rounding type things - e.g., do we need to subtract off a tiny bit from roiUpperEnergy

    const shared_ptr<const PeakContinuum> input_continuum = coFitPeaks[0]->continuum();

    const float roiLowerEnergy = static_cast<float>( input_continuum->lowerEnergy() );
    const float roiUpperEnergy = static_cast<float>( input_continuum->upperEnergy() );
    assert( roiLowerEnergy < roiUpperEnergy );
    if( roiLowerEnergy >= roiUpperEnergy )
      throw runtime_error( "Invalid energy range (" + std::to_string(roiLowerEnergy) + ", " + std::to_string(roiUpperEnergy) + ")" );


    const size_t lower_channel = dataH->find_gamma_channel(roiLowerEnergy);
    const size_t upper_channel = dataH->find_gamma_channel(roiUpperEnergy);
    const double roi_lower = dataH->gamma_channel_lower( lower_channel );
    const double roi_upper = dataH->gamma_channel_upper( upper_channel );
    
    assert( (lower_channel < 2) || (roi_lower <= roiLowerEnergy) );
    assert( (roi_upper >= roiUpperEnergy) || ((upper_channel + 3) >= dataH->num_gamma_channels()) );

    if( coFitPeaks.size() >= (upper_channel - lower_channel) ) //PeakFitDiffCostFunction will check for this in an assert
      throw runtime_error( "Invalid energy channels (" + std::to_string(lower_channel) + ", "
                          + std::to_string(upper_channel) + ") for " + std::to_string(coFitPeaks.size()) + " peaks." );
    assert( coFitPeaks.size() < (upper_channel - lower_channel) );

    const PeakContinuum::OffsetType offset_type = input_continuum->type();
    const size_t num_continuum_pars = PeakContinuum::num_parameters( offset_type );

    const double prev_ref_energy = input_continuum->referenceEnergy();
    const bool prev_ref_energy_valid = ((prev_ref_energy >= roiLowerEnergy) && (prev_ref_energy <= roiUpperEnergy));
    const double reference_energy = prev_ref_energy_valid ? prev_ref_energy : roiLowerEnergy;

    const vector<bool> parFitFors = input_continuum->fitForParameter();
    assert( parFitFors.size() <= num_continuum_pars );

    const PeakDef::SkewType skew_type = PeakFitDiffCostFunction::skew_type_from_prev_peaks( coFitPeaks );

    // With `SPARSE_DATA_LIKELIHOOD_USE_CERES`, the likelihood fit is all-in-Ceres, which starts from
    //  the chi2 fit (its amplitudes and continuum are Ceres parameters, so need good starting values);
    //  by default, that chi2 fit also decides whether the ROI is sparse enough to be refit.
    const Wt::WFlags<PeakFitLMOptions> eff_options = effective_options( fit_options, dataH );
    const bool forced = eff_options.test( PeakFitLMOptions::ForcePoissonLikelihood );
#if( SPARSE_DATA_LIKELIHOOD_USE_CERES )
    const bool likelihood_by_ceres = !eff_options.test( PeakFitLMOptions::NoSparseDataLikelihood )
                                     && (offset_type != PeakContinuum::OffsetType::External);
#else
    const bool likelihood_by_ceres = false;
#endif
    FitObjective objective = FitObjective::NeymanChi2;
    vector<shared_ptr<const PeakDef>> start_peaks = coFitPeaks;
    if( likelihood_by_ceres )
    {
      bool chi2_by_likelihood = false;
      const vector<shared_ptr<const PeakDef>> chi2_peaks = fit_peaks_in_roi_imp( coFitPeaks, dataH, det_type,
                                                chi2_only_options( fit_options ), cancel_flag, chi2_by_likelihood );
      if( chi2_peaks.size() != coFitPeaks.size() )
        return chi2_peaks;  //cancelled

      if( !forced )
      {
        if( sparse_data_statistic( chi2_peaks, dataH ) <= sm_sparse_data_likelihood_threshold )
          return chi2_peaks;
        tl_fit_objective_diagnostics.sparse_rois += 1;
      }

      objective = FitObjective::PoissonAllInCeres;
      start_peaks = chi2_peaks;
    }//if( likelihood_by_ceres )

    // The solve, its retries, any reweighting (IRLS) passes, and the covariance are shared with
    //  `fit_peaks_in_spectrum_LM(...)`.  A failed IRLS refit keeps the chi2 fit (see
    //  `run_ceres_fit(...)`), so a failure here is the chi2 solve itself - except for all-in-Ceres,
    //  which then falls back to the chi2 fit it started from.
    CeresFitResult fit;
    try
    {
      PeakFitDiffCostFunction cost_functor( dataH, start_peaks, roiLowerEnergy, roiUpperEnergy,
                                            reference_energy, skew_type, det_type, fit_options, objective );
      fit = run_ceres_fit( cost_functor, coFitPeaks.size(), cancel_flag );
    }catch( std::exception & )
    {
      if( objective == FitObjective::NeymanChi2 )
        throw;

      tl_fit_objective_diagnostics.fell_back_to_chi2 = true;
      return start_peaks;
    }//try / catch

    if( fit.cancelled )
      return {};

    vector<shared_ptr<const PeakDef>> results( fit.final_peaks.size() );
    for( size_t i = 0; i < fit.final_peaks.size(); ++i )
      results[i] = make_shared<PeakDef>( std::move( fit.final_peaks[i] ) );
    by_likelihood = fit.by_likelihood;

    return results;
  }catch( std::exception &e )
  {
#if( PRINT_VERBOSE_PEAK_FIT_LM_INFO )
    cout << "fit_peak_for_user_click_LM caught: " << e.what() << endl;
#endif
    //assert( 0 );
    throw;
  }//try / catch

  assert( 0 );
  throw runtime_error( "shouldnt have gotten here" );
  return {};
}//fit_peaks_in_roi_imp(...)


/** All peaks passed in must share a PeakContinuum.
 */
vector<shared_ptr<const PeakDef>> fit_peaks_in_roi_LM( const vector<shared_ptr<const PeakDef>> coFitPeaks,
                                                      const std::shared_ptr<const SpecUtils::Measurement> &dataH,
                                                      const PeakFitUtils::CoarseResolutionType det_type,
                                                      const Wt::WFlags<PeakFitLM::PeakFitLMOptions> fit_options,
                                                      std::shared_ptr<const std::atomic<bool>> cancel_flag )
{
  bool by_likelihood = false;
  return fit_peaks_in_roi_imp( coFitPeaks, dataH, det_type, fit_options, cancel_flag, by_likelihood );
}//fit_peaks_in_roi_LM(...)



void fit_peak_for_user_click_LM( PeakShrdVec &results,
                             const std::shared_ptr<const SpecUtils::Measurement> &dataH,
                             const vector<shared_ptr<const PeakDef>> &coFitPeaksInput,
                             const double mean0, const double sigma0,
                             const double area0,
                             const float roiLowerEnergy,
                             const float roiUpperEnergy,
                             const PeakContinuum::OffsetType offset_type,
                             const std::shared_ptr<const PeakFitDetPrefs> &fitPrefs,
                             const std::shared_ptr<const DetectorPeakResponse> &drf,
                             std::shared_ptr<const std::atomic<bool>> cancel_flag )
{
  vector<shared_ptr<const PeakDef>> coFitPeaks = coFitPeaksInput;

  const PeakDef::SkewType skew_type = PeakFitDiffCostFunction::skew_type_from_prev_peaks( coFitPeaks );
  const size_t num_skew = PeakDef::num_skew_parameters( skew_type );

  std::shared_ptr<PeakDef> candidatepeak = std::make_shared<PeakDef>(mean0, sigma0, area0);

  // If the load-time prefs left m_det_type == Unknown, fall back to classifying from the
  // spectrum so the fitter has a usable det_type (otherwise narrow HPGe peaks get fit with
  // low-res defaults and rejected).
  PeakFitUtils::CoarseResolutionType det_type
    = PeakFitUtils::effective_det_type( fitPrefs, dataH, nullptr );

  // Apply skew type from fitPrefs to the candidate peak, overriding any
  //  skew type inferred from existing nearby peaks.
  assert( fitPrefs );
  if( fitPrefs )
  {
    const shared_ptr<const PeakFitDetPrefs> drf_prefs = drf ? drf->peakFitDetPrefs() : nullptr;
    apply_prefs_skew_to_peak( *candidatepeak, *fitPrefs, dataH, drf_prefs.get() );

    // Apply FWHM method from preferences
    if( (fitPrefs->m_fwhm_method != PeakFitDetPrefs::FwhmMethod::Normal)
       && drf && drf->hasResolutionInfo() )
    {
      const double drf_sigma
        = drf->peakResolutionSigma( static_cast<float>( mean0 ) );
      candidatepeak->setSigma( drf_sigma );

      if( fitPrefs->m_fwhm_method == PeakFitDetPrefs::FwhmMethod::DetFwhm )
        candidatepeak->setFitFor( PeakDef::CoefficientType::Sigma, false );
    }//if( apply FWHM from DRF )
  }else
  {
    const PeakFitSpec::SpecClassType type = PeakFitSpec::initial_lowres_highres_classify( dataH );

    switch( type )
    {
      case PeakFitSpec::SpecClassType::LowOrMedRes:
        det_type = PeakFitUtils::CoarseResolutionType::LowOrMedRes;
      break;

      case PeakFitSpec::SpecClassType::High:
        det_type = PeakFitUtils::CoarseResolutionType::High;
      break;

      case PeakFitSpec::SpecClassType::Unknown:
        det_type = PeakFitUtils::CoarseResolutionType::Unknown;
      break;
    }
  }//if( fitPrefs )

  // Make sure all initial peaks share a continuum
  if( coFitPeaks.size() )
  {
    shared_ptr<PeakContinuum> initial_continuum = make_shared<PeakContinuum>( *coFitPeaks[0]->continuum() );
    initial_continuum->setRange( roiLowerEnergy, roiUpperEnergy );
    candidatepeak->setContinuum( initial_continuum );
    for( size_t i = 0; i < coFitPeaks.size(); ++i )
    {
      auto newpeak = make_shared<PeakDef>( *coFitPeaks[i] );
      newpeak->setContinuum( initial_continuum );
      coFitPeaks[i] = newpeak;
    }

    if( initial_continuum->type() != offset_type )
    {
      const vector<bool> parFitFors = initial_continuum->fitForParameter();
      assert( parFitFors.size() <= PeakContinuum::num_parameters( initial_continuum->type() ) );

      bool any_continuum_par_fixed = false;
      for( size_t fit_for_index = 0; fit_for_index < parFitFors.size(); ++fit_for_index )
        any_continuum_par_fixed |= !parFitFors[fit_for_index];

      if( !any_continuum_par_fixed )
      {
        const double prev_ref_energy = initial_continuum->referenceEnergy();
        const bool prev_ref_energy_valid = ((prev_ref_energy >= roiLowerEnergy) && (prev_ref_energy <= roiUpperEnergy));
        const double reference_energy = prev_ref_energy_valid ? prev_ref_energy : roiLowerEnergy;

        initial_continuum->calc_linear_continuum_eqn( dataH, reference_energy, roiLowerEnergy, roiUpperEnergy, 2, 2 );
      }
      initial_continuum->setType( offset_type );
    }
  }else
  {
    shared_ptr<PeakContinuum> initial_continuum = candidatepeak->continuum();
    initial_continuum->setRange( roiLowerEnergy, roiUpperEnergy );
    const double reference_energy = roiLowerEnergy;
    initial_continuum->calc_linear_continuum_eqn( dataH, reference_energy, roiLowerEnergy, roiUpperEnergy, 2, 2 );
    initial_continuum->setType( offset_type );
  }//if( coFitPeaks.size() )

  coFitPeaks.push_back( candidatepeak );
  std::sort( coFitPeaks.begin(), coFitPeaks.end(), &PeakDef::lessThanByMeanShrdPtr );


  // A chi2 trial fit: the peak-search acceptance tests it feeds (`check_highres_single_peak_fit(...)`
  //  and the others) compare modified-Neyman chi2 values.  The peak the search returns to a user is
  //  then refit by the default fit (see `searchForPeakFromUser(...)`).
  Wt::WFlags<PeakFitLM::PeakFitLMOptions> fit_options( PeakFitLM::NoSparseDataLikelihood );
  if( fitPrefs
     && (fitPrefs->m_fwhm_method == PeakFitDetPrefs::FwhmMethod::DetPlusRefine)
     && drf && drf->hasResolutionInfo() )
  {
    fit_options |= PeakFitLM::SmallFwhmRefinementOnly;
  }

  try
  {
    results = fit_peaks_in_roi_LM( coFitPeaks, dataH, det_type, fit_options, cancel_flag );
  }catch( std::exception &e )
  {
    results.clear();
  }
}//void fit_peak_for_user_click_LM(...)


void fit_peaks_LM( vector<shared_ptr<const PeakDef>> &results,
                  const vector<shared_ptr<const PeakDef>> input_peaks,
                  shared_ptr<const SpecUtils::Measurement> data,
                  const double stat_threshold,
                  const double hypothesis_threshold,
                  const Wt::WFlags<PeakFitLM::PeakFitLMOptions> fit_options,
                  const PeakFitUtils::CoarseResolutionType det_type ) throw()
{
  // Relax the significance test when the caller is refining an existing fit.  `test` is a
  //  bitwise AND, and the Medium/Small composites cover both their amplitude and FWHM bits, so
  //  these two tests catch all four refinement-only options.
  const bool is_refit = fit_options.test( PeakFitLM::PeakFitLMOptions::MediumRefinementOnly )
                        || fit_options.test( PeakFitLM::PeakFitLMOptions::SmallRefinementOnly );

  try
  {
    // Check all input peaks share a ROI
    for( size_t i = 1; i < input_peaks.size(); ++i )
    {
      if( input_peaks[i]->continuum() != input_peaks[0]->continuum() )
        throw runtime_error( "fit_peaks_LM: all input peaks must share ROI." );
    }

    results.clear();

    //We have to separate out non-gaussian peaks since they cant enter the
    //  fitting methods
    vector<shared_ptr<const PeakDef>> near_peaks, datadefined_peaks;

    shared_ptr<const SpecUtils::Measurement> ext_continuum;

    near_peaks.reserve( input_peaks.size() );

    for( const shared_ptr<const PeakDef> &p : input_peaks )
    {
      if( p->gausPeak() )
        near_peaks.push_back( p );
      else
        datadefined_peaks.push_back( p );

      if( !!p->continuum()->externalContinuum() )
        ext_continuum = p->continuum()->externalContinuum();
    }//for( const PeakDef &p : all_near_peaks )


    if( near_peaks.empty() )
      return;

    // Completely replace contents of `near_peaks` with new peaks, and new `PeakContinuum`
    //  so we dont affect the input peaks.
    local_unique_copy_continuum( near_peaks );

    bool by_likelihood = false;  //whether the ROI was fit by Poisson likelihood; its significance test then uses deviances
    results = fit_peaks_in_roi_imp( near_peaks, data, det_type, fit_options, nullptr, by_likelihood );

    // I'm pretty sure things have been sorted, but lets check
    assert( std::is_sorted(begin(results), end(results), &PeakDef::lessThanByMeanShrdPtr ) );

    //
    //set_chi2_dof( data, results, 0, near_peaks.size() );


    // A detection test, with the weights of the fit's own objective.
    vector<double> num_sigmas = (stat_threshold > 0.0)
         ? detection_significances( results, data, fit_options.test( PeakFitLMOptions::NoSparseDataLikelihood ) )
         : vector<double>( results.size(), 999.0 );

    for( size_t i = 1; i <= results.size(); ++i ) //Note weird convntion of index
    {
      const shared_ptr<const PeakDef> &peak = (results[i-1]);

      // Dont remove peaks whos amplitudes we arent fitting
      if( !peak->fitFor(PeakDef::GaussAmplitude) )
        continue;

      // Dont enforce a significance test if we are refitting the peak, and
      //  Sigma and Mean are fixed - the user probably knows what they
      //  are are doing.
      if( is_refit
         && !peak->fitFor(PeakDef::Sigma)
         && !peak->fitFor(PeakDef::Mean) )
      {
        continue;
      }

      const double num_sigma = num_sigmas[i-1];
      const bool is_sig = (stat_threshold <= 0.0) || (num_sigma >= stat_threshold);

      const double dummy_stat_thresh = 0.0;
      const bool significant = chi2_significance_test( *peak, dummy_stat_thresh, hypothesis_threshold, {}, data, by_likelihood );
      if( !is_sig || !significant )
      {
#if( PRINT_DEBUG_INFO_FOR_PEAK_SEARCH_FIT_LEVEL > 0 )
        DebugLog(cerr) << "\tPeak at mean=" << peak->mean()
        << "is being discarded for not being significant"
        << "\n";
#endif
        results.erase( results.begin() + --i );
        num_sigmas.erase( num_sigmas.begin() + i );
      }//if( !significant )
    }//for( size_t i = 1; i < fitpeaks.size(); ++i )

    bool removed_peak = false;
    for( size_t i = 1; i < results.size(); ++i ) //Note weird convention of index
    {
      const shared_ptr<const PeakDef> &this_peak = results[i-1];
      const shared_ptr<const PeakDef> &next_peak = results[i+1-1];

      // Dont remove peaks whos amplitudes we arent fitting
      if( !this_peak->fitFor(PeakDef::GaussAmplitude) )
        continue;

      const double min_sigma = min( this_peak->sigma(), next_peak->sigma() );
      const double mean_diff = next_peak->mean() - this_peak->mean();

      //In order to remove a gaussian, the peaks must both be within a sigma
      //  of eachother.  Note that this proccess doesnt care about the widths
      //  of the gaussians because we are assuming that the width of the gaussian
      //  should only be dependant on energy, so should only have one width of
      //  gaussian for a given energy
      if( (mean_diff/min_sigma) < 1.0 ) //XXX 1.0 chosen arbitrarily, and not checked
      {
#if( PRINT_DEBUG_INFO_FOR_PEAK_SEARCH_FIT_LEVEL > 0 )
        DebugLog(cerr) << "Removing duplicate peak at x=" << this_peak->mean() << " sigma="
        << this_peak->sigma() << " in favor of mean=" << next_peak->mean()
        << " sigma=" << next_peak->sigma() << "\n";
#endif

        removed_peak = true;

        //Delete the peak with the worst chi2
        if( this_peak->chi2dof() > next_peak->chi2dof() )
          results.erase( begin(results) + i - 1 );
        else
          results.erase( begin(results) + i );

        i = i - 1; //incase we have multiple close peaks in a row
      }//if( (mean_diff/min_sigma) < 1.0 ) / else
    }//for( size_t i = 1; i < fitpeaks.size(); ++i )

    if( removed_peak )
      results = fit_peaks_in_roi_LM( results, data, det_type, fit_options );

    if( datadefined_peaks.size() )
    {
      // The ROI has a new continuum; the region peaks stay in the ROI, and their area is what is above its continuum
      if( !results.empty() )
      {
        const shared_ptr<PeakContinuum> continuum = PeakDef( *results.front() ).continuum();
        for( shared_ptr<const PeakDef> &p : datadefined_peaks )
        {
          const shared_ptr<PeakDef> region_peak = make_shared<PeakDef>( *p );
          region_peak->setContinuum( continuum );
          region_peak->setAreaFromData( data );
          p = region_peak;
        }
      }//if( !results.empty() )

      results.insert( end(results), begin(datadefined_peaks), end(datadefined_peaks) );
      std::sort( begin(results), end(results), &PeakDef::lessThanByMeanShrdPtr );
    }

    return;
  }catch( std::exception &e )
  {
#if( PRINT_VERBOSE_PEAK_FIT_LM_INFO || !defined(NDEBUG) )
    cerr << "fit_peaks_LM: caught exception '" << e.what() << "'" << endl;
#endif
    results.clear();
    return;
  }//try / catch


  //We will only reach here if there was no exception, so since never expect
  //  this to actually happen, just assign the results to be same as the input
  assert( 0 );
  results = input_peaks;
}//vector<PeakDef> fit_peaks_LM(...);


vector<shared_ptr<const PeakDef>> fit_peaks_in_range_LM( const double x0, const double x1,
                                      const double ncausalitysigma,
                                      const double stat_threshold,
                                      const double hypothesis_threshold,
                                      const std::vector<std::shared_ptr<const PeakDef>> input_peaks,
                                      const std::shared_ptr<const SpecUtils::Measurement> data,
                                      const Wt::WFlags<PeakFitLM::PeakFitLMOptions> fit_options,
                                      const PeakFitUtils::CoarseResolutionType det_type )
{
  if( !data || (x1 < x0) )
    return input_peaks;

  vector<shared_ptr<const PeakDef>> all_peaks = input_peaks;
  std::sort( begin(all_peaks), end(all_peaks), &PeakDef::lessThanByMeanShrdPtr );

  const vector<shared_ptr<const PeakDef>> peaks_in_range = peaksInRange( x0, x1, ncausalitysigma, all_peaks );
  vector<shared_ptr<const PeakDef>> peaks_not_in_range = all_peaks;

  peaks_not_in_range.erase( std::remove_if( begin(peaks_not_in_range), end(peaks_not_in_range),
    [&peaks_in_range]( const shared_ptr<const PeakDef> &p ) -> bool {
      // Return false if the peak is in the energy range of interest
      return std::find(begin(peaks_in_range), end(peaks_in_range), p) != end(peaks_in_range);
    } ),
    end(peaks_not_in_range) );

  assert( (peaks_not_in_range.size() + peaks_in_range.size()) == input_peaks.size() );


  // The returned pointers all point to the original peaks.
  const vector<vector<shared_ptr<const PeakDef>>> seperated_peaks
                                          = causilyDisconnectedPeaks( ncausalitysigma, false, peaks_in_range );

  assert( ([seperated_peaks](){ size_t i = 0; for(auto &p:seperated_peaks) i += p.size(); return i; })() == peaks_in_range.size() );

  //Fit each of the ranges
  vector<vector<shared_ptr<const PeakDef>>> fit_peak_ranges( seperated_peaks.size() );
  SpecUtilsAsync::ThreadPool threadpool;
  for( size_t peakn = 0; peakn < seperated_peaks.size(); ++peakn )
  {
    threadpool.post( [&fit_peak_ranges, &seperated_peaks, data, stat_threshold,
                      hypothesis_threshold, fit_options, det_type, peakn](){
      fit_peaks_LM( fit_peak_ranges[peakn], seperated_peaks[peakn],
                    data, stat_threshold, hypothesis_threshold, fit_options, det_type );
    } );
  }//for( size_t peakn = 0; peakn < seperated_peaks.size(); ++peakn )
  threadpool.join();

  vector<shared_ptr<const PeakDef>> results = peaks_not_in_range;

  //put the fit peaks back into 'input_peaks' so we can return all the peaks
  //  passed in, not just ones in X range of interest
  for( size_t peakn = 0; peakn < fit_peak_ranges.size(); ++peakn )
  {
    const vector<shared_ptr<const PeakDef>> &fit_peaks = fit_peak_ranges[peakn];
    results.insert( end(results), begin(fit_peaks), end(fit_peaks) );
  }//for( size_t peakn = 0; peakn < fit_peak_ranges.size(); ++peakn )

  std::sort( begin(results), end(results), &PeakDef::lessThanByMeanShrdPtr );

  //Now make sure peaks from two previously causally disconnected regions
  //  didn't migrate towards each other, causing the regions to become
  //  causally connected now
  bool migration = false;
  for( size_t peakn = 1; peakn < fit_peak_ranges.size(); ++peakn )
  {
    if( fit_peak_ranges[peakn-1].empty() || fit_peak_ranges[peakn].empty() )
      continue;

    const shared_ptr<const PeakDef> &last_peak = fit_peak_ranges[peakn-1].back();
    const shared_ptr<const PeakDef> &this_peak = fit_peak_ranges[peakn][0];
    migration |= PeakDef::causilyConnected( *last_peak, *this_peak, ncausalitysigma, false );
  }//for( size_t peakn = 0; peakn < seperated_peaks.size(); ++peakn )

  if( migration )
  {
#if( PRINT_VERBOSE_PEAK_FIT_LM_INFO )
    cerr << "fitPeaksInRange(...)\n\tWarning: Migration happened!" << endl;
#endif

    return fit_peaks_in_range_LM( x0, x1, ncausalitysigma,
                           stat_threshold, hypothesis_threshold,
                                 results, data, fit_options, det_type );
  }//if( migration )

  //  cout << "Fit took: " << timer.format() << endl;

  return results;
}//vector<shared_ptr<const PeakDef>> fit_peaks_in_range_LM(...)

/** The statistic a fit of `peaks` (which must share one continuum) minimized, over channels
 [lower_channel, upper_channel]: the Poisson deviance if the ROI was fit by likelihood, otherwise the
 chi2 of `chi2_for_region(...)`.
 */
static double roi_fit_statistic( const vector<shared_ptr<const PeakDef>> &peaks,
                                 const shared_ptr<const SpecUtils::Measurement> &data,
                                 const int lower_channel, const int upper_channel,
                                 const bool by_likelihood )
{
  if( !by_likelihood || peaks.empty() || (upper_channel < lower_channel) )
    return chi2_for_region( peaks, data, lower_channel, upper_channel );

  const size_t ch0 = static_cast<size_t>( lower_channel );
  const size_t nchan = static_cast<size_t>( upper_channel - lower_channel ) + 1;
  const vector<float> &counts = *data->gamma_counts();
  const vector<double> model = roi_model_counts( peaks, data, ch0, nchan );

  double deviance = 0.0;
  for( size_t i = 0; i < nchan; ++i )
  {
    const double n = std::max( 0.0, static_cast<double>( counts[ch0 + i] ) );
    deviance += PeakFitLMObjective::poisson_deviance_term( n, std::max( model[i], 1.0E-12 ) );
  }

  return deviance;
}//roi_fit_statistic(...)


double roi_fit_statistic( const std::vector<std::shared_ptr<const PeakDef>> &roi_peaks,
                          const std::shared_ptr<const SpecUtils::Measurement> &data,
                          const bool by_likelihood )
{
  if( roi_peaks.empty() || !roi_peaks.front() || !roi_peaks.front()->continuum() || !data )
    return 0.0;

  const shared_ptr<const PeakContinuum> &cont = roi_peaks.front()->continuum();
  const int lower_channel = static_cast<int>( data->find_gamma_channel( cont->lowerEnergy() ) );
  const int upper_channel = static_cast<int>( data->find_gamma_channel( cont->upperEnergy() ) );

  return roi_fit_statistic( roi_peaks, data, lower_channel, upper_channel, by_likelihood );
}//roi_fit_statistic(...)


bool is_sparse_roi( const std::vector<std::shared_ptr<const PeakDef>> &peaks,
                    const std::shared_ptr<const SpecUtils::Measurement> &data )
{
  if( peaks.empty() || !peaks.front() || !data || !data->gamma_counts()
      || (sparse_data_statistic( peaks, data ) <= sm_sparse_data_likelihood_threshold) )
    return false;

  // As `effective_options(...)`: no likelihood for data with a negative channel.
  const vector<float> &counts = *data->gamma_counts();
  return std::none_of( begin(counts), end(counts), []( const float c ){ return c < 0.0f; } );
}//is_sparse_roi(...)


double peak_detection_significance( const PeakDef &peak,
                                    const std::vector<std::shared_ptr<const PeakDef>> &roi_peaks,
                                    const std::shared_ptr<const SpecUtils::Measurement> &data,
                                    const bool chi2_weights )
{
  const double amp_uncert = peak.amplitudeUncert();
  const double fallback = (amp_uncert > 0.0) ? (peak.peakArea() / amp_uncert) : 0.0;

  const shared_ptr<const PeakContinuum> cont = peak.continuum();
  if( !peak.gausPeak() || !peak.fitFor( PeakDef::GaussAmplitude ) || !cont || !data
      || !data->channel_energies() || !data->gamma_counts()
      || (cont->type() == PeakContinuum::OffsetType::External) )
    return fallback;

  // `peak` first, then the other peaks of its ROI; the linear solve needs one skew for all fit peaks.
  vector<shared_ptr<const PeakDef>> peaks{ make_shared<const PeakDef>( peak ) };
  vector<PeakDef> fixed_amp_peaks;
  vector<double> means{ peak.mean() }, sigmas{ peak.sigma() };
  const size_t num_skew = PeakDef::num_skew_parameters( peak.skewType() );
  vector<double> skew_pars( num_skew );
  for( size_t i = 0; i < num_skew; ++i )
    skew_pars[i] = peak.coefficient( static_cast<PeakDef::CoefficientType>( PeakDef::SkewPar0 + i ) );

  for( const shared_ptr<const PeakDef> &p : roi_peaks )
  {
    if( !p || (p.get() == &peak) || (p->continuum() != cont) )
      continue;
    if( !p->gausPeak() )
      return fallback;
    peaks.push_back( p );
    if( !p->fitFor( PeakDef::GaussAmplitude ) )
    {
      fixed_amp_peaks.push_back( *p );
      continue;
    }
    if( p->skewType() != peak.skewType() )
      return fallback;
    for( size_t i = 0; i < num_skew; ++i )
    {
      if( p->coefficient( static_cast<PeakDef::CoefficientType>( PeakDef::SkewPar0 + i ) ) != skew_pars[i] )
        return fallback;
    }
    means.push_back( p->mean() );
    sigmas.push_back( p->sigma() );
  }//for( const shared_ptr<const PeakDef> &p : roi_peaks )

  const size_t ch0 = data->find_gamma_channel( static_cast<float>( cont->lowerEnergy() ) );
  const size_t ch1 = data->find_gamma_channel( static_cast<float>( cont->upperEnergy() ) );
  if( ch1 < ch0 )
    return fallback;
  const size_t nchannel = ch1 - ch0 + 1;
  const float * const energies = data->channel_energies()->data() + ch0;
  const float * const counts = data->gamma_counts()->data() + ch0;

  // A CDF-step continuum's step coefficients are its trailing parameters; held, like the shapes.
  const PeakContinuum::OffsetType cont_type = cont->type();
  const size_t num_linear = PeakContinuum::num_linear_fit_pars( cont_type );
  const vector<double> &cont_pars = cont->parameters();
  const double * const step_coeffs = PeakContinuum::num_cdf_step_pars( cont_type )
                                     ? (cont_pars.data() + num_linear) : nullptr;
  if( step_coeffs && (cont_pars.size() < PeakContinuum::num_parameters( cont_type )) )
    return fallback;

  // The solve below re-fits every continuum coefficient; a peak whose fit held one is judged by its own σ.
  const vector<bool> cont_fit_for = cont->fitForParameter();
  for( size_t i = 0; i < std::min( num_linear, cont_fit_for.size() ); ++i )
  {
    if( !cont_fit_for[i] )
      return fallback;
  }

  try
  {
    vector<double> amplitudes, cont_coeffs, amp_uncerts, cont_uncerts;
    if( !chi2_weights && is_sparse_roi( peaks, data ) )
    {
      // Fisher weights of the likelihood fit: the fitted model, floored as the IRLS fit floors it.
      vector<double> variances = roi_model_counts( peaks, data, ch0, nchannel );
      double data_area = 0.0;
      for( size_t i = 0; i < nchannel; ++i )
        data_area += std::max( 0.0f, counts[i] );
      const double min_variance = sm_irls_min_variance_frac * std::max( 1.0, data_area / nchannel );
      for( double &v : variances )
        v = (v >= min_variance) ? v : min_variance;  //also catches NaN

      PeakFitLMObjective::fit_amp_and_offset_weighted<PeakDef,double>( energies, counts, variances.data(),
                       nullptr, nchannel, cont_type, step_coeffs, cont->referenceEnergy(), means, sigmas,
                       fixed_amp_peaks, peak.skewType(), skew_pars.data(), amplitudes, cont_coeffs,
                       amp_uncerts, cont_uncerts, nullptr );
    }else
    {
      PeakFit::fit_amp_and_offset_imp<PeakDef,double>( energies, counts, nullptr, nchannel, cont_type,
                       step_coeffs, cont->referenceEnergy(), means, sigmas, fixed_amp_peaks,
                       peak.skewType(), skew_pars.data(), amplitudes, cont_coeffs, amp_uncerts,
                       cont_uncerts, nullptr );
    }

    if( amp_uncerts.empty() || !(amp_uncerts[0] > 0.0) || IsNan(amp_uncerts[0]) || IsInf(amp_uncerts[0]) )
      return fallback;
    return peak.amplitude() / amp_uncerts[0];
  }catch( std::exception & )
  {
    return fallback;
  }
}//peak_detection_significance(...)




std::vector<std::shared_ptr<const PeakDef>> refitPeaksThatShareROI_LM(
                                   const std::shared_ptr<const SpecUtils::Measurement> &data,
                                   const std::shared_ptr<const DetectorPeakResponse> &detector,
                                   const std::vector<std::shared_ptr<const PeakDef>> &inpeaks,
                                   const PeakFitUtils::CoarseResolutionType det_type,
                                   const Wt::WFlags<PeakFitLM::PeakFitLMOptions> fit_options,
                                   const double max_worse_fraction )
{
  vector<shared_ptr<const PeakDef>> answer;

  try
  {
    if( inpeaks.empty() )
      return answer;

    std::shared_ptr<const PeakContinuum> origCont = inpeaks[0]->continuum();

    for( const shared_ptr<const PeakDef> &p : inpeaks )
      if( origCont != p->continuum() )
        throw runtime_error( "refitPeaksThatShareROI_LM: all input peaks must share a ROI" );

    bool by_likelihood = false;
    answer = fit_peaks_in_roi_imp( inpeaks, data, det_type, fit_options, nullptr, by_likelihood );


    //now we need to go through and make sure the peaks we're adding are both
    //  significant, and improve the chi2/dof from before the fit.
    const double lx = origCont->lowerEnergy();
    const double ux = origCont->upperEnergy();
    const int lower_channel = static_cast<int>( data->find_gamma_channel( lx ) );
    const int upper_channel = static_cast<int>( data->find_gamma_channel( ux ) );
    const int nbin = (upper_channel > lower_channel) ? (upper_channel - lower_channel) : 1;

    // Judge the fit by the statistic it minimized; a likelihood fit generally has a slightly worse
    //  chi2 than the chi2 fit it may be refining.
    const double pre_stat = roi_fit_statistic( inpeaks, data, lower_channel, upper_channel, by_likelihood ) / nbin;
    const double post_stat = roi_fit_statistic( answer, data, lower_channel, upper_channel, by_likelihood ) / nbin;
    const double tolerance = (by_likelihood ? (sm_refit_deviance_tolerance / nbin) : 0.0)
                             + max_worse_fraction*pre_stat;


    if( (pre_stat + tolerance) < post_stat )
    {
      answer.clear();

      if( true )
      {
        const double ncausalitysigma = 0.0;
        const double stat_threshold  = 0.0;
        const double hypothesis_threshold = 0.0;

        // The caller's choice of fit statistic, and of allowing negative amplitudes, holds for this
        //  refit too.
        Wt::WFlags<PeakFitLM::PeakFitLMOptions> refit_options
                                        = PeakFitLM::PeakFitLMOptions::MediumRefinementOnly;
        for( const PeakFitLMOptions opt : { PeakFitLMOptions::NoSparseDataLikelihood,
                                            PeakFitLMOptions::ForcePoissonLikelihood,
                                            PeakFitLMOptions::AllowNegativeAmplitudes } )
        {
          if( fit_options.test( opt ) )
            refit_options |= opt;
        }
        const vector<shared_ptr<const PeakDef>> refit_peaks
                     = fit_peaks_in_range_LM( lx, ux, ncausalitysigma, stat_threshold, hypothesis_threshold,
                                             inpeaks, data, refit_options, det_type );


        if( refit_peaks.size() == inpeaks.size() )
        {
          const double refit_stat = roi_fit_statistic( refit_peaks, data, lower_channel,
                                                       upper_channel, by_likelihood ) / nbin;
          if( refit_stat <= (pre_stat + tolerance) )
            answer = refit_peaks;
        }//if( output_peak.size() == inpeaks.size() )
      }

      if( answer.empty() )
        return answer;
    }//if( (pre_stat + tolerance) < post_stat )


    for( const shared_ptr<const PeakDef> &peak : answer )
    {
      const double mean = peak->mean();
      const double sigma = peak->sigma();
      const double data_counts = SpecUtils::gamma_integral( data, mean-0.5*sigma, mean+0.5*sigma );
      const double area = peak->gauss_integral( mean-0.5*sigma, mean+0.5*sigma );

      if( area < 5.0 || area < sqrt(data_counts) )
      {
        answer.clear();
        break;
      }//if( area < 5.0 || area < sqrt(data) )

      if( answer.size() == 1 )
      {
        static int ntimes = 0;
        if( ntimes++ < 3 )
          cerr << "refitPeaksThatShareROI_LM: Should perform some additional chi2 checks for the "
          "case answer.first.size() == 1" << endl;
      }//if( answer.first.size() == 1 )
    }//for( const PeakDefShrdPtr peak : answer.first )

  }catch( std::exception & )
  {
    answer.clear();
    cerr << "refitPeaksThatShareROI_LM: failed to find a better fit" << endl;
  }

  return answer;
}//refitPeaksThatShareROI_LM(...)


/** True when consecutive reweighted (IRLS) passes agree closely enough to stop: every peak's area
 moved by less than 1% of its uncertainty, and its mean and width by less than 0.1% of its width.
 */
static bool irls_pass_converged( const vector<PeakDef> &prev, const vector<PeakDef> &current )
{
  if( prev.size() != current.size() )
    return false;

  for( size_t i = 0; i < current.size(); ++i )
  {
    const PeakDef &a = prev[i], &b = current[i];
    const double sigma = std::max( b.sigma(), 1.0E-9 );
    const double area_tol = 0.01 * std::max( b.amplitudeUncert(), 1.0E-6*fabs(b.amplitude()) );
    if( !(fabs(a.amplitude() - b.amplitude()) <= area_tol)
       || !(fabs(a.mean() - b.mean()) <= 1.0E-3*sigma)
       || !(fabs(a.sigma() - b.sigma()) <= 1.0E-3*sigma) )
      return false;
  }

  return true;
}//irls_pass_converged(...)


/** The Ceres cost function for a `PeakFitDiffCostFunction`: its residuals, and their Jacobian by
 automatic differentiation - as `ceres::DynamicAutoDiffCostFunction` would give - except that only
 the parameters being fit are differentiated (a Jacobian takes a model evaluation for every eight of
 them), and that it remembers the last point it computed a Jacobian at.

 With bounds, Ceres runs a line search along every step, which evaluates the cost and gradient where
 the step ends; when it takes the step, Ceres then asks for the cost there, and for the Jacobian
 there, again.  Answering those from memory leaves one model evaluation per step, of the three, with
 the same values to round-off (a remembered cost comes from the `ceres::Jet` evaluation).

 Ceres handles bounds by projecting each step back into them, so a fit with a parameter pressed
 against a bound often stops short of the minimum on it.  Holding such a parameter for the step (as
 an active-set method would) was tried (2026-11), from the start and as a polish of the finished fit:
 it halves the time, or lowers chi2 by more than one in ~5% of GADRAS-simulated fits - but those fits
 then end further from the true areas, means and widths (they are mostly peaks the shape does not
 describe, e.g., tailed CZT peaks, where stopping short keeps them near their start), so it is not
 done.
 */
class PeakFitCostFunction : public ceres::CostFunction
{
public:
  PeakFitCostFunction( const PeakFitDiffCostFunction &functor,
                       const PeakFitDiffCostFunction::ProblemSetup &setup )
  : m_functor( functor )
  {
    const size_t num_pars = setup.m_parameters.size();
    set_num_residuals( static_cast<int>( functor.number_residuals() ) );
    mutable_parameter_block_sizes()->push_back( static_cast<int>( num_pars ) );

    const vector<int> &constants = setup.m_constant_parameters;
    for( size_t i = 0; i < num_pars; ++i )
    {
      if( std::find( begin(constants), end(constants), static_cast<int>(i) ) == end(constants) )
        m_free_pars.push_back( i );
    }
  }//PeakFitCostFunction constructor


  /** Must be called when anything the model is computed from, other than the parameters, changes -
   e.g., the functor's channel variances between IRLS passes.
   */
  void forget_last_point()
  {
    m_last_pars.clear();
  }


  bool Evaluate( double const * const * parameters, double *residuals, double **jacobians ) const override
  {
    const size_t num_pars = static_cast<size_t>( parameter_block_sizes()[0] );
    const size_t num_resid = static_cast<size_t>( num_residuals() );
    const double * const pars = parameters[0];
    const bool want_jacobian = (jacobians && jacobians[0]);

    if( (m_last_pars.size() == num_pars) && std::equal( begin(m_last_pars), end(m_last_pars), pars ) )
    {
      std::copy( begin(m_last_residuals), end(m_last_residuals), residuals );
      if( want_jacobian )
        std::copy( begin(m_last_jacobian), end(m_last_jacobian), jacobians[0] );
      return true;
    }

    if( !want_jacobian )
      return m_functor( parameters, residuals );

    using Jet8 = ceres::Jet<double,8>;
    const size_t num_free = m_free_pars.size();
    double * const jacobian = jacobians[0];   //row-major, num_resid x num_pars

    std::fill( jacobian, jacobian + num_resid*num_pars, 0.0 );

    vector<Jet8> &jet_pars = m_jet_pars, &jet_residuals = m_jet_residuals;
    jet_pars.resize( num_pars );
    jet_residuals.resize( num_resid );
    const Jet8 * const jet_pars_ptr = jet_pars.data();

    // Differentiate with respect to up to eight of the free parameters at a time
    for( size_t first = 0; (first < num_free) || (first == 0); first += 8 )
    {
      const size_t last = (std::min)( first + 8, num_free );

      for( size_t i = 0; i < num_pars; ++i )
        jet_pars[i] = Jet8( pars[i] );
      for( size_t j = first; j < last; ++j )
        jet_pars[m_free_pars[j]].v[j - first] = 1.0;

      if( !m_functor( &jet_pars_ptr, jet_residuals.data() ) )
        return false;

      for( size_t row = 0; row < num_resid; ++row )
      {
        for( size_t j = first; j < last; ++j )
          jacobian[row*num_pars + m_free_pars[j]] = jet_residuals[row].v[j - first];
      }
    }//for( the free parameters, eight at a time )

    for( size_t row = 0; row < num_resid; ++row )
      residuals[row] = jet_residuals[row].a;

    m_last_pars.assign( pars, pars + num_pars );
    m_last_residuals.assign( residuals, residuals + num_resid );
    m_last_jacobian.assign( jacobian, jacobian + num_resid*num_pars );

    return true;
  }//Evaluate(...)

private:
  const PeakFitDiffCostFunction &m_functor;

  /** Indexes of the parameters not held constant. */
  vector<size_t> m_free_pars;

  /** The last point a Jacobian was computed at (empty if none, or forgotten), and the residuals and
   Jacobian there.  Ceres evaluates this from one thread (`Solver::Options::num_threads` is 1).
   */
  mutable vector<double> m_last_pars, m_last_residuals, m_last_jacobian;

  /** Working memory of `Evaluate(...)`, kept between calls. */
  mutable vector<ceres::Jet<double,8>> m_jet_pars, m_jet_residuals;
};//class PeakFitCostFunction


/** The Ceres side of a joint fit of several ROIs (`fit_peaks_in_spectra_LM(...)`): a parameter block
 holding the free values of the shared skew (if any are fit), and one holding each ROI's free values -
 so each ROI is a residual block that depends only on its own block and the skew, the Jacobian is
 block sparse, and Ceres' Schur-complement solver takes a step in time linear in the number of ROIs
 (the single parameter block of `PeakFitCostFunction` makes each Jacobian ceil(P/8) evaluations of
 every ROI, and a dense QR of the whole problem).  Held parameters are in no block (no
 `ceres::SubsetManifold`, whose Jacobian Ceres multiplies by naively).  The layout of the whole
 parameter vector (`PeakFitDiffCostFunction::ProblemSetup`) is unchanged; these blocks are scattered
 into it, and gathered from it.

 As an evaluation callback, it evaluates every ROI before Ceres asks the residual blocks for their
 values - on the functor's thread pool when it has one - and each ROI's `RoiBlockCostFunction` then
 copies out its own; Ceres' sums stay on one thread, so a fit is repeatable.  It remembers the last
 point evaluated, as `PeakFitCostFunction` does.
 */
class JointFitBlocks : public ceres::EvaluationCallback
{
public:
  JointFitBlocks( const PeakFitDiffCostFunction &functor, const PeakFitDiffCostFunction::ProblemSetup &setup )
    : m_functor( functor ),
      m_held_values( setup.m_parameters ),
      m_skew_size( functor.skew_parameter_count() )
  {
    const size_t npar = setup.m_parameters.size();
    vector<bool> is_free( npar, true );
    for( const int index : setup.m_constant_parameters )
    {
      if( (index >= 0) && (static_cast<size_t>(index) < npar) )
        is_free[static_cast<size_t>(index)] = false;
    }

    for( size_t k = 0; k < m_skew_size; ++k )
    {
      if( is_free[k] )
        m_skew_free.push_back( k );
    }

    const size_t nrois = functor.m_rois.size();
    m_roi_offset.resize( nrois );
    m_roi_size.resize( nrois );
    m_roi_free.resize( nrois );
    m_num_residuals.resize( nrois );
    size_t offset = m_skew_size;
    for( size_t r = 0; r < nrois; ++r )
    {
      m_roi_offset[r] = offset;
      m_roi_size[r] = functor.roi_parameter_count( functor.m_rois[r] );
      for( size_t k = offset; k < (offset + m_roi_size[r]); ++k )
      {
        if( is_free[k] )
          m_roi_free[r].push_back( k );
      }
      offset += m_roi_size[r];
      m_num_residuals[r] = functor.roi_residual_count( functor.m_rois[r] );
    }//for( size_t r = 0; r < nrois; ++r )

    if( offset != npar )
      throw std::logic_error( "JointFitBlocks: parameter layout mismatch" );

    m_skew_values.resize( m_skew_free.size() );
    m_roi_values.resize( nrois );
    for( size_t r = 0; r < nrois; ++r )
      m_roi_values[r].resize( m_roi_free[r].size() );
    set_values( setup.m_parameters );

    m_ok.assign( nrois, 0 );
    m_residuals.resize( nrois );
    m_jac_skew.resize( nrois );
    m_jac_roi.resize( nrois );
    for( size_t r = 0; r < nrois; ++r )
    {
      m_residuals[r].resize( m_num_residuals[r] );
      m_jac_skew[r].resize( m_num_residuals[r] * m_skew_free.size() );
      m_jac_roi[r].resize( m_num_residuals[r] * m_roi_free[r].size() );
    }
  }//JointFitBlocks constructor


  size_t num_rois() const { return m_roi_free.size(); }
  size_t num_skew_free() const { return m_skew_free.size(); }
  size_t num_roi_free( const size_t roi ) const { return m_roi_free[roi].size(); }
  size_t num_residuals( const size_t roi ) const { return m_num_residuals[roi]; }

  /** Whether a ROI's residuals depend on any parameter being fit; one that does not adds only a
   constant to the cost, so is not part of the Ceres problem. */
  bool roi_in_problem( const size_t roi ) const { return !m_skew_free.empty() || !m_roi_free[roi].empty(); }

  /** Whole-vector indices of the free shared-skew parameters, and of a ROI's free parameters. */
  const vector<size_t> &skew_free() const { return m_skew_free; }
  const vector<size_t> &roi_free( const size_t roi ) const { return m_roi_free[roi]; }

  /** The Ceres parameter blocks: null when there is nothing free in them. */
  double *skew_block() { return m_skew_values.empty() ? nullptr : m_skew_values.data(); }
  double *roi_block( const size_t roi ) { return m_roi_values[roi].empty() ? nullptr : m_roi_values[roi].data(); }

  /** Sets the blocks from the whole parameter vector (only the free values are read). */
  void set_values( const vector<double> &pars )
  {
    for( size_t k = 0; k < m_skew_free.size(); ++k )
      m_skew_values[k] = pars[m_skew_free[k]];
    for( size_t r = 0; r < m_roi_free.size(); ++r )
      for( size_t k = 0; k < m_roi_free[r].size(); ++k )
        m_roi_values[r][k] = pars[m_roi_free[r][k]];
  }//set_values(...)

  /** Writes the blocks' values into the whole parameter vector (only the free values are written). */
  void get_values( vector<double> &pars ) const
  {
    for( size_t k = 0; k < m_skew_free.size(); ++k )
      pars[m_skew_free[k]] = m_skew_values[k];
    for( size_t r = 0; r < m_roi_free.size(); ++r )
      for( size_t k = 0; k < m_roi_free[r].size(); ++k )
        pars[m_roi_free[r][k]] = m_roi_values[r][k];
  }//get_values(...)


  /** Must be called when anything the model is computed from, other than the parameters, changes -
   e.g., the functor's channel variances between IRLS passes. */
  void forget_last_point()
  {
    m_have_point = false;
  }


  void PrepareForEvaluation( const bool evaluate_jacobians, const bool new_evaluation_point ) override
  {
    (void)new_evaluation_point;  //the values are compared instead
    evaluate_all( evaluate_jacobians );
  }


  /** Evaluates every ROI in the problem at the blocks' current values (unless they were last evaluated
   there, with Jacobians if wanted), on the functor's thread pool if it has one. */
  void evaluate_all( const bool evaluate_jacobians )
  {
    if( m_have_point && (m_have_jacobians || !evaluate_jacobians)
       && (m_eval_skew_values == m_skew_values) && (m_eval_roi_values == m_roi_values) )
      return;

    // The shared skew block, with its held values
    vector<double> skew_block( begin(m_held_values), begin(m_held_values) + m_skew_size );
    for( size_t k = 0; k < m_skew_free.size(); ++k )
      skew_block[m_skew_free[k]] = m_skew_values[k];

    // (never throws: Ceres cannot be told, and a pool thread must always get to set its promise)
    const auto evaluate_one = [&, this]( const size_t r ) noexcept {
      if( !roi_in_problem( r ) )
        return;

      try
      {
        vector<double> roi_block( begin(m_held_values) + m_roi_offset[r],
                                  begin(m_held_values) + m_roi_offset[r] + m_roi_size[r] );
        for( size_t k = 0; k < m_roi_free[r].size(); ++k )
          roi_block[m_roi_free[r][k] - m_roi_offset[r]] = m_roi_values[r][k];

        m_ok[r] = evaluate_roi( r, skew_block.data(), roi_block.data(), m_residuals[r].data(),
                                evaluate_jacobians, m_jac_skew[r].data(), m_jac_roi[r].data() ) ? 1 : 0;
      }catch( ... )
      {
        m_ok[r] = 0;
      }
    };//evaluate_one

    const size_t nrois = num_rois();
#if( PEAK_FIT_LM_PARALLEL_ROIS )
    if( m_functor.m_thread_pool && (nrois > 2) )
    {
      // Each ROI writes only its own buffers; a promise per ROI is the safe way to wait on them all.
      vector<std::promise<void>> promises( nrois );
      for( size_t r = 0; r < nrois; ++r )
      {
        boost::asio::post( *m_functor.m_thread_pool, [&evaluate_one, &promises, r](){
          evaluate_one( r );
          promises[r].set_value();
        } );
      }

      for( size_t r = 0; r < nrois; ++r )
        promises[r].get_future().wait();
    }else
#endif
    {
      for( size_t r = 0; r < nrois; ++r )
        evaluate_one( r );
    }

    m_have_point = true;
    m_have_jacobians = evaluate_jacobians;
    m_eval_skew_values = m_skew_values;
    m_eval_roi_values = m_roi_values;

    if( evaluate_jacobians )
    {
      size_t max_passes = 1;
      for( size_t r = 0; r < nrois; ++r )
        max_passes = (std::max)( max_passes, (m_skew_free.size() + m_roi_free[r].size() + 7) / 8 );
      tl_fit_objective_diagnostics.num_jet_evals += max_passes;
    }else
    {
      tl_fit_objective_diagnostics.num_double_evals += 1;
    }
  }//evaluate_all(...)


  /** For `RoiBlockCostFunction`: copies out a ROI's residuals, and the Jacobians asked for, from the
   last evaluation.  Returns false if the ROI could not be evaluated there. */
  bool copy_evaluation( const size_t roi, double const * const * parameters, double *residuals,
                        double **jacobians ) const
  {
    if( !m_have_point || !m_ok[roi] )
      return false;

#if( PERFORM_DEVELOPER_CHECKS )
    {// Ceres evaluates at the values it handed this callback
      size_t block = 0;
      if( !m_skew_free.empty() )
      {
        for( size_t k = 0; k < m_skew_free.size(); ++k )
          assert( parameters[block][k] == m_eval_skew_values[k] );
        block += 1;
      }
      for( size_t k = 0; k < m_roi_free[roi].size(); ++k )
        assert( parameters[block][k] == m_eval_roi_values[roi][k] );
    }
#else
    (void)parameters;
#endif

    std::copy( begin(m_residuals[roi]), end(m_residuals[roi]), residuals );
    if( !jacobians )
      return true;

    size_t block = 0;
    if( !m_skew_free.empty() )
    {
      if( jacobians[block] )
      {
        if( !m_have_jacobians )
          return false;
        std::copy( begin(m_jac_skew[roi]), end(m_jac_skew[roi]), jacobians[block] );
      }
      block += 1;
    }

    if( !m_roi_free[roi].empty() && jacobians[block] )
    {
      if( !m_have_jacobians )
        return false;
      std::copy( begin(m_jac_roi[roi]), end(m_jac_roi[roi]), jacobians[block] );
    }

    return true;
  }//copy_evaluation(...)


  /** A ROI's residuals at the given parameter blocks (in the order its cost function has them:
   the skew block if any skew is free, then the ROI's block if it has anything free) - for numerical
   differentiation. */
  bool evaluate_roi_at( const size_t roi, double const * const * parameters, double *residuals ) const
  {
    vector<double> skew_block( begin(m_held_values), begin(m_held_values) + m_skew_size );
    vector<double> roi_block( begin(m_held_values) + m_roi_offset[roi],
                              begin(m_held_values) + m_roi_offset[roi] + m_roi_size[roi] );
    size_t block = 0;
    if( !m_skew_free.empty() )
    {
      for( size_t k = 0; k < m_skew_free.size(); ++k )
        skew_block[m_skew_free[k]] = parameters[block][k];
      block += 1;
    }
    for( size_t k = 0; k < m_roi_free[roi].size(); ++k )
      roi_block[m_roi_free[roi][k] - m_roi_offset[roi]] = parameters[block][k];

    return evaluate_roi( roi, skew_block.data(), roi_block.data(), residuals, false, nullptr, nullptr );
  }//evaluate_roi_at(...)


  /** The Jacobian of a ROI's residuals with respect to the free skew parameters (row major,
   `num_residuals(roi)` x `num_skew_free()`), and to its own (`num_residuals(roi)` x
   `num_roi_free(roi)`), from the last evaluation with Jacobians. */
  const vector<double> &skew_jacobian( const size_t roi ) const { return m_jac_skew[roi]; }
  const vector<double> &roi_jacobian( const size_t roi ) const { return m_jac_roi[roi]; }
  const vector<double> &roi_residuals( const size_t roi ) const { return m_residuals[roi]; }
  bool roi_ok( const size_t roi ) const { return m_have_point && m_ok[roi]; }
  bool have_jacobians() const { return m_have_point && m_have_jacobians; }

private:
  /** Evaluates ROI `roi`: its residuals, and - with `jacobians` - their derivatives with respect to
   the free skew parameters (`jac_skew`) and the ROI's own (`jac_roi`), by Jets, eight at a time.
   Returns false on failure.  Safe to call for different ROIs at once. */
  bool evaluate_roi( const size_t roi, const double * const skew_block, const double * const roi_block,
                     double * const residuals, const bool jacobians,
                     double * const jac_skew, double * const jac_roi ) const
  {
    const size_t nres = m_num_residuals[roi];
    const size_t offset = m_roi_offset[roi];

    try
    {
      if( !jacobians )
      {
        std::fill( residuals, residuals + nres, 0.0 );
        m_functor.roi_to_peaks<PeakDef,double>( roi, skew_block, roi_block, offset, nullptr, nullptr, 0,
                                                residuals, nullptr, true );
        return true;
      }

      using Jet8 = ceres::Jet<double,8>;
      const size_t nskew_free = m_skew_free.size();
      const size_t nroi_free = m_roi_free[roi].size();
      const size_t nfree = nskew_free + nroi_free;

      vector<Jet8> jet_skew( m_skew_size ), jet_roi( m_roi_size[roi] ), jet_residuals( nres );
      for( size_t first = 0; (first < nfree) || (first == 0); first += 8 )
      {
        const size_t last = (std::min)( first + 8, nfree );

        for( size_t k = 0; k < m_skew_size; ++k )
          jet_skew[k] = Jet8( skew_block[k] );
        for( size_t k = 0; k < m_roi_size[roi]; ++k )
          jet_roi[k] = Jet8( roi_block[k] );
        for( size_t j = first; j < last; ++j )
        {
          if( j < nskew_free )
            jet_skew[m_skew_free[j]].v[j - first] = 1.0;
          else
            jet_roi[m_roi_free[roi][j - nskew_free] - offset].v[j - first] = 1.0;
        }

        std::fill( begin(jet_residuals), end(jet_residuals), Jet8(0.0) );
        m_functor.roi_to_peaks<PeakDefImpWithCont<Jet8>,Jet8>( roi, jet_skew.data(), jet_roi.data(), offset,
                                                nullptr, nullptr, 0, jet_residuals.data(), nullptr, true );

        for( size_t row = 0; row < nres; ++row )
        {
          for( size_t j = first; j < last; ++j )
          {
            if( j < nskew_free )
              jac_skew[row*nskew_free + j] = jet_residuals[row].v[j - first];
            else
              jac_roi[row*nroi_free + (j - nskew_free)] = jet_residuals[row].v[j - first];
          }
        }
      }//for( the free parameters, eight at a time )

      for( size_t row = 0; row < nres; ++row )
        residuals[row] = jet_residuals[row].a;

      return true;
    }catch( std::exception &e )
    {
#if( PRINT_VERBOSE_PEAK_FIT_LM_INFO )
      cerr << "JointFitBlocks: ROI " << roi << " evaluation failed: '" << e.what() << "'" << endl;
#endif
    }catch( ... )
    {
    }

    return false;
  }//evaluate_roi(...)

  const PeakFitDiffCostFunction &m_functor;

  /** The whole parameter vector the fit started from: the held parameters' values. */
  const vector<double> m_held_values;
  const size_t m_skew_size;

  vector<size_t> m_skew_free;
  vector<size_t> m_roi_offset, m_roi_size, m_num_residuals;
  vector<vector<size_t>> m_roi_free;

  /** The Ceres parameter blocks' memory. */
  vector<double> m_skew_values;
  vector<vector<double>> m_roi_values;

  /** The last evaluation: where, whether with Jacobians, and per ROI, whether it succeeded, its
   residuals and its Jacobians. */
  bool m_have_point = false, m_have_jacobians = false;
  vector<double> m_eval_skew_values;
  vector<vector<double>> m_eval_roi_values;
  vector<char> m_ok;  //not vector<bool>: the ROIs are evaluated, so set, concurrently
  vector<vector<double>> m_residuals, m_jac_skew, m_jac_roi;
};//class JointFitBlocks


/** A ROI's residual block in a joint fit: its values come from the `JointFitBlocks` evaluation. */
class RoiBlockCostFunction : public ceres::CostFunction
{
public:
  RoiBlockCostFunction( const JointFitBlocks &blocks, const size_t roi )
    : m_blocks( blocks ), m_roi( roi )
  {
    set_num_residuals( static_cast<int>( blocks.num_residuals( roi ) ) );
    if( blocks.num_skew_free() )
      mutable_parameter_block_sizes()->push_back( static_cast<int>( blocks.num_skew_free() ) );
    if( blocks.num_roi_free( roi ) )
      mutable_parameter_block_sizes()->push_back( static_cast<int>( blocks.num_roi_free( roi ) ) );
  }

  bool Evaluate( double const * const * parameters, double *residuals, double **jacobians ) const override
  {
    return m_blocks.copy_evaluation( m_roi, parameters, residuals, jacobians );
  }

private:
  const JointFitBlocks &m_blocks;
  const size_t m_roi;
};//class RoiBlockCostFunction


/** A ROI's residuals in a joint fit, for `ceres::DynamicNumericDiffCostFunction` - the fallback when
 the fit with analytic derivatives fails. */
struct RoiResidualFunctor
{
  const JointFitBlocks *m_blocks;
  size_t m_roi;

  bool operator()( double const * const * parameters, double *residuals ) const
  {
    return m_blocks->evaluate_roi_at( m_roi, parameters, residuals );
  }
};//struct RoiResidualFunctor


/** Builds the Ceres problem of a joint fit: a residual block per ROI (but those with nothing to fit),
 over the `JointFitBlocks` parameter blocks, with the parameter bounds of `setup`.  With
 `numerical_derivatives`, the residual blocks are differentiated numerically, and `blocks` is not the
 problem's evaluation callback.  Returns the problem, and in `ordering` the elimination order for
 Ceres' Schur-complement solver: the ROI blocks, then the skew block.
 */
static std::unique_ptr<ceres::Problem> make_joint_problem( JointFitBlocks &blocks,
                                        const PeakFitDiffCostFunction::ProblemSetup &setup,
                                        const bool numerical_derivatives,
                                        std::shared_ptr<ceres::ParameterBlockOrdering> &ordering )
{
  ceres::Problem::Options problem_options;
  if( !numerical_derivatives )
    problem_options.evaluation_callback = &blocks;

  std::unique_ptr<ceres::Problem> problem = make_unique<ceres::Problem>( problem_options );
  ordering = std::make_shared<ceres::ParameterBlockOrdering>();

  double * const skew_block = blocks.skew_block();
  for( size_t r = 0; r < blocks.num_rois(); ++r )
  {
    if( !blocks.roi_in_problem( r ) )
      continue;

    vector<double *> par_blocks;
    if( skew_block )
      par_blocks.push_back( skew_block );
    if( blocks.roi_block( r ) )
      par_blocks.push_back( blocks.roi_block( r ) );

    ceres::CostFunction *cost_function = nullptr;
    if( numerical_derivatives )
    {
      auto numeric = new ceres::DynamicNumericDiffCostFunction<RoiResidualFunctor>(
                                                       new RoiResidualFunctor{ &blocks, r } );
      if( skew_block )
        numeric->AddParameterBlock( static_cast<int>( blocks.num_skew_free() ) );
      if( blocks.roi_block( r ) )
        numeric->AddParameterBlock( static_cast<int>( blocks.num_roi_free( r ) ) );
      numeric->SetNumResiduals( static_cast<int>( blocks.num_residuals( r ) ) );
      cost_function = numeric;
    }else
    {
      cost_function = new RoiBlockCostFunction( blocks, r );
    }

    problem->AddResidualBlock( cost_function, nullptr, par_blocks );  //takes ownership of `cost_function`

    if( blocks.roi_block( r ) )
      ordering->AddElementToGroup( blocks.roi_block( r ), 0 );
  }//for( loop over ROIs )

  if( skew_block )
    ordering->AddElementToGroup( skew_block, 1 );

  const auto set_bounds = [&setup, &problem]( double * const block, const vector<size_t> &indices ){
    for( size_t k = 0; k < indices.size(); ++k )
    {
      const size_t index = indices[k];
      if( setup.m_lower_bounds[index].has_value() )
      {
        assert( *setup.m_lower_bounds[index] <= block[k] );
        problem->SetParameterLowerBound( block, static_cast<int>(k), *setup.m_lower_bounds[index] );
      }
      if( setup.m_upper_bounds[index].has_value() )
      {
        assert( *setup.m_upper_bounds[index] >= block[k] );
        problem->SetParameterUpperBound( block, static_cast<int>(k), *setup.m_upper_bounds[index] );
      }
    }
  };//set_bounds

  if( skew_block )
    set_bounds( skew_block, blocks.skew_free() );
  for( size_t r = 0; r < blocks.num_rois(); ++r )
  {
    if( blocks.roi_block( r ) && blocks.roi_in_problem( r ) )
      set_bounds( blocks.roi_block( r ), blocks.roi_free( r ) );
  }

  return problem;
}//make_joint_problem(...)


/** The covariance of a joint fit's parameters, from the block (arrow) structure of the Gauss-Newton
 matrix H = J^T J, at the `JointFitBlocks`' current values: the Jacobian there is evaluated, and
 `row_major_covariance` set to the whole parameter vector's covariance (zero for the held parameters),
 as `ceres::Covariance` (`DENSE_SVD`) gives it for one parameter block - but in time linear in the
 number of ROIs, not cubic in the number of parameters.

 With A_i and B_i the derivatives of ROI i's residuals with respect to the skew and to its own
 parameters, H's ROI blocks are D_i = B_i^T B_i, their coupling to the skew F_i = B_i^T A_i, and
 the skew block H_ss = sum A_i^T A_i.  With W_i = D_i^-1 F_i and the Schur complement
 S = H_ss - sum F_i^T W_i, the inverse G of H is
   G_ss = S^-1,   G_si = -S^-1 W_i^T,   G_ij = delta_ij D_i^-1 + W_i S^-1 W_j^T.
 Like the SVD's, the inverse is a pseudo-inverse where H is (nearly) singular: eigenvalues of D_i and
 S below `min_reciprocal_condition_number` (1E-14, as given to Ceres) times H's largest are dropped,
 and the result is projected off H's null space (the directions of S's dropped eigenvalues, which
 run through every ROI; those of the D_i, local to a ROI, G already leaves out) - which, for exactly
 singular blocks, is the Moore-Penrose inverse.  For nearly singular ones, the directions dropped
 differ a little from the SVD's (it truncates J's singular values, not these blocks'), but either
 way these are parameters the data does not determine.

 Returns false if a ROI could not be evaluated.
 */
static bool joint_fit_covariance( JointFitBlocks &blocks, const size_t num_parameters,
                                  vector<double> &row_major_covariance )
{
  using Eigen::MatrixXd;
  using Eigen::VectorXd;
  using RowMajorMap = Eigen::Map<const Eigen::Matrix<double,Eigen::Dynamic,Eigen::Dynamic,Eigen::RowMajor>>;

  const double min_reciprocal_condition_number = 1.0E-14;

  blocks.evaluate_all( true );
  if( !blocks.have_jacobians() )
    return false;

  const size_t nrois = blocks.num_rois();
  const Eigen::Index ns = static_cast<Eigen::Index>( blocks.num_skew_free() );

  MatrixXd Hss = MatrixXd::Zero( ns, ns );
  vector<MatrixXd> D( nrois ), F( nrois );
  for( size_t r = 0; r < nrois; ++r )
  {
    if( !blocks.roi_in_problem( r ) )
      continue;
    if( !blocks.roi_ok( r ) )
      return false;

    const Eigen::Index m = static_cast<Eigen::Index>( blocks.num_residuals( r ) );
    const Eigen::Index nr = static_cast<Eigen::Index>( blocks.num_roi_free( r ) );
    const RowMajorMap A( blocks.skew_jacobian( r ).data(), m, ns );
    const RowMajorMap B( blocks.roi_jacobian( r ).data(), m, nr );
    if( ns )
      Hss.noalias() += A.transpose() * A;
    D[r] = B.transpose() * B;
    F[r] = B.transpose() * A;
  }//for( loop over ROIs )

  // H's largest eigenvalue, by power iteration (a rough value is all the truncation needs).
  double lambda_max = 0.0;
  {
    VectorXd vs = VectorXd::Ones( ns );
    vector<VectorXd> vr( nrois );
    for( size_t r = 0; r < nrois; ++r )
      vr[r] = VectorXd::Ones( D[r].rows() );

    for( size_t iteration = 0; iteration < 100; ++iteration )
    {
      VectorXd ws = Hss * vs;
      vector<VectorXd> wr( nrois );
      for( size_t r = 0; r < nrois; ++r )
      {
        if( !D[r].rows() )
          continue;
        wr[r] = D[r] * vr[r];
        if( ns )
        {
          wr[r].noalias() += F[r] * vs;
          ws.noalias() += F[r].transpose() * vr[r];
        }
      }
      double norm2 = ws.squaredNorm();
      for( size_t r = 0; r < nrois; ++r )
        norm2 += wr[r].squaredNorm();

      double vnorm2 = vs.squaredNorm();
      for( size_t r = 0; r < nrois; ++r )
        vnorm2 += vr[r].squaredNorm();

      if( !(vnorm2 > 0.0) || !(norm2 > 0.0) || !std::isfinite( norm2 ) )
        break;

      const double estimate = std::sqrt( norm2 / vnorm2 );
      const double scale = 1.0 / std::sqrt( norm2 );
      vs = ws * scale;
      for( size_t r = 0; r < nrois; ++r )
        vr[r] = wr[r] * scale;

      const bool converged = (fabs( estimate - lambda_max ) <= 1.0E-6*estimate);
      lambda_max = estimate;
      if( converged )
        break;
    }//for( power iterations )
  }

  if( !(lambda_max > 0.0) || !std::isfinite( lambda_max ) )
    return false;

  const double tolerance = min_reciprocal_condition_number * lambda_max;

  // Pseudo-inverse of a symmetric positive semi-definite matrix, dropping eigenvalues below
  //  `tolerance`; the eigenvectors dropped are added to `null_vectors`, if given.
  const auto pseudo_inverse = [tolerance]( const MatrixXd &m, MatrixXd *null_vectors ) -> MatrixXd {
    if( !m.rows() )
      return MatrixXd( 0, 0 );
    const Eigen::SelfAdjointEigenSolver<MatrixXd> eigen( 0.5*(m + m.transpose()) );
    const VectorXd &values = eigen.eigenvalues();
    const MatrixXd &vectors = eigen.eigenvectors();
    VectorXd inverse = VectorXd::Zero( values.size() );
    vector<Eigen::Index> dropped;
    for( Eigen::Index i = 0; i < values.size(); ++i )
    {
      if( values(i) > tolerance )
        inverse(i) = 1.0 / values(i);
      else
        dropped.push_back( i );
    }
    if( null_vectors && !dropped.empty() )
    {
      *null_vectors = MatrixXd( m.rows(), static_cast<Eigen::Index>( dropped.size() ) );
      for( size_t i = 0; i < dropped.size(); ++i )
        null_vectors->col( static_cast<Eigen::Index>(i) ) = vectors.col( dropped[i] );
    }
    return vectors * inverse.asDiagonal() * vectors.transpose();
  };//pseudo_inverse

  vector<MatrixXd> Dinv( nrois ), W( nrois );
  MatrixXd S = Hss;
  for( size_t r = 0; r < nrois; ++r )
  {
    if( !D[r].rows() )
      continue;
    Dinv[r] = pseudo_inverse( D[r], nullptr );
    if( ns )
    {
      W[r] = Dinv[r] * F[r];
      S.noalias() -= F[r].transpose() * W[r];
    }
  }//for( loop over ROIs )

  MatrixXd skew_null;
  const MatrixXd Sinv = pseudo_inverse( S, &skew_null );

  // The free parameters, as rows of the covariance: the skew's, then each ROI's.
  vector<size_t> free_index( blocks.skew_free() );
  vector<Eigen::Index> roi_start( nrois, 0 );
  for( size_t r = 0; r < nrois; ++r )
  {
    roi_start[r] = static_cast<Eigen::Index>( free_index.size() );
    if( D[r].rows() )
      free_index.insert( end(free_index), begin(blocks.roi_free( r )), end(blocks.roi_free( r )) );
  }
  const Eigen::Index nfree = static_cast<Eigen::Index>( free_index.size() );

  MatrixXd G = MatrixXd::Zero( nfree, nfree );
  if( ns )
    G.topLeftCorner( ns, ns ) = Sinv;

  vector<MatrixXd> WSinv( nrois );
  for( size_t r = 0; r < nrois; ++r )
  {
    const Eigen::Index nr = D[r].rows();
    if( !nr )
      continue;
    G.block( roi_start[r], roi_start[r], nr, nr ) = Dinv[r];
    if( !ns )
      continue;
    WSinv[r] = W[r] * Sinv;
    G.block( 0, roi_start[r], ns, nr ) = -WSinv[r].transpose();
    G.block( roi_start[r], 0, nr, ns ) = -WSinv[r];
  }//for( loop over ROIs )

  if( ns )
  {
    for( size_t r = 0; r < nrois; ++r )
    {
      const Eigen::Index nr = D[r].rows();
      if( !nr )
        continue;
      for( size_t q = 0; q < nrois; ++q )
      {
        const Eigen::Index nq = D[q].rows();
        if( nq )
          G.block( roi_start[r], roi_start[q], nr, nq ).noalias() += WSinv[r] * W[q].transpose();
      }
    }
  }//if( ns )

  // Project off the null directions S's dropped eigenvalues give H: (u, -W_1 u, ..., -W_N u).
  if( skew_null.cols() )
  {
    MatrixXd Z = MatrixXd::Zero( nfree, skew_null.cols() );
    Z.topRows( ns ) = skew_null;
    for( size_t r = 0; r < nrois; ++r )
    {
      if( D[r].rows() )
        Z.block( roi_start[r], 0, D[r].rows(), skew_null.cols() ) = -W[r] * skew_null;
    }

    const Eigen::HouseholderQR<MatrixXd> qr( Z );
    const MatrixXd Q = qr.householderQ() * MatrixXd::Identity( nfree, Z.cols() );
    const MatrixXd GQ = G * Q;
    const MatrixXd QtGQ = Q.transpose() * GQ;
    G = G - Q * GQ.transpose() - GQ * Q.transpose() + Q * QtGQ * Q.transpose();
  }//if( S has a null space )

  row_major_covariance.assign( num_parameters * num_parameters, 0.0 );
  for( Eigen::Index a = 0; a < nfree; ++a )
  {
    for( Eigen::Index b = 0; b < nfree; ++b )
    {
      const double value = G( a, b );
      if( !std::isfinite( value ) )
        return false;
      row_major_covariance[free_index[a]*num_parameters + free_index[b]] = value;
    }
  }

  return true;
}//joint_fit_covariance(...)


#if( PERFORM_DEVELOPER_CHECKS )
/** Developer check of `joint_fit_covariance(...)`: computes the covariance as `ceres::Covariance` does
 for the problem as one parameter block (`DENSE_SVD`), and logs a developer error if a parameter's
 standard deviation, or a correlation, differs.  Parameters with a variance below 1E-12 (they are all
 O(1)) are undetermined either way - the SVD leaves round-off there, the block inverse zero - so are
 not compared.
 */
static void check_joint_fit_covariance( const PeakFitDiffCostFunction &cost_functor,
                                        const PeakFitDiffCostFunction::ProblemSetup &prob_setup,
                                        const vector<double> &parameters,
                                        const ceres::Covariance::Options &cov_options,
                                        const vector<double> &block_covariance )
{
  const size_t npar = parameters.size();
  if( block_covariance.size() != npar*npar )
    return;

  vector<double> pars = parameters;
  ceres::Problem problem;
  problem.AddResidualBlock( new PeakFitCostFunction( cost_functor, prob_setup ), nullptr, pars.data() );
  if( !prob_setup.m_constant_parameters.empty() )
    problem.SetManifold( pars.data(), new ceres::SubsetManifold( static_cast<int>(npar),
                                                                 prob_setup.m_constant_parameters ) );

  ceres::Covariance covariance( cov_options );
  const vector<pair<const double*, const double*>> blocks{ { pars.data(), pars.data() } };
  vector<double> svd_covariance( npar*npar, 0.0 );
  if( !covariance.Compute( blocks, &problem )
     || !covariance.GetCovarianceMatrix( vector<const double *>{ pars.data() }, svd_covariance.data() ) )
  {
    log_developer_error( __func__, "Ceres could not compute the covariance the block inverse did." );
    return;
  }

  const double tolerance = 1.0E-5;
  for( size_t i = 0; i < npar; ++i )
  {
    const double a = block_covariance[i*npar + i], b = svd_covariance[i*npar + i];
    if( (a < 1.0E-12) && (b < 1.0E-12) )
      continue;

    const double sd_a = std::sqrt( std::max( a, 0.0 ) ), sd_b = std::sqrt( std::max( b, 0.0 ) );
    if( fabs( sd_a - sd_b ) > tolerance*std::max( sd_a, sd_b ) )
    {
      const string msg = "parameter " + std::to_string(i) + " of " + std::to_string(npar) + ": sd "
                         + std::to_string(sd_a) + " vs DENSE_SVD's " + std::to_string(sd_b);
      log_developer_error( __func__, msg.c_str() );
      return;
    }

    for( size_t j = 0; j < i; ++j )
    {
      const double aj = block_covariance[j*npar + j], bj = svd_covariance[j*npar + j];
      if( (aj < 1.0E-12) || (bj < 1.0E-12) || (a < 1.0E-12) || (b < 1.0E-12) )
        continue;
      const double corr_a = block_covariance[i*npar + j] / std::sqrt( a*aj );
      const double corr_b = svd_covariance[i*npar + j] / std::sqrt( b*bj );
      if( fabs( corr_a - corr_b ) > tolerance )
      {
        const string msg = "correlation of parameters " + std::to_string(i) + " and " + std::to_string(j)
                           + ": " + std::to_string(corr_a) + " vs DENSE_SVD's " + std::to_string(corr_b);
        log_developer_error( __func__, msg.c_str() );
        return;
      }
    }//for( size_t j = 0; j < i; ++j )
  }//for( size_t i = 0; i < npar; ++i )
}//check_joint_fit_covariance(...)
#endif //PERFORM_DEVELOPER_CHECKS


/** Internal helper: runs Ceres Levenberg-Marquardt solve on a PeakFitDiffCostFunction.

 A single ROI is one residual block over the whole parameter vector, solved by dense QR, with its
 covariance from Ceres (dense SVD).  Several ROIs are a residual block each (see `JointFitBlocks`),
 solved by eliminating the ROI blocks (`DENSE_SCHUR`), with the covariance from the same structure
 (`joint_fit_covariance(...)`) - each step, and the covariance, linear in the number of ROIs.

 For the chi2 objective, ROIs to be fit by Poisson likelihood (the sparse ones by default, every one
 with `ForcePoissonLikelihood`) are then refit by IRLS: the problem is re-solved, warm-started and
 with the same parameter bounds, with each channel's variance frozen at the previous solution's
 model, until the peaks stop changing.  The refit only refines the chi2 fit: if it fails, the chi2
 solution is kept.  (In a joint fit of several ROIs with shared skew, refitting the sparse ROIs also
 moves the shared parameters, so the other ROIs change a little too.)

 A joint fit holds the parameters its bounds block (see `solve` below), unless `active_set` is false.

 Returns the fitted peaks, and the raw fit parameter/uncertainty/covariance data.
 Throws on failure.  If `cancel_flag` is set during the solve, returns with `cancelled` set.
 */
static CeresFitResult run_ceres_fit( PeakFitDiffCostFunction &cost_functor, const size_t total_num_peaks,
                                     const std::shared_ptr<const std::atomic<bool>> &cancel_flag,
                                     const bool active_set )
{
  const size_t num_fit_pars = cost_functor.number_parameters();
  const PeakFitDiffCostFunction::ProblemSetup prob_setup = cost_functor.get_problem_setup();

  // Which ROIs get reweighted (IRLS) after the chi2 solve: all of them with `ForcePoissonLikelihood`;
  //  by default, the sparse ones (decided from the chi2 solution).  None for the all-in-Ceres
  //  objective, which already is the likelihood fit.
  const bool chi2_objective = (cost_functor.m_objective == FitObjective::NeymanChi2);
  const bool forced_irls = chi2_objective
                           && cost_functor.m_options.test( PeakFitLMOptions::ForcePoissonLikelihood );
  const bool sparse_auto = chi2_objective && !forced_irls
                           && !cost_functor.m_options.test( PeakFitLMOptions::NoSparseDataLikelihood );
  const auto rois_to_reweight = [&]( const double * const pars ) -> vector<bool> {
    if( forced_irls )
      return vector<bool>( cost_functor.m_rois.size(), true );
    if( sparse_auto )
      return cost_functor.sparse_rois( pars );
    return vector<bool>( cost_functor.m_rois.size(), false );
  };

  assert( prob_setup.m_parameters.size() == num_fit_pars );
  assert( prob_setup.m_lower_bounds.size() == num_fit_pars );
  assert( prob_setup.m_upper_bounds.size() == num_fit_pars );

  if( prob_setup.m_constant_parameters.size() >= num_fit_pars )
  {
    // Only the linear solve varies anything, so the reweighting is just iterating it.  A pass that
    //  raises `irls_merit(...)` is undone, and ends it; a failure keeps the chi2 solution.
    const double * const pars = prob_setup.m_parameters.data();
    bool by_likelihood = false;
    try
    {
      const vector<bool> reweight = rois_to_reweight( pars );
      if( sparse_auto )
        tl_fit_objective_diagnostics.sparse_rois += std::count( begin(reweight), end(reweight), true );
      if( std::find( begin(reweight), end(reweight), true ) != end(reweight) )
      {
        vector<vector<double>> models = cost_functor.roi_models( pars );  //of the current solution
        vector<vector<double>> solution_variances;  //the current solution was solved with; empty for chi2
        double merit = cost_functor.irls_merit( models, reweight );
        bool undone = false;
        for( size_t pass = 1; pass <= sm_max_irls_passes; ++pass )
        {
          cost_functor.set_irls_variances( models, reweight );
          vector<vector<double>> new_models = cost_functor.roi_models( pars );
          const double new_merit = cost_functor.irls_merit( new_models, reweight );
          if( new_merit > (merit + sm_irls_deviance_tolerance) )
          {
            if( solution_variances.empty() )
              cost_functor.clear_irls_variances();
            else
              cost_functor.set_irls_variances( solution_variances, reweight );
            undone = true;
            tl_fit_objective_diagnostics.irls_converged = false;
            break;
          }

          double max_rel_change = 0.0;
          for( size_t r = 0; r < models.size(); ++r )
            for( size_t i = 0; i < models[r].size(); ++i )
              max_rel_change = std::max( max_rel_change, fabs(new_models[r][i] - models[r][i])
                                                         / std::max( 1.0, fabs(models[r][i]) ) );
          solution_variances = std::move( models );
          models = std::move( new_models );
          merit = new_merit;
          tl_fit_objective_diagnostics.irls_passes += 1;
          tl_fit_objective_diagnostics.irls_converged = (max_rel_change < 1.0E-6);
          if( tl_fit_objective_diagnostics.irls_converged )
            break;
        }//for( size_t pass = 1; pass <= sm_max_irls_passes; ++pass )

        if( !undone )
          cost_functor.set_irls_variances( models, reweight );
        by_likelihood = !undone || !solution_variances.empty();
      }//if( any ROI to reweight )
    }catch( std::exception & )
    {
      cost_functor.clear_irls_variances();
      by_likelihood = false;
      tl_fit_objective_diagnostics.fell_back_to_chi2 = true;
    }//try / catch

    CeresFitResult result = evaluate_without_free_parameters( cost_functor, prob_setup );
    result.by_likelihood = by_likelihood;
    return result;
  }//if( no free parameters )

  vector<double> parameters = prob_setup.m_parameters;
  double * const pars = parameters.data();

  // A brief look at a dataset of ~4k HPGe spectra with known truth-value peaks areas shows
  //  that using a loss function doesnt seem improve outcomes, when measured by sucessful
  //  peak fits, and by comparison of fit to truth peak areas.
  ceres::LossFunction *lossfcn = nullptr;

  // One ROI is one residual block over the whole parameter vector (held parameters by a manifold),
  //  solved by dense QR.  Several ROIs (a joint fit) are a residual block each, over the shared skew's
  //  and their own free parameters (see `JointFitBlocks`), solved by eliminating the ROI blocks
  //  (`DENSE_SCHUR`) - the same Levenberg-Marquardt step, in time linear in the number of ROIs.
  const bool joint_blocks = (cost_functor.m_rois.size() > 1);

  // Owned by `problem`; null once the numerical-differentiation fallback has replaced that, and for a
  //  joint fit.
  PeakFitCostFunction *cost_function = nullptr;

  // For a joint fit: the parameter blocks (`problem`'s evaluation callback), and the elimination order.
  std::unique_ptr<JointFitBlocks> joint;
  std::shared_ptr<ceres::ParameterBlockOrdering> joint_ordering;

  std::unique_ptr<ceres::Problem> problem;
  if( joint_blocks )
  {
    joint = make_unique<JointFitBlocks>( cost_functor, prob_setup );
    problem = make_joint_problem( *joint, prob_setup, false, joint_ordering );
  }else
  {
    cost_function = new PeakFitCostFunction( cost_functor, prob_setup );

    problem = make_unique<ceres::Problem>();
    problem->AddResidualBlock( cost_function, lossfcn, pars ); //Note: problem takes ownership of `cost_function`

    if( !prob_setup.m_constant_parameters.empty() )
    {
      ceres::Manifold *subset_manifold = new ceres::SubsetManifold(
        static_cast<int>(num_fit_pars), prob_setup.m_constant_parameters );
      problem->SetManifold( pars, subset_manifold );
    }

    for( size_t i = 0; i < num_fit_pars; ++i )
    {
      if( prob_setup.m_lower_bounds[i].has_value() )
      {
        assert( *prob_setup.m_lower_bounds[i] <= parameters[i] );
        problem->SetParameterLowerBound( pars, static_cast<int>(i), *prob_setup.m_lower_bounds[i] );
      }

      if( prob_setup.m_upper_bounds[i].has_value() )
      {
        assert( *prob_setup.m_upper_bounds[i] >= parameters[i] );
        problem->SetParameterUpperBound( pars, static_cast<int>(i), *prob_setup.m_upper_bounds[i] );
      }
    }//for( size_t i = 0; i < num_fit_pars; ++i )
  }//if( joint_blocks ) / else


  ceres::Solver::Options options;
  options.linear_solver_type = joint_blocks ? ceres::DENSE_SCHUR : ceres::DENSE_QR;
  options.minimizer_type = ceres::TRUST_REGION; //ceres::LINE_SEARCH
  options.trust_region_strategy_type = ceres::LEVENBERG_MARQUARDT; //ceres::DOGLEG
  options.use_nonmonotonic_steps = true;
  options.max_consecutive_nonmonotonic_steps = 10;

  // Since every parameter has bounds, Ceres runs a (projected, Armijo) line search along every
  //  trust-region step; with its default cubic interpolation, used here, that evaluates the cost and
  //  gradient - a whole Jacobian - at each point it tries.  `PeakFitCostFunction` makes that free for
  //  the usual case of the full step being taken, by remembering it.  The search is worth keeping: it
  //  shortens a step the trust region would otherwise reject, which in the curved valleys the skew
  //  parameters make (e.g., ExpGaussExp, where fits without it took five times the steps) saves many
  //  steps.  (Quadratic interpolation, which needs only costs, took more steps than it saved.)

  // Initial trust region was very coursely optimized using a fit over ~4k HPGe spectra, using the median peak area
  //  error from truth value (whose value was 1.65*sqrt(area)); but also the average error was also about optimal
  //  (value 3.12*sqrt(area)).
  options.initial_trust_region_radius = 35 * (num_fit_pars - prob_setup.m_constant_parameters.size());
  options.max_trust_region_radius = 1e16;

  // Minimizer terminates when the trust region radius becomes smaller than this value.
  options.min_trust_region_radius = 1e-32;
  // Lower bound for the relative decrease before a step is accepted.
  options.min_relative_decrease = 1e-3; //pseudo optimized based on success rate of fitting peaks - but unknown effect on accuracy of fits.

  // It looks like it usually takes well below 100 calls to solve most problems, but a tail up to ~500, and then rare
  //  (pathelogical?) cases that can take >50k
  //  However, for these pathological cases, if we just try again starting from where it left off, it will solve
  //  it super quick - I guess because there will be more "momentum" to find the minimum, or something, not totally
  //  sure.
  //  We could probably reduce this number of iterations to ~100 - but the effects or impact of this hasnt been
  //  evaluated.
  //  Also, have not checked dependence on number of peaks at all
  const int max_num_iterations = (total_num_peaks > 2) ? 1000 : 500;
  options.max_num_iterations = max_num_iterations;

  // Wall-clock cap is a pathological-case backstop only; the deterministic terminator is
  //  max_num_iterations.  A cap that trips during a normal fit stops after a load-dependent
  //  iteration count => run-to-run nondeterminism, so keep it large.  [determinism fix 2026-07-19]
  options.max_solver_time_in_seconds = 1200.0;
#if( PRINT_VERBOSE_PEAK_FIT_LM_INFO )
  options.minimizer_progress_to_stdout = true;
  options.logging_type = ceres::PER_MINIMIZER_ITERATION;
#else
  options.minimizer_progress_to_stdout = false;
  options.logging_type = ceres::SILENT;
#endif

  /** Termination when `(new_cost - old_cost) < function_tolerance * old_cost`
   Default 1e-9;  Setting this to 1e-6 from 1e-9 is a ~80x speedup, and slgiht success fitting more peaks.
   Values from 1E-5 to 1E-9 dont seem to have a big effect on accuracy, but 1E-7 had best results for a HPGe dataset

   Value      AvrgAccuracyNSigma   MedianAccuracyNSigma   CPU-Time
   1e-5      3.25068                           1.66096                             465.296 s
   1e-6      3.20428                           1.69388                             581.317 s
   1e-7      3.16456                           1.6934                               1864.5 s
   1e-8      3.29325                           1.6936                               16833.9 s
   */
  options.function_tolerance = 1e-7;
  options.parameter_tolerance = 1e-11; //Default value is 1e-8.  Using 1e-11, so its usually the function tolerance that terminates things.
  // Must stay 1 (as must `ceres::Covariance::Options::num_threads`, left at its default of 1):
  //  `PeakFitCostFunction` remembers the last point it computed a Jacobian at, unsynchronized.  (A
  //  joint fit's ROIs are evaluated concurrently by `JointFitBlocks`, which keeps Ceres' sums in one
  //  thread, so the fit is repeatable.)
  options.num_threads = 1;

  // Default value of `max_num_consecutive_invalid_steps` is 5, however, if we are re-fitting a peak who already has
  //  near perfect values, occasionally the fit fails with the devault values - I guess the trust-region is just so
  //  far off (but I dont really know - this is just a guess), but if we increase this value to 10, the fit seems
  //  to be sucessful, for a limited number of test cases.
  options.max_num_consecutive_invalid_steps = 10;

  // Cooperative cancellation: if a `cancel_flag` was provided (e.g., by the automated peak search
  //  during application shutdown), an iteration callback makes the solver bail within one LM step
  //  rather than running out the full `max_solver_time_in_seconds`.  Ceres reports `USER_FAILURE`.
  std::unique_ptr<CancelIterationCallback> cancel_callback;
  if( cancel_flag )
  {
    cancel_callback.reset( new CancelIterationCallback( cancel_flag ) );
    options.callbacks.push_back( cancel_callback.get() );
  }

  const auto was_cancelled = [&cancel_flag]() -> bool {
    return cancel_flag && cancel_flag->load( std::memory_order_relaxed );
  };

  // One `ceres::Solve(...)`, from `parameters`, which it leaves at the solution.  (A joint fit's
  //  parameter blocks are not `parameters` itself, so are copied in and out.)
  const auto ceres_solve = [&]( ceres::Problem * const the_problem, ceres::Solver::Summary &summary ) {
    if( joint )
    {
      joint->set_values( parameters );
      // (Ceres may rewrite the elimination order it is given)
      options.linear_solver_ordering = std::make_shared<ceres::ParameterBlockOrdering>( *joint_ordering );
    }

    ceres::Solve( options, the_problem, &summary );

    if( joint )
      joint->get_values( parameters );
    record_solve_diagnostics( summary );
  };//ceres_solve

  // The free parameters of a joint fit that are on one of their bounds with the cost's gradient
  //  pointing out of it - from the gradient at `parameters` of the problem as it is weighted now.
  //  Sorted.
  const auto bound_blocked_parameters = [&]() -> vector<int> {
    vector<int> blocked;
    joint->forget_last_point();
    joint->set_values( parameters );
    joint->evaluate_all( true );

    // Whether the parameter is blocked by a bound it is on, given the cost's derivative with respect
    //  to it (both are checked: the two bounds can be equal).
    const auto is_blocked = [&]( const size_t index, const double gradient ) -> bool {
      const std::optional<double> &lower = prob_setup.m_lower_bounds[index];
      const std::optional<double> &upper = prob_setup.m_upper_bounds[index];
      const bool at_lower = lower.has_value()
                            && (parameters[index] <= (*lower + 1.0E-9*std::max( 1.0, fabs(*lower) )));
      const bool at_upper = upper.has_value()
                            && (parameters[index] >= (*upper - 1.0E-9*std::max( 1.0, fabs(*upper) )));
      return (at_lower && (gradient > 0.0)) || (at_upper && (gradient < 0.0));
    };

    const size_t nskew = joint->num_skew_free();
    vector<double> skew_gradient( nskew, 0.0 );
    for( size_t r = 0; r < joint->num_rois(); ++r )
    {
      if( !joint->roi_in_problem( r ) )
        continue;
      if( !joint->roi_ok( r ) )
        return {};  //(the solve that got here would not have, either)

      const vector<double> &res = joint->roi_residuals( r );
      const vector<double> &jac_roi = joint->roi_jacobian( r ), &jac_skew = joint->skew_jacobian( r );
      const size_t nfree = joint->num_roi_free( r );
      for( size_t i = 0; i < res.size(); ++i )
        for( size_t k = 0; k < nskew; ++k )
          skew_gradient[k] += res[i] * jac_skew[i*nskew + k];

      for( size_t k = 0; k < nfree; ++k )
      {
        const size_t index = joint->roi_free( r )[k];
        const std::optional<double> &lower = prob_setup.m_lower_bounds[index];
        const std::optional<double> &upper = prob_setup.m_upper_bounds[index];
        if( !lower.has_value() && !upper.has_value() )
          continue;
        double gradient = 0.0;
        for( size_t i = 0; i < res.size(); ++i )
          gradient += res[i] * jac_roi[i*nfree + k];
        if( is_blocked( index, gradient ) )
          blocked.push_back( static_cast<int>(index) );
      }
    }//for( loop over ROIs )

    for( size_t k = 0; k < nskew; ++k )
    {
      const size_t index = joint->skew_free()[k];
      if( is_blocked( index, skew_gradient[k] ) )
        blocked.push_back( static_cast<int>(index) );
    }

    joint->forget_last_point();
    std::sort( begin(blocked), end(blocked) );
    return blocked;
  };//bound_blocked_parameters

  // One solve of a joint fit from `parameters` with the parameters `blocked` (whole-vector indices)
  //  also held.  Returns 1 if it ran (`parameters` then at the best point found), 0 if it could not,
  //  and -1 if cancelled.
  const auto solve_held = [&]( const vector<int> &blocked ) -> int {
    PeakFitDiffCostFunction::ProblemSetup held_setup = prob_setup;
    held_setup.m_parameters = parameters;
    held_setup.m_constant_parameters.insert( end(held_setup.m_constant_parameters), begin(blocked), end(blocked) );
    std::sort( begin(held_setup.m_constant_parameters), end(held_setup.m_constant_parameters) );
    held_setup.m_constant_parameters.erase( std::unique( begin(held_setup.m_constant_parameters),
                                                         end(held_setup.m_constant_parameters) ),
                                            end(held_setup.m_constant_parameters) );
    if( held_setup.m_constant_parameters.size() >= num_fit_pars )
      return 0;

    JointFitBlocks held_blocks( cost_functor, held_setup );
    std::shared_ptr<ceres::ParameterBlockOrdering> held_ordering;
    std::unique_ptr<ceres::Problem> held_problem = make_joint_problem( held_blocks, held_setup, false,
                                                                       held_ordering );
    if( !held_problem->NumResidualBlocks() )
      return 0;

    ceres::Solver::Summary summary;
    const auto held_solve = [&]( const int max_iterations ){
      options.max_num_iterations = max_iterations;
      options.linear_solver_ordering = std::make_shared<ceres::ParameterBlockOrdering>( *held_ordering );
      summary = ceres::Solver::Summary();
      ceres::Solve( options, held_problem.get(), &summary );
      // (the ordering points to `held_blocks`' memory, which goes away with this lambda's caller)
      options.linear_solver_ordering.reset();
      options.max_num_iterations = max_num_iterations;
      record_solve_diagnostics( summary );
    };

    held_solve( max_num_iterations );

    // As for the unheld solve: one that ran out of iterations is given another go, from where it
    //  stopped (Ceres leaves the blocks at the best point it found).
    if( !was_cancelled() && (summary.termination_type == ceres::NO_CONVERGENCE) )
    {
      held_solve( 5000 );
      tl_fit_objective_diagnostics.num_iteration_limit_retries += 1;
    }

    if( was_cancelled() )
      return -1;

    if( (summary.termination_type != ceres::CONVERGENCE)
       && (summary.termination_type != ceres::USER_SUCCESS) )
      return 0;

    held_blocks.get_values( parameters );
    return 1;
  };//solve_held

  // Solves from the current `parameters`, retrying from where it stopped if it did not converge, and
  //  then with numerical differentiation if that failed too (which replaces `problem`).  Returns
  //  false if cancelled; throws if the solve fails.
  const auto solve_plain = [&]() -> bool {
    options.max_num_iterations = max_num_iterations;

    // (the functor's channel variances may have been changed since the last solve)
    if( cost_function )
      cost_function->forget_last_point();
    if( joint )
      joint->forget_last_point();

    ceres::Solver::Summary summary;
    ceres_solve( problem.get(), summary );

#if( PRINT_VERBOSE_PEAK_FIT_LM_INFO )
    std::cout << summary.FullReport() << "\n";
    cout << "run_ceres_fit: Took " << cost_functor.m_ncalls.load() << " calls to solve." << endl;
#endif

    // Cancellation (`SOLVER_ABORT`, reported as `USER_FAILURE`) short-circuits the retries, which
    //  would just abort again.
    if( was_cancelled() )
      return false;

    string failure_reason;

    switch( summary.termination_type )
    {
      case ceres::CONVERGENCE:
      case ceres::USER_SUCCESS:
        break;

      case ceres::NO_CONVERGENCE:
      {
#if( PRINT_VERBOSE_PEAK_FIT_LM_INFO )
        cerr << "run_ceres_fit: NO_CONVERGENCE:\n" << summary.FullReport() << endl;
#endif
        // We will give it another go - for most cases it seems the solution will now be succesffuly found really
        //  quickly.  The guess is this is from momentum, or whatever, but not really sure.
        options.max_num_iterations = 5000;
        cost_functor.m_ncalls = 0;
        summary = ceres::Solver::Summary();
        ceres_solve( problem.get(), summary );
        tl_fit_objective_diagnostics.num_iteration_limit_retries += 1;

        if( was_cancelled() )
          return false;

        if( (summary.termination_type == ceres::CONVERGENCE)
           || (summary.termination_type == ceres::USER_SUCCESS) )
        {
          break;
        }

#if( PRINT_VERBOSE_PEAK_FIT_LM_INFO )
        cerr << "run_ceres_fit: Retry failed with " << cost_functor.m_ncalls.load() << " additional calls" << endl;
#endif
        failure_reason = "The L-M ceres::Solver solving failed - NO_CONVERGENCE.";
        [[fallthrough]];
      }//case ceres::NO_CONVERGENCE:

      case ceres::FAILURE:
      {
        if( failure_reason.empty() )
          failure_reason = "The L-M ceres::Solver solving failed - FAILURE.";

#if( PRINT_VERBOSE_PEAK_FIT_LM_INFO )
        cerr << "run_ceres_fit: FAILURE:\n" << summary.FullReport() << endl;
#endif
        // We will re-try with numerical differntiation - the one case that the author has observed this being
        //  necassary is with peak-refits, where all peak paramaeters are already about perfect, very rarely, it seems
        //  to throw off trust-region searching, or something - however, numerical differentiating seems to work for
        //  these (rare!) cases that this is observed.
        std::unique_ptr<ceres::Problem> numerical_problem;
        if( joint )
        {
          // The same blocks, so the same elimination order
          std::shared_ptr<ceres::ParameterBlockOrdering> numerical_ordering;
          joint->set_values( parameters );
          numerical_problem = make_joint_problem( *joint, prob_setup, true, numerical_ordering );
        }else
        {
          auto numeric_cost_fnct = new ceres::DynamicNumericDiffCostFunction<PeakFitDiffCostFunction>(
            &cost_functor, ceres::Ownership::DO_NOT_TAKE_OWNERSHIP );
          numeric_cost_fnct->AddParameterBlock( static_cast<int>(num_fit_pars) );
          numeric_cost_fnct->SetNumResiduals( static_cast<int>(cost_functor.number_residuals()) );

          numerical_problem = make_unique<ceres::Problem>();
          numerical_problem->AddResidualBlock( numeric_cost_fnct, lossfcn, pars );

          if( !prob_setup.m_constant_parameters.empty() )
          {
            ceres::Manifold *subset_manifold = new ceres::SubsetManifold(
              static_cast<int>(num_fit_pars), prob_setup.m_constant_parameters );
            numerical_problem->SetManifold( pars, subset_manifold );
          }

          for( size_t i = 0; i < num_fit_pars; ++i )
          {
            if( prob_setup.m_lower_bounds[i].has_value() )
              numerical_problem->SetParameterLowerBound( pars, static_cast<int>(i), *prob_setup.m_lower_bounds[i] );
            if( prob_setup.m_upper_bounds[i].has_value() )
              numerical_problem->SetParameterUpperBound( pars, static_cast<int>(i), *prob_setup.m_upper_bounds[i] );
          }//for( size_t i = 0; i < num_fit_pars; ++i )
        }//if( joint ) / else

        cost_functor.m_ncalls = 0;
        summary = ceres::Solver::Summary();
        ceres_solve( numerical_problem.get(), summary );
        tl_fit_objective_diagnostics.num_numeric_diff_fallbacks += 1;

        if( was_cancelled() )
          return false;

        switch( summary.termination_type )
        {
          case ceres::CONVERGENCE:
          case ceres::USER_SUCCESS:
#if( PRINT_VERBOSE_PEAK_FIT_LM_INFO )
            cout << "run_ceres_fit: Solved using numerical differentiation." << endl;
#endif
            problem = std::move( numerical_problem );
            cost_function = nullptr;
            break;

          case ceres::NO_CONVERGENCE:
          case ceres::FAILURE:
          case ceres::USER_FAILURE:
          {
#if( PRINT_VERBOSE_PEAK_FIT_LM_INFO )
            cerr << "run_ceres_fit: Failed with numerical differentiation too - giving up." << endl;
#endif
            throw runtime_error( failure_reason );
          }
        }//switch( summary.termination_type )

        break;
      }//case ceres::FAILURE:

      case ceres::USER_FAILURE:
      {
#if( PRINT_VERBOSE_PEAK_FIT_LM_INFO )
        cerr << "run_ceres_fit: USER_FAILURE:\n" << summary.FullReport() << endl;
#endif
        throw runtime_error( "The L-M ceres::Solver solving failed - USER_FAILURE." );
      }
    }//switch( summary.termination_type )

    return true;
  };//solve_plain lambda


  // Ceres takes a bound into account only by projecting each trust-region step back onto it, but
  //  predicts the step's gain from the unprojected step.  So a parameter pressed against a bound -
  //  in a joint fit, typically a ROI's width, mean or CDF step at the limit `SmallRefinementOnly`
  //  gives it, or a skew value at the end of its range - caps the ratio of the actual to the
  //  predicted gain: every step is taken, yet the trust region shrinks by ~1.7x each time, and the
  //  solve ends on the function tolerance far from the minimum (each IRLS pass's fresh trust region
  //  then crawls it a little further).  So a joint fit holds those parameters: each round finds the parameters
  //  blocked at the current point, and solves with them held (or, with none, without), until the
  //  set found is the one just held.  (Single-ROI fits do not: see `PeakFitCostFunction`.)
  //  Returns false if cancelled; throws if the solve fails.
  const auto solve = [&]() -> bool {
    if( !joint || !active_set )
      return solve_plain();

    // Whether a solve in this call has already got somewhere: a later one that fails then leaves
    //  `parameters` as that one left them, rather than failing the fit.
    bool solved = false;

    // The unheld solve; returns 1 if it ran, -1 if cancelled, and 0 if it failed after an earlier
    //  solve of this call did not (without one, a failure throws, as it always has).
    const auto unheld_solve = [&]() -> int {
      if( !solved )
        return solve_plain() ? 1 : -1;

      const vector<double> before = parameters;
      try
      {
        return solve_plain() ? 1 : -1;
      }catch( std::exception & )
      {
        parameters = before;
        return 0;
      }
    };//unheld_solve

    vector<int> held;
    for( size_t round = 0; round < sm_max_active_set_rounds; ++round )
    {
      const vector<int> blocked = bound_blocked_parameters();
      if( round && (blocked == held) )
        break;

      const int status = blocked.empty() ? unheld_solve() : solve_held( blocked );
      if( status < 0 )
        return false;

      if( status == 0 )
      {
        // A held solve that could not run or did not converge: as the solve has always been, if
        //  nothing else has run yet
        if( !solved && !blocked.empty() && (unheld_solve() < 0) )
          return false;
        break;
      }

      solved = true;
      held = blocked;
    }//for( rounds of holding the bound-blocked parameters )

    joint->forget_last_point();
    return true;
  };//solve lambda

  CeresFitResult result;
  result.num_fit_pars = num_fit_pars;
  result.by_likelihood = !chi2_objective;

  if( !solve() )
  {
    result.cancelled = true;
    return result;
  }

  // Refit the ROIs that call for it by IRLS.  This only refines the chi2 fit, so if anything in it
  //  fails, the chi2 solution is kept.
  const vector<double> chi2_parameters = parameters;
  try
  {
    const vector<bool> reweight = rois_to_reweight( pars );
    if( sparse_auto )
      tl_fit_objective_diagnostics.sparse_rois += std::count( begin(reweight), end(reweight), true );
    if( std::find( begin(reweight), end(reweight), true ) != end(reweight) )
    {
      // Reweight: freeze each channel's variance at the current model and solve again, until the
      //  peaks stop changing.  The parameter bounds stay those of the input peaks.  ROIs not being
      //  reweighted keep their chi2 weighting throughout.
      //
      //  The reweighted objective has the same gradient as `irls_merit(...)` (for a single ROI, the
      //  Poisson deviance) at the point its variances were frozen at, so each pass's step is a
      //  descent direction for it - but a full step can overshoot (with near-empty channels it can
      //  wander off to a far worse solution).  So we backtrack along the step until the merit
      //  drops, and stop if it will not.
      vector<vector<double>> models;
      vector<PeakDef> prev_peaks = cost_functor.parametersToPeaks<PeakDef,double>( pars, nullptr, nullptr,
                                                                                  nullptr, 0, &models );
      double best_deviance = cost_functor.irls_merit( models, reweight );

      for( size_t pass = 1; pass <= sm_max_irls_passes; ++pass )
      {
        const vector<double> start_parameters = parameters;
        cost_functor.set_irls_variances( models, reweight );
        cost_functor.m_ncalls = 0;

        bool solved = false;
        try
        {
          solved = solve();
          if( !solved )
          {
            result.cancelled = true;
            return result;
          }
        }catch( std::exception & )
        {
          // Keep the best pass so far.
          std::copy( begin(start_parameters), end(start_parameters), begin(parameters) );
          tl_fit_objective_diagnostics.irls_converged = false;
          break;
        }

        tl_fit_objective_diagnostics.irls_passes += 1;

        // Ceres stops each solve at a relative cost change of `function_tolerance`, so the deviance of
        //  an already-converged point can come back a hair higher; allow for that much.
        const double prev_deviance = best_deviance;
        const double accept_tol = options.function_tolerance * std::max( 1.0, fabs(best_deviance) );
        const vector<double> full_step = parameters;
        double full_step_deviance = std::numeric_limits<double>::infinity();
        bool accepted = false;
        for( double frac = 1.0; frac > 0.06; frac *= 0.5 )
        {
          // Kept inside the bounds: rounding can put a point between two in-bound points (or even
          //  the full step itself, at frac = 1) an ulp past a bound it sits on.
          for( size_t i = 0; i < num_fit_pars; ++i )
          {
            double value = start_parameters[i] + frac*(full_step[i] - start_parameters[i]);
            if( prob_setup.m_lower_bounds[i].has_value() )
              value = std::max( value, *prob_setup.m_lower_bounds[i] );
            if( prob_setup.m_upper_bounds[i].has_value() )
              value = std::min( value, *prob_setup.m_upper_bounds[i] );
            parameters[i] = value;
          }

          vector<vector<double>> trial_models = cost_functor.roi_models( pars );
          const double deviance = cost_functor.irls_merit( trial_models, reweight );
          if( frac == 1.0 )
            full_step_deviance = deviance;

          if( deviance <= (best_deviance + accept_tol) )
          {
            accepted = true;
            best_deviance = std::min( deviance, best_deviance );
            models = std::move( trial_models );
            break;
          }
        }//for( backtracking along the step )

        if( !accepted )
        {
          // Back to where this pass started.  If even the full step barely changed the deviance, we
          //  were already at the minimum.
          std::copy( begin(start_parameters), end(start_parameters), begin(parameters) );
          tl_fit_objective_diagnostics.irls_converged
                          = ((full_step_deviance - prev_deviance) < sm_irls_deviance_tolerance);
          break;
        }

        vector<PeakDef> peaks = cost_functor.parametersToPeaks<PeakDef,double>( pars, nullptr, nullptr,
                                                                               nullptr, 0, nullptr );
        const bool converged = irls_pass_converged( prev_peaks, peaks )
                               || ((prev_deviance - best_deviance) < sm_irls_deviance_tolerance);
        prev_peaks = std::move( peaks );

        tl_fit_objective_diagnostics.irls_converged = converged;
        if( converged )
          break;
      }//for( size_t pass = 1; pass <= sm_max_irls_passes; ++pass )

      // Freeze the variances at the final model, so the covariance below is the expected Fisher
      //  information at the reported point (and the linear solve takes its last reweighting step).
      cost_functor.set_irls_variances( cost_functor.roi_models( pars ), reweight );
      result.by_likelihood = true;
    }//if( any ROI to reweight )
  }catch( std::exception & )
  {
    std::copy( begin(chi2_parameters), end(chi2_parameters), begin(parameters) );
    cost_functor.clear_irls_variances();
    result.by_likelihood = false;
    tl_fit_objective_diagnostics.fell_back_to_chi2 = true;
    tl_fit_objective_diagnostics.irls_converged = false;
  }//try / catch( IRLS refit )

  // For a joint fit with the active set: the parameters a bound blocks at the point reported, as the
  //  fit is now weighted - which a solve that was undone, above, does not change.
  if( joint && active_set )
    result.held_parameters = bound_blocked_parameters();

  {// For evaluation tools: the free parameters that ended on one of their bounds
    size_t num_on_bound = 0;
    for( size_t i = 0; i < num_fit_pars; ++i )
    {
      const vector<int> &constants = prob_setup.m_constant_parameters;
      if( std::find( begin(constants), end(constants), static_cast<int>(i) ) != end(constants) )
        continue;

      const auto on_bound = [&parameters, i]( const std::optional<double> &bound ) -> bool {
        return bound.has_value() && (fabs(parameters[i] - *bound) <= 1.0E-9*std::max( 1.0, fabs(*bound) ));
      };
      num_on_bound += (on_bound( prob_setup.m_lower_bounds[i] ) || on_bound( prob_setup.m_upper_bounds[i] )) ? 1 : 0;
    }
    tl_fit_objective_diagnostics.num_pars_on_bound += num_on_bound;
  }

  // Compute covariance
  cost_functor.m_ncalls = 0;

  ceres::Covariance::Options cov_options;
  cov_options.algorithm_type = ceres::CovarianceAlgorithmType::DENSE_SVD; //SPARSE_QR;

  // Some terms we are fitting may not matter much, so when computing the inverse of J'J, we will opt
  //  to drop all terms where the eigen value of that term, divided by the maximum eigenvalue is
  //  less than the condition number.  (`joint_fit_covariance(...)` does the same.)
  //  TODO: Currently leaving condition number at default 1e-14 - but what value is reasonable should be investigated
  cov_options.null_space_rank = -1;
  cov_options.min_reciprocal_condition_number = 1e-14;

  vector<double> uncertainties( num_fit_pars, 0.0 );
  double *uncertainties_ptr = uncertainties.data();
  vector<double> row_major_covariance;

  // For one ROI, Ceres' covariance of the one block; a joint fit's, from its block structure.
  std::unique_ptr<ceres::Covariance> covariance;
  if( !joint )
    covariance = make_unique<ceres::Covariance>( cov_options );
  vector<pair<const double*, const double*>> covariance_blocks;
  covariance_blocks.push_back( make_pair( pars, pars ) );

  // For the deviance residuals, the covariance comes from Fisher residuals at the fit's model; see
  //  `PeakFitDiffCostFunction::m_fisher_variances`.
  const bool fisher_covariance = (cost_functor.m_objective == FitObjective::PoissonAllInCeres);
  if( fisher_covariance )
    cost_functor.set_fisher_variances( cost_functor.roi_models( pars ) );

  // (the channel variances may have changed since the last solve - IRLS, or Fisher - so the point
  //  remembered from it is not used)
  if( cost_function )
    cost_function->forget_last_point();
  if( joint )
  {
    joint->forget_last_point();
    joint->set_values( parameters );
  }

  bool covariance_ok = false;
  if( joint )
  {
    try
    {
      covariance_ok = joint_fit_covariance( *joint, num_fit_pars, row_major_covariance );
    }catch( std::exception & )
    {
      covariance_ok = false;
    }

#if( PERFORM_DEVELOPER_CHECKS )
    // Against Ceres' covariance of the problem as one block (cubic in the number of parameters, so
    //  only for smaller problems).
    if( covariance_ok && ((num_fit_pars - prob_setup.m_constant_parameters.size()) <= 400) )
      check_joint_fit_covariance( cost_functor, prob_setup, parameters, cov_options, row_major_covariance );
#endif
  }else
  {
    covariance_ok = covariance->Compute( covariance_blocks, problem.get() );
  }

  if( fisher_covariance )
    cost_functor.set_fisher_variances( {} );

  // (the Fisher variances are gone again)
  if( cost_function )
    cost_function->forget_last_point();
  if( joint )
    joint->forget_last_point();

  if( !covariance_ok )
  {
#if( PRINT_VERBOSE_PEAK_FIT_LM_INFO )
    cerr << "run_ceres_fit: Failed to compute covariance!" << endl;
#endif
    uncertainties_ptr = nullptr;
    row_major_covariance.clear();
  }
  else
  {
    bool success = true;
    if( !joint )
    {
      row_major_covariance.resize( num_fit_pars * num_fit_pars );
      const vector<const double *> const_par_blocks( 1, pars );

      success = covariance->GetCovarianceMatrix( const_par_blocks, row_major_covariance.data() );
      assert( success );
    }

    if( success )
    {
      for( size_t i = 0; i < num_fit_pars; ++i )
      {
        if( row_major_covariance[i * num_fit_pars + i] > 0.0 )
          uncertainties[i] = sqrt( row_major_covariance[i * num_fit_pars + i] );
      }
    }
    else
    {
      uncertainties_ptr = nullptr;
      row_major_covariance.clear();
    }
  }//if( failed covariance ) / else

#if( PRINT_VERBOSE_PEAK_FIT_LM_INFO )
  cout << "run_ceres_fit: Took " << cost_functor.m_ncalls.load() << " calls to get covariance." << endl;
#endif

  const double *cov_ptr = row_major_covariance.empty() ? nullptr : row_major_covariance.data();
  vector<double> residuals( cost_functor.number_residuals(), 0.0 );
  result.final_peaks = cost_functor.parametersToPeaks<PeakDef,double>(
    parameters.data(), uncertainties_ptr, residuals.data(), cov_ptr, num_fit_pars );

  if( cov_ptr )
  {
    try
    {
      cost_functor.add_nonlinear_uncertainty_to_linear_pars( parameters.data(), row_major_covariance,
                                                             prob_setup, result.final_peaks );
    }catch( std::exception & )
    {
      // Keep the conditional uncertainties; the peaks are only changed once nothing can throw.
    }
  }

  result.parameters = std::move( parameters );
  result.uncertainties = std::move( uncertainties );
  result.row_major_covariance = std::move( row_major_covariance );

  return result;
}//run_ceres_fit(...)


/** Refits each ROI of a shared-skew joint fit on its own, with the skew held at the joint value; a
 refit is kept only if it lowers the ROI's fit statistic by more than 1.  ROIs with a peak not of
 `skew_type` (the VoigtPlusBortel exception) are left alone.

 Returns all the peaks, with the improved ROIs replaced, or empty if no ROI improved.
 */
static vector<PeakDef> polish_rois_at_joint_skew( const vector<PeakDef> &joint_peaks,
                                                  const shared_ptr<const SpecUtils::Measurement> &data,
                                                  const PeakFitUtils::CoarseResolutionType res_type,
                                                  const Wt::WFlags<PeakFitLMOptions> fit_options,
                                                  const PeakDef::SkewType skew_type,
                                                  const std::shared_ptr<const std::atomic<bool>> &cancel_flag )
{
  const size_t num_skew_pars = PeakDef::num_skew_parameters( skew_type );

  map<shared_ptr<const PeakContinuum>, vector<shared_ptr<const PeakDef>>> rois;
  for( const PeakDef &p : joint_peaks )
    rois[p.continuum()].push_back( make_shared<PeakDef>( p ) );

  bool any_improved = false;
  vector<PeakDef> answer;
  answer.reserve( joint_peaks.size() );

  for( auto &cont_peaks : rois )
  {
    vector<shared_ptr<const PeakDef>> &roi_peaks = cont_peaks.second;
    std::sort( begin(roi_peaks), end(roi_peaks), &PeakDef::lessThanByMeanShrdPtr );

    bool all_skew_type = true;
    vector<shared_ptr<const PeakDef>> held;
    for( const shared_ptr<const PeakDef> &p : roi_peaks )
    {
      all_skew_type = (all_skew_type && (p->skewType() == skew_type));
      const shared_ptr<PeakDef> copy = make_shared<PeakDef>( *p );
      for( size_t i = 0; i < num_skew_pars; ++i )
        copy->setFitFor( PeakDef::CoefficientType( static_cast<int>(PeakDef::SkewPar0) + static_cast<int>(i) ), false );
      held.push_back( copy );
    }

    vector<shared_ptr<const PeakDef>> refit;
    try
    {
      bool by_likelihood = false;
      if( all_skew_type )
        refit = fit_peaks_in_roi_imp( held, data, res_type, fit_options, cancel_flag, by_likelihood );

      const shared_ptr<const PeakContinuum> &cont = cont_peaks.first;
      const int lower_channel = static_cast<int>( data->find_gamma_channel( cont->lowerEnergy() ) );
      const int upper_channel = static_cast<int>( data->find_gamma_channel( cont->upperEnergy() ) );
      if( (refit.size() != roi_peaks.size())
         || ((roi_fit_statistic( refit, data, lower_channel, upper_channel, by_likelihood ) + 1.0)
              >= roi_fit_statistic( roi_peaks, data, lower_channel, upper_channel, by_likelihood )) )
      {
        refit.clear();
      }
    }catch( std::exception & )
    {
      refit.clear();
    }

    if( refit.empty() )
    {
      for( const shared_ptr<const PeakDef> &p : roi_peaks )
        answer.push_back( *p );
      continue;
    }

    any_improved = true;
    std::sort( begin(refit), end(refit), &PeakDef::lessThanByMeanShrdPtr );
    for( size_t peak_index = 0; peak_index < refit.size(); ++peak_index )
    {
      // Put back the skew's fit-for flags and (joint) uncertainties
      PeakDef peak = *refit[peak_index];
      const PeakDef &joint_peak = *roi_peaks[peak_index];
      for( size_t i = 0; i < num_skew_pars; ++i )
      {
        const auto ct = PeakDef::CoefficientType( static_cast<int>(PeakDef::SkewPar0) + static_cast<int>(i) );
        peak.setFitFor( ct, joint_peak.fitFor( ct ) );
        peak.set_uncertainty( joint_peak.uncertainty( ct ), ct );
      }
      answer.push_back( peak );
    }
  }//for( auto &cont_peaks : rois )

  if( !any_improved )
    answer.clear();

  // `rois` is keyed by the continuum's address, which differs from run to run; return the peaks in an
  //  order that does not.
  std::stable_sort( begin(answer), end(answer), &PeakDef::lessThanByMean );

  return answer;
}//polish_rois_at_joint_skew(...)


/** Whether the last solve of a joint fit with shared skew (`run_ceres_fit(...)` with the active set)
 held a shared skew value at its own limit - the end of its whole range (`PeakDef::skew_parameter_range`),
 not of a refinement window.
 */
static bool shared_skew_held_at_limit( const PeakFitDiffCostFunction &functor, const PeakDef::SkewType skew_type,
                                       const CeresFitResult &result )
{
  // The coefficient each value of the skew block is of: the skew values, then the upper-energy anchors
  //  of those that depend on energy (when the fit has that dependence)
  const size_t num_skew_pars = PeakDef::num_skew_parameters( skew_type );
  vector<PeakDef::CoefficientType> coefs;
  for( size_t i = 0; i < num_skew_pars; ++i )
    coefs.push_back( PeakDef::CoefficientType( static_cast<int>(PeakDef::SkewPar0) + static_cast<int>(i) ) );
  for( size_t i = 0; functor.m_fit_skew_energy_dependence && (i < num_skew_pars); ++i )
  {
    if( PeakDef::is_energy_dependent( skew_type, coefs[i] ) )
      coefs.push_back( coefs[i] );
  }

  const size_t num_skew_block = std::min( functor.skew_parameter_count(), coefs.size() );
  for( const int index : result.held_parameters )
  {
    if( (index < 0) || (static_cast<size_t>(index) >= num_skew_block)
       || (static_cast<size_t>(index) >= result.parameters.size()) )
      continue;

    double lower = 0.0, upper = 0.0, start = 0.0, step = 0.0;
    if( !PeakDef::skew_parameter_range( skew_type, coefs[index], lower, upper, start, step ) )
      continue;

    if( (skew_type == PeakDef::SkewType::DoubleBortel) && (coefs[index] == PeakDef::SkewPar1) )
      lower = std::max( lower, PeakFitDiffCostFunction::sm_min_second_tail_extra );

    const double value = result.parameters[index];
    if( (value <= (lower + 1.0E-9*std::max( 1.0, fabs(lower) )))
       || (value >= (upper - 1.0E-9*std::max( 1.0, fabs(upper) ))) )
      return true;
  }//for( loop over the held parameters )

  return false;
}//shared_skew_held_at_limit(...)


/** The statistic a joint fit minimizes, for its peaks `peaks` (by spectrum): the sum over the ROIs of
 the Poisson deviance of those fit by likelihood, and the chi2 of the others.  Which ROIs are fit by
 likelihood (the sparse ones, by default) is decided from `classify_by` - so two fits of the same
 ROIs are scored alike.
 */
static double joint_fit_statistic( const vector<vector<PeakDef>> &peaks, const vector<vector<PeakDef>> &classify_by,
                                   const vector<SpectrumPeaks> &spectra, const Wt::WFlags<PeakFitLMOptions> options,
                                   const PeakFitDiffCostFunction &functor )
{
  const bool all_by_likelihood = (functor.m_objective != FitObjective::NeymanChi2)
                                 || options.test( PeakFitLMOptions::ForcePoissonLikelihood );
  const bool none_by_likelihood = !all_by_likelihood
                                  && options.test( PeakFitLMOptions::NoSparseDataLikelihood );

  // The ROIs of a spectrum's peaks, in order of energy (so the sum is in the same order each run)
  const auto by_roi = []( const vector<PeakDef> &spec_peaks ) {
    map<shared_ptr<const PeakContinuum>, vector<shared_ptr<const PeakDef>>> rois;
    for( const PeakDef &p : spec_peaks )
      rois[p.continuum()].push_back( make_shared<PeakDef>( p ) );

    vector<pair<shared_ptr<const PeakContinuum>, vector<shared_ptr<const PeakDef>>>> ordered( begin(rois), end(rois) );
    std::stable_sort( begin(ordered), end(ordered), []( const auto &lhs, const auto &rhs ) -> bool {
      const double lhs_lower = lhs.first ? lhs.first->lowerEnergy() : 0.0;
      const double rhs_lower = rhs.first ? rhs.first->lowerEnergy() : 0.0;
      if( lhs_lower != rhs_lower )
        return lhs_lower < rhs_lower;
      const double lhs_upper = lhs.first ? lhs.first->upperEnergy() : 0.0;
      const double rhs_upper = rhs.first ? rhs.first->upperEnergy() : 0.0;
      if( lhs_upper != rhs_upper )
        return lhs_upper < rhs_upper;
      return (lhs.second.empty() || rhs.second.empty()) ? false : (lhs.second.front()->mean() < rhs.second.front()->mean());
    } );
    return ordered;
  };

  double total = 0.0;
  for( size_t spec_index = 0; (spec_index < peaks.size()) && (spec_index < spectra.size()); ++spec_index )
  {
    const shared_ptr<const SpecUtils::Measurement> &data = spectra[spec_index].data;

    set<pair<double,double>> sparse_rois;  //by energy range
    if( !all_by_likelihood && !none_by_likelihood && (spec_index < classify_by.size()) )
    {
      for( const auto &roi : by_roi( classify_by[spec_index] ) )
      {
        if( roi.first && is_sparse_roi( roi.second, data ) )
          sparse_rois.insert( { roi.first->lowerEnergy(), roi.first->upperEnergy() } );
      }
    }//if( which ROIs are fit by likelihood depends on the data )

    for( const auto &roi : by_roi( peaks[spec_index] ) )
    {
      const shared_ptr<const PeakContinuum> &cont = roi.first;
      if( !cont )
        continue;
      const int lower_channel = static_cast<int>( data->find_gamma_channel( cont->lowerEnergy() ) );
      const int upper_channel = static_cast<int>( data->find_gamma_channel( cont->upperEnergy() ) );
      const bool by_likelihood = all_by_likelihood
                                 || (sparse_rois.count( { cont->lowerEnergy(), cont->upperEnergy() } ) > 0);
      total += roi_fit_statistic( roi.second, data, lower_channel, upper_channel, by_likelihood );
    }
  }//for( loop over spectra )

  return total;
}//joint_fit_statistic(...)


/** The significance tests and cleanup of a fit's peaks, for one spectrum: removes peaks that are not
 significant (per `stat_threshold` and `hypothesis_threshold`), and the worse of any two peaks within one
 sigma of each other, then adds back the data-defined peaks.  `joint_skew_fit` is if the peaks are from a
 fit with shared skew (Mode B of `fit_peaks_in_spectrum_LM(...)`), whose ROIs fit by likelihood are not
 reported, so are taken to be the sparse ones; otherwise `likelihood_rois` are the ROIs fit by likelihood.

 Sets `results.status` Success, `results.fit_peaks`, and adds to `results.lost_peaks`.
 */
static void finalize_spectrum_fit( vector<shared_ptr<const PeakDef>> all_fit_peaks,
                                   const vector<shared_ptr<const PeakDef>> &datadefined_peaks,
                                   const shared_ptr<const SpecUtils::Measurement> &data,
                                   const double stat_threshold,
                                   const double hypothesis_threshold,
                                   const bool joint_skew_fit,
                                   const set<const PeakContinuum *> &likelihood_rois,
                                   const Wt::WFlags<PeakFitLMOptions> fit_options,
                                   const std::function<bool(const PeakDef &,const PeakDef &)> &may_remove_close_pair,
                                   FitPeaksResults &results )
{
  // Apply significance testing - mirroring fit_peaks_LM
  vector<double> num_sigmas = (stat_threshold > 0.0)
       ? detection_significances( all_fit_peaks, data, fit_options.test( PeakFitLMOptions::NoSparseDataLikelihood ) )
       : vector<double>( all_fit_peaks.size(), 999.0 );
  for( size_t i = 0; i < all_fit_peaks.size(); )
  {
    const shared_ptr<const PeakDef> &peak = all_fit_peaks[i];

    // Dont remove peaks whose amplitudes we arent fitting
    if( !peak->fitFor( PeakDef::GaussAmplitude ) )
    {
      ++i;
      continue;
    }

    const double num_sigma = num_sigmas[i];
    const bool is_sig = (stat_threshold <= 0.0) || (num_sigma >= stat_threshold);

    // A joint (Mode B) fit does not report which ROIs its IRLS refit; they are the sparse ones.
    bool by_likelihood = likelihood_rois.count( peak->continuum().get() ) > 0;
    if( joint_skew_fit && (hypothesis_threshold > 0.0)
       && !fit_options.test( PeakFitLMOptions::NoSparseDataLikelihood ) )
    {
      vector<shared_ptr<const PeakDef>> roi_peaks;
      for( const shared_ptr<const PeakDef> &p : all_fit_peaks )
      {
        if( p->continuum() == peak->continuum() )
          roi_peaks.push_back( p );
      }
      by_likelihood = is_sparse_roi( roi_peaks, data );
    }//if( Mode B )

    const double dummy_stat_thresh = 0.0;
    const bool significant = chi2_significance_test( *peak, dummy_stat_thresh, hypothesis_threshold, {}, data, by_likelihood );

    if( !is_sig || !significant )
    {
      results.lost_peaks.push_back( peak );
      all_fit_peaks.erase( all_fit_peaks.begin() + i );
      num_sigmas.erase( num_sigmas.begin() + i );
    }
    else
    {
      ++i;
    }
  }//for( significance testing )

  // Remove peaks whose means are within 1 sigma of each other
  std::sort( begin(all_fit_peaks), end(all_fit_peaks), &PeakDef::lessThanByMeanShrdPtr );

  for( size_t i = 1; i < all_fit_peaks.size(); ++i )
  {
    const shared_ptr<const PeakDef> &this_peak = all_fit_peaks[i - 1];
    const shared_ptr<const PeakDef> &next_peak = all_fit_peaks[i];

    if( !this_peak->fitFor( PeakDef::GaussAmplitude ) )
      continue;

    const double min_sigma = std::min( this_peak->sigma(), next_peak->sigma() );
    const double mean_diff = next_peak->mean() - this_peak->mean();

    if( ((mean_diff / min_sigma) < 1.0)
        && (!may_remove_close_pair || may_remove_close_pair(*this_peak, *next_peak)) )
    {
      // Remove the peak with the worse chi2
      if( this_peak->chi2dof() > next_peak->chi2dof() )
      {
        results.lost_peaks.push_back( this_peak );
        all_fit_peaks.erase( all_fit_peaks.begin() + static_cast<ptrdiff_t>(i - 1) );
      }
      else
      {
        results.lost_peaks.push_back( next_peak );
        all_fit_peaks.erase( all_fit_peaks.begin() + static_cast<ptrdiff_t>(i) );
      }
      i = (i > 1) ? (i - 1) : 0;
    }
  }//for( removing duplicate peaks )

  // Add back data-defined peaks
  if( !datadefined_peaks.empty() )
  {
    all_fit_peaks.insert( end(all_fit_peaks), begin(datadefined_peaks), end(datadefined_peaks) );
    std::sort( begin(all_fit_peaks), end(all_fit_peaks), &PeakDef::lessThanByMeanShrdPtr );
  }

  results.status = FitPeaksResults::FitPeaksResultsStatus::Success;
  results.fit_peaks = std::move( all_fit_peaks );
}//finalize_spectrum_fit(...)


std::optional<double> FitPeaksResults::SkewRelation::value_at( const size_t index, const double energy ) const
{
  if( index >= sm_max_num_skew_pars )
    return std::nullopt;

  if( energy_dependent_skew_pars[index].has_value() )
  {
    const pair<double,double> &lower_upper = energy_dependent_skew_pars[index].value();
    if( !energy_range.has_value() || !(energy_range->second > energy_range->first) )
      return lower_upper.first;

    // Written so the anchors give back exactly the fit values
    const double frac = (energy - energy_range->first) / (energy_range->second - energy_range->first);
    return (1.0 - frac)*lower_upper.first + frac*lower_upper.second;
  }//if( energy dependent )

  if( non_energy_dependent_skew_pars[index].has_value() )
    return non_energy_dependent_skew_pars[index]->first;

  return std::nullopt;
}//FitPeaksResults::SkewRelation::value_at(...)


MultiSpectrumFitResults fit_peaks_in_spectra_LM( const vector<SpectrumPeaks> &spectra,
                                                 const double stat_threshold,
                                                 const double hypothesis_threshold,
                                                 const std::optional<PeakFitUtils::CoarseResolutionType> resolution_type,
                                                 const PeakDef::SkewType target_skew,
                                                 const Wt::WFlags<PeakFitLMOptions> fit_options,
                                                 const std::function<bool(const PeakDef &,const PeakDef &)>
                                                   &may_remove_close_pair,
                                                 const std::shared_ptr<const std::atomic<bool>> &cancel_flag ) noexcept
{
  MultiSpectrumFitResults results;

  try
  {
    const size_t num_spectra = spectra.size();
    if( !num_spectra )
      throw runtime_error( "no spectra." );

    // Separate each spectrum's data-defined (non-Gaussian) peaks from its Gaussian peaks, which are
    //  deep copied (with new continua) so we dont modify the inputs, and no two spectra share a ROI.
    vector<vector<shared_ptr<const PeakDef>>> gauss_peaks( num_spectra ), datadefined_peaks( num_spectra );
    size_t num_gauss_peaks = 0;
    for( size_t spec_index = 0; spec_index < num_spectra; ++spec_index )
    {
      const shared_ptr<const SpecUtils::Measurement> &data = spectra[spec_index].data;
      if( !data || !data->gamma_counts() || data->gamma_counts()->empty() )
        throw runtime_error( "invalid data for spectrum " + std::to_string(spec_index) + "." );

      for( const shared_ptr<const PeakDef> &p : spectra[spec_index].peaks )
      {
        if( p->gausPeak() )
          gauss_peaks[spec_index].push_back( p );
        else
          datadefined_peaks[spec_index].push_back( p );
      }

      local_unique_copy_continuum( gauss_peaks[spec_index] );
      num_gauss_peaks += gauss_peaks[spec_index].size();
    }//for( loop over spectra )

    results.spectra.resize( num_spectra );

    if( !num_gauss_peaks )
    {
      // No Gaussian peaks to fit - just return data-defined peaks as-is
      for( size_t spec_index = 0; spec_index < num_spectra; ++spec_index )
      {
        results.spectra[spec_index].status = FitPeaksResults::FitPeaksResultsStatus::Success;
        results.spectra[spec_index].fit_peaks = datadefined_peaks[spec_index];
      }
      results.status = FitPeaksResults::FitPeaksResultsStatus::Success;
      return results;
    }//if( !num_gauss_peaks )

    // Determine detector resolution type, from the first spectrum with peaks to fit
    PeakFitUtils::CoarseResolutionType res_type = PeakFitUtils::CoarseResolutionType::Unknown;
    if( resolution_type.has_value() )
    {
      res_type = *resolution_type;
    }else
    {
      for( size_t spec_index = 0; spec_index < num_spectra; ++spec_index )
      {
        if( !gauss_peaks[spec_index].empty() )
        {
          res_type = PeakFitUtils::coarse_resolution_from_peaks( gauss_peaks[spec_index], spectra[spec_index].data );
          break;
        }
      }
    }//if( resolution_type.has_value() ) / else

    // Set skew type on all peaks (with VoigtPlusBortel exception)
    vector<SpectrumPeaks> to_fit( num_spectra );
    for( size_t spec_index = 0; spec_index < num_spectra; ++spec_index )
    {
      to_fit[spec_index].data = spectra[spec_index].data;

      for( const shared_ptr<const PeakDef> &p : gauss_peaks[spec_index] )
      {
        shared_ptr<PeakDef> newpeak = make_shared<PeakDef>( *p );

        const bool keep_voigt = (newpeak->skewType() == PeakDef::SkewType::VoigtPlusBortel)
          && ((target_skew == PeakDef::SkewType::Bortel) || (target_skew == PeakDef::SkewType::GaussPlusBortel));

        if( !keep_voigt && (newpeak->skewType() != target_skew) )
        {
          newpeak->setSkewType( target_skew );

          // Set default starting values, and fit the skew parameters that are fit by default
          const size_t num_skew_pars = PeakDef::num_skew_parameters( target_skew );
          for( size_t i = 0; i < num_skew_pars; ++i )
          {
            const PeakDef::CoefficientType ct
              = PeakDef::CoefficientType( static_cast<int>(PeakDef::SkewPar0) + static_cast<int>(i) );
            double lower, upper, start, dx;
            PeakDef::skew_parameter_range( target_skew, ct, lower, upper, start, dx );
            newpeak->set_coefficient( start, ct );
            newpeak->setFitFor( ct, PeakDef::skew_parameter_fit_by_default( target_skew, ct ) );
          }

          if( fit_options.test( PeakFitLMOptions::RefineHalfMaxLocation ) )
            keep_half_max_location( *newpeak, *p );
        }
        // else if peak already had the target skew type, preserve its fitFor settings

        to_fit[spec_index].peaks.push_back( newpeak );
      }//for( each gauss peak )
    }//for( loop over spectra )

    // The options actually fit with, for all the spectra - so the per-ROI polish below fits each ROI
    //  the same way the joint fit did.
    const Wt::WFlags<PeakFitLMOptions> options = effective_options( fit_options, to_fit );

    const auto was_cancelled = [&cancel_flag]() -> bool {
      return cancel_flag && cancel_flag->load( std::memory_order_relaxed );
    };

    vector<vector<PeakDef>> joint_peaks;
    FitPeaksResults::SkewRelation skew_rel;
    bool have_skew_relation = false;

    {// Begin joint fit
      // The joint fit: the fit of all the ROIs together, then the per-ROI polish (and the joint fit
      //  again from it).  Leaves the peaks by spectrum in `fit_peaks`, and the joint fit kept in
      //  `fit_result`.  Throws if cancelled.
      const auto fit_jointly = [&]( PeakFitDiffCostFunction &cost_functor, const bool active_set,
                                    vector<vector<PeakDef>> &fit_peaks, CeresFitResult &fit_result ) {
        CeresFitResult ceres_result = run_ceres_fit( cost_functor, num_gauss_peaks, cancel_flag, active_set );
        if( ceres_result.cancelled )
          throw runtime_error( "fit cancelled." );

        vector<vector<PeakDef>> joint_peaks = cost_functor.peaks_by_spectrum( std::move(ceres_result.final_peaks) );

        // The joint fit can leave a ROI stuck in a poor state - e.g., one peak of a close doublet slid
        //  toward its neighbor while the shared skew was far from its final value (AEGIS Eu-152 45/46 keV
        //  doublet: chi2 41, against 18.7 at the same skew).  So refit each ROI with the joint skew held,
        //  and if any improved, run the joint fit again from there, keeping whichever is better.
        if( (cost_functor.m_rois.size() > 1) && (PeakDef::num_skew_parameters( target_skew ) > 0)
           && !options.test( PeakFitLMOptions::IndependentSkewValues ) )
        {
          try
          {
            bool any_polished = false;
            vector<vector<PeakDef>> polished( num_spectra );
            for( size_t spec_index = 0; spec_index < num_spectra; ++spec_index )
            {
              if( !joint_peaks[spec_index].empty() )
                polished[spec_index] = polish_rois_at_joint_skew( joint_peaks[spec_index], spectra[spec_index].data,
                                                                 res_type, options, target_skew, cancel_flag );
              if( polished[spec_index].empty() )
                polished[spec_index] = joint_peaks[spec_index];
              else
                any_polished = true;
            }//for( loop over spectra )

            if( any_polished && !was_cancelled() )
            {
              vector<SpectrumPeaks> polished_ptrs( num_spectra );
              for( size_t spec_index = 0; spec_index < num_spectra; ++spec_index )
              {
                polished_ptrs[spec_index].data = spectra[spec_index].data;
                for( const PeakDef &p : polished[spec_index] )
                  polished_ptrs[spec_index].peaks.push_back( make_shared<PeakDef>( p ) );
              }

              PeakFitDiffCostFunction refit_functor( polished_ptrs, target_skew, res_type, options );
              const size_t num_skew_block = cost_functor.skew_parameter_count();
              assert( refit_functor.skew_parameter_count() == num_skew_block );
              refit_functor.m_skew_block_start.assign( begin(ceres_result.parameters),
                                                       begin(ceres_result.parameters) + num_skew_block );

              CeresFitResult refit_result = run_ceres_fit( refit_functor, num_gauss_peaks, cancel_flag, active_set );
              if( refit_result.cancelled )
                throw runtime_error( "fit cancelled." );

              const size_t num_refit_peaks = refit_result.final_peaks.size();
              vector<vector<PeakDef>> refit_peaks = refit_functor.peaks_by_spectrum( std::move(refit_result.final_peaks) );

              double refit_chi2 = 0.0, polished_chi2 = 0.0;
              for( size_t spec_index = 0; spec_index < num_spectra; ++spec_index )
              {
                vector<shared_ptr<const PeakDef>> refit_spec_ptrs;
                for( const PeakDef &p : refit_peaks[spec_index] )
                  refit_spec_ptrs.push_back( make_shared<PeakDef>( p ) );

                if( !refit_spec_ptrs.empty() )
                  refit_chi2 += chi2_for_region( refit_spec_ptrs, spectra[spec_index].data, 0, 0 );
                if( !polished_ptrs[spec_index].peaks.empty() )
                  polished_chi2 += chi2_for_region( polished_ptrs[spec_index].peaks, spectra[spec_index].data, 0, 0 );
              }//for( loop over spectra )

              if( (num_refit_peaks == num_gauss_peaks) && (refit_chi2 <= polished_chi2) )
              {
                joint_peaks = std::move( refit_peaks );
                ceres_result = std::move( refit_result );
              }else
              {
                // The skew relation (ceres_result.parameters) is unchanged by the polish
                joint_peaks = std::move( polished );
              }
            }//if( any_polished )
          }catch( std::exception &e )
          {
  #if( PRINT_VERBOSE_PEAK_FIT_LM_INFO )
            cerr << "fit_peaks_in_spectra_LM: per-ROI polish failed: " << e.what() << endl;
  #endif
          }
        }//if( a shared skew over multiple ROIs )

        if( was_cancelled() )
          throw runtime_error( "fit cancelled." );

        fit_peaks = std::move( joint_peaks );
        fit_result = std::move( ceres_result );
      };//fit_jointly

      // PeakFitDiffCostFunction handles VoigtPlusBortel exception and multi-ROI grouping internally
      PeakFitDiffCostFunction cost_functor( to_fit, target_skew, res_type, options );
      CeresFitResult ceres_result;
      fit_jointly( cost_functor, true, joint_peaks, ceres_result );

      // The active set (see `run_ceres_fit(...)`) converges to a constrained minimum.  When that holds a
      //  shared skew value at its own limit (e.g., a tail at zero), the fit without it - which keeps
      //  taking steps that can leave the limit - has been seen to end in a lower one (2026-11: an
      //  ExGauss fit with both tail values at zero, 89 lower; a 235U ExpGaussExp fit, 28 lower).  So
      //  then the fit is also made without the active set, and the better kept.
      //
      //  What it cost and bought, 2026-11 (107 fits of JRC and other HPGe spectra, joint and Make DRF;
      //  see scratch/20261128_joint_fit_work/3_joint_converge/BEFORE_AFTER.md - local, not in git):
      //   - Fires in 40 of the 107 (17 of 19 DSCB, 6 GADRAS, 8 ExpGaussExp, 5 ExGauss, 4 GaussExp),
      //     as with the window gone many skew values end on their own limits.  Changes 3, all lower:
      //     the 89 and 28 above, and a 0.09.  Of 58 second fits, 3 were kept.
      //   - Costs +49 % line-search steps over the fit without it; a fit it fires on takes up to
      //     1.5-2.3x Phase 5's time (all together still ~0.7x Phase 5's).  In Make DRF it fires in
      //     15 of 32 fits, every round it is called, and changed none (e.g., at 6 cm DSCB 0.6 -> 4.1 s).
      //   - Alternatives measured: firing only when the value sits at its "no skew" limit
      //     (`PeakDef::skew_no_skew_value`) gave the same results on all 107, firing in 19, +16 % -
      //     but lost gains on synthetic shape-mismatch fits (DSCB with n at 100: 5023 -> 5676);
      //     skipping it after Make DRF's first round was not measured.  Kept as is, the more general
      //     test, for robustness.
      if( shared_skew_held_at_limit( cost_functor, target_skew, ceres_result ) )
      {
        try
        {
          PeakFitDiffCostFunction other_functor( to_fit, target_skew, res_type, options );
          vector<vector<PeakDef>> other_peaks;
          CeresFitResult other_result;
          fit_jointly( other_functor, false, other_peaks, other_result );

          const auto num_peaks = []( const vector<vector<PeakDef>> &by_spectrum ) -> size_t {
            size_t n = 0;
            for( const vector<PeakDef> &peaks : by_spectrum )
              n += peaks.size();
            return n;
          };

          if( (num_peaks( other_peaks ) == num_peaks( joint_peaks ))
             && (joint_fit_statistic( other_peaks, joint_peaks, spectra, options, cost_functor )
                 < joint_fit_statistic( joint_peaks, joint_peaks, spectra, options, cost_functor )) )
          {
            joint_peaks = std::move( other_peaks );
            ceres_result = std::move( other_result );
          }
        }catch( std::exception & )
        {
          // Keep the active-set fit (cancellation is checked just below)
        }
      }//if( a shared skew value is held at its limit )

      if( was_cancelled() )
        throw runtime_error( "fit cancelled." );

      // Extract SkewRelation if applicable
      const size_t num_skew_pars = PeakDef::num_skew_parameters( target_skew );
      have_skew_relation = (cost_functor.m_rois.size() > 1)
        && !options.test( PeakFitLMOptions::IndependentSkewValues )
        && (num_skew_pars > 0);

      if( have_skew_relation )
      {
        skew_rel.skew_type = target_skew;
        skew_rel.energy_range = std::make_pair( cost_functor.m_skew_anchor_lower_energy,
                                                cost_functor.m_skew_anchor_upper_energy );

        size_t upper_offset = num_skew_pars;
        for( size_t i = 0; i < num_skew_pars; ++i )
        {
          const PeakDef::CoefficientType ct
            = PeakDef::CoefficientType( static_cast<int>(PeakDef::SkewPar0) + static_cast<int>(i) );

          if( PeakDef::is_energy_dependent( target_skew, ct ) && cost_functor.m_fit_skew_energy_dependence )
          {
            skew_rel.energy_dependent_skew_pars[i]
              = std::make_pair( ceres_result.parameters[i], ceres_result.parameters[upper_offset] );
            upper_offset += 1;
          }
          else
          {
            skew_rel.non_energy_dependent_skew_pars[i]
              = std::make_pair( ceres_result.parameters[i], ceres_result.uncertainties[i] );
          }
        }//for( each skew parameter )
      }//if( have_skew_relation )
    }// End joint fit

    // Significance tests, and cleanup, for each spectrum on its own
    const set<const PeakContinuum *> likelihood_rois;  // Not reported by a joint fit
    for( size_t spec_index = 0; spec_index < num_spectra; ++spec_index )
    {
      vector<shared_ptr<const PeakDef>> all_fit_peaks;
      all_fit_peaks.reserve( joint_peaks[spec_index].size() );
      for( PeakDef &peak : joint_peaks[spec_index] )
        all_fit_peaks.push_back( make_shared<PeakDef>( std::move(peak) ) );

      finalize_spectrum_fit( std::move(all_fit_peaks), datadefined_peaks[spec_index], spectra[spec_index].data,
                             stat_threshold, hypothesis_threshold, true, likelihood_rois, fit_options,
                             may_remove_close_pair, results.spectra[spec_index] );
    }//for( loop over spectra )

    if( have_skew_relation )
      results.skew_relation = skew_rel;
    results.status = FitPeaksResults::FitPeaksResultsStatus::Success;
  }catch( std::exception &e )
  {
    results.status = FitPeaksResults::FitPeaksResultsStatus::Failure;
    results.error_message = string( "fit_peaks_in_spectra_LM: " ) + e.what();
    results.spectra.clear();
    results.skew_relation.reset();

#if( PRINT_VERBOSE_PEAK_FIT_LM_INFO || !defined(NDEBUG) )
    cerr << results.error_message << endl;
#endif
  }//try / catch

  return results;
}//fit_peaks_in_spectra_LM(...)


void keep_half_max_location( PeakDef &peak, const PeakDef &before )
{
  if( !peak.gausPeak() || !before.gausPeak() || !peak.fitFor( PeakDef::Mean ) )
    return;

  const double moved = PeakFitDiffCostFunction::half_max_location( before )
                       - PeakFitDiffCostFunction::half_max_location( peak );
  peak.setMean( peak.mean() + moved );
}//void keep_half_max_location( PeakDef &peak, const PeakDef &before )


/** Whether a small refinement that started from `starts` stopped `peak` at the most it lets a width grow. */
static bool width_at_refinement_limit( const PeakDef &peak, const vector<shared_ptr<const PeakDef>> &starts )
{
  const double location = PeakFitDiffCostFunction::half_max_location( peak );

  shared_ptr<const PeakDef> nearest;
  double nearest_distance = 0.0;
  for( const shared_ptr<const PeakDef> &start : starts )
  {
    if( !start->gausPeak() )
      continue;

    const double distance = fabs( PeakFitDiffCostFunction::half_max_location( *start ) - location );
    if( !nearest || (distance < nearest_distance) )
    {
      nearest = start;
      nearest_distance = distance;
    }
  }//for( loop over the peaks it may have started from )

  return nearest && (peak.sigma() > 0.99*PeakFitDiffCostFunction::sm_small_refine_max_widening*nearest->sigma());
}//width_at_refinement_limit(...)


SharedSkewFitResults fit_shared_skew_LM( const vector<SpectrumPeaks> &spectra,
                                         const std::optional<PeakFitUtils::CoarseResolutionType> resolution_type,
                                         const PeakDef::SkewType skew_type,
                                         const double lower_energy,
                                         const double upper_energy,
                                         const std::shared_ptr<const std::atomic<bool>> &cancel_flag ) noexcept
{
  SharedSkewFitResults answer;
  answer.skew_type = skew_type;

  const size_t num_params = PeakDef::num_skew_parameters( skew_type );
  answer.skew_values.resize( num_params );

  vector<SpectrumPeaks> to_fit = spectra;

  // The fit is made again, from where it got to, until the skew no longer moves and the widths are no
  //  longer stopped by how far a refinement lets them grow (e.g., of peaks that came with a longer tail
  //  than they now get, so are too narrow).
  //
  // For ExGauss tails, whose peaks go along with the tail, one fit does.  Except of a single ROI, as its
  //  skew is only refined too; or when most of a peak is in a tail longer than about 4.5 sigma, which puts
  //  its mean over 1.5 sigma from where it is seen to be: the Gaussian fit it started from is then too far
  //  off.
  //
  // A few insignificant peaks can have any width, so it is what more than a quarter of the peaks do.
  const bool half_max = PeakDists::has_exgauss_tail( skew_type );
  const double max_one_fit_offset = 1.5;  //sigma
  const auto are_few = []( const size_t num, const size_t num_total ) -> bool { return (4*num) <= num_total; };

  Wt::WFlags<PeakFitLMOptions> options = SmallRefinementOnly;
  if( half_max )
    options |= RefineHalfMaxLocation;

  const size_t max_rounds = 8;
  for( size_t round = 0; round < max_rounds; ++round )
  {
    MultiSpectrumFitResults results = fit_peaks_in_spectra_LM( to_fit, 0.0, 0.0, resolution_type, skew_type,
                                                               options, {}, cancel_flag );

    if( (results.status != FitPeaksResults::FitPeaksResultsStatus::Success)
        || (results.spectra.size() != spectra.size()) )
    {
      // What an earlier round found stands
      if( !round )
        answer.fit = std::move( results );
      answer.converged = false;
      break;
    }//if( the fit failed )

    answer.fit = std::move( results );

    // (a single ROI has no skew relation: all its peaks have the same values)
    shared_ptr<const PeakDef> skew_peak;
    size_t num_peaks = 0, num_far_off = 0, num_width_limited = 0;
    for( size_t i = 0; i < answer.fit.spectra.size(); ++i )
    {
      for( const shared_ptr<const PeakDef> &peak : answer.fit.spectra[i].fit_peaks )
      {
        if( !peak || !peak->gausPeak() || (peak->skewType() != skew_type) )
          continue;

        if( !skew_peak )
          skew_peak = peak;
        const double offset = peak->mean() - PeakFitDiffCostFunction::half_max_location( *peak );
        num_peaks += 1;
        num_far_off += (offset > max_one_fit_offset*peak->sigma());
        num_width_limited += width_at_refinement_limit( *peak, to_fit[i].peaks );
      }
    }//for( loop over the spectra fit )

    bool moved = false;
    for( size_t p = 0; p < num_params; ++p )
    {
      const PeakDef::CoefficientType coef = PeakDef::CoefficientType( PeakDef::SkewPar0 + p );

      std::optional<pair<double,double>> lower_upper;
      const std::optional<FitPeaksResults::SkewRelation> &relation = answer.fit.skew_relation;
      if( relation.has_value() && (relation->skew_type == skew_type) )
      {
        const std::optional<double> lower = relation->value_at( p, lower_energy );
        const std::optional<double> upper = relation->value_at( p, upper_energy );
        if( lower.has_value() && upper.has_value() )
          lower_upper = make_pair( lower.value(), upper.value() );
      }

      if( !lower_upper.has_value() && skew_peak )
        lower_upper = make_pair( skew_peak->coefficient( coef ), skew_peak->coefficient( coef ) );

      // Taking the fit to the energies asked for can extrapolate, if the peaks span less
      double range_lower = 0.0, range_upper = 0.0, start_val = 0.0, step_size = 0.0;
      if( lower_upper.has_value()
          && PeakDef::skew_parameter_range( skew_type, coef, range_lower, range_upper, start_val, step_size ) )
      {
        lower_upper->first = std::clamp( lower_upper->first, range_lower, range_upper );
        lower_upper->second = std::clamp( lower_upper->second, range_lower, range_upper );
      }

      std::optional<pair<double,double>> &value = answer.skew_values[p];
      if( lower_upper.has_value() != value.has_value() )
      {
        moved = true;
      }else if( lower_upper.has_value() )
      {
        const double tolerance = 0.005 * std::max( 1.0, std::max( fabs( value->first ), fabs( value->second ) ) );
        moved = moved || (fabs( lower_upper->first - value->first ) > tolerance)
                      || (fabs( lower_upper->second - value->second ) > tolerance);
      }

      value = lower_upper;
    }//for( loop over the skew parameters )

    const bool one_fit_does = half_max && !round && answer.fit.skew_relation.has_value()
                              && are_few( num_far_off, num_peaks );
    if( (!moved || one_fit_does) && are_few( num_width_limited, num_peaks ) )
      break;

    if( (round + 1) == max_rounds )
      answer.converged = false;

    // The next round starts from what this one found (a peak the fit dropped is no longer fit to)
    for( size_t i = 0; i < to_fit.size(); ++i )
      to_fit[i].peaks = answer.fit.spectra[i].fit_peaks;
  }//for( rounds of the fit )

  return answer;
}//fit_shared_skew_LM(...)


FitPeaksResults fit_peaks_in_spectrum_LM( const vector<shared_ptr<const PeakDef>> input_peaks,
                                          shared_ptr<const SpecUtils::Measurement> data,
                                          const double stat_threshold,
                                          const double hypothesis_threshold,
                                          const std::optional<PeakFitUtils::CoarseResolutionType> resolution_type,
                                          const std::optional<PeakDef::SkewType> skew_type,
                                          const Wt::WFlags<PeakFitLMOptions> fit_options,
                                          const std::function<bool(const PeakDef &,const PeakDef &)>
                                            &may_remove_close_pair ) throw()
{
  FitPeaksResults results;

  try
  {
    if( !data || !data->gamma_counts() || data->gamma_counts()->empty() )
    {
      results.status = FitPeaksResults::FitPeaksResultsStatus::Failure;
      results.error_message = "fit_peaks_in_spectrum_LM: invalid spectrum data.";
      return results;
    }

    if( input_peaks.empty() )
    {
      results.status = FitPeaksResults::FitPeaksResultsStatus::Failure;
      results.error_message = "fit_peaks_in_spectrum_LM: no input peaks.";
      return results;
    }

    if( skew_type.has_value() )
    {
      // Mode B: skew_type is specified - fit all ROIs simultaneously with shared/related skew; this is
      //  the joint fit over spectra, for a single spectrum.
      const MultiSpectrumFitResults joint = fit_peaks_in_spectra_LM( { SpectrumPeaks{ data, input_peaks } },
                                  stat_threshold, hypothesis_threshold, resolution_type, *skew_type,
                                  fit_options, may_remove_close_pair );
      if( joint.status != FitPeaksResults::FitPeaksResultsStatus::Success )
      {
        results.status = FitPeaksResults::FitPeaksResultsStatus::Failure;
        results.error_message = joint.error_message;
        return results;
      }

      assert( joint.spectra.size() == 1 );
      results = joint.spectra.at( 0 );
      results.skew_relation = joint.skew_relation;
      return results;
    }//if( skew_type.has_value() )

    // Mode A: skew_type is nullopt - fit each ROI independently

    // Separate data-defined (non-Gaussian) peaks from Gaussian peaks
    vector<shared_ptr<const PeakDef>> gauss_peaks;
    vector<shared_ptr<const PeakDef>> datadefined_peaks;
    gauss_peaks.reserve( input_peaks.size() );

    for( const shared_ptr<const PeakDef> &p : input_peaks )
    {
      if( p->gausPeak() )
        gauss_peaks.push_back( p );
      else
        datadefined_peaks.push_back( p );
    }

    if( gauss_peaks.empty() )
    {
      // No Gaussian peaks to fit - just return data-defined peaks as-is
      results.status = FitPeaksResults::FitPeaksResultsStatus::Success;
      results.fit_peaks = datadefined_peaks;
      return results;
    }

    // Determine detector resolution type
    const PeakFitUtils::CoarseResolutionType res_type = resolution_type.has_value()
      ? *resolution_type
      : PeakFitUtils::coarse_resolution_from_peaks( gauss_peaks, data );

    // Deep copy all Gaussian peaks so we dont modify the inputs
    local_unique_copy_continuum( gauss_peaks );

    vector<shared_ptr<const PeakDef>> all_fit_peaks;

    // The ROIs fit by Poisson likelihood, whose peaks' significance tests use deviances.
    set<const PeakContinuum *> likelihood_rois;

    //  Group peaks by shared continuum
    map<shared_ptr<const PeakContinuum>, vector<shared_ptr<const PeakDef>>> cont_to_peaks;
    for( const shared_ptr<const PeakDef> &p : gauss_peaks )
      cont_to_peaks[p->continuum()].push_back( p );

    for( const auto &kv : cont_to_peaks )
    {
      try
      {
        bool by_likelihood = false;
        const vector<shared_ptr<const PeakDef>> roi_result
          = fit_peaks_in_roi_imp( kv.second, data, res_type, fit_options, nullptr, by_likelihood );
        if( by_likelihood && !roi_result.empty() )
          likelihood_rois.insert( roi_result.front()->continuum().get() );
        all_fit_peaks.insert( end(all_fit_peaks), begin(roi_result), end(roi_result) );
      }
      catch( std::exception &e )
      {
#if( PRINT_VERBOSE_PEAK_FIT_LM_INFO )
        cerr << "fit_peaks_in_spectrum_LM: ROI fit failed: " << e.what() << endl;
#endif
        // If a ROI fails, keep the original peaks for that ROI
        all_fit_peaks.insert( end(all_fit_peaks), begin(kv.second), end(kv.second) );
      }
    }//for( each ROI group )

    finalize_spectrum_fit( std::move(all_fit_peaks), datadefined_peaks, data, stat_threshold,
                           hypothesis_threshold, false, likelihood_rois, fit_options,
                           may_remove_close_pair, results );
  }
  catch( std::exception &e )
  {
    results.status = FitPeaksResults::FitPeaksResultsStatus::Failure;
    results.error_message = string( "fit_peaks_in_spectrum_LM: " ) + e.what();

#if( PRINT_VERBOSE_PEAK_FIT_LM_INFO || !defined(NDEBUG) )
    cerr << results.error_message << endl;
#endif
  }

  return results;
}//fit_peaks_in_spectrum_LM(...)


}//namespace PeakFitLM
