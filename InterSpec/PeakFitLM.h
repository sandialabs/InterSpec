#ifndef PeakFitLM_h
#define PeakFitLM_h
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

#include <vector>
#include <atomic>
#include <memory>
#include <utility>
#include <optional>
#include <functional>

#include <Wt/WFlags.h>

#include "InterSpec/PeakDef.h"

// Forward declarations
//class PeakDef;
class DetectorPeakResponse;
namespace SpecUtils
{
  class Measurement;
}//namespace SpecUtils

struct PeakFitDetPrefs;

namespace PeakFitUtils
{
  enum class CoarseResolutionType : int;
}

#define PRINT_VERBOSE_PEAK_FIT_LM_INFO 0

/** When set to 1, a fit of more than 2 ROIs together (e.g., `fit_peaks_in_spectra_LM(...)`) evaluates
 its ROIs concurrently, on a thread pool the fit creates (sized to the physical cores): each time Ceres
 evaluates the fit (residuals, or residuals and Jacobian), and when the peaks are made from the fit
 parameters.  Each ROI writes only its own results, and the sums over them stay on one thread, so the
 results do not depend on the thread count, or on this setting.
 Set to 0 to force single-threaded evaluation, e.g. for benchmarking or debugging.
 */
#define PEAK_FIT_LM_PARALLEL_ROIS 1

/** Compile-time switch for the "punish statistically-insignificant peaks" fit option,
 `PeakFitLMOptions::PunishForPeakBeingStatInsig`.

 Disabled (0) by default, because:
   - No production code path enables the option; nothing sets the flag.
   - The punishment is a heuristic that has never been validated: its magnitude/direction are ad-hoc
     (it can widen a peak's sigma, arguably the wrong way), and the residual's Jacobian is
     discontinuous at the significance threshold (amp == 2*sqrt(data in mean +- 1.75 sigma)), which
     the Ceres L-M trust region does not love.  (It does NOT bias statistically-significant peaks:
     the residual is gated off, and identically zero, once a peak is above ~2 sigma.)

 Set to 1 to compile the option back in (the enum value, the residual-count branches, the punishment
 block in `parametersToPeaks`, and its `statInsigPunishmentLifted` test).  The punishment math should
 be re-derived/validated before relying on it.
 */
#define ENABLE_PUNISH_STAT_INSIG_PEAKS 0

namespace PeakFitLM
{

/** By default:
 - peak means are only constrained to be in the ROI
 - peak widths are only constrained to be within a reasonable range, for the spectrum
 - If peak means are closer than 1.75 sigma together, there is a punishment (smoothly tapering to zero at 1.75 sigma)
 - If there are multiple peaks, their FWHM is a linear function of thier mean; the FWHM can vary by +-15% over the ROI

 However, these choices can be overridden

 Note: this must be an enum, and not a `enum class` because it doesnt look like Wt 3.x WFlags doent play nicely with enum classes.
 */
enum PeakFitLMOptions
{
  /** By default, if peaks are closer than 1.75 sigma to each other, they get punished, with the
   punishment growing smoothly (and continuously) as they get closer - see `peaks_too_close_punishment`.
   Specifying this option turns this punishment off.
   */
  DoNotPunishForBeingToClose  = 0x01,

#if( ENABLE_PUNISH_STAT_INSIG_PEAKS )
  /** Punishes peaks for their areas being less than sqrt(data between mean +- 1.75*sigma).
   Heuristic and untested -- see `ENABLE_PUNISH_STAT_INSIG_PEAKS`; the 0x02 bit is reserved while
   this is disabled.
   */
  PunishForPeakBeingStatInsig = 0x02,
#endif

  /** Normally when fitting multiple peaks, the peak FWHM is allowed to vary +-15% throughout the
   ROI, with the FWHM of each peak being a linear function of the fraction of energy through the ROI.
   This option allows the FWHM of each peak to independently vary, within the reasonable range
   for the detector type/spectrum.
   */
  AllPeakFwhmIndependent      = 0x04,

  // TODO: add option to just have FWHM vary with sqrt(energy)

  /** Restricts mean, amplitude, continuum, and skew parameters to change only moderately from
   starting values.  Mean moves within 0.5 sigma.  (Not the skew a joint fit of several ROIs shares,
   `fit_peaks_in_spectra_LM(...)`: that gets its full range, except
   for the values not fit by default - the GADRAS powers and tail extents.)

   This is somewhat the analigous option to `PeakFitChi2Fcn::kRefitPeakParameters`.
   */
  MediumAmplitudeRefinementOnly = 0x08,

  /** Restricts mean, amplitude, continuum, and skew parameters to change only slightly.
   Mean moves within 0.15 sigma.  (Not the skew a joint fit of several ROIs shares,
   `fit_peaks_in_spectra_LM(...)`: that gets its full range, except
   for the values not fit by default - the GADRAS powers and tail extents.)
   */
  SmallAmplitudeRefinementOnly  = 0x10,

  /** If specified, each ROI will independently fit its own skew parameters (provided the skew
   type is not NoSkew).  A per-ROI skew parameter is free to vary if ANY peak in the ROI has
   fitFor set for it; it is held constant only when all peaks in the ROI agree it should be fixed.
   The skew type and initial coefficient values are still taken from the peaks, but no cross-ROI
   parameter sharing or energy-dependent interpolation is performed; every ROI's skew converges
   to its own optimal values.

   If not specified (the default), all ROIs share a single set of non-energy-dependent skew
   values, and any energy-dependent parameters are fit as a linear function of energy across
   the full span of all ROIs (when multiple ROIs span more than 100 keV).
   */
  IndependentSkewValues       = 0x20,

  /** Restricts sigma (FWHM) to change within 50% of starting value. */
  MediumFwhmRefinementOnly    = 0x40,

  /** Restricts sigma (FWHM) to change within 15% of starting value. */
  SmallFwhmRefinementOnly     = 0x80,

  /** Backward-compatible composite: restricts both amplitude/mean and FWHM moderately.
   Equivalent to `MediumAmplitudeRefinementOnly | MediumFwhmRefinementOnly`.

   Note: since WFlags::test uses bitwise AND, test(MediumRefinementOnly) returns true
   if EITHER MediumAmplitudeRefinementOnly or MediumFwhmRefinementOnly is set.
   */
  MediumRefinementOnly = MediumAmplitudeRefinementOnly | MediumFwhmRefinementOnly, // 0x48

  /** Backward-compatible composite: restricts both amplitude/mean and FWHM tightly.
   Equivalent to `SmallAmplitudeRefinementOnly | SmallFwhmRefinementOnly`.
   */
  SmallRefinementOnly = SmallAmplitudeRefinementOnly | SmallFwhmRefinementOnly, // 0x90

  /* The statistic the fit minimizes.

   By default the fit minimizes the modified-Neyman chi2 - residual `(data - model)/sqrt(data)`,
   data floored at 1 - which is biased (areas and continua pulled low) wherever channels hold only a
   few counts.  So, by default, a ROI whose peak region is sparse (see
   `sm_sparse_data_likelihood_threshold` in PeakFitLM.cpp) is then refit by Poisson maximum
   likelihood; other ROIs are unaffected.  How the likelihood fit is done is a compile-time choice,
   `SPARSE_DATA_LIKELIHOOD_USE_CERES` in PeakFitLM.cpp (IRLS by default).

   The likelihood is never used when the spectrum has a negative channel (e.g., it was background
   subtracted), where Poisson statistics do not apply.  The `PeakDef::Chi2DOF` stamped on the fit
   peaks is the modified-Neyman chi2/DOF however the ROI was fit, so the gates that compare it between
   fits keep their meaning.
   */

  /* Peak-area (and LLS-solved continuum coefficient) uncertainties are marginal: they include the
   effect of the non-linear parameters' uncertainties (through their correlation with the areas), which
   the linear least-squares sub-solve alone does not see, and without which areas are reported as up to
   several times more precise than they are whenever the width or skew is fit.  The uncertainty
   conditional on the shapes - what a detection test needs - is `peak_detection_significance(...)`.
   */

  /** Fit every ROI by the modified-Neyman chi2, without the sparse-data likelihood refit (see the
   objective notes above).  For trial fits whose acceptance tests compare chi2 values (the peak search,
   including its new-ROI refits and background-peak recovery, `findPeaksInUserRange`,
   `fit_peaks_for_nuclides`' observable refit - their results are refit by the default fit where they
   are reported; see `ExperimentalAutomatedPeakSearch::refit_sparse_rois`), and fits that must agree
   with a chi2 elsewhere (RelActCalcAuto's CDF-step sub-fit).
   */
  NoSparseDataLikelihood = 0x200,

  /** Refit every ROI by Poisson maximum likelihood, not just the sparse ones; for evaluating the
   likelihood fit (see target/peak_fit_improve_ai/harness/peak_fit_objective_eval).  May not be
   combined with `NoSparseDataLikelihood`.
   */
  ForcePoissonLikelihood = 0x400,

  /** By default, in a ROI where the mean or width of a peak is being fit, no peak may have a negative
   amplitude: there, a negative amplitude is the peak shape being used to fit a dip, or to cancel
   against the continuum or a neighbouring peak - measured on GADRAS-simulated spectra (2026-11), the
   constraint leaves a quarter fewer wildly wrong areas.  The amplitudes are then the constrained
   least-squares fit: some may be held at zero (usually those the data would make negative), with
   the rest of the ROI fit without them.  (With every peak's shape fixed,
   the amplitudes are plain linear estimates, and may be negative - which is what keeps the area of a
   peak consistent with zero unbiased, e.g. for a detection limit.  Except, as before this option: a
   chi2 fit whose continuum has a coefficient held fixed fits the amplitudes by L-M, never negative.)

   This option lets amplitudes be negative where the shapes are fit too, for fits whose acceptance
   tests were tuned with that: the peak search's background-peak recovery (without it, ~9% more peaks
   are recovered, 29% of them unexplained) and fit-peaks-for-nuclides' observable refit.  Every other
   fit gets the constraint - the peak search (including the peaks it gives the isotopics tool to start
   from, which can move that tool's answer on a few hard spectra), refits, and the isotopics GUI's.
   */
  AllowNegativeAmplitudes = 0x100,

  /** For refinements that give peaks a new ExGauss tail (`PeakDists::has_exgauss_tail(...)`): the
   limits of the refinement-only options apply to where a peak is seen to be, rather than to its mean.

   Such a tail puts a peak's mean above its maximum by most of the tail's length, so as the tail
   changes in the fit, the mean has to go along for the peak to stay on the data - further than a
   refinement lets a mean move.  With this option the fit's parameter is instead the middle of the
   peak's half-maximum points, that the mean follows from by `PeakDists::half_max_mean_offset(...)`.
   The tail also widens the peak, so the fit may lower sigma to a third of its starting value.

   A caller that gives the input peaks a new skew to start from should move their means to go with it, by
   `keep_half_max_location(...)`; that is done here for those given the starting skew by the fit.  No
   effect for other skew types.
   */
  RefineHalfMaxLocation = 0x800,

};//enum PeakFitLMOptions


/** Diagnostics of the fits on the calling thread since the last `take_fit_objective_diagnostics()`
 (the Poisson-likelihood fits, and the solver's work for every fit); for evaluation tools.
 */
struct FitObjectiveDiagnostics
{
  /** The chi2 fit was used where a likelihood fit was wanted: `ForcePoissonLikelihood` was given but
   the data has a negative channel, or the likelihood fit failed. */
  bool fell_back_to_chi2 = false;

  /** The IRLS passes performed after the initial chi2 fits, and whether the last refit met the
   convergence criteria. */
  size_t irls_passes = 0;
  bool irls_converged = false;

  /** The number of ROIs refit by Poisson maximum likelihood because their data were sparse (not
   counted with `ForcePoissonLikelihood`). */
  size_t sparse_rois = 0;

  /** The work the non-linear solver did.  A "solve" is one `ceres::Solve(...)` call - the chi2 fit,
   each retry of it, and each IRLS pass, are all one each. */
  size_t num_solves = 0;

  /** Trust-region steps taken, and rejected, over all the solves. */
  size_t num_successful_steps = 0;
  size_t num_unsuccessful_steps = 0;

  /** The cost-only, and cost-plus-Jacobian, evaluations the solver asked for; and the steps of its
   (bounds) line search, which are among them. */
  size_t num_residual_evals = 0;
  size_t num_jacobian_evals = 0;
  size_t num_line_search_steps = 0;

  /** The model evaluations made with `double`, and with `ceres::Jet`, by anything: the solver, the
   IRLS merit, the covariance and the uncertainty propagation.  A Jacobian takes one Jet evaluation
   for every eight free parameters. */
  size_t num_double_evals = 0;
  size_t num_jet_evals = 0;

  /** Solves that hit the iteration limit and were run again, and those that then fell back to
   numerical differentiation. */
  size_t num_iteration_limit_retries = 0;
  size_t num_numeric_diff_fallbacks = 0;

  /** Fit parameters that ended on one of their bounds, over all the fits. */
  size_t num_pars_on_bound = 0;

  /** Seconds the solver reported spending, over all the solves. */
  double solver_seconds = 0.0;
};//struct FitObjectiveDiagnostics

/** Returns, then resets, the calling thread's `FitObjectiveDiagnostics`. */
FitObjectiveDiagnostics take_fit_objective_diagnostics();


/** Residual that punishes two peaks for being too close together, to break the amplitude
 degeneracy (and the local minima it causes) as two Gaussians approach the same mean.

 `reldist = |mean_1 - mean_2| / sigma`, with `sigma` the average of the two peaks' sigmas.
 Returns `punishment_factor * (1 - (reldist/1.75)^2)^2 / reldist` for `reldist < 1.75`, and 0 beyond.

 2 sigma is the Sparrow limit - the separation below which two equal-amplitude Gaussians no longer
 show a dip between them - but we often *can* resolve peaks a little closer than this, so the
 punishment is cut off at 1.75 sigma to give the fit a chance to resolve them without penalty.
 The squared `(1 - (reldist/1.75)^2)` factor makes the residual (and its Jacobian) continuous (C1)
 at the 1.75 cutoff: a hard cutoff would make the Ceres L-M trust-region model mispredict whenever
 a step crosses the threshold.  The `1/reldist` keeps a strong barrier as the peaks coincide; the
 caller is expected to floor `reldist` (e.g. at 0.01) beforehand.
 */
template<typename T>
T peaks_too_close_punishment( const T &reldist, const double punishment_factor )
{
  const double cutoff = 1.75;  // sigma; just inside the 2-sigma Sparrow limit, to leave resolvable peaks alone
  if( reldist >= cutoff )
    return T( 0.0 );

  const T frac = reldist / cutoff;
  const T deficit = 1.0 - frac*frac;
  return (punishment_factor * deficit * deficit) / reldist;
}//peaks_too_close_punishment(...)


/** Fits a peak following a user click (or the automated peak search using the same
 entry point), together with `coFitPeaks` (all sharing one continuum), over
 [roiLowerEnergy, roiUpperEnergy] with a `continuum_type` continuum - the caller's choice (see
 `PeakRoiPolicy`); a co-fit ROI whose continuum has fixed parameters keeps their values.

 If `cancel_flag` is non-null and `*cancel_flag == true`, the Ceres minimizer aborts
 at its next iteration callback (returning empty results).  Used so the automated
 peak search can be interrupted promptly during application shutdown.
 */
void fit_peak_for_user_click_LM( std::vector< std::shared_ptr<const PeakDef> > &results,
                                const std::shared_ptr<const SpecUtils::Measurement> &dataH,
                                const std::vector< std::shared_ptr<const PeakDef> > &coFitPeaks,
                                const double mean0, const double sigma0,
                                const double area0,
                                const float roiLowerEnergy,
                                const float roiUpperEnergy,
                                const PeakContinuum::OffsetType continuum_type,
                                const std::shared_ptr<const PeakFitDetPrefs> &fitPrefs,
                                const std::shared_ptr<const DetectorPeakResponse> &drf,
                                std::shared_ptr<const std::atomic<bool>> cancel_flag = nullptr );

/** Analog of `void fitPeaks(...)`, but using the Ceres based L-M fit method.

 Note different order of funciton arguments, as compared to `fitPeaks(...)`.
 All input peaks must be in the same ROI (e.g., share the same PeakContinuum).

 Upon error, results will be empty.
 
 `fit_options` is passed through to the fit; pass `{}` for the defaults, or e.g.
 `PeakFitLMOptions::MediumRefinementOnly` when refining an existing fit.  When any of the
 refinement-only options is given, the peak-significance test is relaxed for peaks whose mean
 and sigma are both fixed - the caller is refining a fit the user set up deliberately.

 May return fewer peaks than passed in if a peak doesnt pass the `stat_threshold` or `hypothesis_threshold`
 (if these are above 0.0), or if two peaks fit within 1 sigma of each other.
 */
void fit_peaks_LM( std::vector<std::shared_ptr<const PeakDef>> &results,
                  const std::vector<std::shared_ptr<const PeakDef>> input_peaks,
                  std::shared_ptr<const SpecUtils::Measurement> data,
                  const double stat_threshold,
                  const double hypothesis_threshold,
                  const Wt::WFlags<PeakFitLMOptions> fit_options,
                  const PeakFitUtils::CoarseResolutionType det_type ) throw();



std::vector<std::shared_ptr<const PeakDef>> fit_peaks_in_range_LM( const double x0, const double x1,
                                      const double ncausalitysigma,
                                      const double stat_threshold,
                                      const double hypothesis_threshold,
                                      const std::vector<std::shared_ptr<const PeakDef>> all_peaks,
                                      const std::shared_ptr<const SpecUtils::Measurement> data,
                                      const Wt::WFlags<PeakFitLMOptions> fit_options,
                                      const PeakFitUtils::CoarseResolutionType det_type );

/** Fit peaks in a ROI using Ceres L-M optimizer.
 All input peaks must share the same PeakContinuum.  Peak `fitFor` flags are respected:
 parameters marked as not-fit-for will be held constant.

 Uses the LLS-hybrid approach: means/sigmas/skew/step_coeff optimized by Ceres,
 amplitudes and polynomial coefficients solved by linear least-squares each iteration.  A sparse ROI
 is then, by default, refit by Poisson likelihood (see the notes on the fit statistic in
 `PeakFitLMOptions`).

 @param coFitPeaks All peaks in the ROI (must share a continuum)
 @param dataH The spectrum data
 @param det_type The coarse detector resolution type.
 @param fit_options Fitting options (e.g., SmallRefinementOnly)
 @returns Fitted peaks with updated amplitudes, continuum, and uncertainties.
          Throws on failure.
 */
std::vector<std::shared_ptr<const PeakDef>> fit_peaks_in_roi_LM(
                                   const std::vector<std::shared_ptr<const PeakDef>> coFitPeaks,
                                   const std::shared_ptr<const SpecUtils::Measurement> &dataH,
                                   const PeakFitUtils::CoarseResolutionType det_type,
                                   const Wt::WFlags<PeakFitLMOptions> fit_options = {},
                                   std::shared_ptr<const std::atomic<bool>> cancel_flag = nullptr );

/** Refit peaks that share an ROI.
 * @param data The data to fit
 * @param detector Currently unused
 * @param inpeaks The peaks to refit - the widths and means of these peaks will serve as initial guesses; they
 *        also dictate which quantities are fit for each peak, the skew and continuum types used, etc.
 * @param fit_options The options to use for the fit.
 * @param max_worse_fraction How much worse than `inpeaks`, as a fraction of their fit statistic, the refit
 *        may be and still be returned.  A refit can end a little worse than where it started if the start
 *        is outside of what it allows (e.g., it relates the widths of the peaks in a ROI).
 * @return The refitted peaks, if fitting was sucessful.
 *
 * On failure, returns an empty vector.
 */
std::vector<std::shared_ptr<const PeakDef>> refitPeaksThatShareROI_LM(
                                   const std::shared_ptr<const SpecUtils::Measurement> &data,
                                   const std::shared_ptr<const DetectorPeakResponse> &detector,
                                   const std::vector<std::shared_ptr<const PeakDef>> &inpeaks,
                                   const PeakFitUtils::CoarseResolutionType det_type,
                                   const Wt::WFlags<PeakFitLMOptions> fit_options = {},
                                   const double max_worse_fraction = 0.0 );


  
/** Results of `fit_peaks_in_spectrum_LM(...)`.
 */
struct FitPeaksResults
{
  enum class FitPeaksResultsStatus : int
  {
    Success,
    Failure
  };
  
  FitPeaksResultsStatus status;
  /** Only non-empty if `status == FitPeaksResultsStatus::Failure` */
  std::string error_message;
  
  /** The fit peaks */
  std::vector<std::shared_ptr<const PeakDef>> fit_peaks;
  
  /** Input peaks that did not make it to `fit_peaks` because they became insignificant. */
  std::vector<std::shared_ptr<const PeakDef>> lost_peaks;
  
  /** A struct to convey the fit skew */
  struct SkewRelation
  {
    PeakDef::SkewType skew_type;
    
    /** The lower and upper energy anchor points used to fit the energy-dependent skew paramaters.
     Will be left empty if skew type is `PeakDef::SkewType::NoSkew` , or the `PeakFitLMOptions::IndependentSkewValues`
     option was specified.
     */
    std::optional<std::pair<double,double>> energy_range;
    
    /** The maximum number of skew paramaters any of the skew types might have. */
    static constexpr size_t sm_max_num_skew_pars = 1 + PeakDef::CoefficientType::SkewPar5 - PeakDef::CoefficientType::SkewPar0;
    static_assert( sm_max_num_skew_pars == 6 );
    
    /** The values of energy-dependent skew paramaters at the lower and upper energies: {lower, upper}.
     The skew varies linearly between them; the peaks of each ROI all use its value at the ROI's center.
     See `PeakDef::is_energy_dependent(SkewType,CoefficientType)`.
     */
    std::optional<std::pair<double,double>> energy_dependent_skew_pars[sm_max_num_skew_pars];
    
    /** The skew values for the non-energy-dependent skew terms: {value, uncertainty}.  Also used for an
     energy-dependent term when the ROIs span too little energy to fit an energy dependence.
     See `PeakDef::is_energy_dependent(SkewType,CoefficientType)`.
     */
    std::optional<std::pair<double,double>> non_energy_dependent_skew_pars[sm_max_num_skew_pars];

    /** The value of skew parameter `index` (0 for `SkewPar0`, ...) at `energy`: linear between (and beyond)
     the `energy_range` anchors for an energy-dependent parameter - exactly the fit value at either anchor -
     else the parameter's (energy-independent) value.  Returns nullopt if the parameter was not fit.
     */
    std::optional<double> value_at( const size_t index, const double energy ) const;
  };//struct SkewRelation
  
  /** If skew was fit for more than one ROI, and `PeakFitLMOptions::IndependentSkewValues` was not specified, then the final fit skew energy relation
   is provided by this variable.
   */
  std::optional<SkewRelation> skew_relation;
};//struct FitPeaksResults
  

/** Fit the specified peaks to the spectrum; may be one or multiple ROIs (e.g., peaks share one or more PeakContinuum), and can allow the skew to be
 fit across all fit peaks, or independent.
 
 @param input_peaks The peaks to be fit.  The current values will be used as the starting points for values being fit.  The `PeakDef::fitFor(CoefficientType)`values
        will be used to decide if a parameter should be fit for.
 @param data The spectrum to fit the peaks to.
 @param stat_threshold TODO: fill this definition in from somewhere else
 @param hypothesis_threshold TODO: fill this definition in from somewhere else
 @param resolution_type The optional pre-determined coarse detector resolution type to be used.  If not specified, will be guessed.
 @param skew_type The skew type to make ALL peaks being fit for.  Note that unless `PeakFitLMOptions::IndependentSkewValues` is specified, the
        skew of all peaks will be related, according to `PeakDef::is_energy_dependent` (i.e., some skew paramaters may be shared exactly across all peaks,
        and some will be energy-dependent) - this option overides the skew types specified in `input_peaks`, with the special exceptions of if
        `PeakDef::SkewType::Bortel` or `PeakDef::SkewType::GaussPlusBortel` is specified, and an individual peak specifies `PeakDef::SkewType::VoigtPlusBortel`,
        then that peak will be left its input type, and things worked out (see `PeakFitDiffCostFunction` for details).  If an input peak is the same skew type as is
        specified by this paramater, and one or more of its skew paramaters is specified as fixed (i.e. `!PeakDef::fitFor(CoefficientType)`), then that parameter will
        stay fixed and not fit for that peak.  If `std::nullopt` is given for this argument, then the original peaks will be left to what they are, and refit (if they arent fixed)
        and treated as independent from ROI to ROI.
 @param fit_options Options for the fit.  E.g., if you are re-fiiting, then you may want to specify `PeakFitLMOptions::MediumRefinementOnly`, etc
 @param may_remove_close_pair Optional predicate consulted before the final one-sigma duplicate
        cull.  Empty preserves the legacy behavior; returning false keeps both fitted peaks.
 */
FitPeaksResults fit_peaks_in_spectrum_LM( const std::vector<std::shared_ptr<const PeakDef>> input_peaks,
                               std::shared_ptr<const SpecUtils::Measurement> data,
                               const double stat_threshold,
                               const double hypothesis_threshold,
                               const std::optional<PeakFitUtils::CoarseResolutionType> resolution_type,
                               const std::optional<PeakDef::SkewType> skew_type = std::nullopt,
                               const Wt::WFlags<PeakFitLMOptions> fit_options = {},
                               const std::function<bool(const PeakDef &,const PeakDef &)>
                                 &may_remove_close_pair = {} ) throw();


/** A spectrum, and the peaks in it to fit; see `fit_peaks_in_spectra_LM(...)`. */
struct SpectrumPeaks
{
  std::shared_ptr<const SpecUtils::Measurement> data;
  std::vector<std::shared_ptr<const PeakDef>> peaks;
};//struct SpectrumPeaks


/** Results of `fit_peaks_in_spectra_LM(...)`. */
struct MultiSpectrumFitResults
{
  FitPeaksResults::FitPeaksResultsStatus status = FitPeaksResults::FitPeaksResultsStatus::Failure;

  /** Only non-empty if `status == FitPeaksResultsStatus::Failure` */
  std::string error_message;

  /** The fit results of each input spectrum, in the order given; each has `status` Success when the fit
   succeeds (a spectrum with no peaks gets no fit peaks), and never has a `skew_relation`.
   */
  std::vector<FitPeaksResults> spectra;

  /** The skew relation shared by all the ROIs, of all the spectra, if there was more than one ROI.  Its
   `energy_range` is the lowest to highest energy of all the spectra.
   */
  std::optional<FitPeaksResults::SkewRelation> skew_relation;
};//struct MultiSpectrumFitResults


/** Like `fit_peaks_in_spectrum_LM(...)` with a `skew_type` given, but fits the peaks of several spectra
 (e.g., the calibration spectra of a detector) together: each ROI is fit to its own spectrum, but all ROIs,
 of all spectra, share one set of skew values - with the energy-dependent ones linear in energy across the
 combined energy span of all the ROIs (between the lowest and highest energies of all the spectra), see
 `FitPeaksResults::SkewRelation`.  Significance tests, and removing peaks within a sigma of each other,
 are done separately for each spectrum.

 With a single spectrum, gives the same results as `fit_peaks_in_spectrum_LM(...)`.

 If `cancel_flag` becomes true, the fit is abandoned, and a failure returned.
 */
MultiSpectrumFitResults fit_peaks_in_spectra_LM( const std::vector<SpectrumPeaks> &spectra,
                               const double stat_threshold,
                               const double hypothesis_threshold,
                               const std::optional<PeakFitUtils::CoarseResolutionType> resolution_type,
                               const PeakDef::SkewType skew_type,
                               const Wt::WFlags<PeakFitLMOptions> fit_options = {},
                               const std::function<bool(const PeakDef &,const PeakDef &)>
                                 &may_remove_close_pair = {},
                               const std::shared_ptr<const std::atomic<bool>> &cancel_flag = nullptr ) noexcept;


/** Results of `fit_shared_skew_LM(...)`. */
struct SharedSkewFitResults
{
  /** The last fit that succeeded - or, if none did, the failure. */
  MultiSpectrumFitResults fit;

  /** The skew type fit. */
  PeakDef::SkewType skew_type = PeakDef::SkewType::NoSkew;

  /** Each skew parameter's value at the lower, and upper, energy asked for (the same, if it does not depend
   on energy), kept within its range; empty if the fit did not give it.
   */
  std::vector<std::optional<std::pair<double,double>>> skew_values;

  /** False if the skew values, or widths, were still moving after the last fit, or a repeat of the fit failed. */
  bool converged = true;
};//struct SharedSkewFitResults


/** Moves the mean of `peak`, which is as `before` except for its skew, so it stays where it was seen to be
 (see `PeakDists::half_max_mean_offset(...)`) - for the starting peaks of `fit_shared_skew_LM(...)`.

 Does nothing if the mean is not fit for, or neither skew has an ExGauss tail.  (To match the
 half-maximum points of any two shapes exactly, there is `keep_peak_half_max_points(...)`; the fit needs
 to start from the same approximate relation it uses.)
 */
void keep_half_max_location( PeakDef &peak, const PeakDef &before );


/** Fits one shared skew to the peaks of several spectra, as a refinement of those peaks:
 `fit_peaks_in_spectra_LM(...)` with `SmallRefinementOnly`, and no test of the peaks' significance (though
 peaks that end up within about a sigma of each other may be merged).

 That fit moves each peak's mean and width only a little, so could not follow a skew that changes the
 peak's shape a lot, and would leave the skew short of its value.  So it is made again from where it got
 to, until the skew values no longer move, nor widths are still growing (at most 8 times).  For the
 ExGauss-tailed types (`PeakDists::has_exgauss_tail(...)`) it is with `RefineHalfMaxLocation`, and once
 is usually enough.

 Peaks not of `skew_type` start from its default values.  Peaks that were given other values to start from
 should have been through `keep_half_max_location(...)` since.

 @param lower_energy, upper_energy The energies to give the skew values at (`SharedSkewFitResults::skew_values`).

 If `cancel_flag` becomes true, the fit is abandoned; check it before using the results.
 */
SharedSkewFitResults fit_shared_skew_LM( const std::vector<SpectrumPeaks> &spectra,
                               const std::optional<PeakFitUtils::CoarseResolutionType> resolution_type,
                               const PeakDef::SkewType skew_type,
                               const double lower_energy,
                               const double upper_energy,
                               const std::shared_ptr<const std::atomic<bool>> &cancel_flag = nullptr ) noexcept;


/** The statistic a fit of the ROI of `roi_peaks` (peaks sharing one continuum) minimizes, over the ROI's
 channels: the Poisson deviance if `by_likelihood`, otherwise the modified-Neyman chi2 of
 `chi2_for_region(...)`.  For comparing fits of one ROI (same continuum range) with different peak
 shapes: unlike the stamped `PeakDef::Chi2DOF`, it does not depend on how many parameters were fit.
 Returns 0 for no peaks.
 */
double roi_fit_statistic( const std::vector<std::shared_ptr<const PeakDef>> &roi_peaks,
                          const std::shared_ptr<const SpecUtils::Measurement> &data,
                          const bool by_likelihood );


/** Whether the default fit refits the ROI of `peaks` (peaks sharing one continuum, as fit) by Poisson
 likelihood: its peak region is sparse (see `sm_sparse_data_likelihood_threshold` in PeakFitLM.cpp), and
 the spectrum has no negative channel.  Goodness-of-fit comparisons of such a fit should use the Poisson
 deviance, not the modified-Neyman chi2 the likelihood fit did not minimize.
 */
bool is_sparse_roi( const std::vector<std::shared_ptr<const PeakDef>> &peaks,
                    const std::shared_ptr<const SpecUtils::Measurement> &data );

/** The detection significance of a fitted peak: its amplitude over the amplitude uncertainty
 conditional on its ROI's fitted means, widths, skew and step coefficients - for a linear fit, the
 likelihood-ratio z of dropping the peak with the ROI's other linear parameters refit.  Uses the chi2
 weights, or for a sparse ROI (see `sm_sparse_data_likelihood_threshold` in PeakFitLM.cpp) the Fisher
 weights of the likelihood fit.  The reported (marginal) amplitude uncertainty answers a different
 question - how well the area is known - and for a weak peak whose width is free it is larger.

 `chi2_weights` uses the chi2 weights regardless: for a peak known to be a chi2 fit (`NoSparseDataLikelihood`)
 this is exactly its uncertainty conditional on the shapes, while the Fisher weights of a chi2 fit's model
 overstate the information of a sparse ROI, the model being biased low.  The weights should match the
 objective of the fit that produced the peak.

 `roi_peaks` are the other peaks sharing `peak`'s continuum; entries on another continuum, or that are
 `peak` itself, are ignored - `peak` is recognized by ADDRESS, so a copy of it in `roi_peaks` would be
 counted twice.  Falls back to `amplitude()/amplitudeUncert()` (or 0) where it cannot be evaluated: a
 data-defined or fixed-amplitude peak, an External continuum, a continuum coefficient the fit held, ROI
 peaks with different skews.
 */
double peak_detection_significance( const PeakDef &peak,
                                    const std::vector<std::shared_ptr<const PeakDef>> &roi_peaks,
                                    const std::shared_ptr<const SpecUtils::Measurement> &data,
                                    const bool chi2_weights = false );

}//namespace PeakFitLM


#endif //PeakFitLM_h
