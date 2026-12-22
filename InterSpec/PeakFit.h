#ifndef PeakFit_h
#define PeakFit_h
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
#include <deque>
#include <tuple>
#include <atomic>
#include <memory>
#include <vector>
#include <optional>
#include <functional>

#include "InterSpec/PeakDef.h"
#include "InterSpec/PeakFitLM.h" //necassary because we cant forward-declare the PeakFitLM::PeakFitLMOptions


struct PeakFitDetPrefs;
class DetectorPeakResponse;

namespace SpecUtils{ class Measurement; }

typedef std::shared_ptr<const DetectorPeakResponse> DetctorPtr;
typedef std::vector< std::shared_ptr<const PeakDef> > PeakShrdVec;

// TODO: put everything in this file into a namespace


// 20240911: The minimum uncertainty allowed for a gamma spectrum channel.
// Background subtracted spectra can end up with tiny bins, like 0.0007,
// which if we take its uncertainty to be its sqrt, a single bin like this will
// totally mess up the whole ROI.  So we'll impose a minimum uncertainty on
// each channel.
// However, if a spectrum is scaled, and not Poisson errored, this will totally
// mess things up (even though it wouldnt be right in the first place).
#define PEAK_FIT_MIN_CHANNEL_UNCERT 1.0

struct SavitzyGolayCoeffs
{
  const int num_left;          //number of coef. to left of current point
  const int num_right;         //number of coef. to right of current point
  const int polynomial_order;  //order of smoothing polynomial,
                               //  (also highest conserved moment)
  const int ld;                //has to do with what derivative you want
  std::vector<double> coeffs;

  SavitzyGolayCoeffs( int bins_left, int bins_right,
                      int order, int derivative = 0 );
  void smooth( const std::vector<float> &input,
               std::vector<float> &output ) const;
  void smooth( const float *input, const int nSamples,
               std::vector<float> &output ) const;

  void smooth_with_variance( const std::vector<float> &input,
                             std::vector<float> &output,
                            std::vector<float> &variance ) const;
};//struct SavitzyGolayCoeffs


/** Estimates a peak-free continuum for the data passed in, using "standard" parameters: SNIP
 (see the FWHM-aware overload below for the algorithm and references) with a fixed clip
 half-window of 125 channels (clamped down for very small spectra), order-6 clipping filters,
 increasing window, no smoothing.
 */
std::shared_ptr<SpecUtils::Measurement> estimateContinuum( std::shared_ptr<const SpecUtils::Measurement> data );

/** Energy/FWHM-aware variant of estimateContinuum(): the SNIP clipping half-window at each
 channel is `num_fwhm_window * fwhm_at_energy(E_channel)` converted to channels (clamped to
 [3, nchannel/2 - 1]), instead of the fixed 125 channels of the legacy overload - so the clip
 scale tracks the detector resolution across the spectrum (the fixed window is ~60 keV on a
 16k-channel HPGe spectrum, far too wide there, while roughly right for NaI).

 `filter_order` (2, 4, or 6) selects the clipping filter.  Order 2 clips against the two-sided
 average at +/-window and erases peaks cleanly when the window is sized to the peak; orders 4/6
 add curvature-following terms whose taps sit inside a peak of the window's width, so for the
 ~1-2 FWHM windows this overload uses they leave a residual under strong peaks - order 2 is the
 sensible default here (the legacy fixed-125-channel overload uses order 6, where the window is
 far wider than any peak).  Increasing window.

 `presmooth_halfwidth` (0 = off) applies a (2*presmooth_halfwidth+1)-channel boxcar to the
 working spectrum before clipping, so the min-filter locks onto the local mean rather than the
 downward Poisson fluctuations - the lever for low-count regions (e.g. sparse high-energy CZT),
 where a raw min-filter undershoots the true continuum.

 If `lls` is true the clipping runs in log-log-sqrt space (v = ln(ln(sqrt(y+1)+1)+1), the
 classic SNIP transform of Ryan et al.), which compresses the dynamic range so high-count noise
 fluctuations bias the min-filter less; the result is transformed back to counts.

 `fwhm_at_energy` should already clamp its argument to its own valid energy range; non-finite or
 non-positive returns fall back to the nearest channel with a valid window.

 If `restrict_upper_energy > restrict_lower_energy > 0`, the continuum is only estimated within
 that energy range; channels outside are left equal to the data (so a caller gating on
 data-minus-continuum sees zero excess there).  This keeps a huge out-of-range feature - e.g. the
 detector turn-on below the lower spectroscopic extent - from pulling the in-range continuum up.
 Pass 0 (the default) for both to estimate over the whole spectrum.

 Intended for continuum ESTIMATION/GATING; fitted peak areas should still come from a fitted
 per-ROI continuum.

 Throws std::exception on invalid input (null data, too few channels, no valid FWHM anywhere,
 bad filter_order).
 */
std::shared_ptr<SpecUtils::Measurement> estimateContinuum(
                                  std::shared_ptr<const SpecUtils::Measurement> data,
                                  const std::function<double(double)> &fwhm_at_energy,
                                  const double num_fwhm_window,
                                  const int filter_order,
                                  const int presmooth_halfwidth,
                                  const bool lls,
                                  const double restrict_lower_energy = 0.0,
                                  const double restrict_upper_energy = 0.0 );

std::vector< std::vector<PeakDef> >
         causilyDisconnectedPeaks( const double x0, const double x1,
                                   const double ncausality,
                                   const bool useRoiAsWell,
                                   const std::vector<PeakDef> &input_peaks );

std::vector< std::vector<std::shared_ptr<const PeakDef> > >
causilyDisconnectedPeaks(  const double ncausality,
                           const bool useRoiAsWell,
                           std::vector< std::shared_ptr<const PeakDef> > input_peaks );

//setPeakXLimitsFromData(...): intended to set how far to the right and left of
//  the mean a peaks continuum will be valid

/** Function to make sure the continuum of the defined peaks are unique to the peaks passed in.
 This function will
 
 This function is necassary when fitting new peaks that even though the PeakDef objects themselves
 get copied, so the original input peaks wont be modified, we need to make sure the continuum itself
 wont get modified as well.  The PeakDef tracks its continuum as a shared pointer, that may be
 shared by several PeakDefs, and if you copy a PeakDef, the pointer is just dumbly copied, meaning
 if you modify the continuum of a copied PeakDef, the continuum of the original PeakDef is also
 modified since they are the same object in memory.
 This is a poor design.  The continuum should own the PeakDef, not the other way around, but this
 function acts as a scab around this poor design, for the moment.

 */
void unique_copy_continuum( std::vector<PeakDef> &peaks );



//Note: smoothSpectrum(...) does not divide by bin widths
void smoothSpectrum( std::shared_ptr<const SpecUtils::Measurement> meas, const int side_bins,
                     const int order, const int derivative,
                     std::vector<float> &results );
void smoothSpectrum( const std::vector<float> &spectrum, const int side_bins,
                    const int order, const int derivative,
                    std::vector<float> &results );

#define PRINT_DEBUG_INFO_FOR_PEAK_SEARCH_FIT_LEVEL 0

/** Gives the extremes of expected peak sigmas for detectors.
 The min sigma is a fraction of the smallest known detector width, and the max
 sigma is a multiple of the largest known detector width.

 For Unknown det_type, the widest possible range is returned (min from HPGe,
 max from low-res).
 */
void expected_peak_width_limits( const float energy,
                                 const PeakFitUtils::CoarseResolutionType det_type,
                                 const std::shared_ptr<const SpecUtils::Measurement> &meas,
                                 float &min_sigma_width_kev,
                                 float &max_sigma_width_kev );

//find_roi_for_2nd_deriv_candidate(): Takes the (smoothed) second derivative
//  and finds the second intersection of it with y==0, on each side of
//  'peakmean', then for this region, it finds the line which just touches the
//  (smoothed) data, such that all channel content heights in between is above
//  this line.  The two points where this line touches the data define the
//  initial estimates for 'lowerEnengy' and 'upperEnergy'.  The extent beyond
//  the mean will try to be extended on each side by a maximum of 35%, if the
//  line stays within 5 sigma (cumulative) of the data - this is to agree a
//  little better with what an analysts eyes would choose, and isnt super
//  necassary.
//Throws exception on error, for instance if the second derivative at 'peakmean'
//  isnt negative, or data is invalid.
void find_roi_for_2nd_deriv_candidate( double &lowerEnengy, double &upperEnergy,
                            const float peakmean,
                            const std::shared_ptr<const SpecUtils::Measurement> &data,
                            const bool isHPGe );

//For meaning of stat_threshold and hypothesis_threshold see notes for
//  the chi2_significance_test(..) function
//The fixedpeaks passed in are not included in the results, and are taken as
//  fixed in the fit, and will not be deleted even if they are not significant.
//Results includes all the 'all_peaks' passed in, with the ones in the specified
//  range having been refit.
// isHPGe is only used if a peak doesnt have its ROI range already defined.
std::vector<PeakDef> fitPeaksInRange( const double x0, const double x1,
                                      const double ncausalitysigma,
                                      const double stat_threshold,
                                      const double hypothesis_threshold,
                                      std::vector<PeakDef> all_peaks,
                                      std::shared_ptr<const SpecUtils::Measurement> data,
                                      const Wt::WFlags<PeakFitLM::PeakFitLMOptions> fit_options,
                                      const PeakFitUtils::CoarseResolutionType det_type );



//secondDerivativePeakCanidatesWithROI(): similar to above function,
//
//  start_bin, end_bin: allow you to specify a the search range; if a smaller
//  or equal channel number is specified for end_channel than start_channel,
//  or a to large of number is specified, then dataH->num_gamma_channels() will
//  be used.
std::vector<std::shared_ptr<PeakDef> > secondDerivativePeakCanidatesWithROI(
                                                          std::shared_ptr<const SpecUtils::Measurement> data,
                                                          std::shared_ptr<const PeakFitDetPrefs> fitPrefs,
                                                          size_t start_channel,
                                                          size_t end_channel );

/** Similar to #secondDerivativePeakCanidatesWithROI, but doesnt waste time finding
 the ROI for each peak.  Provides reults as a tuple of {mean,sigma,area} for
 each found peak.

 Takes about 40% of the time as #secondDerivativePeakCanidatesWithROI
 */
void secondDerivativePeakCanidates( const std::shared_ptr<const SpecUtils::Measurement> data,
                                    std::shared_ptr<const PeakFitDetPrefs> fitPrefs,
                                    size_t start_channel,
                                    size_t end_channel,
                                    std::vector< std::tuple<float,float,float> > &results );

/** The sigma (keV) of the peak behind a #secondDerivativePeakCanidates candidate, with the smoothing taken
 out: a candidate's sigma is half the distance between the zero crossings of the smoothed second
 derivative, which for a peak narrow compared to the smoothing window sit near the window's own (about
 0.6 window half-widths) whatever the peak's width.  Inverts the filter's response to a noise-free
 Gaussian.  Returns 0 when the candidate is no wider than a narrow peak would look (its width cannot be
 recovered).  `start_channel` is the one the candidates were found from (it decides the smoothing window
 at low energies).
 */
double secondDerivativeCandidateSigma( const std::shared_ptr<const SpecUtils::Measurement> &data,
                                       const std::shared_ptr<const PeakFitDetPrefs> &fitPrefs,
                                       const size_t start_channel,
                                       const double mean,
                                       const double candidate_sigma );


//combine_peaks_to_roi: throws exception on error
void combine_peaks_to_roi( PeakShrdVec &coFitPeaks,
                          double &roiLower,
                          double &roiUpper,
                          bool &lowstatregion,
                          const std::shared_ptr<const SpecUtils::Measurement> &dataH,
                          const PeakShrdVec &inpeaks,
                          const double mean0,
                          const double sigma0,
                          const double area0,
                          const double pixelPerKev,
                          const bool isHPGe );

bool check_lowres_single_peak_fit( const std::shared_ptr<const PeakDef> peak,
                                  const std::shared_ptr<const SpecUtils::Measurement> &dataH,
                                  const bool lowstatregion,
                                  const bool automated,
                                  std::string *reject_reason = nullptr,
                                  double *reject_significance = nullptr );

/** Starting estimates for a peak the user clicked at `x`: from the second-derivative candidate near the
 click, if there is one (`found_candidate`, if given, says so), else placeholders (`mean0` = `x`, `area0`
 = 100).
 */
void get_candidate_peak_estimates_for_user_click(
                                                 double &sigma0, double &mean0, double &area0,
                                                 const double x,
                                                 const double pixelPerKev,
                                                 const std::shared_ptr<const SpecUtils::Measurement> &dataH,
                                                 std::shared_ptr<const PeakFitDetPrefs> fitPrefs,
                                                 const PeakShrdVec &inpeaks,
                                                 bool *found_candidate = nullptr );

//searchForPeakFromUser: looks for a peak near x.  The returned pair contains
//  peaks that should be added (in .first) and peaks that should be removed
//  (in .second)
//Tries to take into account user resolution in limiting how far the fit peak
//  can be away from the nominal energy.
//  If pixelPerKev <= 0.0 is specified, then it is assumed this is an automated
//  search, and tougher quality requirements will be placed on the fit peaks.
//The peaks are chosen by chi2 trial fits; for a user click (pixelPerKev > 0) the returned ROI is then
//  refit by the default fit, while an automated caller that delivers the peaks should refit them itself
//  (ExperimentalAutomatedPeakSearch::refit_sparse_rois).
//If no peak is found, and `reject_reason` is non-null, it is set to a short description of why (e.g.,
//  the candidate's significance was below the required value), intended for users or an LLM.
//If no peak is found because the candidate's significance was below the required value, and
//  `reject_significance` is non-null, it is set to that significance (it is left unchanged otherwise).
std::pair< PeakShrdVec, PeakShrdVec > searchForPeakFromUser( const double x,
                            double pixelPerKev,
                            const std::shared_ptr<const SpecUtils::Measurement> &data,
                            const std::vector<std::shared_ptr<const PeakDef>> &existing_peaks,
                            std::shared_ptr<const DetectorPeakResponse> drf,
                            const std::shared_ptr<const std::deque<std::shared_ptr<const PeakDef>>> &auto_search_peaks,
                            std::shared_ptr<const PeakFitDetPrefs> fitPrefs,
                            std::shared_ptr<const std::atomic<bool>> cancel_flag = nullptr,
                            std::string *reject_reason = nullptr,
                            double *reject_significance = nullptr );

//refitPeaksThatShareROI: intended to refit peaks fit for by
//  searchForPeakFromUser(...), for instance when you modify the ROI range.
//  Returns an empty result if error occurs, or is not able to produce a better
//  fit
//  meanSigmaVary is how many sigma we should limit the peak means to. A negative
//  value means no limit (untested).  Recommend 0.25.
std::vector< std::shared_ptr<const PeakDef> >
    refitPeaksThatShareROI( const std::shared_ptr<const SpecUtils::Measurement> &dataH,
                            const DetctorPtr &detector,
                            const std::vector< std::shared_ptr<const PeakDef> > &inpeaks,
                            const PeakFitUtils::CoarseResolutionType det_type,
                            const Wt::WFlags<PeakFitLM::PeakFitLMOptions> fit_options );


/** The chi2 of `peaks` - their Gaussians and skew, and their continua - against the data, per channel,
 over the channels from `startx` to `endx` (keV).
 */
double evaluate_chi2dof_for_range( const std::vector<PeakDef> &peaks,
                                   const std::shared_ptr<const SpecUtils::Measurement> &dataH,
                                   const double startx,
                                   const double endx );


/** Moves the mean and width of `peak`, whose shape (skew type or values) has been changed from that of
 `before`, so that its shape falls to half its maximum at the same two energies as that of `before`.

 A shape's location parameter is not always where its maximum is: an exponential tail convolved with
 the Gaussian (ExGauss) moves the maximum away from the mean, and widens the peak.  A fit that starts
 from the mean and width of a Gaussian, and refines them only a little (#refitPeaksWithNewSkew),
 can then not reach the data; this moves them to where the new shape matches the old one.  Shapes
 with a Gaussian core reaching past half maximum (GaussExp, Crystal Ball, ...) are left about where
 they were.

 Only a mean, and width, that are fit for are changed.  Returns whether the peak was changed; it is
 not if it (or `before`) is not a Gaussian-type peak, the half-maximum points can not be found, the
 change would be implausibly large, or it would be negligible (under 1E-4 of the width).

 The half-maximum points are not always where a fit of the new shape would put them: a Gaussian fit
 follows the body of a peak with a narrow core on a broad base (GADRAS CZT shapes at low energy), not
 its half maximum.  So a refit should also be tried from the unmoved peak (as #refitPeaksWithNewSkew does).
 */
bool keep_peak_half_max_points( PeakDef &peak, const PeakDef &before );


/** The result of #refitPeaksWithNewSkew: an entry for each input peak, in the same order. */
struct NewSkewRefit
{
  /** The refit peaks; nullptr where the ROI could not be refit. */
  std::vector<std::shared_ptr<const PeakDef>> refit;

  /** The peaks with the new skew, but not refit - what a peak whose ROI could not be refit can be left as. */
  std::vector<std::shared_ptr<const PeakDef>> start;
};//struct NewSkewRefit


/** Gives `peaks` a new skew, and refits each ROI with that skew held, so only the amplitudes, means,
 widths, and continua adjust (by a small refinement) - e.g., after a skew fit across many peaks.

 A small refinement can not get far from where it starts (the mean moves up to 0.15 sigma, the width 15%),
 so a ROI whose shape changed much is refit from two starts - the peaks where they were, and moved to keep
 their half-maximum points (#keep_peak_half_max_points) - and the refit that describes the data better is kept.

 @param set_skew Sets the skew type, and values, of a peak that is otherwise as the input peak was; also
        called for the moved peak, as the values may depend on energy.
 */
NewSkewRefit refitPeaksWithNewSkew( const std::shared_ptr<const SpecUtils::Measurement> &data,
                                    const DetctorPtr &detector,
                                    const std::vector<std::shared_ptr<const PeakDef>> &peaks,
                                    const std::function<void(PeakDef &)> &set_skew,
                                    const PeakFitUtils::CoarseResolutionType det_type );


enum MultiPeakInitialGuessMethod
{
  UniformInitialGuess,    //With a rough prefit performed
  FromDataInitialGuess,   //Tries to use second derivative
  FromInputPeaks          //uses peaks populated in 'answer', throws if answer.size!=nPeaks, or if they dont all share a continuum
};//enum MultiPeakInitialGuessMethod

/** Method to simultaneously fit for 'nPeaks' in the  the range x0 to x1.
 Used when you right-click on a ROI and ask to add a peak, as well as when the user is dragging a ROI-edge on the spectrum.
 
 The continuum is `continuum_type` if given; otherwise the ROI policy's for the range and the initial
 peaks (see `PeakRoiPolicy::choose_continuum`), or, with the legacy ROI rules (see
 `PeakFitDetPrefs::m_legacy_roi_rules`), the input peaks' type, or Linear (Quadratic for more than three
 peaks over more than 20 channels).
 
 Answer will be empty if failed to fit.
 */
void findPeaksInUserRange( double x0, double x1, int nPeaks,
                          MultiPeakInitialGuessMethod method,
                          std::shared_ptr<const SpecUtils::Measurement> dataH,
                          std::shared_ptr<const DetectorPeakResponse> detector,
                          std::shared_ptr<const PeakFitDetPrefs> fitPrefs,
                          std::vector<std::shared_ptr<PeakDef> > &answer,
                          double &chi2,
                          const std::optional<PeakContinuum::OffsetType> continuum_type = std::nullopt );


//nsigma is number of sigma away from mean of gaussian being tested to
//  consider, inorder for the peak to be in the range; for non-gaus peaks
//  peak.lowerX() and peak.upperX() are used regardless of nsigma.
//  returned peaks are sorted by mean.
std::vector<PeakDef> peaksInRange( const double lowx,
                                   const double highx,
                                   const double nsigma,
                                   const std::vector<PeakDef> &inputs );

std::vector<std::shared_ptr<const PeakDef>> peaksInRange( const double lowx,
                                   const double highx,
                                   const double nsigma,
                                   const std::vector<std::shared_ptr<const PeakDef>> &inputs );

//peaksTouchingRange(...): similar to peaksInRange(...), but instead uses the
//  peaks own definition of the peaks range (e.g. lowerX(), upperX()) to decide
//  if the peaks are in the specified range.
std::vector<PeakDef> peaksTouchingRange( double lowx, double highx,
                                         const std::vector<PeakDef> &inputs );
PeakShrdVec peaksTouchingRange( double lowx, double highx,
                                const PeakShrdVec &inputs );


//fit_to_polynomial(...):  Fits data to a polynomial function using Linear Least
//  Squares, returning the chi2 of the fit.  Assumes data is Poisson distributed.
//  'polynomial_order' 0 is a constant, 1 is a straight line, and so on.
//  Implemenetation is not very computationally efficient.
//  To calculate the y for a given x, using the result you would:
//    double y = 0.0;
//    for( int i = 0; i <= polynomial_order; ++i )
//      y += poly_coeffs[i] * std::pow( x, double(i) );
//  or call evaluate_polynomial(...)
//Will throw exception if run into numerical issues
double fit_to_polynomial( const float *x, const float *y, const size_t nbin,
                         const int polynomial_order,
                         std::vector<double> &poly_coeffs,
                         std::vector<double> &coeff_uncerts );

//evaluate_polynomial(): evaluates the polynomia found by fit_to_polynomial(...)
//  for the given x value and coefficients
double evaluate_polynomial( const double x,
                           const std::vector<double> &poly_coeffs );


/** Fits the continuum and amplitude of peaks with specified means and sigmas, over the data range specified.  Uses a
 matrix based linear regression fitter to perform minization.

 @param energies The lower-channel energies of ROI.  ROI defined by energies[0] to energies[nbin]. Must be of at least length nbin+1.
 @param data The channel counts of the ROI.  Must be of at least length nbin.
 @param nbin The number of channels in the ROI.
 @param cont_type The continuum offset type to fit for.
 @param means The peak means, in keV
 @param sigmas The peak sigmas, in keV
 @param fixedAmpPeaks The fixed amplitude peaks in the ROI, that we are not fitting for
 @param skew_type The skew type to use for peaks that are being fit
 @param skew_parameters The parameters that specify the skew; must have `PeakDef::num_skew_parameters(SkewType)` number
        of entries; if no skew is used, may be `nullptr`.
 @param[out] amplitudes The fit peak amplitudes
 @param[out] continuum_coeffs The fit continuum coefficients
 @param[out] amplitudes_uncerts The (statistical) uncertainties for the amplitudes
 @param[out] continuum_coeffs_uncerts The (statistical) uncertainties for the continuum coefficients
 @returns The chi2 of the ROI

 Skew uncertainties are also not taken into account in determining amplitude or continuum uncertainties.

 Throws exception upon ill-posed input.
 */
double fit_amp_and_offset( const float *energies, const float *data, const size_t nbin,
                           const PeakContinuum::OffsetType cont_type,
                           const double ref_energy,
                           const std::vector<double> &means,
                           const std::vector<double> &sigmas,
                           const std::vector<PeakDef> &fixedAmpPeaks,
                           const PeakDef::SkewType skew_type,
                           const double *skew_parameters,
                           std::vector<double> &amplitudes,
                           std::vector<double> &continuum_coeffs,
                           std::vector<double> &amplitudes_uncerts,
                           std::vector<double> &continuum_coeffs_uncerts );

/** Get the chi2 and degrees of freedom for a peaks that share a ROI.
 All peaks in 'peaks' _must_ share the same continuum (or else assert will happen).

 @param channel_count_uncerts Optional pointer to channel uncertainties (standard deviations).
        If provided, must have same size as data channel count, and all values must be > 0.
        Values will be squared to get variance for chi2 calculation.
        If nullptr (default), uses Poisson variance: max(ndata, 1.0)
 */
void get_chi2_and_dof_for_roi( double &chi2, double &dof,
                               const std::shared_ptr<const SpecUtils::Measurement> &data,
                               const std::vector<PeakDef *> &peaks,
                               const std::vector<float> *channel_count_uncerts = nullptr );

//set_chi2_dof(): computes and sets the Chi2/Dof for gaussian peaks with index
// 'startpeakindex' through 'startpeakindex + npeaks'.
//  Takes into account sharing of ROI between peaks.
//  returns the total number of degrees of freed, of all ROIs
//
// @param channel_count_uncerts Optional pointer to channel uncertainties (standard deviations).
//        If provided, must have same size as data channel count, and all values must be > 0.
//        Values will be squared to get variance for chi2 calculation.
//        If nullptr (default), uses Poisson variance: max(ndata, 1.0)
double set_chi2_dof( std::shared_ptr<const SpecUtils::Measurement> data,
                   std::vector<PeakDef> &fitpeaks,
                   const size_t startpeakindex, const size_t npeaks,
                   const std::vector<float> *channel_count_uncerts = nullptr );

//chi2_for_region(...): gives the chi2 or a region of data, given
//  the input peaks.
double chi2_for_region( const PeakShrdVec &peaks,
                        const std::shared_ptr<const SpecUtils::Measurement> &data,
                        const int lowBin,
                        const int highBin );

//stat_threshold: this is how incompatible with background/continuum the data
//                must be, before a peak is allowed to exist.  Reasonable
//                numbers for this are probably between 1 and 5.
//hypothesis_threshold: this specifies how well the peak must match in shape
//                      to a gaussian in order to keep the peak.  The higher
//                      this number, the more like a gaussian it must be. It
//                      is actually the ratio of the null hypothesis chi2
//                      to the test hypothesis chi2.  A reasonable value for
//                      this seems to be 4.
//
//The two statistics are summed over +-2.5 sigma of the peak (the whole ROI for a step continuum): the
//  ROI's model as fit, and the "null" model without the peak, whose continuum is refit over that window.
//  By default they are modified-Neyman chi2 values and the null refit is least squares.  With
//  `by_likelihood` (for a peak whose ROI was fit by Poisson likelihood) they are Poisson deviances, and the
//  null continuum is the Poisson maximum-likelihood fit - so `stat_threshold` is compared to twice the log
//  of the likelihood ratio.  `statistics`, if given, receives the two values.
struct SignificanceTestStatistics
{
  double with_peak = 0.0;
  double without_peak = 0.0;
};

bool chi2_significance_test( const PeakDef &peak,
                             const double stat_threshold,  //this is how large the chi2 without the peak must be, inorder for peak to be necessary - the higher the number this is, the further away from the background the data must be before a peak becomes necaassary
                             const double hypothesis_threshold,  //this says roughly how good a gaussian explains the excess of data over background - higher the number input, the more closer to a gaussian the shape has to be
                             std::vector<PeakDef> other_peaks,
                             const std::shared_ptr<const SpecUtils::Measurement> &data,
                             const bool by_likelihood = false,
                             SignificanceTestStatistics *statistics = nullptr );


namespace ExperimentalAutomatedPeakSearch
{
  /** Searches a spectrum for peaks.

   The candidate peaks (`secondDerivativePeakCanidatesWithROI`) are fit in rounds: each round fits, largest
   first, the candidates far enough from each other (`causilyDisconnectedPeaks`) for their fits to be
   independent, each with the peaks fit before the round.  On HPGe, a candidate rejected in a round with no
   fitted peaks to give the expected width gets one more try in a later round, unless it was rejected as
   insignificant (below 3 sigma).  `singleThreaded` only says whether a round's fits run in a thread pool or
   one after another; the peaks found are the same.

   `fitPrefs` may be null.  In that case a local default preference object is
   created and its coarse detector type is inferred from `meas`; callers that
   do not own application/DRF preferences therefore get the same documented
   fallback in Debug and Release builds.

   `cancel_flag` is optional.  When non-null and `*cancel_flag == true` the
   search aborts at its next cooperative check point and returns the peaks fit
   so far.  See `SpecMeas::peak_search_cancel_flag()`.
   */
  std::vector<std::shared_ptr<const PeakDef> >
              search_for_peaks( const std::shared_ptr<const SpecUtils::Measurement> meas,
                                const std::shared_ptr<const DetectorPeakResponse> drf,
                                std::shared_ptr<const std::deque< std::shared_ptr<const PeakDef> > > origpeaks,
                                const bool singleThreaded,
                                std::shared_ptr<const PeakFitDetPrefs> fitPrefs,
                                std::shared_ptr<const std::atomic<bool>> cancel_flag = nullptr );


  /** The search's last step for a high-resolution spectrum: removes peaks whose width does not fit the
   others.  With more than five peaks a resolution function is fit to them and a peak far from it is
   removed (or split in two); with three to five, a peak at least twice as wide as the reference width
   of a higher-energy peak is removed, the reference being the highest-energy peak no narrower than
   `PeakFitUtils::ge_fano_limited_fwhm` (peaks above it are kept).  Fewer than three are returned as is.
   */
  std::vector<std::shared_ptr<const PeakDef> > filter_anomolous_width_peaks_highres(
                          const std::shared_ptr<const SpecUtils::Measurement> meas,
                          std::vector<std::shared_ptr<const PeakDef> > input,
                          std::shared_ptr<const PeakFitDetPrefs> fitPrefs,
                          const std::shared_ptr<const std::atomic<bool>> &cancel_flag );


  /** Recovers real background peaks sitting underneath foreground peaks.

   For each foreground peak that has NO matching background automated-search peak, this actively
   tests whether a statistically significant peak exists at that energy in the background
   spectrum, and if so fits it and adds it to the background peak set.  This lets the
   "elevated above background" comparison (see `AnalystChecks::detected_peaks`) correctly EXCLUDE
   non-elevated NORM lines (which a low-statistics background auto-search may have missed) instead
   of mis-flagging them as foreground sources.

   Algorithm:
     1. Collect foreground peaks whose energy has no matching background auto peak (using the same
        ~0.75*avg_fwhm rule the elevation test uses); dedup co-located candidates.
     2. Cheap Currie pre-screen (`DetectionLimitCalc::currie_mda_calc`) on the background at each
        candidate energy - only candidates with a real statistical count excess proceed to a fit.
     3. Fit each surviving candidate in parallel on the background spectrum using the same
        automated `searchForPeakFromUser(E,-1.0,...)` machinery the whole-spectrum search uses, so
        recovered peaks meet the same acceptance criteria.
     4. Merge the fit results into the background set (remove superseded peaks, add the refit ROI
        group), keeping ROI groups intact.

   @returns The augmented background auto-search peak set, or `background_auto_peaks` unchanged if
            nothing was recovered.  Never mutates the input deque (builds a fresh one when changed).
   */
  std::shared_ptr<const std::deque<std::shared_ptr<const PeakDef>>>
    recover_background_peaks_under_foreground(
        const std::vector<std::shared_ptr<const PeakDef>> &foreground_peaks,
        const std::shared_ptr<const SpecUtils::Measurement> &background_spectrum,
        const std::shared_ptr<const std::deque<std::shared_ptr<const PeakDef>>> &background_auto_peaks,
        const std::shared_ptr<const DetectorPeakResponse> &background_drf,
        std::shared_ptr<const PeakFitDetPrefs> fitPrefs,
        std::shared_ptr<const std::atomic<bool>> cancel_flag = nullptr );

  /** Significance cuts of the automated search's peak acceptance tests (user clicks keep their own,
   lower, values).  The search reads `search_cuts()`; an evaluation harness may change it before any
   search starts (it is not synchronized, and production code never writes it).
   */
  struct SearchCuts
  {
    /** `check_highres_single_peak_fit`: a peak needs area/uncertainty of at least `highres_min_nsigma`,
     or of `highres_low_stat_min_nsigma` / `highres_med_stat_min_nsigma` (with a minimum area) in a low or
     medium statistics region.  Its ROI chi2/dof cut applies only below `highres_chi2dof_cut_max_nsigma`. */
    double highres_min_nsigma = 5.0;
    double highres_low_stat_min_nsigma = 3.5;
    double highres_med_stat_min_nsigma = 4.25;
    double highres_chi2dof_cut_max_nsigma = 100.0;

    /** Gross-count significance (Gaussian area over the square root of the data) the other checks
     require: `check_lowres_single_peak_fit`, `check_lowres_multi_peak_fit`, `check_highres_multi_peak_fit`. */
    double lowres_single_min_nsigma = 3.0;
    double lowres_multi_min_nsigma = 2.75;
    double highres_multi_min_nsigma = 3.0;

    /** Area/uncertainty a peak recovered by `recover_background_peaks_under_foreground` must have. */
    double background_recovery_min_nsigma = 2.0;

    /** The area-significance cut of `check_highres_single_peak_fit` reads a peak's detection significance
     (`PeakFitLM::peak_detection_significance`) from its chi2 trial fit, but for a sparse ROI
     (`PeakFitLM::is_sparse_roi`) from that ROI's likelihood refit - unless this is set, when the chi2
     weights are used throughout (the decisions of the code before 2026-10).  Measured on the GADRAS-inject
     corpus (2026-10, target/peak_fit_improve_ai `--search-only`), the likelihood refit's significance
     found 291 more moderate HPGe photopeaks and 67 fewer peaks on no truth line, for ~65% more search CPU.
     Kept to compare against. */
    bool detection_z_chi2_weights = false;
  };//struct SearchCuts

  SearchCuts &search_cuts();

  /** The search decides which peaks to keep with chi2 trial fits (its acceptance tests compare
   modified-Neyman chi2 values) and returns those fits - they are evidence for the code that consumes
   them (fit_peaks_for_nuclides, AnalystChecks, ...), whose decisions were tuned on them.  Where the
   search's peaks become reported peaks, they are first fit like any other peak with this function: each
   ROI of `peaks` that the default fit refits by Poisson likelihood (`PeakFitLM::is_sparse_roi`) is refit
   that way.  ROIs holding any of `keep` (by address; e.g., the caller's existing peaks) or a non-Gaussian
   peak are left as they are, as is a ROI whose refit fails or changes its number of peaks.  `fit_options`
   are those of the refit; without a refinement limit in them, `SmallRefinementOnly` is used.  Peaks are
   returned sorted by mean.
   */
  std::vector<std::shared_ptr<const PeakDef>> refit_sparse_rois( const std::vector<std::shared_ptr<const PeakDef>> &peaks,
                                                                 const std::shared_ptr<const SpecUtils::Measurement> &data,
                                                                 const PeakFitUtils::CoarseResolutionType det_type,
                                                                 const std::set<const PeakDef *> &keep,
                                                                 const Wt::WFlags<PeakFitLM::PeakFitLMOptions> fit_options = {} );
}//namespace ExperimentalAutomatedPeakSearch




#endif //#ifndef PeakFit_h
