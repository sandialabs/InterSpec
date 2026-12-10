#ifndef PeakSkewDetect_h
#define PeakSkewDetect_h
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
#include <memory>
#include <string>
#include <vector>

#include "InterSpec/PeakDef.h"
#include "InterSpec/PeakFitUtils.h"

namespace SpecUtils
{
  class Measurement;
}

struct PeakFitDetPrefs;


/** Detects, from a spectrum's own peaks, whether its peaks have a skew (tail) - and which skew shape
 describes it - so the skew can be used when nothing else (the user, a DRF, the file) gives one.

 The detection starts from the peaks the automated search fit without skew, and only adopts a skew
 that is positively identified and an improvement:
 1. Candidate ROIs: strong, isolated peaks, no wider than the spectrum's resolution curve allows
    (an unresolved multiplet looks like a tail), away from 511 keV, the HPGe x-ray region, and steep
    continua, and with enough counts that a tail of a few percent could be seen at all.
 2. A quick screen, without fits: the residuals of the Gaussian fit on each side of each peak, and
    the peak's half-widths at 1/10 and 1/50 of its maximum against a Gaussian's.  If the ROIs do not
    agree that there is a tail, the detection stops there (no skew).  Its verdict on which side(s)
    have a tail decides which shapes are tried.
 3. Each candidate shape is fit to each ROI on its own; each ROI is one vote, so one or two big
    peaks can not decide alone.  A ROI that a neighbouring Gaussian explains about as well as the
    skew does not vote, and neither does one whose tail is far off the trend of the others.
 4. A shape is adopted only if enough ROIs vote for it, the vote survives leaving out any one ROI
    and the two largest ones, the shape fit to the other ROIs improves the fit of each ROI held out
    (cross-validation; each ROI's gain capped), it changes the peak areas by a material amount, and the fit is not pinned
    at a parameter bound.
 5. The skew values that would be used - one joint fit to the voting ROIs, linear in energy across the
    spectrum, but not extrapolated to an implausibly large tail at its ends - must not make any ROI
    fit clearly worse than without skew.
 A spectrum with only one or two usable ROIs (a Cs137 or Co60 source, say) can not vote: there each
 ROI must show the shape strongly on its own, and the shape is used constant in energy (see
 `SkewDetectOptions::allow_few_rois`).

 Everything here is thread-safe, and nothing uses the Wt GUI.
 */
namespace PeakSkewDetect
{
  /** The thresholds of the detection; the defaults come from the study in
   target/peak_fit_improve_ai/harness/skew_detect_study.cpp.
   */
  struct SkewDetectOptions
  {
    // ---- ROI selection ----
    /** The detection significance (`PeakFitLM::peak_detection_significance`) a ROI's peak needs. */
    double min_significance = 10.0;

    /** A tail holding this fraction of the peak's area must be at least `min_tail_visibility_z`
     sigma above the continuum in the low-side window for the ROI to be used: a weaker peak can not
     tell a tail from noise.  */
    double tail_visibility_fraction = 0.03;
    double min_tail_visibility_z = 2.0;

    /** No other peak may be within this many FWHM below (or above) the ROI's peak. */
    double isolation_low_fwhm = 3.0;
    double isolation_high_fwhm = 2.0;

    /** The most the peak's FWHM may be above the spectrum's resolution curve, as a fraction. */
    double max_fwhm_excess = 0.15;

    /** Peaks below this energy are not used (keV): the x-rays' natural line widths make tails.
     CZT resolution hides the natural widths, so it has its own (lower) value. */
    double hpge_min_energy = 125.0;
    double czt_min_energy = 50.0;

    /** The most the continuum may change between -3 and +3 sigma of the peak, as a fraction of the
     peak's height (a Compton edge or backscatter peak mimics a tail). */
    double max_continuum_change = 0.25;

    /** The ROI must extend at least this many sigma below, and above, its peak. */
    double min_roi_low_sigma = 3.5;
    double min_roi_high_sigma = 3.0;

    size_t max_rois = 15;
    size_t min_rois = 3;

    /** With fewer than `min_rois` usable ROIs, but at least one - a source with one or two strong lines,
     like Cs137, Co60 or In111 - there is no vote across ROIs, so each ROI must show the shape on its own:
     the quick screen must see the tail in every ROI; a neighbouring Gaussian must not fit a ROI as well
     as the shape does (it must fit worse by `few_neighbour_margin`); the fitted peak's area must lie
     inside the ROI (`few_max_outside_fraction`); each ROI's own fit
     must gain at least the per-ROI significance threshold (`roi_vote_sigma`), and the strongest at
     least `few_min_gain` (both divided by the skewed fit's statistic per degree of freedom, if over 1);
     with two ROIs, the shape fit to one must not make the other fit worse; and the median area change
     must be at least `few_min_area_change`.  The shape is then used constant in energy (one or two
     energies do not fix a slope), and must pass the same do-no-harm check.
     */
    bool allow_few_rois = true;
    double few_min_gain = 25.0;
    double few_neighbour_margin = 0.0;
    double few_min_area_change = 0.0;

    /** A shape whose fit puts more than this fraction of a ROI's peak area outside the ROI - a long tail
     traded against the continuum - has its area set by an extrapolation, not by the data.  Many ROIs
     sharing one shape constrain that; one or two do not, so with few ROIs such a shape is not adopted.
     (On the synthetic CZT study the over-corrected areas had 6-51 % outside, the good ones mostly < 5 %.)
     */
    double few_max_outside_fraction = 0.05;

    /** When fewer than `min_rois` ROIs pass every test, counting the ones wider than the resolution
     trend allows (`max_fwhm_excess`), keep the wide ones too: the trend then rests on a few, often
     low-energy, lines and a strong tail widens a no-skew fit, and the few-ROI rules' neighbour test
     tells a tail from an unresolved neighbour instead.
     */
    bool few_keep_wide_rois = true;

    /** Which GADRAS tail "extent" (slope) coefficients the GADRAS CZT shape fits, besides the tail
     amplitudes: 0 none (held at 0), 1 the low tail's, 2 both.  Unlike the powers, an extent is not
     degenerate with the amplitude at one energy: it sets how fast the tail falls.  The generic GADRAS
     shape (HPGe) never fits them: GADRAS's own HPGe characterizations all leave them at 0, and fitting
     them on the real HPGe calibration spectra only traded one marginal shape for another.  On real
     CZT calibration spectra (GADRAS-DRF-Detectors) fitting both took Cs-137 from chi2/channel 0.92
     to 0.67 and Co-60 from 2.97 (Crystal Ball) to 1.32, and Th-228 was detected only with both.
     */
    int gadras_fit_extents = 2;

    // ---- Quick screen ----
    /** A ROI shows a tail on a side when the residual z of its near (1.5-3 sigma out) or far (3-6
     sigma) side window is at least this, or its half-width at 1/10 (1/50) maximum is at least
     `screen_min_hwtm_ratio` (`screen_min_hw50_ratio`) times a Gaussian's.  A mild exponential tail
     shows mostly beyond 3 sigma, and in the 1/50 width more than the 1/10 width. */
    double screen_side_z = 2.0;
    double screen_min_hwtm_ratio = 1.05;
    double screen_min_hw50_ratio = 1.05;

    /** The fraction of the ROIs that must show a tail on a side (and at least two) for that side to
     be consistent.  The screen only saves time: the full evidence never adopted a skew for the study's
     no-skew detector, while a half missed a quarter of the spectra it would adopt one for (20x
     statistics). */
    double screen_min_fraction = 0.25;

    /** For studies: fit every candidate even when the screen says there is no tail.  The screen
     verdict is still reported, and still decides the result. */
    bool always_run_full_evidence = false;

    // ---- Per-ROI evidence ----
    /** Diagnostic only: a ROI's own fit of a shape is significant when its statistic improves by at
     least the chi2 quantile, for the shape's number of fit skew parameters, at this many sigma. */
    double roi_vote_sigma = 3.0;

    /** A ROI is ambiguous - its "tail" may be a neighbouring line - and does not vote, when the fit
     without skew plus one more Gaussian on the tail side beats the skewed fit's statistic by more than
     `neighbour_margin`, or `neighbour_margin_fraction` of the skewed fit's gain if more (no shape is
     exact: a very strong peak's neighbour fit can edge out the right shape).  In a single ROI an
     unresolved neighbour and a tail look alike, so a tie does not make a ROI ambiguous: the agreement
     across ROIs is what tells a detector's tail from a few lines' neighbours.
     */
    double neighbour_margin = 6.0;
    double neighbour_margin_fraction = 0.1;

    /** A ROI whose tail fraction is more than this many MADs (and `outlier_min_abs` absolute) from
     the robust energy trend of the others does not vote (needs at least 5 ROIs). */
    double outlier_mads = 3.5;
    double outlier_min_abs = 0.01;

    // ---- Spectrum decision ----
    /** The ROIs are split into `heldout_folds` folds (in turn by strength, so each fold's complement
     keeps strong ROIs); the shape fit to all the other folds is held for each ROI of a fold.  With no
     more ROIs than folds, each ROI is held out on its own.  A held-out ROI votes when the statistic gain it would show were its data exactly
     that held model (its expected gain) is at least `min_expected_gain` - when it could tell the shape
     from none - and it votes for the shape when its actual held-out gain is positive (the expected
     gain is about +e if the shape is right, and -e if there is no skew).  A shape needs `min_votes`
     votes for, and `min_vote_fraction` of the votes.  The vote must also hold without any one voting
     ROI (`min_votes_without_one` votes for, and the fraction), and without the two largest voting ROIs
     (`min_votes_without_largest`, and the fraction): three ROIs that all agree pass, as the smallest
     one's held-out vote confirms the shape the two largest show.
     */
    size_t heldout_folds = 4;
    double min_expected_gain = 2.0;
    size_t min_votes = 3;
    size_t min_votes_without_one = 2;
    size_t min_votes_without_largest = 1;
    double min_vote_fraction = 2.0 / 3.0;

    /** The summed held-out statistic gain needed, each ROI's contribution capped at
     `heldout_cap_median_multiple` times the median gain (but not below `heldout_cap_floor`). */
    double min_heldout_gain = 15.0;
    double heldout_cap_median_multiple = 3.0;
    double heldout_cap_floor = 25.0;

    /** The median relative change, from no skew, of the areas of the ROIs voting for the shape
     (with the held-out shape), needed. */
    double min_area_change = 0.005;

    /** Held-out gain a shape with more fit parameters needs, per extra parameter, over a simpler
     passing one. */
    double complexity_margin_per_param = 10.0;

    /** Do no harm, with the skew values that would be used (held, linear in energy across the spectrum):
     the tail fraction they extrapolate to at the spectrum's ends is limited to `max_end_tail_factor`
     times the largest at the ROIs' energies, plus `end_tail_allowance` (an end's values are pulled in
     toward the ROIs as far as needed), and no ROI, voting or not, may then fit worse than without skew
     by more than `max_roi_harm` (statistic, divided by the no-skew fit's statistic per degree of freedom
     if that is over 1).  A shape failing this is dropped, and the choice made again.
     */
    double max_roi_harm = 9.0;
    double max_end_tail_factor = 2.0;
    double end_tail_allowance = 0.01;

    /** Fit the trials by Poisson likelihood (compare deviances); else by chi2. */
    bool use_likelihood = true;

    /** The shapes to try; empty for the defaults of the detector type (see `default_candidates`). */
    std::vector<PeakDef::SkewType> candidates;
  };//struct SkewDetectOptions


  /** The shapes tried for a detector type, simplest first. */
  std::vector<PeakDef::SkewType> default_candidates( const PeakFitUtils::CoarseResolutionType det_type );

  /** If the shape has a tail on the low (and/or high) energy side. */
  bool has_low_tail( const PeakDef::SkewType type );
  bool has_high_tail( const PeakDef::SkewType type );


  /** What the quick screen found for one ROI. */
  struct RoiScreen
  {
    double energy = 0.0, area = 0.0, significance = 0.0;
    double fwhm = 0.0, fwhm_trend = 0.0;  // the peak's (fit without skew) and the resolution curve's
    double low_side_z = 0.0, high_side_z = 0.0;  // residual z of the side windows [1.5,3] sigma out
    double low_far_z = 0.0, high_far_z = 0.0;    // residual z of the side windows [3,6] sigma out
    /** Half-width at 1/10 (1/50) of maximum over that at 1/2, on each side, over a Gaussian's value;
     0 when it could not be measured. */
    double low_hwtm_ratio = 0.0, high_hwtm_ratio = 0.0;
    double low_hw50_ratio = 0.0, high_hw50_ratio = 0.0;
    /** Residual counts 3-6 sigma below the peak over those 1.5-3 sigma below (diagnostic). */
    double low_far_to_near = 0.0;
    bool low_tail = false, high_tail = false;
    // Statistic gain of the no-skew fit plus a neighbouring Gaussian on the low (high) side
    double neighbour_low_gain = 0.0, neighbour_high_gain = 0.0;
  };//struct RoiScreen


  /** One shape's fit to one ROI. */
  struct RoiShapeFit
  {
    PeakDef::SkewType type = PeakDef::SkewType::NoSkew;
    bool valid = false;
    double statistic = 0.0;      // chi2, or deviance
    double gain = 0.0;           // no-skew statistic minus this one
    double area = 0.0;           // of the ROI's peak
    double area_change = 0.0;    // relative to the no-skew fit
    double low_tail_fraction = 0.0;  // of the area beyond 2 sigma below the mean, less a Gaussian's
    double high_tail_fraction = 0.0;
    double outside_fraction = 0.0;   // of the peak's area outside the ROI: extrapolated, not seen in the data
    double edge_tail_share = 0.0;    // the peak's share of the model in the ROI's lowest channel (diagnostic)
    std::vector<double> skew_values;
    bool at_bound = false;
  };//struct RoiShapeFit


  /** The per-ROI evidence for one shape, and its spectrum-level verdict. */
  struct ShapeResult
  {
    PeakDef::SkewType type = PeakDef::SkewType::NoSkew;
    size_t num_fit_pars = 0;
    double vote_threshold = 0.0;     // own-fit gain for a ROI to be significant alone (diagnostic)
    std::vector<RoiShapeFit> roi_fits;     // the ROIs' own fits, indexed as SkewDetectResult::rois
    std::vector<bool> ambiguous;           // a neighbouring Gaussian explains it clearly better
    std::vector<bool> outlier;             // tail fraction off the trend of the others
    std::vector<bool> sensitive;           // held out, with an expected gain of `min_expected_gain`: votes
    std::vector<bool> votes_for;           // a sensitive ROI whose held-out gain is positive
    std::vector<double> expected_roi_gains;  // NaN for ROIs not held out
    size_t num_voting = 0, num_for = 0;
    bool votes_pass = false, leave_one_out_pass = false, drop_two_largest_pass = false;
    double heldout_gain = 0.0;             // capped sum
    std::vector<double> heldout_roi_gains; // uncapped, NaN for ROIs not held out
    double median_area_change = 0.0;
    bool joint_at_bound = false;
    std::string extrapolation_limit;       // the spectrum end(s) whose values were pulled in, or empty
    double worst_harm = 0.0;               // largest (over-dispersion scaled) statistic increase of a ROI, final values held
    bool passed = false;
    std::string reason;                    // why it did not pass, or empty
  };//struct ShapeResult


  struct SkewDetectResult
  {
    /** The preferences to use: a copy of the given ones with the detected skew type, and its values
     held (energy dependent ones at the spectrum's lowest and highest energies), and
     `LoadingSource::FromSpectralData`.  Null if no skew was adopted. */
    std::shared_ptr<const PeakFitDetPrefs> prefs;

    PeakDef::SkewType skew_type = PeakDef::SkewType::NoSkew;

    /** One line on what was decided, and why. */
    std::string summary;

    PeakFitUtils::CoarseResolutionType det_type = PeakFitUtils::CoarseResolutionType::Unknown;
    size_t num_candidate_rois = 0;   // ROIs considered, before the selection cuts
    /** The ROIs not used: their strongest peak's energy, and the cut ("significance", "energy", "511",
     "extent", "isolation", "fwhm", "continuum", "visibility", "max_rois"). */
    std::vector<std::pair<double,std::string>> rejected_rois;
    std::vector<RoiScreen> rois;     // the ROIs used
    std::vector<std::vector<std::shared_ptr<const PeakDef>>> roi_peaks;  // their peaks, as given
    bool screen_low_tail = false, screen_high_tail = false;
    /** Fewer than `SkewDetectOptions::min_rois` ROIs: decided by the rules for one or two ROIs. */
    bool few_rois = false;
    std::vector<ShapeResult> shapes;
    double cpu_seconds = 0.0;
  };//struct SkewDetectResult


  /** If the skew of a spectrum with these preferences may be detected: no preferences, or ones not
   set by the user or a DRF, with no skew - or a skew that was itself detected from the spectrum
   (see `is_redetection`) - for an HPGe or CZT detector (`det_type`, else the preferences' type).
   */
  bool is_eligible( const PeakFitDetPrefs *prefs, const PeakFitUtils::CoarseResolutionType det_type );

  /** If these preferences hold a skew detected from the spectrum (`LoadingSource::FromSpectralData`).
   The preferences belong to the whole file, but a skew is detected from the samples displayed then:
   when other samples are displayed, it is detected again from them (searched without skew, as on
   load), and replaced if their peaks show one - else kept.  A shape found at, say, 88 keV in one
   sample of a calibration file is then not what fits the 662 keV peak of another.
   */
  bool is_redetection( const PeakFitDetPrefs *prefs );


  /** Detects the skew of `data`'s peaks; see the namespace comment.

   @param data The spectrum `peaks` were fit to.
   @param peaks The automated-search peaks, fit without skew.
   @param det_type High or CZT; anything else gives no skew.
   @param base_prefs The spectrum's current preferences, copied into the result (may be null).
   @param options The thresholds.
   @param cancel If it becomes true, the detection stops, with no skew.

   Never throws.
   */
  SkewDetectResult detect_skew( const std::shared_ptr<const SpecUtils::Measurement> &data,
                                const std::vector<std::shared_ptr<const PeakDef>> &peaks,
                                const PeakFitUtils::CoarseResolutionType det_type,
                                const std::shared_ptr<const PeakFitDetPrefs> &base_prefs,
                                const SkewDetectOptions &options = SkewDetectOptions(),
                                const std::shared_ptr<const std::atomic<bool>> &cancel = nullptr );


  /** `current` (the defaults if null) with the skew of `detected` - its type and values, not ROI
   independent - and marked `LoadingSource::FromSpectralData`; the detector type is `detected`'s where
   `current` leaves it Unknown.  The rest of `current` is kept.
   */
  std::shared_ptr<PeakFitDetPrefs> with_detected_skew( const PeakFitDetPrefs *current,
                                                       const PeakFitDetPrefs &detected );


  /** The peaks with the skew of `prefs` held, each ROI refit (its peaks, means, widths, continuum).
   A ROI whose refit fails is kept as it was, but for the skew.  Peaks whose detection significance
   falls below `min_significance` are dropped.  Returns empty if `cancel` is set while it runs.
   */
  std::vector<std::shared_ptr<const PeakDef>> refit_with_skew(
                                 const std::shared_ptr<const SpecUtils::Measurement> &data,
                                 const std::vector<std::shared_ptr<const PeakDef>> &peaks,
                                 const PeakFitDetPrefs &prefs,
                                 const PeakFitUtils::CoarseResolutionType det_type,
                                 const double min_significance = 0.0,
                                 const std::shared_ptr<const std::atomic<bool>> &cancel = nullptr );
}//namespace PeakSkewDetect

#endif //PeakSkewDetect_h
