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

#ifndef GlobalFitSpike_h
#define GlobalFitSpike_h

/** The global-continuum spike: an alternative to FitPeaksForNuclides::fit_peaks_for_nuclides for
 scintillators, fitting the whole analysis range at once (see GlobalFitCore.h for the model).

   1. Resolution from the automated-search peaks (detail::fit_fwhm_function_robust); the energy axis is
      warped by it so the continuum's stiffness is one number in FWHM.
   2. Every line of the requested sources (aged as the GUI ages them; NaI iodine escapes and pair
      escapes added) is grouped into "features": lines closer than `merge_fwhm` FWHM share a column.
   3. With a background spectrum, its continuum is fit on its own and enters as a template scaled to the
      foreground live time; its peaks become fixed or free line columns.  Without one, foreground search
      peaks on common background lines are free columns.  Other strong, unexplained search peaks become
      nuisance columns, so the continuum is not asked to absorb them.
   4. Two passes: free non-negative feature amplitudes, then Compton edges and backscatter bumps for
      the strong lines, multi-line feature weights from the fitted relative efficiency, and a width
      scale search.  A feature is delivered when its deviance test gives z >= `present_z` and its area
      is within an envelope of what the relative efficiency of the source's other lines predicts.
   5. Delivered peaks are grouped into ROIs (the hand-fit sharing rule), each with a Linear (else
      Quadratic) continuum fit to the global model less the ROI's own peaks.

 Harness-only research code; see ~/.claude/plans/i-would-like-to-eventual-kite.md. */

#include <map>
#include <string>
#include <vector>
#include <memory>

#include "InterSpec/PeakDef.h"
#include "InterSpec/PeakFitUtils.h"
#include "InterSpec/RelActCalcAuto.h"

namespace SpecUtils
{
  class Measurement;
}

namespace GlobalFitSpike
{

struct Options
{
  double smoothing_length = 1.0;      // continuum stiffness L, FWHM
  int penalty_order = 3;
  double knot_spacing = 0.5;          // FWHM
  double min_energy = 15.0;           // keV; the range starts at the first live channel above this
  bool turn_on = true;                // model the detector turn-on: the whole model times Phi((E-E0)/w)
  double min_visible_fraction = 0.2;  // a feature the turn-on cuts is delivered while this much of it passes
  double turnon_zone_fwhm = 1.0;      // NaI: within this many FWHM above the turn-on's 90 % point a feature is
  double turnon_zone_min_z = 10.0;    // ... delivered only this plain (0 = no zone; on LaBr3 and CZT it cost real
                                      // x-rays at the threshold - Gd153, Eu154, I124, Pu238 - g54)
  bool tie_below_range = false;       // features centred below the first live channel share their source's column
                                      // (off: cost SAM Br76 and Ra226, fixed nothing; g54)
                                      // (below half: as its visible part)
  double min_relative_yield = 1.0E-6; // gammas weaker than this fraction of their source's strongest gamma are dropped
  double min_relative_yield_xray = 1.0E-7;   // ... x-rays far weaker (decay-data x-ray yields can be badly low)
  bool tie_weak_features = true;      // features unseen in pass 1 and predicted weak share their source's column
  double tie_max_predicted_z = 1.0;   // ... "predicted weak": relative-efficiency z below this
  bool tier_partial_prediction = false;  // ... a gamma feature predicted from the lines whose source has an
                                      // efficiency (off: one line of a source without one ties the feature - U235
                                      // 143.8 keV on CZT).  Off: on SAM's uranium and plutonium it freed features that
                                      // threw the presence tests (Uore lost Ra226's 352 keV line, U233 its 583; g54)
  double free_min_relative_yield = 0.01;   // before the efficiency is known, lines this strong (within their kind) are free
  double union_fwhm = 1.5;            // free features this close are also tested together ...
  double union_member_min_z = 2.0;    // ... and one is delivered if the union is significant and it reaches this alone
  double merge_fwhm = 0.75;           // a source's lines whose weighted centroids are this close share a feature
  double merge_bin_factor = 1.0;      // ... in FWHM combined in quadrature with this many channel widths (0 = the FWHM
                                      // alone, g55: SAM's coarse channels left more columns than channels at 60 keV)
  bool tie_iodine_escapes = true;     // NaI iodine escapes ride in their parent's column at their escape fraction
  double cross_merge_fwhm = 0.3;      // features of different sources this close become one column
  double promote_search_z = 3.0;      // a tied feature with a search peak this significant ...
  double promote_fwhm = 0.5;          // ... this close is freed
  bool physics_terms = true;          // Compton edges and backscatter for strong lines
  bool step_terms = true;             // a step under each strong feature (small-angle scatter piles up just below
  double step_min_z = 8.0;            // ... a line), for features this significant in pass 1, ...
  double step_decay_fwhm = 3.0;       // ... decaying below the line over this many FWHM, ...
  bool czt_step_terms = false;        // ... not for CZT (its low-side tail is peak area) unless this is set
  bool czt_tail = false;              // CZT peaks have a low-side tail (incomplete charge collection): InterSpec's
                                      // GADRAS CZT shape, its tail measured on the strong features.  Off: a tail
                                      // measured by deviance takes continuum below 300 keV, few spectra have a
                                      // strong line above, and the class prior that fixed the GR1 above 1 MeV
                                      // (-17 % -> +6 %) overshot the held-out 1 cm cube as much (-9 % -> +13 %);
                                      // in InterSpec the detector response's skew should supply it (g31, g32)
  double tail_min_z = 30.0;           // ... this strong, ...
  double tail_min_energy = 300.0;     // ... and this high (below, a tail measured by deviance takes scatter shoulders
                                      // and x-ray multiplets: 22 % at < 100 keV vs 8-11 % above 200 on the GR1);
                                      // a power law in energy through them sets the shape
  double tail_prior_661 = 10.0;       // ... with a class prior, as for the widths: a tail of this % at 661 keV ...
  double tail_prior_power = 1.5;      // ... growing as (E/661)^power, weighing as a z = tail_prior_weight feature
  double tail_prior_weight = 10.0;    // ... at 200, 661 and 1500 keV (0 = measured tails only)
  std::string skew_drf_dir;           // a GADRAS detector directory: every column and delivered peak takes its peak
                                      // shape (skew), held fixed, as a detector response's would in InterSpec (the
                                      // user's call for CZT, 2026-11-07); empty = Gaussian (or czt_tail)
  int drf_fwhm = 2;                   // ... and its resolution curve: 0 unused, 1 the shape the search peaks scale
                                      // (instead of the detector class's), 2 the resolution model as it is (strong
                                      // features still correct it, see width_refine): on a weak 1 cm CZT phantom one
                                      // search peak over a scatter hump scaled the curve 2x (g46); 2 = g47
  double step_min_room = 2.0;         // ... with this many resolution widths (merge_bin_factor's) above the turn-on's
                                      // 90 % point (0 = g55)
  double step_max_energy = 300.0;     // ... for lines up to this energy (keV; above it a shield's scatter spreads far
                                      // below the line, and a step only takes peak counts)
  double physics_min_energy = 250.0;
  double physics_min_z = 10.0;
  bool background_template = true;    // use the background spectrum's continuum as a template ...
  bool background_fixed = true;       // ... held at the live-time scale (a source cannot remove background)
  double background_line_z = 5.0;     // background (or foreground common-line) search peaks this strong get columns
  bool nobkg_known_lines = true;      // without a background spectrum: every known background line, not just the
                                      // common NORM lines, gets a column where the foreground search shows it ...
  double nobkg_feature_clear_fwhm = 0.5;   // ... unless a source feature is this close (only when shadowing is off)
  bool nobkg_shadow_weak_lines = true;     // ... and a source's weak line within 0.5 FWHM of it is tied ...
  double nobkg_weak_line_rel_yield = 0.01; // ... "weak": below this fraction of the source's strongest line
  bool nobkg_credit_sources = true;   // ... unless this: no background column within 0.5 FWHM of a source feature
                                      // (the search's known lines, LaBr3's Ba K x-rays, and its other La138 lines
                                      // for a requested La138), so the source takes the peak; without a background
                                      // spectrum nothing tells them apart (user,
                                      // 2026-11-08: U232 gets the Th-chain lines in uranium).  Overrides both
                                      // shadowing switches (shadowing tied shielded Am241's 208/662 keV features,
                                      // and so all its lines)
  double nuisance_min_z = 5.0;        // unexplained foreground search peaks this strong get columns
  int null_irls = 8;                  // IRLS iterations of a presence test's refit (warm-started from the full fit)
  bool irls_step_halving = true;      // every solve keeps its best IRLS iterate, halving steps that raise the deviance
                                      // (off = g55: SAM Pu239's 12 keV feature left fits oscillating, so presence z
                                      // came out 0 for a 1272 +- 164 count feature and 2017 for an 85 +- 82 one)
  int assess_threads = 1;             // presence tests' refits run this many at a time (same results)
  double present_z = 3.0;             // a feature is delivered at this deviance z ...
  double envelope_k = 3.0;            // ... if within k sigma of its relative-efficiency prediction
  double envelope_tau_gamma = 0.5;    // model scatter (in ln) allowed a gamma feature's prediction
  double envelope_tau_xray = 3.0;     // ... and an x-ray feature's (yields can be far off: effectively exempt)
  double envelope_max_extrapolation = 0.35;   // ln(E) beyond the source's fitted gammas still judged (tau grows by it)
  int rel_eff_order = 2;              // ln(eff) polynomial order in ln(E)
  double min_width_search_peaks = 2; // fewer search peaks (z >= 5) than this: the class resolution curve
  double width_multiplet_broadening = 0.0;  // a search peak the requested sources' own lines (within a class FWHM)
                                      // would widen by more than this fraction is a multiplet, left out of the
                                      // width model (0 = keep all).  Off: at 0.1 or 0.25 it cost every NaI/LaBr3 set
                                      // 1-2 % (the robust fit already trims off-shape peaks; g40, g44); the 1 cm CZT
                                      // it was for is fixed by the detector's resolution curve (drf_fwhm)
  double width_tilt_min_span = 0.0;   // search peaks (z >= 8) spanning this energy ratio tilt the class resolution
                                      // curve by a fitted (E/300)^t before it is scaled (0 = never; 4 = g41: NaI
                                      // search peaks broadened by scatter fake a tilt, NGH/SAM cost +8-9 %) ...
  double width_tilt_max = 0.8;        // ... |t| at most this ...
  double width_tilt_prior_weight = 10.0;   // ... shrunk toward 0 like this many z-weighted unit-ln(E) points
  bool width_refine = true;           // strong features measure their width; a resolution model well off
  double width_refine_min_z = 30.0;   // ... (by width_refine_min_change somewhere) is corrected and the
  double width_refine_max_scale = 1.15;   // ... fit rerun; widening is capped (deviance favours wide peaks)
  double width_refine_min_change = 1.05;
  bool width_scale_search = false;    // grid-search a scale on the resolution model (off: deviance rewards
                                      // wider peaks that take continuum; areas ran 6-15 % high with it)
  bool labr_intrinsic_lines = true;   // LaBr3 without a background spectrum: La138's lines are always columns
  bool labr_shadow_xray_lines = true; // ... and a source feature under its Ba K x-rays (32, 37 keV) is tied to its
                                      // source's other lines
  double deliver_background_z = 5.0;  // background lines delivered (labelled "background") at this z
  double deliver_nuisance_z = 5.0;    // unexplained peaks delivered (labelled "unidentified") at this z, ...
  double labr_alpha_min_energy = 1600.0;   // ... except, for LaBr3, above this (its alpha-contamination bumps; 0 = off)
  double merge_delivered_fwhm = 0.5;  // delivered peaks closer than this become one peak
  double split_feature_fwhm = 0.5;    // a delivered feature's line groups this far apart are delivered as their own
                                      // peaks at the model's shares (0 = one peak per feature, g57) ...
  double split_min_share = 0.10;      // ... each part this much of the area and alone above present_z (with 0.05 and
                                      // no z, g58 delivered weak slivers: R500 extras 80 -> 112; 0.15 kept Zr95's 724
                                      // keV, 15 % beside 757 and Nb95's 766, inside one peak)
  bool external_smooth = false;       // the External continuum is the model's smooth parts only (spline, physics,
                                      // background template), not the model less the delivered peaks
  double gross_fwhm = 1.0;            // a fixed background line this close to a delivered source peak is delivered
                                      // with it: gross areas, since the background is not subtracted from the
                                      // foreground (0 = net; presence is still judged above the background) ...
  double gross_min_z = 3.0;           // ... if the background shows it this plainly (a weak line's fitted area is
                                      // mostly noise, which the foreground's spline absorbed, not the peak)
  bool gross_coincident_any_z = true; // ... or, at any z, if within merge_delivered_fwhm of the peak (off = g47)
  int gross_beside = 1;               // ... and one this plain (z >= deliver_background_z) further away but within the
                                      // peak's ROI: 0 stays in the continuum, 1 is delivered as a background peak at
                                      // the background's area (held there in the fit), 2 is fitted to the foreground
                                      // and delivered (beside a big peak it trades with the continuum: NGH Cs137
                                      // fitted 0.69-1.16x the true line, the background's own area ~+-12 %)
  double share_fwhm = 1.4;            // delivered peaks closer than this share an ROI ... (1.7 = g59: chains of
                                      // peaks under it ran ROIs across valleys - Ra226 1010-1637 keV on R500)
  double split_fwhm = 2.9;            // ... further than this are split; between, the valley decides
  double roi_side_fwhm = 1.5;         // ROI extent beyond the outer peaks
  bool deliver_step_continuum = true; // an ROI the Linear continuum cannot follow tries LinearStepCDF before Quadratic
  bool deliver_external_continuum = true;    // ROIs share an External continuum: the global model less the
                                             // delivered peaks (no per-ROI polynomial, no misfit splitting)
  double max_roi_span_fwhm = 6.0;     // outermost peaks of an ROI at most this far apart (split at the widest gap)
  double roi_max_misfit = 1.5;        // an ROI whose quadratic misses the global model by more (sigma, any channel)
                                      // is split at its widest gap, or a lone peak's sides shrunk to 1 FWHM
  double shift_min_z = 20.0;          // features this strong may shift their centroid ...
  double max_shift_fwhm = 0.3;        // ... by up to this much (scatter, calibration)
  bool shift_carry_over = true;       // the other features take the strong ones' shifts, smoothed over ln(E) ...
  double shift_kernel_ln = 0.5;       // ... with a Gaussian kernel this wide in ln(E) ...
  double shift_prior_weight = 5.0;    // ... shrunk toward no shift by this weight (an anchor weighs min(z, 50));
                                      // free background lines and foreground search peaks are anchors too
  int shift_poly_order = -1;          // the kernel smooths what a polynomial in E (this order; -1 = none) fitted to
                                      // the anchors leaves, so a gain error carries past the last anchor.  Off: on
                                      // the NGH (the one miscalibrated set) it barely moved the weak lines, and it
                                      // moved R500/SAM lines by up to 5 keV that were right (g30)
  double calibration_search_min_z = 8.0;   // a search peak this significant on an isolated feature is an anchor
  bool source_evidence = true;        // a gamma source must show a line no other requested source explains,
                                      // else (when another source does) its features are tied and shared
                                      // ones credited to the others
  double evidence_other_fraction = 0.1;   // another source's line within 1 FWHM spoils a feature's claim if its
                                          // relative yield is this fraction of the feature's
  double evidence_prominent_yield = 0.1;  // only a source with an own line this strong (relative) is judged

  /** Sets a field by name from text; false if unknown or unparsable. */
  bool set_field( const std::string &name, const std::string &value );
  std::string to_string() const;
};//struct Options


struct Result
{
  bool ok = false;
  std::string error;
  std::vector<PeakDef> peaks;                 // delivered, ROIs share PeakContinuum instances
  std::vector<std::string> trace;
  /** Per-channel components over channels [first_channel, first_channel + n): total, continuum (spline +
   physics + background template), spline, physics, bg_template, lines (background and nuisance columns),
   features (every source-feature column), delivered. */
  size_t first_channel = 0;
  std::map<std::string,std::vector<double>> components;
  /** Each free feature's and background or nuisance line's own counts per channel (fixed lines at their held
   area), over the same channels: what an ROI's continuum must not hold if that line is one of its peaks. */
  struct LineComponent { double energy = 0.0; std::vector<double> counts; };
  std::vector<LineComponent> line_components;
};//struct Result


Result fit( const std::shared_ptr<const SpecUtils::Measurement> &foreground,
            const std::shared_ptr<const SpecUtils::Measurement> &background,
            const std::vector<RelActCalcAuto::SrcVariant> &sources,
            const std::vector<std::shared_ptr<const PeakDef>> &auto_search_peaks,
            const PeakFitUtils::CoarseResolutionType det_type,
            const Options &options );

}//namespace GlobalFitSpike

#endif //GlobalFitSpike_h
