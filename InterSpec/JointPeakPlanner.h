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

#ifndef JointPeakPlanner_h
#define JointPeakPlanner_h

/** Which peaks a spectrum shows for a set of sources, for scintillators: one penalized Poisson model of the
 whole analysis range (see WarpedSplineFit.h), instead of FitPeaksForNuclides' per-ROI relative-activity fit.
 Its peaks are meant to be refit in PeakRoiPolicy ROIs by PeakFitLM; its own ROIs share an External continuum.

   1. Resolution: the detector response's curve, else one fit to the automated-search peaks
      (FitPeaksForNuclides::detail::fit_fwhm_function_robust); the energy axis is warped by it so the
      continuum's stiffness is one number in FWHM.
   2. Every line of the requested sources (aged as the GUI ages them; NaI iodine escapes and pair escapes
      added) is grouped into "features": lines closer than about 0.75 FWHM share a column; a source's weak
      lines share one column in the proportions its relative efficiency predicts.
   3. With a background spectrum, its continuum is fit on its own and held under the foreground at the
      live-time ratio; its lines become fixed or free columns.  Without one, foreground search peaks on known
      background lines are free columns.  Other strong, unexplained search peaks become nuisance columns, so
      the continuum is not asked to absorb them.  The detector turn-on is modelled.
   4. Pass 1: free feature amplitudes, steps under strong low-energy features, centroid shifts (the strong
      features', carried to the rest), each strong feature's width, and the relative efficiency; a source
      that shows no line of its own is demoted.  Pass 2: Compton edges and backscatter for the strong lines.
      A feature is delivered when its deviance test gives z >= `present_z` and its area is within an
      envelope of what the relative efficiency of the source's other lines predicts.  When the strong
      features say the resolution model is well off, everything is redone on the corrected one.
   5. Delivery: source peaks (labelled with their source, the ultimate parent), background peaks
      ("background" user label) and unexplained ones ("unidentified"). */

#include <map>
#include <atomic>
#include <string>
#include <vector>
#include <memory>
#include <functional>

#include "InterSpec/PeakDef.h"
#include "InterSpec/PeakFitUtils.h"
#include "InterSpec/RelActCalcAuto.h"

class PeakFitDetPrefs;
class DetectorPeakResponse;

namespace SpecUtils
{
  class Measurement;
}

namespace JointPeakPlanner
{

struct Options
{
  double present_z = 3.0;     // a feature is delivered at this deviance z (and within its efficiency envelope)
  int assess_threads = 1;     // presence tests' refits run this many at a time (same results)
  bool fit_centroid_shifts = true;  // the strong features' centroids may move (scatter, calibration), carried to the rest
  std::shared_ptr<std::atomic_bool> cancel_flag;  // checked before each whole-spectrum solve; set: fit fails "cancelled"
};//struct Options


struct Result
{
  bool ok = false;
  std::string error;
  std::vector<PeakDef> peaks;                 // delivered, ROIs share PeakContinuum instances
  std::vector<std::string> trace;
  std::vector<std::string> notes;             // for the user: decisions the peaks alone do not show
  /** Per-channel components over channels [first_channel, first_channel + n): total, continuum (spline +
   physics + background template), spline, physics, bg_template, lines (background and nuisance columns),
   features (every source-feature column), delivered. */
  size_t first_channel = 0;
  std::map<std::string,std::vector<double>> components;
  /** Each free feature's and background or nuisance line's own counts per channel (fixed lines at their held
   area), over the same channels: what an ROI's continuum must not hold if that line is one of its peaks. */
  struct LineComponent { double energy = 0.0; std::vector<double> counts; };
  std::vector<LineComponent> line_components;
  /** The detector turn-on's midpoint (keV) the model fit, or 0 if it fit none. */
  double turn_on_energy = 0.0;
  /** Requested sources the fit found no peak of (SceneFit). */
  std::vector<std::string> absent_sources;
  /** The peaks' widths were measured on this spectrum's plain single lines: a ROI does not know them better. */
  bool widths_are_known = false;
};//struct Result


Result fit( const std::shared_ptr<const SpecUtils::Measurement> &foreground,
            const std::shared_ptr<const SpecUtils::Measurement> &background,
            const std::vector<RelActCalcAuto::SrcVariant> &sources,
            const std::vector<std::shared_ptr<const PeakDef>> &auto_search_peaks,
            const PeakFitUtils::CoarseResolutionType det_type,
            const std::shared_ptr<const DetectorPeakResponse> &drf,
            const Options &options );


/** The planned peaks refit to the data: PeakRoiPolicy draws their ROIs (extent, joins, continuum type), with the
 other planned peaks and the search peaks none of them explains as obstacles, and PeakFitLM fits each ROI with
 every peak's width and skew held at the planner's.  A ROI PeakFitLM cannot fit (channels coarser than the
 resolution) gets a linear fit of amplitudes and a polynomial continuum, or of the continuum alone under the
 planned amplitudes; no peak keeps the planner's External continuum.  Peaks fit to no area are dropped; the others
 keep the width and skew fit-for flags they came in with.  A ROI starts no lower than `turn_on_energy`
 (Result::turn_on_energy; 0 for none), and stays clear of `kept_ranges` (existing ROIs that are kept: a planned peak
 inside one gets no ROI).  `is_known`, if not null: whether a planned peak's area comes from a fit that tells it
 better than a ROI often can (SceneFit).  In a ROI of only such peaks the areas are a prior of its fit, which picks the
 simple continuum that suits the data and the plan best; a weak peak the data do not show is dropped; and all peaks go out
 with their mean and amplitude free, whatever was held for this fit.  `widths_are_known`: such a fit may change the widths only little
 (Result::widths_are_known).  Throws if `cancel_flag` is raised. */
std::vector<std::shared_ptr<const PeakDef>> refit_in_policy_rois( const std::vector<PeakDef> &planned,
                                        const std::shared_ptr<const SpecUtils::Measurement> &foreground,
                                        const std::vector<std::shared_ptr<const PeakDef>> &auto_search_peaks,
                                        const std::shared_ptr<const PeakFitDetPrefs> &prefs,
                                        const PeakFitUtils::CoarseResolutionType det_type,
                                        const double turn_on_energy,
                                        const std::shared_ptr<std::atomic_bool> &cancel_flag,
                                        std::vector<std::string> &trace,
                                        const std::vector<std::pair<double,double>> &kept_ranges = {},
                                        const std::function<bool(const PeakDef &)> &is_known = nullptr,
                                        const bool widths_are_known = false );



/** Whether a detector response's resolution curve describes this spectrum's peaks: false when the strong search
 peaks' median width is more than sk_drf_width_tolerance off it (a response for another detector; a GR1 CZT's peaks
 are 1.8x a 1.5 cm CZT's curve).  With fewer than sk_drf_width_min_peaks strong peaks the tolerance widens as
 1/sqrt(n) (one peak: 1.68x); with none, true.  `ratio` gets the median width ratio, `num_peaks` the count. */
bool drf_resolution_fits( const std::shared_ptr<const DetectorPeakResponse> &drf,
                          const std::vector<std::shared_ptr<const PeakDef>> &auto_search_peaks, double &ratio, size_t &num_peaks );


/** The detector response's FWHM at `energy`, or the detector class' where the response's curve is no width there: a
 fitted resolution polynomial can fall to zero, or be undefined, outside the energies it was fit at. */
double drf_fwhm( const DetectorPeakResponse &drf, const PeakFitUtils::CoarseResolutionType det_type, const double energy );


/** A linear energy-calibration error the strong search peaks agree on: measured = offset + (1 + gain) true. */
struct CalibrationCorrection
{
  bool applied = false;     // false: the calibration is fine as it is (or nothing can be said)
  double offset = 0.0;      // keV
  double gain = 0.0;        // fraction
  size_t num_anchors = 0;   // search peaks matched to a line
  std::vector<std::string> trace;
};//struct CalibrationCorrection

/** Before the planner, for detectors whose calibration may be several percent off: weighs every offset and gain within
 +-10 keV and +-8 %, "no error" among them, by how likely the significant search peaks are to sit where they do.  Under
 each, a peak is on a line of a requested source (weaker ones only as far as a shield could make them its plainest), on
 one of the background's or the crystal's, or on none, by chance; "on a line" takes the widths the peaks show.  Since
 some correction puts a few peaks on lines by chance in most spectra, one is applied only if, over all of them, it at
 least halves the expected harm (matched lines lost for being off their peaks), matches two peaks or more, and moves a
 matched line by a third of a FWHM or more; smaller errors are left to the planner's centroid shifts. */
CalibrationCorrection calibration_prepass( const std::shared_ptr<const SpecUtils::Measurement> &foreground,
                                           const std::vector<RelActCalcAuto::SrcVariant> &sources,
                                           const std::vector<std::shared_ptr<const PeakDef>> &auto_search_peaks,
                                           const PeakFitUtils::CoarseResolutionType det_type,
                                           const std::shared_ptr<const DetectorPeakResponse> &drf );

/** A copy of `meas` whose calibration undoes the correction: true = (measured - offset) / (1 + gain).
 Polynomial and full-range-fraction calibrations keep their type; deviation pairs are kept as they are. */
std::shared_ptr<const SpecUtils::Measurement> recalibrated( const std::shared_ptr<const SpecUtils::Measurement> &meas,
                                                            const double offset, const double gain );

}//namespace JointPeakPlanner

#endif //JointPeakPlanner_h
