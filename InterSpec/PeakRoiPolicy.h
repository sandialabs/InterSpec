#ifndef PeakRoiPolicy_h
#define PeakRoiPolicy_h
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

#include <limits>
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
class DetectorPeakResponse;


/** The one policy for a new ROI's extent, whether it joins a neighbouring ROI, and its continuum type,
 for every peak fit in the app: a double-clicked peak, the automated peak search, the LLM tools, "Add
 peak", and fit-peaks-for-sources (whose ROI planner these decisions come from).

 It is a thin wrapper around the source-fit planner's per-ROI decisions
 (`FitPeaksForNuclides::detail::decide_share_or_separate` and friends), with their thresholds taken from
 `PeakFitForNuclideConfig::default_config(det_type).get_auto_clustering_settings()`; tuning those values
 changes every peak fit in the app.

 Not thread safe: an instance caches a SNIP continuum estimate, and the peaks the data show, of the
 region it is asked about.
 */
class PeakRoiPolicy
{
public:
  /** A line the ROI is built around: a peak's mean and its (expected) counts.  An amplitude of zero
   means unknown; the line then still sets the ROI's core, but has no predicted tails.
   */
  struct Line
  {
    double energy = 0.0;
    double amplitude = 0.0;
  };

  /** @param foreground The spectrum the ROI is for; must have an energy calibration.
      @param fit_prefs The spectrum's peak-fit preferences (detector type and skew type); may be null.
      @param drf If it has resolution information, its FWHM is used for every line.
      @param ref_energy, ref_fwhm Without a DRF resolution, the detector class' nominal FWHM shape is
             scaled to pass through this width (e.g., the clicked peak's width estimate); ignored when
             `ref_fwhm` is not positive.
   */
  PeakRoiPolicy( std::shared_ptr<const SpecUtils::Measurement> foreground,
                 std::shared_ptr<const PeakFitDetPrefs> fit_prefs,
                 std::shared_ptr<const DetectorPeakResponse> drf,
                 const double ref_energy,
                 const double ref_fwhm );

  ~PeakRoiPolicy();

  PeakRoiPolicy( const PeakRoiPolicy & ) = delete;
  PeakRoiPolicy &operator=( const PeakRoiPolicy & ) = delete;

  /** Peaks a new ROI must stay clear of: existing peaks of other ROIs and automated-search peaks.  Any
   within `found_peak_match_num_fwhm` FWHM of one of the ROI's own lines are that line, not obstacles.

   The ROI extent and continuum decisions also stay clear of significant peaks the data show (second-
   derivative candidates) that are not one of these or of the ROI's lines: with no peak fit nearby yet
   (the automated search, a click before the automated search has run) they stand in for the automated-
   search peaks the source-fit planner has, so a ROI does not take in a neighbouring peak it does not fit.
   */
  void set_obstacles( const std::vector<std::shared_ptr<const PeakDef>> &peaks );

  /** The FWHM the policy uses at `energy`; 0 if unknown. */
  double fwhm( const double energy ) const;

  PeakFitUtils::CoarseResolutionType det_type() const;

  struct RoiChoice
  {
    /** False when no ROI could be chosen: see `no_room` and `reason`. */
    bool valid = false;
    /** Set (with `valid` false) when the neighbouring ROIs (`lower_limit`, `upper_limit`) leave the lines
     less than the minimum sideband; the lines must then join a neighbour. */
    bool no_room = false;
    double lower = 0.0, upper = 0.0;
    PeakContinuum::OffsetType continuum = PeakContinuum::OffsetType::Linear;
    std::string reason;
  };//struct RoiChoice

  /** A new ROI for `lines`: a core of `roi_core_num_fwhm` FWHM extended while the data stay consistent
   with a straight continuum, pulled in from obstacles (see `set_obstacles`), kept within (`lower_limit`,
   `upper_limit`) with a one-channel gap (the edges of the neighbouring ROIs; pass the defaults for none),
   given the minimum width, extra low-side room under a step continuum, capped at
   `observable_max_side_fwhm`, aligned to channels, then a continuum type for that range (see
   `choose_continuum`).

   [`cover_lower`, `cover_upper`], when given, is a range the ROI also takes in, as far as the limits and
   obstacles allow: where the lines' energies are uncertain, the data structure they were found from (e.g.,
   a scintillator peak candidate's second-derivative extent, as its energy can be a FWHM off the peak).
   */
  RoiChoice choose_new_roi( std::vector<Line> lines,
                            const double lower_limit = -std::numeric_limits<double>::infinity(),
                            const double upper_limit = std::numeric_limits<double>::infinity(),
                            const double cover_lower = std::numeric_limits<double>::quiet_NaN(),
                            const double cover_upper = std::numeric_limits<double>::quiet_NaN() ) const;

  /** Whether `new_lines` go in the existing ROI of `roi_peaks` (all sharing one continuum) rather than a
   ROI of their own, by the source-fit planner's share-or-separate rule (see
   `FitPeaksForNuclides::detail::decide_share_or_separate`).  Lines inside the ROI's energy range always
   join.  Appends the reasoning to `reason`, if given.
   */
  bool should_join( const std::vector<Line> &new_lines,
                    const std::vector<std::shared_ptr<const PeakDef>> &roi_peaks,
                    std::string *reason = nullptr ) const;

  /** The continuum type for a ROI over [lower, upper] holding `lines`: a step (FlatStepCDF, or
   BiLinearStepCDF on a curved continuum) under a dominant line with a significant step; Constant
   where the sidebands cannot measure a slope; Quadratic for a wide, populated, curved ROI; else Linear.
   Appends the reasoning to `reason`, if given.
   */
  PeakContinuum::OffsetType choose_continuum( const double lower,
                                              const double upper,
                                              std::vector<Line> lines,
                                              std::string *reason = nullptr ) const;

  /** A line at `energy` with its counts estimated from the data: the counts within +-1 FWHM above the
   SNIP continuum, for the whole Gaussian (0 if that cannot be estimated). */
  Line line_at( const double energy ) const;

  /** Lines for existing peaks: their means and amplitudes. */
  static std::vector<Line> lines_for( const std::vector<std::shared_ptr<const PeakDef>> &peaks );

  /** A reference FWHM at `energy` for the constructor, from fitted peaks: the source-fit planner's
   resolution model (`FitPeaksForNuclides::detail::fit_fwhm_function_robust`, the detector class' curve
   scaled to the peaks, with multiplets and other peaks too wide or narrow for it not voting).  A model
   of the fitted widths is a better reference than one candidate's estimate, or the nearest peak's
   width, which for an unresolved multiplet (e.g., K x-rays) are too wide.  Returns 0 if the peaks
   give no model.
   */
  static double fwhm_from_peaks( const std::shared_ptr<const SpecUtils::Measurement> &foreground,
                                 const PeakFitUtils::CoarseResolutionType det_type,
                                 const std::vector<std::shared_ptr<const PeakDef>> &peaks,
                                 const double energy );

private:
  struct Impl;
  std::unique_ptr<Impl> m_impl;
};//class PeakRoiPolicy

#endif //PeakRoiPolicy_h
