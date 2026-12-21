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

#include <cmath>
#include <tuple>
#include <cstdio>
#include <limits>
#include <cassert>
#include <algorithm>
#include <functional>

#include "SpecUtils/SpecFile.h"

#include "InterSpec/PeakDef.h"
#include "InterSpec/PeakFit.h"
#include "InterSpec/PeakFitUtils.h"
#include "InterSpec/PeakRoiPolicy.h"
#include "InterSpec/PhysicalUnits.h"
#include "InterSpec/PeakFitDetPrefs.h"
#include "InterSpec/FitPeaksForNuclides.h"
#include "InterSpec/DetectorPeakResponse.h"

using namespace std;

namespace
{
  /** The SNIP estimate is built this many FWHM past the region a decision looks at, so the region is
   not at the edge of the SNIP's clipping windows. */
  const double sm_snip_pad_num_fwhm = 8.0;

  /** A peak the data show (a second-derivative candidate) is an obstacle when its counts are at least
   this many sigma of the data under it... */
  const double sm_data_obstacle_min_z = 4.0;

  /** ...and it is at least this many FWHM from each of the ROI's lines: nearer, no ROI edge can pass
   between them leaving the line its minimum sideband, so it is part of the line's own structure (a
   doublet partner, or the line's tail). */
  const double sm_data_obstacle_min_line_fwhm = 1.5;

  /** A cover range (see `PeakRoiPolicy::choose_new_roi`) takes the ROI at most this many FWHM past the
   ROI its lines get on their own: enough for a line a FWHM off its candidate, while a scintillator
   candidate's whole second-derivative extent (often 4-5 FWHM a side) would reach into its neighbours. */
  const double sm_cover_max_extra_fwhm = 1.0;

  /** The detector class' nominal FWHM at `energy` (the source-fit planner's shape prior). */
  double nominal_fwhm( const PeakFitUtils::CoarseResolutionType det_type, const double energy )
  {
    return FitPeaksForNuclides::detail::class_shape_fwhm( det_type, std::max( energy, 1.0 ) );
  }

  bool by_energy( const PeakRoiPolicy::Line &lhs, const PeakRoiPolicy::Line &rhs )
  {
    return lhs.energy < rhs.energy;
  }
}//namespace


struct PeakRoiPolicy::Impl
{
  std::shared_ptr<const SpecUtils::Measurement> foreground;
  PeakFitUtils::CoarseResolutionType det_type = PeakFitUtils::CoarseResolutionType::Unknown;
  FitPeaksForNuclides::GammaClusteringSettings settings;
  double observable_max_side_fwhm = 0.0;
  std::function<double(double)> fwhm_at;
  std::vector<std::shared_ptr<const PeakDef>> candidate_obstacles;
  double spectrum_lower = 0.0, spectrum_upper = 0.0;

  // The peaks the data show (second-derivative candidates) over [data_peaks_lower, data_peaks_upper],
  //  found when a decision first needs them.  Where no peak has been fit yet (the automated search, a
  //  click with no automated-search peaks) they stand in for the planner's automated-search obstacles,
  //  keeping a ROI from taking in a neighbouring peak it does not fit.
  std::shared_ptr<const PeakFitDetPrefs> fit_prefs;
  std::vector<std::shared_ptr<const PeakDef>> data_peaks;
  double data_peaks_lower = 0.0, data_peaks_upper = 0.0;
  bool have_data_peaks = false;

  // SNIP continuum over [snip_lower, snip_upper], built when a decision first needs it.  It is
  //  pointed to by `settings.global_continuum`, so this struct must not be copied.
  FitPeaksForNuclides::detail::GlobalContinuumEstimate snip;
  double snip_lower = 0.0, snip_upper = 0.0;

  /** Makes sure the SNIP estimate covers [lower, upper], and points `settings` at it (or at nothing,
   if it could not be built - the decisions then fall back to local estimates). */
  void ensure_snip( const double lower, const double upper )
  {
    if( snip.valid() && (lower >= snip_lower) && (upper <= snip_upper) )
      return;

    double lo = std::max( spectrum_lower, lower - sm_snip_pad_num_fwhm * fwhm_at( lower ) );
    double hi = std::min( spectrum_upper, upper + sm_snip_pad_num_fwhm * fwhm_at( upper ) );
    if( snip.valid() )
    {
      lo = std::min( lo, snip_lower );
      hi = std::max( hi, snip_upper );
    }

    snip = FitPeaksForNuclides::detail::make_global_continuum( foreground, fwhm_at, det_type, lo, hi );
    snip_lower = lo;
    snip_upper = hi;
    settings.global_continuum = snip.valid() ? &snip : nullptr;
  }//ensure_snip(...)


  /** Makes sure `data_peaks` covers [lower, upper]. */
  void ensure_data_peaks( const double lower, const double upper )
  {
    if( have_data_peaks && (lower >= data_peaks_lower) && (upper <= data_peaks_upper) )
      return;

    double lo = lower, hi = upper;
    if( have_data_peaks )
    {
      lo = std::min( lo, data_peaks_lower );
      hi = std::max( hi, data_peaks_upper );
    }

    data_peaks.clear();
    data_peaks_lower = lo;
    data_peaks_upper = hi;
    have_data_peaks = true;
    if( !foreground || !foreground->channel_energies() || (foreground->num_gamma_channels() < 8) || !(hi > lo) )
      return;

    // A candidate is found between the zero crossings of the second derivative, so the scan starts a
    //  few FWHM early to see one centred just inside the region.
    const size_t nchannel = foreground->num_gamma_channels();
    const double lo_scan = std::max( spectrum_lower, lo - 3.0*fwhm_at( lo ) );
    const double hi_scan = std::min( spectrum_upper, hi + 3.0*fwhm_at( hi ) );
    const size_t first_channel = foreground->find_gamma_channel( static_cast<float>(lo_scan) );
    const size_t last_channel = std::min( nchannel - 2, foreground->find_gamma_channel( static_cast<float>(hi_scan) ) );
    if( last_channel <= first_channel )
      return;

    std::vector<std::tuple<float,float,float>> candidates;
    secondDerivativePeakCanidates( foreground, fit_prefs, first_channel, last_channel, candidates );
    for( const std::tuple<float,float,float> &c : candidates )
    {
      const double mean = std::get<0>( c ), sigma = std::get<1>( c ), area = std::get<2>( c );
      if( !(sigma > 0.0) || !(area > 0.0) || (mean < lo) || (mean > hi) )
        continue;
      const double data_counts = foreground->gamma_integral( static_cast<float>(mean - 3.0*sigma),
                                                             static_cast<float>(mean + 3.0*sigma) );
      if( area >= sm_data_obstacle_min_z * std::sqrt( std::max( data_counts, 1.0 ) ) )
      {
        // A candidate's sigma is mostly the second derivative's smoothing - two or three times a narrow
        //  peak's - and an obstacle keeps a ROI 1.5 of its FWHM away, so take the smoothing out.  Where it
        //  cannot be (the peak is too narrow for the smoothing to show its width), use the detector's
        //  width; a blend or a scatter hump keeps the width it really has.
        const double unsmoothed = secondDerivativeCandidateSigma( foreground, fit_prefs, first_channel, mean, sigma );
        const double model_sigma = fwhm_at( mean ) / PhysicalUnits::fwhm_nsigma;
        const double obstacle_sigma = (unsmoothed > 0.0) ? unsmoothed : ((model_sigma > 0.0) ? model_sigma : sigma);
        data_peaks.push_back( std::make_shared<PeakDef>( mean, obstacle_sigma, area ) );
      }
    }
  }//ensure_data_peaks(...)


  /** The candidate obstacles that are not one of `lines` (see found_peak_match_num_fwhm), plus, with
   `with_data_peaks`, the peaks the data show that are not near one of `lines` or a candidate obstacle
   (call `ensure_data_peaks` for the region first). */
  std::vector<std::shared_ptr<const PeakDef>> obstacles_for( const std::vector<Line> &lines,
                                                             const bool with_data_peaks ) const
  {
    const auto near_a_line = [&]( const double energy, const double num_fwhm ) -> bool {
      for( const Line &line : lines )
      {
        if( std::fabs( energy - line.energy ) <= num_fwhm * fwhm_at( line.energy ) )
          return true;
      }
      return false;
    };

    std::vector<std::shared_ptr<const PeakDef>> answer;
    for( const std::shared_ptr<const PeakDef> &o : candidate_obstacles )
    {
      if( !near_a_line( o->mean(), settings.found_peak_match_num_fwhm ) )
        answer.push_back( o );
    }

    if( !with_data_peaks )
      return answer;

    assert( have_data_peaks );
    const double min_line_fwhm = std::max( settings.found_peak_match_num_fwhm, sm_data_obstacle_min_line_fwhm );
    for( const std::shared_ptr<const PeakDef> &d : data_peaks )
    {
      bool known = near_a_line( d->mean(), min_line_fwhm );
      for( size_t i = 0; !known && (i < candidate_obstacles.size()); ++i )
        known = (std::fabs( d->mean() - candidate_obstacles[i]->mean() )
                   <= settings.found_peak_match_num_fwhm * std::max( d->fwhm(), fwhm_at( d->mean() ) ));
      if( !known )
        answer.push_back( d );
    }

    return answer;
  }//obstacles_for(...)


  /** Continuum counts within [lower, upper]: the SNIP estimate's, else the data less the lines' predicted
   counts. */
  double continuum_counts( const double lower, const double upper, const std::vector<Line> &lines )
  {
    ensure_snip( lower, upper );
    if( snip.valid() )
      return snip.integral( lower, upper );

    const double gross = foreground->gamma_integral( static_cast<float>(lower), static_cast<float>(upper) );
    double signal = 0.0;
    for( const Line &line : lines )
    {
      const double sigma = fwhm_at( line.energy ) / PhysicalUnits::fwhm_nsigma;
      if( (sigma > 0.0) && (line.amplitude > 0.0) )
        signal += line.amplitude * 0.5 * (std::erf( (upper - line.energy) / (sigma*std::sqrt(2.0)) )
                                          - std::erf( (lower - line.energy) / (sigma*std::sqrt(2.0)) ));
    }
    return std::max( 0.0, gross - signal );
  }//continuum_counts(...)
};//struct PeakRoiPolicy::Impl


PeakRoiPolicy::PeakRoiPolicy( std::shared_ptr<const SpecUtils::Measurement> foreground,
                              std::shared_ptr<const PeakFitDetPrefs> fit_prefs,
                              std::shared_ptr<const DetectorPeakResponse> drf,
                              const double ref_energy,
                              const double ref_fwhm )
 : m_impl( std::make_unique<Impl>() )
{
  Impl &imp = *m_impl;
  imp.foreground = foreground;
  imp.det_type = PeakFitUtils::effective_det_type( fit_prefs, foreground, nullptr );

  const FitPeaksForNuclides::PeakFitForNuclideConfig &config
                     = FitPeaksForNuclides::PeakFitForNuclideConfig::default_config( imp.det_type );
  imp.settings = config.get_auto_clustering_settings();
  imp.settings.skew_type = fit_prefs ? fit_prefs->m_peak_skew_type : PeakDef::SkewType::NoSkew;
  imp.settings.global_continuum = nullptr;
  imp.observable_max_side_fwhm = config.observable_max_side_fwhm;

  if( fit_prefs )
  {
    imp.fit_prefs = fit_prefs;
  }else
  {
    std::shared_ptr<PeakFitDetPrefs> prefs = std::make_shared<PeakFitDetPrefs>();
    prefs->m_det_type = imp.det_type;
    imp.fit_prefs = prefs;
  }

  if( foreground && foreground->channel_energies() && foreground->num_gamma_channels() )
  {
    imp.spectrum_lower = foreground->gamma_energy_min();
    imp.spectrum_upper = foreground->gamma_energy_max();
  }

  // Without a DRF resolution, the detector class' nominal shape, through the reference width.
  const PeakFitUtils::CoarseResolutionType det_type = imp.det_type;
  const double ref_nominal = nominal_fwhm( det_type, ref_energy );
  double scale = ((ref_fwhm > 0.0) && std::isfinite(ref_fwhm) && (ref_nominal > 0.0))
                 ? (ref_fwhm / ref_nominal) : 1.0;
  // Kept to what the detector class can have: one candidate's width of an unresolved multiplet (e.g.,
  //  K x-rays on NaI) can be several times the detector's.
  double min_scale = 0.0, max_scale = std::numeric_limits<double>::infinity();
  FitPeaksForNuclides::detail::class_fwhm_scale_range( det_type, foreground, ref_energy, min_scale, max_scale );
  scale = std::clamp( scale, min_scale, max_scale );
  const auto generic_fwhm = [det_type, scale]( const double energy ) -> double {
    return scale * nominal_fwhm( det_type, energy );
  };

  if( drf && drf->hasResolutionInfo() )
  {
    imp.fwhm_at = [drf, generic_fwhm]( const double energy ) -> double {
      const double f = drf->peakResolutionFWHM( static_cast<float>(energy) );
      return (std::isfinite(f) && (f > 0.0)) ? f : generic_fwhm( energy );
    };
  }else
  {
    imp.fwhm_at = generic_fwhm;
  }
}//PeakRoiPolicy constructor


PeakRoiPolicy::~PeakRoiPolicy() = default;


void PeakRoiPolicy::set_obstacles( const std::vector<std::shared_ptr<const PeakDef>> &peaks )
{
  m_impl->candidate_obstacles.clear();
  for( const std::shared_ptr<const PeakDef> &p : peaks )
  {
    if( p && p->gausPeak() && std::isfinite(p->mean()) )
      m_impl->candidate_obstacles.push_back( p );
  }
}//set_obstacles(...)


double PeakRoiPolicy::fwhm( const double energy ) const
{
  const double f = m_impl->fwhm_at( energy );
  return (std::isfinite(f) && (f > 0.0)) ? f : 0.0;
}


PeakFitUtils::CoarseResolutionType PeakRoiPolicy::det_type() const
{
  return m_impl->det_type;
}


PeakRoiPolicy::Line PeakRoiPolicy::line_at( const double energy ) const
{
  Line line;
  line.energy = energy;

  const double f = fwhm( energy );
  const std::shared_ptr<const SpecUtils::Measurement> &fg = m_impl->foreground;
  if( !(f > 0.0) || !fg || !fg->channel_energies() )
    return line;

  const double lower = energy - f, upper = energy + f;
  const double gross = fg->gamma_integral( static_cast<float>(lower), static_cast<float>(upper) );
  const double continuum = m_impl->continuum_counts( lower, upper, std::vector<Line>{} );
  // A Gaussian has erf(fwhm_nsigma/sqrt(2)) = 98.15% of its area within +-1 FWHM.
  const double fraction = std::erf( PhysicalUnits::fwhm_nsigma / std::sqrt( 2.0 ) );
  line.amplitude = std::max( 0.0, gross - continuum ) / fraction;

  return line;
}//line_at(...)


std::vector<PeakRoiPolicy::Line> PeakRoiPolicy::lines_for( const std::vector<std::shared_ptr<const PeakDef>> &peaks )
{
  std::vector<Line> lines;
  for( const std::shared_ptr<const PeakDef> &p : peaks )
  {
    if( p && p->gausPeak() )
    {
      Line line;
      line.energy = p->mean();
      line.amplitude = std::max( 0.0, p->amplitude() );
      lines.push_back( line );
    }
  }
  std::sort( begin(lines), end(lines), &by_energy );
  return lines;
}//lines_for(...)


double PeakRoiPolicy::fwhm_from_peaks( const std::shared_ptr<const SpecUtils::Measurement> &foreground,
                                       const PeakFitUtils::CoarseResolutionType det_type,
                                       const std::vector<std::shared_ptr<const PeakDef>> &peaks,
                                       const double energy )
{
  namespace detail = FitPeaksForNuclides::detail;

  if( !foreground || !foreground->channel_energies() )
    return 0.0;

  // A peak wider, or narrower, than a detector of the class makes is not a single line (a backscatter
  //  hump, an unresolved multiplet) and does not vote: with only a few peaks fit, one such can set the
  //  model's scale (e.g., a NaI's 75 keV hump, at 5 times the class width).
  std::vector<std::shared_ptr<const PeakDef>> lines;
  for( const std::shared_ptr<const PeakDef> &p : peaks )
  {
    if( !p || !p->gausPeak() || !(p->fwhm() > 0.0) )
      continue;
    double min_scale = 0.0, max_scale = 0.0;
    detail::class_fwhm_scale_range( det_type, foreground, p->mean(), min_scale, max_scale );
    const double scale = p->fwhm() / nominal_fwhm( det_type, p->mean() );
    if( (scale >= min_scale) && (scale <= max_scale) )
      lines.push_back( p );
  }//for( const std::shared_ptr<const PeakDef> &p : peaks )

  if( lines.empty() )
    return 0.0;

  // The model is fit above this floor, and held flat below it (as AnalystChecks does).
  const double analysis_floor_kev = (det_type == PeakFitUtils::CoarseResolutionType::High) ? 10.0 : 20.0;
  const DetectorPeakResponse::ResolutionFnctForm form = DetectorPeakResponse::ResolutionFnctForm::kSqrtPolynomial;

  try
  {
    std::vector<float> coefficients, uncerts;
    double lower_energy = 0.0, upper_energy = 0.0;
    std::string note;
    detail::fit_fwhm_function_robust( lines, foreground, det_type, analysis_floor_kev, nullptr, form,
                                      coefficients, uncerts, lower_energy, upper_energy, note );
    const double f = detail::model_fwhm_at( energy, form, coefficients, lower_energy, upper_energy );
    return (std::isfinite(f) && (f > 0.0)) ? f : 0.0;
  }catch( std::exception & )
  {
  }

  return 0.0;
}//fwhm_from_peaks(...)


PeakRoiPolicy::RoiChoice PeakRoiPolicy::choose_new_roi( std::vector<Line> lines,
                                                        const double lower_limit,
                                                        const double upper_limit,
                                                        const double cover_lower,
                                                        const double cover_upper ) const
{
  namespace detail = FitPeaksForNuclides::detail;

  RoiChoice answer;
  Impl &imp = *m_impl;
  const std::shared_ptr<const SpecUtils::Measurement> &fg = imp.foreground;
  const FitPeaksForNuclides::GammaClusteringSettings &s = imp.settings;

  if( !fg || !fg->channel_energies() || (fg->num_gamma_channels() < 4) || lines.empty() )
  {
    answer.reason = "no spectrum, or no lines";
    return answer;
  }

  std::sort( begin(lines), end(lines), &by_energy );
  std::vector<double> energies, amps;
  double dominant = lines.front().energy, dominant_counts = -1.0;
  for( const Line &line : lines )
  {
    energies.push_back( line.energy );
    amps.push_back( line.amplitude );
    if( line.amplitude > dominant_counts )
    {
      dominant_counts = line.amplitude;
      dominant = line.energy;
    }
  }
  dominant_counts = std::max( 0.0, dominant_counts );

  const double lines_lo = energies.front(), lines_hi = energies.back();
  const double fwhm = this->fwhm( dominant );
  if( !(fwhm > 0.0) || (lines_lo < imp.spectrum_lower) || (lines_hi > imp.spectrum_upper) )
  {
    answer.reason = "no peak width, or the lines are outside the spectrum";
    return answer;
  }

  const double skew_extra = detail::skew_low_side_extra_fwhm( s.skew_type );
  const size_t nchannel = fg->num_gamma_channels();

  // The neighbouring ROIs' edges, less a one-channel gap to each.
  double floor_energy = imp.spectrum_lower, ceiling_energy = imp.spectrum_upper;
  if( std::isfinite(lower_limit) && (lower_limit > imp.spectrum_lower) )
  {
    const float below = std::nextafter( static_cast<float>(lower_limit), -std::numeric_limits<float>::infinity() );
    const size_t neighbour_last = fg->find_gamma_channel( below );
    floor_energy = std::max( floor_energy, static_cast<double>( fg->gamma_channel_lower( std::min( nchannel - 1, neighbour_last + 2 ) ) ) );
  }
  if( std::isfinite(upper_limit) && (upper_limit < imp.spectrum_upper) )
  {
    const size_t neighbour_first = fg->find_gamma_channel( static_cast<float>(upper_limit) );
    ceiling_energy = std::min( ceiling_energy,
                               static_cast<double>( fg->gamma_channel_upper( (neighbour_first >= 2) ? (neighbour_first - 2) : size_t(0) ) ) );
  }

  // The lines need at least a minimum sideband between them and a neighbouring ROI.
  const double min_low_side = (s.roi_min_side_fwhm + skew_extra) * fwhm;
  const double min_high_side = s.roi_min_side_fwhm * fwhm;
  if( (std::isfinite(lower_limit) && ((lines_lo - floor_energy) < min_low_side))
      || (std::isfinite(upper_limit) && ((ceiling_energy - lines_hi) < min_high_side)) )
  {
    char buffer[192];
    snprintf( buffer, sizeof(buffer), "no room: the neighbouring ROIs leave %.2f / %.2f keV beside the"
              " lines, %.2f / %.2f keV needed", lines_lo - floor_energy, ceiling_energy - lines_hi,
              min_low_side, min_high_side );
    answer.reason = buffer;
    answer.no_room = true;
    return answer;
  }

  // Every decision below looks no further than the extension cap (and the step's extra room).
  const double reach = (s.roi_core_num_fwhm + s.roi_max_num_fwhm + skew_extra + s.step_low_side_extra_fwhm) * fwhm;
  const bool have_cover = std::isfinite(cover_lower) && std::isfinite(cover_upper) && (cover_upper > cover_lower);
  const double look_lower = std::max( floor_energy, std::min( lines_lo - reach, have_cover ? cover_lower : lines_lo ) );
  const double look_upper = std::min( ceiling_energy, std::max( lines_hi + reach, have_cover ? cover_upper : lines_hi ) );
  imp.ensure_snip( look_lower, look_upper );
  imp.ensure_data_peaks( look_lower, look_upper );

  const std::vector<std::shared_ptr<const PeakDef>> obstacles = imp.obstacles_for( lines, true );

  const detail::AdaptiveExtentResult ext = detail::extend_roi_by_sidebands( energies, amps, fwhm, fg, imp.fwhm_at,
                obstacles, s.roi_core_num_fwhm, s.roi_extend_z, s.roi_max_num_fwhm, s.skew_type,
                floor_energy, ceiling_energy );
  double lower = std::max( floor_energy, ext.lower );
  double upper = std::min( ceiling_energy, ext.upper );

  // Where an obstacle set an edge, channel alignment (below) must not round past it.
  std::string decisions;
  double clipped_lower = -std::numeric_limits<double>::infinity();
  double clipped_upper = std::numeric_limits<double>::infinity();
  const auto clip_at_obstacles = [&]() {
    const double lower_before = lower, upper_before = upper;
    detail::clip_roi_at_obstacles( lower, upper, lines_lo, lines_hi, energies, amps, dominant_counts, fwhm,
                                   imp.fwhm_at, obstacles, fg, s, &decisions );
    if( lower > lower_before )
      clipped_lower = std::max( clipped_lower, lower );
    if( upper < upper_before )
      clipped_upper = std::min( clipped_upper, upper );
  };
  clip_at_obstacles();

  // Minimum width, taken from both sides as there is room.
  const double min_width = s.min_fwhm_roi * fwhm;
  if( (upper - lower) < min_width )
  {
    const double need = min_width - (upper - lower);
    const double lo_take = std::min( std::max( 0.0, lower - floor_energy ), 0.5*need );
    const double hi_take = std::min( std::max( 0.0, ceiling_energy - upper ), need - lo_take );
    lower -= lo_take;
    upper += hi_take;
  }

  // A step continuum takes extra room on the low side (decided before channel alignment, as the
  //  source-fit planner does).
  const detail::StepContinuumDecision step = detail::decide_step_continuum( fg, lower, upper, energies, amps,
                                           dominant, dominant_counts, fwhm, imp.fwhm_at, obstacles, s );
  if( step.is_step && (s.step_low_side_extra_fwhm > 0.0) )
  {
    const double wanted = lines_lo - (s.roi_core_num_fwhm + skew_extra + s.step_low_side_extra_fwhm) * fwhm;
    if( wanted < lower )
    {
      // The source-fit planner gives every line it knows a ROI of its own, so only the neighbouring ROI
      //  bounds this room; here an obstacle may not have one, and bounds it too.
      lower = std::max( floor_energy, wanted );
      clip_at_obstacles();
    }
  }

  // The sides a source fit delivers (see PeakFitForNuclideConfig::observable_max_side_fwhm).
  if( imp.observable_max_side_fwhm > 0.0 )
  {
    lower = std::max( lower, lines_lo - (imp.observable_max_side_fwhm + skew_extra) * this->fwhm( lines_lo ) );
    upper = std::min( upper, lines_hi + imp.observable_max_side_fwhm * this->fwhm( lines_hi ) );
  }

  // The range the caller needs taken in (not held to the cap above, but to sm_cover_max_extra_fwhm past
  //  it), clear of the neighbours and obstacles.
  if( have_cover )
  {
    const double old_lower = lower, old_upper = upper;
    const double cover_lo = std::max( cover_lower, lower - sm_cover_max_extra_fwhm * this->fwhm( lines_lo ) );
    const double cover_hi = std::min( cover_upper, upper + sm_cover_max_extra_fwhm * this->fwhm( lines_hi ) );
    lower = std::min( lower, std::max( floor_energy, cover_lo ) );
    upper = std::max( upper, std::min( ceiling_energy, cover_hi ) );
    if( (lower < old_lower) || (upper > old_upper) )
      clip_at_obstacles();
  }//if( a range to cover )

  // Channel alignment, keeping at least three channels.
  size_t first_channel = fg->find_gamma_channel( static_cast<float>(lower) );
  const float upper_inside = std::nextafter( static_cast<float>(upper), static_cast<float>(lower) );
  size_t last_channel = std::max( first_channel, std::min( nchannel - 1, fg->find_gamma_channel( upper_inside ) ) );
  if( last_channel < (first_channel + 2) )
  {
    const size_t floor_channel = fg->find_gamma_channel( static_cast<float>(floor_energy) );
    const size_t ceiling_channel = fg->find_gamma_channel( std::nextafter( static_cast<float>(ceiling_energy), 0.0f ) );
    while( (last_channel < (first_channel + 2)) && (last_channel < ceiling_channel) && ((last_channel + 1) < nchannel) )
      ++last_channel;
    while( (last_channel < (first_channel + 2)) && (first_channel > floor_channel) )
      --first_channel;
  }

  // An edge an obstacle set rounds inward, when the ROI keeps three channels and half the minimum side
  //  beside its lines (with coarse scintillator channels, rounding out can take in a good part of the
  //  obstacle's flank).
  const double half_min_side = 0.5 * s.obstacle_min_side_fwhm * fwhm;
  if( (fg->gamma_channel_upper( last_channel ) > clipped_upper) && (last_channel >= (first_channel + 3))
      && (fg->gamma_channel_upper( last_channel - 1 ) > (lines_hi + half_min_side)) )
    --last_channel;
  if( (fg->gamma_channel_lower( first_channel ) < clipped_lower) && (last_channel >= (first_channel + 3))
      && (fg->gamma_channel_lower( first_channel + 1 ) < (lines_lo - half_min_side)) )
    ++first_channel;

  lower = fg->gamma_channel_lower( first_channel );
  upper = fg->gamma_channel_upper( last_channel );

  if( (last_channel < (first_channel + 2)) || !(upper > lower) || (lines_lo < lower) || (lines_hi > upper) )
  {
    char buffer[160];
    snprintf( buffer, sizeof(buffer), "no room: ROI %.2f-%.2f keV after channel alignment does not hold the"
              " lines at %.2f-%.2f keV", lower, upper, lines_lo, lines_hi );
    answer.reason = buffer;
    answer.no_room = (std::isfinite(lower_limit) || std::isfinite(upper_limit));
    return answer;
  }

  // The ROI stays clear of the neighbouring ROIs.
  assert( !std::isfinite(lower_limit) || (lower >= lower_limit) );
  assert( !std::isfinite(upper_limit) || (upper <= upper_limit) );

  std::string cont_why = step.reason;
  answer.continuum = detail::choose_continuum_type( fg, lower, upper, energies, amps, fwhm, imp.fwhm_at,
                                                    step, s, cont_why );
  answer.lower = lower;
  answer.upper = upper;
  answer.valid = true;

  char buffer[160];
  snprintf( buffer, sizeof(buffer), "ROI %.2f-%.2f keV (%.1f FWHM) for %zu line(s) at %.2f-%.2f keV, ",
            lower, upper, (upper - lower) / fwhm, lines.size(), lines_lo, lines_hi );
  answer.reason = buffer + std::string( PeakContinuum::offset_type_str( answer.continuum ) )
                  + " [" + cont_why + "]" + decisions;

  return answer;
}//choose_new_roi(...)


bool PeakRoiPolicy::should_join( const std::vector<Line> &input_new_lines,
                                 const std::vector<std::shared_ptr<const PeakDef>> &roi_peaks,
                                 std::string *reason ) const
{
  namespace detail = FitPeaksForNuclides::detail;

  Impl &imp = *m_impl;
  const FitPeaksForNuclides::GammaClusteringSettings &s = imp.settings;
  const std::vector<Line> roi_lines = lines_for( roi_peaks );
  std::vector<Line> new_lines = input_new_lines;
  std::sort( begin(new_lines), end(new_lines), &by_energy );

  const auto say = [reason]( const std::string &why ){
    if( reason )
      *reason += why;
  };

  if( roi_lines.empty() || new_lines.empty() || !imp.foreground )
  {
    say( "nothing to join" );
    return false;
  }

  // The ROI's range, from its peaks (as a continuum may not have a range of its own)
  double roi_lower = std::numeric_limits<double>::infinity(), roi_upper = -roi_lower;
  for( const std::shared_ptr<const PeakDef> &p : roi_peaks )
  {
    if( p )
    {
      roi_lower = std::min( roi_lower, p->lowerX() );
      roi_upper = std::max( roi_upper, p->upperX() );
    }
  }
  const double new_lo = new_lines.front().energy, new_hi = new_lines.back().energy;
  if( (new_hi >= roi_lower) && (new_lo <= roi_upper) )
  {
    say( "inside the ROI's range" );
    return true;
  }

  const bool new_is_below = (new_hi < roi_lines.front().energy);
  const bool new_is_above = (new_lo > roi_lines.back().energy);
  if( !new_is_below && !new_is_above )
  {
    say( "among the ROI's peaks" );
    return true;
  }

  // The planner's two sides.  The ROI's peaks are each a group of their own, so the group facing the
  //  new lines is its nearest peak; the new lines are one group around their dominant line.
  const auto make_side = [&imp]( const std::vector<Line> &lines, const double near, const double far,
                                 const double window_lo, const double window_hi ) -> detail::RoiShareSide {
    detail::RoiShareSide side;
    for( const Line &line : lines )
    {
      side.energies.push_back( line.energy );
      side.amplitudes.push_back( line.amplitude );
    }
    side.vis_lo = lines.front().energy;
    side.vis_hi = lines.back().energy;
    side.near_fwhm = imp.fwhm_at( near );
    side.far_fwhm = imp.fwhm_at( far );
    side.near_dominant_energy = near;
    side.near_continuum_counts = imp.continuum_counts( window_lo, window_hi, lines );
    return side;
  };//make_side

  double new_dominant = new_lines.front().energy, new_dominant_counts = -1.0;
  for( const Line &line : new_lines )
  {
    if( line.amplitude > new_dominant_counts )
    {
      new_dominant_counts = line.amplitude;
      new_dominant = line.energy;
    }
  }
  const double new_fwhm = imp.fwhm_at( new_dominant );
  const detail::RoiShareSide new_side = make_side( new_lines, new_dominant, new_dominant,
                                                   new_lo - new_fwhm, new_hi + new_fwhm );

  const double roi_near = new_is_below ? roi_lines.front().energy : roi_lines.back().energy;
  const double roi_far = new_is_below ? roi_lines.back().energy : roi_lines.front().energy;
  const double roi_near_fwhm = imp.fwhm_at( roi_near );
  detail::RoiShareSide roi_side = make_side( roi_lines, roi_near, roi_far,
                                             roi_near - roi_near_fwhm, roi_near + roi_near_fwhm );
  if( new_is_above )
    roi_side.lower_boundary = roi_lower;

  std::vector<Line> all_lines = new_lines;
  all_lines.insert( end(all_lines), begin(roi_lines), end(roi_lines) );
  // Only the fitted peaks between the two sides weigh against sharing (the planner's are automated-search
  //  peaks); an unfit peak the data show there is left to the search, or the user, to fit.
  const std::vector<std::shared_ptr<const PeakDef>> obstacles = imp.obstacles_for( all_lines, false );

  const detail::RoiShareSide &lower_side = new_is_below ? new_side : roi_side;
  const detail::RoiShareSide &upper_side = new_is_below ? roi_side : new_side;
  const detail::RoiShareDecision decision = detail::decide_share_or_separate( lower_side, upper_side,
                                obstacles, imp.foreground, imp.fwhm_at, imp.spectrum_lower, s );
  say( decision.reason );
  if( !decision.share )
    return false;

  // The span cap (see max_shared_span_fwhm): a ROI that would get too wide for one continuum stays
  //  apart, if the gap leaves both sides a sideband.
  if( s.max_shared_span_fwhm > 0.0 )
  {
    const double skew_extra = detail::skew_low_side_extra_fwhm( s.skew_type );
    const double span_lo = std::min( new_lo, roi_lines.front().energy );
    const double span_hi = std::max( new_hi, roi_lines.back().energy );
    const double fwhm_mid = this->fwhm( 0.5*(span_lo + span_hi) );
    const double width_fwhm = (fwhm_mid > 0.0)
                    ? (((span_hi - span_lo) / fwhm_mid) + 2.0*s.roi_core_num_fwhm + skew_extra) : 0.0;
    const double gap = new_is_below ? (roi_lines.front().energy - new_hi) : (new_lo - roi_lines.back().energy);
    if( (fwhm_mid > 0.0) && (width_fwhm > s.max_shared_span_fwhm)
        && (gap >= (2.0*s.roi_min_side_fwhm + skew_extra) * fwhm_mid) )
    {
      char buffer[128];
      snprintf( buffer, sizeof(buffer), "; but together they would span %.1f FWHM > max_shared_span", width_fwhm );
      say( buffer );
      return false;
    }
  }//if( s.max_shared_span_fwhm > 0.0 )

  return true;
}//should_join(...)


PeakContinuum::OffsetType PeakRoiPolicy::choose_continuum( const double lower,
                                                           const double upper,
                                                           std::vector<Line> lines,
                                                           std::string *reason ) const
{
  namespace detail = FitPeaksForNuclides::detail;

  Impl &imp = *m_impl;
  const std::shared_ptr<const SpecUtils::Measurement> &fg = imp.foreground;
  const FitPeaksForNuclides::GammaClusteringSettings &s = imp.settings;

  std::sort( begin(lines), end(lines), &by_energy );
  if( !fg || !fg->channel_energies() || lines.empty() || !(upper > lower) )
  {
    if( reason )
      *reason += "no spectrum or lines -> linear";
    return PeakContinuum::OffsetType::Linear;
  }

  std::vector<double> energies, amps;
  double dominant = lines.front().energy, dominant_counts = -1.0;
  for( const Line &line : lines )
  {
    energies.push_back( line.energy );
    amps.push_back( line.amplitude );
    if( line.amplitude > dominant_counts )
    {
      dominant_counts = line.amplitude;
      dominant = line.energy;
    }
  }
  dominant_counts = std::max( 0.0, dominant_counts );

  const double fwhm = this->fwhm( dominant );
  if( !(fwhm > 0.0) )
  {
    if( reason )
      *reason += "no peak width -> linear";
    return PeakContinuum::OffsetType::Linear;
  }

  imp.ensure_snip( lower, upper );
  imp.ensure_data_peaks( lower, upper );
  const std::vector<std::shared_ptr<const PeakDef>> obstacles = imp.obstacles_for( lines, true );
  const detail::StepContinuumDecision step = detail::decide_step_continuum( fg, lower, upper, energies, amps,
                                           dominant, dominant_counts, fwhm, imp.fwhm_at, obstacles, s );
  std::string cont_why = step.reason;
  const PeakContinuum::OffsetType type = detail::choose_continuum_type( fg, lower, upper, energies, amps, fwhm,
                                                                         imp.fwhm_at, step, s, cont_why );
  if( reason )
    *reason += cont_why;

  return type;
}//choose_continuum(...)
