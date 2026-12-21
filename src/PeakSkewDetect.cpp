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
#include <cmath>
#include <chrono>
#include <limits>
#include <sstream>
#include <numeric>
#include <algorithm>

#if( !defined(_WIN32) )
#include <time.h>
#endif

#include <boost/math/distributions/chi_squared.hpp>

#include "SpecUtils/SpecFile.h"

#include "InterSpec/PeakDef.h"
#include "InterSpec/PeakFitLM.h"
#include "InterSpec/PeakFitUtils.h"
#include "InterSpec/PeakSkewDetect.h"
#include "InterSpec/PeakFitDetPrefs.h"
#include "InterSpec/FitPeaksForNuclides.h"
#include "InterSpec/DetectorPeakResponse.h"

using namespace std;

namespace
{
  typedef std::shared_ptr<const PeakDef> PeakPtr;
  typedef std::vector<PeakPtr> PeakVec;
  typedef std::vector<std::shared_ptr<PeakDef>> MutPeakVec;

  /** The fraction of a Gaussian's area more than 2 sigma below its mean. */
  const double sm_gauss_frac_beyond_2sigma = 0.022750131948179195;

  /** Half-width at 1/10 and 1/50 of the maximum, over the half-width at half maximum, for a Gaussian. */
  const double sm_gauss_hwtm_ratio = 1.8226;
  const double sm_gauss_hw50_ratio = 2.3757;


  /** CPU time of this thread, in seconds (wall time on Windows). */
  double thread_cpu_seconds()
  {
#if( defined(_WIN32) )
    return chrono::duration<double>( chrono::steady_clock::now().time_since_epoch() ).count();
#else
    timespec ts;
    if( clock_gettime( CLOCK_THREAD_CPUTIME_ID, &ts ) == 0 )
      return static_cast<double>( ts.tv_sec ) + 1.0E-9*static_cast<double>( ts.tv_nsec );
    return 0.0;
#endif
  }//thread_cpu_seconds()


  bool is_cancelled( const shared_ptr<const atomic<bool>> &cancel )
  {
    return cancel && cancel->load();
  }


  /** The peaks grouped into ROIs (by the continuum they share), each sorted by mean, the ROIs by energy. */
  vector<PeakVec> group_into_rois( const PeakVec &peaks )
  {
    map<const PeakContinuum *,PeakVec> by_continuum;
    for( const PeakPtr &p : peaks )
    {
      if( p && p->continuum() )
        by_continuum[p->continuum().get()].push_back( p );
    }

    vector<PeakVec> rois;
    for( pair<const PeakContinuum * const,PeakVec> &roi : by_continuum )
    {
      std::sort( begin(roi.second), end(roi.second), &PeakDef::lessThanByMeanShrdPtr );
      rois.push_back( roi.second );
    }

    std::sort( begin(rois), end(rois), []( const PeakVec &lhs, const PeakVec &rhs ){
      return lhs.front()->mean() < rhs.front()->mean();
    } );

    return rois;
  }//group_into_rois(...)


  /** Copies of the peaks of one ROI, sharing one copy of their continuum. */
  MutPeakVec copy_roi( const PeakVec &roi )
  {
    MutPeakVec answer;
    if( roi.empty() )
      return answer;

    const shared_ptr<PeakContinuum> continuum = make_shared<PeakContinuum>( *roi.front()->continuum() );
    for( const PeakPtr &p : roi )
    {
      const shared_ptr<PeakDef> copy = make_shared<PeakDef>( *p );
      copy->setContinuum( continuum );
      answer.push_back( copy );
    }

    return answer;
  }//copy_roi(...)


  PeakVec to_const_peaks( const MutPeakVec &peaks )
  {
    return PeakVec( begin(peaks), end(peaks) );
  }


  /** Gives the peaks the skew type, each skew coefficient at its starting value, fit if fit by default
   (for a joint fit of `joint_peaks`, if given), otherwise held there; the GADRAS CZT shape also fits
   the extents `fit_extents` asks for (see `SkewDetectOptions::gadras_fit_extents`).
   */
  void set_trial_skew( MutPeakVec &peaks, const PeakDef::SkewType type, const PeakVec *joint_peaks,
                       const int fit_extents = 0 )
  {
    const bool gadras_czt = (type == PeakDef::SkewType::GadrasCZT);
    const size_t num_pars = PeakDef::num_skew_parameters( type );
    for( const shared_ptr<PeakDef> &p : peaks )
    {
      p->setSkewType( type );
      for( size_t i = 0; i < 6; ++i )
      {
        const PeakDef::CoefficientType ct = PeakDef::CoefficientType( PeakDef::SkewPar0 + i );
        if( i >= num_pars )
        {
          p->set_coefficient( 0.0, ct );
          p->setFitFor( ct, false );
          continue;
        }

        double lower = 0.0, upper = 0.0, start = 0.0, step = 0.0;
        PeakDef::skew_parameter_range( type, ct, lower, upper, start, step );
        p->set_coefficient( start, ct );
        const bool extent = gadras_czt && (((i == 4) && (fit_extents >= 1)) || ((i == 5) && (fit_extents >= 2)));
        p->setFitFor( ct, extent || (joint_peaks ? PeakDef::skew_parameter_fit_by_default( type, ct, *joint_peaks )
                                                 : PeakDef::skew_parameter_fit_by_default( type, ct )) );
      }//for( loop over skew coefficients )

      PeakDef::avoid_stationary_skew_start( *p );
    }//for( loop over peaks )
  }//set_trial_skew(...)


  /** Holds the peaks' skew of type `type` at `values` (indexed from SkewPar0). */
  void set_held_skew( MutPeakVec &peaks, const PeakDef::SkewType type, const vector<double> &values )
  {
    for( const shared_ptr<PeakDef> &p : peaks )
    {
      p->setSkewType( type );
      for( size_t i = 0; i < 6; ++i )
      {
        const PeakDef::CoefficientType ct = PeakDef::CoefficientType( PeakDef::SkewPar0 + i );
        p->set_coefficient( (i < values.size()) ? values[i] : 0.0, ct );
        p->setFitFor( ct, false );
      }
    }
  }//set_held_skew(...)


  /** The number of skew coefficients the peak fits. */
  size_t num_fit_skew_pars( const PeakDef &p )
  {
    size_t n = 0;
    const size_t num_pars = PeakDef::num_skew_parameters( p.skewType() );
    for( size_t i = 0; i < num_pars; ++i )
      n += p.fitFor( PeakDef::CoefficientType( PeakDef::SkewPar0 + i ) ) ? 1 : 0;
    return n;
  }


  /** The index (from SkewPar0) of a fit skew coefficient of the peak that is on (within a part in 1000
   of) a bound of its range, or -1 for none.  A GADRAS power of zero - no energy dependence - is a
   value, not a bound the fit ran into.
   */
  int skew_at_bound( const PeakDef &p, const vector<bool> &fit )
  {
    const PeakDef::SkewType type = p.skewType();
    const bool gadras = (type == PeakDef::SkewType::GadrasGeneric) || (type == PeakDef::SkewType::GadrasCZT);
    const size_t num_pars = PeakDef::num_skew_parameters( type );
    for( size_t i = 0; i < num_pars; ++i )
    {
      if( (i < fit.size()) && !fit[i] )
        continue;
      const PeakDef::CoefficientType ct = PeakDef::CoefficientType( PeakDef::SkewPar0 + i );
      double lower = 0.0, upper = 0.0, start = 0.0, step = 0.0;
      if( !PeakDef::skew_parameter_range( type, ct, lower, upper, start, step ) || !(upper > lower) )
        continue;
      const double tol = 1.0E-3*(upper - lower);
      const double val = p.coefficient( ct );
      const bool power = gadras && ((ct == PeakDef::SkewPar2) || (ct == PeakDef::SkewPar3));
      if( ((fabs(val - lower) < tol) && !power) || (fabs(val - upper) < tol) )
        return static_cast<int>( i );
    }
    return -1;
  }//skew_at_bound(...)


  vector<double> skew_values( const PeakDef &p )
  {
    vector<double> values;
    const size_t num_pars = PeakDef::num_skew_parameters( p.skewType() );
    for( size_t i = 0; i < num_pars; ++i )
      values.push_back( p.coefficient( PeakDef::CoefficientType( PeakDef::SkewPar0 + i ) ) );
    return values;
  }


  /** The fraction of the peak's area more than 2 sigma below (or above) its mean, less a Gaussian's. */
  double tail_fraction( const PeakDef &p, const bool low )
  {
    if( !p.gausPeak() || !(p.amplitude() > 0.0) || !(p.sigma() > 0.0) )
      return 0.0;
    const double m = p.mean(), s = p.sigma();
    const double area = low ? p.gauss_integral( m - 25.0*s, m - 2.0*s ) : p.gauss_integral( m + 2.0*s, m + 25.0*s );
    return area/p.amplitude() - sm_gauss_frac_beyond_2sigma;
  }


  size_t nearest_peak( const PeakVec &peaks, const double energy )
  {
    size_t index = 0;
    for( size_t i = 1; i < peaks.size(); ++i )
    {
      if( fabs(peaks[i]->mean() - energy) < fabs(peaks[index]->mean() - energy) )
        index = i;
    }
    return index;
  }


  /** The fraction of the peak's area outside its ROI: area the fit extrapolated rather than saw. */
  double outside_roi_fraction( const PeakDef &peak )
  {
    const shared_ptr<const PeakContinuum> &continuum = peak.continuum();
    const double area = peak.peakArea();
    if( !continuum || !(area > 0.0) )
      return 0.0;
    const double inside = peak.gauss_integral( continuum->lowerEnergy(), continuum->upperEnergy() );
    return std::max( 0.0, 1.0 - inside/area );
  }//outside_roi_fraction(...)


  /** The peak's share of the fit model (all peaks + continuum) in the ROI's lowest channel. */
  double low_edge_peak_share( const PeakDef &peak, const PeakVec &roi,
                              const shared_ptr<const SpecUtils::Measurement> &data )
  {
    const shared_ptr<const PeakContinuum> &continuum = peak.continuum();
    if( !continuum || !data || (data->num_gamma_channels() < 2) )
      return 0.0;
    const double lower = continuum->lowerEnergy();
    const size_t channel = data->find_gamma_channel( static_cast<float>( lower ) );
    const double upper = lower + data->gamma_channel_width( channel );
    const double from_peak = peak.gauss_integral( lower, upper );
    double total = std::max( 0.0, continuum->offset_integral( lower, upper, data, roi ) );
    for( const PeakPtr &p : roi )
      total += p->gauss_integral( lower, upper );
    return (total > 0.0) ? std::max( 0.0, from_peak/total ) : 0.0;
  }//low_edge_peak_share(...)


  /** About the degrees of freedom of a fit of the ROI: its channels, less the peaks' amplitudes, means and
   widths, and the continuum's parameters.  At least 1. */
  double roi_dof( const PeakVec &roi, const shared_ptr<const SpecUtils::Measurement> &data )
  {
    if( roi.empty() || !roi.front()->continuum() || !data || (data->num_gamma_channels() < 2) )
      return 1.0;
    const shared_ptr<const PeakContinuum> &continuum = roi.front()->continuum();
    const size_t lower = data->find_gamma_channel( static_cast<float>( continuum->lowerEnergy() ) );
    const size_t upper = data->find_gamma_channel( static_cast<float>( continuum->upperEnergy() ) );
    const double num_channels = (upper >= lower) ? (1.0 + upper - lower) : 1.0;
    const double num_pars = 3.0*roi.size() + PeakContinuum::num_parameters( continuum->type() );
    return std::max( 1.0, num_channels - num_pars );
  }//roi_dof(...)


  /** A fit of one ROI, and the statistic it reached. */
  struct RoiFit
  {
    PeakVec peaks;
    double statistic = 0.0;
    bool valid = false;
  };


  RoiFit fit_roi( const MutPeakVec &input, const shared_ptr<const SpecUtils::Measurement> &data,
                  const PeakFitUtils::CoarseResolutionType det_type,
                  const Wt::WFlags<PeakFitLM::PeakFitLMOptions> opts, const bool likelihood,
                  const shared_ptr<const atomic<bool>> &cancel )
  {
    RoiFit answer;
    if( input.empty() || is_cancelled( cancel ) )
      return answer;

    try
    {
      answer.peaks = PeakFitLM::fit_peaks_in_roi_LM( to_const_peaks(input), data, det_type, opts, cancel );
      if( answer.peaks.empty() )
        return answer;
      answer.statistic = PeakFitLM::roi_fit_statistic( answer.peaks, data, likelihood );
      answer.valid = std::isfinite( answer.statistic );
    }catch( std::exception & )
    {
      answer.valid = false;
    }

    return answer;
  }//fit_roi(...)


  /** The statistic gain the ROI of `fit_peaks` would show if its data were exactly their model (the
   Asimov data): the statistic of the best fit without skew to it.  How well the ROI could tell the
   peaks' skew from none.
   */
  double expected_gain( const PeakVec &fit_peaks, const shared_ptr<const SpecUtils::Measurement> &data,
                        const PeakFitUtils::CoarseResolutionType det_type,
                        const Wt::WFlags<PeakFitLM::PeakFitLMOptions> opts, const bool likelihood,
                        const shared_ptr<const atomic<bool>> &cancel )
  {
    if( fit_peaks.empty() || !fit_peaks.front()->continuum() )
      return 0.0;

    const shared_ptr<const PeakContinuum> &continuum = fit_peaks.front()->continuum();
    const size_t ch0 = data->find_gamma_channel( static_cast<float>( continuum->lowerEnergy() ) );
    const size_t ch1 = data->find_gamma_channel( static_cast<float>( continuum->upperEnergy() ) );
    if( (ch1 <= ch0) || ((ch1 + 1) >= data->channel_energies()->size()) )
      return 0.0;

    const size_t nchannel = ch1 - ch0 + 1;
    const float * const energies = data->channel_energies()->data() + ch0;
    vector<double> model( nchannel, 0.0 );
    continuum->offset_integral( energies, model.data(), nchannel, data, fit_peaks );
    for( const PeakPtr &p : fit_peaks )
      p->gauss_integral( energies, model.data(), nchannel );

    vector<float> counts = *data->gamma_counts();
    for( size_t i = 0; i < nchannel; ++i )
      counts[ch0 + i] = static_cast<float>( std::max( model[i], 0.0 ) );
    const shared_ptr<SpecUtils::Measurement> asimov = make_shared<SpecUtils::Measurement>( *data );
    asimov->set_gamma_counts( make_shared<const vector<float>>( counts ), data->live_time(), data->real_time() );

    MutPeakVec input = copy_roi( fit_peaks );
    set_trial_skew( input, PeakDef::SkewType::NoSkew, nullptr );
    const RoiFit fit = fit_roi( input, asimov, det_type, opts, likelihood, cancel );
    if( !fit.valid )
      return 0.0;

    const double model_statistic = PeakFitLM::roi_fit_statistic( fit_peaks, asimov, likelihood );
    return std::max( 0.0, fit.statistic - model_statistic );
  }//expected_gain(...)


  /** The data, the peak's own counts, and the rest of the ROI's model (continuum and other peaks), for
   the channels of the ROI.
   */
  struct RoiChannels
  {
    vector<double> centers, counts, peak, rest;
  };

  RoiChannels roi_channels( const PeakVec &roi, const size_t peak_index,
                            const shared_ptr<const SpecUtils::Measurement> &data )
  {
    RoiChannels answer;
    const shared_ptr<const PeakContinuum> &continuum = roi.front()->continuum();
    const size_t ch0 = data->find_gamma_channel( static_cast<float>( continuum->lowerEnergy() ) );
    const size_t ch1 = data->find_gamma_channel( static_cast<float>( continuum->upperEnergy() ) );
    if( (ch1 <= ch0) || !data->channel_energies() || !data->gamma_counts()
       || ((ch1 + 1) >= data->channel_energies()->size()) )
      return answer;

    const size_t nchannel = ch1 - ch0 + 1;
    const float * const energies = data->channel_energies()->data() + ch0;
    const vector<float> &counts = *data->gamma_counts();

    answer.peak.resize( nchannel, 0.0 );
    answer.rest.resize( nchannel, 0.0 );
    continuum->offset_integral( energies, answer.rest.data(), nchannel, data, roi );
    for( size_t i = 0; i < roi.size(); ++i )
      roi[i]->gauss_integral( energies, ((i == peak_index) ? answer.peak : answer.rest).data(), nchannel );

    for( size_t i = 0; i < nchannel; ++i )
    {
      answer.centers.push_back( 0.5*(static_cast<double>(energies[i]) + static_cast<double>(energies[i+1])) );
      answer.counts.push_back( static_cast<double>( counts[ch0 + i] ) );
    }

    return answer;
  }//roi_channels(...)


  /** The quick-screen numbers of one ROI, from its fit without skew. */
  PeakSkewDetect::RoiScreen screen_roi( const PeakVec &roi, const size_t peak_index,
                                        const shared_ptr<const SpecUtils::Measurement> &data,
                                        const PeakSkewDetect::SkewDetectOptions &options )
  {
    PeakSkewDetect::RoiScreen screen;
    const PeakDef &peak = *roi[peak_index];
    const double mean = peak.mean(), sigma = peak.sigma();
    screen.energy = mean;
    screen.area = peak.peakArea();
    screen.fwhm = peak.fwhm();

    const RoiChannels ch = roi_channels( roi, peak_index, data );
    const size_t nchannel = ch.counts.size();
    if( !nchannel )
      return screen;

    // Residuals of the fit without skew in windows 1.5-3 (near) and 3-6 (far) sigma to either side
    //  (index 0, 1: low near, far; 2, 3: high near, far)
    double res[4] = { 0.0, 0.0, 0.0, 0.0 }, var[4] = { 0.0, 0.0, 0.0, 0.0 };
    for( size_t i = 0; i < nchannel; ++i )
    {
      const double z = (ch.centers[i] - mean) / sigma;
      const double abs_z = fabs( z );
      if( (abs_z < 1.5) || (abs_z > 6.0) )
        continue;
      const size_t index = ((z < 0.0) ? 0 : 2) + ((abs_z > 3.0) ? 1 : 0);
      const double model = ch.peak[i] + ch.rest[i];
      res[index] += ch.counts[i] - model;
      var[index] += std::max( model, 1.0 );
    }//for( loop over channels )

    const auto zval = [&]( const size_t index ) -> double {
      return (var[index] > 0.0) ? (res[index] / sqrt(var[index])) : 0.0;
    };
    screen.low_side_z = zval( 0 );
    screen.low_far_z = zval( 1 );
    screen.high_side_z = zval( 2 );
    screen.high_far_z = zval( 3 );
    screen.low_far_to_near = (res[0] > 0.0) ? (res[1] / res[0]) : 0.0;

    // Half-widths from the peak's net counts (data less continuum and other peaks), at fractions of
    //  the maximum; a crossing is only used where the level is well above the noise there.
    vector<double> net( nchannel );
    for( size_t i = 0; i < nchannel; ++i )
      net[i] = ch.counts[i] - ch.rest[i];

    size_t imax = nchannel;
    for( size_t i = 0; i < nchannel; ++i )
    {
      if( (fabs(ch.centers[i] - mean) <= sigma) && ((imax == nchannel) || (net[i] > net[imax])) )
        imax = i;
    }

    if( (imax < nchannel) && (net[imax] > 0.0) )
    {
      const double hmax = net[imax];
      const auto crossing = [&]( const double fraction, const int dir, double &position ) -> bool {
        const double level = fraction * hmax;
        for( int i = static_cast<int>(imax) + dir; (i >= 0) && (i < static_cast<int>(nchannel)); i += dir )
        {
          if( net[i] >= level )
            continue;
          const int j = i - dir;
          const double noise = sqrt( std::max( ch.rest[i] + level, 1.0 ) );
          if( level < 3.0*noise )
            return false;
          const double t = (net[j] - level) / (net[j] - net[i]);
          position = ch.centers[j] + t*(ch.centers[i] - ch.centers[j]);
          return true;
        }
        return false;
      };//crossing lambda

      double low_half = 0.0, high_half = 0.0;
      if( crossing( 0.5, -1, low_half ) && crossing( 0.5, 1, high_half ) && (high_half > low_half) )
      {
        const double center = 0.5*(low_half + high_half);
        const double hwhm = 0.5*(high_half - low_half);
        double pos = 0.0;
        if( crossing( 0.1, -1, pos ) )
          screen.low_hwtm_ratio = ((center - pos) / hwhm) / sm_gauss_hwtm_ratio;
        if( crossing( 0.1, 1, pos ) )
          screen.high_hwtm_ratio = ((pos - center) / hwhm) / sm_gauss_hwtm_ratio;
        if( crossing( 0.02, -1, pos ) )
          screen.low_hw50_ratio = ((center - pos) / hwhm) / sm_gauss_hw50_ratio;
        if( crossing( 0.02, 1, pos ) )
          screen.high_hw50_ratio = ((pos - center) / hwhm) / sm_gauss_hw50_ratio;
      }//if( half-maximum points found )
    }//if( found the maximum )

    screen.low_tail = (screen.low_side_z >= options.screen_side_z)
                      || (screen.low_far_z >= options.screen_side_z)
                      || (screen.low_hwtm_ratio >= options.screen_min_hwtm_ratio)
                      || (screen.low_hw50_ratio >= options.screen_min_hw50_ratio);
    screen.high_tail = (screen.high_side_z >= options.screen_side_z)
                       || (screen.high_far_z >= options.screen_side_z)
                       || (screen.high_hwtm_ratio >= options.screen_min_hwtm_ratio)
                       || (screen.high_hw50_ratio >= options.screen_min_hw50_ratio);

    return screen;
  }//screen_roi(...)


  /** Median of the values (0 for none). */
  double median( vector<double> values )
  {
    if( values.empty() )
      return 0.0;
    std::sort( begin(values), end(values) );
    const size_t n = values.size();
    return (n % 2) ? values[n/2] : 0.5*(values[n/2 - 1] + values[n/2]);
  }


  /** The statistic gain a ROI needs to vote for a shape with `num_pars` fit skew parameters. */
  double vote_threshold( const size_t num_pars, const double sigma )
  {
    const double p = std::erfc( sigma / std::sqrt(2.0) );
    const boost::math::chi_squared dist( static_cast<double>( std::max( num_pars, size_t(1) ) ) );
    return boost::math::quantile( boost::math::complement( dist, p ) );
  }


  /** The skew values, indexed from SkewPar0, a joint fit gives at `energy`: from its relation where it
   has the coefficient, else (a held coefficient) the value the fit peaks have.  Clamped to range.
   */
  vector<double> skew_at_energy( const PeakDef::SkewType type,
                                 const optional<PeakFitLM::FitPeaksResults::SkewRelation> &relation,
                                 const PeakVec &fit_peaks, const double energy )
  {
    const size_t num_pars = PeakDef::num_skew_parameters( type );
    vector<double> values( num_pars, 0.0 );
    const PeakPtr ref = fit_peaks.empty() ? nullptr : fit_peaks[nearest_peak( fit_peaks, energy )];
    for( size_t i = 0; i < num_pars; ++i )
    {
      const PeakDef::CoefficientType ct = PeakDef::CoefficientType( PeakDef::SkewPar0 + i );
      optional<double> value;
      if( relation.has_value() && (relation->skew_type == type) )
        value = relation->value_at( i, energy );
      if( !value.has_value() && ref )
        value = ref->coefficient( ct );

      double lower = 0.0, upper = 0.0, start = 0.0, step = 0.0;
      PeakDef::skew_parameter_range( type, ct, lower, upper, start, step );
      values[i] = value.has_value() ? value.value() : start;
      if( upper > lower )
        values[i] = std::clamp( values[i], lower, upper );
    }
    return values;
  }//skew_at_energy(...)


  /** A joint fit of the shape to the ROIs (one shared, energy-dependent, skew). */
  struct JointFit
  {
    bool valid = false;
    optional<PeakFitLM::FitPeaksResults::SkewRelation> relation;
    PeakVec peaks;
    int bound_par = -1;  // the skew coefficient (from SkewPar0) a fit peak has at a bound, or -1
  };

  JointFit joint_fit( const vector<PeakVec> &rois, const PeakDef::SkewType type,
                      const shared_ptr<const SpecUtils::Measurement> &data,
                      const PeakFitUtils::CoarseResolutionType det_type,
                      const Wt::WFlags<PeakFitLM::PeakFitLMOptions> opts,
                      const int fit_extents,
                      const shared_ptr<const atomic<bool>> &cancel )
  {
    JointFit answer;
    PeakVec all_input;
    for( const PeakVec &roi : rois )
      all_input.insert( end(all_input), begin(roi), end(roi) );

    MutPeakVec input;
    for( const PeakVec &roi : rois )
    {
      MutPeakVec copies = copy_roi( roi );
      input.insert( end(input), begin(copies), end(copies) );
    }
    set_trial_skew( input, type, &all_input, fit_extents );

    vector<bool> fit_pars;
    if( !input.empty() )
    {
      for( size_t i = 0; i < PeakDef::num_skew_parameters( type ); ++i )
        fit_pars.push_back( input.front()->fitFor( PeakDef::CoefficientType( PeakDef::SkewPar0 + i ) ) );
    }

    if( is_cancelled( cancel ) )
      return answer;

    const PeakFitLM::MultiSpectrumFitResults results
           = PeakFitLM::fit_peaks_in_spectra_LM( { PeakFitLM::SpectrumPeaks{ data, to_const_peaks(input) } },
                                                 0.0, 0.0, det_type, type, opts, {}, cancel );
    if( (results.status != PeakFitLM::FitPeaksResults::FitPeaksResultsStatus::Success)
       || results.spectra.empty() || results.spectra.front().fit_peaks.empty() )
      return answer;

    answer.valid = true;
    answer.relation = results.skew_relation;
    answer.peaks = results.spectra.front().fit_peaks;
    for( const PeakPtr &p : answer.peaks )
    {
      if( (answer.bound_par < 0) && (p->skewType() == type) )
        answer.bound_par = skew_at_bound( *p, fit_pars );
    }

    return answer;
  }//joint_fit(...)


  /** Theil-Sen line through (x, y); returns the residuals of each point. */
  vector<double> theil_sen_residuals( const vector<double> &x, const vector<double> &y )
  {
    vector<double> slopes;
    for( size_t i = 0; i < x.size(); ++i )
    {
      for( size_t j = i + 1; j < x.size(); ++j )
      {
        if( fabs(x[j] - x[i]) > 1.0E-9 )
          slopes.push_back( (y[j] - y[i]) / (x[j] - x[i]) );
      }
    }
    const double slope = median( slopes );
    vector<double> intercepts;
    for( size_t i = 0; i < x.size(); ++i )
      intercepts.push_back( y[i] - slope*x[i] );
    const double intercept = median( intercepts );

    vector<double> residuals;
    for( size_t i = 0; i < x.size(); ++i )
      residuals.push_back( y[i] - (intercept + slope*x[i]) );
    return residuals;
  }//theil_sen_residuals(...)
}//namespace


namespace PeakSkewDetect
{

vector<PeakDef::SkewType> default_candidates( const PeakFitUtils::CoarseResolutionType det_type )
{
  using ST = PeakDef::SkewType;

  switch( det_type )
  {
    // From the study (target/peak_fit_improve_ai/harness/skew_detect_study.cpp), where every shape was
    //  tried: of the real HPGe spectra a skew was found for, these three cover all (GADRAS for most, the
    //  Gaussian plus exponential-tail mixture for strong low tails, ExpGaussExp for spectra with a high
    //  tail too).  The CZT list rests only on synthetic (GADRAS) spectra: no real CZT spectrum had
    //  enough strong, isolated peaks to test.
    case PeakFitUtils::CoarseResolutionType::High:
      return { ST::GaussPlusBortel, ST::ExpGaussExp, ST::GadrasGeneric };

    case PeakFitUtils::CoarseResolutionType::CZT:
      return { ST::CrystalBall, ST::DoubleSidedCrystalBall, ST::GadrasCZT };

    default:
      break;
  }//switch( det_type )

  return {};
}//default_candidates(...)


bool has_low_tail( const PeakDef::SkewType type )
{
  return (type != PeakDef::SkewType::NoSkew) && (type != PeakDef::SkewType::NumSkewType);
}


bool has_high_tail( const PeakDef::SkewType type )
{
  switch( type )
  {
    case PeakDef::SkewType::ExpGaussExp:
    case PeakDef::SkewType::DoubleSidedCrystalBall:
    case PeakDef::SkewType::GadrasGeneric:
    case PeakDef::SkewType::GadrasCZT:
      return true;
    default:
      break;
  }
  return false;
}//has_high_tail(...)


bool is_eligible( const PeakFitDetPrefs *prefs, const PeakFitUtils::CoarseResolutionType det_type )
{
  PeakFitUtils::CoarseResolutionType type = det_type;
  if( (type == PeakFitUtils::CoarseResolutionType::Unknown) && prefs )
    type = prefs->m_det_type;

  if( (type != PeakFitUtils::CoarseResolutionType::High) && (type != PeakFitUtils::CoarseResolutionType::CZT) )
    return false;

  if( !prefs )
    return true;

  if( (prefs->m_source == PeakFitDetPrefs::LoadingSource::UserInputInGui)
     || (prefs->m_source == PeakFitDetPrefs::LoadingSource::FromDetectorPeakResponse) )
    return false;

  return (prefs->m_peak_skew_type == PeakDef::SkewType::NoSkew) || is_redetection( prefs );
}//is_eligible(...)


bool is_redetection( const PeakFitDetPrefs *prefs )
{
  return prefs && (prefs->m_source == PeakFitDetPrefs::LoadingSource::FromSpectralData)
         && (prefs->m_peak_skew_type != PeakDef::SkewType::NoSkew);
}//is_redetection(...)


shared_ptr<PeakFitDetPrefs> with_detected_skew( const PeakFitDetPrefs *current, const PeakFitDetPrefs &detected )
{
  const shared_ptr<PeakFitDetPrefs> prefs = current ? make_shared<PeakFitDetPrefs>( *current )
                                                    : make_shared<PeakFitDetPrefs>();
  prefs->m_peak_skew_type = detected.m_peak_skew_type;
  for( size_t i = 0; i < 6; ++i )
  {
    prefs->m_lower_energy_skew[i] = detected.m_lower_energy_skew[i];
    prefs->m_upper_energy_skew[i] = detected.m_upper_energy_skew[i];
  }
  prefs->m_roi_independent_skew = false;
  if( prefs->m_det_type == PeakFitUtils::CoarseResolutionType::Unknown )
    prefs->m_det_type = detected.m_det_type;
  prefs->m_source = PeakFitDetPrefs::LoadingSource::FromSpectralData;
  return prefs;
}//with_detected_skew(...)


SkewDetectResult detect_skew( const shared_ptr<const SpecUtils::Measurement> &data,
                              const vector<shared_ptr<const PeakDef>> &peaks,
                              const PeakFitUtils::CoarseResolutionType det_type,
                              const shared_ptr<const PeakFitDetPrefs> &base_prefs,
                              const SkewDetectOptions &options,
                              const shared_ptr<const atomic<bool>> &cancel )
{
  SkewDetectResult result;
  result.det_type = det_type;
  const double cpu_start = thread_cpu_seconds();

  const auto finish = [&]( const string &summary ) -> SkewDetectResult & {
    result.summary = summary;
    result.cpu_seconds = thread_cpu_seconds() - cpu_start;
    return result;
  };

  try
  {
    if( !data || !data->gamma_counts() || !data->channel_energies() || (data->num_gamma_channels() < 16) )
      return finish( "no spectrum" );

    if( (det_type != PeakFitUtils::CoarseResolutionType::High)
       && (det_type != PeakFitUtils::CoarseResolutionType::CZT) )
      return finish( "not an HPGe or CZT spectrum" );

    const vector<float> &counts = *data->gamma_counts();
    const bool likelihood = options.use_likelihood
              && std::none_of( begin(counts), end(counts), []( const float c ){ return c < 0.0f; } );
    Wt::WFlags<PeakFitLM::PeakFitLMOptions> fit_opts;
    fit_opts |= (likelihood ? PeakFitLM::PeakFitLMOptions::ForcePoissonLikelihood
                            : PeakFitLM::PeakFitLMOptions::NoSparseDataLikelihood);

    // ---- 1. Candidate ROIs ----
    PeakVec gauss_peaks;
    for( const PeakPtr &p : peaks )
    {
      if( p && p->gausPeak() && p->continuum() && (p->sigma() > 0.0) )
        gauss_peaks.push_back( p );
    }
    std::sort( begin(gauss_peaks), end(gauss_peaks), &PeakDef::lessThanByMeanShrdPtr );

    // The resolution curve of the spectrum's peaks - a multiplet is wider than it.
    vector<float> fwhm_coefs, fwhm_uncerts;
    double fwhm_lower = 0.0, fwhm_upper = 0.0;
    const DetectorPeakResponse::ResolutionFnctForm fwhm_form
                                       = DetectorPeakResponse::ResolutionFnctForm::kSqrtPolynomial;
    try
    {
      string note;
      const double floor_kev = (det_type == PeakFitUtils::CoarseResolutionType::High) ? 10.0 : 20.0;
      FitPeaksForNuclides::detail::fit_fwhm_function_robust( gauss_peaks, data, det_type, floor_kev, nullptr,
                                       fwhm_form, fwhm_coefs, fwhm_uncerts, fwhm_lower, fwhm_upper, note );
    }catch( std::exception & )
    {
      fwhm_coefs.clear();
    }

    const double min_energy = (det_type == PeakFitUtils::CoarseResolutionType::High)
                                ? options.hpge_min_energy : options.czt_min_energy;

    struct Candidate
    {
      PeakVec roi;
      size_t peak_index = 0;
      double significance = 0.0;
      double fwhm_trend = 0.0;
    };
    vector<Candidate> candidates;
    vector<Candidate> wide;  // passed every test but the FWHM trend

    for( const PeakVec &roi : group_into_rois( gauss_peaks ) )
    {
      result.num_candidate_rois += 1;

      Candidate cand;
      cand.roi = roi;
      for( size_t i = 0; i < roi.size(); ++i )
      {
        const double sig = PeakFitLM::peak_detection_significance( *roi[i], roi, data );
        if( sig > cand.significance )
        {
          cand.significance = sig;
          cand.peak_index = i;
        }
      }

      const PeakDef &peak = *roi[cand.peak_index];
      const double mean = peak.mean(), sigma = peak.sigma(), fwhm = peak.fwhm(), area = peak.peakArea();
      const shared_ptr<const PeakContinuum> &continuum = peak.continuum();

      const auto reject = [&]( const char *cut ){ result.rejected_rois.emplace_back( mean, cut ); };
      if( (cand.significance < options.min_significance) || !(area > 0.0) )
      {
        reject( "significance" );
        continue;
      }
      if( mean < min_energy )
      {
        reject( "energy" );
        continue;
      }

      // Annihilation peaks are Doppler broadened
      if( fabs(mean - 511.0) < std::max( 3.0, 2.0*fwhm ) )
      {
        reject( "511" );
        continue;
      }

      // The ROI must extend far enough to show a tail
      if( (continuum->lowerEnergy() > (mean - options.min_roi_low_sigma*sigma))
         || (continuum->upperEnergy() < (mean + options.min_roi_high_sigma*sigma)) )
      {
        reject( "extent" );
        continue;
      }

      // Isolated from every other peak
      bool isolated = true;
      for( const PeakPtr &other : gauss_peaks )
      {
        if( other.get() == &peak )
          continue;
        const double delta = other->mean() - mean;
        if( (delta > -options.isolation_low_fwhm*fwhm) && (delta < options.isolation_high_fwhm*fwhm) )
          isolated = false;
      }
      if( !isolated )
      {
        reject( "isolation" );
        continue;
      }

      // Not wider than the resolution curve allows (decided after the loop)
      bool too_wide = false;
      if( !fwhm_coefs.empty() )
      {
        cand.fwhm_trend = FitPeaksForNuclides::detail::model_fwhm_at( mean, fwhm_form, fwhm_coefs,
                                                                      fwhm_lower, fwhm_upper );
        too_wide = ((cand.fwhm_trend > 0.0) && (fwhm > (1.0 + options.max_fwhm_excess)*cand.fwhm_trend));
      }

      // Not on a steep continuum
      const size_t mean_channel = data->find_gamma_channel( static_cast<float>(mean) );
      const double channel_width = data->gamma_channel_width( mean_channel );
      const double height = area * channel_width / (sigma * 2.5066282746310002);
      const double cont_low = continuum->offset_integral( mean - 3.0*sigma - 0.5*channel_width,
                                                          mean - 3.0*sigma + 0.5*channel_width, data, roi );
      const double cont_high = continuum->offset_integral( mean + 3.0*sigma - 0.5*channel_width,
                                                           mean + 3.0*sigma + 0.5*channel_width, data, roi );
      if( !(height > 0.0) || (fabs(cont_low - cont_high) > options.max_continuum_change*height) )
      {
        reject( "continuum" );
        continue;
      }

      // A tail of a few percent must be visible: about half of it lands 1.5-3 sigma below the mean
      const double window_continuum = std::max( 0.0, continuum->offset_integral( mean - 3.0*sigma,
                                                                         mean - 1.5*sigma, data, roi ) );
      const double window_gauss = 0.0655 * area;
      const double tail_excess = 0.5 * options.tail_visibility_fraction * area;
      if( (tail_excess / sqrt( window_continuum + window_gauss + 1.0 )) < options.min_tail_visibility_z )
      {
        reject( "visibility" );
        continue;
      }

      (too_wide ? wide : candidates).push_back( cand );
    }//for( loop over ROIs )

    // With fewer than `min_rois` ROIs even counting the wide ones, the resolution trend rests on a few,
    //  often low-energy, lines, and a strong tail widens a no-skew fit (CZT): the few-ROI rules' own
    //  neighbour test stands in for the FWHM test.
    const bool keep_wide = options.allow_few_rois && options.few_keep_wide_rois
                           && ((candidates.size() + wide.size()) < options.min_rois);
    for( const Candidate &cand : wide )
    {
      if( keep_wide )
        candidates.push_back( cand );
      else
        result.rejected_rois.emplace_back( cand.roi[cand.peak_index]->mean(), "fwhm" );
    }

    std::sort( begin(candidates), end(candidates), []( const Candidate &lhs, const Candidate &rhs ){
      return lhs.significance > rhs.significance;
    } );
    for( size_t i = options.max_rois; i < candidates.size(); ++i )
      result.rejected_rois.emplace_back( candidates[i].roi[candidates[i].peak_index]->mean(), "max_rois" );
    if( candidates.size() > options.max_rois )
      candidates.resize( options.max_rois );
    std::sort( begin(candidates), end(candidates), []( const Candidate &lhs, const Candidate &rhs ){
      return lhs.roi[lhs.peak_index]->mean() < rhs.roi[rhs.peak_index]->mean();
    } );

    for( const Candidate &cand : candidates )
    {
      RoiScreen screen = screen_roi( cand.roi, cand.peak_index, data, options );
      screen.significance = cand.significance;
      screen.fwhm_trend = cand.fwhm_trend;
      result.rois.push_back( screen );
      result.roi_peaks.push_back( cand.roi );
    }

    const size_t num_rois = result.rois.size();
    const bool few_rois = (num_rois < options.min_rois);  // one or two strong lines: no vote across ROIs
    result.few_rois = few_rois;
    if( !num_rois || (few_rois && !options.allow_few_rois) )
      return finish( "only " + std::to_string(num_rois) + " usable ROIs" );

    // ---- 2. Quick screen ----
    size_t num_low = 0, num_high = 0;
    for( const RoiScreen &screen : result.rois )
    {
      num_low += screen.low_tail ? 1 : 0;
      num_high += screen.high_tail ? 1 : 0;
    }
    const size_t screen_needed = few_rois ? num_rois : std::max( size_t(2),
                  static_cast<size_t>( std::ceil( options.screen_min_fraction * num_rois - 1.0E-9 ) ) );
    result.screen_low_tail = (num_low >= screen_needed);
    result.screen_high_tail = (num_high >= screen_needed);

    const bool screen_says_tail = result.screen_low_tail || result.screen_high_tail;
    if( !screen_says_tail && !options.always_run_full_evidence )
      return finish( "screen: no consistent tail (" + std::to_string(num_low) + " low, "
                     + std::to_string(num_high) + " high of " + std::to_string(num_rois) + " ROIs)" );

    // ---- 3. Per-ROI evidence ----
    vector<PeakDef::SkewType> shapes = options.candidates.empty() ? default_candidates( det_type )
                                                                   : options.candidates;
    // Without a high-side tail, the strictly two-sided analytic shapes are not tried (the GADRAS ones
    //  can set their high tail to zero).
    if( !result.screen_high_tail && !options.always_run_full_evidence )
    {
      shapes.erase( std::remove_if( begin(shapes), end(shapes), []( const PeakDef::SkewType t ){
        return (t == PeakDef::SkewType::ExpGaussExp) || (t == PeakDef::SkewType::DoubleSidedCrystalBall);
      } ), end(shapes) );
    }

    // The fit without skew, with the trial options, of each ROI
    vector<RoiFit> noskew( num_rois );
    vector<size_t> peak_indices( num_rois, 0 );
    for( size_t r = 0; r < num_rois; ++r )
    {
      MutPeakVec input = copy_roi( result.roi_peaks[r] );
      set_trial_skew( input, PeakDef::SkewType::NoSkew, nullptr );
      noskew[r] = fit_roi( input, data, det_type, fit_opts, likelihood, cancel );
      if( noskew[r].valid )
        peak_indices[r] = nearest_peak( noskew[r].peaks, result.rois[r].energy );
    }

    if( is_cancelled( cancel ) )
      return finish( "cancelled" );

    // The neighbour alternative: the fit without skew plus one Gaussian 0.8 or 1.6 FWHM to the side
    const auto neighbour_statistic = [&]( const size_t r, const bool low_side ) -> double {
      double best = std::numeric_limits<double>::infinity();
      if( !noskew[r].valid )
        return best;
      const PeakDef &peak = *noskew[r].peaks[peak_indices[r]];
      for( const double offset : { 0.8, 1.6 } )
      {
        MutPeakVec input = copy_roi( noskew[r].peaks );
        const shared_ptr<PeakDef> extra = make_shared<PeakDef>( *input[peak_indices[r]] );
        extra->setMean( peak.mean() + (low_side ? -1.0 : 1.0)*offset*peak.fwhm() );
        extra->setAmplitude( 0.05 * peak.amplitude() );
        input.push_back( extra );
        const RoiFit fit = fit_roi( input, data, det_type,
                                    fit_opts | PeakFitLM::PeakFitLMOptions::DoNotPunishForBeingToClose,
                                    likelihood, cancel );
        if( fit.valid )
          best = std::min( best, fit.statistic );
      }
      return best;
    };//neighbour_statistic lambda

    vector<double> neighbour_low( num_rois, std::numeric_limits<double>::infinity() );
    vector<double> neighbour_high( num_rois, std::numeric_limits<double>::infinity() );
    const bool any_two_sided = std::any_of( begin(shapes), end(shapes), &has_high_tail );
    for( size_t r = 0; r < num_rois; ++r )
    {
      neighbour_low[r] = neighbour_statistic( r, true );
      if( any_two_sided )
        neighbour_high[r] = neighbour_statistic( r, false );
      result.rois[r].neighbour_low_gain = noskew[r].statistic - neighbour_low[r];
      result.rois[r].neighbour_high_gain = noskew[r].statistic - neighbour_high[r];
    }

    for( const PeakDef::SkewType type : shapes )
    {
      if( is_cancelled( cancel ) )
        return finish( "cancelled" );

      ShapeResult shape;
      shape.type = type;
      shape.roi_fits.resize( num_rois );
      shape.ambiguous.resize( num_rois, false );
      shape.outlier.resize( num_rois, false );
      shape.votes_for.resize( num_rois, false );
      shape.heldout_roi_gains.resize( num_rois, std::numeric_limits<double>::quiet_NaN() );

      for( size_t r = 0; r < num_rois; ++r )
      {
        RoiShapeFit &rf = shape.roi_fits[r];
        rf.type = type;
        if( !noskew[r].valid )
          continue;

        MutPeakVec input = copy_roi( noskew[r].peaks );
        set_trial_skew( input, type, nullptr, options.gadras_fit_extents );
        shape.num_fit_pars = num_fit_skew_pars( *input.front() );
        vector<bool> fit_pars;
        for( size_t i = 0; i < PeakDef::num_skew_parameters( type ); ++i )
          fit_pars.push_back( input.front()->fitFor( PeakDef::CoefficientType( PeakDef::SkewPar0 + i ) ) );

        const RoiFit fit = fit_roi( input, data, det_type, fit_opts, likelihood, cancel );
        if( !fit.valid )
          continue;

        const PeakDef &peak0 = *noskew[r].peaks[peak_indices[r]];
        const PeakDef &peak = *fit.peaks[nearest_peak( fit.peaks, peak0.mean() )];
        rf.valid = true;
        rf.statistic = fit.statistic;
        rf.gain = noskew[r].statistic - fit.statistic;
        rf.area = peak.peakArea();
        rf.area_change = (peak0.peakArea() > 0.0) ? (rf.area / peak0.peakArea() - 1.0) : 0.0;
        rf.low_tail_fraction = tail_fraction( peak, true );
        rf.high_tail_fraction = tail_fraction( peak, false );
        rf.outside_fraction = outside_roi_fraction( peak );
        rf.edge_tail_share = low_edge_peak_share( peak, fit.peaks, data );
        rf.skew_values = skew_values( peak );
        rf.at_bound = (skew_at_bound( peak, fit_pars ) >= 0);

        const double neighbour = has_high_tail( type ) ? std::min( neighbour_low[r], neighbour_high[r] )
                                                       : neighbour_low[r];
        // With few ROIs there is no agreement across ROIs to tell a tail from a neighbouring line, so
        //  the shape must fit better than the neighbour does.
        const double margin = std::max( options.neighbour_margin, options.neighbour_margin_fraction*rf.gain );
        shape.ambiguous[r] = few_rois ? (neighbour < (rf.statistic + options.few_neighbour_margin))
                                      : ((rf.gain > 0.0) && (neighbour < (rf.statistic - margin)));
      }//for( loop over ROIs )

      shape.vote_threshold = vote_threshold( shape.num_fit_pars, options.roi_vote_sigma );

      // Outliers: a tail fraction far off the robust (in log energy) trend of the others
      {
        vector<size_t> idx;
        vector<double> x, y;
        for( size_t r = 0; r < num_rois; ++r )
        {
          if( shape.roi_fits[r].valid && !shape.ambiguous[r] )
          {
            idx.push_back( r );
            x.push_back( log( result.rois[r].energy ) );
            y.push_back( shape.roi_fits[r].low_tail_fraction + shape.roi_fits[r].high_tail_fraction );
          }
        }

        if( idx.size() >= 5 )
        {
          const vector<double> residuals = theil_sen_residuals( x, y );
          vector<double> abs_dev;
          const double med = median( residuals );
          for( const double res : residuals )
            abs_dev.push_back( fabs(res - med) );
          const double mad = 1.4826 * median( abs_dev );
          for( size_t k = 0; k < idx.size(); ++k )
          {
            const double dev = fabs( residuals[k] - med );
            shape.outlier[idx[k]] = (dev > options.outlier_mads*mad) && (dev > options.outlier_min_abs);
          }
        }//if( enough ROIs for a trend )
      }

      // ---- 4. Held out: the shape fit to the usable ROIs of all folds but one, held for each ROI of
      //  that fold.  The folds take the ROIs in turn by strength, so each fit keeps strong ROIs (a fit
      //  to a few weak ones is poorly constrained, and predicts the others badly); with no more ROIs
      //  than folds, each ROI is predicted from all the others. ----
      vector<size_t> usable;
      for( size_t r = 0; r < num_rois; ++r )
      {
        if( shape.roi_fits[r].valid && !shape.ambiguous[r] && !shape.outlier[r] )
          usable.push_back( r );
      }

      shape.sensitive.assign( num_rois, false );
      shape.expected_roi_gains.assign( num_rois, std::numeric_limits<double>::quiet_NaN() );
      vector<double> heldout_area_change( num_rois, 0.0 );

      if( usable.size() >= (few_rois ? size_t(2) : std::max( options.min_rois, size_t(2) )) )
      {
        vector<size_t> by_strength = usable;
        std::stable_sort( begin(by_strength), end(by_strength), [&]( const size_t a, const size_t b ){
          return result.rois[a].significance > result.rois[b].significance;
        } );
        const size_t num_folds = std::min( std::max( options.heldout_folds, size_t(2) ), usable.size() );
        vector<vector<size_t>> folds( num_folds );
        for( size_t k = 0; k < by_strength.size(); ++k )
          folds[k % num_folds].push_back( by_strength[k] );

        for( size_t f = 0; f < num_folds; ++f )
        {
          vector<PeakVec> training;
          for( size_t g = 0; g < num_folds; ++g )
          {
            for( const size_t r : folds[g] )
            {
              if( g != f )
                training.push_back( noskew[r].peaks );
            }
          }

          const JointFit fit = joint_fit( training, type, data, det_type, fit_opts, options.gadras_fit_extents, cancel );
          if( !fit.valid )
            continue;

          for( const size_t r : folds[f] )
          {
            MutPeakVec input = copy_roi( noskew[r].peaks );
            set_held_skew( input, type, skew_at_energy( type, fit.relation, fit.peaks, result.rois[r].energy ) );
            const RoiFit held = fit_roi( input, data, det_type, fit_opts, likelihood, cancel );
            if( !held.valid )
              continue;

            shape.heldout_roi_gains[r] = noskew[r].statistic - held.statistic;
            shape.expected_roi_gains[r] = expected_gain( held.peaks, data, det_type, fit_opts, likelihood, cancel );
            shape.sensitive[r] = (shape.expected_roi_gains[r] >= options.min_expected_gain);
            shape.votes_for[r] = shape.sensitive[r] && (shape.heldout_roi_gains[r] > 0.0);

            const PeakDef &peak0 = *noskew[r].peaks[peak_indices[r]];
            const PeakDef &peak = *held.peaks[nearest_peak( held.peaks, peak0.mean() )];
            heldout_area_change[r] = (peak0.peakArea() > 0.0) ? (peak.peakArea() / peak0.peakArea() - 1.0) : 0.0;
          }//for( loop over held out ROIs )
        }//for( loop over folds )
      }//if( enough usable ROIs )

      // ---- The votes, of the ROIs that could tell ----
      vector<size_t> voting;
      for( size_t r = 0; r < num_rois; ++r )
      {
        if( shape.sensitive[r] )
          voting.push_back( r );
      }

      shape.num_voting = voting.size();
      shape.num_for = 0;
      for( const size_t r : voting )
        shape.num_for += shape.votes_for[r] ? 1 : 0;

      const auto votes_pass_without = [&]( const vector<size_t> &excluded, const size_t min_for ) -> bool {
        size_t nv = 0, nf = 0;
        for( const size_t r : voting )
        {
          if( std::find( begin(excluded), end(excluded), r ) != end(excluded) )
            continue;
          nv += 1;
          nf += shape.votes_for[r] ? 1 : 0;
        }
        return (nf >= min_for) && (nf >= (options.min_vote_fraction * nv - 1.0E-9));
      };

      shape.votes_pass = votes_pass_without( {}, options.min_votes );

      // Not decided by any one ROI, nor by the two largest peaks
      shape.leave_one_out_pass = shape.votes_pass;
      for( size_t k = 0; shape.leave_one_out_pass && (k < voting.size()); ++k )
        shape.leave_one_out_pass = votes_pass_without( { voting[k] }, options.min_votes_without_one );

      {
        vector<size_t> by_area = voting;
        std::sort( begin(by_area), end(by_area), [&]( const size_t a, const size_t b ){
          return result.rois[a].area > result.rois[b].area;
        } );
        if( by_area.size() > 2 )
          by_area.resize( 2 );
        shape.drop_two_largest_pass = shape.votes_pass && votes_pass_without( by_area, options.min_votes_without_largest );
      }

      // The summed held-out gain of the voting ROIs, each capped so a few big peaks cannot carry it
      vector<double> positive;
      for( const size_t r : voting )
        positive.push_back( std::max( shape.heldout_roi_gains[r], 0.0 ) );
      const double cap = std::max( options.heldout_cap_floor, options.heldout_cap_median_multiple * median( positive ) );
      shape.heldout_gain = 0.0;
      for( const size_t r : voting )
        shape.heldout_gain += std::min( shape.heldout_roi_gains[r], cap );

      vector<double> area_changes;
      for( const size_t r : voting )
      {
        if( shape.votes_for[r] )
          area_changes.push_back( fabs( heldout_area_change[r] ) );
      }
      shape.median_area_change = median( area_changes );

      if( few_rois )
      {
        // One or two ROIs: each must show the shape on its own (see SkewDetectOptions::allow_few_rois).
        //  The summed own-fit gain ranks the shapes.
        double max_gain = 0.0;
        vector<double> changes;
        shape.num_voting = num_rois;
        shape.num_for = 0;
        shape.heldout_gain = 0.0;
        for( size_t r = 0; (r < num_rois) && shape.reason.empty(); ++r )
        {
          const RoiShapeFit &rf = shape.roi_fits[r];
          const string where = std::to_string( static_cast<int>( std::round( result.rois[r].energy ) ) ) + " keV";
          if( !rf.valid || !noskew[r].valid )
          {
            shape.reason = "fit failed at " + where;
            break;
          }

          if( shape.ambiguous[r] )
          {
            shape.reason = "a neighbouring peak fits " + where + " as well";
            break;
          }

          if( rf.outside_fraction > options.few_max_outside_fraction )
          {
            shape.reason = "the tail runs past the ROI at " + where;
            break;
          }

          // Scaled by the skewed fit's own dispersion (as an F test): a ROI neither model fits is
          //  discounted, but a no-skew fit that is poor only because of the tail must not cap the gain.
          const double skew_dof = std::max( 1.0, roi_dof( noskew[r].peaks, data ) - shape.num_fit_pars );
          const double overdispersion = std::max( 1.0, rf.statistic / skew_dof );
          const double gain = rf.gain / overdispersion;
          if( gain < shape.vote_threshold )
          {
            shape.reason = "gain " + std::to_string( static_cast<int>( std::round(gain) ) ) + " at " + where;
            break;
          }

          if( shape.sensitive[r] && !(shape.heldout_roi_gains[r] > 0.0) )
          {
            shape.reason = "the other ROI's shape does not fit " + where;
            break;
          }

          shape.num_for += 1;
          max_gain = std::max( max_gain, gain );
          shape.heldout_gain += gain;
          changes.push_back( fabs( rf.area_change ) );
        }//for( loop over ROIs )

        shape.median_area_change = changes.empty() ? 0.0 : median( changes );
        if( shape.reason.empty() && (max_gain < options.few_min_gain) )
          shape.reason = "gain " + std::to_string( static_cast<int>( std::round(max_gain) ) );
        else if( shape.reason.empty() && (shape.median_area_change < options.few_min_area_change) )
          shape.reason = "area change too small";
      }else if( usable.size() < std::max( options.min_rois, size_t(2) ) )
        shape.reason = "only " + std::to_string( usable.size() ) + " usable ROIs";
      else if( !shape.votes_pass )
        shape.reason = "votes " + std::to_string(shape.num_for) + "/" + std::to_string(shape.num_voting);
      else if( !shape.leave_one_out_pass )
        shape.reason = "leave-one-out";
      else if( !shape.drop_two_largest_pass )
        shape.reason = "two largest decide";
      else if( shape.heldout_gain < options.min_heldout_gain )
        shape.reason = "held-out gain " + std::to_string( static_cast<int>( std::round(shape.heldout_gain) ) );
      else if( shape.median_area_change < options.min_area_change )
        shape.reason = "area change too small";

      shape.passed = shape.reason.empty();
      result.shapes.push_back( shape );
    }//for( loop over shapes )

    if( !screen_says_tail )
      return finish( "screen: no consistent tail (full evidence run for study only)" );

    // ---- 5. Choose: the best held-out gain, unless a simpler shape is about as good.  The final shape
    //  comes from one joint fit to all the shape's voting ROIs; if that fit fails or runs into a bound,
    //  the shape is dropped and the choice made again.
    const auto choose = [&]() -> ShapeResult * {
      ShapeResult *top = nullptr;
      for( ShapeResult &shape : result.shapes )
      {
        if( shape.passed && (!top || (shape.heldout_gain > top->heldout_gain)) )
          top = &shape;
      }

      // Of the shapes within the margin of the top one, the one with the fewest parameters (then gain).
      ShapeResult *best = top;
      for( ShapeResult &shape : result.shapes )
      {
        if( !top || !shape.passed || (shape.num_fit_pars >= top->num_fit_pars) )
          continue;
        const double margin = options.complexity_margin_per_param * (top->num_fit_pars - shape.num_fit_pars);
        if( (shape.heldout_gain >= (top->heldout_gain - margin))
           && ((shape.num_fit_pars < best->num_fit_pars)
               || ((shape.num_fit_pars == best->num_fit_pars) && (shape.heldout_gain > best->heldout_gain))) )
          best = &shape;
      }//for( loop over simpler shapes )
      return best;
    };//choose lambda

    const double lower_energy = data->gamma_channel_lower( 0 );
    const double upper_energy = data->gamma_channel_upper( data->num_gamma_channels() - 1 );

    // The prefs a joint fit gives: its values at the spectrum's ends, between which they are linear.
    const auto make_prefs = [&]( const PeakDef::SkewType type, const JointFit &fit ) -> shared_ptr<PeakFitDetPrefs> {
      const vector<double> lower_values = skew_at_energy( type, fit.relation, fit.peaks, lower_energy );
      const vector<double> upper_values = skew_at_energy( type, fit.relation, fit.peaks, upper_energy );

      const shared_ptr<PeakFitDetPrefs> prefs = base_prefs ? make_shared<PeakFitDetPrefs>( *base_prefs )
                                                           : make_shared<PeakFitDetPrefs>();
      prefs->m_det_type = det_type;
      prefs->m_peak_skew_type = type;
      for( size_t i = 0; i < 6; ++i )
      {
        prefs->m_lower_energy_skew[i].reset();
        prefs->m_upper_energy_skew[i].reset();
        if( i >= lower_values.size() )
          continue;
        prefs->m_lower_energy_skew[i] = lower_values[i];
        if( PeakDef::is_energy_dependent( type, PeakDef::CoefficientType( PeakDef::SkewPar0 + i ) ) )
          prefs->m_upper_energy_skew[i] = upper_values[i];
      }//for( loop over skew coefficients )
      prefs->m_roi_independent_skew = false;
      prefs->m_source = PeakFitDetPrefs::LoadingSource::FromSpectralData;
      return prefs;
    };//make_prefs lambda

    // ---- 6. Do no harm, with the values that would be used.  First, the tail they extrapolate to at the
    //  spectrum's ends is limited to near the tails at the ROIs - a linear energy dependence fit over a
    //  short span can run far off: an end's values are pulled in, toward the ROIs, as far as needed (the
    //  values between the ends then no longer quite follow the fit; the harm check below judges them).
    //  Returns a note of the ends limited, or empty.
    const auto limit_extrapolation = [&]( const PeakDef::SkewType type, const JointFit &fit,
                                          const double fit_lower, const double fit_upper,
                                          PeakFitDetPrefs &prefs ) -> string {
      double max_low_tail = 0.0, max_high_tail = 0.0;
      for( size_t r = 0; r < num_rois; ++r )
      {
        if( !noskew[r].valid || noskew[r].peaks.empty() )
          continue;
        PeakDef peak = *noskew[r].peaks[peak_indices[r]];
        apply_prefs_skew_to_peak( peak, prefs, data, nullptr );
        max_low_tail = std::max( max_low_tail, tail_fraction( peak, true ) );
        max_high_tail = std::max( max_high_tail, tail_fraction( peak, false ) );
      }
      const double limit_low = options.max_end_tail_factor*max_low_tail + options.end_tail_allowance;
      const double limit_high = options.max_end_tail_factor*max_high_tail + options.end_tail_allowance;

      // A peak at `energy` shaped like the nearest ROI's, with the width of the resolution curve (held
      //  beyond the energies it was fit over), or else scaled as sqrt(energy): its tails in limit?
      const auto within_limit = [&]( const double energy ) -> bool {
        size_t nearest = 0;
        for( size_t r = 1; r < num_rois; ++r )
        {
          if( fabs(result.rois[r].energy - energy) < fabs(result.rois[nearest].energy - energy) )
            nearest = r;
        }
        if( !noskew[nearest].valid || noskew[nearest].peaks.empty() )
          return true;

        PeakDef peak = *noskew[nearest].peaks[peak_indices[nearest]];
        const double fwhm = fwhm_coefs.empty() ? 0.0
                     : FitPeaksForNuclides::detail::model_fwhm_at( energy, fwhm_form, fwhm_coefs, fwhm_lower, fwhm_upper );
        const double sigma = (fwhm > 0.0) ? (fwhm / 2.35482)
                                          : peak.sigma() * std::sqrt( energy / std::max( peak.mean(), 1.0 ) );
        peak.setMean( energy );
        peak.setSigma( sigma );
        apply_prefs_skew_to_peak( peak, prefs, data, nullptr );
        return (tail_fraction( peak, true ) <= limit_low) && (tail_fraction( peak, false ) <= limit_high);
      };//within_limit lambda

      string note;
      for( const bool lower_end : { true, false } )
      {
        // No lower than 40 keV: below that, peaks are mostly x-rays, with widths of their own
        const double check_energy = lower_end ? std::max( lower_energy, 40.0 ) : upper_energy;
        if( within_limit( check_energy ) )
          continue;

        // The end's energy-dependent values become the fit's at `energy`, between the ROIs and the end
        const auto set_end = [&]( const double energy ) {
          const vector<double> values = skew_at_energy( type, fit.relation, fit.peaks, energy );
          for( size_t i = 0; i < values.size(); ++i )
          {
            if( PeakDef::is_energy_dependent( type, PeakDef::CoefficientType( PeakDef::SkewPar0 + i ) ) )
              (lower_end ? prefs.m_lower_energy_skew[i] : prefs.m_upper_energy_skew[i]) = values[i];
          }
        };//set_end lambda

        double good = lower_end ? fit_lower : fit_upper, bad = lower_end ? lower_energy : upper_energy;
        for( size_t iter = 0; iter < 25; ++iter )
        {
          const double mid = 0.5*(good + bad);
          set_end( mid );
          (within_limit( check_energy ) ? good : bad) = mid;
        }
        set_end( good );

        note += string( note.empty() ? "" : ", " ) + (lower_end ? "lower" : "upper") + " end values from "
                + std::to_string( static_cast<int>( std::round(good) ) ) + " keV";
      }//for( loop over spectrum ends )

      return note;
    };//limit_extrapolation lambda

    // Then, with the values held, no ROI (voting or not) may fit clearly worse than without skew - a
    //  shape fit mostly to the strongest peaks can mis-predict the others.
    const auto harm_check = [&]( ShapeResult &shape, const PeakFitDetPrefs &prefs ) -> string {
      shape.worst_harm = 0.0;
      double worst_energy = 0.0;
      for( size_t r = 0; r < num_rois; ++r )
      {
        if( !noskew[r].valid || noskew[r].peaks.empty() )
          continue;

        MutPeakVec input = copy_roi( noskew[r].peaks );
        for( const shared_ptr<PeakDef> &p : input )
          apply_prefs_skew_to_peak( *p, prefs, data, nullptr );

        const RoiFit held = fit_roi( input, data, det_type, fit_opts, likelihood, cancel );
        if( !held.valid )
          continue;

        // In units of the ROI's own misfit: where the plain fit already misses something (an unmodelled
        //  neighbour, a step), any change of shape moves the statistic by many units either way.
        const double overdispersion = std::max( 1.0, noskew[r].statistic / roi_dof( noskew[r].peaks, data ) );
        const double harm = (held.statistic - noskew[r].statistic) / overdispersion;
        if( harm > shape.worst_harm )
        {
          shape.worst_harm = harm;
          worst_energy = result.rois[r].energy;
        }
      }//for( loop over ROIs )

      if( shape.worst_harm > options.max_roi_harm )
        return "harms the " + std::to_string( static_cast<int>( std::round(worst_energy) ) ) + " keV ROI by "
               + std::to_string( static_cast<int>( std::round(shape.worst_harm) ) );
      return string();
    };//harm_check lambda

    ShapeResult *best = nullptr;
    shared_ptr<PeakFitDetPrefs> prefs;
    while( (best = choose()) != nullptr )
    {
      vector<PeakVec> voting_rois;
      for( size_t r = 0; r < num_rois; ++r )
      {
        if( best->roi_fits[r].valid && !best->ambiguous[r] && !best->outlier[r] )
          voting_rois.push_back( noskew[r].peaks );
      }

      const JointFit final_fit = joint_fit( voting_rois, best->type, data, det_type, fit_opts, options.gadras_fit_extents, cancel );
      if( is_cancelled( cancel ) )
        return finish( "cancelled" );

      best->passed = false;
      if( !final_fit.valid )
      {
        best->reason = "joint fit failed";
        continue;
      }

      if( final_fit.bound_par >= 0 )
      {
        best->joint_at_bound = true;
        best->reason = string("joint fit at a bound of ")
                       + PeakDef::to_string( PeakDef::CoefficientType( PeakDef::SkewPar0 + final_fit.bound_par ) );
        continue;
      }

      double fit_lower = upper_energy, fit_upper = lower_energy;
      for( const PeakVec &roi : voting_rois )
      {
        for( const PeakPtr &p : roi )
        {
          fit_lower = std::min( fit_lower, p->mean() );
          fit_upper = std::max( fit_upper, p->mean() );
        }
      }

      prefs = make_prefs( best->type, final_fit );
      if( few_rois )
      {
        // Constant in energy: one or two ROIs do not fix a slope
        const vector<double> values = skew_at_energy( best->type, final_fit.relation, final_fit.peaks,
                                                      0.5*(fit_lower + fit_upper) );
        for( size_t i = 0; i < values.size(); ++i )
        {
          prefs->m_lower_energy_skew[i] = values[i];
          if( PeakDef::is_energy_dependent( best->type, PeakDef::CoefficientType( PeakDef::SkewPar0 + i ) ) )
            prefs->m_upper_energy_skew[i] = values[i];
        }
      }//if( few_rois )

      best->extrapolation_limit = limit_extrapolation( best->type, final_fit, fit_lower, fit_upper, *prefs );
      best->reason = harm_check( *best, *prefs );
      if( is_cancelled( cancel ) )
        return finish( "cancelled" );
      best->passed = best->reason.empty();
      if( best->passed )
        break;
    }//while( a shape to try )

    if( !best )
    {
      string summary = "no shape passed:";
      for( const ShapeResult &shape : result.shapes )
        summary += string(" ") + PeakDef::to_string( shape.type ) + " (" + shape.reason + ")";
      return finish( summary );
    }

    const PeakDef::SkewType chosen = best->type;
    result.prefs = prefs;
    result.skew_type = chosen;

    stringstream summary;
    summary << "detected " << PeakDef::to_string( chosen ) << ": " << best->num_for << "/" << best->num_voting
            << " ROIs" << (few_rois ? " (few-ROI rules), own-fit gain " : ", held-out gain ")
            << std::round( best->heldout_gain )
            << ", median area change " << std::round( 1000.0*best->median_area_change )/10.0 << "%"
            << (best->extrapolation_limit.empty() ? string() : (" (" + best->extrapolation_limit + ")"));
    return finish( summary.str() );
  }catch( std::exception &e )
  {
    result.prefs.reset();
    result.skew_type = PeakDef::SkewType::NoSkew;
    return finish( string("error: ") + e.what() );
  }//try / catch
}//detect_skew(...)


vector<shared_ptr<const PeakDef>> refit_with_skew( const shared_ptr<const SpecUtils::Measurement> &data,
                                                   const vector<shared_ptr<const PeakDef>> &peaks,
                                                   const PeakFitDetPrefs &prefs,
                                                   const PeakFitUtils::CoarseResolutionType det_type,
                                                   const double min_significance,
                                                   const shared_ptr<const std::atomic<bool>> &cancel )
{
  PeakVec answer;
  if( !data )
    return peaks;

  PeakVec gauss_peaks;
  for( const PeakPtr &p : peaks )
  {
    if( p && p->gausPeak() && p->continuum() )
      gauss_peaks.push_back( p );
    else if( p )
      answer.push_back( p );
  }

  for( const PeakVec &roi : group_into_rois( gauss_peaks ) )
  {
    if( cancel && cancel->load() )
      return PeakVec{};

    MutPeakVec input = copy_roi( roi );
    for( const shared_ptr<PeakDef> &p : input )
      apply_prefs_skew_to_peak( *p, prefs, data, nullptr );

    PeakVec fit;
    try
    {
      fit = PeakFitLM::fit_peaks_in_roi_LM( to_const_peaks(input), data, det_type, {}, cancel );
    }catch( std::exception & )
    {
      fit.clear();
    }

    if( fit.empty() )
    {
      answer.insert( end(answer), begin(input), end(input) );
      continue;
    }

    for( const PeakPtr &p : fit )
    {
      if( (min_significance <= 0.0)
         || (PeakFitLM::peak_detection_significance( *p, fit, data ) >= min_significance) )
        answer.push_back( p );
    }
  }//for( loop over ROIs )

  std::sort( begin(answer), end(answer), &PeakDef::lessThanByMeanShrdPtr );
  return answer;
}//refit_with_skew(...)

}//namespace PeakSkewDetect
