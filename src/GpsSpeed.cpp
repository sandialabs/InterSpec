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
#include <cmath>
#include <chrono>
#include <limits>
#include <memory>
#include <cassert>
#include <utility>
#include <algorithm>

#include "SpecUtils/DateTime.h"
#include "SpecUtils/SpecFile.h"
#include "SpecUtils/ParseUtils.h"
#include "SpecUtils/SpecFile_location.h"

#include "InterSpec/GpsSpeed.h"

using namespace std;

namespace
{
  // Mean Earth radius (IUGG), in meters.  Positions are projected equirectangularly, with
  //  east-west distances scaled by the cosine of the local latitude where they are used.
  const double ns_earth_radius = 6371008.8;
  
  const double ns_deg_to_rad = 3.14159265358979323846 / 180.0;
  
  // Fewer distinct positions is almost always one location stamped on every record.
  const size_t ns_min_distinct_positions = 3;
  
  // More non-advancing time steps than this means times are not per-sample (e.g., one start time
  //  given for every record).
  const double ns_max_frac_non_increasing = 0.1;
  
  // A median sample spacing above this many seconds is dwell-style data, where speed means little.
  const double ns_max_median_dt = 10.0;
  
  // Smoothing never crosses a gap longer than max(ns_gap_median_mult * median spacing, ns_min_gap).
  const double ns_gap_median_mult = 5.0;
  const double ns_min_gap = 5.0;
  
  // A run of identical coordinates lasting more than this many typical fix intervals is either a
  //  stop, or a GPS holding its last fix; shorter runs are just stale fixes.
  const double ns_stop_run_mult = 2.5;
  
  // The fit uses fixes within max(ns_window_fix_mult * typical fix interval, ns_min_half_window).
  const double ns_window_fix_mult = 2.0;
  const double ns_min_half_window = 2.0;
  
  // The tricube kernel extends this factor past the farthest fix used, so every fix has some weight.
  const double ns_kernel_pad = 1.25;
  
  // A speed is reported when a stationary receiver would show one that large with probability
  //  under ns_false_speed_prob; otherwise it is reported as zero if it is confidently below
  //  ns_stationary_speed (m/s), or not at all.
  const double ns_false_speed_prob = 0.01;
  const double ns_stationary_speed = 1.0;
  
  // Fits to points at one position give speeds of order 1E-30, not exactly zero.
  const double ns_numerical_zero_speed = 1.0E-6;
  
  // Faster than about the speed of sound (m/s) is a GPS glitch; aerial surveys fly ~60-120 m/s.
  const double ns_max_speed = 340.0;
  
  // A move faster than ns_jump_ratio times the speed around it (and faster than ns_jump_min_speed
  //  m/s, below which it is just coordinate jitter) is a position jump - a glitch, re-acquisition,
  //  or a held fix catching up - rather than motion; no vehicle changes speed that abruptly.
  const double ns_jump_ratio = 3.0;
  const double ns_jump_min_speed = 5.0;
  
  // Records with real times this many times longer than the median are dwell or background
  //  measurements, not part of the track.
  const double ns_long_record_mult = 3.0;
  
  
  double median( vector<double> values )
  {
    assert( !values.empty() );
    const size_t mid = values.size() / 2;
    std::nth_element( begin(values), begin(values) + mid, end(values) );
    return values[mid];
  }//median(...)
  
  
  bool is_jump( const double speed, const double reference_speed )
  {
    return (speed > std::max( ns_jump_ratio * reference_speed, ns_jump_min_speed ));
  }
  
  
  /** A projected position: `y` is meters north of a reference latitude, and `x` is the east-west
   distance, in meters, that the longitude difference would span at the equator; multiply it by
   `cos_lat` (at the latitude of interest) to get meters.
   */
  struct LocalPoint
  {
    double time;
    double x;
    double y;
    double cos_lat;
  };//struct LocalPoint
  
  
  double distance( const LocalPoint &a, const LocalPoint &b )
  {
    return std::hypot( 0.5 * (a.cos_lat + b.cos_lat) * (b.x - a.x), b.y - a.y );
  }
  
  
  /** Fits a tricube-weighted straight line of position versus time, centered on time `t0`, and
   returns the speed (m/s).  Returns zero if the speed is confidently below #ns_stationary_speed,
   and NaN if the points do not determine a speed, or scatter too much about the line to tell.
   */
  double local_linear_speed( const LocalPoint * const points, const size_t npoints,
                             const double t0, const double cos_lat )
  {
    const double nan = std::numeric_limits<double>::quiet_NaN();
    if( npoints < 2 )
      return nan;
    
    double max_dt = 0.0;
    for( size_t i = 0; i < npoints; ++i )
      max_dt = std::max( max_dt, std::fabs(points[i].time - t0) );
    
    const double kernel_width = ns_kernel_pad * max_dt;
    if( !(kernel_width > 0.0) )
      return nan;
    
    vector<double> weights( npoints );
    double sum_w = 0.0, sum_wt = 0.0, sum_wx = 0.0, sum_wy = 0.0;
    for( size_t i = 0; i < npoints; ++i )
    {
      const double u = std::fabs(points[i].time - t0) / kernel_width;
      const double a = 1.0 - u*u*u;
      const double w = a*a*a;
      weights[i] = w;
      sum_w += w;
      sum_wt += w * (points[i].time - t0);
      sum_wx += w * cos_lat * points[i].x;
      sum_wy += w * points[i].y;
    }//for( size_t i = 0; i < npoints; ++i )
    
    const double mean_t = sum_wt / sum_w;
    const double mean_x = sum_wx / sum_w;
    const double mean_y = sum_wy / sum_w;
    
    double sum_wtt = 0.0, sum_wtx = 0.0, sum_wty = 0.0;
    for( size_t i = 0; i < npoints; ++i )
    {
      const double dt = points[i].time - t0 - mean_t;
      sum_wtt += weights[i] * dt * dt;
      sum_wtx += weights[i] * dt * (cos_lat * points[i].x - mean_x);
      sum_wty += weights[i] * dt * (points[i].y - mean_y);
    }//for( size_t i = 0; i < npoints; ++i )
    
    if( !(sum_wtt > 0.0) )
      return nan;
    
    const double vx = sum_wtx / sum_wtt;
    const double vy = sum_wty / sum_wtt;
    const double fit_speed = std::hypot( vx, vy );
    const double speed = (fit_speed < ns_numerical_zero_speed) ? 0.0 : fit_speed;
    
    if( npoints == 2 )  // A line through two points; no scatter to judge it by
      return speed;
    
    // Standard error of a velocity component, from the residual scatter of both axes pooled.  The
    //  kernel weights localize the fit (they are not inverse variances), so the slope variance is
    //  sigma^2 * sum(w^2 dt^2) / sum(w dt^2)^2.
    double sum_wrr = 0.0, sum_wwtt = 0.0;
    for( size_t i = 0; i < npoints; ++i )
    {
      const double dt = points[i].time - t0 - mean_t;
      const double rx = cos_lat * points[i].x - mean_x - vx*dt;
      const double ry = points[i].y - mean_y - vy*dt;
      sum_wrr += weights[i] * (rx*rx + ry*ry);
      sum_wwtt += weights[i] * weights[i] * dt * dt;
    }//for( size_t i = 0; i < npoints; ++i )
    
    const double n = static_cast<double>( npoints );
    const double sigma2 = 0.5 * sum_wrr / (sum_w * (n - 2.0) / n);
    const double speed_se = std::sqrt( sigma2 * sum_wwtt ) / sum_wtt;
    
    // For a stationary receiver, (speed/speed_se)^2 follows 2*F(2,m), with m = 2(n-2) degrees of
    //  freedom (both axes pooled), whose tail is (1 + x/m)^(-m/2).  So with few points, where the
    //  scatter is itself poorly known, the speed must stand further above it.
    const double dof = 2.0 * (n - 2.0);
    const double margin = speed_se * std::sqrt( dof * (std::pow(ns_false_speed_prob, -2.0/dof) - 1.0) );
    
    if( speed >= margin )
      return speed;
    
    if( (speed + margin) <= ns_stationary_speed )
      return 0.0;
    
    return nan;
  }//double local_linear_speed(...)
}//namespace


namespace GpsSpeed
{

vector<double> smoothed_speeds( const vector<Fix> &fixes )
{
  vector<double> answer( fixes.size(), std::numeric_limits<double>::quiet_NaN() );
  
  // Usable fixes, in time order; `order[i]` is the index into `fixes`
  vector<size_t> order;
  order.reserve( fixes.size() );
  for( size_t i = 0; i < fixes.size(); ++i )
  {
    const Fix &f = fixes[i];
    if( std::isfinite(f.time)
       && SpecUtils::valid_latitude(f.latitude)
       && SpecUtils::valid_longitude(f.longitude) )
    {
      order.push_back( i );
    }
  }//for( size_t i = 0; i < fixes.size(); ++i )
  
  std::stable_sort( begin(order), end(order), [&fixes]( const size_t a, const size_t b ){
    return fixes[a].time < fixes[b].time;
  } );
  
  const size_t n = order.size();
  if( n < ns_min_distinct_positions )
    return answer;
  
  const auto same_position = [&fixes, &order]( const size_t i, const size_t j ) -> bool {
    return (fixes[order[i]].latitude == fixes[order[j]].latitude)
           && (fixes[order[i]].longitude == fixes[order[j]].longitude);
  };
  
  set<pair<double,double>> distinct;
  for( size_t i = 0; (i < n) && (distinct.size() < ns_min_distinct_positions); ++i )
    distinct.insert( {fixes[order[i]].latitude, fixes[order[i]].longitude} );
  if( distinct.size() < ns_min_distinct_positions )
    return answer;
  
  vector<double> positive_dts;
  size_t num_non_increasing = 0;
  for( size_t i = 1; i < n; ++i )
  {
    const double dt = fixes[order[i]].time - fixes[order[i-1]].time;
    if( dt > 0.0 )
      positive_dts.push_back( dt );
    else
      num_non_increasing += 1;
  }//for( size_t i = 1; i < n; ++i )
  
  if( positive_dts.empty()
     || (static_cast<double>(num_non_increasing) > ns_max_frac_non_increasing*static_cast<double>(n - 1)) )
  {
    return answer;
  }
  
  const double median_dt = median( positive_dts );
  if( median_dt > ns_max_median_dt )
    return answer;
  
  // Project onto an east/north plane (see LocalPoint)
  vector<double> latitudes( n );
  for( size_t i = 0; i < n; ++i )
    latitudes[i] = fixes[order[i]].latitude;
  
  const double ref_lat = median( latitudes );
  const double ref_lon = fixes[order[0]].longitude;
  const double meters_per_degree = ns_earth_radius * ns_deg_to_rad;
  
  vector<LocalPoint> local( n );
  for( size_t i = 0; i < n; ++i )
  {
    const Fix &f = fixes[order[i]];
    double dlon = f.longitude - ref_lon;
    dlon -= 360.0 * std::floor( (dlon + 180.0) / 360.0 ); //into [-180,180), for the antimeridian
    local[i] = LocalPoint{ f.time, meters_per_degree * dlon, meters_per_degree * (f.latitude - ref_lat),
                           std::cos( f.latitude * ns_deg_to_rad ) };
  }//for( size_t i = 0; i < n; ++i )
  
  // Group consecutive identical coordinates into runs (a stale fix repeated over several samples),
  //  and split into segments at time gaps; indices are into `order` and `local`.
  struct Run
  {
    size_t first;
    size_t last;
  };
  
  const double gap = std::max( ns_gap_median_mult * median_dt, ns_min_gap );
  
  vector<vector<Run>> segments( 1 );
  for( size_t i = 0; i < n; ++i )
  {
    if( (i > 0) && ((local[i].time - local[i-1].time) > gap) )
      segments.emplace_back();
    
    vector<Run> &runs = segments.back();
    if( !runs.empty() && same_position(runs.back().last, i) )
      runs.back().last = i;
    else
      runs.push_back( Run{ i, i } );
  }//for( size_t i = 0; i < n; ++i )
  
  // The typical interval between new fixes; a new value is taken to be obtained at the first
  //  sample it appears in.
  vector<double> fix_dts;
  for( const vector<Run> &runs : segments )
  {
    for( size_t r = 1; r < runs.size(); ++r )
    {
      const double dt = local[runs[r].first].time - local[runs[r-1].first].time;
      if( dt > 0.0 )
        fix_dts.push_back( dt );
    }
  }//for( const vector<Run> &runs : segments )
  
  if( fix_dts.empty() )
    return answer;
  
  const double fix_interval = median( fix_dts );
  const double half_window = std::max( ns_window_fix_mult * fix_interval, ns_min_half_window );
  
  // Speed from `a` to `b`; infinite for a move with no time between.
  const auto move_speed = []( const LocalPoint &a, const LocalPoint &b ) -> double {
    const double dist = distance( a, b );
    if( b.time > a.time )
      return dist / (b.time - a.time);
    return (dist > 0.0) ? std::numeric_limits<double>::infinity() : 0.0;
  };
  
  const auto point_before_time = []( const LocalPoint &p, const double t ){ return p.time < t; };
  const auto time_before_point = []( const double t, const LocalPoint &p ){ return t < p.time; };
  
  vector<LocalPoint> points;
  vector<size_t> jumps_before;
  for( const vector<Run> &runs : segments )
  {
    if( runs.size() < 2 )  // A segment that never moves carries no speed information
      continue;
    
    // A single fix that jumps away and straight back is a GPS glitch; it is not used.
    vector<bool> is_spike( runs.size(), false );
    for( size_t r = 1; (r + 1) < runs.size(); ++r )
    {
      const LocalPoint &prev = local[runs[r-1].first];
      const LocalPoint &here = local[runs[r].first];
      const LocalPoint &next = local[runs[r+1].first];
      const double speed_in = move_speed( prev, here );
      const double speed_out = move_speed( here, next );
      is_spike[r] = is_jump( std::min(speed_in, speed_out), move_speed(prev, next) );
    }//for( size_t r = 1; (r + 1) < runs.size(); ++r )
    
    // One point per new fix.  A run lasting more than a few fix intervals is either a stop, or a
    //  GPS that held its last fix while moving; for a stop, a "still here" point at the end of the
    //  run makes it read as zero.  A held fix gives itself away by jumping to the next fix faster
    //  than anything could pull away from a stop.
    points.clear();
    for( size_t r = 0; r < runs.size(); ++r )
    {
      if( is_spike[r] )
        continue;
      
      const LocalPoint first = local[runs[r].first];
      const LocalPoint &last = local[runs[r].last];
      const double arrive_speed = points.empty() ? 0.0 : move_speed( points.back(), first );
      points.push_back( first );
      
      if( (last.time - first.time) <= ns_stop_run_mult * fix_interval )
        continue;
      
      size_t next = r + 1;
      while( (next < runs.size()) && is_spike[next] )
        next += 1;
      
      const LocalPoint still_here{ last.time, first.x, first.y, first.cos_lat };
      if( (next == runs.size()) || !is_jump( move_speed(still_here, local[runs[next].first]), arrive_speed ) )
        points.push_back( still_here );
    }//for( size_t r = 0; r < runs.size(); ++r )
    
    // A move much faster than the moves either side of it is a position jump, not motion; samples
    //  whose fit would span one get no speed.  `jumps_before[k]` counts jumps among the moves
    //  between points [0, k].
    const size_t npoints = points.size();
    jumps_before.assign( npoints, 0 );
    for( size_t k = 0; (k + 1) < npoints; ++k )
    {
      double neighbor_speed = -1.0;
      if( k > 0 )
        neighbor_speed = std::max( neighbor_speed, move_speed(points[k-1], points[k]) );
      if( (k + 2) < npoints )
        neighbor_speed = std::max( neighbor_speed, move_speed(points[k+1], points[k+2]) );
      
      const bool jump = (neighbor_speed >= 0.0) && is_jump( move_speed(points[k], points[k+1]), neighbor_speed );
      jumps_before[k+1] = jumps_before[k] + (jump ? 1 : 0);
    }//for( size_t k = 0; (k + 1) < npoints; ++k )
    
    const vector<LocalPoint>::const_iterator pbegin = points.cbegin(), pend = points.cend();
    
    for( size_t i = runs.front().first; i <= runs.back().last; ++i )
    {
      const double t = local[i].time;
      size_t lo = std::lower_bound( pbegin, pend, t - half_window, point_before_time ) - pbegin;
      size_t hi = std::upper_bound( pbegin, pend, t + half_window, time_before_point ) - pbegin;
      
      // Always use the nearest point on each side, so samples within a long stop, or between
      //  sparse fixes, still get an estimate.
      const size_t first_at_or_after = std::lower_bound( pbegin, pend, t, point_before_time ) - pbegin;
      const size_t first_after = std::upper_bound( pbegin, pend, t, time_before_point ) - pbegin;
      if( first_at_or_after > 0 )
        lo = std::min( lo, first_at_or_after - 1 );
      if( first_after < npoints )
        hi = std::max( hi, first_after + 1 );
      
      if( (hi < (lo + 2)) || (jumps_before[hi - 1] != jumps_before[lo]) )
        continue;
      
      const double speed = local_linear_speed( points.data() + lo, hi - lo, t, local[i].cos_lat );
      if( speed <= ns_max_speed )  //false for NaN
        answer[order[i]] = speed;
    }//for( loop over samples in this segment )
  }//for( const vector<Run> &runs : segments )
  
  return answer;
}//smoothed_speeds(...)


map<int,float> sample_speeds( const SpecUtils::SpecFile &spec )
{
  struct SampleGps
  {
    int sample;
    SpecUtils::time_point_t start_time;
    float real_time;
    SpecUtils::time_point_t position_time;
    double latitude;
    double longitude;
  };//struct SampleGps

  vector<SampleGps> gps_samples;
  map<int,float> file_speeds;
  bool any_nonzero_file_speed = false;

  for( const int sample : spec.sample_numbers() )
  {
    shared_ptr<const SpecUtils::Measurement> gps_meas;
    float real_time = 0.0f;

    for( const shared_ptr<const SpecUtils::Measurement> &m : spec.sample_measurements(sample) )
    {
      if( !m )
        continue;

      real_time = std::max( real_time, m->real_time() );

      const shared_ptr<const SpecUtils::LocationState> &loc = m->location_state();
      if( loc && std::isfinite(loc->speed_) && (loc->speed_ >= 0.0f) && !file_speeds.count(sample) )
      {
        file_speeds[sample] = loc->speed_;
        any_nonzero_file_speed = (any_nonzero_file_speed || (loc->speed_ > 0.0f));
      }

      if( !gps_meas && m->has_gps_info() )
        gps_meas = m;
    }//for( loop over measurements of this sample )

    if( gps_meas )
    {
      gps_samples.push_back( SampleGps{ sample, gps_meas->start_time(), real_time,
        gps_meas->position_time(), gps_meas->latitude(), gps_meas->longitude() } );
    }
  }//for( const int sample : spec.sample_numbers() )

  vector<double> real_times;
  for( const SampleGps &s : gps_samples )
  {
    if( s.real_time > 0.0f )
      real_times.push_back( s.real_time );
  }

  if( !real_times.empty() )
  {
    const double max_real_time = ns_long_record_mult * median( real_times );
    gps_samples.erase( std::remove_if( begin(gps_samples), end(gps_samples),
      [max_real_time]( const SampleGps &s ){ return s.real_time > max_real_time; } ),
      end(gps_samples) );
  }//if( !real_times.empty() )

  const auto to_seconds = []( const SpecUtils::time_point_t &t ) -> double {
    return std::chrono::duration<double>( t.time_since_epoch() ).count();
  };

  // Unknown times are passed as NaN, which `smoothed_speeds` skips.
  const auto estimate = [&gps_samples, &to_seconds]( const bool use_position_time ) -> vector<double> {
    vector<Fix> fixes;
    fixes.reserve( gps_samples.size() );
    for( const SampleGps &s : gps_samples )
    {
      double time = std::numeric_limits<double>::quiet_NaN();
      if( use_position_time )
        time = to_seconds( s.position_time );
      else if( !SpecUtils::is_special(s.start_time) )
        time = to_seconds( s.start_time ) + 0.5*s.real_time;
      fixes.push_back( Fix{ time, s.latitude, s.longitude } );
    }

    return smoothed_speeds( fixes );
  };//estimate lambda

  const auto any_finite = []( const vector<double> &values ) -> bool {
    return std::any_of( begin(values), end(values), []( const double v ){ return std::isfinite(v); } );
  };

  // The time of the GPS fix is rarely given; use it only when every sample has one.
  const bool all_have_position_time = !gps_samples.empty()
    && std::all_of( begin(gps_samples), end(gps_samples), []( const SampleGps &s ){
      return !SpecUtils::is_special( s.position_time );
    } );

  vector<double> speeds;
  if( all_have_position_time )
    speeds = estimate( true );
  if( !any_finite(speeds) )
    speeds = estimate( false );

  assert( speeds.size() == gps_samples.size() );

  map<int,float> answer;
  for( size_t i = 0; i < speeds.size(); ++i )
  {
    if( std::isfinite(speeds[i]) )
      answer[gps_samples[i].sample] = static_cast<float>( speeds[i] );
  }

  // A file whose recorded speeds are all zero most likely just could not measure speed.
  if( any_nonzero_file_speed )
  {
    for( const pair<const int,float> &p : file_speeds )
      answer[p.first] = p.second;
  }

  return answer;
}//sample_speeds(...)

}//namespace GpsSpeed
