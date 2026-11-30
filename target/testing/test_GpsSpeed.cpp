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
#include <memory>
#include <random>
#include <string>
#include <vector>
#include <fstream>
#include <sstream>
#include <iostream>
#include <algorithm>

#define BOOST_TEST_MODULE GpsSpeed_suite
#include <boost/test/included/unit_test.hpp>

#include "SpecUtils/SpecFile.h"
#include "SpecUtils/Filesystem.h"
#include "SpecUtils/StringAlgo.h"

#include "InterSpec/GpsSpeed.h"

using namespace std;
using namespace boost::unit_test;


namespace
{
  const double sm_earth_radius = 6371008.8;
  const double sm_deg_to_rad = 3.14159265358979323846 / 180.0;
  const double sm_ref_lat = 35.0, sm_ref_lon = -106.0;


  /** Returns the directory of test files; from the `--testfiledir=` argument, or searched for. */
  string test_file_dir()
  {
    const int argc = framework::master_test_suite().argc;
    char ** const argv = framework::master_test_suite().argv;

    string dir;
    for( int i = 1; i < argc; ++i )
    {
      const string arg = argv[i];
      if( SpecUtils::istarts_with( arg, "--testfiledir=" ) )
        dir = arg.substr( 14 );
    }
    SpecUtils::ireplace_all( dir, "%20", " " );

    if( dir.empty() )
    {
      for( const char *d : { "test_data", "../test_data", "../../test_data" } )
      {
        if( SpecUtils::is_directory( SpecUtils::append_path(d, "llm_time_history") ) )
        {
          dir = d;
          break;
        }
      }
    }//if( dir.empty() )

    return dir;
  }//test_file_dir()


  /** Standard normal deviates from the raw output of std::mt19937, which (unlike
   std::normal_distribution) is the same on every platform.
   */
  struct Gaussian
  {
    std::mt19937 m_rng;

    explicit Gaussian( const unsigned int seed ) : m_rng( seed ) {}

    double operator()()
    {
      const double u1 = (static_cast<double>(m_rng()) + 0.5) / 4294967296.0;
      const double u2 = (static_cast<double>(m_rng()) + 0.5) / 4294967296.0;
      return std::sqrt( -2.0 * std::log(u1) ) * std::cos( 2.0 * 3.14159265358979323846 * u2 );
    }
  };//struct Gaussian


  /** A fix at `east`/`north` meters from the reference point, at time `t`. */
  GpsSpeed::Fix fix_at( const double t, const double east, const double north )
  {
    const double lat = sm_ref_lat + north / (sm_earth_radius * sm_deg_to_rad);
    const double lon = sm_ref_lon + east / (sm_earth_radius * std::cos(lat * sm_deg_to_rad) * sm_deg_to_rad);
    return GpsSpeed::Fix{ t, lat, lon };
  }


  /** `num` fixes, one per second, moving at `speed` m/s, at 30 degrees east of north. */
  vector<GpsSpeed::Fix> straight_track( const size_t num, const double speed, const double t0 = 0.0 )
  {
    vector<GpsSpeed::Fix> fixes;
    for( size_t i = 0; i < num; ++i )
    {
      const double dist = speed * static_cast<double>(i);
      fixes.push_back( fix_at( t0 + static_cast<double>(i), dist * 0.5, dist * std::sqrt(3.0) / 2.0 ) );
    }
    return fixes;
  }


  /** Makes each fix only update every `period` samples, like an instrument copying a stale fix. */
  vector<GpsSpeed::Fix> stale( vector<GpsSpeed::Fix> fixes, const size_t period )
  {
    for( size_t i = 0; i < fixes.size(); ++i )
    {
      fixes[i].latitude = fixes[i - (i % period)].latitude;
      fixes[i].longitude = fixes[i - (i % period)].longitude;
    }
    return fixes;
  }


  size_t num_finite( const vector<double> &speeds )
  {
    return std::count_if( begin(speeds), end(speeds), []( double v ){ return std::isfinite(v); } );
  }


  double median_of( vector<double> values )
  {
    values.erase( std::remove_if( begin(values), end(values), []( double v ){ return !std::isfinite(v); } ),
                  end(values) );
    BOOST_REQUIRE( !values.empty() );
    std::sort( begin(values), end(values) );
    return values[values.size() / 2];
  }


  /** Checks speeds for samples [first, last) are within `rel_tol` of `expected`. */
  void check_range( const vector<double> &speeds, const size_t first, const size_t last,
                    const double expected, const double rel_tol, const string &what )
  {
    for( size_t i = first; i < last; ++i )
    {
      BOOST_CHECK_MESSAGE( std::isfinite(speeds[i]) && (fabs(speeds[i] - expected) <= rel_tol*expected),
                           what << ": sample " << i << " speed " << speeds[i] << " vs expected " << expected );
    }
  }


  /** Checks no sample shows a speed above `max_speed`; samples may show no speed at all. */
  void check_nothing_faster( const vector<double> &speeds, const double max_speed, const string &what )
  {
    for( size_t i = 0; i < speeds.size(); ++i )
    {
      BOOST_CHECK_MESSAGE( !(speeds[i] > max_speed),
                           what << ": sample " << i << " shows " << speeds[i] << " m/s" );
    }
  }


  shared_ptr<SpecUtils::SpecFile> load_time_history_file( const string &filename )
  {
    const string path = SpecUtils::append_path( SpecUtils::append_path( test_file_dir(), "llm_time_history" ), filename );
    auto spec = make_shared<SpecUtils::SpecFile>();
    BOOST_REQUIRE_MESSAGE( spec->load_file( path, SpecUtils::ParserType::Auto ), "Failed to load " << path );
    return spec;
  }


  vector<float> map_values( const map<int,float> &speeds )
  {
    vector<float> values;
    for( const pair<const int,float> &p : speeds )
      values.push_back( p.second );
    return values;
  }
}//namespace


BOOST_AUTO_TEST_CASE( ConstantVelocity )
{
  const vector<GpsSpeed::Fix> fixes = straight_track( 100, 10.0 );
  const vector<double> speeds = GpsSpeed::smoothed_speeds( fixes );
  BOOST_REQUIRE_EQUAL( speeds.size(), fixes.size() );
  check_range( speeds, 0, speeds.size(), 10.0, 0.002, "constant velocity" );

  // Input order should not matter
  vector<GpsSpeed::Fix> reversed( fixes.rbegin(), fixes.rend() );
  const vector<double> rev_speeds = GpsSpeed::smoothed_speeds( reversed );
  for( size_t i = 0; i < fixes.size(); ++i )
    BOOST_CHECK_CLOSE( rev_speeds[fixes.size() - 1 - i], speeds[i], 1.0E-6 );
}//BOOST_AUTO_TEST_CASE( ConstantVelocity )


BOOST_AUTO_TEST_CASE( LongFlight )
{
  // 7 hours north-east at 100 m/s, from 20 to ~36 degrees latitude; east-west distances must be
  //  scaled at each fix's own latitude.
  vector<GpsSpeed::Fix> fixes;
  double lat = 20.0, lon = 0.0;
  const double step = 100.0 / std::sqrt(2.0);
  for( int t = 0; t < 25000; ++t )
  {
    fixes.push_back( GpsSpeed::Fix{ static_cast<double>(t), lat, lon } );
    lat += step / (sm_earth_radius * sm_deg_to_rad);
    lon += step / (sm_earth_radius * std::cos(lat * sm_deg_to_rad) * sm_deg_to_rad);
  }

  const vector<double> speeds = GpsSpeed::smoothed_speeds( fixes );
  check_range( speeds, 0, speeds.size(), 100.0, 0.001, "long flight" );
}//BOOST_AUTO_TEST_CASE( LongFlight )


BOOST_AUTO_TEST_CASE( StaleFixes )
{
  // GPS that only updates every 2nd or 3rd sample reads 0, 2v, 0, 2v... sample-to-sample; we should
  //  recover the actual speed.
  for( const size_t period : { size_t(2), size_t(3) } )
  {
    const vector<double> speeds = GpsSpeed::smoothed_speeds( stale( straight_track(120, 10.0), period ) );
    check_range( speeds, 0, speeds.size(), 10.0, 0.03, "stale fixes, period " + std::to_string(period) );
  }
}//BOOST_AUTO_TEST_CASE( StaleFixes )


BOOST_AUTO_TEST_CASE( QuantizedCoordinates )
{
  // Coordinates written with five decimals (~1 m); sample-to-sample speeds then jump around by +-20%.
  vector<GpsSpeed::Fix> fixes = straight_track( 200, 12.0 );
  for( GpsSpeed::Fix &f : fixes )
  {
    f.latitude = std::round( f.latitude * 1.0E5 ) / 1.0E5;
    f.longitude = std::round( f.longitude * 1.0E5 ) / 1.0E5;
  }

  const vector<double> speeds = GpsSpeed::smoothed_speeds( fixes );
  BOOST_CHECK_GE( num_finite(speeds), size_t(190) );
  for( size_t i = 0; i < speeds.size(); ++i )
  {
    BOOST_CHECK_MESSAGE( std::isnan(speeds[i]) || (fabs(speeds[i] - 12.0) <= 1.2),
                         "quantized: sample " << i << " speed " << speeds[i] );
  }
  BOOST_CHECK_CLOSE( median_of(speeds), 12.0, 3.0 );
}//BOOST_AUTO_TEST_CASE( QuantizedCoordinates )


BOOST_AUTO_TEST_CASE( StopWithRepeatedCoordinates )
{
  // Drive 30 s at 10 m/s on a diagonal, sit for 20 s (identical coordinates), then drive 30 s more.
  vector<GpsSpeed::Fix> fixes;
  double dist = 0.0;
  for( int t = 0; t < 80; ++t )
  {
    const bool stopped = (t >= 30) && (t < 50);
    if( t > 0 && !stopped )
      dist += 10.0;
    fixes.push_back( fix_at( t, 0.5 * dist, 0.5 * std::sqrt(3.0) * dist ) );
  }

  const vector<double> speeds = GpsSpeed::smoothed_speeds( fixes );
  check_range( speeds, 0, 26, 10.0, 0.02, "before stop" );
  for( size_t i = 32; i < 48; ++i )
    BOOST_CHECK_MESSAGE( speeds[i] == 0.0, "stopped sample " << i << " speed " << speeds[i] );
  check_range( speeds, 54, speeds.size(), 10.0, 0.02, "after stop" );
}//BOOST_AUTO_TEST_CASE( StopWithRepeatedCoordinates )


BOOST_AUTO_TEST_CASE( HeldFixWhileMoving )
{
  // A GPS that holds its last fix while the vehicle keeps going at 10 m/s (a tunnel, a dropout),
  //  then catches up; this is not a stop, and must not read as one, nor as a burst of speed.
  for( const int hold : { 4, 8, 20 } )
  {
    vector<GpsSpeed::Fix> fixes;
    for( int t = 0; t < 80; ++t )
    {
      const int fix_time = ((t >= 30) && (t < (30 + hold))) ? 30 : t;
      fixes.push_back( fix_at( t, 0.0, 10.0 * fix_time ) );
    }

    const vector<double> speeds = GpsSpeed::smoothed_speeds( fixes );
    for( size_t i = 0; i < speeds.size(); ++i )
    {
      BOOST_CHECK_MESSAGE( std::isnan(speeds[i]) || (fabs(speeds[i] - 10.0) < 1.0),
                           hold << " s hold: sample " << i << " speed " << speeds[i] );
    }
    BOOST_CHECK_GE( num_finite(speeds), speeds.size() - 4 );
  }//for( const int hold : { 4, 8, 20 } )
}//BOOST_AUTO_TEST_CASE( HeldFixWhileMoving )


BOOST_AUTO_TEST_CASE( PositionJumps )
{
  // Position jumps on a stationary receiver - GPS re-acquisition, a stale start-up fix, or a short
  //  multi-path excursion - must not show up as motion.
  Gaussian noise( 1 );

  vector<GpsSpeed::Fix> fixes;
  for( int t = 0; t < 100; ++t )
    fixes.push_back( fix_at( t, (t >= 50 ? 60.0 : 0.0) + 0.3*noise(), 0.3*noise() ) );
  vector<double> speeds = GpsSpeed::smoothed_speeds( fixes );
  check_nothing_faster( speeds, 1.0, "60 m step" );
  BOOST_CHECK_GE( num_finite(speeds), size_t(65) );

  // A start-up fix 300 m away, repeated for 20 s
  fixes.clear();
  for( int t = 0; t < 60; ++t )
    fixes.push_back( (t < 20) ? fix_at( t, 300.0, 0.0 ) : fix_at( t, 0.3*noise(), 0.3*noise() ) );
  speeds = GpsSpeed::smoothed_speeds( fixes );
  check_nothing_faster( speeds, 1.0, "stale start-up fix" );
  BOOST_CHECK_GE( num_finite(speeds), size_t(30) );

  // Two consecutive fixes 40 m off
  fixes.clear();
  for( int t = 0; t < 60; ++t )
    fixes.push_back( fix_at( t, ((t == 30) || (t == 31) ? 40.0 : 0.0) + 0.3*noise(), 0.3*noise() ) );
  speeds = GpsSpeed::smoothed_speeds( fixes );
  check_nothing_faster( speeds, 1.0, "two-fix excursion" );
  BOOST_CHECK_GE( num_finite(speeds), size_t(45) );
}//BOOST_AUTO_TEST_CASE( PositionJumps )


BOOST_AUTO_TEST_CASE( PositionGlitch )
{
  // One fix 5 km off a moving track is dropped; it does not affect the speeds around it.
  vector<GpsSpeed::Fix> fixes = straight_track( 80, 10.0 );
  fixes[40] = fix_at( fixes[40].time, 5000.0, 0.0 );

  const vector<double> speeds = GpsSpeed::smoothed_speeds( fixes );
  check_range( speeds, 0, speeds.size(), 10.0, 0.002, "glitch" );
}//BOOST_AUTO_TEST_CASE( PositionGlitch )


BOOST_AUTO_TEST_CASE( NoisyFixIsNotAStop )
{
  // At 4 m/s, one fix 10 m behind where it should be makes the fits around it too noisy to judge;
  //  those samples may show no speed, but must not claim the receiver stopped.
  vector<GpsSpeed::Fix> fixes = straight_track( 60, 4.0 );
  fixes[30] = fix_at( fixes[30].time, 0.5 * (4.0*30 - 10.0), 0.5 * std::sqrt(3.0) * (4.0*30 - 10.0) );

  const vector<double> speeds = GpsSpeed::smoothed_speeds( fixes );
  for( size_t i = 0; i < speeds.size(); ++i )
    BOOST_CHECK_MESSAGE( speeds[i] != 0.0, "sample " << i << " reads stopped" );
  check_range( speeds, 0, 26, 4.0, 0.002, "before noisy fix" );
  check_range( speeds, 35, speeds.size(), 4.0, 0.002, "after noisy fix" );
}//BOOST_AUTO_TEST_CASE( NoisyFixIsNotAStop )


BOOST_AUTO_TEST_CASE( StationaryJitter )
{
  // A stationary receiver whose fixes scatter randomly (the worst case; real GPS error drifts
  //  slowly).  Small scatter should read as stopped; large scatter mostly shows nothing; either way
  //  very few samples should claim to be moving.
  Gaussian noise( 1234 );
  for( const double sigma : { 0.3, 1.5, 3.0 } )
  {
    vector<GpsSpeed::Fix> fixes;
    for( int t = 0; t < 2000; ++t )
      fixes.push_back( fix_at( t, sigma*noise(), sigma*noise() ) );

    const vector<double> speeds = GpsSpeed::smoothed_speeds( fixes );
    const size_t num_zero = std::count( begin(speeds), end(speeds), 0.0 );
    const size_t num_moving = num_finite(speeds) - num_zero;

    const double num_samples = static_cast<double>( speeds.size() );
    BOOST_CHECK_MESSAGE( static_cast<double>(num_moving) < 0.05*num_samples,
                         "sigma=" << sigma << ": " << num_moving << " of " << speeds.size() << " show motion" );
    if( sigma < 0.5 )
      BOOST_CHECK_MESSAGE( static_cast<double>(num_zero) > 0.75*num_samples,
                           "sigma=" << sigma << ": only " << num_zero << " of " << speeds.size() << " read zero" );
  }//for( const double sigma : { 0.3, 1.5, 3.0 } )
}//BOOST_AUTO_TEST_CASE( StationaryJitter )


BOOST_AUTO_TEST_CASE( UnusableData )
{
  // Every record has the same position
  vector<GpsSpeed::Fix> fixes = straight_track( 50, 10.0 );
  for( GpsSpeed::Fix &f : fixes )
    f = GpsSpeed::Fix{ f.time, sm_ref_lat, sm_ref_lon };
  BOOST_CHECK_EQUAL( num_finite( GpsSpeed::smoothed_speeds(fixes) ), size_t(0) );

  // Every record has the same time
  fixes = straight_track( 50, 10.0 );
  for( GpsSpeed::Fix &f : fixes )
    f.time = 1000.0;
  BOOST_CHECK_EQUAL( num_finite( GpsSpeed::smoothed_speeds(fixes) ), size_t(0) );

  // Dwell measurements a minute apart
  fixes = straight_track( 50, 10.0 );
  for( GpsSpeed::Fix &f : fixes )
    f.time *= 60.0;
  BOOST_CHECK_EQUAL( num_finite( GpsSpeed::smoothed_speeds(fixes) ), size_t(0) );

  // Too few points, and no points
  BOOST_CHECK_EQUAL( num_finite( GpsSpeed::smoothed_speeds( straight_track(2, 10.0) ) ), size_t(0) );
  BOOST_CHECK( GpsSpeed::smoothed_speeds( {} ).empty() );

  // Invalid entries get no speed, but don't spoil the rest
  fixes = straight_track( 50, 10.0 );
  fixes[10].latitude = std::numeric_limits<double>::quiet_NaN();
  fixes[20].time = std::numeric_limits<double>::quiet_NaN();
  const vector<double> speeds = GpsSpeed::smoothed_speeds( fixes );
  BOOST_CHECK( std::isnan(speeds[10]) && std::isnan(speeds[20]) );
  BOOST_CHECK_EQUAL( num_finite(speeds), fixes.size() - 2 );
}//BOOST_AUTO_TEST_CASE( UnusableData )


BOOST_AUTO_TEST_CASE( TimeGaps )
{
  // Track A at 10 m/s, a 10 minute gap, one isolated sample, another gap, then track B at 20 m/s.
  vector<GpsSpeed::Fix> fixes = straight_track( 60, 10.0 );
  fixes.push_back( fix_at( 660.0, 5000.0, 0.0 ) );
  const vector<GpsSpeed::Fix> track_b = straight_track( 60, 20.0, 1260.0 );
  fixes.insert( end(fixes), begin(track_b), end(track_b) );

  const vector<double> speeds = GpsSpeed::smoothed_speeds( fixes );
  check_range( speeds, 0, 60, 10.0, 0.002, "track A" );
  BOOST_CHECK( std::isnan( speeds[60] ) );
  check_range( speeds, 61, speeds.size(), 20.0, 0.002, "track B" );
}//BOOST_AUTO_TEST_CASE( TimeGaps )


BOOST_AUTO_TEST_CASE( RealFiles )
{
  // Helicopter survey at a steady ~62 m/s
  {
    const map<int,float> speeds = GpsSpeed::sample_speeds( *load_time_history_file("Q8910_Helicopter.N42") );
    BOOST_CHECK_EQUAL( speeds.size(), size_t(81) );
    for( const float v : map_values(speeds) )
      BOOST_CHECK_MESSAGE( (v > 58.0f) && (v < 65.0f), "helicopter speed " << v );
  }

  // Car on a race track at 4.5 to 13.5 m/s, that pulls up and stops for its last ~8 samples (where
  //  the GPS drifts by ~0.1 m/s).
  {
    const map<int,float> speeds = GpsSpeed::sample_speeds( *load_time_history_file("Q345_Racetrack.n42") );
    BOOST_CHECK_GE( speeds.size(), size_t(145) );
    size_t index = 0;
    for( const pair<const int,float> &p : speeds )
    {
      const float v = p.second;
      if( index < 130 )
        BOOST_CHECK_MESSAGE( (v > 4.0f) && (v < 14.0f), "racetrack sample " << p.first << " speed " << v );
      else
        BOOST_CHECK_MESSAGE( v < 14.0f, "racetrack sample " << p.first << " speed " << v );
      index += 1;
    }
    BOOST_CHECK_MESSAGE( speeds.rbegin()->second < 0.25f, "racetrack final speed " << speeds.rbegin()->second );
  }

  // Car with 5-decimal coordinates, which stops for a while
  {
    // Samples where it creeps 1.1 m (the coordinate resolution) every few seconds, or where the GPS
    //  jumps 12 m (sample 324), get no speed.
    const map<int,float> speeds = GpsSpeed::sample_speeds( *load_time_history_file("Q67_Mobile.N42") );
    BOOST_CHECK_GE( speeds.size(), size_t(430) );

    size_t longest_zero_run = 0, zero_run = 0;
    for( const float v : map_values(speeds) )
    {
      BOOST_CHECK_MESSAGE( (v >= 0.0f) && (v < 15.0f), "mobile speed " << v );
      zero_run = (v == 0.0f) ? (zero_run + 1) : 0;
      longest_zero_run = std::max( longest_zero_run, zero_run );
    }
    BOOST_CHECK_MESSAGE( longest_zero_run >= 10, "longest stop " << longest_zero_run << " samples" );
  }

  // A file without GPS
  {
    const string path = SpecUtils::append_path( test_file_dir(), "uranium_40pct_selfatten_HPGe_15cm.n42" );
    SpecUtils::SpecFile spec;
    BOOST_REQUIRE( spec.load_file( path, SpecUtils::ParserType::Auto ) );
    BOOST_CHECK( GpsSpeed::sample_speeds( spec ).empty() );
  }
}//BOOST_AUTO_TEST_CASE( RealFiles )


BOOST_AUTO_TEST_CASE( FileRecordedSpeed )
{
  // Add an N42-2012 <SpeedValue> to the first `num_with_speed` samples of the race track file.
  const string path = SpecUtils::append_path( SpecUtils::append_path( test_file_dir(), "llm_time_history" ),
                                              "Q345_Racetrack.n42" );
  std::ifstream input( path.c_str(), ios::in | ios::binary );
  BOOST_REQUIRE( input.is_open() );
  const string original( (std::istreambuf_iterator<char>(input)), std::istreambuf_iterator<char>() );

  const auto with_speed = [&original]( const string &value, const size_t num_with_speed ) -> map<int,float> {
    const string tag = "</GeographicPoint>";
    string content = original;
    size_t pos = 0;
    for( size_t i = 0; i < num_with_speed; ++i )
    {
      pos = content.find( tag, pos );
      if( pos == string::npos )
        break;
      pos += tag.size();
      const string speed = "<SpeedValue>" + value + "</SpeedValue>";
      content.insert( pos, speed );
      pos += speed.size();
    }

    std::istringstream strm( content );
    SpecUtils::SpecFile spec;
    BOOST_REQUIRE( spec.load_from_N42( strm ) );
    return GpsSpeed::sample_speeds( spec );
  };

  // A recorded speed is preferred over the GPS estimate
  const map<int,float> recorded = with_speed( "2.5", 1000 );
  BOOST_CHECK_EQUAL( recorded.size(), size_t(153) );
  for( const float v : map_values(recorded) )
    BOOST_CHECK_CLOSE( v, 2.5f, 1.0E-4 );

  // ... sample by sample; samples without one fall back to the GPS estimate
  const vector<float> partial = map_values( with_speed( "2.5", 10 ) );
  BOOST_REQUIRE_GE( partial.size(), size_t(100) );
  for( size_t i = 0; i < 10; ++i )
    BOOST_CHECK_CLOSE( partial[i], 2.5f, 1.0E-4 );
  BOOST_CHECK_GT( *std::max_element( begin(partial) + 10, end(partial) ), 10.0f );

  // Recorded speeds that are all zero are ignored, in favor of the GPS estimate
  const vector<float> zeros = map_values( with_speed( "0", 1000 ) );
  BOOST_REQUIRE( !zeros.empty() );
  BOOST_CHECK_MESSAGE( *std::max_element( begin(zeros), end(zeros) ) > 10.0f,
                       "zero recorded speeds were used instead of the GPS estimate" );
}//BOOST_AUTO_TEST_CASE( FileRecordedSpeed )


BOOST_AUTO_TEST_CASE( SampleTimes )
{
  // A synthetic two-detector file moving north at 10 m/s, with GPS on only one detector, plus a
  //  long background record; checks which times `sample_speeds` uses.
  const SpecUtils::time_point_t start = SpecUtils::time_point_t{} + std::chrono::hours( 24*365*50 );

  const auto make_file = [start]( const bool same_start_times, const bool with_position_times ) {
    auto spec = make_shared<SpecUtils::SpecFile>();
    for( int sample = 1; sample <= 61; ++sample )
    {
      const bool background = (sample == 61);
      const float real_time = background ? 300.0f : 1.0f;
      const SpecUtils::time_point_t sample_start = start
            + std::chrono::seconds( (same_start_times || background) ? 0 : sample );
      const GpsSpeed::Fix fix = fix_at( 0.0, background ? 500.0 : 0.0, 10.0 * sample );

      for( const char *det_name : { "A", "B" } )
      {
        auto meas = make_shared<SpecUtils::Measurement>();
        meas->set_detector_name( det_name );
        meas->set_sample_number( sample );
        meas->set_start_time( sample_start );
        meas->set_gamma_counts( make_shared<vector<float>>( 16, 1.0f ), real_time, real_time );
        if( det_name[0] == 'A' )
        {
          const SpecUtils::time_point_t pos_time = with_position_times
                ? (start + std::chrono::seconds(sample)) : SpecUtils::time_point_t{};
          meas->set_position( fix.longitude, fix.latitude, pos_time );
        }
        spec->add_measurement( meas, false );
      }//for( detector )
    }//for( sample )

    spec->cleanup_after_load( SpecUtils::SpecFile::DontChangeOrReorderSamples );
    return spec;
  };//make_file

  const auto check = []( const map<int,float> &speeds, const string &what ) {
    BOOST_CHECK_MESSAGE( speeds.size() == 60, what << ": " << speeds.size() << " samples have speeds" );
    BOOST_CHECK_MESSAGE( !speeds.count(61), what << ": the background record has a speed" );
    for( const pair<const int,float> &p : speeds )
      BOOST_CHECK_MESSAGE( fabs(p.second - 10.0f) < 0.05f, what << ": sample " << p.first << " speed " << p.second );
  };

  // Sample start times
  check( GpsSpeed::sample_speeds( *make_file(false, false) ), "start times" );

  // Every sample has the same start time, but the GPS fixes have their own times
  check( GpsSpeed::sample_speeds( *make_file(true, true) ), "fix times" );

  // Neither gives usable times
  BOOST_CHECK( GpsSpeed::sample_speeds( *make_file(true, false) ).empty() );
}//BOOST_AUTO_TEST_CASE( SampleTimes )
