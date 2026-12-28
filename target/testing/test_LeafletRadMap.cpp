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

#if defined(_WIN32)
  #define WIN32_LEAN_AND_MEAN
  #include <winsock2.h>
  #include <windows.h>
#endif

#include "InterSpec_config.h"

#include <set>
#include <deque>
#include <chrono>
#include <memory>
#include <string>
#include <vector>

#define BOOST_TEST_MODULE TestLeafletRadMap
#include <boost/test/included/unit_test.hpp>

#include <Wt/Json/Array.h>
#include <Wt/Json/Value.h>
#include <Wt/Json/Object.h>
#include <Wt/Json/Parser.h>
#include <Wt/WApplication.h>
#include <Wt/Test/WTestEnvironment.h>

#include "SpecUtils/SpecFile.h"
#include "SpecUtils/Filesystem.h"
#include "SpecUtils/StringAlgo.h"
#include "SpecUtils/EnergyCalibration.h"

#include "InterSpec/PeakDef.h"
#include "InterSpec/SpecMeas.h"
#include "InterSpec/InterSpec.h"
#include "InterSpec/InterSpecApp.h"
#include "InterSpec/InterSpecServer.h"

#if( USE_LEAFLET_MAP )
#include "InterSpec/LeafletRadMap.h"
#else
// The map is not part of the library in the usual test configuration, and only compiles for application builds; no other class
//  used here depends on this definition.
#undef BUILD_AS_LOCAL_SERVER
#define BUILD_AS_LOCAL_SERVER 1
#include "../../src/LeafletRadMap.cpp"
#endif

using namespace std;

namespace
{
void set_test_data_dir()
{
  const int argc = boost::unit_test::framework::master_test_suite().argc;
  char ** const argv = boost::unit_test::framework::master_test_suite().argv;

  string datadir = "data";
  for( int i = 1; i < argc; ++i )
  {
    const string arg = argv[i];
    if( SpecUtils::istarts_with( arg, "--datadir=" ) )
      datadir = arg.substr( 10 );
  }

  SpecUtils::ireplace_all( datadir, "%20", " " );
  BOOST_REQUIRE_MESSAGE( SpecUtils::is_file( SpecUtils::append_path( datadir, "sandia.decay.xml" ) ),
                         "sandia.decay.xml not in '" << datadir << "'" );
  BOOST_REQUIRE_NO_THROW( InterSpec::setStaticDataDirectory( datadir ) );
}//set_test_data_dir()


/** A file with samples 1 through 4, each at a different place. */
shared_ptr<SpecMeas> make_gps_file()
{
  auto meas = make_shared<SpecMeas>();
  for( int sample = 1; sample <= 4; ++sample )
  {
    auto cal = make_shared<SpecUtils::EnergyCalibration>();
    cal->set_polynomial( 1024, {0.0f, 3.0f}, {} );

    const SpecUtils::time_point_t start_time = SpecUtils::time_point_t{} + std::chrono::hours( 24*365*50 )
                                               + std::chrono::seconds( sample );
    auto m = make_shared<SpecUtils::Measurement>();
    m->set_sample_number( sample );
    m->set_gamma_counts( make_shared<vector<float>>( 1024, 1.0f ), 1.0f, 1.0f );
    m->set_energy_calibration( cal );
    m->set_start_time( start_time );
    m->set_position( -121.7 + 0.001*sample, 37.7, start_time );
    meas->add_measurement( m, false );
  }
  meas->cleanup_after_load( SpecUtils::SpecFile::CleanupAfterLoadFlags::DontChangeOrReorderSamples );
  return meas;
}//make_gps_file()


/** Gives access to the JavaScript that creates the map. */
class TestMap : public LeafletRadMap
{
public:
  string creation_js()
  {
    defineJavaScript();
    return javaScriptMember( "map" );
  }
};//class TestMap
}//namespace


// Only peaks outside of the energy range are to be left out of the counts, and all of the samples peaks were fit to are given.
BOOST_AUTO_TEST_CASE( PeaksInRangeJson )
{
  const shared_ptr<SpecMeas> meas = make_gps_file();
  const deque<shared_ptr<const PeakDef>> peaks{ make_shared<const PeakDef>( 238.6, 1.0, 1000.0 ),
                                                make_shared<const PeakDef>( 661.7, 1.5, 5000.0 ),
                                                make_shared<const PeakDef>( 1460.8, 2.0, 300.0 ) };
  meas->setPeaks( peaks, {2} );
  meas->setPeaks( peaks, {1, 2, 4} );

  const auto samples_json = [&meas]( const double lower, const double upper ) -> Wt::Json::Array {
    const string json = LeafletRadMap::createGeoLocationJson( meas, {}, {}, {}, {}, {},
                                                    EnergyFilterType::PeaksInEnergyRange, lower, upper );
    Wt::Json::Object result;
    Wt::Json::parse( json, result );
    return result.get( "samples" );
  };

  const Wt::Json::Array one_peak = samples_json( 600, 700 );
  BOOST_REQUIRE_EQUAL( one_peak.size(), 2 );
  for( const Wt::Json::Object &sample : one_peak )
    BOOST_CHECK_CLOSE( static_cast<double>( sample.get( "gSum" ) ), 5000.0, 0.01 );

  for( const Wt::Json::Object &sample : samples_json( 200, 700 ) )
    BOOST_CHECK_CLOSE( static_cast<double>( sample.get( "gSum" ) ), 6000.0, 0.01 );

  // The peaks of samples {1, 2, 4}
  const Wt::Json::Object &multi = one_peak[0];
  BOOST_CHECK_EQUAL( static_cast<int>( multi.get( "sample" ) ), 1 );
  vector<int> all_samples;
  if( multi.type( "allSamples" ) == Wt::Json::Type::Array )
  {
    const Wt::Json::Array &all = multi.get( "allSamples" );
    for( const Wt::Json::Value &sample : all )
      all_samples.push_back( static_cast<int>( sample ) );
  }
  BOOST_CHECK( (all_samples == vector<int>{ 1, 2, 4 }) );
}//PeaksInRangeJson


// Some of the French text has apostrophes.
BOOST_AUTO_TEST_CASE( TranslatedTextInJavaScript )
{
  set_test_data_dir();
  Wt::Test::WTestEnvironment env( "", "", Wt::EntryPointType::Application );
  env.setAppRoot( SpecUtils::lexically_normalize_path( SpecUtils::append_path( InterSpec::staticDataDirectory(), ".." ) ) );
  InterSpecApp * const app = new InterSpecApp( env );  // owned by the environment
  Wt::WApplication::UpdateLock lock( app );
  app->setLocale( "fr" );

  const string js = make_unique<TestMap>()->creation_js();
  BOOST_CHECK_MESSAGE( SpecUtils::contains( js, "copyGoogleMapsTxt: 'Copier l\\'URL Google Maps'," ), js );
  BOOST_CHECK_MESSAGE( !SpecUtils::contains( js, "l'URL" ), js );
}//TranslatedTextInJavaScript
