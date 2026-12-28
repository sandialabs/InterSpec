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
#include <string>
#include <vector>
#include <memory>
#include <sstream>
#include <optional>
#include <functional>


//#define BOOST_TEST_DYN_LINK
#define BOOST_TEST_MODULE testPhysicalUnits_suite
//#include <boost/test/unit_test.hpp>
#include <boost/test/included/unit_test.hpp>

#include "SpecUtils/StringAlgo.h"
#include "SpecUtils/DateTime.h"
#include "SpecUtils/Filesystem.h"

#include <Wt/WDate.h>
#include <Wt/WLocale.h>
#include <Wt/WLineEdit.h>
#include <Wt/WApplication.h>
#include <Wt/WContainerWidget.h>
#include <Wt/Test/WTestEnvironment.h>

#include "InterSpec/InterSpec.h"
#include "InterSpec/WidgetUtils.h"
#include "InterSpec/InterSpecApp.h"
#include "InterSpec/MakeDrfCalc.h"
#include "InterSpec/MakeDrfSrcDef.h"
#include "InterSpec/PhysicalUnits.h"
#include "InterSpec/PhysicalUnitsLocalized.h"
#include "InterSpec/ShieldingSelect.h"
#include "InterSpec/NativeFloatSpinBox.h"
#include "InterSpec/DecayDataBaseServer.h"


using namespace std;
using namespace boost::unit_test;

/* Tests reading `SrcLibLineInfo` info from files, and some of what `MakeDrfSrcDef` does with text. */

namespace SetDataDirs
{
// The "InterSpec/data" directory that contains all the cross-sections, reactions, etc
std::string sm_static_data_dir = "";

// The sandia.decay.xml file in InterSpec/data is usually the minimized (~6MB) version of the file
//  without coincidences and stuff - we want to use the full ~30MB version of the file that is in
//  the SandiaDecay repository.
std::string sm_sandia_decay_file = "";

void set_data_dir()
{
  // We only need to initialize things once
  static bool s_have_set = false;
  if( s_have_set )
    return;
  
  s_have_set = true;
  
  int argc = boost::unit_test::framework::master_test_suite().argc;
  char **argv = boost::unit_test::framework::master_test_suite().argv;
  
  std::string datadir, test_file_dir;
  
  for( int i = 1; i < argc; ++i )
  {
    const std::string arg = argv[i];
    if( SpecUtils::istarts_with( arg, "--datadir=" ) )
      datadir = arg.substr( 10 );
    
    if( SpecUtils::istarts_with( arg, "--testfiledir=" ) )
      test_file_dir = arg.substr( 14 );
  }//for( int arg = 1; arg < argc; ++ arg )
  
  SpecUtils::ireplace_all( datadir, "%20", " " );
  SpecUtils::ireplace_all( test_file_dir, "%20", " " );
  
  // Search around a little for the data directory, if it wasnt specified
  if( datadir.empty() )
  {
    for( const auto &d : { "data", "../data", "../../data", "../../../data", "/Users/wcjohns/rad_ana/InterSpec/data" } )
    {
      if( SpecUtils::is_file( SpecUtils::append_path(d, "sandia.reactiongamma.xml") ) )
      {
        datadir = d;
        break;
      }
    }//for( loop over candidate dirs )
  }//if( datadir.empty() )
  
  const std::string sandia_reaction_file = SpecUtils::append_path(datadir, "sandia.reactiongamma.xml");
  BOOST_REQUIRE_MESSAGE( SpecUtils::is_file( sandia_reaction_file ), "sandia.reactiongamma.xml not at '" << sandia_reaction_file << "'" );
  
  // Set the static data directory so we have cross-sections, reactions, and all that
  BOOST_REQUIRE_NO_THROW( InterSpec::setStaticDataDirectory( datadir ) );
  
  // Now find the full-version of sandia.decay.xml
  
  // What we actually want is the InterSpec code base-path - we'll search around a little for it
  const string decay_xml = "external_libs/SandiaDecay/sandia.decay.xml";
  string potential_code_dirs[] = {
    SpecUtils::append_path( test_file_dir, "../../../" ),
    "..", "../..", "../../..", "/Users/wcjohns/rad_ana/InterSpec/"
  };
  
  for( const auto &d : potential_code_dirs )
  {
    const string candidate = SpecUtils::append_path( d, decay_xml );
    if( SpecUtils::is_file(candidate) )
    {
      sm_sandia_decay_file = candidate;
      break;
    }
  }
  
  BOOST_REQUIRE_MESSAGE( !sm_sandia_decay_file.empty() && SpecUtils::is_file(sm_sandia_decay_file),
                        "Error finding the full version of sandia.decay.xml" );
  
  BOOST_REQUIRE_NO_THROW( DecayDataBaseServer::setDecayXmlFile( sm_sandia_decay_file ) );
  
  sm_static_data_dir = datadir;
  
  // Make sure we can actually init the decay database
  const SandiaDecay::SandiaDecayDataBase * const db = DecayDataBaseServer::database();
  BOOST_REQUIRE_MESSAGE( db, "Error initing full SandiaDecayDataBase" );
  const SandiaDecay::Nuclide * const u238 = db->nuclide("U238");
  BOOST_REQUIRE_MESSAGE( u238, "Full SandiaDecayDataBase empty?" );
  
  // Now make sure we have the full database with x-rays and coincidences
  bool has_coincidences = false, has_xray = false;
  
  SandiaDecay::NuclideMixture mixture;
  mixture.addNuclideByActivity( u238, 1.0E-3 * SandiaDecay::curie );
  
  for( const SandiaDecay::NuclideActivityPair &nap : mixture.activity( 20*SandiaDecay::year ) )
  {
    for( const SandiaDecay::Transition *transition : nap.nuclide->decaysToChildren )
    {
      for( const SandiaDecay::RadParticle &particle : transition->products )
      {
        has_xray |= (particle.type == SandiaDecay::ProductType::XrayParticle);
        
        if( particle.type == SandiaDecay::GammaParticle )
          has_coincidences |= !particle.coincidences.empty();
      }//for( const SandiaDecay::RadParticle &particle : transition->products )
    }//for( const SandiaDecay::Transition *transition : nap.nuclide->decaysToChildren )
  }//for( const SandiaDecay::NuclideActivityPair &nap : activities )
  
  BOOST_REQUIRE_MESSAGE( has_coincidences, "U238 decay in SandiaDecay didnt have coincidences" );
  BOOST_REQUIRE_MESSAGE( has_xray, "U238 decay in SandiaDecay didnt have x-rays" );
}//void set_data_dir()

}//namespace


BOOST_AUTO_TEST_CASE( sources_in_lib ) {
  SetDataDirs::set_data_dir();
  
  const SandiaDecay::SandiaDecayDataBase * const db = DecayDataBaseServer::database();
  BOOST_REQUIRE( db );
  
  auto test_line = []( const string src_line, const SrcLibLineInfo &expected ){
    
    stringstream strm(src_line);
    vector<SrcLibLineInfo> info = SrcLibLineInfo::sources_in_lib( strm );
    BOOST_CHECK( info.size() == 1 );
    if( info.size() != 1 )
      return;
    
    const SrcLibLineInfo &src = info.at(0);
    
    BOOST_CHECK_CLOSE_FRACTION( src.m_activity, expected.m_activity, 1.0E-6 );
    BOOST_CHECK_EQUAL( src.m_nuclide, expected.m_nuclide );
    BOOST_CHECK_EQUAL( src.m_activity_date, expected.m_activity_date );
    BOOST_CHECK_EQUAL( src.m_source_name, expected.m_source_name );
    BOOST_CHECK_EQUAL( src.m_comments, expected.m_comments );
    BOOST_CHECK_EQUAL( src.m_line, src_line );
    
    BOOST_CHECK_CLOSE_FRACTION( src.m_activity_uncert, expected.m_activity_uncert, 1.0E-6 );
    BOOST_CHECK_CLOSE_FRACTION( src.m_distance, expected.m_distance, 1.0E-6 );
  };
  
  string src_line = "60Co_12916\xe2\x80\x82+5.03E+03   01-Jan-2024 ActivityUncert=1.0e3, Distance=5cm";
  SrcLibLineInfo expected;
  expected.m_activity = 5.03E+03 * PhysicalUnits::bq;
  expected.m_nuclide = db->nuclide( "Co60" );
  expected.m_activity_date = boost::posix_time::time_from_string( "2024-01-01 00:00:00.000" );
  expected.m_source_name = "60Co_12916";
  expected.m_comments = "ActivityUncert=1.0e3, Distance=5cm";
  expected.m_activity_uncert = 1.0e3 * PhysicalUnits::bq;
  expected.m_distance = 5.0 * PhysicalUnits::cm;
  test_line( src_line, expected );
  
  src_line = "60Co_12916 5.03E+03   01-Jan-2024 ActivityUncert=1.0e3";
  expected.m_distance = -1.0;
  expected.m_comments = "ActivityUncert=1.0e3";
  test_line( src_line, expected );
  
  src_line = "60Co_12916 5.03E+03   01-Jan-2024 Distance=5cm";
  expected.m_distance = 5.0 * PhysicalUnits::cm;
  expected.m_activity_uncert = -1.0;
  expected.m_comments = "Distance=5cm";
  test_line( src_line, expected );
  
  src_line = "60Co_12916 5.03E+03   01-Jan-2024";
  expected.m_distance = -1.0;
  expected.m_activity_uncert = -1.0;
  expected.m_comments = "";
  test_line( src_line, expected );
  
  
  src_line = "22NA_042713  3.600E+05  25-Apr-2020  SomeNote";
  expected.m_activity = 3.600E+05 * PhysicalUnits::bq;
  expected.m_nuclide = db->nuclide( "Na22" );
  expected.m_activity_date = boost::posix_time::time_from_string( "2020-04-25 00:00:00.000" );
  expected.m_source_name = "22NA_042713";
  expected.m_comments = "SomeNote";
  expected.m_activity_uncert = -1.0;
  expected.m_distance = -1.0;
  test_line( src_line, expected );
  
  
  src_line = "54MN_041711  3.511E+05  25-Apr-2020  AStorageLocation, Dist=24 cm, ActivityUncertainty=3.582E+04";
  expected.m_activity = 3.511E+05 * PhysicalUnits::bq;
  expected.m_nuclide = db->nuclide( "Mn54" );
  expected.m_activity_date = boost::posix_time::time_from_string( "2020-04-25 00:00:00.000" );
  expected.m_source_name = "54MN_041711";
  expected.m_comments = "AStorageLocation, Dist=24 cm, ActivityUncertainty=3.582E+04";
  expected.m_activity_uncert = 3.582E+04 * PhysicalUnits::bq;
  expected.m_distance = 24 * PhysicalUnits::cm;
  test_line( src_line, expected );
  
  
  src_line = "22NA_08251  4.107E+04  1-Aug-2019  SomePlace";
  expected.m_activity = 4.107E+04 * PhysicalUnits::bq;
  expected.m_nuclide = db->nuclide( "Na22" );
  expected.m_activity_date = boost::posix_time::time_from_string( "2019-08-01 00:00:00.000" );
  expected.m_source_name = "22NA_08251";
  expected.m_comments = "SomePlace";
  expected.m_activity_uncert = -1.0;
  expected.m_distance = -1.0;
  test_line( src_line, expected );
  
  
  // Test some invalid cases
  {
    stringstream strm("Invalid Line");
    vector<SrcLibLineInfo> info = SrcLibLineInfo::sources_in_lib( strm );
    BOOST_CHECK( info.size() == 0 );
  }
  
  {
    stringstream strm("22NA_08251\xe2\x80+4.107E+04  1-Aug-2019 \n"); //\xe2\x80 is missing \x82
    vector<SrcLibLineInfo> info = SrcLibLineInfo::sources_in_lib( strm );
    BOOST_CHECK( info.size() == 0 );
  }
  
  {
    stringstream strm("22NotANuc_08251  4.107E+04  1-Aug-2019  SomePlace\n");
    vector<SrcLibLineInfo> info = SrcLibLineInfo::sources_in_lib( strm );
    BOOST_CHECK( info.size() == 0 );
  }
  
  // Test multiple lines
  {
    stringstream strm( "   22NA_08251  4.107E+04  1-Aug-2019  SomePlace  \n"
                      "\n"
                      "  \n"
                      "54MN_041711  3.511E+05  25-Apr-2020  AStorageLocation, Dist=24 cm, ActivityUncertainty=3.582E+04\n"
                      "\n"
                      "  60Co_12916 5.03E+03   01-Jan-2024\n"
                      );
    vector<SrcLibLineInfo> info = SrcLibLineInfo::sources_in_lib( strm );
    BOOST_CHECK( info.size() == 3 );
  }
}//BOOST_AUTO_TEST_CASE( sources_in_lib )


// The activity, date and comment fields of a Source.lib line are read as they were meant, or the line is left out
BOOST_AUTO_TEST_CASE( source_lib_fields )
{
  SetDataDirs::set_data_dir();

  const auto read = []( const string &line ) -> vector<SrcLibLineInfo> {
    stringstream strm( line ), candidate_strm( line );
    const vector<SrcLibLineInfo> answer = SrcLibLineInfo::sources_in_lib( strm );
    // A file that has sources is also one the app accepts being dropped on it, or put in the user library
    BOOST_CHECK_MESSAGE( SrcLibLineInfo::is_candidate_src_lib( candidate_strm ) == !answer.empty(),
                         "is_candidate_src_lib does not agree for '" << line << "'" );
    return answer;
  };//read

  const double bq = PhysicalUnits::bq, cm = PhysicalUnits::cm;

  // Activities
  const vector<pair<string,double>> activities{ { "3.7E5", 3.7E5 }, { "+3.7E5", 3.7E5 }, { "370000", 3.7E5 }, { ".5", 0.5 },
    { "3.7E5,", 3.7E5 }, { "10uCi", 3.7E5 }, { "10\xC2\xB5""Ci", 3.7E5 }, { "10uC", 3.7E5 }, { "370kBq", 3.7E5 }, { "3.7E5Bq", 3.7E5 } };
  for( const pair<string,double> &act : activities )
  {
    const vector<SrcLibLineInfo> srcs = read( "137CS_A1  " + act.first + "  25-Aug-2022  lab" );
    BOOST_REQUIRE_MESSAGE( srcs.size() == 1, "An activity of '" << act.first << "' was not read" );
    BOOST_CHECK_CLOSE_FRACTION( srcs[0].m_activity, act.second * bq, 1.0E-9 );
  }

  for( const char * const bad : { "10foo", "3.7E5x", "1,00", "0x10", "inf", "nan", "0", "-3", "abc", "10  uCi" } )
    BOOST_CHECK_MESSAGE( read( string("137CS_A1  ") + bad + "  25-Aug-2022  lab" ).empty(), "Activity '" << bad << "' was read" );

  BOOST_CHECK( read( "_A1  3.7E5  25-Aug-2022  lab" ).empty() );

  // Dates; used to be 1970-Jan-01 if they could not be read
  const vector<pair<string,string>> dates{ { "25-Aug-2022", "2022-08-25" }, { "2022-08-25", "2022-08-25" },
    { "8/25/2022", "2022-08-25" }, { "8/5/2022", "2022-08-05" }, { "8/5/22", "2022-08-05" }, { "8/25/22", "2022-08-25" },
    { "25/8/22", "2022-08-25" }, { "25/8/2022", "2022-08-25" } };
  for( const pair<string,string> &date : dates )
  {
    const vector<SrcLibLineInfo> srcs = read( "137CS_A1  3.7E5  " + date.first + "  lab" );
    BOOST_REQUIRE_MESSAGE( srcs.size() == 1, "A date of '" << date.first << "' was not read" );
    BOOST_CHECK_EQUAL( srcs[0].m_activity_date, boost::posix_time::time_from_string( date.second + " 00:00:00.000" ) );
  }

  for( const char * const bad : { "25.08.2022", "Aug-25-2022", "1-Sept-2021", "garbage" } )
    BOOST_CHECK_MESSAGE( read( string("137CS_A1  3.7E5  ") + bad + "  lab" ).empty(), "Date '" << bad << "' was read" );

  // The distance of the comment
  const vector<pair<string,double>> distances{ { "Distance=50 cm, Thickness=3 mm Al", 50.0 }, { "Dist = 24 cm", 24.0 },
    { "lab, distance=1m 50cm, shelf 2", 150.0 }, { "Distance=25cm 30 min count", 25.0 }, { "Distance=25cm. Red", 25.0 },
    { "Distance=50 cm 5 mm Pb", 50.0 }, { "Distance=1 m 2 in lead", 100.0 }, { "Dist=5 ft 3 in", 160.02 },
    { "Disk source, dia=2.5 cm", -1.0 }, { "active area size=5 mm", -1.0 }, { "Window thickness = 0.25 mm mylar", -1.0 },
    { "lab, Distance=2 meters", 200.0 }, { "Distance=2 metres", 200.0 }, { "Dist=1 meters away", 100.0 }, { "Distance=2 millimeters", -1.0 },
    { "Distance=0.5", -1.0 }, { "Distance=2,5 cm", -1.0 }, { "Distance=", -1.0 }, { "Distance", -1.0 } };
  for( const pair<string,double> &dist : distances )
  {
    const vector<SrcLibLineInfo> srcs = read( "137CS_A1  3.7E5  25-Aug-2022  " + dist.first );
    BOOST_REQUIRE_EQUAL( srcs.size(), 1 );
    const double expected = (dist.second > 0.0) ? dist.second*cm : -1.0;
    BOOST_CHECK_MESSAGE( fabs(srcs[0].m_distance - expected) < 1.0E-6*cm, "The distance of '" << dist.first << "' is "
                         << srcs[0].m_distance/cm << " cm" );
  }

  // The uncertainty of the comment
  const vector<pair<string,double>> uncertainties{ { "ActivityUncertainty=3%", 0.03*3.7E5 }, { "ActUncert: 3.5 %, red", 0.035*3.7E5 },
    { "ActUncertainty=0.5uCi", 0.5*3.7E4 }, { "ActivityUncert=1.5E+03, Dist=5 cm", 1.5E3 }, { "ActUncert=1500 on shelf", 1.5E3 },
    { "ActUncert=foo", -1.0 }, { "Uncert=5", -1.0 }, { "ActUncert=0.5 uCi, red", 0.5*3.7E4 }, { "ActUncert=0.5 micro-curies", 0.5*3.7E4 },
    { "ActUncert=1.5 kBq C building", 1.5E3 } };
  for( const pair<string,double> &uncert : uncertainties )
  {
    const vector<SrcLibLineInfo> srcs = read( "137CS_A1  3.7E5  25-Aug-2022  " + uncert.first );
    BOOST_REQUIRE_EQUAL( srcs.size(), 1 );
    const double expected = (uncert.second > 0.0) ? uncert.second*bq : -1.0;
    BOOST_CHECK_MESSAGE( fabs(srcs[0].m_activity_uncert - expected) < 1.0E-6*fabs(expected), "The uncertainty of '" << uncert.first
                         << "' is " << srcs[0].m_activity_uncert/bq << " Bq" );
  }

  // A word after the uncertainty is not its unit
  for( const char * const word : { "Cu backing", "Custom made", "C building", "Cubicle 3", "Circle drive", "Becky", "g Cu", "GC lab", "- Cu foil", "Bq", "" } )
  {
    const vector<SrcLibLineInfo> srcs = read( string("22NA_01551910  5.107E+04  25-Aug-2022  ActivityUncertainty=5.107E+03 ") + word );
    BOOST_REQUIRE_EQUAL( srcs.size(), 1 );
    BOOST_CHECK_MESSAGE( fabs(srcs[0].m_activity_uncert - 5107.0*bq) < 1.0E-6*bq, "An uncertainty with '" << word << "' after it is "
                         << srcs[0].m_activity_uncert/bq << " Bq" );
  }

  // En-spaces between the fields
  BOOST_CHECK_EQUAL( read( "137CS_A1\xE2\x80\x82""3.7E5\xE2\x80\x82""25-Aug-2022\xE2\x80\x82lab" ).size(), 1 );
}//BOOST_AUTO_TEST_CASE( source_lib_fields )


// The dates of a Source.lib: month first, if both orders are possible, however the year is written; and with a two-digit year
BOOST_AUTO_TEST_CASE( source_lib_dates )
{
  SetDataDirs::set_data_dir();

  const auto date_of = []( const string &text ) -> string {
    stringstream strm( "137CS_A1  3.7E5  " + text + "  lab" );
    const vector<SrcLibLineInfo> srcs = SrcLibLineInfo::sources_in_lib( strm );
    return srcs.empty() ? string("left out") : boost::posix_time::to_iso_extended_string( srcs[0].m_activity_date );
  };//date_of

  const vector<pair<string,string>> dates{ { "27-Apr-2017", "2017-04-27" }, { "1-Aug-2019", "2019-08-01" }, { "01-JAN-2024", "2024-01-01" }, { "20220825", "2022-08-25" },
    { "2022/08/25", "2022-08-25" }, { "2022-08-25", "2022-08-25" }, { "Aug.25.2022", "2022-08-25" }, { "25-Aug-2022,", "2022-08-25" },
    { "8/5/2022", "2022-08-05" }, { "08/05/2022", "2022-08-05" }, { "25/8/2022", "2022-08-25" }, { "8/5/22", "2022-08-05" }, { "08/05/22", "2022-08-05" },
    { "8/25/22", "2022-08-25" }, { "25/8/22", "2022-08-25" }, { "8/5/99", "1999-08-05" }, { "8/5/68", "2068-08-05" }, { "8/5/69", "1969-08-05" },
    { "8/5/22,", "2022-08-05" },
    // Not read so far
    { "08-25-2022", "2022-08-25" }, { "8-5-2022", "2022-08-05" }, { "08-05-2022", "2022-08-05" }, { "25-08-2022", "2022-08-25" },
    { "25-Aug-22", "2022-08-25" }, { "5-AUG-22", "2022-08-05" }, { "5-Aug-99", "1999-08-05" }, { "25-Aug-22,", "2022-08-25" } };
  for( const pair<string,string> &date : dates )
    BOOST_CHECK_MESSAGE( date_of( date.first ) == (date.second + "T00:00:00"), "'" << date.first << "' is " << date_of( date.first ) << ", and not " << date.second );

  // A line with a date that does not exist, or is not known, is left out
  for( const char * const bad : { "13/13/22", "2/30/22", "2/30/2022", "13-13-2022", "02-30-2022", "31-Apr-22", "30-Feb-2022", "0/0/22", "8/2022", "Aug-2022", "25-Foo-22",
                                  "25.08.2022", "garbage", "8/5", "8-5" } )
    BOOST_CHECK_MESSAGE( date_of( bad ) == "left out", "'" << bad << "' was read as " << date_of( bad ) );
}//BOOST_AUTO_TEST_CASE( source_lib_dates )


// The order of the day and month in a Source.lib must not change how SpecUtils reads the dates of spectrum files: with a two-digit year, and no
//  time (or one like "5.06"), these have the day first
BOOST_AUTO_TEST_CASE( spectrum_file_dates_are_as_before )
{
  const auto iso = []( const string &text ) -> string {
    const SpecUtils::time_point_t t = SpecUtils::time_from_string( text );
    return SpecUtils::is_special( t ) ? string("none") : SpecUtils::to_extended_iso_string( t );
  };//iso

  const vector<pair<string,string>> unchanged{ { "8/5/22 5:06", "2022-08-05T05:06:00" }, { "8/5/2022", "2022-08-05T00:00:00" }, { "25/8/22", "2022-08-25T00:00:00" },
    { "22/03/99 5.06", "1999-03-22T05:06:00" }, { "25-Aug-2022", "2022-08-25T00:00:00" } };
  for( const pair<string,string> &date : unchanged )
    BOOST_CHECK_EQUAL( iso( date.first ), date.second );

  const vector<pair<string,string>> day_first{ { "8/5/22", "2022-05-08T00:00:00" }, { "8/25/22", "none" }, { "8/5/22 5.06", "2022-05-08T05:06:00" }, { "03/22/99 5.06", "none" } };
  for( const pair<string,string> &date : day_first )
    BOOST_CHECK_EQUAL( iso( date.first ), date.second );
}//BOOST_AUTO_TEST_CASE( spectrum_file_dates_are_as_before )


// A line that is commented out is not a source, whether or not there is a space after the "#"
BOOST_AUTO_TEST_CASE( commented_out_sources )
{
  SetDataDirs::set_data_dir();

  stringstream strm( "#137CS_A1  3.7E5  25-Aug-2022  sent back\n"
                     "# 137CS_A2  3.7E5  25-Aug-2022\n"
                     "  #60CO_B1  3.7E5  25-Aug-2022\n"
                     "##152EU_C1  3.7E5  25-Aug-2022\n"
                     "//137CS_A5  3.7E5  25-Aug-2022\n"
                     ";137CS_A6  3.7E5  25-Aug-2022\n"
                     "!137CS_A7  3.7E5  25-Aug-2022\n"
                     "137CS_A3  3.7E5  25-Aug-2022  #2 of the set\n"
                     "137CS_#4  3.7E5  25-Aug-2022\n" );
  const vector<SrcLibLineInfo> srcs = SrcLibLineInfo::sources_in_lib( strm );
  string names;
  for( const SrcLibLineInfo &src : srcs )
    names += (names.empty() ? "" : " ") + src.m_source_name;
  BOOST_CHECK_EQUAL( names, "137CS_A3 137CS_#4" );

  // A file is also a source library if its first source is commented out
  strm.clear();
  strm.seekg( 0 );
  BOOST_CHECK( !SrcLibLineInfo::is_candidate_src_lib( strm ) );  //only the first five lines are looked at
  stringstream few_comments( "//137CS_A1  3.7E5  25-Aug-2022\n137CS_A2  3.7E5  25-Aug-2022\n" );
  BOOST_CHECK( SrcLibLineInfo::is_candidate_src_lib( few_comments ) );
}//BOOST_AUTO_TEST_CASE( commented_out_sources )


// Metastable sources, also with the "m" after the element, as GADRAS writes it
BOOST_AUTO_TEST_CASE( metastable_sources )
{
  SetDataDirs::set_data_dir();

  stringstream strm( "166Hom_A1  3.7E5  25-Aug-2022\n166HOM_A2  3.7E5  25-Aug-2022\n166mHo_A3  3.7E5  25-Aug-2022\nHo166m_A4  3.7E5  25-Aug-2022\n" );
  const vector<SrcLibLineInfo> srcs = SrcLibLineInfo::sources_in_lib( strm );
  BOOST_CHECK_EQUAL( srcs.size(), 4 );
  for( const SrcLibLineInfo &src : srcs )
    BOOST_CHECK_EQUAL( src.m_nuclide->symbol, "Ho166m" );
}//BOOST_AUTO_TEST_CASE( metastable_sources )


// The source of a library a spectrum title names is the one with that name, not one whose name is the start of it
BOOST_AUTO_TEST_CASE( source_named_in_title )
{
  SetDataDirs::set_data_dir();

  stringstream strm( "137CS_A1  1.0E5  01-Jan-2020\n"
                     "137CS_A12  9.0E5  02-Feb-2021\n"
                     "137CS_A12-B  5.0E5  02-Feb-2021\n" );
  const vector<SrcLibLineInfo> srcs = SrcLibLineInfo::sources_in_lib( strm );
  BOOST_REQUIRE_EQUAL( srcs.size(), 3 );

  const vector<pair<string,const SrcLibLineInfo *>> expected{ { "137CS_A1", &srcs[0] }, { "137cs_a12", &srcs[1] },
    { "137CS_A12,", &srcs[1] }, { "137CS_A12@25cm", &srcs[1] }, { "137Cs_A1_50cm", &srcs[0] }, { "137CS_A12-B", &srcs[2] },
    { "137Cs,10uCi", nullptr }, { "137CS_A123", nullptr }, { "137CS_A", nullptr }, { "", nullptr } };
  for( const pair<string,const SrcLibLineInfo *> &name : expected )
  {
    const SrcLibLineInfo * const src = SrcLibLineInfo::source_named_in( srcs, name.first );
    BOOST_CHECK_MESSAGE( src == name.second, "'" << name.first << "' gave " << (src ? src->m_source_name : string("no source")) );
  }
}//BOOST_AUTO_TEST_CASE( source_named_in_title )


namespace
{
/** A headless InterSpec session, for the tests of widgets. */
class SessionFixture
{
public:
  std::unique_ptr<Wt::Test::WTestEnvironment> m_env;
  InterSpecApp *m_app = nullptr;
  std::unique_ptr<Wt::WApplication::UpdateLock> m_lock;

  SessionFixture()
  {
    SetDataDirs::set_data_dir();
    const string app_root = SpecUtils::append_path( InterSpec::staticDataDirectory(), ".." );

    m_env.reset( new Wt::Test::WTestEnvironment( "", "", Wt::EntryPointType::Application ) );
    m_env->setAppRoot( SpecUtils::lexically_normalize_path( app_root ) );
    m_app = new InterSpecApp( *m_env );
    m_lock.reset( new Wt::WApplication::UpdateLock( m_app ) );
    BOOST_REQUIRE( m_app->viewer() );
  }

  ~SessionFixture()
  {
    // `m_app` is owned by the environment
    m_lock.reset();
    m_env.reset();
    m_app = nullptr;
  }
};//class SessionFixture


class TestSrcDef : public MakeDrfSrcDef
{
public:
  using MakeDrfSrcDef::MakeDrfSrcDef;
  void userChangedInput(){ handleUserInput(); }
};//class TestSrcDef
}//namespace


// Text about the source that could not be read is a warning, until the user changes something
BOOST_AUTO_TEST_CASE( unread_text_warning )
{
  SessionFixture session;
  session.m_app->viewer()->useMessageResourceBundle( "MakeDrf" );

  const SandiaDecay::Nuclide * const cs137 = DecayDataBaseServer::database()->nuclide( "Cs137" );
  TestSrcDef * const src = session.m_app->root()->addNew<TestSrcDef>( cs137, boost::posix_time::ptime() );
  src->setDistance( 25.0*PhysicalUnits::cm );
  src->setActivity( 10.0*PhysicalUnits::microCi );
  BOOST_CHECK( src->validate().empty() );

  src->setUnreadText( { "100 foo" } );
  const vector<MakeDrfSrcDef::InputProblem> problems = src->validate();
  BOOST_REQUIRE_EQUAL( problems.size(), 1 );
  BOOST_CHECK( !problems[0].blocking );
  BOOST_CHECK( SpecUtils::icontains( problems[0].message.toUTF8(), "100 foo" ) );

  src->userChangedInput();
  BOOST_CHECK( src->validate().empty() );
}//BOOST_AUTO_TEST_CASE( unread_text_warning )


// A generic shielding with only one of its two values is not the same as no shielding, so the source can not be used
BOOST_AUTO_TEST_CASE( half_entered_generic_shielding )
{
  SessionFixture session;
  session.m_app->viewer()->useMessageResourceBundle( "MakeDrf" );

  const SandiaDecay::Nuclide * const cs137 = DecayDataBaseServer::database()->nuclide( "Cs137" );
  TestSrcDef * const src = session.m_app->root()->addNew<TestSrcDef>( cs137, boost::posix_time::ptime() );
  src->setDistance( 25.0*PhysicalUnits::cm );
  src->setActivity( 10.0*PhysicalUnits::microCi );
  src->setShielding( 26.0, 10.0*PhysicalUnits::g/PhysicalUnits::cm2 );
  ShieldingSelect * const shielding = src->shielding();
  BOOST_REQUIRE( shielding && shielding->isGenericMaterial() );
  NativeFloatSpinBox * const an_edit = shielding->atomicNumberEdit(), * const ad_edit = shielding->arealDensityEdit();

  const auto check = [&]( const string &an, const string &ad, const Wt::WFormWidget * const wrong ){
    BOOST_TEST_CONTEXT( "Atomic number '" << an << "', areal density '" << ad << "'" )
    {
      an_edit->setText( an );
      ad_edit->setText( ad );
      const vector<MakeDrfSrcDef::InputProblem> problems = src->validate();
      BOOST_REQUIRE_EQUAL( problems.size(), (wrong ? 1 : 0) );
      BOOST_CHECK( !wrong || (problems[0].blocking && (problems[0].field == wrong)) );
    }
  };//check
  check( "26", "10", nullptr );
  check( "", "10", an_edit );
  check( "26", "", ad_edit );
  check( "26", "0", nullptr );
  check( "", "", nullptr );
}//BOOST_AUTO_TEST_CASE( half_entered_generic_shielding )


// The inputs of the distance, and of its uncertainty, take a number without a unit to be in cm, as they mark it as valid
BOOST_AUTO_TEST_CASE( distance_without_unit )
{
  SessionFixture session;
  session.m_app->viewer()->useMessageResourceBundle( "MakeDrf" );

  const SandiaDecay::Nuclide * const cs137 = DecayDataBaseServer::database()->nuclide( "Cs137" );
  TestSrcDef * const src = session.m_app->root()->addNew<TestSrcDef>( cs137, boost::posix_time::ptime() );
  src->setDistance( 25.0*PhysicalUnits::cm );
  src->setDistanceUncertainty( 1.0*PhysicalUnits::cm );
  src->setActivity( 10.0*PhysicalUnits::microCi );
  BOOST_CHECK( src->validate().empty() );

  const string dist_txt = PhysicalUnits::printToBestLengthUnits( 25.0*PhysicalUnits::cm );
  const string uncert_txt = PhysicalUnits::printToBestLengthUnits( 1.0*PhysicalUnits::cm );
  Wt::WLineEdit *dist_edit = nullptr, *uncert_edit = nullptr;
  std::function<void(Wt::WWidget *)> find_edits = [&]( Wt::WWidget *parent ){
    for( Wt::WWidget * const child : parent->children() )
    {
      Wt::WLineEdit * const edit = dynamic_cast<Wt::WLineEdit *>( child );
      if( edit && (edit->text().toUTF8() == dist_txt) )
        dist_edit = edit;
      else if( edit && (edit->text().toUTF8() == uncert_txt) )
        uncert_edit = edit;
      find_edits( child );
    }
  };//find_edits
  find_edits( src );
  BOOST_REQUIRE( dist_edit && uncert_edit );

  dist_edit->setText( "50" );
  BOOST_CHECK( dist_edit->validate() == Wt::ValidationState::Valid );
  dist_edit->changed().emit();
  BOOST_CHECK_EQUAL( src->validate().size(), 0 );
  double distance = 0.0;
  BOOST_CHECK_NO_THROW( distance = src->distance() );
  BOOST_CHECK_CLOSE( distance, 50.0*PhysicalUnits::cm, 1.0E-6 );

  uncert_edit->setText( "0.5" );
  BOOST_CHECK( uncert_edit->validate() == Wt::ValidationState::Valid );
  uncert_edit->changed().emit();
  BOOST_CHECK_EQUAL( src->validate().size(), 0 );
  BOOST_CHECK_CLOSE( src->distanceUncertainty(), 0.5*PhysicalUnits::cm, 1.0E-6 );
}//BOOST_AUTO_TEST_CASE( distance_without_unit )


namespace
{
/** The browser's language, the one InterSpec is set to (blank if not set), and if either of them has decimal commas. */
struct CommaLocale
{
  const char *browser;
  const char *app;
  bool decimal_comma;
};//struct CommaLocale

const CommaLocale sm_comma_locales[] = { { "en-US", "", false }, { "en", "", false }, { "ja", "", false }, { "en-US", "ja", false }, { "de-DE", "", true },
  { "de", "en", true }, { "fr-FR", "", true }, { "pt-BR", "", true }, { "ru", "", true }, { "en-US", "fr", true } };

/** Starts a session like for a user with this browser. */
class LocaleSession
{
public:
  std::unique_ptr<Wt::Test::WTestEnvironment> m_env;
  InterSpecApp *m_app = nullptr;
  std::unique_ptr<Wt::WApplication::UpdateLock> m_lock;

  explicit LocaleSession( const CommaLocale &locale )
  {
    SetDataDirs::set_data_dir();
    m_env.reset( new Wt::Test::WTestEnvironment( "", "", Wt::EntryPointType::Application ) );
    m_env->setAppRoot( SpecUtils::lexically_normalize_path( SpecUtils::append_path( InterSpec::staticDataDirectory(), ".." ) ) );
    m_env->setLocale( Wt::WLocale( locale.browser ) );
    m_app = new InterSpecApp( *m_env );
    m_lock.reset( new Wt::WApplication::UpdateLock( m_app ) );
    BOOST_REQUIRE( m_app->viewer() );
    if( locale.app[0] )
      m_app->setLocale( Wt::WLocale( locale.app ) );  //what `InterSpec::changeLocale` does
    m_app->viewer()->useMessageResourceBundle( "MakeDrf" );
  }

  ~LocaleSession()
  {
    m_lock.reset();
    m_env.reset();
  }
};//class LocaleSession

/** The first text input in the widget that has the text. */
Wt::WLineEdit *edit_with_text( Wt::WWidget * const parent, const string &text )
{
  for( Wt::WWidget * const child : parent->children() )
  {
    Wt::WLineEdit * const edit = dynamic_cast<Wt::WLineEdit *>( child );
    if( edit && (edit->text().toUTF8() == text) )
      return edit;
    if( Wt::WLineEdit * const answer = edit_with_text( child, text ) )
      return answer;
  }
  return nullptr;
}//edit_with_text(...)
}//namespace


// "1,500 cm" may be typed for 1500 cm, unless the user may mean 1.5 cm by it; what the browser marks as valid is what is used
BOOST_AUTO_TEST_CASE( typed_thousands_separator )
{
  for( const CommaLocale &locale : sm_comma_locales )
  {
    BOOST_TEST_CONTEXT( "Browser in " << locale.browser << ", InterSpec in '" << locale.app << "'" )
    {
      LocaleSession session( locale );
      const SandiaDecay::Nuclide * const cs137 = DecayDataBaseServer::database()->nuclide( "Cs137" );
      TestSrcDef * const src = session.m_app->root()->addNew<TestSrcDef>( cs137, boost::posix_time::ptime() );
      src->setDistance( 25.0*PhysicalUnits::cm );
      Wt::WLineEdit * const edit = edit_with_text( src, PhysicalUnits::printToBestLengthUnits( 25.0*PhysicalUnits::cm ) );
      BOOST_REQUIRE( edit );

      const auto enter = [src,edit]( const string &text ) -> double {
        edit->setText( text );
        const bool is_valid = (edit->validate() == Wt::ValidationState::Valid);
        edit->changed().emit();
        double distance = -1.0;
        try{ distance = src->distance() / PhysicalUnits::cm; }catch( std::exception & ){}
        BOOST_CHECK_MESSAGE( is_valid == (distance >= 0.0), "'" << text << "' is marked as " << (is_valid ? "valid" : "invalid")
                             << ", but gives " << distance << " cm" );
        return distance;
      };//enter

      BOOST_CHECK_CLOSE( enter( "1500 cm" ), 1500.0, 1.0E-6 );
      BOOST_CHECK_CLOSE( enter( "1.5 cm" ), 1.5, 1.0E-6 );
      BOOST_CHECK_CLOSE( enter( "1,500 cm" ), (locale.decimal_comma ? -1.0 : 1500.0), 1.0E-6 );
      BOOST_CHECK_CLOSE( enter( "1,500" ), (locale.decimal_comma ? -1.0 : 1500.0), 1.0E-6 );  //without a unit it is in cm
      BOOST_CHECK_CLOSE( enter( "12,500.5 cm" ), (locale.decimal_comma ? -1.0 : 12500.5), 1.0E-6 );
      for( const char * const bad : { "1,5 cm", "1,50 cm", "0,500 cm", "1,5000 cm", "1.500,5 cm", "1,5" } )
        BOOST_CHECK_EQUAL( enter( bad ), -1.0 );
    }
  }//for( loop over locales )
}//BOOST_AUTO_TEST_CASE( typed_thousands_separator )


// If a typed comma may separate thousands, depends on the languages, and regions, of the browser and of InterSpec
BOOST_AUTO_TEST_CASE( comma_by_locale )
{
  BOOST_CHECK( PhysicalUnitsLocalized::typedCommaMayBeThousands() );  //there is no session

  LocaleSession session( { "en-US", "", false } );
  const auto may_be_thousands = [&session]( const char * const browser, const char * const app ) -> bool {
    session.m_env->setLocale( Wt::WLocale( browser ) );
    session.m_app->setLocale( Wt::WLocale( app ) );
    const bool answer = PhysicalUnitsLocalized::typedCommaMayBeThousands();
    BOOST_CHECK_EQUAL( PhysicalUnitsLocalized::removeTypedThousandsCommas( "1,500 cm" ), answer ? "1500 cm" : "1,500 cm" );
    return answer;
  };

  for( const char * const locale : { "en", "en-US", "en_GB", "EN-us", "en-CA", "en-IN", "en-CH", "ja", "ja-JP", "zh", "zh-Hant-TW", "zh-CN", "ko-KR", "hi-IN", "bn",
                                     "es-MX", "es-US", "es-419", "de-CH", "de-LI", "it-CH" } )
    BOOST_CHECK_MESSAGE( may_be_thousands( locale, "" ) && may_be_thousands( locale, "en" ), "Not for " << locale );
  for( const char * const locale : { "de", "de-DE", "de-AT", "de-DE-1996", "fr", "fr-FR", "fr-CA", "fr-CH", "es", "es-ES", "es-AR", "it", "nl-NL", "pt", "pt-BR", "ru", "uk", "hu",
                                     "id", "pl", "sv-SE", "tr", "en-DE", "en-150", "en-ZA", "ar", "ar-EG", "xx", "" } )
    BOOST_CHECK_MESSAGE( !may_be_thousands( locale, "" ) && (!locale[0] || !may_be_thousands( locale, "en" )), "For " << locale );
  BOOST_CHECK( may_be_thousands( "", "en" ) );
  for( const char * const language : { "ar", "es", "fr", "hu", "id", "pt", "ru" } )
    BOOST_CHECK_MESSAGE( !may_be_thousands( "en-US", language ), "For InterSpec in " << language );
}//BOOST_AUTO_TEST_CASE( comma_by_locale )


namespace
{
/** Makes what the language menu does accessible. */
struct LanguageMenu : public InterSpec
{
  using InterSpec::changeLocale;
};//struct LanguageMenu
}//namespace


// If the language is changed, "1,500 cm" may mean 1.5 cm from then on, also in the inputs there are already
BOOST_AUTO_TEST_CASE( comma_after_language_change )
{
  for( const char * const first_language : { "", "fr" } )
  {
    BOOST_TEST_CONTEXT( "First in '" << first_language << "'" )
    {
      LocaleSession session( { "en-US", first_language, false } );
      const SandiaDecay::Nuclide * const cs137 = DecayDataBaseServer::database()->nuclide( "Cs137" );
      TestSrcDef * const src = session.m_app->root()->addNew<TestSrcDef>( cs137, boost::posix_time::ptime() );
      src->setDistance( 25.0*PhysicalUnits::cm );
      Wt::WLineEdit * const edit = edit_with_text( src, PhysicalUnits::printToBestLengthUnits( 25.0*PhysicalUnits::cm ) );
      BOOST_REQUIRE( edit );

      const auto check = [&session,src,edit]( const string &language, const double expected ){
        BOOST_TEST_CONTEXT( "InterSpec in '" << language << "'" )
        {
          edit->setText( "1,500 cm" );
          BOOST_CHECK( (edit->validate() == Wt::ValidationState::Valid) == (expected > 0.0) );
          edit->changed().emit();
          double distance = -1.0;
          try{ distance = src->distance() / PhysicalUnits::cm; }catch( std::exception & ){}
          BOOST_CHECK_CLOSE( distance, expected, 1.0E-6 );
          // What the function in the browser, that removes the commas before the text is checked and sent, looks at
          BOOST_CHECK_EQUAL( session.m_app->htmlAttribute( "data-commas-separate-thousands" ).toUTF8(), (expected > 0.0) ? "true" : "false" );
          BOOST_CHECK( edit->javaScriptMember( "wtEncodeValue" ).find( "data-commas-separate-thousands" ) != string::npos );
        }
      };//check

      check( first_language, (first_language[0] ? -1.0 : 1500.0) );
      for( const string language : { "fr", "en", "de", "" } )  //there is no translation to German, so it stays in the previous language
      {
        (session.m_app->viewer()->*(&LanguageMenu::changeLocale))( language );
        check( language, ((language == "fr") ? -1.0 : 1500.0) );
      }
    }
  }//for( loop over first language )
}//BOOST_AUTO_TEST_CASE( comma_after_language_change )


// What is in a file is read the same for everybody: a title with "1,500 uCi" is not written by the user of the browser
BOOST_AUTO_TEST_CASE( thousands_separator_in_files )
{
  for( const CommaLocale &locale : { CommaLocale{ "en-US", "", false }, CommaLocale{ "de-DE", "", true }, CommaLocale{ "en-US", "fr", true } } )
  {
    BOOST_TEST_CONTEXT( "Browser in " << locale.browser << ", InterSpec in '" << locale.app << "'" )
    {
      LocaleSession session( locale );
      const SandiaDecay::Nuclide * const cs137 = DecayDataBaseServer::database()->nuclide( "Cs137" );
      const std::optional<MakeDrfCalc::TitleSource> src = MakeDrfCalc::sourceFromTitle( "137Cs, 1,500 uCi, Distance=1,000 cm", cs137, true );
      BOOST_REQUIRE( src );
      BOOST_CHECK_CLOSE( src->spec.activity, 1500.0*PhysicalUnits::microCi, 1.0E-6 );
      BOOST_CHECK_CLOSE( src->spec.distance, 1000.0*PhysicalUnits::cm, 1.0E-6 );
      BOOST_CHECK( src->unread.empty() );

      for( const pair<string,double> &act : { make_pair( string("370,000"), 3.7E5 ), make_pair( string("1,000.5"), 1000.5 ), make_pair( string("1,500uCi"), 1500.0*3.7E4 ) } )
      {
        stringstream lib( "137CS_A1  " + act.first + "  25-Aug-2022  lab" );
        const vector<SrcLibLineInfo> sources = SrcLibLineInfo::sources_in_lib( lib );
        BOOST_REQUIRE_MESSAGE( sources.size() == 1, "An activity of '" << act.first << "' was not read" );
        BOOST_CHECK_CLOSE( sources[0].m_activity, act.second*PhysicalUnits::bq, 1.0E-6 );
      }
    }
  }//for( loop over locales )
}//BOOST_AUTO_TEST_CASE( thousands_separator_in_files )


// Other commas in the activity of a Source.lib file are still not read
BOOST_AUTO_TEST_CASE( other_commas_in_source_lib )
{
  SetDataDirs::set_data_dir();
  for( const char * const bad : { "3,7E5", "2,5uCi", "0,500", "1,5000", "1,500,5", "1.500,5" } )
  {
    stringstream lib( string("137CS_A1  ") + bad + "  25-Aug-2022  lab" );
    BOOST_CHECK_MESSAGE( SrcLibLineInfo::sources_in_lib( lib ).empty(), "Activity '" << bad << "' was read" );
  }

  stringstream lib( "137CS_A1  3.7E5,  25-Aug-2022  lab" );  //this comma is after the number
  BOOST_CHECK_EQUAL( SrcLibLineInfo::sources_in_lib( lib ).size(), 1 );
}//BOOST_AUTO_TEST_CASE( other_commas_in_source_lib )


// The date parsing the source widget uses to accept loosely typed dates (WidgetUtils::parseLenientDate)
BOOST_AUTO_TEST_CASE( lenient_date_parse )
{
  using WidgetUtils::DateParse;

  auto check = []( const string &txt, const string &format, const DateParse expected,
                   const int y = 0, const int m = 0, const int d = 0 ){
    Wt::WDate date;
    const DateParse result = WidgetUtils::parseLenientDate( txt, format, date );
    BOOST_CHECK_MESSAGE( result == expected, "'" << txt << "' (format '" << format << "') gave "
                         << static_cast<int>(result) << ", expected " << static_cast<int>(expected) );
    if( (expected == DateParse::Valid) && (result == DateParse::Valid) )
    {
      BOOST_CHECK_MESSAGE( date == Wt::WDate(y, m, d), "'" << txt << "' parsed to "
                           << date.year() << "-" << date.month() << "-" << date.day() );
    }
  };//check

  const string iso = "yyyy-MM-dd";

  // Year first, with whatever separators and digit counts people type
  check( "2019-01-05", iso, DateParse::Valid, 2019, 1, 5 );
  check( "2019-1-5", iso, DateParse::Valid, 2019, 1, 5 );
  check( "2019-1-15", iso, DateParse::Valid, 2019, 1, 15 );
  check( "2019/01/5", iso, DateParse::Valid, 2019, 1, 5 );
  check( "2019.1.5", iso, DateParse::Valid, 2019, 1, 5 );
  check( "2019 1 5", iso, DateParse::Valid, 2019, 1, 5 );
  check( "  2019-01-05  ", iso, DateParse::Valid, 2019, 1, 5 );
  check( "20190105", iso, DateParse::Valid, 2019, 1, 5 );
  check( "2019-01-05T13:24:00", iso, DateParse::Valid, 2019, 1, 5 );
  check( "2019-01-05 13:24", iso, DateParse::Valid, 2019, 1, 5 );

  // Month names, in any order
  check( "5 Jan 2019", iso, DateParse::Valid, 2019, 1, 5 );
  check( "05-Jan-2019", iso, DateParse::Valid, 2019, 1, 5 );
  check( "Jan 5, 2019", iso, DateParse::Valid, 2019, 1, 5 );
  check( "January 5th, 2019", iso, DateParse::Valid, 2019, 1, 5 );
  check( "2019-Jan-05", iso, DateParse::Valid, 2019, 1, 5 );
  check( "05-JANUARY-2019", iso, DateParse::Valid, 2019, 1, 5 );
  check( "25-Aug-2022", iso, DateParse::Valid, 2022, 8, 25 );
  check( "5 Sept 2019", iso, DateParse::Valid, 2019, 9, 5 );

  // Day and month order unknowable, or a 2-digit year: never guessed
  check( "1/5/2019", iso, DateParse::Ambiguous );
  check( "13/5/2019", iso, DateParse::Ambiguous );
  check( "1/5/19", iso, DateParse::Ambiguous );
  check( "5 Jan 19", iso, DateParse::Ambiguous );

  // ...unless the field says which order it uses
  check( "1/5/2019", "MM/dd/yyyy", DateParse::Valid, 2019, 1, 5 );
  check( "01/05/2019", "MM/dd/yyyy", DateParse::Valid, 2019, 1, 5 );
  check( "1/5/2019", "dd.MM.yyyy", DateParse::Valid, 2019, 5, 1 );
  check( "2019-1-5", "MM/dd/yyyy", DateParse::Valid, 2019, 1, 5 );

  // Not dates
  check( "", iso, DateParse::Empty );
  check( "   ", iso, DateParse::Empty );
  check( "2019-13-40", iso, DateParse::Invalid );
  check( "2019-02-30", iso, DateParse::Invalid );
  check( "2019-02-29", iso, DateParse::Invalid );
  check( "2020-02-29", iso, DateParse::Valid, 2020, 2, 29 );
  check( "abc", iso, DateParse::Invalid );
  check( "2019-01", iso, DateParse::Invalid );
  check( "5 Foo 2019", iso, DateParse::Invalid );
  check( "12/13/2019", "MM/dd/yyyy", DateParse::Valid, 2019, 12, 13 );
  check( "13/12/2019", "MM/dd/yyyy", DateParse::Invalid );
}//BOOST_AUTO_TEST_CASE( lenient_date_parse )
