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

#include <string>
#include <vector>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <utility>

#include <Wt/Utils.h>

//#define BOOST_TEST_DYN_LINK
#define BOOST_TEST_MODULE AppUtils_suite
//#include <boost/test/unit_test.hpp>
#include <boost/test/included/unit_test.hpp>


#include "SpecUtils/DateTime.h"
#include "SpecUtils/Filesystem.h"

#include "InterSpec/AppUtils.h"



using namespace std;
using namespace boost::unit_test;


BOOST_AUTO_TEST_CASE( SplitUri )
{
  string url;
  string host, path, query_str, fragment;

  url = "interspec://decay/chain?nuclide=U238&activity=3uCi&initialage=20y&timespan=22y&actunits=ci";
  BOOST_REQUIRE_NO_THROW( AppUtils::split_uri( url, host, path, query_str, fragment ) );
  BOOST_CHECK( host == "decay" );
  BOOST_CHECK( path == "chain" );
  BOOST_CHECK( query_str == "nuclide=U238&activity=3uCi&initialage=20y&timespan=22y&actunits=ci" );
  BOOST_CHECK( fragment == "" );
  
  url = "interspec://decay/chart?nuc=Ba133&act=3uCi&nuc=Cs137&act=2uci&actunits=ci&timespan=20y#somefragment";
  BOOST_REQUIRE_NO_THROW( AppUtils::split_uri( url, host, path, query_str, fragment ) );
  BOOST_CHECK( host == "decay" );
  BOOST_CHECK( path == "chart" );
  BOOST_CHECK( query_str == "nuc=Ba133&act=3uCi&nuc=Cs137&act=2uci&actunits=ci&timespan=20y" );
  BOOST_CHECK( fragment == "somefragment" );


  url = "RADDATA://G0/000/NCF60UV/PGV2ER2*TFY1GQIN%ZQLOQMTVN4S0ZV6QDIQDJ$D...";
  BOOST_REQUIRE_NO_THROW( AppUtils::split_uri( url, host, path, query_str, fragment ) );
  BOOST_CHECK( host == "G0" );
  BOOST_CHECK( path == "000/NCF60UV/PGV2ER2*TFY1GQIN%ZQLOQMTVN4S0ZV6QDIQDJ$D..." );
  BOOST_CHECK( query_str == "" );
  BOOST_CHECK( fragment == "" );

  url = "RADDATA://G0/000/NCF60UV/#";
  BOOST_REQUIRE_NO_THROW( AppUtils::split_uri( url, host, path, query_str, fragment ) );
  BOOST_CHECK( host == "G0" );
  BOOST_CHECK( path == "000/NCF60UV/" );
  BOOST_CHECK( query_str == "" );
  BOOST_CHECK( fragment == "" );

  url = "RADDATA://G0/000/NCF60UV/?#";
  BOOST_REQUIRE_NO_THROW( AppUtils::split_uri( url, host, path, query_str, fragment ) );
  BOOST_CHECK( host == "G0" );
  BOOST_CHECK( path == "000/NCF60UV/" );
  BOOST_CHECK( query_str == "" );
  BOOST_CHECK( fragment == "" );

  url = "RADDATA://G0/000/NCF6#0UV/?";
  BOOST_REQUIRE_NO_THROW( AppUtils::split_uri( url, host, path, query_str, fragment ) );
  BOOST_CHECK( host == "G0" );
  BOOST_CHECK( path == "000/NCF6" );
  BOOST_CHECK( query_str == "" );
  BOOST_CHECK( fragment == "0UV/?" );


  url = "RADDATA://G0/000/NCF6#0UV/?query";
  BOOST_REQUIRE_NO_THROW( AppUtils::split_uri( url, host, path, query_str, fragment ) );
  BOOST_CHECK( host == "G0" );
  BOOST_CHECK( path == "000/NCF6" );
  BOOST_CHECK( query_str == "" );
  BOOST_CHECK( fragment == "0UV/?query" );

  url = "RADDATA://G0/000/NCF6#frag";
  BOOST_REQUIRE_NO_THROW( AppUtils::split_uri( url, host, path, query_str, fragment ) );
  BOOST_CHECK( host == "G0" );
  BOOST_CHECK( path == "000/NCF6" );
  BOOST_CHECK( query_str == "" );
  BOOST_CHECK( fragment == "frag" );

  url = "interspec://decay/chart#somefragment?notaquery=3";
  BOOST_REQUIRE_NO_THROW( AppUtils::split_uri( url, host, path, query_str, fragment ) );
  BOOST_CHECK( host == "decay" );
  BOOST_CHECK( path == "chart" );
  BOOST_CHECK( query_str == "" );
  BOOST_CHECK( fragment == "somefragment?notaquery=3" );

  url = "interspec://decay/chart#?notaquery=3";
  BOOST_REQUIRE_NO_THROW( AppUtils::split_uri( url, host, path, query_str, fragment ) );
  BOOST_CHECK( host == "decay" );
  BOOST_CHECK( path == "chart" );
  BOOST_CHECK( query_str == "" );
  BOOST_CHECK( fragment == "?notaquery=3" );


  url = "interspec://decay/chart?#frag3";
  BOOST_REQUIRE_NO_THROW( AppUtils::split_uri( url, host, path, query_str, fragment ) );
  BOOST_CHECK( host == "decay" );
  BOOST_CHECK( path == "chart" );
  BOOST_CHECK( query_str == "" );
  BOOST_CHECK( fragment == "frag3" );

  url = "interspec://decay/chart?#";
  BOOST_REQUIRE_NO_THROW( AppUtils::split_uri( url, host, path, query_str, fragment ) );
  BOOST_CHECK( host == "decay" );
  BOOST_CHECK( path == "chart" );
  BOOST_CHECK( query_str == "" );
  BOOST_CHECK( fragment == "" );


  url = "interspec://decay?#";
  BOOST_REQUIRE_NO_THROW( AppUtils::split_uri( url, host, path, query_str, fragment ) );
  BOOST_CHECK( host == "decay" );
  BOOST_CHECK( path == "" );
  BOOST_CHECK( query_str == "" );
  BOOST_CHECK( fragment == "" );

  url = "interspec://decay?#frag";
  BOOST_REQUIRE_NO_THROW( AppUtils::split_uri( url, host, path, query_str, fragment ) );
  BOOST_CHECK( host == "decay" );
  BOOST_CHECK( path == "" );
  BOOST_CHECK( query_str == "" );
  BOOST_CHECK( fragment == "frag" );

  url = "interspec://decay?p=1#frag";
  BOOST_REQUIRE_NO_THROW( AppUtils::split_uri( url, host, path, query_str, fragment ) );
  BOOST_CHECK( host == "decay" );
  BOOST_CHECK( path == "" );
  BOOST_CHECK( query_str == "p=1" );
  BOOST_CHECK( fragment == "frag" );


  url = "interspec://decay/?p=1#frag";
  BOOST_REQUIRE_NO_THROW( AppUtils::split_uri( url, host, path, query_str, fragment ) );
  BOOST_CHECK( host == "decay" );
  BOOST_CHECK( path == "" );
  BOOST_CHECK( query_str == "p=1" );
  BOOST_CHECK( fragment == "frag" );


/*
  url = "";
 BOOST_REQUIRE_NO_THROW( AppUtils::split_uri( url, host, path, query_str ) );
  BOOST_CHECK( host == "" );
  BOOST_CHECK( path == "" );
  BOOST_CHECK( query_str == "" );


  url = "";
  AppUtils::split_uri( url, host, path, query_str );
  BOOST_CHECK( host == "" );
  BOOST_CHECK( path == "" );
  BOOST_CHECK( query_str == "" );
*/
}//BOOST_AUTO_TEST_CASE( SimpleSpecEncode )


// A time of day that can not be read must not become the start of the day.
BOOST_AUTO_TEST_CASE( TimeFromUserText )
{
  const vector<pair<string,string>> examples{
    { "2024-01-15", "2024-01-15T00:00:00" },
    { " 2024/01/15 ", "2024-01-15T00:00:00" },
    { "20240115", "2024-01-15T00:00:00" },
    { "1/15/2024", "2024-01-15T00:00:00" },
    { "15-Jan-2024", "2024-01-15T00:00:00" },
    { "15-Oct-2024", "2024-10-15T00:00:00" },
    { "Oct 15, 2024", "2024-10-15T00:00:00" },
    { "March.22.1999", "1999-03-22T00:00:00" },
    { "2024-01-15T10:30:00", "2024-01-15T10:30:00" },
    { "1/15/2024 2:30 PM", "2024-01-15T14:30:00" },
    { "2024-01-15T00:00:00", "2024-01-15T00:00:00" },
    { "2024-01-15T00:00:00.000Z", "2024-01-15T00:00:00" },
    { "2024-01-15T00:00:00-05:00", "2024-01-15T00:00:00" },
    { "2024-01-15 00:00", "2024-01-15T00:00:00" },
    { "2024-01-15 0:00", "2024-01-15T00:00:00" },
    { "20240115T000000", "2024-01-15T00:00:00" },
    { "2024-01-15 12:00:00 AM", "2024-01-15T00:00:00" },
    { "15-Jan-2024 00:00:00", "2024-01-15T00:00:00" },

    { "", "" },
    { "noon", "" },
    { "2024-01-15T24:00:00", "" },
    { "2024-01-15 24:00", "" },
    { "2024-01-15T10:75:00", "" },
    { "2024-01-15 noon", "" },
    { "1/15/2024 25:20:30", "" },
    { "Oct 15, 2024, 25:20", "" }
  };
  for( const pair<string,string> &example : examples )
  {
    const SpecUtils::time_point_t time = AppUtils::time_from_user_text( example.first );
    const string text = SpecUtils::is_special( time ) ? string() : SpecUtils::to_extended_iso_string( time );
    BOOST_CHECK_MESSAGE( text == example.second, "'" << example.first << "' was read as '" << text << "'" );
  }
}//BOOST_AUTO_TEST_CASE( TimeFromUserText )

#if( !ANDROID && !IOS && !BUILD_FOR_WEB_DEPLOYMENT )
BOOST_AUTO_TEST_CASE( LocateFileInPath )
{
  const string path = SpecUtils::temp_file_name( "locate_file_test", SpecUtils::temp_dir() );
  ofstream( path.c_str() ) << "a file";
  BOOST_REQUIRE( SpecUtils::is_file( path ) );
  const string dir = SpecUtils::parent_path( path ), name = SpecUtils::filename( path );

  const char * const orig = std::getenv( "PATH" );
  const string orig_path = orig ? orig : "";
  const auto set_path = []( const string &value ){
#ifdef _WIN32
    _putenv_s( "PATH", value.c_str() );
#else
    setenv( "PATH", value.c_str(), 1 );
#endif
  };
#ifdef _WIN32
  const string delim = ";";
#else
  const string delim = ":";
#endif

  const string other = SpecUtils::append_path( dir, "not_a_directory" );
  for( const string &value : { dir, other + delim + dir, dir + delim + other, other + delim + dir + delim + other } )
  {
    set_path( value );
    string filename = name;
    BOOST_CHECK_MESSAGE( AppUtils::locate_file( filename, false, 0, true ), "PATH=" << value );
    BOOST_CHECK_EQUAL( filename, SpecUtils::append_path( dir, name ) );

    filename = name;
    BOOST_CHECK( !AppUtils::locate_file( filename, false, 0, false ) );
    BOOST_CHECK_EQUAL( filename, name );
  }

  string filename = name + "_missing";
  BOOST_CHECK( !AppUtils::locate_file( filename, false, 0, true ) );

  set_path( orig_path );
  SpecUtils::remove_file( path );
}//LocateFileInPath
#endif
