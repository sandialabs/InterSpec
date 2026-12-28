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
#include <utility>

#define BOOST_TEST_MODULE UnitsConverterTool_suite
#include <boost/test/included/unit_test.hpp>

#include "SpecUtils/Filesystem.h"
#include "SpecUtils/StringAlgo.h"

#include "InterSpec/InterSpec.h"
#include "InterSpec/UnitsConverterTool.h"
#include "InterSpec/DecayDataBaseServer.h"

using namespace std;
using namespace boost::unit_test;


struct DataDirFixture
{
  DataDirFixture()
  {
    string datadir;
    for( int i = 1; i < framework::master_test_suite().argc; ++i )
    {
      const string arg = framework::master_test_suite().argv[i];
      if( SpecUtils::istarts_with( arg, "--datadir=" ) )
        datadir = arg.substr( 10 );
    }
    SpecUtils::ireplace_all( datadir, "%20", " " );

    for( const char * const d : { "data", "../data", "../../data", "../../../data", "../../../../data" } )
    {
      if( datadir.empty() && SpecUtils::is_file( SpecUtils::append_path( d, "sandia.decay.xml" ) ) )
        datadir = d;
    }

    BOOST_REQUIRE_NO_THROW( InterSpec::setStaticDataDirectory( datadir ) );
    BOOST_REQUIRE( DecayDataBaseServer::database()->nuclide( "U238" ) );
  }
};//struct DataDirFixture

BOOST_TEST_GLOBAL_FIXTURE( DataDirFixture );


static void check_conversions( const vector<pair<string,string>> &cases )
{
  for( const pair<string,string> &val : cases )
  {
    string answer;
    try
    {
      answer = UnitsConverterTool::convert( val.first );
    }catch( std::exception &e )
    {
      answer = string("exception: ") + e.what();
    }
    BOOST_CHECK_MESSAGE( answer == val.second, "'" << val.first << "' gave '" << answer
                         << "', but expected '" << val.second << "'" );
  }
}//check_conversions(...)


BOOST_AUTO_TEST_CASE( PlainUnits )
{
  check_conversions( {
    { "5 MBq", "135.14 uCi" },
    { "2 nCi", "74.00 Bq" },
    { "1.2rad", "12.00 mGy" },
    { "9milli-sievert", "900.00 mrem" },
    { "8feet", "2.438 m" },
    { "1 m", "39.37 inch" },
    { "2 lb", "907.184 g" },
    { "5 kg", "11.02 lbs" },
    { "250 g", "0.551 lbs" },

    // Prefixes, and numbers without a leading digit
    { ".5 mSv", "50.00 mrem" },
    { "3 GSv", "300000.00 Mrem" },
    { "3 GGy", "300000.00 Mrad" },
    { "5 KG", "11.02 lbs" },
    { "5 megabq", "135.14 uCi" },
    { "5 killoBq", "135.14 nCi" },
    { "5 killo-ci", "185.00 TBq" },
    { "5 killogram", "11.02 lbs" },
    { "2 PBq", "54.05 kCi" },
    { "5 \xC2\xB5" "Ci", "185.00 kBq" },
    { "5 \xC2\xB5" "Bq", "0.14 fCi" }
  } );

  // An end that can not be read is not dropped
  for( const string val : { "8m 30", "1 rad 50", "5 widgets", "120", "" } )
    BOOST_CHECK_THROW( UnitsConverterTool::convert( val ), std::exception );
}//BOOST_AUTO_TEST_CASE( PlainUnits )


// These used to be given with a fixed number of decimals; e.g., "5 mg" as "0.00 lbs".
BOOST_AUTO_TEST_CASE( SmallMassAndLength )
{
  check_conversions( {
    { "5 mg", "1.1E-05 lbs" },
    { "1 g", "0.0022 lbs" },
    { "3 gram", "0.0066 lbs" },
    { "3.000 gram", "0.006614 lbs" },
    { "50 um", "0.0020 inch" },
    { "1 mm", "0.039 inch" },
    { "0 g", "0.00 lbs" }
  } );
}//BOOST_AUTO_TEST_CASE( SmallMassAndLength )


// "in", "cm", and "mg" are also elements, so "120 in" can also be read as In120.
BOOST_AUTO_TEST_CASE( UnitsThatAreAlsoNuclides )
{
  check_conversions( {
    { "120 in", "3.0480 m" },
    { "110 in", "2.7940 m" },
    { "120in", "3.0480 m" },
    { "240 cm", "7.874 feet" },
    { "240 CM", "7.874 feet" },
    { "28 mg", "6.2E-05 lbs" },
    { "28mg", "6.2E-05 lbs" },
    { "1.28 mg", "2.82E-06 lbs" },
    { "5 ft 120 in", "4.5720 m" }
  } );

  // But a nuclide alone, in its usual notation, is not a quantity; "C" and "cu" could also be read as curie
  for( const string val : { "14C", "14 C", "C14", "14c", "11C", "244Cm", "244 Cm", "Cm 244", "28Mg", "120In", "64Cu", "64cu" } )
    BOOST_CHECK_THROW( UnitsConverterTool::convert( val ), std::exception );
  BOOST_CHECK_EQUAL( UnitsConverterTool::convert( "5 c" ), "185.00 GBq" );
}//BOOST_AUTO_TEST_CASE( UnitsThatAreAlsoNuclides )


// "28 mg" after another mass is a mass too, unless it is written like an element, as in "5 g 28 Mg" (see WithNuclide).
BOOST_AUTO_TEST_CASE( MassInTwoUnits )
{
  check_conversions( {
    { "5 g 100 mg", "0.0112 lbs" },
    { "5 g 28 mg", "0.011 lbs" },
    { "5 g 28mg", "0.011 lbs" },
    { "28 mg 5 g", "0.011 lbs" },
    { "1 kg 30 mg", "2.20 lbs" },
    { "1 lb 28 mg", "453.620 g" }
  } );
}//BOOST_AUTO_TEST_CASE( MassInTwoUnits )


// "28mg U235" used to be refused, as being about both Mg28 and U235, while "28 mg U235" was read.
BOOST_AUTO_TEST_CASE( MilligramsOfNuclide )
{
  const string activity = UnitsConverterTool::convert( "28 mg U235" );
  BOOST_CHECK( SpecUtils::icontains( activity, "Bq" ) );
  for( const string val : { "28mg U235", "U235 28mg", "U235 28 mg" } )
  {
    string answer;
    BOOST_CHECK_NO_THROW( answer = UnitsConverterTool::convert( val ) );
    BOOST_CHECK_MESSAGE( answer == activity, "'" << val << "' gave '" << answer << "', but expected '" << activity << "'" );
  }

  BOOST_CHECK_EQUAL( UnitsConverterTool::convert( "28 mg Co 60" ), UnitsConverterTool::convert( "28 mg Co60" ) );
  BOOST_CHECK_EQUAL( UnitsConverterTool::convert( "28 mg 20 uCi" ), UnitsConverterTool::convert( "20 uCi Mg28" ) );

  BOOST_CHECK_THROW( UnitsConverterTool::convert( "5 g Co60 Cs137" ), std::exception );
  BOOST_CHECK_THROW( UnitsConverterTool::convert( "28Mg U235" ), std::exception );
}//BOOST_AUTO_TEST_CASE( MilligramsOfNuclide )


// Mg20, Mg28, Mg30, etc., are radioactive, but next to another nuclide "28mg" is a mass, also if that is in two words
BOOST_AUTO_TEST_CASE( MilligramsOfNuclideInTwoWords )
{
  const vector<pair<string,string>> same = {
    { "28mg U 235", "28 mg U235" }, { "U 235 28mg", "28 mg U235" }, { "20mg U 235", "20 mg U235" }, { "30mg U 235", "30 mg U235" },
    { "28mg Co 60", "28 mg Co60" }, { "Co 60 28mg", "28 mg Co60" }, { "28mg 60 Co", "28 mg Co60" }, { "28mg Cobalt 60", "28 mg Co60" },
    { "28mg Am 242 meta", "28 mg Am 242 meta" }, { "28mg Cs 137", "28 mg Cs137" },
    // These are read already
    { "U 235 28 mg", "28 mg U235" }, { "25mg U 235", "25 mg U235" }, { "28mg", "28 mg" }, { "5 g 28mg", "5 g 28 mg" },
    { "28mg 20 uCi", "20 uCi Mg28" }, { "20 uCi 28mg", "20 uCi Mg28" }
  };
  for( const pair<string,string> &val : same )
  {
    const string expected = UnitsConverterTool::convert( val.second );
    string answer;
    BOOST_CHECK_NO_THROW( answer = UnitsConverterTool::convert( val.first ) );
    BOOST_CHECK_MESSAGE( answer == expected, "'" << val.first << "' gave '" << answer << "', but expected '" << expected << "'" );
  }

  // Two nuclides, or magnesium written as the element
  for( const string val : { "28Mg U 235", "U 235 28Mg", "28mg U235 Co60" } )
    BOOST_CHECK_THROW( UnitsConverterTool::convert( val ), std::exception );
}//BOOST_AUTO_TEST_CASE( MilligramsOfNuclideInTwoWords )


// The unit used to be picked without regard to the sign, so "-5 lb" gave "-2267960000000000.000 pg".
BOOST_AUTO_TEST_CASE( NegativeMass )
{
  BOOST_CHECK_EQUAL( UnitsConverterTool::convert( "5 lb" ), "2.268 kg" );
  BOOST_CHECK_EQUAL( UnitsConverterTool::convert( "-5 kg" ), "-11.02 lbs" );

  // Either the same as for the positive mass, or refused, as negative distances, activities, and doses are
  for( const string val : { "5 lb", "2 oz", "5 grain", "5 g Mg28" } )
  {
    const string positive = UnitsConverterTool::convert( val );
    string negative = "-" + positive;
    try
    {
      negative = UnitsConverterTool::convert( "-" + val );
    }catch( std::exception & )
    {
    }
    BOOST_CHECK_MESSAGE( negative == ("-" + positive), "'-" << val << "' gave '" << negative << "', but '" << val
                                                       << "' gave '" << positive << "'" );
  }
}//BOOST_AUTO_TEST_CASE( NegativeMass )


// The words the help text tells the user to type must be read, in every language.
BOOST_AUTO_TEST_CASE( HelpTextUnits )
{
  const string text_dir = SpecUtils::append_path( SpecUtils::append_path( InterSpec::staticDataDirectory(), ".." ),
                                                  "InterSpec_resources/app_text" );
  size_t num_languages = 0;
  for( const string &file : SpecUtils::ls_files_in_directory( text_dir, ".xml" ) )
  {
    const string name = SpecUtils::filename( file );
    if( !SpecUtils::istarts_with( name, "UnitsConverterTool" ) )
      continue;

    vector<char> data;
    SpecUtils::load_file_data( file.c_str(), data );
    const string xml( begin(data), end(data) );

    const auto message_lines = [&xml]( const string &id ) -> vector<string> {
      const size_t id_pos = xml.find( "id=\"" + id + "\">" );
      if( id_pos == string::npos )
        return {};
      const size_t start = xml.find( '>', id_pos ) + 1;
      string text = xml.substr( start, xml.find( "</message>", start ) - start );
      SpecUtils::ireplace_all( text, "\n", " " );
      SpecUtils::ireplace_all( text, "\r", " " );
      SpecUtils::ireplace_all( text, "<br />", "\n" );
      SpecUtils::ireplace_all( text, "\xC2\xA0", " " );       //non-breaking space
      SpecUtils::ireplace_all( text, "\xEF\xBC\x9A", ":" );  //full-width colon and comma, and ideographic full stop
      SpecUtils::ireplace_all( text, "\xEF\xBC\x8C", "," );
      SpecUtils::ireplace_all( text, "\xE3\x80\x82", " " );
      vector<string> lines;
      SpecUtils::split( lines, text, "\n" );
      return lines;
    };

    const auto entries = []( const string &line ) -> vector<string> {
      string text = line.substr( line.find( ':' ) + 1 );
      // The word for "and" in front of the last entry
      for( const string word : { " and ", " y ", " et ", " e ", " \xC3\xA9s ", " dan ", " \xD9\x88 ",
             " \xE0\xA6\x8F\xE0\xA6\xAC\xE0\xA6\x82 ", " \xE0\xA4\x94\xE0\xA4\xB0 ", "\xE5\x92\x8C", " \xD0\xB8 " } )
        SpecUtils::ireplace_all( text, word.c_str(), "," );
      vector<string> answer, parts;
      SpecUtils::split( parts, text, "," );
      for( string &part : parts )
      {
        SpecUtils::trim( part );
        SpecUtils::ireplace_all( part, "\xE0\xA5\xA4", "" );  //the full stop of Hindi and Bengali
        if( !part.empty() && (part.back() == '.') )
          part.pop_back();
        SpecUtils::trim( part );
        if( !part.empty() )
          answer.push_back( part );
      }
      return answer;
    };

    string refused;
    const auto check = [&refused]( const string &input ){
      try
      {
        UnitsConverterTool::convert( input );
      }catch( std::exception & )
      {
        refused += (refused.empty() ? "'" : ", '") + input + "'";
      }
    };//check

    const vector<string> examples = message_lines( "uct-instructions" ), help = message_lines( "uct-err-gen" );
    if( help.empty() )
      continue;
    num_languages += 1;
    BOOST_REQUIRE_MESSAGE( (examples.size() == 2) && (help.size() == 3), "Unexpected text in " << name );

    const vector<string> inputs = entries( examples[1] ), units = entries( help[1] ), prefixes = entries( help[2] );
    BOOST_CHECK_MESSAGE( (inputs.size() >= 5) && (units.size() >= 10) && (prefixes.size() >= 10), "Few entries in " << name );
    for( const string &input : inputs )
      check( input );
    for( const string &unit : units )
      check( "5 " + unit );
    for( const string &prefix : prefixes )
      check( "5 " + prefix + "bq" );

    BOOST_CHECK_MESSAGE( refused.empty(), name << " tells the user to type what is refused: " << refused );
  }//for( loop over languages )
  BOOST_CHECK_GE( num_languages, 5 );
}//BOOST_AUTO_TEST_CASE( HelpTextUnits )


BOOST_AUTO_TEST_CASE( WithNuclide )
{
  const string co60_mass = UnitsConverterTool::convert( "5 uCi Co60" );
  BOOST_CHECK( SpecUtils::icontains( co60_mass, "ng" ) );
  for( const string val : { "Co60 5 uCi", "60Co 5 uCi", "5 uCi 60 Co", "5 uCi Co 60", "5 \xC2\xB5" "Ci Co60" } )
    BOOST_CHECK_EQUAL( UnitsConverterTool::convert( val ), co60_mass );

  const string mg28_activity = UnitsConverterTool::convert( "5 g Mg28" );
  BOOST_CHECK( SpecUtils::icontains( mg28_activity, "Bq" ) );
  for( const string val : { "28Mg 5 g", "5 g 28Mg", "5 g 28 Mg" } )
    BOOST_CHECK_EQUAL( UnitsConverterTool::convert( val ), mg28_activity );

  BOOST_CHECK_EQUAL( UnitsConverterTool::convert( "10 mCi 99mTc" ), UnitsConverterTool::convert( "10 mCi Tc99m" ) );

  for( const string val : { "Co60", "60 Co", "5 cm Co60" } )
    BOOST_CHECK_THROW( UnitsConverterTool::convert( val ), std::exception );
}//BOOST_AUTO_TEST_CASE( WithNuclide )
