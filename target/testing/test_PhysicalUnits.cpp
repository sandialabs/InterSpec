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
#include <map>
#include <tuple>
#include <cmath>
#include <limits>
#include <random>
#include <string>
#include <vector>
#include <cstdlib>
#include <functional>


//#define BOOST_TEST_DYN_LINK
#define BOOST_TEST_MODULE testPhysicalUnits_suite
//#include <boost/test/unit_test.hpp>
#include <boost/test/included/unit_test.hpp>

#include <boost/regex.hpp>


#include "InterSpec/PhysicalUnits.h"


using namespace std;
using namespace boost::unit_test;

using PhysicalUnits::stringToDistance;
using PhysicalUnits::stringToTimeDuration;
using PhysicalUnits::stringToTimeDurationPossibleHalfLife;
using PhysicalUnits::stringToActivity;
using PhysicalUnits::second;
using PhysicalUnits::minute;
using PhysicalUnits::hour;
using PhysicalUnits::day;
using PhysicalUnits::year;
using PhysicalUnits::picosecond;
using PhysicalUnits::nanosecond;
using PhysicalUnits::microsecond;
using PhysicalUnits::millisecond;
using PhysicalUnits::month;
using PhysicalUnits::curie;
using PhysicalUnits::becquerel;


BOOST_AUTO_TEST_CASE( testStringToActivity ) {
  map<string,double> validCases;
  validCases["1.0 mci"] = 0.001*curie;
  validCases["1.0 mCi"] = 0.001*curie;
  validCases["128 bq"] = 128*becquerel;
  validCases["128 Mbq"] = 128*becquerel*1.0E6;
  validCases["128 becquerel"] = 128*becquerel;
  validCases["128 mbecquerel"] = 0.128*becquerel;
  validCases["128 millibecquerel"] = 0.128*becquerel;
  validCases["128 milli-becquerel"] = 0.128*becquerel;
  validCases["128 milli becquerel"] = 0.128*becquerel;
  validCases["128 milli bq"] = 0.128*becquerel;
  validCases["1.0 curie"] = curie;
  validCases["1.0 mcurie"] = 0.001*curie;
  validCases["1.0 m-curie"] = 0.001*curie;
  validCases["1.0 milli-curie"] = 0.001*curie;
  validCases["1.0 milli curie"] = 0.001*curie;
  validCases["128 mbq"] = 0.128*becquerel;
  validCases["128 ci"] = 128*curie;
  validCases["128. ci"] = 128*curie;
  validCases["128.ci"] = 128*curie;
  validCases["128.0ci"] = 128*curie;
  validCases["128.0mci"] = 0.128*curie;
  validCases["128.0Mci"] = 128*curie*1.0E6;
  validCases["128mbq"] = 0.128*becquerel;
  validCases["0.128mbq"] = 0.000128*becquerel;
  validCases["+0.128mbq"] = 0.000128*becquerel;
  validCases["+0.128mbq"] = 0.000128*becquerel;
  validCases["+0.128m-bq"] = 0.000128*becquerel;
  validCases["+0.128\t mbq"] = 0.000128*becquerel;
  validCases["+0.128\t milli-bq"] = 0.000128*becquerel;
  validCases["1.27e-06ci"] = 1.27e-06 * curie;
  validCases["1.27E+03mci"] = 1.27*curie;

  // Spelled-out prefixes, in any case (a lower-case "mega" used to be read as milli)
  validCases["5 megabq"] = 5.0E6*becquerel;
  validCases["5 mega-Ci"] = 5.0E6*curie;
  validCases[".5 mega bq"] = 0.5E6*becquerel;
  validCases["5 megabecquerel"] = 5.0E6*becquerel;
  validCases["5 Megabecquerel"] = 5.0E6*becquerel;
  validCases["5 gigabq"] = 5.0E9*becquerel;
  validCases["5 gBq"] = 5.0E9*becquerel;
  validCases["5 GBq"] = 5.0E9*becquerel;
  validCases["5 tera-bq"] = 5.0E12*becquerel;
  validCases["5 terra-bq"] = 5.0E12*becquerel;
  validCases["5 TBq"] = 5.0E12*becquerel;
  validCases["5 KBQ"] = 5.0E3*becquerel;
  validCases["5 killoBq"] = 5.0E3*becquerel;  //the help text of the Units Converter used to say to use "killo"
  validCases["5 killo-ci"] = 5.0E3*curie;
  validCases["5 microcuries"] = 5.0E-6*curie;
  validCases["5 MICROCI"] = 5.0E-6*curie;
  validCases["5 UCI"] = 5.0E-6*curie;
  validCases["5 femtoCi"] = 5.0E-15*curie;

  // Upper-case P is peta for becquerel; but no one has a peta-curie
  validCases["2 PBq"] = 2.0E15*becquerel;
  validCases["2 petabecquerel"] = 2.0E15*becquerel;
  validCases["2 pBq"] = 2.0E-12*becquerel;
  validCases["2 pCi"] = 2.0E-12*curie;
  validCases["2 PCI"] = 2.0E-12*curie;

  // Both UTF-8 micro characters, and the "c" for curie that GADRAS uses
  validCases["5 \xC2\xB5" "Ci"] = 5.0E-6*curie;
  validCases["5\xCE\xBC" "Ci"] = 5.0E-6*curie;
  validCases["5 \xC2\xB5" "Bq"] = 5.0E-6*becquerel;
  validCases["10uC"] = 10.0E-6*curie;
  validCases["3.2mC"] = 3.2E-3*curie;
  validCases["5 c"] = 5.0*curie;

  // Spaces within the number
  validCases["5 E3 uCi"] = 5.0E-3*curie;
  validCases["1 e6 Bq"] = 1.0E6*becquerel;
  validCases["5\tE3 uCi"] = 5.0E-3*curie;
  validCases["+ 5 uCi"] = 5.0E-6*curie;

  // Letters after the unit are ignored
  validCases["5 curies"] = 5.0*curie;
  validCases["5 uCi assay"] = 5.0E-6*curie;

  //need to make this more complete 
  
  for( map<string,double>::const_iterator iter = validCases.begin();
       iter != validCases.end(); ++iter )
  {
    try
    {
      const double expected = iter->second;
      const double parsed = stringToActivity( iter->first );
      BOOST_CHECK_CLOSE( parsed, expected, 1.0E-6 * fabs(expected) );
      BOOST_CHECK_CLOSE_FRACTION( parsed, expected, 1.0E-6 );
    }catch( std::exception &e )
    {
      BOOST_CHECK_MESSAGE( false, "Failed to parse '" << iter->first << "' using stringToActivity, received: " << e.what() << "." );
    }
  }
 
}

BOOST_AUTO_TEST_CASE( testStringToActivityShouldFail ) {
  const char * invalidCases[] =
    {
      "a33", "m33", "3", "5 micro-gram", "5 ugram", "5 microgram",
      "5 million Ci", "5 uuCi", "5 Facility", "5 cm", "25 C ambient", ". uCi", "5 bq ci"
    };
    //Need to make this list more complete!
  const size_t ncases = sizeof(invalidCases) / sizeof(invalidCases[0]);


  for( size_t i = 0; i < ncases; ++i )
  {
    //BOOST_CHECK_THROW( stringToTimeDuration(*iter), std::exception );
    try
    {
      stringToActivity( invalidCases[i] );
      BOOST_CHECK_MESSAGE( false, "Did not fail to parse '" << invalidCases[i] << "' using stringToActivity, as expected." );
    }catch( std::exception &e )
    {
      BOOST_CHECK( true );
    }
  }
}


BOOST_AUTO_TEST_CASE( testStringToDistance ) {
  using PhysicalUnits::cm;
  using PhysicalUnits::m;
  const double inch = 2.54*PhysicalUnits::cm;
  const double foot = 12*inch;
  
  BOOST_CHECK_EQUAL( stringToDistance(" +0 "), 0.0 );
  BOOST_CHECK_EQUAL( stringToDistance(" 0"), 0.0 );
  BOOST_CHECK_EQUAL( stringToDistance("0"), 0.0 );
  BOOST_CHECK_EQUAL( stringToDistance("+0 "), 0.0 );
  BOOST_CHECK_EQUAL( stringToDistance("-0"), 0.0 );
  BOOST_CHECK_CLOSE_FRACTION( stringToDistance("+8.3E-02ft .9cm"), 8.3E-02*foot + 0.9*cm, 1.0E-6 );
  BOOST_CHECK_CLOSE_FRACTION( stringToDistance("3m"), 3.0*m, 1.0E-6 );
  BOOST_CHECK_CLOSE_FRACTION( stringToDistance("+3.2m"), 3.2*m, 1.0E-6 );
  BOOST_CHECK_CLOSE_FRACTION( stringToDistance("3'4\""), 3*foot + 4*inch, 1.0E-6 );
  BOOST_CHECK_CLOSE_FRACTION( stringToDistance("3'4.5\""), 3*foot + 4.5*inch, 1.0E-6 );
  BOOST_CHECK_CLOSE_FRACTION( stringToDistance("3.2'4.5\""), 3.2*foot + 4.5*inch, 1.0E-6 );
  BOOST_CHECK_CLOSE_FRACTION( stringToDistance("8ft 9cm"), 8*foot + 9*cm, 1.0E-6 );
  BOOST_CHECK_CLOSE_FRACTION( stringToDistance("3in 4ft"), 4*foot + 3*inch, 1.0E-6 );
  BOOST_CHECK_CLOSE_FRACTION( stringToDistance("3 in + 4  ft"), 4*foot + 3*inch, 1.0E-6 );
  BOOST_CHECK_CLOSE_FRACTION( stringToDistance("1.2E-10m"), 1.2E-10 * m, 1.0E-6 );
  BOOST_CHECK_CLOSE_FRACTION( stringToDistance(".1m"), 0.1*m, 1.0E-6 );
  BOOST_CHECK_CLOSE( stringToDistance("0m"), 0.0, 1.0E-12 );
  BOOST_CHECK_CLOSE_FRACTION( stringToDistance("1m 2ft 3' 18cm"), 1*m + 2*foot + 3*foot + 18*cm, 1.0E-6 );
  BOOST_CHECK_CLOSE_FRACTION( stringToDistance("1000000.1 '"), 1000000.1*foot, 1.0E-6 );
  BOOST_CHECK_CLOSE_FRACTION( stringToDistance(".3m"), 0.3*m, 1.0E-6 );
  BOOST_CHECK_CLOSE_FRACTION( stringToDistance("8m + 9cm"), 8*m + 9*cm, 1.0E-6 );
  BOOST_CHECK_CLOSE_FRACTION( stringToDistance("5\tE-1 m"), 0.5*m, 1.0E-6 );
  BOOST_CHECK_CLOSE_FRACTION( stringToDistance("41.3 (+-19.9) cm 1.0 (+-0.1) cm"), 42.3*cm, 1.0E-6 );

  // Plurals, and the other spelling of meter
  for( const string val : { "2 meter", "2 meters", "2 metre", "2 Metres", "1meters 100cms", "2000mms", "0.002 kms" } )
    BOOST_CHECK_CLOSE_FRACTION( stringToDistance( val ), 2*m, 1.0E-6 );
  BOOST_CHECK_CLOSE_FRACTION( stringToDistance( "4 ins" ), 4*inch, 1.0E-6 );
  BOOST_CHECK_CLOSE_FRACTION( stringToDistance( "4 inchs" ), 4*inch, 1.0E-6 );

  const string shouldFailDist[] ={
    "8", "+8", "8m 3", "m8", "e.3m", "+-0.3m", "+-0.3m", "", "*1m", "1m ?",
    "1m +- 3cm", "1m \\xC2\\xB1 3cm", "8a1m", "0 4m",
    "5' 10", "5 ft 10", "5 ft 6.5", "1 m 50", "8m 30", "6 ft 2 1/2 in", "5 cm 10 widgets", "2 millimeters", "2 metric"
  };
  
  for( const string &val : shouldFailDist )
  {
    BOOST_CHECK_THROW( stringToDistance( val ), std::exception );
  }
}//BOOST_AUTO_TEST_CASE( testStringToDistance )


// Text saved by InterSpec v1.0.14, and before, that is not read any more, must give the distance that was used then
BOOST_AUTO_TEST_CASE( test_savedDistanceText )
{
  using PhysicalUnits::savedDistanceText;

  // What can be read is not changed
  for( const string val : { "5 cm", "-5 cm", "0", "5' 10\"", " 1m 2ft ", "41.3 (+-19.9) cm" } )
    BOOST_CHECK_EQUAL( savedDistanceText( val ), val );

  const pair<string,string> cases[] = {
    {"5' 10", "1.524 m"}, {"5 ft 10", "1.524 m"}, {"1 cm 50", "1 cm"}, {"1 m 50", "1 m"}, {"5 cm 10 widgets", "5 cm"},
    {"6 ft 2 1/2 in", "1.8288 m"}, {"1 m 2 cm 50", "1.02 m"}
  };
  for( const pair<string,string> &val : cases )
  {
    string txt;
    BOOST_CHECK_NO_THROW( txt = savedDistanceText( val.first ) );
    BOOST_CHECK_EQUAL( txt, val.second );
    BOOST_CHECK_THROW( stringToDistance( val.first ), std::exception );
    BOOST_CHECK_NO_THROW( stringToDistance( txt ) );
  }

  for( const string val : { "widgets", "5", "", "1 cm +- 2 cm" } )
    BOOST_CHECK_THROW( savedDistanceText( val ), std::exception );
}//BOOST_AUTO_TEST_CASE( test_savedDistanceText )


// Positions (a source behind the detector-face plane) can be negative: the plain parser still refuses
//  a sign, the signed one applies it to the whole value, and printing picks the unit by magnitude.
BOOST_AUTO_TEST_CASE( testSignedDistance ) {
  using namespace PhysicalUnits;

  BOOST_CHECK_THROW( stringToDistance( "-5 cm" ), std::exception );
  BOOST_CHECK_CLOSE_FRACTION( stringToSignedDistance( " -5 cm" ), -5.0*cm, 1.0E-12 );
  BOOST_CHECK_CLOSE_FRACTION( stringToSignedDistance( "-1m 20cm" ), -1.2*m, 1.0E-12 );
  BOOST_CHECK_CLOSE_FRACTION( stringToSignedDistance( "+3 in" ), 3.0*2.54*cm, 1.0E-12 );
  BOOST_CHECK_EQUAL( stringToSignedDistance( "-0" ), 0.0 );
  BOOST_CHECK_THROW( stringToSignedDistance( "--5 cm" ), std::exception );

  BOOST_CHECK_EQUAL( printToBestLengthUnits( 25.0*cm ), "25.00 cm" );
  BOOST_CHECK_EQUAL( printToBestLengthUnits( -25.0*cm ), "-25.00 cm" );
  BOOST_CHECK_EQUAL( printToBestLengthUnits( -2.5*mm ), "-2.50 mm" );
  BOOST_CHECK_EQUAL( printToBestLengthUnits( -1.5*m ), "-1.50 m" );
  BOOST_CHECK_EQUAL( printToBestLengthUnitsCompact( -20.0*cm ), "-20 cm" );
  BOOST_CHECK( printToBestLengthUnits( -25.0*cm, 1.0*cm, 1 ) == L"-25.0 (\x00B1" L"1.0) cm" );

  for( const double d : { -1.234567*m, -20.0*cm, -3.3*mm, 0.0, 7.5*cm } )
    BOOST_CHECK_CLOSE_FRACTION( stringToSignedDistance( printToBestLengthUnits( d, 6 ) ) + 1.0, d + 1.0, 1.0E-9 );
}//BOOST_AUTO_TEST_CASE( testSignedDistance )


BOOST_AUTO_TEST_CASE( testStringToTimeDuration ) {
  map<string,double> validCases;

  validCases["5y"] = 5*year;
  validCases["5 y"] = 5*year;
  validCases["+5 y"] = 5*year;
  validCases["5 year"] = 5*year;
  validCases["5.year"] = 5*year;
  validCases["5 year 2d 3h 4s"] = 5*year + 2*day + +3*hour + 4*second;
  validCases["3s 5min"] = 3*second + 5*minute;
  validCases[".5s .25m"] = 0.5*second + 0.25*minute;
  validCases[".5 second .25 m"] = 0.5*second + 0.25*minute;
  validCases[" .3ps "] = 0.3*picosecond;
  validCases["8 picosecond"] = 8*picosecond;
  validCases["3 minute"] = 3*minute;
  validCases[".9999s"] = 0.9999*second;
  validCases["10.s"] = 10.0*second;
  validCases["10. s"] = 10.0*second;
  validCases["-0.9999s"] = -0.9999*second;
  validCases["1s - 0.1s"] = 0.9*second;
  validCases["1s - .1s"] = 0.9*second;
  validCases["1s - 1s"] = 0.0*second;
  validCases["-.9999s"] = -0.9999*second;
  validCases["1.0E-6s"] = 1*microsecond;
  validCases["1.0E-6s 0.1E-5s"] = 2*microsecond;
  validCases["88.3E+2s"] = (88.3E+2) * second;
  validCases["23:59:59.100"] = 23*hour + 59*minute + 59.1*second;
  validCases["23:59:59.100 + 10m"] = 23*hour + 69*minute + 59.1*second;
  validCases["10m 23:59:59.100"] = 23*hour + 69*minute + 59.1*second;
  validCases["10m 23:59:59.100"] = 23*hour + 69*minute + 59.1*second;
  validCases["0:1:59.9 + 0:00:1.1"] = 0*hour + 1*minute + 61*second;
  validCases["0:1:59.9 + 0:00:1.1 5s 8m"] = 0*hour + 9*minute + 66*second;
  validCases["-0:1:15.5 "] = -(1*minute + 15.5*second);
  validCases["1s - 0.9s"] = 0.1*second;
  validCases["-0.9s + 1s"] = 0.1*second;
  validCases["-0.9s  1s"] = 0.1*second;
  validCases["0s"] = 0.0;
  validCases["0"] = 0.0;
  validCases["PT1S"] = 1.0*second;
  validCases["1s - PT1S"] = 0.0;
  validCases["1y P1Y1D"] = 2*year + 1*day;
  validCases["3s -P1Y2M2W3DT10H30M10.1S 10y"] = 3.0*second - (1.0*year + 2*month + 2*7*day + 3*day + 10*hour + 30*minute + 10.1*second) + 10.0*year;
  validCases["PT10.1S 1y"] = 10.1*second + 1*year;
  validCases["P1.1YT0S"] = 1.1*year;
  validCases["-P1.1YT0S"] = -1.1*year;
  validCases["PT3H5M2.343S"] = 3*hour + 5*minute + 2.343*second;
  validCases["PT3m5h2s"] = 3*minute + 5*hour + 2*second;
  validCases["6 months"] = 6*month;
  validCases["36 hr"] = 36*hour;
  validCases["36hr 30mins 5 secs"] = 36*hour + 30*minute + 5*second;
  validCases["2 yrs"] = 2*year;
  validCases["1month"] = month;
  validCases["1y6months 3m"] = 18*month + 3*minute;
  validCases["5 \xC2\xB5" "s"] = 5*microsecond;
  validCases["5\xCE\xBC" "s"] = 5*microsecond;
  


  for( map<string,double>::const_iterator iter = validCases.begin();
       iter != validCases.end(); ++iter )
  {
    try
    {
      const double expected = iter->second;
      const double parsed = stringToTimeDuration( iter->first );
      BOOST_CHECK_CLOSE( parsed, expected, 1.0E-6 * fabs(expected) );
      BOOST_CHECK_CLOSE_FRACTION( parsed, expected, 1.0E-6 );
    }catch( std::exception &e )
    {
      BOOST_CHECK_MESSAGE( false, "Failed to parse '" << iter->first << "' using stringToTimeDuration, recieved: " << e.what() << "." );
    }
  }

  BOOST_CHECK_CLOSE_FRACTION( stringToTimeDuration( "1s", 1.0 ), 1.0, 1.0E-6 );
  BOOST_CHECK_CLOSE_FRACTION( stringToTimeDuration( "1m", 1.0E-12 ), 60*1.0E-12, 1.0E-6 );
  BOOST_CHECK_CLOSE_FRACTION( stringToTimeDuration( "1m", 1.0E+12 ), 60*1.0E+12, 1.0E-6 );
  BOOST_CHECK_CLOSE_FRACTION( stringToTimeDuration( "1s 3h", 88.323 ), (3*3600 + 1)*88.323, 1.0E-6 );
  BOOST_CHECK_CLOSE_FRACTION( stringToTimeDuration( "0", 99.9 ), 0.0, 1.0E-6 );
  BOOST_CHECK_THROW( stringToTimeDuration( "1m", -1 ), std::exception );
  BOOST_CHECK_THROW( stringToTimeDuration( "1m", -0 ), std::exception );
  BOOST_CHECK_THROW( stringToTimeDuration( "1m", +0 ), std::exception );
}


/** The plural of a unit, and "hr", must work for each unit, and not only for some of them. */
BOOST_AUTO_TEST_CASE( testStringToTimeDurationPlurals )
{
  const vector<pair<string,double>> cases{
    {"10 mins", 10*minute}, {"10 secs", 10*second}, {"5 hr", 5*hour}, {"5 hrs", 5*hour}, {"1 hr 5 mins 8 secs", hour + 5*minute + 8*second},
    {"100 milliseconds", 100*millisecond}, {"100 microseconds", 100*microsecond}, {"20 nanoseconds", 20*nanosecond},
    {"20 nano-seconds", 20*nanosecond}, {"8 picoseconds", 8*picosecond}, {"10 mins + 3 s", 10*minute + 3*second}
  };

  for( const pair<string,double> &val : cases )
  {
    for( const double half_life : { -1.0, 30*year } )  // "hr" is an hour, also if half lives can be used
    {
      double parsed = -1.0;
      BOOST_CHECK_NO_THROW( parsed = stringToTimeDurationPossibleHalfLife( val.first, half_life ) );
      BOOST_CHECK_MESSAGE( fabs(parsed - val.second) <= 1.0E-9*val.second, "'" << val.first << "' is read as " << parsed << " s" );
    }
  }

  // The fields for a time must accept the same units, and a text they accept must be understood
  const boost::regex field_regex( PhysicalUnits::sm_timeDurationRegex, boost::regex::ECMAScript | boost::regex::icase );
  for( const char *unit : { "years", "year", "yrs", "yr", "y", "months", "month", "days", "day", "d", "hours", "hour", "hrs", "hr", "h",
                            "minutes", "minute", "mins", "min", "m", "seconds", "second", "secs", "sec", "s", "milliseconds", "ms",
                            "microseconds", "us", "nanoseconds", "nanosecond", "nano-seconds", "ns", "picoseconds", "ps" } )
  {
    const string txt = string("3 ") + unit;
    BOOST_CHECK_MESSAGE( boost::regex_match( txt, field_regex ), "'" << txt << "' is not accepted" );
    BOOST_CHECK_NO_THROW( stringToTimeDuration( txt ) );
  }

  const boost::regex half_life_field_regex( PhysicalUnits::sm_timeDurationHalfLiveOptionalRegex, boost::regex::ECMAScript | boost::regex::icase );
  for( const char *unit : { "hl", "halflife", "halflives", "half-life", "half-lives", "half lives", "half lifes", "half live", "halflive", "half life" } )
  {
    const string txt = string("3 ") + unit;
    BOOST_CHECK_MESSAGE( boost::regex_match( txt, half_life_field_regex ), "'" << txt << "' is not accepted" );
    double parsed = -1.0;
    BOOST_CHECK_NO_THROW( parsed = stringToTimeDurationPossibleHalfLife( txt, 30*year ) );
    BOOST_CHECK_MESSAGE( fabs(parsed - 90*year) <= 1.0E-9*year, "'" << txt << "' is read as " << parsed << " s" );
    BOOST_CHECK_THROW( stringToTimeDuration( txt ), std::exception );
  }
}//BOOST_AUTO_TEST_CASE( testStringToTimeDurationPlurals )


BOOST_AUTO_TEST_CASE( testStringToTimeDurationShouldFail ) {
  const char * invalidCases[] =
    {
      "a33", "m33", "33m 5", "3 19m", "3 3", "3 9 m sec", "minute", "second",
      "1 secd", "2 hrz", "2 minsk", "2 mos", "1.0.0 s", ".0E-6ss", "+5 + y", "23:59:59.100 10",
      "23:59:59.100m", "23:59:59.100 m", "a23:59:59.100", "5 23:59:59.100",
      "3hl", "2.3 hl", ".01 hl", "3halflives", "3 halflives", "3half lives",
      "P", "P5YT", "P-5Y" "PT-3h"
    };
  const size_t ncases = sizeof(invalidCases) / sizeof(invalidCases[0]);


  for( size_t i = 0; i < ncases; ++i )
  {
    //BOOST_CHECK_THROW( stringToTimeDuration(*iter), std::exception );
    try
    {
      stringToTimeDuration( invalidCases[i] );
      BOOST_CHECK_MESSAGE( false, "Did not fail to parse '" << invalidCases[i] << "' using stringToTimeDuration, as expected." );
    }catch( std::exception &e )
    {
      BOOST_CHECK( true );
    }
  }
}


BOOST_AUTO_TEST_CASE( testStringToTimeDurationPossibleHalfLife ) {

   //double stringToTimeDurationPossibleHalfLife( std::string str, double halflife, double sec_def = becquerel );

   typedef std::tuple<string,double,double> StrHlVal;
   vector<StrHlVal> cases;
   cases.push_back( StrHlVal("5hl", 0.289*millisecond, 5*0.289*millisecond ) );
   cases.push_back( StrHlVal(".5hl", 8*year, 4*year ) );
   cases.push_back( StrHlVal("+.5hl", 8*year, 4*year ) );
   cases.push_back( StrHlVal("+0.5hl", 8*year, 4*year ) );
   cases.push_back( StrHlVal("-.5hl", 8*year, -4*year ) );
   cases.push_back( StrHlVal("-0.5hl", 8*year, -4*year ) );
   cases.push_back( StrHlVal("5 half lives", 1.3*second, 5*1.3*second) );
   cases.push_back( StrHlVal("5 half lives 8min", 1.3*second, 5*1.3*second + 8*minute) );
   cases.push_back( StrHlVal("8min 5hl", 1.3*second, 5*1.3*second + 8*minute) );
   cases.push_back( StrHlVal("-5hl + 8min", 1.3*second, -5*1.3*second + 8*minute) );
   cases.push_back( StrHlVal("5hl + 2hl", 1.3*second, 7*1.3*second) );
   cases.push_back( StrHlVal("5hl  2.3hl", 1.3*second, 7.3*1.3*second) );
   cases.push_back( StrHlVal("5hl  .3hl", 1.3*second, 5.3*1.3*second) );
   cases.push_back( StrHlVal(".5hl  .3hl", 1.3*second, 0.8*1.3*second) );
   cases.push_back( StrHlVal("8y \t5m 3.4s ", 1.3*second, 8*year + 5*minute + 3.4*second) );
   


   for( const StrHlVal &val : cases  )
   {
     const string input = get<0>(val);
     const double hl = get<1>(val);
     const double expected = get<2>(val);

     try
     {
       const double parsed = stringToTimeDurationPossibleHalfLife( input, hl );
       BOOST_CHECK_CLOSE( parsed, expected, 1.0E-6 * fabs(expected) );
       BOOST_CHECK_CLOSE_FRACTION( parsed, expected, 1.0E-6 );
     }catch( std::exception &e )
     {
       BOOST_CHECK_MESSAGE( false, "Failed to parse '" << input << "' using stringToTimeDurationPossibleHalfLife, recieved: " << e.what() << "." );
     }
   }
}


BOOST_AUTO_TEST_CASE( userInputDistanceRegexTest ) {

  boost::regex distanceRegex( PhysicalUnits::sm_distanceRegex,
                           boost::regex::ECMAScript | boost::regex::icase );
  boost::regex distanceUnitOptionalRegex( PhysicalUnits::sm_distanceUnitOptionalRegex,
                           boost::regex::ECMAScript | boost::regex::icase );
  boost::regex uncertRegex( PhysicalUnits::sm_distanceUncertaintyRegex,
                           boost::regex::ECMAScript | boost::regex::icase );
  //sm_distanceUncertaintyUnitsOptionalRegex
     
  const string shouldMatchDist[] = {
    "3m", "3'4\"", "3in 4ft", "8m + 9cm", "8ft 9cm", "8ft 4m", "8ft4m", 
    "8ft+4m", "8 ft+4 m", "8\tft\t+\t4.3\tm", "1.2E-10m", "1.2E-10 m", 
    "1.2e-10 m", "1.2e+10feet", "1.2e+1ft 3.1cm", "3.1cm 1.2e+1ft", ".3m",
    ".3E-1m", "1000000.1 '", "1m", ".1m", "1.m", "0", "1m 2ft 3' 18cm",
    "1m + 2ft +3' +18cm", "+1m+2ft+3'+18cm", "2 meters", "2 metres", "2metre 25cms"
  };

  const string shouldFailDist[] ={
    "8", "+8", "8m 3", "m8", "e.3m", "+-0.3m", "+-0.3m", "", "*1m", "1m ?", 
    "1m +- 3cm", "1m \\xC2\\xB1 3cm", "8a1m" 
  };

  const string shouldFailDistOpt[] = {
    "8a", "mm", "6.mmmm", "1 1", ".1 1", "1 .1", "1m .1"
  };

  const string noUnitShouldMatch[] = {
    "0.2", ".1", ".1E-6", "3.2", " 3.2 ", " 3.2", "3.2 ", "1.1E-6", "1.E-6",
    "0.E-6", "0.3e+6", ".3e+6"
  };
  
  const string uncertStringMatch[] = {
    "1m (\xC2\xB1 3cm)", "1 (\xC2\xB1 3) m",
    "1m (\xC2\xB1 .3cm)", ".1 (\xC2\xB1 .3) m",
    "1 +- 3 m", "0.93m +- 1cm", "0.93m+-1cm",
    "0.93+-1cm", "0.93\xC2\xB1 1.3 cm", 
    "0.93 \xC2\xB1 1.3 cm", ".93 \xC2\xB1 .3 cm"
  };
  
  const string uncertStringMatchShouldFail[] = {
    "1m\xC2\xB1", "1m (\xC2\xB1 .3cm) m", "1 ft (\xC2\xB1 .3)", "..1 ft",
    "1.a ft", "1 + - 3 ft", "1 - + 3 ft", "1 -/+ 3 ft"
  };
  
  for( const string str : shouldMatchDist )
  {
    BOOST_CHECK_MESSAGE( boost::regex_match( str, distanceRegex ), 
                         "sm_distanceRegex failed to match '" << str << "'" );
    BOOST_CHECK_MESSAGE( boost::regex_match( str, distanceUnitOptionalRegex ), 
                         "sm_distanceUnitOptionalRegex failed to match '" << str << "'" );
  }

  for( const string str : noUnitShouldMatch )
  {
    BOOST_CHECK_MESSAGE( boost::regex_match( str, distanceUnitOptionalRegex ), 
                         "sm_distanceUnitOptionalRegex failed to match '" << str << "'" );
  }

  for( const string str : shouldFailDist )
  {
    BOOST_CHECK_MESSAGE( !boost::regex_match( str, distanceRegex ), 
                         "sm_distanceRegex erroneously matched '" << str << "'" );
  }
  
  for( const string str : shouldFailDistOpt )
  {
    BOOST_CHECK_MESSAGE( !boost::regex_match( str, distanceUnitOptionalRegex ), 
                         "sm_distanceUnitOptionalRegex erroneously matched '" << str << "'" );
  }
  
   for( const string uncert : uncertStringMatch )
   {
      BOOST_CHECK_MESSAGE( boost::regex_match( uncert, uncertRegex ), 
                           "sm_distanceUncertaintyRegex failed to match '"
                            << (uncert) << "'" );
   }
   
   for( const string uncert : uncertStringMatchShouldFail )
   {
      BOOST_CHECK_MESSAGE( !boost::regex_match( uncert, uncertRegex ), 
                           "sm_distanceUncertaintyRegex erroneously matched '"
                            << (uncert) << "'" );
   }
  
}


BOOST_AUTO_TEST_CASE( userInputDurationRegexTest ) {
  boost::regex testregex( PhysicalUnits::sm_timeDurationRegex,
                           boost::regex::ECMAScript | boost::regex::icase );
  boost::regex testregexHLOpt( PhysicalUnits::sm_timeDurationHalfLiveOptionalRegex,
                           boost::regex::ECMAScript | boost::regex::icase );
  
  //could probably add even more formats to the checks.
  const string shouldMatchNoHl[] = {
    "3h", "4m 3 hour", "8s", "01:22:13.2", "8s 01:22:13.2", 
    "4m3h 01:22:13.2 8s", "01:22:13", "01:22:1.2", "+01:22:1.2", "5 \xC2\xB5" "s",
    "4m3h 01:22:13 8s", "4m3h 01:22:13.1 8s",
    "+4m + 3h", "01:22:13.1", 
    "+4m + 3h + 01:22:13.1 + 8s", "+32423:22:1.4334", "6 months", "1y6months 3m",
    "36 hr", "2hr 30 mins 5secs"
  };
  
  const string shouldMatchHl[] = {
    "3h", ".2hl", "+9.3 halflife", "0.1 halflives", "1half-life", 
    "9.9\thalf-lives", "8 half lives", "9 half life", "3h 4hl",
    ".3h 4hl", " 4hl + .3h ", " .1hl + .3h "
  };

  const string shouldFailNoHl[] = {
    "3hl", "8 01:22:13.2", "*8 01:22:13.2", "8m - 01:22:13.2",
    "3m 2hl", "3m + 2half lives", ".3hl", "2 2m", ".1 .99s"
    "01:22:13.2 hl", "8m - 01:22:13.2 hl"
  };
  
  const string shouldFailHl[] = {
    "3", "hl", "2:22 m", "-1m", "-01:22:33.1", "1h - 01:22:33.1",
    "1 01:22:33.1", "1 1hl"
  };

  for( const string str : shouldMatchNoHl ) 
  {
    BOOST_CHECK_MESSAGE( boost::regex_match( str, testregex ), 
                         "sm_timeDurationRegex failed to match '" << str << "'" );
    BOOST_CHECK_MESSAGE( boost::regex_match( str, testregexHLOpt ), 
                         "sm_timeDurationHalfLiveOptionalRegex failed to match '" << str << "'" );
  }
  
  for( const string str : shouldMatchHl )
  {
    BOOST_CHECK_MESSAGE( boost::regex_match( str, testregexHLOpt ), 
                         "sm_timeDurationHalfLiveOptionalRegex failed to match '" << str << "'" );
  }

  for( const string str : shouldFailNoHl )
  {
    BOOST_CHECK_MESSAGE( !boost::regex_match( str, testregex ), 
                         "sm_timeDurationRegex erroneously matched '" << str << "'" );
  }
  
  for( const string str : shouldFailHl )
  {
    BOOST_CHECK_MESSAGE( !boost::regex_match( str, testregex ), 
                         "sm_timeDurationRegex erroneously matched '" << str << "'" );
    BOOST_CHECK_MESSAGE( !boost::regex_match( str, testregexHLOpt ), 
                         "sm_timeDurationHalfLiveOptionalRegex erroneously matched '" << str << "'" );
  }
}


BOOST_AUTO_TEST_CASE( userInputActivityRegexTest ) {

  boost::regex testregex( PhysicalUnits::sm_activityRegex,
                           boost::regex::ECMAScript | boost::regex::icase );
  boost::regex testregexUnitOpt( PhysicalUnits::sm_activityUnitOptionalRegex,
                           boost::regex::ECMAScript | boost::regex::icase );

  const string shouldMatch[] = {
    "5bq", ".5bq", "1 bq", "1.2 becquerel", "0.2 ci", "+1cu", ".1curie", "1c",
    "5mbq", "5kbq", "5gbq",
    "5ubq", "5pbq", "5nbq", "5millibq", "5microbq", "5picobq", "5nanobq", 
    "5kilobq", "5megabq", "5terra-bq",
    "5.0u-bq", "5.p-bq", "5.3n-bq", "5.1milli-bq", "5micro-bq", "5pico-bq", 
    "5 nano bq", "5.2kilo bq", ".5 mega bq", "0.35 terra bq",
    "5.0 u bq", "5. p bq", "5.3 n bq", "5.1milli bq", "5micro ci", "5 pico bq", 
    "5 nano  bq", "5.2 kilo\tbq", ".5 mega\t bq", "0.35 terra \tbq",
    "5 bq", "+5 bq", "+.5 bq", "+0.5 bq",
    "1.4E-6 C", "1.4E-6 bq", "1.4E-6 mbq", "5 terabq", "5 petabq", "5 PBq", "5 \xC2\xB5" "Ci", "5 killobq"
  };

  const string shouldFailUnits[] ={
    "90a", "bq 90", "bq.1", "1 1bq", "1 .1bq", "1 .1 bq", "1bq - 0.1 bq", "1",
    "5 bq 2 c", "1cu 3", "1cu bq", "1cu mbq", "1.4E-6", "1.4E-6a"
  };

  const string shouldFailUnitsOptional[] ={
    "90a", "bq 90", "bq.1", "1 1bq", "1 .1bq", "1 .1 bq", "1bq - 0.1 bq",
    "5 bq 2 c", "1cu 3", "1cu bq", "1cu mbq", "1.4E-6a"
  };
  
  const string noUnitShouldMatch[] = {
    ".2", "1.3", "1.4E-6", ".2", ".2E+10"
  };

  for( const string str : shouldMatch )
  {
    BOOST_CHECK_MESSAGE( boost::regex_match( str, testregex ), 
                         "sm_activityRegex failed to match '" << str << "'" );
    BOOST_CHECK_MESSAGE( boost::regex_match( str, testregexUnitOpt ), 
                         "sm_activityUnitOptionalRegex failed to match '" << str << "'" );
    // What a field accepts must be readable
    BOOST_CHECK_NO_THROW( stringToActivity( str ) );
  }
  
  for( const string str : noUnitShouldMatch )
  {
    BOOST_CHECK_MESSAGE( boost::regex_match( str, testregexUnitOpt ), 
                         "sm_activityUnitOptionalRegex failed to match '" << str << "'" );
  }

  for( const string str : shouldFailUnits )
  {
    BOOST_CHECK_MESSAGE( !boost::regex_match( str, testregex ), 
                         "sm_activityRegex erroneously matched '" << str << "'" );
  }
  
  for( const string str : shouldFailUnitsOptional )
  {
    BOOST_CHECK_MESSAGE( !boost::regex_match( str, testregexUnitOpt ),
                        "sm_activityUnitOptionalRegex erroneously matched '" << str << "'" );
  }
}


BOOST_AUTO_TEST_CASE( test_stringToMass )
{
  using PhysicalUnits::gram;
  
  const double ounce = 28.3495*gram;
  const double pound = 453.592*gram;
  const double stone = 6350.29*gram;
  const double grain = 0.0647989*gram;
  
  const pair<string,double> valid_values[] = {
    {"1.2 gram", 1.2*gram},
    {"3g", 3*gram},
    {"5 kg", 5000*gram},
    {"5 mg", 0.005*gram},
    {"5 micro-gram", 5E-6*gram},
    {"5 ugram", 5E-6*gram},
    {"5 microgram", 5E-6*gram},
    {"5 micro gram", 5E-6*gram},
    {"5 kilogram", 5000*gram},
    {"5.0E0 kilo-gram", 5000*gram},
    {"2lb", 2*pound},
    {"2.34 pounds", 2.34*pound},
    {".1 oz", 0.1*ounce},
    {"0.1 oz", 0.1*ounce},
    {"+0.1 oz", 0.1*ounce},
    {"+ 0.1 oz", 0.1*ounce},
    {"2lb 3oz", 2*pound + 3*ounce},
    {"2.1lb 3E-01oz", 2.1*pound + 0.3*ounce},
    {"0oz", 0},
    {"2kg - 1g", 2000*gram - gram},
    {"-1.3E-01 kg + 10lbs", -130*gram + 10*pound},
    {"-5kg", -5000*gram},
    {"5 KG", 5000*gram},
    {"5 Kg", 5000*gram},
    {"5 Kilogram", 5000*gram},
    {"5 fg", 5E-15*gram},
    {"5\tE3 kg", 5E6*gram}
  };
  
  
  auto my_check_close = []( const double parsed, const double expected ) -> bool {
    return (fabs(parsed - expected) <= (1.0E-6*fabs(expected)));
  };
  
  for( const auto &val : valid_values )
  {
    const double expected = val.second;
    double parsed;
    BOOST_REQUIRE_NO_THROW( parsed = PhysicalUnits::stringToMass( val.first ) );
    BOOST_CHECK_MESSAGE( my_check_close(parsed,expected), "Mass string '" << val.first
                        << "' should have value " << expected << ", but stringToMass returned "
                        << parsed << "\n");
  }//for( const auto &val : valid_values )
  
  
  const string invalid_values[] = {
    "13.2 gams",
    "13.2",
    "oz 13.2",
    "oz 1",
    "1.a gram",
    "1g 3",
    "5 ukg",
    ""
  };
  
  for( const string &val : invalid_values )
  {
    BOOST_CHECK_THROW( PhysicalUnits::stringToMass(val), std::exception );
  }
}//BOOST_AUTO_TEST_CASE( test_stringToMass )


BOOST_AUTO_TEST_CASE( test_printToBestSpecificActivityUnits ) {
//Note 20200127: test cases are not exaustive, and output subject to change if string formatting 
//  of printToBestSpecificActivityUnits changes (which is likely)
  using namespace std;
  using namespace PhysicalUnits;
  const bool useCurry = true;
  const double actUnit = useCurry ? PhysicalUnits::curie : PhysicalUnits::becquerel;
  const double massUnit = PhysicalUnits::gram;
  const int nSigFigs = 3;

  BOOST_CHECK( printToBestSpecificActivityUnits(1.23456*1.0E-18*actUnit/massUnit,nSigFigs,useCurry) == "1.23e-18 Ci/g" );
  BOOST_CHECK( printToBestSpecificActivityUnits(1.23456*1.0E-16*actUnit/massUnit,nSigFigs,useCurry) == "1.23e-16 Ci/g" );
  BOOST_CHECK( printToBestSpecificActivityUnits(1.23456*1.0E-15*actUnit/massUnit,nSigFigs,useCurry) == "1.23e-15 Ci/g" );
  BOOST_CHECK( printToBestSpecificActivityUnits(1.23456*1.0E-14*actUnit/massUnit,nSigFigs,useCurry) == "12.3 pCi/kg" );
  BOOST_CHECK( printToBestSpecificActivityUnits(1.23456*1.0E-12*actUnit/massUnit,nSigFigs,useCurry) == "1.23 pCi/g" );
  BOOST_CHECK( printToBestSpecificActivityUnits(1.23456*1.0E-11*actUnit/massUnit,nSigFigs,useCurry) == "12.3 pCi/g" );
  BOOST_CHECK( printToBestSpecificActivityUnits(1.23456*1.0E-10*actUnit/massUnit,nSigFigs,useCurry) == "123 nCi/kg" );
  BOOST_CHECK( printToBestSpecificActivityUnits(1.23456*1.0E-9*actUnit/massUnit,nSigFigs,useCurry) == "1.23 nCi/g" );
  BOOST_CHECK( printToBestSpecificActivityUnits(1.23456*1.0E-8*actUnit/massUnit,nSigFigs,useCurry) == "12.3 nCi/g" );
  BOOST_CHECK( printToBestSpecificActivityUnits(1.23456*1.0E-7*actUnit/massUnit,nSigFigs,useCurry) == "123 uCi/kg" );
  BOOST_CHECK( printToBestSpecificActivityUnits(1.23456*1.0E-6*actUnit/massUnit,nSigFigs,useCurry) == "1.23 uCi/g" );
  BOOST_CHECK( printToBestSpecificActivityUnits(1.23456*1.0E-5*actUnit/massUnit,nSigFigs,useCurry) == "12.3 uCi/g" );
  BOOST_CHECK( printToBestSpecificActivityUnits(1.23456*1.0E-4*actUnit/massUnit,nSigFigs,useCurry) == "123 mCi/kg" );
  BOOST_CHECK( printToBestSpecificActivityUnits(1.23456*1.0E-3*actUnit/massUnit,nSigFigs,useCurry) == "1.23 mCi/g" );
  BOOST_CHECK( printToBestSpecificActivityUnits(1.23456*1.0E-2*actUnit/massUnit,nSigFigs,useCurry) == "12.3 mCi/g" );
  BOOST_CHECK( printToBestSpecificActivityUnits(1.23456*1.0E-1*actUnit/massUnit,nSigFigs,useCurry) == "123 mCi/g" );
  BOOST_CHECK( printToBestSpecificActivityUnits(1.23456*actUnit/massUnit,nSigFigs,useCurry) == "1.23 Ci/g" );
  BOOST_CHECK( printToBestSpecificActivityUnits(1.23456*1.0E1*actUnit/massUnit,nSigFigs,useCurry) == "12.3 Ci/g" );
  BOOST_CHECK( printToBestSpecificActivityUnits(1.23456*1.0E2*actUnit/massUnit,nSigFigs,useCurry) == "123 Ci/g" );
  BOOST_CHECK( printToBestSpecificActivityUnits(1.23456*1.0E3*actUnit/massUnit,nSigFigs,useCurry) == "1.23 kCi/g" );
  BOOST_CHECK( printToBestSpecificActivityUnits(1.23456*1.0E4*actUnit/massUnit,nSigFigs,useCurry) == "12.3 kCi/g" );
  BOOST_CHECK( printToBestSpecificActivityUnits(1.23456*1.0E5*actUnit/massUnit,nSigFigs,useCurry) == "123 kCi/g" );
  BOOST_CHECK( printToBestSpecificActivityUnits(1.23456*1.0E6*actUnit/massUnit,nSigFigs,useCurry) == "1.23 mega-Ci/g" );
  BOOST_CHECK( printToBestSpecificActivityUnits(1.23456*1.0E7*actUnit/massUnit,nSigFigs,useCurry) == "12.3 mega-Ci/g" );
  BOOST_CHECK( printToBestSpecificActivityUnits(1.23456*1.0E8*actUnit/massUnit,nSigFigs,useCurry) == "123 mega-Ci/g" );
  BOOST_CHECK( printToBestSpecificActivityUnits(1.23456*1.0E9*actUnit/massUnit,nSigFigs,useCurry) == "1.23 giga-Ci/g" );
  BOOST_CHECK( printToBestSpecificActivityUnits(1.23456*1.0E10*actUnit/massUnit,nSigFigs,useCurry) == "12.3 giga-Ci/g" );
  BOOST_CHECK( printToBestSpecificActivityUnits(1.23456*1.0E12*actUnit/massUnit,nSigFigs,useCurry) == "1.23 tera-Ci/g" );
  BOOST_CHECK( printToBestSpecificActivityUnits(1.23456*1.0E14*actUnit/massUnit,nSigFigs,useCurry) == "123 tera-Ci/g" );
  BOOST_CHECK( printToBestSpecificActivityUnits(1.23456*1.0E15*actUnit/massUnit,nSigFigs,useCurry) == "1.23e+15 Ci/g" );
  BOOST_CHECK( printToBestSpecificActivityUnits(1.23456*1.0E16*actUnit/massUnit,nSigFigs,useCurry) == "1.23e+16 Ci/g" );
}//printToBestSpecificActivityUnits


BOOST_AUTO_TEST_CASE( test_printValueWithUncertainty )
{
  using PhysicalUnits::printValueWithUncertainty;

  BOOST_CHECK_EQUAL( printValueWithUncertainty( 1.23456, 0.0123, 3 ), "1.23 \xC2\xB1 0.012" );
  BOOST_CHECK_EQUAL( printValueWithUncertainty( 0.0, 0.0, 3 ), "0 \xC2\xB1 0" );

  // Negative values (e.g., a fit peak with a negative amplitude) used to print "-nan \xC2\xB1 -nan"
  BOOST_CHECK_EQUAL( printValueWithUncertainty( -1.23456, 0.0123, 3 ), "-1.23 \xC2\xB1 0.012" );
  const double values[] = { 0.0414897, 1.23456E-6, 5.5, 987654.3 };
  for( const double value : values )
  {
    for( const double rel_uncert : { 1.0E-5, 0.01, 0.9, 3.0 } )
    {
      const std::string pos = printValueWithUncertainty( value, rel_uncert*value, 4 );
      const std::string neg = printValueWithUncertainty( -value, rel_uncert*value, 4 );
      BOOST_CHECK_MESSAGE( neg == ("-" + pos), "'" << neg << "' is not '-" << pos << "'" );
      BOOST_CHECK( neg.find( "nan" ) == std::string::npos );
    }
  }
}//BOOST_AUTO_TEST_CASE( test_printValueWithUncertainty )


BOOST_AUTO_TEST_CASE( test_stringToDose )
{
  using PhysicalUnits::rad;
  using PhysicalUnits::rem;
  using PhysicalUnits::gray;
  using PhysicalUnits::sievert;
  using PhysicalUnits::stringToAbsorbedDose;
  using PhysicalUnits::stringToEquivalentDose;

  const pair<string,double> absorbed[] = {
    {"1.123 gray", 1.123*gray}, {"1.1E-3 Gy", 1.1E-3*gray}, {"1.1krad", 1100*rad}, {"100 milli-rad", 0.1*rad},
    {"8\xCE\xBC" "gy", 8E-6*gray}, {"13 erg/g", 13E-4*gray}, {"1.4gy 20 rad", 1.6*gray}, {"1 gray 1 Gy", 2*gray},
    {".25 uGy", 0.25E-6*gray}, {"3 GGy", 3E9*gray}, {"3 gGy", 3E9*gray}, {"2 TGy", 2E12*gray}, {"5 KRAD", 5E3*rad},
    {"2 teragray", 2E12*gray}, {"5 E3 rad", 5E3*rad}, {"1 Gy .5 Gy", 1.5*gray}, {"1 Gy 3 GGy", 3000000001.0*gray},
    {"5 mrad", 5E-3*rad}, {"5 Mrad", 5E6*rad}
  };

  for( const pair<string,double> &val : absorbed )
  {
    double dose = -1.0;
    BOOST_CHECK_NO_THROW( dose = stringToAbsorbedDose( val.first ) );
    BOOST_CHECK_MESSAGE( fabs(dose - val.second) <= 1.0E-9*val.second, "'" << val.first << "' was read as "
                         << (dose/gray) << " Gy, not " << (val.second/gray) << " Gy" );
  }

  const pair<string,double> equivalent[] = {
    {"1.2 sv", 1.2*sievert}, {"1.23 urem", 1.23E-6*rem}, {"100 kilo-rem", 1E5*rem}, {"1 gigasv", 1E9*sievert},
    {"1gsv", 1E9*sievert}, {"1.2mrem", 1.2E-3*rem}, {"1.2Mrem", 1.2E6*rem}, {".5 mSv", 0.5E-3*sievert},
    {".5 rem", 0.5*rem}, {"3 GSv", 3E9*sievert}, {"1 MicroSv", 1E-6*sievert}, {"1 e2 rem", 100*rem}
  };

  for( const pair<string,double> &val : equivalent )
  {
    double dose = -1.0;
    BOOST_CHECK_NO_THROW( dose = stringToEquivalentDose( val.first ) );
    BOOST_CHECK_MESSAGE( fabs(dose - val.second) <= 1.0E-9*val.second, "'" << val.first << "' was read as "
                         << (dose/sievert) << " Sv, not " << (val.second/sievert) << " Sv" );
  }

  // An end that can not be read must not be dropped
  for( const string val : { "1 rad 50", "1 rad 5", "1 rad 50 rem", "1 rad 3 widgets", "rad", "1 ukrad", "5 PGy", "" } )
    BOOST_CHECK_THROW( stringToAbsorbedDose( val ), std::exception );
  for( const string val : { "1 rem 50", "1 rem 5", "1 rem 50 rad", "rem", "1 mksv", "" } )
    BOOST_CHECK_THROW( stringToEquivalentDose( val ), std::exception );
}//BOOST_AUTO_TEST_CASE( test_stringToDose )


BOOST_AUTO_TEST_CASE( test_stringToEnergy )
{
  using PhysicalUnits::stringToEnergy;

  const pair<string,double> valid[] = {
    {"185 keV", 185.0}, {"1.011MeV", 1011.0}, {"2614 keV - 511 keV", 2103.0}, {"5000 eV", 5.0},
    {"1.332 mev", 1332.0}, {"1.332 MEV", 1332.0}, {"1.332 meV", 1332.0}, {"661 KeV", 661.0}, {"661 KEV", 661.0},
    {"661 kiloelectronvolts", 661.0}, {"1.332 megaelectronvolts", 1332.0},
    {"1.2 E3 keV", 1200.0}, {"- 511 keV", -511.0}, {"+ 511 keV", 511.0}
  };

  for( const pair<string,double> &val : valid )
  {
    double energy = -999.9;
    BOOST_CHECK_NO_THROW( energy = stringToEnergy( val.first ) );
    BOOST_CHECK_MESSAGE( fabs(energy - val.second) <= 1.0E-9*fabs(val.second), "'" << val.first << "' was read as "
                         << energy << " keV, not " << val.second << " keV" );
  }

  for( const string val : { "185", "keV", "185 keV 5", ". keV", "185 gev", "" } )
    BOOST_CHECK_THROW( stringToEnergy( val ), std::exception );
}//BOOST_AUTO_TEST_CASE( test_stringToEnergy )


// Each further "number unit" pair is read by a recursive call, which thousands of them would overflow the stack with.
BOOST_AUTO_TEST_CASE( test_tooManyPairs )
{
  string times, distances, masses, doses, rems, energies;
  for( size_t i = 0; i < 2000; ++i )
  {
    times += "1s";
    distances += "1m";
    masses += "1g";
    doses += "1rad ";
    rems += "1rem ";
    energies += "1keV ";
  }

  BOOST_CHECK_THROW( stringToTimeDuration( times ), std::exception );
  BOOST_CHECK_THROW( stringToTimeDurationPossibleHalfLife( times, hour ), std::exception );
  BOOST_CHECK_THROW( stringToDistance( distances ), std::exception );
  BOOST_CHECK_THROW( PhysicalUnits::stringToMass( masses ), std::exception );
  BOOST_CHECK_THROW( PhysicalUnits::stringToAbsorbedDose( doses ), std::exception );
  BOOST_CHECK_THROW( PhysicalUnits::stringToEquivalentDose( rems ), std::exception );
  BOOST_CHECK_THROW( PhysicalUnits::stringToEnergy( energies ), std::exception );

  BOOST_CHECK_CLOSE_FRACTION( stringToTimeDuration( times.substr(0,40) ), 20.0*second, 1.0E-9 );
  BOOST_CHECK_CLOSE_FRACTION( stringToDistance( distances.substr(0,40) ), 20.0*PhysicalUnits::m, 1.0E-9 );
}//BOOST_AUTO_TEST_CASE( test_tooManyPairs )


BOOST_AUTO_TEST_CASE( test_printToBestTimeUnits )
{
  using PhysicalUnits::printToBestTimeUnits;

  BOOST_CHECK_EQUAL( printToBestTimeUnits( 20*year ), "20.00 y" );
  BOOST_CHECK_EQUAL( printToBestTimeUnits( 999.5*year ), "999.50 y" );

  // Above 1000 years this used to give only two significant figures
  BOOST_CHECK_EQUAL( printToBestTimeUnits( 1234*year ), "1234 y" );
  BOOST_CHECK_EQUAL( printToBestTimeUnits( 1234.5678*year ), "1234.57 y" );
  BOOST_CHECK_EQUAL( printToBestTimeUnits( 5730*year ), "5730 y" );
  BOOST_CHECK_EQUAL( printToBestTimeUnits( 24110*year ), "24110 y" );
  BOOST_CHECK_EQUAL( printToBestTimeUnits( 4.468E9*year ), "4.468e+09 y" );
  BOOST_CHECK_CLOSE_FRACTION( stringToTimeDuration( printToBestTimeUnits( 1234*year ) ), 1234*year, 1.0E-9 );
}//BOOST_AUTO_TEST_CASE( test_printToBestTimeUnits )


// The unit used to be picked without regard to the sign; e.g., -2.268 kg was printed as "-2268000000000000.00 pg"
BOOST_AUTO_TEST_CASE( test_printNegativeValues )
{
  using namespace PhysicalUnits;

  BOOST_CHECK_EQUAL( printToBestMassUnits( -2.268*kilogram, 3 ), "-2.268 kg" );
  BOOST_CHECK_EQUAL( printToBestActivityUnits( -5.0*MBq, 2, false ), "-5.00 MBq" );
  BOOST_CHECK_EQUAL( printToBestActivityUnits( 0.0, 2, false ), "0 Bq" );
  BOOST_CHECK_EQUAL( printToBestActivityUnitsWithUncert( -5.0*MBq, 1.0*MBq, 2, false ), "-5.00 \xC2\xB1 1.00 MBq" );

  for( double value = 1.234E-14; value < 1.0E14; value *= 10.0 )
  {
    BOOST_CHECK_EQUAL( printToBestMassUnits( -value*gram, 3 ), "-" + printToBestMassUnits( value*gram, 3 ) );
    for( const bool flag : { true, false } )
    {
      BOOST_CHECK_EQUAL( printToBestActivityUnits( -value*bq, 3, flag ), "-" + printToBestActivityUnits( value*bq, 3, flag ) );
      BOOST_CHECK_EQUAL( printToBestActivityUnitsWithUncert( -value*bq, 0.1*value*bq, 3, flag ),
                         "-" + printToBestActivityUnitsWithUncert( value*bq, 0.1*value*bq, 3, flag ) );
      BOOST_CHECK_EQUAL( printToBestEquivalentDoseRateUnits( -value*sievert/hour, 3, flag ),
                         "-" + printToBestEquivalentDoseRateUnits( value*sievert/hour, 3, flag ) );
      BOOST_CHECK_EQUAL( printToBestEquivalentDoseUnits( -value*sievert, 3, flag ),
                         "-" + printToBestEquivalentDoseUnits( value*sievert, 3, flag ) );
      BOOST_CHECK_EQUAL( printToBestAbsorbedDoseUnits( -value*gray, 3, flag ),
                         "-" + printToBestAbsorbedDoseUnits( value*gray, 3, flag ) );
    }
  }//for( loop over orders of magnitude )
}//BOOST_AUTO_TEST_CASE( test_printNegativeValues )


BOOST_AUTO_TEST_CASE( test_numDecimalsToKeepTime )
{
  using PhysicalUnits::printToBestTimeUnits;
  using PhysicalUnits::numDecimalsToKeepTime;

  BOOST_CHECK_EQUAL( numDecimalsToKeepTime( 20*year ), 2 );
  BOOST_CHECK_EQUAL( numDecimalsToKeepTime( 5730*year ), 2 );
  BOOST_CHECK_EQUAL( numDecimalsToKeepTime( 0.0 ), 2 );
  BOOST_CHECK_EQUAL( numDecimalsToKeepTime( std::numeric_limits<double>::infinity() ), 2 );

  const pair<double,string> cases[] = {
    {1.01*year, "1.01 y"}, {1.007*year, "1.0070 y"}, {1234567*year, "1234567 y"}, {-1.007*year, "-1.0070 y"}
  };
  for( const pair<double,string> &val : cases )
    BOOST_CHECK_EQUAL( printToBestTimeUnits( val.first, numDecimalsToKeepTime( val.first ) ), val.second );

  for( const double age : { 1.23456E-7*second, 0.0123456*second, 12.3456*second, 100.001*minute, 1.23456*day, 8.02525*day,
                            30.0799*year, 999.123*year, 5730.12*year, 704.123E6*year, 1.40512E10*year } )
  {
    const string txt = printToBestTimeUnits( age, numDecimalsToKeepTime( age ) );
    BOOST_CHECK_MESSAGE( fabs( stringToTimeDuration( txt ) - age ) <= 1.0E-6*age, "'" << txt << "' is not "
                         << (age/second) << " s" );
  }
}//BOOST_AUTO_TEST_CASE( test_numDecimalsToKeepTime )


// A comma that separates thousands is accepted: one to three digits, the first not a zero, and then groups of three.  There is no
//  session here, as for text from a file or the command line, so the locale does not matter.
BOOST_AUTO_TEST_CASE( test_thousandsSeparators )
{
  const double uCi = PhysicalUnits::microCi, cm = PhysicalUnits::cm, m = PhysicalUnits::m;
  const auto check = []( const string &txt, const std::function<double(const string &)> &read, const double expected ){
    double value = -1.0;
    BOOST_CHECK_NO_THROW( value = read( txt ) );
    BOOST_CHECK_MESSAGE( fabs(value - expected) <= 1.0E-9*fabs(expected), "'" << txt << "' is read as " << value << ", not " << expected );
  };

  const auto activity = []( const string &txt ){ return stringToActivity( txt ); };
  check( "1,500 uCi", activity, 1500.0*uCi );
  check( "1,500uCi", activity, 1500.0*uCi );
  check( "+1,500 uCi", activity, 1500.0*uCi );
  check( "12,500.5 uCi", activity, 12500.5*uCi );
  check( "999,999 bq", activity, 999999.0*becquerel );
  check( "1,234,567 Bq", activity, 1234567.0*becquerel );
  check( "100,000 kilo-becquerel", activity, 1.0E8*becquerel );

  const auto distance = []( const string &txt ){ return stringToDistance( txt ); };
  check( "1,500 cm", distance, 1500.0*cm );
  check( "1,500.25cm", distance, 1500.25*cm );
  check( "1,000 m 1,500 cm", distance, 1015.0*m );
  check( "2 m 1,500 mm", distance, 3.5*m );
  check( "-1,500 cm", []( const string &txt ){ return PhysicalUnits::stringToSignedDistance( txt ); }, -1500.0*cm );

  const auto time = []( const string &txt ){ return stringToTimeDuration( txt ); };
  check( "1,500 s", time, 1500.0*second );
  check( "1,000 years 1,500 days", time, 1000.0*year + 1500.0*day );
  check( "2 h 1,800 s", time, 2.5*hour );
  check( "1,000 hl", []( const string &txt ){ return stringToTimeDurationPossibleHalfLife( txt, 2.0*hour ); }, 2000.0*hour );

  check( "1,500 rad", []( const string &txt ){ return PhysicalUnits::stringToAbsorbedDose( txt ); }, 1500.0*PhysicalUnits::rad );
  check( "1,500 mrem", []( const string &txt ){ return PhysicalUnits::stringToEquivalentDose( txt ); }, 1.5*PhysicalUnits::rem );
  check( "1,500 g", []( const string &txt ){ return PhysicalUnits::stringToMass( txt ); }, 1500.0*PhysicalUnits::gram );
  check( "1,332.5 keV", []( const string &txt ){ return PhysicalUnits::stringToEnergy( txt ); }, 1332.5*PhysicalUnits::keV );
}//BOOST_AUTO_TEST_CASE( test_thousandsSeparators )


// Any other comma may be a decimal one, or separate two values, so the text is refused, and never read in part
BOOST_AUTO_TEST_CASE( test_otherCommasAreRefused )
{
  for( const string number : { "2,5", "1,50", "0,500", "00,500", "01,500", "1,5000", "1,500,5", "1,500,50", "1500,500", "1234,567,890", ",500", "1,,500",
                               "1,500,", "1, 500", "1 ,500", "1,500,000,", "1.5,500", "1.500,5", "1,500.5,5", "1,500.500,000", "1,5E3", "3x1,500" } )
  {
    BOOST_CHECK_THROW( stringToActivity( number + " uCi" ), std::exception );
    BOOST_CHECK_THROW( stringToDistance( number + " cm" ), std::exception );
    BOOST_CHECK_THROW( stringToDistance( "2 m " + number + " cm" ), std::exception );
    BOOST_CHECK_THROW( PhysicalUnits::stringToSignedDistance( "-" + number + " cm" ), std::exception );
    BOOST_CHECK_THROW( stringToTimeDuration( number + " s" ), std::exception );
    BOOST_CHECK_THROW( stringToTimeDuration( "2 h " + number + " s" ), std::exception );
    BOOST_CHECK_THROW( PhysicalUnits::stringToAbsorbedDose( number + " rad" ), std::exception );
    BOOST_CHECK_THROW( PhysicalUnits::stringToEquivalentDose( number + " rem" ), std::exception );
    BOOST_CHECK_THROW( PhysicalUnits::stringToMass( number + " g" ), std::exception );
    BOOST_CHECK_THROW( PhysicalUnits::stringToEnergy( number + " keV" ), std::exception );
  }//for( loop over numbers )

  // Values with a comma between them are not one value
  for( const string txt : { "5 m, 3 cm", "5 m,300 cm", "5 m,3 cm", "300 cm, 500 cm" } )
    BOOST_CHECK_THROW( stringToDistance( txt ), std::exception );
  for( const string txt : { "5 h, 3 s", "5 h,300 s", "1:00:00,500", "PT1,500S" } )
    BOOST_CHECK_THROW( stringToTimeDuration( txt ), std::exception );
}//BOOST_AUTO_TEST_CASE( test_otherCommasAreRefused )


// Weeks used to only be read in the ISO form, "P2W"
BOOST_AUTO_TEST_CASE( test_weeks )
{
  const double week = 7.0*day;
  const vector<pair<string,double>> times{ {"1 week", week}, {"2 weeks", 2.0*week}, {"1.5 wk", 1.5*week}, {"3 wks", 3.0*week}, {"2weeks", 2.0*week},
    {"2 WEEKS", 2.0*week}, {"1 Week", week}, {"2 weeks 3 days", 17.0*day}, {"2 weeks 3 d 4 h", 17.0*day + 4.0*hour}, {"1 y 2 weeks", year + 2.0*week},
    {"2 wk 3 months", 2.0*week + 3.0*month}, {"1week 2wk", 3.0*week}, {"+1 wk + 2 d", 9.0*day} };
  const boost::regex duration( PhysicalUnits::sm_timeDurationRegex, boost::regex::ECMAScript | boost::regex::icase );
  const boost::regex with_half_life( PhysicalUnits::sm_timeDurationHalfLiveOptionalRegex, boost::regex::ECMAScript | boost::regex::icase );
  const boost::regex with_negative( PhysicalUnits::sm_timeDurationHalfLiveOptionalPosOrNegRegex, boost::regex::ECMAScript | boost::regex::icase );
  for( const pair<string,double> &time : times )
  {
    BOOST_TEST_CONTEXT( time.first )
    {
      double value = -1.0;
      BOOST_CHECK_NO_THROW( value = stringToTimeDuration( time.first ) );
      BOOST_CHECK_CLOSE_FRACTION( value, time.second, 1.0E-9 );
      BOOST_CHECK( boost::regex_match( time.first, duration ) );
      BOOST_CHECK( boost::regex_match( time.first, with_half_life ) );
      if( time.first[0] != '+' )
        BOOST_CHECK( boost::regex_match( time.first, with_negative ) );
    }
  }//for( loop over times )

  double value = -1.0;
  BOOST_CHECK_NO_THROW( value = stringToTimeDurationPossibleHalfLife( "2 hl 1 week", 3.0*hour ) );
  BOOST_CHECK_CLOSE_FRACTION( value, 6.0*hour + week, 1.0E-9 );
}//BOOST_AUTO_TEST_CASE( test_weeks )


// The words for a week do not change what the other texts are read as
BOOST_AUTO_TEST_CASE( test_timesWithoutWeeks )
{
  for( const string txt : { "2 w", "2w 3 d", "2 weekdays", "2 weekend", "1 wky", "week", "2 we" } )
    BOOST_CHECK_THROW( stringToTimeDuration( txt ), std::exception );

  const vector<pair<string,double>> times{ {"P2W", 14.0*day}, {"P1Y2W3D", year + 17.0*day}, {"2 d", 2.0*day}, {"36 hr", 36.0*hour}, {"30 mins", 30.0*minute},
    {"5 m", 5.0*minute}, {"6 months", 6.0*month}, {"5 ms", 5.0*millisecond}, {"3 yrs 2 hrs", 3.0*year + 2.0*hour} };
  for( const pair<string,double> &time : times )
  {
    double value = -1.0;
    BOOST_CHECK_NO_THROW( value = stringToTimeDuration( time.first ) );
    BOOST_CHECK_MESSAGE( fabs(value - time.second) <= 1.0E-9*time.second, "'" << time.first << "' is " << value/second << " s" );
  }
}//BOOST_AUTO_TEST_CASE( test_timesWithoutWeeks )
