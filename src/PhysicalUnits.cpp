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
#include <string>
#include <cctype>
#include <algorithm>

#include <boost/regex.hpp>
#include <boost/date_time/posix_time/posix_time.hpp>

#include "SpecUtils/DateTime.h"
#include "SpecUtils/StringAlgo.h"
#include "InterSpec/PhysicalUnits.h"
#include "InterSpec/PhysicalUnitsLocalized.h"

using namespace std;

namespace PhysicalUnits
{
#define MU_CHARACTER_1 "\xCE\xBC"
#define MU_CHARACTER_2 "\xC2\xB5"
#define DIAERESIS_O  "\xC3\xB6"

#define DECIMAL_REGEX "\\s*[\\+\\-]?\\s*((\\d+(\\.\\d*)?)|(\\.\\d*))\\s*(?:[Ee][+\\-]?\\d+)?\\s*"
#define POS_DECIMAL_REGEX "\\s*\\+?\\s*((\\d+(\\.\\d*)?)|(\\.\\d*))\\s*(?:[Ee][+\\-]?\\d+)?\\s*"
#define DIST_UNITS_REGEX "(meters|meter|metres|metre|cms|cm|kms|km|mms|mm|um|nm|m|ft|feet|'|inches|inchs|inch|ins|in|\")"
#define METRIC_PREFIX_UNITS "m|M|k|g|G|t|T|u|" MU_CHARACTER_1 "|" MU_CHARACTER_2 "|p|n|f|milli|micro|pico|nano|femto|kilo|killo|mega|giga|tera|terra|peta"

#define PLUS_MINUS_REGEX "(\\xC2?\\xB1|\\+\\-\\s*|\\-\\+\\s*)"
// A unit has to be before the shorter ones it starts with (e.g., "ms" before "m"), for uses that do not match a whole text;
//  `PhysicalUnitsLocalized` relies on "years" being the first unit, and "ns" the last.
#define TIME_UNIT_REGEX "(years|year|yrs|yr|y|months|month|weeks|week|wks|wk|days|day|d|hours|hour|hrs|hr|h|minutes|minute|mins|min" \
                        "|(?:milli|micro|nano|pico)-*sec(?:ond)?s?|ms|m|seconds|second|secs|sec|s" \
                        "|us|" MU_CHARACTER_1 "s|" MU_CHARACTER_2 "s|ps|ns)"
#define HALF_LIFE_REGEX "(hl|halflife|halflives|half-life|half-lives|half lives|half lifes|half live|halflive|half life)"
#define ACTIVITY_UNIT_REGEX "(bq|becquerel|ci|cu|curie|c)"
#define ABSORBED_DOSE_UNIT_REGEX "(gray|Gy|gy|rad|erg|erg\\/g|erg per gram)"
#define EQUIVALENT_DOSE_UNIT_REGEX "(sievert|Sv|rem|roentgen|r" DIAERESIS_O "entgen)"

#define DURATION_REGEX "(\\+?\\d+:\\d\\d:\\d+(\\.\\d+)?)"
#define DURATION_REGEX_POS_NEG "([\\+\\-]?\\d+:\\d\\d:\\d+(\\.\\d+)?)"
#define ISO_8601_DURATION_REGEX "[\\-+]?[Pp](?!$)(\\d+(?:\\.\\d+)?[Yy])?(\\d+(?:\\.\\d+)?[Mm])?(\\d+(?:\\.\\d+)?[Ww])?(\\d+(?:\\.\\d+)?[Dd])?([Tt](?=\\d)(\\d+(?:\\.\\d+)?[Hh])?(\\d+(?:\\.\\d+)?[Mm])?(\\d+(?:\\.\\d+)?[Ss])?)?"
  
const char * const sm_distanceRegex
    = "^(((\\s*[+\\-]?\\s*0\\s*)|((" POS_DECIMAL_REGEX ")\\s*" DIST_UNITS_REGEX ")+\\s*))+$";
const char * const sm_distanceUnitOptionalRegex = "^("
"(((\\s*" DECIMAL_REGEX ")\\s*" DIST_UNITS_REGEX ")+\\s*)"
"|(\\s*" DECIMAL_REGEX "\\s*)"
")$";


const char * const sm_distanceUncertaintyRegex
   = "^\\s*((" POS_DECIMAL_REGEX "(\\(\\s*" PLUS_MINUS_REGEX POS_DECIMAL_REGEX "\\s*\\s*\\)\\s*)?" DIST_UNITS_REGEX ")"
     "|(" POS_DECIMAL_REGEX "(\\s*" PLUS_MINUS_REGEX POS_DECIMAL_REGEX "\\s*)?" DIST_UNITS_REGEX ")"
     "|(" POS_DECIMAL_REGEX "\\s*" DIST_UNITS_REGEX "(\\s*" PLUS_MINUS_REGEX POS_DECIMAL_REGEX "\\s*" DIST_UNITS_REGEX ")?)"
     "|(" POS_DECIMAL_REGEX "\\s*" DIST_UNITS_REGEX "(\\(\\s*" PLUS_MINUS_REGEX POS_DECIMAL_REGEX "\\s*" DIST_UNITS_REGEX "\\s*\\))?)"
     "|(" POS_DECIMAL_REGEX DIST_UNITS_REGEX "\\s*(\\(" PLUS_MINUS_REGEX POS_DECIMAL_REGEX "\\s*" DIST_UNITS_REGEX "+\\s*\\)\\s*)?)"
     "|(" POS_DECIMAL_REGEX DIST_UNITS_REGEX "\\s*(" PLUS_MINUS_REGEX POS_DECIMAL_REGEX "\\s*" DIST_UNITS_REGEX "+\\s*)?)"
      ")+\\s*$";
  
  
const char * const sm_distanceUncertaintyUnitsOptionalRegex
  = "^\\s*((" POS_DECIMAL_REGEX "(\\(\\s*" PLUS_MINUS_REGEX POS_DECIMAL_REGEX "\\s*\\s*\\)\\s*)?" DIST_UNITS_REGEX "?)"
  "|(" POS_DECIMAL_REGEX "(\\s*" PLUS_MINUS_REGEX POS_DECIMAL_REGEX "\\s*)?" DIST_UNITS_REGEX ")"
  "|(" POS_DECIMAL_REGEX "\\s*" DIST_UNITS_REGEX "?(\\s*" PLUS_MINUS_REGEX POS_DECIMAL_REGEX "\\s*" DIST_UNITS_REGEX "?)?)"
  "|(" POS_DECIMAL_REGEX "\\s*" DIST_UNITS_REGEX "?(\\(\\s*" PLUS_MINUS_REGEX POS_DECIMAL_REGEX "\\s*" DIST_UNITS_REGEX "?\\s*\\))?)"
  "|(" POS_DECIMAL_REGEX DIST_UNITS_REGEX "?\\s*(" PLUS_MINUS_REGEX POS_DECIMAL_REGEX "\\s*" DIST_UNITS_REGEX "?\\s*)?)"
  ")+\\s*$";
  
  //Non escaped version of regex is: "^(\s*\+?\d+(\.\d*)?(?:[Ee][+-]?\d+)?\s*(?:m|M|k|g|G|t|T|u|p|n|f|milli|micro|pico|nano|femto|kilo|mega|giga|terra)?[\s-]*([Bb][Qq]|[Bb][Ee][Cc][Qq][Uu][Ee][Rr][Ee][Ll]|[Cc][Ii]|[Cc][Uu]|[Cc][Uu][Rr][Ii][Ee]))?\s*$"
const char * const sm_activityRegex = "^(\\s*" POS_DECIMAL_REGEX "\\s*(?:(?:" METRIC_PREFIX_UNITS ")?[\\s-]*" ACTIVITY_UNIT_REGEX "))?\\s*$";
                                       

const char * const sm_absorbedDoseRegex = "^(\\s*" POS_DECIMAL_REGEX "\\s*(?:(?:" METRIC_PREFIX_UNITS ")?[\\s-]*" ABSORBED_DOSE_UNIT_REGEX "))?\\s*$";

const char * const sm_equivalentDoseRegex = "^(\\s*" POS_DECIMAL_REGEX "\\s*(?:(?:" METRIC_PREFIX_UNITS ")?[\\s-]*" EQUIVALENT_DOSE_UNIT_REGEX "))?\\s*$";

const char * const sm_activityUnitOptionalRegex
            = "^(\\s*" POS_DECIMAL_REGEX "\\s*"
              "(?:(?:" METRIC_PREFIX_UNITS ")?"
              "[\\s-]*"
              "([Bb][Qq]|[Bb][Ee][Cc][Qq][Uu][Ee][Rr][Ee][Ll]|[Cc][Ii]|[Cc]|[Cc][Uu]|[Cc][Uu][Rr][Ii][Ee]))?)?"
              "\\s*$";
  
const char * const sm_timeDurationRegex
  = "^(\\s*\\+?\\s*((" POS_DECIMAL_REGEX "\\s*" TIME_UNIT_REGEX "\\s*)|(" DURATION_REGEX "\\s*)\\s*)|(" ISO_8601_DURATION_REGEX "\\s*))+$";
  
// Note: (at least as of Wt 3.7.1) the RegEx validator expects the first match group to match the
//       entire string, not just a subset - so for example with an input string of "2.5 hl", we need
//       to keep this from matching with "2.5 h" (which given the half-live optional component is
//       last in the regex, will happen), so we force the the regex to have start at beginning of
//       input string, and go to the end of the string, which I guess we should do for any of the
//       WRegExpValidator's.
const char * const sm_timeDurationHalfLiveOptionalRegex
= "^(\\s*\\+?\\s*((" POS_DECIMAL_REGEX "\\s*" TIME_UNIT_REGEX "\\s*)"
  "|(" DURATION_REGEX "\\s*)"
  "|(" POS_DECIMAL_REGEX "\\s*" HALF_LIFE_REGEX "\\s*)"
  "|(0+(\\.0*)?)" //Allow the user to enter "0", or "0.000", with no time units
  "))+$";

const char * const sm_timeDurationHalfLiveOptionalPosOrNegRegex
   = "^\\s*((" DECIMAL_REGEX "\\s*" TIME_UNIT_REGEX "\\s*)"
     "|(" DURATION_REGEX_POS_NEG "\\s*)"
     "|(" DECIMAL_REGEX "\\s*" HALF_LIFE_REGEX "\\s*))+$";



const char * const sm_positiveDecimalRegex = POS_DECIMAL_REGEX;
  
const char * const sm_decimalRegex = DECIMAL_REGEX;

const char * const sm_thousandsCommaRegex = "(^|[^\\dA-Za-z.,])([1-9]\\d{0,2}(?:,\\d{3})+)(?![\\d,])";

const UnitNameValuePairV sm_lengthUnitNameValues{
  {"nm", nm},
  {"um", um},
  {"mm", mm},
  {"cm", cm},
  {"m", meter},
  {"km", 1.0E3*meter}
};
  
const UnitNameValuePairV sm_lengthUnitHtmlNameValues{
  {"nm", nm},
  {"&mu;m", um},
  {"mm", mm},
  {"cm", cm},
  {"m", meter},
  {"km", 1.0E3*meter}
};
    
  
const UnitNameValuePairV sm_activityUnitNameValues{
  {"uBq", 1.0E-6*bq},
  {"mBq", 1.0E-3*bq},
  {"bq", bq},
  {"kBq", kBq},
  {"MBq", MBq},
  {"GBq", GBq},
  {"TBq", TBq},
  {"fCi", fCi},
  {"pCi", pCi},
  {"nCi", nCi},
  {"microCi", microCi},
  {"mCi", mCi},
  {"ci", ci}
};

const UnitNameValuePairV sm_activityUnitHtmlNameValues{
  {"&mu;Bq", 1.0E-6*bq},
  {"mBq", 0.001*bq},
  {"bq", bq},
  {"kBq", kBq},
  {"MBq", MBq},
  {"GBq", GBq},
  {"TBq", TBq},
  {"fCi", fCi},
  {"pCi", pCi},
  {"nCi", nCi},
  {"&mu;Ci", microCi},
  {"mCi", mCi},
  {"ci", ci}
};

const UnitNameValuePairV sm_doseRateUnitHtmlNameValues{
  {"&mu;R/hr", (rem*1.0E-6)/hour},
  {"mR/hr", (rem*1.0E-3)/hour},
  {"R/hr", rem/hour},
  {"&mu;Sv/hr", (sievert*1.0E-6)/hour},
  {"mSv/hr", (sievert*1.0E-3)/hour},
  {"Sv/hr", sievert/hour}
};

namespace
{
  /** The value of a prefix of #METRIC_PREFIX_UNITS.

   Upper and lower case are only told apart for "m" and "M".  An upper-case "P" is refused, as it could be peta, or
   pico typed in capitals.
   */
  double metrix_prefix_value( const string &prefix )
  {
    if( prefix == "m" )
      return 1.0E-3;
    if( prefix == "M" )
      return 1.0E6;
    if( prefix == "p" )
      return 1.0E-12;
    
    const string lower = SpecUtils::to_lower_ascii_copy( prefix );
    if( lower == "" )
      return 1.0;
    if( lower == "f" || lower == "femto" )
      return 1.0E-15;
    if( lower == "pico" )
      return 1.0E-12;
    if( lower == "n" || lower == "nano" )
      return 1.0E-9;
    if( lower == "u" || lower == "micro" || lower == MU_CHARACTER_1 || lower == MU_CHARACTER_2 )
      return 1.0E-6;
    if( lower == "milli" )
      return 1.0E-3;
    if( lower == "k" || lower == "kilo" || lower == "killo" ) //"killo" is what the Units Converter used to say to type
      return 1.0E3;
    if( lower == "mega" )
      return 1.0E6;
    if( lower == "g" || lower == "giga" )
      return 1.0E9;
    if( lower == "t" || lower == "tera" || lower == "terra" )
      return 1.0E12;
    if( lower == "peta" )
      return 1.0E15;
    
    throw std::runtime_error( "Unrecognized prefix: '" + prefix + "'" );
  }//double metrix_prefix_value( const string &prefix )


  /** Converts the text matched by #DECIMAL_REGEX or #POS_DECIMAL_REGEX, which allow spaces within the number (e.g.,
   "+ 5" and "5 E3") that std::stod would fail, or stop, at.
   */
  double parse_number( string str )
  {
    str.erase( std::remove_if( begin(str), end(str), []( const char c ) -> bool {
      return isspace( static_cast<unsigned char>(c) );
    } ), end(str) );
    
    double value = 0.0;
    size_t num_used = 0;
    try
    {
      value = std::stod( str, &num_used );
    }catch( std::exception & )
    {
      num_used = 0;
    }
    
    if( !num_used || (num_used != str.size()) )
      throw std::runtime_error( "'" + str + "' is not a number" );
    
    return value;
  }//double parse_number( string str )


  /** The functions that read text call themselves for each further value (e.g., for "1m 2ft 3in"), so text with
   thousands of them would overflow the stack.
   */
  void check_text_length( const string &str )
  {
    if( str.size() > 256 )
      throw std::runtime_error( "Text with " + std::to_string(str.size()) + " characters is too long for a quantity" );
  }//void check_text_length( const string &str )
}//namespace



std::string removeThousandsCommas( const std::string &str )
{
  if( str.find(',') == string::npos )
    return str;
  
  static const boost::regex expression( sm_thousandsCommaRegex, boost::regex::ECMAScript );
  return boost::regex_replace( str, expression, []( const boost::smatch &match ) -> string {
    string number = match[2].str();
    number.erase( std::remove( begin(number), end(number), ',' ), end(number) );
    return match[1].str() + number;
  } );
}//std::string removeThousandsCommas( const std::string &str )


std::string printToBestLengthUnits( double length, int maxNpostDecimal,
                                    const double cm_definition )
{
  using namespace std;
  length *= cm / cm_definition;
  const double magnitude = fabs( length );  //the unit follows the magnitude; a negative keeps its sign

  char formatflag[32], buffer[64];
  snprintf(formatflag, sizeof(formatflag), "%%.%if %%s", maxNpostDecimal );

  if( magnitude < (1000.0 * nm) )
    snprintf(buffer, sizeof(buffer), formatflag, (length/nm), "nm" );
  else if( magnitude < (1000.0 * um) )
    snprintf(buffer, sizeof(buffer), formatflag, (length/um), "um" );
  else if( magnitude < (10.0 * mm) )
    snprintf(buffer, sizeof(buffer), formatflag, (length/mm), "mm" );
  else if( magnitude < (100.0 * cm) )
    snprintf(buffer, sizeof(buffer), formatflag, (length/cm), "cm" );
  else if( magnitude < (1000.0 * m) )
    snprintf(buffer, sizeof(buffer), formatflag, (length/m), "m" );
  else
    snprintf(buffer, sizeof(buffer), formatflag, (length/(1000.0*m)), "km" );

  return buffer;
}//std::string printToBestLengthUnits( ... )

std::string printToBestLengthUnitsCompact( double length, size_t sig_figs,
                                           const double cm_definition )
{
  using namespace std;
  length *= cm / cm_definition;

  // Same magnitude-based unit selection as printToBestLengthUnits, but the number is formatted
  //  with SpecUtils::printCompact (significant figures, trailing zeros trimmed) instead of a
  //  fixed number of decimals.
  const double magnitude = fabs( length );
  double value;
  const char *unit;
  if( magnitude < (1000.0 * nm) )      { value = length / nm;            unit = "nm"; }
  else if( magnitude < (1000.0 * um) ) { value = length / um;            unit = "um"; }
  else if( magnitude < (10.0 * mm) )   { value = length / mm;            unit = "mm"; }
  else if( magnitude < (100.0 * cm) )  { value = length / cm;            unit = "cm"; }
  else if( magnitude < (1000.0 * m) )  { value = length / m;             unit = "m";  }
  else                              { value = length / (1000.0 * m);  unit = "km"; }

  return SpecUtils::printCompact( value, sig_figs ) + " " + unit;
}//std::string printToBestLengthUnitsCompact( ... )

std::wstring printToBestLengthUnits( double length, double uncert,
                                     int maxNpostDecimal,
                                     const double cm_definition )
{
  using namespace std;
  length *= cm / cm_definition;
  uncert *= cm / cm_definition;
  const double magnitude = fabs( length );

  double unit = 1000.0*m;
  wstring unitLabel = L" km";

  if( magnitude < (1000.0 * nm) )
  {
    unit = nm;
    unitLabel = L" nm";
  }else if( magnitude < (1000.0 * um) )
  {
    unit = um;
    unitLabel = L" um";
  }else if( magnitude < (10.0 * mm) )
  {
    unit = mm;
    unitLabel = L" mm";
  }else if( magnitude < (100.0 * cm) )
  {
    unit = cm;
    unitLabel = L" cm";
  }else if( magnitude < (1000.0 * m) )
  {
    unit = m;
    unitLabel = L" m";
  }

  wstringstream txt;
  txt << setprecision(maxNpostDecimal) << fixed << (length/unit) << L" (\x00B1";
  if( ((uncert > 100.0*magnitude) || (uncert < magnitude/100.0)) && uncert!=0.0 )
    txt << setprecision(maxNpostDecimal) << scientific << (uncert/unit) << ")";
  else
    txt << setprecision(maxNpostDecimal) << fixed << (uncert/unit) << ")";
  txt << unitLabel;

  return txt.str();
}//std::string printToBestLengthUnits( ... )
  
  
std::string printToBestActivityUnits( double activity,
                                      int maxNpostDecimal,
                                      bool useCuries,
                                      double bq_definition )
{
  using namespace std;
  activity *= becquerel / bq_definition;

  char formatflag[32], buffer[64];
  const char *unitstr = useCuries ? "Ci" : "Bq";
  
  snprintf(formatflag, sizeof(formatflag), "%%.%if %%s%s", maxNpostDecimal, unitstr );
  

  if( useCuries )
    activity /= curie;
  else
    activity /= becquerel;
  const double magnitude = fabs( activity );  //the unit follows the magnitude; a negative keeps its sign

  if( activity == 0 )
    snprintf(buffer, sizeof(buffer), "0 %s", unitstr );
  else if( magnitude < 1.0E-12 )
    snprintf(buffer, sizeof(buffer), formatflag, (activity*1.0E15), "f" );
  else if( magnitude < 1.0E-9 )
    snprintf(buffer, sizeof(buffer), formatflag, (activity*1.0E12), "p" );
  else if( magnitude < 1.0E-6 )
    snprintf(buffer, sizeof(buffer), formatflag, (activity*1.0E9), "n" );
  else if( magnitude < 1.0E-3 )
    snprintf(buffer, sizeof(buffer), formatflag, (activity*1.0E6), "u" );
  else if( magnitude < 1.0 )
    snprintf(buffer, sizeof(buffer), formatflag, (activity*1.0E3), "m" );
  else if( magnitude < 1.0E3 )
    snprintf(buffer, sizeof(buffer), formatflag, activity, "" );
  else if( magnitude < 1.0E6 )
    snprintf(buffer, sizeof(buffer), formatflag, (activity*1.0E-3), "k" );
  else if( magnitude < 1.0E9 )
    snprintf(buffer, sizeof(buffer), formatflag, (activity*1.0E-6), "M" );
  else if( magnitude < 1.0E12 )
    snprintf(buffer, sizeof(buffer), formatflag, (activity*1.0E-9), "G" );
  else
    snprintf(buffer, sizeof(buffer), formatflag, (activity*1.0E-12), "T" );
  
  return buffer;
}//std::string printToBestActivityUnits(...)

  
std::string printToBestActivityUnitsWithUncert( double activity,
                                                 double uncert,
                                                 int maxNpostDecimal,
                                                 bool useCuries,
                                                 double bq_definition )
{
  using namespace std;
  activity *= becquerel / bq_definition;

  char formatflag[32], buffer[128];
  const char *unitstr = useCuries ? "Ci" : "Bq";
  
  snprintf(formatflag, sizeof(formatflag), "%%.%if ± %%.%if %%s%s", maxNpostDecimal, maxNpostDecimal, unitstr );
  
  
  if( useCuries )
    activity /= curie;
  else
    activity /= becquerel;
  const double magnitude = fabs( activity );  //the unit follows the magnitude; a negative keeps its sign
  
  if( activity == 0 && uncert == 0 )
    snprintf(buffer, sizeof(buffer), "0 ± 0 %s", unitstr );
  else if( magnitude < 1.0E-12 )
    snprintf(buffer, sizeof(buffer), formatflag, (activity*1.0E15), (uncert*1.0E15), "f" );
  else if( magnitude < 1.0E-9 )
    snprintf(buffer, sizeof(buffer), formatflag, (activity*1.0E12), (uncert*1.0E12), "p" );
  else if( magnitude < 1.0E-6 )
    snprintf(buffer, sizeof(buffer), formatflag, (activity*1.0E9), (uncert*1.0E9), "n" );
  else if( magnitude < 1.0E-3 )
    snprintf(buffer, sizeof(buffer), formatflag, (activity*1.0E6), (uncert*1.0E6), "u" );
  else if( magnitude < 1.0 )
    snprintf(buffer, sizeof(buffer), formatflag, (activity*1.0E3), (uncert*1.0E3), "m" );
  else if( magnitude < 1.0E3 )
    snprintf(buffer, sizeof(buffer), formatflag, activity, uncert, "" );
  else if( magnitude < 1.0E6 )
    snprintf(buffer, sizeof(buffer), formatflag, (activity*1.0E-3), (uncert*1.0E-3), "k" );
  else if( magnitude < 1.0E9 )
    snprintf(buffer, sizeof(buffer), formatflag, (activity*1.0E-6), (uncert*1.0E-6), "M" );
  else if( magnitude < 1.0E12 )
    snprintf(buffer, sizeof(buffer), formatflag, (activity*1.0E-9), (uncert*1.0E-9), "G" );
  else
    snprintf(buffer, sizeof(buffer), formatflag, (activity*1.0E-12), (uncert*1.0E-12), "T" );
  
  return buffer;
}//std::string printToBestActivityUnitsWithUncert(...)

std::string printToBestTimeUnits( double time,
                                  int maxDecimal,
                                  double second_definition )
{
  using namespace std;
  time *= second / second_definition;

  char formatflag[32], buffer[64];
  snprintf(formatflag, sizeof(formatflag), "%%.%if %%s", maxDecimal );
  
  if( time == 0.0 )
  {
    snprintf(buffer, sizeof(buffer), "%s", "0 s" );
  }else if( fabs(time) < second*1.0E-3 )
  {
    snprintf(buffer, sizeof(buffer), formatflag, (time*1.0E6/second), "us" );
  }else if( fabs(time) < second*0.1 )
  {
    snprintf(buffer, sizeof(buffer), formatflag, (time*1.0E3/second), "ms");
  }else if( fabs(time) < minute )
  {
    snprintf(buffer, sizeof(buffer), formatflag, (time/second), "s");
  }else if( fabs(time) > 1.0E3*year )
  {
    //The precision is now the number of significant figures: keep the digits before the decimal point
    snprintf(formatflag, sizeof(formatflag), "%%.%ig y", maxDecimal + 4 );
    snprintf(buffer, sizeof(buffer), formatflag, (time/year) );
  }else if( fabs(time) > 0.99*year )
  {
    snprintf(buffer, sizeof(buffer), formatflag, (time/year), "y");
  }else if( fabs(time) > 3.0*day )
  {
    snprintf(buffer, sizeof(buffer), formatflag, (time/day), "d");
  }else if( fabs(time) > 3.0*hour )
  {
    snprintf(buffer, sizeof(buffer), formatflag, (time/hour), "h");
  }else if( fabs(time) > 3.0*minute )
  {
    snprintf(buffer, sizeof(buffer), formatflag, (time/minute), "m");
  }else if( fabs(time) > 1.0*second )
  {
    snprintf(buffer, sizeof(buffer), formatflag, (time/second), "s");
  }else if( fabs(time) > 1.0*millisecond )
  {
    snprintf(buffer, sizeof(buffer), formatflag, (time/millisecond), "ms");
  }else if( fabs(time) > 1.0*microsecond )
  {
//#if ( defined(WIN32) || defined(UNDER_CE) || defined(_WIN32) || defined(WIN64) )
    const unsigned char utf8mus[] = { 0xCE, 0xBC, 0x73, 0 };
    snprintf(buffer, sizeof(buffer), formatflag, (time/microsecond), (char *)utf8mus );
//#else
//    snprintf(buffer, sizeof(buffer), formatflag, (time/microsecond), "&mu;s" );
//#endif
  }else if( fabs(time) > 1.0*picosecond )
  {
    snprintf(buffer, sizeof(buffer), formatflag, (time/picosecond), "ps");
  }else
  {
    snprintf(buffer, sizeof(buffer), formatflag, (time/second), "s");
  }
  /*
  else
  {
    //Less than 4 days we'll return time in the format 'hh:mm:ss.ss'
    const int nhour = static_cast<int>( floor( time / hour ) );
    time -= nhour*hour;
    const int nminute = static_cast<int>( floor( time / minute ) );
    time -= nminute*minute;
    const int nsec = static_cast<int>( floor( time / second ) );
    time -= nsec*second;

    //Need to round the fractional seconds to nearest number of ticks
    typedef boost::posix_time::time_duration::tick_type tick_type;
    const double mult = std::pow(10.0,static_cast<double>(maxDecimal));
    tick_type ticks = boost::posix_time::time_duration::ticks_per_second();
    const int count = static_cast<int>( floor(time*mult*ticks+0.5) / mult );
  
    boost::posix_time::time_duration duration( nhour, nminute, nsec, count );
    string durstr = boost::posix_time::to_simple_string( duration );
  
    //Get rid of unwanted decimals (they should be all zeros from rounding above)
    const size_t pos = durstr.find_last_of( '.' );
    if( pos != string::npos )
      durstr = durstr.substr( 0, min(size_t(pos+maxDecimal+1), durstr.size()) );
    
    snprintf(buffer, sizeof(buffer), "%s", durstr.c_str() );
  }
   */
  
  return buffer;
}//printToBestTimeUnits(...)


int numDecimalsToKeepTime( const double time )
{
  for( int num_decimal = 2; num_decimal < 10; num_decimal += 2 )
  {
    try
    {
      if( fabs( stringToTimeDuration( printToBestTimeUnits( time, num_decimal ) ) - time ) <= 1.0E-6*fabs(time) )
        return num_decimal;
    }catch( std::exception & )
    {
      return 2; // Not a time that can be read back; e.g., infinity
    }
  }//for( loop over number of decimals )
  
  return 10;
}//int numDecimalsToKeepTime( const double time )

  
std::string printToBestMassUnits( const double mass,
                                   const int maxDecimal,
                                   const double gram_definition )
{
  const double mass_grams = mass / gram_definition;
  
  if( IsInf(mass_grams) || IsNan(mass_grams) )
    return "Nan";
  const double magnitude = fabs( mass_grams );  //the unit follows the magnitude; a negative keeps its sign
  
  char formatflag[32], massstr[64];
  snprintf(formatflag, sizeof(formatflag), "%%.%if %%s", maxDecimal );
  
  if( magnitude < 1.0E-9 )
    snprintf( massstr, sizeof(massstr), formatflag, (1.0E12 * mass_grams), "pg" );
  else if( magnitude < 1.0E-6 )
    snprintf( massstr, sizeof(massstr), formatflag, (1.0E9 * mass_grams), "ng" );
  else if( magnitude < 1.0E-3 )
    snprintf( massstr, sizeof(massstr), formatflag, (1.0E6 * mass_grams), "ug" );
  else if( magnitude < 1.0E0 )
    snprintf( massstr, sizeof(massstr), formatflag, (1.0E3 * mass_grams), "mg" );
  else if( magnitude < 1.0E3 )
    snprintf( massstr, sizeof(massstr), formatflag, (1.0E0 * mass_grams), "g" );
  else// if( mass_grams < 1.0E6 )
    snprintf( massstr, sizeof(massstr), formatflag, (1.0E-3 * mass_grams), "kg" );
  //      else
  //      snprintf( massstr, sizeof(massstr), "%.4g g", mass_grams );

  return massstr;
}//std::string printToBestMassUnits(...)
  
  
  
string printToBestEquivalentDoseRateUnits( double dose, const int maxNpostDecimal,
                             const bool useSievert, const double sievertPerHourDefinition )
{
  dose *= (sievert/hour) / sievertPerHourDefinition;
  
  char formatflag[32], buffer[64];
  const char *unitstr = useSievert ? "sv/hr" : "rem/hr";
  
  snprintf(formatflag, sizeof(formatflag), "%%.%if %%s%s", maxNpostDecimal, unitstr );
  
  
  if( useSievert )
    dose /= (sievert/hour);
  else
    dose /= (rem/hour);
  const double magnitude = fabs( dose );  //the unit follows the magnitude; a negative keeps its sign
  
  if( magnitude < 1.0E-6 )
    snprintf(buffer, sizeof(buffer), formatflag, (dose*1.0E9), "n" );
  else if( magnitude < 1.0E-3 )
    snprintf(buffer, sizeof(buffer), formatflag, (dose*1.0E6), "u" );
  else if( magnitude < 1.0 )
    snprintf(buffer, sizeof(buffer), formatflag, (dose*1.0E3), "m" );
  else if( magnitude < 1.0E3 )
    snprintf(buffer, sizeof(buffer), formatflag, dose, "" );
  else if( magnitude < 1.0E6 )
    snprintf(buffer, sizeof(buffer), formatflag, (dose*1.0E-3), "k" );
  else
    snprintf(buffer, sizeof(buffer), formatflag, (dose*1.0E-6), "M" );
  
  return buffer;
}//string printToBestEquivalentDoseRateUnits(...)


std::string printToBestEquivalentDoseUnits( double dose, const int maxNpostDecimal,
                                            const bool use_sievert,
                                            const double sievert_definition )
{
  dose *= sievert / sievert_definition;
  
  char formatflag[32], buffer[64];
  const char *unitstr = use_sievert ? "sv" : "rem";
  
  snprintf(formatflag, sizeof(formatflag), "%%.%if %%s%s", maxNpostDecimal, unitstr );
  
  dose /= (use_sievert ? sievert : rem);
  const double magnitude = fabs( dose );  //the unit follows the magnitude; a negative keeps its sign
  
  if( magnitude < 1.0E-6 )
    snprintf(buffer, sizeof(buffer), formatflag, (dose*1.0E9), "n" );
  else if( magnitude < 1.0E-3 )
    snprintf(buffer, sizeof(buffer), formatflag, (dose*1.0E6), "u" );
  else if( magnitude < 1.0 )
    snprintf(buffer, sizeof(buffer), formatflag, (dose*1.0E3), "m" );
  else if( magnitude < 1.0E3 )
    snprintf(buffer, sizeof(buffer), formatflag, dose, "" );
  else if( magnitude < 1.0E6 )
    snprintf(buffer, sizeof(buffer), formatflag, (dose*1.0E-3), "k" );
  else
    snprintf(buffer, sizeof(buffer), formatflag, (dose*1.0E-6), "M" );
  
  return buffer;
}//printToBestEquivalentDoseUnits(...)


std::string printToBestAbsorbedDoseUnits( double dose, const int maxNpostDecimal,
                                          const bool use_gray, const double gray_definition )
{
  dose *= gray / gray_definition;
  
  char formatflag[32], buffer[64];
  const char *unitstr = use_gray ? "Gy" : "rad";
  
  snprintf(formatflag, sizeof(formatflag), "%%.%if %%s%s", maxNpostDecimal, unitstr );
  
  dose /= (use_gray ? gray : rad);
  const double magnitude = fabs( dose );  //the unit follows the magnitude; a negative keeps its sign
  
  if( magnitude < 1.0E-6 )
    snprintf(buffer, sizeof(buffer), formatflag, (dose*1.0E9), "n" );
  else if( magnitude < 1.0E-3 )
    snprintf(buffer, sizeof(buffer), formatflag, (dose*1.0E6), "u" );
  else if( magnitude < 1.0 )
    snprintf(buffer, sizeof(buffer), formatflag, (dose*1.0E3), "m" );
  else if( magnitude < 1.0E3 )
    snprintf(buffer, sizeof(buffer), formatflag, dose, "" );
  else if( magnitude < 1.0E6 )
    snprintf(buffer, sizeof(buffer), formatflag, (dose*1.0E-3), "k" );
  else
    snprintf(buffer, sizeof(buffer), formatflag, (dose*1.0E-6), "M" );
  
  return buffer;
}//printToBestEquivalentDoseUnits(...)



std::string printToBestSpecificActivityUnits( double actPerMass,
                                               const int numSignificantFigures,
                                               const bool useCurie )
{
  //This is something barely more than a minimum viable function for printing
  //  out specific activity.  Issues remaining that should be checked at least
  //  are:
  //  - The activity units are modified first before mass units (e.g., kCi/g
  //    output instead of Ci/kg).  Is this the convention people normally use?
  //    Or is there a standardized convention for this?
  //  - Rounding has only kinda been tested on macOS, and not Linux or Windows
  //  - The mega, giga, and tera activity prefixes are currently fully spelled
  //    out, and all other prefixes us just one letter abreviations (k, m, u, n,
  //    p) - this should probably be made consistent.
  //  - Could use some better tests implemented.
  
  char formatflag[64], buffer[64];
  string numerator_unitstr = useCurie ? "Ci" : "Bq";
  string denominator_unitstr = "g";
  
  actPerMass /= (useCurie ? curie : becquerel);
  actPerMass *= gram;
  
  //Get the exponent
  double order = std::floor( std::log10(actPerMass) );
  
  //Define some ranges on power of 10 of the input were we will try to adjust
  //  to reasonable units.  Outside this range we'll use scientific notation and
  //  Ci/g or Bq/g.
  const int min_order_adjust = -15;
  const int max_order_adjust = 15;
  
  double value = actPerMass;
  
  if( order <= min_order_adjust )
  {
    //Do nothing, we will put value in scientific notation in Ci/g
  }else if( order < -10 )
  {
    numerator_unitstr = "p" + numerator_unitstr;
    value /= 1.0E-12;
  }else if( order < -7 )
  {
    numerator_unitstr = "n" + numerator_unitstr;
    value /= 1.0E-9;
  }else if( order < -4 )
  {
    numerator_unitstr = "u" + numerator_unitstr;
    value /= 1.0E-6;
  }else if( order < 0 )
  {
    numerator_unitstr = "m" + numerator_unitstr;
    value /= 1.0E-3;
  }else if( order < 3 )
  {
    
  }else if( order < 6 )
  {
    numerator_unitstr = "k" + numerator_unitstr;
    value /= 1.0E3;
  }else if( order < 9 )
  {
    numerator_unitstr = "mega-" + numerator_unitstr;
    value /= 1.0E6;
  }else if( order < 12 )
  {
    numerator_unitstr = "giga-" + numerator_unitstr;
    value /= 1.0E9;
  }else if( order < max_order_adjust )
  {
    numerator_unitstr = "tera-" + numerator_unitstr;
    value /= 1.0E12;
  }
  
  order = std::floor( std::log10(value) );
  
  if( order <= min_order_adjust )
  {
    //Do nothing, we will put value in scientific notation in Ci/g
  }else if( order < 0 )
  {
    denominator_unitstr = "kg";
    value /= 1.0E-3;
  }else if( order < 3 )
  {
    
  }else if( order < 6 )
  {
    denominator_unitstr = "mg";
    value /= 1.0E3;
  }else if( order < 9 )
  {
    denominator_unitstr = "ug";
    value /= 1.0E6;
  }else if( order < 12 )
  {
    denominator_unitstr = "ng";
    value /= 1.0E9;
  }else if( order < max_order_adjust )
  {
    denominator_unitstr = "pg";
    value /= 1.0E12;
  }
  
  if( order > min_order_adjust && order < max_order_adjust )
  {
    order = std::ceil( std::fabs(std::log10(value)) );
    const int ndecimals = std::max( numSignificantFigures - static_cast<int>(order), 0 );
    snprintf( formatflag, sizeof(formatflag), "%%.%if %s/%s",
              ndecimals, numerator_unitstr.c_str(), denominator_unitstr.c_str() );
  }else
  {
    value = actPerMass;
    numerator_unitstr = useCurie ? "Ci" : "Bq";
    denominator_unitstr = "g";
    snprintf( formatflag, sizeof(formatflag), "%%.%ig %s/%s",
             numSignificantFigures, numerator_unitstr.c_str(), denominator_unitstr.c_str() );
  }
  
  snprintf( buffer, sizeof(buffer), formatflag, value );
  
  return buffer;
}//printToBestSpecificActivityUnits(...)
  
  
double stringToTimeDuration( std::string str, double second_def )
{
  return stringToTimeDurationPossibleHalfLife( str, -1.0, second_def );
}//double stringToTimeDuration( std::string str, double second_def )
  

double stringToTimeDurationPossibleHalfLife( std::string str,
                                             const double hl,
                                             double second_def )
{
  double time_dur = 0.0;

  if( second_def <= 0.0 )
    throw runtime_error( "Second definition must be larger than zero" );
  
  check_text_length( str );
  str = PhysicalUnitsLocalized::removeTypedThousandsCommas( str );
  
  SpecUtils::trim( str );
  SpecUtils::to_lower_ascii( str );
  
  while( str.find("+ ") != string::npos )
    SpecUtils::ireplace_all(str, "+ ", "+" );
  while( str.find("- ") != string::npos )
    SpecUtils::ireplace_all(str, "- ", "-" );

  const size_t colonpos = str.find(":");
  if( colonpos != std::string::npos )
  {
    size_t startpos, endpos;
    for( startpos = colonpos; startpos > 0; --startpos )
      if( isspace(str[startpos-1]) )
        break;
    for( endpos = colonpos; endpos < str.size(); ++endpos )
      if( isspace(str[endpos]) )
        break;
    
    
    string durstr = str.substr( startpos, endpos-startpos );
    str = str.substr(0,startpos) + str.substr(endpos);
    time_dur += SpecUtils::delimited_duration_string_to_seconds( durstr );
    
    //SpecUtils::trim( str );
    //boost::posix_time::time_duration dur;
    //dur = boost::posix_time::duration_from_string( durstr );
    //if( dur.is_special() )
    //  throw runtime_error( "stringToTimeDuration(...): couldnt translate '"
    //                        + durstr + "' to a format like '23:59:59.000'" );
    //time_dur = (1.0E-6 * dur.total_microseconds() * second_def);
    if( str.length() )
      time_dur += stringToTimeDurationPossibleHalfLife( str, hl, second_def );
    
    return time_dur;
  }//if( str.find(":") != std::string::npos )

  
  //if( (hl<=0.0) && (str.size()>2)
  //    && (str[0]=='p' || ((str[0]=='+' || str[0]=='-') && str[0]=='p') ) )
  if( str.find('p') != string::npos )
  {
    //extended format of ISO 8601, i.e., PnYnMnDTnHnMnS,
    //  ex 'P1Y2M2W3DT10H30M10.1S', '-P1347M', 'PT1M'
    
    boost::smatch matches;
    boost::regex expression( ISO_8601_DURATION_REGEX );
    if( boost::regex_search( str, matches, expression ) )
    {
      assert( matches.size() == 9 );
      //for( size_t i = 0; i < matches.size(); ++i )
      //  cout << "Match[" << i << "] = '" << matches[i] << "'" << endl;
      //For: 'P1Y2M2W3DT10H30M10.1S'
      //matches[0] = 'P1Y2M2W3DT10H30M10.1S'
      //matches[1] = '1y'
      //matches[2] = '2m'
      //matches[3] = '2w'
      //matches[4] = '3d'
      //matches[5] = 'T10H30M10.1S'
      //matches[6] = '10h'
      //matches[7] = '30m'
      //matches[8] = '10.1s'
      double iso_dur = 0.0;
      const int nfields = std::min( 9, static_cast<int>(matches.size()) );
      for( int i = 1; i < nfields; ++i )
      {
        string valstr = matches[i].str();
        if( i==5 || (valstr.size() <= 1) )
          continue;
        
        valstr = valstr.substr(0,valstr.size()-1);
        double val = std::stod( valstr );  //could throw, if our regex is messed up
        
        switch( i )
        {
          case 1: val *= PhysicalUnits::year;    break;
          case 2: val *= PhysicalUnits::month;   break;
          case 3: val *= 7.0*PhysicalUnits::day; break;
          case 4: val *= PhysicalUnits::day;     break;
          case 6: val *= PhysicalUnits::hour;    break;
          case 7: val *= PhysicalUnits::minute;  break;
          case 8: val *= PhysicalUnits::second;  break;
        }
        
        iso_dur += val;
      }//for( size_t i = 1; i < 10; ++i )
      
      const string fullmatch = matches[0].str();
      assert( fullmatch.size() > 0 );
      
      if( fullmatch[0] == '-' )
        iso_dur *= -1.0;
      
      if( fullmatch.size() > 1 ) //protect against regex just matching "p"
      {
        time_dur += iso_dur;
      
        if( str.size() == fullmatch.size() )
        return time_dur;
        
        const size_t startpos = str.find( fullmatch );
        if( startpos != string::npos )  //should always be true, but jic
        {
          str.erase( begin(str)+startpos, begin(str)+startpos+fullmatch.size() );
          SpecUtils::trim( str );
          if( str.find(',') != string::npos )  //the comma of "PT1,500S" is a decimal one
            throw runtime_error( "Time durations like '" + fullmatch + "' can not have a comma" );
          if( !str.empty() )
            time_dur += stringToTimeDurationPossibleHalfLife( str, hl, second_def );
        }
        
        return time_dur;
      }//if( fullmatch.size() > 1 )
    }//if( boost::regex_match( str, matches, expression ) )
    //If not a required format, keep trying.
  }//if( str.size()>2 && (str[0]=='p' || ((str[0]=='+' || str[0]=='-') && str[0]=='p') )  )
  
  

  const string time_regex ="\\s*((\\+|\\-)?((\\d+(\\.\\d*)?)|(\\.\\d*))(?:[Ee][+\\-]?\\d+)?)"
                            "\\s*(" TIME_UNIT_REGEX "|" HALF_LIFE_REGEX ")"
                            "\\s*((\\+|\\-)?(((\\d+(\\.\\d*)?)|(\\.\\d*)).*))?";
  
  boost::smatch matches;
  boost::regex expression( time_regex );
  if( boost::regex_match( str, matches, expression ) )
  {
    //for( size_t i = 0; i < matches.size(); ++i )
      //cerr << "stringToTimeDuration Match " << i << " is " << string( matches[i].first, matches[i].second ) << endl;
    
    string number = string( matches[1].first, matches[1].second );
    string letters = string( matches[7].first, matches[7].second );
    SpecUtils::trim( number );
    SpecUtils::trim( letters );
    SpecUtils::to_lower_ascii( letters );
    
    double value;
    if( !(stringstream(number) >> value) )
      throw std::runtime_error( "Unable to convert '" + number + "' to a number" );
    
    double unit = 0.0;
    if( SpecUtils::starts_with(letters, "ps" )
       || SpecUtils::starts_with(letters, "pico" ) )
      unit = second * 1.0E-12;
    else if( SpecUtils::starts_with(letters, "ns" )
        || SpecUtils::starts_with(letters, "nano" ) )
      unit = second * 1.0E-9;
    else if( SpecUtils::starts_with(letters, "us" )
        || SpecUtils::starts_with(letters, "micro" )
        || SpecUtils::starts_with(letters, MU_CHARACTER_1 )
        || SpecUtils::starts_with(letters, MU_CHARACTER_2 ) )
      unit = second * 1.0E-6;
    else if( SpecUtils::starts_with(letters, "ms" )
        || SpecUtils::starts_with(letters, "mS" )
        || SpecUtils::starts_with(letters, "milli" ) )
      unit = second * 1.0E-3;
    else if( SpecUtils::starts_with(letters, "s" ) )
      unit = second;
    else if( (letters=="m") || SpecUtils::contains(letters, "min" )  )
      unit = minute;
    else if( letters=="h"
             || SpecUtils::contains(letters, "hour" )
             || SpecUtils::contains(letters, "hr" ) )
      unit = hour;
    else if( letters=="d" || SpecUtils::contains(letters, "day" ) )
      unit = day;
    else if( SpecUtils::starts_with(letters, "w" ) )
      unit = 7.0*day;
    else if( SpecUtils::starts_with(letters, "month" ) )
      unit = month;
    else if( letters=="y"
             || SpecUtils::contains(letters, "yr" )
             || SpecUtils::contains(letters, "year" ) )
      unit = year;
    else if( SpecUtils::starts_with(letters, "h" ) && (hl > 0.0) )  //the regex hopefully makes sure
      unit = hl;
    else
    {
      std::string msg = "cant identify label '";
      msg += letters + "' as a unit of time";
      //std::cerr << msg << endl;
      throw runtime_error( msg );
    }

    time_dur += value*unit*(second_def/second);

    if( matches[10].length() > 0 )
      time_dur += stringToTimeDurationPossibleHalfLife( matches[10], hl, second_def );
  }else
  {
    //If we are here, it may be the case the user didnt enter any units
    //  which is okay only if they mean for zero time, so well check
    //  for that case, and if not throw an exception.
    const string zero_regex ="(?|\\+|\\-)?0+(?|\\.0*)*";
    boost::smatch zeromatches;
    boost::regex xeroexpression( zero_regex );
    if( boost::regex_match( str, zeromatches, xeroexpression ) )
      time_dur = 0.0;
    else
      throw runtime_error( "stringToTimeDuration(...): could not translate '"
                                + str + "' to a time");
  }//if( match regex ) / else

  return time_dur;
}//double stringToTimeDuration( std::string str, double second_def )
  
  
//stringToActivity(...): Takes a user string, and attempts to interpret
//  if as an activity.  Ex. '52.3 bq', '88 MCi', etc
//  throws std::runtime_error on failure
double stringToActivity( std::string str, double bq_def )
{
  str = PhysicalUnitsLocalized::removeTypedThousandsCommas( str );
  SpecUtils::trim( str );
  
  // Letters after the unit are ignored (e.g., "5 curies"), except after a lone "c", which is how GADRAS writes curie
  //  (e.g., "10uC").
  boost::smatch mtch;
  static const boost::regex expr( "(" POS_DECIMAL_REGEX ")(" METRIC_PREFIX_UNITS ")?[\\s\\-]*((?:bq|bec|ci|cu)[a-z \\-]*|c)",
                                  boost::regex::ECMAScript|boost::regex::icase );
  if( !boost::regex_match( str, mtch, expr ) )
    throw std::runtime_error( "'" + str + "' is not appropriate activity string" );
  
  assert( mtch.size() == 8 );
  const string prefix = mtch[6].str();
  const string letters = mtch[7].str();
  
  const bool hasb = (SpecUtils::icontains(letters, "bq" ) || SpecUtils::icontains(letters, "bec" ));
  const bool hasc = (SpecUtils::icontains(letters, "ci" ) || SpecUtils::icontains(letters, "cu" )
                      || SpecUtils::iequals_ascii(letters, "c" ));
  if( hasb == hasc )
    throw runtime_error( "didnt contain unit specification (bq or ci) in '" + letters + "'" );
  
  // "PBq" is peta-becquerel, but no source is a peta-curie, so "PCi" is taken as pico-curie typed in capitals.
  double unit = (prefix != "P") ? metrix_prefix_value( prefix ) : (hasb ? 1.0E15 : 1.0E-12);
  unit *= hasb ? becquerel : curie;
  
  return parse_number( mtch[1].str() ) * unit * bq_def / becquerel;
}//double stringToActivity( std::string str, double bq_def )



/** Implements #stringToDistance; `ignore_bad_end` is for #savedDistanceText. */
static double parse_distance( std::string str, const double cm_definition, const bool ignore_bad_end )
{
  check_text_length( str );
  
  double distance = 0.0;

  string::size_type openParan = str.find( '(' );
  while( openParan != string::npos )
  {
    const string::size_type closeParan = str.find( ')', openParan );
    if( closeParan == string::npos )
      break;
    str = str.substr( 0, openParan ) + str.substr( closeParan + 1 );
    openParan = str.find( '(', openParan );
  }//while( openParan != string::npos )
  
  const char * const regex_str
  = "\\s*(([+\\-]?\\s*0\\s*)|(((" POS_DECIMAL_REGEX ")\\s*(" DIST_UNITS_REGEX "))(\\s*" POS_DECIMAL_REGEX ".+)*\\s*))";
  
  // Only made once, as that takes much longer than a match, and MakeDrfCalc tries many parts of a text
  static const boost::regex expression( regex_str, boost::regex::ECMAScript|boost::regex::icase );
  boost::smatch matches;

  if( !boost::regex_match( str, matches, expression ) )
  {
    char msg[128];
    snprintf(msg, sizeof(msg), "'%s' is an invalid distance", str.c_str() );
    //cerr << endl << msg << endl;
    throw std::runtime_error( msg );
  }//if( we dont have a match )

  //cout << "\nstringToDistance - str='" << str << "':\n";
  //for( size_t i = 0; i < matches.size(); ++i )
  //  cerr << "\tMatch " << i << " is '" << string( matches[i].first, matches[i].second ) << "'" << endl;
  
  string floatstr( matches[5].first, matches[5].second );
  string unitstr( matches[10].first, matches[10].second );
  const string leftover = SpecUtils::trim_copy( string(matches[12].first, matches[12].second) );
  SpecUtils::trim( unitstr );
  SpecUtils::to_lower_ascii( unitstr );
  
  // We will allow the input string of "0", with no units
  if( (matches[2].first != matches[2].second) && unitstr.empty() && leftover.empty() )
  {
    assert( matches[4].second == matches[4].first );
    assert( matches[5].second == matches[5].first );
    assert( matches[6].second == matches[6].first );
    //.... all the way through 16
    return 0.0;
  }

  double unitval = 0.0;
  if( SpecUtils::starts_with( unitstr, "met" ) ) unitval = m;  //"meter", "meters", "metre", or "metres"
  else if( unitstr == "cm" || unitstr == "cms" )  unitval = cm;
  else if( unitstr == "km" || unitstr == "kms" )  unitval = 1000.0*m;
  else if( unitstr == "mm" || unitstr == "mms" )  unitval = mm;
  else if( unitstr == "um" )     unitval = 0.001*mm;
  else if( unitstr == "nm" )     unitval = 0.000001*mm;
  else if( unitstr == "m" )      unitval = m;
  else if( unitstr == "ft" )     unitval = 12.0*2.54*cm;
  else if( unitstr == "'" )      unitval = 12.0*2.54*cm;
  else if( unitstr == "feet" )   unitval = 12.0*2.54*cm;
  else if( unitstr == "in" || unitstr == "ins" )  unitval = 2.54*cm;
  else if( unitstr == "\"" )     unitval = 2.54*cm;
  else if( unitstr == "i" )      unitval = 2.54*cm;
  else if( unitstr == "in" )     unitval = 2.54*cm;
  else if( unitstr == "inch" )   unitval = 2.54*cm;
  else if( unitstr == "inchs" )  unitval = 2.54*cm;
  else if( unitstr == "inches" ) unitval = 2.54*cm;
  else if( unitstr == "attoparsec" )  unitval = 3.086*cm;
  else if( unitstr == "attoparsecs" ) unitval = 3.086*cm;
  
//  else assert(0);

  unitval *= (cm_definition / cm);

  distance = parse_number( floatstr );
  distance *= unitval;

  //if there are characters past what we needed for a match, they must be
  //  another distance string (ex. not the "10" of "5' 10"), so add them on
  if( !leftover.empty() )
  {
    try
    {
      distance += parse_distance( leftover, cm_definition, ignore_bad_end );
    }catch( std::exception & )
    {
      if( !ignore_bad_end )
        throw;
    }
  }//if( !leftover.empty() )

//  cerr << str << " = " << distance/cm_definition << " cm, or "
//       << distance/cm_definition/2.54 << " inches" << endl;

  return distance;
}//double parse_distance(...)


double stringToDistance( std::string str, double cm_definition )
{
  return parse_distance( PhysicalUnitsLocalized::removeTypedThousandsCommas( str ), cm_definition, false );
}//double stringToDistance( std::string str )


std::string savedDistanceText( const std::string &str )
{
  try
  {
    stringToSignedDistance( str );
    return str;
  }catch( std::exception & )
  {
  }
  
  return printToBestLengthUnitsCompact( parse_distance( str, cm, true ), 9 );
}//std::string savedDistanceText( const std::string &str )


double stringToSignedDistance( const std::string &str, const double cm_definition )
{
  string trimmed = str;
  SpecUtils::trim( trimmed );
  if( !trimmed.empty() && ((trimmed[0] == '-') || (trimmed[0] == '+')) )
  {
    const double magnitude = stringToDistance( trimmed.substr( 1 ), cm_definition );
    return (trimmed[0] == '-') ? -magnitude : magnitude;
  }
  return stringToDistance( trimmed, cm_definition );
}//double stringToSignedDistance(...)


double stringToAbsorbedDose( const std::string &orig_str, const double gray_definition )
{
  /*
  //A poor-persons test for this function:
  std::cout << "Doses:" << std::endl;
  const std::vector<std::string> dosestr = {"1 rad", "1.123 gray", "1.1E-3 Gy", "1.1krad", "1urad",
    "10.2uGy", "10.1gy", "10.2uGy", "1.4gy 20 rad", "8\xCE\xBCgy", "8.1 \xCE\xBCgy", "8\xCE\xBCrad",
    "1.2 gray", "1.23gy", "100 urad", "100 mrad", "100 milli-rad", "100 millirad", "13 erg/g", "1 gray 1 Gy"
  };
  for( const std::string str : dosestr )
  {
    const double val = PhysicalUnits::stringToAbsorbedDose( str );
    std::cout << "\t\"" << str << "\" --> " << PhysicalUnits::printToBestAbsorbedDoseUnits(val,4,true)
              << " and " << PhysicalUnits::printToBestAbsorbedDoseUnits(val,4,false) << std::endl;
  }
  */
  
  check_text_length( orig_str );
  const string str = PhysicalUnitsLocalized::removeTypedThousandsCommas( orig_str );
  
  const string regex_str = "(" POS_DECIMAL_REGEX ")"
                           "(" METRIC_PREFIX_UNITS ")?"
                           "\\s*\\-*\\s*"
                           ABSORBED_DOSE_UNIT_REGEX
                           "\\s*(" POS_DECIMAL_REGEX ".+)?";
  
  boost::smatch matches;
  boost::regex expression( regex_str, boost::regex::ECMAScript|boost::regex::icase );

  if( !boost::regex_match( str, matches, expression ) )
  {
    char msg[128];
    snprintf(msg, sizeof(msg), "'%s' is not an absorbed dose", str.c_str() );
    //cerr << endl << msg << endl;
    throw std::runtime_error( msg );
  }//if( we dont have a match )

  //cout << endl << endl;
  //for( size_t i = 0; i < matches.size(); ++i )
  //  cerr << "stringToDistance Match " << i << " is " << string( matches[i].first, matches[i].second ) << endl;
  
  string floatstr( matches[1].first, matches[1].second );
  string prefix( matches[6].first, matches[6].second );
  string unitstr( matches[7].first, matches[7].second );
  string trailingstr( matches[8].first, matches[8].second );
  SpecUtils::trim( prefix );  //These trims may not be necassary, but whatever
  SpecUtils::trim( unitstr );
  SpecUtils::to_lower_ascii( unitstr );
  SpecUtils::trim( trailingstr );
  
  //cout << "\n\"" << str << "\" : {number->" << floatstr << ", prefix->" << prefix
  //     << ", unit->" << unitstr << ", trailing->" << trailingstr << "}" << endl;
  
  double unitval = 0.0;
  if( unitstr == "gray" || unitstr == "gy" )     unitval = gray;
  else if( unitstr == "rad" )                    unitval = rad;
  else if( SpecUtils::contains(unitstr, "erg") ) unitval = gray * 1.0E-04;
  else
    throw runtime_error( "Unexpeced absorbed dose unit: '" + unitstr + "'" );

  double dose = unitval * parse_number( floatstr );
  dose *= metrix_prefix_value( prefix );
  dose *= (gray_definition / gray);

  //if there are characters past what we needed for a match, they must be
  //  another dose string, so add them on
  if( !trailingstr.empty() )
    dose += stringToAbsorbedDose( trailingstr, gray_definition );

  return dose;
}//double stringToAbsorbedDose( std::string str, double gray_definition );


double stringToEquivalentDose( const std::string &orig_str, const double sievert_definition )
{
  /*
   //A poor-persons test for this function:
   std::cout << "\n\nEquivalent Doses:" << std::endl;
   const std::vector<std::string> equivdosestr = { "1.2 sv", "1.23 urem", "100 kilo-rem", "1 gigasv",
     "1gsv", "1.2mrem", "1.2Mrem"
   };
   for( const std::string str : equivdosestr )
   {
     const double val = PhysicalUnits::stringToEquivalentDose( str );
     std::cout << "\t\"" << str << "\" --> " << PhysicalUnits::printToBestEquivalentDoseUnits(val,4,true)
               << " and " << PhysicalUnits::printToBestEquivalentDoseUnits(val,4,false) << std::endl;
   }
   */
  check_text_length( orig_str );
  const string str = PhysicalUnitsLocalized::removeTypedThousandsCommas( orig_str );
  
  const string regex_str = "(" POS_DECIMAL_REGEX ")"
                           "(" METRIC_PREFIX_UNITS ")?"
                           "\\s*\\-*\\s*"
                           EQUIVALENT_DOSE_UNIT_REGEX
                           "\\s*(" POS_DECIMAL_REGEX ".+)?";
  
  boost::smatch matches;
  boost::regex expression( regex_str, boost::regex::ECMAScript|boost::regex::icase );

  if( !boost::regex_match( str, matches, expression ) )
  {
    char msg[128];
    snprintf(msg, sizeof(msg), "'%s' is not an equivalent dose", str.c_str() );
    //cerr << endl << msg << endl;
    throw std::runtime_error( msg );
  }//if( we dont have a match )

  //cout << endl << endl;
  //for( size_t i = 0; i < matches.size(); ++i )
  //  cerr << "stringToDistance Match " << i << " is " << string( matches[i].first, matches[i].second ) << endl;
  
  string floatstr( matches[1].first, matches[1].second );
  string prefix( matches[6].first, matches[6].second );
  string unitstr( matches[7].first, matches[7].second );
  string trailingstr( matches[8].first, matches[8].second );
  SpecUtils::trim( prefix );  //These trims may not be necassary, but whatever
  SpecUtils::trim( unitstr );
  SpecUtils::to_lower_ascii( unitstr );
  SpecUtils::trim( trailingstr );
  
  //cout << "\n\"" << str << "\" : {number->" << floatstr << ", prefix->" << prefix
  //     << ", unit->" << unitstr << ", trailing->" << trailingstr << "}" << endl;
  
  double unitval = 0.0;
  if( unitstr == "sievert" || unitstr == "sv" )
    unitval = sievert;
  else if( unitstr == "rem" || SpecUtils::contains(unitstr,"entgen") )
    unitval = rem;
  else
    throw runtime_error( "Unexpeced equivalent dose unit: '" + unitstr + "'" );

  double dose = unitval * parse_number( floatstr );
  dose *= metrix_prefix_value( prefix );
  dose *= (sievert_definition / sievert);

  //if there are characters past what we needed for a match, they must be
  //  another dose string, so add them on
  if( !trailingstr.empty() )
    dose += stringToEquivalentDose( trailingstr, sievert_definition );

  return dose;
}//double stringToEquivalentDose( std::string str, double gray_definition )


double stringToMass( const std::string &orig_str, const double gram_def )
{
  check_text_length( orig_str );
  const string str = PhysicalUnitsLocalized::removeTypedThousandsCommas( orig_str );
  
  const string regex_str =
  "(" DECIMAL_REGEX ")\\s*"
  "(" METRIC_PREFIX_UNITS ")?"
  "\\s*\\-*\\s*"
  "(gram|grams|g|ounces|ounce|oz|grain|grains|pounds|pound|lbs|lb|stone|stones)\\s*"
  "(" DECIMAL_REGEX ".+)?";
  
  boost::smatch matches;
  boost::regex expression( regex_str, boost::regex::ECMAScript|boost::regex::icase );

  if( !boost::regex_match( str, matches, expression ) )
  {
    char msg[128];
    snprintf(msg, sizeof(msg), "'%s' is not a mass", str.c_str() );
    //cerr << endl << msg << endl;
    throw std::runtime_error( msg );
  }//if( we dont have a match )
    
  string floatstr( matches[1].first, matches[1].second );
  string prefix( matches[6].first, matches[6].second );
  string unitstr( matches[7].first, matches[7].second );
  string trailingstr( matches[8].first, matches[8].second );
  
  SpecUtils::trim( prefix );  //These trims may not be necessary, but whatever
  SpecUtils::trim( unitstr );
  SpecUtils::to_lower_ascii( unitstr );
  SpecUtils::trim( trailingstr );

  double unitval = 0.0;
  if( unitstr == "gram" || unitstr == "grams" || unitstr == "g" )
    unitval = gram;
  else if( unitstr == "ounce" || unitstr == "ounces" || unitstr == "oz" )
    unitval = 28.3495*gram;
  else if( unitstr == "pounds" || unitstr == "pound" || unitstr == "lbs" || unitstr == "lb" )
    unitval = 453.592*gram;
  else if( unitstr == "stone" || unitstr == "stones" )
    unitval = 6350.29*gram;
  else if( unitstr == "grain" || unitstr == "grains" )
    unitval = 0.0647989*gram;
  else
    throw runtime_error( "Unexpected mass unit: '" + unitstr + "'" );

  double mass = unitval * parse_number( floatstr );
  
  mass *= metrix_prefix_value( prefix );
  mass *= (gram_def / gram);
  
  if( !trailingstr.empty() )
    mass += stringToMass( trailingstr, gram_def );

  return mass;
}//double stringToMass( const std::string &str, const double gram_def )


double stringToEnergy( const std::string &orig_str, const double keV_def )
{
  check_text_length( orig_str );
  const string str = PhysicalUnitsLocalized::removeTypedThousandsCommas( orig_str );
  
  const string regex_str = "(" DECIMAL_REGEX ")"
                           "\\s*(k|M|kilo|mega)?"
                           "\\s*\\-*\\s*"
                           "(eV|electron-volts|electronvolts)"
                           "\\s*(" DECIMAL_REGEX ".+)?";

  boost::smatch matches;
  boost::regex expression( regex_str, boost::regex::ECMAScript | boost::regex::icase );

  // The spaces of what follows the first value are removed below, which would make "1, 500" be "1,500"
  if( (str.find(',') != string::npos) || !boost::regex_match( str, matches, expression ) )
  {
    char msg[128];
    snprintf( msg, sizeof( msg ), "'%s' is not an energy", str.c_str() );
    throw std::runtime_error( msg );
  }//if( we dont have a match )

  //cout << "matches.size() = " << matches.size() << endl;
  //for( size_t i = 0; i < matches.size(); ++i )
  //  cout << "matches[" << i << "]:\t'" << string( matches[i].first, matches[i].second ) << "'" << endl;
  //matches[0] : '511 keV -11 keV'
  //matches[1] : '511 '
  //matches[2] : '511'
  //matches[3] : '511'
  //matches[4] : ''
  //matches[5] : ''
  //matches[6] : 'k'
  //matches[7] : 'eV'
  //matches[8] : '-11 keV'
    
  assert( matches.size() == 13 );

  string floatstr( matches[1].first, matches[1].second );
  string prefix( matches[6].first, matches[6].second );
  SpecUtils::trim( prefix );
  
  // Milli-eV are not used here, so "1.332 mev" is MeV
  if( prefix == "m" )
    prefix = "M";
  
#if( !defined(NDEBUG) )
  string unitstr( matches[7].first, matches[7].second );
  SpecUtils::trim( unitstr );
  SpecUtils::to_lower_ascii( unitstr );
  assert( (unitstr == "ev") || SpecUtils::istarts_with(unitstr, "electron") );
#endif

  double energy = parse_number( floatstr );
  energy *= metrix_prefix_value( prefix ) * 0.001;
  energy *= (keV_def / keV);

  string trailingstr( matches[8].first, matches[8].second );
  SpecUtils::trim( trailingstr );
  if( !trailingstr.empty() )
  {
    //remove spaces so like "2614 keV - 511keV" will work (the "- 511keV" doesnt work)
    SpecUtils::ireplace_all( trailingstr, " ", "" ); 
    energy += stringToEnergy( trailingstr, keV_def );
  }

  return energy;
}//stringToEnergy(...)


std::string printValueWithUncertainty( double value, double uncert, size_t unsigfig )
{
  // We will explicitly round value/uncert,
  //cout << "Value=" << value << ", uncert=" << uncert << ", nsigfig=" << nsigfig << endl;
  const int nsigfig = std::max(1,static_cast<int>(unsigfig));

  // The normalize-then-round path below requires value != 0; log10(0) = -inf, and the
  //  subsequent 0 * inf produces NaN, yielding "nan ± nan".  Handle the zero-value case
  //  directly so callers (e.g. activity/ratio reporters, peak CPS) never see NaN strings.
  if( value == 0.0 )
  {
    char buffer[64] = {'\0'};
    if( uncert == 0.0 )
    {
      snprintf( buffer, sizeof(buffer), "0 \xC2\xB1 0" );
    }else
    {
      // Round uncert to nsigfig digits using its own scale.
      const double uncertorder = std::floor( std::log10(std::fabs(uncert)) );
      const double uncertnorm = std::pow( 10.0, -uncertorder );
      double rounduncert = std::fabs(uncert) * uncertnorm;
      rounduncert = std::floor(rounduncert * std::pow(10.0,nsigfig-1) + 0.5) / std::pow(10.0,nsigfig-1);
      rounduncert /= uncertnorm;
      snprintf( buffer, sizeof(buffer), "0 \xC2\xB1 %.*g", nsigfig, rounduncert );
    }
    return buffer;
  }

  //Get the exponent; work with the magnitude so negative values (e.g., a fit peak with a negative
  //  amplitude) do not give "-nan"
  double valorder = std::floor( std::log10(std::fabs(value)) );  //1.2345E-06 will give value -6
  //cout << "\tvalorder=" << valorder << endl;
  double normalizer = std::pow( 10.0, -valorder );
  //cout << "\tnormalizer=" << normalizer << endl;
  double roundedval = std::fabs(value) * normalizer;  //value will now be like 1.2345
  //cout << "\troundedval_0=" << roundedval << endl;
  roundedval = std::floor(roundedval * std::pow(10.0,nsigfig-1) + 0.5) / std::pow(10.0,nsigfig-1);
  //cout << "\troundedval_1=" << roundedval << endl;
  roundedval = std::copysign( roundedval / normalizer, value );
  //cout << "\troundedval_2=" << roundedval << endl;
  
  // \TODO: Currently, if value uncertainty and uncerainty "overlap" with more than one digit, then
  //        we will only print uncertainty out to the same decimal order as the value; if they only
  //        "overlap" by one digit, or not at all, then we will print out one more decimal point
  //        than value
  double uncertorder = std::floor( std::log10(std::fabs(uncert)) );
  const double numoverlap = nsigfig - (valorder - uncertorder);
  //cout << "\tnumoverlap=" << numoverlap << endl;
  //cout << "\t(valorder - uncertorder)=" << (valorder - uncertorder) << ", (nsigfig - 1)=" << (nsigfig - 1) << endl;
  double uncertnorm = (numoverlap < 2) ? (normalizer * 10) : normalizer;
  
  //cout << "\tuncertnorm=" << uncertnorm << endl;
  double rounduncert = std::fabs( uncert ) * uncertnorm;
  //cout << "\trounduncert_1=" << rounduncert << endl;
  rounduncert = std::floor(rounduncert * std::pow(10.0,nsigfig-1) + 0.5) / std::pow(10.0,nsigfig-1);
  //cout << "\trounduncert_2=" << rounduncert << endl;
  rounduncert /= uncertnorm;
  
  char buffer[64] = {'\0'};
  snprintf( buffer, sizeof(buffer), "%.*g \xC2\xB1 %.*g", nsigfig, roundedval, nsigfig, rounduncert );
  
  // Incase "%.*g" isnt supprted somewhere, could instead do
  //char formatflag[64] = {'\0'}, buffer[64] = {'\0'};
  //snprintf( formatflag, sizeof(formatflag), "%%.%ig \xC2\xB1 %%.%ig", nsigfig, nsigfig );
  //snprintf( buffer, sizeof(buffer), formatflag, roundedval, rounduncert );
  
  //cout << "\tAnswer='" << buffer << "'" << endl << endl;
  //cout << "(" << value << ", " << uncert << ", " << nsigfig << ") -> '" << buffer << "'" << endl;
  
  return buffer;
}//printValueWithUncertainty(...)


std::string printCompact( const double value, const size_t sig_figs )
{
  return SpecUtils::printCompact( value, sig_figs );
}


const UnitNameValuePair &bestActivityUnit( const double activity,
                                           bool useCuries )
{
  assert( sm_activityUnitNameValues.size() == 13 );
  
  UnitNameValuePairV::const_iterator begin, end, iter;
  
  if( useCuries )
  {
    begin = sm_activityUnitNameValues.begin() + 7;
    end = sm_activityUnitNameValues.end();
    
    if( activity == 0.0 )
      return sm_activityUnitNameValues[12];  // return just "ci", no prefix
  }else
  {
    begin = sm_activityUnitNameValues.begin();
    end = begin + 7;
    
    if( activity == 0.0 )
      return sm_activityUnitNameValues[2];  // return just "bq", no prefix
  }//if( useCuries ) / else


  for( iter = begin; iter != end; ++iter )
  {
    if( activity <= 100.0*iter->second )
      return *iter;
  }//for( iter = begin; begin != end; ++begin )

  return *(end-1);
}//const UnitNameValuePair &bestActivityUnit( const double activity )

  
const UnitNameValuePair &bestDoseUnitHtml( const double activity,
                                            bool useRem )
{
  assert( sm_doseRateUnitHtmlNameValues.size() == 6 );
  
  UnitNameValuePairV::const_iterator begin, end, iter;
  
  if( useRem )
  {
    begin = sm_doseRateUnitHtmlNameValues.begin();
    end = begin + 3;
  }else
  {
    begin = sm_doseRateUnitHtmlNameValues.begin() + 3;
    end = sm_doseRateUnitHtmlNameValues.end();
  }//if( useRem ) / else
  
  
  for( iter = begin; iter != end; ++iter )
  {
    if( activity <= 100.0*iter->second )
      return *iter;
  }//for( iter = begin; begin != end; ++begin )
  
  return *(end-1);
}//const UnitNameValuePair &bestDoseUnitHtml(...)
  
  
const UnitNameValuePair &bestActivityUnitHtml( const double activity,
                                                bool useCuries )
{
  const UnitNameValuePair &a = bestActivityUnit( activity, useCuries );
  
  const auto begin = sm_activityUnitNameValues.begin();
  const auto end = sm_activityUnitNameValues.end();
  
  assert( sm_activityUnitHtmlNameValues.size() == sm_activityUnitNameValues.size() );
  assert( sm_activityUnitHtmlNameValues.front().second == sm_activityUnitNameValues.front().second );
  assert( sm_activityUnitHtmlNameValues.back().second == sm_activityUnitNameValues.back().second );
  assert( sm_activityUnitHtmlNameValues[sm_activityUnitHtmlNameValues.size()/2].second
                  == sm_activityUnitNameValues[sm_activityUnitNameValues.size()/2].second );
  
  for( auto iter = begin; iter != end; ++iter )
  {
    if( a.second == iter->second )
      return sm_activityUnitHtmlNameValues[iter-begin];
  }
  
  return sm_activityUnitHtmlNameValues[0];  //shouldnt ever happen
}//const UnitNameValuePair &bestActivityUnitHtml(...)


const UnitNameValuePair &bestLengthUnit( const double length )
{
  if( length == 0.0 )
  {
    assert( sm_lengthUnitNameValues[sm_lengthUnitNameValues.size() - 2].first == "m" );
    return sm_lengthUnitNameValues[sm_lengthUnitNameValues.size() - 2];  // return just "m", no prefix
  }

  for( size_t index = 0; (index + 1) < sm_lengthUnitNameValues.size(); ++index )
  {
    const UnitNameValuePair &next_unit = sm_lengthUnitNameValues[index + 1];
    if( length <= next_unit.second )
      return sm_lengthUnitNameValues[index];
  }//for( iter = begin; begin != end; ++begin )

  return sm_lengthUnitNameValues.back();
}//const UnitNameValuePair &bestLengthUnit( const double length )
  
  
const UnitNameValuePair &bestLengthUnitHtml( const double length )
{
  if( length == 0.0 )
  {
    assert( sm_lengthUnitHtmlNameValues[sm_lengthUnitHtmlNameValues.size() - 2].first == "m" );
    return sm_lengthUnitHtmlNameValues[sm_lengthUnitHtmlNameValues.size() - 2];  // return just "m", no prefix
  }

  for( size_t index = 0; (index + 1) < sm_lengthUnitHtmlNameValues.size(); ++index )
  {
    const UnitNameValuePair &next_unit = sm_lengthUnitHtmlNameValues[index + 1];
    if( length <= next_unit.second )
      return sm_lengthUnitHtmlNameValues[index];
  }//for( iter = begin; begin != end; ++begin )

  return sm_lengthUnitHtmlNameValues.back();
}//const UnitNameValuePair &bestLengthUnitHtml( const double length )
  
  
UnitNameValuePair bestTimeUnit( double t )
{
  t = fabs( t );
  
  if( t <= 100.0*picosecond )
    return UnitNameValuePair("pico-seconds", picosecond );
  if( t <= 100.0*nanosecond )
    return UnitNameValuePair("nano-seconds", nanosecond );
  if( t <= 100.0*microsecond )
    return UnitNameValuePair("micro-seconds", microsecond );
  if( t <= 100.0*millisecond )
    return UnitNameValuePair("milli-seconds", millisecond );
  if( t <= 5.0*hour )
    return UnitNameValuePair("seconds", second );
  if( t <= 1.0*year )
    return UnitNameValuePair("days", day );

  return UnitNameValuePair("years", year );
}//UnitNameValuePair bestTimeUnit( const double time )

}//namespace PhysicalUnits
