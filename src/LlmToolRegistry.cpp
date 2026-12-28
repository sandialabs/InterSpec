#include "InterSpec_config.h"
#include "InterSpec/LlmToolRegistry.h"

#if( USE_LLM_INTERFACE )

#include <set>
#include <map>
#include <mutex>
#include <regex>
#include <chrono>
#include <sstream>
#include <fstream>
#include <optional>
#include <iostream>
#include <algorithm>
#include <stdexcept>

#include <boost/math/special_functions/erf.hpp>
#include <boost/math/special_functions/beta.hpp>
#include <boost/math/distributions/chi_squared.hpp>

#include "rapidxml/rapidxml.hpp"

#include <Wt/Utils.h>
#include <Wt/WDialog.h>
#include <Wt/WLocale.h>
#include <Wt/WTextArea.h>
#include <Wt/WLineEdit.h>
#include <Wt/WPushButton.h>
#include <Wt/WSvgImage.h>
#include <Wt/WApplication.h>
#include <Wt/WLocalDateTime.h>
#include <Wt/Dbo/Dbo.h>


#include "SandiaDecay/SandiaDecay.h"

#include "io/DetectorResponse.h"

#include "SpecUtils/SpecFile.h"
#include "SpecUtils/DateTime.h"
#include "SpecUtils/Filesystem.h"
#include "SpecUtils/StringAlgo.h"
#include "SpecUtils/D3SpectrumExport.h"
#include "SpecUtils/EnergyCalibration.h"



#include "InterSpec/AppUtils.h"
#include "InterSpec/EnergyCal.h"
#include "InterSpec/EnergyCalTool.h"
#include "InterSpec/PeakModel.h"
#include "InterSpec/InterSpec.h"
#include "InterSpec/ColorTheme.h"
#include "InterSpec/D3TimeChart.h"
#include "InterSpec/D3SpectrumDisplayDiv.h"
#include "InterSpec/ClientImageRasterizer.h"
#include "InterSpec/LlmConfig.h"
#include "InterSpec/InterSpecApp.h"
#include "InterSpec/LlmPromptTemplate.h"
#include "InterSpec/LlmInterface.h"
#include "InterSpec/LlmToolGui.h"
#include "InterSpec/LlmJsSandboxBridge.h"
#include "InterSpec/PeakDef.h"
#include "InterSpec/PeakFit.h"
#include "InterSpec/SpecMeas.h"
#include "InterSpec/SpecMeasManager.h"
#include "InterSpec/SpectraFileModel.h"
#include "InterSpec/ShowRiidInstrumentsAna.h"
#include "InterSpec/DrfSelect.h"
#include "InterSpec/DrfLibrary.h"
#include "InterSpec/DrfModifyCalc.h"
#include "InterSpec/GadrasShieldScatter.h"
#include "InterSpec/MaterialDB.h"
#include "InterSpec/PeakFitUtils.h"
#include "InterSpec/PeakSearchGuiUtils.h"
#include "InterSpec/ReactionGamma.h"
#include "InterSpec/AnalystChecks.h"
#include "InterSpec/PhysicalUnits.h"
#include "InterSpec/DataBaseUtils.h"
#include "InterSpec/InterSpecUser.h"
#include "InterSpec/MoreNuclideInfo.h"
#include "InterSpec/UndoRedoManager.h"
#include "InterSpec/UserPreferences.h"
#include "InterSpec/ExternalRidResult.h"
#include "InterSpec/DetectionLimitCalc.h"
#include "InterSpec/GammaInteractionCalc.h"
#include "InterSpec/DecayDataBaseServer.h"
#include "InterSpec/IsotopeSearchByEnergy.h"
#include "InterSpec/DetectorPeakResponse.h"
#include "InterSpec/LlmKnowledgeBase.h"
#include "InterSpec/LlmConversationHistory.h"
#include "InterSpec/ReferencePhotopeakDisplay.h"
#include "InterSpec/PhysicalUnitsLocalized.h"
#include "InterSpec/IsotopeSearchByEnergyModel.h"
#include "InterSpec/DoseCalc.h"
#include "InterSpec/ShieldingSourceFitCalc.h"
#include "InterSpec/ShieldingSourceDisplay.h"
#include "InterSpec/RelActCalc.h"
#include "InterSpec/RelActCalcAuto.h"
#include "InterSpec/ReferenceLineInfo.h"
#include "InterSpec/LlmDrfTool.h"
#include "InterSpec/LlmIsotopicsTool.h"
#include "InterSpec/LlmActivityFitTool.h"
#include "InterSpec/LlmRelActManualTool.h"

#if( BUILD_AS_MCP_HTTP_SERVER )
#include "target/mcp_http/McpAgentTools.h"
#include "target/mcp_http/McpSessionManager.h"
#endif



using namespace std;
using json = nlohmann::json;


namespace LlmTools
{
json compact_rate( const double value )
{
  if( !std::isfinite( value ) )
    return nullptr;

  // At 10 and above, the integer has at least two significant figures, and no shorter.
  if( (std::fabs( value ) >= 10.0) && (std::fabs( value ) < 9.0E15) )
    return static_cast<int64_t>( std::llround( value ) );

  const double rounded = std::strtod( SpecUtils::printCompact( value, 2 ).c_str(), nullptr );
  if( (rounded == std::round( rounded )) && (std::fabs( rounded ) < 9.0E15) )
    return static_cast<int64_t>( rounded );  // "3", rather than "3.0"
  return rounded;
}//compact_rate(...)


void check_fields( const json &obj, const vector<const char *> &allowed, const string &what )
{
  if( !obj.is_object() )
    return;

  for( json::const_iterator iter = obj.begin(); iter != obj.end(); ++iter )
  {
    const string &key = iter.key();
    if( key.empty() || (key[0] == '_') || iter->is_null() )
      continue;

    const bool known = std::any_of( begin(allowed), end(allowed),
                                    [&key]( const char * const name ){ return key == name; } );
    if( known )
      continue;

    string all;
    for( const char * const name : allowed )
      all += (all.empty() ? "" : ", ") + string( name );
    throw runtime_error( "'" + key + "' is not a field of " + what + "; its fields are: " + all + "." );
  }//for( loop over the fields of obj )
}//check_fields(...)


json parse_json( const string &text, const bool allow_exceptions )
{
  const auto check_depth = []( const int depth, const json::parse_event_t event, json & ) -> bool {
    if( (depth >= 100) && ((event == json::parse_event_t::object_start) || (event == json::parse_event_t::array_start)) )
      throw json::parse_error::create( 101, size_t(0), "arrays and objects are nested too deeply", nullptr );
    return true;
  };

  try
  {
    return json::parse( text, check_depth, allow_exceptions );
  }catch( const json::parse_error & )
  {
    if( allow_exceptions )
      throw;
    return json( json::value_t::discarded );
  }
}//json parse_json( const string &text, const bool allow_exceptions )


bool is_given( const json &parent, const string &name )
{
  if( !parent.contains(name) || parent[name].is_null() )
    return false;

  return !parent[name].is_string() || !SpecUtils::trim_copy( parent[name].get<string>() ).empty();
}//bool is_given( const json &parent, const string &name )


json get_object_array( const json &parent, const string &name )
{
  json answer = json::array();
  if( !is_given( parent, name ) )
    return answer;

  json val = parent[name];
  if( val.is_string() )
    val = parse_json( val.get<string>(), false );

  if( val.is_array() )
    answer = std::move( val );
  else
    answer.push_back( std::move(val) );

  for( const json &element : answer )
  {
    if( !element.is_object() )
      throw runtime_error( "'" + name + "' must be a JSON object, or an array of them." );
  }

  return answer;
}//json get_object_array( const json &parent, const string &name )


std::optional<double> plain_number( const string &text )
{
  const string str = PhysicalUnits::removeThousandsCommas( text );
  if( str.empty() || (str.find_first_not_of( "0123456789.eE+-" ) != string::npos) )
    return std::nullopt;

  try
  {
    size_t num_used = 0;
    const double val = std::stod( str, &num_used );
    if( num_used == str.size() )
      return val;
  }catch( std::exception & )
  {
    // Not a number, or too large to be one
  }

  return std::nullopt;
}//std::optional<double> plain_number( const string &str )


double parse_length( const json &value, const string &name )
{
  const string text = value.is_string() ? SpecUtils::trim_copy( value.get<string>() ) : value.dump();
  const std::optional<double> number = plain_number( text );
  if( number && (*number == 0.0) )
    return 0.0;

  if( number && (*number > 0.0) )
    throw runtime_error( "'" + name + "' of " + text + " has no unit; give it with units, like '" + text + " cm' or '" + text + " mm'." );

  double length = -1.0;
  try
  {
    if( value.is_string() && !number )
      length = PhysicalUnits::stringToDistance( PhysicalUnits::removeThousandsCommas( text ) );
  }catch( std::exception & )
  {
  }

  if( !(length >= 0.0) || !std::isfinite( length ) )
    throw runtime_error( "Could not use the '" + name + "' of " + value.dump() + ": it must be a length with units, like '1.5 m', and"
                         " not negative." );

  return length;
}//double parse_length( const json &value, const string &name )


std::optional<double> get_length( const json &parent, const string &name )
{
  if( !is_given( parent, name ) )
    return std::nullopt;

  return parse_length( parent[name], name );
}//std::optional<double> get_length( const json &parent, const string &name )


bool parse_boolean( const json &value, const string &name )
{
  if( value.is_boolean() )
    return value.get<bool>();

  if( value.is_number() && ((value.get<double>() == 0.0) || (value.get<double>() == 1.0)) )
    return (value.get<double>() == 1.0);

  const std::optional<bool> answer = value.is_string() ? LlmConfig::boolFromText( value.get<string>() ) : std::nullopt;
  if( !answer )
    throw runtime_error( "'" + name + "' must be true or false (received " + value.dump() + ")." );

  return *answer;
}//bool parse_boolean( const json &value, const string &name )


bool get_bool( const json &parent, const string &name, const bool default_value )
{
  return is_given( parent, name ) ? parse_boolean( parent[name], name ) : default_value;
}//bool get_bool( const json &parent, const string &name, const bool default_value )


void use_listed_values( json &value, const json &schema )
{
  if( !schema.is_object() )
    return;

  if( value.is_object() && schema.contains( "properties" ) )
  {
    for( const auto &item : value.items() )
    {
      for( const auto &property : schema["properties"].items() )
      {
        if( SpecUtils::iequals_ascii( SpecUtils::trim_copy( item.key() ), property.key() ) )
          use_listed_values( item.value(), property.value() );
      }
    }//for( const auto &item : value.items() )
  }else if( value.is_array() && schema.contains( "items" ) )
  {
    for( json &element : value )
      use_listed_values( element, schema["items"] );
  }else if( schema.contains( "items" ) )
  {
    use_listed_values( value, schema["items"] );  // LLMs sometimes give a single element instead of the array
  }else if( value.is_string() )
  {
    const auto simplified = []( const json &text ) -> string {
      string answer = SpecUtils::to_lower_ascii_copy( SpecUtils::trim_copy( text.get<string>() ) );
      std::replace_if( begin(answer), end(answer), []( const char c ){ return (c == '-') || (c == ' '); }, '_' );
      return answer;
    };//simplified

    json listed = schema.value( "enum", json::array() );
    for( const json &option : schema.value( "oneOf", json::array() ) )
      listed.push_back( option.value( "const", json() ) );

    vector<json> matches;
    for( const json &option : listed )
    {
      if( option.is_string() && (simplified( option ) == simplified( value )) )
        matches.push_back( option );
    }

    if( matches.size() == 1 )
      value = matches.front();
  }//if( value is an object ) / else if( an array ) / else if( text )
}//void use_listed_values( json &value, const json &schema )


std::optional<double> number_from_text( const string &text )
{
  string number = SpecUtils::trim_copy( text );
  double multiple = 1.0;

  for( const string unit : { "keV", "MeV", "g/cm2", "g/cm^2", "g/cm\xC2\xB2", "seconds", "sec", "s" } )
  {
    if( !SpecUtils::iends_with( number, unit ) )
      continue;

    number = SpecUtils::trim_copy( number.substr( 0, number.size() - unit.size() ) );
    if( unit == "MeV" )
      multiple = 1000.0;
    break;
  }//for( loop over units )

  const std::optional<double> value = plain_number( number );
  return value ? std::optional<double>( *value * multiple ) : std::nullopt;
}//number_from_text(...)
}//namespace LlmTools


namespace {
  /** Deadline for the chart-image tools (SharedTool::asyncTimeoutMs).

   These are browser round-trips rather than computation, so a capture that has actually started resolves
   in well under a second.  What this must cover is *queueing*: ClientImageRasterizer makes the captures
   of both charts one at a time, so a request can wait behind up to sm_max_queued others before its own
   capture even starts, each bounded by its timeout (plus the grace a timed-out capture gets).  Derived
   from those constants (rather than hard-coded) so a capture is never falsely reported as timed out
   merely for having waited its turn.  (Server-drawn charts, in builds without a browser, take no time.)
   */
  const int sm_chart_image_tool_timeout_ms
      = ClientImageRasterizer::sm_worst_case_latency_ms
        + 5000;  // slack for the round-trips either side of the capture itself

  /** Deadline for assistant_submit_prompt (SharedTool::asyncTimeoutMs).

   Unlike every other async tool, this one waits on an entire assistant turn - many model round-trips,
   tool calls and possibly sub-agents - which is legitimately open-ended; a full-spectrum analysis can
   easily run 15 minutes while working perfectly.  So this is sized as a backstop against a *lost*
   callback, not as a budget for the work, and must not be derived from LlmInterface's watchdog: that
   is an *inactivity* timer, restarted at every request/response/async step (see armWatchdog()), so it
   never bounds how long a busy turn may take.  LlmInterface gives its own sub-agent leg no deadline
   at all for the same reason; MCP cannot do that without parking an HTTP worker thread forever.
   */
  const int sm_assistant_prompt_tool_timeout_ms = 3600000;  // 1 hour

  /** Deadline for add_analysis_peaks_for_source.  Fits of rich (HPGe, 100+ peak, many-Mcount)
   spectra or many-line sources legitimately take several minutes, and at the deadline the fit is
   stopped and its work lost, so give it more time than the default 5 minutes.
   */
  const int sm_fit_peaks_for_source_timeout_ms = 900000;  // 15 minutes

  /** How many unidentified peaks are listed when the LLM does not say.  Small models leave this at its
   default, and then take the list to be all of the peaks, so it is enough for all but the most complex
   spectra (and when it is not, the result gives the number not shown). */
  const size_t sm_default_max_unidentified_peaks = 25;

  // JSON conversion for SpecUtils::SpectrumType enum
  NLOHMANN_JSON_SERIALIZE_ENUM(SpecUtils::SpectrumType, {
      {SpecUtils::SpectrumType::Foreground, "Foreground"},
      {SpecUtils::SpectrumType::Background, "Background"},
      {SpecUtils::SpectrumType::SecondForeground, "Secondary"},
  })

  // JSON conversion for AnalystChecks::EscapePeakType enum
  NLOHMANN_JSON_SERIALIZE_ENUM(AnalystChecks::EscapePeakType, {
      {AnalystChecks::EscapePeakType::SingleEscape, "SingleEscape"},
      {AnalystChecks::EscapePeakType::DoubleEscape, "DoubleEscape"},
  })

  
  /** Returns the actual key in `params` that matches `key` case-insensitively,
    or `key` itself if not found (so callers can let contains/operator[] produce a natural error).
  */
  string find_case_insensitive_key( const string &key, const nlohmann::json &params )
  {
    assert( !key.empty() );
    if( params.contains(key) || key.empty() ) //Go for exact match first
      return key;
    
    const bool key_is_padded = (!key.empty() && (std::isspace( static_cast<unsigned char>(key.front()) )
                                                 || std::isspace( static_cast<unsigned char>(key.back()) )));
    
    for( const auto &item : params.items() )
    {
      if( SpecUtils::iequals_ascii( item.key(), key ) )
        return item.key();
      
      if( !key_is_padded
         && !item.key().empty()
         && (std::isspace( static_cast<unsigned char>(item.key().front()) )
             || std::isspace( static_cast<unsigned char>(item.key().back()) )) )
      {
        if( SpecUtils::iequals_ascii( key, SpecUtils::trim_copy(item.key()) ) )
          return item.key();
      }
    }//for( const auto &item : params.items() )
    
    return key;
  };//find_case_insensitive_key
  
  
  double round_to_decimal_places( const double val, const int n );

  // Uses round_to_decimal_places() so values like 1.66 serialize as "1.66" and not
  // "1.6600000000000001" (0.01*round(100*x) re-introduces binary float artifacts).
  double rount_to_hundredth(double val){ return round_to_decimal_places(val, 2); }

  /** Rounds a double to `n` significant figures using snprintf/strtod, so the
   resulting double will serialize cleanly via nlohmann::json's Grisu2.
   */
  double round_to_sig_figs( const double val, const int n )
  {
    if( val == 0.0 )
      return 0.0;
    char buf[32];
    snprintf( buf, sizeof(buf), "%.*g", n, val );
    return strtod( buf, nullptr );
  }

  /** Rounds a double to `n` decimal places using snprintf/strtod, so the
   resulting double will serialize cleanly via nlohmann::json's Grisu2.
   */
  double round_to_decimal_places( const double val, const int n )
  {
    char buf[32];
    snprintf( buf, sizeof(buf), "%.*f", n, val );
    return strtod( buf, nullptr );
  }


  /** Some LLMs will give number values as strings, so this function will check types and return the correct answer.

   @param parent The parent JSON object.
   @param name The field name of the number to parse.

   An exception will be thrown if cant be converted to int.
   */
  double get_number( const json& parent, const string &name )
  {
    const string key = find_case_insensitive_key( name, parent );
    if( !parent.contains(key) || parent[key].is_null() )
      throw runtime_error( "'" + name + "' parameter must be specified." );

    if( parent[key].is_number() )
      return parent.at(key).get<double>();

    if( parent[key].is_string() )
    {
      const std::optional<double> val = LlmTools::number_from_text( parent.at(key).get<string>() );
      if( val )
        return *val;
    }//if( parent[key].is_string() )

    throw runtime_error( "'" + name + "' parameter must be a number (received " + parent.at(key).dump() + ")." );
  }//double get_number( const json& parent, const string &name )


  /** Some LLMs will give boolean values as strings, so this function will check types and return the correct answer.

   @param parent The parent JSON object.
   @param name The field name of the boolean to parse.

   An exception will be thrown if cant be converted to boolean.
   */
  bool get_boolean( const json& parent, const string &name )
  {
    const string key = find_case_insensitive_key( name, parent );
    if( !parent.contains(key) || parent[key].is_null() )
      throw runtime_error( "'" + name + "' parameter must be specified." );

    return LlmTools::parse_boolean( parent[key], name );
  }//bool get_boolean( const json& parent, const string &name )


  /** Some LLMs will give number values as strings, so this function will check types and return the correct answer.

   This is similar to get_number, but works on a JSON value directly rather than a named field.

   @param val The JSON value to parse as a double.

   An exception will be thrown if cant be converted to double.
   */
  double get_double( const json& val )
  {
    if( val.is_number() )
      return val.get<double>();

    if( val.is_string() )
    {
      const string strval = val.get<string>();
      const std::optional<double> result = LlmTools::number_from_text( strval );
      if( !result )
        throw runtime_error( "Value must be a number (received '" + strval + "')." );
      return *result;
    }//if( val.is_string() )

    throw runtime_error( "Value must be a number." );
  }//double get_double( const json& val )


  /** Overload of get_number that returns a default value if the field is not present.

   @param parent The parent JSON object.
   @param name The field name of the number to parse.
   @param default_value The value to return if the field is not present.

   An exception will be thrown if the field exists but cant be converted to a number.
   */
  double get_number( const json& parent, const string &name, const double default_value )
  {
    const string key = find_case_insensitive_key( name, parent );
    if( !parent.contains(key) || parent[key].is_null() )
      return default_value;

    return get_number( parent, key );
  }//double get_number( const json& parent, const string &name, const double default_value )


  /** A whole number, like the maximum number of entries to return; one that is too large for an int gives the largest int. */
  int get_count( const json &parent, const string &name, const int default_value )
  {
    const double val = std::round( get_number( parent, name, static_cast<double>(default_value) ) );
    return static_cast<int>( std::max( static_cast<double>( std::numeric_limits<int>::min() ),
                                       std::min( static_cast<double>( std::numeric_limits<int>::max() ), val ) ) );
  }//int get_count( const json &parent, const string &name, const int default_value )


  /** The energies, or times, between two fields; without a limit on the side of one that is not given, and empty if neither is. */
  std::optional<pair<double,double>> get_range( const json &parent, const string &lower_name, const string &upper_name )
  {
    const bool has_lower = LlmTools::is_given( parent, find_case_insensitive_key( lower_name, parent ) );
    const bool has_upper = LlmTools::is_given( parent, find_case_insensitive_key( upper_name, parent ) );
    if( !has_lower && !has_upper )
      return std::nullopt;

    const double no_limit = std::numeric_limits<float>::max();
    const double lower = has_lower ? get_number( parent, lower_name ) : -no_limit;
    const double upper = has_upper ? get_number( parent, upper_name ) : no_limit;
    if( !(lower < upper) )
      throw runtime_error( "'" + upper_name + "' must be larger than '" + lower_name + "'." );

    return make_pair( lower, upper );
  }//std::optional<pair<double,double>> get_range( ... )


  /** Returns an age given with units, like "20 years" or "5 half-lives", in PhysicalUnits; empty if it is not given.
   Throws if half-lives are given, but `half_life` is not larger than zero.
   */
  std::optional<double> get_age( const json &parent, const string &name, const double half_life )
  {
    const string key = find_case_insensitive_key( name, parent );
    if( !LlmTools::is_given( parent, key ) )
      return std::nullopt;

    double age = -1.0;
    string reason = "it must be text with units, like '20 years', and not negative.";
    try
    {
      if( parent[key].is_string() )
        age = PhysicalUnits::stringToTimeDurationPossibleHalfLife( PhysicalUnits::removeThousandsCommas( parent[key].get<string>() ), half_life );
    }catch( const std::exception &e )
    {
      reason = e.what();
    }

    if( !(age >= 0.0) )
      throw runtime_error( "Could not use the '" + name + "' of " + parent[key].dump() + ": " + reason );

    return age;
  }//std::optional<double> get_age( ... )


  /** Overload of get_boolean that returns a default value if the field is not present.

   @param parent The parent JSON object.
   @param name The field name of the boolean to parse.
   @param default_value The value to return if the field is not present.

   An exception will be thrown if the field exists but cant be converted to a boolean.
   */
  bool get_boolean( const json& parent, const string &name, const bool default_value )
  {
    return LlmTools::get_bool( parent, find_case_insensitive_key( name, parent ), default_value );
  }//bool get_boolean( const json& parent, const string &name, const bool default_value )


  /** Overload of get_double that returns a default value if the value is null or missing.

   @param val The JSON value to parse as a double.
   @param default_value The value to return if val is null.

   An exception will be thrown if the value exists but cant be converted to a double.
   */
  double get_double( const json& val, const double default_value )
  {
    if( val.is_null() )
      return default_value;

    return get_double( val );
  }//double get_double( const json& val, const double default_value )

  /** Some LLMs will give complex values (arrays, objects) as JSON strings instead of native types.
   This function normalizes a field by parsing stringified JSON if needed.

   @param params The parent JSON object (non-const reference, will be modified if field is a string).
   @param field_name The name of the field to normalize.

   If the field is a string, it will attempt to parse it as JSON and replace the field value.
   If parsing fails, the original string value remains.
   */
  void normalize_json_field( json& params, const string& field_name )
  {
    if( !params.contains(field_name) )
      return;

    if( !params[field_name].is_string() )
      return; // Already a native type, no normalization needed

    string str_value = params[field_name].get<string>();
    SpecUtils::trim( str_value );

    // Try to parse as JSON
    try
    {
      json parsed = LlmTools::parse_json( str_value );
      params[field_name] = std::move(parsed);
    }catch( const json::parse_error &e )
    {
      // If parsing fails, leave as string (might be intended as a string value)
      // Let the downstream code handle validation
      cerr << "Failed to convert string into a JSON object: trimmed='" << str_value << "'." << endl;
      cerr << endl;
    }
  }//void normalize_json_field( json& params, const string& field_name )


  /** Returns an optional array, that some LLMs give as text; empty if it is not given, and throws if it is something else. */
  std::optional<json> get_array( const json &params, const string &name )
  {
    if( !LlmTools::is_given( params, name ) )
      return std::nullopt;

    json value = params[name];
    if( value.is_string() )
      value = LlmTools::parse_json( value.get<string>(), false );
    if( !value.is_array() )
      throw runtime_error( "'" + name + "' must be an array (received " + params[name].dump() + ")." );

    return value;
  }//std::optional<json> get_array( const json &params, const string &name )


  /** Returns the arguments a tool was called with, but with those that an LLM put inside of an object of their own put with the others;
   LLMs sometimes make up such an object, e.g., `{"arguments": {"energy": 661.7}}` or `{"image_range": {"energy_range": {...}}}`.

   @param is_known If a name is one of an argument of the tool.
   */
  json unwrapped_arguments( const json &params, const std::function<bool(const string &)> &is_known )
  {
    json given = params;
    for( const auto &item : params.items() )
    {
      const json &inside = item.value();
      if( !inside.is_object() || inside.empty() || SpecUtils::starts_with( item.key(), "_" ) || is_known( item.key() ) )
        continue;

      bool has_arguments = true;
      for( const auto &field : inside.items() )
        has_arguments = has_arguments && is_known( field.key() ) && !given.contains( field.key() );

      if( has_arguments )
      {
        given.erase( item.key() );
        given.update( inside );
      }
    }//for( loop over arguments given )

    return given;
  }//json unwrapped_arguments( const json &params, const std::function<bool(const string &)> &is_known )


  /** Returns the fields of an object, using the names in `names` (whatever the case they were given with), and without the ones that
   are null.  Throws if there is a field that is not in `names`, as it would otherwise quietly not be used; see #unwrapped_arguments
   for the exception.
   */
  json checked_arguments( const json &params, const vector<string> &names, const string &tool_name )
  {
    if( !params.is_object() )
      return params;

    // Returns the name in `names` for a name that was given; empty if there is none.
    const auto known_name = [&names]( const string &given ) -> string {
      const string trimmed = SpecUtils::trim_copy( given );
      for( const string &name : names )
      {
        if( SpecUtils::iequals_ascii( name, trimmed ) )
          return name;
      }
      return "";
    };//known_name

    const json given = unwrapped_arguments( params, [&known_name]( const string &name ){ return !known_name( name ).empty(); } );

    json answer = json::object();
    for( const auto &item : given.items() )
    {
      const string name = known_name( item.key() );
      if( item.value().is_null() )
        continue;

      const bool rename = !name.empty() && !given.contains( name );
      answer[rename ? name : item.key()] = item.value();
    }//for( loop over arguments given )

    vector<const char *> allowed;
    for( const string &name : names )
      allowed.push_back( name.c_str() );
    LlmTools::check_fields( answer, allowed, tool_name );

    return answer;
  }//json checked_arguments(...)


  /** A name without the differences LLMs often introduce - case, underscores, dashes, and spaces - so
   "max_results" and "maxResults" both give "maxresults". */
  string canonical_name( const string &name )
  {
    string result;
    for( const char c : name )
    {
      if( std::isalnum( static_cast<unsigned char>(c) ) )
        result += static_cast<char>( std::tolower( static_cast<unsigned char>(c) ) );
    }
    return result;
  }//string canonical_name( const string &name )


  /** Fixes the harmless ways an LLM's arguments differ from a tool's schema, at any depth: names and
   enum values that differ only as `canonical_name(...)` ignores, arrays and objects given as JSON
   strings, a list of numbers given as text ("911, 969"), and a lone value given where an array is wanted.

   @param args The arguments (or part of them); modified.
   @param schema The JSON schema `args` should follow.
   @param path Prefix for the names put in `unknown`.
   @param unknown Has the names of arguments that are not in the schema added to it; they are left in `args`.
   @param renamed Has descriptions of arguments that were taken to be a differently named one added to it.
   */
  void conform_to_schema( json &args, const json &schema, const string &path, vector<string> &unknown,
                          vector<string> &renamed )
  {
    if( !schema.is_object() || args.is_null() )
      return;

    const auto type_iter = schema.find( "type" );
    const string type = ((type_iter != end(schema)) && type_iter->is_string()) ? type_iter->get<string>() : string();

    if( args.is_string() && ((type == "array") || (type == "object")) )
    {
      const string str = SpecUtils::trim_copy( args.get<string>() );
      if( str.empty() )
        return;

      if( str.front() == ((type == "array") ? '[' : '{') )
      {
        json parsed = LlmTools::parse_json( str, false );
        if( !parsed.is_discarded() )
          args = std::move( parsed );
      }else if( (type == "array") && (str.find( ',' ) != string::npos) && schema.contains( "items" )
               && schema["items"].is_object() && (schema["items"].value( "type", string() ) == "number") )
      {
        // The commas can be between the numbers of a list, or between thousands: "911,969" and "1,332.5" can not be told apart
        if( LlmTools::plain_number( str ) )
          throw runtime_error( "'" + str + "' can be one number, or a list of them; give a list as a JSON array, like [911, 969]." );

        vector<string> fields;
        SpecUtils::split( fields, str, "," );
        json numbers = json::array();
        for( const string &field : fields )
        {
          const std::optional<double> number = LlmTools::plain_number( SpecUtils::trim_copy( field ) );
          if( number )
            numbers.push_back( *number );
        }

        if( numbers.size() == fields.size() )
          args = std::move( numbers );
      }//if( JSON ) / else if( a list of numbers )
    }//if( an array or object may have been given as a string )

    if( (type == "array") && !args.is_array() )
    {
      json as_array = json::array();
      as_array.push_back( std::move( args ) );
      args = std::move( as_array );
    }

    if( args.is_string() && schema.contains( "enum" ) && schema["enum"].is_array() )
    {
      const json &allowed = schema["enum"];
      if( std::find( begin(allowed), end(allowed), args ) == end(allowed) )
      {
        const string wanted = canonical_name( args.get<string>() );
        const auto pos = std::find_if( begin(allowed), end(allowed), [&wanted]( const json &val ){
          return val.is_string() && (canonical_name( val.get<string>() ) == wanted);
        } );
        if( pos != end(allowed) )
          args = *pos;
      }
    }//if( an enum value )

    if( args.is_array() && schema.contains( "items" ) )
    {
      for( json &item : args )
        conform_to_schema( item, schema["items"], path, unknown, renamed );
    }

    // With alternatives (oneOf, ...), which names are valid is up to the tool.
    if( args.is_object() && schema.contains( "properties" ) && schema["properties"].is_object()
       && !schema.contains( "oneOf" ) && !schema.contains( "anyOf" ) )
    {
      const json &properties = schema["properties"];

      json fixed = json::object();
      for( const auto &item : args.items() )
      {
        string name = item.key();
        if( !properties.contains( name ) )
        {
          const string wanted = canonical_name( name );
          for( const auto &prop : properties.items() )
          {
            if( (canonical_name( prop.key() ) == wanted) && !args.contains( prop.key() ) && !fixed.contains( prop.key() ) )
            {
              name = prop.key();
              break;
            }
          }
        }//if( not a name in the schema )

        json value = item.value();

        // A name with its units added ("energy_keV", "distance_cm") is the name without them, and a number
        //  for what should be text with units ("distance_cm": 10) is given them.  Nothing else that is added
        //  is ignored: "amplitudeUncertainty" is not "amplitude"; and a "time_duration_m" is not a length.
        if( !properties.contains( name ) )
        {
          const string wanted = canonical_name( name );
          for( const auto &prop : properties.items() )
          {
            const string candidate = canonical_name( prop.key() );
            if( !SpecUtils::istarts_with( wanted, candidate ) || args.contains( prop.key() ) || fixed.contains( prop.key() ) )
              continue;

            const string units = wanted.substr( candidate.size() );
            const bool is_length = ((units == "mm") || (units == "cm") || (units == "m") || (units == "in") || (units == "ft"));
            const bool wants_text = (prop.value().is_object() && (prop.value().value( "type", string() ) == "string"));
            static const char * const s_lengths[] = { "distance", "thickness", "radius", "diameter", "length", "width",
                                                      "height", "depth" };
            const bool wants_length = wants_text
                      && std::any_of( std::begin(s_lengths), std::end(s_lengths), [&candidate]( const char * const name ){
                           return SpecUtils::contains( candidate, name );
                         } );
            if( (units != "kev") && !(is_length && wants_length) )
              continue;

            if( is_length && value.is_number() )
              value = value.dump() + " " + units;
            else if( is_length && value.is_string() && LlmTools::plain_number( SpecUtils::trim_copy( value.get<string>() ) ) )
              value = SpecUtils::trim_copy( value.get<string>() ) + " " + units;

            renamed.push_back( "'" + path + name + "' was taken to be '" + path + prop.key() + "'" );
            name = prop.key();
            break;
          }//for( const auto &prop : properties.items() )
        }//if( still not a name in the schema )

        if( properties.contains( name ) )
          conform_to_schema( value, properties[name], path + name + ".", unknown, renamed );
        else
          unknown.push_back( path + name );

        fixed[name] = std::move( value );
      }//for( const auto &item : args.items() )

      args = std::move( fixed );
    }//if( an object with known properties )
  }//void conform_to_schema(...)


  /** Returns the name, as the tool spells it, of an argument the tool uses but its schema does not list; empty if `name` is not one.
   These are ones added by InterSpec itself (which start with an underscore), alternatives some tools accept for what LLMs often
   write, and ones a tool has its own, more helpful, error for. */
  string undocumented_argument( const string &tool, const string &name )
  {
    static const map<string,vector<string>> accepted = [](){
      map<string,vector<string>> answer{
        { "activity_fit", { "peak_energies", "distance", "geometry", "shielding", "sources", "options" } },
        { "add_analysis_peak", { "energies", "nuclide", "element", "xray", "reaction" } },
        { "add_analysis_peaks_for_source", { "fitSrcPeaksOptions", "doNotAddPeaksToUserSession" } },
        { "photopeak_detection_efficiency", { "IncludeAirAttenuation" } },
        { "search_sources_by_energy", { "energy", "window" } },
        { "set_workflow_state", { "new_state", "name" } }
      };

      // These two are one tool to InterSpec; splitting their arguments just keeps the everyday one short
      vector<string> peak_edits{ "action", "meanEnergy", "fwhm", "amplitude", "fitForMean", "fitForFwhm",
        "fitForAmplitude", "roiLowerEnergy", "roiUpperEnergy", "source", "color", "userLabel",
        "useForEnergyCalibration", "useForShieldingSourceFit", "useForManualRelEff",
        "meanUncertainty", "fwhmUncertainty", "amplitudeUncertainty", "skewType", "continuumType"
      };
      for( int i = 0; i < 6; ++i )
      {
        peak_edits.push_back( "skewPar" + std::to_string( i ) );
        peak_edits.push_back( "fitForSkewPar" + std::to_string( i ) );
      }
      for( int i = 0; i < 4; ++i )
      {
        peak_edits.push_back( "continuumCoef" + std::to_string( i ) );
        peak_edits.push_back( "fitForContinuumCoef" + std::to_string( i ) );
      }
      answer["edit_analysis_peak"] = peak_edits;
      answer["set_peak_shape"] = peak_edits;

      return answer;
    }();

    if( !name.empty() && (name.front() == '_') )
      return name;

    const map<string,vector<string>>::const_iterator pos = accepted.find( tool );
    if( pos == end(accepted) )
      return "";

    const string wanted = canonical_name( name );
    for( const string &candidate : pos->second )
    {
      if( canonical_name( candidate ) == wanted )
        return candidate;
    }
    return "";
  }//string undocumented_argument( const string &tool, const string &name )


  /** If a tool itself refuses fields it does not know inside of its arguments (e.g., of a shielding layer), so that ones which are not
   in its schema, but were not refused, are other spellings that it used. */
  bool checks_nested_arguments( const string &tool )
  {
    static const set<string> tools{ "activity_fit_one_off", "calculate_dose", "currie_mda_calc", "get_spectrum_image",
                                    "photopeak_detection_efficiency" };
    return tools.count( tool ) || SpecUtils::starts_with( tool, "drf_" );
  }//bool checks_nested_arguments( const string &tool )


  /** Rounds the floating point numbers of a tool result to 7 significant figures, since the digits past
   those of a `float` (e.g., "59.540000915527344") only cost the LLM context.  Fields starting with an
   underscore (images and plots, which are not sent to the LLM) are left as they are, and so are positions,
   where 7 digits are only good to about 10 m. */
  void trim_number_digits( json &val )
  {
    if( val.is_number_float() )
    {
      const double number = val.get<double>();
      if( std::isfinite( number ) )
        val = round_to_sig_figs( number, 7 );
    }else if( val.is_array() )
    {
      for( json &item : val )
        trim_number_digits( item );
    }else if( val.is_object() )
    {
      for( auto iter = val.begin(); iter != val.end(); ++iter )
      {
        static const set<string> positions{ "lat", "lon", "latitude", "longitude", "gpsLatitude", "gpsLongitude" };
        if( iter.key().empty() || ((iter.key().front() != '_') && !positions.count( iter.key() )) )
          trim_number_digits( iter.value() );
      }
    }
  }//void trim_number_digits( json &val )


  /** A shielding layer, from any of the ways LLMs write one, as either {"Material", "Thickness"}, or
   {"AD", "AN"} (areal density in g/cm2, and effective atomic number).  A material's areal density, or a
   "thickness" in g/cm2, is converted to a thickness.  Throws if it is not one or the other. */
  json canonical_shielding( const json &shielding )
  {
    if( !shielding.is_object() )
      throw runtime_error( "Each shielding layer must be an object, like {\"material\": \"Fe\", \"thickness\": \"1 cm\"}"
                           " or {\"arealDensity\": 20, \"atomicNumber\": 26}." );

    json material, thickness, areal_density, atomic_number;
    for( const auto &item : shielding.items() )
    {
      if( item.value().is_null() || (item.value().is_string() && SpecUtils::trim_copy( item.value().get<string>() ).empty()) )
        continue;

      const string name = canonical_name( item.key() );
      if( name == "material" )
        material = item.value();
      else if( (name == "thickness") || (name == "radialthickness") )
        thickness = item.value();
      else if( (name == "ad") || SpecUtils::istarts_with( name, "arealdensity" ) )
        areal_density = item.value();
      else if( (name == "an") || (name == "atomicnumber") )
        atomic_number = item.value();
      else
        throw runtime_error( "Unknown shielding field '" + item.key() + "'; use 'material' and 'thickness', or"
                             " 'arealDensity' (g/cm2) and 'atomicNumber'." );
    }//for( const auto &item : shielding.items() )

    // LLMs sometimes fill in every field, with zeros for the way of giving a layer that they do not use
    const auto is_zero = []( const json &val ){ return val.is_number() && (val.get<double>() == 0.0); };
    if( !material.is_null() && !thickness.is_null() && is_zero( areal_density ) )
      areal_density = nullptr;
    if( !material.is_null() && is_zero( atomic_number ) )
      atomic_number = nullptr;
    if( material.is_null() && !areal_density.is_null() && !atomic_number.is_null() && is_zero( thickness ) )
      thickness = nullptr;

    // Areal density written as a thickness, e.g. "20 g/cm2"
    if( thickness.is_string() )
    {
      const string str = thickness.get<string>();
      const size_t unit_pos = SpecUtils::to_lower_ascii_copy( str ).find( "g/cm" );
      if( unit_pos != string::npos )
      {
        if( !areal_density.is_null() )
          throw runtime_error( "Give a shielding layer either a 'thickness' or an 'arealDensity', not both." );
        areal_density = SpecUtils::trim_copy( str.substr( 0, unit_pos ) );
        thickness = nullptr;
      }
    }//if( thickness.is_string() )

    if( !material.is_null() && atomic_number.is_null() && (thickness.is_null() != areal_density.is_null()) )
    {
      if( !material.is_string() )
        throw runtime_error( "The shielding 'material' must be a string." );

      if( thickness.is_null() )
      {
        const double areal_dens = get_double( areal_density );
        const std::shared_ptr<const MaterialDB> materialDB = MaterialDB::instance();
        const std::shared_ptr<const Material> mat = materialDB ? materialDB->material( material.get<string>() ) : nullptr;
        if( !mat || (mat->density <= 0.0) )
          throw runtime_error( "Material '" + material.get<string>() + "' not found in material database." );

        const double density_g_cm3 = mat->density * PhysicalUnits::cm3 / PhysicalUnits::g;
        char buffer[64];
        snprintf( buffer, sizeof(buffer), "%.8g cm", areal_dens / density_g_cm3 );
        thickness = string( buffer );
      }//if( an areal density was given )

      return json{ {"Material", material}, {"Thickness", thickness} };
    }//if( a material )

    if( material.is_null() && thickness.is_null() && !areal_density.is_null() && !atomic_number.is_null() )
      return json{ {"AD", get_double( areal_density )}, {"AN", get_double( atomic_number )} };

    throw runtime_error( "A shielding layer needs either 'material' with 'thickness' (or 'arealDensity'), or"
                         " 'arealDensity' (g/cm2) with 'atomicNumber'." );
  }//json canonical_shielding( const json &shielding )

  void from_json(const json& j, AnalystChecks::DetectedPeaksOptions& p) {
    std::string specTypeStr = j.at("specType").get<std::string>();
    if (specTypeStr == "Foreground") {
      p.specType = SpecUtils::SpectrumType::Foreground;
    } else if (specTypeStr == "Background") {
      p.specType = SpecUtils::SpectrumType::Background;
    } else if (specTypeStr == "Secondary") {
      p.specType = SpecUtils::SpectrumType::SecondForeground;
    } else {
      throw std::runtime_error("Invalid spectrum type: " + specTypeStr);
    }
    p.nonBackgroundPeaksOnly = get_boolean( j, "NonBackgroundPeaksOnly", false );

    // Optional energy bounds
    p.lowerEnergy.reset();
    p.upperEnergy.reset();

    if( j.contains("lowerEnergy") && !j["lowerEnergy"].is_null() )
      p.lowerEnergy = get_number( j, "lowerEnergy" );

    if( j.contains("upperEnergy") && !j["upperEnergy"].is_null() )
      p.upperEnergy = get_number( j, "upperEnergy" );

    if( p.lowerEnergy && p.upperEnergy && (*p.upperEnergy < *p.lowerEnergy) )
    {
      throw std::runtime_error( "upperEnergy (" + std::to_string(*p.upperEnergy)
                                + " keV) must be greater than or equal to lowerEnergy ("
                                + std::to_string(*p.lowerEnergy) + " keV)" );
    }
  }

  void from_json(const json& j_in, AnalystChecks::FitPeakOptions& p) {

    // Some LLMs give arrays as JSON strings (e.g., "[742.8, 766.4]")
    json j = j_in;
    for( const char *key : { "energy", "energies", "source" } )
    {
      const string field = find_case_insensitive_key( key, j );
      if( j.contains(field) && j[field].is_string() && SpecUtils::istarts_with( SpecUtils::trim_copy(j[field].get<string>()), "[" ) )
        normalize_json_field( j, field );
    }

    // The energies requested; `energies` is accepted as an alias of `energy`
    const string energy_key = find_case_insensitive_key( "energy", j );
    const string energies_key = find_case_insensitive_key( "energies", j );
    const string used_energy_key = (j.contains(energy_key) && !j[energy_key].is_null()) ? energy_key : energies_key;
    if( !j.contains(used_energy_key) || j[used_energy_key].is_null() )
      throw runtime_error( "'energy' parameter must be specified." );

    vector<double> energies;
    if( j[used_energy_key].is_array() )
    {
      for( const json &e : j[used_energy_key] )
        energies.push_back( get_double( e ) );
      if( energies.empty() )
        throw runtime_error( "'energy' must contain at least one energy." );
    }else
    {
      energies.push_back( get_number( j, used_energy_key ) );
    }

    // The source(s): `source`, or one of its aliases; a string, or an array with one entry per energy
    vector<string> sources;
    for( const char *key : { "source", "nuclide", "element", "xray", "x-ray", "reaction" } )
    {
      const string src_key = find_case_insensitive_key( key, j );
      if( !j.contains(src_key) || j[src_key].is_null() )
        continue;

      const json &src_val = j[src_key];
      if( src_val.is_array() )
      {
        if( src_val.size() != energies.size() )
          throw runtime_error( "When '" + src_key + "' is an array, it must have one entry per energy (got "
                               + std::to_string(src_val.size()) + " sources for "
                               + std::to_string(energies.size()) + " energies); use \"\" for no source." );
        for( const json &src : src_val )
          sources.push_back( src.is_string() ? src.get<string>() : string() );
      }else if( src_val.is_string() )
      {
        sources.assign( energies.size(), src_val.get<string>() );
      }else
      {
        throw runtime_error( "'" + src_key + "' must be a string, or an array of strings." );
      }
      break;
    }//for( loop over source keys )

    // Multiple peaks, or a ROI range/continuum given, fit exactly the requested peaks in one ROI;
    //  otherwise (one energy, nothing else), search for the best peak near the energy.
    bool roi_params_given = false;
    for( const char *key : { "roiLowerEnergy", "roiUpperEnergy", "continuumType" } )
    {
      const string field = find_case_insensitive_key( key, j );
      roi_params_given |= (j.contains(field) && !j[field].is_null());
    }

    p.explicitRoi.reset();
    p.energy = energies.front();
    p.source = std::nullopt;
    if( (energies.size() > 1) || roi_params_given )
    {
      AnalystChecks::FitPeakOptions::ExplicitRoi roi;
      roi.energies = energies;
      roi.sources = sources;

      const string lower_key = find_case_insensitive_key( "roiLowerEnergy", j );
      if( j.contains(lower_key) && !j[lower_key].is_null() )
        roi.lowerEnergy = get_number( j, lower_key );

      const string upper_key = find_case_insensitive_key( "roiUpperEnergy", j );
      if( j.contains(upper_key) && !j[upper_key].is_null() )
        roi.upperEnergy = get_number( j, upper_key );

      const string cont_key = find_case_insensitive_key( "continuumType", j );
      if( j.contains(cont_key) && !j[cont_key].is_null() )
      {
        if( !j[cont_key].is_string() )
          throw runtime_error( "'continuumType' must be a string." );
        roi.continuumType = j[cont_key].get<string>();
      }

      p.explicitRoi = std::move( roi );
    }else if( !sources.empty() )
    {
      p.source = sources.front();
    }//if( explicit ROI ) / else if( a source )

    p.doNotAddToAnalysisPeaks = get_boolean( j, "DoNotAddToAnalysisPeaks", false );

    std::string specTypeStr = j.value("specType", std::string());
    if (specTypeStr.empty() || specTypeStr == "Foreground") {
      p.specType = SpecUtils::SpectrumType::Foreground;
    } else if (specTypeStr == "Background") {
      p.specType = SpecUtils::SpectrumType::Background;
    } else if (specTypeStr == "Secondary") {
      p.specType = SpecUtils::SpectrumType::SecondForeground;
    } else {
      throw std::runtime_error("Invalid spectrum type: " + specTypeStr);
    }
  }
  
  /*
  void to_json(json& j, const PeakDef& p) {
    j = json{{"lowerEnergy", rount_to_hundredth(p.lowerX())}, {"upperEnergy", rount_to_hundredth(p.upperX())} };

    if( p.type() == PeakDef::DefintionType::GaussianDefined )
    {
      j["fwhm"] = p.fwhm();
      j["energy"] = rount_to_hundredth(p.mean());
      j["amplitude"] = rount_to_hundredth(p.peakArea());
      if( p.amplitudeUncert() > 0.0 )
        j["numSigma"] = rount_to_hundredth( p.peakArea() / p.amplitudeUncert() );
    }else if( p.type() == PeakDef::DefintionType::DataDefined )
    {
      j["type"] = "DataDefined";
    }
    
    const uintptr_t ptr_val = reinterpret_cast<uintptr_t>(p.continuum().get());
    j["roiID"] = static_cast<uint64_t>( ptr_val );
  }
   */
  
  void to_json( json &peak_json, const shared_ptr<const PeakDef> &peak, const shared_ptr<const SpecUtils::Measurement> &meas ){
    if( peak->type() == PeakDef::DefintionType::GaussianDefined )
    {
      peak_json["fwhm"] = rount_to_hundredth(peak->fwhm());
      peak_json["energy"] = rount_to_hundredth(peak->mean());
      peak_json["amplitude"] = rount_to_hundredth(peak->peakArea());
      if( peak->amplitudeUncert() > 0.0 )
      {
        peak_json["numSigma"] = rount_to_hundredth( peak->peakArea() / peak->amplitudeUncert() );
        peak_json["amplitudeUncert"] = rount_to_hundredth(peak->amplitudeUncert());
      }
      if( meas && (meas->live_time() > 0.0) )
      {
        const double cps = peak->peakArea() / meas->live_time();
        peak_json["cps"] = LlmTools::compact_rate( cps );
        if( peak->amplitudeUncert() > 0.0 )
          peak_json["cpsUncert"] = LlmTools::compact_rate( peak->amplitudeUncert() / meas->live_time() );
      }
      if( peak->chi2Defined() )
        peak_json["chi2dof"] = rount_to_hundredth( peak->chi2dof() );
    }else if( peak->type() == PeakDef::DefintionType::DataDefined )
    {
      peak_json["type"] = "DataDefined";
      // TODO: add in more infor using `meas` here
    }
    
    auto source_type_str = []( const PeakDef::SourceGammaType type ) -> const char * {
      switch( type )
      {
        case PeakDef::NormalGamma:
          return "gamma";
        case PeakDef::AnnihilationGamma:
          return "Annih.";
        case PeakDef::SingleEscapeGamma:
          return "S.E.";
        case PeakDef::DoubleEscapeGamma:
          return "D.E.";
        case PeakDef::XrayGamma:
          return "x-ray";
        case PeakDef::SumPeak:
          return "sum";
      }//
      assert( 0 );
      return nullptr;
    };
    
    
    if( const SandiaDecay::Nuclide * const nuc = peak->parentNuclide() )
    {
      auto &src = peak_json["source"];
      src["nuclide"] = nuc->symbol;
      const SandiaDecay::Transition * const trans = peak->nuclearTransition();
      if( trans )
      {
        src["transition"] = (trans->parent ? trans->parent->symbol : string("null"))
        + "->" + (trans->child ? trans->child->symbol : string("null"));
      }
      const SandiaDecay::RadParticle * const particle = peak->decayParticle(); //may be null
      if( particle )
      {
        src["photonType"] = SandiaDecay::to_str( particle->type );
        src["photonEnergy"] = round_to_decimal_places( particle->energy, 2 );
      }

      const char * const gamma_type = source_type_str( peak->sourceGammaType() );
      if( gamma_type )
        src["photonType"] = gamma_type;

      src["energy"] = round_to_decimal_places( peak->gammaParticleEnergy(), 2 );
    }else if( const SandiaDecay::Element * const el = peak->xrayElement() )
    {
      peak_json["source"]["element"] = el->symbol;
      peak_json["source"]["photonType"] = "x-ray";
      peak_json["source"]["photonEnergy"] = round_to_decimal_places( peak->xrayEnergy(), 2 );
    }else if( const ReactionGamma::Reaction * const rctn = peak->reaction() )
    {
      peak_json["source"]["reaction"] = rctn->name();
      peak_json["source"]["photonEnergy"] = round_to_decimal_places( peak->reactionEnergy(), 2 );
      const char * const gamma_type = source_type_str( peak->sourceGammaType() );
      if( gamma_type )
        peak_json["source"]["photonType"] = gamma_type;
    }else if( peak->isSumPeak() )
    {
      // A cascade and/or random sum of two photons; "label" is where both came from, if one source.
      const std::array<float,2> energies = peak->sumPeakEnergies();
      auto &src = peak_json["source"];
      src["photonType"] = "sum";
      src["sumOfEnergies"] = nlohmann::json::array( { round_to_decimal_places( energies[0], 2 ),
                                                      round_to_decimal_places( energies[1], 2 ) } );
      src["energy"] = round_to_decimal_places( energies[0] + energies[1], 2 );
      if( !peak->sourceName().empty() )
        src["label"] = peak->sourceName();
    }

    // Add boolean flags for peak usage - use raw user preferences, not computed values
    peak_json["useForEnergyCalibration"] = peak->useForEnergyCalibrationUserPreference();
    peak_json["useForShieldingSourceFit"] = peak->useForShieldingSourceFitUserPreference();
    peak_json["useForManualRelEff"] = peak->useForManualRelEffUserPreference();
  }
  
  void to_json( json &roi_json,
               const shared_ptr<const PeakContinuum> &cont,
               const vector<shared_ptr<const PeakDef>> &peaks,
               const shared_ptr<const SpecUtils::Measurement> &meas,
               const std::vector<std::shared_ptr<const PeakDef>> *analysis_peaks = nullptr ){
    roi_json = json{
      {"lowerEnergy", rount_to_hundredth(cont->lowerEnergy())},
      {"upperEnergy", rount_to_hundredth(cont->upperEnergy())},
      {"continuumType", PeakContinuum::offset_type_name(cont->type()) }
      //("continuumCounts", cont->offset_integral( cont->lowerEnergy(), cont->upperEnergy(), dataH ) }
    };

    for( const shared_ptr<const PeakDef> &peak : peaks ) {
      json peak_json;

      to_json( peak_json, peak, meas );

      // Check if this peak is in the analysis_peaks list
      if( analysis_peaks )
      {
        const bool is_analysis_peak = std::find(analysis_peaks->begin(), analysis_peaks->end(), peak) != analysis_peaks->end();
        if( is_analysis_peak )
        {
          peak_json["isAnalysisPeak"] = true;
        }else
        {
          // What to use a peak for only means something once it is an analysis peak
          for( const char * const key : { "useForEnergyCalibration", "useForShieldingSourceFit", "useForManualRelEff" } )
            peak_json.erase( key );
        }
      }

      roi_json["peaks"].push_back( peak_json );
    }
  }//void to_json( json &roi_json, const shared_ptr<const PeakContinuum> &cont, const vector<shared_ptr<const PeakDef>> &peaks )

  
  void to_json( json &peak_rois,
               const std::vector<std::shared_ptr<const PeakDef>> &peaks,
               const shared_ptr<const SpecUtils::Measurement> &meas,
               const std::vector<std::shared_ptr<const PeakDef>> *analysis_peaks = nullptr ){
    peak_rois = json::array();

    vector<pair<shared_ptr<const PeakContinuum>,vector<shared_ptr<const PeakDef>>>> rois;
    for( const shared_ptr<const PeakDef> &peak : peaks ) {
      auto pos = std::find_if( begin(rois), end(rois), [&peak]( const auto &val){ return val.first == peak->continuum(); } );
      if( pos == end(rois) )
        rois.push_back( make_pair(peak->continuum(), vector<shared_ptr<const PeakDef>>(1,peak) ) );
      else
        pos->second.push_back( peak );
    }


    for( size_t roi_index = 0; roi_index < rois.size(); ++roi_index )
    {
      const shared_ptr<const PeakContinuum> &cont = rois[roi_index].first;
      const vector<shared_ptr<const PeakDef>> &peaks = rois[roi_index].second;

      json roi_json;

      to_json( roi_json, cont, peaks, meas, analysis_peaks );

      peak_rois.push_back(roi_json);
    }
  }
  
  
  void to_json(json& j,
               const AnalystChecks::DetectedPeakStatus& p,
               const shared_ptr<const SpecUtils::Measurement> &meas ) {
    json peak_rois;
    to_json( peak_rois, p.peaks, meas, &p.analysis_peaks );

    j = json{{"rois", peak_rois}};
  }//void to_json(json& j, const AnalystChecks::DetectedPeakStatus& p) {
  
  void to_json(json& j, const AnalystChecks::FitPeakStatus &p, const shared_ptr<const SpecUtils::Measurement> &meas ) {

    const std::shared_ptr<const PeakDef> &fitPeak = p.fitPeak;
    const std::vector<std::shared_ptr<const PeakDef>> &peaksInRoi = p.peaksInRoi;

    j = json::object();

    if( !p.significant )
    {
      // A probe (DoNotAddToAnalysisPeaks) where the automated thresholds accepted no peak: say why,
      //  and give what the data show there.
      j["status"] = "not_significant";
      j["note"] = "No peak passes the automated search's thresholds here, and none was added.  That does not rule out"
                  " a weak line: compare the netCounts of 'fixedPositionFit' with what the line should have.";
      if( p.diagnostic.has_value() )
      {
        const AnalystChecks::UnfitPeakDiagnostic &d = *p.diagnostic;
        j["reason"] = d.reason;
        j["expectedFwhm_keV"] = round_to_sig_figs( d.expectedFwhm, 3 );
        j["expectedFwhmSource"] = d.expectedFwhmSource;

        if( d.candidate )
        {
          const shared_ptr<const PeakDef> &c = d.candidate;
          json cj = json{
            {"energy", rount_to_hundredth( c->mean() )},
            {"fwhm", round_to_sig_figs( c->fwhm(), 3 )},
            {"area", round_to_sig_figs( c->peakArea(), 3 )},
            {"areaUncert", round_to_sig_figs( c->peakAreaUncert(), 2 )},
            {"description", "The best peak with the lower thresholds of a user double-click; not added."}
          };
          if( c->peakAreaUncert() > 0.0 )
            cj["numSigma"] = round_to_sig_figs( c->peakArea() / c->peakAreaUncert(), 2 );
          if( c->chi2Defined() )
            cj["chi2dof"] = round_to_sig_figs( c->chi2dof(), 3 );
          j["candidatePeak"] = cj;
        }//if( d.candidate )

        if( d.fixedFitValid )
        {
          const double area = d.fixedFitArea, uncert = d.fixedFitAreaUncert;
          json fj = json{
            {"netCounts", round_to_sig_figs( area, 3 )},
            {"netCountsUncert", round_to_sig_figs( uncert, 2 )},
            {"approxUpperLimit95", round_to_sig_figs( std::max( area, 0.0 ) + 1.645*uncert, 3 )},
            {"windowLower_keV", rount_to_hundredth( d.fixedFitLowerEnergy )},
            {"windowUpper_keV", rount_to_hundredth( d.fixedFitUpperEnergy )},
            {"description", "A Gaussian of the expected FWHM, fixed at the requested energy, fit with a quadratic"
                            " continuum over +-2 FWHM; use currie_mda_calc for a formal detection limit."}
          };
          if( uncert > 0.0 )
            fj["numSigma"] = round_to_sig_figs( area / uncert, 2 );
          if( d.fixedFitChi2Dof >= 0.0 )
            fj["chi2dof"] = round_to_sig_figs( d.fixedFitChi2Dof, 3 );
          j["fixedPositionFit"] = fj;
        }//if( d.fixedFitValid )
      }//if( p.diagnostic.has_value() )

      return;
    }//if( !p.significant )

    if( fitPeak )
    {
      json roi_json;

      to_json( roi_json, fitPeak->continuum(), peaksInRoi, meas );

      j["roi"] = roi_json;

      //json peak_json;
      //to_json( peak_json, fitPeak );
      j["fitPeakEnergy"] = rount_to_hundredth(fitPeak->mean());

      j["status"] = "success";

      if( !p.removedPeaks.empty() )
      {
        json removed = json::array();
        for( const shared_ptr<const PeakDef> &peak : p.removedPeaks )
        {
          json removed_json{ {"energy", rount_to_hundredth(peak->mean())} };
          const string src = peak->sourceName();
          if( !src.empty() )
            removed_json["source"] = src;
          removed.push_back( removed_json );
        }
        j["removedPeaks"] = removed;
      }//if( !p.removedPeaks.empty() )

      if( !p.warnings.empty() )
        j["warnings"] = p.warnings;

      //"response":"OK"
      //"status":200
    }else
    {
      j["error"] = "No peak fit.";
      j["status"] = "failed";
    }
  }//void to_json(json& j, const AnalystChecks::DetectedPeakStatus& p)
  
  
  SpecUtils::SpectrumType parse_spectrum_type( const json &j, const std::string &field_name = "specType" )
  {
    std::string specTypeStr = j.value(field_name, std::string());
    if( specTypeStr.empty() || specTypeStr == "Foreground" )
    {
      return SpecUtils::SpectrumType::Foreground;
    }else if( specTypeStr == "Background" )
    {
      return SpecUtils::SpectrumType::Background;
    }else if( specTypeStr == "Secondary" )
    {
      return SpecUtils::SpectrumType::SecondForeground;
    }else
    {
      throw std::runtime_error( "Invalid spectrum type: " + specTypeStr );
    }
  }

  void from_json(const json& j, AnalystChecks::GetUserPeakOptions& p) {
    p.specType = parse_spectrum_type( j );

    // Parse optional energy range
    if( j.contains("lowerEnergy") && !j["lowerEnergy"].is_null() )
      p.lowerEnergy = get_number( j, "lowerEnergy" );

    if( j.contains("upperEnergy") && !j["upperEnergy"].is_null() )
      p.upperEnergy = get_number( j, "upperEnergy" );
  }

  void from_json(const json& j, AnalystChecks::FitPeaksForNuclideOptions& p) {
    p.specType = parse_spectrum_type( j );

    // source may be absent, null, empty string, empty array, or an array containing nulls
    // when FitNormBkgrndPeaks is set (fit only NORM background peaks).
    const bool has_source = j.contains("source") && !j["source"].is_null();
    if( has_source )
    {
      const json& sourcesParam = j["source"];
      if( sourcesParam.is_string() && !sourcesParam.get<std::string>().empty() )
      {
        p.sources = { sourcesParam.get<std::string>() };
      }else if( sourcesParam.is_array() )
      {
        for( const json &entry : sourcesParam )
        {
          if( entry.is_string() && !entry.get<std::string>().empty() )
            p.sources.push_back( entry.get<std::string>() );
          else if( !entry.is_null() )
            throw std::runtime_error( "source array entries must be strings or null" );
        }
      }else if( !sourcesParam.is_string() ) // non-empty string already handled above
      {
        throw std::runtime_error( "Invalid sources parameter: must be string or array of strings" );
      }
    }//if( has_source )

    // Parse options array; also accept legacy field names for backwards compatibility
    const std::string options_field = j.contains("options") ? "options"
                                    : j.contains("fitSrcPeaksOptions") ? "fitSrcPeaksOptions"
                                    : std::string();

    if( !options_field.empty() && j[options_field].is_array() )
    {
      static const std::map<std::string, FitPeaksForNuclides::FitSrcPeaksOptions> flag_map = {
        { "DoNotUseExistingRois",          FitPeaksForNuclides::FitSrcPeaksOptions::DoNotUseExistingRois },
        { "RefitInterferingAnalysisPeaks", FitPeaksForNuclides::FitSrcPeaksOptions::ExistingPeaksAsFreePeak },
        { "DoNotVaryEnergyCal",            FitPeaksForNuclides::FitSrcPeaksOptions::DoNotVaryEnergyCal },
        { "DoNotRefineEnergyCal",          FitPeaksForNuclides::FitSrcPeaksOptions::DoNotRefineEnergyCal },
        { "FitNormPeaks",                  FitPeaksForNuclides::FitSrcPeaksOptions::FitNormBkgrndPeaks },
        { "FitNormBkgrndPeaksDontUse",     FitPeaksForNuclides::FitSrcPeaksOptions::FitNormBkgrndPeaksDontUse },
      };

      for( const json &flag_val : j[options_field] )
      {
        if( !flag_val.is_string() )
          throw std::runtime_error( "options entries must be strings" );
        const std::string flag_str = flag_val.get<std::string>();

        if( flag_str == "DoNotAddToUserSession" )
        {
          p.doNotAddPeaksToUserSession = true;
          continue;
        }

        const auto it = flag_map.find( flag_str );
        if( it == flag_map.end() )
          throw std::runtime_error( "Unknown options flag: '" + flag_str + "'" );
        p.fitSrcPeaksOptions |= it->second;
      }
    }//if options present

    // Legacy standalone field; options array takes precedence if both present
    if( options_field != "options" )
      p.doNotAddPeaksToUserSession = get_boolean( j, "doNotAddPeaksToUserSession", false );

    // Validate: sources may only be empty when FitNormBkgrndPeaks is set
    const bool fit_norm = (p.fitSrcPeaksOptions & FitPeaksForNuclides::FitSrcPeaksOptions::FitNormBkgrndPeaks);
    if( p.sources.empty() && !fit_norm )
      throw std::runtime_error( "'source' must be given, unless 'options' has FitNormPeaks." );
  }

  /** Helper to extract an optional double from a JSON object if the key is present and non-null. */
  static std::optional<double> get_opt_double( const json &j, const char *key )
  {
    if( j.contains( key ) && !j[key].is_null() )
      return get_double( j[key] );
    return std::nullopt;
  }

  /** Helper to extract an optional bool from a JSON object if the key is present and non-null. */
  static std::optional<bool> get_opt_bool( const json &j, const char *key )
  {
    if( j.contains( key ) && !j[key].is_null() )
      return get_boolean( j, key );
    return std::nullopt;
  }

  /** Helper to extract an optional string from a JSON object if the key is present and non-null. */
  static std::optional<std::string> get_opt_string( const json &j, const char *key )
  {
    if( j.contains( key ) && !j[key].is_null() )
      return j[key].get<std::string>();
    return std::nullopt;
  }

  void from_json( const json &j, AnalystChecks::EditAnalysisPeakOptions &p )
  {
    p.energy = get_number( j, "energy" );

    // Parse spectrum type (default to Foreground)
    const std::string specTypeStr = j.value( "specType", std::string() );
    if( specTypeStr.empty() || specTypeStr == "Foreground" )
      p.specType = SpecUtils::SpectrumType::Foreground;
    else if( specTypeStr == "Background" )
      p.specType = SpecUtils::SpectrumType::Background;
    else if( specTypeStr == "Secondary" )
      p.specType = SpecUtils::SpectrumType::SecondForeground;
    else
      throw std::runtime_error( "Invalid spectrum type: " + specTypeStr );

    // Structural action (mutually exclusive with property fields)
    if( j.contains( "action" ) && !j["action"].is_null() )
    {
      const std::string action_str = j["action"].get<std::string>();
      p.structuralAction = AnalystChecks::structural_action_from_string( action_str );
      return; // structural actions ignore all property fields
    }

    // Gaussian peak properties
    p.meanEnergy            = get_opt_double( j, "meanEnergy" );
    p.fwhm                  = get_opt_double( j, "fwhm" );
    p.amplitude             = get_opt_double( j, "amplitude" );
    p.meanUncertainty       = get_opt_double( j, "meanUncertainty" );
    p.fwhmUncertainty       = get_opt_double( j, "fwhmUncertainty" );
    p.amplitudeUncertainty  = get_opt_double( j, "amplitudeUncertainty" );
    p.fitForMean            = get_opt_bool( j, "fitForMean" );
    p.fitForFwhm            = get_opt_bool( j, "fitForFwhm" );
    p.fitForAmplitude       = get_opt_bool( j, "fitForAmplitude" );

    // Skew
    p.skewType              = get_opt_string( j, "skewType" );
    p.skewPar0              = get_opt_double( j, "skewPar0" );
    p.skewPar1              = get_opt_double( j, "skewPar1" );
    p.skewPar2              = get_opt_double( j, "skewPar2" );
    p.skewPar3              = get_opt_double( j, "skewPar3" );
    p.skewPar4              = get_opt_double( j, "skewPar4" );
    p.skewPar5              = get_opt_double( j, "skewPar5" );
    p.fitForSkewPar0        = get_opt_bool( j, "fitForSkewPar0" );
    p.fitForSkewPar1        = get_opt_bool( j, "fitForSkewPar1" );
    p.fitForSkewPar2        = get_opt_bool( j, "fitForSkewPar2" );
    p.fitForSkewPar3        = get_opt_bool( j, "fitForSkewPar3" );
    p.fitForSkewPar4        = get_opt_bool( j, "fitForSkewPar4" );
    p.fitForSkewPar5        = get_opt_bool( j, "fitForSkewPar5" );

    // Continuum
    p.continuumType         = get_opt_string( j, "continuumType" );
    p.continuumCoef0        = get_opt_double( j, "continuumCoef0" );
    p.continuumCoef1        = get_opt_double( j, "continuumCoef1" );
    p.continuumCoef2        = get_opt_double( j, "continuumCoef2" );
    p.continuumCoef3        = get_opt_double( j, "continuumCoef3" );
    p.fitForContinuumCoef0  = get_opt_bool( j, "fitForContinuumCoef0" );
    p.fitForContinuumCoef1  = get_opt_bool( j, "fitForContinuumCoef1" );
    p.fitForContinuumCoef2  = get_opt_bool( j, "fitForContinuumCoef2" );
    p.fitForContinuumCoef3  = get_opt_bool( j, "fitForContinuumCoef3" );

    // ROI bounds
    p.roiLowerEnergy        = get_opt_double( j, "roiLowerEnergy" );
    p.roiUpperEnergy        = get_opt_double( j, "roiUpperEnergy" );

    // Source / metadata
    p.source                = get_opt_string( j, "source" );
    p.color                 = get_opt_string( j, "color" );
    p.userLabel             = get_opt_string( j, "userLabel" );

    // Usage flags
    p.useForEnergyCalibration   = get_opt_bool( j, "useForEnergyCalibration" );
    p.useForShieldingSourceFit  = get_opt_bool( j, "useForShieldingSourceFit" );
    p.useForManualRelEff        = get_opt_bool( j, "useForManualRelEff" );

    // Refit control
    p.refit                 = get_opt_bool( j, "refit" );
  }//void from_json( const json &j, AnalystChecks::EditAnalysisPeakOptions &p )

  /** Adds detailed peak info (skew, continuum, fitFor flags) to a peak JSON object.
   Only used for edit_analysis_peak responses to give the LLM full visibility.
   */
  void add_detailed_peak_info( json &peak_json, const shared_ptr<const PeakDef> &peak )
  {
    if( !peak || peak->type() != PeakDef::DefintionType::GaussianDefined )
      return;

    // Fit-for flags for Gaussian parameters
    json fitFor;
    fitFor["mean"] = peak->fitFor( PeakDef::CoefficientType::Mean );
    fitFor["fwhm"] = peak->fitFor( PeakDef::CoefficientType::Sigma );
    fitFor["amplitude"] = peak->fitFor( PeakDef::CoefficientType::GaussAmplitude );

    // Skew info
    const PeakDef::SkewType skew_type = peak->skewType();
    peak_json["skewType"] = PeakDef::to_string( skew_type );

    const size_t num_skew = PeakDef::num_skew_parameters( skew_type );
    if( num_skew > 0 )
    {
      json skew_params = json::object();
      const PeakDef::CoefficientType skew_coefs[] = {
        PeakDef::CoefficientType::SkewPar0, PeakDef::CoefficientType::SkewPar1,
        PeakDef::CoefficientType::SkewPar2, PeakDef::CoefficientType::SkewPar3,
        PeakDef::CoefficientType::SkewPar4, PeakDef::CoefficientType::SkewPar5
      };
      static_assert( static_cast<int>(PeakDef::CoefficientType::Chi2DOF - PeakDef::CoefficientType::SkewPar0) == 6 );

      for( size_t i = 0; i < num_skew; ++i )
      {
        const std::string key = "skewPar" + std::to_string( i );
        skew_params[key] = peak->coefficient( skew_coefs[i] );
        fitFor[key] = peak->fitFor( skew_coefs[i] );
      }
      peak_json["skewParams"] = skew_params;
    }

    // Continuum info
    const shared_ptr<const PeakContinuum> cont = peak->continuum();
    if( cont )
    {
      peak_json["continuumType"] = PeakContinuum::offset_type_name( cont->type() );
      peak_json["roiLowerEnergy"] = rount_to_hundredth( cont->lowerEnergy() );
      peak_json["roiUpperEnergy"] = rount_to_hundredth( cont->upperEnergy() );

      const size_t num_cont = PeakContinuum::num_parameters( cont->type() );
      if( num_cont > 0 )
      {
        json cont_coefs = json::object();
        const std::vector<bool> cont_fitfor = cont->fitForParameter();

        for( size_t i = 0; i < num_cont; ++i )
        {
          const std::string key = "continuumCoef" + std::to_string( i );
          // Get coefficient values from the continuum's parameters
          const std::vector<double> &vals = cont->parameters();
          if( i < vals.size() )
            cont_coefs[key] = vals[i];
          if( i < cont_fitfor.size() )
            fitFor[key] = static_cast<bool>( cont_fitfor[i] );
        }
        peak_json["continuumCoefs"] = cont_coefs;
      }
    }

    peak_json["fitFor"] = fitFor;
  }//add_detailed_peak_info(...)


  void to_json( json &j, const AnalystChecks::EditAnalysisPeakStatus &p, const shared_ptr<const SpecUtils::Measurement> &meas )
  {
    j = json{
      {"success", p.success},
      {"message", p.message},
      {"refitPerformed", p.refitPerformed}
    };

    if( p.modifiedPeak )
    {
      json peak_info;
      to_json( peak_info, *p.modifiedPeak, meas );
      add_detailed_peak_info( peak_info, *p.modifiedPeak );
      j["modifiedPeak"] = peak_info;
    }

    if( !p.peaksInRoi.empty() )
    {
      json roi_peaks = json::array();
      for( const auto &peak : p.peaksInRoi )
      {
        json peak_json;
        to_json( peak_json, peak, meas );
        roi_peaks.push_back( peak_json );
      }
      j["peaksInRoi"] = roi_peaks;
    }
  }//void to_json( json &j, const AnalystChecks::EditAnalysisPeakStatus &p, const shared_ptr<const SpecUtils::Measurement> &meas )

  void to_json( json &j, const AnalystChecks::ComptonPeakCheckStatus &p )
  {
    j["FeatureType"] = AnalystChecks::to_string(p.type);
    j["Confidence"] = AnalystChecks::to_string(p.confidence);
    j["noCandidatePeak"] = p.noCandidatePeak;
    j["searchWindow_keV"] = rount_to_hundredth( p.searchWindow );
    if( p.nearestPeakEnergy.has_value() )
    {
      j["nearestPeak_keV"] = rount_to_hundredth( *p.nearestPeakEnergy );
      j["nearestPeakDistance_keV"] = rount_to_hundredth( *p.nearestPeakDistance );
    }
    if( !p.reason.empty() )
      j["reason"] = p.reason;

    if( !p.noCandidatePeak && (p.confidence != AnalystChecks::ComptonScatterConfidence::No) )
    {
      j["CandidateExpectedDetectorFwhm_keV"] = round_to_sig_figs( p.expectedDetectorFwhm, 3 );
      j["CandidateObservedFwhm_keV"] = round_to_sig_figs( p.candidateFwhm, 3 );
      j["CandidateMean_keV"] = rount_to_hundredth( p.candidateMean );

      if( p.parentInfo.has_value() )
      {
        const AnalystChecks::ComptonScatterParentInfo &parent = p.parentInfo.value();

        j["ParentMean_keV"] = rount_to_hundredth( parent.parentEnergy );
        j["ParentFwhm_keV"] = round_to_sig_figs( parent.parentFwhm, 3 );
        if( p.type != AnalystChecks::ComptonScatterType::ComptonEdge )
          j["ScatterAngle_degrees"] = round_to_sig_figs( parent.scatterAngle, 3 );

        j["CandidateAreaDividedByParentArea"] = round_to_sig_figs( parent.areaFraction, 3 );

        if( parent.userLabel.has_value() && !parent.userLabel.value().empty() )
          j["SuggestedCandidatePeakLabel"] = parent.userLabel.value(); // e.g. "Compton scatter from Co60 1332.50 keV peak"
      }//if( p.parentInfo.has_value() )
    }//if( a candidate peak was evaluated )

    json parents = json::array();
    for( const AnalystChecks::ComptonKinematicParent &kp : p.kinematicParents )
    {
      json parent = json{
        {"parentEnergy_keV", rount_to_hundredth( kp.parentEnergy )},
        {"backscatterPeak_keV", rount_to_hundredth( kp.backscatterEnergy )},
        {"comptonEdge_keV", rount_to_hundredth( kp.comptonEdgeEnergy )},
        {"feature", AnalystChecks::to_string( kp.feature )},
        {"regionConfidence", AnalystChecks::to_string( kp.confidence )},
        {"parentArea", round_to_sig_figs( kp.parentArea, 3 )},
        {"prominence", round_to_sig_figs( kp.prominence, 2 )},
        {"excessOverInterpolationSigma", round_to_sig_figs( kp.excessSigma, 2 )}
      };
      if( kp.parentCps >= 0.0 )
        parent["parentCps"] = LlmTools::compact_rate( kp.parentCps );
      if( kp.parentSource.has_value() )
        parent["parentSource"] = *kp.parentSource;
      if( kp.scatterAngle >= 0.0 )
        parent["scatterAngle_degrees"] = round_to_sig_figs( kp.scatterAngle, 3 );
      parents.push_back( std::move(parent) );
    }//for( loop over kinematic parents )
    j["kinematicParents"] = std::move(parents);
  }//void to_json( json &j, const AnalystChecks::ComptonPeakCheckStatus &p )


  void from_json( const json &j, AnalystChecks::ComptonPeakCheckOptions &p )
  {
    p.energy = get_number( j, "energy" );

    // Parse spectrum type (default to Foreground)
    const string specTypeStr = j.value("specType", std::string());
    if( specTypeStr.empty() || SpecUtils::iequals_ascii(specTypeStr, "Foreground") )
    {
      p.specType = SpecUtils::SpectrumType::Foreground;
    }else if( SpecUtils::iequals_ascii( specTypeStr, "Background" ) )
    {
      p.specType = SpecUtils::SpectrumType::Background;
    }else if( SpecUtils::iequals_ascii( specTypeStr, "Secondary" ) )
    {
      p.specType = SpecUtils::SpectrumType::SecondForeground;
    }else
    {
      throw std::runtime_error( "Invalid spectrum type: " + specTypeStr );
    }
  }//void from_json( const json &j, AnalystChecks::EscapePeakCheckOptions &p )


  void from_json( const json &j, AnalystChecks::BetaContinuumCheckOptions &p )
  {
    // Optional spectrum type (default Foreground); Background is not allowed - it is the baseline.
    const string specTypeStr = j.value("specType", std::string());
    if( specTypeStr.empty() || SpecUtils::iequals_ascii(specTypeStr, "Foreground") )
    {
      p.specType = SpecUtils::SpectrumType::Foreground;
    }else if( SpecUtils::iequals_ascii( specTypeStr, "Secondary" ) )
    {
      p.specType = SpecUtils::SpectrumType::SecondForeground;
    }else
    {
      throw std::runtime_error( "Invalid spectrum type for beta_continuum_check: '" + specTypeStr
                                + "' - must be 'Foreground' or 'Secondary'" );
    }
  }//void from_json( const json &j, AnalystChecks::BetaContinuumCheckOptions &p )


  void to_json( json &j, const AnalystChecks::BetaContinuumPeakInfo &p )
  {
    j = json{
      {"Energy_keV", rount_to_hundredth(p.energy)},
      {"Amplitude_counts", rount_to_hundredth(p.amplitude)},
      {"NumSigmaElevatedOverBackground", rount_to_hundredth(p.numSigmaElevated)}
    };
    if( p.isAnnihilation )
      j["IsAnnihilation"] = true;
  }//void to_json( json &j, const AnalystChecks::BetaContinuumPeakInfo &p )


  void to_json( json &j, const AnalystChecks::BetaContinuumCheckStatus &p )
  {
    j["Verdict"] = AnalystChecks::to_string( p.verdict );
    j["ContinuumElevationSigma"] = rount_to_hundredth( p.continuumElevationSigma );

    // Fixed interpretive text for the suggestive verdicts, so the caveats sit in the result the
    // model is looking at when it concludes - not only in the tool description.
    switch( p.verdict )
    {
      case AnalystChecks::BetaContinuumVerdict::BremLike:
        j["Interpretation"] = "The net continuum shape is consistent with bremsstrahlung -"
          " suggestive, not definitive. A pure beta emitter is the most common cause, but an"
          " x-ray generator (termination ~ tube kVp, usually <450 keV) or a heavily shielded"
          " source such as depleted uranium can produce a similar continuum. Candidate nuclides"
          " are endpoint-consistency matches only, NOT an identification.";
        break;
      case AnalystChecks::BetaContinuumVerdict::Ambiguous:
        j["Interpretation"] = "Continuum elevation is present but the shape evidence is marginal;"
          " corroborate (e.g. background-subtracted spectrum image, other context) before"
          " concluding for or against a beta source.";
        break;
      case AnalystChecks::BetaContinuumVerdict::AnnihilationDominated:
        j["Interpretation"] = "A strong 511 keV annihilation peak dominates and the continuum ends"
          " just above it - more consistent with a positron source (e.g. F-18) than a pure"
          " beta-minus emitter.";
        break;
      case AnalystChecks::BetaContinuumVerdict::NotBremLike:
      {
        // "Not beta" is easily read as "nothing there", so say when something is.
        if( p.continuumElevationSigma < 5.0 )
          break;

        char buffer[128];
        snprintf( buffer, sizeof(buffer), "%.0f sigma", p.continuumElevationSigma );
        if( !p.elevatedGammaPeaks.empty() )
        {
          j["Interpretation"] = "No evidence of a beta emitter: the continuum is above background (" + string(buffer)
                                + "), but so are gamma peaks (ElevatedGammaPeaks), and their Compton scatter makes such a"
                                " continuum.  This check can not rule out a beta emitter besides them; only a continuum excess"
                                " well above the highest of those peaks, not from pile-up, would be a sign of something more.";
        }else
        {
          string msg = "Not shaped like a pure beta emitter, but NOT just background: the continuum is "
                       + string(buffer) + " above it, with no gamma peak (besides any at 511 keV) to explain that.";
          if( p.terminationEnergy.has_value() && (*p.terminationEnergy > 2700.0) )
          {
            snprintf( buffer, sizeof(buffer), "%.0f keV", *p.terminationEnergy );
            msg += "  An excess reaching " + string(buffer) + " without gamma peaks is what a neutron or spontaneous"
                   " fission source (e.g. Cf252) looks like: report that as a source if the counts above 2640 keV (or the"
                   " neutron counts) are above background too, and a high count rate (pile-up) does not explain them.";
          }
          j["Interpretation"] = msg;
        }//if( gamma peaks ) / else
        break;
      }//case NotBremLike

      case AnalystChecks::BetaContinuumVerdict::BackgroundNotLoaded:
      case AnalystChecks::BetaContinuumVerdict::NoContinuumElevation:
        break;
    }//switch( verdict )

    if( p.modeEnergy.has_value() )
      j["ContinuumMaximumEnergy_keV"] = rount_to_hundredth( *p.modeEnergy );
    if( p.terminationEnergy.has_value() )
    {
      // Emphasized in the field name: this is a lower bound, not the endpoint itself.
      j["TerminationEnergy_keV_LowerBoundOnBetaEndpoint"] = rount_to_hundredth( *p.terminationEnergy );
    }
    if( p.terminationRatio.has_value() )
      j["TerminationRatio"] = rount_to_hundredth( *p.terminationRatio );
    if( p.characteristicEnergy.has_value() )
      j["CharacteristicDecayEnergy_keV"] = rount_to_hundredth( *p.characteristicEnergy );
    if( p.fitChi2Dof.has_value() )
      j["FitChi2PerDof"] = rount_to_hundredth( *p.fitChi2Dof );
    if( p.fitOutlierFraction.has_value() )
      j["FitOutlierFraction"] = rount_to_hundredth( *p.fitOutlierFraction );
    if( p.fitMaxSegmentResidual.has_value() )
      j["FitMaxSegmentResidualSigma"] = rount_to_hundredth( *p.fitMaxSegmentResidual );

    if( !p.elevatedGammaPeaks.empty() )
    {
      json peaks = json::array();
      for( const AnalystChecks::BetaContinuumPeakInfo &info : p.elevatedGammaPeaks )
      {
        json pk;
        to_json( pk, info );
        peaks.push_back( pk );
      }
      j["ElevatedGammaPeaks"] = peaks;
    }

    if( !p.xrayRegionPeaks.empty() )
    {
      json peaks = json::array();
      for( const AnalystChecks::BetaContinuumPeakInfo &info : p.xrayRegionPeaks )
      {
        json pk;
        to_json( pk, info );
        peaks.push_back( pk );
      }
      j["XrayRegionPeaks"] = peaks;
    }

    if( p.annihilationDominant )
      j["AnnihilationDominant"] = true;

    if( p.highEnergyTailUpperEnergy.has_value() )
      j["HighEnergyTailUpperEnergy_keV"] = rount_to_hundredth( *p.highEnergyTailUpperEnergy );
    if( p.highEnergyTailSigma.has_value() )
      j["HighEnergyTailSigma"] = rount_to_hundredth( *p.highEnergyTailSigma );

    if( !p.candidateNuclides.empty() )
    {
      json candidates = json::array();
      for( const AnalystChecks::BetaContinuumCandidateNuclide &candidate : p.candidateNuclides )
      {
        json c;
        c["Nuclide"] = candidate.nuclide;
        c["BetaEndpoint_keV"] = rount_to_hundredth( candidate.betaEndpoint );
        if( !candidate.note.empty() )
          c["Note"] = candidate.note;
        candidates.push_back( c );
      }
      j["ConsistentPureBetaNuclides"] = candidates;
    }

    if( !p.warnings.empty() )
      j["Warnings"] = p.warnings;
  }//void to_json( json &j, const AnalystChecks::BetaContinuumCheckStatus &p )


  void from_json( const json &j, AnalystChecks::EscapePeakCheckOptions &p )
  {
    p.energy = get_number( j, "energy" );

    // Parse spectrum type (default to Foreground)
    std::string specTypeStr = j.value("specType", std::string());
    if( specTypeStr.empty() || specTypeStr == "Foreground" )
    {
      p.specType = SpecUtils::SpectrumType::Foreground;
    }else if( specTypeStr == "Background" )
    {
      p.specType = SpecUtils::SpectrumType::Background;
    }else if( specTypeStr == "Secondary" )
    {
      p.specType = SpecUtils::SpectrumType::SecondForeground;
    }else
    {
      throw std::runtime_error( "Invalid spectrum type: " + specTypeStr );
    }
  }//void from_json( const json &j, AnalystChecks::EscapePeakCheckOptions &p )

  json escape_check_peak_json( const AnalystChecks::EscapeCheckPeak &p )
  {
    json answer = json{
      {"energy", rount_to_hundredth( p.peak->mean() )},
      {"area", round_to_sig_figs( p.peak->peakArea(), 3 )}
    };
    if( p.source.has_value() )
      answer["source"] = *p.source;
    return answer;
  }//escape_check_peak_json(...)


  void to_json( json &j, const AnalystChecks::EscapePeakCheckStatus &p )
  {
    j = json::object();
    j["belowPairProductionThreshold"] = p.belowPairProductionThreshold;

    // Where this peak's own escape peaks would be (only when physical), and whether peaks are there
    if( p.potentialSingleEscapePeakEnergy.has_value() )
      j["potentialSingleEscapePeakEnergy"] = rount_to_hundredth( *p.potentialSingleEscapePeakEnergy );
    if( p.potentialDoubleEscapePeakEnergy.has_value() )
      j["potentialDoubleEscapePeakEnergy"] = rount_to_hundredth( *p.potentialDoubleEscapePeakEnergy );
    if( p.singleEscapePeakFound.has_value() )
      j["singleEscapePeakFound"] = escape_check_peak_json( *p.singleEscapePeakFound );
    if( p.doubleEscapePeakFound.has_value() )
      j["doubleEscapePeakFound"] = escape_check_peak_json( *p.doubleEscapePeakFound );

    // Where its parent would be, if this peak were an escape peak, and the peaks found there
    j["potentialParentPeakSingleEscape"] = rount_to_hundredth( p.potentialParentPeakSingleEscape );
    j["potentialParentPeakDoubleEscape"] = rount_to_hundredth( p.potentialParentPeakDoubleEscape );
    if( p.peakAtPotentialSingleEscapeParent.has_value() )
      j["peakAtPotentialSingleEscapeParent"] = escape_check_peak_json( *p.peakAtPotentialSingleEscapeParent );
    if( p.peakAtPotentialDoubleEscapeParent.has_value() )
      j["peakAtPotentialDoubleEscapeParent"] = escape_check_peak_json( *p.peakAtPotentialDoubleEscapeParent );

    if( p.parentPeak.has_value() )
    {
      json parent_info = json{
        {"parentPeakEnergy", rount_to_hundredth(p.parentPeak->parentPeakEnergy)},
        {"escapeType", AnalystChecks::to_string(p.parentPeak->escapeType) }
      };

      if( p.parentPeak->sourceLabel.has_value() )
        parent_info["sourceLabel"] = *p.parentPeak->sourceLabel;

      if( p.parentPeak->userLabel.has_value() )
        parent_info["userLabel"] = *p.parentPeak->userLabel;

      j["parentPeak"] = parent_info;
    }

    if( !p.detectorMaterialAssumed.empty() )
      j["detectorMaterialAssumed"] = p.detectorMaterialAssumed;

    json xray_escapes = json::array();
    for( const AnalystChecks::XrayEscapeInfo &x : p.xrayEscapes )
    {
      json xj = json{
        {"xray", x.element + " " + x.line},
        {"xrayEnergy_keV", rount_to_hundredth( x.xrayEnergy )},
        {"parentEnergy_keV", rount_to_hundredth( x.parentEnergy )},
        {"maxEscapeFraction", round_to_sig_figs( x.maxEscapeFraction, 2 )},
        {"plausible", x.plausible}
      };
      if( x.parentPeak.has_value() )
        xj["parentPeak"] = escape_check_peak_json( *x.parentPeak );
      if( x.areaRatio.has_value() )
        xj["areaRatio"] = round_to_sig_figs( *x.areaRatio, 2 );
      xray_escapes.push_back( std::move(xj) );
    }//for( loop over x-ray escapes )
    j["xrayEscapes"] = std::move(xray_escapes);

    if( !p.notes.empty() )
      j["notes"] = p.notes;
  }//void to_json( json &j, const AnalystChecks::EscapePeakCheckStatus &p )

  void from_json( const json &j, AnalystChecks::SumPeakCheckOptions &p )
  {
    p.energy = get_number( j, "energy" );

    // Parse spectrum type (default to Foreground)
    std::string specTypeStr = j.value("specType", std::string());
    if( specTypeStr.empty() || specTypeStr == "Foreground" )
    {
      p.specType = SpecUtils::SpectrumType::Foreground;
    }else if( specTypeStr == "Background" )
    {
      p.specType = SpecUtils::SpectrumType::Background;
    }else if( specTypeStr == "Secondary" )
    {
      p.specType = SpecUtils::SpectrumType::SecondForeground;
    }else
    {
      throw std::runtime_error( "Invalid spectrum type: " + specTypeStr );
    }

    // Parse optional distance parameter
    p.distance = LlmTools::get_length( j, "distance" );
  }//void from_json( const json &j, AnalystChecks::SumPeakCheckOptions &p )

  void to_json( json &j, const AnalystChecks::SumPeakCheckStatus &p )
  {
    j = json{
      {"searchWindow", rount_to_hundredth(p.searchWindow)}
    };

    if( p.sumPeakInfo.has_value() )
    {
      json sum_info = json{
        {"sumType", AnalystChecks::to_string(p.sumPeakInfo->sumType) }
      };

      // Serialize first peak information
      if( p.sumPeakInfo->firstPeak )
      {
        json first_peak = json{
          {"energy", rount_to_hundredth(p.sumPeakInfo->firstPeak->mean())},
          {"area", rount_to_hundredth(p.sumPeakInfo->firstPeak->peakArea())}
        };

        // Add source information if available
        if( p.sumPeakInfo->firstPeak->parentNuclide() )
          first_peak["source"] = p.sumPeakInfo->firstPeak->parentNuclide()->symbol;
        else if( p.sumPeakInfo->firstPeak->reaction() )
          first_peak["source"] = p.sumPeakInfo->firstPeak->reaction()->name();
        else if( p.sumPeakInfo->firstPeak->xrayElement() )
          first_peak["source"] = p.sumPeakInfo->firstPeak->xrayElement()->symbol;

        sum_info["firstPeak"] = first_peak;
      }

      // Serialize second peak information
      if( p.sumPeakInfo->secondPeak )
      {
        json second_peak = json{
          {"energy", rount_to_hundredth(p.sumPeakInfo->secondPeak->mean())},
          {"area", rount_to_hundredth(p.sumPeakInfo->secondPeak->peakArea())}
        };

        // Add source information if available
        if( p.sumPeakInfo->secondPeak->parentNuclide() )
          second_peak["source"] = p.sumPeakInfo->secondPeak->parentNuclide()->symbol;
        else if( p.sumPeakInfo->secondPeak->reaction() )
          second_peak["source"] = p.sumPeakInfo->secondPeak->reaction()->name();
        else if( p.sumPeakInfo->secondPeak->xrayElement() )
          second_peak["source"] = p.sumPeakInfo->secondPeak->xrayElement()->symbol;

        sum_info["secondPeak"] = second_peak;
      }

      // Add labels if available
      if( p.sumPeakInfo->userLabel.has_value() )
        sum_info["userLabel"] = *p.sumPeakInfo->userLabel;

      // Add coincidence fraction for cascade sums
      if( p.sumPeakInfo->coincidenceFraction.has_value() )
        sum_info["coincidenceFraction"] = round_to_sig_figs( *p.sumPeakInfo->coincidenceFraction, 3 );
      if( p.sumPeakInfo->cascadeNuclide.has_value() )
        sum_info["cascadeNuclide"] = *p.sumPeakInfo->cascadeNuclide;
      if( p.sumPeakInfo->coincidenceType.has_value() )
        sum_info["coincidenceType"] = *p.sumPeakInfo->coincidenceType;
      if( p.sumPeakInfo->cascadeAlsoPossible )
        sum_info["cascadeAlsoPossible"] = true;
      if( p.sumPeakInfo->observedSumCps.has_value() )
        sum_info["observedSumCps"] = LlmTools::compact_rate( *p.sumPeakInfo->observedSumCps );
      if( p.sumPeakInfo->expectedRandomSumCps.has_value() )
        sum_info[p.pileupTauIsUpperBound ? "expectedRandomSumCpsUpperBound" : "expectedRandomSumCps"]
                                         = LlmTools::compact_rate( *p.sumPeakInfo->expectedRandomSumCps );
      if( !p.sumPeakInfo->reason.empty() )
        sum_info["reason"] = p.sumPeakInfo->reason;

      j["sumPeakInfo"] = sum_info;
    }

    if( p.pileupTau.has_value() )
    {
      j[p.pileupTauIsUpperBound ? "pileupTimeConstantUpperBound_s" : "pileupTimeConstant_s"] = round_to_sig_figs( *p.pileupTau, 2 );
      j["pileupTimeConstantSource"] = p.pileupTauSource;
    }

    if( !p.otherSourcesAtThisEnergy.empty() )
      j["otherSourcesWithLinesAtThisEnergy"] = p.otherSourcesAtThisEnergy;
  }//void to_json( json &j, const AnalystChecks::SumPeakCheckStatus &p )

  /** Format a count value to appropriate precision based on magnitude.
   * Uses snprintf to guarantee clean decimal output (no trailing noise digits from IEEE 754).
   */
  static double format_count_value( const double val )
  {
    if( val == std::floor( val ) )
      return val;

    char buf[32];
    if( val >= 1000.0 )
      snprintf( buf, sizeof(buf), "%.0f", val );
    else if( val >= 100.0 )
      snprintf( buf, sizeof(buf), "%.1f", val );
    else if( val >= 10.0 )
      snprintf( buf, sizeof(buf), "%.2f", val );
    else
      return val;

    return strtod( buf, nullptr );
  }//format_count_value(...)


  void to_json( json &j, const AnalystChecks::SpectrumCountsInEnergyRange::BackgroundSecondaryInfo &c )
  {
    j = json{
      {"counts", c.counts},
      {"cps", LlmTools::compact_rate( c.cps )},
      {"numSigmaCpsRelForeground", rount_to_hundredth( c.num_sigma_rel_foreground )}
    };

    if( !c.channel_counts.empty() )
    {
      j["liveTimeScaleFactor"] = rount_to_hundredth( c.live_time_scale_factor );

      json counts_array = json::array();
      for( const float v : c.channel_counts )
        counts_array.push_back( format_count_value( static_cast<double>(v) ) );
      j["channelCounts"] = counts_array;
    }
  }//to_json( BackgroundSecondaryInfo )


  void to_json( json &j, const AnalystChecks::SpectrumCountsInEnergyRange &c )
  {
    j = json{
      {"lowerEnergy", rount_to_hundredth( c.lower_energy )},
      {"upperEnergy", rount_to_hundredth( c.upper_energy )},
      {"foregroundCounts", c.foreground_counts},
      {"foregroundCps", LlmTools::compact_rate( c.foreground_cps )}
    };

    if( !c.channel_lower_energies.empty() )
    {
      json energies_array = json::array();
      for( const float e : c.channel_lower_energies )
        energies_array.push_back( rount_to_hundredth( static_cast<double>(e) ) );
      j["channelEnergies"] = energies_array;

      json counts_array = json::array();
      for( const float v : c.foreground_channel_counts )
        counts_array.push_back( format_count_value( static_cast<double>(v) ) );
      j["foregroundChannelCounts"] = counts_array;

      if( c.channel_combine_factor > 1 )
        j["channelCombineFactor"] = c.channel_combine_factor;
    }

    if( c.background_info.has_value() )
    {
      json background_json;
      to_json( background_json, c.background_info.value() );
      j["backgroundInfo"] = background_json;
    }

    if( c.secondary_info.has_value() )
    {
      json secondary_json;
      to_json( secondary_json, c.secondary_info.value() );
      j["secondaryInfo"] = secondary_json;
    }
  }//to_json( SpectrumCountsInEnergyRange )


  void to_json(json& j, const DetectionLimitCalc::CurrieMdaResult& result) {
    j = json{
      {"gammaEnergy", result.input.gamma_energy},
      {"roiLowerEnergy", result.input.roi_lower_energy},
      {"roiUpperEnergy", result.input.roi_upper_energy},
      {"numLowerSideChannels", result.input.num_lower_side_channels},
      {"numUpperSideChannels", result.input.num_upper_side_channels},
      {"detectionProbability", result.input.detection_probability},
      {"additionalUncertainty", result.input.additional_uncertainty},
      {"firstPeakRegionChannel", static_cast<int>(result.first_peak_region_channel)},
      {"lastPeakRegionChannel", static_cast<int>(result.last_peak_region_channel)},
      {"peakRegionCountsSum", result.peak_region_counts_sum},
      {"estimatedPeakContinuumCounts", result.estimated_peak_continuum_counts},
      {"estimatedPeakContinuumUncert", result.estimated_peak_continuum_uncert},
      {"decisionThreshold", result.decision_threshold},
      {"detectionLimit", result.detection_limit},
      {"sourceCounts", result.source_counts},
      // ISO 11929-1:2019 Formula (44)/(45).  `sourceCounts` is the primary result, and is what
      //  `peakPresentInData` is decided on; the best estimate is what ISO says to quote as the
      //  measured value, and is what the GUI and reports show.
      {"bestEstimateCounts", result.best_estimate},
      {"bestEstimateCountsUncert", result.best_estimate_uncert},
      {"lowerLimit", result.lower_limit},
      {"upperLimit", result.upper_limit},
      {"peakPresentInData", (result.source_counts > result.decision_threshold)}
    };
  }
   
  
  
  // Call the AnalystChecks function to actually get the peaks
  void to_json(json& j, const AnalystChecks::GetUserPeakStatus &p, const shared_ptr<const SpecUtils::Measurement> &meas ) {
    json peak_rois;
    to_json( peak_rois, p.peaks, meas );

    j = json{{"rois", peak_rois}};
  }

  void to_json( json &j, const std::vector<std::string> &sources )
  {
    if( sources.empty() )
      j = json{{"sources", "none"}};
    else
      j = json{{"sources", sources}};
  }

  /** Helper function to create simplified peak JSON with essential fields.
   
   Creates a JSON object for a peak containing: energy, fwhm, amplitude, amplitudeUncert, numSigma, and cps.
   
   @param peak The peak to convert to simplified JSON
   @param meas Optional measurement data (used to calculate cps from live_time)
   @param include_source If true, includes source information (nuclide, element, or reaction) if assigned to the peak
   @returns JSON object with simplified peak data, or empty JSON object if peak is not GaussianDefined
   */
  json peak_to_simplified_json( const shared_ptr<const PeakDef> &peak, 
                                 const shared_ptr<const SpecUtils::Measurement> &meas,
                                 const bool include_source )
  {
    json peak_json;
    
    if( !peak || (peak->type() != PeakDef::DefintionType::GaussianDefined) )
      return peak_json;
    
    peak_json["energy"] = rount_to_hundredth( peak->mean() );
    peak_json["fwhm"] = rount_to_hundredth( peak->fwhm() );
    peak_json["amplitude"] = rount_to_hundredth( peak->amplitude() );
    peak_json["amplitudeUncert"] = rount_to_hundredth( peak->amplitudeUncert() );
    
    if( peak->amplitudeUncert() > 0.0 )
      peak_json["numSigma"] = rount_to_hundredth( peak->amplitude() / peak->amplitudeUncert() );
    
    if( meas && (meas->live_time() > 0.0) )
    {
      peak_json["cps"] = LlmTools::compact_rate( peak->amplitude() / meas->live_time() );
      if( peak->amplitudeUncert() > 0.0 )
        peak_json["cpsUncert"] = LlmTools::compact_rate( peak->amplitudeUncert() / meas->live_time() );
    }

    if( peak->chi2Defined() )
      peak_json["chi2dof"] = rount_to_hundredth( peak->chi2dof() );

    if( include_source )
    {
      // Include source information if assigned
      if( const SandiaDecay::Nuclide * const nuc = peak->parentNuclide() )
        peak_json["source"] = nuc->symbol;
      else if( const SandiaDecay::Element * const el = peak->xrayElement() )
        peak_json["source"] = el->symbol;
      else if( const ReactionGamma::Reaction * const rctn = peak->reaction() )
        peak_json["source"] = rctn->name();
    }
    
    return peak_json;
  }

  void to_json(json& j, const AnalystChecks::FitPeaksForNuclideStatus &p, const shared_ptr<const SpecUtils::Measurement> &meas ) {
    
    
    if( p.noObservablePeaksFit )
    {
      j["note"] = "No observable peaks were fit for the requested source. "
        "The most likely cause is that the source is not present in the spectrum"
        " (e.g., only partial peak matching occurred and remaining peaks indicate incompatibility with the source)"
        ", but other causes are possible (poor statistics, poor energy calibration, an issue in the fitting code, etc).";
    }
    
    // Return simplified peak information instead of full verbose format
    if( !p.fitPeaks.empty() )
    {
      json peaks_array = json::array();
      for( const shared_ptr<const PeakDef> &peak : p.fitPeaks )
      {
        json peak_json = peak_to_simplified_json( peak, meas, true );
        if( !peak_json.empty() )
          peaks_array.push_back( peak_json );
      }
    
      j = json{{"peaks", peaks_array}};
    }//if( !p.fitPeaks.empty() )

    if( !p.peaksToRemove.empty() )
    {
      json means_array = json::array();
      for( const shared_ptr<const PeakDef> &peak : p.peaksToRemove )
      {
        if( peak )
          means_array.push_back( peak->mean() );
      }

      // If peaks were already removed from the session, use past-tense key;
      //  otherwise indicate they still need to be removed.
      if( p.peaksWereRemovedFromSession )
        j["originalPeaksRemoved_means_keV"] = means_array;
      else
        j["originalPeaksToRemove_means_keV"] = means_array;
    }//if( !p.peaksToRemove.empty() )

    if( !p.warnings.empty() )
      j["warnings"] = p.warnings;

    // No DRF is loaded: the source's line intensities were weighted with this one's efficiency
    if( !p.standInDrfName.empty() )
      j["standInDrf"] = p.standInDrfName;
  }


  /** Adds to a tool result which of the foreground peaks just fit for a source the loaded background has
   too, at about the same rate.  Fitting, e.g., Th232 to a Th228 source also fits the background's Ac228
   peaks, which would otherwise look like proof of Th232; if the other lines show that it is not Th232, that
   is said too.
   GUI thread; does not start a peak search of the background. */
  void add_background_level_peaks( json &result, const vector<shared_ptr<const PeakDef>> &fit_peaks,
                                   const SpecUtils::SpectrumType type, InterSpec *interspec )
  {
    const double max_sigma_above = 3.0;

    if( !interspec || (type != SpecUtils::SpectrumType::Foreground) )
      return;

    const shared_ptr<const SpecUtils::Measurement> foreground = interspec->displayedHistogram( type );
    const shared_ptr<const SpecUtils::Measurement> background
                                  = interspec->displayedHistogram( SpecUtils::SpectrumType::Background );
    const shared_ptr<SpecMeas> back_meas = interspec->measurment( SpecUtils::SpectrumType::Background );
    if( !foreground || !background || !back_meas || (foreground->live_time() <= 0.0f) || (background->live_time() <= 0.0f) )
      return;

    const shared_ptr<const deque<shared_ptr<const PeakDef>>> back_peaks
          = back_meas->automatedSearchPeaks( interspec->displayedSamples( SpecUtils::SpectrumType::Background ) );
    if( !back_peaks )
    {
      // Otherwise not having the list below would look like all the peaks are above background
      if( !fit_peaks.empty() )
        result["backgroundLevelPeaks_note"] = "Not checked which of these peaks the background has too, as its peaks have"
                                              " not been searched for yet; compare with the background before using them"
                                              " as evidence.";
      return;
    }

    if( back_peaks->empty() )
      return;

    const vector<shared_ptr<const PeakDef>> back_peak_vec( begin(*back_peaks), end(*back_peaks) );

    // How much higher the rate of a foreground peak is than that of the background peak at its energy, if there is one
    struct Excess { double cps, uncert; bool in_background; };
    const auto excess_of = [&]( const PeakDef &peak, const vector<shared_ptr<const PeakDef>> &fore_peaks ) -> Excess {
      shared_ptr<const PeakDef> match;
      for( const shared_ptr<const PeakDef> &candidate : back_peak_vec )
      {
        if( !candidate || !candidate->gausPeak() )
          continue;
        const double distance = fabs( candidate->mean() - peak.mean() );
        if( (distance < 0.75*0.5*(candidate->fwhm() + peak.fwhm()))
           && (!match || (distance < fabs( match->mean() - peak.mean() ))) )
          match = candidate;
      }

      const double fore_uncert = AnalystChecks::elevation_test_uncert( peak, fore_peaks, foreground ) / foreground->live_time();
      if( !match )
        return { peak.amplitude() / foreground->live_time(), fore_uncert, false };

      const double back_uncert = AnalystChecks::elevation_test_uncert( *match, back_peak_vec, background ) / background->live_time();
      return { (peak.amplitude() / foreground->live_time()) - (match->amplitude() / background->live_time()),
               sqrt( fore_uncert*fore_uncert + back_uncert*back_uncert ), true };
    };//excess_of(...)

    shared_ptr<const PeakDef> tl208_583;
    json energies = json::array();
    for( const shared_ptr<const PeakDef> &peak : fit_peaks )
    {
      if( !peak || !peak->gausPeak() )
        continue;

      const Excess excess = excess_of( *peak, fit_peaks );
      if( excess.in_background && (excess.cps < max_sigma_above*excess.uncert) )
        energies.push_back( rount_to_hundredth( peak->mean() ) );
      else if( peak->parentNuclide() && (peak->parentNuclide()->symbol == "Th232") && (fabs( peak->gammaParticleEnergy() - 583.2 ) < 0.5) )
        tl208_583 = peak;
    }//for( const shared_ptr<const PeakDef> &peak : fit_peaks )

    // Without the 609 keV line of Bi214 being resolved from it, the excess at 583 keV can be of radium
    if( tl208_583 && (tl208_583->fwhm() > 0.5*(609.3 - 583.2)) )
      tl208_583.reset();

    // The one case where the background decides between two common sources: Th228 and U232 have the 583 keV line of Th232, but not its
    //  911 keV one (from Ac228), which is in every background.  Per decay of Th232, 911 keV is 0.85 times as intense as 583 keV; any
    //  shielding attenuates it less; and no detector's efficiency falls faster with energy than photoelectric absorption does, about as
    //  E^-2.5.  So the excess at 583 keV gives the least there can be at 911 keV, whatever the shielding and detector.
    if( tl208_583 )
    {
      // The fit leaves out lines that are not above background, so the peak is mostly one of the automated search
      vector<shared_ptr<const PeakDef>> fore_peaks = fit_peaks;
      const shared_ptr<SpecMeas> fore_meas = interspec->measurment( type );
      const shared_ptr<const deque<shared_ptr<const PeakDef>>> searched
                                    = fore_meas ? fore_meas->automatedSearchPeaks( interspec->displayedSamples( type ) ) : nullptr;
      if( searched )
        fore_peaks.insert( end(fore_peaks), begin(*searched), end(*searched) );

      const double ac228_energy = 911.2;
      const auto ac228_911 = std::find_if( begin(fore_peaks), end(fore_peaks), [ac228_energy]( const shared_ptr<const PeakDef> &p ){
        return p && p->gausPeak() && (fabs( p->mean() - ac228_energy ) < 0.5*p->fwhm());
      } );

      if( ac228_911 != end(fore_peaks) )
      {
        const bool was_fit = ((ac228_911 - begin(fore_peaks)) < static_cast<ptrdiff_t>(fit_peaks.size()));
        const Excess at_583 = excess_of( *tl208_583, fit_peaks );
        const Excess at_911 = excess_of( **ac228_911, was_fit ? fit_peaks : vector<shared_ptr<const PeakDef>>( begin(*searched), end(*searched) ) );
        const double min_ratio = 0.85*pow( 583.2/ac228_energy, 2.5 );
        const double shortfall = min_ratio*at_583.cps - at_911.cps;
        if( shortfall > max_sigma_above*sqrt( pow(min_ratio*at_583.uncert, 2.0) + pow(at_911.uncert, 2.0) ) )
          result["Th228_or_Th232"] = "The 583 keV line is above background, but the 911 keV line is not, or by less than it would be for"
                                     " Th232 with any shielding: so this is more likely Th228 (or U232) than Th232, or else thorium"
                                     " purified in the last few years.";
      }//if( there is a peak at 911 keV )
    }//if( the 583 keV line of Th232 is above background )

    if( energies.empty() )
      return;

    // The names put these ahead of the (often long) list of peaks, as fields are in alphabetical order.
    const string note = "The background has these peaks at about the same rate, so they are not evidence of this source;"
                        " judge it by its other peaks.";

    result["backgroundLevelPeaks_keV"] = std::move( energies );
    result["backgroundLevelPeaks_note"] = note;
  }//void add_background_level_peaks(...)


  /** The lines of a nuclide that are more intense than one of its lines, see `find_stronger_lines(...)` */
  struct StrongerLines
  {
    vector<double> energies;    //keV, the hardest to hide by shielding first
    double areal_density = std::numeric_limits<double>::infinity();  //g/cm2 needed; infinite if no realistic shielding would do
    string hidden_by;           //The same, as text; empty if no realistic shielding would do
  };//struct StrongerLines


  /** Finds the photons more intense than the line at `energy`, and the least shielding, if any realistic one does, that makes every
   one of them fainter than that line.

   There is purposely no cut on how weak the line is: shielded sources are often seen by lines of tiny branching ratio (e.g.,
   Xe133 by 303 and 384 keV), so what matters is if attenuation can explain not seeing the stronger lines.

   @param photons Sorted by decreasing intensity
   */
  StrongerLines find_stronger_lines( const vector<SandiaDecay::EnergyRatePair> &photons, const double energy, const double line_rate,
                                     const pair<double,double> &spectrum_range )
  {
    StrongerLines answer;
    if( line_rate <= 0.0 )
      return answer;

    const double g_per_cm2 = PhysicalUnits::g / PhysicalUnits::cm2;
    const auto mu = [g_per_cm2]( const double atomic_number, const double energy ) -> double {
      return GammaInteractionCalc::transmition_coefficient_generic( atomic_number, g_per_cm2, energy );
    };

    // Lead, else iron.  Up to 100 g/cm2 (9 cm of lead), and as long as one in 1E5 of the photons of the line itself get
    //  through: with thicker shielding there is about nothing to see of any but very strong sources.
    const struct { const char *name; double atomic_number, density; } materials[] = { {"Pb", 82, 11.35}, {"Fe", 26, 7.874} };
    for( const auto &material : materials )
    {
      const double line_mu = mu( material.atomic_number, energy );
      const double max_areal_density = std::min( 100.0, 11.5/line_mu );

      // The areal density from which each line is fainter than the matched one; infinite if it is attenuated less
      vector<pair<double,double>> needed_and_energy;
      for( const SandiaDecay::EnergyRatePair &p : photons )
      {
        if( p.numPerSecond <= 1.01*line_rate )
          break;
        if( (fabs(p.energy - energy) < 0.05) || (p.energy < spectrum_range.first) || (p.energy > spectrum_range.second) )
          continue;
        const double extra_mu = mu( material.atomic_number, p.energy ) - line_mu;
        const double needed = (extra_mu > 0.0) ? (log( p.numPerSecond/line_rate ) / extra_mu)
                                               : std::numeric_limits<double>::infinity();
        needed_and_energy.emplace_back( needed, round_to_decimal_places( p.energy, 1 ) );
      }//for( loop over photons )

      if( needed_and_energy.empty() )
        return answer;

      // Stable, so that lines that can not be hidden stay ordered by intensity
      std::stable_sort( begin(needed_and_energy), end(needed_and_energy),
                        []( const pair<double,double> &l, const pair<double,double> &r ){ return l.first > r.first; } );

      if( answer.energies.empty() )
      {
        for( const pair<double,double> &val : needed_and_energy )
          answer.energies.push_back( val.second );
      }

      const double needed = needed_and_energy.front().first;
      if( needed <= max_areal_density )
      {
        char buffer[64] = { '\0' };
        const double needed_mm = std::max( 0.1, 10.0*needed/material.density );
        snprintf( buffer, sizeof(buffer), ((needed_mm < 9.95) ? "%.2g mm or more of %s" : "%.0f mm or more of %s"), needed_mm, material.name );
        answer.hidden_by = buffer;
        answer.areal_density = needed;
        return answer;
      }
    }//for( const auto &material : materials )

    return answer;
  }//find_stronger_lines(...)


  /** Adds to a search result's `match` up to four of the nuclide's lines that are more intense than the matched line - these
   should be in the spectrum too - and the shielding that would hide all of them.

   An isomer comes with an amount of its ground state that is not set by the isomer: both are made together, and a ground state that
   lives longer is what is left with time (e.g., Xe133m, with a 2.2 d half-life, and Xe133, with 5.2 d).  So if the matched line
   comes by way of the ground state, and hiding only the stronger lines of the ground state takes less shielding, that is given.
   This is not done for other progeny: a line that takes more U235 than grows in from Pu239 is evidence of U235, not of Pu239.

   @param emitter The nuclide whose decay gives the line; may be nullptr
   @param spectrum_range Energies (keV) of the spectrum; lines outside of it can not be looked for, so are left out.
   */
  void add_stronger_lines( json &match, const SandiaDecay::Nuclide * const nuc, const SandiaDecay::Nuclide * const emitter,
                           const double age, const double energy, const double relative_br,
                           const pair<double,double> &spectrum_range )
  {
    SandiaDecay::NuclideMixture mix;
    mix.addNuclideByActivity( nuc, 0.001*SandiaDecay::curie );
    const vector<SandiaDecay::EnergyRatePair> gammas = mix.gammas( age, SandiaDecay::NuclideMixture::OrderByAbundance, true );
    const double line_rate = gammas.empty() ? 0.0 : (relative_br * gammas.front().numPerSecond);

    StrongerLines stronger = find_stronger_lines( mix.photons( age, SandiaDecay::NuclideMixture::OrderByAbundance ), energy, line_rate,
                                                  spectrum_range );
    if( stronger.energies.empty() )
      return;

    const SandiaDecay::Nuclide *ground_state = nullptr;
    for( const SandiaDecay::Nuclide * const candidate : nuc->descendants() )
    {
      if( !emitter || (candidate == nuc) || (candidate->atomicNumber != nuc->atomicNumber)
         || (candidate->massNumber != nuc->massNumber) || (candidate->halfLife <= nuc->halfLife) )
        continue;
      const vector<const SandiaDecay::Nuclide *> progeny = candidate->descendants();
      if( std::find( begin(progeny), end(progeny), emitter ) != end(progeny) )
        ground_state = candidate;
    }//for( loop over descendants )

    if( ground_state )
    {
      SandiaDecay::NuclideMixture ground_mix;
      ground_mix.addNuclideByActivity( ground_state, 0.001*SandiaDecay::curie );
      const vector<SandiaDecay::EnergyRatePair> photons
             = ground_mix.photons( PeakDef::defaultDecayTime( ground_state ), SandiaDecay::NuclideMixture::OrderByAbundance );
      const auto line = std::find_if( begin(photons), end(photons), [energy]( const SandiaDecay::EnergyRatePair &p ){
        return (fabs(p.energy - energy) < 0.05);
      } );

      const StrongerLines of_ground = (line == end(photons)) ? StrongerLines{}
                                                             : find_stronger_lines( photons, energy, line->numPerSecond, spectrum_range );
      if( of_ground.areal_density < 0.9*stronger.areal_density )
      {
        const string otherwise = stronger.hidden_by.empty() ? string("no shielding does") : stronger.hidden_by;
        stronger.hidden_by = of_ground.hidden_by + ", if there is more " + ground_state->symbol + " than grows in from "
                             + nuc->symbol + "; otherwise " + otherwise;
      }
    }//if( ground_state )

    stronger.energies.resize( std::min( stronger.energies.size(), size_t(4) ) );
    match["stronger_lines_keV"] = stronger.energies;
    if( !stronger.hidden_by.empty() )
      match["stronger_lines_hidden_by"] = stronger.hidden_by;
  }//add_stronger_lines(...)


  /** The search for a peak at a single energy can find a neighboring peak instead; says so in the tool-result, as the peak
   would otherwise read as confirming a line at `energy`. */
  void warn_if_other_peak( json &result, const AnalystChecks::FitPeakStatus &status, const AnalystChecks::FitPeakOptions &options )
  {
    if( !status.significant || status.explicitRoi || !status.fitPeak || !status.fitPeak->gausPeak() )
      return;

    const double mean = status.fitPeak->mean(), fwhm = status.fitPeak->fwhm();
    if( fabs( mean - options.energy ) <= fwhm )
      return;

    char buffer[256] = { '\0' };
    snprintf( buffer, sizeof(buffer), "The peak found is at %.2f keV, %.1f FWHM from the %.2f keV asked for, so is probably"
              " another line; currie_mda_calc tests for a peak at an exact energy.",
              mean, fabs( mean - options.energy ) / fwhm, options.energy );
    result["warnings"].push_back( buffer );
    if( options.doNotAddToAnalysisPeaks )
      result["status"] = "not_at_requested_energy";
  }//warn_if_other_peak(...)


  /** The `standInDrf` tool-result field for a spectrum with no valid DRF: the stand-in the qualitative
   tools use in its place (see AnalystChecks::drf_for_checks); null when the spectrum has a DRF, or no
   stand-in fits.  GUI thread; may wait for the automated peak search. */
  json stand_in_drf_json( InterSpec *interspec, const SpecUtils::SpectrumType type )
  {
    const AnalystChecks::ChecksDrf checks = AnalystChecks::drf_for_checks( interspec, type );
    if( !checks.isStandIn )
      return nullptr;

    const char *det_class = "undetermined";
    switch( checks.detectorClass.type )
    {
      case PeakFitUtils::CoarseResolutionType::High: det_class = "HPGe";  break;
      case PeakFitUtils::CoarseResolutionType::Low:  det_class = "NaI";   break;
      case PeakFitUtils::CoarseResolutionType::LaBr: det_class = "LaBr3"; break;
      case PeakFitUtils::CoarseResolutionType::CZT:  det_class = "CZT";   break;
      default: break;
    }//switch( checks.detectorClass.type )

    json answer;
    answer["name"] = checks.standInName;
    answer["detectorClass"] = det_class;
    answer["basis"] = PeakFitUtils::to_str( checks.detectorClass.basis );
    answer["usedFor"] = AnalystChecks::stand_in_drf_used_for();
    return answer;
  }//stand_in_drf_json(...)
  
  /** Returns a `nlohmann::json::array` containing the source catagories (Medical, Industrial, NORM, etc) that a source (Nuclide, Element, or Reaction),
   belongs to.
   
   The `src` must be a `const SandiaDecay::Element *`, `const ReactionGamma::Reaction *` , or `const SandiaDecay::Nuclide *`
   */
  template<class T>
  typename std::enable_if<
    std::is_same<T, const SandiaDecay::Nuclide *>::value ||
    std::is_same<T, const SandiaDecay::Element *>::value ||
    std::is_same<T, const ReactionGamma::Reaction *>::value,
    nlohmann::json
  >::type source_categories( T src, InterSpec *interspec )
  {
    nlohmann::json sourceCatagories = nlohmann::json::array();
    
    IsotopeSearchByEnergy * const search = interspec ? interspec->nuclideSearch() : nullptr;
    if( !search || !src )
      return sourceCatagories;
    
    const std::vector<IsotopeSearchByEnergy::NucSearchCategory> &categories = search->search_categories();
    
    if( IsotopeSearchByEnergy::is_in_category(src, IsotopeSearchByEnergy::sm_medical_category_key, categories) )
      sourceCatagories.push_back( "Medical" );
    if( IsotopeSearchByEnergy::is_in_category(src, IsotopeSearchByEnergy::sm_industrial_category_key, categories) )
      sourceCatagories.push_back( "Industrial" );
    if( IsotopeSearchByEnergy::is_in_category(src, IsotopeSearchByEnergy::sm_norm_category_key, categories) )
      sourceCatagories.push_back( "NORM" );
    if( IsotopeSearchByEnergy::is_in_category(src, IsotopeSearchByEnergy::sm_snm_category_key, categories) )
      sourceCatagories.push_back( "SNM" );
    if( IsotopeSearchByEnergy::is_in_category(src, IsotopeSearchByEnergy::sm_common_category_key, categories) )
      sourceCatagories.push_back( "Common" );
    if( IsotopeSearchByEnergy::is_in_category(src, IsotopeSearchByEnergy::sm_fission_category_key, categories) )
      sourceCatagories.push_back( "Fission" );
    
    return sourceCatagories;
  }//source_categories(...)


  /** Helper function to get the GadrasScatterTable for dose calculations.
   *  Uses a static shared pointer with mutex protection for thread-safe lazy initialization.
   *  The scatter table is loaded from GadrasContinuum.lib in the static data directory.
   */
  mutex sm_dose_scatter_mutex;
  bool sm_tried_init_dose_scatter = false;
  shared_ptr<const GadrasShieldScatter> sm_dose_scatter;

  shared_ptr<const GadrasShieldScatter> getDoseCalcScatterTable()
  {
    lock_guard<mutex> lock( sm_dose_scatter_mutex );
    if( sm_tried_init_dose_scatter )
      return sm_dose_scatter;

    sm_tried_init_dose_scatter = true;

    try
    {
      string data = SpecUtils::append_path( InterSpec::staticDataDirectory(), "sandia.shieldscatter.db" );
      sm_dose_scatter = make_shared<GadrasShieldScatter>( data );
    }catch( exception &e )
    {
      cerr << "LlmToolRegistry: Failed to init GADRAS scatter for dose calc: " << e.what() << endl;
    }

    return sm_dose_scatter;
  }//getDoseCalcScatterTable()


  // --- Time-history helper types and functions ---

  struct SampleTimeInfo
  {
    int sampleNumber;
    double startTime;       // seconds since measurement start (cumulative real-time, matching D3TimeChart)
    double duration;        // real-time of this sample
    double endTime;         // startTime + duration, except zero for a leading background, whose time before zero is shortened
    double gammaCounts;     // raw gamma counts for this sample (across all displayed detectors)
    double normCounts;      // gamma counts in the normalization energy range, if there is one
    double gammaLiveTime;   // live-time for gamma
    double neutronCounts;   // raw neutron counts (NaN if no neutron)
    double neutronLiveTime; // neutron live-time
    bool hasNeutron;
    SpecUtils::SourceType sourceType;
    SpecUtils::OccupancyStatus occupancy;
    double latitude;
    double longitude;
    bool hasGps;
  };//struct SampleTimeInfo


  /** Build a map of sample numbers to time intervals from a SpecFile and detector list.
   The time convention matches D3TimeChart.js getRealTimeIntervals():
   - If the first sample has sourceType==Background, its interval ends at 0, and starts at
     max(-realTime, -meanForegroundInterval * numSamples * 0.12).
   - Otherwise, the first sample starts at 0.
   - Each subsequent sample starts where the previous one ended.

   @param meas The SpecFile to build the map from.
   @param detectors The list of detector names to include.
   @param energyRange If given, the energies to count gammas in; otherwise all of them are.
   @param normRange If given, the energies to sum SampleTimeInfo::normCounts over.
   */
  vector<SampleTimeInfo> buildSampleTimeMap( const shared_ptr<const SpecMeas> &meas,
                                             const vector<string> &detectors,
                                             const std::optional<pair<double,double>> &energyRange = std::nullopt,
                                             const std::optional<pair<double,double>> &normRange = std::nullopt )
  {
    if( !meas )
      throw runtime_error( "No measurement available." );

    const set<int> &allSamples = meas->sample_numbers();
    if( allSamples.empty() )
      throw runtime_error( "Measurement has no samples." );

    // First pass: gather real-times and source types to compute mean foreground interval
    // (matching D3TimeChart.js getMeanIntervalTime)
    vector<pair<double, SpecUtils::SourceType>> sampleRealTimesAndTypes;
    sampleRealTimesAndTypes.reserve( allSamples.size() );

    for( const int sampleNum : allSamples )
    {
      double maxRealTime = 0.0;
      SpecUtils::SourceType srcType = SpecUtils::SourceType::Unknown;

      for( const string &detName : detectors )
      {
        const shared_ptr<const SpecUtils::Measurement> m = meas->measurement( sampleNum, detName );
        if( !m )
          continue;
        maxRealTime = std::max( maxRealTime, static_cast<double>( m->real_time() ) );
        if( srcType == SpecUtils::SourceType::Unknown )
          srcType = m->source_type();
      }//for( detectors )

      sampleRealTimesAndTypes.push_back( {maxRealTime, srcType} );
    }//for( allSamples )

    // Compute mean foreground interval (matching JS getMeanIntervalTime)
    double meanFgInterval = 0.0;
    {
      int nFg = 0;
      double accFg = 0.0;
      for( const pair<double, SpecUtils::SourceType> &entry : sampleRealTimesAndTypes )
      {
        if( entry.second == SpecUtils::SourceType::Foreground )
        {
          accFg += entry.first;
          nFg += 1;
        }
      }

      if( nFg > 0 )
      {
        meanFgInterval = accFg / nFg;
      }
      else
      {
        // No foreground - use all samples but return negative (matching JS convention)
        int nAll = 0;
        double accAll = 0.0;
        for( const pair<double, SpecUtils::SourceType> &entry : sampleRealTimesAndTypes )
        {
          accAll += entry.first;
          nAll += 1;
        }
        if( nAll > 0 )
          meanFgInterval = -(accAll / nAll);
      }
    }

    // Second pass: build the full SampleTimeInfo entries with time intervals
    vector<SampleTimeInfo> result;
    result.reserve( allSamples.size() );

    double currentTime = 0.0;
    size_t idx = 0;

    for( const int sampleNum : allSamples )
    {
      SampleTimeInfo info;
      info.sampleNumber = sampleNum;
      info.gammaCounts = 0.0;
      info.normCounts = 0.0;
      info.gammaLiveTime = 0.0;
      info.neutronCounts = 0.0;
      info.neutronLiveTime = 0.0;
      info.hasNeutron = false;
      info.sourceType = sampleRealTimesAndTypes[idx].second;
      info.occupancy = SpecUtils::OccupancyStatus::Unknown;
      info.latitude = -999.9;
      info.longitude = -999.9;
      info.hasGps = false;
      info.duration = sampleRealTimesAndTypes[idx].first;

      for( const string &detName : detectors )
      {
        const shared_ptr<const SpecUtils::Measurement> m = meas->measurement( sampleNum, detName );
        if( !m )
          continue;

        // Gamma counts
        if( energyRange )
          info.gammaCounts += m->gamma_integral( static_cast<float>( energyRange->first ), static_cast<float>( energyRange->second ) );
        else
          info.gammaCounts += m->gamma_count_sum();

        if( normRange )
          info.normCounts += m->gamma_integral( static_cast<float>( normRange->first ), static_cast<float>( normRange->second ) );

        if( m->live_time() > 0.0f )
          info.gammaLiveTime = std::max( info.gammaLiveTime, static_cast<double>( m->live_time() ) );

        if( m->contained_neutron() )
        {
          info.hasNeutron = true;
          info.neutronCounts += m->neutron_counts_sum();
          if( m->neutron_live_time() > 0.0f )
            info.neutronLiveTime = std::max( info.neutronLiveTime, static_cast<double>( m->neutron_live_time() ) );
        }

        if( info.occupancy == SpecUtils::OccupancyStatus::Unknown )
          info.occupancy = m->occupied();

        if( !info.hasGps && m->has_gps_info() )
        {
          info.hasGps = true;
          info.latitude = m->latitude();
          info.longitude = m->longitude();
        }
      }//for( detectors )

      if( !info.hasNeutron )
        info.neutronCounts = std::numeric_limits<double>::quiet_NaN();

      // Compute start time, matching D3TimeChart.js getRealTimeIntervals()
      bool is_lead_in = false;
      if( idx == 0 )
      {
        if( info.sourceType == SpecUtils::SourceType::Background )
        {
          if( meanFgInterval <= 0.0 )
          {
            // No foreground spectra: start at zero
            info.startTime = 0.0;
          }
          else
          {
            const double leadTime = std::max( -info.duration,
                                               -meanFgInterval * static_cast<double>( sampleRealTimesAndTypes.size() ) * 0.12 );
            info.startTime = leadTime;
            is_lead_in = true;
          }
        }
        else
        {
          info.startTime = 0.0;
        }
      }
      else
      {
        info.startTime = currentTime;
      }

      info.endTime = is_lead_in ? 0.0 : (info.startTime + info.duration);
      currentTime = info.endTime;

      result.push_back( info );
      idx += 1;
    }//for( allSamples )

    return result;
  }//buildSampleTimeMap(...)


  /** Convert a time range [startTime, endTime) to sample numbers.
   A sample is included if its interval [startTime, endTime) overlaps the query range by more than 1 ms, or 1% of the
   sample: sample times are sums of measured times, that we also round when giving them, so the edges of samples are not exactly
   at the times we, or an analyst, call them.
   */
  set<int> timeRangeToSamples( const vector<SampleTimeInfo> &timeMap,
                                const double queryStart, const double queryEnd )
  {
    set<int> samples;
    for( const SampleTimeInfo &info : timeMap )
    {
      const double length = info.endTime - info.startTime;
      const double tolerance = std::min( std::max( 0.001, 0.01*length ), 0.25*std::min( length, queryEnd - queryStart ) );
      // Overlap test: sample interval overlaps [queryStart, queryEnd)
      if( (info.startTime < (queryEnd - tolerance)) && (info.endTime > (queryStart + tolerance)) )
        samples.insert( info.sampleNumber );
    }
    return samples;
  }//timeRangeToSamples(...)


  /** Parse a time range string like "0-1.2,5-7,8-9.1" into a vector of (start,end) pairs. */
  vector<pair<double, double>> parseTimeRanges( const string &rangeStr )
  {
    vector<pair<double, double>> ranges;
    if( rangeStr.empty() )
      return ranges;

    vector<string> parts;
    SpecUtils::split( parts, rangeStr, "," );

    for( string &part : parts )
    {
      SpecUtils::trim( part );
      if( part.empty() )
        continue;

      // The dash between the times is the one with a number on each side; the times can have one too, like in "-3.5--1" or "1e-3-5"
      std::optional<double> startVal, endVal;
      for( size_t pos = part.find( '-', 1 ); (pos != string::npos) && !(startVal && endVal); pos = part.find( '-', pos + 1 ) )
      {
        startVal = LlmTools::number_from_text( part.substr( 0, pos ) );
        endVal = LlmTools::number_from_text( part.substr( pos + 1 ) );
      }

      if( !startVal || !endVal )
        throw runtime_error( "Invalid time range '" + part + "': it must be 'start-end', in seconds, like '5-7.5'." );

      if( *endVal <= *startVal )
        throw runtime_error( "End time must be greater than start time in range: '" + part + "'." );

      ranges.push_back( {*startVal, *endVal} );
    }//for( parts )

    return ranges;
  }//parseTimeRanges(...)


  /** Convert a set of sample numbers back to a time-range string using the time map.
   Finds contiguous runs and formats as "start-end,start-end,...".
   */
  string samplesToTimeRanges( const set<int> &samples, const vector<SampleTimeInfo> &timeMap )
  {
    if( samples.empty() )
      return "";

    // Build a lookup from sample number to index in timeMap
    map<int, size_t> sampleToIdx;
    for( size_t i = 0; i < timeMap.size(); ++i )
      sampleToIdx[timeMap[i].sampleNumber] = i;

    // Find contiguous runs of sample numbers in the time map ordering
    vector<pair<double, double>> ranges;
    double runStart = 0.0;
    double runEnd = 0.0;
    bool inRun = false;
    int prevMapIdx = -1;

    for( size_t i = 0; i < timeMap.size(); ++i )
    {
      const bool isIncluded = (samples.count( timeMap[i].sampleNumber ) > 0);

      if( isIncluded )
      {
        const double sampleEnd = timeMap[i].endTime;

        if( !inRun )
        {
          runStart = timeMap[i].startTime;
          runEnd = sampleEnd;
          inRun = true;
        }
        else
        {
          runEnd = sampleEnd;
        }
        prevMapIdx = static_cast<int>( i );
      }
      else
      {
        if( inRun )
        {
          ranges.push_back( {runStart, runEnd} );
          inRun = false;
        }
      }
    }//for( timeMap )

    if( inRun )
      ranges.push_back( {runStart, runEnd} );

    // Format as string
    ostringstream oss;
    oss << fixed << setprecision( 3 );
    for( size_t i = 0; i < ranges.size(); ++i )
    {
      if( i > 0 )
        oss << ",";
      oss << ranges[i].first << "-" << ranges[i].second;
    }

    return oss.str();
  }//samplesToTimeRanges(...)



}//namespace

namespace LlmTools
{
double round_to_sig_figs( const double val, const int n )
{
  return ::round_to_sig_figs( val, n );
}

double round_to_decimal_places( const double val, const int n )
{
  return ::round_to_decimal_places( val, n );
}
}//namespace LlmTools

namespace LlmTools
{

namespace
{
  std::mutex ns_js_runner_mutex;
  JavaScriptRunner ns_js_runner;

  JavaScriptRunner java_script_runner()
  {
    std::lock_guard<std::mutex> lock( ns_js_runner_mutex );
    return ns_js_runner;
  }
}//namespace


void setJavaScriptRunner( JavaScriptRunner runner )
{
  std::lock_guard<std::mutex> lock( ns_js_runner_mutex );
  ns_js_runner = std::move( runner );
}


int effective_async_timeout_ms( const SharedTool &tool )
{
  return (tool.asyncTimeoutMs > 0) ? tool.asyncTimeoutMs : sm_default_async_timeout_ms;
}//effective_async_timeout_ms(...)


std::string async_timeout_error_message( const std::string &toolName, const int timeoutMs, const bool stopped )
{
  const string start = "Tool call failed: '" + toolName + "' did not return a result within "
                       + std::to_string( timeoutMs / 1000 ) + " seconds, so it was ";
  if( stopped )
    return start + "stopped; it made no changes.  It does not finish in time for this input - prefer"
           " another approach over retrying it as is.";

  return start + "abandoned."
         " It was not cancelled and may still complete in the background, so if it"
         " modifies state, re-check with a read tool before relying on this result."
         " This tool is not responding - prefer another approach over retrying it.";
}//async_timeout_error_message(...)


std::string resolve_client_file_path( const std::string &path )
{
#if( BUILD_AS_MCP_HTTP_SERVER )
  const std::shared_ptr<McpSessionManager> manager = McpSessionManager::instance();
  const string handle = McpSessionManager::currentHandle();
  if( !manager || handle.empty() )
    throw runtime_error( "File access is only available within an MCP session." );
  return manager->resolveSessionPath( handle, path );
#else
  return path;
#endif
}//resolve_client_file_path(...)


#if( BUILD_AS_MCP_STDIO_SERVER || BUILD_AS_MCP_HTTP_SERVER )
/** For the chart-image tools of the MCP servers: if `params` has a "save_path", returns a callback
 that writes the image in `result["_image"]` to that file (so a client can use it in a report), and
 records it as "savedTo" (and, for the HTTP server, in "files", which gets it a download_url); if
 "return_image" is false, the image is then left out of the result (saving the client's context).
 Without a "save_path", returns `callback` unchanged.

 The arguments and path are checked here, before the chart is made, and throws if not acceptable.
 The stdio server writes to the absolute path given, replacing an existing image file there; the
 HTTP server writes "output/<filename>" in the session's directory, counted against the session's
 storage limit, under a numbered name if that file exists.
 */
static SharedTool::AsyncCallback save_chart_image_callback( const json &params, SharedTool::AsyncCallback callback )
{
  if( params.contains( "save_path" ) && !params["save_path"].is_string() )
    throw runtime_error( "'save_path' must be a string." );

  const bool return_image = LlmTools::get_bool( params, "return_image", true );
  const string given = params.value( "save_path", string() );
  if( given.empty() )
  {
    if( !return_image )
      throw runtime_error( "'return_image': false is only allowed with a 'save_path'." );
    return callback;
  }

  string format = "png";
  const string format_key = find_case_insensitive_key( "format", params );
  if( params.contains( format_key ) && params[format_key].is_string() )
    format = params[format_key].get<string>();
  const bool is_png = (format != "jpeg");

  const string filename = SpecUtils::filename( given );
  const vector<string> exts = is_png ? vector<string>{ ".png" } : vector<string>{ ".jpg", ".jpeg" };
  if( !std::any_of( begin(exts), end(exts), [&filename]( const string &ext ){
        return (filename.size() > ext.size()) && SpecUtils::iends_with( filename, ext ); } ) )
    throw runtime_error( "'save_path' must be a file name ending in " + string(is_png ? ".png" : ".jpg")
                         + " (to match 'format')." );
  if( filename.find( ':' ) != string::npos )
    throw runtime_error( "'save_path' may not have a ':' in its file name." );

#if( BUILD_AS_MCP_HTTP_SERVER )
  const string handle = McpSessionManager::currentHandle();
  if( handle.empty() )
    throw runtime_error( "Saving files is only available within an MCP session." );
  if( !SpecUtils::starts_with( given, "output/" ) || (given.find_first_of( "/\\", 7 ) != string::npos) )
    throw runtime_error( "'save_path' must be a file in the session's output directory, like \"output/<filename>\"." );
#else
  if( !SpecUtils::is_absolute_path( given ) )
    throw runtime_error( "'save_path' must be an absolute path." );
  if( !SpecUtils::is_directory( SpecUtils::parent_path( given ) ) )
    throw runtime_error( "The directory of 'save_path' ('" + SpecUtils::parent_path( given ) + "') does not exist." );
  if( SpecUtils::is_directory( given ) )
    throw runtime_error( "'save_path' ('" + given + "') is a directory: give the file to write." );
#endif

  // Writes the image; returns the path written, relative to the session for the HTTP server.
  const auto save = [=]( const string &bytes ) -> string {
#if( BUILD_AS_MCP_HTTP_SERVER )
    return McpAgentTools::saveOutputFile( handle, filename, bytes );
#else
    // Only replace an existing file if it is an image too (a typo shouldnt overwrite someone's document).
    if( SpecUtils::is_file( given ) )
    {
      char head[4] = { 0, 0, 0, 0 };
#ifdef _WIN32
      std::ifstream existing( SpecUtils::convert_from_utf8_to_utf16( given ).c_str(), std::ios::binary );
#else
      std::ifstream existing( given.c_str(), std::ios::binary );
#endif
      existing.read( head, 4 );
      const bool was_png = (head[0] == '\x89') && (head[1] == 'P') && (head[2] == 'N') && (head[3] == 'G');
      const bool was_jpeg = (head[0] == '\xFF') && (head[1] == '\xD8');
      if( !was_png && !was_jpeg )
        throw runtime_error( "'" + given + "' already exists and is not an image, so will not be replaced." );
    }//if( SpecUtils::is_file( given ) )

#ifdef _WIN32
    std::ofstream out( SpecUtils::convert_from_utf8_to_utf16( given ).c_str(), std::ios::binary | std::ios::trunc );
#else
    std::ofstream out( given.c_str(), std::ios::binary | std::ios::trunc );
#endif
    out.write( bytes.data(), static_cast<std::streamsize>( bytes.size() ) );
    out.close();  // so a failure flushing (e.g., disk full) is caught too
    if( !out )
      throw runtime_error( "Could not write '" + given + "'." );
    return given;
#endif
  };//save

  return [return_image, is_png, save, callback = std::move(callback)]( std::variant<json, std::string> result ){
    if( json * const result_json = std::get_if<json>( &result ) )
    {
      try
      {
        if( !result_json->contains( "_image" ) || !(*result_json)["_image"].contains( "base64Data" ) )
          throw runtime_error( "No image was made, so nothing was saved." );

        // In case 'format' was read differently by the tool.
        const string mime = (*result_json)["_image"].value( "mimeType", string() );
        if( SpecUtils::icontains( mime, "png" ) != is_png )
          throw runtime_error( "The image made is '" + mime + "', which does not match the 'save_path'"
                               " extension, so nothing was saved." );

        const string bytes = Wt::Utils::base64Decode( (*result_json)["_image"]["base64Data"].get<string>() );
        const string path = save( bytes );
        (*result_json)["savedTo"] = path;
#if( BUILD_AS_MCP_HTTP_SERVER )
        (*result_json)["files"] = json::array( { json{ {"path", path}, {"bytes", static_cast<uint64_t>( bytes.size() )} } } );
#endif
        if( !return_image )
          result_json->erase( "_image" );
      }catch( std::exception &e )
      {
        result = std::string( e.what() );
      }
    }//if( the tool gave a result )

    callback( std::move(result) );
  };
}//save_chart_image_callback(...)
#endif //#if( BUILD_AS_MCP_STDIO_SERVER || BUILD_AS_MCP_HTTP_SERVER )


std::string decode_base64_param( const std::string &text )
{
  size_t pos = 0;
  if( SpecUtils::istarts_with( text, "data:" ) )
  {
    const size_t comma = text.find( ',' );
    if( (comma == string::npos) || !SpecUtils::iends_with( text.substr( 0, comma ), ";base64" ) )
      throw runtime_error( "The data URL given as 'base64Data' is not base64 encoded." );
    pos = comma + 1;
  }

  string base64;
  base64.reserve( text.size() - pos + 3 );
  size_t num_pad = 0;
  for( ; pos < text.size(); ++pos )
  {
    char c = text[pos];
    if( (c == ' ') || (c == '\n') || (c == '\r') || (c == '\t') )
      continue;

    if( c == '=' )
    {
      ++num_pad;
      continue;
    }

    if( c == '-' )
      c = '+';
    else if( c == '_' )
      c = '/';

    const bool in_alphabet = ((c >= 'A') && (c <= 'Z')) || ((c >= 'a') && (c <= 'z'))
                             || ((c >= '0') && (c <= '9')) || (c == '+') || (c == '/');
    if( !in_alphabet || num_pad )
      throw runtime_error( "'base64Data' is not base64 encoded: unexpected character at position "
                           + std::to_string( pos + 1 ) + "." );
    base64 += c;
  }//for( ; pos < text.size(); ++pos )

  // Four characters hold three bytes; the last group may have only two or three, before padding.
  const size_t num_missing = (4 - (base64.size() % 4)) % 4;
  if( base64.empty() || (num_missing == 3) || (num_pad && (num_pad != num_missing)) )
    throw runtime_error( "'base64Data' is empty, or is missing characters." );
  base64.append( num_missing, '=' );

  return Wt::Utils::base64Decode( base64 );
}//decode_base64_param(...)


std::vector<LlmToolCall::ImageContent> images_from_mcp_param( const nlohmann::json &images,
                                                             const uint64_t max_bytes )
{
  vector<LlmToolCall::ImageContent> answer;
  if( images.is_null() )
    return answer;

  if( !images.is_array() )
    throw runtime_error( "'images' must be an array of {path or base64Data, mimeType, caption}." );

  const size_t max_images = 8;
  if( images.size() > max_images )
    throw runtime_error( "At most " + std::to_string(max_images) + " images may be sent with a prompt." );

  for( const json &item : images )
  {
    if( !item.is_object() )
      throw runtime_error( "Each entry of 'images' must be an object." );

    string bytes;
    const string path = item.value( "path", string() );
    const string base64_in = item.value( "base64Data", string() );
    if( !path.empty() )
    {
      const string full_path = resolve_client_file_path( path );
      if( !SpecUtils::is_file( full_path ) )
        throw runtime_error( "Image not found: " + path );
      if( SpecUtils::file_size( full_path ) > max_bytes )
        throw runtime_error( "Image '" + path + "' is larger than the " + std::to_string(max_bytes)
                             + " byte limit; please downsize it." );
#ifdef _WIN32
      std::ifstream input( SpecUtils::convert_from_utf8_to_utf16(full_path).c_str(), ios::binary | ios::in );
#else
      std::ifstream input( full_path.c_str(), ios::binary | ios::in );
#endif
      bytes.assign( std::istreambuf_iterator<char>(input), std::istreambuf_iterator<char>() );
    }else if( !base64_in.empty() )
    {
      if( ((base64_in.size() / 4) * 3) > (max_bytes + 3) )
        throw runtime_error( "An image is larger than the " + std::to_string(max_bytes)
                             + " byte limit; please downsize it." );
      bytes = decode_base64_param( base64_in );
    }else
    {
      throw runtime_error( "Each image needs a 'path' or 'base64Data'." );
    }

    if( bytes.empty() || (bytes.size() > max_bytes) )
      throw runtime_error( "An image was empty, or larger than the " + std::to_string(max_bytes) + " byte limit." );

    LlmToolCall::ImageContent img;
    if( !img.setTypeFromContent( bytes ) )
      throw runtime_error( "Unsupported image type; images must be PNG, JPEG, GIF, or WebP." );

    img.caption = item.value( "caption", string() );
    // Re-encoded, as the decoder skips characters (e.g., line breaks) that LLM APIs reject.
    img.base64Data = Wt::Utils::base64Encode( bytes, false );
    answer.push_back( std::move(img) );
  }//for( const json &item : images )

  return answer;
}//images_from_mcp_param(...)


ToolRegistry::ToolRegistry( const LlmConfig &config )
  : m_supportsImages( !config.llmApi.providers.empty() && config.llmApi.supportsImages() )
{
  registerDefaultTools( config );
}
  

void ToolRegistry::registerTool(const SharedTool& tool) {
  SharedTool &registered = (m_tools[tool.name] = tool);

  // Whoever calls the tool (the assistant, or a MCP client), its arguments are first matched to its
  //  schema, and its result says which of them were not used.
  struct ArgumentFixer
  {
    std::string name;
    json schema;

    /** Throws if there is an argument the tool does not have, as what it is for (e.g., a shield) would otherwise quietly be left out.
     The ones inside of other arguments are only put in `unknown`; and a tool without arguments has nothing to get wrong, and some
     clients always give an argument. */
    json fix( const json &params, vector<string> &unknown, vector<string> &renamed ) const
    {
      if( !params.is_object() )
        return params;

      const bool has_properties = (schema.is_object() && schema.contains("properties") && schema["properties"].is_object()
                                   && !schema["properties"].empty());

      json args = unwrapped_arguments( params, [this,has_properties]( const string &arg ) -> bool {
        if( !has_properties )
          return true;
        const string wanted = canonical_name( arg );
        for( const auto &prop : schema["properties"].items() )
        {
          if( canonical_name( prop.key() ) == wanted )
            return true;
        }
        return !undocumented_argument( name, arg ).empty();
      } );

      conform_to_schema( args, schema, "", unknown, renamed );
      use_listed_values( args, schema );

      // Other arguments the tool uses, with the spelling it expects
      unknown.erase( std::remove_if( begin(unknown), end(unknown), [this,&args]( const string &arg ) -> bool {
        if( !args.contains( arg ) )
          return checks_nested_arguments( name );

        const string proper = undocumented_argument( name, arg );
        if( proper.empty() || ((proper != arg) && args.contains( proper )) )
          return false;

        if( proper != arg )
        {
          json value = std::move( args[arg] );
          args.erase( arg );
          args[proper] = std::move( value );
        }
        return true;
      } ), end(unknown) );

      // LLMs give null for arguments they do not use; but for these two it is a value: it removes the attenuation from an isotopics
      //  configuration
      for( json::iterator iter = args.begin(); iter != args.end(); )
      {
        const bool is_used = (!iter.value().is_null() || (iter.key() == "self_attenuation") || (iter.key() == "external_attenuation"));
        if( !is_used )
          unknown.erase( std::remove( begin(unknown), end(unknown), iter.key() ), end(unknown) );
        iter = is_used ? std::next(iter) : args.erase( iter );
      }

      if( has_properties && std::any_of( begin(unknown), end(unknown), [&args]( const string &arg ){ return args.contains( arg ); } ) )
        throw runtime_error( "The call was not made, as it has arguments that '" + name + "' does not: "
                             + describeUnknown( unknown ) );

      return args;
    }//fix(...)

    std::string describeUnknown( const vector<string> &unknown ) const
    {
      string msg;
      for( size_t i = 0; i < unknown.size(); ++i )
        msg += (i ? ", '" : "'") + unknown[i] + "'";
      msg += "; '" + name + "' takes only";
      const bool has_properties = (schema.is_object() && schema.contains("properties") && schema["properties"].is_object());
      if( !has_properties || schema["properties"].empty() )
        return msg + " no arguments";

      bool first = true;
      for( const auto &prop : schema["properties"].items() )
      {
        msg += (first ? " '" : ", '") + prop.key() + "'";
        first = false;
      }
      return msg;
    }//describeUnknown(...)

    void finishResult( json &result, const vector<string> &unknown, const vector<string> &renamed ) const
    {
      // A calculation the LLM wrote itself is given back exactly, and isotopics results are already
      //  rounded, other than the mass fractions, which are given at full precision.
      if( (name != "run_javascript") && !SpecUtils::contains( name, "isotopics" ) )
        trim_number_digits( result );

      if( !unknown.empty() && result.is_object() )
        result["argumentsNotUsed"] = "Not used: " + describeUnknown( unknown );
      if( !renamed.empty() && result.is_object() )
        result["argumentsInterpreted"] = renamed;
    }//finishResult(...)
  };//struct ArgumentFixer

  const shared_ptr<const ArgumentFixer> fixer
                 = make_shared<const ArgumentFixer>( ArgumentFixer{ tool.name, tool.parameters_schema } );

  if( tool.executor )
  {
    registered.executor = [fixer, inner = tool.executor]( const json &params, InterSpec *interspec,
                              shared_ptr<LlmInteraction> convo, LlmConversationHistory *history ) -> json {
      vector<string> unknown, renamed;
      const json args = fixer->fix( params, unknown, renamed );

      json result;
      try
      {
        result = inner( args, interspec, convo, history );
      }catch( const std::exception &e )
      {
        if( unknown.empty() )
          throw;
        throw runtime_error( string(e.what()) + "  (Not used: " + fixer->describeUnknown( unknown ) + ")" );
      }

      fixer->finishResult( result, unknown, renamed );
      return result;
    };
  }//if( tool.executor )

  const auto wrap_callback = []( const shared_ptr<const ArgumentFixer> &fixer, const vector<string> &unknown,
                                 const vector<string> &renamed,
                                 const SharedTool::AsyncCallback &callback ) -> SharedTool::AsyncCallback {
    return [fixer, unknown, renamed, callback]( std::variant<json, std::string> result ){
      if( json * const val = std::get_if<json>( &result ) )
        fixer->finishResult( *val, unknown, renamed );
      else if( !unknown.empty() )
        std::get<std::string>( result ) += "  (Not used: " + fixer->describeUnknown( unknown ) + ")";
      callback( std::move( result ) );
    };
  };//wrap_callback

  if( tool.asyncExecutor )
  {
    registered.asyncExecutor = [fixer, wrap_callback, inner = tool.asyncExecutor]( const json &params,
                              InterSpec *interspec, shared_ptr<LlmInteraction> convo, LlmConversationHistory *history,
                              SharedTool::AsyncCallback callback, SharedTool::CancelFlag cancel ){
      vector<string> unknown, renamed;
      const json args = fixer->fix( params, unknown, renamed );
      inner( args, interspec, convo, history, wrap_callback( fixer, unknown, renamed, callback ), cancel );
    };
  }//if( tool.asyncExecutor )

  if( tool.asyncStreamingExecutor )
  {
    registered.asyncStreamingExecutor = [fixer, wrap_callback, inner = tool.asyncStreamingExecutor]( const json &params,
                              InterSpec *interspec, shared_ptr<LlmInteraction> convo, LlmConversationHistory *history,
                              SharedTool::AsyncCallback callback, SharedTool::AsyncProgressFn progress,
                              SharedTool::CancelFlag cancel ){
      vector<string> unknown, renamed;
      const json args = fixer->fix( params, unknown, renamed );
      inner( args, interspec, convo, history, wrap_callback( fixer, unknown, renamed, callback ), progress, cancel );
    };
  }//if( tool.asyncStreamingExecutor )
}//void ToolRegistry::registerTool(const SharedTool& tool)

SharedTool ToolRegistry::createToolWithExecutor( const std::string &toolName )
{
  SharedTool tool;
  tool.name = toolName;

  // The detector-response-building tools have their own file
  if( DrfTool::bindExecutor( toolName, tool ) )
    return tool;

  // Assign executor based on tool name
#if( CONSOLIDATED_PEAK_READOUT_TOOLS )
  if( toolName == "get_peaks" )
  {
    tool.executor = [](const json& params, InterSpec* interspec, shared_ptr<LlmInteraction>, LlmConversationHistory*) -> json {
      return executeGetPeaks(params, interspec);
      };
    }
#else
  if( toolName == "get_detected_peaks" )
  {
    tool.executor = [](const json& params, InterSpec* interspec, shared_ptr<LlmInteraction>, LlmConversationHistory*) -> json {
      return executePeakDetection(params, interspec);
      };
    }
#endif //CONSOLIDATED_PEAK_READOUT_TOOLS
    else if( toolName == "add_analysis_peak" )
    {
      tool.stopsWhenCancelled = true;
      tool.asyncExecutor = [](const json& params, InterSpec* interspec,
          shared_ptr<LlmInteraction>, LlmConversationHistory*,
          SharedTool::AsyncCallback callback, SharedTool::CancelFlag cancel) {
        AnalystChecks::FitPeakOptions options;
        from_json( params, options );
        options.cancel = cancel;
        const SpecUtils::SpectrumType specType = options.specType;

        AnalystChecks::fit_user_peak_async( options, interspec,
          [specType, interspec, callback, options]( std::variant<AnalystChecks::FitPeakStatus, std::string> result_or_error ) {
            if( const std::string *err = std::get_if<std::string>( &result_or_error ) )
            {
              callback( *err );
              return;
            }

            const AnalystChecks::FitPeakStatus &result
              = std::get<AnalystChecks::FitPeakStatus>( result_or_error );
            std::shared_ptr<const SpecUtils::Measurement> meas;
            if( interspec )
              meas = interspec->displayedHistogram( specType );

            json result_json;
            to_json( result_json, result, meas );
            warn_if_other_peak( result_json, result, options );

            // Add SVG preview of the fitted peak
            if( meas && result.fitPeak )
            {
              try
              {
                const double fwhm = result.fitPeak->gausPeak() ? result.fitPeak->fwhm() : 20.0;
                const double roiLower = result.fitPeak->continuum()->lowerEnergy();
                const double roiUpper = result.fitPeak->continuum()->upperEnergy();
                const double minEnergy = std::max( 0.0, roiLower - fwhm );
                const double maxEnergy = roiUpper + fwhm;

                auto peaksDeque = std::make_shared<std::deque<std::shared_ptr<const PeakDef>>>(
                  result.peaksInRoi.begin(), result.peaksInRoi.end() );

                const std::vector<std::shared_ptr<const ReferenceLineInfo>> reflines;
                std::shared_ptr<const ColorTheme> theme;
                if( interspec )
                  theme = interspec->getColorTheme();

                std::shared_ptr<Wt::WSvgImage> svg = PeakSearchGuiUtils::renderChartToSvg(
                  meas, peaksDeque, reflines,
                  minEnergy, maxEnergy,
                  375, 150,
                  theme, true /*compact*/ );

                if( svg )
                {
                  ostringstream svgStrm;
                  svg->write( svgStrm );

                  json svgVis;
                  svgVis["type"] = "svg";
                  svgVis["title"] = result.significant ? "Fitted Peak" : "Rejected Candidate Peak (not added)";
                  svgVis["data"] = svgStrm.str();
                  svgVis["widthPx"] = 375;
                  svgVis["heightPx"] = 150;

                  json visuals = json::array();
                  visuals.push_back( std::move( svgVis ) );
                  result_json["_visuals"] = std::move( visuals );
                }
              }catch( std::exception &e )
              {
                cerr << "Error creating SVG visual for add_analysis_peak: "
                     << e.what() << endl;
              }
            }//if( meas && result.fitPeak )

            callback( result_json );
          });
      };
    }else if( toolName == "edit_analysis_peak" )
    {
      tool.executor = [](const json& params, InterSpec* interspec, shared_ptr<LlmInteraction>, LlmConversationHistory*) -> json {
        return executeEditAnalysisPeak(params, interspec);
      };
    }else if( toolName == "set_peak_shape" )
    {
      // Same executor as edit_analysis_peak - the two tools are an XML-level partition of one
      // parameter set, so smaller LLMs see a simple everyday tool and a separate expert tool.
      tool.executor = [](const json& params, InterSpec* interspec, shared_ptr<LlmInteraction>, LlmConversationHistory*) -> json {
        return executeEditAnalysisPeak(params, interspec);
      };
    }else if( toolName == "compton_scatter_peak_check" )
    {
      tool.executor = [](const json& params, InterSpec* interspec, shared_ptr<LlmInteraction>, LlmConversationHistory*) -> json {
        return executeComptonPeakCheck(params, interspec);
      };
    }else if( toolName == "escape_peak_check" )
    {
      tool.executor = [](const json& params, InterSpec* interspec, shared_ptr<LlmInteraction>, LlmConversationHistory*) -> json {
        return executeEscapePeakCheck(params, interspec);
      };
    }else if( toolName == "sum_peak_check" )
    {
      tool.executor = [](const json& params, InterSpec* interspec, shared_ptr<LlmInteraction>, LlmConversationHistory*) -> json {
        return executeSumPeakCheck(params, interspec);
      };
    }else if( toolName == "beta_continuum_check" )
    {
      tool.executor = [](const json& params, InterSpec* interspec, shared_ptr<LlmInteraction>, LlmConversationHistory*) -> json {
        return executeBetaContinuumCheck(params, interspec);
      };
    }
#if( !CONSOLIDATED_PEAK_READOUT_TOOLS )
    else if( toolName == "get_analysis_peaks" )
    {
      tool.executor = [](const json& params, InterSpec* interspec, shared_ptr<LlmInteraction>, LlmConversationHistory*) -> json {
        return executeGetUserPeaks(params, interspec);
      };
    }else if( toolName == "get_unidentified_peaks" )
    {
      tool.executor = [](const json& params, InterSpec* interspec, shared_ptr<LlmInteraction>, LlmConversationHistory*) -> json {
        return executeGetUnidentifiedDetectedPeaks(params, interspec);
      };
    }
#endif //!CONSOLIDATED_PEAK_READOUT_TOOLS
    else if( toolName == "get_identified_sources" )
    {
      tool.executor = [](const json& params, InterSpec* interspec, shared_ptr<LlmInteraction>, LlmConversationHistory*) -> json {
        return executeGetIdentifiedSources(params, interspec);
      };
    }else if( toolName == "get_spectrum_info" )
    {
      tool.executor = [](const json& params, InterSpec* interspec, shared_ptr<LlmInteraction>, LlmConversationHistory*) -> json {
        return executeGetSpectrumInfo(params, interspec);
      };
    }
#if( CONSOLIDATED_GAMMA_LINE_TOOLS )
    else if( toolName == "sources_with_gammas_near_energy" )
    {
      tool.executor = [](const json& params, InterSpec* interspec, shared_ptr<LlmInteraction>, LlmConversationHistory*) -> json {
        return executeGetSourcesWithGammasNearEnergy(params, interspec);
      };
    }
#else
    else if( toolName == "primary_gammas_for_source" )
    {
      tool.executor = [](const json& params, InterSpec* interspec, shared_ptr<LlmInteraction>, LlmConversationHistory*) -> json {
        return executeGetCharacteristicGammasForSource(params);
      };
    }else if( toolName == "sources_with_primary_gammas_in_energy_range" )
    {
      tool.executor = [](const json& params, InterSpec* interspec, shared_ptr<LlmInteraction>, LlmConversationHistory*) -> json {
        return executeGetNuclidesWithCharacteristicsInEnergyRange(params, interspec);
      };
    }else if( toolName == "sources_with_primary_gammas_near_energy" )
    {
      tool.executor = [](const json& params, InterSpec* interspec, shared_ptr<LlmInteraction>, LlmConversationHistory*) -> json {
        return executeGetNuclidesWithCharacteristicsInEnergyRange(params, interspec);
      };
    }
#endif //CONSOLIDATED_GAMMA_LINE_TOOLS
#if( !INCLUDE_NOTES_AND_ASSOCIATED_SRCS_WITH_SRC_INFO )
    else if( toolName == "sources_associated_with_source" )
    {
      tool.executor = [](const json& params, InterSpec* interspec, shared_ptr<LlmInteraction>, LlmConversationHistory*) -> json {
        return executeGetAssociatedSources(params);
      };
    }else if( toolName == "analyst_notes_for_source" )
    {
      tool.executor = [](const json& params, InterSpec* interspec, shared_ptr<LlmInteraction>, LlmConversationHistory*) -> json {
        return executeGetSourceAnalystNotes(params);
      };
    }
#endif
    else if( toolName == "source_info" )
    {
      tool.executor = [](const json& params, InterSpec* interspec, shared_ptr<LlmInteraction>, LlmConversationHistory*) -> json {
        return executeGetSourceInfo(params, interspec);
      };
    }else if( toolName == "nuclide_decay_chain" )
    {
      tool.executor = [](const json& params, InterSpec* interspec, shared_ptr<LlmInteraction>, LlmConversationHistory*) -> json {
        return executeGetNuclideDecayChain(params);
      };
    }else if( toolName == "get_automated_id_results" )
    {
      tool.executor = [](const json& params, InterSpec* interspec, shared_ptr<LlmInteraction>, LlmConversationHistory*) -> json {
        return executeGetAutomatedRiidId(params, interspec);
      };
    }else if( toolName == "get_loaded_spectra" )
    {
      tool.executor = [](const json& params, InterSpec* interspec, shared_ptr<LlmInteraction>, LlmConversationHistory*) -> json {
        return executeGetLoadedSpectra(params, interspec);
      };
    }else if( toolName == "add_analysis_peaks_for_source" )
    {
      tool.stopsWhenCancelled = true;
      tool.asyncExecutor = [](const json& params, InterSpec* interspec,
          shared_ptr<LlmInteraction>, LlmConversationHistory*,
          SharedTool::AsyncCallback callback, SharedTool::CancelFlag cancel) {
        AnalystChecks::FitPeaksForNuclideOptions options;
        from_json( params, options );
        options.cancel = cancel;
        const SpecUtils::SpectrumType specType = options.specType;

        AnalystChecks::fit_peaks_for_nuclides_async( options, interspec,
          [specType, interspec, callback]( std::variant<AnalystChecks::FitPeaksForNuclideStatus, std::string> result_or_error ) {
            if( const std::string *err = std::get_if<std::string>( &result_or_error ) )
            {
              callback( *err );
              return;
            }

            const AnalystChecks::FitPeaksForNuclideStatus &result
              = std::get<AnalystChecks::FitPeaksForNuclideStatus>( result_or_error );
            std::shared_ptr<const SpecUtils::Measurement> meas;
            if( interspec )
              meas = interspec->displayedHistogram( specType );

            json result_json;
            to_json( result_json, result, meas );
            add_background_level_peaks( result_json, result.fitPeaks, specType, interspec );

            // Add D3 spectrum chart visual showing the fitted peaks on the data
            if( meas && !result.fitPeaks.empty() )
            {
              try
              {
                // Compute energy range: ROI extents + ~1 FWHM padding on each side
                double minEnergy = std::numeric_limits<double>::max();
                double maxEnergy = -std::numeric_limits<double>::max();
                double typicalFwhm = 20.0;
                for( const auto &peak : result.fitPeaks )
                {
                  if( !peak )
                    continue;
                  const double fwhm = peak->gausPeak() ? peak->fwhm() : 20.0;
                  typicalFwhm = fwhm;
                  const double roiLower = peak->continuum()->lowerEnergy();
                  const double roiUpper = peak->continuum()->upperEnergy();
                  minEnergy = std::min( minEnergy, roiLower );
                  maxEnergy = std::max( maxEnergy, roiUpper );
                }//for( const auto &peak : result.fitPeaks )

                minEnergy = std::max( 0.0, minEnergy - typicalFwhm );
                maxEnergy = maxEnergy + typicalFwhm;

                json visuals = json::array();

                // 1) Inline SVG preview rendered via Wt's SpectrumChart
                {
                  auto peaksDeque = std::make_shared<std::deque<std::shared_ptr<const PeakDef>>>(
                    result.fitPeaks.begin(), result.fitPeaks.end() );

                  const std::vector<std::shared_ptr<const ReferenceLineInfo>> reflines;
                  std::shared_ptr<const ColorTheme> theme;
                  if( interspec )
                    theme = interspec->getColorTheme();

                  std::shared_ptr<Wt::WSvgImage> svg = PeakSearchGuiUtils::renderChartToSvg(
                    meas, peaksDeque, reflines,
                    minEnergy, maxEnergy,
                    375, 150,
                    theme, true /*compact*/ );

                  if( svg )
                  {
                    ostringstream svgStrm;
                    svg->write( svgStrm );

                    json svgVis;
                    svgVis["type"] = "svg";
                    svgVis["title"] = "Fitted Peaks";
                    svgVis["data"] = svgStrm.str();
                    svgVis["widthPx"] = 375;
                    svgVis["heightPx"] = 150;
                    visuals.push_back( std::move( svgVis ) );
                  }
                }

                // 2) Interactive D3 spectrum chart (shown via button -> AuxWindow)
                {
                  const string peaksJson = PeakDef::peak_json(
                    result.fitPeaks, meas, Wt::WColor( 0, 51, 255, 155 ), -1 );

                  json specVis;
                  specVis["type"] = "spectrum_chart";
                  specVis["title"] = "Fitted Peaks";
                  specVis["peakJson"] = peaksJson;
                  specVis["xRangeMin"] = minEnergy;
                  specVis["xRangeMax"] = maxEnergy;
                  visuals.push_back( std::move( specVis ) );
                }

                result_json["_visuals"] = std::move( visuals );
              }catch( std::exception &e )
              {
                cerr << "Error creating spectrum chart visual for add_analysis_peaks_for_source: "
                     << e.what() << endl;
              }
            }//if( meas && !result.fitPeaks.empty() )

            callback( result_json );
          });
      };
      tool.asyncTimeoutMs = sm_fit_peaks_for_source_timeout_ms;
    }else if( toolName == "get_counts_in_energy_range" )
    {
      tool.executor = [](const json& params, InterSpec* interspec, shared_ptr<LlmInteraction>, LlmConversationHistory*) -> json {
        return executeGetCountsInEnergyRange(params, interspec);
      };
    }else if( toolName == "get_expected_fwhm" )
    {
      tool.executor = [](const json& params, InterSpec* interspec, shared_ptr<LlmInteraction>, LlmConversationHistory*) -> json {
        return executeGetExpectedFwhm(params, interspec);
      };
    }else if( toolName == "currie_mda_calc" )
    {
      tool.executor = [](const json& params, InterSpec* interspec, shared_ptr<LlmInteraction>, LlmConversationHistory*) -> json {
        return executeCurrieMdaCalc(params, interspec);
      };
    }else if( toolName == "calculate_dose" )
    {
      tool.executor = [](const json& params, InterSpec* interspec, shared_ptr<LlmInteraction>, LlmConversationHistory*) -> json {
        return executeCalculateDose(params, interspec);
      };
    }else if( toolName == "source_photons" )
    {
      tool.executor = [](const json& params, InterSpec* interspec, shared_ptr<LlmInteraction>, LlmConversationHistory*) -> json {
        return executeGetSourcePhotons(params);
      };
    }else if( toolName == "photopeak_detection_efficiency" )
    {
      tool.executor = [](const json& params, InterSpec* interspec, shared_ptr<LlmInteraction>, LlmConversationHistory*) -> json {
        return executePhotopeakDetectionCalc(params, interspec);
      };
    }else if( toolName == "get_materials" )
    {
      tool.executor = [](const json& params, InterSpec* interspec, shared_ptr<LlmInteraction>, LlmConversationHistory*) -> json {
        return executeGetMaterials(interspec);
      };
    }else if( toolName == "get_material_info" )
    {
      tool.executor = [](const json& params, InterSpec* interspec, shared_ptr<LlmInteraction>, LlmConversationHistory*) -> json {
        return executeGetMaterialInfo(params, interspec);
      };
    }else if( toolName == "available_detector_efficiency_functions" )
    {
      tool.executor = [](const json& params, InterSpec* interspec, shared_ptr<LlmInteraction>, LlmConversationHistory*) -> json {
        return executeAvailableDetectors(params, interspec);
      };
    }else if( toolName == "load_detector_efficiency_function" )
    {
      tool.executor = [](const json& params, InterSpec* interspec, shared_ptr<LlmInteraction>, LlmConversationHistory*) -> json {
        return executeLoadDetectorEfficiency(params, interspec);
      };
    }else if( toolName == "detector_efficiency_function_info" )
    {
      tool.executor = [](const json& params, InterSpec* interspec, shared_ptr<LlmInteraction>, LlmConversationHistory*) -> json {
        return executeGetDetectorInfo(params, interspec);
      };
    }else if( toolName == "search_sources_by_energy" )
    {
      tool.executor = [](const json& params, InterSpec* interspec, shared_ptr<LlmInteraction>, LlmConversationHistory*) -> json {
        return executeSearchSourcesByEnergy(params, interspec);
      };
    }else if( toolName == "activity_fit" )
    {
      tool.executor = [](const json& params, InterSpec* interspec, shared_ptr<LlmInteraction>, LlmConversationHistory*) -> json {
        return ActivityFitTool::executeActivityFit(params, interspec);
      };
    }else if( toolName == "activity_fit_one_off" )
    {
      tool.executor = [](const json& params, InterSpec* interspec, shared_ptr<LlmInteraction>, LlmConversationHistory*) -> json {
        return ActivityFitTool::executeActivityFitOneOff(params, interspec);
      };
    }else if( toolName == "get_shielding_source_config" )
    {
      tool.executor = [](const json& params, InterSpec* interspec, shared_ptr<LlmInteraction>, LlmConversationHistory*) -> json {
        return ActivityFitTool::executeGetShieldingSourceConfig(params, interspec);
      };
    }else if( toolName == "modify_shielding_source_config" )
    {
      tool.executor = [](const json& params, InterSpec* interspec, shared_ptr<LlmInteraction>, LlmConversationHistory*) -> json {
        return ActivityFitTool::executeModifyShieldingSourceConfig(params, interspec);
      };
    }else if( toolName == "mark_peaks_for_activity_fit" )
    {
      tool.executor = [](const json& params, InterSpec* interspec, shared_ptr<LlmInteraction>, LlmConversationHistory*) -> json {
        return ActivityFitTool::executeMarkPeaksForActivityFit(params, interspec);
      };
    }else if( toolName == "close_activity_shielding_display" )
    {
      tool.executor = [](const json& params, InterSpec* interspec, shared_ptr<LlmInteraction>, LlmConversationHistory*) -> json {
        return ActivityFitTool::executeCloseActivityShieldingDisplay(params, interspec);
      };
    }else if( toolName == "ask_user_question" )
    {
      tool.executor = [](const json& params, InterSpec* interspec, shared_ptr<LlmInteraction>, LlmConversationHistory*) -> json {
        return ActivityFitTool::executeAskUserQuestion(params, interspec);
      };
    }else if( toolName == "set_workflow_state" )
    {
      tool.executor = [](const json& params, InterSpec* interspec, shared_ptr<LlmInteraction>, LlmConversationHistory*) -> json {
        return executeSetWorkflowState(params, interspec);
      };
    }else if( toolName == "list_isotopics_presets" )
    {
      tool.executor = [](const json& params, InterSpec* interspec, shared_ptr<LlmInteraction>, LlmConversationHistory*) -> json {
        return IsotopicsTool::executeListIsotopicsPresets(params, interspec);
      };
    }else if( toolName == "get_isotopics_config" )
    {
      tool.executor = [](const json& params, InterSpec* interspec, shared_ptr<LlmInteraction>, LlmConversationHistory*) -> json {
        return IsotopicsTool::executeGetIsotopicsConfig(params, interspec);
      };
    }else if( toolName == "reset_isotopics_config" )
    {
      tool.executor = [](const json& params, InterSpec* interspec, shared_ptr<LlmInteraction>, LlmConversationHistory*) -> json {
        return IsotopicsTool::executeResetIsotopicsConfig(params, interspec);
      };
    }else if( toolName == "load_isotopics_preset" )
    {
      tool.executor = [](const json& params, InterSpec* interspec, shared_ptr<LlmInteraction>, LlmConversationHistory*) -> json {
        return IsotopicsTool::executeLoadIsotopicsPreset(params, interspec);
      };
    }else if( toolName == "perform_isotopics_calculation" )
    {
      tool.executor = [](const json& params, InterSpec* interspec, shared_ptr<LlmInteraction>, LlmConversationHistory*) -> json {
        return IsotopicsTool::executePerformIsotopics(params, interspec);
      };
    }else if( toolName == "modify_isotopics_nuclides" )
    {
      tool.executor = [](const json& params, InterSpec* interspec, shared_ptr<LlmInteraction>, LlmConversationHistory*) -> json {
        return IsotopicsTool::executeModifyIsotopicsNuclides(params, interspec);
      };
    }else if( toolName == "modify_isotopics_rois" )
    {
      tool.executor = [](const json& params, InterSpec* interspec, shared_ptr<LlmInteraction>, LlmConversationHistory*) -> json {
        return IsotopicsTool::executeModifyIsotopicsRois(params, interspec);
      };
    }else if( toolName == "modify_isotopics_curve_settings" )
    {
      tool.executor = [](const json& params, InterSpec* interspec, shared_ptr<LlmInteraction>, LlmConversationHistory*) -> json {
        return IsotopicsTool::executeModifyIsotopicsCurveSettings(params, interspec);
      };
    }else if( toolName == "modify_isotopics_options" )
    {
      tool.executor = [](const json& params, InterSpec* interspec, shared_ptr<LlmInteraction>, LlmConversationHistory*) -> json {
        return IsotopicsTool::executeModifyIsotopicsOptions(params, interspec);
      };
    }else if( toolName == "modify_isotopics_constraints" )
    {
      tool.executor = [](const json& params, InterSpec* interspec, shared_ptr<LlmInteraction>, LlmConversationHistory*) -> json {
        return IsotopicsTool::executeModifyIsotopicsConstraints(params, interspec);
      };
    }else if( toolName == "get_isotopics_config_schema" )
    {
      tool.executor = [](const json& params, InterSpec* interspec, shared_ptr<LlmInteraction>, LlmConversationHistory*) -> json {
        return IsotopicsTool::executeGetIsotopicsConfigSchema(params, interspec);
      };
    }else if( toolName == "peak_based_relative_efficiency" )
    {
      tool.executor = [](const json& params, InterSpec* interspec, shared_ptr<LlmInteraction>, LlmConversationHistory*) -> json {
        return RelActManualTool::executePeakBasedRelativeEfficiency(params, interspec);
      };
    }else if( toolName == "get_rel_act_manual_state" )
    {
      tool.executor = [](const json& params, InterSpec* interspec, shared_ptr<LlmInteraction>, LlmConversationHistory*) -> json {
        return RelActManualTool::executeGetRelActManualState(params, interspec);
      };
    }else if( toolName == "create_peak_checkpoint" )
    {
      tool.executor = [](const json& params, InterSpec* interspec, shared_ptr<LlmInteraction>, LlmConversationHistory* history) -> json {
        return executeCreatePeakCheckpoint(params, interspec, history);
      };
    }else if( toolName == "restore_peaks_to_checkpoint" )
    {
      tool.executor = [](const json& params, InterSpec* interspec, shared_ptr<LlmInteraction>, LlmConversationHistory* history) -> json {
        return executeRestorePeaksToCheckpoint(params, interspec, history);
      };
    }else if( toolName == "fit_energy_calibration" )
    {
      tool.executor = [](const json& params, InterSpec* interspec, shared_ptr<LlmInteraction>, LlmConversationHistory*) -> json {
        return executeFitEnergyCalibration(params, interspec);
      };
    }else if( toolName == "save_energy_cal_checkpoint" )
    {
      tool.executor = [](const json& params, InterSpec* interspec, shared_ptr<LlmInteraction>, LlmConversationHistory* history) -> json {
        return executeSaveEnergyCalCheckpoint(params, interspec, history);
      };
    }else if( toolName == "restore_energy_cal_checkpoint" )
    {
      tool.executor = [](const json& params, InterSpec* interspec, shared_ptr<LlmInteraction>, LlmConversationHistory* history) -> json {
        return executeRestoreEnergyCalCheckpoint(params, interspec, history);
      };
    }else if( toolName == "decay_calculator" )
    {
      tool.executor = [](const json& params, InterSpec*, shared_ptr<LlmInteraction>, LlmConversationHistory*) -> json {
        return executeDecayCalculator(params);
      };
    }else if( toolName == "run_javascript" )
    {
      tool.asyncExecutor = [](const json& params, InterSpec* interspec,
          shared_ptr<LlmInteraction>, LlmConversationHistory*,
          SharedTool::AsyncCallback callback, SharedTool::CancelFlag) {
        // The stdio server has no browser for the iframe sandbox (whose timeout is enforced in the
        //  browser, so a call there would never return); it runs the code with its own engine.
        const JavaScriptRunner runner = java_script_runner();
#if( BUILD_AS_MCP_STDIO_SERVER )
        LlmJsSandboxBridge * const bridge = nullptr;
#else
        LlmToolGui * const gui = interspec ? interspec->currentLlmTool() : nullptr;
        LlmJsSandboxBridge * const bridge = gui ? gui->jsSandboxBridge() : nullptr;
#endif
        if( !bridge && runner )
        {
          runner( params, std::move(callback) );
          return;
        }

        if( !bridge )
        {
          callback( std::string("No active LLM GUI session - JS sandbox unavailable") );
          return;
        }
        bridge->run( params, std::move(callback) );
      };
    }else if( toolName == "load_spectrum_file" )
    {
      tool.executor = [](const json& params, InterSpec* interspec, shared_ptr<LlmInteraction>, LlmConversationHistory*) -> json {
        return executeLoadSpectrumFile(params, interspec);
      };
    }else if( toolName == "get_spectrum_image" )
    {
      // A chart capture is a single browser round-trip, not computation, so it should never take long;
      //  this covers the worst-case queued wait (see sm_chart_image_tool_timeout_ms).
      tool.asyncTimeoutMs = sm_chart_image_tool_timeout_ms;
      tool.returnsImage = true;
      tool.requiresBrowser = !BUILD_AS_MCP_STDIO_SERVER;  // the stdio server draws charts itself
      tool.asyncExecutor = [](const json& params, InterSpec* interspec,
          shared_ptr<LlmInteraction> convo, LlmConversationHistory* history,
          SharedTool::AsyncCallback callback, SharedTool::CancelFlag) {
#if( BUILD_AS_MCP_STDIO_SERVER || BUILD_AS_MCP_HTTP_SERVER )
        // Optionally also write the image to a file the client names (see save_chart_image_callback).
        try
        {
          callback = save_chart_image_callback( params, callback );  // a copy, so still usable on a throw
        }catch( std::exception &e )
        {
          callback( std::string( e.what() ) );
          return;
        }
#endif
        executeGetSpectrumImageAsync(params, interspec, convo, history, std::move(callback));
      };
    }else if( toolName == "get_time_history_count_rates" )
    {
      tool.executor = [](const json& params, InterSpec* interspec, shared_ptr<LlmInteraction>, LlmConversationHistory*) -> json {
        return executeGetTimeHistoryCountRates(params, interspec);
      };
    }else if( toolName == "set_displayed_time_ranges" )
    {
      tool.executor = [](const json& params, InterSpec* interspec, shared_ptr<LlmInteraction>, LlmConversationHistory*) -> json {
        return executeSetDisplayedTimeRanges(params, interspec);
      };
    }else if( toolName == "get_displayed_time_ranges" )
    {
      tool.executor = [](const json& params, InterSpec* interspec, shared_ptr<LlmInteraction>, LlmConversationHistory*) -> json {
        return executeGetDisplayedTimeRanges(params, interspec);
      };
    }else if( toolName == "get_time_chart_image" )
    {
      tool.asyncTimeoutMs = sm_chart_image_tool_timeout_ms;
      tool.returnsImage = true;
      tool.requiresBrowser = !BUILD_AS_MCP_STDIO_SERVER;  // the stdio server draws charts itself
      tool.asyncExecutor = [](const json& params, InterSpec* interspec,
          shared_ptr<LlmInteraction> convo, LlmConversationHistory* history,
          SharedTool::AsyncCallback callback, SharedTool::CancelFlag) {
#if( BUILD_AS_MCP_STDIO_SERVER || BUILD_AS_MCP_HTTP_SERVER )
        // Optionally also write the image to a file the client names (see save_chart_image_callback).
        try
        {
          callback = save_chart_image_callback( params, callback );  // a copy, so still usable on a throw
        }catch( std::exception &e )
        {
          callback( std::string( e.what() ) );
          return;
        }
#endif
        executeGetTimeChartImageAsync(params, interspec, convo, history, std::move(callback));
      };
    }else
    {
      throw std::runtime_error( "Unknown tool name: " + toolName );
    }

    return tool;
}//ToolRegistry::createToolWithExecutor(...)


void ToolRegistry::registerDefaultTools( const LlmConfig &config )
{
  if( !m_tools.empty() )
    return;

  // Get tool configurations from config (already loaded from llm_tools_config.xml)
  if( config.tools.empty() )
    throw std::runtime_error("No tools configuration provided - cannot initialize LLM interface");
  
  //cout << "Registering default LLM tools..." << endl;

  // Tool/agent descriptions can be authored as Inja templates that adapt to the active model and the
  // consumer (agent vs MCP).  Render them once here - registerDefaultTools() runs on every model
  // change - so per-turn code just reads finished text.  render() is a no-op for marker-free strings,
  // so existing (non-templated) descriptions are unchanged.
  const json mcpCtx = LlmPromptTemplate::buildContext( config, LlmPromptTemplate::Surface::Mcp, AgentType::MainAgent );
  std::map<AgentType, json> agentCtxCache;
  auto agentCtx = [&config, &agentCtxCache]( const AgentType a ) -> const json & {
    const auto pos = agentCtxCache.find( a );
    if( pos != end(agentCtxCache) )
      return pos->second;
    return agentCtxCache.emplace( a,
      LlmPromptTemplate::buildContext( config, LlmPromptTemplate::Surface::Agent, a ) ).first->second;
  };

  // The KnowledgeBase agent is only offered if it has something to work from: skills in a
  //  `llm_knowledge` directory, or a RAG endpoint.  Its description then lists the topics it covers.
  const vector<LlmKnowledgeBase::SkillInfo> knowledge_skills = LlmKnowledgeBase::loadSkills();

  // A skill filter of "none" (see LlmKnowledgeBase::setSkillFilter) is for testing the assistant
  //  with no domain knowledge, so it rules out the RAG endpoint as well.
  const optional<set<string>> skill_filter = LlmKnowledgeBase::skillFilter();
  const string rag_url = (skill_filter && skill_filter->empty()) ? string() : config.llmApi.rag_url;
  const bool have_rag_endpoint = !rag_url.empty();

  // Register agent-specific invoke tools dynamically from config
  for( const LlmConfig::AgentConfig &agent : config.agents )
  {
    // Skip MainAgent - it doesn't get its own invoke tool
    if( agent.type == AgentType::MainAgent )
      continue;

    if( (agent.type == AgentType::KnowledgeBase) && knowledge_skills.empty() && !have_rag_endpoint )
      continue;

    // Create invoke_<AgentName> tool
    const string toolName = "invoke_" + agent.name;

    SharedTool invokeTool;
    invokeTool.name = toolName;
    invokeTool.description = agent.description;
    if( agent.type == AgentType::KnowledgeBase )
      invokeTool.description += LlmKnowledgeBase::invokeDescriptionSuffix( knowledge_skills, have_rag_endpoint );
    
    // Schema for invoke tool
    invokeTool.parameters_schema = json::parse(R"({
        "type": "object",
        "properties": {
          "context": {
            "type": "string",
            "description": "Context about the current analysis state."
          },
          "task": {
            "type": "string",
            "description": "The specific task for the sub-agent to perform."
          }
        },
        "required": ["context", "task"]
      })");
    
    // Executor is a placeholder - actual invocation handled in executeToolCalls
    invokeTool.executor = [](const json& params, InterSpec* interspec, shared_ptr<LlmInteraction>, LlmConversationHistory*) -> json {
      assert( 0 );
      throw std::runtime_error( "invoke_* tools should be handled by executeToolCalls, not called directly" );
    };

    // Set which agents can invoke this sub-agent
    // If agent.availableForAgents is empty, default to MainAgent only for backward compatibility
    if( agent.availableForAgents.empty() )
      invokeTool.availableForAgents = {AgentType::MainAgent};
    else
      invokeTool.availableForAgents = agent.availableForAgents;

    // Prevent recursive invoke loops by removing self-invocation.
    invokeTool.availableForAgents.erase(
      std::remove( begin(invokeTool.availableForAgents), end(invokeTool.availableForAgents), agent.type ),
      end(invokeTool.availableForAgents)
    );

    // Render the (opt-in) instruction template for the active model.
    invokeTool.mcpDescription = LlmPromptTemplate::render( invokeTool.description, mcpCtx );
    invokeTool.description = LlmPromptTemplate::render( invokeTool.description, agentCtx( agent.type ) );

    registerTool(invokeTool);
  }//for( loop over agents in config )
  
  // Register tools from configs
  for( const LlmConfig::ToolConfig &toolConfig : config.tools )
  {
#if( NO_INTERACTIVE_GUI_USER )
    // No one is at the session's GUI to answer; the assistant states its assumptions, or asks in its
    //  reply - which the MCP client relays to its user.
    if( toolConfig.name == "ask_user_question" )
      continue;
#endif

    try
    {
      // Create tool with executor
      SharedTool tool = createToolWithExecutor( toolConfig.name );

      // Apply description and schema from config
      if( !toolConfig.defaultDescription.empty() )
        tool.description = toolConfig.defaultDescription;

      // Apply parameter schema (already parsed and validated; {} is a valid empty schema)
      if( !toolConfig.parametersSchema.is_null() )
        tool.parameters_schema = toolConfig.parametersSchema;

#if( BUILD_AS_MCP_STDIO_SERVER || BUILD_AS_MCP_HTTP_SERVER )
      // These servers' clients can save chart images to files (e.g., for report figures).
      if( (toolConfig.name == "get_spectrum_image") || (toolConfig.name == "get_time_chart_image") )
      {
        json &props = tool.parameters_schema["properties"];
        props["save_path"] = {
          {"type", "string"},
          {"description", BUILD_AS_MCP_HTTP_SERVER
            ? "Optional: also save the image to this file in the session's output directory, like \"output/spectrum.png\" (extension .png, or .jpg for format jpeg); if that file exists a numbered name is used - see 'savedTo' and 'files' for the path and download_url."
            : "Optional: also save the image to this absolute path (extension .png, or .jpg for format jpeg); an existing image file there is replaced."}
        };
        props["return_image"] = {
          {"type", "boolean"},
          {"default", true},
          {"description", "Optional, with save_path: false to only save the image, and not return it."}
        };
      }
#endif

      // Apply role-specific descriptions
      tool.roleDescriptions = toolConfig.roleDescriptions;

      // Apply agent restrictions
      tool.availableForAgents = toolConfig.availableForAgents;

      // Render instruction templates (opt-in via markers) for the active model + surface: the MCP
      // variant from the default description, then the agent-surface default and each role description.
      tool.mcpDescription = LlmPromptTemplate::render( tool.description, mcpCtx );
      tool.description = LlmPromptTemplate::render( tool.description, agentCtx( AgentType::MainAgent ) );
      for( auto &roleDesc : tool.roleDescriptions )
        roleDesc.second = LlmPromptTemplate::render( roleDesc.second, agentCtx( roleDesc.first ) );

      // Parameter descriptions are templates too (e.g., file paths differ between MCP servers).
      tool.mcpParametersSchema = LlmPromptTemplate::renderSchemaDescriptions( tool.parameters_schema, mcpCtx );
      tool.parameters_schema = LlmPromptTemplate::renderSchemaDescriptions( tool.parameters_schema,
                                                                            agentCtx( AgentType::MainAgent ) );

      registerTool(tool);
    }catch( const std::exception &e )
    {
      cerr << "Warning: Failed to create tool '" << toolConfig.name << "': " << e.what() << endl;
    }
  }//for( loop over tool configs )

  // MCP tool: submit a prompt into the assistant conversation as if the user typed it, with
  // streaming intermediate results.  Gated by config.mcpServer.allowAssistantPrompt and a valid
  // LLM provider; marked MCP-only via AgentType::McpServer so no in-app agent can call it.
  if( config.mcpServer.allowAssistantPrompt && config.llmApi.isConfigured() )
  {
    SharedTool submitTool;
    submitTool.name = "assistant_submit_prompt";
    submitTool.description =
      "Submit a prompt into the InterSpec assistant conversation as if the user typed it.  The"
      " assistant analyzes the loaded spectra with its own tools (and sub-agents), and answers."
      "  No spectrum is needed for general questions (nuclear data, decay, dose, and the like)."
      "  Returns {status, turn_id}: with status \"done\" the result has the assistant's final"
      " response text, the tools it called, and any questions it asked (answered with a stated"
      " assumption, as there is no interactive user); with status \"running\" the turn is still"
      " going - call assistant_get_result with the turn_id to wait for it, or assistant_cancel."
      "  Clients that send a progressToken (and, over HTTP, accept text/event-stream) also get"
      " progress notifications while waiting.  Prompts submitted while a turn is in progress are queued and"
      " run in order.  The conversation continues across prompts; to start a new one, call"
      " load_spectrum_file with specType \"Foreground\" and conversation \"new\" - with the current"
      " foreground's path to keep it, or with no path (unloading any foreground).";
    submitTool.mcpDescription = submitTool.description;
    submitTool.parameters_schema = json::parse(R"({
        "type": "object",
        "properties": {
          "prompt": {
            "type": "string",
            "description": "The message to submit to the assistant, exactly as if the user typed it."
          },
          "images": {
            "type": "array",
            "description": "Optional images (PNG, JPEG, GIF, or WebP) to send with the prompt, e.g. photos of the source or detector; only if the model accepts images.",
            "items": {
              "type": "object",
              "properties": {
                "path": {"type": "string", "description": "Path of an image file: for a session from create_session, relative to the session directory (e.g. \"input/photo.jpg\"); otherwise, an absolute path."},
                "base64Data": {"type": "string", "description": "The image, base64 encoded; instead of 'path'."},
                "mimeType": {"type": "string", "description": "Optional; the type is detected from the content."},
                "caption": {"type": "string", "description": "Optional label sent with the image, so the prompt can refer to it."}
              }
            }
          },
          "wait_seconds": {
            "type": "number",
            "description": "How long to wait for the turn to finish before returning status \"running\" (default 30, at most 50)."
          }
        },
        "required": ["prompt"]
      })");
    submitTool.availableForAgents = { AgentType::McpServer };
    submitTool.asyncTimeoutMs = sm_assistant_prompt_tool_timeout_ms;
    // The stdio server runs the assistant itself, with native LLM requests; otherwise the
    //  assistant needs a session's browser.
    submitTool.requiresBrowser = !BUILD_AS_MCP_STDIO_SERVER;

    const uint64_t max_image_bytes = config.mcpServer.agentServer.has_value()
                                       ? config.mcpServer.agentServer->maxImageBytes
                                       : LlmConfig::McpServer::AgentServer{}.maxImageBytes;

    submitTool.asyncStreamingExecutor = [max_image_bytes]( const json &params, InterSpec *interspec,
        shared_ptr<LlmInteraction>, LlmConversationHistory*,
        SharedTool::AsyncCallback callback, SharedTool::AsyncProgressFn progressFn, SharedTool::CancelFlag )
    {
      if( !interspec )
      {
        callback( std::string( "No InterSpec session available." ) );
        return;
      }

      LlmToolGui *gui = interspec->currentLlmTool();
      if( !gui )
      {
        interspec->createLlmTool();
        gui = interspec->currentLlmTool();
      }

      if( !gui )
      {
        callback( std::string( "Failed to create LLM assistant session." ) );
        return;
      }

      std::string prompt;
      if( params.contains("prompt") && params["prompt"].is_string() )
        prompt = params["prompt"].get<std::string>();

      vector<LlmToolCall::ImageContent> images;
      try
      {
        images = images_from_mcp_param( params.value( "images", json() ), max_image_bytes );
      }catch( std::exception &e )
      {
        callback( std::string( e.what() ) );
        return;
      }

      // Set by LlmMcpResource (not the client), so the turn can be found by assistant_cancel.
      const std::string turn_id = params.value( "_mcp_turn_id", std::string() );

      gui->queuePromptForMcp( prompt, std::move( callback ), std::move( progressFn ), std::move( images ), turn_id );
    };

    registerTool( submitTool );
  }//if( config.mcpServer.allowAssistantPrompt && config.llmApi.isConfigured() )

  // MCP tool: directly invoke a specialized agent (NuclideId, ActivityFit, etc.) with a prompt.
  // Gated by config.mcpServer.allowAgentInvocation and a valid LLM provider.
  if( config.mcpServer.allowAgentInvocation && config.llmApi.isConfigured() )
  {
    // Build the enum list of available agent types for the schema
    json agentEnum = json::array();
    for( const LlmConfig::AgentConfig &ac : config.agents )
    {
      if( ac.type != AgentType::MainAgent && ac.type != AgentType::McpServer )
        agentEnum.push_back( ac.name );
    }

    SharedTool agentTool;
    agentTool.name = "invoke_agent";
    agentTool.description =
      "Directly invoke a specialized InterSpec agent (not the main assistant) with a task.  The agent runs"
      " with its own system prompt, workflow and tool set, on the spectra loaded in the session, and"
      " intermediate results are streamed as progress events.  Returns the agent's own final response"
      " text, the tools it called, and its token usage.";
    agentTool.mcpDescription = agentTool.description;

    json schema = json::parse(R"({
        "type": "object",
        "properties": {
          "agent_type": {
            "type": "string",
            "description": "The type of agent to invoke."
          },
          "prompt": {
            "type": "string",
            "description": "The task or question to give the agent."
          },
          "context": {
            "type": "string",
            "description": "Optional background for the task (e.g., what is known about the measurement); give facts, not guesses at the answer."
          }
        },
        "required": ["agent_type", "prompt"]
      })");

    if( !agentEnum.empty() )
      schema["properties"]["agent_type"]["enum"] = agentEnum;

    agentTool.parameters_schema = std::move( schema );
    agentTool.availableForAgents = { AgentType::McpServer };
    agentTool.asyncTimeoutMs = sm_assistant_prompt_tool_timeout_ms;
    agentTool.requiresBrowser = !BUILD_AS_MCP_STDIO_SERVER;  // as for assistant_submit_prompt

    agentTool.asyncStreamingExecutor = []( const json &params, InterSpec *interspec,
        shared_ptr<LlmInteraction>, LlmConversationHistory*,
        SharedTool::AsyncCallback callback, SharedTool::AsyncProgressFn progressFn, SharedTool::CancelFlag )
    {
      if( !interspec )
      {
        callback( std::string( "No InterSpec session available." ) );
        return;
      }

      LlmToolGui *gui = interspec->currentLlmTool();
      if( !gui )
      {
        interspec->createLlmTool();
        gui = interspec->currentLlmTool();
      }

      if( !gui )
      {
        callback( std::string( "Failed to create LLM assistant session." ) );
        return;
      }

      std::string agentName;
      if( params.contains("agent_type") && params["agent_type"].is_string() )
        agentName = params["agent_type"].get<std::string>();

      std::string prompt;
      if( params.contains("prompt") && params["prompt"].is_string() )
        prompt = params["prompt"].get<std::string>();

      AgentType agentType;
      try
      {
        agentType = stringToAgentType( agentName );
      }catch( const std::exception & )
      {
        callback( std::string( "Unknown agent type: " + agentName ) );
        return;
      }

      std::string context;
      if( params.contains("context") && params["context"].is_string() )
        context = params["context"].get<std::string>();

      const std::string turn_id = params.value( "_mcp_turn_id", std::string() );
      gui->invokeAgentForMcp( agentType, prompt, context, std::move( callback ), std::move( progressFn ), turn_id );
    };

    registerTool( agentTool );
  }//if( config.mcpServer.allowAgentInvocation && config.llmApi.isConfigured() )

  LlmKnowledgeBase::registerKnowledgeBaseTools( knowledge_skills,
                                                rag_url,
                                                config.llmApi.rag_model,
                                                config.llmApi.rag_corpora,
                                                [this]( const SharedTool &tool ){ registerTool(tool); } );

  if( m_tools.find("invoke_KnowledgeBase") == end(m_tools) )
    cerr << "Info: KnowledgeBase agent not available (no llm_knowledge skills and no RAG URL configured)." << endl;

  // NOTE: Hard-coded fallback tool definitions have been removed.
  // If no tools are loaded from XML, we throw an exception above.
  // This ensures that:
  //   1. The XML configuration is the single source of truth for tool definitions
  //   2. Tool descriptions and schemas can be updated without recompilation
  //   3. Missing configuration is caught early rather than silently using outdated hardcoded values

  // Runtime validation: Check that all expected tools are registered.
  // This list must match the executor branches in createToolWithExecutor(); it catches a stale
  // llm_tools_config.xml (e.g., an outdated user-override copy missing newly added tools), and,
  // in the other direction, XML tools with no C++ executor.
  std::vector<std::string> expectedTools = {
#if( CONSOLIDATED_PEAK_READOUT_TOOLS )
    "get_peaks",
#else
    "get_detected_peaks",
    "get_analysis_peaks",
    "get_unidentified_peaks",
#endif
    "add_analysis_peak",
    "edit_analysis_peak",
    "set_peak_shape",
    "compton_scatter_peak_check",
    "escape_peak_check",
    "sum_peak_check",
    "beta_continuum_check",
    "get_identified_sources",
    "get_spectrum_info",
#if( CONSOLIDATED_GAMMA_LINE_TOOLS )
    "sources_with_gammas_near_energy",
#else
    "primary_gammas_for_source",
    "sources_with_primary_gammas_in_energy_range",
    "sources_with_primary_gammas_near_energy",
#endif
#if( !INCLUDE_NOTES_AND_ASSOCIATED_SRCS_WITH_SRC_INFO )
    "sources_associated_with_source",
    "analyst_notes_for_source",
#endif
    "source_info",
    "nuclide_decay_chain",
    "decay_calculator",
    "get_automated_id_results",
    "get_loaded_spectra",
    "load_spectrum_file",
    "get_spectrum_image",
    "add_analysis_peaks_for_source",
    "get_counts_in_energy_range",
    "get_expected_fwhm",
    "currie_mda_calc",
    "calculate_dose",
    "source_photons",
    "photopeak_detection_efficiency",
    "get_materials",
    "get_material_info",
    "available_detector_efficiency_functions",
    "load_detector_efficiency_function",
    "detector_efficiency_function_info",
    "search_sources_by_energy",
    "activity_fit",
    "activity_fit_one_off",
#if( !NO_INTERACTIVE_GUI_USER )
    "ask_user_question",
#endif
    "close_activity_shielding_display",
    "get_shielding_source_config",
    "mark_peaks_for_activity_fit",
    "modify_shielding_source_config",
    "get_isotopics_config",
    "get_isotopics_config_schema",
    "list_isotopics_presets",
    "load_isotopics_preset",
    "modify_isotopics_constraints",
    "modify_isotopics_curve_settings",
    "modify_isotopics_nuclides",
    "modify_isotopics_options",
    "modify_isotopics_rois",
    "perform_isotopics_calculation",
    "reset_isotopics_config",
    "set_workflow_state",
    "get_rel_act_manual_state",
    "peak_based_relative_efficiency",
    "create_peak_checkpoint",
    "restore_peaks_to_checkpoint",
    "fit_energy_calibration",
    "save_energy_cal_checkpoint",
    "restore_energy_cal_checkpoint",
    "get_time_history_count_rates",
    "set_displayed_time_ranges",
    "get_displayed_time_ranges",
    "get_time_chart_image",
    "run_javascript"
  };
  expectedTools.insert( end(expectedTools), begin(DrfTool::toolNames()), end(DrfTool::toolNames()) );

  if( have_rag_endpoint )
    expectedTools.push_back( "query_rag_endpoint" );

  // Registered programmatically above, when configured; list it so the drift checks below don't
  //  flag it as an "unexpected" tool (or as missing, when it is not configured).
  if( config.mcpServer.allowAssistantPrompt && config.llmApi.isConfigured() )
    expectedTools.push_back( "assistant_submit_prompt" );

  std::vector<std::string> missingTools;
  for( const std::string &toolName : expectedTools )
  {
    if( m_tools.find(toolName) == m_tools.end() )
    {
      missingTools.push_back(toolName);
    }
  }

  if( !missingTools.empty() )
  {
    cerr << "WARNING: The following expected tools were not registered:" << endl;
    for( const std::string &toolName : missingTools )
    {
      cerr << "  - " << toolName << endl;
    }
  }

  // Check for unexpected tools (tools in registry but not in expected list)
  std::vector<std::string> unexpectedTools;
  for( const auto &[toolName, tool] : m_tools )
  {
    // Skip invoke_ tools as they are dynamically created
    if( toolName.find("invoke_") == 0 )
      continue;

    if( toolName.find("knowledge_") == 0 )
      continue;

    bool found = false;
    for( const std::string &expected : expectedTools )
    {
      if( toolName == expected )
      {
        found = true;
        break;
      }
    }
    if( !found )
    {
      unexpectedTools.push_back(toolName);
    }
  }

  if( !unexpectedTools.empty() )
  {
    cerr << "WARNING: The following unexpected tools were registered:" << endl;
    for( const std::string &toolName : unexpectedTools )
    {
      cerr << "  - " << toolName << endl;
    }
  }

  //cout << "Registered " << m_tools.size() << " default tools" << endl;

#if( PERFORM_DEVELOPER_CHECKS )
  // Developer check: every tool an agent's state machine lists in <SuggestedTools> must actually
  // be available to that agent.  Catches drift between the llm_agent_*.xml state definitions and
  // the <AvailableFor> declarations in llm_tools_config.xml (e.g. a state that suggests a tool the
  // agent cannot call - a mistake that otherwise only surfaces as a failed tool call mid-run).
  for( const LlmConfig::AgentConfig &agent : config.agents )
  {
    if( !agent.state_machine )
      continue;

    const std::map<std::string, const SharedTool*> agentTools = getToolsForAgent( agent.type );

    for( const std::pair<const std::string, AgentStateMachine::StateDefinition> &state_entry
           : agent.state_machine->allStates() )
    {
      const AgentStateMachine::StateDefinition &state = state_entry.second;
      for( const std::string &tool_name : state.suggested_tools )
      {
        // Image tools (e.g. get_spectrum_image) may be config-available to an agent, but are gated
        // out of getToolsForAgent() when the active model lacks image support; accept them as long
        // as they exist in the registry so this check does not depend on the model.
        const auto tool_pos = m_tools.find( tool_name );
        const bool image_tool = (tool_pos != end(m_tools)) && tool_pos->second.returnsImage;
        const bool available = (agentTools.find(tool_name) != end(agentTools)) || image_tool;
        if( !available )
        {
          cerr << "Error: agent '" << agentTypeToString(agent.type) << "' state '" << state.name
               << "' suggests tool '" << tool_name << "' that is not available to it - either the"
                  " tool name is wrong, or the agent is missing from that tool's <AvailableFor> in"
                  " llm_tools_config.xml." << endl;
          assert( 0 && "Agent state suggests a tool not available to that agent (see stderr)" );
        }
      }//for( const string &tool_name : state.suggested_tools )
    }//for( loop over states in this agent's state machine )
  }//for( loop over agents )
#endif // PERFORM_DEVELOPER_CHECKS
}

const std::map<std::string, SharedTool>& ToolRegistry::getTools() const {
  return m_tools;
}

const SharedTool* ToolRegistry::getTool(const std::string& name) const {
  auto it = m_tools.find(name);
  return (it != m_tools.end()) ? &it->second : nullptr;
}

std::map<std::string, const SharedTool*> ToolRegistry::getToolsForAgent( AgentType agentType ) const
{
  std::map<std::string, const SharedTool*> filteredTools;

  for( const auto &[toolName, tool] : m_tools )
  {
    // Hide image-producing tools from agents when the LLM doesnt support images
    if( !m_supportsImages && tool.returnsImage )
      continue;

    if( (agentType == AgentType::KnowledgeBase) && (toolName.find("invoke_") == 0) )
      continue;

    if( (agentType == AgentType::KnowledgeBase) && tool.availableForAgents.empty() )
      continue;

    // If availableForAgents is empty, tool is available to all agents
    if( tool.availableForAgents.empty() )
    {
      filteredTools[toolName] = &tool;
      continue;
    }

    // Check if this agent is in the availableForAgents list
    const bool agentAllowed = std::find( tool.availableForAgents.begin(),
                                         tool.availableForAgents.end(),
                                         agentType ) != tool.availableForAgents.end();

    if( agentAllowed )
      filteredTools[toolName] = &tool;
  }//for( loop over all tools )

  return filteredTools;
}//getToolsForAgent(...)


std::map<std::string, const SharedTool*> ToolRegistry::getToolsForMcp() const
{
  std::map<std::string, const SharedTool*> filteredTools;

  for( const auto &[toolName, tool] : m_tools )
  {
    // Skip per-agent invocation tools (invoke_NuclideId, etc.), but keep invoke_agent
    if( toolName.find( "invoke_" ) == 0 && toolName != "invoke_agent" )
      continue;

    // Skip KnowledgeBase tools
    if( toolName.find( "knowledge_" ) == 0 )
      continue;
    if( toolName == "query_rag_endpoint" )
      continue;

    // Skip agent-only tools, unless they explicitly include McpServer
    if( !tool.availableForAgents.empty() )
    {
      const bool mcpAllowed = std::find( tool.availableForAgents.begin(),
        tool.availableForAgents.end(), AgentType::McpServer ) != tool.availableForAgents.end();
      if( !mcpAllowed )
        continue;
    }

    filteredTools[toolName] = &tool;
  }//for( loop over all tools )

  return filteredTools;
}//getToolsForMcp(...)


std::string ToolRegistry::getDescriptionForAgent( const std::string &toolName, AgentType agentType ) const
{
  const SharedTool * const tool = getTool(toolName);
  if( !tool )
    return "";

  // Check if there's a role-specific description for this agent
  const auto iter = tool->roleDescriptions.find( agentType );
  if( iter != tool->roleDescriptions.end() )
    return iter->second;

  // Fall back to default description
  return tool->description;
}//getDescriptionForAgent(...)


std::string ToolRegistry::similarToolNames( const std::string &toolName,
                                            const shared_ptr<LlmInteraction> &conversation ) const
{
  const string wanted = canonical_name( toolName );
  vector<pair<unsigned int,string>> candidates;

  const auto add_candidate = [&candidates, &wanted]( const string &name ){
    const unsigned int distance = SpecUtils::levenshtein_distance( wanted, canonical_name( name ) );
    if( (2*distance) <= wanted.size() )
      candidates.push_back( { distance, name } );
  };

  if( conversation )
  {
    for( const auto &name_tool : getToolsForAgent( conversation->agent_type ) )
      add_candidate( name_tool.first );
  }else
  {
    for( const auto &name_tool : m_tools )
      add_candidate( name_tool.first );
  }

  if( candidates.empty() )
    return "  Use only the tools you have been given.";

  std::sort( begin(candidates), end(candidates) );
  if( candidates.size() > 3 )
    candidates.resize( 3 );

  string msg = "  Did you mean ";
  for( size_t i = 0; i < candidates.size(); ++i )
    msg += (i ? ", or '" : "'") + candidates[i].second + "'";
  return msg + "?";
}//string similarToolNames(...)


nlohmann::json ToolRegistry::executeTool(const std::string& toolName,
                                       const nlohmann::json& parameters,
                                       InterSpec* interspec,
                                       shared_ptr<LlmInteraction> conversation,
                                       LlmConversationHistory* history) const
{
  const SharedTool* tool = getTool(toolName);
  if (!tool) {
    throw std::runtime_error( "Tool not found: " + toolName + "." + similarToolNames( toolName, conversation ) );
  }

  if( tool->isAsync() )
  {
#if( BUILD_AS_UNIT_TEST_SUITE )
    // In the unit-test build the async tools run synchronously (their underlying *_async helpers
    //  invoke the callback inline - see AnalystChecks::fit_user_peak_async), so we can drive them
    //  through this synchronous path and return the captured result.  This lets the LLM test suites
    //  call async tools like add_analysis_peak the same way as any other tool.
    nlohmann::json captured;
    std::string error_msg;
    bool got_result = false;
    tool->asyncExecutor( parameters, interspec, conversation, history,
      [&captured, &error_msg, &got_result]( std::variant<nlohmann::json, std::string> result_or_error ){
        if( const std::string *err = std::get_if<std::string>( &result_or_error ) )
          error_msg = *err;
        else
          captured = std::get<nlohmann::json>( result_or_error );
        got_result = true;
      }, std::make_shared<std::atomic_bool>( false ) );

    if( !got_result )
      throw std::runtime_error( "Async tool '" + toolName + "' did not complete synchronously in the unit-test build." );
    if( !error_msg.empty() )
      return nlohmann::json{ {"error", error_msg} };  // mirror the tools' {"error": ...} failure contract
    return captured;
#else
    throw std::runtime_error( "Tool '" + toolName + "' is async and should not be called via executeTool; use asyncExecutor instead." );
#endif
  }

  try
  {
// Print the per-call tool transcript in debug builds, and also in the local-server developer
//  build (RelWithDebInfo defines NDEBUG) so the tuning/benchmark sessions get it on stdout.
#if( (!defined(NDEBUG) || (PERFORM_DEVELOPER_CHECKS && BUILD_AS_LOCAL_SERVER)) && !BUILD_AS_UNIT_TEST_SUITE )
    cout << "Executing tool: " << toolName << " with params: " << parameters.dump() << endl;
#endif

    json result = tool->executor(parameters, interspec, conversation, history);

#if( (!defined(NDEBUG) || (PERFORM_DEVELOPER_CHECKS && BUILD_AS_LOCAL_SERVER)) && !BUILD_AS_UNIT_TEST_SUITE )
    std::string resultStr = result.dump();
    if( resultStr.length() > 100 )
      resultStr = resultStr.substr(0, 100) + "...";
    cout << "Tool result: " << resultStr << endl;
#endif
    
    return result;
  }catch( const std::exception &e )
  {
    const string err_msg = e.what();
    throw std::runtime_error("Tool execution failed for " + toolName + ": " + err_msg);
  }
}

void ToolRegistry::clearTools() {
  m_tools.clear();
}

// Implementation of specific tool functions
json ToolRegistry::executePeakDetection(const json& params, InterSpec* interspec) {
  if( !interspec )
    throw std::runtime_error("No InterSpec session available");
  
  // Parse parameters into DetectedPeaksOptions
  AnalystChecks::DetectedPeaksOptions options;
  try
  {
    from_json(params, options);
  }catch( std::exception &e )
  {
    cerr << "executePeakDetection: Failed to parse params: " << params.dump() << endl;
    throw;
  }

  shared_ptr<const SpecUtils::Measurement> meas;
  if( interspec )
    meas = interspec->displayedHistogram( options.specType );
  
  // Call the AnalystChecks function to perform the actual peak detection
  AnalystChecks::DetectedPeakStatus result = AnalystChecks::detected_peaks(options, interspec);
  
  // Convert the result to JSON and return
  json result_json;
  to_json( result_json, result, meas );

  return result_json;
}


/** Dispatcher for the consolidated 'get_peaks' tool: translates the 'filter' parameter into a call
 to one of the legacy peak-readout executors (which remain as internal helpers).
 */
nlohmann::json ToolRegistry::executeGetPeaks( const nlohmann::json &params, InterSpec *interspec )
{
  if( !interspec )
    throw std::runtime_error("No InterSpec session available.");

  const string filter_key = find_case_insensitive_key( "filter", params );
  string filter = "all";
  if( params.contains(filter_key) && !params[filter_key].is_null() )
    filter = params[filter_key].get<string>();
  SpecUtils::to_lower_ascii( filter );

  const string spec_key = find_case_insensitive_key( "specType", params );
  const string spec_type = (params.contains(spec_key) && !params[spec_key].is_null())
                             ? params[spec_key].get<string>() : string("Foreground");

  const string lower_key = find_case_insensitive_key( "lowerEnergy", params );
  const string upper_key = find_case_insensitive_key( "upperEnergy", params );
  const bool has_lower = params.contains(lower_key) && !params[lower_key].is_null();
  const bool has_upper = params.contains(upper_key) && !params[upper_key].is_null();

  const string max_key = find_case_insensitive_key( "maxResults", params );
  const bool has_max = params.contains(max_key) && !params[max_key].is_null();
  const size_t requested_max = has_max
                  ? static_cast<size_t>( std::max( 1, get_count( params, max_key, 1 ) ) )
                  : sm_default_max_unidentified_peaks;

  // Drops all but the largest `requested_max` peaks from a result with ROIs, if a maximum was given.
  const auto limit_peaks = [has_max, requested_max]( json result ) -> json {
    if( !has_max || !result.contains("rois") || !result["rois"].is_array() )
      return result;

    // Data-defined peaks have no amplitude; the user made these, so they are kept, rather than called small.
    const auto amplitude = []( const json &peak ) -> double {
      return peak.value( "amplitude", std::numeric_limits<double>::max() );
    };

    vector<double> amplitudes;
    for( const json &roi : result["rois"] )
    {
      for( const json &peak : roi["peaks"] )
        amplitudes.push_back( amplitude( peak ) );
    }

    if( amplitudes.size() <= requested_max )
      return result;

    std::sort( begin(amplitudes), end(amplitudes), std::greater<double>() );
    const double min_amplitude = amplitudes[requested_max - 1];

    size_t num_kept = 0;
    json rois = json::array();
    for( json &roi : result["rois"] )
    {
      json peaks = json::array();
      for( json &peak : roi["peaks"] )
      {
        if( (num_kept < requested_max) && (amplitude( peak ) >= min_amplitude) )
        {
          num_kept += 1;
          peaks.push_back( std::move(peak) );
        }
      }

      if( !peaks.empty() )
      {
        roi["peaks"] = std::move( peaks );
        rois.push_back( std::move(roi) );
      }
    }//for( json &roi : result["rois"] )

    result["rois"] = std::move( rois );
    result["smallerPeaksNotShown"] = amplitudes.size() - num_kept;
    return result;
  };//limit_peaks lambda

  if( (filter == "all") || (filter == "elevated_above_background") )
  {
    json legacy = json::object();
    legacy["specType"] = spec_type;
    if( filter == "elevated_above_background" )
      legacy["NonBackgroundPeaksOnly"] = true;
    if( has_lower )
      legacy["lowerEnergy"] = params[lower_key];
    if( has_upper )
      legacy["upperEnergy"] = params[upper_key];

    return limit_peaks( executePeakDetection( legacy, interspec ) );
  }//if( "all" or "elevated_above_background" )

  if( filter == "analysis" )
  {
    json legacy = json::object();
    legacy["specType"] = spec_type;
    if( has_lower )
      legacy["lowerEnergy"] = params[lower_key];
    if( has_upper )
      legacy["upperEnergy"] = params[upper_key];

    return limit_peaks( executeGetUserPeaks( legacy, interspec ) );
  }//if( "analysis" )

  if( filter == "unidentified" )
  {
    if( !SpecUtils::iequals_ascii(spec_type, "Foreground") )
      throw std::runtime_error( "The 'unidentified' filter only supports the Foreground spectrum." );

    const bool has_bounds = (has_lower || has_upper);

    json legacy = json::object();
    // With energy bounds we must fetch a broad, amplitude-sorted set and filter to the
    //  window *before* truncating - otherwise truncating to maxResults across the whole
    //  spectrum can drop in-window peaks.  Without bounds, let the inner executor truncate.
    legacy["max_results"] = has_bounds ? static_cast<size_t>( std::numeric_limits<int>::max() ) : requested_max;

    json result = executeGetUnidentifiedDetectedPeaks( legacy, interspec );

    // The legacy executor has no energy bounds - apply them here, then truncate.
    if( has_bounds && result.contains("peaks") && result["peaks"].is_array() )
    {
      const double lower = has_lower ? get_number( params, lower_key ) : -std::numeric_limits<double>::infinity();
      const double upper = has_upper ? get_number( params, upper_key ) : std::numeric_limits<double>::infinity();

      json filtered = json::array();
      size_t num_not_shown = 0;
      for( const json &peak : result["peaks"] )  // already sorted by amplitude, largest first
      {
        if( !peak.is_object() || !peak.contains("energy") )
          continue;
        const double energy = peak["energy"].get<double>();
        if( (energy >= lower) && (energy <= upper) )
        {
          if( filtered.size() < requested_max )
            filtered.push_back( peak );
          else
            num_not_shown += 1;
        }
      }
      result["peaks"] = std::move(filtered);
      if( num_not_shown )
        result["smallerPeaksNotShown"] = num_not_shown;
    }//if( energy bounds requested )

    return result;
  }//if( "unidentified" )

  throw std::runtime_error( "Invalid 'filter' value '" + filter + "' - must be one of"
                            " 'all', 'analysis', 'unidentified', or 'elevated_above_background'." );
}//executeGetPeaks(...)


nlohmann::json ToolRegistry::executePeakFit(const nlohmann::json& params, InterSpec* interspec)
{
  if( !interspec )
    throw std::runtime_error("No InterSpec session available.");
  
  // Parse parameters into DetectedPeaksOptions
  AnalystChecks::FitPeakOptions options;
  from_json(params, options);
  
  UndoRedoManager::PeakModelChange undo_sentry;
  
  // Call the AnalystChecks function to perform the actual peak detection
  const AnalystChecks::FitPeakStatus result = AnalystChecks::fit_user_peak( options, interspec );
  
  shared_ptr<const SpecUtils::Measurement> meas;
  if( interspec )
    meas = interspec->displayedHistogram( options.specType );
  
  // Convert the result to JSON and return
  json result_json;
  to_json( result_json, result, meas );
  warn_if_other_peak( result_json, result, options );

  return result_json;
}//nlohmann::json ToolRegistry::executePeakFit(const nlohmann::json& params, InterSpec* interspec)

  
nlohmann::json ToolRegistry::executeGetUserPeaks(const nlohmann::json& params, InterSpec* interspec)
{
  if( !interspec )
    throw std::runtime_error("No InterSpec session available.");
  
  // Parse parameters into DetectedPeaksOptions
  AnalystChecks::GetUserPeakOptions options;
  from_json(params, options);
  
  // Call the AnalystChecks function to actually get the peaks
  const AnalystChecks::GetUserPeakStatus result = AnalystChecks::get_user_peaks( options, interspec);
  
  shared_ptr<const SpecUtils::Measurement> meas;
  if( interspec )
    meas = interspec->displayedHistogram( options.specType );
  
  // Convert the result to JSON and return
  json result_json;
  to_json( result_json, result, meas );
  
  return result_json;
}//nlohmann::json executeGetUserPeaks(const nlohmann::json& params, InterSpec* interspec)


nlohmann::json ToolRegistry::executeGetIdentifiedSources( const nlohmann::json &params, InterSpec *interspec )
{
  if( !interspec )
    throw std::runtime_error( "No InterSpec session available." );

  // Parse spectrum type parameter
  const SpecUtils::SpectrumType specType = parse_spectrum_type( params );

  // Call the AnalystChecks function to get the sources
  const std::vector<std::string> sources = AnalystChecks::get_identified_sources( specType, interspec );

  // Convert the result to JSON and return
  json result_json;
  to_json( result_json, sources );

  return result_json;
}//nlohmann::json ToolRegistry::executeGetIdentifiedSources(const nlohmann::json& params, InterSpec* interspec)


nlohmann::json ToolRegistry::executeGetUnidentifiedDetectedPeaks( const nlohmann::json &params, InterSpec *interspec )
{
  if( !interspec )
    throw std::runtime_error("No InterSpec session available.");

  size_t max_results = sm_default_max_unidentified_peaks;
  if( LlmTools::is_given( params, "max_results" ) )
  {
    const int max_val = get_count( params, "max_results", static_cast<int>(sm_default_max_unidentified_peaks) );
    if( max_val < 1 )
      throw std::runtime_error("max_results must be at least 1");
    max_results = static_cast<size_t>( max_val );
  }

  // Parse verbose parameter (default: false)
  const bool verbose = get_boolean( params, "verbose", false );

  shared_ptr<const SpecUtils::Measurement> meas = interspec->displayedHistogram(SpecUtils::SpectrumType::Foreground);
  shared_ptr<const SpecUtils::Measurement> background = interspec->displayedHistogram(SpecUtils::SpectrumType::Background);

  AnalystChecks::DetectedPeaksOptions options;
  options.specType = SpecUtils::SpectrumType::Foreground;
  options.nonBackgroundPeaksOnly = !!background;
  AnalystChecks::DetectedPeakStatus result = AnalystChecks::detected_peaks(options, interspec);

  vector<shared_ptr<const PeakDef>> unidentified_peaks;
  for( const shared_ptr<const PeakDef> &peak : result.peaks )
  {
    if( !verbose && !peak->gausPeak() )
      continue;  //`peak_to_simplified_json` is only for Gaussian peaks

    if( !peak->hasSourceGammaAssigned()
       && (peak->userLabel().empty() || SpecUtils::icontains(peak->userLabel(), "unknown") ) )
    {
      unidentified_peaks.push_back( peak );
    }
  }//for( const shared_ptr<const PeakDef> &peak : result.peaks )

  // Sort peaks by amplitude (largest first)
  std::sort( unidentified_peaks.begin(), unidentified_peaks.end(),
    []( const shared_ptr<const PeakDef> &lhs, const shared_ptr<const PeakDef> &rhs ) -> bool {
      return lhs->peakArea() > rhs->peakArea();
    }
  );

  // Apply max_results limit
  const size_t num_not_shown = (unidentified_peaks.size() > max_results) ? (unidentified_peaks.size() - max_results) : 0;
  if( num_not_shown )
    unidentified_peaks.resize( max_results );

  result.peaks = unidentified_peaks;

  json result_json;

  if( verbose )
  {
    // Verbose mode: return full peak description with all aspects
    to_json( result_json, result, meas );
  }
  else
  {
    // Non-verbose mode: return simplified JSON with only essential fields
    json peaks_array = json::array();
    for( const shared_ptr<const PeakDef> &peak : unidentified_peaks )
    {
      json peak_json = peak_to_simplified_json( peak, meas, false );
      if( !peak_json.empty() )
        peaks_array.push_back( peak_json );
    }
    result_json["peaks"] = peaks_array;
  }

  // Add elevation metrics if background is available and peaks passed the elevation filter
  if( background && options.nonBackgroundPeaksOnly )
  {
    // Get background peaks
    shared_ptr<SpecMeas> background_meas = interspec->measurment(SpecUtils::SpectrumType::Background);
    if( background_meas )
    {
      const set<int> bg_sample_nums = interspec->displayedSamples(SpecUtils::SpectrumType::Background);
      shared_ptr<const deque<shared_ptr<const PeakDef>>> bg_peaks = background_meas->automatedSearchPeaks(bg_sample_nums);
      
      if( bg_peaks && !bg_peaks->empty() )
      {
        const double fg_live_time = (meas && (meas->live_time() > 0.0f)) ? meas->live_time() : 1.0f;
        const double bg_live_time = (background->live_time() > 0.0f) ? background->live_time() : 1.0f;
        
        // Lambda to find matching background peak and calculate elevation metrics
        auto calculate_elevation = [&]( const shared_ptr<const PeakDef> &fg_peak ) 
          -> std::optional<std::pair<double, double>>
        {
          if( !fg_peak )
            return std::nullopt;
          
          // Find the closest matching background peak, as detected_peaks(...) in AnalystChecks.cpp does
          const shared_ptr<const PeakDef> closest_bg_peak
                                      = AnalystChecks::elevation_test_background_peak( *fg_peak, *bg_peaks );
          if( !closest_bg_peak )
            return std::nullopt;
          
          // Calculate CPS for both peaks
          const double fg_cps = fg_peak->peakArea() / fg_live_time;
          const double bg_cps = closest_bg_peak->peakArea() / bg_live_time;
          
          if( bg_cps <= 0.0 )
            return std::nullopt;
          
          // Calculate percent elevation: ((fg_cps / bg_cps) - 1.0) * 100.0
          const double percent_elevation = ((fg_cps / bg_cps) - 1.0) * 100.0;
          
          // Calculate sigma elevation if uncertainties are available; with the uncertainties
          //  detected_peaks(...) judges elevation by (its ROI context is the reported peaks).
          double sigma_elevation = 0.0;
          const double fg_amp_uncert = AnalystChecks::elevation_test_uncert( *fg_peak, result.peaks, meas );
          const vector<shared_ptr<const PeakDef>> bg_peak_vec( bg_peaks->begin(), bg_peaks->end() );
          const double bg_amp_uncert = AnalystChecks::elevation_test_uncert( *closest_bg_peak, bg_peak_vec, background );
          
          if( (fg_amp_uncert > 0.0) && (bg_amp_uncert > 0.0) )
          {
            const double fg_cps_uncert = fg_amp_uncert / fg_live_time;
            const double bg_cps_uncert = bg_amp_uncert / bg_live_time;
            const double combined_uncert = sqrt(fg_cps_uncert*fg_cps_uncert + bg_cps_uncert*bg_cps_uncert);
            
            if( combined_uncert > 0.0 )
              sigma_elevation = (fg_cps - bg_cps) / combined_uncert;
          }
          
          return std::make_pair(percent_elevation, sigma_elevation);
        };//calculate_elevation lambda
        
        if( verbose )
        {
          // Verbose mode: navigate ROI structure
          assert( result_json.contains("rois") && result_json["rois"].is_array() );
          
          if( result_json.contains("rois") && result_json["rois"].is_array() )
          {
            json &rois_array = result_json["rois"];
            
            for( json &roi : rois_array )
            {
              assert( roi.is_object() && roi.contains("peaks") && roi["peaks"].is_array() );
              
              if( !roi.is_object() || !roi.contains("peaks") || !roi["peaks"].is_array() )
                continue;
              
              json &peaks_in_roi = roi["peaks"];
              
              for( json &peak_json : peaks_in_roi )
              {
                assert( peak_json.is_object() );
                if( !peak_json.is_object() || !peak_json.contains("energy") )  //region peaks do not have an energy
                  continue;
                
                const double peak_energy = get_number( peak_json, "energy" );

                // Find matching peak in unidentified_peaks by energy
                for( const shared_ptr<const PeakDef> &fg_peak : unidentified_peaks )
                {
                  if( !fg_peak || (fabs(fg_peak->mean() - peak_energy) > 0.01) )
                    continue;
                  
                  const std::optional<std::pair<double, double>> elevation = calculate_elevation(fg_peak);
                  
                  if( elevation )
                  {
                    peak_json["elevatedOverBackgroundPeakPercent"] = rount_to_hundredth(elevation->first);
                    
                    if( elevation->second > 0.0 )
                      peak_json["elevatedOverBackgroundPeakNumSigma"] = rount_to_hundredth(elevation->second);
                  }
                  
                  break;
                }//for( const shared_ptr<const PeakDef> &fg_peak : unidentified_peaks )
              }//for( json &peak_json : peaks_in_roi )
            }//for( json &roi : rois_array )
          }//if( result_json.contains("rois") && result_json["rois"].is_array() )
        }else
        {
          // Non-verbose mode: direct peaks array
          assert( result_json.contains("peaks") && result_json["peaks"].is_array() );
          
          if( result_json.contains("peaks") && result_json["peaks"].is_array() )
          {
            json &peaks_array = result_json["peaks"];
            
            // The peaks in the JSON correspond 1-to-1 with unidentified_peaks
            assert( peaks_array.size() <= unidentified_peaks.size() );
            
            for( size_t i = 0; i < peaks_array.size() && i < unidentified_peaks.size(); ++i )
            {
              json &peak_json = peaks_array[i];
              assert( peak_json.is_object() );
              if( !peak_json.is_object() )
                continue;
              
              const std::optional<std::pair<double, double>> elevation = calculate_elevation(unidentified_peaks[i]);
              
              if( elevation )
              {
                peak_json["elevatedOverBackgroundPeakPercent"] = rount_to_hundredth(elevation->first);
                
                if( elevation->second > 0.0 )
                  peak_json["elevatedOverBackgroundPeakNumSigma"] = rount_to_hundredth(elevation->second);
              }
            }//for( size_t i = 0; i < peaks_array.size() && i < unidentified_peaks.size(); ++i )
          }//if( result_json.contains("peaks") && result_json["peaks"].is_array() )
        }//if( verbose ) / else
      }//if( bg_peaks && !bg_peaks->empty() )
    }//if( background_meas )
  }//if( background && options.nonBackgroundPeaksOnly )

  if( num_not_shown )
    result_json["smallerPeaksNotShown"] = num_not_shown;

  return result_json;
}//nlohmann::json ToolRegistry::executeGetUnidentifiedDetectedPeaks( const nlohmann::json &params, InterSpec *interspec )
  

nlohmann::json ToolRegistry::executeEditAnalysisPeak( const nlohmann::json &params, InterSpec *interspec )
{
  if( !interspec )
    throw std::runtime_error( "No InterSpec session available." );

  // Parse parameters
  AnalystChecks::EditAnalysisPeakOptions options;
  from_json( params, options );

  UndoRedoManager::PeakModelChange undo_sentry;

  // Execute the edit operation
  const AnalystChecks::EditAnalysisPeakStatus result = AnalystChecks::edit_analysis_peak( options, interspec );

  // Get the spectrum for JSON conversion
  shared_ptr<const SpecUtils::Measurement> meas;
  if( interspec )
    meas = interspec->displayedHistogram( options.specType );

  // Convert the result to JSON and return
  json result_json;
  to_json( result_json, result, meas );


  return result_json;
}//nlohmann::json ToolRegistry::executeEditAnalysisPeak( const nlohmann::json &params, InterSpec *interspec )


nlohmann::json ToolRegistry::executeComptonPeakCheck( const nlohmann::json &params, InterSpec *interspec )
{
  if( !interspec )
    throw std::runtime_error("No InterSpec session available.");

  AnalystChecks::ComptonPeakCheckOptions options;
  from_json( params, options );

  const AnalystChecks::ComptonPeakCheckStatus result = AnalystChecks::compton_peak_check( options, interspec );

  json result_json;
  to_json( result_json, result );

  return result_json;
}//nlohmann::json ToolRegistry::executeComptonPeakCheck( const nlohmann::json &params, InterSpec *interspec )


nlohmann::json ToolRegistry::executeEscapePeakCheck( const nlohmann::json &params, InterSpec *interspec )
{
  if( !interspec )
    throw std::runtime_error("No InterSpec session available.");

  // Parse parameters
  AnalystChecks::EscapePeakCheckOptions options;
  from_json( params, options );

  // Execute the escape peak check
  const AnalystChecks::EscapePeakCheckStatus result = AnalystChecks::escape_peak_check( options, interspec );

  // Convert the result to JSON and return
  json result_json;
  to_json( result_json, result );

  return result_json;
}//nlohmann::json ToolRegistry::executeEscapePeakCheck( const nlohmann::json &params, InterSpec *interspec )


nlohmann::json ToolRegistry::executeSumPeakCheck( const nlohmann::json &params, InterSpec *interspec )
{
  if( !interspec )
    throw std::runtime_error("No InterSpec session available.");

  // Parse parameters
  AnalystChecks::SumPeakCheckOptions options;
  from_json( params, options );

  // Execute the sum peak check
  const AnalystChecks::SumPeakCheckStatus result = AnalystChecks::sum_peak_check( options, interspec );

  // Convert the result to JSON and return
  json result_json;
  to_json( result_json, result );

  return result_json;
}//nlohmann::json ToolRegistry::executeSumPeakCheck( const nlohmann::json &params, InterSpec *interspec )


nlohmann::json ToolRegistry::executeBetaContinuumCheck( const nlohmann::json &params, InterSpec *interspec )
{
  if( !interspec )
    throw std::runtime_error("No InterSpec session available.");

  AnalystChecks::BetaContinuumCheckOptions options;
  from_json( params, options );

  const AnalystChecks::BetaContinuumCheckStatus result = AnalystChecks::beta_continuum_check( options, interspec );

  json result_json;
  to_json( result_json, result );

  return result_json;
}//nlohmann::json ToolRegistry::executeBetaContinuumCheck( const nlohmann::json &params, InterSpec *interspec )


json ToolRegistry::executeGetSpectrumInfo( const json &params, InterSpec *interspec )
{
  if( !interspec )
    throw std::runtime_error( "No InterSpec session available" );

  // Default specType to "Foreground" when not provided
  const string spec_type_key = find_case_insensitive_key( "specType", params );
  string specTypeStr = "Foreground";
  if( params.contains( spec_type_key ) && params[spec_type_key].is_string()
     && !params[spec_type_key].get<string>().empty() )
  {
    specTypeStr = params[spec_type_key].get<string>();
  }

  SpecUtils::SpectrumType specType;
  if( specTypeStr == "Foreground" )
    specType = SpecUtils::SpectrumType::Foreground;
  else if( specTypeStr == "Background" )
    specType = SpecUtils::SpectrumType::Background;
  else if( specTypeStr == "Secondary" )
    specType = SpecUtils::SpectrumType::SecondForeground;
  else
    throw std::runtime_error( "Invalid spectrum type: " + specTypeStr );

  shared_ptr<SpecMeas> meas = interspec->measurment( specType );
  if( !meas )
    throw std::runtime_error( "No measurement loaded for " + specTypeStr + " spectrum" );

  const set<int> &displayedSamples = interspec->displayedSamples( specType );

  shared_ptr<const SpecUtils::Measurement> spectrum = interspec->displayedHistogram( specType );
  if( !spectrum )
    throw std::runtime_error( "No spectrum displayed for " + specTypeStr + " spectrum" );

  json result;
  result["specType"] = specTypeStr;
  result["detectorName"] = spectrum->detector_name();
  result["fileName"] = meas->filename();
  if( spectrum->live_time() > 0 )
    result["liveTime"] = spectrum->live_time();
  else
    result["liveTime"] = "N/A";

  if( spectrum->real_time() > 0.0 )
    result["realTime"] = spectrum->real_time();
  else
    result["realTime"] = "N/A";

  if( (spectrum->live_time() > 0.0) && (spectrum->real_time() > 0.0) )
    result["deadTimeFraction"] = (spectrum->real_time() - spectrum->live_time()) / spectrum->real_time();
  else
    result["deadTimeFraction"] = "N/A";

  result["startTime"] = SpecUtils::to_iso_string( spectrum->start_time() );
  result["numChannels"] = spectrum->num_gamma_channels();
  if( displayedSamples.size() > 20 )  // e.g., "1-196", rather than listing every sample
    result["displayedSamples"] = SpecUtils::sequencesToBriefString( displayedSamples );
  else
    result["displayedSamples"] = displayedSamples;
  result["includesNeutron"] = spectrum->contained_neutron();
  if( spectrum->contained_neutron() )
  {
    result["neutronCounts"] = spectrum->neutron_counts_sum();
    result["neutronLiveTime"] = spectrum->neutron_live_time();
    if( spectrum->neutron_live_time() > 0.0f )
    {
      result["neutronCPS"] = LlmTools::compact_rate( spectrum->neutron_counts_sum() / spectrum->neutron_live_time() );
      result["neutronCPS_uncertainty"] = LlmTools::compact_rate( sqrt( std::max( 2.0, spectrum->neutron_counts_sum() ) )
                                                                 / spectrum->neutron_live_time() );
    }
  }

  // Compute neutron CPS excess relative to background, when available
  if( spectrum->contained_neutron()
     && (spectrum->neutron_live_time() > 0.0f)
     && (specType == SpecUtils::SpectrumType::Foreground) )
  {
    const std::shared_ptr<const SpecUtils::Measurement> bg_spectrum
      = interspec->displayedHistogram( SpecUtils::SpectrumType::Background );

    if( bg_spectrum && bg_spectrum->contained_neutron()
       && (bg_spectrum->neutron_live_time() > 0.0f) )
    {
      const double fg_cps = spectrum->neutron_counts_sum() / spectrum->neutron_live_time();
      const double bg_cps = bg_spectrum->neutron_counts_sum() / bg_spectrum->neutron_live_time();

      // Uncertainty on CPS difference: sqrt( sigma_fg^2 + sigma_bg^2 )
      //  where sigma = sqrt( max(2, counts) ) / live_time
      const double fg_var = std::max( 2.0, spectrum->neutron_counts_sum() )
                            / (spectrum->neutron_live_time() * spectrum->neutron_live_time());
      const double bg_var = std::max( 2.0, bg_spectrum->neutron_counts_sum() )
                            / (bg_spectrum->neutron_live_time() * bg_spectrum->neutron_live_time());
      const double combined_sigma = std::sqrt( fg_var + bg_var );

      if( combined_sigma > 0.0 )
      {
        const double excess_sigma = (fg_cps - bg_cps) / combined_sigma;
        result["neutronCPS_excess_sigma"] = excess_sigma;
        result["backgroundNeutronCPS"] = LlmTools::compact_rate( bg_cps );
      }

      // With few counts the Gaussian sigma above misstates significance, so also give an exact
      //  one-sided p-value, and its equivalent Gaussian sigma, that accounts for the background's own
      //  counting uncertainty: if the two rates are equal, then of the N = n_fg + n_bg counts, the
      //  number in the foreground is Binomial(N, p), with p = t_fg / (t_fg + t_bg); so
      //  P(X >= n_fg) = I_p(n_fg, n_bg + 1), the regularized incomplete beta function.  This also
      //  works for a background with no counts, and approaches the known-background Poisson
      //  p-value when the background is much longer than the foreground.
      const double n_fg = std::floor( spectrum->neutron_counts_sum() + 0.5 );
      const double n_bg = std::floor( bg_spectrum->neutron_counts_sum() + 0.5 );
      const double t_fg = spectrum->neutron_live_time(), t_bg = bg_spectrum->neutron_live_time();
      if( (n_fg >= 1.0) && (n_bg >= 0.0) )
      {
        try
        {
          const double p_fg = t_fg / (t_fg + t_bg);
          const double p_value = boost::math::ibeta( n_fg, n_bg + 1.0, p_fg );
          result["neutronExpectedCountsFromBackground"] = LlmTools::compact_rate( bg_cps * t_fg );
          result["neutronExcessPValue"] = p_value;
          if( (p_value > 0.0) && (p_value < 0.5) )
          {
            result["neutronExcess_sigma_exact"] = std::sqrt( 2.0 ) * boost::math::erfc_inv( 2.0 * p_value );
          }else if( p_value <= 0.0 )
          {
            // The p-value underflowed: the excess is at least ~37 sigma; keep the field a number.
            result["neutronExcess_sigma_exact"] = 37.0;
            result["neutronExcess_sigma_exact_isLowerLimit"] = true;
          }else
          {
            result["neutronExcess_sigma_exact"] = 0.0;
          }
        }catch( std::exception & )
        {
          // Not given if it can not be computed; the Gaussian sigma above still is.
        }
      }//if( (n_fg >= 1.0) && (n_bg >= 0.0) )
    }//if( background has neutron data )
  }//if( foreground has neutron data )

  if( !spectrum->title().empty() )
    result["title"] = spectrum->title();
  if( meas->detector_type() != SpecUtils::DetectorType::Unknown )
    result["detectorType"] = SpecUtils::detectorTypeToString( meas->detector_type() );
  if( !meas->manufacturer().empty() )
    result["detectorManufacturer"] = meas->manufacturer();
  if( !meas->instrument_model().empty() )
    result["detectorModel"] = meas->instrument_model();
  if( !meas->instrument_id().empty() )
    result["detectorSerialNumber"] = meas->instrument_id();
  const json stand_in_drf = stand_in_drf_json( interspec, specType );
  if( !stand_in_drf.is_null() )
    result["standInDrf"] = stand_in_drf;
  if( spectrum->has_gps_info() )
  {
    result["gpsLatitude"] = spectrum->latitude();
    result["gpsLongitude"] = spectrum->longitude();
  }

  result["minimumGammaEnergy"] = spectrum->gamma_energy_min();
  result["maximumGammaEnergy"] = spectrum->gamma_energy_max();

  // Energy calibration actually in use, so a client can tell an uncalibrated file (SpecUtils
  //  assigns a default 0-3 MeV polynomial) or a stale calibration, and track its own recalibrations.
  const shared_ptr<const SpecUtils::EnergyCalibration> cal = spectrum->energy_calibration();
  if( cal )
  {
    json calJson;
    switch( cal->type() )
    {
      case SpecUtils::EnergyCalType::Polynomial:         calJson["type"] = "Polynomial";        break;
      case SpecUtils::EnergyCalType::FullRangeFraction:  calJson["type"] = "FullRangeFraction"; break;
      case SpecUtils::EnergyCalType::LowerChannelEdge:   calJson["type"] = "LowerChannelEdge";  break;
      case SpecUtils::EnergyCalType::UnspecifiedUsingDefaultPolynomial:
        calJson["type"] = "Polynomial";
        // Set by SpecUtils when no calibration in the file could be used for this spectrum; the
        //  default it assumes varies by format (e.g., 0-3000 keV, or 3 keV/channel).
        calJson["warning"] = "No energy calibration from the file could be used for this spectrum, so a"
                             " default was assumed (the coefficients given) - calibrate on known peaks"
                             " before identifying peaks.";
        break;
      case SpecUtils::EnergyCalType::InvalidEquationType: calJson["type"] = "Invalid"; break;
    }//switch( cal->type() )

    if( (cal->type() == SpecUtils::EnergyCalType::Polynomial)
       || (cal->type() == SpecUtils::EnergyCalType::FullRangeFraction)
       || (cal->type() == SpecUtils::EnergyCalType::UnspecifiedUsingDefaultPolynomial) )
    {
      calJson["coefficients"] = cal->coefficients();
      if( !cal->deviation_pairs().empty() )
        calJson["numDeviationPairs"] = cal->deviation_pairs().size();
    }
    result["energyCalibration"] = calJson;
  }//if( cal )

  // Dose and exposure rates the instrument recorded with the displayed samples (averaged over
  //  samples, taking the largest value among a sample's detectors, as instruments usually give one value).
  {
    double dose_sum = 0.0, dose_max = -1.0, exposure_sum = 0.0, exposure_max = -1.0;
    size_t num_dose = 0, num_exposure = 0;
    for( const int sample : displayedSamples )
    {
      float sample_dose = -1.0f, sample_exposure = -1.0f;
      for( const shared_ptr<const SpecUtils::Measurement> &m : meas->sample_measurements( sample ) )
      {
        if( m )
        {
          sample_dose = std::max( sample_dose, m->dose_rate() );
          sample_exposure = std::max( sample_exposure, m->exposure_rate() );
        }
      }//for( measurements in sample )

      if( sample_dose >= 0.0f )
      {
        dose_sum += sample_dose;
        dose_max = std::max( dose_max, static_cast<double>(sample_dose) );
        num_dose += 1;
      }
      if( sample_exposure >= 0.0f )
      {
        exposure_sum += sample_exposure;
        exposure_max = std::max( exposure_max, static_cast<double>(sample_exposure) );
        num_exposure += 1;
      }
    }//for( const int sample : displayedSamples )

    if( num_dose )
    {
      result["instrumentDoseRate_uSv_per_h"] = LlmTools::compact_rate( dose_sum / num_dose );
      if( num_dose > 1 )
        result["instrumentDoseRateMax_uSv_per_h"] = LlmTools::compact_rate( dose_max );
    }
    if( num_exposure )
    {
      result["instrumentExposureRate_mR_per_h"] = LlmTools::compact_rate( exposure_sum / num_exposure );
      if( num_exposure > 1 )
        result["instrumentExposureRateMax_mR_per_h"] = LlmTools::compact_rate( exposure_max );
    }
  }

  if( spectrum->gamma_counts() && !spectrum->gamma_counts()->empty() )
    result["totalCounts"] = spectrum->gamma_count_sum();

  // Optional file-level info
  const string file_info_key = find_case_insensitive_key( "fileInfo", params );
  const bool wantFileInfo = params.contains( file_info_key ) && get_boolean( params, file_info_key );

  if( wantFileInfo )
  {
    json fileInfoJson;

    // Sample numbers in compact form
    const set<int> &allSamples = meas->sample_numbers();
    fileInfoJson["sampleNumbers"] = SpecUtils::sequencesToBriefString( allSamples );

    // Gamma and neutron detector names separately
    fileInfoJson["gammaDetectorNames"] = meas->gamma_detector_names();
    fileInfoJson["neutronDetectorNames"] = meas->neutron_detector_names();

    // File-level metadata
    if( !meas->manufacturer().empty() )
      fileInfoJson["manufacturer"] = meas->manufacturer();
    if( !meas->instrument_model().empty() )
      fileInfoJson["instrumentModel"] = meas->instrument_model();
    if( !meas->instrument_id().empty() )
      fileInfoJson["serialNumber"] = meas->instrument_id();
    if( !meas->instrument_type().empty() )
      fileInfoJson["instrumentType"] = meas->instrument_type();

    // File remarks often hold operator notes (distance, item description) or instrument settings.
    string remarks;
    for( const string &remark : meas->remarks() )
      remarks += (remarks.empty() ? "" : " | ") + remark;
    if( remarks.size() > 1500 )
    {
      SpecUtils::utf8_limit_str_size( remarks, 1500 );
      remarks += " ...";
    }
    if( !remarks.empty() )
      fileInfoJson["remarks"] = remarks;

    fileInfoJson["totalMeasurements"] = static_cast<int>( meas->num_measurements() );
    fileInfoJson["searchMode"] = meas->passthrough();

    // Per-sample details if fewer than ~12 samples
    if( allSamples.size() <= 12 )
    {
      json samplesArray = json::array();
      for( const int sampleNum : allSamples )
      {
        json sampleJson;
        sampleJson["sampleNumber"] = sampleNum;

        double maxLiveTime = 0.0, maxRealTime = 0.0;
        double gammaCPS = 0.0, neutronCPS = 0.0;
        float doseRate = -1.0f;
        bool hasNeutron = false;
        string title;
        vector<string> sampleRemarks;  // e.g., an identiFINDER's min/max dose rates and neutron counts
        SpecUtils::SourceType sourceType = SpecUtils::SourceType::Unknown;

        for( const string &detName : meas->detector_names() )
        {
          const shared_ptr<const SpecUtils::Measurement> m = meas->measurement( sampleNum, detName );
          if( !m )
            continue;

          if( title.empty() && !m->title().empty() )
            title = m->title();
          for( const string &remark : m->remarks() )
          {
            if( std::find( begin(sampleRemarks), end(sampleRemarks), remark ) == end(sampleRemarks) )
              sampleRemarks.push_back( remark );
          }
          if( sourceType == SpecUtils::SourceType::Unknown )
            sourceType = m->source_type();
          doseRate = std::max( doseRate, m->dose_rate() );
          if( m->live_time() > 0.0f )
            maxLiveTime = std::max( maxLiveTime, static_cast<double>( m->live_time() ) );
          if( m->real_time() > 0.0f )
            maxRealTime = std::max( maxRealTime, static_cast<double>( m->real_time() ) );
          if( (m->live_time() > 0.0f) && (m->gamma_count_sum() > 0.0) )
            gammaCPS += m->gamma_count_sum() / m->live_time();
          if( m->contained_neutron() )
          {
            hasNeutron = true;
            if( m->neutron_live_time() > 0.0f )
              neutronCPS += m->neutron_counts_sum() / m->neutron_live_time();
          }
        }//for( loop over detector names )

        if( !title.empty() )
          sampleJson["title"] = title;
        if( maxLiveTime > 0.0 )
          sampleJson["liveTime"] = rount_to_hundredth( maxLiveTime );
        if( maxRealTime > 0.0 )
          sampleJson["realTime"] = rount_to_hundredth( maxRealTime );
        sampleJson["gammaCPS"] = LlmTools::compact_rate( gammaCPS );
        if( hasNeutron )
          sampleJson["neutronCPS"] = LlmTools::compact_rate( neutronCPS );
        if( doseRate >= 0.0f )
          sampleJson["doseRate_uSv_per_h"] = LlmTools::compact_rate( doseRate );
        if( !sampleRemarks.empty() )
        {
          string joined;
          for( const string &remark : sampleRemarks )
            joined += (joined.empty() ? "" : " | ") + remark;
          if( joined.size() > 600 )
          {
            SpecUtils::utf8_limit_str_size( joined, 600 );
            joined += " ...";
          }
          sampleJson["remarks"] = joined;
        }
        switch( sourceType )
        {
          case SpecUtils::SourceType::IntrinsicActivity: sampleJson["sourceType"] = "IntrinsicActivity"; break;
          case SpecUtils::SourceType::Calibration:       sampleJson["sourceType"] = "Calibration";       break;
          case SpecUtils::SourceType::Background:        sampleJson["sourceType"] = "Background";        break;
          case SpecUtils::SourceType::Foreground:        sampleJson["sourceType"] = "Foreground";        break;
          case SpecUtils::SourceType::Unknown:           break;
        }//switch( sourceType )

        samplesArray.push_back( sampleJson );
      }//for( loop over sample numbers )

      fileInfoJson["perSampleDetails"] = samplesArray;
    }//if( allSamples.size() <= 12 )

    result["fileInfo"] = fileInfoJson;
  }//if( wantFileInfo )

  return result;
}//json ToolRegistry::executeGetSpectrumInfo(const json& params, InterSpec* interspec)
  
nlohmann::json ToolRegistry::executeGetCharacteristicGammasForSource( const nlohmann::json& params )
{
  const string source = params.at( find_case_insensitive_key("source", params) ).get<string>();
  json result;
  result["source"] = source;
  result["characteristicGammas"] = AnalystChecks::get_characteristic_gammas( source );
  return result;
}

nlohmann::json ToolRegistry::executeGetLoadedSpectra( const nlohmann::json& params, InterSpec* interspec )
{
  if( !interspec )
    throw std::runtime_error("No InterSpec session available.");
  
  vector<string> loadedSpectra;
  if( interspec->displayedHistogram( SpecUtils::SpectrumType::Foreground ) )
    loadedSpectra.push_back("Foreground");
  if( interspec->displayedHistogram( SpecUtils::SpectrumType::Background ) )
    loadedSpectra.push_back("Background");
  if( interspec->displayedHistogram( SpecUtils::SpectrumType::SecondForeground ) )
    loadedSpectra.push_back("Secondary");
  
  nlohmann::json result;
  result["loaded_spectra"] = json(loadedSpectra);

  return result;
}


namespace
{
  const char *spec_type_label( const SpecUtils::SpectrumType type )
  {
    switch( type )
    {
      case SpecUtils::SpectrumType::Foreground:       return "Foreground";
      case SpecUtils::SpectrumType::Background:       return "Background";
      case SpecUtils::SpectrumType::SecondForeground: return "Secondary";
    }
    return "";
  }//spec_type_label(...)


  const char *source_type_label( const SpecUtils::SourceType type )
  {
    switch( type )
    {
      case SpecUtils::SourceType::IntrinsicActivity: return "IntrinsicActivity";
      case SpecUtils::SourceType::Calibration:       return "Calibration";
      case SpecUtils::SourceType::Background:        return "Background";
      case SpecUtils::SourceType::Foreground:        return "Foreground";
      case SpecUtils::SourceType::Unknown:           return "Unknown";
    }
    return "Unknown";
  }//source_type_label(...)


  /** Samples grouped by their source type (as the "Spectrum Files" tab gives it: that of the samples
   last record), in the order Foreground, Background, Unknown, IntrinsicActivity, Calibration.
   */
  vector<pair<string,set<int>>> samples_by_source_type( const SpecMeas &meas, const set<int> &samples )
  {
    const SpecUtils::SourceType order[] = { SpecUtils::SourceType::Foreground, SpecUtils::SourceType::Background,
      SpecUtils::SourceType::Unknown, SpecUtils::SourceType::IntrinsicActivity, SpecUtils::SourceType::Calibration };

    map<SpecUtils::SourceType,set<int>> by_type;
    for( const int sample : samples )
    {
      const vector<shared_ptr<const SpecUtils::Measurement>> records = meas.sample_measurements( sample );
      by_type[records.empty() ? SpecUtils::SourceType::Unknown : records.back()->source_type()].insert( sample );
    }

    vector<pair<string,set<int>>> answer;
    for( const SpecUtils::SourceType type : order )
    {
      if( by_type.count( type ) )
        answer.emplace_back( source_type_label( type ), by_type[type] );
    }
    return answer;
  }//samples_by_source_type(...)


  /** E.g., {"Foreground": {"samples": "2-10", "count": 9}, "Background": {"samples": "1", "count": 1}}. */
  json samples_by_source_type_json( const vector<pair<string,set<int>>> &by_type )
  {
    json answer = json::object();
    for( const pair<string,set<int>> &type_samples : by_type )
      answer[type_samples.first] = json{ {"samples", SpecUtils::sequencesToBriefString( type_samples.second )},
                                         {"count", type_samples.second.size()} };
    return answer;
  }//samples_by_source_type_json(...)


  /** E.g., "sample 5 (Foreground)", or "samples 2-10 (Foreground) and 1 (Background)". */
  string describe_samples( const vector<pair<string,set<int>>> &by_type )
  {
    size_t nsamples = 0;
    for( const pair<string,set<int>> &type_samples : by_type )
      nsamples += type_samples.second.size();

    string answer = (nsamples == 1) ? "sample " : "samples ";
    for( size_t i = 0; i < by_type.size(); ++i )
    {
      if( i )
        answer += (i + 1 == by_type.size()) ? " and " : ", ";
      const string &type = by_type[i].first;
      answer += SpecUtils::sequencesToBriefString( by_type[i].second )
                + " (" + ((type == "Unknown") ? string("source type not given") : type) + ")";
    }
    return answer;
  }//describe_samples(...)


  /** E.g., "Aa1", "Aa1 and Aa2", or "Aa1, Aa2 and Ba1". */
  string join_names( const vector<string> &names )
  {
    string answer;
    for( size_t i = 0; i < names.size(); ++i )
    {
      if( i )
        answer += (i + 1 == names.size()) ? " and " : ", ";
      answer += names[i].empty() ? string("(unnamed)") : names[i];
    }
    return answer;
  }//join_names(...)


  /** Plain text of a GUI notice, which may be XHTML. */
  string notice_to_text( string msg )
  {
    // Tags become spaces, and a line break ends a sentence.
    string text, tag;
    bool in_tag = false;
    for( const char c : msg )
    {
      if( c == '<' )
      {
        in_tag = true;
        tag.clear();
      }else if( c == '>' )
      {
        in_tag = false;
        const size_t last = text.find_last_not_of( " \t\n" );
        const bool line_break = SpecUtils::istarts_with( tag, "br" ) || SpecUtils::istarts_with( tag, "p" )
                                || SpecUtils::istarts_with( tag, "/p" ) || SpecUtils::istarts_with( tag, "div" );
        if( line_break && (last != string::npos) && (string( ".!?:;" ).find( text[last] ) == string::npos) )
          text.insert( last + 1, "." );
        text += ' ';
      }else if( in_tag )
        tag += c;
      else
        text += c;
    }//for( const char c : msg )

    const pair<const char *,const char *> entities[] = { {"&nbsp;", " "}, {"&lt;", "<"}, {"&gt;", ">"},
      {"&quot;", "\""}, {"&#39;", "'"}, {"&apos;", "'"}, {"&amp;", "&"} };
    for( const pair<const char *,const char *> &entity : entities )
      SpecUtils::ireplace_all( text, entity.first, entity.second );

    // Collapse whitespace, and the space a tag left before punctuation.
    string answer;
    for( const char c : text )
    {
      const bool space = std::isspace( static_cast<unsigned char>(c) );
      if( space && (answer.empty() || (answer.back() == ' ')) )
        continue;
      if( !space && answer.size() && (answer.back() == ' ') && ((c == '.') || (c == ',')) )
        answer.pop_back();
      answer += (space ? ' ' : c);
    }
    SpecUtils::trim( answer );
    return answer;
  }//notice_to_text(...)


  /** What is displayed for one spectrum type; compared before and after a load. */
  struct DisplayedState
  {
    shared_ptr<SpecMeas> meas;
    set<int> samples;
    vector<string> detectors;

    bool operator==( const DisplayedState &rhs ) const
    {
      return (meas == rhs.meas) && (samples == rhs.samples) && (detectors == rhs.detectors);
    }
  };//struct DisplayedState


  DisplayedState displayed_state( InterSpec *interspec, const SpecUtils::SpectrumType type )
  {
    DisplayedState state;
    state.meas = interspec->measurment( type );
    if( state.meas )
    {
      state.samples = interspec->displayedSamples( type );
      state.detectors = interspec->detectorsToDisplay( type );
    }
    return state;
  }//displayed_state(...)


  /** The `detectors` of `state` that are gamma (or, if `gamma` is false, neutron) detectors. */
  vector<string> displayed_detectors( const DisplayedState &state, const bool gamma )
  {
    vector<string> answer;
    if( !state.meas )
      return answer;

    const vector<string> &kind = gamma ? state.meas->gamma_detector_names() : state.meas->neutron_detector_names();
    for( const string &name : state.detectors )
    {
      if( std::find( begin(kind), end(kind), name ) != end(kind) )
        answer.push_back( name );
    }
    return answer;
  }//displayed_detectors(...)


  /** How long the displayed samples took to measure: each sample's real time (the longest of its
   records), summed over samples - unlike a summed spectrum's live and real times, which are also
   summed over its detectors.
   */
  double measurement_duration( const DisplayedState &state )
  {
    double duration = 0.0;
    if( !state.meas )
      return duration;

    for( const int sample : state.samples )
    {
      float sample_real_time = 0.0f;
      for( const shared_ptr<const SpecUtils::Measurement> &m : state.meas->sample_measurements( sample ) )
      {
        if( m && (m->num_gamma_channels() > 0) )
          sample_real_time = std::max( sample_real_time, m->real_time() );
      }
      duration += sample_real_time;
    }

    return duration;
  }//measurement_duration(...)


  json displayed_state_json( InterSpec *interspec, const SpecUtils::SpectrumType type,
                             const DisplayedState &state, const DisplayedState &before,
                             const shared_ptr<const SpecMeas> &loaded )
  {
    if( !state.meas )
      return json{ {"loaded", false}, {"changed", (before.meas != nullptr)} };

    json answer;
    answer["loaded"] = true;
    answer["changed"] = !(state == before);
    answer["fileName"] = state.meas->filename();
    if( loaded && (state.meas == loaded) )
      answer["fileJustLoaded"] = true;
    answer["samples"] = SpecUtils::sequencesToBriefString( state.samples );
    answer["samplesBySourceType"] = samples_by_source_type_json( samples_by_source_type( *state.meas, state.samples ) );
    answer["gammaDetectors"] = displayed_detectors( state, true );
    const vector<string> neutron_dets = displayed_detectors( state, false );
    if( !neutron_dets.empty() )
      answer["neutronDetectors"] = neutron_dets;

    const double duration = measurement_duration( state );
    if( duration > 0.0 )
      answer["durationSeconds"] = duration;

    const shared_ptr<const SpecUtils::Measurement> hist = interspec->displayedHistogram( type );
    if( hist )
    {
      // InterSpec sums the displayed detectors' spectra, live times, and real times.
      if( displayed_detectors( state, true ).size() > 1 )
        answer["timesSummedOverDetectors"] = true;
      if( hist->live_time() > 0.0f )
        answer["liveTime"] = hist->live_time();
      if( hist->real_time() > 0.0f )
        answer["realTime"] = hist->real_time();
      if( !SpecUtils::is_special( hist->start_time() ) )
        answer["startTime"] = SpecUtils::to_iso_string( hist->start_time() );
      answer["numChannels"] = hist->num_gamma_channels();
      answer["minimumGammaEnergy"] = hist->gamma_energy_min();
      answer["maximumGammaEnergy"] = hist->gamma_energy_max();
      if( hist->gamma_counts() && !hist->gamma_counts()->empty() )
        answer["totalCounts"] = hist->gamma_count_sum();
      if( hist->contained_neutron() )
      {
        answer["neutronCounts"] = hist->neutron_counts_sum();
        if( hist->neutron_live_time() > 0.0f )
          answer["neutronCPS"] = LlmTools::compact_rate( hist->neutron_counts_sum() / hist->neutron_live_time() );
      }
      if( !hist->title().empty() )
        answer["title"] = hist->title();
    }//if( hist )

    return answer;
  }//displayed_state_json(...)


  /** After a foreground is loaded: puts InterSpec's default DRF in place now, if the file brought
   none (rather than when InterSpec's background lookup of it finishes, which can be after the next
   tool call), and says which DRF the foreground uses, and where it came from.

   @param file_drf The DRF the file had before it was displayed.
   @param prev_drf The previous foreground's DRF, which InterSpec keeps for a file without one, if it
          has the same number of channels.
   */
  json foreground_drf_json( InterSpec *interspec, const shared_ptr<SpecMeas> &meas,
                            const shared_ptr<DetectorPeakResponse> &file_drf,
                            const shared_ptr<DetectorPeakResponse> &prev_drf )
  {
    shared_ptr<DetectorPeakResponse> drf = meas->detector();
    string source, note;
    if( drf && drf->isValid() && (drf == file_drf) )
    {
      source = "spectrum file";
    }else if( drf && drf->isValid() && (drf == prev_drf) )
    {
      source = "previous foreground";
      note = "Kept from the previously loaded foreground (it has the same number of channels); check it"
             " is for this detector.";
    }else if( !drf || !drf->isValid() )
    {
      drf = nullptr;
      if( UserPreferences::preferenceValue<bool>( "LoadDefaultDrf", interspec ) )
      {
        SpecUtils::DetectorType type = meas->detector_type();
        if( type == SpecUtils::DetectorType::Unknown )
          type = SpecMeas::guessDetectorTypeFromFileName( meas->filename() );

        const pair<shared_ptr<DetectorPeakResponse>,bool> found
          = InterSpec::findDefaultDetectorResponse( type, meas->instrument_id(), meas->manufacturer(),
                                                    meas->instrument_model(), true, interspec->sql(),
                                                    interspec->user().id(), DrfSelect::gadrasDrfSearchPaths( interspec ) );
        if( found.first && found.first->isValid() )
        {
          drf = found.first;
          source = found.second ? "user's preferred DRF for this detector" : "InterSpec default for this detector type";

          // As when InterSpec loads it, this does not make the file count as modified by the user
          const bool was_modified = meas->modified(), was_modified_since_decode = meas->modified_since_decode();
          interspec->detectorChanged().emit( drf );
          if( !was_modified )
            meas->reset_modified();
          if( !was_modified_since_decode )
            meas->reset_modified_since_decode();
        }
      }//if( load default DRFs )
    }else
    {
      source = "other";
    }

    json answer;
    answer["loaded"] = static_cast<bool>( drf );
    if( !drf )
    {
      answer["note"] = "No detector efficiency function is loaded; see `available_detector_efficiency_functions`"
                       " and `load_detector_efficiency_function`.";
      const json stand_in = stand_in_drf_json( interspec, SpecUtils::SpectrumType::Foreground );
      if( !stand_in.is_null() )
        answer["standInDrf"] = stand_in;
      return answer;
    }

    answer["name"] = drf->name();
    answer["source"] = source;
    answer["hasFwhm"] = drf->hasResolutionInfo();
    if( !note.empty() )
      answer["note"] = note;
    return answer;
  }//foreground_drf_json(...)
}//namespace


nlohmann::json ToolRegistry::executeLoadSpectrumFile( const nlohmann::json &params, InterSpec *interspec )
{
  if( !interspec )
    throw std::runtime_error( "No InterSpec session available." );

  // Parse specType first (needed for both load and unload)
  const string spec_type_key = find_case_insensitive_key( "specType", params );
  if( !params.contains( spec_type_key ) || !params[spec_type_key].is_string() )
    throw std::runtime_error( "Missing required 'specType' parameter." );
  const string specTypeStr = params[spec_type_key].get<string>();

  SpecUtils::SpectrumType specType;
  if( specTypeStr == "Foreground" )
    specType = SpecUtils::SpectrumType::Foreground;
  else if( specTypeStr == "Background" )
    specType = SpecUtils::SpectrumType::Background;
  else if( specTypeStr == "Secondary" )
    specType = SpecUtils::SpectrumType::SecondForeground;
  else
    throw std::runtime_error( "Invalid specType: '" + specTypeStr + "'; must be Foreground, Background, or Secondary." );

  const SpecUtils::SpectrumType all_types[] = { SpecUtils::SpectrumType::Foreground,
    SpecUtils::SpectrumType::Background, SpecUtils::SpectrumType::SecondForeground };

  map<SpecUtils::SpectrumType,DisplayedState> before, after;
  for( const SpecUtils::SpectrumType type : all_types )
    before[type] = displayed_state( interspec, type );

  // Parse path - empty/null means unload the spectrum
  const string path_key = find_case_insensitive_key( "path", params );
  const bool hasPath = params.contains( path_key ) && params[path_key].is_string()
                       && !params[path_key].get<string>().empty();

  // What happens to the assistant conversation when a new foreground is loaded: by default the
  //  file's saved conversation (if any) replaces the current one, except for the MCP servers, which
  //  keep the current conversation - a file from someone else may carry a made-up "conversation",
  //  so the client must ask for it with "resume" (for files it exported itself).
  const bool is_foreground = (specType == SpecUtils::SpectrumType::Foreground);
  const string convo_key = find_case_insensitive_key( "conversation", params );
  const bool convo_given = (params.contains( convo_key ) && params[convo_key].is_string());
#if( BUILD_AS_MCP_HTTP_SERVER || BUILD_AS_MCP_STDIO_SERVER )
  string conversation_mode = "keep";
#else
  string conversation_mode = "resume";
#endif
  if( convo_given )
    conversation_mode = params[convo_key].get<string>();
  if( (conversation_mode != "keep") && (conversation_mode != "resume") && (conversation_mode != "new") )
    throw std::runtime_error( "Invalid 'conversation' value '" + conversation_mode + "'; must be keep, resume, or new." );

  if( !hasPath )
  {
    // Unloading the foreground leaves the conversation as it is, unless asked for a "new" one - how
    //  an MCP client starts over (whether or not a foreground was loaded); the unloaded file keeps
    //  its conversation in memory, as in the GUI.
    const bool new_convo = (is_foreground && convo_given && (conversation_mode == "new"));
    if( is_foreground && convo_given && (conversation_mode == "resume") )
      throw std::runtime_error( "conversation \"resume\" needs the path of a file with a saved conversation." );

    // Unload the specified spectrum
    interspec->setSpectrum( nullptr, std::set<int>{}, specType, Wt::WFlags<InterSpec::SetSpectrumOptions>{} );

    if( new_convo && interspec->currentLlmTool() )
      interspec->currentLlmTool()->clearConversationHistory();

    json result;
    result["success"] = true;
    result["specType"] = specTypeStr;
    result["action"] = "unloaded";
    const string label = SpecUtils::to_lower_ascii_copy( specTypeStr );
    string summary = before[specType].meas ? ("Unloaded the " + label + " (" + before[specType].meas->filename() + ").")
                                           : ("No " + label + " was loaded.");
    if( new_convo )
    {
      summary += " Started a new assistant conversation.";
      result["conversation"] = "new";
    }
    result["summary"] = std::move( summary );
    json displayed;
    for( const SpecUtils::SpectrumType type : all_types )
      displayed[spec_type_label(type)] = displayed_state_json( interspec, type, displayed_state( interspec, type ),
                                                               before[type], nullptr );
    result["displayed"] = std::move( displayed );
    return result;
  }//if( !hasPath )

  // `client_path` is what the client gave (and what error messages show); `path` is what we open.
  const string client_path = params[path_key].get<string>();
  const string path = resolve_client_file_path( client_path );

  if( !SpecUtils::is_file( path ) )
    throw std::runtime_error( "File not found: " + client_path );

  // Optional detectors to sum, for a foreground.
  vector<string> requestedDetectors;
  const string detectors_key = find_case_insensitive_key( "detectors", params );
  if( params.contains( detectors_key ) && !params[detectors_key].is_null() )
  {
    if( !params[detectors_key].is_array() )
      throw std::runtime_error( "detectors must be an array of detector names." );
    for( const json &name : params[detectors_key] )
    {
      if( !name.is_string() )
        throw std::runtime_error( "detectors must be an array of detector names." );
      requestedDetectors.push_back( name.get<string>() );
    }
    // TODO(displayed-detectors): only the foreground has a choice of detectors (see
    //  InterSpec::detectorsToDisplay()); allow it for any specType once the app does, and update
    //  this tool's 'detectors' docs (data/llm_tools_config.xml, data/skills/interspec-mcp-agent).
    if( !requestedDetectors.empty() && (specType != SpecUtils::SpectrumType::Foreground) )
      throw std::runtime_error( "detectors can only be given for a Foreground; a background or secondary uses the"
                                " foreground's choice when it has the same detectors, and otherwise all of its own." );
  }//if( detectors given )

  SpecMeasManager * const manager = interspec->fileManager();
  if( !manager )
    throw std::runtime_error( "No spectrum file manager available." );

  // Keep the notices the GUI shows while opening the file (e.g., which sample of several it shows).
  vector<string> notices;
  struct ConnectionGuard
  {
    Wt::Signals::connection connection;
    ~ConnectionGuard(){ connection.disconnect(); }
  } notice_guard{ interspec->messageLogged().connect( [&notices]( const Wt::WString &msg, int ){
    notices.push_back( msg.toUTF8() );
  } ) };

  // Open the file into the "Spectrum Files" list, as dropping it onto the GUI does.
  const string display_name = SpecUtils::filename( path );
  shared_ptr<SpectraFileHeader> header;
  shared_ptr<SpecMeas> meas;
  int row = -1;
  try
  {
    row = manager->setFile( display_name, path, header, meas, SpecUtils::ParserType::Auto );
  }catch( std::exception & )
  {
    throw std::runtime_error( "Not a spectrum file InterSpec can read (none of its file-format parsers"
                              " accepted it): " + client_path );
  }

  if( !meas || (row < 0) )
    throw std::runtime_error( "Not a spectrum file InterSpec can read: " + client_path );

  // Takes a file just opened back out of the "Spectrum Files" list (and the memory cache).
  const auto discard_opened_file = [manager]( const shared_ptr<SpecMeas> &opened ){
    manager->removeSpecMeas( opened, false );
    manager->removeFromSpectrumInfoCache( opened, false );
  };

  if( meas->num_measurements() == 0 )
  {
    discard_opened_file( meas );
    throw std::runtime_error( "Spectrum file contained no measurements: " + client_path );
  }

  // If this same file is already displayed (e.g., the client now wants its background sample, after
  //  loading it as the foreground), use that copy, as picking samples in the "Spectrum Files" tab
  //  does: the GUI then treats it as the same file, and its peaks and other work are kept.
  const char *reused_from = nullptr;
  for( const SpecUtils::SpectrumType type : all_types )
  {
    const shared_ptr<SpecMeas> &displayed = before[type].meas;
    if( !displayed || (displayed->uuid() != meas->uuid()) || (displayed->filename() != meas->filename()) )
      continue;

    discard_opened_file( meas );
    meas = displayed;
    Wt::WModelIndex index = manager->model()->index( std::shared_ptr<const SpecUtils::SpecFile>( meas ) );
    if( !index.isValid() )
      index = manager->model()->index( manager->addFile( meas->filename(), meas ) );
    row = index.row();
    reused_from = spec_type_label( type );
    break;
  }//for( const SpecUtils::SpectrumType type : all_types )

  if( row < 0 )
    throw std::runtime_error( "Failed to add the spectrum file to the file manager." );

  // Optional sample numbers (otherwise they are chosen as the GUI does for a newly opened file), and
  //  detectors; checked before anything is displayed, and a newly opened file is taken back out of
  //  the "Spectrum Files" list if they are not valid.
  const set<int> &allSamples = meas->sample_numbers();
  set<int> requestedSamples;
  try
  {
    const string samples_key = find_case_insensitive_key( "sampleNumbers", params );
    if( params.contains( samples_key ) && !params[samples_key].is_null() )
    {
      if( !params[samples_key].is_array() )
        throw std::runtime_error( "sampleNumbers must be an array of integers." );

      for( const json &s : params[samples_key] )
      {
        if( !s.is_number_integer() )
          throw std::runtime_error( "sampleNumbers must be an array of integers." );
        const int sampleNum = s.get<int>();
        if( !allSamples.count( sampleNum ) )
          throw std::runtime_error( "Sample number " + to_string( sampleNum ) + " not found in file. Available: "
                                    + SpecUtils::sequencesToBriefString( allSamples ) );
        requestedSamples.insert( sampleNum );
      }//for( loop over requested sample numbers )

      if( requestedSamples.empty() )
        throw std::runtime_error( "sampleNumbers is empty; leave it out to have the samples chosen as"
                                  " the GUI chooses them." );
    }//if( sampleNumbers provided )

    const vector<string> &det_names = meas->detector_names();
    const vector<string> &gamma_det_names = meas->gamma_detector_names();
    bool any_gamma = requestedDetectors.empty();
    for( const string &name : requestedDetectors )
    {
      if( std::find( begin(det_names), end(det_names), name ) == end(det_names) )
        throw std::runtime_error( "'" + name + "' is not a detector in the file; its detectors are: "
                                  + join_names( det_names ) + "." );
      any_gamma = (any_gamma
                   || (std::find( begin(gamma_det_names), end(gamma_det_names), name ) != end(gamma_det_names)));
    }//for( const string &name : requestedDetectors )

    if( gamma_det_names.empty() )
      throw std::runtime_error( "The file has no gamma spectra (its detectors are: " + join_names( det_names )
                                + "), so there is nothing to display or analyze: " + client_path );

    if( !any_gamma )
      throw std::runtime_error( "detectors must include at least one gamma detector; the file's gamma detectors are: "
                                + join_names( gamma_det_names ) + "." );

    // The chosen samples and detectors must have some gamma data, or nothing could be displayed.
    if( !requestedSamples.empty() || !requestedDetectors.empty() )
    {
      bool have_gamma_data = false;
      for( const shared_ptr<const SpecUtils::Measurement> &m : meas->measurements() )
      {
        have_gamma_data = (m && (m->num_gamma_channels() > 0)
          && (requestedSamples.empty() || requestedSamples.count( m->sample_number() ))
          && (requestedDetectors.empty() || (std::find( begin(requestedDetectors), end(requestedDetectors),
                                                        m->detector_name() ) != end(requestedDetectors))));
        if( have_gamma_data )
          break;
      }

      if( !have_gamma_data )
      {
        set<int> gamma_samples;
        for( const shared_ptr<const SpecUtils::Measurement> &m : meas->measurements() )
        {
          if( m && (m->num_gamma_channels() > 0) )
            gamma_samples.insert( m->sample_number() );
        }

        throw std::runtime_error( "The requested sampleNumbers and detectors have no gamma data; the file's samples"
                                  " with gamma data are: " + SpecUtils::sequencesToBriefString( gamma_samples )
                                  + ", and its gamma detectors: " + join_names( gamma_det_names ) + "." );
      }//if( !have_gamma_data )
    }//if( samples or detectors were given )
  }catch( std::exception & )
  {
    if( !reused_from )
      discard_opened_file( meas );
    throw;
  }//try / catch

  // Without an assistant open (the stdio server before its first prompt, or the desktop app with it
  //  closed), its conversation is the one the foreground stores for the shown samples, which
  //  InterSpec::createLlmTool() restores.
  const auto stored_history_key = []( const DisplayedState &state ) -> set<int> {
    return (state.meas && state.meas->passthrough()) ? set<int>{} : state.samples;
  };

  LlmToolGui * const llm_tool = interspec->currentLlmTool();
  const DisplayedState &prev_fore = before[SpecUtils::SpectrumType::Foreground];
  const shared_ptr<vector<shared_ptr<LlmInteraction>>> prev_conversation
         = (!is_foreground || (conversation_mode != "keep")) ? nullptr
           : (llm_tool ? llm_tool->getConversationHistory()
              : (prev_fore.meas ? prev_fore.meas->llmConversationHistory( stored_history_key( prev_fore ) ) : nullptr));

  // To say where the foreground's DRF came from, once it is displayed (see foreground_drf_json).
  const shared_ptr<DetectorPeakResponse> file_drf = meas->detector();
  const shared_ptr<DetectorPeakResponse> prev_fore_drf = prev_fore.meas ? prev_fore.meas->detector() : nullptr;

  if( requestedSamples.empty() )
  {
    // As the GUI does, but without dialogs: derived data, energy calibration variants and virtual
    //  detectors are all kept (the GUI's default choices), no offer to keep the previous energy
    //  calibration or to propagate peaks, and no database lookup.
    manager->displayFile( row, meas, specType, false, false, SpecMeasManager::VariantChecksToDo::None );
  }else
  {
    interspec->setSpectrum( meas, requestedSamples, specType, InterSpec::SetSpectrumOptions::SkipParseWarnings );

    // The file may say which samples to show (an N42 InterSpec saved), which `setSpectrum` prefers.
    if( interspec->displayedSamples( specType ) != requestedSamples )
    {
      interspec->changeDisplayedSampleNums( requestedSamples, specType );

      // `setSpectrum` restored the conversation of the file's samples; use the requested ones'.
      if( is_foreground && llm_tool && (conversation_mode == "resume") && !meas->passthrough() )
      {
        const shared_ptr<vector<shared_ptr<LlmInteraction>>> history = meas->llmConversationHistory( requestedSamples );
        llm_tool->setConversationHistory( history ? history : make_shared<vector<shared_ptr<LlmInteraction>>>() );
      }
    }//if( setSpectrum chose other samples )
  }//if( requestedSamples.empty() ) / else

  if( !requestedDetectors.empty() )
    interspec->setDetectorsToDisplay( requestedDetectors );

  // setSpectrum() swapped in the files conversation ("resume"); undo that, if asked to.
  if( is_foreground && llm_tool && (llm_tool == interspec->currentLlmTool()) )
  {
    if( conversation_mode == "keep" )
      llm_tool->setConversationHistory( prev_conversation ? prev_conversation
                                          : make_shared<vector<shared_ptr<LlmInteraction>>>() );
    else if( conversation_mode == "new" )
      llm_tool->clearConversationHistory();
  }else if( is_foreground && !interspec->currentLlmTool() && (conversation_mode != "resume") )
  {
    // Without an assistant open, make the conversation it opens with the one asked for, rather than
    //  the file's.
    const DisplayedState shown = displayed_state( interspec, SpecUtils::SpectrumType::Foreground );
    if( shown.meas && (conversation_mode == "keep") && prev_conversation && !prev_conversation->empty() )
      shown.meas->setLlmConversationHistory( stored_history_key( shown ), prev_conversation );
    else if( shown.meas )
      shown.meas->removeLlmConversationHistory( stored_history_key( shown ) );
  }//if( assistant open ) / else

  notice_guard.connection.disconnect();

  // The GUI's notices, without its pointers to the GUI.
  const auto notices_json = [&notices]() -> json {
    const string gui_pointers[] = { Wt::WString::tr("smm-warn-upload-use-spec-manager").toUTF8(),
                                    Wt::WString::tr("smm-warn-upload-use-file-manager").toUTF8() };
    json notice_texts = json::array();
    set<string> seen;
    for( string msg : notices )
    {
      for( const string &pointer : gui_pointers )
      {
        const size_t pos = pointer.empty() ? string::npos : msg.find( pointer );
        if( pos != string::npos )
          msg.erase( pos, pointer.size() );
      }
      const string text = notice_to_text( msg );
      if( !text.empty() && seen.insert( text ).second )
        notice_texts.push_back( text );
    }//for( string msg : notices )
    return notice_texts;
  };//notices_json lambda

  for( const SpecUtils::SpectrumType type : all_types )
    after[type] = displayed_state( interspec, type );

  // (A background or secondary is not drawn while there is no foreground, but is still loaded.)
  const DisplayedState &now = after[specType];
  if( (now.meas != meas)
     || (!interspec->displayedHistogram( specType ) && after[SpecUtils::SpectrumType::Foreground].meas) )
  {
    // The GUI may have changed state on the way (e.g., replaced the foreground), so say what is
    //  displayed now, along with the GUI's explanation.
    json result;
    result["success"] = false;
    result["specType"] = specTypeStr;
    result["error"] = "The spectrum file was opened, but could not be displayed as the "
                      + SpecUtils::to_lower_ascii_copy( specTypeStr ) + "; see notices.";
    const json notice_texts = notices_json();
    if( !notice_texts.empty() )
      result["notices"] = notice_texts;
    json displayed;
    for( const SpecUtils::SpectrumType type : all_types )
      displayed[spec_type_label(type)] = displayed_state_json( interspec, type, after[type], before[type], meas );
    result["displayed"] = std::move( displayed );
    return result;
  }//if( the file is not displayed )

  json result;
  result["success"] = true;
  result["specType"] = specTypeStr;
  result["fileName"] = meas->filename();
  if( reused_from )
    result["reusedLoadedFile"] = reused_from;
  if( is_foreground )
    result["detectorEfficiencyFunction"] = foreground_drf_json( interspec, meas, file_drf, prev_fore_drf );

  // The file as a whole.
  const vector<pair<string,set<int>>> all_by_type = samples_by_source_type( *meas, allSamples );
  {
    json file;
    file["numSamples"] = allSamples.size();
    file["samplesBySourceType"] = samples_by_source_type_json( all_by_type );
    file["gammaDetectors"] = meas->gamma_detector_names();
    if( !meas->neutron_detector_names().empty() )
      file["neutronDetectors"] = meas->neutron_detector_names();
    file["numRecords"] = meas->num_measurements();
    if( meas->passthrough() )
      file["searchModeOrPassthrough"] = true;
    if( SpecMeas::contains_derived_sample_data( *meas ) )
      file["containsDerivedData"] = true;
    const map<string,string> summed_dets = SpecMeas::summed_detectors( *meas );
    if( !summed_dets.empty() )
      file["summedDetectors"] = summed_dets;  // e.g., {"VD3": "VD1 + VD2"}; not displayed by default
    const set<string> cal_variants = meas->energy_cal_variants();
    if( cal_variants.size() > 1 )
      file["energyCalibrationVariants"] = cal_variants;
    if( !meas->manufacturer().empty() )
      file["manufacturer"] = meas->manufacturer();
    if( !meas->instrument_model().empty() )
      file["instrumentModel"] = meas->instrument_model();
    if( !meas->instrument_id().empty() )
      file["serialNumber"] = meas->instrument_id();
    if( meas->detector_type() != SpecUtils::DetectorType::Unknown )
      file["detectorType"] = SpecUtils::detectorTypeToString( meas->detector_type() );
    const shared_ptr<const SpecUtils::DetectorAnalysis> riid = meas->detectors_analysis();
    if( riid && !riid->is_empty() )
    {
      const string riid_summary = notice_to_text( riidAnaSummary( meas ) );
      file["instrumentRiidResults"] = riid_summary.empty() ? string("present") : riid_summary;
    }
    result["file"] = std::move( file );
  }

  // Samples of this file not displayed in any slot.
  set<int> not_displayed = allSamples;
  for( const SpecUtils::SpectrumType type : all_types )
  {
    if( after[type].meas == meas )
    {
      for( const int sample : after[type].samples )
        not_displayed.erase( sample );
    }
  }//for( const SpecUtils::SpectrumType type : all_types )
  const vector<pair<string,set<int>>> not_displayed_by_type = samples_by_source_type( *meas, not_displayed );
  result["samplesNotDisplayed"] = samples_by_source_type_json( not_displayed_by_type );

  json displayed;
  for( const SpecUtils::SpectrumType type : all_types )
    displayed[spec_type_label(type)] = displayed_state_json( interspec, type, after[type], before[type], meas );
  result["displayed"] = std::move( displayed );

  // A short account of what happened, for the client.
  {
    string summary = meas->filename() + " has " + to_string( allSamples.size() )
                     + ((allSamples.size() == 1) ? " sample" : " samples");
    if( allSamples.size() > 1 )
      summary += " (" + describe_samples( all_by_type ) + ")";
    const vector<string> &gamma_dets = meas->gamma_detector_names();
    summary += ", with " + to_string( gamma_dets.size() ) + " gamma detector" + ((gamma_dets.size() == 1) ? "" : "s");
    if( (gamma_dets.size() > 1) && (gamma_dets.size() <= 8) )
      summary += " (" + join_names( gamma_dets ) + ")";
    if( meas->passthrough() )
      summary += "; it is search-mode/passthrough data";
    summary += ". ";

    if( reused_from )
      summary += "It was already loaded as the " + SpecUtils::to_lower_ascii_copy( reused_from )
                 + ", so that copy (with any analysis work) was used. ";

    summary += "Displayed " + describe_samples( samples_by_source_type( *meas, now.samples ) ) + " as the "
               + SpecUtils::to_lower_ascii_copy( specTypeStr );
    const vector<string> now_gamma = displayed_detectors( now, true );
    if( now_gamma.size() > 1 )
      summary += ", summing " + ((now_gamma.size() == gamma_dets.size()) ? string("all ") : string(""))
                 + to_string( now_gamma.size() ) + " gamma detectors"
                 + ((now_gamma.size() < gamma_dets.size()) ? " (" + join_names( now_gamma ) + ")" : string(""));
    else if( (now_gamma.size() == 1) && (gamma_dets.size() > 1) )
      summary += ", using only gamma detector " + now_gamma.front();
    if( !meas->neutron_detector_names().empty() && displayed_detectors( now, false ).empty() )
      summary += ", without the neutron detectors";
    summary += ". ";

    {
      const shared_ptr<const SpecUtils::Measurement> hist = interspec->displayedHistogram( specType );
      const double duration = measurement_duration( now );
      if( hist && (now_gamma.size() > 1) && (hist->live_time() > 0.0f) && (duration > 0.0) )
      {
        char buffer[256];
        snprintf( buffer, sizeof(buffer), "Its live time (%.1f s) is summed over the %i detectors; the"
                  " measurement took %.1f s. ", hist->live_time(), static_cast<int>(now_gamma.size()), duration );
        summary += buffer;
      }
    }

    // Peaks are kept for each set of samples, so ones fit on other samples are not shown now.
    {
      vector<string> other_peak_sets;
      for( const set<int> &samples : meas->sampleNumsWithPeaks() )
      {
        const shared_ptr<const std::deque<shared_ptr<const PeakDef>>> peaks
                                  = std::const_pointer_cast<const SpecMeas>(meas)->peaks( samples );
        if( (samples != now.samples) && peaks && !peaks->empty() && (other_peak_sets.size() < 3) )
          other_peak_sets.push_back( to_string( peaks->size() ) + " on " + describe_samples(
                                       samples_by_source_type( *meas, samples ) ) );
      }
      if( !other_peak_sets.empty() )
        summary += "Peaks are kept for each set of samples; this file also has peaks fit for other"
                   " samples (" + join_names( other_peak_sets ) + "), not shown with the current ones. ";
    }

    if( !not_displayed.empty() )
      summary += "Not displayed: " + describe_samples( not_displayed_by_type )
                 + "; use sampleNumbers to choose other samples. ";

    // What happened to the other slots.
    for( const SpecUtils::SpectrumType type : all_types )
    {
      if( type == specType )
        continue;

      const DisplayedState &was = before[type], &is = after[type];
      const string label = SpecUtils::to_lower_ascii_copy( string( spec_type_label( type ) ) );
      if( is == was )
      {
        // A file with an unambiguous background sample, whose background was not loaded because one
        //  is already loaded - the GUI keeps it if it is from this detector and closer in time.
        const auto back_pos = std::find_if( begin(not_displayed_by_type), end(not_displayed_by_type),
                                [](const pair<string,set<int>> &v){ return v.first == "Background"; } );
        if( is_foreground && (type == SpecUtils::SpectrumType::Background) && is.meas && (is.meas != meas)
            && (back_pos != end(not_displayed_by_type)) )
        {
          summary += "The file's background " + describe_samples( {*back_pos} ) + " was not loaded, keeping the"
                     " current background (" + is.meas->filename() + "); load this file with specType"
                     " Background to use it. ";
        }else if( is.meas )
        {
          summary += "The " + label + " (" + is.meas->filename() + ", "
                     + describe_samples( samples_by_source_type( *is.meas, is.samples ) ) + ") is unchanged. ";
        }
        continue;
      }//if( is == was )

      if( is.meas && (is.meas == was.meas) && (is.samples == was.samples) )
      {
        // Only its detectors changed: it follows the foreground's choice of detectors.
        //  TODO(displayed-detectors): not so once each spectrum has its own choice.
        const vector<string> is_gamma = displayed_detectors( is, true );
        summary += "The " + label + " now " + ((is_gamma.size() == 1) ? "uses gamma detector " : "sums gamma detectors ")
                   + join_names( is_gamma ) + ", like the foreground. ";
      }else if( is.meas == meas )
      {
        summary += "Also loaded " + describe_samples( samples_by_source_type( *meas, is.samples ) )
                   + " of this file as the " + label;
        if( was.meas && (was.meas != meas) )
          summary += ", replacing " + was.meas->filename();
        summary += ". ";
      }else if( !is.meas && was.meas )
      {
        summary += "The " + label + " (" + was.meas->filename() + ") was unloaded, as its number of"
                   " channels differs from the new foreground. ";
      }else if( is.meas )
      {
        summary += "The " + label + " (" + is.meas->filename() + ") now displays "
                   + describe_samples( samples_by_source_type( *is.meas, is.samples ) ) + ". ";
      }
    }//for( const SpecUtils::SpectrumType type : all_types )

    if( !is_foreground && !after[SpecUtils::SpectrumType::Foreground].meas )
      summary += "No foreground is loaded; load one for analysis. ";

    // A background (or secondary) with a different number of channels is likely from another
    //  detector; it is rebinned to the foreground for display and comparisons.
    {
      const shared_ptr<const SpecUtils::Measurement> fore_hist
                                    = interspec->displayedHistogram( SpecUtils::SpectrumType::Foreground );
      for( const SpecUtils::SpectrumType type : { SpecUtils::SpectrumType::Background, SpecUtils::SpectrumType::SecondForeground } )
      {
        const shared_ptr<const SpecUtils::Measurement> hist = interspec->displayedHistogram( type );
        if( fore_hist && hist && (hist->num_gamma_channels() != fore_hist->num_gamma_channels()) )
          summary += "Note: the " + SpecUtils::to_lower_ascii_copy( string( spec_type_label( type ) ) )
                     + " has " + to_string( hist->num_gamma_channels() ) + " channels and the foreground "
                     + to_string( fore_hist->num_gamma_channels() ) + ", so it is likely from a different"
                     " detector; it is rebinned to the foreground's energy calibration for display and"
                     " comparisons. ";
      }
    }

    if( result["file"].contains( "instrumentRiidResults" ) )
      summary += "The file includes the instrument's own nuclide ID results (see get_automated_id_results). ";

    SpecUtils::trim( summary );
    result["summary"] = summary;
  }

  // The GUI's notices.
  const json notice_texts = notices_json();
  if( !notice_texts.empty() )
    result["notices"] = notice_texts;

  // Problems the parser noted, for the file and the displayed records.
  {
    set<string> warnings( begin(meas->parse_warnings()), end(meas->parse_warnings()) );
    for( const shared_ptr<const SpecUtils::Measurement> &m : meas->measurements() )
    {
      if( m && now.samples.count( m->sample_number() ) )
        warnings.insert( begin(m->parse_warnings()), end(m->parse_warnings()) );
    }
    if( !warnings.empty() )
    {
      json list = json::array();
      for( const string &w : warnings )
      {
        if( list.size() >= 10 )
          break;
        list.push_back( w );
      }
      result["parseWarnings"] = std::move( list );
    }
  }

  // What analysis work the file brought with it (e.g., when resuming from an exported N42).
  //  TODO(displayed-detectors): the file's saved choice of detectors is not restored (all of them
  //  are shown), so a resumed analysis made with only some detectors needs `detectors` again.
  {
    // (Through a const SpecMeas, as the non-const peaks() adds an empty entry for the samples.)
    const shared_ptr<const SpecMeas> const_meas = meas;
    const shared_ptr<const std::deque<shared_ptr<const PeakDef>>> peaks = const_meas->peaks( now.samples );
    json restored;
    restored["peaks"] = peaks ? peaks->size() : size_t(0);
    // Tool setups saved for these samples, or that they inherit from other samples of the file.
    restored["activity_model"] = (meas->shieldingSourceModel( now.samples ) != nullptr);
#if( USE_REL_ACT_TOOL )
    restored["isotopics_config"] = (meas->toolState( SpecMeas::ToolState::RelActAuto, now.samples ) != nullptr);
#endif
    if( is_foreground )
    {
      // Without an assistant open yet, the conversation it will open with.
      const set<int> history_key = meas->passthrough() ? set<int>{} : now.samples;
      const shared_ptr<vector<shared_ptr<LlmInteraction>>> convo = llm_tool ? llm_tool->getConversationHistory()
                                                                 : meas->llmConversationHistory( history_key );
      restored["conversation_turns"] = convo ? convo->size() : size_t(0);
      restored["conversation"] = conversation_mode;
    }
    result["restored"] = std::move( restored );
  }

  return result;
}//executeLoadSpectrumFile(...)


void ToolRegistry::executeGetSpectrumImageAsync( const nlohmann::json &params, InterSpec *interspec,
    std::shared_ptr<LlmInteraction>, LlmConversationHistory *,
    SharedTool::AsyncCallback callback )
{
  if( !interspec )
    throw runtime_error( "No InterSpec session available." );

  // We access the spectrum chart via InterSpec::captureSpectrumImage() since m_spectrum is private

  // Parse parameters
  string format = "png";
  const int maxSize = get_count( params, "max_size", 0 );
  std::optional<std::pair<double,double>> energyRange;
  std::optional<bool> yAxisLog;
  std::optional<bool> backgroundSubtract;

  if( LlmTools::is_given( params, find_case_insensitive_key( "background_subtract", params ) ) )
    backgroundSubtract = get_boolean( params, "background_subtract" );

  const string format_key = find_case_insensitive_key( "format", params );
  if( params.contains( format_key ) )
  {
    format = params.at( format_key ).get<string>();
    if( format != "png" && format != "jpeg" )
      throw runtime_error( "Invalid format '" + format + "'. Must be 'png' or 'jpeg'." );
  }

  const string y_axis_key = find_case_insensitive_key( "y_axis_scale", params );
  if( params.contains( y_axis_key ) )
  {
    const string yval = params.at( y_axis_key ).get<string>();
    if( yval == "log" )
      yAxisLog = true;
    else if( yval == "linear" )
      yAxisLog = false;
    else
      throw runtime_error( "Invalid y_axis_scale '" + yval + "'. Must be 'log' or 'linear'." );
  }//if( y_axis_scale specified )

  // Get the current visible range, for the description text, and for an end of the energy range that is not given
  double curMinE = 0, curMaxE = 0, curMinY = 0, curMaxY = 0;
  interspec->displayedSpectrumRange( curMinE, curMaxE, curMinY, curMaxY );
  if( curMaxE <= curMinE )
  {
    // No range from a browser (e.g., the stdio server); the whole spectrum is shown.
    const shared_ptr<const SpecUtils::Measurement> fore
                                  = interspec->displayedHistogram( SpecUtils::SpectrumType::Foreground );
    if( fore && (fore->num_gamma_channels() > 1) )
    {
      curMinE = fore->gamma_energy_min();
      curMaxE = fore->gamma_energy_max();
    }
  }//if( no displayed range )

  const string energy_range_key = find_case_insensitive_key( "energy_range", params );
  if( LlmTools::is_given( params, energy_range_key ) )
  {
    json rangeObj = params.at( energy_range_key );
    if( rangeObj.is_string() )
      rangeObj = parse_json( rangeObj.get<string>(), false );
    if( !rangeObj.is_object() )
      throw runtime_error( "'energy_range' must be an object with 'min_keV' and/or 'max_keV'." );

    rangeObj = checked_arguments( rangeObj, { "min_keV", "max_keV" }, "energy_range" );
    if( !rangeObj.empty() )
    {
      energyRange = std::make_pair( std::max( 0.0, get_number( rangeObj, "min_keV", curMinE ) ),
                                    get_number( rangeObj, "max_keV", curMaxE ) );
      if( energyRange->second <= energyRange->first )
      {
        char msg[256];
        snprintf( msg, sizeof(msg), "energy_range max_keV must be greater than min_keV, but they are %.1f and %.1f keV (%.1f to"
                  " %.1f keV is displayed, and used for the one that is not given).",
                  energyRange->second, energyRange->first, curMinE, curMaxE );
        throw runtime_error( msg );
      }
    }//if( !rangeObj.empty() )
  }//if( energy_range specified )

  const double descMinE = energyRange ? energyRange->first : curMinE;
  const double descMaxE = energyRange ? energyRange->second : curMaxE;

  const bool didBgSub = backgroundSubtract.has_value() && *backgroundSubtract;

  interspec->captureSpectrumImage( format, maxSize, energyRange, yAxisLog, backgroundSubtract,
    [callback, format, descMinE, descMaxE, didBgSub]( SpectrumChartImage::ImageResult image )
    {
      if( !image.ok() )
      {
        callback( string( "Error: Failed to capture spectrum image: " )
                  + (image.error.empty() ? string( "no image was made." ) : image.error) );
        return;
      }

      const int widthPx = image.width, heightPx = image.height;

      // Build description text
      ostringstream desc;
      desc << "Spectrum image captured (" << format << ", "
           << widthPx << "x" << heightPx << ", "
           << fixed << setprecision(1) << descMinE << "-" << descMaxE << " keV"
           << (didBgSub ? ", background-subtracted" : "") << ")";

      // Build result with _image convention for extraction by LlmInterface/MCP
      json result;
      result["description"] = desc.str();
      result["_image"] = {
        {"base64Data", std::move( image.base64 )},
        {"mimeType", image.mime_type},
        {"widthPx", widthPx},
        {"heightPx", heightPx}
      };

      callback( result );
    }
  );
}//executeGetSpectrumImageAsync(...)


nlohmann::json ToolRegistry::executeGetTimeHistoryCountRates( const nlohmann::json &params, InterSpec *interspec )
{
  if( !interspec )
    throw runtime_error( "No InterSpec session available." );

  const shared_ptr<SpecMeas> meas = interspec->measurment( SpecUtils::SpectrumType::Foreground );
  if( !meas )
    throw runtime_error( "No foreground measurement loaded." );

  if( !meas->passthrough() )
    throw runtime_error( "Foreground measurement is not passthrough/search-mode data; time history is not applicable." );

  const vector<string> detectors = interspec->detectorsToDisplay( SpecUtils::SpectrumType::Foreground );
  if( detectors.empty() )
    throw runtime_error( "No detectors selected for display." );

  // Parse optional energy filter, normalization energy range, and time range (times may be negative, as a leading background
  //  sample is before zero)
  const std::optional<pair<double,double>> energyRange = get_range( params, "energyMin", "energyMax" );
  const std::optional<pair<double,double>> normRange = get_range( params, "normEnergyMin", "normEnergyMax" );
  const std::optional<pair<double,double>> timeRange = get_range( params, "startTime", "endTime" );

  // Parse optional maxEntries
  const int maxEntries = get_count( params, "maxEntries", 50 );

  // Build the full sample time map
  vector<SampleTimeInfo> timeMap = buildSampleTimeMap( meas, detectors, energyRange, normRange );

  // Filter by time range if startTime/endTime specified
  if( timeRange )
  {
    const set<int> includedSamples = timeRangeToSamples( timeMap, timeRange->first, timeRange->second );

    vector<SampleTimeInfo> filtered;
    filtered.reserve( includedSamples.size() );
    for( const SampleTimeInfo &info : timeMap )
    {
      if( includedSamples.count( info.sampleNumber ) )
        filtered.push_back( info );
    }
    timeMap = std::move( filtered );
  }//if( startTime or endTime specified )

  // Reduce entries if maxEntries is specified and positive
  if( (maxEntries > 0) && (static_cast<int>( timeMap.size() ) > maxEntries) )
  {
    // Bin adjacent samples together to reduce to maxEntries
    const size_t totalSamples = timeMap.size();
    const size_t binSize = (totalSamples + maxEntries - 1) / maxEntries;

    vector<SampleTimeInfo> reduced;
    reduced.reserve( maxEntries );

    for( size_t i = 0; i < totalSamples; i += binSize )
    {
      const size_t end = std::min( i + binSize, totalSamples );
      SampleTimeInfo binned;
      binned.sampleNumber = timeMap[i].sampleNumber;
      binned.startTime = timeMap[i].startTime;
      binned.duration = 0.0;
      binned.endTime = timeMap[end - 1].endTime;
      binned.gammaCounts = 0.0;
      binned.normCounts = 0.0;
      binned.gammaLiveTime = 0.0;
      binned.neutronCounts = 0.0;
      binned.neutronLiveTime = 0.0;
      binned.hasNeutron = false;
      binned.sourceType = timeMap[i].sourceType;
      binned.occupancy = timeMap[i].occupancy;
      binned.latitude = 0.0;
      binned.longitude = 0.0;
      binned.hasGps = false;

      size_t numGps = 0;
      double firstLongitude = 0.0;

      for( size_t j = i; j < end; ++j )
      {
        binned.duration += timeMap[j].duration;
        binned.gammaCounts += timeMap[j].gammaCounts;
        binned.normCounts += timeMap[j].normCounts;
        binned.gammaLiveTime += timeMap[j].gammaLiveTime;

        // The row is foreground if any of its samples are, and only background if all of them are
        if( timeMap[j].sourceType != binned.sourceType )
        {
          const bool foreground = (timeMap[j].sourceType == SpecUtils::SourceType::Foreground)
                                  || (binned.sourceType == SpecUtils::SourceType::Foreground);
          binned.sourceType = foreground ? SpecUtils::SourceType::Foreground : SpecUtils::SourceType::Unknown;
        }

        if( timeMap[j].hasGps )
        {
          // Average the position; the longitude relative to the first one, as it jumps by 360 degrees at the date line
          if( !numGps )
            firstLongitude = timeMap[j].longitude;
          numGps += 1;
          binned.latitude += (timeMap[j].latitude - binned.latitude) / numGps;
          binned.longitude += (std::remainder( timeMap[j].longitude - firstLongitude, 360.0 ) - binned.longitude) / numGps;
        }

        if( timeMap[j].hasNeutron )
        {
          binned.hasNeutron = true;
          binned.neutronCounts += ((std::isnan)( timeMap[j].neutronCounts ) ? 0.0 : timeMap[j].neutronCounts);
          binned.neutronLiveTime += timeMap[j].neutronLiveTime;
        }
      }//for( j in bin )

      if( !binned.hasNeutron )
        binned.neutronCounts = std::numeric_limits<double>::quiet_NaN();

      binned.hasGps = (numGps > 0);
      binned.longitude = std::remainder( firstLongitude + binned.longitude, 360.0 );

      reduced.push_back( binned );
    }//for( i step binSize )

    timeMap = std::move( reduced );
  }//if( reduce entries )

  // First pass: detect features present across all entries
  bool anyNeutron = false;
  bool anyForeground = false;
  bool anyBackground = false;

  for( const SampleTimeInfo &info : timeMap )
  {
    if( info.hasNeutron )
      anyNeutron = true;
    if( info.sourceType == SpecUtils::SourceType::Foreground )
      anyForeground = true;
    if( info.sourceType == SpecUtils::SourceType::Background )
      anyBackground = true;
  }//for( timeMap )

  // Only include "sourceType": "Background" markers when the file has both foreground and background
  const bool includeBackgroundMarkers = (anyForeground && anyBackground);

  // Build result as a compact table ('columns' header + positional rows), since there may be
  // hundreds of slices; sparse per-slice info (GPS, background markers) goes in sidecar arrays
  // keyed by row index.
  json columns = json::array( {"startTime_s", "duration_s", "gammaCps"} );
  if( anyNeutron )
    columns.push_back( "neutronCps" );

  json rows = json::array();
  json backgroundRowIndexes = json::array();
  json gpsByRow = json::array();

  for( size_t index = 0; index < timeMap.size(); ++index )
  {
    const SampleTimeInfo &info = timeMap[index];

    json row = json::array();
    row.push_back( rount_to_hundredth( info.startTime ) );
    row.push_back( rount_to_hundredth( info.duration ) );

    // Compute and round gamma CPS; or its ratio to the CPS in the normalization range, which is the ratio of the counts
    const double glt = (info.gammaLiveTime > 0.0) ? info.gammaLiveTime : info.duration;
    if( normRange )
      row.push_back( (info.normCounts > 0.0) ? LlmTools::compact_rate( info.gammaCounts / info.normCounts ) : json( nullptr ) );
    else
      row.push_back( (glt > 0.0) ? LlmTools::compact_rate( info.gammaCounts / glt ) : json( 0 ) );

    // Include neutron CPS only if any sample has neutrons
    if( anyNeutron )
    {
      if( info.hasNeutron )
      {
        const double nlt = (info.neutronLiveTime > 0.0) ? info.neutronLiveTime : info.duration;
        row.push_back( (nlt > 0.0) ? LlmTools::compact_rate( info.neutronCounts / nlt ) : json( 0 ) );
      }else
      {
        row.push_back( nullptr );
      }
    }

    if( info.hasGps )
      gpsByRow.push_back( { {"row", static_cast<int>(index)},
                            {"lat", round_to_decimal_places( info.latitude, 6 )},
                            {"lon", round_to_decimal_places( info.longitude, 6 )} } );

    // Only mark Background rows when file has foreground samples
    if( includeBackgroundMarkers && (info.sourceType == SpecUtils::SourceType::Background) )
      backgroundRowIndexes.push_back( static_cast<int>(index) );

    rows.push_back( std::move( row ) );
  }//for( timeMap )

  json result;
  result["timeSlices"] = json{ {"columns", std::move(columns)}, {"rows", std::move(rows)} };
  result["numEntries"] = static_cast<int>( timeMap.size() );
  if( !backgroundRowIndexes.empty() )
    result["backgroundRowIndexes"] = std::move( backgroundRowIndexes );
  if( !gpsByRow.empty() )
    result["gpsByRow"] = std::move( gpsByRow );

  return result;
}//executeGetTimeHistoryCountRates(...)


nlohmann::json ToolRegistry::executeSetDisplayedTimeRanges( const nlohmann::json &params, InterSpec *interspec )
{
  if( !interspec )
    throw runtime_error( "No InterSpec session available." );

  const shared_ptr<SpecMeas> fgMeas = interspec->measurment( SpecUtils::SpectrumType::Foreground );
  if( !fgMeas )
    throw runtime_error( "No foreground measurement loaded." );

  if( !fgMeas->passthrough() )
    throw runtime_error( "Foreground measurement is not passthrough/search-mode data." );

  const vector<string> detectors = interspec->detectorsToDisplay( SpecUtils::SpectrumType::Foreground );
  if( detectors.empty() )
    throw runtime_error( "No detectors selected for display." );

  // Build time map from the foreground measurement
  const vector<SampleTimeInfo> timeMap = buildSampleTimeMap( fgMeas, detectors );

  // The samples asked for of a type; an empty set to clear it, and not set if the type was not given
  const auto requested_samples = [&params, &timeMap]( const string &name ) -> std::optional<set<int>> {
    const string key = find_case_insensitive_key( name, params );
    if( !params.contains( key ) || params[key].is_null() )
      return std::nullopt;

    if( !params[key].is_string() )
      throw runtime_error( "'" + name + "' must be text with time ranges, like \"0-1.2,5-7\"." );

    const string rangeStr = SpecUtils::trim_copy( params[key].get<string>() );
    const bool is_foreground = (name == "foreground");  // which can not be cleared
    if( rangeStr.empty() && is_foreground )
      return std::nullopt;

    set<int> samples;
    if( rangeStr.empty() || ((rangeStr == "clear") && !is_foreground) )
      return samples;

    for( const pair<double, double> &range : parseTimeRanges( rangeStr ) )
    {
      const set<int> rangeSamples = timeRangeToSamples( timeMap, range.first, range.second );
      samples.insert( rangeSamples.begin(), rangeSamples.end() );
    }

    if( samples.empty() )
      throw runtime_error( "No samples found in the specified " + name + " time range(s): " + rangeStr );

    return samples;
  };//requested_samples

  // Understand everything asked for, before changing anything
  const std::optional<set<int>> fgSamples = requested_samples( "foreground" );
  const std::optional<set<int>> bgSamples = requested_samples( "background" );
  const std::optional<set<int>> secSamples = requested_samples( "secondary" );
  if( !fgSamples && !bgSamples && !secSamples )
    throw runtime_error( "At least one of 'foreground', 'background', or 'secondary' must be given." );

  json result;
  if( fgSamples )
  {
    interspec->changeDisplayedSampleNums( *fgSamples, SpecUtils::SpectrumType::Foreground );
    result["foreground"] = samplesToTimeRanges( *fgSamples, timeMap );
    result["foregroundNumSamples"] = static_cast<int>( fgSamples->size() );
  }//if( fgSamples )

  // The background and secondary are from the same file as the foreground
  const auto display_samples = [&]( const string &name, const SpecUtils::SpectrumType type, const std::optional<set<int>> &samples ){
    if( !samples )
      return;

    const Wt::WFlags<InterSpec::SetSpectrumOptions> options{};
    if( samples->empty() )
    {
      interspec->setSpectrum( nullptr, {}, type, options );
      result[name] = "cleared";
    }else
    {
      interspec->setSpectrum( fgMeas, *samples, type, options );
      result[name] = samplesToTimeRanges( *samples, timeMap );
      result[name + "NumSamples"] = static_cast<int>( samples->size() );
    }
  };//display_samples

  display_samples( "background", SpecUtils::SpectrumType::Background, bgSamples );
  display_samples( "secondary", SpecUtils::SpectrumType::SecondForeground, secSamples );

  result["status"] = "success";
  return result;
}//executeSetDisplayedTimeRanges(...)


nlohmann::json ToolRegistry::executeGetDisplayedTimeRanges( const nlohmann::json &params, InterSpec *interspec )
{
  if( !interspec )
    throw runtime_error( "No InterSpec session available." );

  const shared_ptr<SpecMeas> fgMeas = interspec->measurment( SpecUtils::SpectrumType::Foreground );
  if( !fgMeas )
    throw runtime_error( "No foreground measurement loaded." );

  if( !fgMeas->passthrough() )
    throw runtime_error( "Foreground measurement is not passthrough/search-mode data." );

  const vector<string> detectors = interspec->detectorsToDisplay( SpecUtils::SpectrumType::Foreground );
  if( detectors.empty() )
    throw runtime_error( "No detectors selected for display." );

  const vector<SampleTimeInfo> timeMap = buildSampleTimeMap( fgMeas, detectors );

  json result;

  // Foreground displayed samples
  const set<int> &fgSamples = interspec->displayedSamples( SpecUtils::SpectrumType::Foreground );
  if( !fgSamples.empty() )
    result["foreground"] = samplesToTimeRanges( fgSamples, timeMap );
  else
    result["foreground"] = nullptr;

  // Background displayed samples
  const shared_ptr<SpecMeas> bgMeas = interspec->measurment( SpecUtils::SpectrumType::Background );
  if( bgMeas )
  {
    const set<int> &bgSamples = interspec->displayedSamples( SpecUtils::SpectrumType::Background );
    if( !bgSamples.empty() )
      result["background"] = samplesToTimeRanges( bgSamples, timeMap );
    else
      result["background"] = nullptr;
  }
  else
  {
    result["background"] = nullptr;
  }

  // Secondary displayed samples
  const shared_ptr<SpecMeas> secMeas = interspec->measurment( SpecUtils::SpectrumType::SecondForeground );
  if( secMeas )
  {
    const set<int> &secSamples = interspec->displayedSamples( SpecUtils::SpectrumType::SecondForeground );
    if( !secSamples.empty() )
      result["secondary"] = samplesToTimeRanges( secSamples, timeMap );
    else
      result["secondary"] = nullptr;
  }
  else
  {
    result["secondary"] = nullptr;
  }

  // Total time range of the file
  if( !timeMap.empty() )
  {
    const double totalStart = timeMap.front().startTime;
    const double totalEnd = timeMap.back().endTime;
    result["total_time_range_start"] = rount_to_hundredth( totalStart );
    result["total_time_range_end"] = rount_to_hundredth( totalEnd );
    result["total_num_samples"] = static_cast<int>( timeMap.size() );
  }

  return result;
}//executeGetDisplayedTimeRanges(...)


void ToolRegistry::executeGetTimeChartImageAsync( const nlohmann::json &params, InterSpec *interspec,
    std::shared_ptr<LlmInteraction>, LlmConversationHistory *,
    SharedTool::AsyncCallback callback )
{
  if( !interspec )
    throw runtime_error( "No InterSpec session available." );

  // Parse parameters
  string format = "png";
  const int maxSize = get_count( params, "max_size", 0 );

  const string format_key = find_case_insensitive_key( "format", params );
  if( !format_key.empty() && params.contains( format_key ) )
  {
    format = params.at( format_key ).get<string>();
    if( format != "png" && format != "jpeg" )
      throw runtime_error( "Invalid format '" + format + "'. Must be 'png' or 'jpeg'." );
  }

  // Get highlight colors before the async call so we can describe them in the result
  string fgHighlightColor = "yellow";
  string bgHighlightColor = "green";
  {
    const std::shared_ptr<const ColorTheme> theme = interspec->getColorTheme();
    if( theme )
    {
      if( !theme->timeHistoryForegroundHighlight.isDefault() )
        fgHighlightColor = theme->timeHistoryForegroundHighlight.cssText( false );
      if( !theme->timeHistoryBackgroundHighlight.isDefault() )
        bgHighlightColor = theme->timeHistoryBackgroundHighlight.cssText( false );
    }
  }

  interspec->captureTimeChartImage( format, maxSize,
    [callback, format, fgHighlightColor, bgHighlightColor]( SpectrumChartImage::ImageResult image )
    {
      if( !image.ok() )
      {
        callback( string( "Error: Failed to capture time chart image: " )
                  + (image.error.empty() ? string( "no image was made." ) : image.error) );
        return;
      }

      const int widthPx = image.width, heightPx = image.height;

      // Build description text with actual theme colors
      ostringstream desc;
      desc << "Time history chart image captured (" << format << ", "
           << widthPx << "x" << heightPx << "). "
           << "Foreground time range is highlighted in " << fgHighlightColor
           << "; background time range (if set) is highlighted in " << bgHighlightColor << ".";

      // Build result with _image convention for extraction by LlmInterface/MCP
      json result;
      result["description"] = desc.str();
      result["_image"] = {
        {"base64Data", std::move( image.base64 )},
        {"mimeType", image.mime_type},
        {"widthPx", widthPx},
        {"heightPx", heightPx}
      };

      callback( result );
    }
  );
}//executeGetTimeChartImageAsync(...)


nlohmann::json ToolRegistry::executeGetNuclidesWithCharacteristicsInEnergyRange( const nlohmann::json& params, InterSpec* interspec )
{
  if( !interspec )
    throw std::runtime_error("No InterSpec session available.");
  
  vector<variant<const SandiaDecay::Nuclide *, const SandiaDecay::Element *, const ReactionGamma::Reaction *>> result;
  const string lower_energy_key = find_case_insensitive_key( "lowerEnergy", params );
  const string upper_energy_key = find_case_insensitive_key( "upperEnergy", params );
  const string energy_key = find_case_insensitive_key( "energy", params );
  if( params.contains(lower_energy_key) && params.contains(upper_energy_key) )
  {
    const double lower_energy = get_number( params, lower_energy_key );
    const double upper_energy = get_number( params, upper_energy_key );
    result = AnalystChecks::get_nuclides_with_characteristics_in_energy_range( lower_energy, upper_energy, interspec );
  }else if( params.contains(energy_key) )
  {
    const double energy = get_number( params, energy_key );
    result = AnalystChecks::get_characteristics_near_energy( energy, interspec );
  }else
  {
    throw std::runtime_error("Missing lowerEnergy, upperEnergy, or energy parameter");
  }
  
  json result_json = json::array();
  for( const auto &item : result )
  {
    if( std::holds_alternative<const SandiaDecay::Nuclide *>(item) )
    {
      result_json.push_back( std::get<const SandiaDecay::Nuclide *>(item)->symbol );
    }else if( std::holds_alternative<const SandiaDecay::Element *>(item) )
    {
      result_json.push_back( std::get<const SandiaDecay::Element *>(item)->symbol );
    }else if( std::holds_alternative<const ReactionGamma::Reaction *>(item) )
    {
      result_json.push_back( std::get<const ReactionGamma::Reaction *>(item)->name() );
    }
  }

  json answer = json::object();
  answer["sources"] = result_json;

  return answer;
}


nlohmann::json ToolRegistry::executeGetSourcesWithGammasNearEnergy( const nlohmann::json& params, InterSpec* interspec )
{
  if( !interspec )
    throw std::runtime_error("No InterSpec session available.");

  const double energy = get_number( params, "energy" );

  const string window_key = find_case_insensitive_key( "window", params );
  double window = 0.0;
  if( params.contains(window_key) && !params[window_key].is_null() )
  {
    window = get_number( params, window_key );
    if( window <= 0.0 )
      throw std::runtime_error( "'window' must be a positive number of keV." );
  }else
  {
    // Match the historical default of get_characteristics_near_energy(): +-FWHM at this energy.
    try
    {
      window = AnalystChecks::get_expected_fwhm( energy, interspec );
    }catch( std::exception & )
    {
    }

    if( window <= 0.0 )
      window = 0.01*energy;
  }//if( window specified ) / else

  const double lower_energy = energy - window;
  const double upper_energy = energy + window;

  const vector<variant<const SandiaDecay::Nuclide *, const SandiaDecay::Element *, const ReactionGamma::Reaction *>> found
    = AnalystChecks::get_nuclides_with_characteristics_in_energy_range( lower_energy, upper_energy, interspec );

  json sources = json::array();
  for( const variant<const SandiaDecay::Nuclide *, const SandiaDecay::Element *, const ReactionGamma::Reaction *> &item : found )
  {
    string name;
    if( std::holds_alternative<const SandiaDecay::Nuclide *>(item) )
      name = std::get<const SandiaDecay::Nuclide *>(item)->symbol;
    else if( std::holds_alternative<const SandiaDecay::Element *>(item) )
      name = std::get<const SandiaDecay::Element *>(item)->symbol;
    else if( std::holds_alternative<const ReactionGamma::Reaction *>(item) )
      name = std::get<const ReactionGamma::Reaction *>(item)->name();

    // Include the characteristic energies that fall inside the search window, so the answer is
    // actionable without requiring a follow-up lookup for each candidate.
    json energies = json::array();
    try
    {
      for( const float e : AnalystChecks::get_characteristic_gammas(name) )
      {
        if( (e >= lower_energy) && (e <= upper_energy) )
          energies.push_back( round_to_decimal_places(e, 2) );
      }
    }catch( std::exception & )
    {
    }

    sources.push_back( json{ {"name", name}, {"energies_keV", std::move(energies)} } );
  }//for( loop over found sources )

  json answer = json::object();
  answer["energy_keV"] = round_to_decimal_places( energy, 2 );
  answer["window_keV"] = round_to_decimal_places( window, 2 );

  // 511 keV is annihilation radiation, which no one nuclide is characteristic of: a nuclide whose
  //  strongest line is elsewhere (Na22's is 1274.5 keV) can still be what a 511 keV peak comes from.
  const double annihilation_energy = 510.9989;
  if( (annihilation_energy >= lower_energy) && (annihilation_energy <= upper_energy) )
  {
    char note[512] = { '\0' };
    snprintf( note, sizeof(note), "511 keV is annihilation radiation: it comes from any positron (beta+)"
      " emitter, from pair production by gammas above 1022 keV in or around the detector, and is often"
      " from an instrument's Na-22 check source (so Na22 is listed first).  The positron emitters give at"
      " least %.2g annihilation photons per decay ('annihilation_511_per_decay'); confirm one with its other"
      " lines (e.g., Na22 1274.5 keV).  Sources without that field have a real gamma line near 511 keV.",
      AnalystChecks::sm_min_annihilation_photons_per_decay );
    answer["annihilation_note"] = note;

    // Positron emitters first - Na22, the most common field cause, then by annihilation yield - then
    //  sources with a real gamma near 511 keV (e.g., Rh106's 511.86 keV).
    vector<AnalystChecks::AnnihilationSource> emitters = AnalystChecks::positron_emitters_for_annihilation( interspec );
    std::stable_sort( begin(emitters), end(emitters), []( const AnalystChecks::AnnihilationSource &a,
                                                          const AnalystChecks::AnnihilationSource &b ){
      return (a.nuclide->symbol == "Na22") && (b.nuclide->symbol != "Na22");
    } );

    json ordered = json::array();
    std::set<string> emitter_names;
    for( const AnalystChecks::AnnihilationSource &src : emitters )
    {
      emitter_names.insert( src.nuclide->symbol );

      // Keep any other characteristic energies the source has in the window
      json energies = json::array( {511.0} );
      for( const json &listed : sources )
      {
        if( listed["name"].get<string>() != src.nuclide->symbol )
          continue;
        for( const json &e : listed["energies_keV"] )
        {
          if( std::fabs( e.get<double>() - annihilation_energy ) > 1.0 )
            energies.push_back( e );
        }
      }

      ordered.push_back( json{ {"name", src.nuclide->symbol},
                               {"energies_keV", std::move(energies)},
                               {"annihilation_511_per_decay", round_to_sig_figs( src.photons511PerDecay, 3 )} } );
    }//for( positron emitters )

    for( json &listed : sources )
    {
      if( !emitter_names.count( listed["name"].get<string>() ) )
        ordered.push_back( std::move(listed) );
    }

    sources = std::move(ordered);
  }//if( 511 keV in the window )

  answer["sources"] = std::move(sources);

  return answer;
}//executeGetSourcesWithGammasNearEnergy(...)


nlohmann::json ToolRegistry::executeGetAssociatedSources( const nlohmann::json& params )
{
  const string nuclide = params.at( find_case_insensitive_key("source", params) ).get<string>();

  const shared_ptr<const MoreNuclideInfo::MoreNucInfoDb> info_db = MoreNuclideInfo::MoreNucInfoDb::instance();
  if( !info_db )
    throw std::runtime_error("No MoreNucInfoDb instance available");
    
  const MoreNuclideInfo::NucInfo *nuc_info = info_db->info(nuclide);
  if( !nuc_info )
    throw runtime_error( "No info for " + nuclide );
    
  vector<string> associated = nuc_info->m_associated;
    
  // We'll normalize assicated nuclides (e.g. return "Co60" instead of "Co-60"
  const SandiaDecay::SandiaDecayDataBase * const db = DecayDataBaseServer::database();
  if( !db )
    throw runtime_error( "Could not open sandia.decay.xml" );
    
  for( string &val : associated )
  {
    const SandiaDecay::Nuclide *nuc = db->nuclide( val );
    if( nuc )
      val = nuc->symbol;
  }
    
  return json{{"source", nuclide}, {"associatedSources", associated} };
}//nlohmann::json executeGetAssociatedSources(const nlohmann::json& params, InterSpec* interspec)


nlohmann::json ToolRegistry::executeGetSourceAnalystNotes( const nlohmann::json& params )
{
  const string nuclide = params.at( find_case_insensitive_key("source", params) ).get<string>();
  
  const shared_ptr<const MoreNuclideInfo::MoreNucInfoDb> info_db = MoreNuclideInfo::MoreNucInfoDb::instance();
  if( !info_db )
    throw std::runtime_error("No MoreNucInfoDb instance available");
    
  const MoreNuclideInfo::NucInfo *nuc_info = info_db->info(nuclide);
  if( !nuc_info || nuc_info->m_notes.empty() )
    throw runtime_error( "No info for " + nuclide );
    
  string notes = nuc_info->m_notes;
  SpecUtils::ireplace_all( notes, "\r\n", "\n" );
  
  return json{{"source", nuclide}, {"analystNotes", notes}};
}//nlohmann::json executeGetSourceAnalystNotes(const nlohmann::json& params, InterSpec* interspec)

  
nlohmann::json ToolRegistry::executeGetSourceInfo(const nlohmann::json& params, InterSpec* interspec )
{
  const string nuclide = params.at( find_case_insensitive_key("source", params) ).get<string>();
  
  nlohmann::json result;
  const SandiaDecay::SandiaDecayDataBase * const db = DecayDataBaseServer::database();
  if( !db )
    throw runtime_error( "Could not initialize nuclide DecayDataBase." );
  
  const SandiaDecay::Element * el = nullptr;
  const ReactionGamma::Reaction *rctn = nullptr;
  const SandiaDecay::Nuclide * const nuc = db->nuclide( nuclide );
  if( nuc )
  {
    result["type"] = "nuclide";
    result["symbol"] = nuc->symbol;
    result["source"] = nuc->symbol;
    result["atomicNumber"] = static_cast<int>(nuc->atomicNumber);
    result["massNumber"] = static_cast<int>(nuc->massNumber);
    result["isomerNumber"] = static_cast<int>(nuc->isomerNumber);
    result["atomicMass"] = round_to_sig_figs( nuc->atomicMass, 6 );
    result["halfLife"] = PhysicalUnits::printToBestTimeUnits(nuc->halfLife, 6);
    if( nuc->canObtainPromptEquilibrium() )
      result["promptEquilibriumHalfLife"] = PhysicalUnits::printToBestTimeUnits(nuc->promptEquilibriumHalfLife(), 6);
    if( nuc->canObtainSecularEquilibrium() )
      result["secularEquilibriumHalfLife"] = PhysicalUnits::printToBestTimeUnits(nuc->secularEquilibriumHalfLife(), 6);
    result["atomsPerGram"] = round_to_sig_figs( nuc->atomsPerGram(), 6 );
    result["activityPerGram"] = round_to_sig_figs( nuc->activityPerGram(), 6 );
    result["isStable"] = nuc->isStable();
    result["decaysToStableChildren"] = nuc->decaysToStableChildren();
    result["defaultAge"] = PhysicalUnits::printToBestTimeUnits( PeakDef::defaultDecayTime(nuc), 6 );
    
    for( const SandiaDecay::Transition *trans : nuc->decaysToChildren )
    {
      result["decays"].push_back( json{{"child", trans->child ? trans->child->symbol : ""},
        {"branchingRatio", round_to_sig_figs(trans->branchRatio, 6)},
        {"decayType", SandiaDecay::to_str(trans->mode)}}
                                 );
    }
  }//if( nuc )
  
  
  if( !nuc )
  {
    string xray_str = nuclide;
    SpecUtils::ireplace_all(xray_str, "x-ray", "");
    SpecUtils::ireplace_all(xray_str, "xray", "");
    SpecUtils::trim(xray_str);
    
    el = db->element( xray_str );
    if( el )
    {
      result["type"] = "x-ray";
      result["symbol"] = el->symbol;
      result["source"] = el->symbol;
      result["name"] = el->name;
      result["atomicNumber"] = static_cast<int>(el->atomicNumber);
      result["atomicMass"] = el->atomicMass();

      if( xray_str.size() != nuclide.size() )
        result["note"] = "When specifying a x-ray source, only use the atomic symbol (ex Fe, Pb, Cd, etc), and dont include 'x-ray', 'xray', etc.";
      
      // We wont add x-rays so this way it keeps things consistent for the LLM to have to call "source_photons" for this info
      //nlohmann::json xraysArray = nlohmann::json::array();
      //for( const SandiaDecay::EnergyIntensityPair &xray : el->xrays )
      //{
      //  nlohmann::json xrayObj;
      //  xrayObj["energy"] = xray.energy;
      //  xrayObj["intensity"] = xray.intensity;
      //  xraysArray.push_back( xrayObj );
      //}
      //result["xrays"] = xraysArray;

      // Add naturally occurring isotopes array
      nlohmann::json isotopesArray = nlohmann::json::array();
      for( const SandiaDecay::NuclideAbundancePair &iso : el->isotopes )
      {
        nlohmann::json isoObj;
        isoObj["nuclide"] = iso.nuclide ? iso.nuclide->symbol : "";
        isoObj["abundance"] = iso.abundance;
        isotopesArray.push_back( isoObj );
      }
      result["naturallyOccuringIsotopes"] = isotopesArray;
    }
  }
  
  if( !nuc && !el )
  {
    const ReactionGamma * const rctn_db = ReactionGammaServer::database();
    
    // Several targets of an element can share a reaction name (ex "Fe(n,p)" for Fe54 and Fe56)
    std::vector<const ReactionGamma::Reaction *> all_targets;
    try
    {
      std::vector<ReactionGamma::ReactionPhotopeak> possible_rctns;
      if( rctn_db )
        rctn_db->gammas( nuclide, possible_rctns );
      
      for( const ReactionGamma::ReactionPhotopeak &line : possible_rctns )
      {
        if( line.reaction
           && (std::find( begin(all_targets), end(all_targets), line.reaction ) == end(all_targets)) )
          all_targets.push_back( line.reaction );
      }
      
      if( !all_targets.empty() ) // The first reaction found describes them all, except for the target
        rctn = all_targets.front();
    }catch( std::exception & )
    {
      // Happens for example when there isnt an opening and closing paranthesis in the string
    }
    
    if( rctn )
    {
      result["type"] = "reaction";
      result["name"] = rctn->name();
      result["source"] = rctn->name();
      if( !rctn->remark.empty() )
        result["remark"] = rctn->remark;
      if( !rctn->conditions.empty() )
        result["conditions"] = rctn->conditions;  //what the yields assume (neutron spectrum, alpha energy, ...)
      if( rctn->yield_100_cross_section > 0.0f )  //puts the relative yields of different targets on one scale
        result["crossSectionOfYield100_barns"] = rctn->yield_100_cross_section;
      if( !rctn->sources.empty() )
      {
        nlohmann::json references = nlohmann::json::array();
        for( const ReactionGamma::DataSource * const src : rctn->sources )
          references.push_back( src->citation + (src->url.empty() ? string() : (" " + src->url)) );
        result["references"] = std::move(references);
      }
      
      if( rctn->targetNuclide )
        result["targetNuclide"] = rctn->targetNuclide->symbol;
      if( rctn->targetElement )
        result["targetElement"] = rctn->targetElement->symbol;
      if( rctn->productNuclide )
        result["productNuclide"] = rctn->productNuclide->symbol;
      
      if( all_targets.size() > 1 )
      {
        nlohmann::json targets = nlohmann::json::array();
        for( const ReactionGamma::Reaction * const target : all_targets )
        {
          nlohmann::json target_obj;
          if( target->targetNuclide )
            target_obj["targetNuclide"] = target->targetNuclide->symbol;
          if( target->productNuclide )
            target_obj["productNuclide"] = target->productNuclide->symbol;
          if( !target->remark.empty() )
            target_obj["remark"] = target->remark;
          targets.push_back( std::move(target_obj) );
        }
        result["targets"] = std::move(targets);  //the data has a separate list of lines for each
      }//if( all_targets.size() > 1 )
      
      switch( rctn->type )
      {
        case ReactionType::AlphaNeutron:    //gammas produced by alpha,n sources; X(a,n).
          result["process"] = "alpha-neutron";
          result["processDescription"] = "nucleus + alpha -> nucleus_{+2p+1n} + n + gammas";
          break;
        case ReactionType::NeutronAlpha:    //gammas produced by n,alpha sources; X(n,a).  ex. B10 + neutron -> Li7 + alpha + gammas
          result["process"] = "neutron-alpha";
          result["processDescription"] = "nucleus + neutron -> nucleus_{-2p-1n} + alpha + gammas";
          break;
        case ReactionType::AlphaProton:     //gammas produced by alpha,p sources; X(a,p).  ex. N14 + alpha -> O17 + proton + gammas
          result["process"] = "alpha-proton";
          result["processDescription"] = "nucleus + alpha -> nucleus_{+1p+2n} + proton + gammas";
          break;
        case ReactionType::NeutronCapture:
          result["process"] = "neutron capture";
          result["processDescription"] = "nucleus + neutron -> nucleus_{+1n} + gammas";
          break;
        case ReactionType::NeutronInelasticScatter:
          result["process"] = "neutron inelastic scatter";
          result["processDescription"] = "nucleus + neutron -> nucleus + neutron + gammas";
          break;
        case ReactionType::AlphaInelasticScatter:
          result["process"] = "alpha inelastic scatter";
          result["processDescription"] = "nucleus + alpha -> nucleus + alpha + gammas";
          break;
        case ReactionType::AnnihilationReaction:
          result["process"] = "Annihilation";
          result["processDescription"] = "gamma -> two 511 keV gammas";
          break;
        case ReactionType::NeutronProton:   //gammas produced by fast-neutron n,p reactions; X(n,p).  ex. Ca40 + neutron -> K40 + proton + gammas
          result["process"] = "neutron-proton";
          result["processDescription"] = "nucleus + fast neutron -> nucleus_{-1p+1n} + proton + gammas";
          break;
        case ReactionType::NumReactionType:
          break;
      };//switch( rctn->type )
    }//if( rctn )
  }//if( !nuc && !el )
  
  
  if( !nuc && !el && !rctn )
    throw runtime_error( "Source '" + nuclide + "' is not a valid nuclide, x-ray element, or reaction." );
  
  try
  {
    const nlohmann::json associated = ToolRegistry::executeGetAssociatedSources( params );
    if( associated.contains("associatedSources") )
      result["associatedSources"] = associated["associatedSources"];
  }catch( std::exception & )
  {
  }
  
  try
  {
    const nlohmann::json analystNotes = ToolRegistry::executeGetSourceAnalystNotes( params );
    if( analystNotes.contains("analystNotes") )
      result["analystNotes"] = analystNotes["analystNotes"];
  }catch( std::exception & )
  {
  }

  try
  {
    nlohmann::json sourceCatagories;
    
    if( nuc )
      sourceCatagories = source_categories( nuc, interspec );
    else if( el )
      sourceCatagories = source_categories( el, interspec );
    else if( rctn )
      sourceCatagories = source_categories( rctn, interspec );
    
    if( !sourceCatagories.empty() )
    {
      assert( sourceCatagories.is_array() );
      result["sourceCatagories"] = sourceCatagories;
    }
  }catch( std::exception & )
  {
  }


  return result;
}//nlohmann::json executeGetSourceInfo(const nlohmann::json& params, InterSpec* interspec )

nlohmann::json ToolRegistry::executeGetNuclideDecayChain(const nlohmann::json& params )
{
  const string nuclide = params.at( find_case_insensitive_key("nuclide", params) ).get<string>();

  nlohmann::json result;
  const SandiaDecay::SandiaDecayDataBase * const db = DecayDataBaseServer::database();
  if( !db )
    throw std::runtime_error( "Could not initialize nuclide DecayDataBase." );
  
  const SandiaDecay::Nuclide * const nuc = db->nuclide( nuclide );
  if( !nuc )
    throw std::runtime_error( "Nuclide '" + nuclide + "' is not a valid nuclide." );
  
  const vector<const SandiaDecay::Nuclide *> descendants = nuc->descendants();
  for( const SandiaDecay::Nuclide * const kid : descendants )
  {
    nlohmann::json kid_info;
    kid_info["nuclide"] = kid->symbol;
    kid_info["halfLife"] = PhysicalUnits::printToBestTimeUnits(kid->halfLife, 6);

    for( const SandiaDecay::Transition *trans : kid->decaysToChildren )
    {
      kid_info["decays"].push_back( json{{"child", trans->child ? trans->child->symbol : ""},
        {"branchingRatio", round_to_sig_figs(trans->branchRatio, 4)},
        {"decayType", SandiaDecay::to_str(trans->mode)}}
      );
    }
    
    result.push_back( std::move(kid_info) );
  }//for( const SandiaDecay::Nuclide * const kid : descendants )
  
  nlohmann::json answer = nlohmann::json::object();
  answer["Parent"] = nuc->symbol;
  answer["DecayChain"] = std::move(result);
  
  return answer;
}//nlohmann::json ToolRegistry::executeGetNuclideDecayChain(const nlohmann::json& params )


namespace
{
  /** The time zone that a date with a time of day ends with, like "Z", "-05:00", or "EST", in upper case; empty if it has none.
   AppUtils::time_from_user_text(...) ignores it.
   */
  string time_zone_text( const string &date )
  {
    // The time of day, up to the first character of the time zone
    static const std::regex time_regex( R"((\d:\d{2}(:\d{2}([.,]\d+)?)?|\d{8}[T ]\d{4}(\d{2}([.,]\d+)?)?)\s*([AP]M)?\s*(?![AP]M)[A-Z+-])",
                                        std::regex::ECMAScript | std::regex::icase );
    std::smatch match;
    if( !std::regex_search( date, match, time_regex ) )
      return "";

    string zone = SpecUtils::trim_copy( date.substr( match.position() + match.length() - 1 ) );
    SpecUtils::to_upper_ascii( zone );
    return zone;
  }//time_zone_text(...)


  /** How far a time zone, from #time_zone_text, is ahead of UTC.  Throws if it is not UTC, or an offset from it. */
  std::chrono::minutes time_zone_offset( const string &zone )
  {
    static const std::regex offset_regex( R"((UTC|GMT)?\s*([+-])(\d{1,2})(:?([0-5]\d))?)" );

    if( (zone == "Z") || (zone == "UTC") || (zone == "GMT") )
      return std::chrono::minutes( 0 );

    std::smatch match;
    if( !std::regex_match( zone, match, offset_regex ) || (std::stoi( match[3].str() ) > 14) )
      throw runtime_error( "The time zone '" + zone + "' is not understood; please give the dates with 'Z', or an offset from UTC"
                           " like '-05:00', at their end, or both without a time zone." );

    const int minutes = 60*std::stoi( match[3].str() ) + (match[5].matched ? std::stoi( match[5].str() ) : 0);
    return std::chrono::minutes( (match[2].str() == "-") ? -minutes : minutes );
  }//time_zone_offset(...)
}//namespace


nlohmann::json ToolRegistry::executeDecayCalculator( const nlohmann::json &params )
{
  using namespace std;

  const SandiaDecay::SandiaDecayDataBase * const db = DecayDataBaseServer::database();
  if( !db )
    throw runtime_error( "Could not initialize nuclide DecayDataBase." );

  // Parse nuclide
  const string nucStr = params.at( find_case_insensitive_key( "nuclide", params ) ).get<string>();
  const SandiaDecay::Nuclide * const nuc = db->nuclide( nucStr );
  if( !nuc )
    throw runtime_error( "'" + nucStr + "' is not a valid nuclide." );

  // Parse activity
  const string actStr = params.at( find_case_insensitive_key( "activity", params ) ).get<string>();
  const double activity = PhysicalUnits::stringToActivity( PhysicalUnits::removeThousandsCommas( actStr ) );
  if( activity <= 0.0 )
    throw runtime_error( "Activity must be positive, got: '" + actStr + "'." );

  // Parse initial age (optional)
  double initialAge = 0.0;
  {
    const string ageKey = find_case_insensitive_key( "initial_age", params );
    if( params.contains( ageKey ) && !params[ageKey].is_null() )
    {
      const string ageStr = params[ageKey].get<string>();
      if( !ageStr.empty() )
        initialAge = PhysicalUnits::stringToTimeDurationPossibleHalfLife( PhysicalUnits::removeThousandsCommas( ageStr ), nuc->halfLife );
      if( initialAge < 0.0 )
        throw runtime_error( "initial_age must be non-negative, got: '" + ageStr + "'." );
    }
  }

  // Determine time span
  double timeSpan = 0.0;
  string timeZoneNote;
  json datesUsed;

  const string durKey = find_case_insensitive_key( "time_duration", params );
  const string startKey = find_case_insensitive_key( "start_date", params );
  const string endKey = find_case_insensitive_key( "end_date", params );

  const bool hasDuration = params.contains( durKey ) && !params[durKey].is_null()
                           && !(params[durKey].is_string() && params[durKey].get<string>().empty());
  const bool hasStartDate = params.contains( startKey ) && !params[startKey].is_null()
                            && !(params[startKey].is_string() && params[startKey].get<string>().empty());
  const bool hasEndDate = params.contains( endKey ) && !params[endKey].is_null()
                          && !(params[endKey].is_string() && params[endKey].get<string>().empty());

  if( hasDuration )
  {
    const string durStr = params[durKey].get<string>();
    timeSpan = PhysicalUnits::stringToTimeDurationPossibleHalfLife( PhysicalUnits::removeThousandsCommas( durStr ), nuc->halfLife );
  }
  else if( hasStartDate || hasEndDate )
  {
    // An omitted date is today
    const string startStr = hasStartDate ? params[startKey].get<string>() : string("today");
    const string endStr = hasEndDate ? params[endKey].get<string>() : string("today");

    const auto parse_date = []( const string &str ) -> SpecUtils::time_point_t {
      string text = SpecUtils::trim_copy( str );
      if( SpecUtils::iequals_ascii( text, "today" ) || SpecUtils::iequals_ascii( text, "now" ) )
        text = Wt::WLocalDateTime::currentServerDateTime().toString( "yyyy-MM-dd" ).toUTF8();
      return AppUtils::time_from_user_text( text );
    };

    const SpecUtils::time_point_t startTime = parse_date( startStr );
    const SpecUtils::time_point_t endTime = parse_date( endStr );

    const string expected = "'; it must be like 2024-01-15, or 2024-01-15T10:30:00, with a time from 00:00:00 to 23:59:59.";
    if( SpecUtils::is_special( startTime ) )
      throw runtime_error( "Could not parse start_date: '" + startStr + expected );
    if( SpecUtils::is_special( endTime ) )
      throw runtime_error( "Could not parse end_date: '" + endStr + expected );

    auto duration = endTime - startTime;

    // The times are as written, so if they are for different time zones, account for that.
    const string startZone = time_zone_text( startStr ), endZone = time_zone_text( endStr );
    if( startZone.empty() != endZone.empty() )
      timeZoneNote = "Only one of start_date and end_date has a time zone, so it was ignored, and both were taken to be in the same one.";
    else if( startZone != endZone )
      duration -= time_zone_offset( endZone ) - time_zone_offset( startZone );

    timeSpan = chrono::duration<double>( duration ).count() * PhysicalUnits::second;
    datesUsed = json{ {"start_date", SpecUtils::to_extended_iso_string( startTime ).substr( 0, 10 )},
                      {"end_date", SpecUtils::to_extended_iso_string( endTime ).substr( 0, 10 )} };
  }
  else
  {
    throw runtime_error( "Either 'time_duration', or 'start_date' and/or 'end_date', must be provided." );
  }

  if( timeSpan == 0.0 )
    throw runtime_error( "Time span must be non-zero." );

  const double absTimeSpan = fabs( timeSpan );
  const bool isBackDecay = (timeSpan < 0.0);

  // Parse include_progeny (optional, default false, ignored for back-decay)
  const bool includeProgeny = get_boolean( params, "include_progeny", false );

  // Create the mixture and perform decay
  SandiaDecay::NuclideMixture mixture;

  if( isBackDecay )
  {
    // Back-decay: compute what initial activity was needed to yield specified activity now
    const double decrease_factor = std::exp( timeSpan * nuc->decayConstant() );
    const double initial_activity = activity / decrease_factor;

    if( IsNan( initial_activity ) || IsInf( initial_activity )
       || (initial_activity < std::numeric_limits<float>::epsilon()) )
    {
      throw runtime_error( "Duration of " + PhysicalUnits::printToBestTimeUnits( absTimeSpan )
                          + " is too long for back-decay of " + nuc->symbol
                          + " (half-life " + PhysicalUnits::printToBestTimeUnits( nuc->halfLife ) + ")." );
    }

    if( initialAge > DBL_EPSILON )
      mixture.addAgedNuclideByActivity( nuc, initial_activity, initialAge );
    else
      mixture.addNuclideByActivity( nuc, initial_activity );
  }
  else
  {
    // Forward decay
    if( initialAge > DBL_EPSILON )
      mixture.addAgedNuclideByActivity( nuc, activity, initialAge );
    else
      mixture.addNuclideByActivity( nuc, activity );
  }

  // Build result JSON
  nlohmann::json result;
  result["nuclide"] = nuc->symbol;
  result["input_activity"] = actStr;
  result["half_life"] = PhysicalUnits::printToBestTimeUnits( nuc->halfLife, 4 );
  result["direction"] = isBackDecay ? "back_decay" : "forward";
  result["time_span"] = PhysicalUnits::printToBestTimeUnits( absTimeSpan, 4 );
  if( !timeZoneNote.empty() )
    result["note"] = timeZoneNote;
  if( !datesUsed.is_null() )
    result.update( datesUsed );

  if( initialAge > DBL_EPSILON )
    result["initial_age"] = PhysicalUnits::printToBestTimeUnits( initialAge, 4 );

  // For back-decay, show the computed initial activities at t=0
  if( isBackDecay )
  {
    const vector<SandiaDecay::NuclideActivityPair> initActivities = mixture.activity( 0.0 );
    nlohmann::json initArray = nlohmann::json::array();
    for( const SandiaDecay::NuclideActivityPair &nap : initActivities )
    {
      if( !nap.nuclide || (nap.activity < 1.0E-15) )
        continue;

      nlohmann::json entry;
      entry["nuclide"] = nap.nuclide->symbol;
      if( IsInf( nap.nuclide->halfLife ) )
        entry["activity"] = "stable";
      else
        entry["activity"] = PhysicalUnits::printToBestActivityUnits( nap.activity, 4, true );
      entry["half_life"] = PhysicalUnits::printToBestTimeUnits( nap.nuclide->halfLife, 4 );
      initArray.push_back( std::move( entry ) );
    }
    result["initial_activities"] = std::move( initArray );
  }//if( isBackDecay )

  // Show the activities after the decay period
  {
    vector<SandiaDecay::NuclideActivityPair> finalActivities = mixture.activity( absTimeSpan );
    std::stable_sort( begin(finalActivities), end(finalActivities),
      []( const SandiaDecay::NuclideActivityPair &lhs, const SandiaDecay::NuclideActivityPair &rhs ){
        return lhs.activity > rhs.activity;
    } );

    // Deep in a long decay chain, activities can be some 1E-20 of the parent's; count those, rather than list them
    const double min_activity = finalActivities.empty() ? 0.0 : (1.0E-12 * finalActivities.front().activity);
    size_t num_negligible = 0;

    nlohmann::json finalArray = nlohmann::json::array();
    for( const SandiaDecay::NuclideActivityPair &nap : finalActivities )
    {
      if( !nap.nuclide || (nap.activity < 1.0E-15) )
        continue;

      if( (nap.activity < min_activity) && (nap.nuclide != nuc) && !IsInf( nap.nuclide->halfLife ) )
      {
        num_negligible += (isBackDecay || includeProgeny);
        continue;
      }

      // For forward decay, skip progeny unless includeProgeny is set
      if( !isBackDecay && !includeProgeny && (nap.nuclide != nuc) )
        continue;

      nlohmann::json entry;
      entry["nuclide"] = nap.nuclide->symbol;
      if( IsInf( nap.nuclide->halfLife ) )
      {
        entry["activity"] = "stable";
      }else
      {
        entry["activity"] = PhysicalUnits::printToBestActivityUnits( nap.activity, 4, true );
        entry["activity_si"] = PhysicalUnits::printToBestActivityUnits( nap.activity, 4, false );
      }
      entry["half_life"] = PhysicalUnits::printToBestTimeUnits( nap.nuclide->halfLife, 4 );
      finalArray.push_back( std::move( entry ) );
    }
    result["final_activities"] = std::move( finalArray );
    if( num_negligible )
      result["progeny_below_1E-12_not_listed"] = num_negligible;
  }

  return result;
}//nlohmann::json ToolRegistry::executeDecayCalculator(...)


nlohmann::json ToolRegistry::executeGetAutomatedRiidId(const nlohmann::json& params, InterSpec* interspec)
{
  if( !interspec )
    throw std::runtime_error("No InterSpec session available.");

  const SandiaDecay::SandiaDecayDataBase * const db = DecayDataBaseServer::database();
  if( !db )
    throw std::runtime_error("Could not initialize nuclide DecayDataBase.");
  

  std::shared_ptr<SpecMeas> meas = interspec->measurment( SpecUtils::SpectrumType::Foreground );
  if( !meas )
    throw std::runtime_error("No foreground spectrum loaded.");
  
  nlohmann::json result;

  shared_ptr<const SpecUtils::DetectorAnalysis> riid_ana = meas->detectors_analysis();
  
  if( riid_ana )
  {
    vector<pair<string, string>> riid_nucs;  //<description, nuclide>
  
    for( const SpecUtils::DetectorAnalysisResult &res : riid_ana->results_ )
    {
      if( res.nuclide_.empty() || res.isEmpty() )
        continue;
  
      auto pos = std::find_if(riid_nucs.begin(), riid_nucs.end(),
          [&res](const auto& v) { return v.first == res.nuclide_; });
      if( pos != riid_nucs.end() )
        continue;
  
      string nuc_name = res.nuclide_;
  
      const SandiaDecay::Nuclide *nuc = db->nuclide(nuc_name);
      if( !nuc )
      {
        vector<string> fields;
        SpecUtils::split(fields, nuc_name, " \t,");
        for( const auto &v : fields )
        {
          nuc = db->nuclide(v);
          if( nuc )
          {
            nuc_name = v;
            break;
          }
        }//for( const auto &v : fields )
      }//if( !nuc )
  
      riid_nucs.push_back( {res.nuclide_, nuc ? nuc->symbol : ""} );
    }//for( loop over RIID results )

    if( riid_nucs.empty() )
    {
      result["detectorSystemId"]["description"] = "No nuclides found.";
    }else
    {
      result["detectorSystemId"]["description"] = riid_ana? riid_ana->algorithm_name_ : "On-board RIID algorithm";
      for( const auto &v : riid_nucs )
        result["detectorSystemId"]["nuclides"].push_back( v.second.empty() ? v.first : v.second );
    }
  }else
  {
    result["detectorSystemId"]["description"] = "No ID algorithm present.";
  }//if( riid_ana )


  const ReferencePhotopeakDisplay * const refWidget = interspec->referenceLinesWidget();
  if( refWidget )
  {
    shared_ptr<const ExternalRidResults> riid = refWidget->currentExternalRidResults();
    
    if( riid && !riid->isotopes.empty() )
    {
      result["externalRiidTool"]["description"] = riid->algorithmName;
      for( const ExternalRidIsotope &v : riid->isotopes )
        result["externalRiidTool"]["nuclides"].push_back( v.name );
    }
  }//if( refWidget )

  return result;
}//nlohmann::json executeGetAutomatedRiidId(const nlohmann::json& params, InterSpec* interspec)

nlohmann::json ToolRegistry::executeFitPeaksForNuclide(const nlohmann::json& params, InterSpec* interspec)
{
  if( !interspec )
    throw std::runtime_error("No InterSpec session available.");
  
  // Parse parameters into FitPeaksForNuclideOptions
  AnalystChecks::FitPeaksForNuclideOptions options;
  from_json(params, options);

  // Call the AnalystChecks function to perform the actual peak fitting
  const AnalystChecks::FitPeaksForNuclideStatus result = AnalystChecks::fit_peaks_for_nuclides( options, interspec );

  shared_ptr<const SpecUtils::Measurement> meas;
  if( interspec )
    meas = interspec->displayedHistogram( options.specType );
  
  // Convert the result to JSON and return
  json result_json;
  to_json( result_json, result, meas );
  add_background_level_peaks( result_json, result.fitPeaks, options.specType, interspec );
  
  return result_json;
}//nlohmann::json executeFitPeaksForNuclide(const nlohmann::json& params, InterSpec* interspec)


nlohmann::json ToolRegistry::executeGetCountsInEnergyRange( const nlohmann::json &params, InterSpec *interspec )
{
  if( !interspec )
    throw std::runtime_error( "No InterSpec session available." );

  const string ranges_key = find_case_insensitive_key( "ranges", params );
  if( params.contains(ranges_key) && params[ranges_key].is_array() && !params[ranges_key].empty() )
  {
    // Gross counts of each range, as a table
    json columns = json::array( { "lowerEnergy", "upperEnergy", "foregroundCounts", "foregroundCps" } );
    json rows = json::array();
    for( const json &range : params[ranges_key] )
    {
      if( !range.is_array() || (range.size() != 2) )
        throw runtime_error( "Each of 'ranges' must be a [lower, upper] pair of energies in keV, e.g."
                             " [[640, 680], [1440, 1480]]." );
      const double lower = std::min( get_double( range[0] ), get_double( range[1] ) );
      const double upper = std::max( get_double( range[0] ), get_double( range[1] ) );

      const AnalystChecks::SpectrumCountsInEnergyRange counts
                              = AnalystChecks::get_counts_in_energy_range( lower, upper, 1, interspec );
      json row = json::array( { rount_to_hundredth( counts.lower_energy ), rount_to_hundredth( counts.upper_energy ),
                                format_count_value( counts.foreground_counts ),
                                LlmTools::compact_rate( counts.foreground_cps ) } );

      const auto add_other = [&row, &columns, &rows]( const auto &info, const string &name ){
        if( !info )
          return;
        if( rows.empty() )
        {
          columns.push_back( name + "Counts" );
          columns.push_back( name + "Cps" );
          columns.push_back( "sigmaAbove" + string( 1, static_cast<char>( std::toupper( name.front() ) ) ) + name.substr( 1 ) );
        }
        row.push_back( format_count_value( info->counts ) );
        row.push_back( LlmTools::compact_rate( info->cps ) );
        row.push_back( rount_to_hundredth( info->num_sigma_rel_foreground ) );
      };//add_other lambda

      add_other( counts.background_info, "background" );
      add_other( counts.secondary_info, "secondary" );
      rows.push_back( std::move(row) );
    }//for( const json &range : params[ranges_key] )

    return json{ {"columns", std::move(columns)}, {"rows", std::move(rows)} };
  }//if( several ranges )

  if( !params.contains( find_case_insensitive_key( "lowerEnergy", params ) )
     || !params.contains( find_case_insensitive_key( "upperEnergy", params ) ) )
    throw runtime_error( "Give either 'lowerEnergy' and 'upperEnergy', or 'ranges'." );

  const double lowerEnergy = get_number( params, "lowerEnergy" );
  const double upperEnergy = get_number( params, "upperEnergy" );
  if( upperEnergy < lowerEnergy )
    throw runtime_error( "lowerEnergy is larger than upperEnergy" );

  const int maxChannels = get_count( params, "maxChannels", 1 );

  const AnalystChecks::SpectrumCountsInEnergyRange result
    = AnalystChecks::get_counts_in_energy_range( lowerEnergy, upperEnergy, maxChannels, interspec );

  json result_json;
  to_json( result_json, result );

  return result_json;
}//executeGetCountsInEnergyRange(...)

nlohmann::json ToolRegistry::executeGetExpectedFwhm(const nlohmann::json& params, InterSpec* interspec)
{
  if (!interspec)
    throw std::runtime_error("No InterSpec session available.");

  const double energy = get_number( params, "energy" );

  string source;
  const float fwhm = AnalystChecks::get_expected_fwhm( energy, interspec, &source );
  
  json result;
  result["energy"] = round_to_decimal_places( energy, 2 );
  result["fwhm"] = round_to_decimal_places( fwhm, 3 );
  result["fwhmSource"] = source;
  return result;
}//nlohmann::json executeGetExpectedFwhm(const nlohmann::json& params, InterSpec* interspec)

namespace
{
  /** Adds `sideChannelChi2PerDof`, `peakFitCrossCheck`, and (when there is a reason to doubt the
   straight-line continuum) `continuumWarning` to a currie_mda_calc result.
   */
  void add_currie_continuum_checks( json &result_json, const DetectionLimitCalc::CurrieMdaResult &result,
                                    const float fwhm, InterSpec *interspec )
  {
    const shared_ptr<const SpecUtils::Measurement> &spec = result.input.spectrum;
    if( !spec || (result.side_channel_dof <= 0) )
      return;

    const double energy = result.input.gamma_energy;
    vector<string> warnings;
    char buffer[512] = { '\0' };

    const double chi2 = result.side_channel_chi2;
    const int dof = result.side_channel_dof;
    const double chi2_per_dof = chi2 / dof;
    result_json["sideChannelChi2PerDof"] = round_to_sig_figs( chi2_per_dof, 3 );

    // A shape problem that could not change the decision - e.g., the tails of a strong peak at the
    //  energy - still biases the net counts, so is still reported, but as being about the counts.
    const double cont_uncert = result.estimated_peak_continuum_uncert * std::sqrt( std::max( 1.0, chi2_per_dof ) );
    const double decision_margin = std::fabs( result.source_counts - result.decision_threshold );
    const bool decision_robust = (decision_margin > std::max( 3.0*cont_uncert,
                                                              0.25*result.estimated_peak_continuum_counts ));
    const bool clearly_present = decision_robust && (result.source_counts > result.decision_threshold);

    const double region_lower = spec->gamma_channel_lower( result.first_lower_continuum_channel );
    const double region_upper = spec->gamma_channel_upper( result.last_upper_continuum_channel );

    vector<shared_ptr<const PeakDef>> peaks;
    try
    {
      AnalystChecks::DetectedPeaksOptions peak_opts;
      peak_opts.specType = SpecUtils::SpectrumType::Foreground;
      peaks = AnalystChecks::detected_peaks( peak_opts, interspec ).peaks;
    }catch( std::exception & )
    {
    }

    // (1) Do the side channels follow a straight line?
    double p_value = 1.0;
    try
    {
      const boost::math::chi_squared_distribution<double> dist( dof );
      p_value = boost::math::cdf( boost::math::complement( dist, std::max( chi2, 0.0 ) ) );
    }catch( std::exception & )
    {
    }

    const double max_ok_chi2_per_dof = 4.0;
    if( (chi2_per_dof > max_ok_chi2_per_dof) || ((p_value < 0.01) && !decision_robust) )
    {
      // The likely cause: the strongest peak whose tails reach the side channels, if it is strong
      //  compared to the continuum there.
      const double side_counts_per_channel = (result.lower_continuum_counts_sum + result.upper_continuum_counts_sum)
                                    / std::max( 1.0, static_cast<double>( 2 + result.last_lower_continuum_channel
                                                                          - result.first_lower_continuum_channel
                                                                          + result.last_upper_continuum_channel
                                                                          - result.first_upper_continuum_channel ) );
      shared_ptr<const PeakDef> tail_peak;
      for( const shared_ptr<const PeakDef> &p : peaks )
      {
        if( !p || !p->gausPeak() )
          continue;
        const bool reaches = ((p->mean() + 2.0*p->fwhm()) >= region_lower) && ((p->mean() - 2.0*p->fwhm()) <= region_upper);
        if( reaches && (p->peakArea() > 10.0*side_counts_per_channel)
            && (!tail_peak || (p->peakArea() > tail_peak->peakArea())) )
          tail_peak = p;
      }

      if( tail_peak )
      {
        const bool at_energy = (std::fabs( tail_peak->mean() - energy ) < tail_peak->fwhm());
        snprintf( buffer, sizeof(buffer), "the side channels do not follow a straight line (chi2/dof = %.3g), as the"
                  " tails of the %s %.2f keV peak (%.0f counts) reach into them, so the straight-line continuum is"
                  " biased high (and the net counts low)", chi2_per_dof, (at_energy ? "strong" : "neighbouring strong"),
                  tail_peak->mean(), tail_peak->peakArea() );
      }else
      {
        snprintf( buffer, sizeof(buffer), "the side channels do not follow a straight line (chi2/dof = %.3g, p = %.2g),"
                  " so the continuum likely has a step or curvature there", chi2_per_dof, p_value );
      }
      warnings.push_back( buffer );
    }//if( side channels are not on a line )

    // (2) Is a prominent peak's backscatter peak or Compton edge in the ROI or side bands?
    try
    {
      const double half_span = std::max( energy - region_lower, region_upper - energy );
      const vector<AnalystChecks::ComptonKinematicParent> parents
                     = AnalystChecks::compton_kinematic_parents( energy, half_span, peaks, spec );
      for( const AnalystChecks::ComptonKinematicParent &parent : parents )
      {
        if( decision_robust || (parent.prominence < 0.1) )
          continue;

        const bool edge_in = (parent.comptonEdgeEnergy >= region_lower) && (parent.comptonEdgeEnergy <= region_upper);
        snprintf( buffer, sizeof(buffer), "the %s of the %.2f keV peak (%.1f keV) %s",
                  edge_in ? "Compton edge" : "backscatter region",
                  parent.parentEnergy, edge_in ? parent.comptonEdgeEnergy : parent.backscatterEnergy,
                  edge_in ? "is in the ROI or side channels, so the continuum has a step there"
                          : "overlaps the ROI or side channels, so the continuum is not a straight line there" );
        warnings.push_back( buffer );
        break;
      }//for( loop over Compton parents )
    }catch( std::exception & )
    {
    }

    // (3) Does a Gaussian of the expected width, fit at exactly this energy with a curved continuum,
    //  show a peak?
    try
    {
      vector<pair<double,double>> neighbours;
      for( const shared_ptr<const PeakDef> &p : peaks )
      {
        if( !p || !p->gausPeak() )
          continue;
        const double de = fabs( p->mean() - energy );
        if( (de >= 0.5*fwhm) && (de <= (2.0*fwhm + 1.5*p->fwhm())) )
          neighbours.push_back( { p->mean(), p->fwhm() } );
      }

      const FitPeaksForNuclides::detail::FixedShapePeakFit fit
                  = FitPeaksForNuclides::detail::fixed_shape_peak_fit( spec, energy, fwhm, neighbours );
      if( fit.valid && (fit.area_uncert > 0.0) )
      {
        const double nsigma = fit.area / fit.area_uncert;
        result_json["peakFitCrossCheck"] = json{
          {"netCounts", round_to_sig_figs( fit.area, 3 )},
          {"netCountsUncert", round_to_sig_figs( fit.area_uncert, 2 )},
          {"numSigma", round_to_sig_figs( nsigma, 2 )},
          {"description", "Gaussian of FWHM fwhmUsed_keV fixed at this energy, fit with a quadratic continuum"
                          " over +-2 FWHM"}
        };

        const bool peak_present = (result.source_counts > result.decision_threshold);
        if( peak_present && (nsigma < 2.0) )
        {
          snprintf( buffer, sizeof(buffer), "a Gaussian fit at this energy with a curved continuum gives only"
                    " %.3g +- %.2g counts (%.2g sigma)", fit.area, fit.area_uncert, nsigma );
          warnings.push_back( buffer );
        }
      }//if( fit.valid )
    }catch( std::exception & )
    {
    }

    if( !warnings.empty() )
    {
      string warning = clearly_present ? "The straight-line continuum estimate is biased here: "
                                       : "The straight-line continuum estimate is unreliable here: ";
      for( size_t i = 0; i < warnings.size(); ++i )
        warning += (i ? "; " : "") + warnings[i];
      warning += clearly_present
                 ? ".  The peak is clearly present; this is about the accuracy of its net counts (a peak fit,"
                   " e.g. add_analysis_peak, measures them better)."
                 : ".  Treat peakPresentInData and the counts as unreliable; check the spectrum around the energy.";
      result_json["continuumWarning"] = warning;
    }
  }//add_currie_continuum_checks(...)
}//namespace


nlohmann::json ToolRegistry::executeCurrieMdaCalc(const nlohmann::json& params, InterSpec* interspec)
{
  if (!interspec)
    throw std::runtime_error("No InterSpec session available.");

  shared_ptr<const SpecUtils::Measurement> spectrum = interspec->displayedHistogram(SpecUtils::SpectrumType::Foreground);
  if (!spectrum)
    throw std::runtime_error("No foreground spectrum loaded");

  // Parse basic parameters
  const double energy = get_number( params, find_case_insensitive_key("energy", params) );
  const double detection_probability = get_number( params, find_case_insensitive_key("detectionProbability", params), 0.95 );
  const float additional_uncertainty = static_cast<float>( get_number( params, find_case_insensitive_key("additionalUncertainty", params), 0.0 ) );
  const bool assert_background_spectrum = get_boolean( params, find_case_insensitive_key("assertBackgroundSpectrum", params), false );

  // Parse optional nuclide, distance, age, and shielding parameters
  const SandiaDecay::Nuclide *nuclide = nullptr;
  double distance = -1.0;
  double age = -1.0;
  double branch_ratio = 0.0;
  double shield_transmission = 1.0;
  bool has_nuclide = false;
  bool has_distance = false;
  bool has_shielding = false;

  const string nuclide_key = find_case_insensitive_key( "nuclide", params );
  if( LlmTools::is_given( params, nuclide_key ) )
  {
    if( !params[nuclide_key].is_string() )
      throw runtime_error( "'nuclide' must be text, like 'Cs137' (received " + params[nuclide_key].dump() + ")." );

    string nuclide_str = params[nuclide_key].get<string>();
    SpecUtils::trim( nuclide_str );
    if( !nuclide_str.empty() )
    {
      const SandiaDecay::SandiaDecayDataBase * const db = DecayDataBaseServer::database();
      if( !db )
        throw runtime_error( "Could not initialize nuclide DecayDataBase." );
      
      nuclide = db->nuclide( nuclide_str );
      if( !nuclide )
        throw runtime_error( "Could not find nuclide '" + nuclide_str + "' in decay database." );
      
      has_nuclide = true;
    }
  }

  const std::optional<double> given_distance = LlmTools::get_length( params, find_case_insensitive_key( "distance", params ) );
  if( given_distance )
  {
    distance = *given_distance;
    has_distance = true;
  }

  // Get expected FWHM for the energy (needed for ROI width and branch ratio calculation)
  float fwhm = -1.0;
  shared_ptr<SpecMeas> meas = interspec->measurment(SpecUtils::SpectrumType::Foreground);
  
  // An activity needs the nuclide, the distance (except for a fixed geometry), and the detector's own
  //  efficiency.  Without them the limits are still good in counts, so give those, and say what is missing.
  string no_activity_reason;
  bool give_activity = false;
  if( has_nuclide || has_distance )
  {
    const shared_ptr<const DetectorPeakResponse> det = meas ? meas->detector() : nullptr;
    if( !has_nuclide )
      no_activity_reason = "no 'nuclide' was given.";
    else if( !det || !det->isValid() )
      no_activity_reason = "no detector efficiency function is loaded (a stand-in one is not used for an MDA); load"
                           " one with 'load_detector_efficiency_function', then call this again.";
    else if( !has_distance && !det->isFixedGeometry() )
      no_activity_reason = "no 'distance' was given.";

    give_activity = no_activity_reason.empty();
  }//if( has_nuclide || has_distance )
  
  // The FWHM of this spectrum's peaks (a DRF's resolution is used only if it agrees with them)
  string fwhm_source;
  try
  {
    fwhm = AnalystChecks::get_expected_fwhm( energy, interspec, &fwhm_source );
  }
  catch( std::exception & )
  {
    // Fallback FWHM estimation if AnalystChecks::get_expected_fwhm fails
    if (meas && meas->detector() && meas->detector()->hasResolutionInfo())
    {
      fwhm = meas->detector()->peakResolutionFWHM(static_cast<float>(energy));
      fwhm_source = "detector response function";
    }
    
    if (fwhm <= 0.0) {
      const bool isHPGe = PeakFitUtils::is_likely_high_res(interspec);
      const vector<float> pars = isHPGe ? vector<float>{1.54f, 0.264f, 0.33f} : vector<float>{-6.5f, 7.5f, 0.55f};
      fwhm = DetectorPeakResponse::peakResolutionFWHM(energy, DetectorPeakResponse::ResolutionFnctForm::kGadrasResolutionFcn, pars);
      fwhm_source = string("generic ") + (isHPGe ? "HPGe" : "NaI") + " resolution estimate";
    }
  }

  if (fwhm <= 0.0)
    throw std::runtime_error("Could not determine FWHM for energy " + std::to_string(energy));

  if( has_nuclide )
  {
    // If age not provided, use default age for the nuclide
    const std::optional<double> given_age = get_age( params, "age", nuclide->halfLife );
    age = given_age ? *given_age : PeakDef::defaultDecayTime( nuclide );

    // Calculate branch ratio for the specified energy
    const double dummy_activity = 0.001 * SandiaDecay::curie;
    SandiaDecay::NuclideMixture mixture;
    mixture.addAgedNuclideByActivity( nuclide, dummy_activity, age );
    
    const vector<SandiaDecay::EnergyRatePair> photons = mixture.photons( 0.0, SandiaDecay::NuclideMixture::HowToOrder::OrderByEnergy );
    
    // Find the largest amplitude line within 1.0 keV of the specified energy
    const double energy_tolerance = 1.0; // keV
    const SandiaDecay::EnergyRatePair *largest_amplitude_erp = nullptr;
    double largest_amplitude = 0.0;
    
    for( const SandiaDecay::EnergyRatePair &erp : photons )
    {
      if( fabs(erp.energy - energy) < energy_tolerance )
      {
        const double amplitude = erp.numPerSecond / dummy_activity;
        if( amplitude > largest_amplitude )
        {
          largest_amplitude = amplitude;
          largest_amplitude_erp = &erp;
        }
      }
    }
    
    if( !largest_amplitude_erp )
      throw runtime_error( "Could not find a gamma or x-ray within " + to_string(energy_tolerance) + " keV of energy " + to_string(energy) + " keV for nuclide " + nuclide->symbol + "." );
    
    // Calculate peak_sigma from FWHM (FWHM = 2.355 * sigma)
    const double peak_sigma = static_cast<double>(fwhm) / 2.355;
    const double peak_window = 1.25 * peak_sigma;
    const double largest_energy = largest_amplitude_erp->energy;
    
    // Sum all gammas within 1.25*peak_sigma of the largest amplitude gamma line
    for( const SandiaDecay::EnergyRatePair &erp : photons )
    {
      if( fabs(erp.energy - largest_energy) < peak_window )
      {
        branch_ratio += erp.numPerSecond / dummy_activity;
      }
    }
    
    if( branch_ratio <= 0.0 )
      throw runtime_error( "Could not calculate branch ratio for energy " + to_string(energy) + " keV for nuclide " + nuclide->symbol + "." );
  }

  // Parse shielding if provided
  for( const json &layer : LlmTools::get_object_array( params, find_case_insensitive_key( "shielding", params ) ) )
  {
    has_shielding = true;
    const json shielding_json = canonical_shielding( layer );

    const bool has_ad = shielding_json.contains("AD");
    const bool has_an = shielding_json.contains("AN");
    const bool has_material = shielding_json.contains("Material");
    const bool has_thickness = shielding_json.contains("Thickness");
    
    if( has_ad && has_an && !has_material && !has_thickness )
    {
      // Generic shielding (AD/AN format)
      const double areal_density = get_double( shielding_json["AD"] ) * (PhysicalUnits::g / PhysicalUnits::cm2);
      const double atomic_number = get_double( shielding_json["AN"] );
      
      if( areal_density < 0.0 )
        throw runtime_error( "Areal density (AD) must be non-negative." );
      
      if( atomic_number <= 0.0 || atomic_number > 100.0 )
        throw runtime_error( "Atomic number (AN) must be between 1 and 100." );
      
      const double mu = GammaInteractionCalc::transmition_coefficient_generic( atomic_number, areal_density,
                                                                               energy * PhysicalUnits::keV );
      shield_transmission *= exp( -mu );
    }
    else if( has_material && has_thickness && !has_ad && !has_an )
    {
      // Material shielding
      const string material_name = shielding_json["Material"].get<string>();
      
      const std::shared_ptr<const MaterialDB> materialDB = MaterialDB::instance();
      if( !materialDB )
        throw runtime_error( "Material database not available." );

      const std::shared_ptr<const Material> material = materialDB->material( material_name );
      if( !material )
        throw runtime_error( "Material '" + material_name + "' not found in material database." );
      
      const double thickness = LlmTools::parse_length( shielding_json["Thickness"], "Thickness" );
      const double mu = GammaInteractionCalc::transmition_coefficient_material( material.get(),
                                                                                energy * PhysicalUnits::keV, thickness );
      shield_transmission *= exp( -mu );
    }
    else
    {
      throw runtime_error( "Shielding must have either (AD and AN) or (Material and Thickness), not a mix." );
    }
  }//for( const json &layer : shielding_layers )

  // Set up CurrieMdaInput
  DetectionLimitCalc::CurrieMdaInput input;
  input.spectrum = spectrum;
  input.gamma_energy = static_cast<float>(energy);
  
  // Set ROI to be ±1.25 FWHM around the energy (recommended by ISO 11929:2010)
  const float roi_half_width = 1.25f * fwhm;
  input.roi_lower_energy = static_cast<float>(energy) - roi_half_width;
  input.roi_upper_energy = static_cast<float>(energy) + roi_half_width;
  
  // Handle side channels based on assertBackgroundSpectrum
  if( assert_background_spectrum )
  {
    input.num_lower_side_channels = 0;
    input.num_upper_side_channels = 0;
  }
  else
  {
    // Use fixed values for side channels (typical values)
    input.num_lower_side_channels = 4;
    input.num_upper_side_channels = 4;
  }
  
  // The detector, when the result is to be given in activity.
  shared_ptr<const DetectorPeakResponse> drf;
  DrfModifyCalc::UncertSummary drf_uncert;
  if( give_activity )
  {
    drf = meas->detector();
    assert( drf && drf->isValid() && (has_distance || drf->isFixedGeometry()) );

    if( has_distance && drf->isFixedGeometry() )
      throw runtime_error( "The detector efficiency function is for a fixed geometry, so leave out 'distance'." );

    // What the DRF states (plus any geometry-model part; never an assumed one) - it scales the
    //  expected counts like any other systematic, so it joins `additionalUncertainty` in quadrature.
    drf_uncert = DrfModifyCalc::uncertSummary( *drf, static_cast<float>(energy), distance );
  }//if( give_activity )

  const double drf_used_uncert = std::min( 0.99, drf_uncert.usedFrac( false ) );  //Currie needs < 1

  // Use the parsed parameters
  input.detection_probability = detection_probability;
  input.additional_uncertainty = static_cast<float>( std::sqrt( additional_uncertainty*additional_uncertainty
                                                                + drf_used_uncert*drf_used_uncert ) );

  // Call the DetectionLimitCalc function to perform the calculation
  const DetectionLimitCalc::CurrieMdaResult result = DetectionLimitCalc::currie_mda_calc(input);

  // Convert the result to JSON
  json result_json;
  to_json(result_json, result);

  // Echo the caller's own value under its own name - the calculation used it combined with the DRF's
  //  (`drfEffFracUncert`), and feeding that combination back in would count the DRF's twice.
  result_json["additionalUncertainty"] = additional_uncertainty;
  result_json["totalSystematicUncertainty"] = input.additional_uncertainty;

  result_json["fwhmUsed_keV"] = round_to_sig_figs( fwhm, 3 );
  result_json["fwhmSource"] = fwhm_source;

  // The continuum under the peak region is a straight line through the side channels; say when it
  //  likely is not one there, as then `peakPresentInData` and the counts are not reliable.
  if( !assert_background_spectrum )
    add_currie_continuum_checks( result_json, result, fwhm, interspec );

  // If there is all that is needed for it, calculate and add activity information
  if( drf )
  {
    // So it is plain whether, and what, efficiency uncertainty went into the limits.
    result_json["drfEffFracUncert"] = round_to_sig_figs( drf_used_uncert, 3 );
    result_json["drfEffFracUncertModel"] = round_to_sig_figs( drf_uncert.model, 3 );
    result_json["drfStatesOwnUncert"] = drf->statesOwnEfficiencyUncert();
    if( drf_uncert.dataIsAssumed )
      result_json["drfAssumedFracUncertNotUsed"] = round_to_sig_figs( drf_uncert.data, 3 );

    const bool fixed_geom = drf->isFixedGeometry();
    const float energy_float = static_cast<float>(energy);
    const double det_eff = drf->efficiency( energy_float, distance );
    
    const float live_time = spectrum->live_time();
    const double air_transmission = (distance > 0.0) 
      ? exp( -GammaInteractionCalc::transmission_coefficient_air( energy, distance ) )
      : 1.0;
    
    const double counts_per_bq_into_4pi = branch_ratio * live_time * shield_transmission;
    const double counts_per_bq_into_4pi_with_air = air_transmission * counts_per_bq_into_4pi;
    const double counts_4pi = fixed_geom ? counts_per_bq_into_4pi : counts_per_bq_into_4pi_with_air;
    const double gammas_per_bq = counts_4pi * det_eff;
    
    if( gammas_per_bq > 0.0 )
    {
      // Activities are given with their units, in both systems, so neither needs assuming or converting
      //  (a fixed geometry can be for the activity per area, or per mass)
      const string per = DetectorPeakResponse::det_eff_geom_type_postfix( drf->geometryType() );
      const auto print_activity = [&per]( const double bq ) -> string {
        const double activity = bq * PhysicalUnits::becquerel;
        return PhysicalUnits::printToBestActivityUnits( activity, 4, false ) + per
               + " (" + PhysicalUnits::printToBestActivityUnits( activity, 4, true ) + per + ")";
      };

      // Add activity-related fields
      result_json["gammasPerBq"] = round_to_sig_figs( gammas_per_bq, 6 );
      result_json["branchRatio"] = round_to_sig_figs( branch_ratio, 6 );

      if( has_shielding )
        result_json["shieldingTransmission"] = round_to_sig_figs( shield_transmission, 6 );

      if( distance > 0.0 && !fixed_geom )
        result_json["airTransmission"] = round_to_sig_figs( air_transmission, 6 );

      if( drf )
      {
        // A breakdown of `det_eff`: the intrinsic efficiency and solid angle of the crystal the
        //  efficiency is modeled for (exact for a flat-disk DRF; far-field for a geometry-modeled one)
        const double intrinsic_eff = fixed_geom ? drf->farFieldIntrinsicEfficiency( energy_float )
                                                : drf->intrinsicEfficiencyEval( energy_float ).value;
        result_json["detectorIntrinsicEfficiency"] = round_to_sig_figs( intrinsic_eff, 6 );

        if( distance >= 0.0 && !fixed_geom )
        {
          const double geom_eff = drf->geometricEfficiency( distance );
          result_json["solidAngleFraction"] = round_to_sig_figs( geom_eff, 6 );
          result_json["detectorAbsoluteEfficiency"] = round_to_sig_figs( det_eff, 6 );
        }
      }

      // Convert counts to activity
      if( result.source_counts > result.decision_threshold )
      {
        // Signal detected - provide observed activity and range.  `observedActivity` is the ISO
        //  primary result, kept so the decision and the number it was made from stay together;
        //  `bestEstimateActivity` is what ISO says to quote and is what the GUI shows.
        const double nominal_act = result.source_counts / gammas_per_bq;
        result_json["observedActivity"] = print_activity( nominal_act );

        const double lower_act = result.lower_limit / gammas_per_bq;
        const double upper_act = result.upper_limit / gammas_per_bq;
        result_json["activityRange"] = json{ {"lower", print_activity( lower_act )}, {"upper", print_activity( upper_act )} };
      }
      else if( result.upper_limit >= 0.0 )
      {
        // No signal detected - provide upper bound
        const double simple_mda = result.upper_limit / gammas_per_bq;
        result_json["activityUpperBound"] = print_activity( simple_mda );
      }

      // Given whether or not a detection was declared, per ISO 11929-1:2019 clause 10 NOTE 2.
      result_json["bestEstimateActivity"] = print_activity( result.best_estimate / gammas_per_bq );
      result_json["bestEstimateActivityUncert"] = print_activity( result.best_estimate_uncert / gammas_per_bq );

      // Always provide decision threshold and detection limit in activity
      const double decision_threshold_act = result.decision_threshold / gammas_per_bq;
      result_json["decisionThresholdActivity"] = print_activity( decision_threshold_act );

      const double detection_limit_act = result.detection_limit / gammas_per_bq;
      result_json["detectionLimitActivity"] = print_activity( detection_limit_act );
    }
  }

  if( !no_activity_reason.empty() )
    result_json["noActivityGiven"] = "The limits are in counts only, as " + no_activity_reason;

  return result_json;
}//nlohmann::json executeCurrieMdaCalc(const nlohmann::json& params, InterSpec* interspec)


nlohmann::json ToolRegistry::executeCalculateDose(const nlohmann::json& params, InterSpec* interspec)
{
  using namespace PhysicalUnits;

  // 1. Validate InterSpec instance
  if( !interspec )
    throw runtime_error( "No InterSpec session available." );

  // 2. Parse required parameters
  const string nuclide_str = params.at( find_case_insensitive_key("nuclide", params) ).get<string>();
  const json &distance_given = params.at( find_case_insensitive_key("distance", params) );
  const string activity_str = params.at( find_case_insensitive_key("activity", params) ).get<string>();

  // 3. Parse distance and activity
  const double distance = LlmTools::parse_length( distance_given, "distance" );
  const double activity = stringToActivity( PhysicalUnits::removeThousandsCommas( activity_str ) );

  // 4. Get nuclide from database
  const SandiaDecay::SandiaDecayDataBase * const db = DecayDataBaseServer::database();
  if( !db )
    throw runtime_error( "Nuclide database not available." );

  const SandiaDecay::Nuclide * const nuc = db->nuclide( nuclide_str );
  if( !nuc )
    throw runtime_error( "Unknown nuclide: " + nuclide_str );

  // 5. Parse optional age parameter (use default if not provided)
  const string age_key = find_case_insensitive_key( "age", params );
  double age = -1.0;
  if( !params.contains(age_key) )
  {
    age = PeakDef::defaultDecayTime( nuc );
  }else if( params.contains( age_key ) )
  { 
    if( !params[age_key].is_string() )
      throw runtime_error( "the `age` parameter must be a string." );
    
    const string age_str = params[age_key].get<string>();
    try
    {
      age = stringToTimeDuration( PhysicalUnits::removeThousandsCommas( age_str ) );
    }catch( std::runtime_error & )
    {
      throw runtime_error( "Can not interpret age string ('" + age_str + "') as a time duration." );
    }
  }

  assert( age >= 0.0 );
  if( (age < 0.0) || IsInf(age) || IsNan(age) )
    throw runtime_error( "Age can not be negative (" + std::to_string(age) + " seconds)" );

  // 6. Create nuclide mixture at specified age
  SandiaDecay::NuclideMixture mix;
  mix.addAgedNuclideByActivity( nuc, activity, age );

  // 7. Extract photon energies and intensities
  vector<float> energies, intensities;
  for( const auto &i : mix.photons(0) )
  {
    energies.push_back( i.energy );
    intensities.push_back( i.numPerSecond );
  }

  // 8. Parse shielding (if provided).  A material is passed on whole, so its attenuation is computed
  //    from its elements; {atomicNumber, arealDensity} is a generic shield.
  float areal_density = 0.0f;
  float atomic_number = 26.0f; // iron (doesn't matter when AD=0)
  DoseCalc::ShieldMaterial shield = DoseCalc::ShieldMaterial::generic( atomic_number );
  string shield_material_name;

  // Check if material-based shielding is provided
  const string material_key = find_case_insensitive_key( "material", params );
  const string areal_density_key = find_case_insensitive_key( "arealDensity", params );
  const string thickness_key = find_case_insensitive_key( "thickness", params );
  const string atomic_number_key = find_case_insensitive_key( "atomicNumber", params );
  if( params.contains( material_key ) && !params[material_key].is_null() )
  {
    const string material_name = params[material_key].get<string>();

    // Get material from database
    const std::shared_ptr<const MaterialDB> materialDB = MaterialDB::instance();
    if( !materialDB )
      throw runtime_error( "Material database not available." );

    const std::shared_ptr<const Material> mat = materialDB->material( material_name );
    if( !mat )
      throw runtime_error( "Unknown material: " + material_name );

    shield = DoseCalc::ShieldMaterial::from_material( *mat );
    shield_material_name = mat->name;
    atomic_number = shield.effective_atomic_number();

    // An areal density is sometimes given as the thickness, e.g. "20 g/cm2"
    const string thickness_text = (params.contains( thickness_key ) && params[thickness_key].is_string())
                                  ? SpecUtils::to_lower_ascii_copy( params[thickness_key].get<string>() ) : string();
    const size_t areal_unit_pos = thickness_text.find( "g/cm" );

    // Check if arealDensity is specified (alternative to thickness)
    if( areal_unit_pos != string::npos )
    {
      areal_density = static_cast<float>( get_double( json( SpecUtils::trim_copy( thickness_text.substr( 0, areal_unit_pos ) ) ) ) );
      areal_density *= static_cast<float>( gram / cm2 );
    }else if( params.contains( areal_density_key ) && !params[areal_density_key].is_null() )
    {
      areal_density = static_cast<float>( get_number( params, areal_density_key ) );
      areal_density *= static_cast<float>( gram / cm2 );
    }
    else if( params.contains( thickness_key ) && !params[thickness_key].is_null() )
    {
      // Parse thickness and compute areal density
      const double thickness = LlmTools::parse_length( params[thickness_key], "thickness" );
      const double density = mat->density; // in PhysicalUnits (g/cm³)
      areal_density = static_cast<float>( thickness * density );
    }
    else
    {
      throw runtime_error( "When material is specified, either thickness or arealDensity must be provided" );
    }
  }
  // Check if direct areal density/atomic number is provided
  else if( params.contains( areal_density_key ) && !params[areal_density_key].is_null() )
  {
    areal_density = static_cast<float>( get_number( params, areal_density_key ) );
    areal_density *= static_cast<float>( gram / cm2 );
    atomic_number = static_cast<float>( get_number( params, atomic_number_key ) );
    shield = DoseCalc::ShieldMaterial::generic( atomic_number );
  }else if( LlmTools::is_given( params, thickness_key ) || LlmTools::is_given( params, atomic_number_key ) )
  {
    throw runtime_error( "The shielding is not completely specified: give 'material' with 'thickness', or 'arealDensity' with"
                         " 'atomicNumber'." );
  }

  // 9. Get scatter table (using helper function)
  shared_ptr<const GadrasShieldScatter> scatter = getDoseCalcScatterTable();
  if( !scatter )
    throw runtime_error( "Failed to load scatter table for dose calculations." );

  // 10. Calculate dose
  const double dose = DoseCalc::gamma_dose_with_shielding(
    energies, intensities, shield, areal_density, static_cast<float>(distance), *scatter );

  // 11. Format results
  const string sv_hr = printToBestEquivalentDoseRateUnits( dose, 5, true );
  const string rem_hr = printToBestEquivalentDoseRateUnits( dose, 5, false );

  // 12. Return JSON
  json result;
  result["success"] = true;
  result["dose_rate_Sv_per_hr"] = (dose / (sievert/hour));
  result["dose_rate_si_str"] = sv_hr;
  result["dose_rate_REM_per_hr"] = (dose / (rem/hour));
  result["dose_rate_REM_str"] = rem_hr;
  result["nuclide"] = nuclide_str;
  result["distance"] = distance_given;
  result["activity"] = activity_str;
  result["age"] = printToBestTimeUnits( age, 4 );

  if( areal_density > 0.0f )
  {
    const double ad_g_cm2 = areal_density * cm2 / gram;
    result["shielding"] = json::object();
    result["shielding"]["arealDensity_g_cm2"] = ad_g_cm2;
    result["shielding"]["atomicNumber"] = atomic_number;
    if( !shield_material_name.empty() )
      result["shielding"]["material"] = shield_material_name;
  }

  return result;
}//nlohmann::json executeCalculateDose(const nlohmann::json& params, InterSpec* interspec)


/** Returns a list of energy/intensity pairs associated with a nuclide, elemental fluorescence x-ray, or reaction.
 The energies are expressed in keV, and intensities are given as photons per source Becquerel.
 */
nlohmann::json ToolRegistry::executeGetSourcePhotons(const nlohmann::json& params){

  const string source_key = find_case_insensitive_key( "source", params );
  if( !params.contains(source_key) )
    throw runtime_error( "'source' parameter must be specified." );

  // The nuclide, element, or reaction for which to retrieve decay product data.
  //   Examples: 'U238' (nuclide), 'Pb' (element), 'H(n,g)' (reaction).
  string src = params[source_key];

  const SandiaDecay::SandiaDecayDataBase * const db = DecayDataBaseServer::database();
  if( !db )
    throw runtime_error( "Could not initialize nuclide DecayDataBase - can not continue." );

  const SandiaDecay::Nuclide *nuc = nullptr;
  const SandiaDecay::Element *el = nullptr;
  const ReactionGamma::Reaction *rctn = nullptr;
  // The lines of every target the reaction name gives (ex "Fe(n,p)" is Fe54 and Fe56, and
  //  "Cd113(n,g)" the Cd113 lines of Cd(n,g)); `rctn` is the first of them.
  std::vector<ReactionGamma::ReactionPhotopeak> rctn_lines;

  nuc = db->nuclide(src);

  if( !nuc )
  {
    const bool contained_xray = (SpecUtils::icontains(src, "x-ray")
                                 || SpecUtils::icontains(src, "x ray")
                                 || SpecUtils::icontains(src, "xray")
                                 || SpecUtils::icontains(src, "element")
                                 || SpecUtils::icontains(src, "fluorescence") );
    if( contained_xray )
    {
      SpecUtils::ireplace_all( src, "x-ray", "");
      SpecUtils::ireplace_all( src, "x ray", "");
      SpecUtils::ireplace_all( src, "xray", "");
      SpecUtils::ireplace_all( src, "element", "");
      SpecUtils::ireplace_all( src, "fluorescence", "");
    }
    SpecUtils::trim( src );
    
    el = db->element(src);
  }

  if( !nuc && !el )
  {
    const ReactionGamma * const rctn_db = ReactionGammaServer::database();

    try
    {
      if( rctn_db )
        rctn_db->gammas( src, rctn_lines );
      
      if( !rctn_lines.empty() && rctn_lines[0].reaction )
        rctn = rctn_lines[0].reaction;
    }catch( std::exception & )
    {
      // Happens for example when there isnt an opening and closing parenthesis
    }
  }//if( !nuc && !el )

  // Fission-product sources, e.g. "Fission U235 Thermal, 1d buildup" or "Cf252 + Spontaneous Fission"
  //  (same syntax as the Reference Photopeak tool).  Checked before the nuclide/element/reaction lookup
  //  result is used, since "Fission U235 ..." can otherwise partially match.
  const SandiaDecay::Nuclide *fission_nuc = nullptr;
  FissionType fission_type = FissionType::Thermal;
  double fission_buildup = 0.0;
  bool default_fission_buildup = false;
  if( SpecUtils::icontains( params[source_key].get<string>(), "fission" ) )
  {
    if( !parse_fission_source_text( params[source_key].get<string>(), fission_nuc, fission_type, fission_buildup ) )
      throw runtime_error( "Could not interpret '" + params[source_key].get<string>() + "' as a fission source;"
                           " use e.g. 'Fission U235 Thermal, 1d buildup', 'Fission U238 Fast, 1y buildup',"
                           " 'Fission Pu239 14 MeV, 1h buildup', or 'Cf252 + Spontaneous Fission'." );

    if( (fission_type != FissionType::Spontaneous) && (fission_buildup <= 0.0) )
    {
      fission_buildup = 24.0 * 3600.0 * PhysicalUnits::second;
      default_fission_buildup = true;
    }

    nuc = nullptr;
    el = nullptr;
    rctn = nullptr;
  }//if( fission source )

  if( !nuc && !el && !rctn && !fission_nuc )
    throw runtime_error( "Could not interpret '" + src + "' as a nuclide, x-ray, reaction, or fission source." );

  if( !nuc && !fission_nuc && LlmTools::is_given( params, find_case_insensitive_key( "age", params ) ) )
    throw runtime_error( "You can only specify 'age' for a nuclide or fission source" );

  // The cool-off time of an induced-fission source has nothing to do with the half-life of what fissioned
  const SandiaDecay::Nuclide * const aged_nuc = (fission_type == FissionType::Spontaneous) ? fission_nuc : nuc;
  const std::optional<double> given_age = get_age( params, "age", aged_nuc ? aged_nuc->halfLife : -1.0 );
  const bool interpreted_age = given_age.has_value();
  double age_in_seconds = given_age.value_or( 0.0 ) / PhysicalUnits::second;

  if( nuc && !interpreted_age )
    age_in_seconds = PeakDef::defaultDecayTime( nuc, nullptr ) / PhysicalUnits::second;

  // Fission: 'age' is the cool-off time after irradiation (induced) or the source age (spontaneous);
  //  default to 1 day, same as the Reference Photopeak tool.
  if( fission_nuc && !interpreted_age )
    age_in_seconds = 24.0 * 3600.0;
  
  const string max_results_key = find_case_insensitive_key( "maxResults", params );
  
  const bool has_max_results = LlmTools::is_given( params, max_results_key );
  const int max_results = get_count( params, max_results_key, 50 );
  if( max_results < 1 )
    throw runtime_error( "'maxResults' must be 1 or larger." );

  const string cascade_key = find_case_insensitive_key( "includeCascadeSumEnergies", params );

  const bool cascade = get_boolean( params, cascade_key, false );
  if( !nuc && cascade )
    throw runtime_error( "You can only request cascade decay information for nuclides" );

  const string parent_key = find_case_insensitive_key( "includePhotonParent", params );
  const bool include_parent = get_boolean( params, parent_key, false );

  const string sort_key = find_case_insensitive_key( "sortOrder", params );
  const string sort_order = params.contains(sort_key) ? params[sort_key].get<string>() : "energy";
  if( (sort_order != "energy") && (sort_order != "intensity") )
    throw runtime_error( "'sortOrder' must be 'energy' or 'intensity'." );

  const string min_energy_key = find_case_insensitive_key( "minEnergy", params );
  const string max_energy_key = find_case_insensitive_key( "maxEnergy", params );

  const std::optional<double> min_energy = LlmTools::is_given( params, min_energy_key )
    ? std::optional<double>( get_number( params, min_energy_key ) ) : std::nullopt;
  const std::optional<double> max_energy = LlmTools::is_given( params, max_energy_key )
    ? std::optional<double>( get_number( params, max_energy_key ) ) : std::nullopt;

  if( min_energy.has_value() && max_energy.has_value() && (*min_energy > *max_energy) )
    throw runtime_error( "'minEnergy' must be less than or equal to 'maxEnergy'." );


  struct PhotonEntry
  {
    double energy;
    double intensity;
    string parent_label; // empty when includePhotonParent is false
    bool intensity_known = true; // false for a reaction gamma the data has no yield for
  };

  vector<PhotonEntry> result;

  //transition, first gamma BR, first gamma energy, second gamma energy, coincidence fraction
  typedef tuple<const SandiaDecay::Transition *, double, float, float, float> coincidence_info_t;
  vector<coincidence_info_t> nuc_gamma_coincidences;


  if( nuc )
  {
    SandiaDecay::NuclideMixture mix;

    // We will add the nuclide as aged, so this way the gammas will be for 1 bq parent activity
    const double parent_activity = 1.0*SandiaDecay::Bq;
    mix.addAgedNuclideByActivity( nuc, parent_activity, age_in_seconds * SandiaDecay::second );

    if( !include_parent )
    {
      // Standard path: merged photons, no parent attribution
      const vector<SandiaDecay::EnergyRatePair> energy_rate = mix.photons( 0.0 );
      result.reserve( energy_rate.size() );
      for( const SandiaDecay::EnergyRatePair &erp : energy_rate )
      {
        // SandiaDecay always lists a 511 keV annihilation entry, zero when there are no positrons
        if( erp.numPerSecond > 0.0 )
          result.push_back( { erp.energy, erp.numPerSecond, "" } );
      }
    }else
    {
      // Manual iteration with parent attribution, mirroring SandiaDecay::NuclideMixture::decayParticle()
      //  logic, but NOT merging same-energy entries from different parents.
      const vector<SandiaDecay::NuclideActivityPair> activities = mix.activity( 0.0 );

      // Key is (energy, parent_label); value is summed rate.
      // Same-energy from same parent merges; different parents stay separate.
      map<pair<float,string>, double> parent_photons;

      for( const SandiaDecay::NuclideActivityPair &nap : activities )
      {
        const SandiaDecay::Nuclide *nuclide = nap.nuclide;
        const double activity = nap.activity;

        const size_t n_decays = nuclide->decaysToChildren.size();

        for( size_t decayIndex = 0; decayIndex < n_decays; ++decayIndex )
        {
          const SandiaDecay::Transition *transition = nuclide->decaysToChildren[decayIndex];

          for( const SandiaDecay::RadParticle &particle : transition->products )
          {
            if( (particle.type != SandiaDecay::GammaParticle)
               && (particle.type != SandiaDecay::XrayParticle) )
              continue;

            // A verified pure-E0 transition emits no photon; decayParticle() skips it too.
            if( (particle.type == SandiaDecay::GammaParticle) && particle.e0_verified )
              continue;

            const double rate = activity * particle.intensity * transition->branchRatio;

            string label;
            if( transition->parent )
              label = transition->parent->symbol;
            if( particle.type == SandiaDecay::XrayParticle )
              label += " xray";

            const pair<float,string> key( particle.energy, label );
            parent_photons[key] += rate;
          }//for( loop over products )
        }//for( size_t decayIndex = 0; decayIndex < n_decays; ++decayIndex )

        // Handle positron annihilation: each positron-emitting nuclide contributes 2x 511 keV gammas
        double positron_rate = 0.0;
        for( const SandiaDecay::Transition *transition : nuclide->decaysToChildren )
        {
          for( const SandiaDecay::RadParticle &particle : transition->products )
          {
            if( particle.type == SandiaDecay::PositronParticle )
              positron_rate += activity * particle.intensity * transition->branchRatio;
          }
        }//for( loop over transitions for positron check )

        if( positron_rate > 0.0 )
        {
          const pair<float,string> key( 510.998910f, nuclide->symbol );
          parent_photons[key] += 2.0 * positron_rate;
        }
      }//for( loop over nuclide activities )

      // Convert map to result vector, dividing by parent_activity to normalize to per-Bq
      result.reserve( parent_photons.size() );
      for( const std::pair<const pair<float,string>, double> &entry : parent_photons )
        result.push_back( { static_cast<double>(entry.first.first), entry.second / parent_activity, entry.first.second } );

#if( PERFORM_DEVELOPER_CHECKS )
      {
        // Verify our manual iteration matches mix.photons() totals
        const vector<SandiaDecay::EnergyRatePair> check_photons = mix.photons( 0.0 );

        map<float,double> check_by_energy;
        for( const SandiaDecay::EnergyRatePair &erp : check_photons )
          check_by_energy[static_cast<float>(erp.energy)] += erp.numPerSecond;

        map<float,double> result_by_energy;
        for( const PhotonEntry &pe : result )
          result_by_energy[static_cast<float>(pe.energy)] += pe.intensity;

        for( const std::pair<const float,double> &chk : check_by_energy )
        {
          const double our_val = result_by_energy.count(chk.first) ? result_by_energy.at(chk.first) : 0.0;
          const double diff = fabs( our_val - chk.second );
          const double rel_diff = (chk.second > 0.0) ? (diff / chk.second) : diff;
          if( rel_diff > 1.0E-6 && diff > 1.0E-15 )
          {
            char msg[512];
            snprintf( msg, sizeof(msg),
              "executeGetSourcePhotons: parent-attributed total for energy %.2f keV differs"
              " from mix.photons(): ours=%.8g, expected=%.8g, rel_diff=%.3g",
              chk.first, our_val, chk.second, rel_diff );
            log_developer_error( __func__, msg );
          }
        }//for( check entries )
      }
#endif //PERFORM_DEVELOPER_CHECKS
    }//if( !include_parent ) / else

    if( cascade )
    {
      const vector<SandiaDecay::NuclideActivityPair> activities = mix.activity( 0.0 );

      for( const SandiaDecay::NuclideActivityPair &nap : activities )
      {
        const SandiaDecay::Nuclide *nuclide = nap.nuclide;
        const double activity = nap.activity;

        for( const SandiaDecay::Transition *transition : nuclide->decaysToChildren )
        {
          for( const SandiaDecay::RadParticle &particle : transition->products )
          {
            if( (particle.type != SandiaDecay::GammaParticle) )
              continue;

            const double br = activity * particle.intensity * transition->branchRatio / parent_activity;

            for( size_t coinc_index = 0; coinc_index < particle.coincidences.size(); ++coinc_index )
            {
              const unsigned short int part_ind = particle.coincidences[coinc_index].first;
              const float fraction = particle.coincidences[coinc_index].second;
              assert( part_ind < transition->products.size() );
              if( part_ind < transition->products.size() )
              {
                const SandiaDecay::RadParticle &coinc_part = transition->products[part_ind];

                // The BR of second gamma is just for debugging
                const double second_br = activity * coinc_part.intensity * transition->branchRatio / parent_activity;

                if( coinc_part.type == SandiaDecay::ProductType::GammaParticle )
                  nuc_gamma_coincidences.emplace_back( transition, br, particle.energy, coinc_part.energy, fraction );
              }//if (part_ind < transition->products.size())
            }//for( loop over coincidences )
          }//for( const SandiaDecay::RadParticle &particle : transition->products )
        }//for( const SandiaDecay::Transition *transition : nuclide->decaysToChildren )
      }//for( const SandiaDecay::NuclideActivityPair &nap : activities )

      // Sort by max intensity
      std::sort( begin(nuc_gamma_coincidences), end(nuc_gamma_coincidences), []( const coincidence_info_t &lhs, const coincidence_info_t &rhs ) {
        return ( (std::get<1>(lhs)*std::get<4>(lhs)) > (std::get<1>(rhs)*std::get<4>(rhs)) );
      });

      if( static_cast<int>(nuc_gamma_coincidences.size()) > max_results )
        nuc_gamma_coincidences.resize( static_cast<size_t>(max_results) );
    }//if( cascade )
  }else if( fission_nuc )
  {
    const bool spontaneous = (fission_type == FissionType::Spontaneous);
    const shared_ptr<const vector<FissionLine>> lines = fission_photons( fission_nuc, fission_type,
                                                    fission_buildup, age_in_seconds * PhysicalUnits::second );
    if( !lines || lines->empty() )
      throw runtime_error( "No fission-product photons computed for '" + params[source_key].get<string>() + "'." );

    // Merge same-energy lines (from the same parent, if parents are requested); positrons become 511 keV.
    map<pair<float,string>, double> merged;
    for( const FissionLine &line : *lines )
    {
      if( !(line.relative_amplitude > 0.0) || IsInf(line.relative_amplitude) || IsNan(line.relative_amplitude) )
        continue;

      const bool is_positron = (line.particle_type == SandiaDecay::ProductType::PositronParticle);
      const float energy = is_positron ? 510.9989f : static_cast<float>( line.energy );
      string label;
      if( include_parent && line.parent )
        label = line.parent->symbol + ((line.particle_type == SandiaDecay::ProductType::XrayParticle) ? " xray" : "");
      merged[ make_pair(energy, label) ] += line.relative_amplitude;
    }//for( const FissionLine &line : *lines )

    // For spontaneous fission, also include the parent nuclide's own decay photons (aged per 'age'),
    //  on the same per-Bq-of-parent basis as the fission-product amplitudes.
    if( spontaneous )
    {
      SandiaDecay::NuclideMixture mix;
      mix.addAgedNuclideByActivity( fission_nuc, 1.0*SandiaDecay::Bq, age_in_seconds * SandiaDecay::second );
      for( const SandiaDecay::EnergyRatePair &erp : mix.photons( 0.0 ) )
        merged[ make_pair( static_cast<float>(erp.energy), include_parent ? (fission_nuc->symbol + " decay chain") : string() ) ] += erp.numPerSecond;
    }//if( spontaneous )

    double max_amp = 0.0;
    for( const auto &entry : merged )
      max_amp = std::max( max_amp, entry.second );

    result.reserve( merged.size() );
    for( const auto &entry : merged )
    {
      // Induced-fission amplitudes are only relative, so normalize to the strongest line.
      const double intensity = spontaneous ? entry.second : ((max_amp > 0.0) ? (entry.second / max_amp) : 0.0);
      result.push_back( { static_cast<double>(entry.first.first), intensity, entry.first.second } );
    }
  }else if( el )
  {
    result.reserve( el->xrays.size() );
    for( const SandiaDecay::EnergyIntensityPair &eip : el->xrays )
      result.push_back( { eip.energy, eip.intensity, "" } );
  }else
  {
    assert( rctn );
    result.reserve( rctn_lines.size() );
    double max_abundance = 0.0;
    for( const ReactionGamma::ReactionPhotopeak &g : rctn_lines )
    {
      const double abundance = static_cast<double>(g.abundance);
      max_abundance = std::max( max_abundance, abundance );
      result.push_back( { static_cast<double>(g.energy), abundance, "", g.yield_known() } );
    }
    if( (max_abundance != 1.0) && (max_abundance > 0.0) )
    {
      for( PhotonEntry &entry : result )
        entry.intensity /= max_abundance;
    }
  }

  // Apply energy range filter if specified
  if( min_energy.has_value() || max_energy.has_value() )
  {
    result.erase( std::remove_if( begin(result), end(result),
      [&min_energy, &max_energy]( const PhotonEntry &p ) -> bool {
        if( min_energy.has_value() && (p.energy < *min_energy) )
          return true;
        if( max_energy.has_value() && (p.energy > *max_energy) )
          return true;
        return false;
      } ), end(result) );
  }//if( energy range filter )

  size_t num_not_shown = 0;
  if( !has_max_results && (result.size() > 50) )  // all of a shorter list are given
  {
    // The most intense lines are not always the ones seen: of Pu239 behind thick lead that is the ones near 650 keV, about 1E-3 of its
    //  414 keV line.  So give the lines that are among the most intense ones for some shielding: none, or up to 100 g/cm2 (9 cm of lead)
    //  of lead or iron, behind which there is about nothing to see of any but very strong sources.  Other materials are in between.
    const double g_per_cm2 = PhysicalUnits::g / PhysicalUnits::cm2;
    const struct { double atomic_number, areal_density; size_t num_lines; } shieldings[]
      = { {26, 0, 40}, {82, 2, 20}, {82, 10, 20}, {82, 30, 20}, {82, 100, 20}, {26, 10, 20}, {26, 30, 20}, {26, 100, 20} };

    set<size_t> to_show;
    for( const auto &shielding : shieldings )
    {
      vector<pair<double,size_t>> log_rate_and_index;
      for( size_t i = 0; i < result.size(); ++i )
      {
        if( result[i].intensity <= 0.0 )
          continue;
        const double mu = GammaInteractionCalc::transmition_coefficient_generic( shielding.atomic_number, g_per_cm2, result[i].energy );
        log_rate_and_index.emplace_back( log( result[i].intensity ) - mu*shielding.areal_density, i );
      }

      const size_t num_lines = std::min( shielding.num_lines, log_rate_and_index.size() );
      std::partial_sort( begin(log_rate_and_index), begin(log_rate_and_index) + num_lines, end(log_rate_and_index),
                         std::greater<pair<double,size_t>>() );
      for( size_t i = 0; i < num_lines; ++i )
        to_show.insert( log_rate_and_index[i].second );
    }//for( const auto &shielding : shieldings )

    vector<PhotonEntry> shown;
    for( const size_t index : to_show )
      shown.push_back( result[index] );
    num_not_shown = result.size() - shown.size();
    result.swap( shown );
  }else if( static_cast<int>(result.size()) > max_results )
  {
    std::sort( begin(result), end(result), []( const PhotonEntry &lhs, const PhotonEntry &rhs ){
      return lhs.intensity > rhs.intensity;
    } );
    num_not_shown = result.size() - static_cast<size_t>(max_results);
    result.resize( static_cast<size_t>(max_results) );
  }

  if( sort_order == "intensity" )
  {
    std::sort( begin(result), end(result), []( const PhotonEntry &lhs, const PhotonEntry &rhs ){
      return lhs.intensity > rhs.intensity;
    } );
  }else
  {
    std::sort( begin(result), end(result), []( const PhotonEntry &lhs, const PhotonEntry &rhs ){
      return lhs.energy < rhs.energy;
    } );
  }


  nlohmann::json rows = nlohmann::json::array();

  bool any_unknown_intensity = false;
  for( const PhotonEntry &val : result )
  {
    // A line whose yield the data does not give has a null intensity
    any_unknown_intensity = (any_unknown_intensity || !val.intensity_known);
    const nlohmann::json intensity = val.intensity_known ? nlohmann::json( round_to_sig_figs(val.intensity, 4) )
                                                         : nlohmann::json( nullptr );
    if( val.parent_label.empty() )
      rows.push_back( { round_to_decimal_places(val.energy, 2), intensity } );
    else
      rows.push_back( { round_to_decimal_places(val.energy, 2), intensity, val.parent_label } );
  }

  // Intensity semantics are encoded in the column name: photons per Bq of parent activity for
  // nuclides, or intensity relative to the strongest line (max = 1) for x-rays and reactions.
  nlohmann::json columns = nlohmann::json::array();
  columns.push_back( "energy_keV" );
  const bool spontaneous_fission = (fission_nuc && (fission_type == FissionType::Spontaneous));
  columns.push_back( (nuc || spontaneous_fission) ? "intensity_perBq" : "intensity_rel" );
  if( include_parent && (nuc || fission_nuc) )
    columns.push_back( "parent" );

  nlohmann::json answer = nlohmann::json::object();
  if( num_not_shown )
    answer["weakerLinesNotShown"] = num_not_shown;

  if( nuc )
  {
    answer["source"] = nuc->symbol;
    answer["age"] = PhysicalUnits::printToBestTimeUnits( age_in_seconds * PhysicalUnits::second, 4 );
  }else if( el )
  {
    answer["source"] = el->symbol;
  }else if( rctn )
  {
    // A query for the lines of one isotope of an element target (ex "Cd113(n,g)") keeps its name
    size_t num_from_rctn = 0;
    for( const ReactionGamma::ReactionPhotopeak &g : rctn_lines )
      num_from_rctn += (g.reaction == rctn);
    answer["source"] = (num_from_rctn < rctn->gammas.size()) ? SpecUtils::trim_copy( src ) : rctn->name();
    if( !rctn->conditions.empty() )
      answer["conditions"] = rctn->conditions;
    if( any_unknown_intensity )
      answer["note"] = "A null intensity means the line is known to be emitted, but the data has no yield for it.";
  }else if( fission_nuc )
  {
    const char *type_str = "";
    switch( fission_type )
    {
      case FissionType::Thermal:     type_str = "Thermal"; break;
      case FissionType::Fast:        type_str = "Fast";    break;
      case FissionType::FourteenMeV: type_str = "14 MeV";  break;
      case FissionType::Spontaneous: type_str = "Spontaneous"; break;
    }

    if( spontaneous_fission )
    {
      answer["source"] = fission_nuc->symbol + " + Spontaneous Fission";
      answer["age"] = PhysicalUnits::printToBestTimeUnits( age_in_seconds * PhysicalUnits::second, 4 );
      answer["note"] = "Spontaneous fission: intensities are photons per Bq of current " + fission_nuc->symbol
                       + " activity, including its own decay-chain photons plus the fission products accumulated"
                         " over 'age' (time since source production).";
    }else
    {
      answer["source"] = "Fission " + fission_nuc->symbol + " " + type_str + ", "
                         + PhysicalUnits::printToBestTimeUnits( fission_buildup, 4 ) + " buildup";
      answer["buildup"] = PhysicalUnits::printToBestTimeUnits( fission_buildup, 4 );
      answer["coolOffTime"] = PhysicalUnits::printToBestTimeUnits( age_in_seconds * PhysicalUnits::second, 4 );
      answer["note"] = string("Induced fission products: constant-rate irradiation for 'buildup', then decay for")
                       + " 'coolOffTime' (the 'age' parameter); intensities are relative to the strongest line."
                       + (default_fission_buildup ? " No buildup time was given, or it could not be interpreted, so 1 day was assumed." : "")
                       + (interpreted_age ? "" : " No 'age' (cool-off time) was given, so 1 day was assumed.");
    }
  }

  // The handful of energies an analyst would consider "characteristic" of this source - i.e., the
  // most prominent or unique peaks to look for first.  Nearly free to include, and it saves the
  // model a separate lookup (this replaces the old 'primary_gammas_for_source' tool).
  if( fission_nuc )
  {
    // For fission products, the "characteristic" energies are just the strongest lines at this age.
    vector<PhotonEntry> by_intensity = result;
    std::sort( begin(by_intensity), end(by_intensity), []( const PhotonEntry &lhs, const PhotonEntry &rhs ){
      return lhs.intensity > rhs.intensity;
    } );
    nlohmann::json prominent = nlohmann::json::array();
    for( size_t i = 0; (i < by_intensity.size()) && (i < 10); ++i )
      prominent.push_back( round_to_decimal_places(by_intensity[i].energy, 2) );
    answer["prominent_energies_keV"] = std::move(prominent);
  }else
  {
    try
    {
      nlohmann::json prominent = nlohmann::json::array();
      for( const float e : AnalystChecks::get_characteristic_gammas( answer["source"].get<string>() ) )
        prominent.push_back( round_to_decimal_places(e, 2) );
      answer["prominent_energies_keV"] = std::move(prominent);
    }catch( std::exception & )
    {
    }
  }//if( fission_nuc ) / else

  answer["photons"] = nlohmann::json{ {"columns", std::move(columns)}, {"rows", std::move(rows)} };

  if( nuc && cascade )
  {
    nlohmann::json cascade_rows = nlohmann::json::array();

    for( const coincidence_info_t &coinc : nuc_gamma_coincidences )
    {
      const double coinc_amp = std::get<1>(coinc) * std::get<4>(coinc);
      const SandiaDecay::Transition * const trans = std::get<0>(coinc);
      string transition;
      if( trans && trans->parent )
        transition = trans->parent->symbol + " -> " + (trans->child ? trans->child->symbol : "various"s);

      cascade_rows.push_back( { round_to_decimal_places(std::get<2>(coinc), 2),
                                round_to_decimal_places(std::get<3>(coinc), 2),
                                round_to_sig_figs(coinc_amp, 4),
                                std::move(transition) } );
    }//for( const coincidence_info_t &coinc : nuc_gamma_coincidences )

    answer["cascadeSums"] = nlohmann::json{
      {"columns", {"energy1_keV", "energy2_keV", "coincidenceIntensity", "transition"}},
      {"rows", std::move(cascade_rows)}
    };
    answer["cascadeSumsNote"] = "coincidenceIntensity is how often the two photons are emitted together"
                                " - not a detection rate; apply attenuation/detection efficiency to each"
                                " photon individually, then multiply by it.";
  }//if( nuc && cascade )

  return answer;
}//nlohmann::json executeGetSourcePhotons(const nlohmann::json& params, InterSpec* interspec)



nlohmann::json ToolRegistry::executeGetAttenuationOfShielding( nlohmann::json params, InterSpec* interspec )
{
  using namespace PhysicalUnits;

  // Normalize fields in case they're stringified JSON (resolve keys case-insensitively first)
  const string energies_key = find_case_insensitive_key( "Energies", params );
  const string shielding_key = find_case_insensitive_key( "Shielding", params );
  normalize_json_field( params, energies_key );
  normalize_json_field( params, shielding_key );

  // Parse the energies array
  if( !params.contains(energies_key) || !params[energies_key].is_array() )
    throw runtime_error( "Energies parameter must be specified as an array." );

  const json& energies_json = params[energies_key];
  vector<double> energies;
  for( const auto& energy_val : energies_json )
  {
    energies.push_back( get_double( energy_val ) * keV );
  }

  if( energies.empty() )
    throw runtime_error( "At least one energy must be specified." );

  // Parse the shielding specification
  if( !params.contains(shielding_key) || !params[shielding_key].is_object() )
    throw runtime_error( "Shielding parameter must be specified as an object." );

  const json shielding = canonical_shielding( params[shielding_key] );

  // Determine which shielding format is being used
  const bool has_ad = shielding.contains("AD");
  const bool has_an = shielding.contains("AN");
  const bool has_material = shielding.contains("Material");
  const bool has_thickness = shielding.contains("Thickness");

  // Validate that only one format is specified
  const bool is_generic = has_ad && has_an;
  const bool is_material = has_material && has_thickness;

  if( is_generic && is_material )
    throw runtime_error( "Cannot specify both {AD, AN} and {Material, Thickness}. Use only one format." );

  if( !is_generic && !is_material )
    throw runtime_error( "Shielding must be specified either as {AD, AN} or {Material, Thickness}." );

  // Check for extra fields
  if( is_generic && (has_material || has_thickness) )
    throw runtime_error( "When using {AD, AN} format, do not specify Material or Thickness." );

  if( is_material && (has_ad || has_an) )
    throw runtime_error( "When using {Material, Thickness} format, do not specify AD or AN." );

  json result = json::array();

  // Format 1: Areal density and effective atomic number
  if( is_generic )
  {
    const double areal_density = get_number( shielding, "AD" ) * (g / cm2);
    const double atomic_number = get_number( shielding, "AN" );

    if( atomic_number < 1.0 || atomic_number > 100.0 )
      throw runtime_error( "Atomic number must be between 1 and 100." );

    if( areal_density < 0.0 )
      throw runtime_error( "Areal density must be positive." );

    for( const double energy : energies )
    {
      const double mu = GammaInteractionCalc::transmition_coefficient_generic( atomic_number, areal_density, energy );
      const double transmission_fraction = std::exp( -mu );
      result.push_back( transmission_fraction );
    }
  }
  // Format 2: Material and thickness
  else if( is_material )
  {
    const std::shared_ptr<const MaterialDB> materialDB = MaterialDB::instance();
    if( !materialDB )
      throw runtime_error( "Material database not available." );

    const string material_name = shielding["Material"].get<string>();
    const std::shared_ptr<const Material> material = materialDB->material( material_name );

    if( !material )
      throw runtime_error( "Material '" + material_name + "' not found." );

    const double thickness = LlmTools::parse_length( shielding["Thickness"], "Thickness" );

    for( const double energy : energies )
    {
      const double mu = GammaInteractionCalc::transmition_coefficient_material( material.get(), energy, thickness );
      const double transmission_fraction = std::exp( -mu );
      result.push_back( transmission_fraction );
    }
  }

  return result;
}


nlohmann::json ToolRegistry::executeGetMaterials( InterSpec * /*interspec*/ )
{
  using namespace PhysicalUnits;

  // To keep from overwhelming the context, we will just return a subset of possbile shieldings; this
  //  must include every material the shipped isotopics presets (data/rel_act/) use.
  nlohmann::json materials_array = nlohmann::json{ "acetone", "adipose_tissue_icrp", "air", "aluminum oxide",
    "amber", "ammonia", "bakelite", "baratol high explosive",
    "benzene", "beryllium oxide", "bgo", "blood",
    "bone", "boracitol high explosive", "borax",  "brass",
    "bronze", "butane", "calcium_carbonate", "carbon_dioxide",
    "cellulose_cellophane", "cellulose_nitrate", "celotex", "cesium_iodide",
    "COMPB high explosive", "concrete", "dacron", "dry soil",
    "electronic soup", "ethane", "ethyl_alcohol", "explosive/simulant",
    "fiberglass", "glass_lead", "glass_plate", "glucose",
    "glycerol", "granite", "graphite", "gypsum",
    "Jet fuel", "kapton", "kevlar",  "lipoly",
    "Mock HE 905-03", "Monocalcium phosphate", "muscle", "mylar",
    "nylon 6,6", "nylon-8062", "nylon-6-10", "paraffin", "PBX-9404 high explosive", "PBX-9501 high explosive",
    "pine wood", "plastic_sc_vinyltoluene", "plexiglass", "Plutonium dioxide", "plutonium_dioxide",
    "plywood", "polyacrylonitrile", "polycarbonate",
    "polychlorostyrene", "polyethylene", "polypropylene", "polystyrene", 
    "Polyurethane foam", "propane", "pvc - polyvinyl chloride", "pvt - polyvinyl toluene",
    "pyrex_glass", "rubber_butyl", "rubber_natural", "rubber_neoprene",
    "Salt water", "silver_iodide", "skin", "sodium_iodide", 
    "soft tissue", "soil", "stainless steel ss-304", "stainless-steel nist",
    "Steel - AISI 1040 Med. Carbon", "teflon",
    "Thorium oxide", "titanium_dioxide", "Triuranium octoxide (U3O8)", "UO2 Uranium Dioxide", "Uranium hexafluoride",
    "Uranium metal", "Uranium trioxide", "void", "water","wet soil"
  };

  nlohmann::json result = nlohmann::json::object();
  result["materials"] = std::move( materials_array );
  return result;

  /*
  const std::shared_ptr<const MaterialDB> materialDB = MaterialDB::instance();
  if( !materialDB )
    throw std::runtime_error( "Material database not available." );

  const std::vector<std::shared_ptr<const Material>> &materials = materialDB->materials();

  json result = json::array();
  for( const std::shared_ptr<const Material> &material : materials )
  {
    json material_json;
    material_json["name"] = material->name;
    material_json["density"] = material->density / (g / cm3);
    material_json["effAN"] = material->massWeightedAtomicNumber();

    //if( !material->description.empty() )
    //  material_json["description"] = material->description;

    result.push_back( material_json );
  }

  return result;
  */
}


nlohmann::json ToolRegistry::executeGetMaterialInfo( const nlohmann::json &params, InterSpec * /*interspec*/ )
{
  using namespace PhysicalUnits;

  const std::shared_ptr<const MaterialDB> materialDB = MaterialDB::instance();
  if( !materialDB )
    throw std::runtime_error( "Material database not available." );

  const std::string material_name = params.at( find_case_insensitive_key("material", params) ).get<std::string>();
  const std::shared_ptr<const Material> material = materialDB->material( material_name );

  if( !material )
    throw std::runtime_error( "Material '" + material_name + "' not found." );

  json result;
  result["name"] = material->name;
  result["density"] = material->density / (g / cm3);
  result["effectiveAtomicNumber"] = material->massWeightedAtomicNumber();

  if( !material->description.empty() )
    result["description"] = material->description;

  // Add chemical formula
  result["massFractionChemicalFormula"] = material->chemicalFormula();

  // Add element composition
  if( !material->elements.empty() )
  {
    json elements_json = json::array();
    for( const Material::ElementFractionPair &element_pair : material->elements )
    {
      json element_json;
      element_json["symbol"] = element_pair.first->symbol;
      element_json["name"] = element_pair.first->name;
      element_json["atomicNumber"] = static_cast<int>(element_pair.first->atomicNumber);
      element_json["massFraction"] = element_pair.second;
      elements_json.push_back( element_json );
    }
    result["elements"] = elements_json;
  }

  // Add nuclide composition if present
  if( !material->nuclides.empty() )
  {
    json nuclides_json = json::array();
    for( const Material::NuclideFractionPair &nuclide_pair : material->nuclides )
    {
      json nuclide_json;
      nuclide_json["symbol"] = nuclide_pair.first->symbol;
      nuclide_json["massFraction"] = nuclide_pair.second;
      nuclides_json.push_back( nuclide_json );
    }
    result["nuclides"] = nuclides_json;
  }

  return result;
}//nlohmann::json executeGetMaterialInfo( const nlohmann::json& params, InterSpec* interspec )
  
  
  /* Cooresponds to the "photopeak_detection_efficiency" callback, whose description is:
    "Given an array of source photon energies, returns the fraction of photons that will contribute to a peak in data. The returned answer will include the attenuation factor of shielding (if specified), the fraction of photons making it to the detector (if distance is specified), the detection probability of photons that are incident upon the detector (i.e., the intrinsic detection efficiency) if a detector efficiency function is loaded (use 'detector_efficiency_function_info' tool call with no arguments to see if a detector efficiency function is loaded, and 'available_detector_efficiency_functions' and 'load_detector_efficiency_function' to load an efficiency function), and gives total detection probability.",

   And paramaters accepted is:
   ```
   {
      "type": "object",
      "properties": {
      "Shielding": {
      "type": "array",
      "description": "Optional: An array of shielding objects, applied in order from source to detector. Each shielding layer attenuates the photons that pass through it. Each shielding object must be specified with one of the following formats:\n\n1. **Areal density and effective atomic number**: Provide an object with the keys `AD` (areal density in g/cm²) and `AN` (effective atomic number). Example: `{ \"AD\": 20.25, \"AN\": 26 }`.\n\n2. **Material and thickness**: Provide an object with the keys `Material` (element symbol or name) and `Thickness` (thickness in cm). Example: `{ \"Material\": \"Fe\", \"Thickness\": \"1.25cm\" }`.\n\nAvailable materials include element symbols or names and materials returned by the `get_materials` tool.",
   "items": {
     "type": "object",
     "properties": {
       "AD": {
         "type": "number",
         "description": "Areal density of the shielding material in g/cm²."
       },
       "AN": {
         "type": "number",
         "description": "Effective atomic number of the shielding material."
       },
       "Material": {
         "type": "string",
         "description": "The shielding material, specified as an element symbol or name. Example: 'Fe' or 'Iron'."
       },
       "Thickness": {
         "type": "string",
         "description": "The thickness of the shielding material, specified as a string with units. Example: '1.25cm'."
       }
     },
     "additionalProperties": false
   }
    },
    "Distance": {
      "type": "string",
      "description": "Optional: The distance the detector is from the center of the radioactive source.  If not specified, the gemoetric detection factor will not be accounted for. If a detector efficiency is not currently loaded for the foreground, or the detector efficiency is for a 'fixed geometry', then distance may not be specified. Example distances: '1.25 cm', '3 ft, 2 inches', etc."
    },
    "IncludeAirAttenuation": {
      "type": "boolean",
      "description": "Optional: If true, includes attenuation from air between the source and detector. Only applies when Distance is specified. Defaults to false."
    },
    "Energies": {
      "type": "array",
      "items": {
        "type": "number"
      },
      "description": "An array of photon energy values in keV to apply the calculation to. Each value must be a positive float representing the energy of a photon. Example: [511.0, 1460.8, 2614.5]. The returned attenuation fractions will correspond 1:1 to these input energies."
    }
  },
  "required": ["Energies"]
  ```
*/
nlohmann::json ToolRegistry::executePhotopeakDetectionCalc(nlohmann::json params, InterSpec* interspec)
{
  using namespace std;
  using namespace nlohmann;

  // Step 1: Parse and normalize inputs

  // Normalize fields in case they're stringified JSON (resolve keys case-insensitively first)
  const string energies_key = find_case_insensitive_key( "Energies", params );
  const string shielding_key = find_case_insensitive_key( "Shielding", params );
  normalize_json_field( params, energies_key );
  normalize_json_field( params, shielding_key );

  // Parse Energies - allow single number or array
  vector<double> energies;
  if( params.contains(energies_key) )
  {
    if( params[energies_key].is_number() || params[energies_key].is_string() )
    {
      energies.push_back( get_double( params[energies_key] ) );
    }
    else if( params[energies_key].is_array() )
    {
      for( const auto& energy_val : params[energies_key] )
        energies.push_back( get_double( energy_val ) );
    }
    else
    {
      throw runtime_error( "Energies must be a number or array of numbers" );
    }
  }
  else
  {
    throw runtime_error( "Energies parameter is required" );
  }

  if( energies.empty() )
    throw runtime_error( "At least one energy must be specified" );

  for( const double energy : energies )
  {
    if( energy <= 0.0 )
      throw runtime_error( "All energies must be positive, got " + to_string(energy) + " keV" );
  }

  // Parse Shielding - allow single object or array
  vector<json> shieldings;
  if( params.contains(shielding_key) )
  {
    if( params[shielding_key].is_object() )
    {
      shieldings.push_back( params[shielding_key] );
    }
    else if( params[shielding_key].is_array() )
    {
      shieldings = params[shielding_key].get<vector<json>>();
    }
    else
    {
      throw runtime_error( "Shielding must be an object or array of objects" );
    }
  }

  // Parse Distance (optional)
  const string distance_key = find_case_insensitive_key( "Distance", params );
  const std::optional<double> given_distance = LlmTools::get_length( params, distance_key );
  const bool has_distance = given_distance.has_value();
  const double distance = given_distance.value_or( 0.0 );

  // Parse IncludeAirAttenuation (optional, default false)
  const bool include_air = get_boolean( params, find_case_insensitive_key("IncludeAirAttenuation", params), false );

  // Step 2: Validate parameters

  if( include_air && !has_distance )
    throw runtime_error( "IncludeAirAttenuation requires Distance to be specified" );

  // Get detector and material database
  shared_ptr<SpecMeas> meas = interspec->measurment( SpecUtils::SpectrumType::Foreground );
  shared_ptr<DetectorPeakResponse> detector;
  if( meas )
    detector = meas->detector();

  if( has_distance )
  {
    if( !detector || !detector->isValid() )
      throw runtime_error( "Distance specified but no detector efficiency function is currently loaded (a stand-in DRF"
                           " is not used with a distance)" );

    if( detector->isFixedGeometry() )
      throw runtime_error( "Distance cannot be specified when detector efficiency function is for fixed geometry" );
  }

  const std::shared_ptr<const MaterialDB> materialDB = MaterialDB::instance();
  if( !materialDB )
    throw runtime_error( "Material database not available" );

  // Step 3: Parse shielding objects and calculate thicknesses

  struct ShieldingInfo
  {
    bool is_generic;  // true for AD/AN, false for Material/Thickness
    double atomic_number;
    double areal_density;
    std::shared_ptr<const Material> material;
    double thickness;
  };

  vector<ShieldingInfo> parsed_shieldings;
  double total_shielding_thickness = 0.0;

  for( const json &shield_layer : shieldings )
  {
    const json shield_json = canonical_shielding( shield_layer );

    ShieldingInfo info;
    info.is_generic = false;
    info.atomic_number = 0.0;
    info.areal_density = 0.0;
    info.material = nullptr;
    info.thickness = 0.0;

    const bool has_ad = shield_json.contains("AD");
    const bool has_an = shield_json.contains("AN");
    const bool has_material = shield_json.contains("Material");
    const bool has_thickness = shield_json.contains("Thickness");

    if( has_ad && has_an && !has_material && !has_thickness )
    {
      // Generic shielding (AD/AN format)
      info.is_generic = true;
      info.areal_density = get_double( shield_json["AD"] );
      info.atomic_number = get_double( shield_json["AN"] );
      info.thickness = 0.0;  // Generic shielding has no physical thickness

      if( info.areal_density < 0.0 )
        throw runtime_error( "Areal density (AD) must be non-negative, got " + to_string(info.areal_density) );

      if( info.atomic_number <= 0.0 )
        throw runtime_error( "Atomic number (AN) must be positive, got " + to_string(info.atomic_number) );

      // Convert AD from g/cm2 to PhysicalUnits
      info.areal_density *= (PhysicalUnits::g / PhysicalUnits::cm2);
    }
    else if( has_material && has_thickness && !has_ad && !has_an )
    {
      // Material shielding
      info.is_generic = false;
      const string material_name = shield_json["Material"].get<string>();

      info.material = materialDB->material( material_name );
      if( !info.material )
        throw runtime_error( "Material '" + material_name + "' not found in material database" );

      info.thickness = LlmTools::parse_length( shield_json["Thickness"], "Thickness" );
      total_shielding_thickness += info.thickness;
    }
    else
    {
      throw runtime_error( "Each shielding must have either (AD and AN) or (Material and Thickness), not a mix" );
    }

    parsed_shieldings.push_back( info );
  }

  // Step 4: Calculate air distance
  double air_distance = 0.0;
  if( include_air )
  {
    air_distance = distance - total_shielding_thickness;
    if( air_distance < 0.0 )
      throw runtime_error( "Total shielding thickness (" + to_string(total_shielding_thickness/PhysicalUnits::cm)
                          + " cm) exceeds specified distance (" + to_string(distance/PhysicalUnits::cm) + " cm)" );
  }

  // Step 5: Calculate results for each energy
  json results = json::array();

  for( const double energy_kev : energies )
  {
    const double energy = energy_kev * PhysicalUnits::keV;

    json result;
    result["energy"] = round_to_decimal_places( energy_kev, 2 );

    double final_efficiency = 1.0;

    // Calculate shielding attenuations
    json shielding_attenuations = json::array();
    for( const ShieldingInfo &shield : parsed_shieldings )
    {
      double attenuation;

      if( shield.is_generic )
      {
        const double mu = GammaInteractionCalc::transmition_coefficient_generic( shield.atomic_number,
                                                                                 shield.areal_density, energy );
        attenuation = exp( -mu );
      }
      else
      {
        const double mu = GammaInteractionCalc::transmition_coefficient_material( shield.material.get(),
                                                                                  energy, shield.thickness );
        attenuation = exp( -mu );
      }

      shielding_attenuations.push_back( round_to_sig_figs(attenuation, 6) );
      final_efficiency *= attenuation;
    }

    if( !shielding_attenuations.empty() )
      result["shieldingAttenuations"] = shielding_attenuations;

    // Calculate air attenuation
    if( include_air )
    {
      const double mu = GammaInteractionCalc::transmission_coefficient_air( energy, air_distance );
      const double air_attenuation = exp( -mu );
      result["airAttenuation"] = round_to_sig_figs( air_attenuation, 6 );
      final_efficiency *= air_attenuation;
    }

    // With a distance, the detector's absolute efficiency there - `efficiency()` is the DRF's own
    //  answer: the flat-disk model, or a geometry-modeled detector's (a Monte-Carlo response, an
    //  efficiency transfer, an imported efficiency grid), near field included.  The solid angle and
    //  far-field intrinsic efficiency - both of the crystal the efficiency is modeled for - are then
    //  only a breakdown, which a geometry-modeled detector need not multiply to close in.
    if( detector && detector->isValid() )
    {
      const float flt_energy = static_cast<float>( energy );
      const double intrinsic_eff = detector->isFixedGeometry()
                                     ? detector->farFieldIntrinsicEfficiency( flt_energy )
                                     : detector->intrinsicEfficiencyEval( flt_energy ).value;
      result["detectorIntrinsicEfficiency"] = round_to_sig_figs( intrinsic_eff, 6 );

      if( has_distance )
      {
        const double solid_angle = detector->geometricEfficiency( distance );
        result["distanceGeometryFactor"] = round_to_sig_figs( solid_angle, 6 );

        const double abs_eff = detector->efficiency( energy, distance );
        result["detectorAbsoluteEfficiency"] = round_to_sig_figs( abs_eff, 6 );
        final_efficiency *= abs_eff;
      }else
      {
        final_efficiency *= intrinsic_eff;
      }//if( has_distance ) / else

      // The detector efficiency's relative uncertainty: what the DRF states, plus any geometry-model
      //  part.  An uncertainty assumed for a DRF that states none is reported separately, not used.
      const DrfModifyCalc::UncertSummary drf_uncert
                              = has_distance ? DrfModifyCalc::uncertSummary( *detector, energy, distance )
                                             : DrfModifyCalc::uncertSummary( *detector, energy );
      result["detectorEffFracUncert"] = round_to_sig_figs( drf_uncert.usedFrac( false ), 3 );
      result["detectorEffFracUncertModel"] = round_to_sig_figs( drf_uncert.model, 3 );
      if( drf_uncert.dataIsAssumed )
        result["detectorAssumedFracUncertNotUsed"] = round_to_sig_figs( drf_uncert.data, 3 );
    }//if( detector && detector->isValid() )

    result["finalEfficiency"] = round_to_sig_figs( final_efficiency, 6 );
    results.push_back( result );
  }

  // Step 6: Build and return result
  json response;
  response["energies"] = energies;
  response["results"] = results;

  // Else an efficiency of 1.0 at every energy reads as if the detector's efficiency was flat
  if( !detector || !detector->isValid() )
    response["note"] = "No detector efficiency function is loaded, so 'finalEfficiency' is only the transmission of the"
                       " shielding; how the detector's efficiency falls with energy is not included.";

  return response;
}//nlohmann::json executePhotopeakDetectionCalc(const nlohmann::json& params, InterSpec* interspec)
  

namespace
{
  /** The detectors in the Detector Efficiency dialog's Library - InterSpec's own, the user data folder,
   user library packages, and folders the user added (as DrfSelect lists them) - one per name: the one a
   lookup by that name gets (UserLibrary::resolve: the user's recorded choice, else the user's own over a
   package's over InterSpec's).  Hidden locations and disabled items are left out.  Sorted by name.
   */
  vector<pair<string,DrfLibrary::Entry>> library_detectors_by_name( InterSpec *interspec )
  {
    vector<DrfLibrary::Location> locations = DrfLibrary::standardLocations();
    if( interspec )
    {
      try
      {
        locations = DrfSelect::libraryLocations( interspec );
      }catch( std::exception & )
      {
      }
    }//if( interspec )

    return DrfLibrary::entriesByName( locations );
  }//library_detectors_by_name(...)


  /** A DRF name lower-cased and trimmed for loose matching; with `strip_suffix`, without a trailing
   " (...)" like the " (160%)" library names can carry.
   */
  string drf_library_base_name( const string &name, const bool strip_suffix )
  {
    string base = name;
    const size_t paren = base.rfind( " (" );
    if( strip_suffix && (paren != string::npos) && !base.empty() && (base.back() == ')') )
      base = base.substr( 0, paren );
    SpecUtils::to_lower_ascii( base );
    SpecUtils::trim( base );
    return base;
  }//drf_library_base_name(...)
}//namespace


  /** cooresponds to the `available_detector_efficiency_functions` tool call, which has the description:
   "Returns a list of detector efficiency function names, and the detector efficiency source, that can be loaded to the foreground spectrum."
 */
nlohmann::json ToolRegistry::executeAvailableDetectors(const nlohmann::json& params, InterSpec* interspec)
{
  json result = json::array();

  // Track detector names we've already added to avoid duplicates
  std::set<std::string> addedDetectors;

  // Get currently loaded detector to add at the end if not already in list
  std::shared_ptr<DetectorPeakResponse> currentDet;
  if( interspec )
  {
    std::shared_ptr<SpecMeas> meas = interspec->measurment( SpecUtils::SpectrumType::Foreground );
    if( meas )
      currentDet = meas->detector();
  }

  // The detectors in the Detector Efficiency dialog's Library (InterSpec's own, the user data folder,
  //  user library packages, and folders the user added), one per name.
  try
  {
    for( const pair<string,DrfLibrary::Entry> &named : library_detectors_by_name( interspec ) )
    {
      if( addedDetectors.count( named.first ) )
        continue;

      json detectorInfo;
      detectorInfo["name"] = named.first;
      detectorInfo["source"] = "DefaultAvailable";
      if( named.second.summary && !named.second.summary->description.empty() )
        detectorInfo["description"] = named.second.summary->description;

      result.push_back( detectorInfo );
      addedDetectors.insert( named.first );
    }
  }catch( std::exception &e )
  {
    std::cerr << "Error listing the detector library: " << e.what() << std::endl;
  }

  // Add currently loaded detector at the end if it exists and hasn't been added yet
  if( currentDet && currentDet->isValid() && !currentDet->name().empty()
      && !addedDetectors.count(currentDet->name()) )
  {
    json detectorInfo;
    detectorInfo["name"] = currentDet->name();
    detectorInfo["source"] = "CurrentlyLoaded";
    if( !currentDet->description().empty() )
      detectorInfo["description"] = currentDet->description();

    result.push_back( detectorInfo );
    addedDetectors.insert( currentDet->name() );
  }

  // Add previously used detectors from database
  if( interspec )
  {
    try
    {
      std::shared_ptr<DataBaseUtils::DbSession> sql = interspec->sql();
      if( sql )
      {
        DataBaseUtils::DbTransaction transaction( *sql );

        Wt::Dbo::collection<Wt::Dbo::ptr<DetectorPeakResponse>> det_effs
          = sql->session()->find<DetectorPeakResponse>()
                           .where( "InterSpecUser_id = ?" ).bind( interspec->user().id() )
                           .orderBy( "-1*m_lastUsedUtc" );

        for( auto iter = det_effs.begin(); iter != det_effs.end(); ++iter )
        {
          Wt::Dbo::ptr<DetectorPeakResponse> det_ptr = *iter;
          if( !det_ptr )
            continue;

          const std::string detName = det_ptr->name();
          if( detName.empty() || addedDetectors.count(detName) )
            continue;

          json detectorInfo;
          detectorInfo["name"] = detName;
          detectorInfo["source"] = "UserPreviouslyUsed";

          const std::string detDesc = det_ptr->description();
          if( !detDesc.empty() )
            detectorInfo["description"] = detDesc;

          result.push_back( detectorInfo );
          addedDetectors.insert( detName );
        }

        transaction.commit();
      }
    }catch( std::exception &e )
    {
      std::cerr << "Error getting previously used detectors from database: " << e.what() << std::endl;
    }
  }

  // Build the final response object with the array and top-level fields.  There can be a hundred
  //  detectors, so they are just names, grouped by where they are from; the descriptions of the library's
  //  mostly repeat the name, but those of the user's own can be what tells them apart.
  json response;
  response["detectors"] = json::object();
  for( const json &detector : result )
  {
    response["detectors"][detector["source"].get<string>()].push_back( detector["name"] );
    if( (detector["source"] != "DefaultAvailable") && detector.contains( "description" ) )
      response["detectorDescriptions"][detector["name"].get<string>()] = detector["description"];
  }

  // Currently loaded detector
  if( currentDet && currentDet->isValid() && !currentDet->name().empty() )
    response["currentlyLoadedDetector"] = currentDet->name();
  else
    response["currentlyLoadedDetector"] = nullptr;

  // Suggested detector: try to match the foreground spectrum metadata to a known DRF
  response["suggestedDetector"] = nullptr;
  if( interspec )
  {
    shared_ptr<SpecMeas> foreground = interspec->measurment( SpecUtils::SpectrumType::Foreground );
    if( foreground )
    {
      const string serial = foreground->instrument_id();
      const SpecUtils::DetectorType detType = foreground->detector_type();
      const string model = foreground->instrument_model();
      const string manufacturer = foreground->manufacturer();

      shared_ptr<DetectorPeakResponse> suggested;

      // 1) Check user-preferred DRF (by serial number or model)
      try
      {
        shared_ptr<DataBaseUtils::DbSession> sql = interspec->sql();
        if( sql )
        {
          suggested = DrfSelect::getUserPreferredDetector( sql, interspec->user().id(),
                                                           serial, detType, model );
        }
      }catch( std::exception & )
      {
      }

      // 2) Try relative efficiency DRFs by DetectorType/manufacturer/model
      if( !suggested )
      {
        try
        {
          suggested = DrfSelect::initARelEffDetector( detType, manufacturer, model );
        }catch( std::exception & )
        {
        }
      }

      // 3) Try GADRAS DRFs by DetectorType
      if( !suggested && (detType != SpecUtils::DetectorType::Unknown) )
      {
        try
        {
          suggested = DrfSelect::initAGadrasDetector( detType, DrfSelect::gadrasDrfSearchPaths( interspec ) );
        }catch( std::exception & )
        {
        }
      }

      if( suggested && suggested->isValid() && !suggested->name().empty() )
        response["suggestedDetector"] = suggested->name();
    }//if( foreground )
  }//if( interspec )

  return response;
}//nlohmann::json executeAvailableDetectors(const nlohmann::json& params, InterSpec* interspec)


std::shared_ptr<DetectorPeakResponse> ToolRegistry::findDetectorByIdentifier(
  const std::string& identifier,
  const std::string& detectorName,
  const std::string& sourceHint,
  InterSpec* interspec,
  std::string& loadedFrom,
  std::vector<std::string> *notes
)
{
  std::shared_ptr<DetectorPeakResponse> drf;
  loadedFrom.clear();

  // Helper lambda to try loading from a file path
  auto tryLoadFromFilePath = [&](const std::string& client_path) -> std::shared_ptr<DetectorPeakResponse> {
    // An MCP agent server only reads from the calling session's directory.
    std::string path;
    try
    {
      path = resolve_client_file_path( client_path );
    }catch( std::exception & )
    {
      return nullptr;
    }

    if( !SpecUtils::is_file(path) && !SpecUtils::is_directory(path) )
      return nullptr;

    // Try as GADRAS directory
    if( SpecUtils::is_directory(path) )
    {
      try
      {
        std::shared_ptr<DetectorPeakResponse> det = DrfSelect::initAGadrasDetectorFromDirectory( path );
        if( det && det->isValid() )
        {
          loadedFrom = "GadrasDirectory";
          return det;
        }
      }catch( std::exception & )
      {
      }
    }

    // Read file contents to check format
    try
    {
#ifdef _WIN32
      const std::wstring wpath = SpecUtils::convert_from_utf8_to_utf16(path);
      std::ifstream input( wpath.c_str(), std::ios_base::binary | std::ios_base::in );
#else
      std::ifstream input( path.c_str(), std::ios_base::binary | std::ios_base::in );
#endif

      if( input.is_open() )
      {
        std::string contents;
        input.seekg( 0, std::ios::end );
        contents.resize( input.tellg() );
        input.seekg( 0, std::ios::beg );
        input.read( &contents[0], contents.size() );
        input.close();

        // Check if contents look like a URI (starts with VER= or contains DRF parameters)
        if( contents.find("VER=") != std::string::npos
            || (contents.find("DIAM=") != std::string::npos && contents.find("EFFT=") != std::string::npos) )
        {
          try
          {
            std::shared_ptr<DetectorPeakResponse> det = std::make_shared<DetectorPeakResponse>();
            det->fromAppUrl( contents, notes );
            if( det->isValid() )
            {
              loadedFrom = "FilePath";
              return det;
            }
          }catch( std::exception & )
          {
            // Not a valid URI format, continue to other formats
          }
        }

        // Check if it looks like XML
        if( contents.find("<?xml") != std::string::npos || contents.find("<DetectorPeakResponse") != std::string::npos )
        {
          std::shared_ptr<DetectorPeakResponse> det = std::make_shared<DetectorPeakResponse>();
          rapidxml::xml_document<char> doc;
          doc.parse<rapidxml::parse_trim_whitespace | rapidxml::parse_normalize_whitespace>( &contents[0] );
          rapidxml::xml_node<char> *node = doc.first_node();
          if( node )
          {
            det->fromXml( node );
            if( det->isValid() )
            {
              loadedFrom = "FilePath";
              return det;
            }
          }
        }
      }
    }catch( std::exception & )
    {
    }

    string choose_detector_msg;  // Which detectors the file has, if the one to use is not known

    // Try as RelEff CSV file
    try
    {
      std::vector<std::string> credits;
      std::vector<std::shared_ptr<DetectorPeakResponse>> drfs;

#ifdef _WIN32
      const std::wstring wpath = SpecUtils::convert_from_utf8_to_utf16(path);
      std::ifstream input( wpath.c_str(), std::ios_base::binary | std::ios_base::in );
#else
      std::ifstream input( path.c_str(), std::ios_base::binary | std::ios_base::in );
#endif

      if( input.is_open() )
      {
        DetectorPeakResponse::parseMultipleRelEffDrfCsv( input, credits, drfs, notes );
        if( notes && drfs.empty() )
          notes->clear();  // it is another kind of file

        if( !detectorName.empty() )
        {
          // Find specific detector by name
          for( const auto& det : drfs )
          {
            if( det && det->isValid() && det->name() == detectorName )
            {
              loadedFrom = "FilePath";
              return det;
            }
          }
        }
        else if( drfs.size() == 1 && drfs[0] && drfs[0]->isValid() )
        {
          // Only one detector in file
          loadedFrom = "FilePath";
          return drfs[0];
        }

        // List available DRF names so the caller can retry with the correct detectorName
        for( const auto &det : drfs )
        {
          if( det && det->isValid() )
          {
            choose_detector_msg += (choose_detector_msg.empty() ? "'" : ", '") + det->name() + "'";
            if( !det->description().empty() )
              choose_detector_msg += " (" + det->description() + ")";
          }
        }

        if( !choose_detector_msg.empty() )
        {
          choose_detector_msg = (detectorName.empty()
              ? ("File contains " + to_string( drfs.size() ) + " detectors.")
              : ("File does not contain a detector named '" + detectorName + "'."))
            + " Please specify the 'detectorName' parameter of load_detector_efficiency_function. Available detectors: "
            + choose_detector_msg;
        }
      }
    }catch( std::exception & )
    {
    }

    // Try as a CSV file from the Make Detector Response tool
    try
    {
      const std::shared_ptr<DetectorPeakResponse> det = DrfSelect::parseInterSpecRelEffCsvFile( path, notes );
      if( det && det->isValid() )
      {
        loadedFrom = "FilePath";
        return det;
      }
    }catch( std::exception & )
    {
    }

    // Try as ECC file
    try
    {
#ifdef _WIN32
      const std::wstring wpath = SpecUtils::convert_from_utf8_to_utf16(path);
      std::ifstream input( wpath.c_str(), std::ios_base::binary | std::ios_base::in );
#else
      std::ifstream input( path.c_str(), std::ios_base::binary | std::ios_base::in );
#endif

      if( input.is_open() )
      {
        const DetectorPeakResponse::EccParseResult result = DetectorPeakResponse::parseEccFile( input );
        std::shared_ptr<DetectorPeakResponse> det = result.drf;
        if( det && det->isValid() )
        {
          loadedFrom = "FilePath";
          return det;
        }
      }
    }catch( std::exception & )
    {
    }

    if( !choose_detector_msg.empty() )
      throw std::runtime_error( choose_detector_msg );

    return nullptr;
  };

  // The detector of this name in the Detector Efficiency dialog's Library (the one a lookup by name
  //  gets - see library_detectors_by_name).  With `inexact`, a unique case-insensitive match, or a
  //  unique library name whose base (a " (160%)"-like suffix removed) is the identifier as given -
  //  the identifier's own suffix is not removed, so "Foo (40%)" never loads "Foo (160%)".
  const auto tryLoadFromLibrary = [&identifier, interspec]( const bool inexact ) -> shared_ptr<DetectorPeakResponse> {
    try
    {
      const vector<pair<string,DrfLibrary::Entry>> library = library_detectors_by_name( interspec );

      // The one entry `is_match` picks out, or nullptr if none or several.
      const auto unique_match = [&library]( const std::function<bool(const string &)> &is_match )
                                                                      -> const DrfLibrary::Entry * {
        const DrfLibrary::Entry *found = nullptr;
        for( const pair<string,DrfLibrary::Entry> &named : library )
        {
          if( !is_match( named.first ) )
            continue;
          if( found )
            return nullptr;
          found = &named.second;
        }
        return found;
      };//unique_match

      const DrfLibrary::Entry *match = nullptr;
      if( !inexact )
      {
        for( const pair<string,DrfLibrary::Entry> &named : library )
        {
          if( named.first == identifier )
          {
            match = &named.second;
            break;
          }
        }
      }else
      {
        match = unique_match( [&identifier]( const string &name ){
          return SpecUtils::iequals_ascii( name, identifier );
        } );

        if( !match )
        {
          const string wanted = drf_library_base_name( identifier, false );
          match = unique_match( [&wanted]( const string &name ){
            return drf_library_base_name( name, true ) == wanted;
          } );
        }
      }//if( !inexact ) / else

      if( match )
      {
        const shared_ptr<const DetectorPeakResponse> det = DrfLibrary::loadDrf( *match, nullptr );
        if( det && det->isValid() )
          return make_shared<DetectorPeakResponse>( *det );
      }
    }catch( std::exception &e )
    {
      std::cerr << "Error loading '" << identifier << "' from the detector library: " << e.what() << std::endl;
    }

    return nullptr;
  };//tryLoadFromLibrary

  const bool use_library = ((sourceHint == "DefaultAvailable") || (sourceHint == "AnySource"));
  if( use_library )
  {
    drf = tryLoadFromLibrary( false );
    if( drf )
      loadedFrom = "DefaultAvailable";
  }

  // Try from user previously used
  if( !drf && interspec && (sourceHint == "UserPreviouslyUsed" || sourceHint == "AnySource") )
  {
    try
    {
      std::shared_ptr<DataBaseUtils::DbSession> sql = interspec->sql();
      if( sql )
      {
        DataBaseUtils::DbTransaction transaction( *sql );
        Wt::Dbo::collection<Wt::Dbo::ptr<DetectorPeakResponse>> det_effs
          = sql->session()->find<DetectorPeakResponse>()
                           .where( "InterSpecUser_id = ?" ).bind( interspec->user().id() )
                           .where( "m_name = ?" ).bind( identifier );

        Wt::Dbo::ptr<DetectorPeakResponse> det_ptr;
        if( det_effs.size() > 0 )
          det_ptr = *det_effs.begin();

        // A name earlier versions saved as something else than UTF-8 is only converted when it is read
        const bool non_ascii = std::any_of( begin(identifier), end(identifier), []( const char c ){ return (static_cast<unsigned char>(c) > 127); } );
        if( !det_ptr && non_ascii )
        {
          const Wt::Dbo::collection<Wt::Dbo::ptr<DetectorPeakResponse>> all_effs
            = sql->session()->find<DetectorPeakResponse>().where( "InterSpecUser_id = ?" ).bind( interspec->user().id() );
          for( const Wt::Dbo::ptr<DetectorPeakResponse> &det : all_effs )
          {
            if( !det_ptr && (det->name() == identifier) )
              det_ptr = det;
          }
        }//if( might be stored differently )

        if( det_ptr )
        {
          drf = std::make_shared<DetectorPeakResponse>( *det_ptr );
          loadedFrom = "UserPreviouslyUsed";
        }
        transaction.commit();
      }
    }catch( std::exception & )
    {
    }
  }

  // Try as file path
  if( !drf && (sourceHint == "FilePath" || sourceHint == "GadrasDirectory" || sourceHint == "AnySource") )
  {
    drf = tryLoadFromFilePath( identifier );
  }

  // Try as URI
  if( !drf && (sourceHint == "URI" || sourceHint == "AnySource") )
  {
    try
    {
      std::shared_ptr<DetectorPeakResponse> det = std::make_shared<DetectorPeakResponse>();
      det->fromAppUrl( identifier, notes );
      if( det->isValid() )
      {
        drf = det;
        loadedFrom = "URI";
      }
    }catch( std::exception & )
    {
      // Not a valid URI or failed to parse
    }
  }

  // Only once no source has the exact name, a near-miss of a library name (e.g., without its
  //  " (NN%)" suffix) - so it never shadows, e.g., a previously used DRF of exactly that name.
  if( !drf && use_library )
  {
    drf = tryLoadFromLibrary( true );
    if( drf )
      loadedFrom = "DefaultAvailable";
  }

  return drf;
}//findDetectorByIdentifier()


  /** Corresponds to the `load_detector_efficiency_function` callback.
   Description "Loads a detector efficiency function to use for calculations. Can load from default available detectors, user previously used, filesystem path, GADRAS directory, or URI."
   Parameter description:
```
   {
      "type": "object",
      "properties": {
        "identifier": {
          "type": "string",
          "description": "The detector efficiency function identifier. Can be a name from available_detector_efficiency_functions, a filesystem path to a detector file or GADRAS directory, or a URI. Required."
        },
        "detectorName": {
          "type": "string",
          "description": "Optional: The specific detector name to use when the identifier points to a file containing multiple detector efficiencies (e.g., RelEff CSV files). If not specified and the file contains only one detector, that detector will be used. If not specified and the file contains multiple detectors, an error will be returned."
        },
        "source": {
          "type": "string",
          "enum": ["DefaultAvailable", "UserPreviouslyUsed", "FilePath", "GadrasDirectory", "URI", "AnySource"],
          "description": "Optional: Source type hint for loading. DefaultAvailable: built-in detectors. UserPreviouslyUsed: user's database. FilePath: filesystem path to detector file. GadrasDirectory: GADRAS detector directory. URI: web URI. AnySource: try all options in order. Defaults to AnySource if not specified."
        }
      },
      "required": ["identifier"]
    }
   ```
 */
nlohmann::json ToolRegistry::executeLoadDetectorEfficiency( const nlohmann::json &params, InterSpec *interspec )
{
  if( !interspec )
    throw std::runtime_error( "No InterSpec session available." );

  // Check if a foreground spectrum is loaded
  shared_ptr<SpecMeas> foreground = interspec->measurment( SpecUtils::SpectrumType::Foreground );
  if( !foreground )
    throw std::runtime_error( "Cannot load detector efficiency function: no foreground spectrum is currently loaded. Please load a spectrum file first." );

  shared_ptr<DetectorPeakResponse> drf;
  string loadedFrom;
  vector<string> notes;

  // Check which creation method is being used: formula, energyEfficiencyPairs, or identifier
  const string formula_key = find_case_insensitive_key( "formula", params );
  const string pairs_key = find_case_insensitive_key( "energyEfficiencyPairs", params );
  const string identifier_key = find_case_insensitive_key( "identifier", params );

  const bool hasFormula = params.contains( formula_key ) && params[formula_key].is_string()
                          && !params[formula_key].get<string>().empty();
  const bool hasPairs = params.contains( pairs_key ) && params[pairs_key].is_array()
                        && !params[pairs_key].empty();
  const bool hasIdentifier = params.contains( identifier_key ) && params[identifier_key].is_string()
                             && !params[identifier_key].get<string>().empty();

  // Helper to parse geometry type (defaults to FarFieldIntrinsic)
  auto parseGeometryType = [&]() -> DetectorPeakResponse::EffGeometryType {
    const string geom_key = find_case_insensitive_key( "geometryType", params );
    if( !params.contains( geom_key ) || !params[geom_key].is_string() )
      return DetectorPeakResponse::EffGeometryType::FarFieldIntrinsic;

    const string geomStr = params[geom_key].get<string>();
    if( geomStr == "FarFieldIntrinsic" )   return DetectorPeakResponse::EffGeometryType::FarFieldIntrinsic;
    if( geomStr == "FarFieldAbsolute" )    return DetectorPeakResponse::EffGeometryType::FarFieldAbsolute;
    if( geomStr == "FixedGeomTotalAct" )   return DetectorPeakResponse::EffGeometryType::FixedGeomTotalAct;
    if( geomStr == "FixedGeomActPerCm2" )  return DetectorPeakResponse::EffGeometryType::FixedGeomActPerCm2;
    if( geomStr == "FixedGeomActPerM2" )   return DetectorPeakResponse::EffGeometryType::FixedGeomActPerM2;
    if( geomStr == "FixedGeomActPerGram" ) return DetectorPeakResponse::EffGeometryType::FixedGeomActPerGram;
    throw std::runtime_error( "Invalid geometryType: '" + geomStr + "'" );
  };

  // Helper to parse detector diameter
  auto parseDiameter = [&]() -> float {
    const string diam_key = find_case_insensitive_key( "detectorDiameter", params );
    return static_cast<float>( LlmTools::get_length( params, diam_key ).value_or( 0.0 ) );
  };

  // Helper to parse characterization distance, which an absolute efficiency can not do without
  auto parseCharDist = [&]( const DetectorPeakResponse::EffGeometryType geomType ) -> double {
    const string dist_key = find_case_insensitive_key( "characterizationDistance", params );
    const double distance = LlmTools::get_length( params, dist_key ).value_or( 0.0 );
    if( (geomType == DetectorPeakResponse::EffGeometryType::FarFieldAbsolute) && (distance <= 0.0) )
      throw std::runtime_error( "characterizationDistance is required for the FarFieldAbsolute geometry type." );
    return distance;
  };

  // Helper to get energy units multiplier (keV vs MeV)
  auto parseEnergyUnits = [&]() -> float {
    const string units_key = find_case_insensitive_key( "energyUnits", params );
    if( !LlmTools::is_given( params, units_key ) )
      return 1.0f; // keV default

    const json &units = params[units_key];
    if( units.is_string() && SpecUtils::iequals_ascii( units.get<string>(), "MeV" ) )
      return 1000.0f;
    if( units.is_string() && SpecUtils::iequals_ascii( units.get<string>(), "keV" ) )
      return 1.0f;
    throw std::runtime_error( "Invalid energyUnits: " + units.dump() + "; it must be 'keV' or 'MeV'." );
  };

  // Helper to get optional DRF name
  auto parseDrfName = [&]() -> string {
    const string name_key = find_case_insensitive_key( "drfName", params );
    if( params.contains( name_key ) && params[name_key].is_string() )
      return params[name_key].get<string>();
    return "";
  };

  // Helper to parse lower/upper energy bounds
  auto parseLowerEnergy = [&]() -> float {
    return static_cast<float>( get_number( params, "lowerEnergy", 0.0 ) );
  };
  auto parseUpperEnergy = [&]() -> float {
    return static_cast<float>( get_number( params, "upperEnergy", 0.0 ) );
  };


  if( hasFormula )
  {
    // Create DRF from mathematical formula
    const string formula = params[formula_key].get<string>();
    const DetectorPeakResponse::EffGeometryType geomType = parseGeometryType();
    const float diameter = parseDiameter();
    const float energyUnits = parseEnergyUnits();
    const float lowerEnergy = parseLowerEnergy();
    const float upperEnergy = parseUpperEnergy();
    const double charDist = parseCharDist( geomType );

    const bool isFarField = (geomType == DetectorPeakResponse::EffGeometryType::FarFieldIntrinsic)
                            || (geomType == DetectorPeakResponse::EffGeometryType::FarFieldAbsolute);
    if( isFarField && (diameter <= 0.0f) )
      throw std::runtime_error( "detectorDiameter is required for FarField geometry types." );

    drf = make_shared<DetectorPeakResponse>();

    try
    {
      drf->setIntrinsicEfficiencyFormula( formula, diameter, energyUnits, lowerEnergy, upperEnergy, geomType );
    }catch( std::exception &e )
    {
      // setIntrinsicEfficiencyFormula may throw with HTML-formatted error messages; strip tags
      string errMsg = e.what();
      // Simple HTML tag removal
      string cleaned;
      bool inTag = false;
      for( const char c : errMsg )
      {
        if( c == '<' ) inTag = true;
        else if( c == '>' ) inTag = false;
        else if( !inTag ) cleaned += c;
      }
      SpecUtils::ireplace_all( cleaned, "&lt;", "<" );
      SpecUtils::ireplace_all( cleaned, "&gt;", ">" );
      SpecUtils::ireplace_all( cleaned, "&amp;", "&" );
      throw std::runtime_error( "Invalid efficiency formula: " + cleaned );
    }

    if( geomType == DetectorPeakResponse::EffGeometryType::FarFieldAbsolute )
      drf->setAbsoluteEfficiencyDistance( charDist );

    const string drfName = parseDrfName();
    drf->setName( drfName.empty() ? "Formula DRF" : drfName );
    drf->setDrfSource( DetectorPeakResponse::DrfSource::UserSpecifiedFormulaDrf );
    loadedFrom = "Formula";
  }
  else if( hasPairs )
  {
    // Create DRF from energy/efficiency pairs
    const json &pairsArray = params[pairs_key];
    if( pairsArray.size() < 2 )
      throw std::runtime_error( "energyEfficiencyPairs must have at least 2 entries." );

    const DetectorPeakResponse::EffGeometryType geomType = parseGeometryType();
    const float diameter = parseDiameter();
    const float energyUnits = parseEnergyUnits();
    const double charDist = parseCharDist( geomType );

    const bool isFarField = (geomType == DetectorPeakResponse::EffGeometryType::FarFieldIntrinsic)
                            || (geomType == DetectorPeakResponse::EffGeometryType::FarFieldAbsolute);
    if( isFarField && (diameter <= 0.0f) )
      throw std::runtime_error( "detectorDiameter is required for FarField geometry types." );

    vector<DetectorPeakResponse::EnergyEffPoint> points;
    for( const auto &p : pairsArray )
    {
      DetectorPeakResponse::EnergyEffPoint pt;

      // The energy is in `energyUnits`, except text with its own units, like "0.662 MeV", which get_number gives in keV
      double energy = get_number( p, "energy" );
      const json &given = p[find_case_insensitive_key( "energy", p )];
      if( !given.is_string() || LlmTools::plain_number( SpecUtils::trim_copy( given.get<string>() ) ) )
        energy *= energyUnits;

      pt.energy = static_cast<float>( energy );
      pt.efficiency = static_cast<float>( get_number( p, "efficiency" ) );
      points.push_back( pt );
    }

    drf = make_shared<DetectorPeakResponse>();
    drf->setEfficiencyPoints( points, diameter, charDist, geomType );

    const string drfName = parseDrfName();
    drf->setName( drfName.empty() ? "EnergyEfficiency DRF" : drfName );
    drf->setDrfSource( DetectorPeakResponse::DrfSource::UserAddedRelativeEfficiencyDrf );
    loadedFrom = "EnergyEfficiencyPairs";
  }
  else if( hasIdentifier )
  {
    // Existing identifier-based flow
    const string identifier = params[identifier_key].get<string>();
    const string detector_name_key = find_case_insensitive_key( "detectorName", params );
    const string detectorName = params.contains( detector_name_key )
      ? params[detector_name_key].get<string>() : string();
    const string source_hint_key = find_case_insensitive_key( "source", params );
    const string sourceHint = params.contains( source_hint_key )
      ? params[source_hint_key].get<string>() : string( "AnySource" );

    drf = ToolRegistry::findDetectorByIdentifier( identifier, detectorName, sourceHint, interspec, loadedFrom, &notes );

    if( !drf || !drf->isValid() )
    {
      string errorMsg = "Failed to load detector efficiency function '" + identifier + "'";
      if( !detectorName.empty() )
        errorMsg += " with detector name '" + detectorName + "'";
      errorMsg += " from source hint: " + sourceHint;

      // Suggest library names containing the identifier, so a near-miss name can be corrected.
      try
      {
        // Without any " (...)" suffix, so e.g. "Foo (40%)" suggests "Foo (160%)" - but only as that is another detector,
        //  it is not loaded in place of it.
        const string wanted = drf_library_base_name( identifier, true );
        const bool is_other_detector = (wanted != drf_library_base_name( identifier, false ));
        string similar, only_similar;
        size_t num_similar = 0;
        for( const pair<string,DrfLibrary::Entry> &named : library_detectors_by_name( interspec ) )
        {
          string name = named.first;
          SpecUtils::to_lower_ascii( name );
          const size_t pos = wanted.empty() ? string::npos : name.find( wanted );
          if( (pos != string::npos) && (num_similar < 10) )
          {
            similar += (num_similar ? ", '" : "'") + named.first + "'";
            num_similar += 1;

            // Whole words only, so "HPGe 4" is not taken to be "HPGe 40%"
            const size_t end_pos = pos + wanted.size();
            const bool whole_words = ((pos == 0) || !std::isalnum( static_cast<unsigned char>(name[pos-1]) ))
                         && ((end_pos >= name.size()) || !std::isalnum( static_cast<unsigned char>(name[end_pos]) ));
            only_similar = (whole_words && (num_similar == 1)) ? named.first : string();
          }
        }

        // If the name can only mean one detector (e.g., "Detective-X" for "ORTEC Detective-X_LANL_100cm (59%)"),
        //  use it, and say so.
        if( !only_similar.empty() && detectorName.empty() && !is_other_detector )
        {
          drf = ToolRegistry::findDetectorByIdentifier( only_similar, detectorName, sourceHint, interspec, loadedFrom );
          if( drf && drf->isValid() )
            notes.push_back( "There is no detector named '" + identifier + "'; loaded '" + only_similar
                             + "', the only one with that in its name." );
        }

        if( num_similar )
          errorMsg += ". Similar names in available_detector_efficiency_functions: " + similar;
      }catch( std::exception & )
      {
      }

      if( !drf || !drf->isValid() )
        throw std::runtime_error( errorMsg );
    }//if( !drf || !drf->isValid() )
  }
  else
  {
    throw std::runtime_error( "Must specify one of: 'identifier', 'formula', or 'energyEfficiencyPairs'." );
  }

  if( !drf || !drf->isValid() )
    throw std::runtime_error( "Failed to create a valid detector efficiency function." );

  // Sanity check: evaluate efficiency at a few energies to catch garbage input
  {
    const bool isFarField
      = (drf->geometryType() == DetectorPeakResponse::EffGeometryType::FarFieldIntrinsic)
        || (drf->geometryType() == DetectorPeakResponse::EffGeometryType::FarFieldAbsolute);
    const bool isFixedGeom = !isFarField;

    const float checkEnergies[] = { 100.0f, 500.0f, 1000.0f, 2000.0f };
    for( const float energy : checkEnergies )
    {
      try
      {
        const float eff = drf->farFieldIntrinsicEfficiency( energy );
        if( (std::isnan)( eff ) || (std::isinf)( eff ) )
        {
          throw std::runtime_error( "DRF gives NaN/Inf efficiency at " + to_string( static_cast<int>( energy ) )
            + " keV. Check your formula or data." );
        }
        if( !isFixedGeom && (eff < 0.0f || eff > 1.0f) )
        {
          throw std::runtime_error( "DRF gives unreasonable intrinsic efficiency ("
            + to_string( eff ) + ") at " + to_string( static_cast<int>( energy ) )
            + " keV; expected 0.0 to 1.0 for non-fixed geometry." );
        }
      }catch( const std::runtime_error & )
      {
        throw; // Re-throw our sanity-check errors
      }catch( std::exception & )
      {
        // Efficiency evaluation at this energy may be out of range; skip
      }
    }//for( loop over check energies )
  }

  // Load the detector into InterSpec
  interspec->detectorChanged().emit( drf );

  // Return rich DRF info
  json result = buildDrfInfoJson( drf );
  result["success"] = true;
  result["source"] = loadedFrom;
  if( !notes.empty() )
    result["warnings"] = notes;

  return result;
}//nlohmann::json executeLoadDetectorEfficiency(const nlohmann::json& params, InterSpec* interspec)
  

/** Cooresponds to the `detector_efficiency_function_info` tool call.
 Description: "Returns information (name, description, if has FWHM info, or if is fixed geometry, etc) about either the currently loaded detector efficiency function, or if a name is specified, that detectors efficiency function.",
 Parameter description:
 ```
 {
   "type": "object",
   "properties": {
     "name": {
       "type": "string",
       "description": "Optional: The name of the detector efficiency function to return information about. If not specified, will return information about the currently loaded detector efficiency function."
     }
   },
   "required": []
 }
 ```
*/
nlohmann::json ToolRegistry::executeGetDetectorInfo(const nlohmann::json& params, InterSpec* interspec)
{
  if( !interspec )
    throw std::runtime_error( "No InterSpec session available." );

  std::shared_ptr<DetectorPeakResponse> drf;

  // Check if a specific detector name was requested
  const string name_key = find_case_insensitive_key( "name", params );
  if( params.contains(name_key) && params[name_key].is_string() && !params[name_key].get<std::string>().empty() )
  {
    const std::string name = params[name_key].get<std::string>();
    std::string loadedFrom;

    // Use helper function to find the detector
    drf = ToolRegistry::findDetectorByIdentifier( name, "", "AnySource", interspec, loadedFrom );

    if( !drf )
    {
      throw std::runtime_error( "Detector efficiency function '" + name + "' not found." );
    }
  }
  else
  {
    // Get currently loaded detector
    std::shared_ptr<SpecMeas> meas = interspec->measurment( SpecUtils::SpectrumType::Foreground );
    if( meas )
      drf = meas->detector();

    if( !drf )
    {
      // Still an error (agents rely on it), but saying what the qualitative tools use instead
      string msg = "No detector efficiency function currently loaded.";
      const AnalystChecks::ChecksDrf checks = AnalystChecks::drf_for_checks( interspec, SpecUtils::SpectrumType::Foreground );
      if( checks.isStandIn )
        msg += "  The qualitative tools use the stand-in DRF '" + checks.standInName + "' in its place, for "
               + AnalystChecks::stand_in_drf_used_for() + ".";
      throw std::runtime_error( msg );
    }
  }

  return buildDrfInfoJson( drf );
}//nlohmann::json executeGetDetectorInfo(InterSpec* interspec)


nlohmann::json ToolRegistry::buildDrfInfoJson( const std::shared_ptr<DetectorPeakResponse> &drf )
{
  assert( drf );
  if( !drf )
    throw std::runtime_error( "No detector efficiency function provided." );

  json result;
  result["name"] = drf->name();
  result["description"] = drf->description();
  result["isValid"] = drf->isValid();
  result["hasResolutionInfo"] = drf->hasResolutionInfo();

  // Geometry type
  const DetectorPeakResponse::EffGeometryType geomType = drf->geometryType();
  std::string geomTypeStr;
  std::string geomTypeDesc;

  switch( geomType )
  {
    case DetectorPeakResponse::EffGeometryType::FarFieldIntrinsic:
    case DetectorPeakResponse::EffGeometryType::FarFieldAbsolute:
      geomTypeStr = "FarField";
      geomTypeDesc = "Detection efficiency varies with ~1/r\xC2\xB2";  // ~1/r²
      break;
    case DetectorPeakResponse::EffGeometryType::FixedGeomTotalAct:
      geomTypeStr = "FixedGeomTotalAct";
      geomTypeDesc = "Fixed geometry, full-energy efficiency per source decay (total activity)";
      break;
    case DetectorPeakResponse::EffGeometryType::FixedGeomActPerCm2:
      geomTypeStr = "FixedGeomActPerCm2";
      geomTypeDesc = "Fixed geometry, efficiency per cm\xC2\xB2 surface area";  // cm²
      break;
    case DetectorPeakResponse::EffGeometryType::FixedGeomActPerM2:
      geomTypeStr = "FixedGeomActPerM2";
      geomTypeDesc = "Fixed geometry, efficiency per m\xC2\xB2 surface area";  // m²
      break;
    case DetectorPeakResponse::EffGeometryType::FixedGeomActPerGram:
      geomTypeStr = "FixedGeomActPerGram";
      geomTypeDesc = "Fixed geometry, efficiency per gram of source";
      break;
  }

  result["geometryType"] = geomTypeStr;
  result["geometryTypeDescription"] = geomTypeDesc;
  result["isFixedGeometry"] = (geomType != DetectorPeakResponse::EffGeometryType::FarFieldIntrinsic)
                              && (geomType != DetectorPeakResponse::EffGeometryType::FarFieldAbsolute);

  // Energy range
  result["lowerEnergy"] = drf->lowerEnergy();
  result["upperEnergy"] = drf->upperEnergy();

  // Detector diameter (only for far field)
  if( (geomType == DetectorPeakResponse::EffGeometryType::FarFieldIntrinsic)
     || (geomType == DetectorPeakResponse::EffGeometryType::FarFieldAbsolute) )
  {
    result["detectorDiameter"] = PhysicalUnits::printToBestLengthUnits( drf->detectorDiameter(), 4 );

    // Where the active crystal sits: distances are always given from the detector face, and the
    //  active crystal face (less side and front dead layers) is this far behind it - for a
    //  geometry-modeled detector, as its geometry places it.
    result["activeCrystalFaceDiameter"] = PhysicalUnits::printToBestLengthUnits( drf->modeledCrystalDiameter(), 4 );
    result["activeCrystalFaceSetbackBehindFace"] = PhysicalUnits::printToBestLengthUnits( drf->modeledCrystalSetback(), 4 );
  }

  // Every efficiency is this times the one modeled element's (e.g., identical crystals summed)
  if( drf->efficiencyMultiple() != 1.0 )
    result["efficiencyScalarMultiple"] = drf->efficiencyMultiple();

  // Hash and source
  result["hash"] = drf->hashValue();

  const DetectorPeakResponse::DrfSource drfSource = drf->drfSource();
  std::string drfSourceStr;
  switch( drfSource )
  {
    case DetectorPeakResponse::DrfSource::DefaultGadrasDrf:              drfSourceStr = "DefaultGadrasDrf";              break;
    case DetectorPeakResponse::DrfSource::UserAddedGadrasDrf:            drfSourceStr = "UserAddedGadrasDrf";            break;
    case DetectorPeakResponse::DrfSource::UserAddedRelativeEfficiencyDrf: drfSourceStr = "UserAddedRelativeEfficiencyDrf"; break;
    case DetectorPeakResponse::DrfSource::UserSpecifiedFormulaDrf:       drfSourceStr = "UserSpecifiedFormulaDrf";       break;
    case DetectorPeakResponse::DrfSource::FromSpectrumFileDrf:           drfSourceStr = "FromSpectrumFileDrf";           break;
    case DetectorPeakResponse::DrfSource::UserCreatedDrf:                drfSourceStr = "UserCreatedDrf";                break;
    case DetectorPeakResponse::DrfSource::IsocsEcc:                      drfSourceStr = "IsocsEcc";                      break;
    case DetectorPeakResponse::DrfSource::UserImportedIntrisicEfficiencyDrf: drfSourceStr = "UserImportedIntrisicEfficiencyDrf"; break;
    case DetectorPeakResponse::DrfSource::UserImportedGadrasDrf:         drfSourceStr = "UserImportedGadrasDrf";         break;
    case DetectorPeakResponse::DrfSource::DefaultRelativeEfficiencyDrf:  drfSourceStr = "DefaultRelativeEfficiencyDrf";  break;
    case DetectorPeakResponse::DrfSource::AngleOutx:                     drfSourceStr = "AngleOutx";                     break;
    case DetectorPeakResponse::DrfSource::UserImportedEfficiencyCsvDrf:  drfSourceStr = "UserImportedEfficiencyCsvDrf";  break;
    case DetectorPeakResponse::DrfSource::GadrasDetectorDatOnly:         drfSourceStr = "GadrasDetectorDatOnly";         break;
    case DetectorPeakResponse::DrfSource::CharacterizationParFile:       drfSourceStr = "CharacterizationParFile";       break;
    case DetectorPeakResponse::DrfSource::UnknownDrfSource:
    default:                                                              drfSourceStr = "UnknownDrfSource";              break;
  }
  result["drfSource"] = drfSourceStr;

  // Whether the efficiency uncertainty reported below is one the DRF states; when it is not, a
  //  geometry-modeled detector's uncertainty includes an assumed part that calculations leave out.
  result["statesOwnEfficiencyUncert"] = drf->statesOwnEfficiencyUncert();

  // How efficiency away from the far field is modeled - which the 1/r^2 description above does not
  //  hold for once a response is attached.
  const std::shared_ptr<const ceelo::DetectorResponse> resp = drf->ceeloResponse();
  if( drf->hasImportedGrid() )
    result["efficiencyModel"] = "ImportedEfficiencyGrid";
  else if( resp )
    result["efficiencyModel"] = (resp->provenance.method == ceelo::ProductionMethod::CurveTransfer)
                                ? "EfficiencyTransfer" : "MonteCarloResponse";
  else
    result["efficiencyModel"] = "FlatDisk";

  if( resp )
    result["efficiencyModelDescription"] = "Geometry-modeled: near-field and off-axis efficiencies"
                                           " come from the detector response, not ~1/r\xC2\xB2 scaling";
  result["hasTotalEfficiency"] = drf->hasAnyTotalEfficiencyInfo();
  if( drf->pileupResolvingTime() )
  {
    // What the Activity/Shielding fit uses for random summing when no time is given it
    const DetectorPeakResponse::PileupResolvingTime &tau = *drf->pileupResolvingTime();
    const double us = 1.0E-6 * PhysicalUnits::second;
    nlohmann::json tau_json;
    tau_json["value_us"] = SpecUtils::printCompact( tau.value / us, 4 );
    if( tau.uncert > 0.0 )
      tau_json["uncert_us"] = SpecUtils::printCompact( tau.uncert / us, 3 );
    tau_json["from"] = tau.fromSumPeaks ? "fit to the sum peaks of its calibration spectra" : "entered";
    if( !tau.fromSumPeaks && (tau.fitValue > 0.0) )
      tau_json["sum_peak_fit_us"] = SpecUtils::printCompact( tau.fitValue / us, 4 ) + " +- "
                                    + SpecUtils::printCompact( tau.fitUncert / us, 2 );
    result["pileupResolvingTime"] = std::move( tau_json );
  }
  if( drf->hasImportedGrid() )
    result["geometryModifiedFromImport"] = drf->geometryModifiedFromImport();

  // Calculate efficiencies and FWHM at standard energies if valid
  if( drf->isValid() )
  {
    const std::vector<float> energies = { 59.54f, 122.04f, 185.71f, 344.28f, 511.0f,
                                          661.66f, 1000.99f, 1173.23f, 1332.49f, 1836.06f, 2614.53f };

    json efficiencies = json::array();
    for( const float energy : energies )
    {
      json effData;
      effData["energy"] = round_to_decimal_places( energy, 2 );

      try
      {
        // Per photon reaching the disk activeCrystalFaceDiameter/activeCrystalFaceSetbackBehindFace describe, so
        //  the two multiply to the efficiency - which the stated-diameter curve does not, for a
        //  geometry-modeled detector whose stated diameter is not its crystal's.
        const float eff = drf->isFixedGeometry()
                            ? drf->farFieldIntrinsicEfficiency( energy )
                            : static_cast<float>( drf->intrinsicEfficiencyEval( energy ).value );
        effData["intrinsicEfficiency"] = round_to_sig_figs( eff, 6 );

        // Far-field relative 1-sigma uncertainty calculations use: stated, plus any geometry-model part.
        const DrfModifyCalc::UncertSummary uncert = DrfModifyCalc::uncertSummary( *drf, energy );
        if( uncert.valid )
        {
          effData["intrinsicEfficiencyFracUncert"] = round_to_sig_figs( uncert.usedFrac( false ), 3 );
          if( uncert.dataIsAssumed )
            effData["assumedFracUncertNotUsed"] = round_to_sig_figs( uncert.data, 3 );
        }
      }catch( std::exception &e )
      {
        effData["intrinsicEfficiency"] = nullptr;
        effData["efficiencyError"] = e.what();
      }

      if( drf->hasResolutionInfo() )
      {
        try
        {
          const float fwhm = drf->peakResolutionFWHM( energy );
          effData["fwhm"] = round_to_decimal_places( fwhm, 3 );
        }catch( std::exception &e )
        {
          effData["fwhm"] = nullptr;
          effData["fwhmError"] = e.what();
        }
      }

      efficiencies.push_back( effData );
    }//for( loop over standard energies )

    result["efficienciesAtStandardEnergies"] = efficiencies;
  }//if( drf->isValid() )

  return result;
}//buildDrfInfoJson(...)


nlohmann::json ToolRegistry::executeSearchSourcesByEnergy(nlohmann::json params, InterSpec* interspec)
{
  if( !interspec )
    throw std::runtime_error( "No InterSpec session available." );

  // Normalize energies field in case it's a stringified JSON array (resolve key case-insensitively first)
  const string energies_key = find_case_insensitive_key( "energies", params );
  normalize_json_field( params, energies_key );

  // Fall back to accepting a flat {"energy": value} or {"energy": value, "window": value} format
  //  when the LLM omits the "energies" array wrapper.
  if( !params.contains(energies_key) || !params[energies_key].is_array() || params[energies_key].empty() )
  {
    const string energy_key = find_case_insensitive_key( "energy", params );
    if( params.contains(energy_key) && (params[energy_key].is_number() || params[energy_key].is_string()) )
    {
      json single_entry = json::object();
      single_entry["energy"] = params[energy_key];
      const string window_key = find_case_insensitive_key( "window", params );
      if( params.contains(window_key) )
        single_entry["window"] = params[window_key];
      params[energies_key] = json::array( { single_entry } );
    }
    else
    {
      throw std::runtime_error( "The 'energies' parameter must be a non-empty array." );
    }
  }

  const json& energies_array = params[energies_key];
  std::vector<double> energies;
  std::vector<double> windows;

  // Get foreground spectrum data if available
  std::shared_ptr<SpecMeas> foreground = interspec->measurment( SpecUtils::SpectrumType::Foreground );
  shared_ptr<const SpecUtils::Measurement> foreground_spec = interspec->displayedHistogram(SpecUtils::SpectrumType::Foreground);

  // Get detector type for fallback window calculation - we'll fall back to to HPGe because if the user is asking a
  //  question without a spectrum, they are probably rounding to nearest keV
  const bool isHPGe = ((!foreground || !foreground_spec) ? true : PeakFitUtils::is_likely_high_res(interspec));

  // The expected-FWHM function is built once, as it may fit the spectrum's peaks.
  std::function<float(double)> fwhm_fcn;
  try
  {
    fwhm_fcn = AnalystChecks::make_expected_fwhm_fcn( interspec );
  }catch( std::exception & )
  {
  }

  // A window for all of the energies
  const string common_window_key = find_case_insensitive_key( "window", params );
  const bool has_common_window = (params.contains(common_window_key) && !params[common_window_key].is_null());

  for( const json &energy_val : energies_array )
  {
    // Either a plain energy, or an object with an 'energy' and optionally its own 'window'
    const json energy_obj = energy_val.is_object() ? energy_val : json{ {"energy", energy_val} };
    if( !energy_obj.contains("energy") )
      throw std::runtime_error( "Each of 'energies' must be an energy, in keV." );

    const double energy = get_number( energy_obj, "energy" );
    if( energy <= 0.0 )
      throw std::runtime_error( "Energy values must be positive." );

    energies.push_back( energy );

    double window = 10.0; // fallback default
    if( energy_obj.contains("window") && !energy_obj["window"].is_null() )
    {
      window = get_number( energy_obj, "window" );
    }else if( has_common_window )
    {
      window = get_number( params, common_window_key );
    }else
    {
      // Calculate default window as (3.0/2.35482) * FWHM
      // This corresponds to about ±1.27 sigma, which is kinda within an "okay" energy calbration.
      const double fwhm = fwhm_fcn ? fwhm_fcn( energy ) : -1.0;
      if( fwhm > 0.0 )
        window = (3.0 / 2.35482) * fwhm;
      else
        window = isHPGe ? 1.5 : 10.0;  // Failed to get FWHM; use a detector-type-based fallback
    }//if( window specified ) / else

    if( window < 0.0 )
      throw std::runtime_error( "Window values must be non-negative." );

    windows.push_back( window );
  }//for( loop over energies_array )

  // Parse optional parameters
  // Something else than text is not one of the values, so it is refused below
  const auto text_value = [&params]( const string &key, const string &default_value ) -> string {
    if( !LlmTools::is_given( params, key ) )
      return default_value;
    return params[key].is_string() ? params[key].get<string>() : params[key].dump();
  };

  // Use i18n key as default since translations may not be available in all environments
  const std::string category_str = text_value( find_case_insensitive_key( "source_category", params ), "isbe-category-nuc-xray" );  // "Nuclides + X-rays"

  const string min_half_life_key = find_case_insensitive_key( "min_half_life", params );
  std::string min_half_life_str = "100 m";
  if( LlmTools::is_given( params, min_half_life_key ) )
  {
    // A number is only understood if it is zero, which needs no units
    const json &val = params[min_half_life_key];
    min_half_life_str = val.is_string() ? val.get<std::string>() : val.dump();
  }

  const string min_br_key = find_case_insensitive_key( "min_branching_ratio", params );
  double min_br = 0.0;
  if( params.contains(min_br_key) && !params[min_br_key].is_null() )
    min_br = get_number( params, min_br_key );

  const string max_results_key = find_case_insensitive_key( "max_results", params );
  const int max_results = get_count( params, max_results_key, 10 );
  if( max_results <= 0 )
    throw std::runtime_error( "max_results must be positive." );

  const std::string sort_by = text_value( find_case_insensitive_key( "sort_by", params ), "ProfileScore" );
  if( (sort_by != "ProfileScore") && (sort_by != "SumEnergyDifference") )
    throw std::runtime_error( "sort_by must be either 'ProfileScore' or 'SumEnergyDifference'." );

  // Parse minimum half-life
  double min_half_life = 0.0;
  try
  {
    min_half_life = PhysicalUnits::stringToTimeDuration( PhysicalUnits::removeThousandsCommas( min_half_life_str ) );
  }catch( std::exception &e )
  {
    throw std::runtime_error( std::string("Invalid min_half_life format: ") + e.what()
                             + ". Examples: '10 s', '5 min', '1 h', '2 y'" );
  }

  // Load category information
  std::vector<IsotopeSearchByEnergy::NucSearchCategory> categories;
  try
  {
    IsotopeSearchByEnergy::init_category_info( categories );
  }catch( std::exception &e )
  {
    throw std::runtime_error( std::string("Failed to initialize search categories: ") + e.what() );
  }

  // Find the matching category: by its (possibly translated) name, its key, the English name the tool
  //  documents, or the label `source_categories(...)` gives in results (e.g. "Medical", "Common").
  static const std::map<std::string,std::string> documented_names = {
    { "nuclides + x-rays",          "nuc-xray" },
    { "nuclides, x-rays, reactions", "nuc-xray-rctn" },
    { "fluorescence x-rays",        "xray" },
    { "nuclear reactions",          "reactions" },
    { "medical nuclides",           "medical" },
    { "industrial nuclides",        "industrial" },
    { "field encountered sources",  "common" },
    { "field encountered nuclides", "common-nuc" },
    { "fission products",           "fission" },
    { "beta endpoint",              "betas" },
    { "un-aged nuclides",           "no-progeny" }
  };
  std::string documented_key = SpecUtils::to_lower_ascii_copy( SpecUtils::trim_copy( category_str ) );
  const std::map<std::string,std::string>::const_iterator documented_pos = documented_names.find( documented_key );
  if( documented_pos != std::end(documented_names) )
    documented_key = documented_pos->second;
  documented_key = "isbe-category-" + documented_key;

  interspec->useMessageResourceBundle( "IsotopeSearchByEnergy" );  //for the translated names
  const IsotopeSearchByEnergy::NucSearchCategory *selected_category = nullptr;
  for( const IsotopeSearchByEnergy::NucSearchCategory &cat : categories )
  {
    const std::string cat_name = cat.m_name.toUTF8();
    const std::string cat_key = cat.m_name.key();

    if( (cat_name == category_str) || (cat_key == category_str) || (cat_key == documented_key) )
    {
      selected_category = &cat;
      break;
    }
  }//for( loop over categories )

  if( !selected_category )
  {
    std::string error_msg = "Invalid source_category '" + category_str + "'. Valid categories: ";
    for( size_t i = 0; i < categories.size(); ++i )
    {
      if( i > 0 )
        error_msg += ", ";
      error_msg += "'" + categories[i].m_name.toUTF8() + "'";
    }
    throw std::runtime_error( error_msg );
  }

  // Build radiation source flags from category
  Wt::WFlags<IsotopeSearchByEnergyModel::RadSource> srcs;
  if( selected_category->m_nuclides )
    srcs |= IsotopeSearchByEnergyModel::RadSource::NuclideGammaOrXray;
  if( selected_category->m_fluorescence_xrays )
    srcs |= IsotopeSearchByEnergyModel::RadSource::kFluorescenceXRay;
  if( selected_category->m_reactions )
    srcs |= IsotopeSearchByEnergyModel::RadSource::kReaction;
  if( selected_category->m_alphas )
    srcs |= IsotopeSearchByEnergyModel::RadSource::kAlpha;
  if( selected_category->m_beta_endpoint )
    srcs |= IsotopeSearchByEnergyModel::RadSource::kBetaEndpoint;
  if( selected_category->m_no_progeny )
    srcs |= IsotopeSearchByEnergyModel::RadSource::kNoNuclideProgeny;

  // Create working space for search
  auto workingspace = std::make_shared<IsotopeSearchByEnergyModel::SearchWorkingSpace>();
  workingspace->energies = energies;
  workingspace->windows = windows;
  workingspace->fitPrefs = foreground ? foreground->peakFitDetPrefs() : nullptr;

  // The DRF weights each candidate's expected line intensities in its profile score; without a valid
  //  one, a stand-in for the detector class does (efficiency only; see AnalystChecks::drf_for_checks).
  //  This may run the automated peak search, which the search below otherwise would.
  const AnalystChecks::ChecksDrf checks_drf = foreground
                ? AnalystChecks::drf_for_checks( interspec, SpecUtils::SpectrumType::Foreground )
                : AnalystChecks::ChecksDrf{};

  if( foreground )
  {
    const std::set<int> samplenums = interspec->displayedSamples( SpecUtils::SpectrumType::Foreground );
    auto userpeaks = foreground->peaks( samplenums );
    auto autopeaks = foreground->automatedSearchPeaks( samplenums );

    workingspace->foreground = foreground;
    workingspace->foreground_samplenums = samplenums;

    if( userpeaks )
      workingspace->user_peaks.insert( end(workingspace->user_peaks),
                                       begin(*userpeaks), end(*userpeaks) );
    if( autopeaks )
      workingspace->automated_search_peaks.insert( end(workingspace->automated_search_peaks),
                                                   begin(*autopeaks), end(*autopeaks) );

    workingspace->detector_response_function = checks_drf.drf;
    workingspace->displayed_measurement = foreground_spec;
  }//if( foreground )

  // Perform search synchronously (no threading for LLM tool)
  const std::string appid = "";  // Empty since we're not posting to event loop
  boost::function< void(void) > updatefcn;  // No callback needed

  try
  {
    IsotopeSearchByEnergyModel::setSearchEnergies( workingspace, min_br, min_half_life, srcs,
                                                   selected_category->m_specific_elements,
                                                   selected_category->m_specific_nuclides,
                                                   selected_category->m_specific_reactions,
                                                   appid, updatefcn );
  }catch( std::exception &e )
  {
    throw std::runtime_error( std::string("Search failed: ") + e.what() );
  }

  // Check for errors
  if( !workingspace->error_msg.empty() )
    throw std::runtime_error( "Search error: " + workingspace->error_msg );

  // Sort results
  const IsotopeSearchByEnergyModel::Column sort_column =
    (sort_by == "ProfileScore")
      ? IsotopeSearchByEnergyModel::Column::ProfileDistance
      : IsotopeSearchByEnergyModel::Column::Distance;

  const Wt::SortOrder sort_order = (sort_by == "ProfileScore")
                                     ? Wt::SortOrder::Descending  // Larger ProfileScore is better
                                     : Wt::SortOrder::Ascending;  // Smaller distance is better

  IsotopeSearchByEnergyModel::sortData( workingspace->matches, energies, sort_column, sort_order );

  // Build JSON output
  json result;
  json sources_array = json::array();

  const size_t num_results = std::min( static_cast<size_t>(max_results), workingspace->matches.size() );

  const shared_ptr<const SpecUtils::Measurement> searched = workingspace->displayed_measurement;
  const bool has_range = (searched && (searched->gamma_energy_max() > searched->gamma_energy_min()));
  const pair<double,double> spectrum_range( has_range ? searched->gamma_energy_min() : 0.0f,
                                            has_range ? searched->gamma_energy_max() : std::numeric_limits<float>::max() );

  for( size_t i = 0; i < num_results; ++i )
  {
    const std::vector<IsotopeSearchByEnergyModel::IsotopeMatch>& match_set = workingspace->matches[i];

    if( match_set.empty() )
      continue;

    const IsotopeSearchByEnergyModel::IsotopeMatch& first_match = match_set[0];

    json source_obj;

    // Determine source type and name
    nlohmann::json catagories;
    if( first_match.m_nuclide )
    {
      source_obj["source"] = first_match.m_nuclide->symbol;
      source_obj["half_life"] = first_match.m_displayData[IsotopeSearchByEnergyModel::ParentHalfLife].toUTF8();
      source_obj["assumed_age"] = first_match.m_displayData[IsotopeSearchByEnergyModel::AssumedAge].toUTF8();
      catagories = source_categories( first_match.m_nuclide, interspec );
    }
    else if( first_match.m_element )
    {
      source_obj["source"] = first_match.m_element->symbol + " x-ray";
      catagories = source_categories( first_match.m_element, interspec );
    }
    else if( first_match.m_reaction )
    {
      source_obj["source"] = first_match.m_reaction->name();
      catagories = source_categories( first_match.m_reaction, interspec );
    }
    else
    {
      continue; // Unknown source type
    }
    
    if( sort_by != "ProfileScore" )
      source_obj["sum_energy_difference"] = rount_to_hundredth( first_match.m_distance );
    source_obj["profile_score"] = rount_to_hundredth( first_match.m_profileDistance );
    
    if( catagories.is_array() && !catagories.empty() )
      source_obj["categories"] = catagories;

    // Build energy matches array
    json energy_matches_array = json::array();

    for( size_t j = 0; j < match_set.size(); ++j )
    {
      const IsotopeSearchByEnergyModel::IsotopeMatch& match = match_set[j];

      json energy_match;
      if( energies.size() > 1 )
        energy_match["search_energy"] = round_to_decimal_places( energies[j], 4 );

      const std::string energy_str = match.m_displayData[IsotopeSearchByEnergyModel::Energy].toUTF8();
      energy_match["matched_energy"] = std::stod( energy_str );

      // A reaction line the data has no yield for shows "?" as its B.R.
      if( match.m_reaction && !match.m_reactionEnergy.yield_known() )
      {
        energy_match["relative_br"] = nullptr;
        energy_match["yield_unknown"] = true;
      }else
      {
        // The text displayed is rounded to where a line far too weak to be the peak shows as zero
        const std::string br_str = match.m_displayData[IsotopeSearchByEnergyModel::BranchRatio].toUTF8();
        energy_match["relative_br"] = match.m_nuclide ? round_to_sig_figs( match.m_branchRatio, 2 ) : std::stod( br_str );

        // The peak can still be this line if shielding removes the source's stronger ones, so say where those are.  Not for the
        //  energies of alphas and betas, or for fluorescence x-rays, which are given relative to other things than the gammas.
        const bool is_photon = !match.m_xray && (!match.m_particle || (match.m_particle->type == SandiaDecay::GammaParticle)
                                                 || (match.m_particle->type == SandiaDecay::XrayParticle)
                                                 || (match.m_sourceGammaType == PeakDef::AnnihilationGamma));
        if( match.m_nuclide && is_photon )
          add_stronger_lines( energy_match, match.m_nuclide, (match.m_transition ? match.m_transition->parent : nullptr),
                              match.m_age, energy_match["matched_energy"].get<double>(), match.m_branchRatio, spectrum_range );
      }

      if( match.m_nuclide && match.m_transition )
      {
        std::string transition_str = match.m_displayData[IsotopeSearchByEnergyModel::SpecificIsotope].toUTF8();
        SpecUtils::ireplace_all( transition_str, "&rarr;", "->" );
        energy_match["transition"] = transition_str;
      }

      energy_matches_array.push_back( energy_match );
    }//for( loop over match_set )

    source_obj["energy_matches"] = energy_matches_array;
    sources_array.push_back( source_obj );
  }//for( loop over workingspace->matches )

  result["sources"] = sources_array;

  // The windows searched, as they default to something that depends on the detector
  json windows_used = json::array();
  for( const double window : windows )
    windows_used.push_back( rount_to_hundredth( window ) );
  result["windows_keV"] = std::move( windows_used );
  if( checks_drf.isStandIn )
    result["standInDrf"] = checks_drf.standInName;

  return result;
}//nlohmann::json executeSearchSourcesByEnergy(...)




nlohmann::json ToolRegistry::executeSetWorkflowState(
  const nlohmann::json& params,
  InterSpec* interspec )
{
  using namespace std;

  if( !interspec )
    throw runtime_error( "InterSpec instance required for set_workflow_state" );

  // Get parameters - also accept "new_state", "newState", or "name" as aliases for "state"
  string state_key = find_case_insensitive_key( "state", params );
  if( !params.contains(state_key) )
  {
    for( const string &alias : { "new_state", "newState", "name" } )
    {
      const string candidate = find_case_insensitive_key( alias, params );
      if( params.contains(candidate) )
      {
        state_key = candidate;
        break;
      }
    }
  }
  const string notes_key = find_case_insensitive_key( "notes", params );
  string new_state = params.contains(state_key) ? params[state_key].get<string>() : string();
  const string notes = params.contains(notes_key) ? params[notes_key].get<string>() : string();

  if( new_state.empty() )
    throw runtime_error( "state parameter is required" );

  json result;
  result["success"] = true;
  result["new_state"] = new_state;

  if( !notes.empty() )
    result["notes"] = notes;

  // Get current LLM interface and conversation
  LlmToolGui *llm_gui = interspec->currentLlmTool();
  if( !llm_gui )
  {
    result["warning"] = "No active LLM interface - state tracking not available";
    return result;
  }

  LlmInterface *interface = llm_gui->llmInterface();
  if( !interface )
  {
    result["warning"] = "No LLM interface found - state tracking not available";
    return result;
  }

  shared_ptr<LlmInteraction> conversation = interface->getCurrentConversation();
  if( !conversation )
  {
    result["warning"] = "No active conversation - state tracking not available";
    return result;
  }

  // Check if conversation has a state machine
  if( !conversation->state_machine )
  {
    result["note"] = "Agent does not have a state machine defined";
    return result;
  }

  AgentStateMachine *sm = conversation->state_machine.get();
  const string previous_state = sm->getCurrentState();
  result["previous_state"] = previous_state;

  // Smaller models sometimes run the notes, or later states, into the state's name - e.g.
  //  "IDENTIFY), notes: ..." - so if the name is not known, use the state it starts with.
  if( !sm->hasState(new_state) )
  {
    const auto is_name_char = []( const char c ) -> bool {
      return std::isalnum( static_cast<unsigned char>(c) ) || (c == '_');
    };
    const string::iterator name_start = std::find_if( begin(new_state), end(new_state), is_name_char );
    const string::iterator name_end = std::find_if_not( name_start, end(new_state), is_name_char );
    string first_word( name_start, name_end );
    SpecUtils::to_upper_ascii( first_word );
    if( sm->hasState(first_word) )
    {
      new_state = first_word;
      result["new_state"] = new_state;
    }
  }//if( !sm->hasState(new_state) )

  // Check if state exists
  if( !sm->hasState(new_state) )
  {
    string names;
    for( const auto &name_state : sm->allStates() )
      names += (names.empty() ? "" : ", ") + name_state.first;
    result["success"] = false;
    result["error"] = "Unknown state: " + new_state + ".  The states are: " + names + ".";
    return result;
  }

  // Firm enforcement: reject a disallowed transition and keep the model in its current state so it
  // must follow the workflow (e.g. NuclideId cannot skip NON_PEAK_CHECKS / REVIEW to
  // reach FINALIZE_RESULTS).  But if it keeps insisting on the same invalid target a few times, let it
  // through so it can never get permanently stuck.
  constexpr int sm_max_reject_attempts = 3;
  if( !sm->canTransitionTo(new_state) )
  {
    const vector<string> allowed = sm->getAllowedTransitions();
    const int attempts = sm->noteRejectedTransitionAttempt(new_state);

    if( attempts <= sm_max_reject_attempts )
    {
      // Build a readable "AAA, BBB, or CCC" list of the states actually allowed from here.
      string allowedStr;
      for( size_t i = 0; i < allowed.size(); ++i )
      {
        if( i > 0 )
          allowedStr += (i + 1 == allowed.size()) ? (allowed.size() > 2 ? ", or " : " or ") : ", ";
        allowedStr += allowed[i];
      }

      // Do NOT transition - stay in the current state and tell the model to pick a valid one.
      result["success"] = false;
      result["transition_allowed"] = false;
      result["current_state"] = previous_state;
      result["allowed_transitions"] = allowed;
      result["error"] = "You tried to make an invalid state transition. You were in state "
                        + previous_state + ", and were allowed to transition to " + allowedStr
                        + ", but not " + new_state + ". I did not allow the transition, so you are"
                          " still in state " + previous_state + ". Please transition to a state in ["
                        + allowedStr + "].";
      return result;
    }

    // Exceeded the retry budget - allow the transition anyway so the model doesn't get stuck.
    result["warning"] = "Invalid transition to " + new_state + " allowed after "
                        + std::to_string(attempts) + " repeated attempts (soft fallback).";
    result["transition_forced"] = true;
  }

  // Perform transition
  sm->transitionTo(new_state);

  // Build comprehensive response with narrative context
  const AgentStateMachine::StateDefinition& state_def = sm->getStateDefinition(new_state);

  // Add narrative transition summary
  string transition_summary = "You are now in state **" + new_state + "**";
  if( !previous_state.empty() && previous_state != new_state )
  {
    transition_summary += ", having transitioned from **" + previous_state + "**";
  }
  transition_summary += ".";
  result["transition_summary"] = transition_summary;

  // Include state-specific information
  result["description"] = state_def.description;

  // Enhanced guidance format with clearer structure
  string guidance_text = "\n**Current State Guidance:**\n" + state_def.prompt_guidance;
  result["guidance"] = guidance_text;

  result["is_final_state"] = state_def.is_final;

  // Allowed transitions
  if( !state_def.allowed_transitions.empty() )
  {
    result["allowed_next_states"] = state_def.allowed_transitions;

    string transitions_text = "\n**Allowed Next States:** ";
    for( size_t i = 0; i < state_def.allowed_transitions.size(); ++i )
    {
      if( i > 0 )
        transitions_text += ", ";
      transitions_text += state_def.allowed_transitions[i];
    }
    result["allowed_transitions_text"] = transitions_text;
  }
  else
  {
    result["allowed_next_states"] = json::array();
  }

  // Include suggested tools if any
  if( !state_def.suggested_tools.empty() )
    result["suggested_tools"] = state_def.suggested_tools;

  return result;
}

nlohmann::json ToolRegistry::executeCreatePeakCheckpoint( const nlohmann::json &params,
                                                InterSpec* interspec,
                                                LlmConversationHistory* history )
{
  if( !interspec )
    throw runtime_error( "No InterSpec session available." );

  if( !history )
    throw runtime_error( "Peak checkpoints require a conversation history context." );

  // Get the optional name hint
  string name_hint;
  if( params.contains( "name_hint" ) && params["name_hint"].is_string() )
    name_hint = params["name_hint"].get<string>();

  // Generate a unique checkpoint name
  string checkpoint_name;
  if( name_hint.empty() )
  {
    const auto ms = chrono::duration_cast<chrono::milliseconds>(
      chrono::system_clock::now().time_since_epoch() ).count();
    checkpoint_name = "checkpoint_" + to_string( ms );
  }else
  {
    checkpoint_name = name_hint;
  }

  // Ensure uniqueness by appending a suffix if needed
  {
    const vector<PeakCheckpoint> &existing = history->m_peak_checkpoints;
    bool name_taken = false;
    for( const PeakCheckpoint &cp : existing )
    {
      if( cp.m_checkpoint_name == checkpoint_name )
      {
        name_taken = true;
        break;
      }
    }

    if( name_taken )
    {
      for( int suffix = 2; suffix < 1000; ++suffix )
      {
        const string candidate = checkpoint_name + "_" + to_string( suffix );
        bool found = false;
        for( const PeakCheckpoint &cp : existing )
        {
          if( cp.m_checkpoint_name == candidate )
          {
            found = true;
            break;
          }
        }

        if( !found )
        {
          checkpoint_name = candidate;
          break;
        }
      }//for( int suffix = 2; suffix < 1000; ++suffix )
    }//if( name_taken )
  }

  PeakCheckpoint checkpoint;
  checkpoint.m_checkpoint_name = checkpoint_name;
  checkpoint.m_creation_time = chrono::system_clock::now();

  const std::shared_ptr<PeakModel> peak_model = interspec->peakModel();
  assert( peak_model );
  if( !peak_model )
    throw runtime_error( "No PeakModel available." );

  // Snapshot peaks and energy calibration for each spectrum type
  const SpecUtils::SpectrumType spec_types[] = {
    SpecUtils::SpectrumType::Foreground,
    SpecUtils::SpectrumType::Background,
    SpecUtils::SpectrumType::SecondForeground
  };

  for( const SpecUtils::SpectrumType type : spec_types )
  {
    const shared_ptr<const SpecUtils::Measurement> meas = interspec->displayedHistogram( type );
    if( !meas )
      continue;

    const shared_ptr<const deque<shared_ptr<const PeakDef>>> current_peaks = peak_model->peaks( type );

    // Deep-copy the peaks deque (the shared_ptr from PeakModel may be mutated later)
    shared_ptr<deque<shared_ptr<const PeakDef>>> peaks_copy;
    if( current_peaks && !current_peaks->empty() )
      peaks_copy = make_shared<deque<shared_ptr<const PeakDef>>>( *current_peaks );

    const shared_ptr<const SpecUtils::EnergyCalibration> cal = meas->energy_calibration();

    switch( type )
    {
      case SpecUtils::SpectrumType::Foreground:
        checkpoint.m_foreground_peaks = peaks_copy;
        checkpoint.m_foreground_cal = cal;
        break;
      case SpecUtils::SpectrumType::Background:
        checkpoint.m_background_peaks = peaks_copy;
        checkpoint.m_background_cal = cal;
        break;
      case SpecUtils::SpectrumType::SecondForeground:
        checkpoint.m_secondary_peaks = peaks_copy;
        checkpoint.m_secondary_cal = cal;
        break;
    }//switch( type )
  }//for( const SpecUtils::SpectrumType type : spec_types )

  history->m_peak_checkpoints.push_back( std::move( checkpoint ) );

  json result = json::object();
  result["checkpoint_name"] = checkpoint_name;
  result["status"] = "created";

  return result;
}//executeCreatePeakCheckpoint(...)


json ToolRegistry::executeRestorePeaksToCheckpoint( const json& params,
                                                     InterSpec* interspec,
                                                     LlmConversationHistory* history )
{
  if( !interspec )
    throw runtime_error( "No InterSpec session available." );

  if( !history )
    throw runtime_error( "Peak checkpoints require a conversation history context." );

  if( !params.contains( "checkpoint_name" ) || !params["checkpoint_name"].is_string() )
    throw runtime_error( "Missing required parameter 'checkpoint_name'." );

  const string checkpoint_name = params["checkpoint_name"].get<string>();

  // Find the checkpoint (search from newest to oldest)
  const PeakCheckpoint *found_cp = nullptr;
  for( auto it = history->m_peak_checkpoints.rbegin();
       it != history->m_peak_checkpoints.rend(); ++it )
  {
    if( it->m_checkpoint_name == checkpoint_name )
    {
      found_cp = &(*it);
      break;
    }
  }

  if( !found_cp )
  {
    string available_names;
    for( const PeakCheckpoint &cp : history->m_peak_checkpoints )
    {
      if( !available_names.empty() )
        available_names += ", ";
      available_names += "'" + cp.m_checkpoint_name + "'";
    }

    throw runtime_error( "Checkpoint '" + checkpoint_name + "' not found."
      + (available_names.empty() ? " No checkpoints exist." : " Available: " + available_names) );
  }

  const SpecUtils::SpectrumType spec_types[] = {
    SpecUtils::SpectrumType::Foreground,
    SpecUtils::SpectrumType::Background,
    SpecUtils::SpectrumType::SecondForeground
  };

  vector<string> restored_types;

  for( const SpecUtils::SpectrumType type : spec_types )
  {
    const shared_ptr<const SpecUtils::Measurement> meas = interspec->displayedHistogram( type );
    if( !meas )
      continue;

    // Get the checkpoint's peaks and calibration for this spectrum type
    shared_ptr<deque<shared_ptr<const PeakDef>>> cp_peaks;
    shared_ptr<const SpecUtils::EnergyCalibration> cp_cal;

    switch( type )
    {
      case SpecUtils::SpectrumType::Foreground:
        cp_peaks = found_cp->m_foreground_peaks;
        cp_cal = found_cp->m_foreground_cal;
        break;
      case SpecUtils::SpectrumType::Background:
        cp_peaks = found_cp->m_background_peaks;
        cp_cal = found_cp->m_background_cal;
        break;
      case SpecUtils::SpectrumType::SecondForeground:
        cp_peaks = found_cp->m_secondary_peaks;
        cp_cal = found_cp->m_secondary_cal;
        break;
    }//switch( type )

    // If checkpoint had no data for this type (spectrum wasn't loaded at checkpoint time), skip
    if( !cp_cal )
      continue;

    shared_ptr<const deque<shared_ptr<const PeakDef>>> peaks_to_set;

    if( !cp_peaks || cp_peaks->empty() )
    {
      // Checkpoint had no peaks for this type - set empty
      peaks_to_set = make_shared<const deque<shared_ptr<const PeakDef>>>();
    }else
    {
      // Check if energy calibration has changed
      const shared_ptr<const SpecUtils::EnergyCalibration> current_cal = meas->energy_calibration();
      assert( current_cal );

      if( !current_cal || (cp_cal == current_cal) || (*cp_cal == *current_cal) )
      {
        // Calibration unchanged - use peaks directly
        peaks_to_set = cp_peaks;
      }else
      {
        // Calibration changed - translate peaks
        const deque<shared_ptr<const PeakDef>> translated =
          EnergyCal::translatePeaksForCalibrationChange( *cp_peaks, cp_cal, current_cal );
        peaks_to_set = make_shared<const deque<shared_ptr<const PeakDef>>>( translated );
      }
    }//if( !cp_peaks || cp_peaks->empty() ) / else

    interspec->setPeaks( type, peaks_to_set );

    switch( type )
    {
      case SpecUtils::SpectrumType::Foreground:      restored_types.push_back( "Foreground" );      break;
      case SpecUtils::SpectrumType::Background:       restored_types.push_back( "Background" );       break;
      case SpecUtils::SpectrumType::SecondForeground: restored_types.push_back( "Secondary" ); break;
    }
  }//for( const SpecUtils::SpectrumType type : spec_types )

  json result = json::object();
  result["checkpoint_name"] = checkpoint_name;
  result["status"] = "restored";
  result["restored_spectrum_types"] = restored_types;

  return result;
}//executeRestorePeaksToCheckpoint(...)


json ToolRegistry::executeSaveEnergyCalCheckpoint( const json& params,
                                                   InterSpec* interspec,
                                                   LlmConversationHistory* history )
{
  if( !interspec )
    throw runtime_error( "No InterSpec session available." );

  if( !history )
    throw runtime_error( "Energy cal checkpoints require a conversation history context." );

  // Get optional name hint
  string name_hint;
  if( params.contains( "name_hint" ) && params["name_hint"].is_string() )
    name_hint = params["name_hint"].get<string>();

  // Generate a unique checkpoint name
  string checkpoint_name;
  if( name_hint.empty() )
  {
    const auto ms = chrono::duration_cast<chrono::milliseconds>(
      chrono::system_clock::now().time_since_epoch() ).count();
    checkpoint_name = "ecal_checkpoint_" + to_string( ms );
  }else
  {
    checkpoint_name = name_hint;
  }

  // Ensure uniqueness
  {
    const vector<EnergyCalCheckpoint> &existing = history->m_energy_cal_checkpoints;
    bool name_taken = false;
    for( const EnergyCalCheckpoint &cp : existing )
    {
      if( cp.m_checkpoint_name == checkpoint_name )
      {
        name_taken = true;
        break;
      }
    }

    if( name_taken )
    {
      for( int suffix = 2; suffix < 1000; ++suffix )
      {
        const string candidate = checkpoint_name + "_" + to_string( suffix );
        bool found = false;
        for( const EnergyCalCheckpoint &cp : existing )
        {
          if( cp.m_checkpoint_name == candidate )
          {
            found = true;
            break;
          }
        }

        if( !found )
        {
          checkpoint_name = candidate;
          break;
        }
      }//for( int suffix = 2; suffix < 1000; ++suffix )
    }//if( name_taken )
  }

  EnergyCalCheckpoint checkpoint;
  checkpoint.m_checkpoint_name = checkpoint_name;
  checkpoint.m_creation_time = chrono::system_clock::now();

  const SpecUtils::SpectrumType spec_types[] = {
    SpecUtils::SpectrumType::Foreground,
    SpecUtils::SpectrumType::Background,
    SpecUtils::SpectrumType::SecondForeground
  };

  vector<string> saved_types;

  for( const SpecUtils::SpectrumType type : spec_types )
  {
    const shared_ptr<const SpecUtils::Measurement> disp_meas = interspec->displayedHistogram( type );
    if( !disp_meas )
      continue;

    const shared_ptr<SpecMeas> specfile = interspec->measurment( type );
    if( !specfile )
      continue;

    EnergyCalCheckpoint::SpectrumState state;
    state.m_display_cal = disp_meas->energy_calibration();

    // Snapshot calibrations for displayed samples and detectors
    const set<int> &samples = interspec->displayedSamples( type );
    const vector<string> detectors = interspec->detectorsToDisplay( type );

    for( const int sample : samples )
    {
      for( const string &det : detectors )
      {
        const shared_ptr<const SpecUtils::Measurement> m = specfile->measurement( sample, det );
        if( !m || m->num_gamma_channels() <= 4 )
          continue;

        const shared_ptr<const SpecUtils::EnergyCalibration> cal = m->energy_calibration();
        if( !cal || !cal->valid() )
          continue;

        EnergyCalCheckpoint::PerMeasCal meas_cal;
        meas_cal.sample_number = sample;
        meas_cal.detector_name = det;
        meas_cal.calibration = cal;
        state.m_per_meas_cals.push_back( std::move( meas_cal ) );
      }//for( const string &det : detectors )
    }//for( const int sample : samples )

    switch( type )
    {
      case SpecUtils::SpectrumType::Foreground:
        checkpoint.m_foreground_state = std::move( state );
        saved_types.push_back( "Foreground" );
        break;
      case SpecUtils::SpectrumType::Background:
        checkpoint.m_background_state = std::move( state );
        saved_types.push_back( "Background" );
        break;
      case SpecUtils::SpectrumType::SecondForeground:
        checkpoint.m_secondary_state = std::move( state );
        saved_types.push_back( "Secondary" );
        break;
    }//switch( type )
  }//for( const SpecUtils::SpectrumType type : spec_types )

  history->m_energy_cal_checkpoints.push_back( std::move( checkpoint ) );

  json result = json::object();
  result["checkpoint_name"] = checkpoint_name;
  result["status"] = "created";
  result["saved_spectrum_types"] = saved_types;

  return result;
}//executeSaveEnergyCalCheckpoint(...)


json ToolRegistry::executeRestoreEnergyCalCheckpoint( const json& params,
                                                       InterSpec* interspec,
                                                       LlmConversationHistory* history )
{
  if( !interspec )
    throw runtime_error( "No InterSpec session available." );

  if( !history )
    throw runtime_error( "Energy cal checkpoints require a conversation history context." );

  const string cp_key = find_case_insensitive_key( "checkpoint_name", params );
  if( cp_key.empty() || !params.contains( cp_key ) || !params[cp_key].is_string() )
    throw runtime_error( "Missing required parameter 'checkpoint_name'." );
  const string checkpoint_name = params[cp_key].get<string>();

  // Find the checkpoint (search from newest to oldest)
  const EnergyCalCheckpoint *found_cp = nullptr;
  for( auto it = history->m_energy_cal_checkpoints.rbegin();
       it != history->m_energy_cal_checkpoints.rend(); ++it )
  {
    if( it->m_checkpoint_name == checkpoint_name )
    {
      found_cp = &(*it);
      break;
    }
  }

  if( !found_cp )
  {
    string available_names;
    for( const EnergyCalCheckpoint &cp : history->m_energy_cal_checkpoints )
    {
      if( !available_names.empty() )
        available_names += ", ";
      available_names += "'" + cp.m_checkpoint_name + "'";
    }

    throw runtime_error( "Energy cal checkpoint '" + checkpoint_name + "' not found."
      + (available_names.empty() ? " No checkpoints exist." : " Available: " + available_names) );
  }

  const SpecUtils::SpectrumType spec_types[] = {
    SpecUtils::SpectrumType::Foreground,
    SpecUtils::SpectrumType::Background,
    SpecUtils::SpectrumType::SecondForeground
  };

  const std::shared_ptr<PeakModel> peak_model = interspec->peakModel();
  vector<string> restored_types;

  for( const SpecUtils::SpectrumType type : spec_types )
  {
    const shared_ptr<const SpecUtils::Measurement> disp_meas = interspec->displayedHistogram( type );
    if( !disp_meas )
      continue;

    const shared_ptr<SpecMeas> specfile = interspec->measurment( type );
    if( !specfile )
      continue;

    const EnergyCalCheckpoint::SpectrumState *cp_state = nullptr;
    switch( type )
    {
      case SpecUtils::SpectrumType::Foreground:      cp_state = &found_cp->m_foreground_state; break;
      case SpecUtils::SpectrumType::Background:       cp_state = &found_cp->m_background_state; break;
      case SpecUtils::SpectrumType::SecondForeground: cp_state = &found_cp->m_secondary_state; break;
    }//switch( type )

    // If no display cal was saved, this spectrum wasn't loaded at checkpoint time
    if( !cp_state || !cp_state->m_display_cal )
      continue;

    const shared_ptr<const SpecUtils::EnergyCalibration> current_display_cal = disp_meas->energy_calibration();
    const shared_ptr<const SpecUtils::EnergyCalibration> saved_display_cal = cp_state->m_display_cal;

    // Restore per-measurement calibrations
    for( const EnergyCalCheckpoint::PerMeasCal &mc : cp_state->m_per_meas_cals )
    {
      const shared_ptr<const SpecUtils::Measurement> m = specfile->measurement( mc.sample_number, mc.detector_name );
      if( m && mc.calibration )
        specfile->set_energy_calibration( mc.calibration, m );
    }//for( const PerMeasCal &mc : cp_state->m_per_meas_cals )

    // Translate current peaks if calibration changed
    if( current_display_cal && saved_display_cal
        && (current_display_cal != saved_display_cal)
        && !(*current_display_cal == *saved_display_cal) )
    {
      const set<int> &samples = interspec->displayedSamples( type );
      const vector<string> detectors = interspec->detectorsToDisplay( type );

      // Translate user analysis peaks
      const set<set<int>> peak_sample_sets = specfile->sampleNumsWithPeaks();
      for( const set<int> &peak_samples : peak_sample_sets )
      {
        // Only translate if these samples overlap with displayed samples
        bool any_overlap = false;
        for( const int s : peak_samples )
        {
          if( samples.count( s ) )
          {
            any_overlap = true;
            break;
          }
        }

        if( !any_overlap )
          continue;

        const shared_ptr<const deque<shared_ptr<const PeakDef>>> old_peaks = specfile->peaks( peak_samples );
        if( !old_peaks || old_peaks->empty() )
          continue;

        try
        {
          const deque<shared_ptr<const PeakDef>> translated =
            EnergyCal::translatePeaksForCalibrationChange( *old_peaks, current_display_cal, saved_display_cal );
          specfile->setPeaks( translated, peak_samples );

          if( peak_model )
            peak_model->setPeakFromSpecMeas( specfile, samples, type );
        }catch( std::exception &e )
        {
          cerr << "executeRestoreEnergyCalCheckpoint: error translating peaks: " << e.what() << endl;
        }
      }//for( const set<int> &peak_samples : peak_sample_sets )

      // Translate hint peaks
      const set<set<int>> hint_sample_sets = specfile->sampleNumsWithAutomatedSearchPeaks();
      for( const set<int> &hint_samples : hint_sample_sets )
      {
        bool any_overlap = false;
        for( const int s : hint_samples )
        {
          if( samples.count( s ) )
          {
            any_overlap = true;
            break;
          }
        }

        if( !any_overlap )
          continue;

        const shared_ptr<const SpecMeas::PeakDeque> hint_peaks = specfile->automatedSearchPeaks( hint_samples );
        if( !hint_peaks || hint_peaks->empty() )
          continue;

        try
        {
          const deque<shared_ptr<const PeakDef>> translated =
            EnergyCal::translatePeaksForCalibrationChange( *hint_peaks, current_display_cal, saved_display_cal );
          specfile->setAutomatedSearchPeaks( hint_samples,
            make_shared<deque<shared_ptr<const PeakDef>>>( translated ) );
        }catch( std::exception &e )
        {
          cerr << "executeRestoreEnergyCalCheckpoint: error translating hint peaks: " << e.what() << endl;
        }
      }//for( const set<int> &hint_samples : hint_sample_sets )
    }//if( calibration changed )

    switch( type )
    {
      case SpecUtils::SpectrumType::Foreground:      restored_types.push_back( "Foreground" );      break;
      case SpecUtils::SpectrumType::Background:       restored_types.push_back( "Background" );       break;
      case SpecUtils::SpectrumType::SecondForeground: restored_types.push_back( "Secondary" ); break;
    }
  }//for( const SpecUtils::SpectrumType type : spec_types )

  interspec->refreshDisplayedCharts();
  if( EnergyCalTool * const caltool = interspec->energyCalTool() )
    caltool->refreshGuiFromFiles();

  json result = json::object();
  result["checkpoint_name"] = checkpoint_name;
  result["status"] = "restored";
  result["restored_spectrum_types"] = restored_types;

  return result;
}//executeRestoreEnergyCalCheckpoint(...)


json ToolRegistry::executeFitEnergyCalibration( const json& params, InterSpec* interspec )
{
  using namespace SpecUtils;

  if( !interspec )
    throw runtime_error( "No InterSpec session available." );

  // Parse spectrum type
  const SpectrumType spec_type = parse_spectrum_type( params, "specType" );

  const shared_ptr<const Measurement> disp_meas = interspec->displayedHistogram( spec_type );
  if( !disp_meas )
    throw runtime_error( "No spectrum loaded for the specified type." );

  const shared_ptr<SpecMeas> specfile = interspec->measurment( spec_type );
  if( !specfile )
    throw runtime_error( "No spectrum file for the specified type." );

  const shared_ptr<const EnergyCalibration> disp_cal = disp_meas->energy_calibration();
  if( !disp_cal || !disp_cal->valid() )
    throw runtime_error( "No valid energy calibration for the specified spectrum." );

  if( disp_cal->type() == EnergyCalType::LowerChannelEdge )
    throw runtime_error( "LowerChannelEdge calibration type is not supported for fitting." );

  if( disp_cal->type() == EnergyCalType::InvalidEquationType )
    throw runtime_error( "Invalid energy calibration type." );

  const size_t nchan = disp_cal->num_channels();
  if( nchan < 7 )
    throw runtime_error( "Spectrum has too few channels (" + to_string( nchan ) + ") for calibration fit." );

  // Parse peak_energies
  if( !params.contains( "peak_energies" ) )
    throw runtime_error( "Missing required parameter 'peak_energies'." );

  const json &peak_energies_json = params["peak_energies"];
  if( !peak_energies_json.is_array() || peak_energies_json.empty() )
    throw runtime_error( "'peak_energies' must be a non-empty array of numbers." );

  vector<double> peak_energies;
  for( const json &e : peak_energies_json )
    peak_energies.push_back( get_double( e ) );

  // Look up analysis peaks for the spectrum type
  const std::shared_ptr<PeakModel> peak_model = interspec->peakModel();
  if( !peak_model )
    throw runtime_error( "No PeakModel available." );

  const shared_ptr<const deque<shared_ptr<const PeakDef>>> analysis_peaks = peak_model->peaks( spec_type );
  if( !analysis_peaks || analysis_peaks->empty() )
    throw runtime_error( "No analysis peaks exist for the specified spectrum type." );

  // For each requested energy, find the closest analysis peak (within 5 keV tolerance)
  vector<EnergyCal::RecalPeakInfo> recal_peaks;

  for( const double target_energy : peak_energies )
  {
    shared_ptr<const PeakDef> best_peak;
    double best_dist = 999999.0;

    for( const shared_ptr<const PeakDef> &peak : *analysis_peaks )
    {
      const double dist = fabs( peak->mean() - target_energy );
      if( dist < best_dist )
      {
        best_dist = dist;
        best_peak = peak;
      }
    }//for( each analysis peak )

    if( !best_peak || best_dist > 15.0 )
    {
      throw runtime_error( "No analysis peak found within 15 keV of " + to_string( target_energy )
        + " keV. Closest peak is " + to_string( best_dist ) + " keV away." );
    }

    // The same peak twice would count as two when choosing what to fit, but it can not determine two coefficients
    for( const EnergyCal::RecalPeakInfo &used : recal_peaks )
    {
      if( used.peakMean == best_peak->mean() )
        throw runtime_error( "The analysis peak closest to " + to_string( target_energy ) + " keV is at "
          + to_string( best_peak->mean() ) + " keV, which another of the 'peak_energies' already uses."
            " Give each peak once; if a different peak was meant, it is not an analysis peak yet." );
    }

    // Get the photopeak energy from the source assignment
    double photopeak_energy = target_energy; // fallback
    if( best_peak->isSumPeak() )
    {
      throw runtime_error( "Analysis peak at " + to_string( best_peak->mean() )
        + " keV is a sum peak; a random sum may be shifted from the sum of its energies, so it can"
          " not be used for energy calibration." );
    }else if( best_peak->hasSourceGammaAssigned() )
    {
      photopeak_energy = best_peak->gammaParticleEnergy();
    }else
    {
      throw runtime_error( "Analysis peak at " + to_string( best_peak->mean() )
        + " keV does not have a source assignment. Cannot determine true photopeak energy." );
    }

    EnergyCal::RecalPeakInfo info;
    info.peakMean = best_peak->mean();
    info.peakMeanUncert = best_peak->meanUncert();
    info.peakMeanBinNumber = disp_cal->channel_for_energy( best_peak->mean() );
    info.photopeakEnergy = photopeak_energy;
    recal_peaks.push_back( info );
  }//for( const double target_energy : peak_energies )

  // Determine which coefficients to fit
  vector<float> coefs = disp_cal->coefficients();
  const vector<pair<float,float>> &dev_pairs = disp_cal->deviation_pairs();

  // Ensure at least 2 coefficients
  while( coefs.size() < 2 )
    coefs.push_back( 0.0f );

  vector<bool> fitfor( coefs.size(), false );

  const std::optional<json> fit_coefficients = get_array( params, "fit_coefficients" );
  if( fit_coefficients )
  {
    const json &fc = *fit_coefficients;
    for( size_t i = 0; i < fc.size() && i < fitfor.size(); ++i )
      fitfor[i] = LlmTools::parse_boolean( fc[i], "fit_coefficients" );
  }else
  {
    // Intelligent defaults: always fit gain only for this agent's primary use case
    if( recal_peaks.size() == 1 )
    {
      fitfor[1] = true; // gain only
    }else if( recal_peaks.size() == 2 )
    {
      fitfor[0] = true; // offset
      fitfor[1] = true; // gain
    }else
    {
      fitfor[0] = true;
      fitfor[1] = true;
      if( coefs.size() > 2 )
        fitfor[2] = true; // quadratic
    }
  }//if( fit_coefficients provided ) / else

  // Compute before-fit differences
  json per_peak_results = json::array();
  double sum_abs_diff_before = 0.0;

  for( const EnergyCal::RecalPeakInfo &pi : recal_peaks )
  {
    const double diff = fabs( pi.peakMean - pi.photopeakEnergy );
    sum_abs_diff_before += diff;
  }

  // Perform the fit
  vector<float> fit_coefs = coefs;
  vector<float> fit_uncert;
  double chi2 = 0.0;

  if( disp_cal->type() == EnergyCalType::FullRangeFraction )
    chi2 = EnergyCal::fit_energy_cal_frf( recal_peaks, fitfor, nchan, dev_pairs, fit_coefs, fit_uncert );
  else
    chi2 = EnergyCal::fit_energy_cal_poly( recal_peaks, fitfor, nchan, dev_pairs, fit_coefs, fit_uncert );

  // Build the new energy calibration
  auto new_disp_cal = make_shared<EnergyCalibration>();
  if( disp_cal->type() == EnergyCalType::FullRangeFraction )
    new_disp_cal->set_full_range_fraction( nchan, fit_coefs, dev_pairs );
  else
    new_disp_cal->set_polynomial( nchan, fit_coefs, dev_pairs );

  if( !new_disp_cal->valid() )
    throw runtime_error( "Fitted energy calibration is invalid." );

  // Compute after-fit differences
  double sum_abs_diff_after = 0.0;
  for( const EnergyCal::RecalPeakInfo &pi : recal_peaks )
  {
    const double new_energy = new_disp_cal->energy_for_channel( pi.peakMeanBinNumber );
    const double diff_after = fabs( new_energy - pi.photopeakEnergy );
    sum_abs_diff_after += diff_after;

    json peak_result = json::object();
    peak_result["peak_mean_keV"] = pi.peakMean;
    peak_result["photopeak_energy_keV"] = pi.photopeakEnergy;
    peak_result["diff_before_keV"] = fabs( pi.peakMean - pi.photopeakEnergy );
    peak_result["diff_after_keV"] = diff_after;
    per_peak_results.push_back( peak_result );
  }//for( each peak )

  // Build list of spectra to apply changes to
  // Start with the primary spectrum type
  vector<SpectrumType> apply_to_types;
  apply_to_types.push_back( spec_type );

  // Add propagate_to targets
  const std::optional<json> propagate_to = get_array( params, "propagate_to" );
  if( propagate_to )
  {
    for( const json &pt : *propagate_to )
    {
      string pt_str = pt.get<string>();
      SpecUtils::trim( pt_str );
      SpectrumType pt_type;
      if( SpecUtils::iequals_ascii( pt_str, "Foreground" ) )
        pt_type = SpectrumType::Foreground;
      else if( SpecUtils::iequals_ascii( pt_str, "Background" ) )
        pt_type = SpectrumType::Background;
      else if( SpecUtils::iequals_ascii( pt_str, "Secondary" ) )
        pt_type = SpectrumType::SecondForeground;
      else
        throw runtime_error( "'propagate_to' may only have 'Foreground', 'Background', or 'Secondary' (received '" + pt_str + "')." );

      // Dont add the primary type again
      if( pt_type != spec_type )
        apply_to_types.push_back( pt_type );
    }
  }//if( propagate_to provided )

  const bool apply_to_all = get_boolean( params, "apply_to_all_samples", false );

  // Build MeasToApplyCoefChangeTo entries, merging if same SpecMeas
  struct ApplyEntry
  {
    shared_ptr<SpecMeas> meas;
    set<int> sample_numbers;
    set<string> detectors;
  };

  vector<ApplyEntry> apply_entries;

  for( const SpectrumType apply_type : apply_to_types )
  {
    const shared_ptr<SpecMeas> apply_meas = interspec->measurment( apply_type );
    if( !apply_meas )
      continue;

    // Check if we already have an entry for this SpecMeas
    ApplyEntry *existing = nullptr;
    for( ApplyEntry &entry : apply_entries )
    {
      if( entry.meas == apply_meas )
      {
        existing = &entry;
        break;
      }
    }

    if( !existing )
    {
      apply_entries.emplace_back();
      existing = &apply_entries.back();
      existing->meas = apply_meas;
    }

    if( apply_to_all )
    {
      const set<int> all_samples = apply_meas->sample_numbers();
      existing->sample_numbers.insert( all_samples.begin(), all_samples.end() );
      const vector<string> all_dets = apply_meas->gamma_detector_names();
      existing->detectors.insert( all_dets.begin(), all_dets.end() );
    }else
    {
      const set<int> &samples = interspec->displayedSamples( apply_type );
      existing->sample_numbers.insert( samples.begin(), samples.end() );
      const vector<string> dets = interspec->detectorsToDisplay( apply_type );
      existing->detectors.insert( dets.begin(), dets.end() );
    }
  }//for( const SpectrumType apply_type : apply_to_types )

  // Phase 1: Compute all new calibrations (validate before applying)
  // Map from old calibration pointer to new calibration
  map<shared_ptr<const EnergyCalibration>, shared_ptr<const EnergyCalibration>> old_to_new_cals;

  for( const ApplyEntry &entry : apply_entries )
  {
    for( const int sample : entry.sample_numbers )
    {
      for( const string &det : entry.detectors )
      {
        const shared_ptr<const Measurement> m = entry.meas->measurement( sample, det );
        if( !m || m->num_gamma_channels() <= 4 )
          continue;

        const shared_ptr<const EnergyCalibration> meas_old_cal = m->energy_calibration();
        if( !meas_old_cal || !meas_old_cal->valid() )
          continue;

        // Skip if already computed
        if( old_to_new_cals.count( meas_old_cal ) )
          continue;

        shared_ptr<const EnergyCalibration> new_meas_cal;
        if( meas_old_cal == disp_cal )
        {
          new_meas_cal = new_disp_cal;
        }else
        {
          new_meas_cal = EnergyCal::propogate_energy_cal_change( disp_cal, new_disp_cal, meas_old_cal );
        }

        assert( new_meas_cal && new_meas_cal->valid() );
        old_to_new_cals[meas_old_cal] = new_meas_cal;
      }//for( const string &det : entry.detectors )
    }//for( const int sample : entry.sample_numbers )
  }//for( const ApplyEntry &entry : apply_entries )

  // Phase 2: Compute translated peaks (validate before applying)
  // Map from old peaks pointer to new translated peaks
  map<shared_ptr<deque<shared_ptr<const PeakDef>>>, deque<shared_ptr<const PeakDef>>> updated_peaks;
  map<shared_ptr<const deque<shared_ptr<const PeakDef>>>, deque<shared_ptr<const PeakDef>>> updated_hint_peaks;

  const shared_ptr<SpecMeas> fore_meas = interspec->measurment( SpectrumType::Foreground );
  const shared_ptr<SpecMeas> back_meas = interspec->measurment( SpectrumType::Background );
  const shared_ptr<SpecMeas> sec_meas = interspec->measurment( SpectrumType::SecondForeground );

  for( const ApplyEntry &entry : apply_entries )
  {
    // Determine which detector names are used for the "display" calibration for this SpecMeas
    //  TODO(displayed-detectors): a file shown in two slots takes the first slot's detectors; check
    //  this once the slots' detector choices can differ.
    vector<string> display_detectors;
    if( entry.meas == fore_meas )
      display_detectors = interspec->detectorsToDisplay( SpectrumType::Foreground );
    else if( entry.meas == back_meas )
      display_detectors = interspec->detectorsToDisplay( SpectrumType::Background );
    else if( entry.meas == sec_meas )
      display_detectors = interspec->detectorsToDisplay( SpectrumType::SecondForeground );

    if( display_detectors.empty() )
      display_detectors.insert( end( display_detectors ), begin( entry.detectors ), end( entry.detectors ) );

    // Translate user analysis peaks
    const set<set<int>> peak_sample_sets = entry.meas->sampleNumsWithPeaks();
    for( const set<int> &samples : peak_sample_sets )
    {
      // Check overlap with the samples being changed
      bool all_samples_in_change = true;
      for( const int s : samples )
      {
        if( entry.sample_numbers.count( s ) == 0 )
        {
          all_samples_in_change = false;
          break;
        }
      }

      if( !all_samples_in_change )
        continue;

      shared_ptr<deque<shared_ptr<const PeakDef>>> oldpeaks = entry.meas->peaks( samples );
      shared_ptr<const EnergyCalibration> oldcal
        = entry.meas->suggested_sum_energy_calibration( samples, display_detectors );

      if( !oldpeaks || oldpeaks->empty() || !oldcal || !oldcal->valid() )
        continue;

      const auto newcal_pos = old_to_new_cals.find( oldcal );
      if( newcal_pos == end( old_to_new_cals ) || !newcal_pos->second || !newcal_pos->second->valid() )
        continue;

      const shared_ptr<const EnergyCalibration> newcal = newcal_pos->second;
      if( oldcal == newcal )
        continue;

      const deque<shared_ptr<const PeakDef>> newpeaks
        = EnergyCal::translatePeaksForCalibrationChange( *oldpeaks, oldcal, newcal );
      updated_peaks[oldpeaks] = newpeaks;
    }//for( const set<int> &samples : peak_sample_sets )

    // Translate hint peaks
    const set<set<int>> hint_sample_sets = entry.meas->sampleNumsWithAutomatedSearchPeaks();
    for( const set<int> &samples : hint_sample_sets )
    {
      bool all_in = true;
      for( const int s : samples )
      {
        if( entry.sample_numbers.count( s ) == 0 )
        {
          all_in = false;
          break;
        }
      }

      if( !all_in )
        continue;

      shared_ptr<const SpecMeas::PeakDeque> hint_peaks = entry.meas->automatedSearchPeaks( samples );
      shared_ptr<const EnergyCalibration> oldcal
        = entry.meas->suggested_sum_energy_calibration( samples, display_detectors );

      if( !hint_peaks || hint_peaks->empty() || !oldcal || !oldcal->valid() )
        continue;

      const auto newcal_pos = old_to_new_cals.find( oldcal );
      if( newcal_pos == end( old_to_new_cals ) || !newcal_pos->second )
        continue;

      if( oldcal == newcal_pos->second )
        continue;

      try
      {
        const deque<shared_ptr<const PeakDef>> translated
          = EnergyCal::translatePeaksForCalibrationChange( *hint_peaks, oldcal, newcal_pos->second );
        updated_hint_peaks[hint_peaks] = translated;
      }catch( std::exception & )
      {
        // Non-fatal for hint peaks
      }
    }//for( hint peak samples )
  }//for( const ApplyEntry &entry : apply_entries )

  // Phase 3: Apply calibrations and peaks
  const set<int> &fore_samples = interspec->displayedSamples( SpectrumType::Foreground );
  const set<int> &back_samples = interspec->displayedSamples( SpectrumType::Background );
  const set<int> &sec_samples = interspec->displayedSamples( SpectrumType::SecondForeground );

  // Capture old/new state as we apply it, so the change can be registered as a single undo/redo step
  // below (this LLM fit applies calibrations + translated peaks directly on the SpecMeas, bypassing
  // the GUI's own energy-cal undo path - without this, the user cannot undo an agent-driven change).
  struct CalUndoItem { weak_ptr<SpecMeas> meas; shared_ptr<const Measurement> m;
                       shared_ptr<const EnergyCalibration> oldCal, newCal; };
  struct PeakUndoItem { weak_ptr<SpecMeas> meas; set<int> samples;
                        deque<shared_ptr<const PeakDef>> oldPeaks, newPeaks; };
  vector<CalUndoItem> cal_undo;
  vector<PeakUndoItem> peak_undo, hint_undo;

  for( const ApplyEntry &entry : apply_entries )
  {
    // Set calibrations
    for( const int sample : entry.sample_numbers )
    {
      for( const string &det : entry.detectors )
      {
        const shared_ptr<const Measurement> m = entry.meas->measurement( sample, det );
        if( !m || m->num_gamma_channels() <= 4 )
          continue;

        const shared_ptr<const EnergyCalibration> meas_old_cal = m->energy_calibration();
        const auto iter = old_to_new_cals.find( meas_old_cal );
        if( iter == end( old_to_new_cals ) )
          continue;

        cal_undo.push_back( { entry.meas, m, meas_old_cal, iter->second } );
        entry.meas->set_energy_calibration( iter->second, m );
      }//for( const string &det : entry.detectors )
    }//for( const int sample : entry.sample_numbers )

    // Set translated user peaks
    const set<set<int>> peak_sample_sets = entry.meas->sampleNumsWithPeaks();
    for( const set<int> &samples : peak_sample_sets )
    {
      shared_ptr<deque<shared_ptr<const PeakDef>>> oldpeaks = entry.meas->peaks( samples );
      if( !oldpeaks )
        continue;

      const auto pos = updated_peaks.find( oldpeaks );
      if( pos == end( updated_peaks ) )
        continue;

      peak_undo.push_back( { entry.meas, samples, (oldpeaks ? *oldpeaks : deque<shared_ptr<const PeakDef>>{}), pos->second } );
      entry.meas->setPeaks( pos->second, samples );

      if( peak_model )
      {
        if( (entry.meas == fore_meas) && (samples == fore_samples) )
          peak_model->setPeakFromSpecMeas( fore_meas, fore_samples, SpectrumType::Foreground );
        else if( (entry.meas == back_meas) && (samples == back_samples) )
          peak_model->setPeakFromSpecMeas( back_meas, back_samples, SpectrumType::Background );
        else if( (entry.meas == sec_meas) && (samples == sec_samples) )
          peak_model->setPeakFromSpecMeas( sec_meas, sec_samples, SpectrumType::SecondForeground );
      }
    }//for( peak sample sets )

    // Set translated hint peaks
    const set<set<int>> hint_sample_sets = entry.meas->sampleNumsWithAutomatedSearchPeaks();
    for( const set<int> &samples : hint_sample_sets )
    {
      const shared_ptr<const SpecMeas::PeakDeque> hint_peaks = entry.meas->automatedSearchPeaks( samples );
      if( !hint_peaks )
        continue;

      const auto pos = updated_hint_peaks.find( hint_peaks );
      if( pos == end( updated_hint_peaks ) )
        continue;

      hint_undo.push_back( { entry.meas, samples, (hint_peaks ? *hint_peaks : deque<shared_ptr<const PeakDef>>{}), pos->second } );
      entry.meas->setAutomatedSearchPeaks( samples,
        make_shared<deque<shared_ptr<const PeakDef>>>( pos->second ) );
    }//for( hint peak sample sets )
  }//for( const ApplyEntry &entry : apply_entries )

  interspec->refreshDisplayedCharts();
  if( EnergyCalTool * const caltool = interspec->energyCalTool() )
    caltool->refreshGuiFromFiles();  //so it shows the new coefficients

  // Register a single undo/redo step for the whole calibration change (+ translated peaks), so the
  // user can revert an agent-driven energy-cal fit just like a manual one.
  UndoRedoManager * const undoManager = interspec->undoRedoManager();
  if( undoManager && undoManager->canAddUndoRedoNow()
      && (!cal_undo.empty() || !peak_undo.empty() || !hint_undo.empty()) )
  {
    auto applyState = [cal_undo, peak_undo, hint_undo, interspec]( const bool useNew ){
      for( const CalUndoItem &c : cal_undo )
      {
        const shared_ptr<SpecMeas> sm = c.meas.lock();
        if( sm && c.m )
          sm->set_energy_calibration( useNew ? c.newCal : c.oldCal, c.m );
      }
      for( const PeakUndoItem &p : peak_undo )
      {
        const shared_ptr<SpecMeas> sm = p.meas.lock();
        if( sm )
          sm->setPeaks( useNew ? p.newPeaks : p.oldPeaks, p.samples );
      }
      for( const PeakUndoItem &p : hint_undo )
      {
        const shared_ptr<SpecMeas> sm = p.meas.lock();
        if( sm )
          sm->setAutomatedSearchPeaks( p.samples,
            make_shared<deque<shared_ptr<const PeakDef>>>( useNew ? p.newPeaks : p.oldPeaks ) );
      }

      // Reload the displayed peaks from the (now-updated) SpecMeas and redraw.
      const std::shared_ptr<PeakModel> pm = interspec->peakModel();
      const SpectrumType refresh_types[] = { SpectrumType::Foreground, SpectrumType::Background,
                                             SpectrumType::SecondForeground };
      for( const SpectrumType t : refresh_types )
      {
        const shared_ptr<SpecMeas> sm = interspec->measurment( t );
        if( sm && pm )
          pm->setPeakFromSpecMeas( sm, interspec->displayedSamples( t ), t );
      }
      interspec->refreshDisplayedCharts();
      if( EnergyCalTool * const caltool = interspec->energyCalTool() )
        caltool->refreshGuiFromFiles();
    };//applyState lambda

    undoManager->addUndoRedoStep( [applyState](){ applyState( false ); },  // undo -> restore old
                                  [applyState](){ applyState( true ); },   // redo -> re-apply new
                                  "LLM energy calibration" );
  }//if( can register undo/redo )

  // Build result
  vector<string> propagated_to;
  for( size_t i = 1; i < apply_to_types.size(); ++i )
  {
    switch( apply_to_types[i] )
    {
      case SpectrumType::Foreground:      propagated_to.push_back( "Foreground" ); break;
      case SpectrumType::Background:       propagated_to.push_back( "Background" ); break;
      case SpectrumType::SecondForeground: propagated_to.push_back( "Secondary" ); break;
    }
  }

  json result = json::object();
  result["status"] = "success";

  string spec_type_str;
  switch( spec_type )
  {
    case SpectrumType::Foreground:      spec_type_str = "Foreground"; break;
    case SpectrumType::Background:       spec_type_str = "Background"; break;
    case SpectrumType::SecondForeground: spec_type_str = "Secondary"; break;
  }
  result["specType"] = spec_type_str;
  result["fit_chi2"] = chi2;

  json coefs_json = json::array();
  for( const float c : fit_coefs )
    coefs_json.push_back( c );
  result["coefficients"] = coefs_json;

  json uncert_json = json::array();
  for( const float u : fit_uncert )
    uncert_json.push_back( u );
  result["coefficient_uncertainties"] = uncert_json;

  result["per_peak_results"] = per_peak_results;
  result["sum_abs_diff_before_keV"] = sum_abs_diff_before;
  result["sum_abs_diff_after_keV"] = sum_abs_diff_after;

  if( !propagated_to.empty() )
    result["propagated_to"] = propagated_to;

  return result;
}//executeFitEnergyCalibration(...)


} // namespace LlmTools

#endif // USE_LLM_INTERFACE
