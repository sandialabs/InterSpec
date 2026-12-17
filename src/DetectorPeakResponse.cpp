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

// Needed so MSVC's <cmath> defines M_PI (used below); must precede any <cmath> include.
#define _USE_MATH_DEFINES

#include "InterSpec_config.h"

#include <mutex>
#include <array>
#include <cmath>
#include <ctime>
#include <regex>
#include <memory>
#include <cctype>
#include <limits>
#include <string>
#include <vector>
#include <istream>
#include <fstream>
#include <sstream>
#include <utility>
#include <sstream>
#include <numeric>
#include <algorithm>
#include <stdexcept>
#include <iostream>
#include <iomanip>

#include <boost/tokenizer.hpp>
#include <boost/functional/hash.hpp>

#include "rapidxml/rapidxml.hpp"
#include "rapidxml/rapidxml_print.hpp"
#include "rapidxml/rapidxml_utils.hpp"

#include "mpParser.h"

#include "Wt/Utils.h"

#include "SpecUtils/SpecFile.h"
#include "SpecUtils/Filesystem.h"
#include "SpecUtils/ParseUtils.h"
#include "SpecUtils/StringAlgo.h"
#include "SpecUtils/RapidXmlUtils.hpp"

// CeeLo (external_libs/CeeLo/src): the Monte-Carlo-parameterized response.
#include "io/SolidAngle.h"
#include "io/ContentHasher.h"
#include "io/DetectorResponse.h"

#if( SpecUtils_ENABLE_URI_SPECTRA )
#include "SpecUtils/UriSpectrum.h"  //for deflate_compress/deflate_decompress
#endif

#include "InterSpec/AppUtils.h"
#include "InterSpec/XmlUtils.hpp"
#include "InterSpec/PeakModel.h"
#include "InterSpec/MakeDrfFit.h"
#include "InterSpec/PeakFitUtils.h"
#include "InterSpec/DrfAppearance.h"
#include "InterSpec/DetectorEfficiency.h"
#include "InterSpec/PeakFitDetPrefs.h"
#include "InterSpec/PhysicalUnits.h"
#include "InterSpec/InterSpec.h"
#include "InterSpec/CeeLoUtils.h"
#include "InterSpec/DetectorEffG2kPar.h"
#include "InterSpec/GadrasDetectorDat.h"
#include "InterSpec/DetectorPeakResponse.h"
#include "InterSpec/GammaInteractionCalc.h"


using namespace std;
using SpecUtils::Measurement;

const int DetectorPeakResponse::sm_xmlSerializationVersion = 8;

namespace
{
  /** Mutex to protect the "generic" detectors, returned by like `DetectorPeakResponse::getGenericHPGeDetector()` */
  std::mutex s_generic_det_mutex;


  /** Recursively deep-copies an XML node (names, values, attributes,
   children) into `doc`s allocator - unlike rapidxml's clone_node, which
   references the SOURCE documents strings and so cannot outlive it.
   Used to embed the CeeLo response XML (produced/parsed in its own document)
   into the DRF document.
   */
  ::rapidxml::xml_node<char> *deep_clone_xml_node( ::rapidxml::xml_document<char> *doc,
                                          const ::rapidxml::xml_node<char> *src )
  {
    using namespace ::rapidxml;

    xml_node<char> *node = doc->allocate_node( src->type() );
    if( src->name_size() )
      node->name( doc->allocate_string( src->name(), src->name_size() ), src->name_size() );
    if( src->value_size() )
      node->value( doc->allocate_string( src->value(), src->value_size() ), src->value_size() );

    for( auto att = src->first_attribute(); att; att = att->next_attribute() )
    {
      xml_attribute<char> *cpy = doc->allocate_attribute(
                doc->allocate_string( att->name(), att->name_size() ),
                doc->allocate_string( att->value(), att->value_size() ),
                att->name_size(), att->value_size() );
      node->append_attribute( cpy );
    }

    for( auto child = src->first_node(); child; child = child->next_sibling() )
      node->append_node( deep_clone_xml_node( doc, child ) );

    return node;
  }//deep_clone_xml_node(...)


  /** Serializes a ceelo::DetectorResponse (via its own single XML codec) and
   embeds the resulting "CeeLoResponse" element under `parent`.
   */
  void append_ceelo_response_node( ::rapidxml::xml_node<char> *parent,
                                   ::rapidxml::xml_document<char> *doc,
                                   const ceelo::DetectorResponse &response )
  {
    const std::string xml = response.to_xml_string();
    std::vector<char> buf( xml.begin(), xml.end() );
    buf.push_back( '\0' );

    // Default (destructive, on our local buffer) parsing: values/attributes
    //  are normalized and zero-terminated.  parse_non_destructive leaves the
    //  quote characters in empty attribute values and element values spanning
    //  child markup, which corrupts a deep clone.
    ::rapidxml::xml_document<char> ceelo_doc;
    ceelo_doc.parse<0>( buf.data() );
    const ::rapidxml::xml_node<char> *root = ceelo_doc.first_node( "CeeLoResponse" );
    if( !root )
      throw std::runtime_error( "append_ceelo_response_node: codec produced no root" );

    parent->append_node( deep_clone_xml_node( doc, root ) );
  }//append_ceelo_response_node(...)


  /** Serializes a ceelo::GeometryDescriptor and embeds the resulting
   "CeeLoGeometry" element under `parent` - the same shape as
   #append_ceelo_response_node, for a DRF that knows its geometry but has no
   generated response.
   */
  void append_ceelo_geometry_node( ::rapidxml::xml_node<char> *parent,
                                   ::rapidxml::xml_document<char> *doc,
                                   const ceelo::GeometryDescriptor &geometry )
  {
    const std::string xml = geometry.to_xml_string();
    std::vector<char> buf( xml.begin(), xml.end() );
    buf.push_back( '\0' );

    ::rapidxml::xml_document<char> ceelo_doc;
    ceelo_doc.parse<0>( buf.data() );
    const ::rapidxml::xml_node<char> *root = ceelo_doc.first_node( "CeeLoGeometry" );
    if( !root )
      throw std::runtime_error( "append_ceelo_geometry_node: codec produced no root" );

    parent->append_node( deep_clone_xml_node( doc, root ) );
  }//append_ceelo_geometry_node(...)


  /** Writes a <PileupResolvingTime> node (microseconds) under `parent`. */
  void append_pileup_node( ::rapidxml::xml_node<char> *parent, ::rapidxml::xml_document<char> *doc,
                           const DetectorPeakResponse::PileupResolvingTime &tau )
  {
    const double us = 1.0E-6 * PhysicalUnits::second;
    char buffer[64];
    snprintf( buffer, sizeof(buffer), "%.8g", tau.value / us );
    ::rapidxml::xml_node<char> * const node
              = doc->allocate_node( ::rapidxml::node_element, "PileupResolvingTime", doc->allocate_string( buffer ) );
    parent->append_node( node );
    node->append_attribute( doc->allocate_attribute( "unit", "us" ) );
    if( tau.uncert > 0.0 )
    {
      snprintf( buffer, sizeof(buffer), "%.6g", tau.uncert / us );
      node->append_attribute( doc->allocate_attribute( "uncert", doc->allocate_string( buffer ) ) );
    }
    node->append_attribute( doc->allocate_attribute( "fromSumPeaks", tau.fromSumPeaks ? "1" : "0" ) );
    if( tau.fitValue > 0.0 )
    {
      snprintf( buffer, sizeof(buffer), "%.8g", tau.fitValue / us );
      node->append_attribute( doc->allocate_attribute( "fitValue", doc->allocate_string( buffer ) ) );
      snprintf( buffer, sizeof(buffer), "%.6g", tau.fitUncert / us );
      node->append_attribute( doc->allocate_attribute( "fitUncert", doc->allocate_string( buffer ) ) );
    }
  }//append_pileup_node(...)


  /** Reads the <PileupResolvingTime> node under `parent`; nothing if there is none, or it is not valid
   (it is never worth losing the rest of the DRF over). */
  std::optional<DetectorPeakResponse::PileupResolvingTime> parse_pileup_node( const ::rapidxml::xml_node<char> *parent )
  {
    const ::rapidxml::xml_node<char> * const node = parent ? parent->first_node( "PileupResolvingTime" ) : nullptr;
    if( !node )
      return std::nullopt;

    const double us = 1.0E-6 * PhysicalUnits::second;
    DetectorPeakResponse::PileupResolvingTime tau;
    double value = 0.0, uncert = 0.0, fit_value = 0.0, fit_uncert = 0.0;
    const ::rapidxml::xml_attribute<char> * const fit_attr = node->first_attribute( "fromSumPeaks" );

    // An optional non-negative attribute: false if present but not a number that can be one
    const auto optional_attr = [node]( const char *name, double &val ) -> bool {
      const ::rapidxml::xml_attribute<char> * const attr = node->first_attribute( name );
      return !attr || (SpecUtils::parse_double( attr->value(), attr->value_size(), val )
                       && (val >= 0.0) && std::isfinite(val));
    };

    if( !SpecUtils::parse_double( node->value(), node->value_size(), value )
       || !(value > 0.0) || !std::isfinite(value)
       || !optional_attr( "uncert", uncert )
       || !optional_attr( "fitValue", fit_value )
       || !optional_attr( "fitUncert", fit_uncert ) )
    {
      std::cerr << "DetectorPeakResponse: ignoring invalid PileupResolvingTime '"
                << std::string( node->value(), node->value_size() ) << "'" << std::endl;
      return std::nullopt;
    }

    tau.value = value * us;
    tau.uncert = uncert * us;
    tau.fromSumPeaks = fit_attr && (fit_attr->value_size() == 1) && (fit_attr->value()[0] == '1');
    tau.fitValue = fit_value * us;
    tau.fitUncert = fit_uncert * us;
    return tau;
  }//parse_pileup_node(...)


  /** Re-prints a "CeeLoGeometry" element and hands it to the CeeLo codec. */
  std::shared_ptr<const ceelo::GeometryDescriptor> parse_ceelo_geometry_node(
                                        const ::rapidxml::xml_node<char> *node )
  {
    std::string xml;
    ::rapidxml::print( std::back_inserter(xml), *node, ::rapidxml::print_no_indenting );
    return std::make_shared<const ceelo::GeometryDescriptor>(
                                  ceelo::GeometryDescriptor::from_xml_string( xml ) );
  }//parse_ceelo_geometry_node(...)


  /** Re-prints a "CeeLoResponse" element to a standalone string and hands it
   to the CeeLo codec.  Throws on invalid content.
   */
  std::shared_ptr<const ceelo::DetectorResponse> parse_ceelo_response_node(
                                        const ::rapidxml::xml_node<char> *node )
  {
    std::string xml;
    ::rapidxml::print( std::back_inserter(xml), *node, ::rapidxml::print_no_indenting );
    return ceelo::DetectorResponse::from_xml_string( xml );
  }//parse_ceelo_response_node(...)


  /** Loads a named (substring-matched) DRF from data/common_drfs.tsv, or nullptr on any failure.
   Used to back the generic NaI/LaBr/CZT detectors with characterized DRFs that are valid down to
   ~20 keV (the hard-coded fallbacks are only valid above ~45-55 keV).  Returns null if the static
   data directory isn't set, the file is missing, or no matching valid DRF is found - callers then
   use their hard-coded fallback.  Result is cached by the callers (static + s_generic_det_mutex), so
   this only parses the file once per detector per application run. */
  std::shared_ptr<DetectorPeakResponse> load_common_drf_by_name( const std::string &name )
  {
    try
    {
      const std::string drf_file = SpecUtils::append_path( InterSpec::staticDataDirectory(), "common_drfs.tsv" );
#ifdef _WIN32
      std::ifstream input( SpecUtils::convert_from_utf8_to_utf16(drf_file).c_str() );
#else
      std::ifstream input( drf_file.c_str() );
#endif
      std::string line;
      while( SpecUtils::safe_get_line( input, line, 2048 ) )
      {
        SpecUtils::trim( line );
        if( line.empty() || (line[0] == '#') )
          continue;
        std::shared_ptr<DetectorPeakResponse> det = DetectorPeakResponse::parseSingleCsvLineRelEffDrf( line );
        if( det && det->isValid() && SpecUtils::icontains( det->name(), name ) )
          return det;
      }
    }catch( std::exception & )
    {
      // fall through to nullptr; caller uses its hard-coded fallback
    }
    return nullptr;
  }//load_common_drf_by_name(...)



  //Slope between two efficiency points; guards the zero-width interval a duplicated
  //  energy would give (which would otherwise poison calcA with a NaN).
  float effSlope( const DetectorPeakResponse::EnergyEfficiencyPair &lhs,
                 const DetectorPeakResponse::EnergyEfficiencyPair &rhs )
  {
    const float dx = rhs.energy - lhs.energy;
    return (dx == 0.0f) ? 0.0f : ((rhs.efficiency - lhs.efficiency) / dx);
  }//float effSlope(...)


  //calcA(...) is for use from DetectorPeakResponse::akimaInterpolate(...).
  //  This function does not to any error checking that the input is valid.
  float calcA( const size_t i,
              const std::vector<DetectorPeakResponse::EnergyEfficiencyPair> &xy )
  {
    assert( i >= 2 );
    assert( (i + 2) < xy.size() );

    const size_t n = xy.size();
    const float p_i = effSlope( xy[i], xy[i+1] );

    float A_i;
    if( i == 0 )
    {
      A_i = p_i;
    }else if( i == 1 )
    {
      const float p_0 = effSlope( xy[0], xy[1] );
      A_i = (p_0+p_i)/2.0f;
    }else if( i == (n-1) )
    {
      A_i = p_i;
    }else if( i == (n-2) )
    {
      const float p = effSlope( xy[n-3], xy[n-2] );
      A_i = (p_i + p)/2.0f;
    }else
    {
      const float p_1 = effSlope( xy[i+1], xy[i+2] );
      const float p_m1 = effSlope( xy[i-1], xy[i] );
      const float p_m2 = effSlope( xy[i-2], xy[i-1] );

      const float w1 = fabs( p_1 - p_i );
      const float w2 = fabs( p_m1 - p_m2 );
      if( (w1+w2) == 0.0f )
        A_i = (p_m1 + p_i) / 2.0f;
      else
        A_i = (w1*p_m1 + w2*p_i) / (w1 + w2);
    }
    return A_i;
  }//float calcA(...)
  
  
  
  //Allow the file to be comma or tab delimited, but if an individual field
  //  contains a comma or tab, then the field must be quoted by a double
  //  quote.  Note that if you just copy cells from Microsoft Excel, that
  //  contain a comma, and then past into a text editor, fields with a comma
  //  are not quoted.
  void split_escaped_csv( vector<string> &fields, const string &line )
  {
    fields.clear();
  
    typedef boost::tokenizer<boost::escaped_list_separator<char> > Tokeniser;
    boost::escaped_list_separator<char> separator("\\",",\t", "\"");
    Tokeniser t( line, separator );
    for( Tokeniser::iterator it = t.begin(); it != t.end(); ++it )
      fields.push_back(*it);
  }//void split_escaped_csv(...)
  
  string to_url_flt_array( const std::vector<float> &vals, const size_t num_sig_fig )
  {
    string answer;
    for( size_t i = 0; i < vals.size(); ++i )
      answer += (i ? "*" : "") + SpecUtils::printCompact( vals[i], num_sig_fig );
    return answer;
  }//string to_url_flt_array

  vector<float> from_url_flt_array( const string &val )
  {
    vector<float> answer;
    vector<string> parts;
    SpecUtils::split( parts, val, "*" );
    for( const string &v : parts )
    {
      float vf;
      if( (stringstream(v) >> vf) )
      {
        answer.push_back( vf );
      }else
      {
        // Malformed URL component - caller validates the returned vector size
        //  and throws an appropriate runtime_error.
        cerr << "Failed in from_url_flt_array: '" << val << "'" << endl;
        return {};
      }
    }//for( const string &v : parts )
    
    return answer;
  }//from_url_flt_array(...)

  /** Percent-encodes `url`.
   
   With `qr_ascii_only`, additionally escapes every character outside the QR "Alphanumeric" set, so
   the result leaves only "0-9 A-Z * - ." unescaped.  Those, plus the '%' and hex digits the escapes
   themselves introduce, are all QR-alphanumeric - which lets the whole URI encode at 5.5 bits per
   character instead of the 8 a byte-mode segment costs.  See #DetectorPeakResponse::toAppUrlQr.
   */
  std::string url_encode( const std::string& url, const bool qr_ascii_only )
  {
    auto to_hex = [](int n) -> char {
      return "0123456789ABCDEF"[(n & 0xF)];
    };
    
    const std::string unsafe_chars = " $&+,:;=?@'\"<>#%{}|\\^~[]`/";
    const string qr_ascii_allowed = "0123456789ABCDEFGHIJKLMNOPQRSTUVWXYZ $%*+-./:";
    
    std::stringstream result;
    
    for( size_t i = 0; i < url.size(); ++i )
    {
      unsigned char c = (unsigned char)url[i];
      
      bool escape = ((c <= 31) || (c >= 127) || (unsafe_chars.find(c) != std::string::npos));
      
      // Note this *widens* the escaped set (lower-case, '_', '!', ... are not QR-alphanumeric).
      //  It used to narrow it, which un-escaped ' ', '%', '+', ':' and '/' and left lower-case
      //  alone - the exact opposite of what the flag is for - but nothing passed true, so the
      //  bug never fired.
      if( qr_ascii_only )
        escape = escape || (qr_ascii_allowed.find(c) == string::npos);
      
      if( escape )
        result << '%' << to_hex(c >> 4) << to_hex(c);
      else
        result << (char)c;
    }//for( size_t i = 0; i < url.size(); ++i )
    
    return result.str();
  }//url_encode(...)
}//namespace


/** Struct that a string formated equation for evaluation of efficiency.
 
Three expression evaluators have been tried; all have benefits and drawbacks.
  CLHEP/Evaluator: only added 21 kb to final binary size, but slowest option
  exprtk.hpp: added 5.3 Mb to final binary size, but 30x faster than CLHEP
  muparserx: adds 430 kb to binary size, and about 10x faster than CLHEP

 Since muparserx is what TerminalWidget uses, it was decided on 20180408 to
 only use muparserx.

100000 evaluations of:
  exp(-343.6330974237 + 269.1023287277*log(x) + -83.8077567526*log(x)^2
  + 12.9980559362*log(x)^3 + -1.0068649823*log(x)^4 + 0.0311640084*log(x)^5)
  muparser x took:  cpu=0.143294s, wall=0.14341s  (1.4 us/eval)
  evaluator x took: cpu=1.10172s, wall=1.10209s   (11 us/eval)
*/
struct FormulaWrapper
{
  /** Constructor that takes an equation as a string, and creates a callable
   object to evaluate that equation.
   
   \param fcnstr The function to use.  Ex: "exp(-1.2 + 3*lox(x) + ...)"
   \param isMeV Only used to determine which energy value to use to test if the
   function is valid or not;  If isMeV is true, uses 0.1, else 100.
   */
  FormulaWrapper( const std::string &fcnstr, const bool isMev );
  ~FormulaWrapper();
  
  float efficiency( const float x );
  double operator()( const float x );
  
  /** Finds the variable the user most likely intended to be the energy variable
   for detector response functions, by looking for arguments inside
   paranthesis.
   Returned answer is always lower case.  Spaces, tabs, and newlines are all
   removed from input string before searching.
   Returns "x" if it doesnt find any other candidates.
   
   e.x., assert(find_variable_name("exp(2.0*log(x) - 1.1*log(x)^2)") == "x");
   assert(find_variable_name("exp(2.0*log(E) - 1.1*log(E)^2)") == "e");
   assert(find_variable_name("3.2*exp(energy)") == "energy");
   assert(find_variable_name("") == "x");
   assert(find_variable_name("1-energy") == "x"); //no (...), so defaults to "x"
   */
  static std::string find_variable_name( std::string eqn );
  
  std::mutex m_mutex;
  std::string m_fcnstr;
  std::string m_var_name;
  
  std::unique_ptr<mup::ParserX> m_parser;
  std::unique_ptr<mup::Value> m_value;
};//struct FormulaWrapper

  
FormulaWrapper::FormulaWrapper( const std::string &fcnstr, const bool isMev )
  : m_fcnstr( fcnstr ), m_var_name( "x" )
{
  SpecUtils::to_lower_ascii( m_fcnstr );
  SpecUtils::erase_any_character( m_fcnstr, "\t\n\r" );
  
  
  m_parser.reset( new mup::ParserX() );
  m_value.reset( new mup::Value(isMev ? 0.1 : 100.0) );
  
  if( m_fcnstr.empty() )
    m_fcnstr = "1";
  
  
  
  try
  {
    m_var_name = "x";
    mup::ParserX trialparser;
    trialparser.DefineVar( m_var_name, mup::Variable(m_value.get()) );
    trialparser.SetExpr( m_fcnstr );
    trialparser.Eval();  //Trigger evaluation; if we get an exception, we'll try somethign besides "x".
  }catch( mup::ParserError &e )
  {
    const mup::EErrorCodes code = e.GetCode();
    
    if( code == mup::EErrorCodes::ecUNASSIGNABLE_TOKEN )
      m_var_name = e.GetToken();
    else
      m_var_name = find_variable_name( m_fcnstr );
  }//try catch to figure out if 'x' works for varaiable name, or we need something else
  
  
  try
  {
    m_parser->DefineVar( m_var_name, mup::Variable(m_value.get()) );
    m_parser->SetExpr( m_fcnstr );
  
    //Trigger an initial evaluation - jic.
    m_parser->Eval();
  }catch( mup::ParserError &e ) //if no Formula is set or in case of any other error related to the formula.
  {
    //stringstream msg;
    //msg << "Error evaluating expression \"" << e.GetExpr() << "\": " << e.GetMsg();
    
    std::string msg = e.GetMsg();
    msg = "<span style=\"font-weight:bold;\">" + msg + ": </span>";
    
    const int errorpos = e.GetPos();
    std::string preeqn, posteqn, errorstr;
    if( errorpos+1 < int(m_fcnstr.size()) && errorpos >= 0 )
      posteqn = m_fcnstr.substr(errorpos+1);
    if( posteqn.size() > 12 )
      posteqn = posteqn.substr(0,12) + "...";
    if( errorpos < int(m_fcnstr.size()) && errorpos >= 0 )
      errorstr = m_fcnstr.substr(errorpos,1);
    
    if( errorpos > 14 && errorpos < int(m_fcnstr.size()) )
      preeqn = "..." + m_fcnstr.substr(errorpos-11,11);
    else if( errorpos < int(m_fcnstr.size()) )
      preeqn = m_fcnstr.substr(0,errorpos);
    
    msg += "<span style=\"font-family:monospace;\">"
    + preeqn
    + "<span class=\"ErrorTxt\" style=\"text-decoration:underline\">"
    + errorstr + "</span><span class=\"SecondaryTxt\">"
    + posteqn+ "</span></span>";
    
    throw std::runtime_error( msg );
    
    
    //throw std::runtime_error( "Error evaluating expression \"" + e.GetExpr() + "\": " + e.GetMsg() );
    
    //const string_type& GetExpr() const;
    //string_type GetMsg() const;
    //int GetPos() const;
    //const string_type& GetToken() const;
    //EErrorCodes GetCode() const;
    //ErrorContext& GetContext();
    
  }catch( std::exception &e )
  {
    throw std::runtime_error( "Error parsing expression: " + string(e.what()) );
  }//try / catch
  
}//FormulaWrapper
  
FormulaWrapper::~FormulaWrapper()
{
}

std::string FormulaWrapper::find_variable_name( std::string eqn )
{
  //Make case-insensitive
  SpecUtils::to_lower_ascii( eqn );
  
  //Get rid of whitespaces
  //eqn.erase( std::remove_if(eqn.begin(), eqn.end(), boost::algorithm::is_any_of(" \t\n\r") ), eqn.end());
  
  auto is_whitespace_fcn = [](const char &c) -> bool {
    return (c==' ' || c=='\t' || c=='\n' || c=='\r');
  };
  
  eqn.erase( std::remove_if(eqn.begin(), eqn.end(), is_whitespace_fcn), eqn.end());
  
  //Leave unicode alone, dont erase non-print chars
  //eqn.erase( std::remove_if(eqn.begin(), eqn.end(), [](char c){ !isprint(static_cast<unsigned char>(c)); } ), eqn.end());
  
  //grab all inner-most parenthesis
  std::map<std::string,int> argcounts;
  size_t open_pos = eqn.find('(');
  while( open_pos != string::npos )
  {
    const size_t close_pos = eqn.find( ')', open_pos + 1 );
    if( close_pos == string::npos )
      break;
    
    bool found_open = false;
    for( size_t i = open_pos+1; !found_open && i < close_pos; ++i )
      found_open = (eqn[i] == '(');
    
    if( !found_open )
    {
      const string substr = eqn.substr(open_pos+1, close_pos-open_pos-1);
      
      bool maybeOtherStuff = false;
      //Really weak test to make sure parenthesis only contains the variable name
      //  ToDo: improve this test!  Wouldnt catc should be y in 'pow(y,2)', etc.
      if( substr.find_first_not_of("abcdefghijklmnopqrstuvwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ_") != string::npos )
        maybeOtherStuff = true;
      
      if( open_pos == 0 )  //Check equation isnt starting with this parenthesis
        maybeOtherStuff = true;
      else if( !isalpha(eqn[open_pos-1]) )  //check this parenthesis is somethign lile 'log(y)', or 'sqrt(y)', and not '1/(x)^2'.  ... actualy sure this test is necassary...
        maybeOtherStuff = true;
      
      if( !maybeOtherStuff )
      {
        auto iter = argcounts.find(substr);
        if( iter == end(argcounts) )
          argcounts[substr] = 1;
        else
          iter->second += 1;
      }//if( !maybeOtherStuff )
    }//
    
    open_pos = eqn.find( '(', open_pos + 1 );
  }//while( open_pos != string::npos )
  
  int max_occurances = 0;
  for( const auto x : argcounts )
    max_occurances = std::max( max_occurances, x.second );
  
  for( const auto x : argcounts )
    if( x.second == max_occurances )
      return x.first;
  
  //Default
  return "x";
}//void find_variable_name( std::string eqn )
  
  
float FormulaWrapper::efficiency( const float x )
{
  try
  {
    std::lock_guard<std::mutex> lock( m_mutex );
    *m_value = x;
    return static_cast<float>( m_parser->Eval().GetFloat() );
  }catch( mup::ParserError &e )
  {
    throw std::runtime_error( "Error evaluating expression \"" + e.GetExpr() + "\": " + e.GetMsg() );
  }//try / catch
}//float efficiency( const float x )
  
double FormulaWrapper::operator()( const float x )
{
  return efficiency(x);
}

const std::string &DetectorPeakResponse::det_eff_geom_type_postfix( const DetectorPeakResponse::EffGeometryType type )
{
  static const string s_empty{}, s_cm2{"/cm2"}, s_m2{"/m2"}, s_gram{"/g"};
  switch( type )
  {
    case DetectorPeakResponse::EffGeometryType::FarFieldIntrinsic:
    case DetectorPeakResponse::EffGeometryType::FarFieldAbsolute:
    case DetectorPeakResponse::EffGeometryType::FixedGeomTotalAct:
      return s_empty;
    case DetectorPeakResponse::EffGeometryType::FixedGeomActPerCm2:
      return s_cm2;
    case DetectorPeakResponse::EffGeometryType::FixedGeomActPerM2:
      return s_m2;
    case DetectorPeakResponse::EffGeometryType::FixedGeomActPerGram:
      return s_gram;
  }//switch( m_det_type )
  assert( 0 );
  return s_empty;
}//string det_eff_geom_type_postfix( DetectorPeakResponse::EffGeometryType )


/** The ray set plus the response and position it was traced for, so a mismatched reuse can be
 caught.  Holding the response also keeps alive the materials the rays point to. */
struct DetectorPeakResponse::PositionedQuadrature
{
  std::shared_ptr<const ceelo::DetectorResponse> response;
  Eigen::Vector3d position;
  std::shared_ptr<const ceelo::ApertureQuadrature> quadrature;
};//struct DetectorPeakResponse::PositionedQuadrature


/** Ray sets traced for one response instance, keyed on the exact source position (CeeLo's
 crystal-face frame, cm).  The far-field on-axis position - what #intrinsicEfficiencyEval,
 #totalIntrinsicEfficiencyAny and the far-field #efficiencyFracCovariance all query - has its own
 slot; any other position goes in a small list that is emptied when full, like the other efficiency
 memos (a caller moving on to new positions is done with the old ones).
 */
struct DetectorPeakResponse::CeeloQueryCache
{
  explicit CeeloQueryCache( std::shared_ptr<const ceelo::DetectorResponse> resp )
    : response( std::move(resp) ),
      far_field_position( CeeLoUtils::farFieldSourcePosition( response->descriptor ) )
  {
  }

  /** The ray set for a source at `position`: from the cache, or traced now and remembered. */
  std::shared_ptr<const ceelo::ApertureQuadrature> quadrature( const Eigen::Vector3d &position )
  {
    const bool far_field = (position == far_field_position);

    {//begin lock on mutex
      std::lock_guard<std::mutex> lock( mutex );
      if( far_field && far_field_quadrature )
        return far_field_quadrature;
      for( const auto &entry : positions )
      {
        if( entry.first == position )
          return entry.second;
      }
    }//end lock on mutex

    // Traced outside the lock, so queries at positions already cached are not held up by it.
    auto traced = std::make_shared<const ceelo::ApertureQuadrature>(
                                                      response->make_quadrature( position ) );

    std::lock_guard<std::mutex> lock( mutex );
    if( far_field )
    {
      // Another thread may have traced the same position meanwhile; keep the first, so every
      //  caller shares one.  (The two are identical - tracing is deterministic.)
      if( !far_field_quadrature )
        far_field_quadrature = traced;
      return far_field_quadrature;
    }//if( far_field )

    for( const auto &entry : positions )
    {
      if( entry.first == position )
        return entry.second;
    }

    if( positions.size() >= sm_max_positions )
      positions.clear();
    positions.emplace_back( position, traced );

    return traced;
  }//quadrature(...)

  /** Positions besides the far field that are kept; a ray set is ~100-300 kB. */
  static const size_t sm_max_positions = 8;

  const std::shared_ptr<const ceelo::DetectorResponse> response;
  const Eigen::Vector3d far_field_position;

  std::mutex mutex;
  std::shared_ptr<const ceelo::ApertureQuadrature> far_field_quadrature;
  std::vector<std::pair<Eigen::Vector3d,std::shared_ptr<const ceelo::ApertureQuadrature>>> positions;
};//struct DetectorPeakResponse::CeeloQueryCache


void DetectorPeakResponse::assignCeeloResponse( shared_ptr<const ceelo::DetectorResponse> response )
{
  assert( !m_ceeloResponse || !m_efficiencyMultiple );

  // Re-attaching the instance already held keeps what was traced for it.
  if( response && (response == m_ceeloResponse) && m_ceeloCache )
    return;

  // The efficiency multiple has one owner: an attached response's scale, else m_efficiencyMultiple.
  if( response )
  {
    // A response is created carrying the multiple of the detector it was made for, so one arriving
    //  with a different scale was made by a producer that was not given this DRF's multiple - or
    //  for another detector, whose scale is the one that goes with it.
    if( m_efficiencyMultiple && (*m_efficiencyMultiple != response->efficiency_scale) )
    {
#if( PERFORM_DEVELOPER_CHECKS )
      log_developer_error( __func__, ("Attaching a CeeLo response with efficiency scale "
                                      + std::to_string(response->efficiency_scale) + " to a DRF whose"
                                      " efficiency multiple is " + std::to_string(*m_efficiencyMultiple)
                                      + "; the response's scale is kept.").c_str() );
#endif
      assert( 0 );
    }
    m_efficiencyMultiple.reset();
  }else if( m_ceeloResponse )
  {
    // Detaching: the scale stays with the detector.
    const double scale = m_ceeloResponse->efficiency_scale;
    assert( (scale > 0.0) && std::isfinite(scale) );
    m_efficiencyMultiple = (scale != 1.0) ? std::optional<double>( scale ) : std::nullopt;
  }//if( response ) / else if( m_ceeloResponse )

  m_ceeloCache = response ? make_shared<CeeloQueryCache>( response ) : nullptr;
  m_ceeloResponse = std::move( response );

  assert( !m_ceeloResponse || !m_efficiencyMultiple );
  assert( !m_efficiencyMultiple || (*m_efficiencyMultiple != 1.0) );
}//assignCeeloResponse(...)


double DetectorPeakResponse::efficiencyMultiple() const
{
  if( m_ceeloResponse )
  {
    assert( !m_efficiencyMultiple );
    return m_ceeloResponse->efficiency_scale;
  }

  assert( !m_efficiencyMultiple || ((*m_efficiencyMultiple > 0.0) && (*m_efficiencyMultiple != 1.0)) );
  return m_efficiencyMultiple.value_or( 1.0 );
}//efficiencyMultiple()


void DetectorPeakResponse::setEfficiencyMultiple( const double multiple )
{
  if( !(multiple > 0.0) || !std::isfinite(multiple) )
    throw std::invalid_argument( "DetectorPeakResponse::setEfficiencyMultiple: the multiple must be"
                                 " finite and greater than zero." );

  if( m_ceeloResponse )
  {
    assert( !m_efficiencyMultiple );
    if( m_ceeloResponse->efficiency_scale != multiple )
    {
      // DetectorResponse is not copyable; copy through its one codec (as CeeLoUtils::withoutGrounding).
      const shared_ptr<ceelo::DetectorResponse> copy
                      = ceelo::DetectorResponse::from_xml_string( m_ceeloResponse->to_xml_string() );
      if( !copy )
        throw runtime_error( "DetectorPeakResponse::setEfficiencyMultiple: could not copy the response." );
      copy->efficiency_scale = multiple;

      // Straight to the members: through assignCeeloResponse the old response's scale would move to
      //  m_efficiencyMultiple and then disagree with the copy's.
      m_ceeloCache = make_shared<CeeloQueryCache>( copy );
      m_ceeloResponse = copy;
    }//if( the scale changes )
  }else
  {
    m_efficiencyMultiple = (multiple != 1.0) ? std::optional<double>( multiple ) : std::nullopt;
  }//if( m_ceeloResponse ) / else

  assert( efficiencyMultiple() == multiple );
  computeHash();
}//setEfficiencyMultiple(...)


DetectorPeakResponse::CeeloQueryCache &DetectorPeakResponse::ceeloCache() const
{
  // A ray set from another response instance would make CeeLo throw "unknown material" at best.
  if( !m_ceeloCache || (m_ceeloCache->response != m_ceeloResponse) )
    throw std::logic_error( "DetectorPeakResponse: query cache does not match the response" );

  return *m_ceeloCache;
}//ceeloCache()


std::shared_ptr<const DetectorPeakResponse::PositionedQuadrature>
   DetectorPeakResponse::apertureQuadrature( const double theta, const double phi,
                                             const double distance ) const
{
  if( !m_ceeloResponse || isFixedGeometry() )
    return nullptr;

  auto answer = std::make_shared<PositionedQuadrature>();
  answer->response = m_ceeloResponse;
  answer->position = CeeLoUtils::sourcePositionFromFace( m_ceeloResponse->descriptor,
                                              theta, phi, distance / PhysicalUnits::cm );
  answer->quadrature = ceeloCache().quadrature( answer->position );

  return answer;
}//DetectorPeakResponse::apertureQuadrature(...)


DetectorPeakResponse::DetectorPeakResponse()
  : m_name( "DetectorPeakResponse" ),
    m_description( "" ),
    m_detectorDiameter( 0.0f ),
    m_resolutionForm( DetectorPeakResponse::kNumResolutionFnctForm ),
    m_efficiencySource( DrfSource::UnknownDrfSource ),
    m_efficiency( std::make_shared<DetectorEfficiencyCurve>() ),
    m_hash( 0 ),
    m_parentHash( 0 ),
    m_flags( 0 ),
    m_lowerEnergy( 0.0 ),
    m_upperEnergy( 0.0 ),
    m_createdUtc( 0 ),
    m_lastUsedUtc( 0 ),
    m_geomType( EffGeometryType::FarFieldIntrinsic ),
    m_detectorSetback( 0.0 ),
    m_absoluteEfficiencyDistance( -1.0 ),
    m_absEffCorrectForAirAtten( true )
{
} //DetectorPeakResponse()

DetectorPeakResponse::DetectorPeakResponse( const std::string &name,
                                            const std::string &descrip )
  : m_user( -1 ),
    m_name( name ),
    m_description( descrip ),
    m_detectorDiameter( 0.0 ),
    m_resolutionForm( DetectorPeakResponse::kNumResolutionFnctForm ),
    m_efficiencySource( DrfSource::UnknownDrfSource ),
    m_efficiency( std::make_shared<DetectorEfficiencyCurve>() ),
    m_hash( 0 ),
    m_parentHash( 0 ),
    m_flags( 0x0 ),
    m_lowerEnergy( 0.0 ),
    m_upperEnergy( 0.0 ),
    m_createdUtc( 0 ),
    m_lastUsedUtc( 0 ),
    m_geomType( EffGeometryType::FarFieldIntrinsic ),
    m_detectorSetback( 0.0 ),
    m_absoluteEfficiencyDistance( -1.0 ),
    m_absEffCorrectForAirAtten( true )
{
}//DetectorPeakResponse( const std::string &name, const std::string &descrip )


DetectorPeakResponse::~DetectorPeakResponse()
{
}//~DetectorPeakResponse()


uint64_t DetectorPeakResponse::hashValue() const
{
  return m_hash;
}

uint64_t DetectorPeakResponse::parentHashValue() const
{
  return m_parentHash;
}


void DetectorPeakResponse::setParentHashValue( const uint64_t val )
{
  m_parentHash = val;
}


uint64_t DetectorPeakResponse::hashValueWithSource( const DrfSource source ) const
{
  return computeHashValue( source );
}


void DetectorPeakResponse::computeHash()
{
  m_hash = computeHashValue( m_efficiencySource );
}//void computeHash()


namespace
{
  /** Feeds a value at float precision (~7 significant digits) - for a number that is computed rather than
   read, whose last bits can depend on the compiler and math library.  (Rounding a double to the nearest
   float is exact IEEE arithmetic, so the same on every platform.) */
  void add_rounded( ceelo::ContentHasher &hasher, const double value )
  {
    hasher.number( static_cast<float>(value) );
  }


  /** Feeds `text` with every number in it rounded by #add_rounded, and everything else as it is.  A number is
   exactly `[+-]digits[.digits][(e|E)[+-]digits]` (or with no digits before the point) not preceded by a word
   character - so the "3" of "U3O8" stays text, and "6061-T6" or "5-10" keep their every character. */
  void add_text_rounding_numbers( ceelo::ContentHasher &hasher, const std::string &text )
  {
    const auto is_digit = []( const char c ){ return std::isdigit( static_cast<unsigned char>(c) ) != 0; };
    const auto is_word_char = []( const char c ){ return std::isalnum( static_cast<unsigned char>(c) ) || (c == '_'); };

    // The end of the number starting at `pos`, or `pos` itself if none does.
    const auto number_end = [&]( size_t pos ) -> size_t {
      const size_t start = pos;
      if( (pos < text.size()) && ((text[pos] == '+') || (text[pos] == '-')) )
        ++pos;
      size_t num_digits = 0;
      while( (pos < text.size()) && is_digit( text[pos] ) )
        ++pos, ++num_digits;
      if( (pos < text.size()) && (text[pos] == '.') )
      {
        ++pos;
        while( (pos < text.size()) && is_digit( text[pos] ) )
          ++pos, ++num_digits;
      }
      if( !num_digits )
        return start;
      if( (pos < text.size()) && ((text[pos] == 'e') || (text[pos] == 'E')) )
      {
        size_t exp_pos = pos + 1;
        if( (exp_pos < text.size()) && ((text[exp_pos] == '+') || (text[exp_pos] == '-')) )
          ++exp_pos;
        if( (exp_pos < text.size()) && is_digit( text[exp_pos] ) )
        {
          pos = exp_pos;
          while( (pos < text.size()) && is_digit( text[pos] ) )
            ++pos;
        }
      }
      // Run into a word or another number ("1.0.14", "6061-T6"): not a number on its own.
      if( (pos < text.size()) && (is_word_char( text[pos] ) || (text[pos] == '.')) )
        return start;
      return pos;
    };//number_end

    size_t text_start = 0, pos = 0;
    while( pos < text.size() )
    {
      const size_t end = ((pos > 0) && (is_word_char( text[pos-1] ) || (text[pos-1] == '.'))) ? pos : number_end( pos );
      double value = 0.0;
      if( (end == pos) || !SpecUtils::parse_double( text.data() + pos, end - pos, value ) || !std::isfinite(value) )
      {
        ++pos;
        continue;
      }

      hasher.text( text.substr( text_start, pos - text_start ) );
      add_rounded( hasher, value );
      text_start = pos = end;
    }//while( pos < text.size() )

    hasher.text( text.substr( text_start ) );
  }//add_text_rounding_numbers(...)


  /** Feeds what identifies an attached CeeLo response.

   A curve-transfer response, made by ceelo::make_transfer_response with no Monte Carlo (as every shipped
   GADRAS detector is given when it is loaded), is computed by a fixed recipe from things the DRF hash
   already covers - its efficiency curve(s) and geometry.  Its tables come out of exp/log and fused
   multiply-adds, whose last bits can differ between compilers and math libraries, so it is identified by
   its recipe instead: the geometry it was traced through and the transfer settings, each number at float
   precision (#add_rounded), since even those include computed values (a crystal radius, a material's mass
   fractions and density) - and by its tables quantized, for the anchor they were made against.

   A response that is data of its own - Monte Carlo generated, grounded on measured points, or given Monte
   Carlo near-field tables - is identified by its whole content (ceelo::DetectorResponse::content_hash): it
   is stored, and its XML reproduces it bit for bit.
   */
  void add_ceelo_response_identity( ceelo::ContentHasher &hasher, const ceelo::DetectorResponse &resp )
  {
    const ceelo::ResponseProvenance &prov = resp.provenance;
    const bool is_recipe_only = (prov.method == ceelo::ProductionMethod::CurveTransfer)
                                && (resp.grounding.empty() || resp.grounding.curve_derived)
                                && resp.near_field.empty() && resp.back_near_field.empty()
                                && (resp.tot_eff.tier != ceelo::TotEffTier::EtaTotTable)
                                && resp.tot_eff.near_field.empty() && resp.tot_eff.back_near_field.empty();
    if( !is_recipe_only )
    {
      hasher.tag( "ResponseContent" );
      hasher.integer( static_cast<int64_t>(resp.content_hash()) );
      return;
    }

    hasher.tag( "CurveTransfer" );
    add_text_rounding_numbers( hasher, resp.descriptor.to_xml_string() );
    hasher.integer( static_cast<int64_t>(prov.profile) );
    hasher.integer( prov.kernel_n_rays );
    hasher.integer( static_cast<int64_t>(resp.tot_eff.tier) );
    for( const double v : { prov.fep_window_keV, prov.valid_e_min_keV, prov.valid_e_max_keV,
                            resp.efficiency_scale, resp.scatter_in_recapture,
                            resp.floors.fep_far, resp.floors.fep_near, resp.floors.tot_far, resp.floors.tot_near } )
      add_rounded( hasher, v );
    add_rounded( hasher, resp.floors.near_regime_a );
    const auto add_transfer_model = [&hasher]( const ceelo::SigmaTransferModel &t ){
      for( const double v : { t.far_onaxis, t.offaxis_mid, t.offaxis_low_e, t.low_e_ref_keV,
                              t.mid_e_ref_keV, t.near_contact, t.near_gate_a, t.offaxis_s2_half } )
        add_rounded( hasher, v );
    };
    hasher.flag( resp.model_transfer.has_value() );
    if( resp.model_transfer )
      add_transfer_model( *resp.model_transfer );

    // What the transfer was anchored on - a typed reference distance, or an imported grid it replaced - is in
    //  neither the DRF nor the settings above, only in the tables it produced.  So those go in too, their logs
    //  quantized to 1e-5 (0.001%): a different anchor moves them far more, a last-bit difference between
    //  platforms cannot (measured: no difference at all with and without fused multiply-adds).
    const auto add_quantized_logs = [&hasher]( const std::vector<double> &ln_values ){
      hasher.integer( static_cast<int64_t>( ln_values.size() ) );
      for( const double v : ln_values )
        hasher.integer( std::isfinite(v) ? static_cast<int64_t>( std::llround( 1.0E5 * v ) )
                                         : std::numeric_limits<int64_t>::min() );
    };
    const auto add_rounded_all = [&hasher]( const std::vector<double> &values ){
      hasher.integer( static_cast<int64_t>( values.size() ) );
      for( const double v : values )
        add_rounded( hasher, v );
    };
    add_rounded_all( resp.eta_fep.energies_keV );
    add_rounded_all( resp.eta_fep.cos_thetas );
    add_rounded_all( resp.eta_fep.phis_deg );
    add_quantized_logs( resp.eta_fep.ln_eta );
    add_rounded_all( resp.tot_eff.b_energies_keV );
    add_quantized_logs( resp.tot_eff.ln_b );
    hasher.flag( !resp.grounding.empty() );
    if( !resp.grounding.empty() )
    {
      add_quantized_logs( resp.grounding.knot_ln_energies );
      add_quantized_logs( resp.grounding.ln_k );
      add_rounded_all( resp.grounding.cov );
      add_rounded( hasher, resp.grounding.line_frac_sigma );
      add_transfer_model( resp.grounding.transfer );
    }
  }//add_ceelo_response_identity(...)
}//namespace


bool DetectorPeakResponse::hasContentNewerThanV1014() const
{
  // Exactly what the v1.0.14 hash did not cover (#legacyHashValue), and v1.0.14 could not store.
  //  (#m_resolutionUncerts is not here: v1.0.14 stored and imported them, without hashing them, so
  //  detectors with them must keep their v1.0.14 hash.)
  const std::shared_ptr<const DetectorEfficiencyUncert> eff_uncert = m_efficiency->uncertainty();
  return (eff_uncert && !eff_uncert->isEmpty())
         || m_totalEfficiency
         || (m_measuredPoints && !m_measuredPoints->empty())
         || m_ceeloResponse
         || m_geometry
         || !m_fixedGeomSetupXml.empty()
         || m_efficiencyMultiple.has_value();
}//bool hasContentNewerThanV1014() const


uint64_t DetectorPeakResponse::computeHashValue( const DrfSource source ) const
{
  // A detector InterSpec v1.0.14 could have stored keeps the hash it gave it; one with anything newer
  //  gets a hash that is the same on every platform (#stableHashValue).
  return hasContentNewerThanV1014() ? stableHashValue( source ) : legacyHashValue( source );
}//uint64_t computeHashValue( const DrfSource source ) const


uint64_t DetectorPeakResponse::legacyHashValue( const DrfSource source ) const
{
  // FROZEN: these values, in this order, through boost::hash_combine, are the identity v1.0.14 gave a
  //  detector, kept in users' databases and parent-hash lineage.  Its dependence on the platform's
  //  std::size_t and the Boost version (>= 1.81 changed the algorithm) is part of what was stored, so it
  //  must not be "fixed" either.  New content belongs in #stableHashValue (and #hasContentNewerThanV1014).
  assert( !hasContentNewerThanV1014() );

  std::size_t seed = 0;

  // Note: the full-energy efficiency lives in #m_efficiency now, but the hash
  //  must combine the same values in the same order as before the fold, so
  //  every existing DRF keeps its hash (and parent-hash lineage).
  const DetectorEfficiencyCurve &eff = *m_efficiency;

  boost::hash_combine( seed, m_name );
  boost::hash_combine( seed, m_description );

  boost::hash_combine( seed, m_detectorDiameter );
  if( m_detectorSetback > 0.0 )
    boost::hash_combine( seed, m_detectorSetback );
  boost::hash_combine( seed, eff.energyUnits() );
  boost::hash_combine( seed, m_resolutionForm );
  for( const float val : m_resolutionCoeffs )
    boost::hash_combine( seed, val );

  boost::hash_combine( seed, source );
  boost::hash_combine( seed, eff.form() );

  for( const EnergyEfficiencyPair &a : eff.energyEfficiencies() )
  {
    boost::hash_combine( seed, a.energy );
    boost::hash_combine( seed, a.efficiency );
  }

  boost::hash_combine( seed, eff.formula() );

  for( const float val : eff.expOfLogPowerSeriesCoeffs() )
    boost::hash_combine( seed, val );

  for( const float val : eff.expOfLogPowerSeriesUncerts() )
    boost::hash_combine( seed, val );

  //For legacy DRFs (pre 1.0.4 / 20190527) that dont have DRF source info,
  //  lower/upper energies, and m_flags, dont change the hash.
  if( m_lowerEnergy != 0.0 || m_upperEnergy != 0.0 )
  {
    boost::hash_combine( seed, m_lowerEnergy );
    boost::hash_combine( seed, m_upperEnergy );
  }
  
  //Dont hash based on m_createdUtc or m_lastUsed

  if( m_geomType != EffGeometryType::FarFieldIntrinsic )
    boost::hash_combine( seed, m_geomType );
  
  switch( m_geomType )
  {
    case EffGeometryType::FarFieldIntrinsic:
      break;
      
    case EffGeometryType::FarFieldAbsolute:
      boost::hash_combine( seed, m_absoluteEfficiencyDistance );
      boost::hash_combine( seed, m_absEffCorrectForAirAtten );
      break;
    
    case EffGeometryType::FixedGeomTotalAct:
    case EffGeometryType::FixedGeomActPerCm2:
    case EffGeometryType::FixedGeomActPerM2:
    case EffGeometryType::FixedGeomActPerGram:
      break;
  }//switch( m_geomType )

  return seed;
}//uint64_t legacyHashValue( const DrfSource source ) const


uint64_t DetectorPeakResponse::stableHashValue( const DrfSource source ) const
{
  // Free of compatibility constraints (only detectors with content newer than v1.0.14 get it): arrays go
  //  in with their length and optional parts with a presence flag.  But only what the detector IS goes
  //  in - a value that means nothing in its state (an absolute-efficiency distance on an intrinsic curve,
  //  the disabled flag without a geometry) is left out, as it need not survive a save, a URL or a copy.
  //  Changing what goes in, or its order, changes every such detector's identity.
  ceelo::ContentHasher hasher;
  hasher.tag( "InterSpec DRF" );

  const DetectorEfficiencyCurve &eff = *m_efficiency;

  hasher.text( m_name );
  hasher.text( m_description );
  hasher.number( m_detectorDiameter );
  add_rounded( hasher, m_detectorSetback );  //a double the database keeps as a float
  hasher.number( eff.energyUnits() );
  hasher.integer( static_cast<int64_t>(m_resolutionForm) );
  hasher.integer( static_cast<int64_t>(m_resolutionCoeffs.size()) );
  for( const float val : m_resolutionCoeffs )
    hasher.number( val );
  // Only as saved: with one uncertainty per coefficient
  const bool have_res_uncerts = (m_resolutionUncerts.size() == m_resolutionCoeffs.size());
  hasher.integer( static_cast<int64_t>( have_res_uncerts ? m_resolutionUncerts.size() : 0 ) );
  for( size_t i = 0; have_res_uncerts && (i < m_resolutionUncerts.size()); ++i )
    hasher.number( m_resolutionUncerts[i] );

  hasher.integer( static_cast<int64_t>(source) );
  hasher.integer( static_cast<int64_t>(eff.form()) );
  hasher.integer( static_cast<int64_t>(eff.energyEfficiencies().size()) );
  for( const EnergyEfficiencyPair &a : eff.energyEfficiencies() )
  {
    hasher.number( a.energy );
    hasher.number( a.efficiency );
  }
  hasher.text( eff.formula() );
  hasher.integer( static_cast<int64_t>(eff.expOfLogPowerSeriesCoeffs().size()) );
  for( const float val : eff.expOfLogPowerSeriesCoeffs() )
    hasher.number( val );
  hasher.integer( static_cast<int64_t>(eff.expOfLogPowerSeriesUncerts().size()) );
  for( const float val : eff.expOfLogPowerSeriesUncerts() )
    hasher.number( val );

  add_rounded( hasher, m_lowerEnergy );
  add_rounded( hasher, m_upperEnergy );
  hasher.integer( static_cast<int64_t>(m_geomType) );
  if( m_geomType == EffGeometryType::FarFieldAbsolute )
  {
    add_rounded( hasher, m_absoluteEfficiencyDistance );  //a double the database keeps as a float
    hasher.flag( m_absEffCorrectForAirAtten );
  }

  const std::shared_ptr<const DetectorEfficiencyUncert> eff_uncert = eff.uncertainty();
  hasher.flag( eff_uncert && !eff_uncert->isEmpty() );
  if( eff_uncert && !eff_uncert->isEmpty() )
    eff_uncert->appendToHash( hasher );

  hasher.flag( !!m_totalEfficiency );
  if( m_totalEfficiency )
    m_totalEfficiency->appendToHash( hasher );

  hasher.flag( m_measuredPoints && !m_measuredPoints->empty() );
  if( m_measuredPoints && !m_measuredPoints->empty() )
    m_measuredPoints->appendToHash( hasher );

  // The response; or, without one, the stated geometry.  An imported grid stays on its imported
  //  geometry, so a geometry the user edited is not covered by the response's identity - but it is what
  //  Monte Carlo runs use (#monteCarloGeometry).
  hasher.flag( !!m_ceeloResponse );
  if( m_ceeloResponse )
    add_ceelo_response_identity( hasher, *m_ceeloResponse );
  const bool hash_geometry = m_geometry && (!m_ceeloResponse || geometryModifiedFromImport());
  hasher.flag( hash_geometry );
  if( hash_geometry )
    add_text_rounding_numbers( hasher, m_geometry->to_xml_string() );
  hasher.flag( geometryDisabled() );

  hasher.text( m_fixedGeomSetupXml );

  // Only when stored here; an attached response's scale is part of its identity above.
  hasher.flag( m_efficiencyMultiple.has_value() );
  if( m_efficiencyMultiple )
    add_rounded( hasher, *m_efficiencyMultiple );

  return hasher.value();
}//uint64_t stableHashValue( const DrfSource source ) const


//isValid(): Tells wether or not this DetectorPeakResponse has been properly
//  defined and can be used
bool DetectorPeakResponse::isValid() const
{
  return m_efficiency && m_efficiency->isValid();
}//bool isValid() const


//hasResolutionInfo(): Tells whether or not this DetectorPeakResponse has
//  (valid) detector resolution information
bool DetectorPeakResponse::hasResolutionInfo() const
{
  switch( m_resolutionForm )
  {
    case kGadrasResolutionFcn:
      return (m_resolutionCoeffs.size() == 3);
    case kSqrtEnergyPlusInverse:
      return (m_resolutionCoeffs.size() == 3);
    case kConstantPlusSqrtEnergy:
      return (m_resolutionCoeffs.size() == 2);
    case kSqrtPolynomial:
      return (m_resolutionCoeffs.size() > 1);
    case kNumResolutionFnctForm:
      return false;
  }//switch( m_resolutionForm )
  
  return false;
}//bool hasResolutionInfo() const


//reset(): clears all data, and causes isValid() to return false
void DetectorPeakResponse::reset()
{
  m_name.clear();
  m_description.clear();
  m_detectorDiameter = 0.0;
  m_detectorSetback = 0.0;
  m_resolutionForm = kNumResolutionFnctForm;
  m_resolutionCoeffs.clear();
  m_efficiency = std::make_shared<DetectorEfficiencyCurve>();
  m_hash = m_parentHash = 0;
  m_flags = 0;
  m_lowerEnergy = m_upperEnergy = 0.0;
  m_efficiencySource = DrfSource::UnknownDrfSource;
  m_createdUtc = m_lastUsedUtc = 0;
  m_geomType = EffGeometryType::FarFieldIntrinsic;
  m_totalEfficiency.reset();
  assignCeeloResponse( nullptr );
  m_efficiencyMultiple.reset();  //after detaching, which would have kept the response's scale
  m_geometry.reset();
  m_geometryDisabled = false;
  m_measuredPoints.reset();
  m_appearance.reset();
  m_pileupResolvingTime.reset();
}//void reset()


bool DetectorPeakResponse::operator==( const DetectorPeakResponse &rhs ) const
{
  if( isValid() != rhs.isValid() )
    return false;
  return (m_name==rhs.m_name
          && m_description==rhs.m_description
          && fabs(m_detectorDiameter-rhs.m_detectorDiameter)<0.000001
          && fabs(m_detectorSetback-rhs.m_detectorSetback)<0.000001
          && m_resolutionForm==rhs.m_resolutionForm
          && m_resolutionCoeffs==rhs.m_resolutionCoeffs
          && (*m_efficiency == *rhs.m_efficiency)
          && m_hash==rhs.m_hash
          && m_parentHash==rhs.m_parentHash
          && m_lowerEnergy==rhs.m_lowerEnergy
          && m_upperEnergy==rhs.m_upperEnergy
          //m_createdUtc
          //m_lastUsedUtc
          && m_geomType==rhs.m_geomType
          && (efficiencyMultiple() == rhs.efficiencyMultiple())
          && ((!m_peakFitDetPrefs && !rhs.m_peakFitDetPrefs)
              || (m_peakFitDetPrefs && rhs.m_peakFitDetPrefs
                  && (*m_peakFitDetPrefs == *rhs.m_peakFitDetPrefs)))
          && ((!m_appearance && !rhs.m_appearance)
              || (m_appearance && rhs.m_appearance && (*m_appearance == *rhs.m_appearance)))
          && (m_pileupResolvingTime == rhs.m_pileupResolvingTime)
          && ((!m_totalEfficiency && !rhs.m_totalEfficiency)
              || (m_totalEfficiency && rhs.m_totalEfficiency
                  && (*m_totalEfficiency == *rhs.m_totalEfficiency)))
          && ((!m_measuredPoints && !rhs.m_measuredPoints)
              || (m_measuredPoints && rhs.m_measuredPoints
                  && (*m_measuredPoints == *rhs.m_measuredPoints)))
          && ((m_ceeloResponse == rhs.m_ceeloResponse)   //same instance (or both none): no need to hash
              || (m_ceeloResponse && rhs.m_ceeloResponse
                  && (m_ceeloResponse->content_hash() == rhs.m_ceeloResponse->content_hash())))
          // `storedGeometry()`, not `m_geometry`: a response carries its own descriptor, which is
          //  what it prefers, and a DRF assembled in memory need not have it copied into
          //  `m_geometry` as well.  Comparing the raw member reports every round-tripped MC-backed
          //  detector as changed.  (Not `geometry()`, which hides a disabled one.)
          && ((!storedGeometry() && !rhs.storedGeometry())
              || (storedGeometry() && rhs.storedGeometry()
                  && (storedGeometry()->to_xml_string() == rhs.storedGeometry()->to_xml_string())))
          && (geometryDisabled() == rhs.geometryDisabled())
          && (geometryModifiedFromImport() == rhs.geometryModifiedFromImport())
          && (!geometryModifiedFromImport()
              || (m_geometry->to_xml_string() == rhs.m_geometry->to_xml_string()))
          );
}//operator==


shared_ptr<const PeakFitDetPrefs> DetectorPeakResponse::peakFitDetPrefs() const
{
  return m_peakFitDetPrefs;
}//peakFitDetPrefs()


void DetectorPeakResponse::setPeakFitDetPrefs( shared_ptr<const PeakFitDetPrefs> prefs )
{
#if( ALLOW_USE_LEGACY_ROI_CONTINUUM_RULES )
  // The legacy ROI rules are the user's choice, not a property of the detector, so a DRF never
  //  carries them (a spectrum takes them from the user preference when it takes the DRF's prefs).
  if( prefs && prefs->m_legacy_roi_rules )
  {
    const shared_ptr<PeakFitDetPrefs> without_legacy = make_shared<PeakFitDetPrefs>( *prefs );
    without_legacy->m_legacy_roi_rules = false;
    prefs = without_legacy;
  }
#endif

  m_peakFitDetPrefs = prefs;
}//setPeakFitDetPrefs(...)


shared_ptr<const DrfAppearance> DetectorPeakResponse::appearance() const
{
  return m_appearance;
}//appearance()


void DetectorPeakResponse::setAppearance( shared_ptr<const DrfAppearance> appearance )
{
  if( appearance && appearance->empty() )
    appearance.reset();
  m_appearance = appearance;
}//setAppearance(...)


bool DetectorPeakResponse::PileupResolvingTime::operator==( const PileupResolvingTime &rhs ) const
{
  return (value == rhs.value) && (uncert == rhs.uncert) && (fromSumPeaks == rhs.fromSumPeaks)
         && (fitValue == rhs.fitValue) && (fitUncert == rhs.fitUncert);
}


const std::optional<DetectorPeakResponse::PileupResolvingTime> &DetectorPeakResponse::pileupResolvingTime() const
{
  return m_pileupResolvingTime;
}//pileupResolvingTime()


void DetectorPeakResponse::setPileupResolvingTime( const std::optional<PileupResolvingTime> &tau )
{
  if( tau && (!(tau->value > 0.0) || !std::isfinite(tau->value)
              || !(tau->uncert >= 0.0) || !std::isfinite(tau->uncert)
              || !(tau->fitValue >= 0.0) || !std::isfinite(tau->fitValue)
              || !(tau->fitUncert >= 0.0) || !std::isfinite(tau->fitUncert)) )
    throw runtime_error( "DetectorPeakResponse::setPileupResolvingTime: invalid resolving time" );

  m_pileupResolvingTime = tau;
}//setPileupResolvingTime(...)


shared_ptr<const DetectorEfficiencyUncert> DetectorPeakResponse::efficiencyUncert() const
{
  return m_efficiency ? m_efficiency->uncertainty() : nullptr;
}//efficiencyUncert()


void DetectorPeakResponse::setEfficiencyUncert( shared_ptr<const DetectorEfficiencyUncert> uncert )
{
  if( uncert && uncert->isEmpty() )
    uncert.reset();

  // Copy-on-write: build a fresh curve carrying the new uncertainty.
  shared_ptr<DetectorEfficiencyCurve> curve = m_efficiency
                ? make_shared<DetectorEfficiencyCurve>( *m_efficiency )
                : make_shared<DetectorEfficiencyCurve>();
  curve->setUncertainty( uncert );
  m_efficiency = curve;
  computeHash();
}//setEfficiencyUncert(...)


vector<double> DetectorPeakResponse::efficiencyFracCovariance( const vector<double> &energies,
                                                               vector<double> *model_part ) const
{
  if( m_ceeloResponse )
  {
    // The far-field on-axis query intrinsicEfficiencyEval takes its sigma from.
    const Eigen::Vector3d pos = CeeLoUtils::farFieldSourcePosition( m_ceeloResponse->descriptor );
    return m_ceeloResponse->frac_covariance( energies, pos, *ceeloCache().quadrature( pos ),
                                             model_part );
  }

  // The curve picks between the coefficient covariance and the node covariance per its
  //  representation - see DetectorEfficiencyCurve::fracCovariance.  All of it is data-derived, so
  //  the model part is all zeros - but it must still be SIZED, or a caller reusing a vector across
  //  calls is left holding the previous answer.
  const vector<double> cov = m_efficiency ? m_efficiency->fracCovariance( energies )
                                          : vector<double>{};
  if( model_part )
    model_part->assign( cov.size(), 0.0 );
  return cov;
}//efficiencyFracCovariance(...)


vector<double> DetectorPeakResponse::efficiencyFracCovariance( const vector<double> &energies,
                                                               const double theta,
                                                               const double phi,
                                                               const double distance,
                                                               vector<double> *model_part ) const
{
  // A fixed-geometry DRF has no query geometry to speak of, and #fepEfficiencyEval short-circuits
  //  to the intrinsic (far-field) evaluation for one; the covariance must follow it there, or the
  //  two would disagree for a fixed-geometry DRF that also carries a response.
  if( m_ceeloResponse && !isFixedGeometry() )
  {
    // `distance` is from the detector face - InterSpec's one convention - so the query position is
    //  formed exactly as fepEfficiencyEval forms it.
    const Eigen::Vector3d pos = CeeLoUtils::sourcePositionFromFace( m_ceeloResponse->descriptor,
                                                    theta, phi, distance / PhysicalUnits::cm );
    return m_ceeloResponse->frac_covariance( energies, pos, *ceeloCache().quadrature( pos ),
                                             model_part );
  }

  // The legacy curve path ignores the geometry (coefficient and node covariance alike).
  return efficiencyFracCovariance( energies, model_part );
}//efficiencyFracCovariance(...)


bool DetectorPeakResponse::hasTotalEfficiency() const
{
  return !!m_totalEfficiency;
}//hasTotalEfficiency()


bool DetectorPeakResponse::hasAnyTotalEfficiencyInfo() const
{
  if( m_totalEfficiency )
    return true;

  // Most CeeLo responses carry a total-efficiency payload, but not all do: an
  //  FEP-only characterization, or a curve transfer whose source DRF had no
  //  total curve, leaves the tier at `NotCharacterized`, where eps_total
  //  refuses (0, flagged NeedsMc) rather than returning a number.  Answering
  //  "yes" for those let cascade summing run off an uncharacterized total.
  return ( m_ceeloResponse && m_ceeloResponse->tot_eff.characterized() );
}//hasAnyTotalEfficiencyInfo()


const string &DetectorPeakResponse::fixedGeometrySetupXml() const
{
  return m_fixedGeomSetupXml;
}


void DetectorPeakResponse::setFixedGeometrySetupXml( const std::string &xml )
{
  m_fixedGeomSetupXml = xml;
  computeHash();
}


shared_ptr<const DetectorEfficiencyCurve> DetectorPeakResponse::totalEfficiencyCurve() const
{
  return m_totalEfficiency;
}//totalEfficiencyCurve()


void DetectorPeakResponse::setTotalEfficiencyCurve( shared_ptr<const DetectorEfficiencyCurve> curve )
{
  if( curve && !curve->isValid() )
    throw runtime_error( "DetectorPeakResponse::setTotalEfficiencyCurve: invalid curve" );

  m_totalEfficiency = curve;
  computeHash();
}//setTotalEfficiencyCurve(...)


float DetectorPeakResponse::totalIntrinsicEfficiency( const float energy ) const
{
  if( !m_totalEfficiency )
    throw runtime_error( "DetectorPeakResponse::totalIntrinsicEfficiency:"
                         " no total efficiency defined" );

  // The curve is the one element's; see #efficiencyMultiple.
  return static_cast<float>( efficiencyMultiple() * m_totalEfficiency->efficiency( energy ) );
}//totalIntrinsicEfficiency(...)


double DetectorPeakResponse::curveTotalToPeak( const float energy ) const
{
  if( !m_totalEfficiency || !isValid() )
    return 0.0;

  // A curve that gives no positive total here says nothing about the total - the same rule the
  //  volumetric partner legs apply to their tables of these two curves (build_cascade_fields).
  const double fep = farFieldIntrinsicEfficiency( energy );
  const double total = totalIntrinsicEfficiency( energy );
  if( !(fep > 0.0) || !(total > 0.0) || !std::isfinite(fep) || !std::isfinite(total) )
    return 0.0;

  return std::max( 1.0, total / fep );
}//curveTotalToPeak(...)


double DetectorPeakResponse::totalEfficiency( const float energy, const double dist ) const
{
  // Mirrors #efficiency: dispatches to an attached response.  The predicate is widened from
  //  `m_totalEfficiency` to #hasAnyTotalEfficiencyInfo so a response-backed DRF stops throwing,
  //  but a DRF with NO total-efficiency information still does - #totalEfficiencyEval's
  //  {0,0,NeedsMc} would turn a cascade-summing correction the caller asked for into a silent
  //  no-op, which is the failure this throw was protecting against.
  if( !hasAnyTotalEfficiencyInfo() )
    throw runtime_error( "DetectorPeakResponse::totalEfficiency:"
                         " no total efficiency defined" );

  return totalEfficiencyEval( energy, 0.0, 0.0, dist ).value;
}//totalEfficiency(...)


float DetectorPeakResponse::totalIntrinsicEfficiencyAny( const float energy ) const
{
  if( m_totalEfficiency )
    return totalIntrinsicEfficiency( energy );

  if( m_ceeloResponse && m_ceeloResponse->tot_eff.characterized() )
  {
    // Back the intrinsic total out of a far-field absolute evaluation, where
    //  eps_total ~= (solid angle) x (intrinsic total).
    // The SAME far-field distance #intrinsicEfficiencyEval uses for the FEP - through the one
    //  shared definition, so the two cannot drift apart.  20a is not converged for the total,
    //  whose effective interaction depth is the whole crystal rather than the first attenuation
    //  length: it reads ~4.7% low at 662 keV and ~5.7% at 2.6 MeV, and that error would ride into
    //  both the peak-to-total the General tab prints and the cascade-summing correction.
    const double d_cm = CeeLoUtils::farFieldDistanceCm( m_ceeloResponse->descriptor );
    const Eigen::Vector3d pos = CeeLoUtils::sourcePositionFromFace( m_ceeloResponse->descriptor,
                                                                    0.0, 0.0, d_cm );
    const ceelo::EffResult tot = m_ceeloResponse->eps_total_at( energy, pos,
                                                                *ceeloCache().quadrature( pos ) );
    const double omega = fractionalSolidAngle( m_detectorDiameter,
                                d_cm*PhysicalUnits::cm + m_detectorSetback );
    return (omega > 0.0) ? static_cast<float>( tot.value / omega ) : 0.0f;
  }//if( m_ceeloResponse )

  return 0.0f;
}//totalIntrinsicEfficiencyAny(...)


shared_ptr<const ceelo::DetectorResponse> DetectorPeakResponse::ceeloResponse() const
{
  return m_ceeloResponse;
}//ceeloResponse()


void DetectorPeakResponse::setCeeloResponse( shared_ptr<const ceelo::DetectorResponse> response )
{
  // Detaching a response: keep the geometry it was ray-traced for, unless one was stated
  //  separately.  Otherwise the detector forgets what it physically is (a Detector.dat's shape, an
  //  ANGLE model, the Create-DRF geometry) the moment it is put back on the flat-disk model, and no
  //  response can ever be attached to it again.
  //
  //  Not for a fixed-geometry DRF: nothing will ever ray-trace it (see MakeFixedGeomResponse, which
  //  detaches as part of the conversion), so the descriptor would be dead weight that changes the
  //  converted detector's identity.
  if( !response && m_ceeloResponse && !m_geometry && !isFixedGeometry() )
    m_geometry = make_shared<const ceelo::GeometryDescriptor>( m_ceeloResponse->descriptor );

  assignCeeloResponse( response );
  computeHash();
}//setCeeloResponse(...)


shared_ptr<const ceelo::GeometryDescriptor> DetectorPeakResponse::geometry() const
{
  return geometryDisabled() ? nullptr : storedGeometry();
}//geometry()


shared_ptr<const ceelo::GeometryDescriptor> DetectorPeakResponse::storedGeometry() const
{
  // A generated response was ray-traced for a specific geometry; that one wins.  Aliasing
  //  shared_ptr, so the returned descriptor lives as long as the response holding it.
  if( m_ceeloResponse )
    return shared_ptr<const ceelo::GeometryDescriptor>( m_ceeloResponse,
                                                        &m_ceeloResponse->descriptor );
  return m_geometry;
}//storedGeometry()


void DetectorPeakResponse::setGeometry( shared_ptr<const ceelo::GeometryDescriptor> geometry )
{
  m_geometry = std::move( geometry );
  computeHash();
}//setGeometry(...)


bool DetectorPeakResponse::hasImportedGrid() const
{
  return DetEffG2kPar::isGridResponse( m_ceeloResponse );
}//hasImportedGrid()


shared_ptr<const ceelo::GeometryDescriptor> DetectorPeakResponse::monteCarloGeometry() const
{
  if( m_geometry && hasImportedGrid() )
    return m_geometry;
  return storedGeometry();
}//monteCarloGeometry()


bool DetectorPeakResponse::geometryModifiedFromImport() const
{
  return m_geometry && hasImportedGrid()
         && (m_geometry->to_xml_string() != m_ceeloResponse->descriptor.to_xml_string());
}//geometryModifiedFromImport()


bool DetectorPeakResponse::geometryDisabled() const
{
  // Only a stated geometry can be switched off, and an attached response IS the geometry modeled.
  return (m_geometryDisabled && m_geometry && !m_ceeloResponse);
}//geometryDisabled()


void DetectorPeakResponse::setGeometryDisabled( const bool disabled )
{
  m_geometryDisabled = disabled;
  computeHash();
}//setGeometryDisabled(...)


shared_ptr<const MeasuredDrfPoints> DetectorPeakResponse::measuredPoints() const
{
  return m_measuredPoints;
}//measuredPoints()


void DetectorPeakResponse::setMeasuredPoints( shared_ptr<const MeasuredDrfPoints> points )
{
  if( points && points->empty() )
    points.reset();
  m_measuredPoints = points;
  computeHash();
}//setMeasuredPoints(...)


const char *DetectorPeakResponse::effFlagName( const EffFlag flag )
{
  switch( flag )
  {
    case EffFlag::Ok:                    return "ok";
    case EffFlag::GroundingExtrapolated: return "grounding extrapolated";
    case EffFlag::OutOfRangeClamped:     return "out-of-range clamped";
    case EffFlag::NearFieldUnmodeled:    return "near-field unmodeled";
    case EffFlag::Shadowed:              return "collimator shadowed";
    case EffFlag::NeedsMc:               return "needs bespoke MC";
  }//switch( flag )

  assert( 0 );
  return "unknown";
}//effFlagName(...)


const char *DetectorPeakResponse::effFlagDescription( const EffFlag flag )
{
  switch( flag )
  {
    case EffFlag::Ok:
      return "ok";

    // Inside the energy range the response models, but past the energies the measured points
    //  constrain k(E) over: the modeled shape, with k held at its nearest knot.
    case EffFlag::GroundingExtrapolated: return "past measured energies";

    // The query fell outside the energy (or angle) range the response actually models - past its
    //  validated energy range, or past the tabulated eta nodes.  The value is the nearest modeled
    //  one held constant, not a computed one.
    case EffFlag::OutOfRangeClamped:  return "extrapolated";

    case EffFlag::NearFieldUnmodeled: return "no near-field model";
    case EffFlag::Shadowed:           return "collimator shadowed";
    case EffFlag::NeedsMc:            return "unreliable - needs MC";
  }//switch( flag )

  assert( 0 );
  return "unknown";
}//effFlagDescription(...)


DetectorPeakResponse::EffFlag DetectorPeakResponse::effFlagFromCeelo( const ceelo::ResponseFlag flag )
{
  switch( flag )
  {
    case ceelo::ResponseFlag::Ok:                    return DetectorPeakResponse::EffFlag::Ok;
    case ceelo::ResponseFlag::GroundingExtrapolated: return DetectorPeakResponse::EffFlag::GroundingExtrapolated;
    case ceelo::ResponseFlag::OutOfRangeClamped:     return DetectorPeakResponse::EffFlag::OutOfRangeClamped;
    case ceelo::ResponseFlag::NearFieldUnmodeled:    return DetectorPeakResponse::EffFlag::NearFieldUnmodeled;
    case ceelo::ResponseFlag::Shadowed:              return DetectorPeakResponse::EffFlag::Shadowed;
    case ceelo::ResponseFlag::NeedsMc:               return DetectorPeakResponse::EffFlag::NeedsMc;
  }//switch( flag )

  assert( 0 );
  return DetectorPeakResponse::EffFlag::NeedsMc;
}//effFlagFromCeelo(...)


namespace
{
  /** Maps the CeeLo provenance flag to the DetectorPeakResponse one. */
  DetectorPeakResponse::EffFlag to_eff_flag( const ceelo::ResponseFlag flag )
  {
    return DetectorPeakResponse::effFlagFromCeelo( flag );
  }//to_eff_flag(...)
}//namespace


DetectorPeakResponse::EffEval DetectorPeakResponse::intrinsicEfficiencyEval( const float energy ) const
{
  EffEval answer;

  if( m_ceeloResponse )
  {
    // Intrinsic = absolute / geometric solid angle, in the true far field of the
    //  parameterized response (the near-field effects - where in the crystal gammas interact,
    //  side entry - all vanish there, so the setback drops out).  Two DIFFERENT radii, deliberately:
    //   - the far-field DISTANCE is set by `transverse_half_extent()`, which is about the
    //     whole object (crystal + dead layer + endcaps + any collimator) - that is the
    //     scale the inverse-square limit has to clear;
    //   - the SOLID ANGLE is the ACTIVE crystal face's (CeeLoUtils::activeFaceRadius: less the
    //     side dead layer; the equal-area circle for a box), so "intrinsic" is per photon
    //     arriving at the detector face over the active crystal - the disk
    //     CeeLoUtils::setLegacyEfficiencyFromResponse and Make Detector Response record as
    //     #m_detectorDiameter, which #efficiency multiplies back in.
    const Eigen::Vector3d pos = CeeLoUtils::farFieldSourcePosition( m_ceeloResponse->descriptor );
    const ceelo::EffResult res = m_ceeloResponse->eps_fep_at( energy, pos,
                                                              *ceeloCache().quadrature( pos ) );
    const double omega = CeeLoUtils::farFieldActiveFaceSolidAngle( m_ceeloResponse->descriptor );

    answer.value = (omega > 0.0) ? (res.value / omega) : 0.0;
    answer.sigma = (omega > 0.0) ? (res.sigma / omega) : 0.0;
    answer.sigmaModel = (omega > 0.0) ? (res.sigma_model / omega) : 0.0;
    answer.flag = to_eff_flag( res.flag );
    return answer;
  }//if( m_ceeloResponse )

  answer.value = farFieldIntrinsicEfficiency( energy );

  if( m_efficiency )
  {
    const vector<double> sig = m_efficiency->fracUncertainties( { static_cast<double>(energy) } );
    if( sig.size() == 1 )
      answer.sigma = answer.value * sig[0];
  }

  if( ((m_lowerEnergy != 0.0) || (m_upperEnergy != 0.0))
      && ((energy < m_lowerEnergy) || (energy > m_upperEnergy)) )
    answer.flag = EffFlag::OutOfRangeClamped;

  return answer;
}//intrinsicEfficiencyEval(...)


DetectorPeakResponse::EffEval DetectorPeakResponse::efficiencyEval( const float energy,
                                                                    const double distance ) const
{
  return fepEfficiencyEval( energy, 0.0, 0.0, distance );
}//efficiencyEval(...)


DetectorPeakResponse::EffEval DetectorPeakResponse::fepEfficiencyEval( const float energy,
                                                        const double theta,
                                                        const double phi,
                                                        const double distance ) const
{
  return fepEfficiencyEval( energy, theta, phi, distance, nullptr );
}//fepEfficiencyEval(...)


DetectorPeakResponse::EffEval DetectorPeakResponse::fepEfficiencyEval( const float energy,
                              const double theta,
                              const double phi,
                              const double distance,
                              const std::shared_ptr<const PositionedQuadrature> &quadrature ) const
{
  EffEval answer;

  if( isFixedGeometry() )
    return intrinsicEfficiencyEval( energy );  //distance/angles are meaningless

  if( m_ceeloResponse )
  {
    // `distance` is from the detector face - InterSpec's one convention - so the query position is
    //  formed here (CeeLoUtils::sourcePositionFromFace), never through the descriptor's own
    //  reference point.
    const Eigen::Vector3d pos = CeeLoUtils::sourcePositionFromFace( m_ceeloResponse->descriptor,
                                                    theta, phi, distance / PhysicalUnits::cm );

#if( PERFORM_DEVELOPER_CHECKS )
    if( quadrature && ((quadrature->position - pos).norm() > 1.0E-6) )
    {
      log_developer_error( __func__, "A reused aperture quadrature was traced at a different"
                                     " source position than the one being queried." );
      assert( 0 );
    }
#endif

    // A ray set from a different response instance (another DRF's, or this one's before its
    //  response changed) points at that instance's materials; never evaluate this response on it.
    const bool use_given = (quadrature && (quadrature->response == m_ceeloResponse));
#if( PERFORM_DEVELOPER_CHECKS )
    if( quadrature && !use_given )
      log_developer_error( __func__, "Was handed an aperture quadrature traced for a different"
                                     " response; ignoring it." );
#endif

    // The quadrature is most of the cost of the query and depends only on the position: reuse the
    //  one the caller holds (see #apertureQuadrature), else the one traced here last time.
    const ceelo::EffResult res = use_given
                                   ? m_ceeloResponse->eps_fep_at( energy, pos, *quadrature->quadrature )
                                   : m_ceeloResponse->eps_fep_at( energy, pos,
                                                                  *ceeloCache().quadrature( pos ) );
    answer.value = res.value;
    answer.sigma = res.sigma;
    answer.sigmaModel = res.sigma_model;
    answer.flag = to_eff_flag( res.flag );
    return answer;
  }//if( m_ceeloResponse )

  // Legacy path: theta-blind on-axis evaluation.
  const EffEval intrinsic = intrinsicEfficiencyEval( energy );
  const double fracSolidAngle = fractionalSolidAngle( m_detectorDiameter,
                                                      distance + m_detectorSetback );
  answer.value = fracSolidAngle * intrinsic.value;
  answer.sigma = fracSolidAngle * intrinsic.sigma;
  answer.sigmaModel = fracSolidAngle * intrinsic.sigmaModel;
  answer.flag = intrinsic.flag;

  // The legacy curve cannot model an off-axis response; flag meaningful
  //  off-axis queries so callers can offer an MC characterization.
  if( fabs(theta) > 0.087 )  //~5 degrees
    answer.flag = EffFlag::NeedsMc;

  return answer;
}//fepEfficiencyEval(...)


DetectorPeakResponse::EffEval DetectorPeakResponse::totalEfficiencyEval( const float energy,
                                                        const double theta,
                                                        const double phi,
                                                        const double distance ) const
{
  EffEval answer;

  if( m_ceeloResponse && m_ceeloResponse->tot_eff.characterized() )
  {
    const Eigen::Vector3d pos = CeeLoUtils::sourcePositionFromFace( m_ceeloResponse->descriptor,
                                                    theta, phi, distance / PhysicalUnits::cm );
    const ceelo::EffResult res = m_ceeloResponse->eps_total_at( energy, pos,
                                                                *ceeloCache().quadrature( pos ) );
    answer.value = res.value;
    answer.sigma = res.sigma;
    answer.sigmaModel = res.sigma_model;
    answer.flag = to_eff_flag( res.flag );
    return answer;
  }//if( m_ceeloResponse )

  if( !m_totalEfficiency )
  {
    answer.flag = EffFlag::NeedsMc;
    return answer;
  }

  // An FEP-only response has no total to give (`eps_total` would refuse with 0/NeedsMc), but the
  //  DRF's own curves do have a peak-to-total: put it on the response's full-energy efficiency at
  //  this position, so the total is modeled with the same geometry as the full-energy efficiency -
  //  the flat disk is wrong near the detector, and meaningless beside or behind it.  (A fixed
  //  geometry's curves are the answer for its one setup, response or not.)
  if( m_ceeloResponse && !isFixedGeometry() )
  {
    const double ratio = curveTotalToPeak( energy );
    const EffEval fep = fepEfficiencyEval( energy, theta, phi, distance );
    answer.value = ratio * fep.value;
    answer.sigma = ratio * fep.sigma;
    answer.sigmaModel = ratio * fep.sigmaModel;
    answer.flag = (ratio > 0.0) ? fep.flag : EffFlag::NeedsMc;
    return answer;
  }//if( an FEP-only response )

  // Inlined rather than calling #totalEfficiency, which now delegates back here.
  answer.value = isFixedGeometry()
                   ? totalIntrinsicEfficiency( energy )
                   : fractionalSolidAngle( m_detectorDiameter, distance + m_detectorSetback )
                       * totalIntrinsicEfficiency( energy );
  if( fabs(theta) > 0.087 )
    answer.flag = EffFlag::NeedsMc;

  return answer;
}//totalEfficiencyEval(...)


string DetectorPeakResponse::drfExtraToXmlString() const
{
  const shared_ptr<const DetectorEfficiencyUncert> eff_uncert = efficiencyUncert();
  const bool have_uncert = (eff_uncert && !eff_uncert->isEmpty());
  const bool have_points = (m_measuredPoints && !m_measuredPoints->empty());
  if( !have_uncert && !m_totalEfficiency && !have_points && !m_ceeloResponse
      && !m_geometry && m_fixedGeomSetupXml.empty() && !m_peakFitDetPrefs && !m_appearance
      && !m_efficiencyMultiple && !m_pileupResolvingTime )
    return "";

  rapidxml::xml_document<char> doc;
  rapidxml::xml_node<char> *base_node = doc.allocate_node( rapidxml::node_element, "DrfExtra" );
  doc.append_node( base_node );

  if( have_uncert )
    eff_uncert->toXml( base_node, &doc );

  if( m_totalEfficiency )
    m_totalEfficiency->toXml( base_node, &doc, "TotalEfficiency" );

  if( have_points )
    m_measuredPoints->toXml( base_node, &doc );

  if( m_ceeloResponse )
    append_ceelo_response_node( base_node, &doc, *m_ceeloResponse );

  // The DB has no column for it; only when no response carries it (see #efficiencyMultiple).
  if( m_efficiencyMultiple )
  {
    assert( !m_ceeloResponse );
    char buffer[32];
    snprintf( buffer, sizeof(buffer), "%.17g", *m_efficiencyMultiple );
    base_node->append_node( doc.allocate_node( rapidxml::node_element, "EfficiencyMultiple",
                                               doc.allocate_string( buffer ) ) );
  }

  // Written alongside a response as well: a response carries its own descriptor, but detaching one
  //  (Modify Detector Response -> Flat Disk) must not lose the geometry - without this the DRF comes
  //  back with m_geometry null and can never have a response attached again.
  if( m_geometry )
    append_ceelo_geometry_node( base_node, &doc, *m_geometry );

  // Only while in effect, so every other blob is byte-for-byte what it always was; older readers
  //  look nodes up by name, and skip it.
  if( geometryDisabled() )
    base_node->append_node( doc.allocate_node( rapidxml::node_element, "GeometryDisabled", "1" ) );

  if( !m_fixedGeomSetupXml.empty() )
  {
    const char *val = doc.allocate_string( m_fixedGeomSetupXml.c_str(),
                                           m_fixedGeomSetupXml.size() + 1 );
    rapidxml::xml_node<char> *setup = doc.allocate_node( rapidxml::node_element,
                                          "FixedGeomSourceSetup", val,
                                          20, m_fixedGeomSetupXml.size() );
    base_node->append_node( setup );
  }

  // The DB has no other column for these, so without this a DRF read back from the DB (history,
  //  uploaded, or the users default DRF) would lose them - e.g., a GADRAS detector's peak shape.
  if( m_peakFitDetPrefs )
    m_peakFitDetPrefs->toXml( base_node, &doc );

  if( m_appearance )
    m_appearance->toXml( base_node, &doc );

  if( m_pileupResolvingTime )
    append_pileup_node( base_node, &doc, *m_pileupResolvingTime );

  string answer;
  rapidxml::print( std::back_inserter(answer), doc, rapidxml::print_no_indenting );

  return answer;
}//drfExtraToXmlString()


void DetectorPeakResponse::setDrfExtraFromXmlString( const std::string &xml )
{
  // Clear any existing full-energy uncertainty (copy-on-write), total eff,
  //  raw measured points, and MC-parameterized response.
  if( m_efficiency && m_efficiency->uncertainty() )
  {
    shared_ptr<DetectorEfficiencyCurve> curve = make_shared<DetectorEfficiencyCurve>( *m_efficiency );
    curve->setUncertainty( nullptr );
    m_efficiency = curve;
  }
  m_totalEfficiency.reset();
  m_measuredPoints.reset();
  assignCeeloResponse( nullptr );
  m_efficiencyMultiple.reset();  //after detaching, which would have kept the old response's scale
  m_geometry.reset();
  m_geometryDisabled = false;
  m_fixedGeomSetupXml.clear();
  m_peakFitDetPrefs.reset();
  m_appearance.reset();
  m_pileupResolvingTime.reset();

  // Cleared above, before this early-out: an extras column that no longer carries a geometry (or
  //  a response) must not leave the previous one in place - `persist()` calls this on every read
  //  of an object that may already hold one.
  if( xml.empty() )
    return;

  // Be tolerant of garbage - a corrupt extras column shouldnt prevent loading
  //  the DRF itself.
  try
  {
    vector<char> xml_buf( xml.begin(), xml.end() );
    xml_buf.push_back( '\0' );

    rapidxml::xml_document<char> doc;
    doc.parse<rapidxml::parse_trim_whitespace>( xml_buf.data() );

    const rapidxml::xml_node<char> *base_node = doc.first_node( "DrfExtra" );
    if( !base_node )
      return;

    const rapidxml::xml_node<char> *uncert_node = base_node->first_node( "EfficiencyUncert" );
    if( uncert_node )
    {
      auto uncert = make_shared<DetectorEfficiencyUncert>();
      uncert->fromXml( uncert_node );
      if( !uncert->isEmpty() )
      {
        shared_ptr<DetectorEfficiencyCurve> curve = m_efficiency
                    ? make_shared<DetectorEfficiencyCurve>( *m_efficiency )
                    : make_shared<DetectorEfficiencyCurve>();
        curve->setUncertainty( uncert );
        m_efficiency = curve;
      }
    }//if( uncert_node )

    const rapidxml::xml_node<char> *total_node = base_node->first_node( "TotalEfficiency" );
    if( total_node )
    {
      auto curve = make_shared<DetectorEfficiencyCurve>();
      curve->fromXml( total_node );
      if( curve->isValid() )
        m_totalEfficiency = curve;
    }

    const rapidxml::xml_node<char> *points_node = base_node->first_node( "MeasuredEffPoints" );
    if( points_node )
    {
      auto points = make_shared<MeasuredDrfPoints>();
      points->fromXml( points_node );
      if( !points->empty() )
        m_measuredPoints = points;
    }

    const rapidxml::xml_node<char> *ceelo_node = base_node->first_node( "CeeLoResponse" );
    if( ceelo_node )
      assignCeeloResponse( parse_ceelo_response_node( ceelo_node ) );

    // Never written beside a response, which carries its own (see #efficiencyMultiple).
    const rapidxml::xml_node<char> *mult_node = base_node->first_node( "EfficiencyMultiple" );
    if( mult_node )
    {
      double multiple = 1.0;
      if( !SpecUtils::parse_double( mult_node->value(), mult_node->value_size(), multiple )
          || !(multiple > 0.0) || !std::isfinite(multiple) )
        throw runtime_error( "invalid EfficiencyMultiple" );
      if( m_ceeloResponse )
        throw runtime_error( "an EfficiencyMultiple beside a CeeLoResponse, which carries its own" );
      m_efficiencyMultiple = (multiple != 1.0) ? std::optional<double>( multiple ) : std::nullopt;
    }//if( mult_node )

    // Read even when a response is attached - `drfExtraToXmlString` writes it there, and
    //  `geometry()` still prefers the response's own descriptor.  Dropping it here is what used to
    //  leave a detached response with no shape to re-attach to.
    const rapidxml::xml_node<char> *geom_node = base_node->first_node( "CeeLoGeometry" );
    if( geom_node )
      m_geometry = parse_ceelo_geometry_node( geom_node );

    m_geometryDisabled = !!base_node->first_node( "GeometryDisabled" );

    const rapidxml::xml_node<char> *setup_node = base_node->first_node( "FixedGeomSourceSetup" );
    if( setup_node )
      m_fixedGeomSetupXml.assign( setup_node->value(), setup_node->value_size() );

    // Parsed on its own, so prefs this build cant read (e.g., a newer skew type) dont take the
    //  other extras down with them - which a later write-back of the DB row would make permanent.
    const rapidxml::xml_node<char> *prefs_node = base_node->first_node( "PeakFitDetPrefs" );
    if( prefs_node )
    {
      try
      {
        auto prefs = make_shared<PeakFitDetPrefs>();
        prefs->fromXml( prefs_node );
        m_peakFitDetPrefs = prefs;
      }catch( std::exception &e )
      {
        cerr << "DetectorPeakResponse::setDrfExtraFromXmlString: failed to parse peak-fit prefs ('"
             << e.what() << "') - ignoring them." << endl;
      }
    }//if( prefs_node )

    // Also on its own: a picture must never cost the DRF its other extras.
    try
    {
      m_appearance = DrfAppearance::fromXml( base_node->first_node( "Appearance" ) );
    }catch( std::exception &e )
    {
      cerr << "DetectorPeakResponse::setDrfExtraFromXmlString: failed to parse appearance ('"
           << e.what() << "') - ignoring it." << endl;
    }

    m_pileupResolvingTime = parse_pileup_node( base_node );
  }catch( std::exception &e )
  {
    m_totalEfficiency.reset();
    m_measuredPoints.reset();
    assignCeeloResponse( nullptr );
    m_efficiencyMultiple.reset();
    m_geometry.reset();
    m_geometryDisabled = false;
    m_peakFitDetPrefs.reset();
    m_appearance.reset();
    m_pileupResolvingTime.reset();
    cerr << "DetectorPeakResponse::setDrfExtraFromXmlString: failed to parse"
            " extras ('" << e.what() << "') - ignoring." << endl;
  }//try / catch
}//setDrfExtraFromXmlString(...)


DetectorPeakResponse::DrfSource DetectorPeakResponse::drfSource() const
{
  return m_efficiencySource;
}


float DetectorPeakResponse::efficiencyEnergyUnits() const
{
  return m_efficiency->energyUnits();
}


DetectorPeakResponse::EfficiencyFnctForm DetectorPeakResponse::efficiencyFcnType() const
{
  return m_efficiency->form();
}


const std::vector<float> &DetectorPeakResponse::efficiencyExpOfLogsCoeffs() const
{
  return m_efficiency->expOfLogPowerSeriesCoeffs();
}


std::shared_ptr<const DetectorEfficiencyCurve> DetectorPeakResponse::efficiencyCurve() const
{
  return m_efficiency;
}


void DetectorPeakResponse::efficiencyToDbFields( EfficiencyFnctForm &form, float &energyUnits,
                             std::vector<EnergyEfficiencyPair> &pairs,
                             std::string &formula,
                             std::vector<float> &coefs,
                             std::vector<float> &coefUncerts ) const
{
  const DetectorEfficiencyCurve &eff = *m_efficiency;
  form = eff.form();
  energyUnits = eff.energyUnits();
  pairs = eff.energyEfficiencies();
  formula = eff.formula();
  coefs = eff.expOfLogPowerSeriesCoeffs();
  coefUncerts = eff.expOfLogPowerSeriesUncerts();
}//efficiencyToDbFields(...)


void DetectorPeakResponse::setEfficiencyFromDbFields( const EfficiencyFnctForm form,
                                  const float energyUnits,
                                  const std::vector<EnergyEfficiencyPair> &pairs,
                                  const std::string &formula,
                                  const std::vector<float> &coefs,
                                  const std::vector<float> &coefUncerts )
{
  // Preserve any rich uncertainty already attached (e.g. from a previous load).
  shared_ptr<DetectorEfficiencyCurve> eff = make_shared<DetectorEfficiencyCurve>();
  if( m_efficiency && m_efficiency->uncertainty() )
    eff->setUncertainty( m_efficiency->uncertainty() );

  try
  {
    eff->setRawFields( form, energyUnits, pairs, formula, coefs, coefUncerts );
  }catch( std::exception & )
  {
    // Tolerate a bad/invalid representation (e.g. an un-parsable formula),
    //  matching the legacy persist() behavior - leave the curve invalid.
    eff = make_shared<DetectorEfficiencyCurve>();
  }

  m_efficiency = eff;
}//setEfficiencyFromDbFields(...)


void DetectorPeakResponse::setDrfSource( const DetectorPeakResponse::DrfSource source )
{
  if( m_efficiencySource == source )
    return;
  
  m_efficiencySource = source;
  computeHash();
}//void setDrfSource( const DrfSource source );


void DetectorPeakResponse::setEnergyRange( const double lower, const double upper )
{
  m_lowerEnergy = lower;
  m_upperEnergy = upper;
  computeHash();
}//void setEnergyRange( const double lower, const double upper )


double DetectorPeakResponse::lowerEnergy() const
{
  return m_lowerEnergy;
}


double DetectorPeakResponse::upperEnergy() const
{
  return m_upperEnergy;
}


bool DetectorPeakResponse::isFixedGeometry() const
{
  return (m_geomType != EffGeometryType::FarFieldIntrinsic) && (m_geomType != EffGeometryType::FarFieldAbsolute);
}//bool isFixedGeometry() const;


DetectorPeakResponse::EffGeometryType DetectorPeakResponse::geometryType() const
{
  return m_geomType;
}


void DetectorPeakResponse::updateLastUsedTimeToNow()
{
  m_lastUsedUtc = std::time(nullptr);
}//void updateLastUsedTimeToNow()


int64_t DetectorPeakResponse::createdUtc() const
{
  return m_createdUtc;
}


int64_t DetectorPeakResponse::lastUsedUtc() const
{
  return m_lastUsedUtc;
}


void DetectorPeakResponse::fromEnergyEfficiencyCsv( std::istream &input,
                                    const float detectorDiameter,
                                    const double characterizationDist,
                                    const float energyUnits,
                                    const EffGeometryType geometry_type )
{
  if( ((geometry_type == EffGeometryType::FarFieldIntrinsic) || (geometry_type == EffGeometryType::FarFieldAbsolute))
     && ((detectorDiameter <= 0.0) || IsInf(detectorDiameter) || IsNan(detectorDiameter)) )
    throw runtime_error( "Detector diameter must be greater than 0.0" );

  if( (geometry_type == EffGeometryType::FarFieldAbsolute) && (characterizationDist <= 0.0) )
    throw runtime_error( "Distance for absolute efficency must be greater than zero" );

  if( energyUnits <= 0.0 || IsInf(energyUnits) || IsNan(energyUnits) )
    throw runtime_error( "Energy units must be greater than 0.0" );

  // Delegate to parseEfficiencyCsvFile for the actual CSV parsing, which correctly
  //  detects whether efficiency values are percentages or fractional from the header.
  const EffCsvParseResult parse_result = parseEfficiencyCsvFile( input );

  assert( parse_result.drf && parse_result.drf->isValid() );
  if( !parse_result.drf || !parse_result.drf->isValid() )
    throw runtime_error( "Failed to parse efficiency CSV file." );

  // Copy the parsed energy-efficiency pairs, applying the callers energy units
  const std::vector<EnergyEfficiencyPair> &parsed_pairs = parse_result.drf->m_efficiency->energyEfficiencies();
  const float parsed_energy_units = parse_result.drf->m_efficiency->energyUnits();

  std::vector<EnergyEfficiencyPair> pairs;
  pairs.reserve( parsed_pairs.size() );
  for( const EnergyEfficiencyPair &p : parsed_pairs )
  {
    EnergyEfficiencyPair point;
    // A pair's energy field is the PHYSICAL energy divided by the curve's units (see
    //  DetectorEfficiencyCurve::efficiency, which evaluates at energy/m_energyUnits), so going from
    //  the parsed units to the requested ones multiplies by parsed/requested.  Both are keV for
    //  every caller today, which is why the reciprocal went unnoticed - asking for MeV would have
    //  stored a 59 keV point as 59000 (i.e. 59 GeV).
    point.energy = p.energy * (parsed_energy_units / energyUnits);
    point.efficiency = p.efficiency;
    pairs.push_back( point );
  }

  m_detectorDiameter = detectorDiameter;
  m_detectorSetback = 0.0;

  std::shared_ptr<DetectorEfficiencyCurve> eff = std::make_shared<DetectorEfficiencyCurve>();
  eff->setFromPairs( pairs, energyUnits );

  // Carry across any per-point-derived efficiency uncertainty; its node
  //  energies are always in keV (PhysicalUnits), independent of the energy
  //  units of the efficiency representation, so no rescaling is needed.
  eff->setUncertainty( parse_result.drf->m_efficiency->uncertainty() );
  m_efficiency = eff;

  // Carry across any total efficiency (GADRAS "PTOT") - it stores its own
  //  energy units (keV), so it is independent of `energyUnits` here.
  m_totalEfficiency = parse_result.drf->m_totalEfficiency;

  m_efficiencySource = DrfSource::UserImportedIntrisicEfficiencyDrf;

  m_flags = 0;

  // keV, whatever units the curve itself is written in - and read back from the curve, which sorted
  //  and de-duplicated the pairs, rather than assuming the parsed order.
  {
    const std::vector<EnergyEfficiencyPair> &stored = eff->energyEfficiencies();
    m_lowerEnergy = stored.front().energy * energyUnits;
    m_upperEnergy = stored.back().energy * energyUnits;
  }

  m_lastUsedUtc = m_createdUtc = std::time(nullptr);
  m_geomType = geometry_type;

  if( geometry_type == EffGeometryType::FarFieldAbsolute )
  {
    m_absoluteEfficiencyDistance = characterizationDist;
    m_absEffCorrectForAirAtten = true;
  }else
  {
    m_absoluteEfficiencyDistance = 0.0;
    m_absEffCorrectForAirAtten = true;
  }

  computeHash();
}//void fromEnergyEfficiencyCsv(...)


void DetectorPeakResponse::setEfficiencyPoints( const std::vector<DetectorPeakResponse::EnergyEffPoint> &efficiencies,
                         const float detectorDiameter,
                         const double absoluteEffDistance,
                         const EffGeometryType geometry_type )
{
  if( ((geometry_type == EffGeometryType::FarFieldIntrinsic) || (geometry_type == EffGeometryType::FarFieldAbsolute))
     && ((detectorDiameter <= 0.0) || IsInf(detectorDiameter) || IsNan(detectorDiameter)) )
    throw runtime_error( "Detector diameter must be greater than 0.0" );

  if( (geometry_type == EffGeometryType::FarFieldAbsolute) && (absoluteEffDistance <= 0.0) )
    throw runtime_error( "Abs eff distance must be greater than 0.0" );
  
  if( efficiencies.size() < 2 )
    throw runtime_error( "DetectorPeakResponse::setEfficiencyPoints(): need at least two efficiency points." );

  std::vector<EnergyEfficiencyPair> pairs;
  for( const EnergyEffPoint &p : efficiencies )
  {
    if( p.energy < 0.0 || p.efficiency < 0.0 )
      throw runtime_error( "Energy and efficiency musst be >= 0" );

    EnergyEfficiencyPair eep;
    eep.energy = p.energy;
    eep.efficiency = p.efficiency;

    pairs.push_back( std::move(eep) );
  }//for( const EnergyEffPoint &p : efficiencies )

  std::sort( begin(pairs), end(pairs) );

  // If per-point uncertainties were given, build a node covariance from them,
  //  assuming the default log-energy correlation length (the uncertainties of
  //  such points usually come from smooth, systematic effects, so nearby
  //  energies are strongly correlated).
  shared_ptr<DetectorEfficiencyUncert> uncert;
  {
    vector<float> uncert_energies, frac_uncerts;
    for( const EnergyEffPoint &p : efficiencies )
    {
      if( p.efficiencyUncert.has_value() && (p.efficiency > 0.0f)
          && (p.efficiencyUncert.value() > 0.0f) && (p.energy > 0.0f) )
      {
        uncert_energies.push_back( p.energy );
        frac_uncerts.push_back( p.efficiencyUncert.value() / p.efficiency );
      }
    }//for( const EnergyEffPoint &p : efficiencies )

    if( uncert_energies.size() >= 2 )
      uncert = DetectorEfficiencyUncert::fromPointUncerts( uncert_energies, frac_uncerts );
  }

  m_detectorDiameter = detectorDiameter;
  m_detectorSetback = 0.0;

  std::shared_ptr<DetectorEfficiencyCurve> eff = std::make_shared<DetectorEfficiencyCurve>();
  eff->setFromPairs( pairs, static_cast<float>(PhysicalUnits::keV) );
  eff->setUncertainty( uncert );
  m_efficiency = eff;

  m_flags = 0;

  m_lowerEnergy = pairs.front().energy;
  m_upperEnergy = pairs.back().energy;

  m_lastUsedUtc = m_createdUtc = std::time(nullptr);
  m_geomType = geometry_type;

  if( geometry_type == EffGeometryType::FarFieldAbsolute )
  {
    m_absoluteEfficiencyDistance = absoluteEffDistance;
    m_absEffCorrectForAirAtten = true;
  }else
  {
    m_absoluteEfficiencyDistance = -1.0;
    m_absEffCorrectForAirAtten = true;
  }

  computeHash();
}//void setEfficiencyPoints(...)


void DetectorPeakResponse::replaceEfficiencyCurve( shared_ptr<const DetectorEfficiencyCurve> curve )
{
  if( !curve || !curve->isValid() )
    throw runtime_error( "DetectorPeakResponse::replaceEfficiencyCurve(): invalid efficiency curve." );

  // Only the pairs form defines its own energy range; a formula or power series says nothing about
  //  where it is meant to be valid, so the existing range is kept for those.
  //
  //  The pairs are in the CURVE's energy units (a GADRAS Efficiency.csv may be MeV) while
  //  m_lowerEnergy/m_upperEnergy are keV, so they have to be converted - without this an MeV curve
  //  ends up claiming a 0.06 to 3 keV validity range, which flags every real query as out of range
  //  and gives the anchor samplers a nonsense range to work in.
  if( curve->form() == kEnergyEfficiencyPairs )
  {
    const float units = (curve->energyUnits() > 0.0f) ? curve->energyUnits() : 1.0f;
    const vector<EnergyEfficiencyPair> &pairs = curve->energyEfficiencies();
    m_lowerEnergy = pairs.front().energy * units;
    m_upperEnergy = pairs.back().energy * units;
  }//if( curve->form() == kEnergyEfficiencyPairs )

  m_efficiency = curve;

  computeHash();
}//void replaceEfficiencyCurve(...)


void DetectorPeakResponse::setIntrinsicEfficiencyFormula( const string &fcnstr,
                                                          const float diameter,
                                                          const float energyUnits,
                                                          const float lowerEnergy,
                                                          const float upperEnergy,
                                                          //const bool fixedGeometry
                                                          const EffGeometryType geometry_type )
{
  std::shared_ptr<DetectorEfficiencyCurve> eff = std::make_shared<DetectorEfficiencyCurve>();
  eff->setFromFormula( fcnstr, energyUnits );  //throws if formula invalid
  m_efficiency = eff;

  m_detectorDiameter = diameter;
  m_detectorSetback = 0.0;

  m_flags = 0;

  m_lowerEnergy = lowerEnergy;
  m_upperEnergy = upperEnergy;

  m_efficiencySource = DrfSource::UserSpecifiedFormulaDrf;

  m_lastUsedUtc = m_createdUtc = std::time(nullptr);
  m_geomType = geometry_type;

  computeHash();
}//void setIntrinsicEfficiencyFormula( const std::string &fcn )


function<float(float)> DetectorPeakResponse::makeEfficiencyFunctionFromFormula(
                                                                     const std::string &formula,
                                                                     const bool isMeV )
{
  shared_ptr<FormulaWrapper> expression = make_shared<FormulaWrapper>( formula, isMeV );
  return [expression](float a) -> float { return expression->efficiency(a); };
}



namespace
{
/** Coarse resolution class implied by a %FWHM at 661 keV.

 The fallback for a GADRAS detector whose material is not stated.  Measured
 across the detectors InterSpec ships: HPGe 0.21-0.28%, CZT 0.90-3.40%, LaBr3
 3.00-3.50%, NaI 6.30-9.00%.  CZT and LaBr3 overlap, which is exactly what
 CoarseResolutionType::MedRes exists to say.
 */
PeakFitUtils::CoarseResolutionType coarse_type_from_fwhm661( const float pct )
{
  if( pct <= 0.0f )
    return PeakFitUtils::CoarseResolutionType::Unknown;
  if( pct < 1.5f )
    return PeakFitUtils::CoarseResolutionType::High;
  if( pct > 5.0f )
    return PeakFitUtils::CoarseResolutionType::Low;
  return PeakFitUtils::CoarseResolutionType::MedRes;
}//coarse_type_from_fwhm661(...)


/** Coarse resolution class for a GADRAS material-table name.

 Only the cases where the class is NOT a question of resolution are named here -
 the semiconductors, germanium, and the lanthanum halides.  Everything else
 (every scintillator, and the elpasolites) is decided by the nominal resolution
 the material table already carries, so all 36 entries are covered without
 enumerating them.

 Returns Unknown when the name is not a GADRAS material at all.
 */
PeakFitUtils::CoarseResolutionType coarse_type_for_gadras_material( const std::string &name )
{
  if( name.empty() )
    return PeakFitUtils::CoarseResolutionType::Unknown;

  std::string lower = name;
  SpecUtils::to_lower_ascii( lower );
  auto has = [&lower]( const char * const s ) -> bool {
    return lower.find(s) != std::string::npos;
  };

  // Room-temperature semiconductors: a distinct peak shape (hole tailing), not
  //  just a resolution.
  if( has("czt") || has("cdte") || has("cadmium zinc") || has("tlbr") || has("hgi") )
    return PeakFitUtils::CoarseResolutionType::CZT;

  if( has("hpge") || has("germanium") || (lower == "si") )
    return PeakFitUtils::CoarseResolutionType::High;

  // Lanthanum/cerium halides, which resolve better than NaI but are scintillators.
  if( has("labr") || has("lacl") || has("cebr") )
    return PeakFitUtils::CoarseResolutionType::LaBr;

  // Anything else the table knows: let its nominal resolution decide.
  const GadrasDetectorDat::MaterialInfo * const info
                                    = GadrasDetectorDat::materialByName( name );
  if( info )
    return coarse_type_from_fwhm661( info->resolution661 );

  return PeakFitUtils::CoarseResolutionType::Unknown;
}//coarse_type_for_gadras_material(...)
}//namespace

void DetectorPeakResponse::applyGadrasDat( const GadrasDetectorDat &dat,
                                          std::istream *efficiencyCsv )
{
  const float detWidth = dat.width();
  const float heightToWidth = dat.heightToWidth();
  const float detSetback = dat.setbackCm();

  // Min/max valid energy (params 62/63 integer columns).  Read for both formats now that a
  //  single parser exposes them (the legacy text path historically left these at 0).
  const float lowerEnergy = dat.lowerEnergyKeV();
  const float upperEnergy = dat.upperEnergyKeV();

  // GADRAS peak-shape (skew/tailing) coefficients and detector material; fed into a
  //  PeakFitDetPrefs so peaks can default to the GADRAS peak shape.
  const float gadrasLowSkew = dat.lowSkew();
  const float gadrasHighSkew = dat.highSkew();
  const float gadrasLowSkewPower = dat.lowSkewPower();
  const float gadrasHighSkewPower = dat.highSkewPower();
  const float gadrasLowSkewExtent = dat.lowSkewExtent();
  const float gadrasHighSkewExtent = dat.highSkewExtent();
  // What the crystal is made of, which decides the peak-shape and resolution
  //  defaults below.  The XML variant names it; the text variant carries only a
  //  material index, and every detector InterSpec ships leaves that at 0 - so
  //  without the detector's own name there is nothing to go on.
  const string gadrasMaterialName = dat.materialName();

  // Seed the GADRAS peak shape when a nonzero skew coefficient was present, or whenever the
  //  file was XML (matches the prior behavior of always seeding a shape for XML files).

  // Note: the efficiency representation (incl. energy units) is set below by
  //  the fromEnergyEfficiencyCsv call.
  m_resolutionForm = kGadrasResolutionFcn;
  m_resolutionCoeffs.clear();
  m_resolutionCoeffs.resize( 3, 0.0 );
  m_resolutionCoeffs[0] = dat.resOffset();
  m_resolutionCoeffs[1] = dat.resFWHM661();
  m_resolutionCoeffs[2] = dat.resPower();

  if( detWidth<=0.0 || heightToWidth<=0.0 )
    throw runtime_error( "Couldnt find detector dimensions in the Detector.dat file" );
  
  const float surfaceArea = detWidth * detWidth * heightToWidth;
  //const float diam = (4.0f/3.14159265359f) * sqrt(surfaceArea) * static_cast<float>(PhysicalUnits::cm);
  const float diam = 2.0f*sqrt(surfaceArea/3.14159265359f) * static_cast<float>(PhysicalUnits::cm);
  
  //const bool fixed_geom = false;
  const EffGeometryType geometry_type = EffGeometryType::FarFieldIntrinsic;
  if( efficiencyCsv )
  {
    fromEnergyEfficiencyCsv( *efficiencyCsv, diam, -1.0,
                            static_cast<float>(PhysicalUnits::keV), geometry_type );
  }else
  {
    // A Detector.dat on its own: the file defines the crystal but says nothing
    //  about how efficiently it counts, so record the geometry and leave the
    //  efficiency for a Monte-Carlo characterization to fill in.  The DRF is
    //  deliberately left not-valid until then.
    m_detectorDiameter = diam;
  }

  if( detSetback > 0.0f )
    m_detectorSetback = detSetback * PhysicalUnits::cm;

  m_flags = 0;
  
  m_lowerEnergy = lowerEnergy;
  m_upperEnergy = upperEnergy;

  m_efficiencySource = efficiencyCsv ? DrfSource::UserAddedGadrasDrf
                                     : DrfSource::GadrasDetectorDatOnly;

  m_lastUsedUtc = m_createdUtc = std::time(nullptr);
  m_geomType = geometry_type;

  // Seed a PeakFitDetPrefs so peaks default to the GADRAS peak shape this
  //  detector was characterized with (Generic vs CZT/CdTe).
  //
  //  Done unconditionally, including when every skew coefficient is zero: a
  //  GADRAS characterization is a statement ABOUT the peak shape, and "no skew"
  //  is one of the shapes it can state - not an absence of information.  It also
  //  carries the coarse resolution type, which the fitter needs whatever the
  //  skew is.  (Previously this was skipped for a text file with all-zero skew,
  //  which is every detector InterSpec ships, so those got no preferences at
  //  all.)
  {
    // The material decides the class where it is known; the resolution the file
    //  always states is the fallback where it is not.
    PeakFitUtils::CoarseResolutionType det_type
                          = coarse_type_for_gadras_material( gadrasMaterialName );
    if( det_type == PeakFitUtils::CoarseResolutionType::Unknown )
      det_type = coarse_type_from_fwhm661( dat.resFWHM661() );

    auto prefs = make_shared<PeakFitDetPrefs>();
    prefs->m_det_type = det_type;

    if( GadrasDetectorDat::hasLowPhotopeakProbability( gadrasMaterialName ) )
    {
      // PVT-like detectors: GADRAS's peak shape for these (a special high tail, a 10 keV
      //  widening, and the photopeak folded into the continuum) is not something a peak fit can
      //  use, and the PVT tail is not an exposed skew type, so dont seed one.
      prefs->m_peak_skew_type = PeakDef::SkewType::NoSkew;
    }else
    {
      // GADRAS builds the CZT/CdTe tail differently, but only for exactly those two materials;
      //  the coarse classification (which also puts TlBr and HgI2 with CZT) is not used for this.
      prefs->m_peak_skew_type = GadrasDetectorDat::usesCztPeakShape( gadrasMaterialName )
                                  ? PeakDef::SkewType::GadrasCZT
                                  : PeakDef::SkewType::GadrasGeneric;

      // SkewPar0=low_skew, 1=high_skew, 2=low_power, 3=high_power, 4=low_extent, 5=high_extent.
      //
      //  All six are given values, which in PeakFitDetPrefs means FIXED - a
      //  nullopt would be fit per-ROI instead.  That is deliberate: GADRAS fit
      //  this shape against the real detector, so it is better information than
      //  anything a per-ROI fit would recover, and re-fitting it would throw that
      //  away.
      //  A negative power acts as zero in the shape (as in GADRAS), so is stored as zero - keeping it
      //  within PeakDef::skew_parameter_range for every tool.  Negative magnitudes and extents are
      //  kept as-is (GADRAS treats them differently from zero; see skew_parameter_range).
      prefs->m_lower_energy_skew[0] = gadrasLowSkew;
      prefs->m_lower_energy_skew[1] = gadrasHighSkew;
      prefs->m_lower_energy_skew[2] = (std::max)( 0.0f, gadrasLowSkewPower );
      prefs->m_lower_energy_skew[3] = (std::max)( 0.0f, gadrasHighSkewPower );
      prefs->m_lower_energy_skew[4] = gadrasLowSkewExtent;
      prefs->m_lower_energy_skew[5] = gadrasHighSkewExtent;
    }//if( PVT-like ) / else

    prefs->m_source = PeakFitDetPrefs::LoadingSource::FromDetectorPeakResponse;

    m_peakFitDetPrefs = prefs;
  }//seed the GADRAS peak-shape preferences

  // The crystal geometry the file states.  Recorded on every path that reads a Detector.dat - the
  //  shipped GADRAS detectors included - so the Modify editor shows the real crystal instead of
  //  guessing a cylinder, and so an efficiency curve can be transferred through it.  Best-effort:
  //  a .dat whose geometry the ray-tracer cannot use still gives everything else.
  m_geometryDisabled = false;   //a shape the file states is one to use, whatever was here before
  try
  {
    std::vector<std::string> geom_warnings;
    m_geometry = std::make_shared<const ceelo::GeometryDescriptor>(
                                    CeeLoUtils::buildGadrasGeometry( dat, geom_warnings ) );
  }catch( std::exception & )
  {
    m_geometry.reset();
  }

  // A Detector.dat that came with its Efficiency.csv has both halves of a proper efficiency
  //  transfer, so give the detector off-axis and near-field support rather than leaving it on the
  //  flat-disk approximation.  Deterministic and MC-free; a no-op when there is no efficiency
  //  (a geometry-only .dat) or no usable geometry.
  //
  //  Note this runs for every shipped GADRAS detector as the DRF list is built - which happens on
  //  a worker thread pool (see GadrasDirectory::parseDetector), not the session thread.
  //
  //  GADRAS multiplies its efficiency by parameter 18 - the number of identical crystals summed
  //  (an H3D M400's four), or an empirical factor - over the one crystal Detector.dat and
  //  Efficiency.csv describe; so the multiple has to be in place before the response is made.
  assignCeeloResponse( nullptr );
  m_efficiencyMultiple.reset();
  const float eff_scalar = dat.effScalar();
  if( (eff_scalar > 0.0f) && std::isfinite(eff_scalar) && (std::fabs(eff_scalar - 1.0f) > 1.0e-3f) )
    m_efficiencyMultiple = static_cast<double>( eff_scalar );

  CeeLoUtils::attachCurveTransferResponse( *this );

  computeHash();
}//void applyGadrasDat(...)


void DetectorPeakResponse::fromGadrasDefinition( std::istream &csvFile,
                                                 std::istream &detDatFile )
{
  // Parse the Detector.dat (either legacy text or XML variant) into a single representation.
  const GadrasDetectorDat dat = GadrasDetectorDat::fromStream( detDatFile );
  applyGadrasDat( dat, &csvFile );
}//void fromGadrasDefinition(...)


void DetectorPeakResponse::fromGadrasDatOnly( std::istream &detDatFile )
{
  const GadrasDetectorDat dat = GadrasDetectorDat::fromStream( detDatFile );
  applyGadrasDat( dat, nullptr );

  if( m_detectorDiameter <= 0.0f )
    throw runtime_error( "Detector.dat does not give usable crystal dimensions." );

  // Provenance, since there is no measured curve to speak for this one.  Only
  //  set here: the description is part of the DRF hash, and touching it on the
  //  Efficiency.csv path would change the identity of every shipped detector.
  string desc = "GADRAS geometry";
  const string mat = dat.materialName();
  if( !mat.empty() )
    desc += ", " + mat;
  if( !dat.m_response_version.empty() )
    desc += "; response version " + dat.m_response_version;
  if( dat.lldKeV() > 0.0f )
    desc += "; LLD " + SpecUtils::printCompact( dat.lldKeV(), 3 ) + " keV";
  desc += ".  Efficiency requires a Monte-Carlo characterization,";
  // Measured against every GADRAS Efficiency.csv InterSpec ships (2026-08-26):
  //  above 60 keV a geometry-derived efficiency tracks GADRAS's own to a few
  //  percent in the median, but below it the answer is set almost entirely by
  //  the front dead layer - which Detector.dat routinely understates or omits -
  //  and the median error runs 7.6% by 30-60 keV and 26.8% below 30 keV.
  desc += " which is trustworthy above about 60 keV; below that the front dead"
          " layer dominates and Detector.dat rarely states it accurately.";
  setDescription( desc );
}//void fromGadrasDatOnly(...)


void DetectorPeakResponse::fromGadrasDirectory( const std::string &dir,
                                               const bool allow_missing_efficiency_csv )
{
  string eff_file, dat_file;
  
  //We will go through a little bit of trouble to not be case-sensitive
  //  For efficiency since some of the Detector.dat files that come with
  //  GADRAS are all uppercase.
  const vector<string> files = SpecUtils::ls_files_in_directory( dir );
  for( size_t i = 0; (eff_file.empty() || dat_file.empty()) && i < files.size(); ++i )
  {
    const auto &file = files[i];
    auto filename = SpecUtils::filename(file);
    if( SpecUtils::iequals_ascii( filename, "Efficiency.csv") )
      eff_file = SpecUtils::append_path( dir, filename );
    else if( SpecUtils::iequals_ascii( filename, "Detector.dat") )
      dat_file = SpecUtils::append_path( dir, filename );
  }
  
  if( dat_file.empty() )
    throw runtime_error( "Directory '" + dir + "' did not contain a Detector.dat file." );
  
  if( eff_file.empty() && !allow_missing_efficiency_csv )
    throw runtime_error( "Directory '" + dir + "' did not contain a Efficiency.csv file." );

  if( eff_file.empty() )
  {
#ifdef _WIN32
    const std::wstring wonly_dat = SpecUtils::convert_from_utf8_to_utf16(dat_file);
    ifstream onlyDat( wonly_dat.c_str(), ios_base::binary|ios_base::in );
#else
    ifstream onlyDat( dat_file.c_str(), ios_base::binary|ios_base::in );
#endif
    if( !onlyDat.is_open() )
      throw runtime_error( "Could not open file '" + dat_file + "'." );

    fromGadrasDatOnly( onlyDat );
    return;
  }//if( eff_file.empty() )
  
#ifdef _WIN32
  const std::wstring weff_file = SpecUtils::convert_from_utf8_to_utf16(eff_file);
  const std::wstring wdat_file = SpecUtils::convert_from_utf8_to_utf16(dat_file);
  ifstream csv( weff_file.c_str(), ios_base::binary|ios_base::in );
  ifstream datFile( wdat_file.c_str(), ios_base::binary|ios_base::in );
#else
  ifstream csv( eff_file.c_str(), ios_base::binary|ios_base::in );
  ifstream datFile( dat_file.c_str(), ios_base::binary|ios_base::in );
#endif
  
  if( !csv.is_open() )
    throw runtime_error( "Could not open file '" + eff_file + "'." );
  
  if( !datFile.is_open() )
    throw runtime_error( "Could not open file '" + dat_file + "'." );
  
  fromGadrasDefinition( csv, datFile );
}//void fromGadrasDirectory( const std::string &dir )


void DetectorPeakResponse::fromExpOfLogPowerSeries(
                                   const std::vector<float> &coefs,
                                   const std::vector<float> &uncerts,
                                   const double charactDist,
                                   const float det_diam,
                                   const float equationEnergyUnits,
                                   const float lowerEnergy,
                                   const float upperEnergy,
                                   //const bool fixedGeometry
                                   const EffGeometryType geometry_type
)
{
  if( coefs.empty() )
    throw runtime_error( "fromExpOfLogPowerSeries(...): invalid input" );
  
  if( !uncerts.empty() && (uncerts.size() != coefs.size()) )
    throw runtime_error( "DetectorPeakResponse::fromExpOfLogPowerSeries: uncertainties"
                        " must either be empty, or same size as coefficients." );
  
  if( (geometry_type == EffGeometryType::FarFieldAbsolute) && (charactDist <= 0.0) )
    throw runtime_error( "DetectorPeakResponse::fromExpOfLogPowerSeries: For FarFieldAbsolute, you must provide a positive distance" );
  
  std::shared_ptr<DetectorEfficiencyCurve> eff = std::make_shared<DetectorEfficiencyCurve>();
  eff->setFromExpOfLogPowerSeries( coefs, uncerts, equationEnergyUnits );
  m_efficiency = eff;

  m_detectorDiameter = det_diam;
  m_detectorSetback = 0.0;

  //now we need to account for characterizationDist
  if( geometry_type == EffGeometryType::FarFieldAbsolute )
  {
    m_absoluteEfficiencyDistance = charactDist;
    m_absEffCorrectForAirAtten = true;
  }//if( characterizationDist > 0.0f )
  
  m_flags = 0;
  
  m_lowerEnergy = lowerEnergy;
  m_upperEnergy = upperEnergy;
  
  m_efficiencySource = DrfSource::UserAddedRelativeEfficiencyDrf;
  
  m_lastUsedUtc = m_createdUtc = std::time(nullptr);
  m_geomType = geometry_type;
  
  computeHash();
}//void fromExpOfLogPowerSeries


std::shared_ptr<DetectorPeakResponse> DetectorPeakResponse::parseSingleCsvLineRelEffDrf( std::string &line )
{
  std::shared_ptr<DetectorPeakResponse> det;
  
  vector<string> fields;
  fields.reserve( 20 );

  // Callers scan every TSV/CSV under the data directories, so a line that isnt a DRF (e.g., one
  //  with a backslash, which boost's tokenizer throws on) must not abort their whole search.
  try
  {
    split_escaped_csv( fields, line );
  }catch( std::exception & )
  {
    return det;  // not logged: most such lines are from files that hold no DRFs at all
  }

  // If the line is a "URL" encoded DRF, try parsing it.  Right now I'm being a little frugal
  //  about only letting there be 4 fields, and there are probably some more smaller issues to
  //  be taken care of.
  if( (fields.size() == 4) && SpecUtils::iequals_ascii(fields[2], "UrlEncoded") )
  {
    try
    {
      const string unencoded = Wt::Utils::urlDecode( fields[3] );
      return parseFromAppUrl( unencoded );
    } catch( std::exception &e )
    {
      cerr << "Failed to parse 'UrlEncoded' DRF: " << e.what() << endl;
    }
    
    return det;
  }//if( a UrlEncoded DRF )
  
  if( fields.size() < 16 )
    return det;
  
  try
  {
    string name = fields[1].empty() ? fields[0] : (fields[0] + " (" + fields[1] + ")");
    SpecUtils::ireplace_all( name, "%20", " " );
    SpecUtils::trim( name );

    vector<float> coefs;
    for( int i = 3; i < 11; ++i )
    {
      double coef = 0.0;
      if( !SpecUtils::parse_double( fields[i].c_str(), fields[i].size(), coef ) )
        throw runtime_error( "DRF coefficient column " + std::to_string(i)
                            + ": expected a number, but got '" + fields[i] + "'" );
      coefs.push_back( static_cast<float>(coef) );
    }

    //Get rid of the zero coefficients
    for( size_t i = coefs.size()-1; i > 0; --i )
    {
      if( fabs(coefs[i]) > 1.0E-14 ) //1.0E-14 chosen arbitrarily
      {
        coefs.erase( coefs.begin()+i+1, coefs.end() );
        break;
      }
    }//for( size_t i = coefs.size()-1; i > 0; --i )

    double dist_val = 0.0, diam_val = 0.0;
    if( !SpecUtils::parse_double( fields[14].c_str(), fields[14].size(), dist_val ) )
      throw runtime_error( "DRF distance: expected a number, but got '" + fields[14] + "'" );
    if( !SpecUtils::parse_double( fields[15].c_str(), fields[15].size(), diam_val ) )
      throw runtime_error( "DRF diameter: expected a number, but got '" + fields[15] + "'" );
    const float dist = static_cast<float>( dist_val * PhysicalUnits::cm );
    const float diam = 2.0f * static_cast<float>( diam_val * PhysicalUnits::cm );
    const float eunits = static_cast<float>( PhysicalUnits::MeV );
    
    string description = fields[2] + " - from Relative Eff. File";
    SpecUtils::ireplace_all( description, "%20", " " );
    SpecUtils::trim( description );
    det.reset( new DetectorPeakResponse( name, description ) );
    // Parse lower/upper energy from fields 23/24 if available
    float lowerE = 0.0f, upperE = 0.0f;
    if( fields.size() > 24 )
    {
      try { upperE = static_cast<float>( std::stod(fields[24]) ); } catch(...) {}
      try { lowerE = static_cast<float>( std::stod(fields[23]) ); } catch(...) {}
    }

    det->fromExpOfLogPowerSeries( coefs, {}, dist, diam, eunits, lowerE, upperE, EffGeometryType::FarFieldAbsolute );
    det->setDrfSource( DetectorPeakResponse::DrfSource::UserAddedRelativeEfficiencyDrf );

    // Parse detector setback from field 21 if available
    if( fields.size() > 21 )
    {
      double setback_cm = 0.0;
      if( SpecUtils::parse_double(fields[21].c_str(), fields[21].size(), setback_cm) && (setback_cm > 0.0) )
        det->m_detectorSetback = setback_cm * PhysicalUnits::cm;
    }

    det->computeHash();
  }catch( std::exception &e )
  {
    det.reset();
    cerr << "DetectorPeakResponse::parseSingleCsvLineRelEffDrf() caught: '" << e.what()
         << "', on line='" << line << endl;
  }//try /catch
  
  return det;
}//shared_ptr<DetectorPeakResponse> parseSingleCsvLineRelEffDrf( std::string &line )


void DetectorPeakResponse::parseMultipleRelEffDrfCsv( std::istream &input,
                                                     std::vector<std::string> &credits,
                                      std::vector<std::shared_ptr<DetectorPeakResponse>> &drfs )
{
  credits.clear();
  drfs.clear();
  
  const std::streampos start_pos = input.tellg();
  
  vector<vector<float>> detcoefs;
  string line;
  while( SpecUtils::safe_get_line( input, line, 2048 ) )
  {
    SpecUtils::trim( line );
    
    if( SpecUtils::istarts_with( line, "#credit:") )
      credits.push_back( SpecUtils::trim_copy( line.substr(8) ) );
    
    if( line.empty() || line[0]=='#' )
      continue;
    
    std::shared_ptr<DetectorPeakResponse> det = parseSingleCsvLineRelEffDrf( line );
    
    if( det )
      drfs.push_back( det );
  }//while( SpecUtils::safe_get_line( input, line, 64 * 1024 ) )

  if( drfs.empty() )
  {
    // If we didnt read and DRFs, lets be nice and reset file location to where we started
    credits.clear();
    input.seekg( start_pos, ios::beg );
  }
}//parseMultipleRelEffDrfCsv(...)



void DetectorPeakResponse::parseGammaQuantRelEffDrfCsv( std::istream &input,
                                      std::vector<std::shared_ptr<DetectorPeakResponse>> &drfs,
                                      std::vector<std::string> &credits,
                                      std::vector<std::string> &warnings )
{
  drfs.clear();
  warnings.clear();
  
  const std::streampos start_pos = input.tellg();
  
  try
  {
    string line;
    
    // Allow for some empty lines at the top
    while( SpecUtils::safe_get_line( input, line, 128*1024 ) )
    {
      SpecUtils::trim( line );
      
      // Remove any leading non-ascii characters - e.g., UTF-8 BOM
      while( line.size() && (static_cast<unsigned char>(line.front()) > 127) )
        line.erase( begin(line) );
      
      if( SpecUtils::istarts_with( line, "#credit:") )
        credits.push_back( SpecUtils::trim_copy( line.substr(8) ) );
      
      if( line.empty() || (line[0] == '#') )
        continue;
      
      const size_t pos = line.find_first_not_of(" \t,");
      if( pos == string::npos )
        continue;
      
      break;
    }//while( SpecUtils::safe_get_line( input, line, 128*1024 ) )
    
    if( line.empty() )
      throw runtime_error( "No content" );
    
    size_t row_num = 0;
    vector<string> detector_id;
    split_escaped_csv( detector_id, line );
    const size_t num_col = detector_id.size();
    if( (num_col < 2) || !SpecUtils::icontains(detector_id[0], "Detector ID") )
      throw runtime_error( "First column must be row headers, and start with \"Detector ID\"" );
    
    // Define a utility lambda to help get each line
    auto get_row = [num_col, &line, &row_num, &input, &warnings]( const bool is_empty, const string &expected_title )
      -> vector<string> {
      row_num += 1;
      if( !SpecUtils::safe_get_line( input, line, 128*1024 ) )
        throw runtime_error( "Not enough rows - only " + std::to_string(row_num) + " rows." );
      
      // TODO: check if last cell has newline in it, and if so, get the next line, and append to current.
        
      SpecUtils::trim( line );
      vector<string> cols;
      split_escaped_csv( cols, line );

      // Blank separator rows are valid in GammaQuant exports.  Some CSV
      // splitters represent a blank row with no columns, so handle that
      // representation before inspecting the first column.
      if( cols.empty() )
      {
        if( is_empty && expected_title.empty() )
          return cols;

        throw runtime_error( "Missing required content on line " + std::to_string(row_num) );
      }
        
      if( !is_empty && (cols.size() != num_col) )
        throw runtime_error( "Inconsistent number of columns on line " + std::to_string(row_num)
                            + " - expected " + std::to_string(num_col) + " and received "
                            + std::to_string(cols.size()) );
        
      SpecUtils::ireplace_all(cols[0], "\n", " ");
      SpecUtils::ireplace_all(cols[0], "\r", " ");
      SpecUtils::ireplace_all(cols[0], "\t", " ");
      while( SpecUtils::icontains(cols[0], "  ") )
        SpecUtils::ireplace_all(cols[0], "  ", " ");
      
      if( !expected_title.empty() && !SpecUtils::icontains(cols[0], expected_title) )
        warnings.push_back( "Warning: row " + std::to_string(row_num)
                           + " doesnt have expected header '" + expected_title + "'" );
        
      return cols;
    };//get_row lambda
    
    
    const vector<string> calibration_geometry = get_row(false, "Calibration Geometry");
    const vector<string> comments = get_row(false, "Comments");
    const vector<string> is_far_field = get_row(false, "Far-Field Point Source Eff Cal?");
    get_row(true, "");
    const vector<string> det_radius = get_row(false, "Detector Radius - a (cm)");
    const vector<string> distance = get_row(false, "Source to Detector Face - d (cm)");
    get_row(false, "Source Radius - r (cm)"); //We dont use this info, yet
    const vector<string> detector_setbacks = get_row(false, "Detector Setback (cm)");
    get_row(false, "Detector Area - (cm2)");
    get_row(false, "Source to Crystal Face - d (cm)");
    get_row(false, "Relative Efficiency (%)");
    get_row(true, "");
    get_row(true, "EFFICIENCY CALIBRATION AND CURVE FIT INFORMATION");
    const vector<string> lower_energy = get_row(false, "Lower Energy Cutoff (keV)");
    const vector<string> upper_energy = get_row(false, "Upper Energy Cutoff (keV)");
    get_row(true, "");
    get_row(true, ""); //Actual header:  "y = exp (a  + b(lnx) + c(lnx)2 + d(lnx)3 + e(lnx)4 + f(lnx)5 + g(lnx)6 + h(lnx)7)"
    const vector<string> keV_or_MeV = get_row(false, "keV or MeV");
    const vector<string> coef_a = get_row(false, "Coefficient a");
    const vector<string> coef_b = get_row(false, "Coefficient b");
    const vector<string> coef_c = get_row(false, "Coefficient c");
    const vector<string> coef_d = get_row(false, "Coefficient d");
    const vector<string> coef_e = get_row(false, "Coefficient e");
    const vector<string> coef_f = get_row(false, "Coefficient f");
    vector<string> coef_g, coef_h;
    try
    {
      coef_g = get_row(false, "Coefficient g");
      coef_h = get_row(false, "Coefficient h");
    }catch( std::exception & )
    {
      //G and H arent used that much anyway
    }
    
    for( size_t col = 1; col < num_col; ++col )
    {
      const string &name = detector_id[col];
      if( name.empty() )
        continue;
      
      const string &comment = comments[col];
      const string &cal_geom = calibration_geometry[col];
      
      const string &far_field = is_far_field[col];
      if( far_field.empty() )
        continue;
      
      const bool is_fixed_geom = SpecUtils::iequals_ascii( far_field, "No" );
      const bool is_far_field_val = SpecUtils::iequals_ascii( far_field, "Yes" );
      
      if( !is_fixed_geom && !is_far_field_val )
      {
        warnings.push_back( "Far-Field row of column " + std::to_string(col) 
                           + " should be either Yes or No, was '" + far_field + "'" );
        continue;
      }
      
      double det_rad = 0, src_to_det_face = 0, det_setback = 0, low_energy = 0, up_energy = 0;
      
      const string &det_rad_str = det_radius[col];
      if( !SpecUtils::parse_double(det_rad_str.c_str(), det_rad_str.size(), det_rad) )
      {
        warnings.push_back( "Failed to parse detector radius, '" + det_rad_str
                           + "', to a number, skipping detector '" + name + "'" );
        continue;
      }
      det_rad *= PhysicalUnits::cm;
      if( det_rad < 0.0 )
      {
        warnings.push_back( "Detector radius negative ('" + det_rad_str
                           + "') - skipping detector '" + name + "'" );
        continue;
      }
      
      const string &dist = distance[col];
      if( !SpecUtils::parse_double(dist.c_str(), dist.size(), src_to_det_face) )
      {
        warnings.push_back( "Failed to parse distance to detector, '" + dist
                           + "', to a number, skipping detector '" + name + "'" );
        continue;
      }
      src_to_det_face *= PhysicalUnits::cm;
      
      if( src_to_det_face < 0.0 )
      {
        warnings.push_back( "Src to face distance, '" + dist
                           + "', is negative - skipping detector '" + name + "'" );
        continue;
      }
        
      const string &setback = detector_setbacks[col];
      if( !SpecUtils::parse_double(setback.c_str(), setback.size(), det_setback) )
      {
        det_setback = 0.0;
        //warnings.push_back( "Failed to parse detector setback, '" + setback
        //                   + "', for detector '" + name + "' - defaulting to 0" );
      }
        
      
      const string &low_energy_str = lower_energy[col];
      if( !SpecUtils::parse_double(low_energy_str.c_str(), low_energy_str.size(), low_energy) )
      {
        low_energy = 0;
        warnings.push_back( "Failed to parse lower energy, '" + low_energy_str
                           + "', to a number, for detector '" + name + "'" );
        //continue;
      }
      
      const string &up_energy_str = upper_energy[col];
      if( !SpecUtils::parse_double(up_energy_str.c_str(), up_energy_str.size(), up_energy) )
      {
        up_energy = 0;
        low_energy = 0;
        warnings.push_back( "Failed to parse upper energy, '" + up_energy_str
                           + "', to a number, for detector '" + name + "'" );
        //continue;
      }
        
      const string &keV_or_MeV_str = keV_or_MeV[col];
      const bool is_keV = SpecUtils::iequals_ascii(keV_or_MeV_str, "keV");
      const bool is_MeV = SpecUtils::iequals_ascii(keV_or_MeV_str, "MeV");
      if( !is_keV && !is_MeV )
      {
        warnings.push_back( "The keV/MeV field for detector '" + name + "', is invalid, '" 
                           + keV_or_MeV_str+ "' (must be either keV or MeV_ - skipping detector" );
        continue;
      }
      const double energy_units = is_keV ? PhysicalUnits::keV : PhysicalUnits::MeV;
      
      vector<string> coef_strs;
      coef_strs.push_back( coef_a[col] );
      coef_strs.push_back( coef_b[col] );
      coef_strs.push_back( coef_c[col] );
      coef_strs.push_back( coef_d[col] );
      coef_strs.push_back( coef_e[col] );
      coef_strs.push_back( coef_f[col] );
      if( (coef_g.size() > col) && (!coef_g[col].empty()) )
      {
        coef_strs.push_back( coef_g[col] );
        if( (coef_h.size() > col) && (!coef_h[col].empty()) )
          coef_strs.push_back( coef_h[col] );
      }//if( we have coef g or h )
      
      bool success_parse_all_coef = true;
      size_t last_non_zero_coef = 0;
      vector<float> coef_values;
      for( size_t coef_index = 0; coef_index < coef_strs.size(); ++coef_index )
      {
        const string &str = coef_strs[coef_index];
        float coef;
        if( !SpecUtils::parse_float(str.c_str(), str.size(), coef) )
        {
          success_parse_all_coef = false;
          break;
        }
        
        coef_values.push_back( coef );
        
        if( coef != 0.0f )
          last_non_zero_coef = coef_index;
      }//for( loop over coefficients )
        
      if( !success_parse_all_coef )
      {
        warnings.push_back( "Failed to parse all eqn coefficients for detector '" + name + "' - skipping detector" );
        continue;
      }
      
      if( last_non_zero_coef < 1 )
      {
        warnings.push_back( "No non-zero eqn coefficients for detector '" + name + "' - skipping detector" );
        continue;
      }
      
      coef_values.resize( last_non_zero_coef + 1 );

      EffGeometryType geometry_type = EffGeometryType::FarFieldAbsolute;
      if( is_fixed_geom )
      {
        if( SpecUtils::icontains(name, "Bq-cm2") )
        {
          geometry_type = EffGeometryType::FixedGeomActPerCm2;
        }else if( SpecUtils::icontains(name, "OnContact") || SpecUtils::icontains(comment, "OnContact") )
        {
          geometry_type = EffGeometryType::FixedGeomTotalAct;
        }else if( SpecUtils::icontains(name, "Bq-g") )
        {
          geometry_type = EffGeometryType::FixedGeomActPerGram;
        }else
        {
          warnings.push_back( "Couldnt determine fixed-geometry type for detector '" + name + "' - skipping detector" );
          continue;
        }
      }//if( is_fixed_geom )
      
      try
      {
        auto det = make_shared<DetectorPeakResponse>();
        det->fromExpOfLogPowerSeries( coef_values, {}, src_to_det_face, 2*det_rad,
                                           energy_units, low_energy, up_energy, geometry_type );
        if( !det->isValid() )
          throw runtime_error( "Not valid" );
        
        det->setName( name );
        string desc = comment + ((!comment.empty() && !cal_geom.empty()) ? ", " : "") + cal_geom;
        det->setDescription( desc );
        det->setDrfSource( DetectorPeakResponse::DrfSource::UserImportedIntrisicEfficiencyDrf );

        if( det_setback > 0.0 )
          det->m_detectorSetback = det_setback * PhysicalUnits::cm;

        det->computeHash();

        drfs.push_back( det );
      }catch( std::exception &e )
      {
        warnings.push_back( "Detector '" + name + "' was invalid ('" + string(e.what())
                           + "') - skipping detector" );
      }
    }//for( size_t col = 1; col < num_col; ++col )
    
    if( drfs.empty() )
      throw runtime_error( "No valid detector efficiencies found." );
  }catch( std::exception &e )
  {
    cerr << "Failed to parse GammaQuant Det Effs: " << e.what() << endl;
    input.seekg( start_pos, ios::beg );
    input.clear( ios::failbit );
    throw;
  }
}//void DetectorPeakResponse::parseGammaQuantRelEffDrfCsv(...)


std::shared_ptr<DetectorPeakResponse> DetectorPeakResponse::parseInterSpecRelEffCsv( std::istream &csvfile )
{
  // The layout is MakeDrf::writeCsvSummary's.  Its detector-geometry line holds a whole XML
  //  document, so lines can be long.
  const size_t max_line_length = 1024*1024;

  // The "GeometryType" column MakeDrf writes; older exports had a yes/no "Fixed Geometry"
  //  column, which predates the per-area/per-mass kinds, so means total activity.
  const auto geometry_from_field = []( string value ) -> EffGeometryType {
    SpecUtils::trim( value );
    SpecUtils::to_lower_ascii( value );
    if( value == "farfieldabsolute" )
      return EffGeometryType::FarFieldAbsolute;
    if( value == "fixedpercm2" )
      return EffGeometryType::FixedGeomActPerCm2;
    if( value == "fixedperm2" )
      return EffGeometryType::FixedGeomActPerM2;
    if( value == "fixedpergram" )
      return EffGeometryType::FixedGeomActPerGram;
    if( (value == "fixedtotalact") || (value == "1") || (value == "true")
        || SpecUtils::istarts_with( value, "y" ) )
      return EffGeometryType::FixedGeomTotalAct;
    return EffGeometryType::FarFieldIntrinsic;
  };//geometry_from_field

  // The text after `label`, trimmed and without a trailing '.'; empty if `line` doesn't have it.
  const auto value_after = []( const string &line, const string &label ) -> string {
    const size_t pos = SpecUtils::to_lower_ascii_copy( line ).find( SpecUtils::to_lower_ascii_copy( label ) );
    if( pos == string::npos )
      return string();
    string value = line.substr( pos + label.size() );
    SpecUtils::trim( value );
    if( !value.empty() && (value.back() == '.') )
      value.pop_back();
    return value;
  };//value_after

  string line;
  int nlineschecked = 0;

  string drfname, drfdescrip;

  // MakeDrf states the equation's energy unit in the comment above the coefficients; for a file
  //  that doesn't, any "MeV" outside the name and description means MeV (the historical rule).
  int stated_mev = -1;  //-1 not stated, 0 keV, 1 MeV
  bool foundMeV = false;

  //ToDo: Need to implement getting lines safely where a quoted field may span
  //      several lines.
  while( SpecUtils::safe_get_line(csvfile, line, max_line_length) && (++nlineschecked < 100) )
  {
    vector<string> fields;
    split_escaped_csv( fields, line );

    if( (fields.size() == 2) && ((fields[0] == "# Name") || (fields[0] == "# Description")) )
    {
      (fields[0] == "# Name" ? drfname : drfdescrip) = fields[1];
      continue;
    }

    const string unit = SpecUtils::to_lower_ascii_copy( value_after( line, "where x is energy in" ) );
    if( SpecUtils::istarts_with( unit, "mev" ) )
      stated_mev = 1;
    else if( SpecUtils::istarts_with( unit, "kev" ) )
      stated_mev = 0;

    foundMeV |= SpecUtils::icontains( line, "mev" );

    if( fields.size() < 16 )
      continue;

    if( !SpecUtils::iequals_ascii( fields[3], "c0")
       || !SpecUtils::iequals_ascii( fields[4], "c1")
       || !SpecUtils::iequals_ascii( fields[5], "c2")
       || !SpecUtils::iequals_ascii( fields[6], "c3")
       || !SpecUtils::icontains( fields[15], "radius") )
      continue;

    int geom_col = -1;
    for( size_t i = 16; (geom_col < 0) && (i < fields.size()); ++i )
    {
      if( SpecUtils::icontains( fields[i], "Geom" ) )
        geom_col = static_cast<int>( i );
    }

    //Okay, next line should be the coefficients
    if( !SpecUtils::safe_get_line(csvfile, line, max_line_length) )
      return nullptr;

    split_escaped_csv( fields, line );

    // Only the first coefficient table is used: when there are two, the second holds absolute
    //  efficiencies at 25 cm, which must not be read as intrinsic if the first is unusable.
    try
    {
      vector<float> coefs( 8, 0.0f ), coef_uncerts;
      for( int i = 0; i < 8; ++i )
      {
        const string &field = fields.at(3+i);
        coefs[i] = (field.empty() ? 0.0f : std::stof(field));
      }

      while( !coefs.empty() && (coefs.back() == 0.0f) )
        coefs.pop_back();

      if( coefs.empty() )
        return nullptr;

      const float dist = std::stof( fields.at(14) ) * PhysicalUnits::cm;
      const float radius = std::stof( fields.at(15) ) * PhysicalUnits::cm;

      EffGeometryType geom_type = EffGeometryType::FarFieldIntrinsic;
      if( (geom_col >= 0) && (static_cast<int>(fields.size()) > geom_col) )
        geom_type = geometry_from_field( fields[geom_col] );

      const string name = (fields[0].empty() ? drfname : fields[0]);
      const bool in_mev = (stated_mev >= 0) ? (stated_mev == 1) : foundMeV;
      const float energUnits = in_mev ? 1000.0f : 1.0f;

      // The uncertainties line normally comes next; any other line is left for the loop below.
      string pending_line;
      if( SpecUtils::safe_get_line(csvfile, line, max_line_length) )
      {
        vector<string> uncert_strs;
        split_escaped_csv( uncert_strs, line );
        if( !uncert_strs.empty()
           && SpecUtils::istarts_with(uncert_strs[0], "# 1 sigma Uncert")
           && (uncert_strs.size() >= (3 + coefs.size())) )
        {
          try
          {
            coef_uncerts.resize( coefs.size(), 0.0f );
            for( size_t i = 0; i < coefs.size(); ++i )
            {
              const string &field = uncert_strs.at(3+i);
              coef_uncerts[i] = (field.empty() ? 0.0f : std::stof(field));
            }
          }catch( std::exception &e )
          {
            cerr << "Error caught parsing DRF eff uncertainties: " << e.what() << endl;
            coef_uncerts.clear();
          }
        }else
        {
          pending_line = line;
        }
      }//if( we got another line we'll check if its the uncertainties )

      auto det = std::make_shared<DetectorPeakResponse>( name, drfdescrip );
      det->fromExpOfLogPowerSeries( coefs, coef_uncerts, dist, 2.0f*radius, energUnits,
                                    0.0f, 0.0f, geom_type );

      // The rest of the file: FWHM, setback, geometry, then the valid energy range, which ends it.
#define POS_DECIMAL_REGEX "\\+?\\s*((\\d+(\\.\\d*)?)|(\\.\\d*))\\s*(?:[Ee][+\\-]?\\d+)?\\s*"
      const char * const rng_exprsn_txt = "Valid energy range:\\s*(" POS_DECIMAL_REGEX ")\\s*keV to\\s*(" POS_DECIMAL_REGEX ")\\s*keV.";
#undef POS_DECIMAL_REGEX
      const std::regex range_expression( rng_exprsn_txt );

      bool have_line = !pending_line.empty();
      if( have_line )
        line = pending_line;

      vector<vector<float>> cov_rows;  //the "# Cov row i,..." lines: the coefficient covariance

      while( (have_line || SpecUtils::safe_get_line(csvfile, line, max_line_length)) && (++nlineschecked < 200) )
      {
        have_line = false;

        if( SpecUtils::istarts_with( line, "# Cov row" ) )
        {
          vector<string> cov_fields;
          split_escaped_csv( cov_fields, line );
          vector<float> row;
          try
          {
            for( size_t i = 1; i < cov_fields.size(); ++i )
              row.push_back( std::stof( cov_fields[i] ) );
          }catch( std::exception & )
          {
            row.clear();
          }
          cov_rows.push_back( std::move(row) );
          continue;
        }//if( a coefficient covariance row )

        if( SpecUtils::icontains( line, "Full width half maximum (FWHM) follows equation" ) )
        {
          ResolutionFnctForm form = ResolutionFnctForm::kGadrasResolutionFcn;
          if( SpecUtils::icontains( line, "A0 + A1*sqrt" ) )
            form = ResolutionFnctForm::kConstantPlusSqrtEnergy;
          else if( SpecUtils::icontains( line, "/energy" ) )
            form = ResolutionFnctForm::kSqrtEnergyPlusInverse;
          else if( SpecUtils::icontains( line, "sqrt(" ) )
            form = ResolutionFnctForm::kSqrtPolynomial;

          int nlinecheck = 0;
          while( SpecUtils::safe_get_line(csvfile, line, max_line_length)
                && !SpecUtils::istarts_with(line, "Values")
                && (++nlinecheck < 15) )
          {
          }

          const auto read_values = []( const string &values_line ) -> vector<float> {
            vector<string> values_fields;
            split_escaped_csv( values_fields, values_line );
            vector<float> answer;
            for( size_t i = 1; i < values_fields.size(); ++i )
              answer.push_back( stof( values_fields[i] ) );
            return answer;
          };//read_values

          vector<float> fwhm_coefs, fwhm_uncerts;
          try
          {
            if( SpecUtils::istarts_with( line, "Values" ) )
              fwhm_coefs = read_values( line );
          }catch( std::exception & )
          {
            fwhm_coefs.clear();
          }

          if( SpecUtils::safe_get_line(csvfile, line, max_line_length) )
          {
            if( SpecUtils::istarts_with( line, "Uncertainties" ) )
            {
              try
              {
                fwhm_uncerts = read_values( line );
              }catch( std::exception & )
              {
              }
            }else
            {
              have_line = true;  //not part of the FWHM block; look at it again
            }
          }//if( another line )

          if( fwhm_uncerts.size() != fwhm_coefs.size() )
            fwhm_uncerts.clear();

          try
          {
            if( !fwhm_coefs.empty() )
              det->setFwhmCoefficients( fwhm_coefs, form, fwhm_uncerts );
          }catch( std::exception &e )
          {
            cerr << "parseInterSpecRelEffCsv: invalid FWHM: " << e.what() << endl;
          }

          continue;
        }//if( start of FWHM section of CSV file )

        const string setback = value_after( line, "Detector setback =" );
        if( !setback.empty() )
        {
          try
          {
            det->setDetectorSetback( PhysicalUnits::stringToDistance( setback ) );
          }catch( std::exception & )
          {
          }
          continue;
        }//if( setback line )

        const string geometry_xml = value_after( line, "# Detector geometry (CeeLo XML):" );
        if( !geometry_xml.empty() )
        {
          // A shape we cannot use is worse than none; the efficiency curve still stands.
          try
          {
            ceelo::GeometryDescriptor descriptor = ceelo::GeometryDescriptor::from_xml_string( geometry_xml );
            if( descriptor.problems().empty() )
              det->setGeometry( make_shared<const ceelo::GeometryDescriptor>( std::move(descriptor) ) );
          }catch( std::exception &e )
          {
            cerr << "parseInterSpecRelEffCsv: ignoring unusable detector geometry: " << e.what() << endl;
          }
          continue;
        }//if( geometry line )

        std::smatch range_matches;
        if( std::regex_search( line, range_matches, range_expression ) )
        {
          const float lowerEnergy = std::stof( range_matches[1] );
          const float upperEnergy = std::stof( range_matches[6] );
          det->setEnergyRange( lowerEnergy, upperEnergy );
          break;
        }
      }//while( getline )

      // The coefficient covariance, when it is all there and is a possible set of errors - else the
      //  per-coefficient uncertainties stand alone, as before it was written
      const size_t ncoef = coefs.size();
      const bool have_cov = (cov_rows.size() == ncoef)
                            && std::all_of( begin(cov_rows), end(cov_rows),
                                            [ncoef]( const vector<float> &r ){ return r.size() == ncoef; } );
      if( have_cov )
      {
        vector<float> cov;
        for( const vector<float> &row : cov_rows )
          cov.insert( end(cov), begin(row), end(row) );

        try
        {
          const shared_ptr<const DetectorEfficiencyUncert> prev = det->efficiencyUncert();
          auto uncert = prev ? make_shared<DetectorEfficiencyUncert>( *prev )
                             : make_shared<DetectorEfficiencyUncert>();
          uncert->setCoefficientCovariance( cov );
          det->setEfficiencyUncert( uncert );
        }catch( std::exception &e )
        {
          cerr << "parseInterSpecRelEffCsv: ignoring coefficient covariance: " << e.what() << endl;
        }
      }//if( have_cov )

      return det;
    }catch( std::exception &e )
    {
      cerr << "parseInterSpecRelEffCsv: invalid coefficients: " << e.what() << endl;
      return nullptr;
    }
  }//while( more lines )

  return nullptr;
}//parseInterSpecRelEffCsv(...)


std::shared_ptr<DetectorPeakResponse> DetectorPeakResponse::parseFromAppUrl( const std::string &url_query )
{
  // Unlike the in-app path (`InterSpec::handleAppUrl` -> `AppUtils::split_uri` ->
  //  `DrfSelect::handle_app_url_drf`), callers here hand us whatever the user had - a bare query
  //  string, or the whole URI copied out of a QR code.  Normalize both to the query string that
  //  `fromAppUrl` documents, so `--drf` on the command line takes either.
  string query = url_query;
  SpecUtils::trim( query );
  
  for( const string &scheme : { string("interspec://"), string("raddata://") } )
  {
    if( SpecUtils::istarts_with( query, scheme ) )
      query = query.substr( scheme.size() );
  }
  
  // "?" or, from a QR-alphanumeric URI, its escaped form.
  //
  // Only the separator between path and query is meant.  A '?' is in the escaped set, and the
  //  free-text fields (name, description) routinely hold one, so a bare query string can contain
  //  "%3F" inside a *value* - taking that as the separator would silently drop every field ahead
  //  of it.  What tells the two apart is that everything before a real separator is host/path,
  //  which carries no key/value punctuation.
  string::size_type q_pos = query.find( '?' );
  size_t q_len = 1;
  if( q_pos == string::npos )
  {
    const string::size_type esc_pos = SpecUtils::ifind_substr_ascii( query, "%3F" );
    if( esc_pos != string::npos )
    {
      const string before = query.substr( 0, esc_pos );
      const bool has_kv = (before.find('&') != string::npos)
                          || (before.find('=') != string::npos)
                          || (SpecUtils::ifind_substr_ascii(before, "%26") != string::npos)
                          || (SpecUtils::ifind_substr_ascii(before, "%3D") != string::npos);
      if( !has_kv )
      {
        q_pos = esc_pos;
        q_len = 3;
      }
    }//if( esc_pos != string::npos )
  }//if( no literal '?' )

  if( q_pos != string::npos )
    query = query.substr( q_pos + q_len );
  
  // A QR-alphanumeric URI escapes the separators too; `handleAppUrl` would have undone that for us.
  if( (query.find('&') == string::npos)
     && (SpecUtils::ifind_substr_ascii(query, "%26") != string::npos) )
    query = Wt::Utils::urlDecode( query );
  
  auto drf = make_shared<DetectorPeakResponse>();
  drf->fromAppUrl( query );
  assert( drf->isValid() );
  
  return drf;
}//shared_ptr<DetectorPeakResponse> parseFromAppUrl( const std::string &url_query )


std::string DetectorPeakResponse::toAppUrl() const
{
  // QR codes can hold:
  //  Numeric only: Max. 7,089 characters (0, 1, 2, 3, 4, 5, 6, 7, 8, 9)
  //  Alphanumeric: Max. 4,296 characters (0–9, A–Z [upper-case only], space, $, %, *, +, -, ., /, :)
  //  Binary/byte:  Max. 2,953 characters (8-bit bytes) (23624 bits)
  //
  // #toAppUrlQr escapes this string so the whole URI is QR-alphanumeric, so the budget that
  //  applies is the 4,296 one, measured in escaped characters (see `current_url_len`).  Leaves
  //  strlen("INTERSPEC://DRF/SPECIFY%3F") == 26 for the prefix, rounded up to 30.
  const size_t max_url_len = 4296 - 30;
  
  
  if( !isValid() )
    throw runtime_error( "Invalid DRF." );

  map<string,string> parts;

  // Use VER=2 for FarFieldAbsolute to indicate new absolute efficiency fields
  parts["VER"] = (m_geomType == EffGeometryType::FarFieldAbsolute) ? "2" : "1";

  if( !m_name.empty() )
    parts["NAME"] = url_encode( m_name, false );
  
  // An imported efficiency grid is a response, so it cannot travel either (see "DETGEOM" below);
  //  the receiver would otherwise read an import description for a detector that has no grid.
  string sent_desc = m_description;
  if( hasImportedGrid() )
    sent_desc += string(sent_desc.empty() ? "" : "  ") + "(Imported efficiency grid not included in this transfer.)";

  if( !sent_desc.empty() )
    parts["DESC"] = url_encode( sent_desc, false );

  if( (m_geomType == EffGeometryType::FarFieldIntrinsic) || (m_geomType == EffGeometryType::FarFieldAbsolute) || (m_detectorDiameter > 0.0) )
    parts["DIAM"] = SpecUtils::printCompact( m_detectorDiameter, 5 );

  if( m_detectorSetback > 0.0 )
    parts["SETBK"] = SpecUtils::printCompact( m_detectorSetback / PhysicalUnits::cm, 5 );

  // Never dropped to fit the QR budget: without it every efficiency is off by this factor.
  if( efficiencyMultiple() != 1.0 )
    parts["EMULT"] = SpecUtils::printCompact( efficiencyMultiple(), 8 );

  const DetectorEfficiencyCurve &eff = *m_efficiency;

  // We'll assume units are MeV, unless stated otherwise.
  const bool notKeV = (fabs(eff.energyUnits() - PhysicalUnits::keV) > 0.001);
  if( notKeV )
    parts["EUNIT"] = SpecUtils::printCompact( eff.energyUnits(), 4 );

  switch( eff.form() )
  {
    case EfficiencyFnctForm::kEnergyEfficiencyPairs:
    {
      const vector<EnergyEfficiencyPair> &eep = eff.energyEfficiencies();
      assert( eep.size() );

      parts["EFFT"] = "P";
      vector<float> energies, effs;

      for( size_t i = 0; i < eep.size(); ++i )
      {
        energies.push_back( eep[i].energy );
        effs.push_back( eep[i].efficiency );
      }

      parts["EFFX"] = to_url_flt_array( energies, 4 );
      parts["EFFY"] = to_url_flt_array( effs, 5 );
      break;
    }//case EfficiencyFnctForm::kEnergyEfficiencyPairs:

    case EfficiencyFnctForm::kFunctialEfficienyForm:
    {
      assert( eff.formula().size() );

      parts["EFFT"] = "F";
      parts["EFFE"] = url_encode( eff.formula(), false );
      break;
    }

    case EfficiencyFnctForm::kExpOfLogPowerSeries:
    {
      assert( eff.expOfLogPowerSeriesCoeffs().size() );

      parts["EFFT"] = "E";
      parts["EFFC"] = to_url_flt_array( eff.expOfLogPowerSeriesCoeffs(), 7 );
      if( !eff.expOfLogPowerSeriesUncerts().empty() )
        parts["EFFU"] = to_url_flt_array( eff.expOfLogPowerSeriesUncerts(), 7 );
      break;
    }

    case EfficiencyFnctForm::kNumEfficiencyFnctForms:
      assert( 0 );
      throw std::logic_error("m_efficiency form undefined");
      break;
  }//switch( eff.form() )

  
  switch( m_resolutionForm )
  {
    case ResolutionFnctForm::kGadrasResolutionFcn:
      parts["FWHMT"] = "GAD";
      break;
    case kSqrtEnergyPlusInverse:
      parts["FWHMT"] = "FRAM";
      break;
    case kConstantPlusSqrtEnergy:
      parts["FWHMT"] = "GENIE";
      break;
    case ResolutionFnctForm::kSqrtPolynomial:
      parts["FWHMT"] = "SQRTPOLY";
      break;
      
    case ResolutionFnctForm::kNumResolutionFnctForm:
      break;
  }//switch( m_resolutionForm )
  
  if( m_resolutionCoeffs.size() )
    parts["FWHMC"] = to_url_flt_array( m_resolutionCoeffs, 7 );
  
  if( m_resolutionUncerts.size() )
    parts["FWHMU"] = to_url_flt_array( m_resolutionUncerts, 7 );
  
  parts["ORIGIN"] = std::to_string( static_cast<int>(m_efficiencySource) );
  
  // The detector's physical shape, when it has one.  `geometry()` prefers an attached response's
  //  own descriptor, so this covers both a geometry-only DRF and an MC-characterized one.
  //
  // The Monte-Carlo response itself is deliberately NOT carried: it deflates to ~17 KB against a
  //  QR ceiling of a few thousand characters, so no encoding closes that gap.  The geometry is
  //  ~377 bytes deflated, which fits - and it is what lets the receiver re-run the
  //  characterization rather than start over from a flat disk.
  //
  // base32 rather than base45: base45's alphabet is the whole QR-alphanumeric set, including '%',
  //  ' ' and '+', so every one of those would need percent-escaping here - which costs more than
  //  its higher density returns.  See AppUtils::base32_encode.
  uint64_t hash_to_send = m_hash, parent_to_send = m_parentHash;
  
  //  An imported grid sends the user's (possibly edited) description of the detector.
  const shared_ptr<const ceelo::GeometryDescriptor> shape = geometryDisabled() ? nullptr : monteCarloGeometry();
#if( SpecUtils_ENABLE_URI_SPECTRA )
  const shared_ptr<const ceelo::GeometryDescriptor> geom = shape;
  if( geom )
  {
    try
    {
      const string xml = geom->to_xml_string();
      vector<uint8_t> deflated;
      SpecUtils::deflate_compress( xml.data(), xml.size(), deflated );
      parts["DETGEOM"] = AppUtils::base32_encode( deflated );
    }catch( std::exception &e )
    {
      // A shape we cannot encode must not cost the user the rest of the DRF.
      cerr << "toAppUrl: failed to encode detector geometry (" << e.what() << ") - omitting" << endl;
    }
  }//if( geom )
#else
  // Builds without SpecUtils' URI support cant compress the shape, so it isnt sent.
  const shared_ptr<const ceelo::GeometryDescriptor> geom = nullptr;
#endif //SpecUtils_ENABLE_URI_SPECTRA
  
  if( m_ceeloResponse || geometryDisabled() || (geom != shape) )
  {
    // `computeHash` folds in the response's content_hash when one is attached, and the geometry's
    //  XML otherwise (a switched-off one included, which is not sent) - so the hash this DRF carries
    //  describes something the receiver can never reproduce.  Since that hash is the sole
    //  de-duplication key for the "Previous" detector rows, send the identity of what is actually
    //  being sent, and record the real one as the parent so the lineage survives.
    DetectorPeakResponse reduced( *this );
    reduced.setDescription( sent_desc );
    reduced.setCeeloResponse( nullptr );
    // Deep copy: geometry() hands back a pointer that shares ownership with the response, which
    //  would keep the whole (~100 KB) response alive behind the detached DRF.
    reduced.setGeometry( geom ? make_shared<const ceelo::GeometryDescriptor>(*geom) : nullptr );
    
    hash_to_send = reduced.hashValue();
    parent_to_send = m_hash;
  }//if( m_ceeloResponse )
  
  if( hash_to_send )
    parts["HASH"] = std::to_string( hash_to_send );
  
  if( parent_to_send )
    parts["HASHP"] = std::to_string( parent_to_send );
  
  if( (fabs(m_lowerEnergy - m_upperEnergy) > 1.0) && (m_upperEnergy > 0.0) )
  {
    parts["LOWE"] = SpecUtils::printCompact( m_lowerEnergy, 4 );
    parts["HIGHE"] = SpecUtils::printCompact( m_upperEnergy, 4 );
  }
  
  if( m_createdUtc )
    parts["CREATED"] = std::to_string( m_createdUtc );
  
  if( m_lastUsedUtc )
    parts["LASTUSED"] = std::to_string( m_lastUsedUtc );
  
  switch( m_geomType )
  {
    case EffGeometryType::FarFieldIntrinsic:
      // We wont note this to keep backward compatibility
      break;

    case EffGeometryType::FarFieldAbsolute:
      parts["GEOM"] = "FAR-FIELD-ABSOLUTE";
      parts["ABDIST"] = SpecUtils::printCompact( m_absoluteEfficiencyDistance, 5 );
      // Only include air attenuation flag if false (true is default)
      if( !m_absEffCorrectForAirAtten )
        parts["ABAIR"] = "0";
      break;

    case EffGeometryType::FixedGeomTotalAct:
      parts["GEOM"] = "FIXED-TOTAL";
      parts["FIXGEOM"] = "1"; //Left-over from when fixed geometry was just a boolean - can be removed probably
      break;

    case EffGeometryType::FixedGeomActPerCm2:
      parts["GEOM"] = "FIXED-PER-CM2";
      break;

    case EffGeometryType::FixedGeomActPerM2:
      parts["GEOM"] = "FIXED-PER-M2";
      break;

    case EffGeometryType::FixedGeomActPerGram:
      parts["GEOM"] = "FIXED-PER-GRAM";
      break;
  }//switch( m_geomType )

  if( m_peakFitDetPrefs )
  {
    const string pfp_url = m_peakFitDetPrefs->toUrlQueryParts();
    if( !pfp_url.empty() )
      parts["PFP"] = url_encode( pfp_url, false );
  }

  const shared_ptr<const DetectorEfficiencyUncert> eff_uncert = eff.uncertainty();
  if( eff_uncert && !eff_uncert->isEmpty() )
    eff_uncert->toUrlParts( parts, "" );

  // "EFCC" is only meaningful for an equation curve - it is that curve's coefficient covariance - so
  //  it is not worth QR budget on any other form, where nothing would read it.
  if( eff.form() != EfficiencyFnctForm::kExpOfLogPowerSeries )
    parts.erase( "EFCC" );
  if( m_totalEfficiency && (m_totalEfficiency->form() != EfficiencyFnctForm::kExpOfLogPowerSeries) )
    parts.erase( "TEFCC" );

  // NOTE: "EFFU" (the legacy per-coefficient sigmas) is deliberately still written alongside "EFCC",
  //  even though it is the covariance's diagonal.  Dropping it looks like free space, but the decode
  //  cannot tell "it was dropped because EFCC carries it" from "this DRF never had one", so it would
  //  have to fabricate the field - and `computeHash` folds that field in, so a DRF shared by URL or
  //  QR would come back with a different identity than it was sent with.

  if( m_totalEfficiency )
  {
    m_totalEfficiency->toUrlParts( parts, "T" );

    // A formula needs url-encoding, same as "EFFE"
    if( parts.count("TEFE") )
      parts["TEFE"] = url_encode( parts["TEFE"], false );
  }//if( m_totalEfficiency )

  // The length that matters is the one that goes into the QR code, which is what #toAppUrlQr
  //  produces - so count the escaped size, not the raw one.  Keys and '&'/'=' are pure overhead
  //  here: '&' and '=' cost three characters each once escaped.
  auto current_url_len = [&parts]() -> size_t {
    size_t nchar = parts.size() ? (3 * ((2 * parts.size()) - 1)) : 0;  //the '&' and '=' separators
    for( const auto &p : parts )
      nchar += p.first.size() + url_encode( p.second, true ).size();
    return nchar;
  };//current_url_len(...)

  
  // Escaping costs three characters for every one outside "0-9 A-Z * - .", so prose is 3x its
  //  length here while coefficients (digits, '.', '-', '*', 'E') are free.  That lets a long
  //  description swallow the whole budget and push every covariance out of the cascade below -
  //  so cap its share first.  A description is cosmetic; a covariance is data.
  //  Truncation is of the *raw* text, on a UTF-8 boundary, then re-encoded - cutting the encoded
  //  string could leave a dangling "%2" and make the whole URL unparseable.
  if( parts.count("DESC") )
  {
    const size_t max_desc_len = max_url_len / 4;
    
    if( url_encode( parts["DESC"], true ).size() > max_desc_len )
    {
      string desc = m_description;
      
      // Each raw character costs url_encode(url_encode(c,false),true) characters; walk the string
      //  and keep what fits.
      size_t used = 0, nbytes = 0;
      for( size_t i = 0; i < desc.size(); ++i )
      {
        const string one( 1, desc[i] );
        const size_t cost = url_encode( url_encode( one, false ), true ).size();
        if( (used + cost) > max_desc_len )
          break;
        used += cost;
        nbytes += 1;
      }//for( size_t i = 0; i < desc.size(); ++i )
      
      SpecUtils::utf8_limit_str_size( desc, nbytes );
      
      if( desc.empty() )
        parts.erase( "DESC" );
      else
        parts["DESC"] = url_encode( desc, false );
    }//if( the description is using more than its share )
  }//if( parts.count("DESC") )
  
  
  auto combine_parts = [&parts]() -> string {
    string answer;
    for( const auto &p : parts )
      answer += (answer.size() ? "&" : "") + p.first + "=" + p.second;
    
    /*
     //If we wanted to check if it was QR ASCII
    for( const auto &p : parts )
    {
      //0–9, A–Z [upper-case only], space, $, %, *, +, -, ., /, :
      const string allowed = "0123456789ABCDEFGHIJKLMNOPQRSTUVWXYZ $%*+-./:";
      for( auto c : parts.first )
      {
        assert( allowed.find(c) != string::npos );
      }
      
      for( auto c : parts.second )
      {
        assert( allowed.find(c) != string::npos );
      }
    }//for( const auto &p : parts )
    */
    
    return answer;
  };//
  
  
  //  For the DRFs I have, as of 20220408, they all come in under 1000 bytes, so we wont really
  //  usually need to shorten things, but we'll add this code in anyway
  
  if( current_url_len() < max_url_len )
    return combine_parts();
  
  // Remove part of URL, and return if now short engough
  auto remove_part = [&parts,&current_url_len,max_url_len]( const string &part ) -> bool {
    if( parts.count(part) )
      parts.erase( part );
    
    return (current_url_len() < max_url_len);
  };//remove_part
  
  // The new (20260610) optional additions get dropped before anything that
  //  was previously kept.
  // First the total-efficiency uncertainty...
  remove_part("TEFUC");
  remove_part("TEFUE");
  if( remove_part("TEFUL") )
    return combine_parts();

  // ...then the full-energy node covariance (usually the largest payload)...
  remove_part("EFUC");
  remove_part("EFUE");
  if( remove_part("EFUL") )
    return combine_parts();

  // ...then the equation's own coefficient covariance.  It goes after the node covariance (and costs
  //  about a third as much) because for an equation curve it is the authoritative uncertainty, while
  //  the node covariance is the fallback for the other representations.  It goes BEFORE the
  //  total-efficiency curve so that adding it cannot cost a DRF the cascade-summing input it used to
  //  keep.  "EFFU" is written alongside it, so the per-coefficient sigmas survive this.
  if( remove_part("EFCC") )
    return combine_parts();

  // ...then the total-efficiency curve itself (and the coefficient covariance of ITS curve, which is
  //  meaningless without it).
  remove_part("TEFCC");
  remove_part("TEFT");
  remove_part("TEFX");
  remove_part("TEFY");
  remove_part("TEFE");
  remove_part("TEFC");
  remove_part("TEFU");   //the total curve's per-coefficient sigmas; nothing to describe without it
  if( remove_part("TEUNIT") )
    return combine_parts();

  // PeakFitDetPrefs is optional metadata - drop first of the pre-existing parts
  if( remove_part("PFP") )
    return combine_parts();

  // ...then the detector's shape.  It goes after the covariances (it is smaller than either, and
  //  more useful - it is what lets the receiver regenerate a Monte-Carlo response) but before
  //  everything that was in the URL before it existed, so adding it can never cost a DRF a field
  //  that used to survive.
  if( remove_part("DETGEOM") )
    return combine_parts();

  if( remove_part("LASTUSED") )
    return combine_parts();

  if( remove_part("SETBK") )
    return combine_parts();


  if( remove_part("ORIGIN") )
    return combine_parts();
  
  if( remove_part("HASHP") )
    return combine_parts();
  
  if( remove_part("CREATED") )
    return combine_parts();
  
  remove_part("LOWE");
  if( remove_part("HIGHE") )
    return combine_parts();
  
  if( remove_part("HASH") )
    return combine_parts();
  
  // TODO: try to remove as little of the description as possible... but shorten the string
  //       before URL encoding so you dont have hanging encoding (e.g., "%2" would make things
  //       invalid)
  if( remove_part("DESC") )
    return combine_parts();

  if( remove_part("FWHMU") )
    return combine_parts();
  
  if( remove_part("EFFU") )
    return combine_parts();
  
  remove_part("FWHMT");
  if( remove_part("FWHMC") )
    return combine_parts();
  
  if( remove_part("NAME") )
    return combine_parts();
  
  throw runtime_error( "toAppUrl: Unable to shorten information enough" );
  
  return "";
}//std::string toAppUrl() const


std::string DetectorPeakResponse::toAppUrlQr() const
{
  // Nayuki's encoder picks one segment mode for the whole text (QrSegment::makeSegments): unless
  //  every character is QR-alphanumeric it falls back to a single byte-mode segment at 8 bits per
  //  character instead of 5.5.  So the scheme is upper-cased and the '?' is written "%3F" - both
  //  are undone by the single `Wt::Utils::urlDecode` that `InterSpec::handleAppUrl` does before
  //  `AppUtils::split_uri` ever sees the URI, and `split_uri`/`query_str_key_values` match the
  //  host and path case-insensitively.
  //
  // That same decode is why the query is escaped here rather than by the callers: it removes
  //  exactly one layer, so this must add exactly one.  `toAppUrl` percent-encodes individual
  //  values already, and escaping again is what turns that inner "%20" into "%2520" so it survives
  //  as "%20" - which is the form `fromAppUrl` expects.  Older builds therefore read this URI
  //  unchanged, and a URI from an older build still reads here.
  return "INTERSPEC://DRF/SPECIFY%3F" + url_encode( toAppUrl(), true );
}//std::string toAppUrlQr() const


void DetectorPeakResponse::fromAppUrl( std::string url_query )
{
  map<string,string> parts = AppUtils::query_str_key_values( url_query );

  if( !parts.count("VER") )
    throw runtime_error( "fromAppUrl: missing 'VER'" );

  const string &ver = parts["VER"];
  if( (ver != "1") && (ver != "2") )
    throw runtime_error( "fromAppUrl: invalid 'VER' (expected 1 or 2, got '" + ver + "')" );
  
  string name, desc, eqn;
  float detectorDiameter = 0.0, efficiencyEnergyUnits = 1.0;
  EfficiencyFnctForm eff_form;
  vector<EnergyEfficiencyPair> energyEfficiencies;
  std::function<float(float)> efficiencyFcn;
  vector<float> expOfLogPowerSeriesCoeffs, expOfLogPowerSeriesUncerts;
  ResolutionFnctForm resolutionForm = ResolutionFnctForm::kNumResolutionFnctForm;
  vector<float> resolutionCoeffs, resolutionUncerts;
  DrfSource drf_source = DrfSource::UnknownDrfSource;
  uint64_t hash = 0, parent_hash = 0;
  int64_t createdUtc = 0, lastUsedUtc = 0;
  double lowerEnergy = 0.0, upperEnergy = 0.0;
  //bool fixedGeometry = false;
  EffGeometryType geom_type = EffGeometryType::FarFieldIntrinsic;
  double absoluteEfficiencyDistance = 0.0;
  bool absEffCorrectForAirAtten = true;
  
  if( parts.count("NAME") )
    name = parts["NAME"];
  
  if( parts.count("DESC") )
    desc = parts["DESC"];

  // `toAppUrl` url-encodes these, so undo the whole encoding rather than just the spaces.  Only
  //  "%20" used to be undone, which meant a detector named "Det A&B" came back called
  //  "Det A%26B" - and a name is hashed, so it came back a different detector too.  Decoding is
  //  backward compatible: "%20" still becomes a space, every other escape now also survives.
  name = Wt::Utils::urlDecode( name );
  SpecUtils::trim( name );

  desc = Wt::Utils::urlDecode( desc );
  SpecUtils::trim( desc );

  if( parts.count("FIXGEOM") )
  {
    // This is vestigial code that can probably be deleted - it was only used between
    //  20230916 and 20231010 on development builds (maybe it also on a released Android version?)
    const string &v = parts["FIXGEOM"];
    if( (v != "0") && (v != "1")
       && !SpecUtils::iequals_ascii(v, "true")
       && !SpecUtils::iequals_ascii(v, "false") )
      throw runtime_error( "fromAppUrl: FIXGEOM not boolean." );
     
    if( (v == "1") || SpecUtils::iequals_ascii(v, "true") )
      geom_type = EffGeometryType::FixedGeomTotalAct;
  }//if( parts.count("FIXGEOM") )
  
  if( parts.count("GEOM") )
  {
    const string &v = parts["GEOM"];
    if( SpecUtils::iequals_ascii(v, "FAR-FIELD") )
      geom_type = EffGeometryType::FarFieldIntrinsic;
    else if( SpecUtils::iequals_ascii(v, "FAR-FIELD-ABSOLUTE") )
      geom_type = EffGeometryType::FarFieldAbsolute;
    else if( SpecUtils::iequals_ascii(v, "FIXED-TOTAL") )
      geom_type = EffGeometryType::FixedGeomTotalAct;
    else if( SpecUtils::iequals_ascii(v, "FIXED-PER-CM2") )
      geom_type = EffGeometryType::FixedGeomActPerCm2;
    else if( SpecUtils::iequals_ascii(v, "FIXED-PER-M2") )
      geom_type = EffGeometryType::FixedGeomActPerM2;
    else if( SpecUtils::iequals_ascii(v, "FIXED-PER-GRAM") )
      geom_type = EffGeometryType::FixedGeomActPerGram;
    else
      throw runtime_error( "fromAppUrl: invalid GEOM field: '" + v + "'" );
  }//if( parts.count("GEOM") )

  // Parse absolute efficiency parameters if applicable
  if( geom_type == EffGeometryType::FarFieldAbsolute )
  {
    if( !parts.count("ABDIST") )
      throw runtime_error( "fromAppUrl: missing required ABDIST component for FAR-FIELD-ABSOLUTE" );

    if( !(stringstream(parts["ABDIST"]) >> absoluteEfficiencyDistance) || (absoluteEfficiencyDistance < 0.0) )
      throw runtime_error( "fromAppUrl: invalid ABDIST component (must be >= 0)" );

    // ABAIR defaults to true (1), only present if false (0)
    if( parts.count("ABAIR") )
    {
      const string &v = parts["ABAIR"];
      if( (v == "0") || SpecUtils::iequals_ascii(v, "false") )
        absEffCorrectForAirAtten = false;
      else if( (v == "1") || SpecUtils::iequals_ascii(v, "true") )
        absEffCorrectForAirAtten = true;
      else
        throw runtime_error( "fromAppUrl: invalid ABAIR component: '" + v + "'" );
    }
  }//if( geom_type == EffGeometryType::FarFieldAbsolute )

  //if( !parts.count("DIAM") && !fixedGeometry )
  if( !parts.count("DIAM") && ((geom_type == EffGeometryType::FarFieldIntrinsic) || (geom_type == EffGeometryType::FarFieldAbsolute)) )
    throw runtime_error( "fromAppUrl: missing required DIAM component" );
  
  if( parts.count("DIAM") )
  {
    if( !(stringstream(parts["DIAM"]) >> detectorDiameter) || (detectorDiameter <= 0.0) )
      throw runtime_error( "fromAppUrl: invalid DIAM component" );
  }else
  {
    detectorDiameter = 0.0;
  }//if( parts.count("DIAM") )

  double detectorSetback = 0.0;
  if( parts.count("SETBK") )
  {
    if( !(stringstream(parts["SETBK"]) >> detectorSetback) || (detectorSetback < 0.0) )
      throw runtime_error( "fromAppUrl: invalid SETBK component" );
    detectorSetback *= PhysicalUnits::cm;
  }//if( parts.count("SETBK") )

  double efficiency_multiple = 1.0;
  if( parts.count("EMULT") )
  {
    if( !(stringstream(parts["EMULT"]) >> efficiency_multiple)
        || !(efficiency_multiple > 0.0) || !std::isfinite(efficiency_multiple) )
      throw runtime_error( "fromAppUrl: invalid EMULT component" );
  }//if( parts.count("EMULT") )

  if( parts.count("EUNIT") )
  {
    if( !(stringstream(parts["EUNIT"]) >> efficiencyEnergyUnits) || (efficiencyEnergyUnits <= 0.0) )
      throw runtime_error( "fromAppUrl: invalid EUNIT component" );
  }
  
  if( !parts.count("EFFT") )
    throw runtime_error( "fromAppUrl: missing required EFFT component" );
  
  
  SpecUtils::to_upper_ascii( parts["EFFT"] );
  if( parts["EFFT"] == "P" )
  {
    eff_form = EfficiencyFnctForm::kEnergyEfficiencyPairs;
  
    if( !parts.count("EFFX") || !parts.count("EFFY") )
      throw runtime_error( "fromAppUrl: missing required EFFX or EFFY component for Eff Pair" );
      
    const vector<float> x = from_url_flt_array( parts["EFFX"] );
    const vector<float> y = from_url_flt_array( parts["EFFY"] );
    
    if( (x.size() < 2) || (x.size() != y.size()) )
      throw runtime_error( "fromAppUrl: missing required EFFX or EFFY component for Eff Pair" );
    
    for( size_t i = 0; i < x.size(); ++i )
    {
      EnergyEfficiencyPair p;
      p.energy = x[i];
      p.efficiency = y[i];
      energyEfficiencies.push_back( p );
    }
  }else if( parts["EFFT"] == "F" )
  {
    eff_form = EfficiencyFnctForm::kFunctialEfficienyForm;
    
    if( !parts.count("EFFE") )
      throw runtime_error( "fromAppUrl: missing required EFFE component for Eff Eqn" );
    
    // url-encoded by `toAppUrl` - a formula is full of characters that are not URL-safe ('+',
    //  '/', '^'), so without this the expression handed to FormulaWrapper is still escaped.
    eqn = Wt::Utils::urlDecode( parts["EFFE"] );
    
    try
    {
      const bool isMeV = (efficiencyEnergyUnits > 10.0f);
      // Use the just-parsed `eqn`, not m_efficiencyFormula, which is still empty here (it is only
      //  assigned from `eqn` later, ~line 2268) - building the wrapper from the empty member
      //  silently produced an invalid efficiency function.
      auto expression = std::make_shared<FormulaWrapper>( eqn, isMeV );
      efficiencyFcn = [expression]( float energy ) -> float {
        return expression->efficiency( energy );
      };
    }catch( std::exception &e )
    {
      throw runtime_error( "fromAppUrl: Invalid detector efficiency formula: " + string(e.what()) );
    }
  }else if( parts["EFFT"] == "E" )
  {
    eff_form = EfficiencyFnctForm::kExpOfLogPowerSeries;
    
    if( !parts.count("EFFC") )
      throw runtime_error( "fromAppUrl: missing EFFC for " );
      
    if( !parts.count("EFFC") )
      throw runtime_error( "fromAppUrl: missing required EFFC component for Eff Series" );
      
    expOfLogPowerSeriesCoeffs = from_url_flt_array( parts["EFFC"] );
    if( expOfLogPowerSeriesCoeffs.empty() )
      throw runtime_error( "fromAppUrl: invalid EFFC component for Eff Series" );
    
    if( parts.count("EFFU") )
    {
      expOfLogPowerSeriesUncerts = from_url_flt_array( parts["EFFU"] );
      if( !expOfLogPowerSeriesUncerts.empty() )
      {
        if( expOfLogPowerSeriesUncerts.size() != expOfLogPowerSeriesCoeffs.size() )
          throw runtime_error( "fromAppUrl: EFFC and EFFU are different lengths" );
      }
    }
  }else
  {
    throw runtime_error( "fromAppUrl: invalid EFFT value: " + parts["EFFT"]  );
  }
  
                              
  if( parts.count("FWHMT") )
  {
    if( parts["FWHMT"] == "GAD" )
    {
      resolutionForm = ResolutionFnctForm::kGadrasResolutionFcn;
    }else if( parts["FWHMT"] == "FRAM" )
    {
      resolutionForm = ResolutionFnctForm::kSqrtEnergyPlusInverse;
    }else if( parts["FWHMT"] == "GENIE" )
    {
      resolutionForm = ResolutionFnctForm::kConstantPlusSqrtEnergy;
    }else if( parts["FWHMT"] == "SQRTPOLY" )
    {
      resolutionForm = ResolutionFnctForm::kSqrtPolynomial;
    }else
    {
      throw runtime_error( "fromAppUrl: invalid FWHMT value '" + parts["FWHMT"] + "'" );
    }
    
    resolutionCoeffs = from_url_flt_array( parts["FWHMC"] );
            
    if( parts.count("FWHMU") )
      resolutionUncerts = from_url_flt_array( parts["FWHMU"] );
      
    if( resolutionUncerts.size() && (resolutionUncerts.size() != resolutionCoeffs.size()) )
       throw runtime_error( "fromAppUrl: FWHMC and FWHMU different lengths" );
      
    bool invalidNumCoef = false;
    switch( resolutionForm )
    {
      case ResolutionFnctForm::kGadrasResolutionFcn:
      case ResolutionFnctForm::kSqrtEnergyPlusInverse:
        invalidNumCoef = (resolutionCoeffs.size() != 3);
         
        break;
        
      case ResolutionFnctForm::kConstantPlusSqrtEnergy:
        invalidNumCoef = (resolutionCoeffs.size() != 2);
         break;
        
      case ResolutionFnctForm::kSqrtPolynomial:
        invalidNumCoef = (resolutionCoeffs.size() < 2);
        break;
       
      case ResolutionFnctForm::kNumResolutionFnctForm:
        break;
    }//switch( resolutionForm )
    
    if( invalidNumCoef )
      throw runtime_error( "fromAppUrl: invalid number resolution coefs" );
  }//if( parts.count("FWHMT") )
      
  if( parts.count("ORIGIN") )
  {
    int val;
    if( !(stringstream(parts["ORIGIN"]) >> val) )
      throw runtime_error( "fromAppUrl: ORIGIN must be an integer value." );

    // Validate `val` against the DrfSource enumerators *before* casting.  Casting
    //  an out-of-range int to the enum is undefined behavior (UBSan flags it),
    //  even though every valid case is handled below - a single 'default:throw'
    //  after the cast is too late.
    switch( val )
    {
      case static_cast<int>(DrfSource::UnknownDrfSource):
      case static_cast<int>(DrfSource::DefaultGadrasDrf):
      case static_cast<int>(DrfSource::UserAddedGadrasDrf):
      case static_cast<int>(DrfSource::UserAddedRelativeEfficiencyDrf):
      case static_cast<int>(DrfSource::DefaultRelativeEfficiencyDrf):
      case static_cast<int>(DrfSource::UserImportedIntrisicEfficiencyDrf):
      case static_cast<int>(DrfSource::UserImportedGadrasDrf):
      case static_cast<int>(DrfSource::UserSpecifiedFormulaDrf):
      case static_cast<int>(DrfSource::UserCreatedDrf):
      case static_cast<int>(DrfSource::FromSpectrumFileDrf):
      case static_cast<int>(DrfSource::IsocsEcc):
      case static_cast<int>(DrfSource::AngleOutx):
      case static_cast<int>(DrfSource::UserImportedEfficiencyCsvDrf):
      case static_cast<int>(DrfSource::GadrasDetectorDatOnly):
      case static_cast<int>(DrfSource::CharacterizationParFile):
        drf_source = static_cast<DrfSource>( val );
        break;

      default:
        throw runtime_error( "fromAppUrl: invalid ORIGIN value." );
    }//switch( val )
  }//if( parts.count("ORIGIN") )
       
  if( parts.count("HASH") )
  {
     if( !(stringstream(parts["HASH"]) >> hash) )
       throw runtime_error( "fromAppUrl: HASH not an integer." );
  }//if( parts.count("HASH") )
       
  if( parts.count("HASHP") )
  {
    if( !(stringstream(parts["HASHP"]) >> parent_hash) )
      throw runtime_error( "fromAppUrl: HASHP not an integer." );
  }//if( parts.count("HASH") )
    
  if( parts.count("CREATED") )
  {
    if( !(stringstream(parts["CREATED"]) >> createdUtc) )
      throw runtime_error( "fromAppUrl: CREATED not an integer." );
  }//if( parts.count("CREATED") )
       
  if( parts.count("LASTUSED") )
  {
    if( !(stringstream(parts["LASTUSED"]) >> lastUsedUtc) )
      throw runtime_error( "fromAppUrl: LASTUSED not an integer." );
  }//if( parts.count("LASTUSED") )
  
  if( parts.count("LOWE") )
  {
    if( !(stringstream(parts["LOWE"]) >> lowerEnergy) )
      throw runtime_error( "fromAppUrl: LOWE not an float." );
  }
  
  if( parts.count("HIGHE") )
  {
    if( !(stringstream(parts["HIGHE"]) >> upperEnergy) )
      throw runtime_error( "fromAppUrl: HIGHE not an float." );
      
    // We wont actually check this, as its not required to be isValid()
    //if( upperEnergy < lowerEnergy )
    //  throw runtime_error( "fromAppUrl: HIGHE is lower than LOWE." );
  }
 
  // We should be good to go here
  m_name = name;
  m_description = desc;
       
  m_detectorDiameter = detectorDiameter;
  m_detectorSetback = detectorSetback;

  // Assemble the efficiency curve from the parsed representation, plus its
  //  optional uncertainty ("EFUE"/"EFUC"/"EFUL" node covariance, "EFCC" coefficient covariance).
  {
    // Nothing is inferred here: what the URL carried is what the DRF gets, so a shared detector comes
    //  back with the same content - and therefore the same `hashValue()` - as it was sent with.
    const shared_ptr<DetectorEfficiencyUncert> uncert
        = DetectorEfficiencyUncert::fromUrlParts( parts, "" );

    std::shared_ptr<DetectorEfficiencyCurve> eff = std::make_shared<DetectorEfficiencyCurve>();
    eff->setRawFields( eff_form, efficiencyEnergyUnits, energyEfficiencies, eqn,
                       expOfLogPowerSeriesCoeffs, expOfLogPowerSeriesUncerts );
    eff->setUncertainty( uncert );
    m_efficiency = eff;
  }

  m_resolutionForm = resolutionForm;
  m_resolutionCoeffs = resolutionCoeffs;
  m_resolutionUncerts = resolutionUncerts;
       
  m_efficiencySource = drf_source;
       
  m_hash = hash;
  m_parentHash = parent_hash;
  m_createdUtc = createdUtc;
  m_lastUsedUtc = lastUsedUtc;
       
  m_lowerEnergy = lowerEnergy;
  m_upperEnergy = upperEnergy;

  m_geomType = geom_type;
  m_absoluteEfficiencyDistance = absoluteEfficiencyDistance;
  m_absEffCorrectForAirAtten = absEffCorrectForAirAtten;

  // A URL never carries a response, so any this object held described some other detector.
  assignCeeloResponse( nullptr );
  m_efficiencyMultiple = (efficiency_multiple != 1.0) ? std::optional<double>( efficiency_multiple )
                                                      : std::nullopt;

  if( parts.count( "PFP" ) )
  {
    const string pfp_data = Wt::Utils::urlDecode( parts["PFP"] );
    const map<string,string> pfp_parts = AppUtils::query_str_key_values( pfp_data );
    auto prefs = make_shared<PeakFitDetPrefs>();
    prefs->fromUrlQueryParts( pfp_parts );
    m_peakFitDetPrefs = prefs;
  }else
  {
    m_peakFitDetPrefs.reset();
  }

  // The detector's physical shape, if the sender had one.  Absent for every URL made before this
  //  existed, and by an older build that dropped it in its shortening cascade - so a missing key
  //  is simply a DRF that does not know its shape, never an error.  (A switched-off one is not sent.)
  m_geometry.reset();
  m_geometryDisabled = false;
  if( parts.count("DETGEOM") )
  {
#if( SpecUtils_ENABLE_URI_SPECTRA )
    try
    {
      const vector<uint8_t> deflated = AppUtils::base32_decode( parts["DETGEOM"] );
      if( deflated.empty() )
        throw runtime_error( "empty payload" );
      
      string xml;
      vector<uint8_t> mutable_copy( deflated );  //deflate_decompress takes a non-const pointer
      SpecUtils::deflate_decompress( mutable_copy.data(), mutable_copy.size(), xml );
      
      // `GeometryDescriptor::from_xml_string` throws rapidxml::parse_error for malformed XML,
      //  which derives from std::exception but NOT std::runtime_error - so catch broadly.
      ceelo::GeometryDescriptor descriptor = ceelo::GeometryDescriptor::from_xml_string( xml );
      
      // The codec is fully permissive: "<CeeLoGeometry><Detector/></CeeLoGeometry>" parses into a
      //  nonsense descriptor.  A shape we cannot use is worse than none, but the efficiency curve
      //  is still worth having, so drop the geometry rather than failing the whole import.
      if( descriptor.problems().empty() )
        m_geometry = make_shared<const ceelo::GeometryDescriptor>( std::move(descriptor) );
      else
        cerr << "fromAppUrl: ignoring unusable detector geometry" << endl;
    }catch( std::exception &e )
    {
      cerr << "fromAppUrl: failed to decode detector geometry (" << e.what() << ") - ignoring" << endl;
    }
#else
    cerr << "fromAppUrl: this build cant decompress the detector geometry - ignoring it" << endl;
#endif //SpecUtils_ENABLE_URI_SPECTRA
  }//if( parts.count("DETGEOM") )

  // `toAppUrl` url-encodes "TEFE" after DetectorEfficiencyCurve::toUrlParts writes it, so undo
  //  that here - fromUrlParts takes the formula verbatim.
  if( parts.count("TEFE") )
    parts["TEFE"] = Wt::Utils::urlDecode( parts["TEFE"] );

  // Optional total efficiency ("TEFT"/etc keys); returns nullptr if absent.
  //  (The full-energy efficiency uncertainty was applied to m_efficiency above.)
  m_totalEfficiency = DetectorEfficiencyCurve::fromUrlParts( parts, "T" );

  if( !isValid() )
    throw runtime_error( "fromAppUrl: DRF is invalid - even though it shouldnt be - logic error in this function." );
}//void fromAppUrl( std::string url_query )


DetectorPeakResponse::EccParseResult
  DetectorPeakResponse::parseEccFile( std::istream &input )
{
  /*
   SGI_template: SPHERE
   ISOCS_file_name: PointSource.gis
   Detector_name: UserDetectorName
   Collimator_name: no_collimator

   Convrgence_[%]: 1.0000
   Test_description:
   Comment:
   Date_Time: Tue_Sep_19_16:30:38_2023
   Source_area_cm2:  3.14159e-4
   Source_grams:  5.23599e-9
   keV_eff_%err_effw_%cnvrg(i)_%cnvrg(i-1)_pntsN:    45.00    1.07165e-4   15.0    5.61115e-13   -0.000001   -0.000003     1022
   keV_eff_%err_effw_%cnvrg(i)_%cnvrg(i-1)_pntsN:    60.00    1.64972e-4   10.0    8.63793e-13   -0.000000   -0.000003     1022
   keV_eff_%err_effw_%cnvrg(i)_%cnvrg(i-1)_pntsN:    80.00    1.97791e-4   10.0    1.03563e-12   -0.000001   -0.000002     1022
   ...
   */
  
  // Per-point uncertainties: the %err column is a correlated baseline
  //  uncertainty; the %cnvrg(i) column is an (uncorrelated) Monte-Carlo
  //  convergence uncertainty.  Both are stored as fractional 1-sigma values,
  //  aligned by index with `energy_efficiencies`.
  string line;
  vector<float> uncert_energies, baseline_frac, convergence_frac;
  vector<EnergyEfficiencyPair> energy_efficiencies;
  
  double source_area = 0.0, source_mass = 0.0;
  string det_name, ISOCS_fname, coll_name, test_desc, comment, date_time, src_area, src_grams;
  
  while( SpecUtils::safe_get_line( input, line, 8192 ) )
  {
    SpecUtils::trim( line );
    
    string label;
    const size_t label_pos = line.find(':');
    if( label_pos != string::npos )
    {
      label = line.substr(0, label_pos);
      line = line.substr( label_pos + 1 );
      SpecUtils::trim( line );
    }
    
    if( SpecUtils::istarts_with(label, "Detector_name") )
    {
      det_name = line;
    }else if( SpecUtils::istarts_with(label, "ISOCS_file_name") )
    {
      ISOCS_fname = line;
    }else if( SpecUtils::istarts_with(label, "Collimator_name") )
    {
      if( line != "no_collimator" )
        coll_name = line;
    }else if( SpecUtils::istarts_with(label, "Test_description") )
    {
      test_desc = line;
    }else if( SpecUtils::istarts_with(label, "Comment") )
    {
      comment = line;
    }else if( SpecUtils::istarts_with(label, "Date_Time") )
    {
      date_time = line;
    }else if( SpecUtils::istarts_with(label, "Source_area_cm2") )
    {
      src_area = line + " cm2";  //It looks like "Source_area_cm2" is always used, so we can assume cm2 always.
    }else if( SpecUtils::istarts_with(label, "Source_grams") )
    {
      src_grams = line + " g";
    }else if( SpecUtils::istarts_with(label, "keV_eff_%err") )
    {
      // line == "45.00    1.07165e-4   15.0    5.61115e-13   -0.000001   -0.000003     1022"
      vector<float> values;
      if( !SpecUtils::split_to_floats( line, values ) )
        cerr << "Warning: didnt parse ECC line entirely to floats: '" << line << "'" << endl;
      if( values.size() != 7 )
        cerr << "Warning: didnt parse ECC line to 7 floats: '" << line << "' (got " << values.size()
             << " floats)" << endl;
      
      if( values.size() > 3 )
      {
        EnergyEfficiencyPair ene_eff;
        ene_eff.energy = values[0];
        ene_eff.efficiency = values[1];
        energy_efficiencies.push_back( ene_eff );
        
        if( ene_eff.energy <= 10.0 ) //ISOCS only goes down to 45 keV, but we'll be generous
          throw runtime_error( "parseEccFile: energy <10 keV (" + to_string(ene_eff.energy) + ")" );
        if( ene_eff.energy > 8000.0 ) //ISOCS only goes up to 7 MeV, but we'll be generous
          throw runtime_error( "parseEccFile: energy >8 MeV (" + to_string(ene_eff.energy) + ")" );
        
        if( (ene_eff.efficiency < 0.0) || IsNan(ene_eff.efficiency) || IsInf(ene_eff.efficiency) )
          throw runtime_error( "parseEccFile: efficiency <0 ("
                              + to_string(ene_eff.efficiency) + " at " + to_string(ene_eff.energy)
                              + " keV)" );

        // %err (values[2]) and %cnvrg(i) (values[4]) are percentages; convert
        //  to fractional 1-sigma.  (The old code used 0.001f here, which was
        //  10x too small.)
        float base_frac = 0.01f * values[2];
        if( (base_frac < 0.0f) || IsNan(base_frac) || IsInf(base_frac) )
          base_frac = 0.0f;

        float conv_frac = 0.0f;
        if( values.size() > 4 )
        {
          conv_frac = 0.01f * std::fabs( values[4] );
          if( IsNan(conv_frac) || IsInf(conv_frac) )
            conv_frac = 0.0f;
        }

        uncert_energies.push_back( ene_eff.energy );
        baseline_frac.push_back( base_frac );
        convergence_frac.push_back( conv_frac );
      }//if( values.size() > 3 )
    }//if( label is some value ) / else if( ... )
  }//while( SpecUtils::safe_get_line( input, line, 8192 ) )
  
  if( energy_efficiencies.size() < 4 )
    throw runtime_error( "parseEccFile: not enough energy efficiency pairs found." );
  
  // Make sure efficiency points are sorted - even though they already should be.
  std::sort( begin(energy_efficiencies), end(energy_efficiencies),
    []( const EnergyEfficiencyPair &lhs, const EnergyEfficiencyPair &rhs) -> bool {
    return lhs.energy < rhs.energy;
  } );
  
  shared_ptr<DetectorPeakResponse> answer = make_shared<DetectorPeakResponse>();
  answer->m_name = det_name;
  if( !ISOCS_fname.empty() )
    answer->m_name += (answer->m_name.empty() ? "" : " - ") + ISOCS_fname;
  if( !coll_name.empty() )
    answer->m_name += (answer->m_name.empty() ? "" : " - ") + coll_name;
  
  answer->m_description = comment;
  if( !test_desc.empty() )
    answer->m_description += (answer->m_description.empty() ? "" : ". ") + test_desc;
  //if( !date_time.empty() )
  //  answer->m_description += (answer->m_description.empty() ? "" : " - ") + date_time;
  if( !src_area.empty() )
  {
    try
    {
      //Ex. "300 cm2"
      // Instead we could use regex from PhysicalUnits to extract the number.
      const size_t pos = src_area.find("cm2");
      if( pos == string::npos )
        throw runtime_error( "no 'cm2' in src area string." );
      const string number = SpecUtils::trim_copy( src_area.substr(0,pos) );
      
      if( !SpecUtils::parse_double( number.c_str(), number.length(), source_area ) )
        throw runtime_error( "Failed to parse '" + number + "' as a number." );
      
      source_area *= PhysicalUnits::cm2;
    }catch( std::exception &e )
    {
      cerr << "Failed to interpret '" << src_area << "' as a surface area: " << e.what() << "." << endl;
    }
    
    answer->m_description += (answer->m_description.empty() ? "" : ". Src area: ") + src_area;
  }
  if( !src_grams.empty() )
  {
    try
    {
      source_mass = PhysicalUnits::stringToMass( src_grams );
    }catch( std::exception &e )
    {
      cerr << "Failed to interpret '" << src_grams << "' as a mass: " << e.what() << "." << endl;
    }
    answer->m_description += (answer->m_description.empty() ? "" : ". Src mass: ") + src_grams;
  }
  
  answer->m_detectorDiameter = 0.0f;
  {
    std::shared_ptr<DetectorEfficiencyCurve> eff = std::make_shared<DetectorEfficiencyCurve>();
    eff->setFromPairs( energy_efficiencies, static_cast<float>(PhysicalUnits::keV) );
    answer->m_efficiency = eff;
  }
  answer->m_resolutionForm = ResolutionFnctForm::kNumResolutionFnctForm;
  answer->m_efficiencySource = DrfSource::IsocsEcc;
  answer->m_flags = 0;
  answer->m_lowerEnergy = energy_efficiencies.front().energy;
  answer->m_upperEnergy = energy_efficiencies.back().energy;
  answer->m_createdUtc = std::time(nullptr);
  answer->m_lastUsedUtc = answer->m_createdUtc;
  answer->m_geomType = EffGeometryType::FixedGeomTotalAct;
  answer->m_parentHash = 0;

  // Attach a default (fully-correlated) efficiency uncertainty so that
  //  non-interactive callers (batch/LLM/DrfSelect) get uncertainties without
  //  extra work.  Interactive callers may override this via EccUncertOptions.
  if( uncert_energies.size() >= 2 )
  {
    try
    {
      std::shared_ptr<DetectorEfficiencyUncert> uncert
        = DetectorEfficiencyUncert::fromCorrelatedPlusDiagonal( uncert_energies,
                                        baseline_frac, convergence_frac,
                                        DetectorEfficiencyUncert::sm_fullyCorrelatedLength );
      if( uncert )
      {
        std::shared_ptr<DetectorEfficiencyCurve> eff
          = std::make_shared<DetectorEfficiencyCurve>( *answer->m_efficiency );
        eff->setUncertainty( uncert );
        answer->m_efficiency = eff;
      }//if( uncert )
    }catch( std::exception &e )
    {
      cerr << "parseEccFile: failed to build efficiency uncertainty: " << e.what() << endl;
    }
  }//if( uncert_energies.size() >= 2 )

  answer->computeHash();

  EccParseResult result;
  result.drf = answer;
  result.sourceArea = source_area;
  result.sourceMass = source_mass;
  result.uncertEnergies = uncert_energies;
  result.baselineFrac = baseline_frac;
  result.convergenceFrac = convergence_frac;

  return result;
}//shared_ptr<DetectorPeakResponse> parseEccFile( std::istream &input )


namespace
{
/** Explains why an ANGLE file yielded no usable efficiency curve.  ANGLE only
 writes per-energy efficiencies when the calculation had a reference efficiency
 curve to transfer from, and several of its file types carry no results at all,
 so name the actual reason rather than the count that came up short. */
std::string angleNoCurveReason( const AngleOutxContents &contents )
{
  if( contents.results.empty() )
  {
    if( contents.hasGeometry && !contents.hasReference )
      return "This ANGLE file describes a detector, but contains no calculated results"
             " (it looks like an ANGLE detector definition, '.detx').  Its physical detector"
             " model can still be used, but there is no efficiency curve to import.";
    if( contents.hasReference )
      return "This ANGLE file contains a reference efficiency curve, but no calculated"
             " results (it looks like an ANGLE reference curve, '.recx', or a set of"
             " calculation parameters, '.savx').";
    return "This ANGLE file contains no <results> element, so there is no efficiency"
           " curve to import.";
  }//if( contents.results.empty() )

  size_t n_eff = 0;
  for( const AngleResultRow &row : contents.results )
    n_eff += row.hasEfficiency ? 1u : 0u;

  if( !n_eff )
    return "This ANGLE calculation was run without a reference efficiency curve, so its"
           " results give solid angles only - ANGLE did not compute any efficiencies to"
           " import.";

  return "This ANGLE file has only " + std::to_string(n_eff)
         + " result(s) with an efficiency; at least 4 are needed to build a detector"
           " response.";
}//angleNoCurveReason(...)


#if( PERFORM_DEVELOPER_CHECKS )
/** Self-consistency dev-check: evaluate each fitted-region polynomial (as
 written in ANGLE's XML comment) with muparserx and assert it reproduces the
 measured reference points in that region.  Purely a build-time sanity check.
 */
void checkAngleFitRegions( const AngleOutxContents &contents )
{
  if( contents.fitRegions.empty() || contents.referencePoints.empty() )
    return;

  for( const AngleOutxContents::FitRegion &region : contents.fitRegions )
  {
    if( region.equation.empty() )
      continue;

    // The comment is "log10 e = <RHS>", with the energy variable written as
    //  "Eg" (a non-ASCII gamma).  Take the RHS, drop non-ASCII bytes (turning
    //  the variable into a bare "E"), and turn "log10 E" into "log10(E)".
    const size_t eq_pos = region.equation.find( '=' );
    if( eq_pos == string::npos )
      continue;

    string expr;
    for( size_t i = eq_pos + 1; i < region.equation.size(); ++i )
    {
      const char c = region.equation[i];
      if( static_cast<unsigned char>(c) < 0x80 )
        expr += c;
    }
    SpecUtils::ireplace_all( expr, "log10 E", "log10(E)" );

    try
    {
      mup::Value energy_val( 100.0 );
      mup::ParserX parser;
      parser.DefineVar( "E", mup::Variable(&energy_val) );
      parser.SetExpr( expr );

      for( const pair<float,float> &pt : contents.referencePoints )
      {
        const double energy = pt.first;
        const double measured = pt.second;
        if( (energy < region.startKeV) || (energy > region.endKeV) || (measured <= 0.0) )
          continue;

        energy_val = energy;
        const double predicted = std::pow( 10.0, parser.Eval().GetFloat() );
        const double rel_diff = std::fabs( predicted - measured ) / measured;

        // Loose tolerance: this validates our extraction of both the points
        //  and the equation, not the quality of ANGLE's fit.
        assert( rel_diff < 0.15 );
        if( rel_diff >= 0.15 )
          cerr << "checkAngleFitRegions: region [" << region.startKeV << "," << region.endKeV
               << "] eqn at " << energy << " keV predicts " << predicted
               << " vs measured " << measured << " (rel " << rel_diff << ")" << endl;
      }//for( reference points )
    }catch( mup::ParserError &e )
    {
      cerr << "checkAngleFitRegions: could not evaluate '" << expr << "': " << e.GetMsg() << endl;
    }
  }//for( fit regions )
}//checkAngleFitRegions(...)
#endif //PERFORM_DEVELOPER_CHECKS
}//anonymous namespace


std::shared_ptr<DetectorPeakResponse>
  DetectorPeakResponse::parseAngleOutxFile( std::istream &input )
{
  return parseAngleOutxFileFull( input ).fixedGeomDrf;
}//shared_ptr<DetectorPeakResponse> parseAngleOutxFile( std::istream &input )


AngleOutxContents DetectorPeakResponse::parseAngleOutxFileFull( std::istream &input )
{
  // All of the XML work lives in src/AngleOutxImport.cpp; what is left here is
  //  turning the <results> rows into the fixed-geometry DRF (Mode B), which is
  //  the only part that needs DetectorPeakResponse's private state.
  AngleOutxContents contents = AngleOutx::parse( input );

  vector<EnergyEfficiencyPair> energy_efficiencies;
  vector<pair<float,float>> energy_precision;

  for( const AngleResultRow &row : contents.results )
  {
    if( !row.hasEfficiency )
      continue;

    EnergyEfficiencyPair eep;
    eep.energy = static_cast<float>( row.energyKeV );
    eep.efficiency = static_cast<float>( row.efficiency );
    energy_efficiencies.push_back( eep );

    // "efficiencyPrecision" is the precision ANGLE actually achieved at this
    //  energy, IN PERCENT - the same unit as the requested `<precision>`, per
    //  https://www.angle.me/calculation-results-data-specification.html.  (The
    //  shipped test fixture makes this unambiguous: it requests
    //  `<precision>1</precision>` and its 75 results come back 1.028 - 1.414,
    //  i.e. a hair worse than the 1% asked for.)
    if( row.efficiencyPrecision > 0.0 )
      energy_precision.emplace_back( eep.energy, static_cast<float>(row.efficiencyPrecision) );
  }//for( const AngleResultRow &row : contents.results )

  if( energy_efficiencies.size() < 4 )
    throw runtime_error( angleNoCurveReason(contents) );

  // Distance from the outer detector face in to the ACTIVE germanium: every
  //  front-facing layer of the housing / gap / endcap stack, plus the dead
  //  layer carved out of the crystal's front.  (CeeLo's endcap_front_offset_cm()
  //  is the same sum without the dead layer, since that moves the active face
  //  rather than the crystal face.)
  double setback = contents.deadLayerFront;
  for( const AngleOutxContents::Layer &layer : contents.layers )
  {
    if( !layer.behindCrystal )
      setback += layer.front;
  }

  shared_ptr<DetectorPeakResponse> answer = make_shared<DetectorPeakResponse>();
  answer->m_name = contents.detName;
  if( !contents.detDescription.empty() )
    answer->m_name += (answer->m_name.empty() ? "" : " - ") + contents.detDescription;

  answer->m_description = "ANGLE .outx";
  if( setback > 0.0 )
    answer->m_description += ", setback=" + to_string( setback / PhysicalUnits::mm ) + "mm";

  answer->m_detectorDiameter = static_cast<float>( 2.0 * contents.crystalRadius );
  answer->m_detectorSetback = setback;
  {
    std::shared_ptr<DetectorEfficiencyCurve> eff = std::make_shared<DetectorEfficiencyCurve>();
    eff->setFromPairs( energy_efficiencies, static_cast<float>(PhysicalUnits::keV) );
    answer->m_efficiency = eff;
  }
  answer->m_resolutionForm = ResolutionFnctForm::kNumResolutionFnctForm;
  answer->m_efficiencySource = DrfSource::AngleOutx;
  answer->m_flags = 0;
  answer->m_lowerEnergy = energy_efficiencies.front().energy;
  answer->m_upperEnergy = energy_efficiencies.back().energy;
  answer->m_createdUtc = std::time( nullptr );
  answer->m_lastUsedUtc = answer->m_createdUtc;
  answer->m_geomType = EffGeometryType::FixedGeomTotalAct;
  answer->m_parentHash = 0;

  // Convert the per-energy multiplicative precision factors into a node
  //  covariance of the fractional efficiency error, assuming the default
  //  log-energy correlation length (ANGLE errors are dominated by smooth,
  //  systematic transfer/geometry-model effects, so nearby energies are
  //  strongly correlated).
  if( energy_precision.size() >= 4 )
  {
    vector<float> uncert_energies, frac_uncerts;
    for( const pair<float,float> &ep : energy_precision )
    {
      // Percent -> the fractional 1-sigma `fromPointUncerts` wants.
      const float frac = 0.01f * ep.second;
      if( (frac >= 0.0f) && !IsNan(frac) && !IsInf(frac) )
      {
        uncert_energies.push_back( ep.first );
        frac_uncerts.push_back( frac );
      }
    }//for( const pair<float,float> &ep : energy_precision )

    if( uncert_energies.size() >= 4 )
    {
      try
      {
        std::shared_ptr<DetectorEfficiencyCurve> eff
                  = std::make_shared<DetectorEfficiencyCurve>( *answer->m_efficiency );
        eff->setUncertainty( DetectorEfficiencyUncert::fromPointUncerts( uncert_energies, frac_uncerts ) );
        answer->m_efficiency = eff;
      }catch( std::exception &e )
      {
        cerr << "parseAngleOutxFile: failed to create efficiency uncertainty: "
             << e.what() << endl;
      }
    }//if( uncert_energies.size() >= 4 )
  }//if( energy_precision.size() >= 4 )

  answer->computeHash();

  contents.fixedGeomDrf = answer;

#if( PERFORM_DEVELOPER_CHECKS )
  // Self-consistency check: ANGLE's own fitted region polynomials should
  //  reproduce its measured reference points.  Evaluated via muparserx only in
  //  developer builds; never affects the returned data.
  checkAngleFitRegions( contents );
#endif

  return contents;
}//AngleOutxContents parseAngleOutxFileFull( std::istream &input )



DetectorPeakResponse::EffCsvParseResult
DetectorPeakResponse::parseEfficiencyCsvFile( std::istream &input )
{
  // Read all lines from the input
  vector<string> all_lines;
  string line;
  while( SpecUtils::safe_get_line( input, line, 64 * 1024 ) )
  {
    if( all_lines.size() > 5000 )
      throw runtime_error( "Efficiency CSV file has too many lines." );
    all_lines.push_back( line );
  }

  if( all_lines.size() < 3 )
    throw runtime_error( "Efficiency CSV file has too few lines." );

  // Find the first non-empty, non-comment lines for header analysis
  vector<string> header_lines;
  for( size_t i = 0; (i < all_lines.size()) && (header_lines.size() < 3); ++i )
  {
    string trimmed = all_lines[i];
    SpecUtils::trim( trimmed );
    if( !trimmed.empty() && (trimmed[0] != '#') )
      header_lines.push_back( trimmed );
  }

  if( header_lines.size() < 2 )
    throw runtime_error( "Efficiency CSV file has too few non-comment lines." );

  // Determine format from header lines
  bool is_gadras = false;
  bool is_percentage = false;
  int energy_col_index = 0; // default: energy in first column
  int eff_col_index = 1;    // default: efficiency in second column
  int uncert_col_index = -1; // efficiency uncertainty column, if present
  int total_col_index = -1; // total-efficiency column (GADRAS "PTOT"), if present
  float energy_units_scale = static_cast<float>( PhysicalUnits::keV ); // default keV
  bool energy_units_from_header = false; // whether we detected energy units from the header

  // Check for GADRAS format: any of first 3 header lines contains "(%"
  for( size_t i = 0; i < std::min( header_lines.size(), static_cast<size_t>(3) ); ++i )
  {
    if( header_lines[i].find( "(%" ) != string::npos )
    {
      is_gadras = true;
      is_percentage = true;
      energy_col_index = 0;
      eff_col_index = 1; // "Peak" column, index 1

      // The GADRAS Efficiency.csv "PTOT" column gives the total efficiency of
      //  the detector (probability of depositing any energy, not just the full
      //  energy) - capture it for cascade-summing corrections.  Find it by name
      //  on the column-name header row (e.g. "Energy,Peak,PCOM,...,PTOT,...").
      vector<string> name_fields;
      SpecUtils::split( name_fields, header_lines[0], ",\t" );
      for( size_t c = 0; c < name_fields.size(); ++c )
      {
        string name = name_fields[c];
        SpecUtils::trim( name );
        if( SpecUtils::iequals_ascii( name, "PTOT" ) )
        {
          total_col_index = static_cast<int>( c );
          break;
        }
      }//for( find PTOT column )

      break;
    }
  }//for( check GADRAS format )

  if( !is_gadras )
  {
    // Split the first header row by commas and tabs to find column names
    const string &hdr = header_lines[0];

    vector<string> hdr_fields;
    size_t start = 0;
    for( size_t i = 0; i <= hdr.size(); ++i )
    {
      if( (i == hdr.size()) || (hdr[i] == ',') || (hdr[i] == '\t') )
      {
        string field = hdr.substr( start, i - start );
        SpecUtils::trim( field );
        hdr_fields.push_back( field );
        start = i + 1;
      }
    }//for( split header )

    // Look for energy column (contains "energy" or "en" case-insensitive)
    // and efficiency column (contains "eff" case-insensitive)
    bool found_energy_col = false;
    bool found_eff_col = false;

    for( size_t i = 0; i < hdr_fields.size(); ++i )
    {
      const string field_lower = SpecUtils::to_lower_ascii_copy( hdr_fields[i] );

      // Check for energy column
      if( !found_energy_col
         && ((field_lower.find( "energy" ) != string::npos)
             || (field_lower.find( "en" ) != string::npos && field_lower.find( "eff" ) == string::npos)) )
      {
        energy_col_index = static_cast<int>( i );
        found_energy_col = true;

        // Detect energy units from column name (e.g., "Energy[keV]", "energy_keV", "Energy(MeV)")
        if( field_lower.find( "mev" ) != string::npos )
        {
          energy_units_scale = static_cast<float>( PhysicalUnits::MeV );
          energy_units_from_header = true;
        }else if( (field_lower.find( "kev" ) != string::npos)
                 || (field_lower.find( "ke" ) != string::npos) )
        {
          energy_units_scale = static_cast<float>( PhysicalUnits::keV );
          energy_units_from_header = true;
        }else if( field_lower.find( "ev" ) != string::npos )
        {
          // Check for bare "eV" (not "keV" or "MeV" which were already matched)
          energy_units_scale = static_cast<float>( PhysicalUnits::eV );
          energy_units_from_header = true;
        }
      }//if( energy column )

      // Check for efficiency column: look for "eff" in the field name
      // Prefer exact "Eff" match, but also accept "efficiency", etc.
      // Exclude columns like "Eff. Unc", "Eff_Unc", "Eff_err" (uncertainty columns)
      if( field_lower.find( "eff" ) != string::npos )
      {
        // Uncertainty/error columns (e.g. "Eff. Unc", "Eff_err") give the
        //  efficiency uncertainty, in the same scale as the efficiency column.
        if( (field_lower.find( "unc" ) != string::npos)
           || (field_lower.find( "err" ) != string::npos) )
        {
          if( uncert_col_index < 0 )
            uncert_col_index = static_cast<int>( i );
          continue;
        }

        if( found_eff_col )
          continue;

        eff_col_index = static_cast<int>( i );
        found_eff_col = true;

        // If the efficiency column title contains "%", treat values as percentage
        if( hdr_fields[i].find( '%' ) != string::npos )
          is_percentage = true;
      }//if( efficiency column )
    }//for( each header field )

    // We require both an energy-like and efficiency-like column in the header
    if( !found_energy_col || !found_eff_col )
      throw runtime_error( "Efficiency CSV header must contain both energy and efficiency columns." );
  }//if( !is_gadras )


  // Parse data lines
  bool got_data = false;
  vector<EnergyEfficiencyPair> energy_efficiencies;

  // Fractional efficiency uncertainty of each point, when an uncertainty
  //  column is present; same ordering as `energy_efficiencies`, with values
  //  <= 0 for points without a (valid) uncertainty.
  vector<float> frac_uncertainties;

  // Total efficiency (fraction) of each point, when a total-efficiency column
  //  (GADRAS "PTOT") is present; same ordering as `energy_efficiencies`, with
  //  values < 0 for points without a (valid) total efficiency.
  vector<float> total_efficiencies;

  for( const string &raw_line : all_lines )
  {
    string trimmed = raw_line;
    SpecUtils::trim( trimmed );

    if( trimmed.empty() || (trimmed[0] == '#') )
      continue;

    if( !isdigit( static_cast<unsigned char>(trimmed[0]) )
       && (trimmed[0] != '+') && (trimmed[0] != '-') && (trimmed[0] != '.') )
    {
      if( !got_data )
        continue; // skip header lines
      break; // done with data
    }

    vector<float> fields;
    const bool ok = SpecUtils::split_to_floats( trimmed.c_str(), trimmed.size(), fields );

    const int min_col = std::max( energy_col_index, eff_col_index );
    if( !ok || (static_cast<int>(fields.size()) <= min_col) || (fields.size() < 2) )
    {
      if( !got_data )
        continue;
      break;
    }

    EnergyEfficiencyPair point;
    point.energy = fields[energy_col_index]; // energy units applied after parsing
    point.efficiency = fields[eff_col_index];

    // The uncertainty column shares the efficiency columns scale, so the
    //  fractional uncertainty can be computed before the percentage division.
    float frac_uncert = -1.0f;
    if( (uncert_col_index >= 0) && (static_cast<int>(fields.size()) > uncert_col_index)
        && (fields[eff_col_index] > 0.0f) && (fields[uncert_col_index] > 0.0f)
        && !IsNan(fields[uncert_col_index]) && !IsInf(fields[uncert_col_index]) )
    {
      frac_uncert = fields[uncert_col_index] / fields[eff_col_index];
    }

    // Total efficiency, in the same (percentage) scale as the efficiency column.
    float total_eff = -1.0f;
    if( (total_col_index >= 0) && (static_cast<int>(fields.size()) > total_col_index)
        && (fields[total_col_index] >= 0.0f)
        && !IsNan(fields[total_col_index]) && !IsInf(fields[total_col_index]) )
    {
      total_eff = is_percentage ? (fields[total_col_index] / 100.0f) : fields[total_col_index];
    }

    if( is_percentage )
      point.efficiency /= 100.0f;

    got_data = true;
    energy_efficiencies.push_back( point );
    frac_uncertainties.push_back( frac_uncert );
    total_efficiencies.push_back( total_eff );

    if( energy_efficiencies.size() > 3000 )
      throw runtime_error( "Efficiency CSV file has too many data points (max 3000)." );
  }//for( each line )

  if( energy_efficiencies.size() < 2 )
    throw runtime_error( "Efficiency CSV file has fewer than 2 valid data points." );

  // If energy units weren't determined from the header, try to auto-detect from data values
  if( !energy_units_from_header && !is_gadras )
  {
    const float first_e = energy_efficiencies.front().energy;
    const float last_e = energy_efficiencies.back().energy;
    const float min_e = std::min( first_e, last_e );
    const float max_e = std::max( first_e, last_e );

    if( max_e > 8000.0f )
    {
      // Energies are likely in eV (e.g., 50000 eV = 50 keV)
      energy_units_scale = static_cast<float>( PhysicalUnits::eV );
    }else if( min_e < 80.0f && max_e < 80.0f )
    {
      // Energies are likely in MeV (e.g., 0.662 MeV = 662 keV)
      energy_units_scale = static_cast<float>( PhysicalUnits::MeV );
    }
    // Otherwise keep default keV
  }//if( !energy_units_from_header && !is_gadras )

  // Apply energy units to all data points
  for( EnergyEfficiencyPair &point : energy_efficiencies )
    point.energy *= energy_units_scale;

  // Determine whether the file is in increasing or decreasing energy order.  Repeated
  //  energies (files sometimes duplicate their first row) carry no ordering information,
  //  so the direction has to come from the first pair that actually differ.
  bool increasing = true, found_direction = false;
  for( size_t i = 1; !found_direction && (i < energy_efficiencies.size()); ++i )
  {
    const float prev_e = energy_efficiencies[i - 1].energy;
    const float this_e = energy_efficiencies[i].energy;
    if( !nearlySameEnergy( prev_e, this_e ) )
    {
      increasing = (this_e > prev_e);
      found_direction = true;
    }
  }//for( find the first pair of differing energies )

  if( !found_direction )
    throw runtime_error( "All energies in efficiency CSV are the same." );

  // Validate: check monotonicity and value ranges
  for( size_t i = 1; i < energy_efficiencies.size(); ++i )
  {
    const float prev_e = energy_efficiencies[i - 1].energy;
    const float this_e = energy_efficiencies[i].energy;

    if( IsNan( prev_e ) || IsNan( this_e ) || IsInf( prev_e ) || IsInf( this_e ) )
      throw runtime_error( "NaN or Inf energy detected in efficiency CSV." );

    if( (prev_e < 0.0f) || (this_e < 0.0f) )
      throw runtime_error( "Negative energy in efficiency CSV." );

    const float prev_eff = energy_efficiencies[i - 1].efficiency;
    const float this_eff = energy_efficiencies[i].efficiency;

    if( IsNan( prev_eff ) || IsNan( this_eff ) || IsInf( prev_eff ) || IsInf( this_eff ) )
      throw runtime_error( "NaN or Inf efficiency in efficiency CSV." );

    // We will let the efficiency go above 100% - this can happen in GADRAS, for reasons I dont totally understand
    if( (prev_eff < 0.0f) || (this_eff < 0.0f) || (prev_eff > 1.2f) || (this_eff > 1.2f) )
      throw runtime_error( "Efficiency value out of range [0, 1.2] in CSV." );

    // Allow very close energies (within ~1e-5 relative tolerance)
    if( nearlySameEnergy( prev_e, this_e ) )
      continue;

    const bool bigger = (this_e > prev_e);
    if( increasing != bigger )
      throw runtime_error( "Energies in efficiency CSV are not monotonically ordered." );
  }//for( validate )

  if( !increasing )
  {
    std::reverse( energy_efficiencies.begin(), energy_efficiencies.end() );
    std::reverse( frac_uncertainties.begin(), frac_uncertainties.end() );
    std::reverse( total_efficiencies.begin(), total_efficiencies.end() );
  }

  // Collapse repeated energies down to their first occurrence; interpolating a curve with
  //  a zero-width interval yields NaN.  The three vectors are parallel, so they all shrink
  //  together to keep the uncertainty and PTOT loops below aligned with the efficiencies.
  {
    size_t nkept = 1;
    for( size_t i = 1; i < energy_efficiencies.size(); ++i )
    {
      if( nearlySameEnergy( energy_efficiencies[nkept - 1].energy, energy_efficiencies[i].energy ) )
        continue;

      energy_efficiencies[nkept] = energy_efficiencies[i];
      frac_uncertainties[nkept] = frac_uncertainties[i];
      total_efficiencies[nkept] = total_efficiencies[i];
      nkept += 1;
    }//for( each point )

    energy_efficiencies.resize( nkept );
    frac_uncertainties.resize( nkept );
    total_efficiencies.resize( nkept );
  }

  if( energy_efficiencies.size() < 2 )
    throw runtime_error( "Efficiency CSV file has fewer than 2 distinct energies." );

  // Build the DRF
  auto answer = make_shared<DetectorPeakResponse>();
  answer->m_name = "Efficiency CSV";
  answer->m_description = is_gadras ? "GADRAS Efficiency.csv" : "Efficiency CSV";
  answer->m_detectorDiameter = 0.0f;
  answer->m_detectorSetback = 0.0;
  answer->m_resolutionForm = ResolutionFnctForm::kNumResolutionFnctForm;
  answer->m_efficiencySource = DrfSource::UserImportedEfficiencyCsvDrf;
  answer->m_flags = 0;
  answer->m_lowerEnergy = energy_efficiencies.front().energy;
  answer->m_upperEnergy = energy_efficiencies.back().energy;
  answer->m_createdUtc = std::time( nullptr );
  answer->m_lastUsedUtc = answer->m_createdUtc;
  answer->m_geomType = EffGeometryType::FixedGeomTotalAct;
  answer->m_parentHash = 0;

  std::shared_ptr<DetectorEfficiencyCurve> eff = std::make_shared<DetectorEfficiencyCurve>();
  eff->setFromPairs( energy_efficiencies, static_cast<float>(PhysicalUnits::keV) );

  // If an efficiency uncertainty column was present, build a node covariance
  //  from the (valid) per-point uncertainties.
  {
    vector<float> uncert_energies, uncert_vals;
    for( size_t i = 0; i < energy_efficiencies.size(); ++i )
    {
      if( frac_uncertainties[i] > 0.0f )
      {
        uncert_energies.push_back( energy_efficiencies[i].energy );
        uncert_vals.push_back( frac_uncertainties[i] );
      }
    }//for( size_t i = 0; i < energy_efficiencies.size(); ++i )

    if( uncert_energies.size() >= 2 )
    {
      try
      {
        eff->setUncertainty( DetectorEfficiencyUncert::fromPointUncerts( uncert_energies, uncert_vals ) );
      }catch( std::exception &e )
      {
        cerr << "parseEfficiencyCsvFile: failed to create efficiency uncertainty: "
             << e.what() << endl;
      }
    }//if( uncert_energies.size() >= 2 )
  }

  answer->m_efficiency = eff;

  // If a total-efficiency column (GADRAS "PTOT") was present and has any
  //  non-zero values, store it as the total-efficiency curve (for future
  //  cascade-summing corrections).  Same energy units and geometry as the
  //  full-energy efficiency.
  {
    vector<EnergyEfficiencyPair> total_pairs;
    bool any_nonzero = false;
    for( size_t i = 0; i < energy_efficiencies.size(); ++i )
    {
      if( total_efficiencies[i] < 0.0f )  //no (valid) PTOT for this row
        continue;
      EnergyEfficiencyPair p;
      p.energy = energy_efficiencies[i].energy;
      p.efficiency = total_efficiencies[i];
      total_pairs.push_back( p );
      any_nonzero |= (total_efficiencies[i] > 0.0f);
    }//for( size_t i = 0; i < energy_efficiencies.size(); ++i )

    if( any_nonzero && (total_pairs.size() >= 2) )
    {
      try
      {
        auto total = make_shared<DetectorEfficiencyCurve>();
        total->setFromPairs( total_pairs, static_cast<float>(PhysicalUnits::keV) );
        answer->m_totalEfficiency = total;
      }catch( std::exception &e )
      {
        cerr << "parseEfficiencyCsvFile: failed to create total efficiency: "
             << e.what() << endl;
      }
    }//if( any_nonzero && (total_pairs.size() >= 2) )
  }

  answer->computeHash();

  EffCsvParseResult result;
  result.drf = answer;
  result.is_gadras_format = is_gadras;

  return result;
}//EffCsvParseResult parseEfficiencyCsvFile( std::istream &input )


void DetectorPeakResponse::parseDetectorDatGeometry( std::istream &detDatFile,
                                                     float &diameter, float &setback )
{
  diameter = 0.0f;
  setback = 0.0f;

  // Parse the Detector.dat (legacy text or XML) and pull out just the geometry.
  const GadrasDetectorDat dat = GadrasDetectorDat::fromStream( detDatFile );

  if( (dat.width() <= 0.0f) || (dat.heightToWidth() <= 0.0f) )
    throw runtime_error( "Could not find detector dimensions in Detector.dat" );

  diameter = dat.equivalentCircularDiameterCm() * static_cast<float>( PhysicalUnits::cm );

  if( dat.setbackCm() > 0.0f )
    setback = dat.setbackCm() * static_cast<float>( PhysicalUnits::cm );
}//void parseDetectorDatGeometry(...)


shared_ptr<DetectorPeakResponse> DetectorPeakResponse::convertFixedGeometryType( const double quantity,
                                                            const EffGeometryType to_type ) const
{
  if( !isValid() )
    throw runtime_error( "DetectorPeakResponse::convertFixedGeometryType: Invalid input DRF" );

  if( (m_geomType == EffGeometryType::FarFieldIntrinsic) || (m_geomType == EffGeometryType::FarFieldAbsolute) )
    throw runtime_error( "DetectorPeakResponse::convertFixedGeometryType:"
                        " Input DRF not fixed-geometry" );
  
  if( (quantity <= 0.0) || IsInf(quantity) || IsNan(quantity) )
    throw runtime_error( "DetectorPeakResponse::convertFixedGeometryType: Invalid surface_area" );

  if( (to_type == EffGeometryType::FarFieldIntrinsic) || (to_type == EffGeometryType::FarFieldAbsolute) )
    throw runtime_error( "DetectorPeakResponse::convertFixedGeometryType:"
                        " Can not convert to a far-field geometry" );

  shared_ptr<DetectorPeakResponse> answer = make_shared<DetectorPeakResponse>(*this);
  if( answer->m_geomType == to_type )
    return answer;

  // The amount of source (in PhysicalUnits) a per-area or per-mass type quotes its activity per;
  //  zero for total activity.  A per-unit efficiency is the total-activity efficiency times the
  //  amount of source, in those units.
  const auto per_unit = []( const EffGeometryType type ) -> double {
    switch( type )
    {
      case EffGeometryType::FixedGeomActPerCm2:  return PhysicalUnits::cm2;
      case EffGeometryType::FixedGeomActPerM2:   return PhysicalUnits::m2;
      case EffGeometryType::FixedGeomActPerGram: return PhysicalUnits::gram;
      case EffGeometryType::FarFieldIntrinsic:
      case EffGeometryType::FarFieldAbsolute:
      case EffGeometryType::FixedGeomTotalAct:
        break;
    }//switch( type )
    return 0.0;
  };//per_unit lambda

  const auto is_area = []( const EffGeometryType type ) -> bool {
    return (type == EffGeometryType::FixedGeomActPerCm2) || (type == EffGeometryType::FixedGeomActPerM2);
  };

  const EffGeometryType from_type = m_geomType;

  double correction = quantity;
  if( from_type == EffGeometryType::FixedGeomTotalAct )
  {
    correction /= per_unit( to_type );
  }else if( to_type == EffGeometryType::FixedGeomTotalAct )
  {
    correction = per_unit( from_type ) / quantity;
  }else if( is_area(from_type) && is_area(to_type) )
  {
    correction = per_unit( from_type ) / per_unit( to_type );  //`quantity` is not needed
  }else
  {
    throw runtime_error( "DetectorPeakResponse::convertFixedGeometryType: converting between per-area"
                         " and per-mass needs both the area and mass; convert through total activity" );
  }

  answer->m_geomType = to_type;

  if( (correction <= 0.0) || IsNan(correction) || IsInf(correction) )
    throw runtime_error( "DetectorPeakResponse::convertFixedGeometryType: "
                         "The correction became invalid (" + to_string(correction) + ")." );

  // Scale the (copy-on-write) efficiency curve by the energy-independent
  //  correction factor.
  answer->m_efficiency = std::make_shared<DetectorEfficiencyCurve>(
                                  answer->m_efficiency->scaledByConstant( correction ) );

  // An embedded MC scene (MakeFixedGeomResponse) records how its FEP curve relates to per-decay
  //  efficiency ("FepScale"); keep that in step with the curve, or cascade summing would use a
  //  per-mass/area curve as if it were per decay.  Without the element the scale stays unknown.
  if( !answer->m_fixedGeomSetupXml.empty() )
  {
    try
    {
      vector<char> xml_buf( begin(answer->m_fixedGeomSetupXml), end(answer->m_fixedGeomSetupXml) );
      xml_buf.push_back( '\0' );
      rapidxml::xml_document<char> doc;
      doc.parse<0>( xml_buf.data() );
      rapidxml::xml_node<char> *base_node = doc.first_node( "ActShieldSetup" );
      rapidxml::xml_node<char> *scale_node = base_node ? base_node->first_node( "FepScale" ) : nullptr;
      double scale = 0.0;
      if( scale_node && (stringstream( SpecUtils::xml_value_str(scale_node) ) >> scale) && (scale > 0.0) )
      {
        char buffer[64];
        snprintf( buffer, sizeof(buffer), "%.9g", scale * correction );
        const char * const new_val = doc.allocate_string( buffer );
        scale_node->value( new_val );
        //rapidxml prints an element's data child, not its value(), so update that too
        rapidxml::xml_node<char> * const data_node = scale_node->first_node();
        if( data_node && (data_node->type() == rapidxml::node_data) )
          data_node->value( new_val );
        string xml;
        rapidxml::print( std::back_inserter(xml), doc, rapidxml::print_no_indenting );
        answer->m_fixedGeomSetupXml = xml;
      }
    }catch( std::exception & )
    {
    }
  }//if( an embedded scene )

  answer->computeHash();

  return answer;
}//std::shared_ptr<DetectorPeakResponse> convertFixedGeometryType( const double quanitity, const EffGeometryType to_type ) const;


std::shared_ptr<DetectorPeakResponse> DetectorPeakResponse::reinterpretAsFarFieldAbsEfficiency( const double diameter,
                                                                      const double distance,
                                                                      const bool correct_for_air_atten ) const
{
  if( !isValid() )
    throw runtime_error( "DetectorPeakResponse::reinterpretAsFarFieldAbsEfficiency: Invalid input DRF" );

  if( (distance < 0.0) || IsInf(distance) || IsNan(distance) )
    throw runtime_error( "DetectorPeakResponse::reinterpretAsFarFieldAbsEfficiency: Invalid distance" );

  if( (diameter <= 0.0) || IsInf(diameter) || IsNan(diameter) )
    throw runtime_error( "DetectorPeakResponse::reinterpretAsFarFieldAbsEfficiency: Invalid diameter" );

  // Create a copy of this DRF
  shared_ptr<DetectorPeakResponse> answer = make_shared<DetectorPeakResponse>( *this );

  // Set to FarFieldAbsolute with correction parameters
  // The efficiency data remains unchanged; corrections are applied at runtime in intrinsic efficiency functions
  answer->m_geomType = EffGeometryType::FarFieldAbsolute;
  answer->m_absoluteEfficiencyDistance = distance;
  answer->m_absEffCorrectForAirAtten = correct_for_air_atten;
  answer->m_detectorDiameter = diameter;

  answer->computeHash();

  return answer;
}//reinterpretAsFarFieldAbsEfficiency(...)


std::shared_ptr<DetectorPeakResponse> DetectorPeakResponse::reinterpretAsFarFieldIntrinsicEfficiency( const double diameter ) const
{
  if( !isValid() )
    throw runtime_error( "DetectorPeakResponse::reinterpretAsFarFieldAbsEfficiency: Invalid input DRF" );
  
  if( (diameter <= 0.0) || IsInf(diameter) || IsNan(diameter) )
    throw runtime_error( "DetectorPeakResponse::reinterpretAsFarFieldAbsEfficiency: Invalid diameter" );
  
  // Create a copy of this DRF
  shared_ptr<DetectorPeakResponse> answer = make_shared<DetectorPeakResponse>( *this );
  
  // Set to FarFieldAbsolute with correction parameters
  // The efficiency data remains unchanged; corrections are applied at runtime in intrinsic efficiency functions
  answer->m_geomType = EffGeometryType::FarFieldIntrinsic;
  answer->m_absoluteEfficiencyDistance = -1.0;
  answer->m_absEffCorrectForAirAtten = true;
  answer->m_detectorDiameter = diameter;
  
  answer->computeHash();
  
  return answer;
}//std::shared_ptr<DetectorPeakResponse> reinterpretAsFarFieldIntrinsicEfficiency( const double detector_diameter ) const;


std::shared_ptr<DetectorPeakResponse> DetectorPeakResponse::reinterpretAsFixedGeom( const EffGeometryType to_type ) const
{
  if( !isValid() )
    throw runtime_error( "DetectorPeakResponse::reinterpretAsFixedGeom: Invalid input DRF" );
  
  switch( to_type )
  {
    case EffGeometryType::FarFieldIntrinsic:
    case EffGeometryType::FarFieldAbsolute:
      throw runtime_error( "DetectorPeakResponse::reinterpretAsFixedGeom: Invalid convert to type" );
      break;
    case EffGeometryType::FixedGeomTotalAct:
    case EffGeometryType::FixedGeomActPerCm2:
    case EffGeometryType::FixedGeomActPerM2:
    case EffGeometryType::FixedGeomActPerGram:
      break;
  }//switch( to_type )
  
  // Create a copy of this DRF
  shared_ptr<DetectorPeakResponse> answer = make_shared<DetectorPeakResponse>( *this );
  
  // Set to FarFieldAbsolute with correction parameters
  // The efficiency data remains unchanged; corrections are applied at runtime in intrinsic efficiency functions
  answer->m_geomType = to_type;
  answer->m_absoluteEfficiencyDistance = -1.0;
  answer->m_absEffCorrectForAirAtten = true;
  answer->m_detectorDiameter = -1.0f;

  // A far-field total curve (e.g. GADRAS "PTOT", per photon striking the face) or MC response
  //  describes the bare detector, not this fixed geometry - but a fixed-geometry DRF's total curve
  //  is read as the absolute per-decay total (cascade summing), so it can't be carried over.
  answer->m_totalEfficiency.reset();
  answer->assignCeeloResponse( nullptr );
  
  answer->computeHash();
  
  return answer;
}//std::shared_ptr<DetectorPeakResponse> reinterpretAsFixedGeom() const


void DetectorPeakResponse::setFwhmCoefficients( const std::vector<float> &coefs,
                         const ResolutionFnctForm form )
{
  setFwhmCoefficients( coefs, form, {} );
}


const std::vector<float> &DetectorPeakResponse::resolutionFcnUncertainties() const
{
  return m_resolutionUncerts;
}


void DetectorPeakResponse::setFwhmCoefficients( const std::vector<float> &coefs,
                         const ResolutionFnctForm form,
                         const std::vector<float> &uncerts )
{
  if( !uncerts.empty() && (uncerts.size() != coefs.size()) )
    throw runtime_error( "setFwhmCoefficients: number of uncertainties must match coefficients." );

  switch( form )
  {
    case ResolutionFnctForm::kSqrtPolynomial:
      if( coefs.empty() )
        throw runtime_error( "setFwhmCoefficients: Sqrt polynomial equation must have at least one coefficient." );
      break;
      
    case ResolutionFnctForm::kGadrasResolutionFcn:
      if( coefs.size() != 3 )
        throw runtime_error( "setFwhmCoefficients: GADRAS equation must have three coefficients." );
      break;
      
    case ResolutionFnctForm::kSqrtEnergyPlusInverse:
      if( coefs.size() != 3 )
        throw runtime_error( "setFwhmCoefficients: sqrt(A0+A1*E+A2/E) equation must have three coefficients." );
      break;
    
    case ResolutionFnctForm::kConstantPlusSqrtEnergy:
      if( coefs.size() != 2 )
        throw runtime_error( "setFwhmCoefficients: A0 + A1*sqrt(E) equation must have two coefficients." );
      break;
      
    case ResolutionFnctForm::kNumResolutionFnctForm:
      if( !coefs.empty() )
        throw runtime_error( "setFwhmCoefficients: NumResolutionFnctForm must not have any coefficients." );
      break;
  }//switch( form )
  
  m_resolutionForm = form;
  m_resolutionCoeffs = coefs;
  m_resolutionUncerts = uncerts;
  
  computeHash();
}//void setFwhmCoefficients(...)


void DetectorPeakResponse::toXml( ::rapidxml::xml_node<char> *parent,
                                  ::rapidxml::xml_document<char> *doc ) const
{
  using namespace rapidxml;
  
  char buffer[128];
  
  xml_node<char> *base_node = doc->allocate_node( node_element, "DetectorPeakResponse" );
  parent->append_node( base_node );
  
  // Version history:
  // - Version 0: Original, no geometry type
  // - Version 1: Added geometry type (20230916)
  // - Version 2: Added kConstantPlusSqrtEnergy resolution form (20240410)
  // - Version 3: Added FarFieldAbsolute geometry type with absolute efficiency parameters (20251130)
  // - Version 4: Added PeakFitDetPrefs (20260221)
  // - Version 5: Added EfficiencyUncert and TotalEfficiency (20260610)
  // - Version 6: Added CeeLoResponse (MC-parameterized response) and MeasuredEffPoints (20260707)
  // - Version 7: Added ResolutionCoefficientUncerts, CeeLoGeometry (a physical geometry carried on
  //              its own, and beside a response), and MeasuredEffPoints provenance (per-point
  //              peak/background/distance-uncert details plus a Sources table) (20260912)
  // - Version 8: Added EfficiencyMultiple, and a CeeLoResponse with an efficiency scale (20261111).
  //              Only DRFs with a multiple other than 1 are stamped 8: an older reader would skip
  //              the element (or fail to read the response) and report one element's efficiency.
  static_assert( sm_xmlSerializationVersion == 8, "Update DetectorPeakResponse sm_xmlSerializationVersion");

  const shared_ptr<const DetectorEfficiencyUncert> eff_uncert = efficiencyUncert();
  const bool have_eff_uncert = (eff_uncert && !eff_uncert->isEmpty());
  const bool have_res_uncerts = (!m_resolutionUncerts.empty()
                                 && (m_resolutionUncerts.size() == m_resolutionCoeffs.size()));
  // A <CeeLoGeometry> element is version-7 content wherever it appears - including beside a
  //  <CeeLoResponse>, which is now written as well so that detaching the response does not lose the
  //  geometry.  Gating this on "geometry and NO response" would declare version 6 on a document that
  //  contains a v7 element, and a reader that gates on the declared version would drop exactly the
  //  thing this is here to preserve.
  const bool have_geometry = !!m_geometry;
  const bool have_provenance = (m_measuredPoints && m_measuredPoints->hasProvenance());

  int version_to_write = 0;

  if( efficiencyMultiple() != 1.0 )
  {
    version_to_write = 8;
  }else if( have_res_uncerts || have_geometry || have_provenance )
  {
    version_to_write = 7;
  }else if( m_ceeloResponse || (m_measuredPoints && !m_measuredPoints->empty()) )
  {
    // MC-parameterized response / physical geometry / raw measured points require version 6
    version_to_write = 6;
  }else if( have_eff_uncert || m_totalEfficiency )
  {
    // Efficiency uncertainty / total efficiency requires version 5
    version_to_write = 5;
  }else if( m_peakFitDetPrefs )
  {
    // PeakFitDetPrefs requires version 4
    version_to_write = 4;
  }else if( m_geomType == EffGeometryType::FarFieldAbsolute )
  {
    // FarFieldAbsolute requires version 3
    version_to_write = 3;
  }else if( m_resolutionForm == ResolutionFnctForm::kConstantPlusSqrtEnergy )
  {
    // kConstantPlusSqrtEnergy requires version 2
    version_to_write = 2;
  }else if( m_geomType != EffGeometryType::FarFieldIntrinsic )
  {
    // Fixed geometry types require version 1
    version_to_write = 1;
  }
  // else: FarFieldIntrinsic can use version 0

  snprintf( buffer, sizeof(buffer), "%i", version_to_write );
  
  const char *value = doc->allocate_string( buffer );
  xml_attribute<char> *attr = doc->allocate_attribute( "version", value );
  base_node->append_attribute( attr );
  
  const char *val = doc->allocate_string( m_name.c_str() );
  xml_node<char> *node = doc->allocate_node( node_element, "Name", val );
  base_node->append_node( node );
  
  val = doc->allocate_string( m_description.c_str() );
  node = doc->allocate_node( node_element, "Description", val );
  base_node->append_node( node );
  
  if( (m_geomType == EffGeometryType::FarFieldIntrinsic) || (m_geomType == EffGeometryType::FarFieldAbsolute) || (m_detectorDiameter > 0.0) )
  {
    snprintf( buffer, sizeof(buffer), "%1.8E", m_detectorDiameter );
    val = doc->allocate_string( buffer );
    node = doc->allocate_node( node_element, "DetectorDiameter", val );
    base_node->append_node( node );
  }//if( (m_geomType == EffGeometryType::FarFieldIntrinsic) || (m_geomType == EffGeometryType::FarFieldAbsolute) || (m_detectorDiameter > 0.0) )

  if( m_detectorSetback > 0.0 )
  {
    snprintf( buffer, sizeof(buffer), "%1.8E", m_detectorSetback );
    val = doc->allocate_string( buffer );
    node = doc->allocate_node( node_element, "DetectorSetback", val );
    base_node->append_node( node );
  }//if( m_detectorSetback > 0.0 )

  val = "UnknownDrfSource";
  switch( m_efficiencySource )
  {
    case UnknownDrfSource:                                                             break;
    case DefaultGadrasDrf:                  val = "DefaultGadrasDrf";                  break;
    case UserAddedGadrasDrf:                val = "UserAddedGadrasDrf";                break;
    case UserAddedRelativeEfficiencyDrf:    val = "UserAddedRelativeEfficiencyDrf";    break;
    case DefaultRelativeEfficiencyDrf:      val = "DefaultRelativeEfficiencyDrf";      break;
    case UserImportedIntrisicEfficiencyDrf: val = "UserImportedIntrisicEfficiencyDrf"; break;
    case UserImportedEfficiencyCsvDrf:      val = "UserImportedEfficiencyCsvDrf";      break;
    case UserImportedGadrasDrf:             val = "UserImportedGadrasDrf";             break;
    case UserSpecifiedFormulaDrf:           val = "UserSpecifiedFormulaDrf";           break;
    case UserCreatedDrf:                    val = "UserCreatedDrf";                    break;
    case FromSpectrumFileDrf:               val = "FromSpectrumFileDrf";               break;
    case DrfSource::IsocsEcc:               val = "ISOCS";                             break;
    case DrfSource::AngleOutx:              val = "AngleOutx";                         break;
    case DrfSource::GadrasDetectorDatOnly:  val = "GadrasDetectorDatOnly";             break;
    case DrfSource::CharacterizationParFile: val = "CharacterizationParFile";          break;
  }//switch( m_efficiencySource )
  
  node = doc->allocate_node( node_element, "EfficiencySource", val );
  base_node->append_node( node );
  
  const DetectorEfficiencyCurve &eff = *m_efficiency;

  snprintf( buffer, sizeof(buffer), "%g", eff.energyUnits() );
  val = doc->allocate_string( buffer );
  node = doc->allocate_node( node_element, "EfficiencyEnergyUnits", val );
  base_node->append_node( node );

  switch( m_resolutionForm )
  {
    case kGadrasResolutionFcn:    val = "GadrasResolutionFcn";   break;
    case kSqrtEnergyPlusInverse:  val = "SqrtEnergyPlusInverse"; break;
    case kConstantPlusSqrtEnergy: val = "ConstantPlusSqrtEnergy"; break;
    case kSqrtPolynomial:         val = "SqrtPolynomial";        break;
    case kNumResolutionFnctForm:  val = "Undefined";             break;
  }//switch( m_resolutionForm )

  node = doc->allocate_node( node_element, "ResolutionForm", val );
  base_node->append_node( node );


  switch( eff.form() )
  {
    case kEnergyEfficiencyPairs:  val = "EnergyEfficiencyPairs"; break;
    case kFunctialEfficienyForm:  val = "FunctialEfficienyForm"; break;
    case kExpOfLogPowerSeries:    val = "ExpOfLogPowerSeries";   break;
    case kNumEfficiencyFnctForms: val = "Undefined";             break;
  }//switch( eff.form() )

  node = doc->allocate_node( node_element, "EfficiencyForm", val );
  base_node->append_node( node );


  // Nine significant digits are what it takes for a float to be read back as it was: with the
  //  stream's default six, the efficiency of a saved equation differed from the one that was fit
  //  by up to a few hundredths of a percent (its terms largely cancel, most of all in keV).
  const int float_digits = std::numeric_limits<float>::max_digits10;

  if( m_resolutionCoeffs.size() )
  {
    stringstream valstrm;
    valstrm << std::setprecision( float_digits );
    for( size_t i = 0; i < m_resolutionCoeffs.size(); ++i )
      valstrm << (i?" ":"") << m_resolutionCoeffs[i];
    val = doc->allocate_string( valstrm.str().c_str() );
    node = doc->allocate_node( node_element, "ResolutionCoefficients", val );
    base_node->append_node( node );

    if( have_res_uncerts )
    {
      stringstream uncertstrm;
      uncertstrm << std::setprecision( float_digits );
      for( size_t i = 0; i < m_resolutionUncerts.size(); ++i )
        uncertstrm << (i?" ":"") << m_resolutionUncerts[i];
      val = doc->allocate_string( uncertstrm.str().c_str() );
      node = doc->allocate_node( node_element, "ResolutionCoefficientUncerts", val );
      base_node->append_node( node );
    }//if( have_res_uncerts )
  }//if( m_resolutionCoeffs.size() )

  if( eff.energyEfficiencies().size() )
  {
    const vector<EnergyEfficiencyPair> &eep = eff.energyEfficiencies();
    stringstream valstrm;
    valstrm << std::setprecision( float_digits );
    for( size_t i = 0; i < eep.size(); ++i )
      valstrm << (i?" ":"") << eep[i].energy << " " << eep[i].efficiency;
    val = doc->allocate_string( valstrm.str().c_str() );
    node = doc->allocate_node( node_element, "EnergyEfficiencies", val );
    base_node->append_node( node );
  }//if( eff.energyEfficiencies().size() )

  if( eff.formula().size() )
  {
    val = doc->allocate_string( eff.formula().c_str() );
    node = doc->allocate_node( node_element, "EfficiencyFormula", val );
    base_node->append_node( node );
  }//if( eff.formula().size() )

  if( eff.expOfLogPowerSeriesCoeffs().size() )
  {
    const vector<float> &coefs = eff.expOfLogPowerSeriesCoeffs();
    stringstream valstrm;
    valstrm << std::setprecision( float_digits );
    for( size_t i = 0; i < coefs.size(); ++i )
      valstrm << (i?" ":"") << coefs[i];
    val = doc->allocate_string( valstrm.str().c_str() );
    node = doc->allocate_node( node_element, "ExpOfLogPowerSeriesCoeffs", val );
    base_node->append_node( node );
  }//if( eff.expOfLogPowerSeriesCoeffs().size() )


  if( eff.expOfLogPowerSeriesUncerts().size() )
  {
    const vector<float> &uncerts = eff.expOfLogPowerSeriesUncerts();
    stringstream valstrm;
    for( size_t i = 0; i < uncerts.size(); ++i )
      valstrm << (i?" ":"") << uncerts[i];
    val = doc->allocate_string( valstrm.str().c_str() );
    node = doc->allocate_node( node_element, "ExpOfLogPowerSeriesUncerts", val );
    base_node->append_node( node );
  }//if( eff.expOfLogPowerSeriesUncerts().size() )

  
  stringstream hashstrm, parenthashstrm, flagsstrm;
  hashstrm << m_hash;
  parenthashstrm << m_parentHash;
  flagsstrm << m_flags;
  
  val = doc->allocate_string( hashstrm.str().c_str() );
  node = doc->allocate_node( node_element, "Hash", val );
  base_node->append_node( node );
  
  val = doc->allocate_string( parenthashstrm.str().c_str() );
  node = doc->allocate_node( node_element, "ParentHash", val );
  base_node->append_node( node );
  
  val = doc->allocate_string( flagsstrm.str().c_str() );
  node = doc->allocate_node( node_element, "Flags", val );
  base_node->append_node( node );
  
  if( m_lowerEnergy != 0.0 || m_upperEnergy != 0.0 )
  {
    snprintf( buffer, sizeof(buffer), "%1.8E", m_lowerEnergy );
    val = doc->allocate_string( buffer );
    node = doc->allocate_node( node_element, "LowerEnergy", val );
    base_node->append_node( node );
    
    snprintf( buffer, sizeof(buffer), "%1.8E", m_upperEnergy );
    val = doc->allocate_string( buffer );
    node = doc->allocate_node( node_element, "UpperEnergy", val );
    base_node->append_node( node );
  }
  
  
  if( m_geomType == EffGeometryType::FixedGeomTotalAct )
  {
    // Added 20230916, e.g., for InterSpec v1.0.12
    //  - but then made irrelevant before v1.0.12 released, on 20231011
    // This section of code can be removed
    node = doc->allocate_node( node_element, "FixedGeometry", "1" );
    base_node->append_node( node );
  }//if( m_geomType == EffGeometryType::FixedGeomTotalAct )
  
  
  // Added 20231011 to describe geometry type
  const char *geom_type_str = "FAR-FIELD";
  switch( m_geomType )
  {
    case EffGeometryType::FarFieldIntrinsic:   break;  // Keep as "FAR-FIELD" for backward compatibility
    case EffGeometryType::FarFieldAbsolute:    geom_type_str = "FAR-FIELD-ABSOLUTE";  break;
    case EffGeometryType::FixedGeomTotalAct:   geom_type_str = "FIXED-TOTAL";         break;
    case EffGeometryType::FixedGeomActPerCm2:  geom_type_str = "FIXED-PER-CM2";       break;
    case EffGeometryType::FixedGeomActPerM2:   geom_type_str = "FIXED-PER-M2";        break;
    case EffGeometryType::FixedGeomActPerGram: geom_type_str = "FIXED-PER-GRAM";      break;
  }//switch( m_geomType )

  node = doc->allocate_node( node_element, "Geometry", geom_type_str );
  base_node->append_node( node );

  // Serialize absolute efficiency parameters if applicable
  if( m_geomType == EffGeometryType::FarFieldAbsolute )
  {
    snprintf( buffer, sizeof(buffer), "%1.8E", m_absoluteEfficiencyDistance );
    val = doc->allocate_string( buffer );
    node = doc->allocate_node( node_element, "AbsoluteEfficiencyDistance", val );
    base_node->append_node( node );

    snprintf( buffer, sizeof(buffer), "%i", m_absEffCorrectForAirAtten ? 1 : 0 );
    val = doc->allocate_string( buffer );
    node = doc->allocate_node( node_element, "AbsEffCorrectForAirAtten", val );
    base_node->append_node( node );
  }//if( m_geomType == EffGeometryType::FarFieldAbsolute )


  if( m_createdUtc )
  {
    stringstream strm;
    strm << m_createdUtc;
    val = doc->allocate_string( strm.str().c_str() );
    node = doc->allocate_node( node_element, "CreationTimeUtc", val );
    base_node->append_node( node );
  }
  
  if( m_lastUsedUtc )
  {
    stringstream strm;
    strm << m_lastUsedUtc;
    val = doc->allocate_string( strm.str().c_str() );
    node = doc->allocate_node( node_element, "LastUsedTimeUtc", val );
    base_node->append_node( node );
  }

  if( m_peakFitDetPrefs )
    m_peakFitDetPrefs->toXml( base_node, doc );

  if( have_eff_uncert )
    eff_uncert->toXml( base_node, doc );

  if( m_totalEfficiency )
    m_totalEfficiency->toXml( base_node, doc, "TotalEfficiency" );

  if( m_measuredPoints && !m_measuredPoints->empty() )
    m_measuredPoints->toXml( base_node, doc );

  if( m_ceeloResponse )
    append_ceelo_response_node( base_node, doc, *m_ceeloResponse );

  // Only when no response carries it (see #efficiencyMultiple).
  if( m_efficiencyMultiple )
  {
    assert( !m_ceeloResponse );
    snprintf( buffer, sizeof(buffer), "%.17g", *m_efficiencyMultiple );
    const char *val = doc->allocate_string( buffer );
    base_node->append_node( doc->allocate_node( node_element, "EfficiencyMultiple", val ) );
  }

  // The geometry is written alongside a response, not just instead of one - see the same note in
  //  drfExtraToXmlString().  A response carries its own descriptor, but detaching it must not be
  //  what loses the detector its shape.
  if( m_geometry )
    append_ceelo_geometry_node( base_node, doc, *m_geometry );

  if( geometryDisabled() )  //see drfExtraToXmlString()
    base_node->append_node( doc->allocate_node( node_element, "GeometryDisabled", "1" ) );

  if( !m_fixedGeomSetupXml.empty() )
  {
    const char *val = doc->allocate_string( m_fixedGeomSetupXml.c_str(),
                                            m_fixedGeomSetupXml.size() + 1 );
    xml_node<char> *setup = doc->allocate_node( node_element,
                                    "FixedGeomSourceSetup", val,
                                    20, m_fixedGeomSetupXml.size() );
    base_node->append_node( setup );
  }

  // Doesnt change the version written: older readers look nodes up by name, and skip it.
  if( m_appearance )
    m_appearance->toXml( base_node, doc );

  if( m_pileupResolvingTime )  //as the appearance: no version change
    append_pileup_node( base_node, doc, *m_pileupResolvingTime );
}//toXml(...)


void DetectorPeakResponse::fromXml( const ::rapidxml::xml_node<char> *parent )
{
  using namespace rapidxml;
  using ::rapidxml::internal::compare;

  if( !parent )
    throw runtime_error( "DetectorPeakResponse::fromXml(...): invalid input" );

  if( !compare( parent->name(), parent->name_size(), "DetectorPeakResponse", 20, false ) )
    throw std::logic_error( "DetectorPeakResponse::fromXml(...): invalid input node name" );

  const xml_attribute<char> *att = parent->first_attribute( "version", 7 );

  int version;
  if( !att || !att->value() || (sscanf(att->value(), "%i", &version)!=1) )
    throw runtime_error( "DetectorPeakResponse invalid version" );

  if( version > sm_xmlSerializationVersion )
    throw XmlUtils::FormatTooNew( "Invalid DetectorPeakResponse version" );

  const xml_node<char> *node = parent->first_node( "Name", 4 );
  if( !node || !node->value() )
    throw runtime_error( "DetectorPeakResponse missing Name node" );
  m_name = node->value();


  node = parent->first_node( "Description", 11 );
  if( !node || !node->value() )
    throw runtime_error( "DetectorPeakResponse missing Description node" );
  m_description = node->value();



  m_geomType = EffGeometryType::FarFieldIntrinsic;

  node = parent->first_node( "FixedGeometry", 13 );
  if( node )
  {
    // Added 20230916, e.g., for InterSpec v1.0.12
    if( compare(node->value(), node->value_size(), "1", 1, false)
       || compare(node->value(), node->value_size(), "true", 4, false) )
    {
      m_geomType = EffGeometryType::FixedGeomTotalAct;
    }else if( !compare(node->value(), node->value_size(), "0", 1, false)
             && !compare(node->value(), node->value_size(), "false", 5, false) )
    {
      throw runtime_error( "DetectorPeakResponse invalid FixedGeometry ('"
                          + SpecUtils::xml_value_str(node) + "')" );
    }
  }//if( not "FixedGeometry" node )


  // Geometry node added 20231011 to describe geometry type
  node = parent->first_node( "Geometry", 8 );
  if( !node && (version >= 1) && (m_geomType != EffGeometryType::FixedGeomTotalAct) )
    throw runtime_error( "DetectorPeakResponse no Geometry node" );

  if( node )
  {
    if( compare(node->value(), node->value_size(), "FAR-FIELD", 9, false) )
      m_geomType = EffGeometryType::FarFieldIntrinsic;
    else if( compare(node->value(), node->value_size(), "FAR-FIELD-ABSOLUTE", 18, false) )
      m_geomType = EffGeometryType::FarFieldAbsolute;
    else if( compare(node->value(), node->value_size(), "FIXED-TOTAL", 11, false) )
      m_geomType = EffGeometryType::FixedGeomTotalAct;
    else if( compare(node->value(), node->value_size(), "FIXED-PER-CM2", 13, false) )
      m_geomType = EffGeometryType::FixedGeomActPerCm2;
    else if( compare(node->value(), node->value_size(), "FIXED-PER-M2", 12, false) )
      m_geomType = EffGeometryType::FixedGeomActPerM2;
    else if( compare(node->value(), node->value_size(), "FIXED-PER-GRAM", 14, false) )
      m_geomType = EffGeometryType::FixedGeomActPerGram;
    else
      throw runtime_error( "DetectorPeakResponse has Geometry value: "
                          + string(node->value(), node->value() + node->value_size()) );
  }//if( node )

  // Parse absolute efficiency parameters if applicable
  if( m_geomType == EffGeometryType::FarFieldAbsolute )
  {
    m_absoluteEfficiencyDistance = XmlUtils::get_float_node_value( parent, "AbsoluteEfficiencyDistance" );

    if( m_absoluteEfficiencyDistance < 0.0 )
      throw runtime_error( "DetectorPeakResponse AbsoluteEfficiencyDistance must be >= 0 for FAR-FIELD-ABSOLUTE geometry" );

    // Try to get air attenuation correction flag; default to true if not present
    try
    {
      m_absEffCorrectForAirAtten = XmlUtils::get_bool_node_value( parent, "AbsEffCorrectForAirAtten" );
    }catch( ... )
    {
      m_absEffCorrectForAirAtten = true;  // Default value
    }
  }else
  {
    m_absoluteEfficiencyDistance = -1.0;
    m_absEffCorrectForAirAtten = true;
  }

  node = parent->first_node( "DetectorDiameter", 16 );
  if( (!node || !node->value()) && ((m_geomType == EffGeometryType::FarFieldIntrinsic) || (m_geomType == EffGeometryType::FarFieldAbsolute)) )
    throw runtime_error( "DetectorPeakResponse missing DetectorDiameter node" );
  if( node && node->value() )
  {
    if( !SpecUtils::parse_float( node->value(), node->value_size(), m_detectorDiameter ) )
      throw runtime_error( "DetectorPeakResponse invalid DetectorDiameter value" );
    if( IsInf(m_detectorDiameter) || IsNan(m_detectorDiameter) || (m_detectorDiameter < 0.0f) )
      throw runtime_error( "DetectorPeakResponse DetectorDiameter out of range" );
  }else
  {
    m_detectorDiameter = 0.0;
  }

  m_detectorSetback = 0.0;
  node = parent->first_node( "DetectorSetback", 15 );
  if( node && node->value() )
  {
    if( !SpecUtils::parse_double( node->value(), node->value_size(), m_detectorSetback ) )
      throw runtime_error( "DetectorPeakResponse invalid DetectorSetback value" );
    if( IsInf(m_detectorSetback) || IsNan(m_detectorSetback) )
      throw runtime_error( "DetectorPeakResponse DetectorSetback out of range" );
    if( m_detectorSetback < 0.0 )
      m_detectorSetback = 0.0;
  }//if( DetectorSetback node found )

  node = parent->first_node( "EfficiencySource", 16 );
  if( !node || !node->value() )
    throw runtime_error( "DetectorPeakResponse missing EfficiencySource node" );

  if( compare(node->value(),node->value_size(),"GadrasEfficiencyDefintion",25,false)
     || compare(node->value(),node->value_size(),"DefaultGadrasDrf",16,false) )
  {
    m_efficiencySource = DrfSource::DefaultGadrasDrf;
  }else if( compare(node->value(),node->value_size(),   "SimpleMassEfficiencyDefintion",29,false)
           || compare(node->value(),node->value_size(),"RelativeEfficiencyDefintion",27,false)
           || compare(node->value(),node->value_size(),"UserAddedRelativeEfficiencyDrf",30,false) )
  {
    m_efficiencySource = DrfSource::UserAddedRelativeEfficiencyDrf;
  }else if( compare(node->value(),node->value_size(),"DefaultRelativeEfficiencyDrf",28,false) )
  {
    m_efficiencySource = DrfSource::DefaultRelativeEfficiencyDrf;
  }else if( compare(node->value(),node->value_size(),"UserImportedEfficiencyCsvDrf",28,false) )
  {
    // Written by #toXml for this source; it used to be read back as UserImportedIntrisicEfficiencyDrf.
    m_efficiencySource = DrfSource::UserImportedEfficiencyCsvDrf;
  }else if( compare(node->value(),node->value_size(),"UserUploadedEfficiencyCsv",25,false)
          || compare(node->value(),node->value_size(),"UserImportedIntrisicEfficiencyDrf",33,false) )
  {
    m_efficiencySource = DrfSource::UserImportedIntrisicEfficiencyDrf;
  }else if( compare(node->value(),node->value_size(),"UserEfficiencyEquationSpecified",31,false)
          || compare(node->value(),node->value_size(),"UserSpecifiedFormulaDrf",23,false) )
  {
    m_efficiencySource = DrfSource::UserSpecifiedFormulaDrf;
  }else if( compare(node->value(),node->value_size(),"UnknownEfficiencySource",23,false)
          || compare(node->value(),node->value_size(),"UnknownDrfSource",16,false) )
  {
    m_efficiencySource = DrfSource::UnknownDrfSource;
  }else if( compare(node->value(),node->value_size(),"UserAddedGadrasDrf",18,false) )
  {
    m_efficiencySource = DrfSource::UserAddedGadrasDrf;
  }else if( compare(node->value(),node->value_size(),"UserImportedGadrasDrf",21,false) )
  {
    m_efficiencySource = DrfSource::UserImportedGadrasDrf;
  }else if( compare(node->value(),node->value_size(),"UserCreatedDrf",14,false) )
  {
    m_efficiencySource = UserCreatedDrf;
  }else if( compare(node->value(),node->value_size(),"FromSpectrumFileDrf",19,false) )
  {
    m_efficiencySource = FromSpectrumFileDrf;
  }else if( compare(node->value(),node->value_size(),"ISOCS",5,false) )
  {
    m_efficiencySource = IsocsEcc;
  }else if( compare(node->value(),node->value_size(),"AngleOutx",9,false) )
  {
    m_efficiencySource = AngleOutx;
  }else if( compare(node->value(),node->value_size(),"GadrasDetectorDatOnly",21,false) )
  {
    m_efficiencySource = GadrasDetectorDatOnly;
  }else if( compare(node->value(),node->value_size(),"CharacterizationParFile",23,false) )
  {
    m_efficiencySource = CharacterizationParFile;
  }else
  {
    throw runtime_error( "DetectorPeakResponse: invalid EfficiencySource value" );
  }

  
  // The efficiency representation is parsed into locals and assembled into
  //  #m_efficiency below (the rich uncertainty is attached after that).
  float efficiencyEnergyUnits = static_cast<float>( PhysicalUnits::keV );
  EfficiencyFnctForm efficiencyForm = kNumEfficiencyFnctForms;
  vector<EnergyEfficiencyPair> energyEfficiencies;
  string efficiencyFormula;
  vector<float> expOfLogCoeffs, expOfLogCoeffUncerts;

  node = parent->first_node( "EfficiencyEnergyUnits", 21 );
  if( !node || !node->value() )
    throw runtime_error( "DetectorPeakResponse missing EfficiencyEnergyUnits node" );
  if( !SpecUtils::parse_float( node->value(), node->value_size(), efficiencyEnergyUnits ) )
    throw runtime_error( "DetectorPeakResponse invalid EfficiencyEnergyUnits value" );
  if( IsInf(efficiencyEnergyUnits) || IsNan(efficiencyEnergyUnits) || (efficiencyEnergyUnits <= 0.0f) )
    throw runtime_error( "DetectorPeakResponse EfficiencyEnergyUnits out of range" );
  
  
  node = parent->first_node( "ResolutionForm", 14 );
  if( !node || !node->value() )
    throw runtime_error( "DetectorPeakResponse missing ResolutionForm node" );
  
  if( compare(node->value(),node->value_size(),"GadrasResolutionFcn",19,false) )
    m_resolutionForm = kGadrasResolutionFcn;
  else if( compare(node->value(),node->value_size(),"SqrtEnergyPlusInverse",21,false) )
    m_resolutionForm = kSqrtEnergyPlusInverse;
  else if( compare(node->value(),node->value_size(),"ConstantPlusSqrtEnergy",22,false) )
    m_resolutionForm = kConstantPlusSqrtEnergy;
  else if( compare(node->value(),node->value_size(),"SqrtPolynomial",14,false) )
    m_resolutionForm = kSqrtPolynomial;
  else if( compare(node->value(),node->value_size(),"Undefined",9,false) )
    m_resolutionForm = kNumResolutionFnctForm;
  else
    m_resolutionForm = kNumResolutionFnctForm;
    //throw runtime_error( "DetectorPeakResponse: invalid ResolutionForm value" );
  
  
  node = parent->first_node( "EfficiencyForm", 14 );
  if( !node || !node->value() )
    throw runtime_error( "DetectorPeakResponse missing EfficiencyForm node" );
  
  if( compare(node->value(),node->value_size(),"EnergyEfficiencyPairs",21,false) )
    efficiencyForm = kEnergyEfficiencyPairs;
  else if( compare(node->value(),node->value_size(),"FunctialEfficienyForm",21,false) )
    efficiencyForm = kFunctialEfficienyForm;
  else if( compare(node->value(),node->value_size(),"ExpOfLogPowerSeries",19,false) )
    efficiencyForm = kExpOfLogPowerSeries;
  else if( compare(node->value(),node->value_size(),"Undefined",9,false) )
    efficiencyForm = kNumEfficiencyFnctForms;
  else
    throw runtime_error( "DetectorPeakResponse: invalid EfficiencyForm value" );

  m_resolutionCoeffs.clear();
  m_resolutionUncerts.clear();
  if( m_resolutionForm != kNumResolutionFnctForm )
  {
    node = parent->first_node( "ResolutionCoefficients", 22 );
    if( node && node->value() )
    {
      SpecUtils::split_to_floats( node->value(), node->value_size(), m_resolutionCoeffs );
      if( m_resolutionCoeffs.size() > 20 )
        throw runtime_error( "DetectorPeakResponse: too many resolution coefficients" );
    }

    // Optional (version 7); discarded if it doesnt match the coefficients
    node = XML_FIRST_NODE(parent, "ResolutionCoefficientUncerts");
    if( node && node->value() )
    {
      SpecUtils::split_to_floats( node->value(), node->value_size(), m_resolutionUncerts );
      if( m_resolutionUncerts.size() != m_resolutionCoeffs.size() )
        m_resolutionUncerts.clear();
    }
  }//if( m_resolutionForm != kNumResolutionFnctForm )

  node = parent->first_node( "EnergyEfficiencies", 18 );
  if( node && node->value() )
  {
    vector<float> values;
    SpecUtils::split_to_floats( node->value(), node->value_size(), values );
    if( (values.size()%2) != 0 )
      throw runtime_error( "DetectorPeakResponse: invalid number of energy efficiency pairs" );
    if( values.size() > 10000 )
      throw runtime_error( "DetectorPeakResponse: too many energy efficiency pairs" );

    for( size_t i = 0; i < values.size(); i += 2 )
    {
      EnergyEfficiencyPair p;
      p.energy = values[i];
      p.efficiency = values[i+1];
      energyEfficiencies.push_back( p );
    }
  }//if( node && node->value() )

  node = parent->first_node( "EfficiencyFormula", 17 );
  if( node && node->value() )
  {
    efficiencyFormula = node->value();
    SpecUtils::trim( efficiencyFormula );
  }//if( node && node->value() )

  node = XML_FIRST_NODE(parent, "ExpOfLogPowerSeriesCoeffs");
  if( node && node->value() )
  {
    SpecUtils::split_to_floats( node->value(), node->value_size(), expOfLogCoeffs );
    if( expOfLogCoeffs.size() > 25 )
      throw runtime_error( "DetectorPeakResponse: too many ExpOfLogPowerSeries coefficients" );
  }

  node = XML_FIRST_NODE(parent, "ExpOfLogPowerSeriesUncerts");
  if( node && node->value() )
  {
    SpecUtils::split_to_floats( node->value(), node->value_size(), expOfLogCoeffUncerts );
    if( expOfLogCoeffUncerts.size() > 25 )
      throw runtime_error( "DetectorPeakResponse: too many ExpOfLogPowerSeries uncertainties" );
  }

  if( !expOfLogCoeffUncerts.empty()
     && (expOfLogCoeffUncerts.size() != expOfLogCoeffs.size()) )
    throw runtime_error( "DetectorPeakResponse number eff coeffs doesnt match number of uncerts" );

  // Assemble the efficiency curve from the parsed representation (throws on an
  //  un-parsable formula, matching the legacy behavior).
  {
    std::shared_ptr<DetectorEfficiencyCurve> eff = std::make_shared<DetectorEfficiencyCurve>();
    try
    {
      eff->setRawFields( efficiencyForm, efficiencyEnergyUnits, energyEfficiencies,
                         efficiencyFormula, expOfLogCoeffs, expOfLogCoeffUncerts );
    }catch( std::exception &e )
    {
      throw runtime_error( "Invalid detector efficiency in XML: " + string(e.what()) );
    }
    m_efficiency = eff;
  }


  node = parent->first_node( "Hash", 4 );
  if( !node || !node->value() )
    throw runtime_error( "DetectorPeakResponse missing Hash node" );
  if( !(stringstream(node->value()) >> m_hash) )
    throw runtime_error( "DetectorPeakResponse invalid Hash" );
  
  node = parent->first_node( "ParentHash", 10 );
  if( !node || !node->value() )
    throw runtime_error( "DetectorPeakResponse missing ParentHash node" );
  if( !(stringstream(node->value()) >> m_parentHash) )
    throw runtime_error( "DetectorPeakResponse invalid ParentHash" );
  
  
  
  node = parent->first_node( "Flags", 5 );
  if( node && node->value_size() )
  {
    if( !(stringstream(node->value()) >> m_flags) )
      throw runtime_error( "DetectorPeakResponse invalid Flags" );
  }else
  {
    m_flags = 0;
  }
  
  
  node = parent->first_node( "LowerEnergy", 11 );
  if( node && node->value_size() )
  {
    if( !SpecUtils::parse_double( node->value(), node->value_size(), m_lowerEnergy ) )
      throw runtime_error( "DetectorPeakResponse invalid LowerEnergy value" );
    if( IsInf(m_lowerEnergy) || IsNan(m_lowerEnergy) )
      throw runtime_error( "DetectorPeakResponse LowerEnergy out of range" );
  }else
  {
    m_lowerEnergy = 0.0;
  }

  node = parent->first_node( "UpperEnergy", 11 );
  if( node && node->value_size() )
  {
    if( !SpecUtils::parse_double( node->value(), node->value_size(), m_upperEnergy ) )
      throw runtime_error( "DetectorPeakResponse invalid UpperEnergy value" );
    if( IsInf(m_upperEnergy) || IsNan(m_upperEnergy) )
      throw runtime_error( "DetectorPeakResponse UpperEnergy out of range" );
  }else
  {
    m_upperEnergy = 0.0;
  }
  
  node = parent->first_node( "CreationTimeUtc", 15 );
  if( node && node->value_size() )
  {
    if( !(stringstream(node->value()) >> m_createdUtc) )
      throw runtime_error( "DetectorPeakResponse invalid CreationTimeUtc" );
  }else
  {
    m_createdUtc = 0;
  }
  
  node = parent->first_node( "LastUsedTimeUtc", 15 );
  if( node && node->value_size() )
  {
    if( !(stringstream(node->value()) >> m_lastUsedUtc) )
      throw runtime_error( "DetectorPeakResponse invalid LastUsedTimeUtc" );
  }else
  {
    m_lastUsedUtc = 0;
  }

  node = parent->first_node( "PeakFitDetPrefs", 15 );
  if( node )
  {
    auto prefs = make_shared<PeakFitDetPrefs>();
    prefs->fromXml( node );
    m_peakFitDetPrefs = prefs;
  }else
  {
    m_peakFitDetPrefs.reset();
  }

  // Optional efficiency uncertainty and total efficiency, added in version 5;
  //  simply absent in older XML.  The uncertainty is attached to the (already
  //  assembled) efficiency curve.
  node = parent->first_node( "EfficiencyUncert", 16 );
  if( node )
  {
    auto uncert = make_shared<DetectorEfficiencyUncert>();
    uncert->fromXml( node );
    if( !uncert->isEmpty() )
    {
      std::shared_ptr<DetectorEfficiencyCurve> eff
                  = std::make_shared<DetectorEfficiencyCurve>( *m_efficiency );
      eff->setUncertainty( uncert );
      m_efficiency = eff;
    }
  }//if( node )

  m_totalEfficiency.reset();
  node = parent->first_node( "TotalEfficiency", 15 );
  if( node )
  {
    auto curve = make_shared<DetectorEfficiencyCurve>();
    curve->fromXml( node );
    if( !curve->isValid() )
      throw runtime_error( "DetectorPeakResponse: invalid TotalEfficiency node" );
    m_totalEfficiency = curve;
  }

  // Optional raw measured points and MC-parameterized response, added in
  //  version 6; simply absent in older XML.
  m_measuredPoints.reset();
  node = parent->first_node( "MeasuredEffPoints", 17 );
  if( node )
  {
    auto points = make_shared<MeasuredDrfPoints>();
    points->fromXml( node );
    if( !points->empty() )
      m_measuredPoints = points;
  }

  assignCeeloResponse( nullptr );
  m_efficiencyMultiple.reset();  //after detaching, which would have kept the old response's scale
  node = parent->first_node( "CeeLoResponse", 13 );
  if( node )
    assignCeeloResponse( parse_ceelo_response_node( node ) );  //throws on invalid content

  // Version 8; an attached response carries the multiple itself, so toXml never writes both.
  node = parent->first_node( "EfficiencyMultiple", 18 );
  if( node )
  {
    double multiple = 1.0;
    if( !SpecUtils::parse_double( node->value(), node->value_size(), multiple )
        || !(multiple > 0.0) || !std::isfinite(multiple) )
      throw runtime_error( "DetectorPeakResponse: invalid EfficiencyMultiple" );

    if( m_ceeloResponse )
      throw runtime_error( "DetectorPeakResponse: an EfficiencyMultiple beside a CeeLoResponse,"
                           " which carries its own" );
    m_efficiencyMultiple = (multiple != 1.0) ? std::optional<double>( multiple ) : std::nullopt;
  }//if( node )

  // The stated physical geometry (version 7).  Read even when a response is attached (whose own
  //  descriptor `geometry()` prefers), so detaching the response leaves the geometry behind.
  m_geometry.reset();
  node = parent->first_node( "CeeLoGeometry", 13 );
  if( node )
    m_geometry = parse_ceelo_geometry_node( node );  //throws on invalid content

  m_geometryDisabled = !!parent->first_node( "GeometryDisabled", 16 );

  m_fixedGeomSetupXml.clear();
  node = parent->first_node( "FixedGeomSourceSetup", 20 );
  if( node )
    m_fixedGeomSetupXml.assign( node->value(), node->value_size() );

  // Cosmetic, so a bad one is dropped rather than failing the DRF.
  m_appearance.reset();
  try
  {
    m_appearance = DrfAppearance::fromXml( parent->first_node( "Appearance", 10 ) );
  }catch( std::exception &e )
  {
    cerr << "DetectorPeakResponse::fromXml: ignoring the appearance: " << e.what() << endl;
  }

  m_pileupResolvingTime = parse_pileup_node( parent );
}//void fromXml( ::rapidxml::xml_node<char> *parent )



#if( PERFORM_DEVELOPER_CHECKS )
void DetectorPeakResponse::equalEnough( const DetectorPeakResponse &lhs,
                                        const DetectorPeakResponse &rhs )
{
  char buffer[512];
  
  if( lhs.m_name != rhs.m_name )
  {
    snprintf( buffer, sizeof(buffer), "DetectorPeakResponse: name of LHS ('%s')"
             " doesnt match RHS ('%s')",
             lhs.m_name.c_str(), rhs.m_name.c_str() );
    throw runtime_error(buffer);
  }

  if( lhs.m_description != rhs.m_description )
  {
    snprintf( buffer, sizeof(buffer), "DetectorPeakResponse: name of LHS ('%s')"
             " doesnt match RHS ('%s')",
             lhs.m_description.c_str(), rhs.m_description.c_str() );
    throw runtime_error(buffer);
  }
  
  if( fabs(lhs.m_detectorDiameter - rhs.m_detectorDiameter) > 0.001 )
  {
    snprintf( buffer, sizeof(buffer), "DetectorPeakResponse: detector diameter"
              " of LHS (%1.8E) doesnt match RHS (%1.8E)",
             lhs.m_detectorDiameter, rhs.m_detectorDiameter );
    throw runtime_error(buffer);
  }

  if( fabs(lhs.m_detectorSetback - rhs.m_detectorSetback) > 0.001 )
  {
    snprintf( buffer, sizeof(buffer), "DetectorPeakResponse: detector setback"
              " of LHS (%1.8E) doesnt match RHS (%1.8E)",
             lhs.m_detectorSetback, rhs.m_detectorSetback );
    throw runtime_error(buffer);
  }

  if( fabs(lhs.efficiencyMultiple() - rhs.efficiencyMultiple()) > 1.0E-6*lhs.efficiencyMultiple() )
  {
    snprintf( buffer, sizeof(buffer), "DetectorPeakResponse: efficiency multiple"
              " of LHS (%1.8E) doesnt match RHS (%1.8E)",
             lhs.efficiencyMultiple(), rhs.efficiencyMultiple() );
    throw runtime_error(buffer);
  }


  if( lhs.m_resolutionForm != rhs.m_resolutionForm )
  {
    snprintf( buffer, sizeof(buffer), "DetectorPeakResponse: resolution"
              " functional form of LHS (%i) doesnt match RHS (%i)",
             int(lhs.m_resolutionForm), int(rhs.m_resolutionForm) );
    throw runtime_error(buffer);
  }
  
  
  if( lhs.m_resolutionCoeffs.size() != rhs.m_resolutionCoeffs.size() )
  {
    snprintf( buffer, sizeof(buffer), "DetectorPeakResponse: size of"
             " resolution coefficients of LHS (%i) doesnt match RHS (%i)",
             int(lhs.m_resolutionCoeffs.size()),
             int(rhs.m_resolutionCoeffs.size()) );
    throw runtime_error(buffer);
  }
  
  for( size_t i = 0; i < lhs.m_resolutionCoeffs.size(); ++i )
  {
    const float a = lhs.m_resolutionCoeffs[i];
    const float b = rhs.m_resolutionCoeffs[i];
    if( fabs(a-b) > (1.0E-5 * std::max(fabs(a),fabs(b))) )
    {
      snprintf( buffer, sizeof(buffer), "DetectorPeakResponse: resolution"
      " coefficient %i of LHS (%1.8E) doesnt match RHS (%1.8E)", int(i), a, b );
      throw runtime_error( buffer );
    }
  }

  if( lhs.m_resolutionUncerts.size() != rhs.m_resolutionUncerts.size() )
  {
    snprintf( buffer, sizeof(buffer), "DetectorPeakResponse: size of"
             " resolution coefficient uncertainties of LHS (%i) doesnt match RHS (%i)",
             int(lhs.m_resolutionUncerts.size()),
             int(rhs.m_resolutionUncerts.size()) );
    throw runtime_error(buffer);
  }

  for( size_t i = 0; i < lhs.m_resolutionUncerts.size(); ++i )
  {
    const float a = lhs.m_resolutionUncerts[i];
    const float b = rhs.m_resolutionUncerts[i];
    if( fabs(a-b) > (1.0E-5 * std::max(fabs(a),fabs(b))) )
    {
      snprintf( buffer, sizeof(buffer), "DetectorPeakResponse: resolution"
      " coefficient uncertainty %i of LHS (%1.8E) doesnt match RHS (%1.8E)", int(i), a, b );
      throw runtime_error( buffer );
    }
  }
  
  if( lhs.m_efficiencySource != rhs.m_efficiencySource )
  {
    snprintf( buffer, sizeof(buffer), "DetectorPeakResponse: efficiency source"
             " of LHS (%i) doesnt match RHS (%i)",
             int(lhs.m_efficiencySource),
             int(rhs.m_efficiencySource) );
    throw runtime_error(buffer);
  }
  
  // The full-energy efficiency (form, units, representation, coefficient
  //  uncertainties, and rich uncertainty) all live in m_efficiency now.
  DetectorEfficiencyCurve::equalEnough( *lhs.m_efficiency, *rhs.m_efficiency );

  if( lhs.m_hash != rhs.m_hash )
  {
    //should use PRIu64 instead of casting, but whatever
    snprintf( buffer, sizeof(buffer), "DetectorPeakResponse: hash of LHS (%llud)"
              " doesnt match RHS (%llud)",
              (long long unsigned int)lhs.m_hash,
              (long long unsigned int)rhs.m_hash );
    throw runtime_error(buffer);
  }

  if( lhs.m_parentHash != rhs.m_parentHash )
  {
    snprintf( buffer, sizeof(buffer), "DetectorPeakResponse: hash of LHS (%llud)"
              " doesnt match RHS (%llud)",
              (long long unsigned int)lhs.m_parentHash,
              (long long unsigned int)rhs.m_parentHash );
    throw runtime_error(buffer);
  }
  
  if( lhs.m_flags != rhs.m_flags )
  {
    snprintf( buffer, sizeof(buffer), "DetectorPeakResponse: flags of LHS (%llud)"
             " doesnt match RHS (%llud)",
             (long long unsigned int)lhs.m_flags,
             (long long unsigned int)rhs.m_flags );
    throw runtime_error(buffer);
  }
  
  if( fabs(lhs.m_lowerEnergy - rhs.m_lowerEnergy) > 0.01 )
  {
    snprintf( buffer, sizeof(buffer), "DetectorPeakResponse: lower energy"
             " of LHS (%1.8E) doesnt match RHS (%1.8E)",
             lhs.m_lowerEnergy, rhs.m_lowerEnergy );
    throw runtime_error(buffer);
  }
  
  if( fabs(lhs.m_upperEnergy - rhs.m_upperEnergy) > 0.01 )
  {
    snprintf( buffer, sizeof(buffer), "DetectorPeakResponse: upper energy"
             " of LHS (%1.8E) doesnt match RHS (%1.8E)",
             lhs.m_upperEnergy, rhs.m_upperEnergy );
    throw runtime_error(buffer);
  }
  
  if( lhs.m_createdUtc != rhs.m_createdUtc )
  {
    snprintf( buffer, sizeof(buffer), "DetectorPeakResponse: CreationTimeUtc"
             " of LHS (%lld) doesnt match RHS (%llud)",
             static_cast<long long int>(lhs.m_createdUtc),
             static_cast<long long int>(rhs.m_createdUtc) );
    throw runtime_error(buffer);
  }
  
  if( lhs.m_lastUsedUtc != rhs.m_lastUsedUtc )
  {
    snprintf( buffer, sizeof(buffer), "DetectorPeakResponse: LastUsedTimeUtc"
             " of LHS (%lld) doesnt match RHS (%llud)",
             static_cast<long long int>(lhs.m_lastUsedUtc),
             static_cast<long long int>(rhs.m_lastUsedUtc) );
    throw runtime_error(buffer);
  }

  if( (!lhs.m_totalEfficiency) != (!rhs.m_totalEfficiency) )
    throw runtime_error( "DetectorPeakResponse: availability of total"
                         " efficiency doesnt match" );

  if( lhs.m_totalEfficiency && rhs.m_totalEfficiency )
    DetectorEfficiencyCurve::equalEnough( *lhs.m_totalEfficiency, *rhs.m_totalEfficiency );

  if( (!lhs.m_measuredPoints) != (!rhs.m_measuredPoints) )
    throw runtime_error( "DetectorPeakResponse: availability of measured"
                         " efficiency points doesnt match" );

  if( lhs.m_measuredPoints && rhs.m_measuredPoints )
    MeasuredDrfPoints::equalEnough( *lhs.m_measuredPoints, *rhs.m_measuredPoints );

  if( (!lhs.m_ceeloResponse) != (!rhs.m_ceeloResponse) )
    throw runtime_error( "DetectorPeakResponse: availability of CeeLo"
                         " response doesnt match" );

  // The CeeLo XML codec is bit-stable, so content hashes match exactly after
  //  a serialization round trip.
  if( lhs.m_ceeloResponse && rhs.m_ceeloResponse
      && (lhs.m_ceeloResponse->content_hash() != rhs.m_ceeloResponse->content_hash()) )
    throw runtime_error( "DetectorPeakResponse: CeeLo response content"
                         " doesnt match" );

  // The physical geometry a DRF carries without a response (an ANGLE / Detector.dat import) is
  //  serialized too, so a round trip that drops or corrupts it must be caught here - `m_hash` can
  //  not catch it, since fromXml restores the hash the file declared rather than recomputing it.
  const shared_ptr<const ceelo::GeometryDescriptor> lhs_geom = lhs.storedGeometry();
  const shared_ptr<const ceelo::GeometryDescriptor> rhs_geom = rhs.storedGeometry();
  if( (!lhs_geom) != (!rhs_geom) )
    throw runtime_error( "DetectorPeakResponse: availability of detector"
                         " geometry doesnt match" );

  if( lhs_geom && rhs_geom
      && (lhs_geom->to_xml_string() != rhs_geom->to_xml_string()) )
    throw runtime_error( "DetectorPeakResponse: detector geometry doesnt match" );

  if( lhs.geometryDisabled() != rhs.geometryDisabled() )
    throw runtime_error( "DetectorPeakResponse: whether the detector geometry is disabled doesnt match" );

  if( lhs.geometryModifiedFromImport() != rhs.geometryModifiedFromImport() )
    throw runtime_error( "DetectorPeakResponse: whether the imported geometry was modified doesnt match" );

  if( lhs.geometryModifiedFromImport()
      && (lhs.m_geometry->to_xml_string() != rhs.m_geometry->to_xml_string()) )
    throw runtime_error( "DetectorPeakResponse: modified detector geometry doesnt match" );

  // Not in the hash, so only caught here.
  if( (!lhs.m_appearance) != (!rhs.m_appearance) )
    throw runtime_error( "DetectorPeakResponse: availability of the appearance doesnt match" );

  if( lhs.m_appearance && rhs.m_appearance
      && (lhs.m_appearance->icon_svg != rhs.m_appearance->icon_svg) )
    throw runtime_error( "DetectorPeakResponse: the icon doesnt match" );

  if( lhs.m_appearance && rhs.m_appearance
      && (lhs.m_appearance->model_gltf != rhs.m_appearance->model_gltf) )
    throw runtime_error( "DetectorPeakResponse: the exterior model doesnt match" );

  // Also not in the hash; the XML keeps ~8 significant figures.
  if( (!lhs.m_pileupResolvingTime) != (!rhs.m_pileupResolvingTime) )
    throw runtime_error( "DetectorPeakResponse: availability of the pile-up resolving time doesnt match" );

  if( lhs.m_pileupResolvingTime && rhs.m_pileupResolvingTime )
  {
    const PileupResolvingTime &l = *lhs.m_pileupResolvingTime, &r = *rhs.m_pileupResolvingTime;
    if( (fabs(l.value - r.value) > 1.0E-6*l.value) || (fabs(l.uncert - r.uncert) > 1.0E-5*l.value)
        || (l.fromSumPeaks != r.fromSumPeaks)
        || (fabs(l.fitValue - r.fitValue) > 1.0E-6*l.value) || (fabs(l.fitUncert - r.fitUncert) > 1.0E-5*l.value) )
      throw runtime_error( "DetectorPeakResponse: the pile-up resolving time doesnt match" );
  }
}//void equalEnough(...)
#endif //PERFORM_DEVELOPER_CHECKS



double DetectorPeakResponse::fractionalSolidAngle( const double detDiam,
                                                   const double D,
                                                   const double source_rad )
{
  /*
    See also page 119 in Knoll for approximations where source and detector
    diameters are somewhat comparable to distance of source from detector
    An unverified implementation of that is:
  */
  const double alpha = pow(source_rad/D,2.0);
  const double beta = pow(0.5*detDiam/D,2.0);
  const double F1 = ((5.0/16.0)*beta/pow(1.0+beta,3.5)) - ((35.0/64.0)*beta*beta/pow(1.0+beta,4.5));
  const double F2 = ((35.0/128.0)*beta/pow(1.0+beta,4.5)) - ((315.0/256.0)*beta*beta/pow(1.0+beta,11.0/12.0)) + ((1155.0/1024.0)*beta*beta*beta/pow(1.0+beta,6.5));

  const double omega = 0.5 * ( 1.0 - (1.0/sqrt(1.0+beta)) - ((3.0/8.0)*alpha*beta/pow(1.0+beta,2.5))
                       + alpha*alpha*F1 - alpha*alpha*alpha*F2 );

  return omega;
}//float DetectorPeakResponse::fractionalSolidAngle(...)


double DetectorPeakResponse::fractionalSolidAngle( const double detDiam, const double D ) noexcept
{
  // Using a metric that if you increase the distance by 1%, but get an identical results, you have
  //  hit the limit of numerical accuracy (not perfect, but whatever), using a 5cm Detector:
  //  - original float-based implementation: 12.65 m
  //  - upgrading to doubles: 194698 m
  //  - dividing the "D" through into the sqrt argument, reduced numerical accuracy for both float
  //    and double, as did moving the 0.5 through the parenthesis
  
  const double r = 0.5 * detDiam;
  return 0.5*(1.0 - (D/sqrt(D*D+r*r)));
  
  // The below should be a numerically more stable computation... not tested yet.
  //const double t_0 = D / sqrt((D * D) + (r * r));
  //const double t_1 = fma(D, (-0.5 / hypot(D, r)), 0.5);
  //if (t_0 <= 0.9674535662344166)
  //  return log(exp(t_1));
  //if (t_0 <= 1.0)
  //  return 0.25 * (pow(r, 2.0) / pow(D, 2.0));
  //return log1p(expm1(t_1));
}//double fractionalSolidAngle(...)


double DetectorPeakResponse::efficiency( const float energy, const double dist ) const
{
#if( PERFORM_DEVELOPER_CHECKS )
  // A flat-disk snapshot's curve reproduces its response at ONE distance; at any other it
  //  silently re-extrapolates by the solid-angle ratio - the approximation the snapshot was
  //  built to avoid.  See CeeLoUtils::flatDiskSnapshotAt.
  if( (m_flatDiskSnapshotDistance > 0.0)
      && (fabs(dist - m_flatDiskSnapshotDistance) > 1.0E-6*m_flatDiskSnapshotDistance) )
  {
    log_developer_error( __func__, "A flat-disk snapshot was queried at a different distance"
                                   " than the one it was built for." );
    assert( 0 );
  }
#endif

  // The throw-on-uninitialized contract used to come for free from the efficiency curve; the
  //  response branch below never touches the curve, so a response-only DRF would otherwise
  //  answer with a number where it used to throw.
  if( !isValid() )
    throw runtime_error( "DetectorPeakResponse::efficiency: detector response has not"
                         " been initialized" );

  return efficiencyEval( energy, dist ).value;
}//float efficiency( const float energy ) const


double DetectorPeakResponse::flatDiskSnapshotDistance() const
{
  return m_flatDiskSnapshotDistance;
}//flatDiskSnapshotDistance()


void DetectorPeakResponse::setFlatDiskSnapshotDistance( const double distance )
{
  m_flatDiskSnapshotDistance = distance;
}//setFlatDiskSnapshotDistance(...)


double DetectorPeakResponse::flatDiskEfficiency( const float energy, const double dist ) const
{
  const double fracSolidAngle = fractionalSolidAngle( m_detectorDiameter, dist + m_detectorSetback );
  return fracSolidAngle * farFieldIntrinsicEfficiency( energy );
}//double flatDiskEfficiency( const float energy, const double dist ) const


double DetectorPeakResponse::modeledCrystalDiameter() const
{
  if( isFixedGeometry() )
    return 0.0;

  // The active crystal face is what #intrinsicEfficiencyEval quotes a response's intrinsic against
  if( m_ceeloResponse )
    return 2.0 * CeeLoUtils::activeFaceRadius( m_ceeloResponse->descriptor ) * PhysicalUnits::cm;

  return m_detectorDiameter;
}//modeledCrystalDiameter()


double DetectorPeakResponse::modeledCrystalSetback() const
{
  if( isFixedGeometry() )
    return 0.0;

  if( m_ceeloResponse )
    return CeeLoUtils::activeFaceSetback( m_ceeloResponse->descriptor ) * PhysicalUnits::cm;

  return m_detectorSetback;
}//modeledCrystalSetback()


double DetectorPeakResponse::geometricEfficiency( const double distance ) const
{
  if( isFixedGeometry() )
    return 1.0;

  return fractionalSolidAngle( modeledCrystalDiameter(), distance + modeledCrystalSetback() );
}//geometricEfficiency(...)


double DetectorPeakResponse::relativeEfficiencyIeee325() const
{
  // IEEE 325: Co-60 1332.49 keV, point source on axis 25 cm from the detector face; a 3x3 inch
  //  NaI(Tl) crystal gives 1.2E-3 full-energy-peak counts per emitted gamma there.
  const float co60_energy = 1332.49f;
  const double nai3x3_abs_eff = 1.2E-3;

  if( !isValid() || isFixedGeometry() )
    return -1.0;

  // A curve whose stated range stops short of 1332 keV would be extrapolated - not a number to quote.
  const bool has_range = ((m_lowerEnergy != 0.0) || (m_upperEnergy != 0.0));
  if( has_range && ((co60_energy < m_lowerEnergy) || (co60_energy > m_upperEnergy)) )
    return -1.0;

  try
  {
    const double eff = efficiency( co60_energy, 25.0*PhysicalUnits::cm );
    if( !std::isfinite(eff) || (eff <= 0.0) )
      return -1.0;

    return 100.0 * eff / nai3x3_abs_eff;
  }catch( std::exception & )
  {
  }

  return -1.0;
}//double relativeEfficiencyIeee325() const


const vector<DetectorPeakResponse::EnergyEfficiencyPair> &DetectorPeakResponse::getEnergyEfficiencyPair() const
{
  return m_efficiency->energyEfficiencies();
}//std::vector<EnergyEfficiencyPair> DetectorPeakResponse::getEnergyEfficiencyPair()


float DetectorPeakResponse::absoluteToIntrinsicMultiple( const float energy ) const
{
  // Only apply corrections for FarFieldAbsolute geometry type
  if( (m_geomType != EffGeometryType::FarFieldAbsolute)
      || (m_absoluteEfficiencyDistance < 0.0) )
    return 1.0f;

  // Calculate geometric correction factor
  const double frac_angle = fractionalSolidAngle( m_detectorDiameter, m_absoluteEfficiencyDistance + m_detectorSetback );
  double factor = 1.0 / frac_angle;

  // Apply air attenuation correction if requested
  if( m_absEffCorrectForAirAtten )
  {
    const double mu = GammaInteractionCalc::transmission_coefficient_air( energy, m_absoluteEfficiencyDistance );
    const double transmission_frac = exp( -mu );

    if( transmission_frac > 1.0e-10 )
    {
      factor /= transmission_frac;
    }else
    {
      // Essentially total attenuation
      factor = std::numeric_limits<float>::max();
    }
  }

  return static_cast<float>( factor );
}//absoluteToIntrinsicMultiple(...)


bool DetectorPeakResponse::nearlySameEnergy( const float lhs, const float rhs )
{
  // The relative test alone would call 0 and 0 different, so check equality first.
  return (lhs == rhs)
         || (fabs( lhs - rhs ) < 1.0E-5f * std::max( fabs(lhs), fabs(rhs) ));
}//bool nearlySameEnergy( const float lhs, const float rhs )


float DetectorPeakResponse::akimaInterpolate( const float z,
            const std::vector<DetectorPeakResponse::EnergyEfficiencyPair> &xy )
{
  //adapted from http://users-phys.au.dk/fedorov/nucltheo/Numeric/now/interp.pdf
  vector<DetectorPeakResponse::EnergyEfficiencyPair>::const_iterator pos;
  pos = lower_bound( xy.begin(), xy.end(), z );
  const size_t n = xy.size();
  
  if( pos == xy.begin() )
    return xy.front().efficiency;
  if( pos == xy.end() )
    return xy.back().efficiency;
  
  const size_t i = (pos-1) - xy.begin();
  
  const float x_i = xy[i].energy;
  const float x_p1 = xy[i+1].energy;
  const float y_i = xy[i].efficiency;
  const float y_p1 = xy[i+1].efficiency;
  
  const float h_i = (x_p1 - x_i);
  if( h_i == 0.0f ) //duplicate energies - nothing to interpolate between
    return y_i;

  if( (n < 6) || (i < 2) || ((n-i) <= 3)  ) //We'll just use linear interpolation here
  {
    const float d = (z - x_i) / h_i;
    return y_i + d*(y_p1 - y_i);
  }//if( n < 6 )

  const float dx = z - x_i;
  const float A_i = calcA( i, xy );
  const float A_p1 = calcA( i+1, xy );
  const float p_i = (y_p1 - y_i) / h_i;
  const float c_i = (3.0f*p_i - 2.0f*A_i - A_p1) / h_i;
  const float d_i = (A_p1 + A_i - 2.0f*p_i) / h_i / h_i;
  
  return y_i + dx*(A_i + dx*(c_i + dx*d_i));
}//akimaInterpolate(...)


float DetectorPeakResponse::expOfLogPowerSeriesEfficiency( const float energy,
                                           const std::vector<float> &coefs )
{
  const double answer = expOfLogPowerSeriesEfficiency( static_cast<double>(energy),
                                                       coefs.data(), coefs.size() );
  return (answer >= 0.0) ? static_cast<float>(answer) : 0.0f;
}//float expOfLogPowerSeriesEfficiency(...)


double DetectorPeakResponse::expOfLogPowerSeriesEfficiencyUncert( const float energy,
                                                const std::vector<float> &coefs,
                                                const std::vector<float> &covariance )
{
  const size_t ncoef = coefs.size();
  if( !ncoef || (covariance.size() != ncoef*ncoef) || !(energy > 0.0f) )
    return -1.0;

  const double eff = expOfLogPowerSeriesEfficiency( energy, coefs );
  const double lnx = std::log( static_cast<double>(energy) );

  vector<double> jac( ncoef );
  for( size_t i = 0; i < ncoef; ++i )
    jac[i] = eff * std::pow( lnx, static_cast<double>(i) );

  double variance = 0.0;
  for( size_t i = 0; i < ncoef; ++i )
    for( size_t j = 0; j < ncoef; ++j )
      variance += jac[i] * jac[j] * covariance[i*ncoef + j];

  return (std::isfinite(variance) && (variance >= 0.0)) ? std::sqrt( variance ) : -1.0;
}//expOfLogPowerSeriesEfficiencyUncert(...)


float DetectorPeakResponse::farFieldIntrinsicEfficiency( const float energy ) const
{
  // The curve handles the energy/units division and the form dispatch;
  //  throws if undefined.  It is the one element's; see #efficiencyMultiple.
  float eff = static_cast<float>( efficiencyMultiple() * m_efficiency->efficiency( energy ) );

  // Apply absolute-to-intrinsic correction if needed (energy is in keV here)
  if( m_geomType == EffGeometryType::FarFieldAbsolute )
    eff *= absoluteToIntrinsicMultiple( energy );

  return eff;
}//float farFieldIntrinsicEfficiency( const float energy ) const;



std::function<float( float )> DetectorPeakResponse::farFieldIntrinsicEfficiencyFcn() const
{
  if( !m_efficiency || !m_efficiency->isValid() )
    return nullptr;

  // Capture a copy of the curve (cheap shared internals besides the small
  //  vectors); does NOT apply the FarFieldAbsolute correction, matching the
  //  historical behavior of this accessor.
  const DetectorEfficiencyCurve curve = *m_efficiency;
  const double lowerEnergy = m_lowerEnergy;
  const double upperEnergy = m_upperEnergy;
  const double multiple = efficiencyMultiple();  //the curve is the one element's

  // Pairs are clamped to the data range internally (akima); for the formula
  //  and exp-of-log forms we additionally clamp to the DRF energy range.
  const bool clampToRange = (curve.form() != kEnergyEfficiencyPairs);

  return [curve, lowerEnergy, upperEnergy, clampToRange, multiple]( float energy ) -> float {
    if( clampToRange )
    {
      if( (lowerEnergy > 10.0) && (energy < lowerEnergy) )
        energy = static_cast<float>( lowerEnergy );
      else if( (upperEnergy > 10.0) && (energy > upperEnergy) )
        energy = static_cast<float>( upperEnergy );
    }
    return static_cast<float>( multiple * curve.efficiency( energy ) );
  };
}//std::function<float( float )> DetectorPeakResponse::farFieldIntrinsicEfficiencyFcn() const



float DetectorPeakResponse::peakResolutionFWHM( float energy,
                                                ResolutionFnctForm fcnFrm,
                                                const std::vector<float> &pars )
{
  // The templated implementation clamps energy to >= 10 keV, and uses a smooth positive
  //  continuation (rather than NaN) where a form would take the square root of a negative.
  return static_cast<float>( peakResolutionFWHM( static_cast<double>(energy), fcnFrm,
                                                 pars.data(), pars.size() ) );
}//float peakResolutionFWHM(...)


float DetectorPeakResponse::peakResolutionSigma( const float energy,
                                                  ResolutionFnctForm fcnFrm,
                                              const std::vector<float> &pars )
{
  return peakResolutionFWHM( energy, fcnFrm, pars ) / 2.35482f;
}//static double peakResolutionSigma(...)


float DetectorPeakResponse::peakResolutionFWHM( const float energy ) const
{
  return peakResolutionFWHM( energy, m_resolutionForm, m_resolutionCoeffs );
}//double peakResolutionFWHM( float energy ) const


float DetectorPeakResponse::peakResolutionSigma( const float energy ) const
{
  return peakResolutionFWHM(energy) / 2.35482f;
}//double peakResolutionSigma( float energy ) const


std::string DetectorPeakResponse::javaScriptFwhmFunction() const
{
  if( !hasResolutionInfo() )
  {
    throw std::runtime_error( "DetectorPeakResponse::javaScriptFwhmFunction(): "
                              "detector does not have resolution information" );
  }
  
  return javaScriptFwhmFunction( m_resolutionCoeffs, m_resolutionForm );
}//std::string javaScriptFwhmFunction() const


std::string DetectorPeakResponse::javaScriptFwhmFunction( const std::vector<float> &coeffs,
                                                          const ResolutionFnctForm form )
{
  std::string js_fwhm_fcn;
  
  switch( form )
  {
    case kGadrasResolutionFcn:
      if( coeffs.size() >= 3 )
      {
        js_fwhm_fcn = "function(e) { var a=" + std::to_string(coeffs[0]) +
        ", b=" + std::to_string(coeffs[1]) +
        ", c=" + std::to_string(coeffs[2]) +
        "; e = Math.max(1.0, e);" +
        " if(e > 661.0) return 6.61 * b * Math.pow(e/661.0, c);" +
        " if(a >= 0.0) { var ZeroLimit = Math.max(0.0, Math.abs(a)*(661.0-e)/661.0);" +
        " var FWHM = 6.61 * b * Math.pow(e/661.0, c);" +
        " return Math.sqrt(ZeroLimit*ZeroLimit + FWHM*FWHM); }" +
        " if(a > 6.61*b) return a;" +
        " var A7 = Math.sqrt(Math.pow(6.61*b, 2.0) - a*a) / 6.61;" +
        " return Math.sqrt(a*a + Math.pow(6.61 * A7 * Math.pow(e/661.0, c), 2.0)); }";
      }
      break;
      
    case kSqrtEnergyPlusInverse:
      if( coeffs.size() >= 3 )
      {
        js_fwhm_fcn = "function(e) { return Math.sqrt(" + std::to_string(coeffs[0]) +
        " + " + std::to_string(coeffs[1]) + "*e + " + std::to_string(coeffs[2]) + "/e); }";
      }
      break;
      
    case kConstantPlusSqrtEnergy:
      if( coeffs.size() >= 2 )
      {
        js_fwhm_fcn = "function(e) { return " + std::to_string(coeffs[0]) +
        " + " + std::to_string(coeffs[1]) + "*Math.sqrt(e); }";
      }
      break;
      
    case kSqrtPolynomial:
      if( !coeffs.empty() )
      {
        js_fwhm_fcn = "function(e) { e = e/1000.0; var val = " + std::to_string(coeffs.back()) + ";";
        for( int i = static_cast<int>(coeffs.size()) - 2; i >= 0; i-- )
        {
          js_fwhm_fcn += " val = val * e + " + std::to_string(coeffs[i]) + ";";
        }
        js_fwhm_fcn += " return Math.sqrt(val); }";
      }
      break;
      
    case kNumResolutionFnctForm:
      break;
  }
  
  if( js_fwhm_fcn.empty() )
  {
    throw std::runtime_error( "DetectorPeakResponse::javaScriptFwhmFunction(): "
                              "unable to generate JavaScript function for resolution form" );
  }
  
  return js_fwhm_fcn;
}//static std::string javaScriptFwhmFunction(...)


float DetectorPeakResponse::detectorDiameter() const
{
  return m_detectorDiameter;
}


double DetectorPeakResponse::detectorSetback() const
{
  return m_detectorSetback;
}


void DetectorPeakResponse::setDetectorSetback( const double distance )
{
  if( distance < 0.0 || IsInf(distance) || IsNan(distance) )
    throw runtime_error( "Detector setback distance must be non-negative" );
  m_detectorSetback = distance;
  computeHash();
}//void setDetectorSetback( const double distance )


double DetectorPeakResponse::absoluteEfficiencyDistance() const
{
  return m_absoluteEfficiencyDistance;
}

bool DetectorPeakResponse::statesOwnEfficiencyUncert() const
{
  const shared_ptr<const DetectorEfficiencyUncert> uncert = efficiencyUncert();
  if( uncert )
  {
    for( const float val : uncert->coefficientCovariance() )
    {
      if( val != 0.0f )
        return true;
    }

    const vector<float> &node_cov = uncert->covarianceMatrix();
    const size_t nnode = uncert->covarianceEnergies().size();
    if( node_cov.size() == (nnode*nnode) )
    {
      for( size_t i = 0; i < nnode; ++i )
      {
        if( node_cov[i*nnode + i] > 0.0f )
          return true;
      }
    }
  }//if( uncert )

  if( m_measuredPoints )
  {
    for( const MeasuredEffPoint &point : m_measuredPoints->points() )
    {
      if( (point.fracStatUncert > 0.0f) || (point.fracCertUncert > 0.0f) )
        return true;
    }
  }//if( m_measuredPoints )

  return false;
}//statesOwnEfficiencyUncert()


bool DetectorPeakResponse::absEffCorrectForAirAtten() const
{
  return m_absEffCorrectForAirAtten;
}

void DetectorPeakResponse::setAbsEffCorrectForAirAtten( const bool correct )
{
  m_absEffCorrectForAirAtten = correct;
  computeHash();
}

void DetectorPeakResponse::printDetectorParameterizationToStdout() const
{
  using std::cout;
  using std::endl;

  const DetectorEfficiencyCurve &eff = *m_efficiency;
  const std::vector<EnergyEfficiencyPair> &energyEfficiencies = eff.energyEfficiencies();
  const std::vector<float> &expOfLogCoeffs = eff.expOfLogPowerSeriesCoeffs();
  const std::vector<float> &expOfLogCoeffUncerts = eff.expOfLogPowerSeriesUncerts();
  const float efficiencyEnergyUnits = eff.energyUnits();
  const EfficiencyFnctForm efficiencyForm = eff.form();

  cout << "\n========== DETECTOR PARAMETERIZATION ===========" << endl;
  cout << "// Copy and paste this into hardcoded detector creation code" << endl;
  cout << "Name: \"" << m_name << "\"" << endl;
  cout << "Description: \"" << m_description << "\"" << endl;
  
  // Detector diameter
  if( m_detectorDiameter > 0.0 )
  {
    const std::string diam_str = PhysicalUnits::printToBestLengthUnits( m_detectorDiameter );
    cout << "Detector Diameter: " << diam_str << " (" << m_detectorDiameter << " mm)" << endl;
  }
  
  // Geometry type
  cout << "Geometry Type: ";
  switch( m_geomType )
  {
    case EffGeometryType::FarFieldIntrinsic: cout << "FarFieldIntrinsic"; break;
    case EffGeometryType::FarFieldAbsolute: cout << "FarFieldAbsolute"; break;
    case EffGeometryType::FixedGeomTotalAct: cout << "FixedGeomTotalAct"; break;
    case EffGeometryType::FixedGeomActPerCm2: cout << "FixedGeomActPerCm2"; break;
    case EffGeometryType::FixedGeomActPerM2: cout << "FixedGeomActPerM2"; break;
    default: cout << "Unknown(" << static_cast<int>(m_geomType) << ")"; break;
  }
  cout << endl;
  
  // Efficiency information
  cout << "\n--- EFFICIENCY ---" << endl;
  cout << "Efficiency Function Type: ";
  switch( efficiencyForm )
  {
    case kEnergyEfficiencyPairs: cout << "EnergyEfficiencyPairs"; break;
    case kFunctialEfficienyForm: cout << "FunctionalEfficiencyForm"; break;
    case kExpOfLogPowerSeries: cout << "ExpOfLogPowerSeries"; break;
    case kNumEfficiencyFnctForms: cout << "NumEfficiencyFnctForms"; break;
  }
  cout << endl;
  
  cout << "Energy Units: " << efficiencyEnergyUnits;
  if( std::abs(efficiencyEnergyUnits - static_cast<float>(PhysicalUnits::keV)) < 0.001 )
    cout << " (keV)";
  else if( std::abs(efficiencyEnergyUnits - static_cast<float>(PhysicalUnits::MeV)) < 0.001 )
    cout << " (MeV)";
  cout << endl;
  
  if( efficiencyForm == kExpOfLogPowerSeries && !expOfLogCoeffs.empty() )
  {
    cout << "ExpOfLogPowerSeries Coefficients: {";
    for( size_t i = 0; i < expOfLogCoeffs.size(); ++i )
    {
      if( i > 0 ) cout << ", ";
      cout << std::scientific << std::setprecision(8) << expOfLogCoeffs[i];
    }
    cout << "}" << endl;
    
    if( !expOfLogCoeffUncerts.empty() )
    {
      cout << "ExpOfLogPowerSeries Uncertainties: {";
      for( size_t i = 0; i < expOfLogCoeffUncerts.size(); ++i )
      {
        if( i > 0 ) cout << ", ";
        cout << std::scientific << std::setprecision(8) << expOfLogCoeffUncerts[i];
      }
      cout << "}" << endl;
    }
  }
  
  if( efficiencyForm == kFunctialEfficienyForm && !eff.formula().empty() )
  {
    cout << "Efficiency Formula: \"" << eff.formula() << "\"" << endl;
  }
  
  if( efficiencyForm == kEnergyEfficiencyPairs && !energyEfficiencies.empty() )
  {
    cout << "Energy-Efficiency Pairs (" << energyEfficiencies.size() << " points):" << endl;
    for( size_t i = 0; i < std::min(size_t(10), energyEfficiencies.size()); ++i )
    {
      cout << "  {" << energyEfficiencies[i].energy << ", " 
           << std::scientific << std::setprecision(6) << energyEfficiencies[i].efficiency << "}";
      if( i + 1 < std::min(size_t(10), energyEfficiencies.size()) ) cout << ",";
      cout << endl;
    }
    if( energyEfficiencies.size() > 10 )
      cout << "  ... (" << (energyEfficiencies.size() - 10) << " more points)" << endl;
    
    
    const int fcnOrder = 6;
    std::vector<float> fit_pars, fit_pars_incert;
    std::vector<MakeDrfFit::DetEffDataPoint> eff_points;
    for( const EnergyEfficiencyPair &eff : energyEfficiencies )
    {
      if( eff.energy < 45 || eff.energy > 3000 )
        continue;
      
      MakeDrfFit::DetEffDataPoint p;
      p.energy = eff.energy / 1000.0;
      p.efficiency = eff.efficiency;
      p.efficiency_uncert = 0.01*eff.efficiency;
      eff_points.push_back( p );
    }
    const double chi2 = MakeDrfFit::performEfficiencyFit( eff_points, fcnOrder, fit_pars, fit_pars_incert );
    
    cout << "ExpOfLogPowerSeries (chi2/dof=" << chi2 << "/" << (eff_points.size() - fcnOrder) << ") equivalent Coefficients: {";
    for( size_t i = 0; i < fit_pars.size(); ++i )
    {
      if( i > 0 ) cout << ", ";
      cout << std::scientific << std::setprecision(8) << fit_pars[i];
    }
    cout << "}" << endl;
    
    cout << "\n\nComparison to original:" << endl;
    double max_error = 0.0, min_error = 100000, average_error = 0.0, num_points = 0;
    for( const EnergyEfficiencyPair &eff : energyEfficiencies )
    {
      const double fit_eff = expOfLogPowerSeriesEfficiency( 0.001*eff.energy, fit_pars);
      const double percent_error = (100.0*fabs(eff.efficiency - fit_eff)/eff.efficiency);
      if( eff.energy >= 49 && eff.energy < 2650.0 )
      {
        num_points += 1;
        max_error = std::max( max_error, percent_error );
        min_error = std::min( min_error, percent_error );
        average_error += percent_error;
      }
      
      cout << "\tEnergy: " << std::fixed << eff.energy << " keV, OrigEff: " << std::scientific << eff.efficiency
      << ", FitEff: " << fit_eff
      << ", error: " << std::fixed << percent_error << "%" << endl;
    }
    average_error /= num_points;
    cout << "Between 50 and 2600 keV, average error is " << average_error << "%, with max error " << max_error << "%" << endl;
    cout << "----" << endl;
  }
  
  // Resolution (FWHM) information
  if( hasResolutionInfo() )
  {
    cout << "\n--- RESOLUTION (FWHM) ---" << endl;
    cout << "Resolution Function Type: ";
    switch( m_resolutionForm )
    {
      case kGadrasResolutionFcn: cout << "GadrasResolutionFcn"; break;
      case kSqrtPolynomial: cout << "SqrtPolynomial"; break;
      case kSqrtEnergyPlusInverse: cout << "SqrtEnergyPlusInverse"; break;
      default: cout << "Unknown(" << static_cast<int>(m_resolutionForm) << ")"; break;
    }
    cout << endl;
    
    if( !m_resolutionCoeffs.empty() )
    {
      cout << "Resolution Coefficients: {";
      for( size_t i = 0; i < m_resolutionCoeffs.size(); ++i )
      {
        if( i > 0 ) cout << ", ";
        cout << std::scientific << std::setprecision(8) << m_resolutionCoeffs[i];
      }
      cout << "}" << endl;
      
      if( !m_resolutionUncerts.empty() )
      {
        cout << "Resolution Uncertainties: {";
        for( size_t i = 0; i < m_resolutionUncerts.size(); ++i )
        {
          if( i > 0 ) cout << ", ";
          cout << std::scientific << std::setprecision(8) << m_resolutionUncerts[i];
        }
        cout << "}" << endl;
      }
    }
  }
  else
  {
    cout << "\n--- RESOLUTION (FWHM) ---" << endl;
    cout << "No resolution information available" << endl;
  }
  
  cout << "\n--- EXAMPLE CODE ---" << endl;
  cout << "// Create detector like this:" << endl;
  cout << "auto detector = std::make_shared<DetectorPeakResponse>(\"" << m_name << "\", \"" << m_description << "\");" << endl;
  
  if( efficiencyForm == kExpOfLogPowerSeries && !expOfLogCoeffs.empty() )
  {
    cout << "std::vector<float> eff_coeffs = {";
    for( size_t i = 0; i < expOfLogCoeffs.size(); ++i )
    {
      if( i > 0 ) cout << ", ";
      cout << expOfLogCoeffs[i] << "f";
    }
    cout << "};" << endl;
    cout << "detector->fromExpOfLogPowerSeries(eff_coeffs, {}, 0.0f, "
         << m_detectorDiameter << "f, " << efficiencyEnergyUnits << "f, 0.0f, 0.0f, "
         << "DetectorPeakResponse::EffGeometryType::FarFieldIntrinsic);" << endl;
  }
  
  if( hasResolutionInfo() && !m_resolutionCoeffs.empty() )
  {
    cout << "std::vector<float> res_coeffs = {";
    for( size_t i = 0; i < m_resolutionCoeffs.size(); ++i )
    {
      if( i > 0 ) cout << ", ";
      cout << m_resolutionCoeffs[i] << "f";
    }
    cout << "};" << endl;
    cout << "detector->setResolutionFunctionCoeffs(res_coeffs, DetectorPeakResponse::";
    switch( m_resolutionForm )
    {
      case kGadrasResolutionFcn: cout << "kGadrasResolutionFcn"; break;
      case kSqrtPolynomial: cout << "kSqrtPolynomial"; break;
      case kSqrtEnergyPlusInverse: cout << "kSqrtEnergyPlusInverse"; break;
      default: cout << "kGadrasResolutionFcn"; break;
    }
    cout << ");" << endl;
  }
  
  cout << "=================================================" << endl << endl;
}



std::shared_ptr<const DetectorPeakResponse> DetectorPeakResponse::getGenericHPGeDetector()
{
  static std::shared_ptr<const DetectorPeakResponse> s_detector;
  
  std::lock_guard<std::mutex> lock( s_generic_det_mutex );
  
  if( !s_detector )
  {
    auto detector = std::make_shared<DetectorPeakResponse>( "Generic HPGe", "" );
    
    // Eff coefficients from "ORTEC Detective-X_LANL_100cm (59%)"
    std::vector<float> eff_coeffs = {-1.58287716e+00, -7.39438057e-01, 3.77921872e-02, -4.59978022e-02, -4.18332592e-02};
    detector->fromExpOfLogPowerSeries( eff_coeffs, {}, 0.0f, 6.50*PhysicalUnits::cm, PhysicalUnits::MeV,
                                            55.0f, 3000.0f, EffGeometryType::FarFieldIntrinsic );
    
    // Use FWHM from the generic 40% HPGe GADRAS detector included with InterSpec
    std::vector<float> res_coeffs = {1.54999995e+00, 2.50000000e-01, 3.49999994e-01};
    
    detector->setFwhmCoefficients( res_coeffs, kGadrasResolutionFcn );
    detector->setDrfSource( DrfSource::UnknownDrfSource );
    
    s_detector = std::const_pointer_cast<const DetectorPeakResponse>( detector );
  }//if( !s_detector )
  
  return s_detector;
}


std::shared_ptr<const DetectorPeakResponse> DetectorPeakResponse::getGenericNaIDetector()
{
  static std::shared_ptr<const DetectorPeakResponse> s_detector;
  
  std::lock_guard<std::mutex> lock( s_generic_det_mutex );
  
  if( !s_detector )
  {
    // Prefer the characterized "IdentiFINDER-R500-NaI" DRF (valid + non-zero down to ~20 keV); fall
    // back to the hard-coded generic (valid only above ~45 keV) if common_drfs.tsv isn't available.
    std::shared_ptr<DetectorPeakResponse> detector = load_common_drf_by_name( "IdentiFINDER-R500-NaI" );
    if( !detector || !detector->isValid() )
    {
      detector = std::make_shared<DetectorPeakResponse>( "Generic NaI(Tl)", "12% Efficiency, 6.9% FWHM @661 keV" );
      // From "Canberra Inspector 1000 (12%)"
      vector<float> eff_coeffs = {-2.22847652e+00f, -1.89709997e+00f, -1.02779996e+00f, -4.63600010e-01f, -1.06799997e-01f};
      detector->fromExpOfLogPowerSeries(eff_coeffs, {}, 0.0f, 5.08*PhysicalUnits::cm, PhysicalUnits::MeV,
                                              45.0f, 3000.0f, DetectorPeakResponse::EffGeometryType::FarFieldIntrinsic );
      // FWHM from "RadSeeker-NaI"
      std::vector<float> res_coeffs = {-8.18999958e+00, 6.94000006e+00, 5.64000010e-01};
      detector->setFwhmCoefficients( res_coeffs, kGadrasResolutionFcn );
    }
    detector->setDrfSource( DrfSource::UnknownDrfSource );

    s_detector = std::const_pointer_cast<const DetectorPeakResponse>( detector );
  }

  return s_detector;
}


std::shared_ptr<const DetectorPeakResponse> DetectorPeakResponse::getGenericLaBrDetector()
{
  static std::shared_ptr<const DetectorPeakResponse> s_detector;
  
  std::lock_guard<std::mutex> lock( s_generic_det_mutex );
  
  if( !s_detector )
  {
    // Prefer the characterized "Radseeker-LaBr3" DRF (valid down to ~25 keV); fall back to the
    // hard-coded generic (valid only above ~50 keV) if common_drfs.tsv isn't available.
    std::shared_ptr<DetectorPeakResponse> detector = load_common_drf_by_name( "Radseeker-LaBr3" );
    if( !detector || !detector->isValid() )
    {
      detector = std::make_shared<DetectorPeakResponse>( "Generic LaBr3(Ce)", "" );
      // Fit to GADRAS efficiency of Sam-Eagle-LaBr
      // Between 50 and 2600 keV, average error is 1.40918552%, with max error 3.70071643%
      std::vector<float> eff_coeffs = {-1.66245103e+00, -1.07331991e+00, 9.46287289e-02, 3.29341553e-02, -7.69617930e-02, -1.86134428e-02};
      detector->fromExpOfLogPowerSeries( eff_coeffs, {}, 0.0f, 3.70*PhysicalUnits::cm, PhysicalUnits::MeV,
                                              50.0f, 2650.0f, EffGeometryType::FarFieldIntrinsic );
      // From GADRAS Sam-Eagle-LaBr
      std::vector<float> res_coeffs = {7.0, 2.6e+00, 5.2e-01};
      detector->setFwhmCoefficients( res_coeffs, kGadrasResolutionFcn /* TODO: verify resolution function type */ );
    }
    detector->setDrfSource( DrfSource::UnknownDrfSource );

    s_detector = std::const_pointer_cast<const DetectorPeakResponse>( detector );
  }
  
  return s_detector;
}


std::shared_ptr<const DetectorPeakResponse> DetectorPeakResponse::getGenericCZTGeneralDetector()
{
  static std::shared_ptr<const DetectorPeakResponse> s_detector;
  
  std::lock_guard<std::mutex> lock( s_generic_det_mutex );
  
  if( !s_detector )
  {
    // Prefer the characterized "Kromek GR1" DRF (rel-eff + FWHM are valid down to ~20 keV); fall back
    // to the hard-coded generic (valid only above ~50 keV) if common_drfs.tsv isn't available.  The
    // TSV entry doesn't carry an energy range, so set it explicitly (the curves are valid 20-3000 keV).
    std::shared_ptr<DetectorPeakResponse> detector = load_common_drf_by_name( "Kromek GR1" );
    if( detector && detector->isValid()
        && ((detector->lowerEnergy() <= 0.0) || (detector->upperEnergy() <= 0.0)) )
      detector->setEnergyRange( 20.0, 3000.0 );

    if( !detector || !detector->isValid() )
    {
      detector = std::make_shared<DetectorPeakResponse>( "Generic CZT", "" );
      // Fit to the GADRAS efficiencies between 45 and 3000 of the Kromek GR1 detector included with InterSpec
      //Between 50 and 2600 keV, average error is 1.36569567%, with max error 4.19282222%
      std::vector<float> eff_coeffs = {-3.36118150e+00, -1.55648577e+00, 2.62750953e-01, -2.36228734e-01, -2.88489103e-01, -5.32837957e-02};
      detector->fromExpOfLogPowerSeries( eff_coeffs, {}, 0.0f, 1.07*PhysicalUnits::cm, PhysicalUnits::MeV,
                                              50.0f, 2650.0f, EffGeometryType::FarFieldIntrinsic );
      // FWHM from "Kromek GR1"
      std::vector<float> res_coeffs = {8.94999981e+00f, 2.39000010e+00f, 3.44000012e-01f};
      detector->setFwhmCoefficients( res_coeffs, kGadrasResolutionFcn );
    }
    detector->setDrfSource( DrfSource::UnknownDrfSource );

    s_detector = std::const_pointer_cast<const DetectorPeakResponse>( detector );
  }
  
  return s_detector;
}


std::shared_ptr<const DetectorPeakResponse> DetectorPeakResponse::getGenericCZTGoodDetector()
{
  static std::shared_ptr<const DetectorPeakResponse> s_detector;
  
  std::lock_guard<std::mutex> lock( s_generic_det_mutex );
  
  if( !s_detector )
  {
    auto detector = std::make_shared<DetectorPeakResponse>( "Generic CZT High-Quality", "" );
    
    // A fit to a GADRAS eff points for a M400
    // Between 50 and 2600 keV, average error is 1.50666823%, with max error 3.77653729%
    vector<float> eff_coeffs = {-3.35549235e+00, -1.39031291e+00, 2.49679491e-01, -2.98282117e-01, -2.85447180e-01, -4.70053926e-02};
    detector->fromExpOfLogPowerSeries( eff_coeffs, {}, 0.0f, 2.20*PhysicalUnits::cm, PhysicalUnits::MeV,
                                            50.0f, 2650.0f, EffGeometryType::FarFieldIntrinsic );
    // From M400 CZT
    vector<float> res_coeffs = {2.7, 0.699, 0.753};
    
    detector->setFwhmCoefficients( res_coeffs, kGadrasResolutionFcn /* TODO: verify resolution function type */ );
    detector->setDrfSource( DrfSource::DefaultGadrasDrf );
    
    s_detector = std::const_pointer_cast<const DetectorPeakResponse>( detector );
  }
  
  return s_detector;
}


const std::string &DetectorPeakResponse::efficiencyFormula() const
{
  return m_efficiency->formula();
}

const std::string &DetectorPeakResponse::name() const
{
  return m_name;
}

const std::string &DetectorPeakResponse::description() const
{
  return m_description;
}

void DetectorPeakResponse::setName( const std::string &name )
{
  m_name = name;
  computeHash();
}

void DetectorPeakResponse::setDescription( const std::string &descrip )
{
  m_description = descrip;
  computeHash();
}


void DetectorPeakResponse::setDetectorDiameter( const float diameter )
{
  if( isFixedGeometry() )
  {
    if( diameter > 0.0f )
      throw runtime_error( "You cant set detector diameter for fixed-geometry detector efficiency" );
    return;
  }
  
  if( (diameter <= 0.0f) || IsInf(diameter) || IsNan(diameter) )
    throw runtime_error( "Detector diameter must be greater than zero" );
  
  m_detectorDiameter = diameter;
  computeHash();
}


void DetectorPeakResponse::restateReferenceDisk( const double diameter, const double setback )
{
  const bool absolute = (m_geomType == EffGeometryType::FarFieldAbsolute);
  if( (m_geomType != EffGeometryType::FarFieldIntrinsic) && !absolute )
    throw runtime_error( "restateReferenceDisk: a fixed-geometry efficiency has no reference disk." );

  if( !m_efficiency || !m_efficiency->isValid() )
    throw runtime_error( "restateReferenceDisk: no efficiency curve to re-quote." );

  if( !(m_detectorDiameter > 0.0f) )
    throw runtime_error( "restateReferenceDisk: the current diameter is not positive." );

  if( !(diameter > 0.0) || IsInf(diameter) || IsNan(diameter) )
    throw runtime_error( "restateReferenceDisk: the new diameter must be greater than zero." );

  if( (setback < 0.0) || IsInf(setback) || IsNan(setback) )
    throw runtime_error( "restateReferenceDisk: the setback must be non-negative." );

  // Per photon crossing the disk, so the curve scales inversely with its area: the far-field
  //  efficiency, curve x (pi r^2 / 4 pi d^2), is then the same number.
  const double ratio = static_cast<double>( m_detectorDiameter ) / diameter;
  const double factor = ratio * ratio;

  // The total-efficiency curve is intrinsic whatever the full-energy one is.  Kept as the measurement,
  //  an absolute curve gives an intrinsic that moves by Omega_old(D)/Omega_new(D)
  //  (#absoluteToIntrinsicMultiple), so the total moves by the same: both then stay exact at the
  //  measured distance D, and their ratio - the peak-to-total - at every distance.
  double total_factor = factor;
  if( absolute )
  {
    total_factor = 1.0;
    if( m_absoluteEfficiencyDistance >= 0.0 )
    {
      const double old_omega = fractionalSolidAngle( m_detectorDiameter, m_absoluteEfficiencyDistance + m_detectorSetback );
      const double new_omega = fractionalSolidAngle( diameter, m_absoluteEfficiencyDistance + setback );
      if( (old_omega > 0.0) && (new_omega > 0.0) )
        total_factor = old_omega / new_omega;
    }
  }//if( absolute )

  const auto requoted = []( const DetectorEfficiencyCurve &curve, const double factor ) -> shared_ptr<const DetectorEfficiencyCurve> {
    // scaledByConstant wraps a formula's parsed function but keeps its text, which is what gets
    //  serialized - so rewrite the formula itself, keeping the (separately held) uncertainty.
    if( curve.form() == kFunctialEfficienyForm )
    {
      char factor_str[64];
      snprintf( factor_str, sizeof(factor_str), "%.9g", factor );
      auto answer = make_shared<DetectorEfficiencyCurve>( curve );
      answer->setRawFields( kFunctialEfficienyForm, curve.energyUnits(), {},
                            string(factor_str) + "*(" + curve.formula() + ")", {}, {} );
      return answer;
    }//if( a formula )

    return make_shared<DetectorEfficiencyCurve>( curve.scaledByConstant( factor ) );
  };//requoted

  // Build both before assigning either, so a throw leaves this DRF as it was.  An absolute curve
  //  is the measurement itself - what it is divided by to give the intrinsic (#absoluteToIntrinsicMultiple)
  //  follows the new disk on its own, keeping the efficiency at the measured distance exact.
  const bool requote_fep = !absolute && (fabs(factor - 1.0) > 1.0e-12);
  const bool requote_total = m_totalEfficiency && m_totalEfficiency->isValid() && (fabs(total_factor - 1.0) > 1.0e-12);
  const shared_ptr<const DetectorEfficiencyCurve> fep = requote_fep ? requoted( *m_efficiency, factor ) : m_efficiency;
  const shared_ptr<const DetectorEfficiencyCurve> total
                                  = requote_total ? requoted( *m_totalEfficiency, total_factor ) : m_totalEfficiency;
  m_efficiency = fep;
  m_totalEfficiency = total;

  m_detectorDiameter = static_cast<float>( diameter );
  m_detectorSetback = setback;
  computeHash();
}//restateReferenceDisk(...)


void DetectorPeakResponse::setAbsoluteEfficiencyDistance( const double distance )
{
  if( m_geomType != DetectorPeakResponse::EffGeometryType::FarFieldAbsolute )
  {
    if( distance > 0.0f )
      throw runtime_error( "You cant set abs det distance for non-FarFieldAbsolute detector" );
    return;
  }
  
  if( (distance <= 0.0f) || IsInf(distance) || IsNan(distance) )
    throw runtime_error( "Absolute Efficiency distance must not be negative" );
  
  m_absoluteEfficiencyDistance = distance;
  computeHash();
}//void setAbsoluteEfficiencyDistance( const double distance );

void DetectorPeakResponse::fitResolution( DetectorPeakResponse::PeakInput_t peaks,
                    const std::shared_ptr<const Measurement> meas,
                    const DetectorPeakResponse::ResolutionFnctForm fnctnlForm )
{
  if( !peaks )
    throw runtime_error( "DetectorPeakResponse::fitResolution(...): invalid input" );
  
  int sqrtEqnOrder = static_cast<int>(peaks->size()) / 2;
  if( sqrtEqnOrder > 6 )
    sqrtEqnOrder = 6;
  else if( peaks->size() < 3 )
    sqrtEqnOrder = static_cast<int>( peaks->size() );
  
  
  vector<float> coefficients = m_resolutionCoeffs, uncerts;
  MakeDrfFit::performResolutionFit( peaks, fnctnlForm, sqrtEqnOrder, coefficients, uncerts );
  peaks = MakeDrfFit::removeOutlyingWidthPeaks( peaks, fnctnlForm, coefficients );
  MakeDrfFit::performResolutionFit( peaks, fnctnlForm, sqrtEqnOrder, coefficients, uncerts );
  
  m_resolutionCoeffs = coefficients;
  m_resolutionUncerts = (uncerts.size() == coefficients.size()) ? uncerts : vector<float>{};
  m_resolutionForm = fnctnlForm;
  
  computeHash();
}//void fitResolution(...)


std::string DetectorPeakResponse::toJSON() const
{
  // Use default energy range
  float minEnergy = 50.0f, maxEnergy = 3000.0f;
  
  // Try to get a better range from efficiency pairs if available
  if( m_efficiency->form() == kEnergyEfficiencyPairs && !m_efficiency->energyEfficiencies().empty() )
  {
    minEnergy = m_efficiency->energyEfficiencies()[0].energy;
    maxEnergy = m_efficiency->energyEfficiencies()[0].energy;
    for( const auto& pair : m_efficiency->energyEfficiencies() )
    {
      minEnergy = std::min(minEnergy, pair.energy);
      maxEnergy = std::max(maxEnergy, pair.energy);
    }
  }
  
  // Use detector range if available and reasonable
  if( upperEnergy() > (lowerEnergy() + 100.0) )
  {
    minEnergy = std::max(minEnergy, static_cast<float>(lowerEnergy()));
    maxEnergy = std::min(maxEnergy, static_cast<float>(upperEnergy()));
  }
  
  return toJSON(minEnergy, maxEnergy);
}//std::string DetectorPeakResponse::toJSON()


std::string DetectorPeakResponse::toJSON(float minEnergy, float maxEnergy) const
{
  if( !isValid() )
    return "null";
    
  std::stringstream json;
  json << "{";
  
  // Add common energy extent - the whole range the chart can zoom out to - and the part of it the
  //  chart opens on: the same range (the detectors stated valid range, when it has one), but no
  //  further than 8 MeV, above which a gamma-ray efficiency is rarely of interest.  A GADRAS
  //  Efficiency.csv, for example, is tabulated out to 100 MeV, which squeezed the whole useful curve
  //  into the left edge of the chart.
  const float max_initial_energy = 8000.0f;
  const float initial_max = (minEnergy < max_initial_energy) ? std::min( maxEnergy, max_initial_energy )
                                                             : maxEnergy;
  json << "\"extent\":[" << minEnergy << "," << maxEnergy << "]";
  json << ",\"initialRange\":[" << minEnergy << "," << initial_max << "]";
  
  // Add efficiency data.
  //
  // What the client is to end up with is the INTRINSIC efficiency (per gamma striking the face):
  //  that is what the chart plots, and what the `validation` block below asserts.  The stored curve
  //  of a `FarFieldAbsolute` DRF is instead ABSOLUTE efficiency at its reference distance, so it is
  //  sent verbatim together with the `absToIntrinsic` factor below, and the client applies the very
  //  same product `farFieldIntrinsicEfficiency()` does.  (Sending a curve the client would have to
  //  re-interpolate is what made this wrong before: first the factor was left off entirely, which
  //  drew the curve low by the solid angle - a factor of hundreds - and then resampling it could
  //  not reproduce the stored curve's own interpolation to better than a percent.)
  const bool sample_intrinsic = (m_efficiency->form() == kFunctialEfficienyForm);

  json << ",\"efficiency\":";
  if( sample_intrinsic )
  {
    // A formula has no client-side equivalent, so it is sampled - already intrinsic, and log-spaced
    //  because a detector efficiency bends hardest at the low-energy end.
    const int n_sample = 200;
    const bool log_space = (minEnergy > 1.0f) && (maxEnergy > minEnergy);

    json << "{\"form\":\"kEnergyEfficiencyPairs\",\"energyUnits\":1,\"pairs\":[";
    bool first = true;
    for( int i = 0; i < n_sample; ++i )
    {
      const double frac = double(i) / (n_sample - 1);
      const float energy = log_space
              ? static_cast<float>( minEnergy * std::pow( double(maxEnergy)/minEnergy, frac ) )
              : static_cast<float>( minEnergy + frac*(maxEnergy - minEnergy) );
      const float efficiency = static_cast<float>( farFieldIntrinsicEfficiency( energy ) );
      
      // Skip invalid efficiency values
      if( IsNan(efficiency) || IsInf(efficiency) || efficiency < 0.0f )
        continue;
        
      if( !first )
        json << ",";
      first = false;
      json << "{\"energy\":" << energy << ",\"efficiency\":" << efficiency << "}";
    }
    json << "]}";
  }
  else if( m_efficiency->form() == kEnergyEfficiencyPairs )
  {
    json << "{\"form\":\"kEnergyEfficiencyPairs\",\"energyUnits\":" << m_efficiency->energyUnits() << ",\"pairs\":[";
    for( size_t i = 0; i < m_efficiency->energyEfficiencies().size(); ++i )
    {
      if( i > 0 )
        json << ",";
      json << "{\"energy\":" << m_efficiency->energyEfficiencies()[i].energy << ",\"efficiency\":" << m_efficiency->energyEfficiencies()[i].efficiency << "}";
    }
    json << "]}";
  }
  else if( m_efficiency->form() == kExpOfLogPowerSeries )
  {
    json << "{\"form\":\"kExpOfLogPowerSeries\",\"energyUnits\":" << m_efficiency->energyUnits() << ",\"coefficients\":[";
    for( size_t i = 0; i < m_efficiency->expOfLogPowerSeriesCoeffs().size(); ++i )
    {
      if( i > 0 )
        json << ",";
      json << m_efficiency->expOfLogPowerSeriesCoeffs()[i];
    }
    json << "]}";
  }
  else
  {
    json << "null";
  }

  // The stored curve is one element's (see #efficiencyMultiple); the sampled formula above already
  //  has the multiple in it (via farFieldIntrinsicEfficiency), the stored forms need it applied.
  const double eff_multiple = efficiencyMultiple();
  if( !sample_intrinsic && (eff_multiple != 1.0) && (eff_multiple > 0.0) && std::isfinite(eff_multiple) )
    json << ",\"efficiencyMultiple\":" << eff_multiple;
  
  // Add FWHM data if available
  json << ",\"fwhm\":";
  if( hasResolutionInfo() )
  {
    json << "{\"form\":\"";
    switch( m_resolutionForm )
    {
      case kGadrasResolutionFcn:
        json << "kGadrasResolutionFcn";
        break;
      case kSqrtEnergyPlusInverse:
        json << "kSqrtEnergyPlusInverse";
        break;
      case kConstantPlusSqrtEnergy:
        json << "kConstantPlusSqrtEnergy";
        break;
      case kSqrtPolynomial:
        json << "kSqrtPolynomial";
        break;
      case kNumResolutionFnctForm:
        json << "unknown";
        break;
    }
    json << "\",\"coefficients\":[";
    for( size_t i = 0; i < m_resolutionCoeffs.size(); ++i )
    {
      if( i > 0 )
        json << ",";
      json << m_resolutionCoeffs[i];
    }
    json << "]}";
  }
  else
  {
    json << "null";
  }

  // The fractional efficiency uncertainty envelope, ready for chart error-band rendering.
  //
  //  This asks #efficiencyFracCovariance - the same call the activity/shielding fit uses - rather
  //  than reading the uncertainty store, so the band drawn is the uncertainty actually propagated:
  //  it follows an attached response, and for an equation curve it follows the coefficient
  //  covariance.  `model_part` splits out the part that is an ad hoc model envelope
  //  (`ceelo::model_sigma`: regime floor, transfer envelope, ...) rather than something the
  //  detector's own data supports, so the chart can draw the two separately - "data" is
  //  sqrt(total^2 - model^2).
  //
  //  Sampled one energy at a time with #intrinsicEfficiencyEval rather than by asking for a
  //  covariance over all of them: the band only needs the diagonal, and the covariance would compute
  //  (and throw away) every off-diagonal - for a collimated response that is a ray sweep per pair.
  //  The contract that makes this identical is documented on #efficiencyFracCovariance: with a
  //  response attached its diagonal IS that evaluation's (sigma/value)^2, at the same far-field
  //  on-axis position.
  if( efficiencyUncert() || m_ceeloResponse )
  {
    // Log-spaced, like the formula curve above: the uncertainty changes fastest at low energy, and
    //  the chart usually shows only the bottom of a wide extent (see "initialRange").
    const size_t num_points = 64;
    const bool log_space = (minEnergy > 1.0f) && (maxEnergy > minEnergy);
    vector<double> energies( num_points ), frac( num_points, 0.0 ), model_frac( num_points, 0.0 );

    bool any_uncert = false;
    for( size_t i = 0; i < num_points; ++i )
    {
      const double f = double(i) / (num_points - 1.0);
      energies[i] = log_space ? minEnergy * std::pow( double(maxEnergy)/minEnergy, f )
                              : minEnergy + f * (maxEnergy - minEnergy);

      try
      {
        const EffEval eval = intrinsicEfficiencyEval( static_cast<float>(energies[i]) );
        if( (eval.value > 0.0) && !IsNan(eval.sigma) && !IsInf(eval.sigma) )
        {
          // A non-finite here would be written into the chart's JSON as `inf`, which is not valid
          //  JSON - and a parse error there takes the whole chart down, not just the band.
          frac[i] = std::max( 0.0, eval.sigma / eval.value );
          model_frac[i] = std::min( frac[i], std::max( 0.0, eval.sigmaModel / eval.value ) );
          if( IsNan(frac[i]) || IsInf(frac[i]) )
            frac[i] = model_frac[i] = 0.0;
          if( IsNan(model_frac[i]) || IsInf(model_frac[i]) )
            model_frac[i] = 0.0;
          any_uncert = (any_uncert || (frac[i] > 0.0));
        }
      }catch( std::exception & )
      {
        //energy outside what this DRF can answer; leave the sample at zero
      }
    }//for( size_t i = 0; i < num_points; ++i )

    if( any_uncert )
    {
      // Whether the "data-derived" part is a measurement of this detector or a default standing in
      //  for one - the same question, and the same answer, as DrfModifyCalc::uncertSummary's
      //  `dataIsAssumed`, which the Detector Select chip and the Modify tool word.  `any_data` keeps
      //  the two in step where there is no data-derived part at all to characterize.
      bool any_data = false;
      for( size_t i = 0; i < num_points; ++i )
        any_data = (any_data || (frac[i] > model_frac[i]));

      const bool data_is_assumed = (any_data && !statesOwnEfficiencyUncert());

      json << ",\"effUncertFrac\":{\"dataIsAssumed\":" << (data_is_assumed ? "true" : "false")
           << ",\"energies\":[";
      for( size_t i = 0; i < num_points; ++i )
        json << (i ? "," : "") << energies[i];
      json << "],\"fracUncerts\":[";
      for( size_t i = 0; i < num_points; ++i )
        json << (i ? "," : "") << frac[i];
      json << "],\"modelFracUncerts\":[";
      for( size_t i = 0; i < num_points; ++i )
        json << (i ? "," : "") << model_frac[i];
      json << "]}";
    }//if( any_uncert )
  }//if( this DRF could report an uncertainty at all )

  // Add the total efficiency curve, if defined - sampled the same way.
  if( m_totalEfficiency && m_totalEfficiency->isValid() )
  {
    json << ",\"totalEfficiency\":{\"pairs\":[";
    bool first = true;
    for( int i = 0; i < 100; ++i )
    {
      const float energy = minEnergy + (float(i)/99.0f) * (maxEnergy - minEnergy);

      float eff = 0.0f;
      try
      {
        eff = totalIntrinsicEfficiency( energy );
      }catch( std::exception & )
      {
        continue;
      }

      if( IsNan(eff) || IsInf(eff) || (eff < 0.0f) )
        continue;

      json << (first ? "" : ",") << "{\"energy\":" << energy << ",\"efficiency\":" << eff << "}";
      first = false;
    }//for( int i = 0; i < 100; ++i )
    json << "]}";
  }//if( m_totalEfficiency )

  // NOTE: this block must stay OUTSIDE the PERFORM_DEVELOPER_CHECKS guard below - the chart needs
  //  it in every build.  (It survived being on the wrong side of that guard only because
  //  InterSpec_config.h.in uses `#cmakedefine01`, so the macro is always *defined*, as 0 or 1, and
  //  `#ifdef` is always true.  Normalizing that one `#ifdef` to this file's usual
  //  `#if( PERFORM_DEVELOPER_CHECKS )` would have silently dropped the factors and drawn every
  //  absolute-geometry curve low by the solid angle - 175x at a 25 cm characterization distance.)
  //
  // The absolute-to-intrinsic conversion for a verbatim `FarFieldAbsolute` curve: `1/solid-angle
  //  fraction`, times the air-attenuation correction when that is enabled (which is what makes it
  //  energy dependent).  Sampled log-spaced and interpolated on the client, which is accurate
  //  because the factor itself is smooth and slowly varying - unlike the efficiency curve.
  if( !sample_intrinsic && (m_geomType == EffGeometryType::FarFieldAbsolute) )
  {
    const int n_factor = 200;
    const bool log_space = (minEnergy > 1.0f) && (maxEnergy > minEnergy);

    json << ",\"absToIntrinsic\":{\"energies\":[";
    std::stringstream factors;
    for( int i = 0; i < n_factor; ++i )
    {
      const double frac = double(i) / (n_factor - 1);
      const float energy = log_space
              ? static_cast<float>( minEnergy * std::pow( double(maxEnergy)/minEnergy, frac ) )
              : static_cast<float>( minEnergy + frac*(maxEnergy - minEnergy) );
      if( i )
      {
        json << ",";
        factors << ",";
      }
      json << energy;
      factors << absoluteToIntrinsicMultiple( energy );
    }
    json << "],\"factors\":[" << factors.str() << "]}";
  }//if( a verbatim absolute curve )

#if( PERFORM_DEVELOPER_CHECKS )

  // Add validation data for JavaScript testing - DetectorPeakResponseJS re-evaluates these on the
  //  client and asserts it gets the same answers.  `#if`, not `#ifdef`: InterSpec_config.h.in uses
  //  `#cmakedefine01`, so the macro is always defined (as 0 or 1).
  json << ",\"validation\":{";
  json << "\"energies\":[";
  
  // Test energies in keV: some common gamma energies
  const std::vector<float> testEnergies = {59.5f, 122.0f, 356.0f, 511.0f, 661.7f, 1173.2f, 1332.5f, 2614.5f};
  
  for( size_t i = 0; i < testEnergies.size(); ++i )
  {
    if( i > 0 )
      json << ",";
    json << testEnergies[i];
  }
  json << "],\"efficiencies\":[";
  
  // Calculate efficiency values in C++
  for( size_t i = 0; i < testEnergies.size(); ++i )
  {
    if( i > 0 )
      json << ",";
    
    if( m_efficiency->form() == kFunctialEfficienyForm || 
        m_efficiency->form() == kEnergyEfficiencyPairs || 
        m_efficiency->form() == kExpOfLogPowerSeries )
    {
      const double efficiency = farFieldIntrinsicEfficiency( testEnergies[i] );
      if( IsNan(efficiency) || IsInf(efficiency) || efficiency < 0.0 )
        json << "null";
      else
        json << efficiency;
    }
    else
    {
      json << "null";
    }
  }
  json << "],\"fwhms\":[";
  
  // Calculate FWHM values in C++
  for( size_t i = 0; i < testEnergies.size(); ++i )
  {
    if( i > 0 )
      json << ",";
    
    if( hasResolutionInfo() )
    {
      try
      {
        const double fwhm = peakResolutionFWHM( testEnergies[i] );
        if( IsNan(fwhm) || IsInf(fwhm) || fwhm < 0.0 || fwhm >= 9999.9 )
          json << "null";
        else
          json << fwhm;
      }
      catch( ... )
      {
        json << "null";
      }
    }
    else
    {
      json << "null";
    }
  }
  json << "]}";
#endif // PERFORM_DEVELOPER_CHECKS
  
  json << "}";
  return json.str();
}//std::string DetectorPeakResponse::toJSON(...)


std::string DetectorPeakResponse::responseAngleSeriesJSON( const double distance ) const
{
  // Only a Monte-Carlo / transfer parameterized response carries angular
  //  information; a legacy curve is angle-blind (nothing to draw).  The
  //  response answers on its own, so a DRF that has not had a legacy curve
  //  sampled from it yet (a geometry-only import mid-characterization) still
  //  gets its per-angle curves.
  if( !m_ceeloResponse )
    return "null";

  // Energy grid: log-spaced over the DRFs validated range (sensible default
  //  when it has none), matching how the flat efficiency curve is sampled.
  double e_lo = lowerEnergy(), e_hi = upperEnergy();
  if( (e_lo <= 0.0) || (e_hi <= (e_lo + 1.0)) )
  {
    e_lo = 50.0;
    e_hi = 3000.0;
  }
  e_lo = std::max( e_lo, 10.0 );

  // The chart's dashed far-field reference is the stored curve, which is quoted against the stated
  //  diameter - so the intrinsic view divides by that disk's solid angle, but with the crystal where
  //  the response actually puts it (its active face, which the stated setback need not match), so
  //  a near-field departure from the reference is the response's physics, not a bookkeeping offset.
  //  For a DRF whose curve was sampled from its response the two placements are the same.
  const double diam = detectorDiameter();
  const double dist = (distance > 0.0) ? distance : (25.0 * PhysicalUnits::cm);
  const double on_axis_frac = (diam > 0.0)
                        ? fractionalSolidAngle( diam, dist + modeledCrystalSetback() )
                        : 0.0;

  // Largest angle the response's angular model actually resolves (the grazing
  //  edge of the eta table), rather than a hard 90 degrees which is edge-on
  //  and only reached by extrapolation/clamping.
  double max_deg = 85.0;
  const std::vector<double> &cts = m_ceeloResponse->eta_fep.cos_thetas;
  if( !cts.empty() )
  {
    const double ct = std::min( 1.0, std::max( -1.0, cts.front() ) );  //ascending: front = smallest
    max_deg = std::acos( ct ) * (180.0 / M_PI);
  }

  const std::vector<double> angles_deg{ 0.0, 22.5, 45.0, max_deg };
  const int n_energy = 80;

  std::stringstream json;
  json << "{\"distanceCm\":" << (dist / PhysicalUnits::cm)
       << ",\"detectorDiameter\":" << (diam / PhysicalUnits::cm)
       << ",\"onAxisSolidAngleFraction\":" << on_axis_frac
       << ",\"minDistanceCm\":" << CeeLoUtils::faceDistanceFromCrystalOrigin(
                                      m_ceeloResponse->descriptor, m_ceeloResponse->provenance.min_distance_cm )
       << ",\"angles\":[";

  for( size_t a = 0; a < angles_deg.size(); ++a )
  {
    if( a )
      json << ",";

    const double theta = angles_deg[a] * (M_PI / 180.0);

    // One traced ray set for this angle, reused by all `n_energy` queries below: tracing is most
    //  of a Monte-Carlo-backed query, and depends only on the position.
    const std::shared_ptr<const PositionedQuadrature> quad = apertureQuadrature( theta, 0.0, dist );

    // Track the most severe non-Ok flag over the curve, for a per-series cue.
    EffFlag worst = EffFlag::Ok;

    std::stringstream pairs;
    bool first_pair = true;
    for( int i = 0; i < n_energy; ++i )
    {
      const double energy = e_lo * std::pow( e_hi/e_lo, double(i)/(n_energy-1) );
      const EffEval eval = fepEfficiencyEval( static_cast<float>(energy), theta, 0.0, dist, quad );
      if( IsNan(eval.value) || IsInf(eval.value) || (eval.value < 0.0) )
        continue;

      if( static_cast<int>(eval.flag) > static_cast<int>(worst) )
        worst = eval.flag;

      const bool flagged = (eval.flag != EffFlag::Ok);
      if( !first_pair )
        pairs << ",";
      first_pair = false;
      pairs << "{\"energy\":" << energy << ",\"eff\":" << eval.value
            << ",\"sigma\":" << eval.sigma
            << ",\"flagged\":" << (flagged ? "true" : "false") << "}";
    }//for( energy grid )

    json << "{\"thetaDeg\":" << angles_deg[a]
         << ",\"worstFlag\":\"" << effFlagDescription( worst ) << "\""
         << ",\"pairs\":[" << pairs.str() << "]}";
  }//for( angle )

  json << "]}";
  return json.str();
}//std::string DetectorPeakResponse::responseAngleSeriesJSON(...)

