#ifndef XmlUtils_hpp
#define XmlUtils_hpp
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
#include <cctype>
#include <cstdio>
#include <locale>
#include <string>
#include <vector>
#include <sstream>
#include <assert.h>
#include <stdexcept>

#include "rapidxml/rapidxml.hpp"

#include "SpecUtils/StringAlgo.h"
#include "SpecUtils/RapidXmlUtils.hpp"


/** Some XML helper functions for serializing to/from XML.
 */
namespace XmlUtils
{
  /** Thrown when XML was written by a newer InterSpec (its `version` is newer than this one reads), so
   callers can tell "needs a newer InterSpec" from "unreadable".  A `std::runtime_error`, so existing
   `catch` blocks are unaffected.
   */
  class FormatTooNew : public std::runtime_error
  {
  public:
    explicit FormatTooNew( const std::string &msg ) : std::runtime_error( msg ) {}
  };//class FormatTooNew


  inline void append_float_node( rapidxml::xml_node<char> *base_node, const char *node_name, const double value )
  {
    assert( base_node && base_node->document() );
    rapidxml::xml_document<char> *doc = base_node->document();
    
    char buffer[128];
    snprintf( buffer, sizeof(buffer), "%1.8e", value );
    const char *strvalue = doc->allocate_string( buffer );
    rapidxml::xml_node<char> *node = doc->allocate_node( rapidxml::node_element, node_name, strvalue );
    base_node->append_node( node );
  }//append_float_node(...)


  inline void append_bool_node( rapidxml::xml_node<char> *base_node, const char *node_name, const bool value )
  {
    assert( base_node && base_node->document() );
    rapidxml::xml_document<char> *doc = base_node->document();
    rapidxml::xml_node<char> *node = doc->allocate_node( rapidxml::node_element, node_name, (value ? "true" : "false") );
    base_node->append_node( node );
  }//append_bool_node(...)


  template <class T, typename std::enable_if<std::is_integral<T>::value>::type* = nullptr >
  inline void append_int_node( rapidxml::xml_node<char> *base_node, const char *node_name, const T value )
  {
    assert( base_node && base_node->document() );
    rapidxml::xml_document<char> *doc = base_node->document();
    const char *strvalue = doc->allocate_string( std::to_string(value).c_str() );
    rapidxml::xml_node<char> *node = doc->allocate_node( rapidxml::node_element, node_name, strvalue );
    base_node->append_node( node );
  }//append_bool_node(...)


  inline rapidxml::xml_node<char> *append_string_node( rapidxml::xml_node<char> *base_node, const char *node_name, const std::string &value )
  {
    assert( base_node && base_node->document() );
    rapidxml::xml_document<char> *doc = base_node->document();
    const char *strvalue = doc->allocate_string( value.c_str(), value.size() + 1 );
    rapidxml::xml_node<char> *node = doc->allocate_node( rapidxml::node_element, node_name, strvalue );
    base_node->append_node( node );
    
    return node;
  }//append_string_node(...)


  inline void append_attrib( rapidxml::xml_node<char> *base_node, const std::string &name, const std::string &value )
  {
    assert( base_node && base_node->document() );
    rapidxml::xml_document<char> *doc = base_node->document();
    
    const char *name_str = doc->allocate_string( name.c_str() );
    const char *value_str = doc->allocate_string( value.c_str() );
    
    rapidxml::xml_attribute<char> *attrib = doc->allocate_attribute( name_str, value_str );
    base_node->append_attribute( attrib );
  }//void append_attrib(...)


  inline void append_version_attrib( rapidxml::xml_node<char> *base_node, const int version )
  {
    char buffer[32];
    snprintf( buffer, sizeof(buffer), "%i", version );
    append_attrib( base_node, "version", buffer );
  }//append_version_attrib(...)


  /** Checks that text is one decimal number, like "-1.5e+3" (or without decimals or exponent, if `is_integer`), which may
   have whitespace around it, but nothing else.

   Does not use a regex, since the text can be of any length, and some `std::regex` implementations recurse for each
   character, so a long enough value would overflow the stack.
   */
  inline bool is_number_text( const std::string &value, const bool is_integer )
  {
    const char *pos = value.c_str();
    const auto skip_space = [&pos](){
      while( std::isspace( static_cast<unsigned char>(*pos) ) )
        ++pos;
    };
    const auto skip_sign = [&pos](){
      if( (*pos == '+') || (*pos == '-') )
        ++pos;
    };
    const auto skip_digits = [&pos]() -> bool {  // Returns if there were any
      const char * const start = pos;
      while( (*pos >= '0') && (*pos <= '9') )
        ++pos;
      return (pos != start);
    };
    
    skip_space();
    skip_sign();
    bool valid = skip_digits();
    if( !is_integer )
    {
      if( *pos == '.' )
      {
        ++pos;
        const bool has_decimals = skip_digits();
        valid = (valid || has_decimals);
      }
      
      if( valid && ((*pos == 'e') || (*pos == 'E')) )
      {
        ++pos;
        skip_sign();
        valid = skip_digits();
      }
    }//if( !is_integer )
    skip_space();
    
    return valid && (pos == (value.c_str() + value.size()));
  }//is_number_text(...)


  /** Parses the value of an XML node or attribute that should be only a number, returning false if it is not, or if it is
   not finite.

   `SpecUtils::parse_double(...)` ignores any text after the number, so would read "0,05" as 0, and "5%" as 5.
   */
  inline bool parse_number( const std::string &value, double &answer )
  {
    return is_number_text( value, false )
           && SpecUtils::parse_double( value.c_str(), value.size(), answer )
           && std::isfinite( answer );
  }//parse_number( double )


  /** Same as above, but for integers. */
  inline bool parse_number( const std::string &value, int &answer )
  {
    return is_number_text( value, true ) && SpecUtils::parse_int( value.c_str(), value.size(), answer );
  }//parse_number( int )


  /** Reads a float, like `SpecUtils::parse_float(...)`, but always gives back the float that was written with nine digits;
   `SpecUtils::parse_float(...)` and `SpecUtils::split_to_floats(...)`, which are made for speed, can be off in the last one.
   */
  inline bool parse_exact_float( const char *input, const size_t length, float &answer )
  {
    double value = 0.0;
    const bool parsed = SpecUtils::parse_double( input, length, value );
    answer = static_cast<float>( value );
    return parsed;
  }//parse_exact_float(...)


  /** Same as above, for a list of numbers.  Returns false if there is anything else in the list, but then gives the numbers
   before it, as `SpecUtils::split_to_floats(...)` does.
   */
  inline bool parse_exact_floats( const char *input, const size_t length, std::vector<float> &answer )
  {
    const bool parsed = SpecUtils::split_to_floats( input, length, answer );

    std::vector<std::string> words;
    SpecUtils::split( words, std::string( input, length ), " ,\t\r\n" );
    for( size_t i = 0; parsed && (words.size() == answer.size()) && (i < words.size()); ++i )
      parse_exact_float( words[i].c_str(), words[i].size(), answer[i] );

    return parsed;
  }//parse_exact_floats(...)


  /** Reads a double, like `SpecUtils::parse_double(...)`, but always gives back the double that was written with 17 digits;
   `SpecUtils::parse_double(...)` can be off in the last one if there are more than about 15.
   */
  inline bool parse_exact_double( const char *input, const size_t length, double &answer )
  {
    const bool parsed = SpecUtils::parse_double( input, length, answer );

    const std::string text( input, length );
    std::istringstream strm( text );
    strm.imbue( std::locale::classic() );
    double value = 0.0;
    if( parsed && is_number_text( text, false ) && (strm >> value) )
      answer = value;

    return parsed;
  }//parse_exact_double(...)


  template<size_t n>
  inline double get_float_node_value( const rapidxml::xml_node<char> * const parent_node, const char (&name)[n] )
  {
    assert( parent_node );
    assert( name );
    
    if( !parent_node )
      throw std::runtime_error( "null parent node." );
    
    const rapidxml::xml_node<char> *node = XML_FIRST_NODE(parent_node, name);
    if( !node )
      throw std::runtime_error( "Missing node '" + std::string(name) + "'" );
    
    double answer;
    if( !parse_number( SpecUtils::xml_value_str(node), answer ) )
      throw std::runtime_error( "Value ('" + SpecUtils::xml_value_str(node) + "') of node '"
                          + std::string(name) + "' is not a valid number." );
    
    return answer;
  }//double get_float_node_value(...)


  template<size_t n>
  inline bool get_bool_node_value( const rapidxml::xml_node<char> * const parent_node, const char (&name)[n] )
  {
    assert( parent_node );
    assert( name );
    
    if( !parent_node )
      throw std::runtime_error( "null parent node." );
    
    const rapidxml::xml_node<char> *node = XML_FIRST_NODE(parent_node, name);
    if( !node )
      throw std::runtime_error( "Missing node '" + std::string(name) + "'" );
    
    if( XML_VALUE_ICOMPARE(node,"yes") || XML_VALUE_ICOMPARE(node,"true") || XML_VALUE_ICOMPARE(node,"1") )
      return true;
    
    if( !XML_VALUE_ICOMPARE(node,"no") && !XML_VALUE_ICOMPARE(node,"false") && !XML_VALUE_ICOMPARE(node,"0") )
      throw std::runtime_error( "Invalid boolean value in node '" + std::string(name) + "' with value '"
                          + SpecUtils::xml_value_str(node) );
    
    return false;
  }//bool get_bool_node_value(...)

  
  template<size_t n>
  inline int get_int_attribute( const rapidxml::xml_node<char> * const node, const char (&name)[n] )
  {
    assert( node );
    assert( name );
    
    const rapidxml::xml_attribute<char> *att = XML_FIRST_ATTRIB(node, name);
    if( !att )
      throw std::runtime_error( "Missing attribute '" + std::string(name) + "'" );
    
    int answer;
    if( !parse_number( SpecUtils::xml_value_str(att), answer ) )
      throw std::runtime_error( "Invalid integer value in attribute '" + std::string(name) + "' with value '"
                               + SpecUtils::xml_value_str(att) + "'" );
    
    return answer;
  }//int get_int_attribute(...)
  
  
  template<size_t n>
  inline int get_int_node_value( const rapidxml::xml_node<char> * const parent_node, const char (&name)[n] )
  {
    assert( parent_node );
    assert( name );
    
    const rapidxml::xml_node<char> * const node = XML_FIRST_NODE(parent_node, name);
    if( !node )
      throw std::runtime_error( "Missing node '" + std::string(name) + "'" );
    
    int answer;
    if( !parse_number( SpecUtils::xml_value_str(node), answer ) )
      throw std::runtime_error( "Invalid integer value in node '" + std::string(name) + "' with value '"
                               + SpecUtils::xml_value_str(node) + "'" );
    
    return answer;
  }//int get_int_node_value(...)
  
  
  template<size_t n>
  inline std::string get_string_node_value( const rapidxml::xml_node<char> * const parent_node, const char (&name)[n] )
  {
    assert( parent_node );
    assert( name );
    
    const rapidxml::xml_node<char> * const node = XML_FIRST_NODE(parent_node, name);
    if( !node )
      throw std::runtime_error( "Missing node '" + std::string(name) + "'" );
    
    // TODO: check if doing a check like the following is practicle, to make sure we are getting the text of the element we actually want, and not the text of the first child element.
    //if( node->type() != rapidxml::node_type::node_element ){ ... }
    
    return SpecUtils::xml_value_str(node);
  }//int get_int_attribute(...)
  

  /** Returns all the text directly in an element, including its CDATA sections, which `xml_value_str(...)` does not give,
   without the whitespace around it.

   If the XML was parsed with `rapidxml::parse_trim_whitespace`, spaces between plain text and a CDATA section are lost.
   */
  inline std::string get_element_text( const rapidxml::xml_node<char> * const node )
  {
    std::string answer;
    for( const rapidxml::xml_node<char> *child = node ? node->first_node() : nullptr; child; child = child->next_sibling() )
    {
      if( (child->type() == rapidxml::node_data) || (child->type() == rapidxml::node_cdata) )
        answer += SpecUtils::xml_value_str( child );
    }
    
    SpecUtils::trim( answer );
    return answer;
  }//get_element_text(...)
  

  inline void check_xml_version( const rapidxml::xml_node<char> * const node, const int required_version )
  {
    assert( node );
    const rapidxml::xml_attribute<char> *att = XML_FIRST_ATTRIB(node, "version");
    
    const int version = get_int_attribute( node, "version" );
    
    if( version > required_version )
      throw FormatTooNew( "Invalid version: " + std::to_string(version) + ".  "
                          + "Only up to version " + std::to_string(required_version)
                          + " supported." );

    if( version < 0 )
      throw std::runtime_error( "Invalid version: " + std::to_string(version) + "." );
  }//check_xml_version(...)

  template<size_t n>
  inline const rapidxml::xml_node<char> *get_required_node( const rapidxml::xml_node<char> *parent, const char (&name)[n] )
  {
    assert( parent );
    const auto child_node = XML_FIRST_INODE(parent, name);
    if( !child_node )
      throw std::runtime_error( "No <" + std::string(name) + "> node" );
    
    return child_node;
  }//get_required_node(...)
   
}//namespace XmlUtils

#endif //XmlUtils_hpp
