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

#include <set>
#include <map>
#include <mutex>
#include <optional>
#include <cmath>
#include <regex>
#include <cctype>
#include <limits>
#include <locale>
#include <memory>
#include <string>
#include <vector>
#include <algorithm>
#include <fstream>
#include <utility>
#include <sstream>
#include <iostream>
#include <stdexcept>

#include "rapidxml/rapidxml.hpp"

#include "SpecUtils/StringAlgo.h"
#include "SpecUtils/ParseUtils.h"
#include "SpecUtils/Filesystem.h"
#include "SpecUtils/RapidXmlUtils.hpp"

#include "InterSpec/InterSpec.h"
#include "InterSpec/MaterialDB.h"
#include "InterSpec/UserLibrary.h"
#include "InterSpec/XmlUtils.hpp"
#include "InterSpec/PhysicalUnits.h"
#include "InterSpec/DecayDataBaseServer.h"

#include "SandiaDecay/SandiaDecay.h"

using namespace std;


namespace
{
  std::mutex sm_mutex;
  std::shared_ptr<const MaterialDB> sm_instance;
  std::string sm_initError;


  /** Reads a number that is finite and not negative; returns false if that is not all the text has, as in "7,87". */
  template<class T>
  bool read_amount( const std::string &text, T &value )
  {
    std::istringstream strm( text );
    strm.imbue( std::locale::classic() );
    std::string remaining;
    return (strm >> value) && !(strm >> remaining) && std::isfinite(value) && (value >= T(0));
  }//read_amount(...)


  /** Returns if the text is a way to write g/cm3, such as "g/cm^3", "g cm-3", "gm/cc", "gr/cm3", "grams per mL", or just
   "g"; the text may also be empty.
   */
  bool is_g_per_cm3( std::string unit )
  {
    const std::pair<const char *,const char *> replacements[] = {
      { "\xC2\xB3", "3" }, { "\xE2\x81\xBB", "-" }, { "\xE2\x88\x92", "-" }, { "\xC2\xB7", "" }, //superscript 3 and -, minus, and dot
      { "\xD0\xB3\xD1\x80", "g" }, { "\xD0\xB3", "g" }, { "\xD1\x81\xD0\xBC", "cm" }, //Cyrillic, as InterSpec's Russian text has it
      { "\xD8\xAC\xD8\xB1\xD8\xA7\xD9\x85", "g" }, { "\xD8\xB3\xD9\x85", "cm" }  //Arabic, as InterSpec's Arabic text has it
    };
    for( const std::pair<const char *,const char *> &replacement : replacements )
      SpecUtils::ireplace_all( unit, replacement.first, replacement.second );

    // Leave the "/" in, as "gm/l" is not "g/ml"
    SpecUtils::to_lower_ascii( unit );
    SpecUtils::erase_any_character( unit, " \t\r\n.,;^*_()[]" );

    static const std::regex expr( "((g|gms?|grs?|grams?)((/|per)?(cm-?3|cc)|(/|per)(ml|cubic(cm|centimet(er|re))))?)?|kg/(l|dm3)" );
    return std::regex_match( unit, expr );
  }//is_g_per_cm3(...)


  /** Reads a density, such as "7.87" or "7.87 g/cm3"; throws if there is anything else, as in "7,87" or "7870 kg/m3". */
  float read_density( const std::string &text )
  {
    const std::string::size_type unit_pos = text.find_first_not_of( "0123456789.+-eE \t\r\n" );
    std::string number = text.substr( 0, unit_pos );
    number.erase( number.find_last_not_of( ". \t\r\n" ) + 1 );
    const std::string unit = (unit_pos == std::string::npos) ? std::string() : text.substr( unit_pos );

    double density = 0.0;
    if( !read_amount( number, density ) || (density > std::numeric_limits<float>::max()) || !is_g_per_cm3( unit ) )
      throw std::runtime_error( "'" + SpecUtils::trim_copy(text) + "' is not a density in g/cm3" );

    return static_cast<float>(density) * static_cast<float>(PhysicalUnits::g / PhysicalUnits::cm3);
  }//read_density(...)


  /** Throws if the mass fractions of a material do not add up to about one (those of InterSpec's own materials add up
   to between 0.97 and 1.01), as when fractions are given where percentages are expected.
   */
  void check_sum_of_mass_fractions( const Material &material )
  {
    double sum = 0.0;
    for( const Material::ElementFractionPair &el : material.elements )
      sum += el.second;
    for( const Material::NuclideFractionPair &nuc : material.nuclides )
      sum += nuc.second;

    if( (sum < 0.9) || (sum > 1.1) )
      throw std::runtime_error( "The mass percentages of '" + material.name + "' add up to "
                                + SpecUtils::printCompact( 100.0*sum, 4 ) + ", and not to 100" );
  }//check_sum_of_mass_fractions(...)
}//anonymous namespace


const int Material::sm_xmlSerializationVersion = 0;


Material::Material()
  : density( 0.0f ),
    source( kUser )
{
}

Material::Material( const Material &rhs )
  : name( rhs.name ),
    description( rhs.description ),
    density( rhs.density ),
    source( rhs.source ),
    nuclides( rhs.nuclides ),
    elements( rhs.elements )
{
}

Material::Material( const std::string &_name, const float _density )
  : name( _name ), density( _density )
{
}

Material::Material( const std::string &_name,
          const std::string &_description, const float _density )
  : name( _name ), description( _description ), density( _density )
{
}

Material::~Material()
{

}


string Material::chemicalFormula() const
{
  stringstream formula;
  const double cm3PerG = PhysicalUnits::cm3 / PhysicalUnits::g;

  // Six significant figures, but never an exponent, as #parseChemicalFormula can not read those.
  auto amount_str = []( const double amount ) -> string {
    const int num_decimals = (amount > 0.0) ? std::max( 0, 5 - static_cast<int>( std::floor( std::log10(amount) ) ) ) : 0;
    char buffer[128];
    snprintf( buffer, sizeof(buffer), "%.*f", num_decimals, amount );
    string answer = buffer;
    if( answer.find('.') != string::npos )
      answer.erase( answer.find_last_not_of( '0' ) + 1 );
    if( answer.back() == '.' )
      answer.pop_back();
    return answer;
  };//amount_str

  for( const NuclideFractionPair &n : nuclides )
  {
    if( n.second > 0.0f )
      formula << "'" <<  n.first->symbol << "'" << amount_str( n.second * density * cm3PerG );
  }

  for( const ElementFractionPair &e : elements )
  {
    if( e.second > 0.0f )
      formula << e.first->symbol << amount_str( e.second * density * cm3PerG );
  }

  return formula.str();
}//string chemicalFormula() const



void Material::parseChemicalFormula( string text,
                                    const SandiaDecay::SandiaDecayDataBase *db )
{
  density = 0.0;
  source = kUser;

  if( text.empty() )
  {
    name = description = "";
    throw runtime_error( "Material::parseChemicalFormula(...): I cant deal "
                         "with no input" );
  }//if( text.empty() )

  name = description = text;

  string::size_type densitypos = text.find( "d=" );

  string densitystr;
  if( densitypos != string::npos )
  {
    densitystr = text.substr( densitypos + 2 );
    text = text.substr( 0, densitypos );
    //cerr << "densitystr=\"" << densitystr << "\", text=\"" << text << "\"" << endl;
  }//if( densitypos != string::npos )

  float totalfraction = 0.0;
  const char * const separators = " \t\n_-,;";
  const string numbers = "0123456789.";
  string::size_type pos = 0;

  //Could probably use a regex, but the below seems to work okay
  try
  {
    // Without what separates them, two numbers would be read as one; e.g., "Fe0,5" as "Fe05"
    string::size_type sep_pos = text.find_first_of( separators );
    while( sep_pos != string::npos )
    {
      const string::size_type next_pos = text.find_first_not_of( separators, sep_pos );
      if( (sep_pos > 0) && (next_pos != string::npos)
          && (numbers.find(text[sep_pos-1]) != string::npos) && (numbers.find(text[next_pos]) != string::npos) )
        throw runtime_error( "'" + text.substr(sep_pos-1, next_pos - sep_pos + 2) + "' in \"" + text + "\" is not a number" );
      sep_pos = text.find_first_of( separators, next_pos );
    }//while( sep_pos != string::npos )

    SpecUtils::erase_any_character( text, separators );

    while( pos != string::npos && pos != text.size() )
    {
      float fraction = 0.0;
      string::size_type numend;

      if( text[pos] == '\'' || text[pos] == '\"' )
      { //we are reading a isotope here, e.g. 'U-235'
        string::size_type quotpos = text.find( text[pos], pos + 1 );
        if( quotpos == string::npos )
          throw runtime_error( "Didnt find matching \' in \"" + text + "\"");

        const string isostr = text.substr( pos+1, quotpos - pos - 1 );
        cerr << "isostr=\"" << isostr << "\"" << endl;
        string::size_type numstart = text.find_first_of( numbers, quotpos );
        if( pos == numstart || numstart==string::npos )
          throw runtime_error( "Error finding end of element string after pos "
                               + std::to_string(pos) );
        numend = text.find_first_not_of( numbers, numstart );
        if( numend == string::npos )
          numend = text.size();

        if( numend == numstart )
          throw runtime_error( "Error finding end of density string after pos "
                               + std::to_string(numstart) );

        const string numberstr = text.substr( numstart, numend - numstart );

        // In "'U235'Fe0.5", the amount is the one of the iron
        const string between = text.substr( quotpos + 1, numstart - quotpos - 1 );
        if( std::any_of( begin(between), end(between), []( const char c ){
              return isalpha( static_cast<unsigned char>(c) ) || (c == '\'') || (c == '\"'); } ) )
          throw runtime_error( "The nuclide '" + isostr + "' has no amount" );

        const SandiaDecay::Nuclide *nuc = db->nuclide( isostr );
        if( !nuc )
          throw runtime_error( isostr + " is not a nuclide" );

        if( !read_amount( numberstr, fraction ) )
          throw runtime_error( numberstr + " is not a valid decimal number" );

        const pair<const SandiaDecay::Nuclide *, float> thisone( nuc, fraction );
        nuclides.push_back( thisone );
      }else
      { //We can assume we are reading an element here
        string::size_type numstart = text.find_first_of( numbers, pos );
        if( pos == numstart || numstart==string::npos )
          throw runtime_error( "Error finding end of element string after pos "
                               + std::to_string(pos) );

        const string elementstr = text.substr( pos, numstart - pos );

        numend = text.find_first_not_of( numbers, numstart );
        if( numend == string::npos )
          numend = text.size();

        if( numend == numstart )
          throw runtime_error( "Error finding end of density string after pos "
                               + std::to_string(numstart) );

        const string numberstr = text.substr( numstart, numend - numstart );

        const SandiaDecay::Element *el = db->element( elementstr );
        if( !el )
          throw runtime_error( elementstr + " is not an element" );

        // Letter case is ignored, so "CO2" would be cobalt; what looks like a common compound, or a part of one, must be
        //  written as a symbol if the element is meant.  Others are fine, e.g., "cu7zn3" and "CU0.7ZN0.3" are brass.
        static const set<string> compounds = { "Co2", "Co3", "Cf2", "Cf3", "Cf4", "Cs2", "No2", "No3", "Po3", "Po4", "Bh3", "Bh4" };
        string letters = elementstr;
        letters.erase( std::remove_if( begin(letters), end(letters), []( const char c ){
          return !isalpha( static_cast<unsigned char>(c) );
        } ), end(letters) );
        if( (letters.size() == 2) && (letters != el->symbol) && compounds.count( el->symbol + numberstr ) )
          throw runtime_error( "'" + elementstr + numberstr + "' could be two elements, or " + el->name
                               + " (which is written '" + el->symbol + "')" );

        if( !read_amount( numberstr, fraction ) )
          throw runtime_error( numberstr + " is not a valid decimal number" );

        const pair<const SandiaDecay::Element *, float> thisone( el, fraction );
        elements.push_back( thisone );
      }//if( text[pos] == '\'' )

      totalfraction += fraction;
      pos = numend;
    }//while( pos != string::npos )

//    if( fabs(totalfraction-1.0) > 0.02 )
//      passMessage( "Total mass fraction does not add up to 1.0, rescaling all"
//                   " mass fractions to make this true", WarningWidget::WarningMsgInfo );

    if( !(totalfraction > 0.0f) || !std::isfinite(totalfraction) )
      throw runtime_error( "No amounts of elements given" );

    // Without "d=", the amounts are densities, so "U235" would be uranium with 235 g/cm3.  But the density can also be
    //  entered separately, so what can be a mass fraction ("H1"), or a percentage in a compound ("Fe56Cr44"), is fine.
    const bool only_one = ((elements.size() + nuclides.size()) == 1);
    for( const Material::ElementFractionPair &el : elements )
    {
      const float amount = el.second;
      if( (densitypos == string::npos) && (amount > (only_one ? 1.0f : 100.0f)) && (amount < 400.0f)
          && (amount == std::floor(amount)) && db->nuclide( el.first->atomicNumber, static_cast<int>(amount) ) )
      {
        const string nuc = el.first->symbol + std::to_string( static_cast<int>(amount) );
        throw runtime_error( "A nuclide needs quotes, and an amount after it, like \"'" + nuc + "'1 d=10\", and not \"" + nuc + "\"" );
      }
    }//for( loop over elements )

    density = totalfraction * static_cast<float>(PhysicalUnits::g / PhysicalUnits::cm3);

    for( Material::ElementFractionPair &nf : elements )
      nf.second /= totalfraction;

    for( Material::NuclideFractionPair &nf : nuclides )
      nf.second /= totalfraction;

    if( densitypos != string::npos )
      density = read_density( densitystr.substr( 0, densitystr.find_last_not_of( separators ) + 1 ) );
  }catch( std::exception & )
  {
    density = 0.0;
    name = description = "";
    throw;
  }//try / catch

}//void parseChemicalFormula(  )


void Material::writeGadrasStyleMaterialFile( ostream &file ) const
{
  const char *ending = "\r\n";

  size_t nstable = 0, nradioactive = 0;
  nstable += elements.size();

  for( const Material::NuclideFractionPair &nfp : nuclides )
    if( IsInf(nfp.first->halfLife) || IsNan(nfp.first->halfLife) )
      nstable++;
    else
      nradioactive++;

  file << "!" << ending
       << name << ending;

  if( description.empty() )
    file << name << ending;
  else
    file << description << ending;

  file << nstable << " " << nradioactive << " "
       << density * PhysicalUnits::cm3 / PhysicalUnits::g << ending;

  //Write elements out
  for( const Material::ElementFractionPair &elp : elements )
    file << elp.first->symbol << ending << 100.0*elp.second << ending;

  //Write stable nuclides out
  for( const Material::NuclideFractionPair &nfp : nuclides )
    if( IsInf(nfp.first->halfLife) || IsNan(nfp.first->halfLife) )
      file << nfp.first->symbol << ending << 100.0*nfp.second << ending;

  //Write "source" nuclides out
  for( const Material::NuclideFractionPair &nfp : nuclides )
    if( !(IsInf(nfp.first->halfLife) || IsNan(nfp.first->halfLife)) )
      file << nfp.first->symbol << ending << 100.0*nfp.second << ending;

}//void writeGadrasStyleMaterialFile( std::ostream file )


rapidxml::xml_node<char> *Material::toXml( rapidxml::xml_node<char> *parent ) const
{
  using namespace rapidxml;

  assert( parent && parent->document() );
  if( !parent || !parent->document() )
    throw runtime_error( "Material::toXml: invalid parent node." );

  xml_document<char> * const doc = parent->document();
  xml_node<char> * const base_node = doc->allocate_node( node_element, "MaterialDefinition" );
  parent->append_node( base_node );

  XmlUtils::append_version_attrib( base_node, sm_xmlSerializationVersion );

  const char *source_str = "User";
  switch( source )
  {
    case kGadras: source_str = "Gadras"; break;
    case kNist:   source_str = "Nist";   break;
    case kUser:   source_str = "User";   break;
  }//switch( source )
  XmlUtils::append_attrib( base_node, "source", source_str );

  XmlUtils::append_string_node( base_node, "Name", name );
  if( !description.empty() )
    XmlUtils::append_string_node( base_node, "Description", description );

  // "%.9g" has enough digits to exactly round-trip a float
  char buffer[64];
  snprintf( buffer, sizeof(buffer), "%.9g", density * PhysicalUnits::cm3 / PhysicalUnits::g );
  XmlUtils::append_string_node( base_node, "Density", buffer );

  auto add_component = [doc,base_node,&buffer]( const char *node_name, const string &symbol,
                                                 const float fraction ){
    xml_node<char> * const node = doc->allocate_node( node_element, node_name );
    base_node->append_node( node );
    XmlUtils::append_attrib( node, "Symbol", symbol );
    snprintf( buffer, sizeof(buffer), "%.9g", fraction );
    XmlUtils::append_attrib( node, "MassFraction", buffer );
  };//add_component

  for( const ElementFractionPair &el : elements )
  {
    if( el.first )
      add_component( "Element", el.first->symbol, el.second );
  }

  for( const NuclideFractionPair &nuc : nuclides )
  {
    if( nuc.first )
      add_component( "Nuclide", nuc.first->symbol, nuc.second );
  }

  return base_node;
}//rapidxml::xml_node<char> *toXml( rapidxml::xml_node<char> *parent ) const


std::shared_ptr<const Material> Material::fromXml( const rapidxml::xml_node<char> *node,
                                                   const SandiaDecay::SandiaDecayDataBase *db )
{
  using namespace rapidxml;

  if( !node )
    throw runtime_error( "Material::fromXml: null node." );

  if( !XML_NAME_COMPARE( node, "MaterialDefinition" ) )
    throw runtime_error( "Material::fromXml: node is not <MaterialDefinition>." );

  if( !db )
    throw runtime_error( "Material::fromXml: decay database not available." );

  XmlUtils::check_xml_version( node, sm_xmlSerializationVersion );

  // The default constructor is private, so cant use make_shared
  unique_ptr<Material> answer( new Material() );

  answer->name = XmlUtils::get_string_node_value( node, "Name" );
  if( answer->name.empty() )
    throw runtime_error( "Material::fromXml: empty material name." );

  const xml_node<char> * const desc_node = XML_FIRST_NODE( node, "Description" );
  answer->description = desc_node ? SpecUtils::xml_value_str( desc_node ) : string();

  const double density_g_cm3 = XmlUtils::get_float_node_value( node, "Density" );
  if( !std::isfinite(density_g_cm3) || (density_g_cm3 < 0.0) )
    throw runtime_error( "Material::fromXml: invalid density for '" + answer->name + "'." );
  answer->density = static_cast<float>( density_g_cm3 * PhysicalUnits::g / PhysicalUnits::cm3 );

  answer->source = kUser;
  const xml_attribute<char> * const source_attrib = XML_FIRST_ATTRIB( node, "source" );
  if( source_attrib && XML_VALUE_ICOMPARE( source_attrib, "Gadras" ) )
    answer->source = kGadras;
  else if( source_attrib && XML_VALUE_ICOMPARE( source_attrib, "Nist" ) )
    answer->source = kNist;

  auto symbol_and_fraction = []( const xml_node<char> * const comp, string &symbol, float &fraction ){
    const xml_attribute<char> * const symbol_attrib = XML_FIRST_ATTRIB( comp, "Symbol" );
    const xml_attribute<char> * const frac_attrib = XML_FIRST_ATTRIB( comp, "MassFraction" );
    if( !symbol_attrib || !frac_attrib )
      throw runtime_error( "Material::fromXml: component missing Symbol or MassFraction attribute." );

    symbol = SpecUtils::xml_value_str( symbol_attrib );
    if( !SpecUtils::parse_float( frac_attrib->value(), frac_attrib->value_size(), fraction )
       || !std::isfinite(fraction) || (fraction < 0.0f) )
      throw runtime_error( "Material::fromXml: invalid mass fraction '"
                           + SpecUtils::xml_value_str( frac_attrib ) + "' for " + symbol + "." );
  };//symbol_and_fraction

  for( const xml_node<char> *comp = XML_FIRST_NODE( node, "Element" ); comp; comp = XML_NEXT_TWIN( comp ) )
  {
    string symbol;
    float fraction = 0.0f;
    symbol_and_fraction( comp, symbol, fraction );

    const SandiaDecay::Element * const el = db->element( symbol );
    if( !el )
      throw runtime_error( "Material::fromXml: unknown element '" + symbol + "'." );
    answer->elements.emplace_back( el, fraction );
  }//for( loop over <Element> nodes )

  for( const xml_node<char> *comp = XML_FIRST_NODE( node, "Nuclide" ); comp; comp = XML_NEXT_TWIN( comp ) )
  {
    string symbol;
    float fraction = 0.0f;
    symbol_and_fraction( comp, symbol, fraction );

    const SandiaDecay::Nuclide * const nuc = db->nuclide( symbol );
    if( !nuc )
      throw runtime_error( "Material::fromXml: unknown nuclide '" + symbol + "'." );
    answer->nuclides.emplace_back( nuc, fraction );
  }//for( loop over <Nuclide> nodes )

  if( answer->elements.empty() && answer->nuclides.empty() )
    throw runtime_error( "Material::fromXml: material '" + answer->name + "' has no components." );

  check_sum_of_mass_fractions( *answer );

  return std::shared_ptr<const Material>( answer.release() );
}//shared_ptr<const Material> fromXml(...)


bool Material::operator==( const Material &rhs ) const
{
  return (name == rhs.name)
         && (description == rhs.description)
         && (density == rhs.density)
         && (elements == rhs.elements)
         && (nuclides == rhs.nuclides);
}//bool operator==( const Material &rhs ) const


bool Material::operator!=( const Material &rhs ) const
{
  return !(*this == rhs);
}


bool Material::sameComposition( const Material &lhs, const Material &rhs )
{
  return (lhs.name == rhs.name)
         && (lhs.elements == rhs.elements)
         && (lhs.nuclides == rhs.nuclides);
}//bool sameComposition( const Material &lhs, const Material &rhs )


void Material::equalEnough( const Material &lhs, const Material &rhs )
{
  auto close_enough = []( const float a, const float b ) -> bool {
    const float larger = std::max( fabs(a), fabs(b) );
    return (larger < 1.0E-12f) || (fabs(a - b) <= 1.0E-6f*larger);
  };

  if( lhs.name != rhs.name )
    throw runtime_error( "Material name mismatch: '" + lhs.name + "' vs '" + rhs.name + "'" );

  if( lhs.description != rhs.description )
    throw runtime_error( "Material '" + lhs.name + "' description mismatch: '"
                         + lhs.description + "' vs '" + rhs.description + "'" );

  if( !close_enough( lhs.density, rhs.density ) )
  {
    const double cm3_per_g = PhysicalUnits::cm3 / PhysicalUnits::g;
    throw runtime_error( "Material '" + lhs.name + "' density mismatch: "
                         + std::to_string(lhs.density * cm3_per_g) + " vs "
                         + std::to_string(rhs.density * cm3_per_g) + " g/cm3" );
  }

  if( lhs.elements.size() != rhs.elements.size() )
    throw runtime_error( "Material '" + lhs.name + "' has different number of elements ("
                         + std::to_string(lhs.elements.size()) + " vs "
                         + std::to_string(rhs.elements.size()) + ")" );

  for( size_t i = 0; i < lhs.elements.size(); ++i )
  {
    if( lhs.elements[i].first != rhs.elements[i].first )
      throw runtime_error( "Material '" + lhs.name + "' element " + std::to_string(i) + " differs" );

    if( !close_enough( lhs.elements[i].second, rhs.elements[i].second ) )
      throw runtime_error( "Material '" + lhs.name + "' mass fraction of "
                           + lhs.elements[i].first->symbol + " differs: "
                           + std::to_string(lhs.elements[i].second) + " vs "
                           + std::to_string(rhs.elements[i].second) );
  }//for( size_t i = 0; i < lhs.elements.size(); ++i )

  if( lhs.nuclides.size() != rhs.nuclides.size() )
    throw runtime_error( "Material '" + lhs.name + "' has different number of nuclides ("
                         + std::to_string(lhs.nuclides.size()) + " vs "
                         + std::to_string(rhs.nuclides.size()) + ")" );

  for( size_t i = 0; i < lhs.nuclides.size(); ++i )
  {
    if( lhs.nuclides[i].first != rhs.nuclides[i].first )
      throw runtime_error( "Material '" + lhs.name + "' nuclide " + std::to_string(i) + " differs" );

    if( !close_enough( lhs.nuclides[i].second, rhs.nuclides[i].second ) )
      throw runtime_error( "Material '" + lhs.name + "' mass fraction of "
                           + lhs.nuclides[i].first->symbol + " differs: "
                           + std::to_string(lhs.nuclides[i].second) + " vs "
                           + std::to_string(rhs.nuclides[i].second) );
  }//for( size_t i = 0; i < lhs.nuclides.size(); ++i )
}//void equalEnough( const Material &lhs, const Material &rhs )


double Material::massFractionOfElementInMaterial( const SandiaDecay::Element * const element ) const
{
  if( !element )
    return 0.0;

  double elementsMassFraction = 0.0;
  for( const Material::ElementFractionPair &efp : elements )
  {
    if( efp.first == element )
      elementsMassFraction += efp.second;
  }//for( const Material::ElementFractionPair &efp : elements )

  for( const Material::NuclideFractionPair &efp : nuclides )
  {
    if( efp.first->atomicNumber == element->atomicNumber )
      elementsMassFraction += efp.second;
  }//for( const Material::NuclideFractionPair &efp : nuclides )

  return elementsMassFraction;
}//double massFractionOfElementInMaterial( const SandiaDecay::Nuclide *iso )


float Material::massWeightedAtomicNumber() const
{
  float totalFraction = 0.0f, massAnTotalFrac = 0.0f;

  for( const Material::ElementFractionPair &nf : elements )
  {
    totalFraction += nf.second;
    massAnTotalFrac += nf.second * nf.first->atomicNumber;
  }

  for( const Material::NuclideFractionPair &nf : nuclides )
  {
    totalFraction += nf.second;
    massAnTotalFrac += nf.second * nf.first->atomicNumber;
  }

  if( totalFraction == 0.0f )
    return 0.0f;

  return (massAnTotalFrac / totalFraction);
}//float massWeightedAtomicNumber() const


MaterialDB::MaterialDB()
{
  // Add the "void" material (zero density, no elements)
  std::shared_ptr<Material> voidMat( new Material( "void", 0.0f ) );
  voidMat->source = Material::kGadras;
  m_materials.push_back( std::move( voidMat ) );
  refreshMaterialNames();
}


MaterialDB::~MaterialDB()
{
}


namespace
{
  /** Whether a material file has an "Air" entry, as a full copy of the material database does (and
   any lines before it are a header to skip); a file of a few materials has not.
   */
  bool file_has_air_entry( const std::string &file )
  {
#ifdef _WIN32
    std::ifstream input( SpecUtils::convert_from_utf8_to_utf16( file ).c_str() );
#else
    std::ifstream input( file.c_str() );
#endif
    std::string line;
    while( SpecUtils::safe_get_line( input, line ) )
    {
      SpecUtils::trim( line );
      if( line == "Air" )  //not e.g. "Air (humid)", which could be a material of the user's own
        return true;
    }
    return false;
  }//file_has_air_entry(...)
}//namespace


void MaterialDB::initialize()
{
  std::lock_guard<std::mutex> lock( sm_mutex );
  if( sm_instance )
    return;

  try
  {
    std::shared_ptr<MaterialDB> db( new MaterialDB() );
    const SandiaDecay::SandiaDecayDataBase *decayDb = DecayDataBaseServer::database();
    if( !decayDb )
      throw runtime_error( "DecayDataBaseServer not initialized" );

    const string staticDir = InterSpec::staticDataDirectory();
    const string materialfile = SpecUtils::append_path( staticDir, "MaterialDataBase.txt" );
    db->parseGadrasMaterialFile( materialfile, decayDb, false, false );

    // The user's and packages' materials over InterSpec's own: each name from the file
    //  UserLibrary::resolve picks.  (Disabled files, and package files needing a newer InterSpec, are
    //  left out by UserLibrary::items.)
    try
    {
      const vector<UserLibrary::Item> items = UserLibrary::items( "materials" );
      map<string,shared_ptr<MaterialDB>> parsed;  //by path, all but InterSpec's own
      set<string> names;
      for( const UserLibrary::Item &item : items )
      {
        if( item.source.kind == UserLibrary::SourceKind::BuiltIn )
          continue;
        try
        {
          shared_ptr<MaterialDB> file_db( new MaterialDB() );
          file_db->parseGadrasMaterialFile( item.found.path, decayDb, false, true, file_has_air_entry( item.found.path ) );
          for( const string &name : file_db->m_materialNames )
          {
            if( !SpecUtils::iequals_ascii( name, "void" ) )  //every MaterialDB has it
              names.insert( name );
          }
          parsed[item.found.path] = file_db;
        }catch( std::exception &e )
        {
          cerr << "Warning: failed to load materials from '" << item.found.path << "': " << e.what() << endl;
        }
      }//for( loop over material files )

      for( const string &name : names )
      {
        const optional<UserLibrary::Item> chosen = UserLibrary::resolve( "materials", name, items );
        if( !chosen || (chosen->source.kind == UserLibrary::SourceKind::BuiltIn) )
          continue;  //InterSpec's own, already loaded
        const map<string,shared_ptr<MaterialDB>>::const_iterator file_db = parsed.find( chosen->found.path );
        if( file_db == end(parsed) )
          continue;
        const shared_ptr<const Material> material = file_db->second->material( name );
        if( !material )
          continue;

        // Matched as the database matches names (ignoring case, spaces, '-', and '_'); but names the files
        //  have exactly are kept apart, as InterSpec has both a "Bone" and a "bone".
        bool replaced = false;
        for( shared_ptr<const Material> &m : db->m_materials )
        {
          if( equal_by_name( m.get(), material.get() )
              && ((m->name == name) || !names.count( m->name )) )
          {
            m = material;
            replaced = true;
          }
        }
        if( !replaced )
          db->m_materials.push_back( material );
      }//for( loop over names )

      stable_sort( begin(db->m_materials), end(db->m_materials),
        []( const shared_ptr<const Material> &a, const shared_ptr<const Material> &b ) -> bool {
          return less_than_by_name( a.get(), b.get() );
        } );
      db->refreshMaterialNames();
    }catch( std::exception &e )
    {
      cerr << "Warning: failed to load user and package materials: " << e.what() << endl;
    }

    sm_instance = std::move( db );
    sm_initError.clear();
  }catch( std::exception &e )
  {
    sm_initError = e.what();
    cerr << "MaterialDB::initialize(): " << sm_initError << endl;
  }
}//void initialize()


std::shared_ptr<const MaterialDB> MaterialDB::instance()
{
  {
    std::lock_guard<std::mutex> lock( sm_mutex );
    if( sm_instance )
      return sm_instance;
  }

  initialize();

  std::lock_guard<std::mutex> lock( sm_mutex );
  if( !sm_instance )
    throw runtime_error( "MaterialDB not initialized"
      + (sm_initError.empty() ? string("") : (": " + sm_initError)) );

  return sm_instance;
}//shared_ptr<const MaterialDB> instance()


bool MaterialDB::initialized()
{
  std::lock_guard<std::mutex> lock( sm_mutex );
  return !!sm_instance;
}


const std::string &MaterialDB::init_error()
{
  std::lock_guard<std::mutex> lock( sm_mutex );
  return sm_initError;
}


const std::vector<std::string> &MaterialDB::names() const
{
  return m_materialNames;
}//std::vector<std::string> MaterialDB::names() const


const std::vector<std::shared_ptr<const Material>> &MaterialDB::materials() const
{
  return m_materials;
}


std::shared_ptr<const Material> MaterialDB::material( const std::string &name ) const
{
  if( name.empty() )
    throw std::runtime_error( "Empty material name" );

  // Some names differ only by case, e.g., "Bone" and "bone", so first look for exactly the name
  for( const std::shared_ptr<const Material> &m : m_materials )
  {
    if( m->name == name )
      return m;
  }

  for( const std::shared_ptr<const Material> &m : m_materials )
  {
    //we had added some comments in (...), so lets allow the user
    //  to either enter the whole thing eg "Fe (iron)" or just "Fe", or "iron"
    const string thisname = m->name;
    string thissymbol, thisdescrip;
    const string::size_type pos = thisname.find( " (" );
    if( pos != string::npos )
    {
      thissymbol = thisname.substr( 0, pos );
      const string::size_type closing = thisname.find( ")", pos+2 );
      if( closing != string::npos )
        thisdescrip = thisname.substr( pos+2, closing - pos - 2 );
    }//if( pos != string::npos )

    if( SpecUtils::iequals_ascii( thisname, name )
        || SpecUtils::iequals_ascii( thissymbol, name )
        || SpecUtils::iequals_ascii( thisdescrip, name )
        || SpecUtils::iequals_ascii( m->description, name ) )
    {
      return m;
    }
  }//for( const shared_ptr<const Material> &m : m_materials )

  throw std::runtime_error( "Couldnt find material '" + name + "'" );
}//shared_ptr<const Material> material( const string &name ) const


std::shared_ptr<const Material> MaterialDB::material( const size_t index ) const
{
  if( index >= m_materials.size() )
    throw std::runtime_error( "MaterialDB::material( size_t index ): index out of bounds" );
  return m_materials[index];
}//shared_ptr<const Material> material( size_t index ) const


std::vector<std::string> MaterialDB::namesInFile( const std::string &file )
{
  const SandiaDecay::SandiaDecayDataBase * const decayDb = DecayDataBaseServer::database();
  if( !decayDb )
    throw runtime_error( "DecayDataBaseServer not initialized" );

  MaterialDB file_db;
  file_db.parseGadrasMaterialFile( file, decayDb, false, true, file_has_air_entry( file ) );

  // Not the "void" material every MaterialDB has.
  vector<string> answer;
  for( const string &name : file_db.m_materialNames )
  {
    if( !SpecUtils::iequals_ascii( name, "void" ) )
      answer.push_back( name );
  }
  return answer;
}//namesInFile(...)


void MaterialDB::refreshMaterialNames()
{
  m_materialNames.clear();
  m_materialNames.reserve( m_materials.size() );

  for( const std::shared_ptr<const Material> &m : m_materials )
    m_materialNames.push_back( m->name );
}//void MaterialDB::refreshMaterialNames()


void MaterialDB::writeGadrasStyleMaterialFile( ostream &file ) const
{
  const std::shared_ptr<const Material> air = material( "Air" );
  if( air )
    air->writeGadrasStyleMaterialFile( file );

  for( const std::shared_ptr<const Material> &mat : m_materials )
    if( !SpecUtils::iequals_ascii( mat->name, "Air" ) )
      mat->writeGadrasStyleMaterialFile( file );
}//void writeGadrasStyleMaterialFile( std::ostream file )


void MaterialDB::parseGadrasMaterialFile( const std::string &file,
                                          const SandiaDecay::SandiaDecayDataBase *db,
                                          const bool swapNameDescription,
                                          const bool overwrite,
                                          const bool startAtAir )
{
  //Gadras Material names are formatted like
  /*
    !
    Name
    Description
    [INT num stable elements/isotopes] [INT num radioactive elements/isotopes] [float density (g/cm3)]
    stable Element/Isotope 0 Symbol
    stable Element/Isotope 0 Mass percentage
    stable Element/Isotope 1 Symbol
    stable Element/Isotope 1 Mass percentage
    radioactive Element/Isotope 0 Symbol (ex LI6, Th, U, Co60)
    radioactive Element/Isotope 0 Mass percentage
    radioactive Element/Isotope 1 Symbol (ex LI6, Th, U, Co60)
    radioactive Element/Isotope 1 Mass percentage
    ...
  */

  int lineNumber = 0;
  std::vector<std::shared_ptr<const Material>> newMaterials;

  try
  {
#ifdef _WIN32
    const std::wstring wfile = SpecUtils::convert_from_utf8_to_utf16(file);
    ifstream is( wfile.c_str(), ios_base::binary|ios_base::in );
#else
    ifstream is( file.c_str(), ios_base::binary|ios_base::in );
#endif
    if( !is.is_open() )
    {
      cerr << "Couldnt open file " << file << endl;
      throw runtime_error( "Couldnt open file " + file );
    }


    string line;
    bool has_hit_air = !startAtAir, has_hit_notes = false;

    while( !has_hit_notes && SpecUtils::safe_get_line( is, line ) )
    {
      ++lineNumber;

      if( (lineNumber == 1) && SpecUtils::starts_with( line, "\xEF\xBB\xBF" ) )
        line.erase( 0, 3 );  //UTF-8 byte-order mark

      SpecUtils::trim( line );

      if( !has_hit_air )
        has_hit_air = (line == "Air");  //the database's first entry; not e.g. "Air (humid)"

      if( !has_hit_air )
        continue;

      if( SpecUtils::starts_with(line,"!") )
      {
        //We dont want to parse the "Notes" section at the bottom of the file
        if( line.find("Notes") != string::npos )
          break;
        continue;
      }//if( SpecUtils::starts_with(line,"!") )

      if( line.empty() || SpecUtils::starts_with(line,"#") )
        continue;

      //presumably, if we are here, we are at the _start_ of a new material
      std::unique_ptr<Material> material( new Material() );
      material->source = Material::kGadras;
      material->name = line;
      bool gotit = !!SpecUtils::safe_get_line( is, line );  //should really test this
      if( !gotit )
        throw std::runtime_error( "Unexpected formating A" );
      ++lineNumber;

      material->description = line;
      const string::size_type exclamation_pos = line.find("!");
      if( exclamation_pos != string::npos )
        material->description = line.substr( 0, exclamation_pos );

      SpecUtils::safe_get_line( is, line );
      ++lineNumber;

      const string::size_type comment_pos = line.find( '!' );
      if( comment_pos != string::npos )
        line = line.substr( 0, comment_pos );

      SpecUtils::trim( line );

      vector<string> components_something_density;
      SpecUtils::split( components_something_density, line, " \t" );
      if( components_something_density.size() != 3 )
        throw runtime_error( "Expected 3 fields in line '" + line + "'" );

      material->density = read_density( components_something_density[2] );

      int nexpectedelement, nexpectednuclide;
      if( !(stringstream(components_something_density[0]) >> nexpectedelement) )
        throw runtime_error( "What I expected to be number of elements - '"
                             + components_something_density[0]
                             + " was not valid integer" );
      if( !(stringstream(components_something_density[1]) >> nexpectednuclide) )
        throw runtime_error( "What I expected to be number of nuclides - '"
                             + components_something_density[1]
                             + " was not valid integer" );


      int nelement = 0, nisotope = 0;
      while( SpecUtils::safe_get_line( is, line ) )
      {
        ++lineNumber;
        SpecUtils::trim( line );
        if( line.empty() || SpecUtils::starts_with(line,"#") )
          continue;

        if( SpecUtils::starts_with(line, "!") )
        {
          // The heading of the notes at the bottom of the file; other comments may have the word in them
          const string comment = SpecUtils::trim_copy( line.substr(1) );
          has_hit_notes = ((comment == "Notes") || (comment == "Notes:"));
          break;
        }

        const string symbol = line;
        gotit = !!SpecUtils::safe_get_line( is, line );  //should really test this
        if( !gotit )
          throw std::runtime_error( "Unexpected formating B" );
        ++lineNumber;

        // Text after the number, such as "%" or a comment, is ignored; but "62,5" is not the number 62
        SpecUtils::trim( line );
        const string mass_percentage = line.substr( 0, line.find_first_of( " \t%!" ) );

        double percentage;
        if( !read_amount( mass_percentage, percentage ) )
          throw std::runtime_error( "Expected a mass percentage following '"
                                    + symbol + "', but instead got '"
                                    + line + "'" );
        const float mass_fraction = static_cast<float>(percentage / 100.0);

        const SandiaDecay::Element *element = NULL;
        bool hasNumber = false;
        for( const char c : symbol )
          hasNumber |= ((c >= '0') && (c <= '9'));

        const SandiaDecay::Nuclide *nuc = hasNumber ? db->nuclide( symbol ) : nullptr;
        if( !nuc )
          element = db->element( symbol );

        if( !nuc && !element )
          throw std::runtime_error( "'" + symbol
                                    + "' is not an element or isotope. "
                                    " On material " + material->name );

        if( nuc )
        {
          //We should check if isotope is 100% natural abundance of that element,
          //  and if so, just put the element in instead of the isotope
          ++nisotope;
          material->nuclides.push_back( Material::NuclideFractionPair(nuc,mass_fraction) );
        }

        if( element )
        {
          ++nelement;
          material->elements.push_back( Material::ElementFractionPair(element,mass_fraction) );
        }
      }//while( SpecUtils::safe_get_line( is, line ) )

      if( (nexpectedelement + nexpectednuclide) != (nelement + nisotope) )
        throw runtime_error( "Expected and found number of elements+nuclides"
                             " didnt match for material " + material->name );

      if( (nelement + nisotope) > 0 )  //a "void" has none
        check_sum_of_mass_fractions( *material );

      //I actually like the description in the GADRAS material library better
      //  as the names
      if( swapNameDescription )
        swap( material->name, material->description );


      if( material->elements.size() == 1 && material->nuclides.empty() )
      {
        const SandiaDecay::Element *el = db->element( material->name );
        if( el )
          material->name = el->symbol + " (" + el->name + ")";
      }//if( material->elements.size() == 1 && material->nuclides.empty() )

      // Check if we already have this material
      bool alreadyHave = false;
      const Material *rawPtr = material.get();
      auto pos = lower_bound( begin( m_materials ), end( m_materials ),
                              rawPtr,
                              []( const std::shared_ptr<const Material> &a, const Material *b ) -> bool {
                                return less_than_by_name( a.get(), b );
                              } );

      if( SpecUtils::iequals_ascii( material->name, "void" ) )
      {
        alreadyHave = true;
      }else if( (pos != end( m_materials )) && equal_by_name( material.get(), pos->get() ) )
      {
        if( overwrite )
        {
          // Replace the existing material with the new one
          *pos = std::shared_ptr<const Material>( material.release() );
          alreadyHave = true; // dont add to newMaterials
        }else
        {
          alreadyHave = true;
        }
      }

      for( const std::shared_ptr<const Material> &other : newMaterials )
      {
        if( !alreadyHave && (other->name == material->name)
            && (!Material::sameComposition( *other, *material ) || (other->density != material->density)) )
          throw runtime_error( "There are two different materials named '" + material->name + "'" );
      }

      if( !alreadyHave )
        newMaterials.push_back( std::shared_ptr<const Material>( material.release() ) );
    }//while( safe_get_line( is, line ) )
  }catch( const std::exception &e )
  {
    stringstream msg;
    msg << "MaterialDB::parseGadrasMaterialFile(...): Error parsing file at or "
        << "near line " << lineNumber << ". error=" << e.what();

    cerr << "\n\nMaterialDB::parseGadrasMaterialFile(...)\n\t" << msg.str() << endl << endl;

    throw std::runtime_error( msg.str() );
  }//try /catch

  m_materials.insert( m_materials.end(), newMaterials.begin(), newMaterials.end() );
  stable_sort( m_materials.begin(), m_materials.end(),
    []( const std::shared_ptr<const Material> &a, const std::shared_ptr<const Material> &b ) -> bool {
      return less_than_by_name( a.get(), b.get() );
    } );

  refreshMaterialNames();
}//void parseGadrasMaterialFile(...)



void MaterialDB::parseG4MaterialFile( const std::string &file,
                            const SandiaDecay::SandiaDecayDataBase *db )
{
  int lineNumber = 0;
  std::vector<std::shared_ptr<const Material>> newMaterials;

  try
  {
#ifdef _WIN32
    const std::wstring wfile = SpecUtils::convert_from_utf8_to_utf16(file);
    ifstream is( wfile.c_str(), ios_base::binary|ios_base::in );
#else
    ifstream is( file.c_str(), ios_base::binary|ios_base::in );
#endif
    if( !is.is_open() )
    {
      cerr << "Couldnt open file " << file << endl;
      throw runtime_error( "Couldnt open file " + file );
    }

    bool is_compound = true;
    string line;
    while( SpecUtils::safe_get_line( is, line ) )
    {
      ++lineNumber;

      if( line.empty() || SpecUtils::starts_with(line,"#") )
        continue;

      vector<string> fields;
      const bool is_material = (isdigit(line[0]) != 0);
      SpecUtils::trim( line );
      SpecUtils::split( fields, line, " \t" );

      if( fields.size() < 2 )
        continue;

      const bool is_component = !is_material && isdigit(fields[0][0]);  //we're guaranteed fields[0].size()>0

      if( is_component )
        throw std::runtime_error( "Found a component line unexpectedly" );

      bool is_elements_header = false, is_material_header = false;

      if( SpecUtils::iequals_ascii(fields[1],"Name") )
      {
        is_elements_header = SpecUtils::iequals_ascii( fields[0], "Z" );
        is_material_header = SpecUtils::iequals_ascii( fields[0], "Ncomp" );
      }//if( SpecUtils::iequals_ascii(fields[0],"Name") )

      if( is_elements_header )
        is_compound = false;

      if( is_material_header )
        is_compound = true;

      if( is_elements_header || is_material_header )
        continue;

      if( !is_material  )
      {
        cerr << "Line: " << line << endl
             << "\tIs not a material like expected" << endl;
        continue;
      }//if( !is_material && !is_component )

      std::unique_ptr<Material> material( new Material() );
      material->source = Material::kNist;

      if( is_compound )
      {
        assert( fields.size() >= 3 );
        if( fields.size() < 3 )
          throw std::runtime_error( "Compound line doesnt have "
                                    "at least 3 fields" );

        const int ncomp = std::stoi( fields[0] );
        material->name = fields[1];
        SpecUtils::to_lower_ascii( material->name );
        material->density = static_cast<float>( std::stod(fields[2]) * PhysicalUnits::g/PhysicalUnits::cm3 );

        for( int compn = 0; compn < ncomp; ++compn )
        {
          if( !SpecUtils::safe_get_line( is, line ) )
            throw std::runtime_error( "Couldnt read expected number of "
                                      "components of compound "
                                      + material->name );

          SpecUtils::trim( line );
          stringstream linestrm( line );
          int z;
          float frac;
          linestrm >> z >> frac;

          if( !linestrm )
            throw std::runtime_error( "Error reading folowing line as a "
                                      "compound component '" + line + "'" );
          const SandiaDecay::Element *element = db->element( z );
          if( !element )
            throw std::runtime_error( "There is no element with Z="
                                      + std::to_string(z) );
          const Material::ElementFractionPair component( element, frac );
          material->elements.push_back( component );
        }//for( int compn = 0; compn < ncomp; ++compn )
      }else
      {
        assert( fields.size() >= 3 );
        if( fields.size() < 3 )
          throw std::runtime_error( "Element line doesnt have >= 3 fields" );

        const int z = std::stoi( fields[0] );
        material->name = fields[1];
        material->density = static_cast<float>( std::stod(fields[2]) * PhysicalUnits::g/PhysicalUnits::cm3 );

        const SandiaDecay::Element *element = db->element( z );
        if( !element )
          throw std::runtime_error( "There is no element with Z="
                                    + std::to_string(z) );
        const Material::ElementFractionPair component( element, 1.0f );
        material->elements.push_back( component );
      }//if( is_compound ) / else

      if( SpecUtils::istarts_with( material->name, "G4_" ) )
        material->name = material->name.substr( 3 );


      if( material->elements.size() == 1 && material->nuclides.empty() )
      {
        const SandiaDecay::Element *el = db->element( material->name );
        if( el )
          material->name = el->symbol + " (" + el->name + ")";
      }//if( material->elements.size() == 1 && material->nuclides.empty() )

      // Check if we already have this material
      bool alreadyHave = false;
      {
        const Material *rawPtr = material.get();
        auto pos = lower_bound( m_materials.begin(), m_materials.end(),
                                rawPtr,
                                []( const std::shared_ptr<const Material> &a, const Material *b ) -> bool {
                                  return less_than_by_name( a.get(), b );
                                } );

        alreadyHave = ((pos != m_materials.end()) && equal_by_name( material.get(), pos->get() ) );
      }
      if( !alreadyHave )
        newMaterials.push_back( std::shared_ptr<const Material>( material.release() ) );
    }//while( safe_get_line( is, line ) )
  }catch( const std::exception &e )
  {
    stringstream msg;
    msg << "MaterialDB::parseG4MaterialFile(...): Error parsing file at or "
        << "near line " << lineNumber << ". error=" << e.what();

    cerr << "\n\nMaterialDB::parseG4MaterialFile(...)\n\t" << msg.str() << endl << endl;

    throw std::runtime_error( msg.str() );
  }//try /catch

  m_materials.insert( m_materials.end(), newMaterials.begin(), newMaterials.end() );
  stable_sort( m_materials.begin(), m_materials.end(),
    []( const std::shared_ptr<const Material> &a, const std::shared_ptr<const Material> &b ) -> bool {
      return less_than_by_name( a.get(), b.get() );
    } );

  refreshMaterialNames();
}//void parseG4MaterialFile(...)


std::shared_ptr<const Material> MaterialDB::materialFromChemicalFormula(
  const std::string &formula,
  const SandiaDecay::SandiaDecayDataBase *db )
{
  Material *answer = new Material();
  try
  {
    answer->parseChemicalFormula( formula, db );
  }catch( std::exception & )
  {
    delete answer;
    throw;
  }

  return std::shared_ptr<const Material>( answer );
}//shared_ptr<const Material> materialFromChemicalFormula(...)


std::shared_ptr<const Material> MaterialDB::materialFromNameOrFormula(
  const std::string &text,
  const SandiaDecay::SandiaDecayDataBase *db )
{
  if( text.empty() )
    return nullptr;

  try
  {
    const std::shared_ptr<const MaterialDB> matdb = MaterialDB::instance();
    const std::shared_ptr<const Material> answer = matdb ? matdb->material( text ) : nullptr;
    if( answer )
      return answer;
  }catch( std::exception & )
  {
    // Not a material name - maybe the user specified a chemical formula, like "U0.99Np0.01"
  }

  try
  {
    return materialFromChemicalFormula( text, db );
  }catch( std::exception & )
  {
    // Not a chemical formula either
  }

  return nullptr;
}//shared_ptr<const Material> materialFromNameOrFormula(...)


std::shared_ptr<const Material> MaterialDB::materialFromDefinitionOrName(
  const rapidxml::xml_node<char> *definition_node,
  const std::string &name,
  const SandiaDecay::SandiaDecayDataBase *db )
{
  if( definition_node )
  {
    try
    {
      const std::shared_ptr<const Material> defined = Material::fromXml( definition_node, db );
      assert( defined );

      const std::shared_ptr<const Material> from_db = materialFromNameOrFormula( defined->name, db );
      if( from_db )
      {
        try
        {
          Material::equalEnough( *defined, *from_db );
          return from_db;
        }catch( std::exception & )
        {
          // The definition differs from the database (e.g., a user-modified density) - use it
        }
      }//if( from_db )

      return defined;
    }catch( std::exception & )
    {
      // Couldnt parse the definition (e.g., a nuclide symbol this version doesnt know) - fall
      //  back to the name
    }
  }//if( definition_node )

  return materialFromNameOrFormula( name, db );
}//shared_ptr<const Material> materialFromDefinitionOrName(...)



bool MaterialDB::less_than_by_name( const Material *lhs, const Material *rhs )
{
  string lhsname = SpecUtils::to_lower_ascii_copy(lhs->name);
  string rhsname = SpecUtils::to_lower_ascii_copy(rhs->name);
  SpecUtils::erase_any_character( lhsname, "_- \t " );
  SpecUtils::erase_any_character( rhsname, "_- \t " );
  return (lhsname < rhsname);
}



bool MaterialDB::equal_by_name( const Material *lhs, const Material *rhs )
{
  string lhsname = SpecUtils::to_lower_ascii_copy(lhs->name);
  string rhsname = SpecUtils::to_lower_ascii_copy(rhs->name);
  SpecUtils::erase_any_character( lhsname, "_- \t " );
  SpecUtils::erase_any_character( rhsname, "_- \t " );
  return (lhsname == rhsname);
}
