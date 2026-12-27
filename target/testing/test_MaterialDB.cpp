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

#include <map>
#include <cmath>
#include <string>
#include <vector>
#include <fstream>
#include <utility>
#include <iostream>

#ifdef _WIN32
#include "winsock2.h"
#include "Windows.h"
#endif

#define BOOST_TEST_MODULE MaterialDB_suite
#include <boost/test/included/unit_test.hpp>

#include "rapidxml/rapidxml.hpp"
#include "rapidxml/rapidxml_print.hpp"

#include "SpecUtils/StringAlgo.h"
#include "SpecUtils/Filesystem.h"
#include "SpecUtils/RapidXmlUtils.hpp"

#include "SandiaDecay/SandiaDecay.h"

#include "InterSpec/InterSpec.h"
#include "InterSpec/MaterialDB.h"
#include "InterSpec/PhysicalUnits.h"
#include "InterSpec/DecayDataBaseServer.h"

using namespace std;
using namespace boost::unit_test;

namespace
{
const double g_cm3 = PhysicalUnits::g / PhysicalUnits::cm3;

// We need to set the static data directory, so the code knows where sandia.decay.xml and
//  MaterialDataBase.txt are located.
void set_data_dir()
{
  static bool s_have_set = false;
  if( s_have_set )
    return;
  s_have_set = true;

  const int argc = framework::master_test_suite().argc;
  char ** const argv = framework::master_test_suite().argv;

  string datadir;
  for( int i = 1; i < argc; ++i )
  {
    const string arg = argv[i];
    if( SpecUtils::istarts_with( arg, "--datadir=" ) )
      datadir = arg.substr( 10 );
  }

  SpecUtils::ireplace_all( datadir, "%20", " " );

  if( datadir.empty() )
  {
    for( const auto &d : { "data", "../data", "../../data", "../../../data" } )
    {
      if( SpecUtils::is_file( SpecUtils::append_path(d, "sandia.decay.xml") ) )
      {
        datadir = d;
        break;
      }
    }//for( loop over candidate dirs )
  }//if( datadir.empty() )

  const string sandia_decay_file = SpecUtils::append_path( datadir, "sandia.decay.xml" );
  BOOST_REQUIRE_MESSAGE( SpecUtils::is_file( sandia_decay_file ), "sandia.decay.xml not at '" << sandia_decay_file << "'" );

  BOOST_REQUIRE_NO_THROW( InterSpec::setStaticDataDirectory( datadir ) );

  const SandiaDecay::SandiaDecayDataBase * const db = DecayDataBaseServer::database();
  BOOST_REQUIRE_MESSAGE( db, "Error initing SandiaDecayDataBase" );
  BOOST_REQUIRE_MESSAGE( db->nuclide("U238"), "SandiaDecayDataBase empty?" );

  BOOST_REQUIRE_NO_THROW( MaterialDB::instance() );
  BOOST_REQUIRE( MaterialDB::instance() );
}//void set_data_dir()


/** Serializes `mat` with Material::toXml, prints the document to text, re-parses it, and returns
 the material Material::fromXml gives back - i.e., a full round-trip through what would be on disk.
 */
shared_ptr<const Material> xml_round_trip( const Material &mat )
{
  const SandiaDecay::SandiaDecayDataBase * const db = DecayDataBaseServer::database();

  rapidxml::xml_document<char> doc;
  rapidxml::xml_node<char> * const root = doc.allocate_node( rapidxml::node_element, "Test" );
  doc.append_node( root );

  rapidxml::xml_node<char> * const node = mat.toXml( root );
  BOOST_REQUIRE( node );
  BOOST_CHECK_EQUAL( SpecUtils::xml_name_str(node), "MaterialDefinition" );
  BOOST_REQUIRE( XML_FIRST_NODE(root, "MaterialDefinition") == node );

  string xml;
  rapidxml::print( back_inserter(xml), doc, 0 );
  BOOST_REQUIRE( !xml.empty() );

  vector<char> buffer( begin(xml), end(xml) );
  buffer.push_back( '\0' );

  rapidxml::xml_document<char> parsed;
  BOOST_REQUIRE_NO_THROW( parsed.parse<rapidxml::parse_default>( &buffer[0] ) );

  const rapidxml::xml_node<char> * const parsed_root = parsed.first_node();
  BOOST_REQUIRE( parsed_root );
  const rapidxml::xml_node<char> * const parsed_node = XML_FIRST_NODE( parsed_root, "MaterialDefinition" );
  BOOST_REQUIRE( parsed_node );

  shared_ptr<const Material> answer;
  BOOST_REQUIRE_NO_THROW( answer = Material::fromXml( parsed_node, db ) );
  BOOST_REQUIRE( answer );

  return answer;
}//xml_round_trip(...)

}//namespace


BOOST_AUTO_TEST_CASE( MaterialXmlRoundTrip )
{
  set_data_dir();

  const shared_ptr<const MaterialDB> matdb = MaterialDB::instance();
  const SandiaDecay::SandiaDecayDataBase * const db = DecayDataBaseServer::database();
  BOOST_REQUIRE( matdb && db );

  // An element-only material
  const shared_ptr<const Material> iron = matdb->material( "Fe" );
  BOOST_REQUIRE( iron );
  BOOST_REQUIRE( !iron->elements.empty() );
  {
    const shared_ptr<const Material> from_xml = xml_round_trip( *iron );
    BOOST_CHECK_NO_THROW( Material::equalEnough( *iron, *from_xml ) );
    BOOST_CHECK( Material::sameComposition( *iron, *from_xml ) );
    BOOST_CHECK_EQUAL( from_xml->name, iron->name );
    BOOST_CHECK_EQUAL( from_xml->description, iron->description );
    BOOST_CHECK_EQUAL( static_cast<int>(from_xml->source), static_cast<int>(iron->source) );
    BOOST_CHECK_CLOSE( from_xml->density / g_cm3, iron->density / g_cm3, 1.0E-4 );
  }

  // A material with nuclide components
  const shared_ptr<const Material> spent_fuel = matdb->material( "Spent Fuel" );
  BOOST_REQUIRE( spent_fuel );
  BOOST_REQUIRE( !spent_fuel->nuclides.empty() );
  BOOST_REQUIRE( !spent_fuel->elements.empty() );
  {
    const shared_ptr<const Material> from_xml = xml_round_trip( *spent_fuel );
    BOOST_CHECK_NO_THROW( Material::equalEnough( *spent_fuel, *from_xml ) );
    BOOST_CHECK_EQUAL( from_xml->nuclides.size(), spent_fuel->nuclides.size() );
    BOOST_CHECK_EQUAL( from_xml->elements.size(), spent_fuel->elements.size() );
  }

  // A user-entered chemical formula, with an explicit density
  const shared_ptr<const Material> formula = MaterialDB::materialFromChemicalFormula( "C0.5H0.2Ni0.6 d=2.2", db );
  BOOST_REQUIRE( formula );
  BOOST_CHECK_CLOSE( formula->density / g_cm3, 2.2, 1.0E-4 );
  {
    const shared_ptr<const Material> from_xml = xml_round_trip( *formula );
    BOOST_CHECK_NO_THROW( Material::equalEnough( *formula, *from_xml ) );
    BOOST_CHECK_EQUAL( static_cast<int>(from_xml->source), static_cast<int>(Material::kUser) );
  }

  // A density-modified copy of a database material - the case the whole mechanism exists for
  auto modified = make_shared<Material>( *iron );
  modified->density = static_cast<float>( 7.5 * g_cm3 );
  BOOST_CHECK( Material::sameComposition( *iron, *modified ) );
  BOOST_CHECK( !(*iron == *modified) );
  BOOST_CHECK( *iron != *modified );
  BOOST_CHECK_THROW( Material::equalEnough( *iron, *modified ), std::exception );
  {
    const shared_ptr<const Material> from_xml = xml_round_trip( *modified );
    BOOST_CHECK_NO_THROW( Material::equalEnough( *modified, *from_xml ) );
    BOOST_CHECK_THROW( Material::equalEnough( *iron, *from_xml ), std::exception );
    BOOST_CHECK_CLOSE( from_xml->density / g_cm3, 7.5, 1.0E-4 );
  }
}//BOOST_AUTO_TEST_CASE( MaterialXmlRoundTrip )


BOOST_AUTO_TEST_CASE( MaterialFromXmlWithoutDatabaseEntry )
{
  set_data_dir();

  const shared_ptr<const MaterialDB> matdb = MaterialDB::instance();
  const SandiaDecay::SandiaDecayDataBase * const db = DecayDataBaseServer::database();
  BOOST_REQUIRE( matdb && db );

  // A definition whose name is not in the database must still load - this is what keeps old
  //  files working if a material is removed from MaterialDataBase.txt
  const shared_ptr<const Material> lead = matdb->material( "Pb" );
  BOOST_REQUIRE( lead );

  auto renamed = make_shared<Material>( *lead );
  renamed->name = "Unobtainium";
  renamed->description = "Not in any database";
  BOOST_CHECK_THROW( matdb->material( renamed->name ), std::exception );

  const shared_ptr<const Material> from_xml = xml_round_trip( *renamed );
  BOOST_CHECK_NO_THROW( Material::equalEnough( *renamed, *from_xml ) );
  BOOST_CHECK_EQUAL( from_xml->name, "Unobtainium" );

  // Invalid definitions must throw, not produce garbage
  rapidxml::xml_document<char> doc;
  rapidxml::xml_node<char> * const root = doc.allocate_node( rapidxml::node_element, "Test" );
  doc.append_node( root );
  rapidxml::xml_node<char> * const node = lead->toXml( root );
  BOOST_REQUIRE( node );

  rapidxml::xml_node<char> * const element_node = XML_FIRST_NODE( node, "Element" );
  BOOST_REQUIRE( element_node );
  rapidxml::xml_attribute<char> * const symbol = XML_FIRST_ATTRIB( element_node, "Symbol" );
  BOOST_REQUIRE( symbol );
  symbol->value( "Xx", 2 );
  BOOST_CHECK_THROW( Material::fromXml( node, db ), std::exception );

  BOOST_CHECK_THROW( Material::fromXml( root, db ), std::exception );      //wrong node name
  BOOST_CHECK_THROW( Material::fromXml( nullptr, db ), std::exception );
}//BOOST_AUTO_TEST_CASE( MaterialFromXmlWithoutDatabaseEntry )


BOOST_AUTO_TEST_CASE( MaterialLookupHelpers )
{
  set_data_dir();

  const shared_ptr<const MaterialDB> matdb = MaterialDB::instance();
  const SandiaDecay::SandiaDecayDataBase * const db = DecayDataBaseServer::database();
  BOOST_REQUIRE( matdb && db );

  const shared_ptr<const Material> iron = matdb->material( "Fe" );
  BOOST_REQUIRE( iron );

  // materialFromNameOrFormula: database names (in any of the accepted spellings), then formulas,
  //  and null (never a throw) for anything else
  BOOST_CHECK( MaterialDB::materialFromNameOrFormula( "Fe", db ) == iron );
  BOOST_CHECK( MaterialDB::materialFromNameOrFormula( iron->name, db ) == iron );
  BOOST_CHECK( MaterialDB::materialFromNameOrFormula( "iron", db ) == iron );

  const shared_ptr<const Material> formula = MaterialDB::materialFromNameOrFormula( "C0.5H0.2Ni0.6", db );
  BOOST_REQUIRE( formula );
  BOOST_CHECK_CLOSE( formula->density / g_cm3, 1.3, 1.0E-3 );

  BOOST_CHECK( !MaterialDB::materialFromNameOrFormula( "definitely not a material", db ) );
  BOOST_CHECK( !MaterialDB::materialFromNameOrFormula( "", db ) );

  // materialFromDefinitionOrName: the databases own instance when the definition matches it,
  //  the definition when it differs, and the name when there is no definition
  rapidxml::xml_document<char> doc;
  rapidxml::xml_node<char> * const root = doc.allocate_node( rapidxml::node_element, "Test" );
  doc.append_node( root );

  rapidxml::xml_node<char> * const iron_node = iron->toXml( root );
  BOOST_CHECK( MaterialDB::materialFromDefinitionOrName( iron_node, iron->name, db ) == iron );
  BOOST_CHECK( MaterialDB::materialFromDefinitionOrName( iron_node, "", db ) == iron );

  auto modified = make_shared<Material>( *iron );
  modified->density = static_cast<float>( 7.5 * g_cm3 );
  rapidxml::xml_node<char> * const modified_node = modified->toXml( root );
  const shared_ptr<const Material> resolved = MaterialDB::materialFromDefinitionOrName( modified_node, iron->name, db );
  BOOST_REQUIRE( resolved );
  BOOST_CHECK( resolved != iron );
  BOOST_CHECK_NO_THROW( Material::equalEnough( *modified, *resolved ) );

  auto renamed = make_shared<Material>( *iron );
  renamed->name = "Unobtainium";
  rapidxml::xml_node<char> * const renamed_node = renamed->toXml( root );
  const shared_ptr<const Material> from_def = MaterialDB::materialFromDefinitionOrName( renamed_node, "Unobtainium", db );
  BOOST_REQUIRE( from_def );
  BOOST_CHECK_EQUAL( from_def->name, "Unobtainium" );

  BOOST_CHECK( MaterialDB::materialFromDefinitionOrName( nullptr, "Fe", db ) == iron );
  BOOST_CHECK( !MaterialDB::materialFromDefinitionOrName( nullptr, "Unobtainium", db ) );

  // An unparsable definition falls back to the name
  rapidxml::xml_node<char> * const broken_node = iron->toXml( root );
  rapidxml::xml_node<char> * const density_node = XML_FIRST_NODE( broken_node, "Density" );
  BOOST_REQUIRE( density_node );
  density_node->value( "not a number", 12 );
  BOOST_CHECK( MaterialDB::materialFromDefinitionOrName( broken_node, "Fe", db ) == iron );
  BOOST_CHECK( !MaterialDB::materialFromDefinitionOrName( broken_node, "Unobtainium", db ) );
}//BOOST_AUTO_TEST_CASE( MaterialLookupHelpers )


BOOST_AUTO_TEST_CASE( FormulaAmountsAndDensity )
{
  set_data_dir();

  const SandiaDecay::SandiaDecayDataBase * const db = DecayDataBaseServer::database();
  BOOST_REQUIRE( db );

  struct Good{ string formula; double density; string first_symbol; double first_fraction; };
  vector<Good> good_formulas = {
    { "H0.112 O0.88", 0.992, "H", 0.112/0.992 },
    { "Fe0.5, Cr0.3; Ni0.2 d=7.87", 7.87, "Fe", 0.5 },
    { "Fe1 d= 7.87 g/cm3", 7.87, "Fe", 1.0 },
    { "Fe1 d=7.87g/cm\xC2\xB3", 7.87, "Fe", 1.0 },
    { "fe70cr30 d=1.2e-3", 1.2e-3, "Fe", 0.7 },
    { "Co2", 2.0, "Co", 1.0 },
    { "cobalt2", 2.0, "Co", 1.0 },
    { "sm1co5 d=8.4", 8.4, "Sm", 1.0/6.0 },
    { "cu7zn3 d=8.5", 8.5, "Cu", 0.7 },
    { "CU7ZN3 d=8.5", 8.5, "Cu", 0.7 },
    { "pb6sn4 d=9", 9.0, "Pb", 0.6 },
    { "ni8cr2 d=8.4", 8.4, "Ni", 0.8 },
    { "CU0.7ZN0.3 d=8.5", 8.5, "Cu", 0.7 },
    { "cu70zn30 d=8.5;", 8.5, "Cu", 0.7 },
    { "cu1 d=8.96", 8.96, "Cu", 1.0 }
  };

  // Ways to write g/cm3 (or the same as it)
  for( const string unit : { "", ".", "g/cm3", "g/cm3.", "G/CM3", "g/cm^3", "g/cm**3", "g/cm\xC2\xB3", "g cm-3", "g cm^-3",
                             "g\xC2\xB7" "cm\xE2\x81\xBB\xC2\xB3", "g*cm-3", "(g/cm3)", "[g/cm3]", "gm/cc", "gm/cm3", "g/cc", "gm/ml",
                             "g/mL", "gram/cm3", "grams/cc", "grams per cubic centimeter", "g", "kg/L", "kg/dm3",
                             "gr/cm3", "gr/cc", "grs/cm3", "Gr cm-3", "gm", "gr",
                             "\xD0\xB3/\xD1\x81\xD0\xBC" "3", "\xD0\xB3\xD1\x80/\xD1\x81\xD0\xBC" "3",  //Russian
                             "\xD8\xAC\xD8\xB1\xD8\xA7\xD9\x85/\xD8\xB3\xD9\x85" "3" } )              //Arabic
  {
    good_formulas.push_back( { "Fe1 d=7.87" + unit, 7.87, "Fe", 1.0 } );
    good_formulas.push_back( { "Fe1 d=7.87 " + unit, 7.87, "Fe", 1.0 } );
  }

  for( const Good &good : good_formulas )
  {
    shared_ptr<const Material> mat;
    BOOST_CHECK_NO_THROW( mat = MaterialDB::materialFromChemicalFormula( good.formula, db ) );
    BOOST_CHECK_MESSAGE( mat && !mat->elements.empty(), "'" << good.formula << "' was refused" );
    if( !mat || mat->elements.empty() )
      continue;
    BOOST_CHECK_CLOSE( mat->density / g_cm3, good.density, 1.0E-3 );
    BOOST_CHECK_EQUAL( mat->elements[0].first->symbol, good.first_symbol );
    BOOST_CHECK_CLOSE( mat->elements[0].second, good.first_fraction, 1.0E-3 );
  }//for( const Good &good : good_formulas )

  const vector<string> bad_formulas = {
    "d=7.87 Fe1", "d=7.87", "Fe0.5 d=7.87 Cr0.5",                                  //density not last
    "CO2", "CO2 d=0.00198", "C O2", "co2", "CF4", "CS2", "NO2", "PO4", "H1CO3", "Ca1CO3 d=2.7",  //not Co, Cf, Cs, No, or Po
    "Fe0 d=7.87", "Fe0Cr0", "Fe1 d=-5", "Fe1 d=nan", "Fe1 d=inf", "Fe1 d=1e300",
    "Fe1 d=7,87", "Fe1 d=7,87 g/cm3", "Fe1 d=7 870", "Fe1 d=", "Fe1 d=heavy", "Fe1 d=7.87 g/cm3 Cr1",
    "Fe1 d=7870 kg/m3", "Fe1 d=7870 g/l", "Fe1 d=7870 gm/l", "Fe1 d=7870 mg/cm3", "Fe1 d=7.87 g/cm2",
    "Fe1 d=7870000 \xC2\xB5g/cm3", "Fe1 d=7870 \xD0\xBC\xD0\xB3/\xD1\x81\xD0\xBC" "3",
    "Fe1 d=7870 mgr/cm3", "Fe1 d=7870 gr/l", "Fe1 d=7870 kgr/m3", "Fe1 d=7870 mg", "Fe1 d=7.87 /cm3",
    "Fe1 d=7870 \xD9\x85\xD9\x84\xD8\xAC\xD8\xB1\xD8\xA7\xD9\x85/\xD8\xB3\xD9\x85" "3",   //milligram, in Arabic
    "Fe0,5Cr0,5 d=7", "Fe0 5", "Fe1.2.3"
  };
  for( const string &formula : bad_formulas )
  {
    BOOST_CHECK_THROW( MaterialDB::materialFromChemicalFormula( formula, db ), std::exception );
    BOOST_CHECK_MESSAGE( !MaterialDB::materialFromNameOrFormula( formula, db ), formula << " was accepted" );
  }

  // The reason needs to be in the exception
  BOOST_CHECK_EXCEPTION( MaterialDB::materialFromChemicalFormula( "Xx1", db ), std::runtime_error,
    []( const std::runtime_error &e ){ return SpecUtils::contains( e.what(), "Xx is not an element" ); } );
}//BOOST_AUTO_TEST_CASE( FormulaAmountsAndDensity )


// A nuclide needs quotes in a formula; without them "U235" used to be uranium with a density of 235 g/cm3.
BOOST_AUTO_TEST_CASE( FormulaNuclideWithoutQuotes )
{
  set_data_dir();

  const SandiaDecay::SandiaDecayDataBase * const db = DecayDataBaseServer::database();
  BOOST_REQUIRE( db );

  for( const string text : { "U235", "u235", "U-235", "U 235", "Co60", "Cs137", "Pu239", "Fe56", "Na22", "U235O2", "Na22I127" } )
  {
    const shared_ptr<const Material> mat = MaterialDB::materialFromNameOrFormula( text, db );
    BOOST_CHECK_MESSAGE( !mat, "'" << text << "' was read as " << (mat ? mat->chemicalFormula() : string())
                               << ", with a density of " << (mat ? (mat->density / g_cm3) : 0.0) << " g/cm3" );
  }

  // Densities, fractions, percentages, and nuclides with an amount
  for( const pair<string,double> &good : vector<pair<string,double>>{ { "U18.95", 18.95 }, { "U19", 19.0 }, { "Co8.9", 8.9 },
          { "'U235'18.95", 18.95 }, { "'U235'0.93'U238'0.07 d=18.95", 18.95 }, { "Fe56Cr44 d=7.7", 7.7 },
          { "U100 d=19", 19.0 }, { "U238O32 d=10.96", 10.96 }, { "H1", 1.0 } } )
  {
    const shared_ptr<const Material> mat = MaterialDB::materialFromNameOrFormula( good.first, db );
    BOOST_REQUIRE_MESSAGE( mat, "'" << good.first << "' was refused" );
    BOOST_CHECK_CLOSE( mat->density / g_cm3, good.second, 1.0E-3 );
  }

  BOOST_CHECK_EXCEPTION( MaterialDB::materialFromChemicalFormula( "u-235", db ), std::runtime_error,
    []( const std::runtime_error &e ){ return SpecUtils::contains( e.what(), "'U235'" ); } );
}//BOOST_AUTO_TEST_CASE( FormulaNuclideWithoutQuotes )


// What is between a nuclide and the next number used to be dropped; e.g., "'U235'Fe0.5" was pure U235.
BOOST_AUTO_TEST_CASE( FormulaNuclideWithoutAmount )
{
  set_data_dir();

  const SandiaDecay::SandiaDecayDataBase * const db = DecayDataBaseServer::database();
  BOOST_REQUIRE( db );

  for( const string text : { "'U235'Fe0.5", "'U235'Fe0.5 d=10", "\"U235\"Fe0.5", "'U235' Fe0.5", "Cr0.2'U235'Fe0.5",
                             "'U235'0.1'U238'Fe0.5" } )
  {
    const shared_ptr<const Material> mat = MaterialDB::materialFromNameOrFormula( text, db );
    BOOST_CHECK_MESSAGE( !mat, "'" << text << "' was read as " << (mat ? mat->chemicalFormula() : string()) );
  }

  for( const string text : { "'U235'0.1Fe0.5", "'U235' 0.1 Fe0.5", "\"U235\"0.1Fe0.5", "Fe0.5'U235'0.1" } )
  {
    const shared_ptr<const Material> mat = MaterialDB::materialFromNameOrFormula( text, db );
    BOOST_REQUIRE_MESSAGE( mat, "'" << text << "' was refused" );
    BOOST_REQUIRE( (mat->elements.size() == 1) && (mat->nuclides.size() == 1) );
    BOOST_CHECK_CLOSE( mat->elements[0].second, 0.5/0.6, 1.0E-3 );
    BOOST_CHECK_CLOSE( mat->nuclides[0].second, 0.1/0.6, 1.0E-3 );
    BOOST_CHECK_CLOSE( mat->density / g_cm3, 0.6, 1.0E-3 );
  }
}//BOOST_AUTO_TEST_CASE( FormulaNuclideWithoutAmount )


BOOST_AUTO_TEST_CASE( DatabaseMaterialsReadBack )
{
  set_data_dir();

  const shared_ptr<const MaterialDB> matdb = MaterialDB::instance();
  const SandiaDecay::SandiaDecayDataBase * const db = DecayDataBaseServer::database();
  BOOST_REQUIRE( matdb && db );

  for( const shared_ptr<const Material> &mat : matdb->materials() )
  {
    // A name picked from the list must give that material, e.g., not "Bone" for "bone"
    BOOST_CHECK_MESSAGE( matdb->material( mat->name ) == mat, "Wrong material for '" << mat->name << "'" );

    if( mat->elements.empty() && mat->nuclides.empty() )
      continue;  //void

    // The formula we write must be one we can read
    const string formula = mat->chemicalFormula();
    shared_ptr<const Material> from_formula;
    BOOST_CHECK_NO_THROW( from_formula = MaterialDB::materialFromChemicalFormula( formula, db ) );
    BOOST_REQUIRE_MESSAGE( from_formula, mat->name << ": " << formula );

    double sum_frac = 0.0;
    for( const Material::ElementFractionPair &el : mat->elements )
      sum_frac += el.second;
    for( const Material::NuclideFractionPair &nuc : mat->nuclides )
      sum_frac += nuc.second;

    BOOST_CHECK_CLOSE( from_formula->density, sum_frac * mat->density, 1.0E-3 );
    for( const Material::ElementFractionPair &el : mat->elements )
      BOOST_CHECK_CLOSE( from_formula->massFractionOfElementInMaterial( el.first ),
                         mat->massFractionOfElementInMaterial( el.first ) / sum_frac, 1.0E-3 );
  }//for( loop over materials )

  BOOST_CHECK_CLOSE( matdb->material( "Bone" )->density / g_cm3, 1.45, 1.0E-3 );
  BOOST_CHECK_CLOSE( matdb->material( "bone" )->density / g_cm3, 1.85, 1.0E-3 );
  BOOST_CHECK_EQUAL( matdb->material( "Brass" )->elements.size(), 2 );
  BOOST_CHECK_EQUAL( matdb->material( "brass" )->elements.size(), 3 );
}//BOOST_AUTO_TEST_CASE( DatabaseMaterialsReadBack )


BOOST_AUTO_TEST_CASE( MaterialFiles )
{
  set_data_dir();

  const string path = SpecUtils::temp_file_name( "test_MaterialDB", SpecUtils::temp_dir() );
  auto names_in = [&path]( const string &contents ) -> vector<string> {
    {
#ifdef _WIN32
      ofstream file( SpecUtils::convert_from_utf8_to_utf16( path ).c_str(), ios::out | ios::binary | ios::trunc );
#else
      ofstream file( path.c_str(), ios::out | ios::binary | ios::trunc );
#endif
      file << contents;
      BOOST_REQUIRE( file.good() );
    }
    return MaterialDB::namesInFile( path );
  };//names_in

  const string steel = "MySteel\nMy steel\n2 0 7.9\nFe\n70\nCr\n30\n";
  const string lead = "MyLead\nMy lead\n1 0 11.3\nPb\n100\n";

  const vector<pair<string,size_t>> good_files = {
    { steel + "!\n" + lead, 2 },
    { "\xEF\xBB\xBF! my materials\r\n" + steel, 1 },     //as Windows Notepad may save it
    { steel + "!Notes\nSome text\nMore\n", 1 },
    { steel + "!\n!\t\tNotes\nSome text\nMore\n", 1 },
    { steel + "!Notes: the below is from ASTM\n" + lead, 2 },   //a comment, and not the notes at the end
    { steel + "!\n" + steel, 2 },
    { "Wood\nSome wood\n3 0 0.54 !g/cm3\nH\n6 % (approx)\nC\n47!carbon\nO\n44%\n", 1 },
    { "Vacuum\nNothing\n0 0 0\n!\n" + lead, 2 }
  };
  for( const pair<string,size_t> &file : good_files )
  {
    vector<string> names;
    BOOST_CHECK_NO_THROW( names = names_in( file.first ) );
    BOOST_CHECK_MESSAGE( names.size() == file.second, "Got " << names.size() << " materials from:\n" << file.first );
  }

  // The contents of a file, and what must be in the error message
  const vector<pair<string,string>> bad_files = {
    { "MySteel\nMy steel\n2 0 7.9\nFe\n0.70\nCr\n0.30\n", "'MySteel' add up to 1," },     //fractions, not percent
    { "MySteel\nMy steel\n2 0 7.9\nFe\n7\nCr\n30\n", "'MySteel' add up to 37," },
    { "MySteel\nMy steel\n2 0 -7.9\nFe\n70\nCr\n30\n", "-7.9" },
    { "MySteel\nMy steel\n2 0 7,9\nFe\n70\nCr\n30\n", "7,9" },
    { "MySteel\nMy steel\n2 0 7.9\nFe\n70,5\nCr\n29,5\n", "70,5" },
    { "MySteel\nMy steel\n2 0 7.9\nFe\n130\nCr\n-30\n", "-30" },
    { steel + "!\nMySteel\nMy steel\n2 0 7.8\nFe\n70\nCr\n30\n", "'MySteel'" }           //same name, other density
  };
  for( const pair<string,string> &file : bad_files )
  {
    BOOST_CHECK_EXCEPTION( names_in( file.first ), std::exception,
      [&file]( const std::exception &e ){ return SpecUtils::contains( e.what(), file.second.c_str() ); } );
  }

  SpecUtils::remove_file( path );

  // The same check of the mass fractions is done for a material in a saved state
  const SandiaDecay::SandiaDecayDataBase * const db = DecayDataBaseServer::database();
  for( const float fraction : { 0.95f, 0.01f, 2.0f } )
  {
    Material mat( *MaterialDB::instance()->material( "Fe" ) );
    mat.elements[0].second = fraction;

    rapidxml::xml_document<char> doc;
    rapidxml::xml_node<char> * const root = doc.allocate_node( rapidxml::node_element, "Test" );
    doc.append_node( root );
    const rapidxml::xml_node<char> * const node = mat.toXml( root );
    if( fraction == 0.95f )
      BOOST_CHECK_NO_THROW( Material::fromXml( node, db ) );
    else
      BOOST_CHECK_THROW( Material::fromXml( node, db ), std::exception );
  }//for( loop over fractions )
}//BOOST_AUTO_TEST_CASE( MaterialFiles )


// Typos in the shipped densities: "silicon_dioxide" used to be 22.32 g/cm3.
BOOST_AUTO_TEST_CASE( ShippedDensities )
{
  set_data_dir();

  const shared_ptr<const MaterialDB> matdb = MaterialDB::instance();
  BOOST_REQUIRE( matdb );

  const shared_ptr<const Material> silica = matdb->material( "silicon_dioxide" );
  BOOST_REQUIRE( silica );
  BOOST_CHECK_CLOSE( silica->density / g_cm3, 2.32, 1.0E-3 );

  map<const SandiaDecay::Element *,double> element_densities;
  for( const shared_ptr<const Material> &mat : matdb->materials() )
  {
    if( (mat->elements.size() == 1) && mat->nuclides.empty() )
      element_densities[mat->elements[0].first] = mat->density / g_cm3;
  }
  BOOST_REQUIRE( element_densities.size() > 80 );

  // The largest correct ratio is 4.9, for lithium fluoride.
  for( const shared_ptr<const Material> &mat : matdb->materials() )
  {
    double max_density = 0.0;
    for( const Material::ElementFractionPair &el : mat->elements )
      max_density = std::max( max_density, element_densities[el.first] );

    if( max_density > 0.5 ) //i.e., not only made of gases
      BOOST_CHECK_MESSAGE( mat->density / g_cm3 < 6.0*max_density,
                          mat->name << " has a density of " << (mat->density / g_cm3)
                          << " g/cm3, while its densest element is only " << max_density );
  }
}//BOOST_AUTO_TEST_CASE( ShippedDensities )


// "Uranium trioxide" used to have the composition of U3O8 (which can still be found by its formula).
BOOST_AUTO_TEST_CASE( UraniumOxides )
{
  set_data_dir();

  const shared_ptr<const MaterialDB> matdb = MaterialDB::instance();
  BOOST_REQUIRE( matdb );

  const double uranium = 238.029, oxygen = 15.999;

  const auto check = [&]( const string &name, const string &full_name, const int num_u, const int num_o ){
    const shared_ptr<const Material> mat = matdb->material( name );
    BOOST_REQUIRE_MESSAGE( mat, name );
    BOOST_CHECK_EQUAL( mat->name, full_name );
    BOOST_CHECK_CLOSE( mat->density / g_cm3, 3.0, 1.0E-3 );
    BOOST_REQUIRE_EQUAL( mat->elements.size(), 2u );
    for( const Material::ElementFractionPair &el : mat->elements )
    {
      const double mass = (el.first->symbol == "U") ? num_u*uranium : num_o*oxygen;
      BOOST_CHECK_MESSAGE( fabs( el.second - mass/(num_u*uranium + num_o*oxygen) ) < 0.001,
                          name << " is " << (100.0*el.second) << "% " << el.first->symbol );
    }
  };//check

  for( const char * const name : { "U3O8", "Triuranium octoxide", "Triuranium octoxide (U3O8)" } )
    check( name, "Triuranium octoxide (U3O8)", 3, 8 );
  for( const char * const name : { "UO3", "Uranium trioxide" } )
    check( name, "Uranium trioxide", 1, 3 );
  check( "UO2", "UO2 Uranium Dioxide", 1, 2 );
}//BOOST_AUTO_TEST_CASE( UraniumOxides )
