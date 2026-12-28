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

// Must be defined before Windows.h (or any header that includes it) is included.
#ifdef _WIN32
  #define WIN32_LEAN_AND_MEAN
  #include <winsock2.h>
  #include <windows.h>
#endif

#include "InterSpec_config.h"

#include <cmath>
#include <string>
#include <cstdio>
#include <fstream>
#include <utility>
#include <iostream>
#include <algorithm>
#include <stdexcept>

#include <Wt/WText.h>
#include <Wt/WLocale.h>
#include <Wt/WComboBox.h>
#include <Wt/WLineEdit.h>
#include <Wt/WApplication.h>
#include <Wt/WContainerWidget.h>
#include <Wt/Test/WTestEnvironment.h>

#include "SpecUtils/SpecFile.h"
#include "SpecUtils/Filesystem.h"
#include "SpecUtils/StringAlgo.h"
#include "SpecUtils/RapidXmlUtils.hpp"
#include "SpecUtils/EnergyCalibration.h"

#include "SandiaDecay/SandiaDecay.h"

#include "InterSpec/InterSpec.h"
#include "InterSpec/MaterialDB.h"
#include "InterSpec/XmlUtils.hpp"
#include "InterSpec/PhysicalUnits.h"
#include "InterSpec/PhysicalUnitsLocalized.h"
#include "InterSpec/ShieldingSelect.h"
#include "InterSpec/UserPreferences.h"
#include "InterSpec/UndoRedoManager.h"
#include "InterSpec/SimpleActivityCalc.h"
#include "InterSpec/NativeFloatSpinBox.h"
#include "InterSpec/DetectorEfficiency.h"
#include "InterSpec/DecayDataBaseServer.h"
#include "InterSpec/GammaInteractionCalc.h"
#include "InterSpec/ShieldingSourceFitCalc.h"
#include "InterSpec/DetectorPeakResponse.h"
#include "InterSpec/NuclideAgeSensitivity.h"
#include "InterSpec/InterSpecApp.h"
#include "InterSpec/PeakModel.h"
#include "InterSpec/SpecMeas.h"
#include "InterSpec/PeakDef.h"

//#define BOOST_TEST_DYN_LINK
#define BOOST_TEST_MODULE GammaInteractionCalc_suite
//#include <boost/test/unit_test.hpp>
#include <boost/test/included/unit_test.hpp>

using namespace std;
using namespace boost::unit_test;
using namespace GammaInteractionCalc;


std::string g_test_file_dir;

// We need to set the static data directory, so the code knows where
//  like sandia.decay.xml is located.
void set_data_dir()
{
  // We only need to initialize things once
  static bool s_have_set = false;
  if( s_have_set )
    return;
  
  s_have_set = true;
  
  int argc = boost::unit_test::framework::master_test_suite().argc;
  char **argv = boost::unit_test::framework::master_test_suite().argv;
  
  string datadir;
  
  for( int i = 1; i < argc; ++i )
  {
    cout << "Arg " << i << ": '" << argv[i] << "'" << endl;
    const string arg = argv[i];
    if( SpecUtils::istarts_with( arg, "--datadir=" ) )
      datadir = arg.substr( 10 );
    
    if( SpecUtils::istarts_with( arg, "--testfiledir=" ) )
      g_test_file_dir = arg.substr( 14 );
  }//for( int arg = 1; arg < argc; ++ arg )
  
  SpecUtils::ireplace_all( datadir, "%20", " " );
  SpecUtils::ireplace_all( g_test_file_dir, "%20", " " );
  
  // Search around a little for the data directory, if it wasnt specified
  if( datadir.empty() )
  {
    for( const auto &d : { "data", "../data", "../../data", "../../../data", "/Users/wcjohns/rad_ana/InterSpec/data" } )
    {
      if( SpecUtils::is_file( SpecUtils::append_path(d, "sandia.decay.xml") ) )
      {
        datadir = d;
        break;
      }
    }//for( loop over candidate dirs )
  }//if( datadir.empty() )
  
  const string required_data_file = "findCharacteristics/202204_example_problem_1.n42";
  if( g_test_file_dir.empty() )
  {
    for( const auto &d : { "test_data", "../test_data", "../../test_data", "/Users/wcjohns/rad_ana/InterSpec/target/testing/test_data" } )
    {
      if( SpecUtils::is_file( SpecUtils::append_path(d, required_data_file) ) )
      {
        g_test_file_dir = d;
        break;
      }
    }//for( loop over candidate dirs )
  }
  
  const string sandia_deacay_file = SpecUtils::append_path(datadir, "sandia.decay.xml");
  BOOST_REQUIRE_MESSAGE( SpecUtils::is_file( sandia_deacay_file ), "sandia.decay.xml not at '" << sandia_deacay_file << "'" );
  
  BOOST_REQUIRE_NO_THROW( InterSpec::setStaticDataDirectory( datadir ) );
  
  // Make sure we can actually init the decay database
  const SandiaDecay::SandiaDecayDataBase * const db = DecayDataBaseServer::database();
  BOOST_REQUIRE_MESSAGE( db, "Error initing SandiaDecayDataBase" );
  BOOST_REQUIRE_MESSAGE( db->nuclide("U238"), "SandiaDecayDataBase empty?" );
  
  const string required_data_path = SpecUtils::append_path(g_test_file_dir, required_data_file);
  BOOST_REQUIRE_MESSAGE( SpecUtils::is_file( required_data_path ), "'" << required_data_file << "' not at '" << required_data_path << "'" );

  BOOST_REQUIRE_NO_THROW( MaterialDB::initialize() );
  BOOST_REQUIRE( MaterialDB::initialized() );
}//void set_data_dir()



BOOST_AUTO_TEST_CASE( SimpleActivityCalcState_XML_Serialization )
{
  set_data_dir();
  
  const SandiaDecay::SandiaDecayDataBase *db = DecayDataBaseServer::database();
  
  // Test basic XML serialization and deserialization
  {
    // Create a test state with various data
    SimpleActivityCalcState original_state;
    original_state.peakEnergy = 661.657; // Cs-137 peak
    original_state.nuclideName = "Cs137";
    original_state.nuclideAgeStr = "30 y";
    original_state.distanceStr = "1 m";
    original_state.geometryType = SimpleActivityGeometryType::Point;
    
    // Set up a valid shielding using optional
    original_state.shielding = ShieldingSourceFitCalc::ShieldingInfo();
    original_state.shielding->m_geometry = GammaInteractionCalc::GeometryType::Spherical;
    original_state.shielding->m_isGenericMaterial = false;
    original_state.shielding->m_forFitting = false;
    original_state.shielding->m_dimensions[0] = 2.0; // radius in cm 
    original_state.shielding->m_dimensions[1] = 0.0;
    original_state.shielding->m_dimensions[2] = 0.0;
    original_state.shielding->m_fitDimensions[0] = false;
    original_state.shielding->m_fitDimensions[1] = false;
    original_state.shielding->m_fitDimensions[2] = false;
    
    // Create XML document and serialize
    rapidxml::xml_document<char> doc;
    rapidxml::xml_node<char> *root = doc.allocate_node( rapidxml::node_element, "root" );
    doc.append_node( root );
    
    BOOST_REQUIRE_NO_THROW( original_state.serialize( root ) );
    
    // Check that the XML contains expected nodes
    rapidxml::xml_node<char> *state_node = XML_FIRST_NODE( root, "SimpleActivityCalcState" );
    BOOST_REQUIRE_MESSAGE( state_node, "SimpleActivityCalcState node not created" );
    
    // Check version attribute
    rapidxml::xml_attribute<char> *version_attr = state_node->first_attribute( "version", 7 );
    BOOST_REQUIRE_MESSAGE( version_attr, "Version attribute not found" );
    BOOST_CHECK_EQUAL( std::string(version_attr->value()), "0" );
    
    // Check individual field nodes exist
    BOOST_CHECK_MESSAGE( XML_FIRST_NODE( state_node, "PeakEnergy" ), "PeakEnergy node missing" );
    BOOST_CHECK_MESSAGE( XML_FIRST_NODE( state_node, "NuclideName" ), "NuclideName node missing" );
    BOOST_CHECK_MESSAGE( XML_FIRST_NODE( state_node, "NuclideAgeStr" ), "NuclideAgeStr node missing" );
    BOOST_CHECK_MESSAGE( XML_FIRST_NODE( state_node, "DistanceStr" ), "DistanceStr node missing" );
    BOOST_CHECK_MESSAGE( XML_FIRST_NODE( state_node, "GeometryType" ), "GeometryType node missing" );
    BOOST_CHECK_MESSAGE( XML_FIRST_NODE( state_node, "Shielding" ), "Shielding node missing" );
    
    // Test deserialization
    SimpleActivityCalcState deserialized_state;
    BOOST_REQUIRE_NO_THROW( deserialized_state.deSerialize( state_node ) );
    
    // Verify all fields were restored correctly
    BOOST_CHECK_CLOSE( deserialized_state.peakEnergy, original_state.peakEnergy, 1e-6 );
    BOOST_CHECK_EQUAL( deserialized_state.nuclideName, original_state.nuclideName );
    BOOST_CHECK_EQUAL( deserialized_state.nuclideAgeStr, original_state.nuclideAgeStr );
    BOOST_CHECK_EQUAL( deserialized_state.distanceStr, original_state.distanceStr );
    BOOST_CHECK( deserialized_state.geometryType == original_state.geometryType );
    
    // Verify shielding data  
    BOOST_CHECK( deserialized_state.shielding.has_value() );
    BOOST_CHECK( original_state.shielding.has_value() );
    BOOST_REQUIRE_NO_THROW( ShieldingSourceFitCalc::ShieldingInfo::equalEnough( *deserialized_state.shielding, *original_state.shielding ) );
  }
}//BOOST_AUTO_TEST_CASE( SimpleActivityCalcState_XML_Serialization )


BOOST_AUTO_TEST_CASE( SimpleActivityCalcState_XML_GeometryTypes )
{
  set_data_dir();
  
  const SandiaDecay::SandiaDecayDataBase *db = DecayDataBaseServer::database();
  
  // Test serialization/deserialization of all geometry types
  const std::vector<SimpleActivityGeometryType> geometry_types = {
    SimpleActivityGeometryType::Point,
    SimpleActivityGeometryType::Plane,
    SimpleActivityGeometryType::SelfAttenuating,
    SimpleActivityGeometryType::TraceSrc
  };
  
  for( const auto geom_type : geometry_types )
  {
    SimpleActivityCalcState original_state;
    original_state.peakEnergy = 1332.5; // Co-60 peak
    original_state.nuclideName = "Co60";
    original_state.nuclideAgeStr = "5.27 y";
    original_state.distanceStr = "50 cm";
    original_state.geometryType = geom_type;
    
    // Set up shielding using optional
    original_state.shielding = ShieldingSourceFitCalc::ShieldingInfo();
    original_state.shielding->m_geometry = GammaInteractionCalc::GeometryType::NumGeometryType;
    original_state.shielding->m_isGenericMaterial = true;
    original_state.shielding->m_fitDimensions[0] = false;
    original_state.shielding->m_fitDimensions[1] = false;
    original_state.shielding->m_fitDimensions[2] = false;
    original_state.shielding->m_forFitting = false;
    original_state.shielding->m_dimensions[0] = 82; //atomic number
    original_state.shielding->m_dimensions[1] = 10 * PhysicalUnits::g_per_cm2; //areal density
    
    // Serialize
    rapidxml::xml_document<char> doc;
    rapidxml::xml_node<char> *root = doc.allocate_node( rapidxml::node_element, "root" );
    doc.append_node( root );
    
    BOOST_REQUIRE_NO_THROW( original_state.serialize( root ) );
    
    // Deserialize
    rapidxml::xml_node<char> *state_node = XML_FIRST_NODE( root, "SimpleActivityCalcState" );
    SimpleActivityCalcState deserialized_state;
    BOOST_REQUIRE_NO_THROW( deserialized_state.deSerialize( state_node ) );
    
    // Verify geometry type is preserved
    BOOST_CHECK_MESSAGE( deserialized_state.geometryType == geom_type, 
                        "Geometry type mismatch for type " << static_cast<int>(geom_type) );
    BOOST_CHECK_MESSAGE( deserialized_state == original_state,
                        "SimpleActivityCalcState didnt make it around" );
  }
}//BOOST_AUTO_TEST_CASE( SimpleActivityCalcState_XML_GeometryTypes )


BOOST_AUTO_TEST_CASE( SimpleActivityCalcState_XML_ErrorHandling )
{
  set_data_dir();
  
  // Test error handling for invalid XML
  {
    // Test with nullptr node
    SimpleActivityCalcState state;
    BOOST_CHECK_THROW( state.deSerialize( nullptr ), std::exception );
  }
  
  // Test with wrong node name
  {
    rapidxml::xml_document<char> doc;
    rapidxml::xml_node<char> *wrong_node = doc.allocate_node( rapidxml::node_element, "WrongNodeName" );
    doc.append_node( wrong_node );
    
    SimpleActivityCalcState state;
    BOOST_CHECK_THROW( state.deSerialize( wrong_node ), std::exception );
  }
  
  // Test with invalid geometry type value
  {
    rapidxml::xml_document<char> doc;
    rapidxml::xml_node<char> *root = doc.allocate_node( rapidxml::node_element, "SimpleActivityCalcState" );
    doc.append_node( root );
    
    // Add version attribute
    rapidxml::xml_attribute<char> *version_attr = doc.allocate_attribute( "version", "0" );
    root->append_attribute( version_attr );
    
    // Add required fields
    rapidxml::xml_node<char> *energy_node = doc.allocate_node( rapidxml::node_element, "PeakEnergy", "661.657" );
    root->append_node( energy_node );
    
    // Add invalid geometry type
    rapidxml::xml_node<char> *geom_node = doc.allocate_node( rapidxml::node_element, "GeometryType", "999" );
    root->append_node( geom_node );
    
    SimpleActivityCalcState state;
    BOOST_CHECK_THROW( state.deSerialize( root ), std::exception );
  }
}//BOOST_AUTO_TEST_CASE( SimpleActivityCalcState_XML_ErrorHandling )


BOOST_AUTO_TEST_CASE( SimpleActivityCalcState_XML_RoundTrip )
{
  set_data_dir();
  
  const SandiaDecay::SandiaDecayDataBase *db = DecayDataBaseServer::database();
  
  // Test round-trip serialization with complex data
  SimpleActivityCalcState original_state;
  original_state.peakEnergy = 1173.228; // Co-60 first peak
  original_state.nuclideName = "Co60";
  original_state.nuclideAgeStr = "2.5 years";
  original_state.distanceStr = "75 cm";
  original_state.geometryType = SimpleActivityGeometryType::SelfAttenuating;
  
  // Set up complex physical shielding using optional
  original_state.shielding = ShieldingSourceFitCalc::ShieldingInfo();
  original_state.shielding->m_geometry = GammaInteractionCalc::GeometryType::Spherical;
  original_state.shielding->m_isGenericMaterial = false;
  original_state.shielding->m_forFitting = true;
  original_state.shielding->m_dimensions[0] = 1.5; // radius in cm
  original_state.shielding->m_dimensions[1] = 0.0; // length in cm
  original_state.shielding->m_dimensions[2] = 0.0; // unused
  original_state.shielding->m_fitDimensions[0] = true;
  original_state.shielding->m_fitDimensions[1] = false;
  original_state.shielding->m_fitDimensions[2] = false;
  
  // First serialization
  rapidxml::xml_document<char> doc1;
  rapidxml::xml_node<char> *root1 = doc1.allocate_node( rapidxml::node_element, "root" );
  doc1.append_node( root1 );
  
  BOOST_REQUIRE_NO_THROW( original_state.serialize( root1 ) );
  
  
  // First deserialization
  rapidxml::xml_node<char> *state_node1 = XML_FIRST_NODE( root1, "SimpleActivityCalcState" );
  SimpleActivityCalcState intermediate_state;
  BOOST_REQUIRE_NO_THROW( intermediate_state.deSerialize( state_node1 ) );
  
  BOOST_CHECK( intermediate_state == original_state );
  
  // Second serialization
  rapidxml::xml_document<char> doc2;
  rapidxml::xml_node<char> *root2 = doc2.allocate_node( rapidxml::node_element, "root" );
  doc2.append_node( root2 );
  
  BOOST_REQUIRE_NO_THROW( intermediate_state.serialize( root2 ) );
  
  // Second deserialization
  rapidxml::xml_node<char> *state_node2 = XML_FIRST_NODE( root2, "SimpleActivityCalcState" );
  SimpleActivityCalcState final_state;
  BOOST_REQUIRE_NO_THROW( final_state.deSerialize( state_node2 ) );
  
  // Verify all data survived round-trip exactly
  BOOST_CHECK_CLOSE( final_state.peakEnergy, original_state.peakEnergy, 1e-10 );
  BOOST_CHECK_EQUAL( final_state.nuclideName, original_state.nuclideName );
  BOOST_CHECK_EQUAL( final_state.nuclideAgeStr, original_state.nuclideAgeStr );
  BOOST_CHECK_EQUAL( final_state.distanceStr, original_state.distanceStr );
  BOOST_CHECK( final_state.geometryType == original_state.geometryType );
  
  // Verify complex shielding data
  BOOST_CHECK( final_state.shielding.has_value() );
  BOOST_CHECK( original_state.shielding.has_value() );
  BOOST_REQUIRE_NO_THROW( ShieldingSourceFitCalc::ShieldingInfo::equalEnough( *final_state.shielding, *original_state.shielding ) );
}//BOOST_AUTO_TEST_CASE( SimpleActivityCalcState_XML_RoundTrip )


BOOST_AUTO_TEST_CASE( SimpleActivityCalcState_XML_EmptyFields )
{
  set_data_dir();
  
  const SandiaDecay::SandiaDecayDataBase *db = DecayDataBaseServer::database();
  
  // Test serialization/deserialization with empty string fields
  SimpleActivityCalcState original_state;
  original_state.peakEnergy = 511.0; // Annihilation peak
  original_state.nuclideName = ""; // Empty nuclide name
  original_state.nuclideAgeStr = ""; // Empty age
  original_state.distanceStr = ""; // Empty distance
  original_state.geometryType = SimpleActivityGeometryType::Plane;
  
  // No shielding for this test (leave as empty optional)
  // original_state.shielding is already default-constructed as empty optional
  
  // Serialize
  rapidxml::xml_document<char> doc;
  rapidxml::xml_node<char> *root = doc.allocate_node( rapidxml::node_element, "root" );
  doc.append_node( root );
  
  BOOST_REQUIRE_NO_THROW( original_state.serialize( root ) );
  
  // Deserialize
  rapidxml::xml_node<char> *state_node = XML_FIRST_NODE( root, "SimpleActivityCalcState" );
  SimpleActivityCalcState deserialized_state;
  BOOST_REQUIRE_NO_THROW( deserialized_state.deSerialize( state_node ) );
  
  // Verify empty fields are preserved
  BOOST_CHECK_CLOSE( deserialized_state.peakEnergy, original_state.peakEnergy, 1e-6 );
  BOOST_CHECK_EQUAL( deserialized_state.nuclideName, original_state.nuclideName );
  BOOST_CHECK_EQUAL( deserialized_state.nuclideAgeStr, original_state.nuclideAgeStr );
  BOOST_CHECK_EQUAL( deserialized_state.distanceStr, original_state.distanceStr );
  BOOST_CHECK( deserialized_state.geometryType == original_state.geometryType );
  
  // Verify shielding is empty in both states
  BOOST_CHECK( !deserialized_state.shielding.has_value() );
  BOOST_CHECK( !original_state.shielding.has_value() );
}//BOOST_AUTO_TEST_CASE( SimpleActivityCalcState_XML_EmptyFields )


BOOST_AUTO_TEST_CASE( SimpleActivityCalcState_EqualEnough )
{
  set_data_dir();
  
  // Test that equalEnough throws exceptions with meaningful messages
  SimpleActivityCalcState state1, state2;
  
  // Test identical states (should not throw)
  BOOST_REQUIRE_NO_THROW( SimpleActivityCalcState::equalEnough( state1, state2 ) );
  
  // Test different peak energies
  state2.peakEnergy = 123.456;
  BOOST_CHECK_THROW( SimpleActivityCalcState::equalEnough( state1, state2 ), std::runtime_error );
  
  // Test different nuclide names
  state2.peakEnergy = state1.peakEnergy; // Reset
  state2.nuclideName = "Cs137";
  BOOST_CHECK_THROW( SimpleActivityCalcState::equalEnough( state1, state2 ), std::runtime_error );
  
  // Test different geometry types
  state2.nuclideName = state1.nuclideName; // Reset
  state2.geometryType = SimpleActivityGeometryType::Plane;
  BOOST_CHECK_THROW( SimpleActivityCalcState::equalEnough( state1, state2 ), std::runtime_error );
  
  // Test different shielding presence
  state2.geometryType = state1.geometryType; // Reset
  state2.shielding = ShieldingSourceFitCalc::ShieldingInfo();
  BOOST_CHECK_THROW( SimpleActivityCalcState::equalEnough( state1, state2 ), std::runtime_error );
}//BOOST_AUTO_TEST_CASE( SimpleActivityCalcState_EqualEnough )


BOOST_AUTO_TEST_CASE( SimpleActivityCalcState_URL_BasicEncoding )
{
  set_data_dir();
  
  // Test basic URL encoding without shielding
  {
    SimpleActivityCalcState state;
    state.peakEnergy = 661.657;
    state.nuclideName = "Cs137";
    state.nuclideAgeStr = "30 y";
    state.distanceStr = "1 m";
    state.geometryType = SimpleActivityGeometryType::Point;
    
    const std::string url = state.encodeToUrl();
    
    BOOST_CHECK( !url.empty() );
    BOOST_CHECK( url.find("V=1") != std::string::npos );
    BOOST_CHECK( url.find("E=661.6") != std::string::npos );
    BOOST_CHECK( url.find("N=Cs137") != std::string::npos );
    BOOST_CHECK( url.find("AGE=30 y") != std::string::npos );
    BOOST_CHECK( url.find("DIST=1 m") != std::string::npos );
    BOOST_CHECK( url.find("GEOM=Point") != std::string::npos );
  }
}//BOOST_AUTO_TEST_CASE( SimpleActivityCalcState_URL_BasicEncoding )


BOOST_AUTO_TEST_CASE( SimpleActivityCalcState_URL_BasicDecoding )
{
  set_data_dir();
  
  // Test basic URL decoding without shielding
  {
    const std::string url = "V=1&E=661.657&N=Cs137&AGE=30 y&DIST=1 m&GEOM=Point";
    
    SimpleActivityCalcState state;
    BOOST_REQUIRE_NO_THROW( state.decodeFromUrl( url ) );
    
    BOOST_CHECK_CLOSE( state.peakEnergy, 661.657, 1e-6 );
    BOOST_CHECK_EQUAL( state.nuclideName, "Cs137" );
    BOOST_CHECK_EQUAL( state.nuclideAgeStr, "30 y" );
    BOOST_CHECK_EQUAL( state.distanceStr, "1 m" );
    BOOST_CHECK( state.geometryType == SimpleActivityGeometryType::Point );
    BOOST_CHECK( !state.shielding.has_value() );
  }
}//BOOST_AUTO_TEST_CASE( SimpleActivityCalcState_URL_BasicDecoding )


BOOST_AUTO_TEST_CASE( SimpleActivityCalcState_URL_RoundTrip )
{
  set_data_dir();
  
  // Test round-trip URL encoding/decoding
  {
    SimpleActivityCalcState original_state;
    original_state.peakEnergy = 1173.228;
    original_state.nuclideName = "Co60";
    original_state.nuclideAgeStr = "2.5 years";
    original_state.distanceStr = "75 cm";
    original_state.geometryType = SimpleActivityGeometryType::Plane;
    
    const std::string url = original_state.encodeToUrl();
    
    SimpleActivityCalcState decoded_state;
    BOOST_REQUIRE_NO_THROW( decoded_state.decodeFromUrl( url ) );
    
    BOOST_CHECK_LT( fabs(decoded_state.peakEnergy - original_state.peakEnergy), 0.01 );
    BOOST_CHECK_EQUAL( decoded_state.nuclideName, original_state.nuclideName );
    BOOST_CHECK_EQUAL( decoded_state.nuclideAgeStr, original_state.nuclideAgeStr );
    BOOST_CHECK_EQUAL( decoded_state.distanceStr, original_state.distanceStr );
    BOOST_CHECK( decoded_state.geometryType == original_state.geometryType );
    BOOST_CHECK( !decoded_state.shielding.has_value() );
    BOOST_CHECK( !original_state.shielding.has_value() );
  }
}//BOOST_AUTO_TEST_CASE( SimpleActivityCalcState_URL_RoundTrip )


BOOST_AUTO_TEST_CASE( SimpleActivityCalcState_URL_ModifiedDensity )
{
  set_data_dir();
  
  const std::shared_ptr<const MaterialDB> matdb = MaterialDB::instance();
  BOOST_REQUIRE( matdb );
  const std::shared_ptr<const Material> iron = matdb->material( "Fe (iron)" );
  BOOST_REQUIRE( iron );
  
  const double g_cm3 = PhysicalUnits::g / PhysicalUnits::cm3;
  
  SimpleActivityCalcState original_state;
  original_state.peakEnergy = 661.657;
  original_state.nuclideName = "Cs137";
  original_state.distanceStr = "50 cm";
  original_state.geometryType = SimpleActivityGeometryType::Point;
  original_state.shielding = ShieldingSourceFitCalc::ShieldingInfo();
  original_state.shielding->m_geometry = GammaInteractionCalc::GeometryType::Spherical;
  original_state.shielding->m_isGenericMaterial = false;
  original_state.shielding->m_forFitting = false;
  original_state.shielding->m_material = iron;
  original_state.shielding->m_dimensions[0] = 1.0*PhysicalUnits::cm;
  
  // The default density is not written to the URL
  {
    const std::string url = original_state.encodeToUrl();
    BOOST_CHECK( url.find("MATDENS") == std::string::npos );
    
    SimpleActivityCalcState decoded_state;
    BOOST_REQUIRE_NO_THROW( decoded_state.decodeFromUrl( url ) );
    BOOST_REQUIRE( decoded_state.shielding.has_value() && decoded_state.shielding->m_material );
    BOOST_CHECK( decoded_state.shielding->m_material == iron );
    BOOST_CHECK_NO_THROW( ShieldingSourceFitCalc::ShieldingInfo::equalEnough( *decoded_state.shielding, *original_state.shielding ) );
  }
  
  // A user-modified density is, and round-trips
  auto modified_iron = std::make_shared<Material>( *iron );
  modified_iron->density = static_cast<float>( 7.5 * g_cm3 );
  SimpleActivityCalcState modified_state = original_state;
  modified_state.shielding->m_material = modified_iron;
  BOOST_CHECK( modified_state != original_state );
  
  {
    const std::string url = modified_state.encodeToUrl();
    BOOST_CHECK( url.find("&MATDENS=") != std::string::npos );
    
    SimpleActivityCalcState decoded_state;
    BOOST_REQUIRE_NO_THROW( decoded_state.decodeFromUrl( url ) );
    BOOST_REQUIRE( decoded_state.shielding.has_value() && decoded_state.shielding->m_material );
    BOOST_CHECK_CLOSE( decoded_state.shielding->m_material->density / g_cm3, 7.5, 1.0E-3 );
    BOOST_CHECK_NO_THROW( ShieldingSourceFitCalc::ShieldingInfo::equalEnough( *decoded_state.shielding, *modified_state.shielding ) );
    BOOST_CHECK_THROW( ShieldingSourceFitCalc::ShieldingInfo::equalEnough( *decoded_state.shielding, *original_state.shielding ), std::exception );
  }
  
  // A chemical formula material decodes too (this used to throw)
  SimpleActivityCalcState formula_state = original_state;
  formula_state.shielding->m_material = MaterialDB::materialFromChemicalFormula( "C0.5H0.2Ni0.6", DecayDataBaseServer::database() );
  BOOST_REQUIRE( formula_state.shielding->m_material );
  {
    const std::string url = formula_state.encodeToUrl();
    SimpleActivityCalcState decoded_state;
    BOOST_REQUIRE_NO_THROW( decoded_state.decodeFromUrl( url ) );
    BOOST_REQUIRE( decoded_state.shielding.has_value() && decoded_state.shielding->m_material );
    BOOST_CHECK_CLOSE( decoded_state.shielding->m_material->density / g_cm3, 1.3, 1.0E-3 );
  }
}//BOOST_AUTO_TEST_CASE( SimpleActivityCalcState_URL_ModifiedDensity )


BOOST_AUTO_TEST_CASE( SimpleActivityCalcState_URL_AllGeometryTypes )
{
  set_data_dir();
  
  // Test URL encoding/decoding for all geometry types
  const std::vector<SimpleActivityGeometryType> geometry_types = {
    SimpleActivityGeometryType::Point,
    SimpleActivityGeometryType::Plane,
    SimpleActivityGeometryType::SelfAttenuating,
    SimpleActivityGeometryType::TraceSrc
  };
  
  for( const auto geom_type : geometry_types )
  {
    SimpleActivityCalcState original_state;
    original_state.peakEnergy = 1332.5;
    original_state.nuclideName = "Co60";
    original_state.nuclideAgeStr = "5.27 y";
    original_state.distanceStr = "50 cm";
    original_state.geometryType = geom_type;
    
    const std::string url = original_state.encodeToUrl();
    
    SimpleActivityCalcState decoded_state;
    BOOST_REQUIRE_NO_THROW( decoded_state.decodeFromUrl( url ) );
    
    BOOST_CHECK_MESSAGE( decoded_state.geometryType == geom_type, 
                        "Geometry type mismatch for type " << static_cast<int>(geom_type) );
    BOOST_CHECK_CLOSE( decoded_state.peakEnergy, original_state.peakEnergy, 1e-6 );
    BOOST_CHECK_EQUAL( decoded_state.nuclideName, original_state.nuclideName );
  }
}//BOOST_AUTO_TEST_CASE( SimpleActivityCalcState_URL_AllGeometryTypes )


BOOST_AUTO_TEST_CASE( SimpleActivityCalcState_URL_EnergyPrecision )
{
  set_data_dir();
  
  // Test that peak energy matches to nearest 0.01 as specified in requirements
  {
    SimpleActivityCalcState original_state;
    original_state.peakEnergy = 661.65789; // More precision than 0.01
    original_state.nuclideName = "Cs137";
    original_state.geometryType = SimpleActivityGeometryType::Point;
    
    const std::string url = original_state.encodeToUrl();
    
    SimpleActivityCalcState decoded_state;
    BOOST_REQUIRE_NO_THROW( decoded_state.decodeFromUrl( url ) );
    
    // Energy should match within 0.01 keV as specified
    BOOST_CHECK( std::abs(decoded_state.peakEnergy - original_state.peakEnergy) <= 0.01 );
  }
}//BOOST_AUTO_TEST_CASE( SimpleActivityCalcState_URL_EnergyPrecision )


BOOST_AUTO_TEST_CASE( SimpleActivityCalcState_URL_SpecialCharacters )
{
  set_data_dir();
  
  // Test URL encoding/decoding with special characters
  {
    SimpleActivityCalcState original_state;
    original_state.peakEnergy = 511.0;
    original_state.nuclideName = "F18"; // Contains numbers
    original_state.nuclideAgeStr = "109.8 m"; // Contains period
    original_state.distanceStr = "1.5 m"; // Contains period
    original_state.geometryType = SimpleActivityGeometryType::Point;
    
    const std::string url = original_state.encodeToUrl();
    
    SimpleActivityCalcState decoded_state;
    BOOST_REQUIRE_NO_THROW( decoded_state.decodeFromUrl( url ) );
    
    BOOST_CHECK_EQUAL( decoded_state.nuclideName, original_state.nuclideName );
    BOOST_CHECK_EQUAL( decoded_state.nuclideAgeStr, original_state.nuclideAgeStr );
    BOOST_CHECK_EQUAL( decoded_state.distanceStr, original_state.distanceStr );
  }
}//BOOST_AUTO_TEST_CASE( SimpleActivityCalcState_URL_SpecialCharacters )


BOOST_AUTO_TEST_CASE( SimpleActivityCalcState_URL_EmptyFields )
{
  set_data_dir();
  
  // Test URL encoding/decoding with empty fields
  {
    SimpleActivityCalcState original_state;
    original_state.peakEnergy = 1173.2;
    original_state.nuclideName = "";
    original_state.nuclideAgeStr = "";
    original_state.distanceStr = "";
    original_state.geometryType = SimpleActivityGeometryType::Plane;
    
    const std::string url = original_state.encodeToUrl();
    
    SimpleActivityCalcState decoded_state;
    BOOST_REQUIRE_NO_THROW( decoded_state.decodeFromUrl( url ) );
    
    BOOST_CHECK_CLOSE( decoded_state.peakEnergy, original_state.peakEnergy, 1e-6 );
    BOOST_CHECK_EQUAL( decoded_state.nuclideName, original_state.nuclideName );
    BOOST_CHECK_EQUAL( decoded_state.nuclideAgeStr, original_state.nuclideAgeStr );
    BOOST_CHECK_EQUAL( decoded_state.distanceStr, original_state.distanceStr );
    BOOST_CHECK( decoded_state.geometryType == original_state.geometryType );
  }
}//BOOST_AUTO_TEST_CASE( SimpleActivityCalcState_URL_EmptyFields )


BOOST_AUTO_TEST_CASE( SimpleActivityCalcState_URL_ErrorHandling )
{
  set_data_dir();
  
  // Test error handling for invalid URLs
  {
    SimpleActivityCalcState state;
    
    // Test with empty string
    BOOST_CHECK_THROW( state.decodeFromUrl( "" ), std::exception );
    
    // Test with invalid version
    BOOST_CHECK_THROW( state.decodeFromUrl( "V=2&E=661" ), std::exception );
    
    // Test with missing version
    BOOST_CHECK_THROW( state.decodeFromUrl( "E=661&N=Cs137" ), std::exception );
    
    // Test with invalid energy
    BOOST_CHECK_THROW( state.decodeFromUrl( "V=1&E=invalid" ), std::exception );
  }

  // Numbers that are not one, or are out of range, or shielding that is not known, must not be taken as something else, or
  //  the activity shown would be for another shielding than the URL has
  const string base = "V=1&E=661.66&N=Cs137&DIST=1 m&GEOM=Point";
  for( const string &shielding : { "&MAT=Fe (iron)&THICK=1 cm", "&MAT=Fe (iron)&THICK=1 cm&MATDENS=7.2", "&AN=26&AD=7.2", "&AN=26&AD=0" } )
  {
    SimpleActivityCalcState state;
    BOOST_CHECK_NO_THROW( state.decodeFromUrl( base + shielding ) );
    BOOST_CHECK_MESSAGE( state.shielding.has_value(), "No shielding from '" << shielding << "'" );
  }

  for( const string &shielding : { "&MAT=MyLabSteel&THICK=1 cm", "&MAT=Fe (iron)&THICK=1,2 cm", "&MAT=Fe (iron)&THICK=abc", "&MAT=Fe (iron)",
        "&MAT=Fe (iron)&THICK=1 cm&MATDENS=nan", "&MAT=Fe (iron)&THICK=1 cm&MATDENS=inf", "&MAT=Fe (iron)&THICK=1 cm&MATDENS=7,2",
        "&MAT=Fe (iron)&THICK=1 cm&MATDENS=-7.2", "&AN=300&AD=7.2", "&AN=26&AD=-5", "&AN=nan&AD=7.2", "&AN=26&AD=inf", "&AN=26&AD=7,2",
        "&AN=26" } )
  {
    SimpleActivityCalcState state;
    BOOST_CHECK_MESSAGE( [&](){ try{ state.decodeFromUrl( base + shielding ); }catch( std::exception & ){ return true; } return false; }(),
                         "No error for '" << shielding << "'" );
  }

  for( const string &energy : { "661,7", "nan", "inf", "" } )
  {
    SimpleActivityCalcState state;
    BOOST_CHECK_MESSAGE( [&](){ try{ state.decodeFromUrl( "V=1&N=Cs137&E=" + energy ); }catch( std::exception & ){ return true; } return false; }(),
                         "No error for energy '" << energy << "'" );
  }
}//BOOST_AUTO_TEST_CASE( SimpleActivityCalcState_URL_ErrorHandling )


BOOST_AUTO_TEST_CASE( SimpleActivityCalcState_URL_WithGenericShielding )
{
  set_data_dir();
  
  const SandiaDecay::SandiaDecayDataBase *db = DecayDataBaseServer::database();
  
  // Test URL round-trip with generic shielding
  {
    SimpleActivityCalcState original_state;
    original_state.peakEnergy = 1173.228;
    original_state.nuclideName = "Co60";
    original_state.nuclideAgeStr = "5.27 y";
    original_state.distanceStr = "1 m";
    original_state.geometryType = SimpleActivityGeometryType::Point;
    
    // Set up generic shielding
    original_state.shielding = ShieldingSourceFitCalc::ShieldingInfo();
    original_state.shielding->m_geometry = GammaInteractionCalc::GeometryType::Spherical;
    original_state.shielding->m_isGenericMaterial = true;
    original_state.shielding->m_forFitting = false;
    original_state.shielding->m_dimensions[0] = 82; // atomic number (Lead)
    original_state.shielding->m_dimensions[1] = 5.0 * PhysicalUnits::g_per_cm2; // areal density
    original_state.shielding->m_dimensions[2] = 0.0;
    original_state.shielding->m_fitDimensions[0] = false;
    original_state.shielding->m_fitDimensions[1] = false;
    original_state.shielding->m_fitDimensions[2] = false;
    
    const std::string url = original_state.encodeToUrl();
    BOOST_CHECK( !url.empty() );
    BOOST_CHECK( url.find("V=1") != std::string::npos );
    
    SimpleActivityCalcState decoded_state;
    BOOST_REQUIRE_NO_THROW( decoded_state.decodeFromUrl( url ) );
    
    // Verify basic fields
    BOOST_CHECK_LT( fabs(decoded_state.peakEnergy - original_state.peakEnergy), 0.01 );
    BOOST_CHECK_EQUAL( decoded_state.nuclideName, original_state.nuclideName );
    BOOST_CHECK_EQUAL( decoded_state.nuclideAgeStr, original_state.nuclideAgeStr );
    BOOST_CHECK_EQUAL( decoded_state.distanceStr, original_state.distanceStr );
    BOOST_CHECK( decoded_state.geometryType == original_state.geometryType );
    
    // Verify shielding was preserved
    BOOST_CHECK( decoded_state.shielding.has_value() );
    BOOST_CHECK( original_state.shielding.has_value() );
    
    if( decoded_state.shielding.has_value() && original_state.shielding.has_value() )
    {
      BOOST_CHECK( decoded_state.shielding->m_isGenericMaterial );
      BOOST_CHECK( decoded_state.shielding->m_geometry == original_state.shielding->m_geometry );
      BOOST_CHECK_CLOSE( decoded_state.shielding->m_dimensions[0], original_state.shielding->m_dimensions[0], 1e-6 );
      BOOST_CHECK_CLOSE( decoded_state.shielding->m_dimensions[1], original_state.shielding->m_dimensions[1], 1e-6 );
    }
  }
}//BOOST_AUTO_TEST_CASE( SimpleActivityCalcState_URL_WithGenericShielding )


BOOST_AUTO_TEST_CASE( SimpleActivityCalcState_URL_WithMaterialShielding )
{
  set_data_dir();
  
  const SandiaDecay::SandiaDecayDataBase *db = DecayDataBaseServer::database();
  const std::shared_ptr<const MaterialDB> matdb = MaterialDB::instance();
  BOOST_REQUIRE( matdb );

  // Test URL round-trip with material-based shielding
  {
    SimpleActivityCalcState original_state;
    original_state.peakEnergy = 661.657;
    original_state.nuclideName = "Cs137";
    original_state.nuclideAgeStr = "30 y";
    original_state.distanceStr = "50 cm";
    original_state.geometryType = SimpleActivityGeometryType::Point;

    // Set up material-based shielding (Iron)
    const std::shared_ptr<const Material> iron = matdb->material( "Iron" );
    if( iron ) // Only run this test if Iron material is available
    {
      original_state.shielding = ShieldingSourceFitCalc::ShieldingInfo();
      original_state.shielding->m_geometry = GammaInteractionCalc::GeometryType::Spherical;
      original_state.shielding->m_isGenericMaterial = false;
      original_state.shielding->m_forFitting = false;
      original_state.shielding->m_material = make_shared<Material>( *iron );
      original_state.shielding->m_dimensions[0] = 2.5; // thickness in cm
      original_state.shielding->m_dimensions[1] = 0.0;
      original_state.shielding->m_dimensions[2] = 0.0;
      original_state.shielding->m_fitDimensions[0] = false;
      original_state.shielding->m_fitDimensions[1] = false;
      original_state.shielding->m_fitDimensions[2] = false;
      
      const std::string url = original_state.encodeToUrl();
      BOOST_CHECK( !url.empty() );
      BOOST_CHECK( url.find("V=1") != std::string::npos );
      
      SimpleActivityCalcState decoded_state;
      BOOST_REQUIRE_NO_THROW( decoded_state.decodeFromUrl( url ) );
      
      // Verify basic fields
      BOOST_CHECK_LT( fabs(decoded_state.peakEnergy - original_state.peakEnergy), 0.01 );
      BOOST_CHECK_EQUAL( decoded_state.nuclideName, original_state.nuclideName );
      BOOST_CHECK_EQUAL( decoded_state.nuclideAgeStr, original_state.nuclideAgeStr );
      BOOST_CHECK_EQUAL( decoded_state.distanceStr, original_state.distanceStr );
      BOOST_CHECK( decoded_state.geometryType == original_state.geometryType );
      
      // Verify shielding was preserved
      BOOST_CHECK( decoded_state.shielding.has_value() );
      BOOST_CHECK( original_state.shielding.has_value() );
      
      if( decoded_state.shielding.has_value() && original_state.shielding.has_value() )
      {
        BOOST_CHECK( !decoded_state.shielding->m_isGenericMaterial );
        BOOST_CHECK( decoded_state.shielding->m_geometry == original_state.shielding->m_geometry );
        BOOST_CHECK_CLOSE( decoded_state.shielding->m_dimensions[0], original_state.shielding->m_dimensions[0], 1e-6 );
        
        // Verify material name matches
        if( decoded_state.shielding->m_material && original_state.shielding->m_material )
        {
          BOOST_CHECK_EQUAL( decoded_state.shielding->m_material->name, original_state.shielding->m_material->name );
        }
      }
    }
  }
}//BOOST_AUTO_TEST_CASE( SimpleActivityCalcState_URL_WithMaterialShielding )


BOOST_AUTO_TEST_CASE( SimpleActivityCalcState_URL_ShieldingRoundTripMultiple )
{
  set_data_dir();
  
  const SandiaDecay::SandiaDecayDataBase *db = DecayDataBaseServer::database();
  
  // Test multiple encode/decode cycles to ensure stability
  {
    SimpleActivityCalcState original_state;
    original_state.peakEnergy = 1332.5;
    original_state.nuclideName = "Co60";
    original_state.nuclideAgeStr = "5.27 y";
    original_state.distanceStr = "75 cm";
    original_state.geometryType = SimpleActivityGeometryType::Plane;
    
    // Set up shielding with parameters compatible with SimpleActivityCalc constraints
    original_state.shielding = ShieldingSourceFitCalc::ShieldingInfo();
    original_state.shielding->m_geometry = GammaInteractionCalc::GeometryType::Spherical; // SimpleActivityCalc always uses Spherical
    original_state.shielding->m_isGenericMaterial = true;
    original_state.shielding->m_forFitting = false; // SimpleActivityCalc sets this to false
    original_state.shielding->m_dimensions[0] = 26; // atomic number (Iron)
    original_state.shielding->m_dimensions[1] = 7.87 * PhysicalUnits::g_per_cm2; // areal density
    original_state.shielding->m_dimensions[2] = 0.0;
    original_state.shielding->m_fitDimensions[0] = false; // SimpleActivityCalc sets all to false
    original_state.shielding->m_fitDimensions[1] = false;
    original_state.shielding->m_fitDimensions[2] = false;
    
    // First round-trip
    const std::string url1 = original_state.encodeToUrl();
    SimpleActivityCalcState state1;
    BOOST_REQUIRE_NO_THROW( state1.decodeFromUrl( url1 ) );
    
    // Second round-trip
    const std::string url2 = state1.encodeToUrl();
    SimpleActivityCalcState state2;
    BOOST_REQUIRE_NO_THROW( state2.decodeFromUrl( url2 ) );
    
    // Third round-trip
    const std::string url3 = state2.encodeToUrl();
    SimpleActivityCalcState final_state;
    BOOST_REQUIRE_NO_THROW( final_state.decodeFromUrl( url3 ) );
    
    // Verify all data survived multiple round-trips
    BOOST_CHECK_LT( fabs(final_state.peakEnergy - original_state.peakEnergy), 0.01 );
    BOOST_CHECK_EQUAL( final_state.nuclideName, original_state.nuclideName );
    BOOST_CHECK_EQUAL( final_state.nuclideAgeStr, original_state.nuclideAgeStr );
    BOOST_CHECK_EQUAL( final_state.distanceStr, original_state.distanceStr );
    BOOST_CHECK( final_state.geometryType == original_state.geometryType );
    
    // Verify shielding data survived multiple round-trips
    BOOST_CHECK( final_state.shielding.has_value() );
    BOOST_CHECK( original_state.shielding.has_value() );
    
    if( final_state.shielding.has_value() && original_state.shielding.has_value() )
    {
      BOOST_CHECK( final_state.shielding->m_isGenericMaterial == original_state.shielding->m_isGenericMaterial );
      BOOST_CHECK( final_state.shielding->m_forFitting == original_state.shielding->m_forFitting );
      BOOST_CHECK( final_state.shielding->m_geometry == original_state.shielding->m_geometry );
      BOOST_CHECK_CLOSE( final_state.shielding->m_dimensions[0], original_state.shielding->m_dimensions[0], 1e-6 );
      BOOST_CHECK_CLOSE( final_state.shielding->m_dimensions[1], original_state.shielding->m_dimensions[1], 1e-6 );
      BOOST_CHECK( final_state.shielding->m_fitDimensions[0] == original_state.shielding->m_fitDimensions[0] );
      BOOST_CHECK( final_state.shielding->m_fitDimensions[1] == original_state.shielding->m_fitDimensions[1] );
    }
  }
}//BOOST_AUTO_TEST_CASE( SimpleActivityCalcState_URL_ShieldingRoundTripMultiple )


struct SimpleActivityTestConfig
{
  std::string description;
  std::string spectrumFile;
  double targetPeakEnergy;
  SimpleActivityGeometryType geometryType;
  std::optional<ShieldingSourceFitCalc::ShieldingInfo> shielding;
  bool backgroundSubtract;
  double distance;
  double expectedActivity;
  double expectedActivityUncertainty;
  double tolerancePercent;
  
  SimpleActivityTestConfig(const std::string& desc, const std::string& file, double energy, 
                          SimpleActivityGeometryType geom, bool bgSub = false, double dist = 100.0)
    : description(desc), spectrumFile(file), targetPeakEnergy(energy), geometryType(geom),
      backgroundSubtract(bgSub), distance(dist), expectedActivity(-1.0), 
      expectedActivityUncertainty(-1.0), tolerancePercent(1.0) {}
};


BOOST_AUTO_TEST_CASE( SimpleActivityCalc_Ra226_609keV_Tests )
{
  set_data_dir();
  
  const SandiaDecay::SandiaDecayDataBase *db = DecayDataBaseServer::database();
  const std::shared_ptr<const MaterialDB> matdb = MaterialDB::instance();
  BOOST_REQUIRE( matdb );

  auto setup_generic_shielding = []() -> ShieldingSourceFitCalc::ShieldingInfo {
    ShieldingSourceFitCalc::ShieldingInfo shielding;
    shielding.m_geometry = GammaInteractionCalc::GeometryType::Spherical;
    shielding.m_isGenericMaterial = true;
    shielding.m_forFitting = false;
    shielding.m_dimensions[0] = 26;
    shielding.m_dimensions[1] = 2.0 * PhysicalUnits::g_per_cm2;
    shielding.m_dimensions[2] = 0.0;
    shielding.m_fitDimensions[0] = false;
    shielding.m_fitDimensions[1] = false;
    shielding.m_fitDimensions[2] = false;
    return shielding;
  };
  
  auto setup_material_shielding = [&matdb]() -> ShieldingSourceFitCalc::ShieldingInfo {
    ShieldingSourceFitCalc::ShieldingInfo shielding;
    shielding.m_geometry = GammaInteractionCalc::GeometryType::Spherical;
    shielding.m_isGenericMaterial = false;
    shielding.m_forFitting = false;

    const std::shared_ptr<const Material> iron = matdb->material( "Fe (iron)" );
    BOOST_REQUIRE( iron );
    shielding.m_material = std::make_shared<Material>( *iron );
    
    shielding.m_dimensions[0] = 0.5 * PhysicalUnits::cm;
    shielding.m_dimensions[1] = 0.0;
    shielding.m_dimensions[2] = 0.0;
    shielding.m_fitDimensions[0] = false;
    shielding.m_fitDimensions[1] = false;
    shielding.m_fitDimensions[2] = false;
    return shielding;
  };
  
  // Its not a test from first principles, but we'll test computation against some "accepted" answers (e.g., checked
  //  using the Activity/Shielding Fit tool.
  std::vector<SimpleActivityTestConfig> test_configs = {
    SimpleActivityTestConfig("Point source, no shielding, no background subtraction", 
                           "test_data/SimpleActivityCalc/Ra226 Shielded.n42", 609.3,
                             SimpleActivityGeometryType::Point,
                             false,
                             100.0*PhysicalUnits::cm),
    SimpleActivityTestConfig("Point source, generic shielding, no background subtraction",
                           "test_data/SimpleActivityCalc/Ra226 Shielded.n42", 609.3,
                             SimpleActivityGeometryType::Point,
                             false,
                             100.0*PhysicalUnits::cm),
    SimpleActivityTestConfig("Point source, generic shielding, with background subtraction",
                           "test_data/SimpleActivityCalc/Ra226 Shielded.n42", 609.3,
                             SimpleActivityGeometryType::Point,
                             true,
                             100.0*PhysicalUnits::cm),
    SimpleActivityTestConfig("Point source, material shielding",
                           "test_data/SimpleActivityCalc/Ra226 Shielded.n42", 609.3,
                             SimpleActivityGeometryType::Point,
                             true,
                             100.0*PhysicalUnits::cm),
    SimpleActivityTestConfig("Trace source",
                           "test_data/SimpleActivityCalc/Ra226 Shielded.n42", 609.3,
                             SimpleActivityGeometryType::TraceSrc,
                             true,
                             100.0*PhysicalUnits::cm),
    SimpleActivityTestConfig("Infinite plane",
                           "test_data/SimpleActivityCalc/Ra226 Shielded.n42", 609.3,
                             SimpleActivityGeometryType::Plane,
                             true,
                             100.0*PhysicalUnits::cm),
    SimpleActivityTestConfig("Point source, no shielding, no background subtraction - 100m",
                             "test_data/SimpleActivityCalc/Ra226 Shielded.n42", 609.3,
                             SimpleActivityGeometryType::Point,
                             false,
                             100.0*PhysicalUnits::m)
  };
  
  
  // Point source, no shielding, no background subtraction
  test_configs[0].expectedActivity = 4.51*PhysicalUnits::microCi;
  test_configs[0].expectedActivityUncertainty = 0.04584*PhysicalUnits::microCi;
  
  // Point source, generic shielding, no background subtraction
  test_configs[1].shielding = setup_generic_shielding();
  test_configs[1].expectedActivity = 5.24*PhysicalUnits::microCi;
  test_configs[1].expectedActivityUncertainty = 0.05328*PhysicalUnits::microCi;
  
  // Point source, generic shielding, with background subtraction
  test_configs[2].shielding = setup_generic_shielding();
  test_configs[2].expectedActivity = 4.85*PhysicalUnits::microCi;
  test_configs[2].expectedActivityUncertainty = 0.05525*PhysicalUnits::microCi;
  
  // Point source, material shielding, with background subtraction
  test_configs[3].shielding = setup_material_shielding();
  test_configs[3].expectedActivity = 5.61*PhysicalUnits::microCi;
  test_configs[3].expectedActivityUncertainty = 0.0639*PhysicalUnits::microCi;
  
  // Trace source, with background subtraction
  test_configs[4].shielding = setup_material_shielding();
  ShieldingSourceFitCalc::TraceSourceInfo trace;
  trace.m_type = GammaInteractionCalc::TraceActivityType::TotalActivity;
  trace.m_fitActivity = true;
  //trace.m_nuclide = nuc;
  trace.m_activity = 0.0; //units are according to #m_type
  trace.m_relaxationDistance = 0.0; //only applicable to #TraceActivityType::ExponentialDistribution
  test_configs[4].shielding->m_traceSources.push_back( trace );
  test_configs[4].expectedActivity = 5.15*PhysicalUnits::microCi;
  test_configs[4].expectedActivityUncertainty = 0.05875*PhysicalUnits::microCi;
  
  // Infinite plane, with background subtraction
  test_configs[5].expectedActivity = 18.93*PhysicalUnits::curie*1.0E-12 / PhysicalUnits::cm2;
  test_configs[5].expectedActivityUncertainty = 0.21584*PhysicalUnits::curie*1.0E-12 / PhysicalUnits::cm2;
  
  //"Point source, no shielding, no background subtraction - 100m"
  test_configs[6].expectedActivity = 124.75*PhysicalUnits::curie*1.0E-3;
  test_configs[6].expectedActivityUncertainty = 1.27*PhysicalUnits::curie*1.0E-3;
  
  for( size_t i = 0; i < test_configs.size(); ++i )
  {
    const auto &config = test_configs[i];
    
    //cout << "Running test " << (i+1) << ": " << config.description << endl;
    
    const string analysis_tests = SpecUtils::append_path(g_test_file_dir, ".." );
    const string spec_path = SpecUtils::append_path(analysis_tests, config.spectrumFile);
    
    BOOST_REQUIRE_MESSAGE( SpecUtils::is_file(spec_path),
                          "Spectrum file not found: '" << spec_path << "'" );
    
    SpecMeas meas;
    BOOST_REQUIRE_MESSAGE( meas.load_N42_file(spec_path), 
                          "Failed to load spectrum from '" << spec_path << "'" );
    
    BOOST_REQUIRE_MESSAGE( meas.num_measurements() >= 1, 
                          "Expected at least one measurement in spectrum file" );
    
    std::shared_ptr<const SpecUtils::Measurement> foreground, background;
    
    for( size_t j = 0; j < meas.num_measurements(); ++j )
    {
      auto measurement = meas.measurements()[j];
      if( measurement->source_type() == SpecUtils::SourceType::Foreground )
        foreground = measurement;
      else if( measurement->source_type() == SpecUtils::SourceType::Background && config.backgroundSubtract )
        background = measurement;
    }
    
    BOOST_REQUIRE_MESSAGE( foreground, "No foreground measurement found in spectrum file" );
    
    if( config.backgroundSubtract )
    {
      BOOST_REQUIRE_MESSAGE( background, "Background subtraction requested but no background measurement found" );
    }
    
    auto foreground_peaks = meas.peaks( {foreground->sample_number()} );
    BOOST_REQUIRE_MESSAGE( foreground_peaks && !foreground_peaks->empty(), 
                          "No peaks found in foreground measurement" );
    
    std::shared_ptr<const PeakDef> target_peak, bg_peak;
    
    for( auto peak : *foreground_peaks )
    {
      if( std::abs(peak->mean() - config.targetPeakEnergy) < 1.0 )
      {
        target_peak = peak;
        break;
      }
    }
    
    BOOST_REQUIRE_MESSAGE( target_peak, 
                          "Could not find " << config.targetPeakEnergy << " keV peak in foreground spectrum" );
    
    if( config.backgroundSubtract && background )
    {
      auto background_peaks = meas.peaks( {background->sample_number()} );
      if( background_peaks && !background_peaks->empty() )
      {
        for( auto peak : *background_peaks )
        {
          if( std::abs(peak->mean() - config.targetPeakEnergy) < 2.0 )
          {
            bg_peak = peak;
            break;
          }
        }
      }
    }
    
    SimpleActivityCalcInput input;
    input.peak = target_peak;
    input.background_peak = bg_peak;
    input.detector = meas.detector();
    input.foreground = foreground;
    input.background = background;
    input.distance = config.distance;
    input.geometryType = config.geometryType;
    input.age = PeakDef::defaultDecayTime( target_peak->parentNuclide() );
    
    if( config.shielding.has_value() )
    {
      input.shielding = { config.shielding.value() };
      if( !input.shielding.front().m_traceSources.empty() )
        input.shielding.front().m_traceSources.front().m_nuclide = target_peak->parentNuclide();
    }
    
    SimpleActivityCalcResult result = SimpleActivityCalc::performCalculation( input );
    
    BOOST_CHECK_MESSAGE( result.successful, "Calculation failed for test '" << config.description 
                        << "': " << result.errorMessage );
    
    if( result.successful )
    {
      //cout << "  Activity: " << result.activity << " ± " << result.activityUncertainty << endl;
      
      BOOST_REQUIRE( config.expectedActivity > 0.0 );
      
      double percent_diff = std::abs(result.activity - config.expectedActivity) / config.expectedActivity * 100.0;
      BOOST_CHECK_MESSAGE( percent_diff <= config.tolerancePercent,
                          "Activity " << result.activity << " differs from expected "
                          << config.expectedActivity << " by " << percent_diff << "% (tolerance: "
                          << config.tolerancePercent << "%)" );
    }//if( result.successful )
  }//for( size_t i = 0; i < test_configs.size(); ++i )
}//BOOST_AUTO_TEST_CASE( SimpleActivityCalc_Ra226_609keV_Tests )


namespace
{
/** Lets a test use the inputs and see the results of the calculator. */
struct CalcAccess : public SimpleActivityCalc
{
  static SimpleActivityCalcInput input( const SimpleActivityCalc &calc ){ return (calc.*(&CalcAccess::createCalcInput))(); }

  static string age( const SimpleActivityCalc &calc ){ return (calc.*(&CalcAccess::m_ageEdit))->text().toUTF8(); }
  static bool age_is_marked_valid( const SimpleActivityCalc &calc )
  {
    return ((calc.*(&CalcAccess::m_ageEdit))->validate() == Wt::ValidationState::Valid);
  }

  static void enter_age( SimpleActivityCalc &calc, const string &age )
  {
    Wt::WLineEdit * const edit = calc.*(&CalcAccess::m_ageEdit);
    edit->setText( Wt::WString::fromUTF8(age) );
    edit->changed().emit();
  }

  static void enter_distance( SimpleActivityCalc &calc, const string &distance )
  {
    Wt::WLineEdit * const edit = calc.*(&CalcAccess::m_distanceEdit);
    edit->setText( Wt::WString::fromUTF8(distance) );
    edit->changed().emit();
  }

  static void enter_shielding_thickness( SimpleActivityCalc &calc, const string &thickness )
  {
    Wt::WLineEdit * const edit = (calc.*(&CalcAccess::m_shieldingSelect))->thicknessEdit();
    edit->setText( Wt::WString::fromUTF8(thickness) );
    edit->changed().emit();
  }

  static string shielding_thickness( const SimpleActivityCalc &calc )
  {
    return (calc.*(&CalcAccess::m_shieldingSelect))->thicknessEdit()->text().toUTF8();
  }

  static void enter_shielding_material( SimpleActivityCalc &calc, const string &material )
  {
    Wt::WLineEdit * const edit = (calc.*(&CalcAccess::m_shieldingSelect))->materialEdit();
    edit->setText( Wt::WString::fromUTF8(material) );
    edit->changed().emit();
  }

  /** Makes the shielding generic, like the button does, and returns its areal density, in g/cm2. */
  static double make_shielding_generic( SimpleActivityCalc &calc )
  {
    struct Access : public ShieldingSelect
    {
      static void choose_generic( ShieldingSelect &select ){ (select.*(&Access::handleMaterialTypeToggle))( true ); }
    };//struct Access
    ShieldingSelect &shielding = *(calc.*(&CalcAccess::m_shieldingSelect));
    Access::choose_generic( shielding );
    BOOST_REQUIRE( shielding.isGenericMaterial() );
    return shielding.arealDensity() / PhysicalUnits::g_per_cm2;
  }

  /** Selects the geometry, like "Point" or "Self-attenuating", in the menu. */
  static void choose_geometry( SimpleActivityCalc &calc, const string &geometry )
  {
    Wt::WComboBox * const menu = calc.*(&CalcAccess::m_geometrySelect);
    const string key = geometryTypeToStringKey( geometryTypeFromString( geometry ) );
    int index = -1;
    for( int i = 0; i < menu->count(); ++i )
      index = (menu->itemText(i).key() == key) ? i : index;
    BOOST_REQUIRE_MESSAGE( index >= 0, "There is no geometry '" << geometry << "'" );
    menu->setCurrentIndex( index );
    menu->changed().emit();
  }

  /** What is done at the end of each event: adds the step to undo, and updates the result. */
  static void finish_event( SimpleActivityCalc &calc ){ (calc.*(&CalcAccess::render))( Wt::RenderFlag::Update ); }

  /** For a shielding that is generic already. */
  static void enter_generic_shielding( SimpleActivityCalc &calc, const string &atomic_number, const string &areal_density )
  {
    ShieldingSelect * const shielding = calc.*(&CalcAccess::m_shieldingSelect);
    BOOST_REQUIRE( shielding->isGenericMaterial() );
    for( const pair<Wt::WFormWidget *,string> &input : { pair<Wt::WFormWidget *,string>{ shielding->atomicNumberEdit(), atomic_number },
                                                         pair<Wt::WFormWidget *,string>{ shielding->arealDensityEdit(), areal_density } } )
    {
      input.first->setValueText( Wt::WString::fromUTF8(input.second) );
      input.first->changed().emit();
    }
  }

  /** If the text with the result is on screen, whatever it is. */
  static bool result_is_visible( const SimpleActivityCalc &calc ){ return !(calc.*(&CalcAccess::m_resultText))->isHidden(); }

  /** What is shown to the user; just one of them should not be empty. */
  struct Shown{ string result, error; };

  static Shown shown( SimpleActivityCalc &calc )
  {
    (calc.*(&CalcAccess::updateResult))();
    Shown answer;
    answer.result = (calc.*(&CalcAccess::m_resultText))->text().toUTF8();
    const Wt::WText * const error = calc.*(&CalcAccess::m_errorText);
    if( !error->isHidden() )
      answer.error = error->text().toUTF8();
    return answer;
  }

  /** The activity for the current inputs. */
  static SimpleActivityCalcResult calculate( const SimpleActivityCalc &calc )
  {
    const SimpleActivityCalcResult result = SimpleActivityCalc::performCalculation( input( calc ) );
    BOOST_REQUIRE_MESSAGE( result.successful, "Calculation failed: " << result.errorMessage );
    return result;
  }
};//struct CalcAccess


PeakDef source_peak( const string &source, const double energy )
{
  PeakDef peak( energy, 1.0, 1.0E4 );
  peak.continuum()->setRange( energy - 6.0, energy + 6.0 );
  peak.setAmplitudeUncert( 100.0 );
  PeakModel::setNuclideXrayReaction( peak, source, -1.0 );
  BOOST_REQUIRE_MESSAGE( peak.parentNuclide(), "No nuclide for '" << source << "'" );
  return peak;
}


shared_ptr<DetectorPeakResponse> far_field_detector()
{
  auto drf = make_shared<DetectorPeakResponse>();
  drf->setIntrinsicEfficiencyFormula( "0.2", 5.0f*PhysicalUnits::cm, PhysicalUnits::keV, 0.0f, 0.0f,
                                      DetectorPeakResponse::EffGeometryType::FarFieldIntrinsic );
  return drf;
}


DetectorPeakResponse::EccParseResult fixed_geometry_detector()
{
  const string path = SpecUtils::append_path( g_test_file_dir, "det_eff/Detective-X_in-situ.ecc" );
  ifstream input( path.c_str(), ios::in | ios::binary );
  BOOST_REQUIRE_MESSAGE( input.is_open(), "Could not open '" << path << "'" );
  DetectorPeakResponse::EccParseResult answer = DetectorPeakResponse::parseEccFile( input );
  BOOST_REQUIRE( answer.drf && answer.drf->isFixedGeometry() );
  return answer;
}


/** A session with a spectrum that has the given detector and peaks, and with the calculator open. */
class CalcFixture
{
public:
  unique_ptr<Wt::Test::WTestEnvironment> m_env;
  unique_ptr<Wt::WApplication::UpdateLock> m_lock;
  InterSpec *m_interspec = nullptr;
  SimpleActivityCalc *m_calc = nullptr;
  vector<string> m_messages;

  /** \param language The language of the user, like "fr"; blank for the one of the browser, which is English. */
  CalcFixture( const shared_ptr<DetectorPeakResponse> &detector, const vector<PeakDef> &peaks, const string &language = "" )
  {
    const string app_root = SpecUtils::append_path( InterSpec::staticDataDirectory(), ".." );
    m_env.reset( new Wt::Test::WTestEnvironment( "", "", Wt::EntryPointType::Application ) );
    m_env->setAppRoot( SpecUtils::lexically_normalize_path( app_root ) );
    InterSpecApp * const app = new InterSpecApp( *m_env );  //owned by `m_env`
    m_lock.reset( new Wt::WApplication::UpdateLock( app ) );
    m_interspec = app->viewer();
    BOOST_REQUIRE( m_interspec );
    if( !language.empty() )
      app->setLocale( Wt::WLocale( language ) );

    const string path = SpecUtils::append_path( InterSpec::staticDataDirectory(),
                                "reference_spectra/Common_Field_Nuclides/Detective X/Br82_Unshielded.txt" );
    auto meas = make_shared<SpecMeas>();
    BOOST_REQUIRE_MESSAGE( meas->load_file( path, SpecUtils::ParserType::Auto, path ), "Could not load '" << path << "'" );
    detector->setFwhmCoefficients( {1.5f, 0.035f}, DetectorPeakResponse::ResolutionFnctForm::kSqrtPolynomial );
    meas->setDetector( detector );
    m_interspec->setSpectrum( meas, { *begin(meas->sample_numbers()) }, SpecUtils::SpectrumType::Foreground, {} );
    m_interspec->peakModel()->addPeaks( peaks );

    SimpleActivityCalcWindow * const window = m_interspec->showSimpleActivityCalcWindow();
    BOOST_REQUIRE( window && window->tool() );
    m_calc = window->tool();

    m_interspec->messageLogged().connect( [this]( const Wt::WString &msg, int ){ m_messages.push_back( msg.toUTF8() ); } );
  }

  ~CalcFixture()
  {
    m_lock.reset();
    m_env.reset();
  }
};//class CalcFixture
}//namespace


/** An age that is not understood must not be replaced by the default one, while still being shown. */
BOOST_AUTO_TEST_CASE( SimpleActivityCalc_Age )
{
  set_data_dir();

  const SandiaDecay::Nuclide * const th232 = DecayDataBaseServer::database()->nuclide( "Th232" );
  BOOST_REQUIRE( th232 );
  const double default_age = PeakDef::defaultDecayTime( th232 );

  CalcFixture fixture( far_field_detector(), { source_peak("Th232 583.187 keV",583.19) } );
  SimpleActivityCalc &calc = *fixture.m_calc;

  BOOST_CHECK_CLOSE( CalcAccess::input( calc ).age, default_age, 0.01 );
  BOOST_CHECK( !CalcAccess::shown( calc ).result.empty() );

  const vector<pair<string,double>> valid = { {"1 y", PhysicalUnits::year}, {"2.5 y", 2.5*PhysicalUnits::year},
        {"400 d 12 h", 400.5*PhysicalUnits::day}, {"1E-9 hl", 1.0E-9*th232->halfLife}, {"0.5 half-lives", 0.5*th232->halfLife} };
  for( const pair<string,double> &age : valid )
  {
    CalcAccess::enter_age( calc, age.first );
    BOOST_CHECK_CLOSE( CalcAccess::input( calc ).age, age.second, 0.01 );
    const CalcAccess::Shown shown = CalcAccess::shown( calc );
    BOOST_CHECK_MESSAGE( shown.error.empty() && !shown.result.empty(), "'" << age.first << "': error '" << shown.error << "'" );
    BOOST_CHECK_EQUAL( CalcAccess::age( calc ), age.first );
  }

  for( const string &age : { "1,0 y", "0,5 y", "1 yeer", "6 mnths", "1", "abc", "-5 y" } )
  {
    CalcAccess::enter_age( calc, age );
    const CalcAccess::Shown shown = CalcAccess::shown( calc );
    BOOST_CHECK_MESSAGE( shown.result.empty() && !shown.error.empty(), "'" << age << "' gave '" << shown.result << "'" );
    BOOST_CHECK_EQUAL( CalcAccess::age( calc ), age );

    // Something else about the peaks changing must not make the text into the default age either
    fixture.m_interspec->peakModel()->addPeaks( { source_peak("Cs137 661.657 keV",661.66) } );
    BOOST_CHECK_EQUAL( CalcAccess::age( calc ), age );
    BOOST_CHECK( !CalcAccess::shown( calc ).error.empty() );
    fixture.m_interspec->peakModel()->setPeaks( vector<PeakDef>{ source_peak("Th232 583.187 keV",583.19) } );
  }

  // No age is entered: the default is used, and shown
  CalcAccess::enter_age( calc, "" );
  BOOST_CHECK_CLOSE( PhysicalUnits::stringToTimeDuration( CalcAccess::age( calc ) ), default_age, 0.1 );
  BOOST_CHECK( !CalcAccess::shown( calc ).result.empty() );

  // Ages in URLs
  const string url = "V=1&E=583.19&N=Th232&DIST=1 m&GEOM=Point";
  calc.handleAppUrl( url + "&AGE=0.5 half-lives" );
  BOOST_CHECK_CLOSE( CalcAccess::input( calc ).age, 0.5*th232->halfLife, 0.01 );

  calc.handleAppUrl( url + "&AGE=1,0 y" );
  BOOST_CHECK( CalcAccess::shown( calc ).result.empty() );
  BOOST_CHECK( !CalcAccess::shown( calc ).error.empty() );

  calc.handleAppUrl( url );
  BOOST_CHECK_CLOSE( PhysicalUnits::stringToTimeDuration( CalcAccess::age( calc ) ), default_age, 0.1 );
  BOOST_CHECK( !CalcAccess::shown( calc ).result.empty() );
  BOOST_CHECK( fixture.m_messages.empty() );
}//BOOST_AUTO_TEST_CASE( SimpleActivityCalc_Age )


/** The age can be entered with the units of the user's language, as in the other tools; and what is saved, or is in a link, can be read in
 any language. */
BOOST_AUTO_TEST_CASE( SimpleActivityCalc_LocalizedAge )
{
  set_data_dir();
  const SandiaDecay::Nuclide * const th232 = DecayDataBaseServer::database()->nuclide( "Th232" );
  BOOST_REQUIRE( th232 );
  const double year = PhysicalUnits::year, day = PhysicalUnits::day, hl = th232->halfLife, default_age = PeakDef::defaultDecayTime( th232 );

  struct Language{ string locale; vector<pair<string,double>> ages; };
  const vector<Language> languages{
    { "fr", { {"5 ans", 5.0*year}, {"1.5 an", 1.5*year}, {"400 jours", 400.0*day}, {"2 ans 3 j", 2.0*year + 3.0*day}, {"0.5 demi-vie", 0.5*hl} } },
    { "es", { {"5 a\xC3\xB1os", 5.0*year}, {"30 d\xC3\xAD" "as", 30.0*day}, {"0.5 vida media", 0.5*hl} } },
    { "ru", { {"5 \xD0\xBB\xD0\xB5\xD1\x82", 5.0*year} } },
    { "ja", { {"5\xE5\xB9\xB4", 5.0*year} } },
    { "id", { {"5 tahun", 5.0*year}, {"3 hari", 3.0*day} } }
  };

  for( const Language &language : languages )
  {
    CalcFixture fixture( far_field_detector(), { source_peak("Th232 583.187 keV",583.19) }, language.locale );
    SimpleActivityCalc &calc = *fixture.m_calc;

    // The age that is used, or a negative number if there is an error
    const auto used_age = [&calc]() -> double {
      try
      {
        return CalcAccess::input( calc ).age;
      }catch( std::exception & )
      {
      }
      return -1.0;
    };//used_age

    vector<pair<string,double>> ages = language.ages;
    for( const pair<string,double> &english : vector<pair<string,double>>{ {"5 y", 5.0*year}, {"2 years 3 days", 2.0*year + 3.0*day}, {"1E-9 hl", 1.0E-9*hl} } )
      ages.push_back( english );

    for( const pair<string,double> &age : ages )
    {
      BOOST_TEST_CONTEXT( "Age '" << age.first << "', in '" << language.locale << "'" )
      {
        CalcAccess::enter_age( calc, age.first );
        BOOST_CHECK( CalcAccess::age_is_marked_valid( calc ) );
        BOOST_CHECK_EQUAL( CalcAccess::age( calc ), age.first );
        const CalcAccess::Shown shown = CalcAccess::shown( calc );
        BOOST_CHECK_MESSAGE( shown.error.empty() && !shown.result.empty(), "error '" << shown.error << "'" );
        BOOST_CHECK_CLOSE( used_age(), age.second, 0.01 );

        // A link, and a saved state, are in English, whatever the language of the one who made them
        const string url = calc.encodeStateToUrl();
        const size_t age_pos = url.find( "&AGE=" );
        BOOST_REQUIRE_MESSAGE( age_pos != string::npos, url );
        const string url_age = url.substr( age_pos + 5, url.find( '&', age_pos + 5 ) - age_pos - 5 );

        rapidxml::xml_document<char> doc;
        rapidxml::xml_node<char> * const root = doc.allocate_node( rapidxml::node_element, "root" );
        doc.append_node( root );
        calc.currentState()->serialize( root );
        const rapidxml::xml_node<char> * const state_node = XML_FIRST_NODE( root, "SimpleActivityCalcState" );
        BOOST_REQUIRE( state_node && XML_FIRST_NODE( state_node, "NuclideAgeStr" ) );
        const string xml_age = SpecUtils::xml_value_str( XML_FIRST_NODE( state_node, "NuclideAgeStr" ) );

        for( const string &saved : { url_age, xml_age } )
        {
          double english = -1.0;
          try{ english = PhysicalUnits::stringToTimeDurationPossibleHalfLife( saved, hl ); }catch( std::exception & ){}
          BOOST_CHECK_MESSAGE( fabs(english - age.second) <= 1.0E-4*age.second, "'" << saved << "' is saved, which is not an age in English" );
        }

        // Both can be loaded in this language
        CalcAccess::enter_age( calc, "1 y" );
        BOOST_CHECK_NO_THROW( calc.handleAppUrl( url ) );
        BOOST_CHECK_CLOSE( used_age(), age.second, 0.01 );
        SimpleActivityCalcState from_xml;
        BOOST_REQUIRE_NO_THROW( from_xml.deSerialize( state_node ) );
        CalcAccess::enter_age( calc, "1 y" );
        calc.setState( from_xml );
        BOOST_CHECK_CLOSE( used_age(), age.second, 0.01 );
      }//BOOST_TEST_CONTEXT
    }//for( loop over ages )

    // A link with the text of this language, from someone who typed it in
    for( const pair<string,double> &age : language.ages )
    {
      BOOST_CHECK_NO_THROW( calc.handleAppUrl( "V=1&E=583.19&N=Th232&DIST=1 m&GEOM=Point&AGE=" + age.first ) );
      const double used = used_age();
      BOOST_CHECK_MESSAGE( fabs(used - age.second) <= 1.0E-4*age.second, "A link with '" << age.first << "' gave " << used/year << " years" );
    }

    // The default age that is filled in is in the language of the user
    CalcAccess::enter_age( calc, "" );
    BOOST_CHECK_EQUAL( CalcAccess::age( calc ), PhysicalUnitsLocalized::printToBestTimeUnits( default_age ) );
    BOOST_CHECK_CLOSE( used_age(), default_age, 0.1 );
    BOOST_CHECK( !CalcAccess::shown( calc ).result.empty() );

    // What is no age in any language still gives the error
    for( const string &bad : { "1 yeer", "5", "abc", "-5 y" } )
    {
      CalcAccess::enter_age( calc, bad );
      BOOST_CHECK_MESSAGE( CalcAccess::shown( calc ).result.empty() && !CalcAccess::shown( calc ).error.empty(), "'" << bad << "' was accepted" );
      BOOST_CHECK_EQUAL( CalcAccess::age( calc ), bad );
    }
  }//for( loop over languages )
}//BOOST_AUTO_TEST_CASE( SimpleActivityCalc_LocalizedAge )


/** In English, the text of an age is saved exactly as it was entered. */
BOOST_AUTO_TEST_CASE( SimpleActivityCalc_EnglishAgeIsSavedAsEntered )
{
  set_data_dir();
  CalcFixture fixture( far_field_detector(), { source_peak("Th232 583.187 keV",583.19) } );
  SimpleActivityCalc &calc = *fixture.m_calc;
  for( const string age : { "5 y", "2.50 years", "0.5 half-lives", "400 d 12 h", "1 yeer" } )
  {
    CalcAccess::enter_age( calc, age );
    BOOST_CHECK_EQUAL( calc.currentState()->nuclideAgeStr, age );
    BOOST_CHECK_MESSAGE( (calc.encodeStateToUrl() + "&").find( "&AGE=" + age + "&" ) != string::npos, calc.encodeStateToUrl() );
  }
}//BOOST_AUTO_TEST_CASE( SimpleActivityCalc_EnglishAgeIsSavedAsEntered )


/** If no counts are expected in the peak whatever the activity is, there is no answer. */
BOOST_AUTO_TEST_CASE( SimpleActivityCalc_NoCountsExpected )
{
  set_data_dir();

  for( const auto &[source, energy, zero_is_valid] : vector<tuple<string,double,bool>>{ {"Th232 583.187 keV", 583.19, false},
                                             {"Ra226 609.312 keV", 609.31, false}, {"Mo99 140.511 keV", 140.51, true} } )
  {
    CalcFixture fixture( far_field_detector(), { source_peak(source,energy) } );
    BOOST_CHECK( !CalcAccess::shown( *fixture.m_calc ).result.empty() );

    for( const string &age : { "0", "0 s", "0 y" } )
    {
      CalcAccess::enter_age( *fixture.m_calc, age );
      const CalcAccess::Shown shown = CalcAccess::shown( *fixture.m_calc );
      BOOST_CHECK_MESSAGE( shown.result.empty() != zero_is_valid, source << ", " << age << ": '" << shown.result << "'" );
      BOOST_CHECK_MESSAGE( shown.error.empty() == zero_is_valid, source << ", " << age << ": '" << shown.error << "'" );
    }
  }//for( loop over sources )

  // Sources that are fit in other ways
  {
    CalcFixture fixture( far_field_detector(), { source_peak("Th232 583.187 keV",583.19) } );
    for( const string &setup : { "Trace-source&MAT=Fe (iron)&THICK=1 cm", "Plane", "Self-attenuating&MAT=Th (thorium)&THICK=1 cm" } )
    {
      const string url = "V=1&E=583.19&N=Th232&DIST=2 m&GEOM=" + setup;
      fixture.m_calc->handleAppUrl( url + "&AGE=3 y" );
      BOOST_CHECK_MESSAGE( !CalcAccess::shown( *fixture.m_calc ).result.empty(), setup << ": '" << CalcAccess::shown( *fixture.m_calc ).error << "'" );
      BOOST_CHECK_EQUAL( SimpleActivityCalc::to_str( fixture.m_calc->currentState()->geometryType ), setup.substr( 0, setup.find('&') ) );
      fixture.m_calc->handleAppUrl( url + "&AGE=0 y" );
      BOOST_CHECK_MESSAGE( CalcAccess::shown( *fixture.m_calc ).result.empty(), setup << ": '" << CalcAccess::shown( *fixture.m_calc ).result << "'" );
    }
  }

  // So much shielding that practically nothing gets through, but not so much that it does not matter
  {
    CalcFixture fixture( far_field_detector(), { source_peak("Cs137 661.657 keV",661.66) } );
    const string url = "V=1&E=661.66&N=Cs137&DIST=5 m&GEOM=Point&MAT=Pb (lead)&THICK=";
    fixture.m_calc->handleAppUrl( url + "10 cm" );
    BOOST_CHECK( !CalcAccess::shown( *fixture.m_calc ).result.empty() );
    fixture.m_calc->handleAppUrl( url + "50 cm" );
    BOOST_CHECK_MESSAGE( CalcAccess::shown( *fixture.m_calc ).result.empty(), CalcAccess::shown( *fixture.m_calc ).result );
  }

  // An efficiency of zero
  auto detector = make_shared<DetectorPeakResponse>();
  detector->setIntrinsicEfficiencyFormula( "x > 600 ? 0.2 : 0", 5.0f*PhysicalUnits::cm, PhysicalUnits::keV, 0.0f, 0.0f,
                                           DetectorPeakResponse::EffGeometryType::FarFieldIntrinsic );
  CalcFixture fixture( detector, { source_peak("Ba133 356.013 keV",356.01) } );
  const CalcAccess::Shown shown = CalcAccess::shown( *fixture.m_calc );
  BOOST_CHECK_MESSAGE( shown.result.empty() && !shown.error.empty(), "Zero efficiency gave '" << shown.result << "'" );
}//BOOST_AUTO_TEST_CASE( SimpleActivityCalc_NoCountsExpected )


/** The shielding is on screen for fixed-geometry detectors too, so must be used. */
BOOST_AUTO_TEST_CASE( SimpleActivityCalc_FixedGeometryShielding )
{
  set_data_dir();

  CalcFixture fixture( fixed_geometry_detector().drf, { source_peak("Cs137 661.657 keV",661.66) } );
  SimpleActivityCalc &calc = *fixture.m_calc;

  const string url = "V=1&E=661.66&N=Cs137&GEOM=Point";
  calc.handleAppUrl( url );
  const double unshielded = CalcAccess::calculate( calc ).activity;

  const shared_ptr<const Material> lead = MaterialDB::instance()->material( "Pb (lead)" );
  BOOST_REQUIRE( lead );
  const double lead_ad = lead->density * PhysicalUnits::cm3 / PhysicalUnits::g;

  for( const double thickness : { 1.0, 5.0 } )
  {
    const double mu = GammaInteractionCalc::transmition_coefficient_material( lead.get(), 661.657f, 1.0*PhysicalUnits::cm );

    calc.handleAppUrl( url + "&MAT=Pb (lead)&THICK=" + to_string(thickness) + " cm" );
    BOOST_CHECK_CLOSE( std::log( CalcAccess::calculate( calc ).activity / unshielded ), mu*thickness, 3.0 );
    BOOST_CHECK( !CalcAccess::shown( calc ).result.empty() );

    calc.handleAppUrl( url + "&AN=82&AD=" + to_string(lead_ad*thickness) );
    BOOST_CHECK_CLOSE( std::log( CalcAccess::calculate( calc ).activity / unshielded ), mu*thickness, 3.0 );
    BOOST_CHECK( !CalcAccess::shown( calc ).result.empty() );
  }

  calc.handleAppUrl( url );
  BOOST_CHECK_CLOSE( CalcAccess::calculate( calc ).activity, unshielded, 1.0E-4 );
  BOOST_CHECK( fixture.m_messages.empty() );
}//BOOST_AUTO_TEST_CASE( SimpleActivityCalc_FixedGeometryShielding )


/** Of peaks that are close to each other, the one of the state must be selected. */
BOOST_AUTO_TEST_CASE( SimpleActivityCalc_PeakOfState )
{
  set_data_dir();

  CalcFixture fixture( far_field_detector(), { source_peak("U235 185.715 keV",185.72), source_peak("Ra226 186.211 keV",186.21),
                                               source_peak("Cs137 661.657 keV",661.66) } );
  SimpleActivityCalc &calc = *fixture.m_calc;
  const string rest = "&AGE=20 y&DIST=2 m&GEOM=Point";

  for( const auto &[energy, nuclide] : vector<pair<string,string>>{ {"186.21","Ra226"}, {"185.72","U235"}, {"661.66","Cs137"},
                                      {"186.00","U235"}, {"185.90","Ra226"} } )  //the last two: slightly different fits of the peaks
  {
    calc.handleAppUrl( "V=1&E=" + energy + "&N=" + nuclide + rest );
    BOOST_CHECK_EQUAL( calc.currentState()->nuclideName, nuclide );
  }
  BOOST_CHECK( fixture.m_messages.empty() );

  // Just an energy, like from the right-click menu of the spectrum
  calc.setPeakFromEnergy( 186.21 );
  BOOST_CHECK_EQUAL( calc.currentState()->nuclideName, "Ra226" );
  calc.setPeakFromEnergy( 185.72 );
  BOOST_CHECK_EQUAL( calc.currentState()->nuclideName, "U235" );

  // The user has to be told if the peak is not there, or is of something else
  calc.setPeakFromEnergy( 661.66 );
  calc.handleAppUrl( "V=1&E=1001.03&N=U238" + rest );
  BOOST_REQUIRE_EQUAL( fixture.m_messages.size(), 1 );
  BOOST_CHECK_MESSAGE( (fixture.m_messages[0].find("U238") != string::npos) && (fixture.m_messages[0].find("1001.03") != string::npos),
                       fixture.m_messages[0] );
  BOOST_CHECK_EQUAL( calc.currentState()->distanceStr, "2 m" );
  BOOST_CHECK_EQUAL( calc.currentState()->nuclideName, "Cs137" );  //the one that was selected

  calc.handleAppUrl( "V=1&E=661.62&N=Ag110m" + rest );
  BOOST_CHECK_EQUAL( fixture.m_messages.size(), 2 );
  BOOST_CHECK_EQUAL( calc.currentState()->nuclideName, "Cs137" );

  // A shielding that is not known must not be left out without saying so
  calc.handleAppUrl( "V=1&E=661.66&N=Cs137&DIST=2 m&GEOM=Point&MAT=MyLabSteel&THICK=2 cm" );
  BOOST_REQUIRE_EQUAL( fixture.m_messages.size(), 3 );
  BOOST_CHECK_MESSAGE( fixture.m_messages[2].find("MyLabSteel") != string::npos, fixture.m_messages[2] );
}//BOOST_AUTO_TEST_CASE( SimpleActivityCalc_PeakOfState )


/** The peak that is selected, and its age, must stay when the list of peaks is made again; and an age must not be used for another nuclide. */
BOOST_AUTO_TEST_CASE( SimpleActivityCalc_KeepSelectedPeak )
{
  set_data_dir();

  // The peak selected when the list is just filled, is the first one
  const vector<PeakDef> peaks = { source_peak("Ra226 351.932 keV",351.93), source_peak("Th232 583.187 keV",583.19),
                                  source_peak("Cs137 661.657 keV",661.66), source_peak("Co60 1332.492 keV",1332.49) };

  const auto default_age = []( const string &nuclide ){
    const SandiaDecay::Nuclide * const nuc = DecayDataBaseServer::database()->nuclide( nuclide );
    return PhysicalUnits::printToBestTimeUnits( PeakDef::ageSetNotAllowed(nuc) ? AgeSensitivity::fixed_age(nuc)
                                                                               : PeakDef::defaultDecayTime(nuc) );
  };

  // The age to enter; if empty, then the one that is filled in
  for( const auto &[nuclide, energy, age] : vector<tuple<string,double,string>>{ {"Th232",583.19,"1 y"}, {"Th232",583.19,""},
                                                       {"Cs137",661.66,""}, {"Co60",1332.49,""}, {"Ra226",351.93,"3 y"} } )
  {
    BOOST_TEST_CONTEXT( nuclide << ", age '" << age << "'" )
    {
      CalcFixture fixture( far_field_detector(), peaks );
      SimpleActivityCalc &calc = *fixture.m_calc;
      calc.setPeakFromEnergy( energy );
      if( !age.empty() )
        CalcAccess::enter_age( calc, age );

      const string age_before = CalcAccess::age( calc ), result_before = CalcAccess::shown( calc ).result;
      BOOST_REQUIRE_EQUAL( calc.currentState()->nuclideName, nuclide );
      BOOST_REQUIRE( !age_before.empty() && !result_before.empty() );

      const auto check_same = [&]( const string &after ){
        BOOST_TEST_CONTEXT( after )
        {
          BOOST_CHECK_EQUAL( calc.currentState()->nuclideName, nuclide );
          BOOST_CHECK_EQUAL( CalcAccess::age( calc ), age_before );
          BOOST_CHECK_EQUAL( CalcAccess::shown( calc ).result, result_before );
        }
      };

      // A URL for a peak that isnt there, with everything but the age and peak like it is now
      calc.handleAppUrl( "V=1&E=1001.03&N=U238&AGE=7 y&GEOM=Point&DIST=" + calc.currentState()->distanceStr );
      BOOST_CHECK_EQUAL( fixture.m_messages.size(), 1 );
      check_same( "URL for another peak" );

      // The user can still go to another peak, which then has its own age
      const string other = (nuclide == "Ra226") ? "Th232" : "Ra226";
      calc.setPeakFromEnergy( (nuclide == "Ra226") ? 583.19 : 351.93 );
      BOOST_CHECK_EQUAL( calc.currentState()->nuclideName, other );
      BOOST_CHECK_EQUAL( CalcAccess::age( calc ), default_age( other ) );
      calc.handleAppUrl( "V=1&GEOM=Point&E=" + SpecUtils::printCompact(energy, 6) + "&N=" + nuclide + "&AGE=" + age_before
                         + "&DIST=" + calc.currentState()->distanceStr );
      check_same( "URL for the peak" );

      const string path = SpecUtils::append_path( InterSpec::staticDataDirectory(),
                                  "reference_spectra/Common_Field_Nuclides/Detective X/Br82_Unshielded.txt" );
      auto background = make_shared<SpecMeas>();
      BOOST_REQUIRE( background->load_file( path, SpecUtils::ParserType::Auto, path ) );
      fixture.m_interspec->setSpectrum( background, { *begin(background->sample_numbers()) }, SpecUtils::SpectrumType::Background, {} );
      check_same( "background loaded" );

      fixture.m_interspec->setSpectrum( nullptr, {}, SpecUtils::SpectrumType::Background, {} );
      check_same( "background closed" );

      // When the peak of the calculator is gone, another one is used, but not with the age of the one that is gone
      vector<PeakDef> others;
      for( const PeakDef &peak : peaks )
      {
        if( peak.parentNuclide()->symbol != nuclide )
          others.push_back( peak );
      }
      fixture.m_interspec->peakModel()->setPeaks( others );
      const string now = calc.currentState()->nuclideName;
      BOOST_CHECK( !now.empty() && (now != nuclide) );
      BOOST_CHECK_EQUAL( CalcAccess::age( calc ), default_age( now ) );
      BOOST_CHECK( !CalcAccess::shown( calc ).result.empty() );
    }//BOOST_TEST_CONTEXT
  }//for( loop over peaks to select )

  // The same, for when just the peak is removed
  CalcFixture fixture( far_field_detector(), peaks );
  SimpleActivityCalc &calc = *fixture.m_calc;
  calc.setPeakFromEnergy( 583.19 );
  CalcAccess::enter_age( calc, "1 y" );
  const shared_ptr<const PeakDef> th232_peak = fixture.m_interspec->peakModel()->nearestPeak( 583.19 );
  BOOST_REQUIRE( th232_peak );
  fixture.m_interspec->peakModel()->removePeak( th232_peak );
  BOOST_CHECK_EQUAL( calc.currentState()->nuclideName, "Cs137" );
  BOOST_CHECK_EQUAL( CalcAccess::age( calc ), default_age("Cs137") );
}//BOOST_AUTO_TEST_CASE( SimpleActivityCalc_KeepSelectedPeak )


/** The uncertainty of the efficiency at the energy of the peak must be used, not whether there is one at 661.7 keV. */
BOOST_AUTO_TEST_CASE( SimpleActivityCalc_EfficiencyUncertainty )
{
  set_data_dir();

  const DetectorPeakResponse::EccParseResult ecc = fixed_geometry_detector();
  BOOST_REQUIRE( !ecc.uncertEnergies.empty() );

  // With uncertainties at all energies, only at low ones, and only at high ones
  for( const auto &[lower, upper] : vector<pair<float,float>>{ {0.0f, 1.0E6f}, {0.0f, 200.0f}, {500.0f, 1.0E6f} } )
  {
    vector<float> fractions( ecc.uncertEnergies.size(), 0.0f );
    for( size_t i = 0; i < fractions.size(); ++i )
      fractions[i] = ((ecc.uncertEnergies[i] >= lower) && (ecc.uncertEnergies[i] <= upper)) ? 0.1f : 0.0f;

    auto detector = make_shared<DetectorPeakResponse>( *ecc.drf );
    detector->setEfficiencyUncert( DetectorEfficiencyUncert::fromCorrelatedPlusDiagonal( ecc.uncertEnergies, fractions,
                       vector<float>( fractions.size(), 0.0f ), DetectorEfficiencyUncert::sm_fullyCorrelatedLength ) );

    for( const auto &[source, energy] : vector<pair<string,double>>{ {"Cd109 88.03 keV", 88.03}, {"Cs137 661.657 keV", 661.66} } )
    {
      const vector<double> covariance = detector->efficiencyFracCovariance( { energy } );
      BOOST_REQUIRE_EQUAL( covariance.size(), 1 );
      const double eff_uncert = std::sqrt( covariance[0] );
      BOOST_CHECK_SMALL( eff_uncert - (((energy >= lower) && (energy <= upper)) ? 0.1 : 0.0), 0.01 );

      CalcFixture fixture( make_shared<DetectorPeakResponse>( *detector ), { source_peak( source, energy ) } );
      const SimpleActivityCalcResult result = CalcAccess::calculate( *fixture.m_calc );
      BOOST_TEST_CONTEXT( source << ", uncertainties from " << lower << " to " << upper << " keV" )
      {
        BOOST_CHECK_CLOSE( result.activityUncertainty / result.activity, std::sqrt( 0.01*0.01 + covariance[0] ), 2.0 );
        BOOST_CHECK_EQUAL( result.drfUncertUsed == ShieldingSourceFitCalc::DrfUncertUsed::None, eff_uncert == 0.0 );
      }
    }//for( loop over peaks )
  }//for( loop over where there are uncertainties )
}//BOOST_AUTO_TEST_CASE( SimpleActivityCalc_EfficiencyUncertainty )


/** The calculator must stay at the selected peak, with the age of the user, when that peak is edited or fit again. */
BOOST_AUTO_TEST_CASE( SimpleActivityCalc_SelectedPeakIsEdited )
{
  set_data_dir();

  const vector<PeakDef> peaks = { source_peak("Ra226 351.932 keV",351.93), source_peak("Th232 583.187 keV",583.19),
                                  source_peak("Cs137 661.657 keV",661.66) };

  for( const string &how : { "updatePeak", "updatePeaks", "removePeak", "setPeaks" } )
  {
    BOOST_TEST_CONTEXT( how )
    {
      CalcFixture fixture( far_field_detector(), peaks );
      SimpleActivityCalc &calc = *fixture.m_calc;
      PeakModel &model = *fixture.m_interspec->peakModel();
      calc.setPeakFromEnergy( 583.19 );
      CalcAccess::enter_age( calc, "1 y" );
      BOOST_REQUIRE_EQUAL( calc.currentState()->nuclideName, "Th232" );
      const double activity_before = CalcAccess::calculate( calc ).activity;

      const shared_ptr<const PeakDef> original = model.nearestPeak( 583.19 );
      BOOST_REQUIRE( original && original->parentNuclide() && (original->parentNuclide()->symbol == "Th232") );
      PeakDef edited = *original;
      edited.setAmplitude( 2.0*original->amplitude() );
      edited.setMean( original->mean() + 0.02 );

      if( how == "updatePeak" )  //the right-click menu of the spectrum
      {
        model.updatePeak( original, edited );
      }else if( how == "updatePeaks" )  //the Peak Editor
      {
        model.updatePeaks( { original }, { edited } );
      }else if( how == "removePeak" )  //other places, like fitting a changed peak again
      {
        model.removePeak( original );
        model.addNewPeak( edited );
      }else
      {
        model.setPeaks( vector<PeakDef>{ peaks[0], edited, peaks[2] } );
      }

      BOOST_CHECK_EQUAL( calc.currentState()->nuclideName, "Th232" );
      BOOST_CHECK_EQUAL( CalcAccess::age( calc ), "1 y" );
      BOOST_CHECK_CLOSE( CalcAccess::calculate( calc ).activity, 2.0*activity_before, 0.5 );
    }//BOOST_TEST_CONTEXT
  }//for( loop over ways to change the peak )
}//BOOST_AUTO_TEST_CASE( SimpleActivityCalc_SelectedPeakIsEdited )


/** The activity has to say what it is per, if the detector response is for an activity per area or mass, as in the other tools. */
BOOST_AUTO_TEST_CASE( SimpleActivityCalc_FixedGeometryUnits )
{
  set_data_dir();

  using GeomType = DetectorPeakResponse::EffGeometryType;
  const shared_ptr<DetectorPeakResponse> total = fixed_geometry_detector().drf;

  for( const auto &[type, unit] : vector<pair<GeomType,string>>{ {GeomType::FixedGeomTotalAct,""}, {GeomType::FixedGeomActPerCm2,"/cm"},
                                               {GeomType::FixedGeomActPerM2,"/m"}, {GeomType::FixedGeomActPerGram,"/g"} } )
  {
    CalcFixture fixture( total->reinterpretAsFixedGeom( type ), { source_peak("Cs137 661.657 keV",661.66) } );
    const CalcAccess::Shown shown = CalcAccess::shown( *fixture.m_calc );
    const string activity = shown.result.substr( 0, shown.result.find("DrfUncertNote") );
    BOOST_TEST_MESSAGE( "Geometry type " << static_cast<int>(type) << ": '" << activity << "', error '" << shown.error << "'" );
    BOOST_CHECK( shown.error.empty() && !activity.empty() );
    for( const string &other : { "/cm", "/m", "/g" } )
      BOOST_CHECK_MESSAGE( (activity.find(other) != string::npos) == (other == unit), "'" << unit << "' gave '" << activity << "'" );
  }

  // The activity per area of an infinite plane has to be in the units the user chose, too
  for( const bool use_bq : { true, false } )
  {
    CalcFixture fixture( far_field_detector(), { source_peak("Cs137 661.657 keV",661.66) } );
    UserPreferences::setPreferenceValue<bool>( "DisplayBecquerel", use_bq, fixture.m_interspec );
    fixture.m_calc->handleAppUrl( "V=1&E=661.66&N=Cs137&DIST=1 m&GEOM=Plane" );
    const string result = CalcAccess::shown( *fixture.m_calc ).result;
    BOOST_CHECK_MESSAGE( (result.find("Act/cm") != string::npos) && ((result.find("Bq") != string::npos) == use_bq)
                         && ((result.find("Ci") == string::npos) == use_bq), result );
  }
}//BOOST_AUTO_TEST_CASE( SimpleActivityCalc_FixedGeometryUnits )


/** The distance is not shown or used for fixed-geometry detectors, so there must not be an error about it. */
BOOST_AUTO_TEST_CASE( SimpleActivityCalc_FixedGeometryIgnoresDistance )
{
  set_data_dir();

  CalcFixture fixture( far_field_detector(), { source_peak("Cs137 661.657 keV",661.66) } );
  SimpleActivityCalc &calc = *fixture.m_calc;
  BOOST_CHECK( !CalcAccess::shown( calc ).result.empty() );

  CalcAccess::enter_distance( calc, "1 mm m" );
  BOOST_CHECK( CalcAccess::shown( calc ).result.empty() );
  BOOST_CHECK( !CalcAccess::shown( calc ).error.empty() );

  fixture.m_interspec->detectorChanged().emit( fixed_geometry_detector().drf );
  BOOST_REQUIRE( CalcAccess::input( calc ).detector->isFixedGeometry() );
  BOOST_CHECK_MESSAGE( CalcAccess::shown( calc ).error.empty(), CalcAccess::shown( calc ).error );
  BOOST_CHECK( !CalcAccess::shown( calc ).result.empty() );
}//BOOST_AUTO_TEST_CASE( SimpleActivityCalc_FixedGeometryIgnoresDistance )


/** The result has to be on screen again once there is a peak again. */
BOOST_AUTO_TEST_CASE( SimpleActivityCalc_ResultIsShownAgain )
{
  set_data_dir();

  const PeakDef peak = source_peak( "Cs137 661.657 keV", 661.66 );

  {
    CalcFixture fixture( far_field_detector(), { peak } );
    SimpleActivityCalc &calc = *fixture.m_calc;
    BOOST_CHECK( !CalcAccess::shown( calc ).result.empty() && CalcAccess::result_is_visible( calc ) );

    // The only peak is edited, and so replaced
    PeakModel &model = *fixture.m_interspec->peakModel();
    PeakDef edited = peak;
    edited.setAmplitude( 2.0E4 );
    model.updatePeak( model.nearestPeak( 661.66 ), edited );
    BOOST_CHECK( !CalcAccess::shown( calc ).result.empty() );
    BOOST_CHECK( CalcAccess::result_is_visible( calc ) );

    // There is no peak for a while
    model.setPeaks( vector<PeakDef>{} );
    BOOST_CHECK( CalcAccess::shown( calc ).result.empty() && !CalcAccess::shown( calc ).error.empty() );
    model.addPeaks( { peak } );
    BOOST_CHECK( !CalcAccess::shown( calc ).result.empty() );
    BOOST_CHECK( CalcAccess::result_is_visible( calc ) );
  }

  // The tool is opened before there are peaks
  CalcFixture fixture( far_field_detector(), {} );
  fixture.m_interspec->peakModel()->addPeaks( { peak } );
  BOOST_CHECK( !CalcAccess::shown( *fixture.m_calc ).result.empty() );
  BOOST_CHECK( CalcAccess::result_is_visible( *fixture.m_calc ) );
}//BOOST_AUTO_TEST_CASE( SimpleActivityCalc_ResultIsShownAgain )


/** The counts of a self-attenuating source are limited by its attenuation and the distance, so may not be able to give those of the peak. */
BOOST_AUTO_TEST_CASE( SimpleActivityCalc_SelfAttenuatingManyCounts )
{
  set_data_dir();

  for( const auto &[amplitude, is_possible] : vector<pair<double,bool>>{ {1.0E2,true}, {1.0E3,true}, {1.0E4,true}, {1.0E5,true}, {1.0E6,true},
                                                                         {1.0E8,false}, {1.0E10,false} } )
  {
    PeakDef peak = source_peak( "U235 185.715 keV", 185.72 );
    peak.setAmplitude( amplitude );
    peak.setAmplitudeUncert( std::sqrt(amplitude) );
    CalcFixture fixture( far_field_detector(), { peak } );
    SimpleActivityCalc &calc = *fixture.m_calc;
    calc.handleAppUrl( "V=1&E=185.72&N=U235&DIST=1 m&GEOM=Self-attenuating&MAT=U (uranium)&THICK=1 cm" );
    BOOST_REQUIRE_EQUAL( SimpleActivityCalc::to_str( calc.currentState()->geometryType ), "Self-attenuating" );
    const CalcAccess::Shown shown = CalcAccess::shown( calc );
    BOOST_TEST_MESSAGE( amplitude << " counts: '" << shown.result << "', error '" << shown.error << "'" );
    BOOST_CHECK_MESSAGE( shown.result.empty() != is_possible, amplitude << " counts gave '" << shown.result << "'" );
    BOOST_CHECK_MESSAGE( shown.error.empty() == is_possible, amplitude << " counts gave the error '" << shown.error << "'" );
    BOOST_CHECK_EQUAL( shown.result.find("Source radius: ") != string::npos, is_possible );
  }

  // A sphere with a radius of about 24 cm, and so 2 Ci, gives these counts; not one that nearly touches the detector, with 171 Ci
  PeakDef peak = source_peak( "U235 185.715 keV", 185.72 );
  peak.setAmplitude( 3.0E6 );
  peak.setAmplitudeUncert( std::sqrt(3.0E6) );
  CalcFixture fixture( far_field_detector(), { peak } );
  fixture.m_calc->handleAppUrl( "V=1&E=185.72&N=U235&DIST=1 m&GEOM=Self-attenuating&MAT=U (uranium)&THICK=1 cm" );
  const SimpleActivityCalcResult result = SimpleActivityCalc::performCalculation( CalcAccess::input( *fixture.m_calc ) );
  BOOST_CHECK_MESSAGE( !result.successful || (result.activity < 5.0*PhysicalUnits::curie),
                       "3E6 counts gave " << result.activity/PhysicalUnits::curie << " Ci" );
}//BOOST_AUTO_TEST_CASE( SimpleActivityCalc_SelfAttenuatingManyCounts )


/** While the thickness is blank, or not finished, there must not be an exception, which would leave the old result on screen. */
BOOST_AUTO_TEST_CASE( SimpleActivityCalc_IncompleteShieldingThickness )
{
  set_data_dir();

  CalcFixture fixture( far_field_detector(), { source_peak("Cs137 661.657 keV",661.66) } );
  SimpleActivityCalc &calc = *fixture.m_calc;
  for( const char *text : { "", "1 c" } )
  {
    BOOST_TEST_CONTEXT( "Thickness '" << text << "'" )
    {
      calc.handleAppUrl( "V=1&E=661.66&N=Cs137&DIST=1 m&GEOM=Point&MAT=Fe (iron)&THICK=1 cm" );
      BOOST_CHECK( !CalcAccess::shown( calc ).result.empty() );
      BOOST_CHECK_NO_THROW( CalcAccess::enter_shielding_thickness( calc, text ) );
      BOOST_CHECK_NO_THROW( calc.currentState() );
      BOOST_CHECK_NO_THROW( calc.encodeStateToUrl() );
      BOOST_CHECK_NO_THROW( CalcAccess::enter_shielding_thickness( calc, "2 cm" ) );
      BOOST_CHECK( !CalcAccess::shown( calc ).result.empty() );
    }//BOOST_TEST_CONTEXT
  }//for( loop over thicknesses )
}//BOOST_AUTO_TEST_CASE( SimpleActivityCalc_IncompleteShieldingThickness )


/** With only one of the atomic number and areal density, there must not be an activity as if there were no shielding. */
BOOST_AUTO_TEST_CASE( SimpleActivityCalc_HalfEnteredGenericShielding )
{
  set_data_dir();

  // For a fixed-geometry detector there is only the point geometry
  for( const char * const geometry : { "Point", "Plane", "Fixed" } )
  {
    const bool is_fixed = (geometry == string("Fixed"));
    CalcFixture fixture( is_fixed ? fixed_geometry_detector().drf : far_field_detector(), { source_peak("Cs137 661.657 keV",661.66) } );
    SimpleActivityCalc &calc = *fixture.m_calc;
    const string url = "V=1&E=661.66&N=Cs137&DIST=1 m&GEOM=" + string(is_fixed ? "Point" : geometry);

    BOOST_TEST_CONTEXT( "Geometry " << geometry )
    {
      calc.handleAppUrl( url );
      const double unshielded = CalcAccess::calculate( calc ).activity;
      calc.handleAppUrl( url + "&AN=26&AD=10" );
      const double shielded = CalcAccess::calculate( calc ).activity;
      BOOST_CHECK_GT( shielded, 1.5*unshielded );

      for( const pair<string,string> &input : { pair<string,string>{ "", "10" }, pair<string,string>{ "26", "" } } )
      {
        CalcAccess::enter_generic_shielding( calc, input.first, input.second );
        const CalcAccess::Shown shown = CalcAccess::shown( calc );
        BOOST_CHECK_MESSAGE( shown.result.empty(), "'" << input.first << "' and '" << input.second << "' gave '" << shown.result << "'" );
        BOOST_CHECK_MESSAGE( shown.error.find("atomic number") != string::npos, "The error is '" << shown.error << "'" );
        BOOST_CHECK_NO_THROW( calc.currentState() );
        BOOST_CHECK_NO_THROW( calc.encodeStateToUrl() );

        CalcAccess::enter_generic_shielding( calc, "26", "10" );
        BOOST_CHECK( CalcAccess::shown( calc ).error.empty() );
        BOOST_CHECK_CLOSE( CalcAccess::calculate( calc ).activity, shielded, 1.0E-4 );
      }//for( loop over which of the two is blank )

      // These are no shielding
      for( const pair<string,string> &input : { pair<string,string>{ "", "" }, pair<string,string>{ "26", "0" }, pair<string,string>{ "", "0" } } )
      {
        CalcAccess::enter_generic_shielding( calc, input.first, input.second );
        BOOST_CHECK_EQUAL( CalcAccess::shown( calc ).error, "" );
        BOOST_CHECK_CLOSE( CalcAccess::calculate( calc ).activity, unshielded, 1.0E-4 );
      }
    }//BOOST_TEST_CONTEXT
  }//for( loop over geometries )
}//BOOST_AUTO_TEST_CASE( SimpleActivityCalc_HalfEnteredGenericShielding )


namespace
{
/** A sphere of a material that is its own source, seen by a detector. */
class SelfAttenuatingSphere
{
public:
  const SandiaDecay::Nuclide *m_nuclide = nullptr;
  shared_ptr<const Material> m_material;
  shared_ptr<DetectorPeakResponse> m_detector;
  shared_ptr<SpecUtils::Measurement> m_foreground;
  string m_source;
  double m_energy, m_distance;

  /** \param source Like "U235 185.715 keV" */
  SelfAttenuatingSphere( const string &source, const double energy, const string &material, const double distance )
    : m_source( source ), m_energy( energy ), m_distance( distance )
  {
    m_nuclide = DecayDataBaseServer::database()->nuclide( source.substr( 0, source.find(' ') ) );
    m_material = MaterialDB::instance()->material( material );
    BOOST_REQUIRE( m_nuclide && m_material );
    m_detector = far_field_detector();
    m_foreground = make_shared<SpecUtils::Measurement>();
    auto cal = make_shared<SpecUtils::EnergyCalibration>();
    cal->set_polynomial( 3000, {0.0f, 1.0f}, {} );
    m_foreground->set_gamma_counts( make_shared<vector<float>>( 3000, 10.0f ), 1000.0f, 1000.0f );
    m_foreground->set_energy_calibration( cal );
  }

  shared_ptr<PeakDef> peak( const double counts, const double uncert ) const
  {
    auto answer = make_shared<PeakDef>( source_peak( m_source, m_energy ) );
    answer->setAmplitude( counts );
    answer->setAmplitudeUncert( uncert );
    answer->useForShieldingSourceFit( true );
    return answer;
  }

  ShieldingSourceFitCalc::ShieldingInfo shielding( const double radius ) const
  {
    const SandiaDecay::Element * const element = DecayDataBaseServer::database()->element( m_nuclide->atomicNumber );
    ShieldingSourceFitCalc::ShieldingInfo info;
    info.m_geometry = GammaInteractionCalc::GeometryType::Spherical;
    info.m_isGenericMaterial = false;
    info.m_forFitting = true;
    info.m_material = m_material;
    info.m_dimensions[0] = radius;
    info.m_dimensions[1] = info.m_dimensions[2] = 0.0;
    info.m_fitDimensions[0] = true;
    info.m_fitDimensions[1] = info.m_fitDimensions[2] = false;
    info.m_nuclideFractions_[element].push_back( make_tuple( m_nuclide, 1.0, false ) );
    return info;
  }

  /** The model of the Activity/Shielding Fit, with its radius to be fit. */
  pair<shared_ptr<ShieldingSourceChi2Fcn>,ShieldingSourceFitCalc::FitParameters> model( const shared_ptr<const PeakDef> &peak, const double radius ) const
  {
    ShieldingSourceFitCalc::SourceFitDef source;
    source.nuclide = m_nuclide;
    source.activity = PhysicalUnits::curie;
    source.fitActivity = source.fitAge = false;
    source.age = 20.0*PhysicalUnits::year;
    source.ageDefiningNuc = nullptr;
    source.sourceType = ShieldingSourceFitCalc::ModelSourceType::Intrinsic;

    ShieldingSourceChi2Fcn::ShieldSourceInput input;
    input.config.options.multiple_nucs_contribute_to_peaks = true;
    input.config.options.attenuate_for_air = true;
    input.config.options.photopeak_cluster_sigma = 1.25;
    input.config.options.drf_uncert_method = ShieldingSourceFitCalc::DrfUncertaintyMethod::None;
    input.config.distance = m_distance;
    input.config.geometry = GammaInteractionCalc::GeometryType::Spherical;
    input.config.shieldings = { shielding( radius ) };
    input.config.sources = { source };
    input.detector = m_detector;
    input.foreground = m_foreground;
    input.foreground_peaks = { peak };
    input.background_sf = 1.0;
    return ShieldingSourceChi2Fcn::create( input );
  }//model(...)

  double counts( const double radius ) const
  {
    const auto fcn = model( peak( 1000.0, 30.0 ), radius );
    ShieldingSourceChi2Fcn::NucMixtureCache cache;
    return fcn.first->energy_chi_contributions( fcn.second.values(), {}, cache ).at( 0 ).expectedCounts;
  }

  double mass( const double radius ) const { return (4.0/3.0)*PhysicalUnits::pi*radius*radius*radius*m_material->density; }

  /** What the calculator gives. */
  SimpleActivityCalcResult calculate( const double counts, const double uncert ) const
  {
    SimpleActivityCalcInput input;
    input.peak = peak( counts, uncert );
    input.detector = m_detector;
    input.foreground = m_foreground;
    input.distance = m_distance;
    input.geometryType = SimpleActivityGeometryType::SelfAttenuating;
    input.age = 20.0*PhysicalUnits::year;
    input.shielding = { shielding( 1.0*PhysicalUnits::cm ) };
    input.shielding.front().m_forFitting = false;
    return SimpleActivityCalc::performCalculation( input );
  }

  /** What the Activity/Shielding Fit gives, if started at the radius. */
  shared_ptr<ShieldingSourceFitCalc::ModelFitResults> fit( const double counts, const double uncert, const double radius ) const
  {
    const auto fcn = model( peak( counts, uncert ), radius );
    auto results = make_shared<ShieldingSourceFitCalc::ModelFitResults>();
    ShieldingSourceFitCalc::fit_model( "", fcn.first, make_shared<ShieldingSourceFitCalc::FitParameters>( fcn.second ),
                                       make_shared<ShieldingSourceFitCalc::ModelFitProgress>(), [](){}, results, [](){} );
    BOOST_REQUIRE( results->successful == ShieldingSourceFitCalc::ModelFitResults::FitStatus::Final );
    return results;
  }
};//class SelfAttenuatingSphere
}//namespace


/** The calculator has to give back the sphere that gives the counts, as the Activity/Shielding Fit does, also if it is nearly the one that gives
 the most counts there can be (of larger ones, the surface gets too close to the detector).
 */
BOOST_AUTO_TEST_CASE( SimpleActivityCalc_SelfAttenuatingRadius )
{
  set_data_dir();

  // The radii with the most counts, which depend on the distance, material, and energy
  struct Case{ string source; double energy; string material; double distance_cm, max_radius_cm; vector<double> radii_cm; };
  const vector<Case> cases = {
    { "U235 185.715 keV", 185.715, "U (uranium)", 25.0, 22.413, { 0.03, 0.5, 5.0, 17.0, 20.0, 21.0, 21.5, 21.9, 22.2, 22.3 } },
    { "U235 185.715 keV", 185.715, "U (uranium)", 100.0, 96.078, { 0.1, 5.0, 50.0, 90.0, 95.0, 95.7 } },
    { "U238 1001.03 keV", 1001.03, "U (uranium)", 25.0, 22.884, { 0.1, 5.0, 20.0, 22.0, 22.4, 22.6, 22.8 } },
    { "U238 1001.03 keV", 1001.03, "U (uranium)", 100.0, 96.573, { 0.5, 10.0, 90.0, 95.9, 96.4 } },
    { "Pu239 413.713 keV", 413.713, "Pu (plutonium)", 25.0, 22.532, { 0.03, 5.0, 20.0, 21.5, 21.9, 22.4 } },
    { "Pu239 413.713 keV", 413.713, "Pu (plutonium)", 100.0, 96.207, { 0.1, 10.0, 90.0, 95.0, 95.9 } }
  };

  for( const Case &c : cases )
  {
    const SelfAttenuatingSphere sphere( c.source, c.energy, c.material, c.distance_cm*PhysicalUnits::cm );
    const double most_counts = sphere.counts( c.max_radius_cm*PhysicalUnits::cm );
    for( const double other : { 0.99*c.max_radius_cm, 1.01*c.max_radius_cm } )
      BOOST_REQUIRE_LT( sphere.counts( other*PhysicalUnits::cm ), most_counts );

    for( const double radius_cm : c.radii_cm )
    {
      BOOST_TEST_CONTEXT( c.source << " at " << c.distance_cm << " cm, radius " << radius_cm << " cm" )
      {
        const double radius = radius_cm*PhysicalUnits::cm, counts = sphere.counts( radius ), uncert = std::sqrt( counts );
        const SimpleActivityCalcResult result = sphere.calculate( counts, uncert );
        BOOST_CHECK_MESSAGE( result.successful, "Refused with " << 100.0*counts/most_counts << "% of the most counts: " << result.errorMessage );
        if( !result.successful )
          continue;

        BOOST_CHECK_CLOSE( result.sourceDimensions/PhysicalUnits::cm, radius_cm, 0.2 );
        BOOST_CHECK_CLOSE( result.nuclideMass/PhysicalUnits::gram, sphere.mass( radius )/PhysicalUnits::gram, 0.6 );

        const auto fit = sphere.fit( counts, uncert, radius );
        BOOST_CHECK_CLOSE( result.sourceDimensions/PhysicalUnits::cm, fit->final_shieldings.at(0).m_dimensions[0]/PhysicalUnits::cm, 0.2 );
        BOOST_CHECK_CLOSE( result.activity/PhysicalUnits::curie, fit->fit_src_info.at(0).activity/PhysicalUnits::curie, 0.6 );
      }//BOOST_TEST_CONTEXT
    }//for( loop over radii )

    for( const double too_many : { 1.02, 2.0 } )
      BOOST_CHECK( !sphere.calculate( too_many*most_counts, 0.001*most_counts ).successful );
  }//for( loop over cases )
}//BOOST_AUTO_TEST_CASE( SimpleActivityCalc_SelfAttenuatingRadius )


/** The uncertainty of the activity is the change with the counts; but near the most counts that there can be, where the radius hardly changes the
 counts, it is limited by the sphere having to fit in front of the detector.
 */
BOOST_AUTO_TEST_CASE( SimpleActivityCalc_SelfAttenuatingUncertainty )
{
  set_data_dir();

  const double distance_cm = 25.0;
  const SelfAttenuatingSphere sphere( "U235 185.715 keV", 185.715, "U (uranium)", distance_cm*PhysicalUnits::cm );
  for( const double radius_cm : { 1.0, 10.0, 20.0 } )
  {
    BOOST_TEST_CONTEXT( "Radius " << radius_cm << " cm" )
    {
      const double counts = sphere.counts( radius_cm*PhysicalUnits::cm ), uncert = 0.02*counts;
      const SimpleActivityCalcResult result = sphere.calculate( counts, uncert ), lower = sphere.calculate( counts - uncert, uncert ),
                                     upper = sphere.calculate( counts + uncert, uncert );
      BOOST_REQUIRE( result.successful && lower.successful && upper.successful );
      BOOST_CHECK_CLOSE( result.activityUncertainty/PhysicalUnits::curie, 0.5*(upper.activity - lower.activity)/PhysicalUnits::curie, 5.0 );
      BOOST_CHECK( result.warnings.empty() );
    }
  }//for( loop over radii )

  // The most counts are for a radius of 22.413 cm; the largest sphere there is room for has 39% more activity than this one
  const double radius_cm = 22.40, counts = sphere.counts( radius_cm*PhysicalUnits::cm );
  const SimpleActivityCalcResult result = sphere.calculate( counts, 0.02*counts );
  BOOST_CHECK_MESSAGE( result.successful, result.errorMessage );
  BOOST_CHECK_GT( result.activityUncertainty, 0.05*result.activity );
  BOOST_CHECK_LT( result.activityUncertainty, 0.5*result.activity );
  BOOST_CHECK_EQUAL( result.warnings.size(), 1 );  //that it could be much larger
}//BOOST_AUTO_TEST_CASE( SimpleActivityCalc_SelfAttenuatingUncertainty )


/** The radius of a self-attenuating source is shown as the thickness of the shielding; but it must not become a shield in front of a source with
 another geometry, in place of the thickness that was entered.
 */
BOOST_AUTO_TEST_CASE( SimpleActivityCalc_ThicknessAfterSelfAttenuating )
{
  set_data_dir();

  const string url = "V=1&E=185.72&N=U235&DIST=1 m&MAT=U (uranium)&THICK=1 mm&GEOM=";
  const auto thickness = []( const string &text ) -> double { return PhysicalUnits::stringToDistance( text ) / PhysicalUnits::mm; };
  const auto state_thickness = []( const SimpleActivityCalcState &state ) -> double {
    return state.shielding ? (state.shielding->m_dimensions[0] / PhysicalUnits::mm) : -1.0;
  };

  CalcFixture fixture( far_field_detector(), { source_peak("U235 185.715 keV",185.72), source_peak("Cs137 661.657 keV",661.66) } );
  SimpleActivityCalc &calc = *fixture.m_calc;

  // Chooses "Self-attenuating", after which the thickness is the radius
  const auto self_attenuate = [&](){
    CalcAccess::choose_geometry( calc, "Self-attenuating" );
    BOOST_REQUIRE( CalcAccess::shown( calc ).result.find("Source radius: ") != string::npos );
    BOOST_REQUIRE_GT( thickness( CalcAccess::shielding_thickness( calc ) ), 2.0 );
  };//self_attenuate

  for( const string geometry : { "Point", "Plane", "Trace-source" } )
  {
    BOOST_TEST_CONTEXT( "Geometry " << geometry )
    {
      calc.handleAppUrl( url + "Point" );
      CalcAccess::choose_geometry( calc, geometry );
      const string expected = CalcAccess::shown( calc ).result;
      BOOST_REQUIRE( !expected.empty() );
      const double expected_activity = CalcAccess::calculate( calc ).activity;

      self_attenuate();
      CalcAccess::choose_geometry( calc, geometry );
      BOOST_CHECK_EQUAL( CalcAccess::shown( calc ).result, expected );
      BOOST_CHECK_CLOSE( CalcAccess::calculate( calc ).activity, expected_activity, 0.01 );
      BOOST_CHECK_CLOSE( thickness( CalcAccess::shielding_thickness( calc ) ), 1.0, 0.01 );

      // The saved state, and the link, of the self-attenuating source
      self_attenuate();
      const SimpleActivityCalcState state = *calc.currentState();
      const string link = calc.encodeStateToUrl();
      BOOST_CHECK_CLOSE( state_thickness( state ), 1.0, 0.01 );
      SimpleActivityCalcState from_link;
      BOOST_REQUIRE_NO_THROW( from_link.decodeFromUrl( link ) );
      BOOST_CHECK_CLOSE( state_thickness( from_link ), 1.0, 0.01 );
      const string self_attenuating_result = CalcAccess::shown( calc ).result;
      for( const bool use_link : { false, true } )
      {
        calc.handleAppUrl( url + "Point" );
        if( use_link )
          calc.handleAppUrl( link );
        else
          calc.setState( state );
        BOOST_CHECK_EQUAL( CalcAccess::shown( calc ).result, self_attenuating_result );
        CalcAccess::choose_geometry( calc, geometry );
        BOOST_CHECK_EQUAL( CalcAccess::shown( calc ).result, expected );
      }

      // A thickness the user enters in the meantime is the one to use
      self_attenuate();
      CalcAccess::enter_shielding_thickness( calc, "3 mm" );
      BOOST_CHECK( !CalcAccess::shown( calc ).result.empty() );
      CalcAccess::choose_geometry( calc, geometry );
      BOOST_CHECK( !CalcAccess::shown( calc ).result.empty() );
      BOOST_CHECK_CLOSE( thickness( CalcAccess::shielding_thickness( calc ) ), 3.0, 0.01 );

      // Another material does not make the radius a thickness that was entered
      self_attenuate();
      CalcAccess::enter_shielding_material( calc, "Uranium hexafluoride" );
      BOOST_CHECK( CalcAccess::shown( calc ).result.find("Source radius: ") != string::npos );
      CalcAccess::choose_geometry( calc, geometry );
      BOOST_CHECK( !CalcAccess::shown( calc ).result.empty() );
      BOOST_CHECK_CLOSE( thickness( CalcAccess::shielding_thickness( calc ) ), 3.0, 0.01 );
    }//BOOST_TEST_CONTEXT
  }//for( loop over geometries )

  // For the peak of another element, the geometry becomes "Point" by itself
  calc.handleAppUrl( url + "Point" );
  self_attenuate();
  BOOST_REQUIRE( calc.setPeakFromEnergy( 661.66, DecayDataBaseServer::database()->nuclide("Cs137") ) );
  BOOST_CHECK( !CalcAccess::shown( calc ).result.empty() );
  BOOST_REQUIRE( calc.currentState()->geometryType == SimpleActivityGeometryType::Point );
  BOOST_CHECK_CLOSE( state_thickness( *calc.currentState() ), 1.0, 0.01 );

  // The same if the shielding is made generic, whose areal density is of the thickness
  calc.handleAppUrl( url + "Point" );
  const double areal_density = CalcAccess::make_shielding_generic( calc );
  BOOST_CHECK_CLOSE( areal_density, 1.9, 2.0 );
  calc.handleAppUrl( url + "Point" );
  self_attenuate();
  BOOST_CHECK_CLOSE( CalcAccess::make_shielding_generic( calc ), areal_density, 0.01 );
  BOOST_REQUIRE( calc.currentState()->geometryType == SimpleActivityGeometryType::Point );
}//BOOST_AUTO_TEST_CASE( SimpleActivityCalc_ThicknessAfterSelfAttenuating )


/** The same with undo and redo. */
BOOST_AUTO_TEST_CASE( SimpleActivityCalc_UndoAfterSelfAttenuating )
{
  set_data_dir();

  CalcFixture fixture( far_field_detector(), { source_peak("U235 185.715 keV",185.72) } );
  UndoRedoManager * const undo = fixture.m_interspec->undoRedoManager();
  BOOST_REQUIRE( undo );
  SimpleActivityCalc &calc = *fixture.m_calc;
  calc.handleAppUrl( "V=1&E=185.72&N=U235&DIST=1 m&MAT=U (uranium)&THICK=1 mm&GEOM=Point" );
  CalcAccess::finish_event( calc );
  undo->clearUndoRedu();
  CalcAccess::finish_event( calc );

  // The geometry, and the thickness on screen
  const auto shown = [&calc]() -> pair<string,double> {
    return { SimpleActivityCalc::to_str( calc.currentState()->geometryType ),
             PhysicalUnits::stringToDistance( CalcAccess::shielding_thickness( calc ) )/PhysicalUnits::mm };
  };//shown
  const auto check = [&shown]( const string &geometry, const double thickness_mm, const char *when ){
    const pair<string,double> now = shown();
    BOOST_CHECK_MESSAGE( (now.first == geometry) && (fabs(now.second - thickness_mm) < 1.0E-3*thickness_mm),
                         when << ": " << now.first << " with " << now.second << " mm, instead of " << geometry << " with " << thickness_mm << " mm" );
  };//check

  check( "Point", 1.0, "At the start" );
  CalcAccess::choose_geometry( calc, "Self-attenuating" );
  CalcAccess::finish_event( calc );
  const double radius = shown().second;
  BOOST_REQUIRE_GT( radius, 2.0 );

  // Something else is changed, while the radius is shown
  CalcAccess::enter_distance( calc, "2 m" );
  CalcAccess::finish_event( calc );
  const double far_radius = shown().second;
  BOOST_REQUIRE_GT( far_radius, 1.5*radius );

  CalcAccess::choose_geometry( calc, "Point" );
  CalcAccess::finish_event( calc );
  check( "Point", 1.0, "After choosing the point geometry" );

  const auto step = [&]( const bool is_undo ){
    BOOST_REQUIRE( is_undo ? undo->canUndo() : undo->canRedo() );
    if( is_undo )
      undo->executeUndo();
    else
      undo->executeRedo();
    CalcAccess::finish_event( calc );
  };//step

  step( true );
  check( "Self-attenuating", far_radius, "First undo" );
  step( true );
  check( "Self-attenuating", radius, "Second undo" );
  step( true );
  check( "Point", 1.0, "Third undo" );
  step( false );
  check( "Self-attenuating", radius, "First redo" );
  step( false );
  check( "Self-attenuating", far_radius, "Second redo" );

  // Also if the geometry is changed after undo and redo
  CalcAccess::choose_geometry( calc, "Point" );
  CalcAccess::finish_event( calc );
  check( "Point", 1.0, "After choosing the point geometry again" );
}//BOOST_AUTO_TEST_CASE( SimpleActivityCalc_UndoAfterSelfAttenuating )
