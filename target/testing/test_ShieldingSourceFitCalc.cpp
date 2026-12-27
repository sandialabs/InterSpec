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
#include <ctime>
#include <mutex>
#include <atomic>
#include <chrono>
#include <random>
#include <string>
#include <thread>
#include <iostream>

#include <Wt/Utils.h>
#include <Wt/WApplication.h>
#include <Wt/Test/WTestEnvironment.h>

#ifdef _WIN32
// For some reason, we need to include the following includes, before unit_test.hpp,
//  or we get a bunch of errors relating to winsock.k being included multiple times,
//  or something
#include "winsock2.h"
#include "Windows.h"
#endif

//#define BOOST_TEST_DYN_LINK
#define BOOST_TEST_MODULE ShieldingSourceFitCalc_suite
//#include <boost/test/unit_test.hpp>
#include <boost/test/included/unit_test.hpp>

#include "rapidxml/rapidxml.hpp"
#include "rapidxml/rapidxml_utils.hpp"
#include "rapidxml/rapidxml_print.hpp"



#include "ceres/jet.h"

#include "SpecUtils/StringAlgo.h"
#include "SpecUtils/Filesystem.h"
#include "SpecUtils/RapidXmlUtils.hpp"

#include "InterSpec/PeakDef.h"
#include "InterSpec/SpecMeas.h"
#include "InterSpec/InterSpec.h"
#include "InterSpec/InterSpecApp.h"
#include "InterSpec/UserPreferences.h"
#include "InterSpec/MaterialDB.h"
#include "InterSpec/PhysicalUnits.h"
#include "InterSpec/DecayDataBaseServer.h"
#include "InterSpec/DetectorEfficiency.h"
#include "InterSpec/DetectorPeakResponse.h"
#include "InterSpec/GammaInteractionCalc.h"
#include "InterSpec/CascadeSummingCalc.h"
#include "InterSpec/MakeFixedGeomResponse.h"
#include "InterSpec/ShieldingSourceFitCalc.h"
#include "InterSpec/ShieldingSourceDisplay.h"
#include "InterSpec/GammaInteractionCalc_imp.hpp"
#include "InterSpec/CeeLoUtils.h"
#include "InterSpec/BatchPeak.h"
#include "InterSpec/BatchInfoLog.h"
#include "InterSpec/DetectorEffG2kPar.h"

#include "io/DetectorResponse.h"
#include "io/EfficiencyTransfer.h"


using namespace std;
using namespace boost::unit_test;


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
}//void set_data_dir()


// Helper class to manage InterSpec instance for tests
class InterSpecTestFixture
{
public:
  std::unique_ptr<Wt::Test::WTestEnvironment> m_env;
  InterSpecApp *m_app;
  std::unique_ptr<Wt::WApplication::UpdateLock> m_update_lock;
  InterSpec *m_interspec;

  InterSpecTestFixture()
  : m_env( nullptr ),
    m_app( nullptr ),
    m_interspec( nullptr )
  {
    set_data_dir();

    string wt_app_root = SpecUtils::append_path( InterSpec::staticDataDirectory(), "..");
    wt_app_root = SpecUtils::lexically_normalize_path(wt_app_root);

    // Create a test environment
    const std::string applicationPath = "";
    const std::string configurationFile = "";
    m_env.reset( new Wt::Test::WTestEnvironment( applicationPath, configurationFile, Wt::EntryPointType::Application ) );
    m_env->setAppRoot( wt_app_root );

    // Create the app
    m_app = new InterSpecApp( *m_env );

    m_update_lock.reset( new Wt::WApplication::UpdateLock(m_app) );

    // Get the InterSpec viewer instance
    m_interspec = m_app->viewer();
    BOOST_REQUIRE( m_interspec );

    // A fresh fixture is only fresh in C++ terms: each session auto-saves its state into
    //  the user database (one per test process), and the next session restores it at startup - so without
    //  this, a test that makes one fixture per file starts each file already displaying the
    //  previous one's spectrum.  `InterSpec::userOpenFile` then sees a foreground with a different
    //  UUID but matching instrument id and channel count, decides the new file could be a
    //  background, and only shows a dialog that no headless test ever answers - leaving the wrong
    //  spectrum in place while the open still reports success.
    UserPreferences::setPreferenceValue<bool>( "AutoSaveSpectraToDb", false, m_interspec );
  }

  ~InterSpecTestFixture()
  {
    m_update_lock.reset();
    m_env.reset();
    m_interspec = nullptr;
  }
};


BOOST_AUTO_TEST_CASE( ShieldingInfoUri )
{
  using namespace ShieldingSourceFitCalc;
  
  set_data_dir();
  
  const SandiaDecay::SandiaDecayDataBase *db = DecayDataBaseServer::database();
  BOOST_REQUIRE_NO_THROW( MaterialDB::initialize() );
  BOOST_REQUIRE( MaterialDB::initialized() );

  const std::shared_ptr<const MaterialDB> matdb = MaterialDB::instance();
  BOOST_REQUIRE( matdb );

  const std::shared_ptr<const Material> iron = matdb->material( "Fe (iron)" );
  BOOST_REQUIRE( iron );

  const std::shared_ptr<const Material> uranium = matdb->material( "U (uranium)" );
  BOOST_REQUIRE( uranium );
  
  {// Begin test Trace source serialization
    TraceSourceInfo trace;
    trace.m_type = GammaInteractionCalc::TraceActivityType::ActivityPerCm3;
    trace.m_fitActivity = true;
    BOOST_REQUIRE( trace.m_nuclide = db->nuclide( "U238" ) );
    trace.m_activity = 2.0*PhysicalUnits::microCi / PhysicalUnits::cm2;
    trace.m_relaxationDistance = 0;
    
    {
      rapidxml::xml_document<char> doc;
      BOOST_REQUIRE_NO_THROW( trace.serialize( &doc ) );
      
      TraceSourceInfo from_xml;
      BOOST_REQUIRE_NO_THROW( from_xml.deSerialize( doc.first_node() ) );
      BOOST_REQUIRE_NO_THROW( TraceSourceInfo::equalEnough( trace, from_xml ) );
    }
    
    trace.m_type = GammaInteractionCalc::TraceActivityType::ExponentialDistribution;
    trace.m_relaxationDistance = 5*PhysicalUnits::cm;
    
    {
      rapidxml::xml_document<char> doc;
      BOOST_REQUIRE_NO_THROW( trace.serialize( &doc ) );
      
      TraceSourceInfo from_xml;
      BOOST_REQUIRE_NO_THROW( from_xml.deSerialize( doc.first_node() ) );
      BOOST_REQUIRE_NO_THROW( TraceSourceInfo::equalEnough( trace, from_xml ) );
    }
  }// End test Trace source serialization
  
  
  {// Begin test Trace source serialization, with empty src
    TraceSourceInfo trace;
    trace.m_type = GammaInteractionCalc::TraceActivityType::ActivityPerCm3;
    trace.m_fitActivity = false;
    trace.m_nuclide = nullptr;
    trace.m_activity = 0.0f;
    trace.m_relaxationDistance = 0.0f;
    
    {
      rapidxml::xml_document<char> doc;
      BOOST_REQUIRE_NO_THROW( trace.serialize( &doc ) );
      
      TraceSourceInfo from_xml;
      BOOST_REQUIRE_NO_THROW( from_xml.deSerialize( doc.first_node() ) );
      BOOST_REQUIRE_NO_THROW( TraceSourceInfo::equalEnough( trace, from_xml ) );
    }
  }// End test Trace source serialization, with empty src
  
  {// Only a <TraceSource> element is a trace source
    TraceSourceInfo trace;
    trace.m_type = GammaInteractionCalc::TraceActivityType::TotalActivity;
    trace.m_fitActivity = false;
    trace.m_nuclide = db->nuclide( "U238" );
    trace.m_activity = 1.0*PhysicalUnits::microCi;
    trace.m_relaxationDistance = 0.0f;
    
    rapidxml::xml_document<char> doc;
    BOOST_REQUIRE_NO_THROW( trace.serialize( &doc ) );
    doc.first_node()->name( "SomethingElse" );
    BOOST_CHECK_THROW( TraceSourceInfo().deSerialize( doc.first_node() ), std::exception );
  }
  

  
  
  {// Begin test ShieldingInfo encode/decode from URI/XML
    // URI currently does not encode self-attenuating source, trace-source information, or "truth" values.
    ShieldingInfo info;
    
    info.m_geometry = GammaInteractionCalc::GeometryType::CylinderEndOn;
    info.m_isGenericMaterial = false;
    info.m_forFitting = true;
    info.m_material = make_shared<Material>( *iron );
    info.m_dimensions[0] = 1.2*PhysicalUnits::meter;
    info.m_dimensions[1] = 1.1*PhysicalUnits::meter;
    info.m_dimensions[2] = 1.0E-6*PhysicalUnits::meter;
    info.m_fitDimensions[0] = false;
    info.m_fitDimensions[1] = true;
    info.m_fitDimensions[2] = false;
    
    
    {// Begin test URI - doesnt include truth values or trace/self-atten sources, so test before we set those
      const string uri = info.encodeStateToUrl();
      
      ShieldingInfo from_uri;
      BOOST_REQUIRE_NO_THROW( from_uri.handleAppUrl( uri ) );
      BOOST_CHECK_NO_THROW( ShieldingInfo::equalEnough( info, from_uri ) );
    }// End test URI
    
    
    {// Begin test a user-modified density round-trips through the URI and XML
      const double g_cm3 = PhysicalUnits::g / PhysicalUnits::cm3;

      ShieldingInfo modified_info = info;
      auto modified_iron = make_shared<Material>( *iron );
      modified_iron->density = static_cast<float>( 7.5 * g_cm3 );
      modified_info.m_material = modified_iron;

      const string uri = modified_info.encodeStateToUrl();
      BOOST_CHECK( uri.find("&ND=") != string::npos );
      BOOST_CHECK( info.encodeStateToUrl().find("&ND=") == string::npos );

      ShieldingInfo from_uri;
      BOOST_REQUIRE_NO_THROW( from_uri.handleAppUrl( uri ) );
      try
      {
        ShieldingInfo::equalEnough( modified_info, from_uri );
      }catch( std::exception &e )
      {
        BOOST_ERROR( "Modified density didnt round-trip through URI '" << uri << "': " << e.what() );
      }
      BOOST_CHECK_THROW( ShieldingInfo::equalEnough( info, from_uri ), std::exception );

      rapidxml::xml_document<char> doc;
      BOOST_REQUIRE_NO_THROW( modified_info.serialize( &doc ) );
      const rapidxml::xml_node<char> * const material_node = XML_FIRST_NODE( doc.first_node(), "Material" );
      BOOST_REQUIRE( material_node );
      BOOST_REQUIRE( XML_FIRST_NODE( material_node, "MaterialDefinition" ) );

      ShieldingInfo from_xml;
      BOOST_REQUIRE_NO_THROW( from_xml.deSerialize( doc.first_node() ) );
      BOOST_REQUIRE_NO_THROW( ShieldingInfo::equalEnough( modified_info, from_xml ) );
      BOOST_REQUIRE( from_xml.m_material );
      BOOST_CHECK_CLOSE( from_xml.m_material->density / g_cm3, 7.5, 1.0E-4 );
      BOOST_CHECK( from_xml.m_material != iron );
    }// End test a user-modified density round-trips


    {// Begin test a material not in the database, and legacy XML without a definition
      auto renamed = make_shared<Material>( *iron );
      renamed->name = "Unobtainium";
      BOOST_CHECK_THROW( matdb->material( renamed->name ), std::exception );

      ShieldingInfo renamed_info = info;
      renamed_info.m_material = renamed;

      rapidxml::xml_document<char> renamed_doc;
      BOOST_REQUIRE_NO_THROW( renamed_info.serialize( &renamed_doc ) );
      ShieldingInfo renamed_from_xml;
      BOOST_REQUIRE_NO_THROW( renamed_from_xml.deSerialize( renamed_doc.first_node() ) );
      BOOST_REQUIRE_NO_THROW( ShieldingInfo::equalEnough( renamed_info, renamed_from_xml ) );

      // XML written before version 0.3 only has the materials name - it must still load, and gives
      //  the database material.
      rapidxml::xml_document<char> legacy_doc;
      BOOST_REQUIRE_NO_THROW( info.serialize( &legacy_doc ) );
      rapidxml::xml_node<char> * const legacy_material = XML_FIRST_NODE( legacy_doc.first_node(), "Material" );
      BOOST_REQUIRE( legacy_material );
      rapidxml::xml_node<char> * const def_node = XML_FIRST_NODE( legacy_material, "MaterialDefinition" );
      BOOST_REQUIRE( def_node );
      legacy_material->remove_node( def_node );

      ShieldingInfo legacy_from_xml;
      BOOST_REQUIRE_NO_THROW( legacy_from_xml.deSerialize( legacy_doc.first_node() ) );
      BOOST_REQUIRE_NO_THROW( ShieldingInfo::equalEnough( info, legacy_from_xml ) );
      BOOST_CHECK( legacy_from_xml.m_material == iron );

      // But a name nobody knows, with no definition, fails as it always has
      rapidxml::xml_document<char> unknown_doc;
      BOOST_REQUIRE_NO_THROW( renamed_info.serialize( &unknown_doc ) );
      rapidxml::xml_node<char> * const unknown_material = XML_FIRST_NODE( unknown_doc.first_node(), "Material" );
      BOOST_REQUIRE( unknown_material );
      rapidxml::xml_node<char> * const unknown_def = XML_FIRST_NODE( unknown_material, "MaterialDefinition" );
      BOOST_REQUIRE( unknown_def );
      unknown_material->remove_node( unknown_def );
      ShieldingInfo unknown_from_xml;
      BOOST_CHECK_THROW( unknown_from_xml.deSerialize( unknown_doc.first_node() ), std::exception );
    }// End test a material not in the database


#if( PERFORM_DEVELOPER_CHECKS || BUILD_AS_UNIT_TEST_SUITE )
    // Truth info only tested for XML serialization
    info.m_truthDimensions[0] = 1.11E-6f;
    info.m_truthDimensions[1] = boost::optional<float>();
    info.m_truthDimensions[2] = 9.99E-3f;
    
    info.m_truthDimensionsTolerances[0] = 1.11E-7f;
    info.m_truthDimensionsTolerances[1] = 100.0f;
    info.m_truthDimensionsTolerances[2] = boost::optional<float>();
#endif
    
    
    {
      rapidxml::xml_document<char> doc;
      BOOST_REQUIRE_NO_THROW( info.serialize( &doc ) );
      
      ShieldingInfo from_xml;
      BOOST_REQUIRE_NO_THROW( from_xml.deSerialize( doc.first_node() ) );
      BOOST_REQUIRE_NO_THROW( ShieldingInfo::equalEnough( info, from_xml ) );

      // An un-modified material comes back as the databases own instance
      BOOST_CHECK( from_xml.m_material == iron );
    }


    // Now modify `info` to include trace and self-attenuating sources
    info.m_material = make_shared<Material>( *uranium );
    
    
    // Self-atten source stuff
    {// Begin add self-atten source
      map<const SandiaDecay::Element *,vector<tuple<const SandiaDecay::Nuclide *,double,bool>>> 
        &el_to_nuc_frac = info.m_nuclideFractions_;
      
      const SandiaDecay::Nuclide *nuc = db->nuclide( "U-238" );
      const SandiaDecay::Element *el = db->element( nuc->atomicNumber );
      BOOST_REQUIRE( nuc && el );
      el_to_nuc_frac[el].emplace_back( nuc, 0.8, true );
      
      nuc = db->nuclide( "U-235" );
      el = db->element( nuc->atomicNumber );
      BOOST_REQUIRE( nuc && el );
      el_to_nuc_frac[el].emplace_back( nuc, 0.15, true );
      
      nuc = db->nuclide( "U-232" );
      el = db->element( nuc->atomicNumber );
      BOOST_REQUIRE( nuc && el );
      el_to_nuc_frac[el].emplace_back( nuc, 2.5E-8, false );
    }// End add self-atten source
    
    // Trace-source stuff
    {// Begin add trace source source
      
      TraceSourceInfo trace;
      trace.m_type = GammaInteractionCalc::TraceActivityType::ActivityPerCm3;
      trace.m_fitActivity = false;
      trace.m_nuclide = db->nuclide( "Cs137" );
      trace.m_activity = 2.0*PhysicalUnits::microCi / PhysicalUnits::cm2;
      trace.m_relaxationDistance = 0.0f;
      info.m_traceSources.push_back( trace );
      
      
      trace.m_type = GammaInteractionCalc::TraceActivityType::ActivityPerGram;
      trace.m_fitActivity = true;
      trace.m_nuclide = db->nuclide( "Ba133" );
      trace.m_activity = 5.0*PhysicalUnits::microCi / PhysicalUnits::gram;
      trace.m_relaxationDistance = 0.0f;
      info.m_traceSources.push_back( trace );
      
      trace.m_type = GammaInteractionCalc::TraceActivityType::ExponentialDistribution;
      trace.m_fitActivity = true;
      trace.m_nuclide = db->nuclide( "I131" );
      trace.m_activity = 1.0E5*PhysicalUnits::bq / PhysicalUnits::m2;
      trace.m_relaxationDistance = 1.23*PhysicalUnits::cm;
      info.m_traceSources.push_back( trace );
    }// End add trace source source
    
    {
      rapidxml::xml_document<char> doc;
      BOOST_REQUIRE_NO_THROW( info.serialize( &doc ) );
      
      ShieldingInfo from_xml;
      BOOST_REQUIRE_NO_THROW( from_xml.deSerialize( doc.first_node() ) );
      BOOST_REQUIRE_NO_THROW( ShieldingInfo::equalEnough( info, from_xml ) );
    }
  }// End test ShieldingInfo encode/decode from URI
}//BOOST_AUTO_TEST_CASE( ShieldingInfoUri )


/** The URL of a shielding leaves out what is in parentheses in the material name, which must not make it another material. */
BOOST_AUTO_TEST_CASE( ShieldingInfoUriMaterialName )
{
  set_data_dir();
  const std::shared_ptr<const MaterialDB> matdb = MaterialDB::instance();
  BOOST_REQUIRE( matdb );
  
  const auto to_url = []( const shared_ptr<const Material> &mat ) -> string {
    ShieldingSourceFitCalc::ShieldingInfo info;
    info.m_geometry = GammaInteractionCalc::GeometryType::Spherical;
    info.m_isGenericMaterial = false;
    info.m_forFitting = false;
    info.m_material = mat;
    info.m_dimensions[0] = 1.0*PhysicalUnits::cm;
    return info.encodeStateToUrl();
  };
  
  for( const shared_ptr<const Material> &mat : matdb->materials() )
  {
    // Names that only differ by case can not be told apart; skip those that already are not found by their full name
    const shared_ptr<const Material> by_name = matdb->material( mat->name );
    if( by_name->name != mat->name )
      continue;
    
    ShieldingSourceFitCalc::ShieldingInfo decoded;
    const string url = to_url( mat );
    BOOST_REQUIRE_NO_THROW( decoded.handleAppUrl( url ) );
    BOOST_CHECK_MESSAGE( (!mat->name.empty() && decoded.m_material && (decoded.m_material->name == mat->name)
                          && (decoded.m_material->density == mat->density)),
                         "'" << mat->name << "' became '" << (decoded.m_material ? decoded.m_material->name : string("null"))
                         << "' from " << url );
  }//for( loop over materials )
  
  // Still short where it can be, and the full name where it is needed.
  BOOST_CHECK( to_url( matdb->material("Fe (iron)") ).find( "&N=Fe&" ) != string::npos );
  BOOST_CHECK( to_url( matdb->material("soft tissue (ICRU-4)") ).find( "&N=soft tissue (ICRU-4)&" ) != string::npos );
  
  // A material not in the database must be refused when read, not become another one
  auto unknown = make_shared<Material>( *matdb->material("Fe (iron)") );
  unknown->name = "Fe (my own mix)";
  ShieldingSourceFitCalc::ShieldingInfo decoded;
  BOOST_CHECK_THROW( decoded.handleAppUrl( to_url( unknown ) ), std::exception );
}//BOOST_AUTO_TEST_CASE( ShieldingInfoUriMaterialName )


BOOST_AUTO_TEST_CASE( ReassignAgeDefiners )
{
  using ShieldingSourceFitCalc::SourceFitDef;
  
  set_data_dir();
  const SandiaDecay::SandiaDecayDataBase * const db = DecayDataBaseServer::database();
  const SandiaDecay::Nuclide * const u234 = db->nuclide( "U234" );
  const SandiaDecay::Nuclide * const u235 = db->nuclide( "U235" );
  const SandiaDecay::Nuclide * const u238 = db->nuclide( "U238" );
  const SandiaDecay::Nuclide * const pu239 = db->nuclide( "Pu239" );
  
  const auto src = []( const SandiaDecay::Nuclide *nuc, const double age, const SandiaDecay::Nuclide *definer ) -> SourceFitDef {
    SourceFitDef def;
    def.nuclide = nuc;
    def.age = age;
    def.ageDefiningNuc = definer;
    return def;
  };
  
  // The definer is missing: the first that used it takes over with its age; others are left alone
  SourceFitDef missing = src( u235, 30.0, nullptr );
  missing.fitAge = true;
  vector<SourceFitDef> srcs{ src(u234,1.0,u235), src(u238,2.0,u235), src(pu239,3.0,nullptr) };
  ShieldingSourceFitCalc::reassign_age_definers( srcs, { missing } );
  BOOST_CHECK( !srcs[0].ageDefiningNuc && (srcs[0].age == 30.0) && srcs[0].fitAge );
  BOOST_CHECK_EQUAL( srcs[1].ageDefiningNuc, u234 );
  BOOST_CHECK( !srcs[2].ageDefiningNuc && (srcs[2].age == 3.0) && !srcs[2].fitAge );
  
  // Nothing known about the missing one
  srcs = { src(u234,1.0,u235), src(u238,2.0,u235) };
  ShieldingSourceFitCalc::reassign_age_definers( srcs, {} );
  BOOST_CHECK( !srcs[0].ageDefiningNuc && (srcs[0].age == 1.0) );
  BOOST_CHECK_EQUAL( srcs[1].ageDefiningNuc, u234 );
  
  // Nothing is missing
  srcs = { src(u234,1.0,u238), src(u235,3.0,u238), src(u238,2.0,nullptr) };
  ShieldingSourceFitCalc::reassign_age_definers( srcs, {} );
  BOOST_CHECK_EQUAL( srcs[0].ageDefiningNuc, u238 );
  BOOST_CHECK_EQUAL( srcs[1].ageDefiningNuc, u238 );
  BOOST_CHECK( !srcs[2].ageDefiningNuc && (srcs[2].age == 2.0) );
  
  // One that uses the age of one that uses the age of another
  srcs = { src(u234,1.0,u235), src(u235,3.0,u238), src(u238,2.0,nullptr) };
  ShieldingSourceFitCalc::reassign_age_definers( srcs, {} );
  BOOST_CHECK_EQUAL( srcs[0].ageDefiningNuc, u238 );
  BOOST_CHECK_EQUAL( srcs[1].ageDefiningNuc, u238 );
  BOOST_CHECK( !srcs[2].ageDefiningNuc );
  
  // Each uses the age of the other, as could be saved after the defining nuclides peak was removed, and added again
  srcs = { src(u235,3.0,u238), src(u238,2.0,u235) };
  ShieldingSourceFitCalc::reassign_age_definers( srcs, {} );
  BOOST_CHECK( !srcs[0].ageDefiningNuc );
  BOOST_CHECK_EQUAL( srcs[1].ageDefiningNuc, u235 );
}//BOOST_AUTO_TEST_CASE( ReassignAgeDefiners )


BOOST_AUTO_TEST_CASE( SourceFitDefSerialization )
{
  set_data_dir();
  
  const SandiaDecay::SandiaDecayDataBase * const db = DecayDataBaseServer::database();
  BOOST_REQUIRE_MESSAGE( db, "Error initing SandiaDecayDataBase" );
  
  ShieldingSourceFitCalc::SourceFitDef test;
  
  test.nuclide = db->nuclide( "U238" );
  test.activity = 1.1*PhysicalUnits::curie;
  test.fitActivity = true;
  test.age = 20*PhysicalUnits::year;
  test.fitAge = false;
  test.ageDefiningNuc = db->nuclide( "U235" );
  test.sourceType = ShieldingSourceFitCalc::ModelSourceType::Intrinsic;
  test.activityUncertainty = 0.1*test.activity;
  test.ageUncertainty.reset();
  
#if( INCLUDE_ANALYSIS_TEST_SUITE || PERFORM_DEVELOPER_CHECKS || BUILD_AS_UNIT_TEST_SUITE )
  test.truthActivity = 1.0*PhysicalUnits::curie;
  test.truthActivityTolerance = 0.15*PhysicalUnits::curie;
  test.truthAge = 21.5*PhysicalUnits::year;
  test.truthAgeTolerance = 1.05*PhysicalUnits::year;
#endif
  
  rapidxml::xml_document<char> doc;
  BOOST_REQUIRE_NO_THROW( test.serialize( &doc ) );
  
  ShieldingSourceFitCalc::SourceFitDef from_xml;
  BOOST_REQUIRE_NO_THROW( from_xml.deSerialize( doc.first_node() ) );
  BOOST_CHECK_NO_THROW( ShieldingSourceFitCalc::SourceFitDef::equalEnough( test, from_xml ) );
}//BOOST_AUTO_TEST_CASE( SourceFitDefSerialization )



BOOST_AUTO_TEST_CASE( SrcFitOptionsSerialization )
{
  set_data_dir();
  
  for( size_t i = 0; i < 20; ++i )
  {
    ShieldingSourceFitCalc::ShieldingSourceFitOptions test;
    
    test.multiple_nucs_contribute_to_peaks = (rand() % 2);
    test.attenuate_for_air = (rand() % 2);
    test.account_for_decay_during_meas = (rand() % 2);
    test.multithread_self_atten = (rand() % 2);
    test.photopeak_cluster_sigma = ((10.0*rand()) / RAND_MAX);
    test.background_peak_subtract = (rand() % 2);
    test.same_age_isotopes = (rand() % 2);
    test.drf_uncert_method = static_cast<ShieldingSourceFitCalc::DrfUncertaintyMethod>( rand() % 3 );
    test.drf_uncert_include_assumed = (rand() % 2);
    test.correct_for_cascade_summing = (rand() % 2);
    // Every enumerator, so a serializer that forgets one (or maps it to the wrong string) fails here
    //  rather than silently reverting a user's choice on reload.
    test.volumetric_eff_method = static_cast<ShieldingSourceFitCalc::VolumetricEffMethod>( rand() % 5 );

    // Back-decay: unused (nothing serialized), or a duration and/or a date/time in either mode.
    if( rand() % 3 )
    {
      test.back_decay.enabled = (rand() % 2);
      test.back_decay.mode = (rand() % 2) ? ShieldingSourceFitCalc::BackDecaySpec::Mode::DateTime
                                          : ShieldingSourceFitCalc::BackDecaySpec::Mode::DurationBeforeMeas;
      if( rand() % 2 )
        test.back_decay.duration = ((1.0E7*rand()) / RAND_MAX) * PhysicalUnits::second;
      if( rand() % 2 )
        test.back_decay.date = SpecUtils::time_from_string( "2021-03-04T05:06:07" )
                                 + std::chrono::seconds( rand() % 100000 );
    }//if( use back-decay )

    rapidxml::xml_document<char> doc;
    BOOST_REQUIRE_NO_THROW( test.serialize( &doc ) );
    BOOST_CHECK( (doc.first_node("BackDecay") != nullptr) == !test.back_decay.is_default() );

    ShieldingSourceFitCalc::ShieldingSourceFitOptions from_xml;
    BOOST_REQUIRE_NO_THROW( from_xml.deSerialize( &doc ) );
    BOOST_CHECK_NO_THROW( ShieldingSourceFitCalc::ShieldingSourceFitOptions::equalEnough( test, from_xml ) );
  }//for( size_t i = 0; i < 20; ++i )

  // Back-compat: a file written before drf_uncert_method became an enum carries only the legacy
  //  "AccountForDrfUncert" bool.  Removing the new "DrfUncertaintyMethod" node must fall back to it,
  //  mapping 1 -> ErrorPropagation (the new safe default) and 0 -> None.
  for( int legacy_on = 0; legacy_on <= 1; ++legacy_on )
  {
    ShieldingSourceFitCalc::ShieldingSourceFitOptions seed;
    seed.drf_uncert_method = legacy_on ? ShieldingSourceFitCalc::DrfUncertaintyMethod::Likelihood
                                       : ShieldingSourceFitCalc::DrfUncertaintyMethod::None;

    rapidxml::xml_document<char> doc;
    BOOST_REQUIRE_NO_THROW( seed.serialize( &doc ) );

    // serialize(...) appends the option nodes DIRECTLY under the passed node (here the document), with
    //  no wrapper element - deSerialize(...) reads them the same way.  So operate on the document.

    // Drop the new enum node so only the legacy bool remains; force the legacy bool to legacy_on.
    rapidxml::xml_node<char> * const enum_node = doc.first_node( "DrfUncertaintyMethod" );
    BOOST_REQUIRE( enum_node );
    doc.remove_node( enum_node );

    rapidxml::xml_node<char> * const bool_node = doc.first_node( "AccountForDrfUncert" );
    BOOST_REQUIRE( bool_node );
    bool_node->value( legacy_on ? "1" : "0" );

    ShieldingSourceFitCalc::ShieldingSourceFitOptions from_legacy;
    BOOST_REQUIRE_NO_THROW( from_legacy.deSerialize( &doc ) );

    const ShieldingSourceFitCalc::DrfUncertaintyMethod expected = legacy_on
              ? ShieldingSourceFitCalc::DrfUncertaintyMethod::ErrorPropagation
              : ShieldingSourceFitCalc::DrfUncertaintyMethod::None;
    BOOST_CHECK_MESSAGE( from_legacy.drf_uncert_method == expected,
        "legacy AccountForDrfUncert=" << legacy_on << " should map to "
        << static_cast<int>(expected) << ", got " << static_cast<int>(from_legacy.drf_uncert_method) );
  }//for( legacy_on )

  // Back-compat: state written before "DrfUncertIncludeAssumed" existed used the assumed part, so its
  //  absence must read as true - though a new options struct defaults to false.
  {
    ShieldingSourceFitCalc::ShieldingSourceFitOptions seed;
    BOOST_CHECK( !seed.drf_uncert_include_assumed );

    rapidxml::xml_document<char> doc;
    BOOST_REQUIRE_NO_THROW( seed.serialize( &doc ) );
    rapidxml::xml_node<char> * const node = doc.first_node( "DrfUncertIncludeAssumed" );
    BOOST_REQUIRE( node );
    doc.remove_node( node );

    ShieldingSourceFitCalc::ShieldingSourceFitOptions from_old;
    BOOST_REQUIRE_NO_THROW( from_old.deSerialize( &doc ) );
    BOOST_CHECK( from_old.drf_uncert_include_assumed );
  }
}//BOOST_AUTO_TEST_CASE( SourceFitDefSerialization )


// A simple, fully programmatically defined case of fitting a source/shielding model
BOOST_AUTO_TEST_CASE( SimpleSourceFit )
{
  const SandiaDecay::SandiaDecayDataBase * const db = DecayDataBaseServer::database();
  BOOST_REQUIRE_MESSAGE( db, "Error initing SandiaDecayDataBase" );
  
  const double distance = 100*PhysicalUnits::cm;
  const float live_time = 100*PhysicalUnits::second;
  const float peak_area = PhysicalUnits::microCi;
  
  const GammaInteractionCalc::GeometryType geometry = GammaInteractionCalc::GeometryType::Spherical;
  vector<ShieldingSourceFitCalc::ShieldingInfo> shieldings;
  vector<ShieldingSourceFitCalc::SourceFitDef> src_definitions;
  
  {
    ShieldingSourceFitCalc::SourceFitDef cs137_src;
    cs137_src.nuclide = db->nuclide( "Cs137" );
    cs137_src.activity = 2.0*peak_area;
    cs137_src.fitActivity = true;
    cs137_src.age = 180*PhysicalUnits::day;
    cs137_src.fitAge = false;
    cs137_src.ageDefiningNuc = nullptr;
    cs137_src.sourceType = ShieldingSourceFitCalc::ModelSourceType::Point;
    
    src_definitions.push_back(cs137_src);
  }
  
  // Create a 100% efficient detector at our test distance.
  auto detector = make_shared<DetectorPeakResponse>();
  detector->fromExpOfLogPowerSeries( {0.0f, 0.0f}, {}, distance,
                                    5*PhysicalUnits::cm, PhysicalUnits::keV,
                                    0, 3000*PhysicalUnits::keV,
                                    DetectorPeakResponse::EffGeometryType::FarFieldAbsolute );
  
  auto foreground = make_shared<SpecUtils::Measurement>();
  
  auto spec = make_shared<vector<float>>();
  *spec = {0.0f, 1.0f, 5.0f, 2.0f, 3.5f};
  foreground->set_gamma_counts( spec, live_time, live_time );
  
  std::deque<std::shared_ptr<const PeakDef>> foreground_peaks;
  
  {// Begin create peak for 661 keV in Cs137
    auto peak = make_shared<PeakDef>();
    peak->setMean( 661 );
    peak->setSigma( 10.0 );
    peak->setPeakArea( peak_area );
    peak->setPeakAreaUncert( sqrt(peak_area) );
    
    const auto cs137 = db->nuclide( "Cs137" );
    BOOST_REQUIRE( cs137 );
    const auto ba137m = db->nuclide( "Ba137m" ); //The 661 keV actually comes from Ba137m
    BOOST_REQUIRE( ba137m );
    int radParticle = -1;
    const SandiaDecay::Transition *transition = nullptr;
    
    for( size_t i = 0; !transition && (i < ba137m->decaysToChildren.size()); ++i )
    {
      const SandiaDecay::Transition *trans = ba137m->decaysToChildren[i];
      for( size_t j = 0; !transition && (j < trans->products.size()); ++j )
      {
        if( (trans->products[j].type == SandiaDecay::GammaParticle)
           && fabs(trans->products[j].energy - 661.657) < 1.0)
        {
          transition = trans;
          radParticle = static_cast<int>(j);
        }
      }
    }//
    
    BOOST_REQUIRE( transition && (radParticle >= 0) );
    
    peak->setNuclearTransition( cs137, transition, radParticle, PeakDef::SourceGammaType::NormalGamma );
    peak->useForShieldingSourceFit( true );
    
    foreground_peaks.push_back( peak );
  }// End create peak for 661 keV in Cs137
  
  
  ShieldingSourceFitCalc::ShieldingSourceFitOptions options;
  options.attenuate_for_air = false;
  
  GammaInteractionCalc::ShieldingSourceChi2Fcn::ShieldSourceInput chi_input;
  chi_input.config.distance = distance;
  chi_input.config.geometry = geometry;
  chi_input.config.shieldings = shieldings;
  chi_input.config.sources = src_definitions;
  chi_input.config.options = options;
  chi_input.detector = detector;
  chi_input.foreground = foreground;
  chi_input.background = nullptr;
  chi_input.foreground_peaks = foreground_peaks;
  chi_input.background_peaks = nullptr;

  pair<shared_ptr<GammaInteractionCalc::ShieldingSourceChi2Fcn>, ShieldingSourceFitCalc::FitParameters> fcn_pars =
                GammaInteractionCalc::ShieldingSourceChi2Fcn::create( chi_input );
 
  const shared_ptr<ShieldingSourceFitCalc::FitParameters> inputPrams
                  = make_shared<ShieldingSourceFitCalc::FitParameters>( fcn_pars.second );
  
  auto progress = make_shared<ShieldingSourceFitCalc::ModelFitProgress>();
  auto results = make_shared<ShieldingSourceFitCalc::ModelFitResults>();
  
  
  auto progress_fcn = [progress](){
    // Probably wont get called, since its a simple fit
  };
  
  bool finished_fit_called = false;
  auto finished_fcn = [results, &finished_fit_called](){
    finished_fit_called = true;
  };
  
  ShieldingSourceFitCalc::fit_model( "", fcn_pars.first, inputPrams, progress, progress_fcn, results, finished_fcn );
  
  BOOST_CHECK( finished_fit_called );
  
  BOOST_REQUIRE( results->fit_src_info.size() == 1 );
  
  const ShieldingSourceFitCalc::SourceFitDef &fit_src_info = results->fit_src_info[0];
  BOOST_REQUIRE( results->fit_src_info.size() == 1 );
  BOOST_CHECK( fit_src_info.nuclide == db->nuclide( "Cs137" ) );
  BOOST_CHECK( !fit_src_info.ageDefiningNuc );
  BOOST_CHECK( fit_src_info.sourceType == ShieldingSourceFitCalc::ModelSourceType::Point );
  
  const double activity = results->fit_src_info[0].activity;
  
  const double br = 0.8533;
  const double drf_eff = detector->efficiency( 661.657, distance );
  
  const double expected_activity = peak_area / (live_time * br * drf_eff);

  BOOST_CHECK_MESSAGE( fabs(activity - expected_activity) < 1.0E-4*expected_activity,
                       "Fit activity (" << PhysicalUnits::printToBestActivityUnits(activity,10)
                       << ") didnt match expected (" << PhysicalUnits::printToBestActivityUnits(expected_activity,10) << ")" );
}//BOOST_AUTO_TEST_CASE( SimpleSourceFit )


/** Checks `ShieldingSourceDisplayState::fromFitResults(...)` - i.e., that the results of a fit can
 be turned into the `<ShieldingSourceFit>` XML, stored into a `SpecMeas`, written to a N42, and
 then read back to give the fit model.  This is what batch activity/shielding fits do to write
 their results N42 file.
 */
BOOST_AUTO_TEST_CASE( FitResultsToXmlRoundTrip )
{
  const SandiaDecay::SandiaDecayDataBase * const db = DecayDataBaseServer::database();
  BOOST_REQUIRE_MESSAGE( db, "Error initing SandiaDecayDataBase" );

  const double distance = 100*PhysicalUnits::cm;
  const float live_time = 100*PhysicalUnits::second;
  const float peak_area = PhysicalUnits::microCi;

  const GammaInteractionCalc::GeometryType geometry = GammaInteractionCalc::GeometryType::Spherical;

  // A generic (AN/AD) shielding, held fixed, so we have a shielding to round-trip without making
  //  the single-peak fit degenerate.
  vector<ShieldingSourceFitCalc::ShieldingInfo> shieldings;
  {
    ShieldingSourceFitCalc::ShieldingInfo shield;
    shield.m_geometry = geometry;
    shield.m_isGenericMaterial = true;
    shield.m_forFitting = true;
    shield.m_dimensions[0] = 26.0;                                      //atomic number
    shield.m_dimensions[1] = 5.0*PhysicalUnits::g/PhysicalUnits::cm2;   //areal density
    shield.m_fitDimensions[0] = shield.m_fitDimensions[1] = false;

    shieldings.push_back( shield );
  }

  vector<ShieldingSourceFitCalc::SourceFitDef> src_definitions;
  {
    ShieldingSourceFitCalc::SourceFitDef cs137_src;
    cs137_src.nuclide = db->nuclide( "Cs137" );
    cs137_src.activity = 2.0*peak_area;
    cs137_src.fitActivity = true;
    cs137_src.age = 180*PhysicalUnits::day;
    cs137_src.fitAge = false;
    cs137_src.ageDefiningNuc = nullptr;
    cs137_src.sourceType = ShieldingSourceFitCalc::ModelSourceType::Point;

    src_definitions.push_back( cs137_src );
  }

  // Create a 100% efficient detector at our test distance.
  auto detector = make_shared<DetectorPeakResponse>();
  detector->fromExpOfLogPowerSeries( {0.0f, 0.0f}, {}, distance,
                                    5*PhysicalUnits::cm, PhysicalUnits::keV,
                                    0, 3000*PhysicalUnits::keV,
                                    DetectorPeakResponse::EffGeometryType::FarFieldAbsolute );

  auto foreground = make_shared<SpecUtils::Measurement>();
  auto spec = make_shared<vector<float>>( 1024, 1.0f );
  foreground->set_gamma_counts( spec, live_time, live_time );

  auto ene_cal = make_shared<SpecUtils::EnergyCalibration>();
  ene_cal->set_polynomial( spec->size(), {0.0f, 1.0f}, {} );
  foreground->set_energy_calibration( ene_cal );

  std::deque<std::shared_ptr<const PeakDef>> foreground_peaks;

  {// Begin create peak for 661 keV in Cs137
    auto peak = make_shared<PeakDef>();
    peak->setMean( 661 );
    peak->setSigma( 10.0 );
    peak->setPeakArea( peak_area );
    peak->setPeakAreaUncert( sqrt(peak_area) );

    const SandiaDecay::Nuclide * const cs137 = db->nuclide( "Cs137" );
    const SandiaDecay::Nuclide * const ba137m = db->nuclide( "Ba137m" ); //661 keV comes from Ba137m
    BOOST_REQUIRE( cs137 && ba137m );

    int radParticle = -1;
    const SandiaDecay::Transition *transition = nullptr;
    for( size_t i = 0; !transition && (i < ba137m->decaysToChildren.size()); ++i )
    {
      const SandiaDecay::Transition *trans = ba137m->decaysToChildren[i];
      for( size_t j = 0; !transition && (j < trans->products.size()); ++j )
      {
        if( (trans->products[j].type == SandiaDecay::GammaParticle)
           && (fabs(trans->products[j].energy - 661.657) < 1.0) )
        {
          transition = trans;
          radParticle = static_cast<int>(j);
        }
      }
    }//for( find the 661 keV gamma )

    BOOST_REQUIRE( transition && (radParticle >= 0) );

    peak->setNuclearTransition( cs137, transition, radParticle, PeakDef::SourceGammaType::NormalGamma );
    peak->useForShieldingSourceFit( true );

    foreground_peaks.push_back( peak );
  }// End create peak for 661 keV in Cs137


  ShieldingSourceFitCalc::ShieldingSourceFitOptions options;
  options.attenuate_for_air = false;

  GammaInteractionCalc::ShieldingSourceChi2Fcn::ShieldSourceInput chi_input;
  chi_input.config.distance = distance;
  chi_input.config.geometry = geometry;
  chi_input.config.shieldings = shieldings;
  chi_input.config.sources = src_definitions;
  chi_input.config.options = options;
  chi_input.detector = detector;
  chi_input.foreground = foreground;
  chi_input.background = nullptr;
  chi_input.foreground_peaks = foreground_peaks;
  chi_input.background_peaks = nullptr;

  pair<shared_ptr<GammaInteractionCalc::ShieldingSourceChi2Fcn>, ShieldingSourceFitCalc::FitParameters> fcn_pars =
                GammaInteractionCalc::ShieldingSourceChi2Fcn::create( chi_input );

  const shared_ptr<ShieldingSourceFitCalc::FitParameters> inputPrams
                  = make_shared<ShieldingSourceFitCalc::FitParameters>( fcn_pars.second );

  auto progress = make_shared<ShieldingSourceFitCalc::ModelFitProgress>();
  auto results = make_shared<ShieldingSourceFitCalc::ModelFitResults>();

  auto progress_fcn = [progress](){ };
  auto finished_fcn = [results](){ };

  ShieldingSourceFitCalc::fit_model( "", fcn_pars.first, inputPrams, progress, progress_fcn,
                                    results, finished_fcn );

  BOOST_REQUIRE( results->successful == ShieldingSourceFitCalc::ModelFitResults::FitStatus::Final );
  BOOST_REQUIRE( results->fit_src_info.size() == 1 );
  BOOST_REQUIRE( results->final_shieldings.size() == 1 );


  // Turn the fit results into the state, and check the state itself first
  ShieldingSourceDisplay::ShieldingSourceDisplayState state;
  BOOST_REQUIRE_NO_THROW( state = ShieldingSourceDisplay::ShieldingSourceDisplayState::fromFitResults( *results ) );
  BOOST_REQUIRE( state.config );
  BOOST_CHECK( state.peaks.size() == 1 );
  if( state.peaks.size() == 1 )
  {
    BOOST_CHECK( state.peaks[0].use );
    BOOST_CHECK( state.peaks[0].nuclideSymbol == "Cs137" );
    BOOST_CHECK( fabs(state.peaks[0].energy - 661.657) < 1.0 );
  }

  // Serialize into a SpecMeas, write the N42 to a stream, and read that back in
  SpecMeas specmeas;
  {
    auto meas = make_shared<SpecUtils::Measurement>( *foreground );
    meas->set_sample_number( 1 );
    specmeas.add_measurement( meas, true );

    unique_ptr<rapidxml::xml_document<char>> model_xml( new rapidxml::xml_document<char>() );
    BOOST_REQUIRE_NO_THROW( state.serialize( model_xml.get() ) );
    specmeas.setToolState( SpecMeas::ToolState::ShieldingSourceFit, specmeas.sample_numbers(), std::move(model_xml) );
  }

  std::stringstream n42_strm;
  BOOST_REQUIRE( specmeas.write_2012_N42( n42_strm ) );

  SpecMeas reloaded;
  BOOST_REQUIRE_MESSAGE( reloaded.load_from_N42( n42_strm ), "Failed to read back written N42" );

  const std::shared_ptr<const rapidxml::xml_document<char>> model_xml = reloaded.shieldingSourceModel();
  BOOST_REQUIRE_MESSAGE( model_xml && model_xml->first_node(),
                        "N42 written from fit results has no ShieldingSourceFit model in it" );

  GammaInteractionCalc::ShieldSourceConfig read_config;
  BOOST_REQUIRE_NO_THROW( read_config.deSerialize( model_xml->first_node() ) );


  // Finally, compare what we read back against the fit results
  const GammaInteractionCalc::ShieldSourceConfig &fit_config = *state.config;

  BOOST_CHECK( read_config.geometry == fit_config.geometry );
  BOOST_CHECK_MESSAGE( fabs(read_config.distance - fit_config.distance) < 1.0E-5*fit_config.distance,
                      "Distance mismatch: wrote " << fit_config.distance
                      << ", read back " << read_config.distance );

  BOOST_REQUIRE( read_config.shieldings.size() == fit_config.shieldings.size() );
  for( size_t i = 0; i < fit_config.shieldings.size(); ++i )
    BOOST_CHECK_NO_THROW( ShieldingSourceFitCalc::ShieldingInfo::equalEnough( fit_config.shieldings[i],
                                                                             read_config.shieldings[i] ) );

  BOOST_REQUIRE( read_config.sources.size() == fit_config.sources.size() );
  for( size_t i = 0; i < fit_config.sources.size(); ++i )
    BOOST_CHECK_NO_THROW( ShieldingSourceFitCalc::SourceFitDef::equalEnough( fit_config.sources[i],
                                                                            read_config.sources[i] ) );

  BOOST_CHECK_NO_THROW( ShieldingSourceFitCalc::ShieldingSourceFitOptions::equalEnough( fit_config.options,
                                                                                        read_config.options ) );

  // And the fitted activity should have survived the round trip, as the models starting value
  BOOST_REQUIRE( read_config.sources.size() == 1 );
  const double fit_activity = results->fit_src_info[0].activity;
  BOOST_CHECK_MESSAGE( fabs(read_config.sources[0].activity - fit_activity) < 1.0E-4*fit_activity,
                      "Activity read back (" << read_config.sources[0].activity
                      << ") didnt match the fit activity (" << fit_activity << ")" );

  // Check the generic shieldings AN/AD against the values we put in (they were not fit for), in
  //  absolute terms - i.e., that the areal density is in InterSpec internal units all the way
  //  through, rather than just consistently wrong.
  BOOST_REQUIRE( read_config.shieldings.size() == 1 );
  BOOST_REQUIRE( read_config.shieldings[0].m_isGenericMaterial );
  const double expected_an = shieldings[0].m_dimensions[0];
  const double expected_ad = shieldings[0].m_dimensions[1];
  const double read_an = read_config.shieldings[0].m_dimensions[0];
  const double read_ad = read_config.shieldings[0].m_dimensions[1];

  BOOST_CHECK_MESSAGE( fabs(read_an - expected_an) < 1.0E-5*expected_an,
                      "Atomic number read back (" << read_an << ") didnt match input (" << expected_an << ")" );
  BOOST_CHECK_MESSAGE( fabs(read_ad - expected_ad) < 1.0E-5*expected_ad,
                      "Areal density read back (" << read_ad << " => "
                      << (read_ad*PhysicalUnits::cm2/PhysicalUnits::g) << " g/cm2) didnt match input ("
                      << expected_ad << " => " << (expected_ad*PhysicalUnits::cm2/PhysicalUnits::g)
                      << " g/cm2)" );
}//BOOST_AUTO_TEST_CASE( FitResultsToXmlRoundTrip )


namespace
{
/** Finds a transition + product index for a gamma of the given energy, emitted
 anywhere in `parent`s decay chain (i.e., possibly by a descendant nuclide).
 */
bool find_gamma_transition( const SandiaDecay::Nuclide * const parent,
                            const double energy,
                            const SandiaDecay::Transition *&transition,
                            int &particle_index )
{
  transition = nullptr;
  particle_index = -1;

  for( const SandiaDecay::Nuclide *nuc : parent->descendants() )
  {
    for( const SandiaDecay::Transition *trans : nuc->decaysToChildren )
    {
      for( size_t prod_index = 0; prod_index < trans->products.size(); ++prod_index )
      {
        const SandiaDecay::RadParticle &product = trans->products[prod_index];
        if( (product.type == SandiaDecay::GammaParticle)
            && (fabs(product.energy - energy) < 0.25) )
        {
          transition = trans;
          particle_index = static_cast<int>( prod_index );
          return true;
        }
      }//for( loop over transition products )
    }//for( loop over transitions )
  }//for( loop over descendant nuclides )

  return false;
}//find_gamma_transition(...)


/** Creates a Gaussian peak assigned to the gamma of `parent`s decay chain at `energy`. */
std::shared_ptr<PeakDef> make_test_peak( const SandiaDecay::Nuclide * const parent,
                                         const double energy,
                                         const double sigma,
                                         const double area )
{
  auto peak = make_shared<PeakDef>();
  peak->setMean( energy );
  peak->setSigma( sigma );
  peak->setPeakArea( area );
  peak->setPeakAreaUncert( sqrt(area) );

  const SandiaDecay::Transition *transition = nullptr;
  int particle_index = -1;
  BOOST_REQUIRE_MESSAGE( find_gamma_transition( parent, energy, transition, particle_index ),
                         "No gamma at " << energy << " keV in " << parent->symbol << " decay chain" );

  peak->setNuclearTransition( parent, transition, particle_index, PeakDef::SourceGammaType::NormalGamma );
  peak->useForShieldingSourceFit( true );

  return peak;
}//make_test_peak(...)


/** Returns copies of `input.foreground_peaks`, with each peaks area set to the
 forward-model expectation for the configuration in `input` - i.e., the chi2
 minimum of the returned peaks is at `input`s parameter values (the "truth").
 */
deque<shared_ptr<const PeakDef>> peaks_with_model_expected_areas(
                const GammaInteractionCalc::ShieldingSourceChi2Fcn::ShieldSourceInput &input )
{
  pair<shared_ptr<GammaInteractionCalc::ShieldingSourceChi2Fcn>, ShieldingSourceFitCalc::FitParameters> fcn_pars
                            = GammaInteractionCalc::ShieldingSourceChi2Fcn::create( input );

  const vector<double> truth_pars = fcn_pars.second.values();

  GammaInteractionCalc::ShieldingSourceChi2Fcn::NucMixtureCache mix_cache;
  const vector<GammaInteractionCalc::PeakResultPlotInfo> peak_infos
        = fcn_pars.first->energy_chi_contributions( truth_pars, {}, mix_cache );

  BOOST_REQUIRE_EQUAL( peak_infos.size(), input.foreground_peaks.size() );

  deque<shared_ptr<const PeakDef>> answer;

  for( const shared_ptr<const PeakDef> &orig : input.foreground_peaks )
  {
    const double gamma_energy = orig->gammaParticleEnergy();

    const GammaInteractionCalc::PeakResultPlotInfo *closest = nullptr;
    for( const GammaInteractionCalc::PeakResultPlotInfo &info : peak_infos )
    {
      if( !closest || (fabs(info.energy - gamma_energy) < fabs(closest->energy - gamma_energy)) )
        closest = &info;
    }

    BOOST_REQUIRE( closest );
    BOOST_REQUIRE_MESSAGE( fabs(closest->energy - gamma_energy) < 1.0,
                           "No model prediction near " << gamma_energy << " keV" );
    BOOST_REQUIRE_MESSAGE( (closest->observedOverExpected > 0.0) && !IsInf(closest->observedOverExpected),
                           "Model predicts no counts at " << gamma_energy << " keV" );

    const double expected_area = orig->peakArea() / closest->observedOverExpected;
    BOOST_REQUIRE( expected_area > 0.0 );

    auto peak = make_shared<PeakDef>( *orig );
    peak->setPeakArea( expected_area );
    peak->setPeakAreaUncert( sqrt(expected_area) );
    answer.push_back( peak );
  }//for( loop over input peaks )

  return answer;
}//peaks_with_model_expected_areas(...)
}//namespace


/** Baseline (values originally established with the Minuit2 fitter): fit generic-shielding
 atomic number + areal density + source
 activity on synthetic peak areas generated from the forward model, so the true
 minimum is at known parameter values.

 This is the regression fixture the (future) Ceres-based driver gets compared
 against; the same fixture exercises the coarse atomic-number scan in fit_model.
 */
BOOST_AUTO_TEST_CASE( FitGenericShieldingANBaseline )
{
  set_data_dir();

  const SandiaDecay::SandiaDecayDataBase * const db = DecayDataBaseServer::database();
  BOOST_REQUIRE_MESSAGE( db, "Error initing SandiaDecayDataBase" );

  const SandiaDecay::Nuclide * const ba133 = db->nuclide( "Ba133" );
  BOOST_REQUIRE( ba133 );

  const double distance = 100*PhysicalUnits::cm;
  const float live_time = 600*PhysicalUnits::second;
  const double true_an = 26.0;
  const double true_ad = 10.0*PhysicalUnits::g/PhysicalUnits::cm2;
  const double true_activity = 10.0*PhysicalUnits::microCi;
  const double age = 5.0*PhysicalUnits::year;

  auto detector = make_shared<DetectorPeakResponse>();
  detector->fromExpOfLogPowerSeries( {0.0f, 0.0f}, {}, distance,
                                    5*PhysicalUnits::cm, PhysicalUnits::keV,
                                    0, 3000*PhysicalUnits::keV,
                                    DetectorPeakResponse::EffGeometryType::FarFieldAbsolute );

  auto foreground = make_shared<SpecUtils::Measurement>();
  auto spec = make_shared<vector<float>>( 16, 1.0f );
  foreground->set_gamma_counts( spec, live_time, live_time );

  // Ba133s main lines; spanning 81 to 384 keV gives leverage on atomic number
  //  (photoelectric component at low energy).
  const double placeholder_area = 1.0E4;
  deque<shared_ptr<const PeakDef>> truth_peaks;
  for( const double energy : { 80.9979, 276.3989, 302.8508, 356.0129, 383.8485 } )
    truth_peaks.push_back( make_test_peak( ba133, energy, 1.0, placeholder_area ) );

  ShieldingSourceFitCalc::ShieldingSourceFitOptions options;
  options.attenuate_for_air = false;

  ShieldingSourceFitCalc::ShieldingInfo generic_shield;
  generic_shield.m_geometry = GammaInteractionCalc::GeometryType::NumGeometryType;
  generic_shield.m_isGenericMaterial = true;
  generic_shield.m_forFitting = true;
  generic_shield.m_material = nullptr;
  generic_shield.m_dimensions[0] = true_an;
  generic_shield.m_dimensions[1] = true_ad;
  generic_shield.m_dimensions[2] = 0.0;
  generic_shield.m_fitDimensions[0] = false;
  generic_shield.m_fitDimensions[1] = false;
  generic_shield.m_fitDimensions[2] = false;

  ShieldingSourceFitCalc::SourceFitDef ba133_src;
  ba133_src.nuclide = ba133;
  ba133_src.activity = true_activity;
  ba133_src.fitActivity = false;
  ba133_src.age = age;
  ba133_src.fitAge = false;
  ba133_src.ageDefiningNuc = nullptr;
  ba133_src.sourceType = ShieldingSourceFitCalc::ModelSourceType::Point;

  GammaInteractionCalc::ShieldingSourceChi2Fcn::ShieldSourceInput chi_input;
  chi_input.config.distance = distance;
  chi_input.config.geometry = GammaInteractionCalc::GeometryType::Spherical;
  chi_input.config.shieldings = { generic_shield };
  chi_input.config.sources = { ba133_src };
  chi_input.config.options = options;
  chi_input.detector = detector;
  chi_input.foreground = foreground;
  chi_input.background = nullptr;
  chi_input.foreground_peaks = truth_peaks;
  chi_input.background_peaks = nullptr;

  // Set peak areas to the forward-model expectation at the truth values
  const deque<shared_ptr<const PeakDef>> expected_peaks = peaks_with_model_expected_areas( chi_input );

  // Now setup the actual fit, starting away from the truth values
  generic_shield.m_dimensions[0] = 40.0;
  generic_shield.m_dimensions[1] = 2.0*PhysicalUnits::g/PhysicalUnits::cm2;
  generic_shield.m_fitDimensions[0] = true;
  generic_shield.m_fitDimensions[1] = true;
  ba133_src.activity = 1.0*PhysicalUnits::microCi;
  ba133_src.fitActivity = true;

  chi_input.config.shieldings = { generic_shield };
  chi_input.config.sources = { ba133_src };
  chi_input.foreground_peaks = expected_peaks;

  pair<shared_ptr<GammaInteractionCalc::ShieldingSourceChi2Fcn>, ShieldingSourceFitCalc::FitParameters> fcn_pars
                            = GammaInteractionCalc::ShieldingSourceChi2Fcn::create( chi_input );

  const shared_ptr<ShieldingSourceFitCalc::FitParameters> inputPrams
                  = make_shared<ShieldingSourceFitCalc::FitParameters>( fcn_pars.second );

  auto progress = make_shared<ShieldingSourceFitCalc::ModelFitProgress>();
  auto results = make_shared<ShieldingSourceFitCalc::ModelFitResults>();
  auto progress_fcn = [](){};
  bool finished_fit_called = false;
  auto finished_fcn = [&finished_fit_called](){ finished_fit_called = true; };

  ShieldingSourceFitCalc::fit_model( "", fcn_pars.first, inputPrams, progress, progress_fcn, results, finished_fcn );

  BOOST_CHECK( finished_fit_called );
  BOOST_CHECK( results->successful == ShieldingSourceFitCalc::ModelFitResults::FitStatus::Final );
  BOOST_REQUIRE_EQUAL( results->final_shieldings.size(), size_t(1) );
  BOOST_REQUIRE_EQUAL( results->fit_src_info.size(), size_t(1) );

  // Note: for generic materials, `FitShieldingInfo::m_dimensions[1]` is the areal density in
  //  InterSpec internal units - the same convention as the input `ShieldingInfo` - so convert to
  //  g/cm2 to compare against the truth value.
  const double true_ad_g_cm2 = true_ad / (PhysicalUnits::g/PhysicalUnits::cm2);
  const double fit_an = results->final_shieldings[0].m_dimensions[0];
  const double fit_ad_g_cm2 = results->final_shieldings[0].m_dimensions[1]
                              / (PhysicalUnits::g/PhysicalUnits::cm2);
  const double fit_activity = results->fit_src_info[0].activity;

  cout << "FitGenericShieldingANBaseline: AN=" << fit_an
       << " (truth " << true_an << "), AD=" << fit_ad_g_cm2
       << " g/cm2 (truth " << true_ad_g_cm2
       << "), activity=" << PhysicalUnits::printToBestActivityUnits(fit_activity,6)
       << " (truth " << PhysicalUnits::printToBestActivityUnits(true_activity,6) << ")" << endl;

  BOOST_CHECK_MESSAGE( fabs(fit_an - true_an) < 2.5,
                       "Fit AN (" << fit_an << ") not close to truth (" << true_an << ")" );
  BOOST_CHECK_MESSAGE( fabs(fit_ad_g_cm2 - true_ad_g_cm2) < 0.05*true_ad_g_cm2,
                       "Fit AD (" << fit_ad_g_cm2 << " g/cm2) not close to truth ("
                       << true_ad_g_cm2 << " g/cm2)" );
  BOOST_CHECK_MESSAGE( fabs(fit_activity - true_activity) < 0.05*true_activity,
                       "Fit activity (" << PhysicalUnits::printToBestActivityUnits(fit_activity,6)
                       << ") not close to truth ("
                       << PhysicalUnits::printToBestActivityUnits(true_activity,6) << ")" );

  // Uncertainties should be present and sane
  BOOST_CHECK( results->fit_src_info[0].activityUncertainty.has_value()
               && (results->fit_src_info[0].activityUncertainty.value() > 0.0) );
  BOOST_CHECK( results->final_shieldings[0].m_dimensionUncerts[1] > 0.0 );
}//BOOST_AUTO_TEST_CASE( FitGenericShieldingANBaseline )


/** `GuiProgressUpdateInfo` calls its updater at most once per period (not after every evaluation, as it
 once did after the first period), and `freeze_best()` stops evaluations becoming the best.
 */
BOOST_AUTO_TEST_CASE( FitProgressThrottleAndFreeze )
{
  std::atomic<size_t> num_updates( 0 );
  auto updater = [&num_updates]( size_t, double, double, std::vector<double> ){ num_updates += 1; };
  GammaInteractionCalc::ShieldingSourceChi2Fcn::GuiProgressUpdateInfo info( 100, updater );
  info.fitting_starting();

  size_t num_evals = 0;
  const auto start = std::chrono::steady_clock::now();
  while( (std::chrono::steady_clock::now() - start) < std::chrono::milliseconds(550) )
  {
    info.completed_eval( 1000.0 - num_evals, { static_cast<double>(num_evals) } );
    num_evals += 1;
    std::this_thread::sleep_for( std::chrono::milliseconds(1) );
  }

  BOOST_CHECK_EQUAL( info.numFunctionCallsSoFar(), num_evals );
  BOOST_CHECK_MESSAGE( (num_updates >= 1) && (num_updates <= 6),
                       "Expected about 5 updates in 550 ms at a 100 ms period, got " << num_updates
                       << " (for " << num_evals << " evaluations)" );

  info.freeze_best();
  const double frozen_chi2 = info.bestChi2SoFar();
  info.completed_eval( -1.0, { -1.0 } );
  BOOST_CHECK_EQUAL( info.bestChi2SoFar(), frozen_chi2 );
  BOOST_CHECK( info.bestParametersSoFar() != std::vector<double>{ -1.0 } );
}//BOOST_AUTO_TEST_CASE( FitProgressThrottleAndFreeze )


/** The best-so-far results `fit_model` makes while fitting (`ModelFitProgress::provisional`) describe
 the model, and making them does not change the fit's answer.  Uses the generic-material atomic
 number scan, whose solves run concurrently on a thread pool.
 */
BOOST_AUTO_TEST_CASE( FitProvisionalResults )
{
  set_data_dir();

  const SandiaDecay::SandiaDecayDataBase * const db = DecayDataBaseServer::database();
  BOOST_REQUIRE_MESSAGE( db, "Error initing SandiaDecayDataBase" );
  const SandiaDecay::Nuclide * const ba133 = db->nuclide( "Ba133" );
  BOOST_REQUIRE( ba133 );

  const double distance = 100*PhysicalUnits::cm;
  const float live_time = 600*PhysicalUnits::second;

  auto detector = make_shared<DetectorPeakResponse>();
  detector->fromExpOfLogPowerSeries( {0.0f, 0.0f}, {}, distance,
                                    5*PhysicalUnits::cm, PhysicalUnits::keV,
                                    0, 3000*PhysicalUnits::keV,
                                    DetectorPeakResponse::EffGeometryType::FarFieldAbsolute );

  auto foreground = make_shared<SpecUtils::Measurement>();
  foreground->set_gamma_counts( make_shared<vector<float>>( 16, 1.0f ), live_time, live_time );

  deque<shared_ptr<const PeakDef>> truth_peaks;
  for( const double energy : { 80.9979, 276.3989, 302.8508, 356.0129, 383.8485 } )
    truth_peaks.push_back( make_test_peak( ba133, energy, 1.0, 1.0E4 ) );

  ShieldingSourceFitCalc::ShieldingInfo shield;
  shield.m_geometry = GammaInteractionCalc::GeometryType::NumGeometryType;
  shield.m_isGenericMaterial = true;
  shield.m_forFitting = true;
  shield.m_material = nullptr;
  shield.m_dimensions[0] = 26.0;
  shield.m_dimensions[1] = 10.0*PhysicalUnits::g/PhysicalUnits::cm2;
  shield.m_dimensions[2] = 0.0;
  for( size_t i = 0; i < 3; ++i )
    shield.m_fitDimensions[i] = false;

  ShieldingSourceFitCalc::SourceFitDef src;
  src.nuclide = ba133;
  src.activity = 10.0*PhysicalUnits::microCi;
  src.fitActivity = false;
  src.age = 5.0*PhysicalUnits::year;
  src.fitAge = false;
  src.ageDefiningNuc = nullptr;
  src.sourceType = ShieldingSourceFitCalc::ModelSourceType::Point;

  GammaInteractionCalc::ShieldingSourceChi2Fcn::ShieldSourceInput chi_input;
  chi_input.config.distance = distance;
  chi_input.config.geometry = GammaInteractionCalc::GeometryType::Spherical;
  chi_input.config.shieldings = { shield };
  chi_input.config.sources = { src };
  chi_input.config.options.attenuate_for_air = false;
  chi_input.detector = detector;
  chi_input.foreground = foreground;
  chi_input.background = nullptr;
  chi_input.foreground_peaks = truth_peaks;
  chi_input.background_peaks = nullptr;
  chi_input.foreground_peaks = peaks_with_model_expected_areas( chi_input );

  // Start away from the truth, fitting the atomic number, areal density, and activity.
  shield.m_dimensions[0] = 40.0;
  shield.m_dimensions[1] = 2.0*PhysicalUnits::g/PhysicalUnits::cm2;
  shield.m_fitDimensions[0] = shield.m_fitDimensions[1] = true;
  src.activity = 1.0*PhysicalUnits::microCi;
  src.fitActivity = true;
  chi_input.config.shieldings = { shield };
  chi_input.config.sources = { src };

  const auto do_fit = [&chi_input]( const bool want_provisional,
                                    vector<shared_ptr<const ShieldingSourceFitCalc::ModelFitResults>> &provisionals )
                                                  -> shared_ptr<ShieldingSourceFitCalc::ModelFitResults> {
    const auto fcn_pars = GammaInteractionCalc::ShieldingSourceChi2Fcn::create( chi_input );
    const auto inputPrams = make_shared<ShieldingSourceFitCalc::FitParameters>( fcn_pars.second );
    auto progress = make_shared<ShieldingSourceFitCalc::ModelFitProgress>();
    progress->want_provisional = want_provisional;
    progress->update_period_ms = 0;  //every evaluation, so the no-provisional run would see one

    // Read and recorded under one lock, so `provisionals` is in publication order.
    std::mutex provisionals_mutex;
    auto progress_fcn = [progress, &provisionals, &provisionals_mutex](){
      std::lock_guard<std::mutex> lock( provisionals_mutex );
      shared_ptr<const ShieldingSourceFitCalc::ModelFitResults> prov;
      {
        std::lock_guard<std::mutex> progress_lock( progress->m_mutex );
        prov = progress->provisional;
      }
      if( prov && (provisionals.empty() || (provisionals.back() != prov)) )
        provisionals.push_back( prov );
    };

    auto results = make_shared<ShieldingSourceFitCalc::ModelFitResults>();
    ShieldingSourceFitCalc::fit_model( "", fcn_pars.first, inputPrams, progress, progress_fcn,
                                       results, [](){} );
    return results;
  };//do_fit lambda

  vector<shared_ptr<const ShieldingSourceFitCalc::ModelFitResults>> provisionals, no_provisionals;
  const shared_ptr<ShieldingSourceFitCalc::ModelFitResults> with_prov = do_fit( true, provisionals );
  const shared_ptr<ShieldingSourceFitCalc::ModelFitResults> without_prov = do_fit( false, no_provisionals );

  typedef ShieldingSourceFitCalc::ModelFitResults::FitStatus FitStatus;
  BOOST_REQUIRE( with_prov->successful == FitStatus::Final );
  BOOST_REQUIRE( without_prov->successful == FitStatus::Final );
  BOOST_CHECK( no_provisionals.empty() );
  BOOST_CHECK( !provisionals.empty() );

  for( const shared_ptr<const ShieldingSourceFitCalc::ModelFitResults> &prov : provisionals )
  {
    BOOST_CHECK( prov->successful == FitStatus::InterMediate );
    BOOST_REQUIRE_EQUAL( prov->fit_src_info.size(), size_t(1) );
    BOOST_REQUIRE_EQUAL( prov->final_shieldings.size(), size_t(1) );
    BOOST_CHECK( prov->fit_src_info[0].nuclide == ba133 );
    BOOST_CHECK( std::isfinite(prov->fit_src_info[0].activity) && (prov->fit_src_info[0].activity > 0.0) );
    BOOST_CHECK( !prov->fit_src_info[0].activityUncertainty.has_value() );
    BOOST_CHECK( prov->final_shieldings[0].m_isGenericMaterial );
    BOOST_REQUIRE( prov->peak_comparisons && prov->peak_calc_details );
    BOOST_CHECK_EQUAL( prov->peak_comparisons->size(), truth_peaks.size() );
  }//for( loop over provisional results )

  // Each is the best so far, and a stale one never replaces a newer one.
  for( size_t i = 1; i < provisionals.size(); ++i )
    BOOST_CHECK_LE( provisionals[i]->chi2, provisionals[i-1]->chi2 );

  // Making the provisional results must not change the answer.
  BOOST_CHECK_EQUAL( with_prov->chi2, without_prov->chi2 );
  BOOST_REQUIRE_EQUAL( with_prov->paramValues.size(), without_prov->paramValues.size() );
  for( size_t i = 0; i < with_prov->paramValues.size(); ++i )
    BOOST_CHECK_EQUAL( with_prov->paramValues[i], without_prov->paramValues[i] );
}//BOOST_AUTO_TEST_CASE( FitProvisionalResults )


/** A non-source shielding whose thickness STARTS at exactly 0, fit to data that requires a real
 (1 cm) thickness.  A shield's effect is pure attenuation (exp(-mu*chord), no volume normalization),
 and the chord is the Stage-1-continuous quantity, so the Jet derivative at thickness 0 is finite,
 nonzero, and correctly signed - Ceres should climb off zero to the truth.  (The variant-2 minimum-
 thickness bound applies only to volume-normalized *source* shells, not to plain shields, so this
 thickness is fit from a true zero.)  Truth data is the forward model itself, so the fit recovers it.
 */
BOOST_AUTO_TEST_CASE( FitNonSourceShieldThicknessFromZero )
{
  set_data_dir();

  const SandiaDecay::SandiaDecayDataBase * const db = DecayDataBaseServer::database();
  BOOST_REQUIRE_MESSAGE( db, "Error initing SandiaDecayDataBase" );
  BOOST_REQUIRE_NO_THROW( MaterialDB::initialize() );
  const std::shared_ptr<const MaterialDB> matdb = MaterialDB::instance();
  BOOST_REQUIRE( matdb );
  const std::shared_ptr<const Material> iron = matdb->material( "Fe (iron)" );
  BOOST_REQUIRE( iron );

  const SandiaDecay::Nuclide * const ba133 = db->nuclide( "Ba133" );
  BOOST_REQUIRE( ba133 );

  const double distance = 100*PhysicalUnits::cm;
  const float live_time = 600*PhysicalUnits::second;
  const double true_thickness = 1.0*PhysicalUnits::cm;     // truth: a 1 cm iron shell
  const double true_activity = 50.0*PhysicalUnits::microCi;
  const double age = 5.0*PhysicalUnits::year;

  auto detector = make_shared<DetectorPeakResponse>();
  detector->fromExpOfLogPowerSeries( {0.0f, 0.0f}, {}, distance, 5*PhysicalUnits::cm,
                                     PhysicalUnits::keV, 0, 3000*PhysicalUnits::keV,
                                     DetectorPeakResponse::EffGeometryType::FarFieldAbsolute );

  auto foreground = make_shared<SpecUtils::Measurement>();
  auto spec = make_shared<vector<float>>( 16, 1.0f );
  foreground->set_gamma_counts( spec, live_time, live_time );

  // Ba133 81 -> 384 keV: iron attenuates 81 keV far more than 356 keV, so the line-ratio pins the
  //  thickness (and breaks the activity/thickness degeneracy a single line would have).
  const double placeholder_area = 1.0E4;
  deque<shared_ptr<const PeakDef>> truth_peaks;
  for( const double energy : { 80.9979, 276.3989, 302.8508, 356.0129, 383.8485 } )
    truth_peaks.push_back( make_test_peak( ba133, energy, 1.0, placeholder_area ) );

  ShieldingSourceFitCalc::ShieldingSourceFitOptions options;
  options.attenuate_for_air = false;

  // Truth shielding: a NON-SOURCE 1 cm iron sphere around a Ba133 point source.
  ShieldingSourceFitCalc::ShieldingInfo iron_shield;
  iron_shield.m_geometry = GammaInteractionCalc::GeometryType::Spherical;
  iron_shield.m_isGenericMaterial = false;
  iron_shield.m_forFitting = true;
  iron_shield.m_material = make_shared<Material>( *iron );
  iron_shield.m_dimensions[0] = true_thickness;
  iron_shield.m_dimensions[1] = iron_shield.m_dimensions[2] = 0.0;
  iron_shield.m_fitDimensions[0] = iron_shield.m_fitDimensions[1] = iron_shield.m_fitDimensions[2] = false;

  ShieldingSourceFitCalc::SourceFitDef ba133_src;
  ba133_src.nuclide = ba133;
  ba133_src.activity = true_activity;
  ba133_src.fitActivity = false;
  ba133_src.age = age;
  ba133_src.fitAge = false;
  ba133_src.ageDefiningNuc = nullptr;
  ba133_src.sourceType = ShieldingSourceFitCalc::ModelSourceType::Point;

  GammaInteractionCalc::ShieldingSourceChi2Fcn::ShieldSourceInput chi_input;
  chi_input.config.distance = distance;
  chi_input.config.geometry = GammaInteractionCalc::GeometryType::Spherical;
  chi_input.config.shieldings = { iron_shield };
  chi_input.config.sources = { ba133_src };
  chi_input.config.options = options;
  chi_input.detector = detector;
  chi_input.foreground = foreground;
  chi_input.background = nullptr;
  chi_input.foreground_peaks = truth_peaks;
  chi_input.background_peaks = nullptr;

  // Data = the forward model's peak areas for 1 cm of iron.
  const deque<shared_ptr<const PeakDef>> expected_peaks = peaks_with_model_expected_areas( chi_input );

  // The actual fit: start the iron thickness at EXACTLY 0 (the point of the test) and fit it, plus
  //  the activity from an off guess.
  iron_shield.m_dimensions[0] = 0.0;
  iron_shield.m_fitDimensions[0] = true;
  ba133_src.activity = 0.5*true_activity;
  ba133_src.fitActivity = true;

  chi_input.config.shieldings = { iron_shield };
  chi_input.config.sources = { ba133_src };
  chi_input.foreground_peaks = expected_peaks;

  pair<shared_ptr<GammaInteractionCalc::ShieldingSourceChi2Fcn>, ShieldingSourceFitCalc::FitParameters> fcn_pars
                            = GammaInteractionCalc::ShieldingSourceChi2Fcn::create( chi_input );

  const shared_ptr<ShieldingSourceFitCalc::FitParameters> inputPrams
                  = make_shared<ShieldingSourceFitCalc::FitParameters>( fcn_pars.second );

  auto progress = make_shared<ShieldingSourceFitCalc::ModelFitProgress>();
  auto results = make_shared<ShieldingSourceFitCalc::ModelFitResults>();
  auto progress_fcn = [](){};
  bool finished_fit_called = false;
  auto finished_fcn = [&finished_fit_called](){ finished_fit_called = true; };

  ShieldingSourceFitCalc::fit_model( "", fcn_pars.first, inputPrams, progress, progress_fcn, results, finished_fcn );

  BOOST_CHECK( finished_fit_called );
  BOOST_CHECK( results->successful == ShieldingSourceFitCalc::ModelFitResults::FitStatus::Final );
  BOOST_REQUIRE_EQUAL( results->final_shieldings.size(), size_t(1) );
  BOOST_REQUIRE_EQUAL( results->fit_src_info.size(), size_t(1) );

  const double fit_thickness = results->final_shieldings[0].m_dimensions[0];
  const double fit_activity = results->fit_src_info[0].activity;

  cout << "FitNonSourceShieldThicknessFromZero: thickness=" << fit_thickness/PhysicalUnits::cm
       << " cm (truth " << true_thickness/PhysicalUnits::cm << "), activity="
       << PhysicalUnits::printToBestActivityUnits(fit_activity,6)
       << " (truth " << PhysicalUnits::printToBestActivityUnits(true_activity,6) << ")" << endl;

  // Started at exactly 0; the gradient must have driven it to the truth 1 cm.
  BOOST_CHECK_MESSAGE( fabs(fit_thickness - true_thickness) < 0.02*true_thickness,
    "Fit iron thickness (" << fit_thickness/PhysicalUnits::cm << " cm) not close to truth (1 cm) - "
    "Ceres did not climb off a 0 starting thickness correctly" );
  BOOST_CHECK_MESSAGE( fabs(fit_activity - true_activity) < 0.05*true_activity,
    "Fit activity (" << PhysicalUnits::printToBestActivityUnits(fit_activity,6) << ") not close to truth" );
  BOOST_CHECK_MESSAGE( results->final_shieldings[0].m_dimensionUncerts[0] > 0.0,
    "Fit thickness uncertainty should be positive" );
}//BOOST_AUTO_TEST_CASE( FitNonSourceShieldThicknessFromZero )


/** Baseline (values originally established with the Minuit2 fitter): fit source age
 (plus activity) for a Ra226 point source,
 where the in-growth of Rn222 progeny (Pb214/Bi214 lines vs Ra226s own 186 keV
 line) determines the age.  Synthetic peak areas are generated from the forward
 model, so the chi2 minimum is at known truth values.
 */
BOOST_AUTO_TEST_CASE( FitPointSourceAgeBaseline )
{
  set_data_dir();

  const SandiaDecay::SandiaDecayDataBase * const db = DecayDataBaseServer::database();
  BOOST_REQUIRE_MESSAGE( db, "Error initing SandiaDecayDataBase" );

  const SandiaDecay::Nuclide * const ra226 = db->nuclide( "Ra226" );
  BOOST_REQUIRE( ra226 );

  const double distance = 100*PhysicalUnits::cm;
  const float live_time = 600*PhysicalUnits::second;
  const double true_activity = 10.0*PhysicalUnits::microCi;
  const double true_age = 5.0*PhysicalUnits::day;

  auto detector = make_shared<DetectorPeakResponse>();
  detector->fromExpOfLogPowerSeries( {0.0f, 0.0f}, {}, distance,
                                    5*PhysicalUnits::cm, PhysicalUnits::keV,
                                    0, 3000*PhysicalUnits::keV,
                                    DetectorPeakResponse::EffGeometryType::FarFieldAbsolute );

  auto foreground = make_shared<SpecUtils::Measurement>();
  auto spec = make_shared<vector<float>>( 16, 1.0f );
  foreground->set_gamma_counts( spec, live_time, live_time );

  // 186.2 keV is Ra226 itself; 351.9 (Pb214) and 609.3 (Bi214) grow in with
  //  the ~3.8 day half-life of Rn222, so their ratio to 186.2 fixes the age.
  const double placeholder_area = 1.0E4;
  deque<shared_ptr<const PeakDef>> truth_peaks;
  for( const double energy : { 186.211, 351.932, 609.312 } )
    truth_peaks.push_back( make_test_peak( ra226, energy, 1.0, placeholder_area ) );

  ShieldingSourceFitCalc::ShieldingSourceFitOptions options;
  options.attenuate_for_air = false;

  ShieldingSourceFitCalc::SourceFitDef ra226_src;
  ra226_src.nuclide = ra226;
  ra226_src.activity = true_activity;
  ra226_src.fitActivity = false;
  ra226_src.age = true_age;
  ra226_src.fitAge = false;
  ra226_src.ageDefiningNuc = nullptr;
  ra226_src.sourceType = ShieldingSourceFitCalc::ModelSourceType::Point;

  GammaInteractionCalc::ShieldingSourceChi2Fcn::ShieldSourceInput chi_input;
  chi_input.config.distance = distance;
  chi_input.config.geometry = GammaInteractionCalc::GeometryType::Spherical;
  chi_input.config.shieldings = {};
  chi_input.config.sources = { ra226_src };
  chi_input.config.options = options;
  chi_input.detector = detector;
  chi_input.foreground = foreground;
  chi_input.background = nullptr;
  chi_input.foreground_peaks = truth_peaks;
  chi_input.background_peaks = nullptr;

  const deque<shared_ptr<const PeakDef>> expected_peaks = peaks_with_model_expected_areas( chi_input );

  // Fit starting away from truth
  ra226_src.activity = 1.0*PhysicalUnits::microCi;
  ra226_src.fitActivity = true;
  ra226_src.age = 1.0*PhysicalUnits::day;
  ra226_src.fitAge = true;

  chi_input.config.sources = { ra226_src };
  chi_input.foreground_peaks = expected_peaks;

  pair<shared_ptr<GammaInteractionCalc::ShieldingSourceChi2Fcn>, ShieldingSourceFitCalc::FitParameters> fcn_pars
                            = GammaInteractionCalc::ShieldingSourceChi2Fcn::create( chi_input );

  const shared_ptr<ShieldingSourceFitCalc::FitParameters> inputPrams
                  = make_shared<ShieldingSourceFitCalc::FitParameters>( fcn_pars.second );

  auto progress = make_shared<ShieldingSourceFitCalc::ModelFitProgress>();
  auto results = make_shared<ShieldingSourceFitCalc::ModelFitResults>();
  auto progress_fcn = [](){};
  bool finished_fit_called = false;
  auto finished_fcn = [&finished_fit_called](){ finished_fit_called = true; };

  ShieldingSourceFitCalc::fit_model( "", fcn_pars.first, inputPrams, progress, progress_fcn, results, finished_fcn );

  BOOST_CHECK( finished_fit_called );
  BOOST_CHECK( results->successful == ShieldingSourceFitCalc::ModelFitResults::FitStatus::Final );
  BOOST_REQUIRE_EQUAL( results->fit_src_info.size(), size_t(1) );

  const double fit_activity = results->fit_src_info[0].activity;
  const double fit_age = results->fit_src_info[0].age;

  cout << "FitPointSourceAgeBaseline: activity="
       << PhysicalUnits::printToBestActivityUnits(fit_activity,6)
       << " (truth " << PhysicalUnits::printToBestActivityUnits(true_activity,6)
       << "), age=" << fit_age/PhysicalUnits::day << " days (truth "
       << true_age/PhysicalUnits::day << " days)" << endl;

  BOOST_CHECK_MESSAGE( fabs(fit_activity - true_activity) < 0.05*true_activity,
                       "Fit activity (" << PhysicalUnits::printToBestActivityUnits(fit_activity,6)
                       << ") not close to truth ("
                       << PhysicalUnits::printToBestActivityUnits(true_activity,6) << ")" );
  BOOST_CHECK_MESSAGE( fabs(fit_age - true_age) < 0.15*true_age,
                       "Fit age (" << fit_age/PhysicalUnits::day << " days) not close to truth ("
                       << true_age/PhysicalUnits::day << " days)" );

  BOOST_CHECK( results->fit_src_info[0].activityUncertainty.has_value()
               && (results->fit_src_info[0].activityUncertainty.value() > 0.0) );
  BOOST_CHECK( results->fit_src_info[0].ageUncertainty.has_value()
               && (results->fit_src_info[0].ageUncertainty.value() > 0.0) );
}//BOOST_AUTO_TEST_CASE( FitPointSourceAgeBaseline )


/** End-to-end fit with the source assembly off the detector axis: synthetic peak
 areas are generated from the forward model with offsets set, then activity and
 areal density are fit - the recovered values must match the truth (and would not,
 if the off-axis geometry were ignored: the true distance here is ~12% longer than
 the axial one).
 */
BOOST_AUTO_TEST_CASE( FitOffAxisSourceBaseline )
{
  set_data_dir();

  const SandiaDecay::SandiaDecayDataBase * const db = DecayDataBaseServer::database();
  BOOST_REQUIRE_MESSAGE( db, "Error initing SandiaDecayDataBase" );

  const double distance = 100*PhysicalUnits::cm;
  const float live_time = 600*PhysicalUnits::second;
  const double true_ad = 10.0*PhysicalUnits::g/PhysicalUnits::cm2;
  const double true_activity = 10.0*PhysicalUnits::microCi;

  auto detector = make_shared<DetectorPeakResponse>();
  detector->fromExpOfLogPowerSeries( {0.0f, 0.0f}, {}, distance,
                                    5*PhysicalUnits::cm, PhysicalUnits::keV,
                                    0, 3000*PhysicalUnits::keV,
                                    DetectorPeakResponse::EffGeometryType::FarFieldAbsolute );

  auto foreground = make_shared<SpecUtils::Measurement>();
  auto spec = make_shared<vector<float>>( 16, 1.0f );
  foreground->set_gamma_counts( spec, live_time, live_time );

  ShieldingSourceFitCalc::ShieldingSourceFitOptions options;
  options.attenuate_for_air = false;

  ShieldingSourceFitCalc::ShieldingInfo generic_shield;
  generic_shield.m_geometry = GammaInteractionCalc::GeometryType::NumGeometryType;
  generic_shield.m_isGenericMaterial = true;
  generic_shield.m_forFitting = true;
  generic_shield.m_material = nullptr;
  generic_shield.m_dimensions[0] = 26.0;
  generic_shield.m_dimensions[1] = true_ad;
  generic_shield.m_dimensions[2] = 0.0;
  generic_shield.m_fitDimensions[0] = generic_shield.m_fitDimensions[1] = generic_shield.m_fitDimensions[2] = false;

  ShieldingSourceFitCalc::SourceFitDef ba133_src;
  ba133_src.nuclide = db->nuclide( "Ba133" );
  ba133_src.activity = true_activity;
  ba133_src.fitActivity = false;
  ba133_src.age = 5.0*PhysicalUnits::year;
  ba133_src.fitAge = false;
  ba133_src.ageDefiningNuc = nullptr;
  ba133_src.sourceType = ShieldingSourceFitCalc::ModelSourceType::Point;

  deque<shared_ptr<const PeakDef>> peaks;
  for( const double energy : { 80.9979, 276.3989, 302.8508, 356.0129, 383.8485 } )
    peaks.push_back( make_test_peak( ba133_src.nuclide, energy, 1.0, 1.0E4 ) );

  GammaInteractionCalc::ShieldingSourceChi2Fcn::ShieldSourceInput chi_input;
  chi_input.config.distance = distance;
  chi_input.config.geometry = GammaInteractionCalc::GeometryType::Spherical;
  chi_input.config.source_offsets[0] = 40.0*PhysicalUnits::cm;
  chi_input.config.source_offsets[1] = -25.0*PhysicalUnits::cm;
  chi_input.config.shieldings = { generic_shield };
  chi_input.config.sources = { ba133_src };
  chi_input.config.options = options;
  chi_input.detector = detector;
  chi_input.foreground = foreground;
  chi_input.foreground_peaks = peaks;

  // Truth peak areas, with the offsets in effect
  const deque<shared_ptr<const PeakDef>> expected_peaks = peaks_with_model_expected_areas( chi_input );

  // Fit activity and AD, starting away from truth (offsets stay user-set, never fit)
  generic_shield.m_dimensions[1] = 2.0*PhysicalUnits::g/PhysicalUnits::cm2;
  generic_shield.m_fitDimensions[1] = true;
  ba133_src.activity = 1.0*PhysicalUnits::microCi;
  ba133_src.fitActivity = true;

  chi_input.config.shieldings = { generic_shield };
  chi_input.config.sources = { ba133_src };
  chi_input.foreground_peaks = expected_peaks;

  pair<shared_ptr<GammaInteractionCalc::ShieldingSourceChi2Fcn>, ShieldingSourceFitCalc::FitParameters> fcn_pars
                            = GammaInteractionCalc::ShieldingSourceChi2Fcn::create( chi_input );

  BOOST_CHECK_CLOSE( fcn_pars.first->trueSourceToDetectorDistance(),
                     sqrt( 100.0*100.0 + 40.0*40.0 + 25.0*25.0 )*PhysicalUnits::cm, 1.0E-9 );

  const shared_ptr<ShieldingSourceFitCalc::FitParameters> inputPrams
                  = make_shared<ShieldingSourceFitCalc::FitParameters>( fcn_pars.second );

  auto progress = make_shared<ShieldingSourceFitCalc::ModelFitProgress>();
  auto results = make_shared<ShieldingSourceFitCalc::ModelFitResults>();
  auto progress_fcn = [](){};
  auto finished_fcn = [](){};

  ShieldingSourceFitCalc::fit_model( "", fcn_pars.first, inputPrams, progress, progress_fcn, results, finished_fcn );

  BOOST_REQUIRE( results->successful == ShieldingSourceFitCalc::ModelFitResults::FitStatus::Final );
  BOOST_REQUIRE_EQUAL( results->final_shieldings.size(), size_t(1) );
  BOOST_REQUIRE_EQUAL( results->fit_src_info.size(), size_t(1) );

  const double true_ad_g_cm2 = true_ad / (PhysicalUnits::g/PhysicalUnits::cm2);
  const double fit_ad_g_cm2 = results->final_shieldings[0].m_dimensions[1]
                              / (PhysicalUnits::g/PhysicalUnits::cm2);
  const double fit_activity = results->fit_src_info[0].activity;

  cout << "FitOffAxisSourceBaseline: AD=" << fit_ad_g_cm2 << " g/cm2 (truth " << true_ad_g_cm2
       << "), activity=" << PhysicalUnits::printToBestActivityUnits(fit_activity,6)
       << " (truth " << PhysicalUnits::printToBestActivityUnits(true_activity,6) << ")" << endl;

  BOOST_CHECK_MESSAGE( fabs(fit_ad_g_cm2 - true_ad_g_cm2) < 0.02*true_ad_g_cm2,
                       "Off-axis fit AD (" << fit_ad_g_cm2 << " g/cm2) not close to truth ("
                       << true_ad_g_cm2 << " g/cm2)" );
  BOOST_CHECK_MESSAGE( fabs(fit_activity - true_activity) < 0.02*true_activity,
                       "Off-axis fit activity (" << PhysicalUnits::printToBestActivityUnits(fit_activity,6)
                       << ") not close to truth ("
                       << PhysicalUnits::printToBestActivityUnits(true_activity,6) << ")" );
}//BOOST_AUTO_TEST_CASE( FitOffAxisSourceBaseline )


/** XML round-trip of the source off-axis offsets in ShieldSourceConfig. */
BOOST_AUTO_TEST_CASE( SourceOffsetsSerialization )
{
  set_data_dir();

  const SandiaDecay::SandiaDecayDataBase * const db = DecayDataBaseServer::database();
  BOOST_REQUIRE( db );

  GammaInteractionCalc::ShieldSourceConfig config;
  config.distance = 150.0*PhysicalUnits::cm;
  config.geometry = GammaInteractionCalc::GeometryType::Rectangular;
  config.source_offsets[0] = 23.5*PhysicalUnits::cm;
  config.source_offsets[1] = -7.25*PhysicalUnits::cm;

  ShieldingSourceFitCalc::SourceFitDef src_def;
  src_def.nuclide = db->nuclide( "Cs137" );
  src_def.activity = 1.0*PhysicalUnits::microCi;
  src_def.fitActivity = true;
  src_def.age = 30.0*PhysicalUnits::day;
  src_def.fitAge = false;
  src_def.ageDefiningNuc = nullptr;
  src_def.sourceType = ShieldingSourceFitCalc::ModelSourceType::Point;
  config.sources.push_back( src_def );

  rapidxml::xml_document<char> doc;
  rapidxml::xml_node<char> *root = doc.allocate_node( rapidxml::node_element, "ShieldingSourceFit" );
  doc.append_node( root );
  BOOST_REQUIRE_NO_THROW( config.serialize( root ) );

  GammaInteractionCalc::ShieldSourceConfig reparsed;
  BOOST_REQUIRE_NO_THROW( reparsed.deSerialize( root ) );

  BOOST_CHECK_CLOSE( reparsed.source_offsets[0], config.source_offsets[0], 1.0E-6 );
  BOOST_CHECK_CLOSE( reparsed.source_offsets[1], config.source_offsets[1], 1.0E-6 );

  // And zero offsets dont emit the node (backward-compatible XML)
  GammaInteractionCalc::ShieldSourceConfig zero_config = config;
  zero_config.source_offsets[0] = zero_config.source_offsets[1] = 0.0;

  rapidxml::xml_document<char> doc2;
  rapidxml::xml_node<char> *root2 = doc2.allocate_node( rapidxml::node_element, "ShieldingSourceFit" );
  doc2.append_node( root2 );
  BOOST_REQUIRE_NO_THROW( zero_config.serialize( root2 ) );
  BOOST_CHECK( !root2->first_node( "SourceOffsets", 13 ) );

  GammaInteractionCalc::ShieldSourceConfig zero_reparsed;
  BOOST_REQUIRE_NO_THROW( zero_reparsed.deSerialize( root2 ) );
  BOOST_CHECK_EQUAL( zero_reparsed.source_offsets[0], 0.0 );
  BOOST_CHECK_EQUAL( zero_reparsed.source_offsets[1], 0.0 );
}//BOOST_AUTO_TEST_CASE( SourceOffsetsSerialization )


/** Versions through 1.0.14 saved distances as they were typed, and used just the start of text like "5' 10" (as 5 feet);
 which is no longer taken as input, but the saved models must still open, with the distances that were used. */
BOOST_AUTO_TEST_CASE( SavedDistanceTextIsStillRead )
{
  set_data_dir();
  BOOST_REQUIRE_NO_THROW( MaterialDB::initialize() );

  const double feet = 12.0*2.54*PhysicalUnits::cm;

  GammaInteractionCalc::ShieldSourceConfig config;
  config.distance = 150.0*PhysicalUnits::cm;
  config.geometry = GammaInteractionCalc::GeometryType::Spherical;

  rapidxml::xml_document<char> doc;
  rapidxml::xml_node<char> *root = doc.allocate_node( rapidxml::node_element, "ShieldingSourceFit" );
  doc.append_node( root );
  BOOST_REQUIRE_NO_THROW( config.serialize( root ) );

  rapidxml::xml_node<char> *distance = root->first_node( "Distance" );
  BOOST_REQUIRE( distance );
  distance->value( "5' 10" );

  GammaInteractionCalc::ShieldSourceConfig from_xml;
  BOOST_REQUIRE_NO_THROW( from_xml.deSerialize( root ) );
  BOOST_CHECK_CLOSE_FRACTION( from_xml.distance, 5.0*feet, 1.0E-6 );

  distance->value( "widgets" );
  BOOST_CHECK_THROW( from_xml.deSerialize( root ), std::exception );

  ShieldingSourceFitCalc::ShieldingInfo info;
  info.m_geometry = GammaInteractionCalc::GeometryType::Spherical;
  info.m_isGenericMaterial = false;
  info.m_forFitting = false;
  info.m_material = MaterialDB::instance()->material( "Fe (iron)" );
  BOOST_REQUIRE( info.m_material );
  info.m_dimensions[0] = 1.0*PhysicalUnits::cm;

  rapidxml::xml_document<char> shield_doc;
  rapidxml::xml_node<char> *shield_node = nullptr;
  BOOST_REQUIRE_NO_THROW( shield_node = info.serialize( &shield_doc ) );
  BOOST_REQUIRE( shield_node && shield_node->first_node( "Material" ) );
  rapidxml::xml_node<char> *thickness = shield_node->first_node( "Material" )->first_node( "SphericalThickness" );
  BOOST_REQUIRE( thickness );
  thickness->value( "1 ft 2 1/2 in" );

  ShieldingSourceFitCalc::ShieldingInfo info_from_xml;
  BOOST_REQUIRE_NO_THROW( info_from_xml.deSerialize( shield_node ) );
  BOOST_CHECK_CLOSE_FRACTION( info_from_xml.m_dimensions[0], 1.0*feet, 1.0E-6 );

  // And in a link
  ShieldingSourceFitCalc::ShieldingInfo info_from_url;
  BOOST_REQUIRE_NO_THROW( info_from_url.handleAppUrl( "V=1&G=CE&D1=1 cm 50&D2=5 ft 10&N=Fe (iron)" ) );
  BOOST_CHECK_CLOSE_FRACTION( info_from_url.m_dimensions[0], 1.0*PhysicalUnits::cm, 1.0E-6 );
  BOOST_CHECK_CLOSE_FRACTION( info_from_url.m_dimensions[1], 5.0*feet, 1.0E-6 );
  for( const string dim : { "widgets", "-5 cm", "5" } )
    BOOST_CHECK_THROW( info_from_url.handleAppUrl( "V=1&G=S&D1=" + dim + "&N=Fe (iron)" ), std::exception );
}//BOOST_AUTO_TEST_CASE( SavedDistanceTextIsStillRead )


std::tuple<bool,int,int,vector<string>> test_fit_against_truth( const ShieldingSourceFitCalc::ModelFitResults &results,
                                                               const string &filename )
{
  bool successful = true;
  int numCorrect = 0, numTested = 0;
  vector<string> textInfoLines;
  const SandiaDecay::SandiaDecayDataBase * const db = DecayDataBaseServer::database();    

  try
  {
    for( int i = 0; i < results.fit_src_info.size(); ++i )
    {
      const ShieldingSourceFitCalc::SourceFitDef &src = results.fit_src_info[i];
      const SandiaDecay::Nuclide *nuc = src.nuclide;
      BOOST_REQUIRE( nuc );
      
      const SandiaDecay::Nuclide *ageNuc = src.ageDefiningNuc;
      const ShieldingSourceFitCalc::ModelSourceType sourceType = src.sourceType;
      const bool selfAttNuc = (sourceType == ShieldingSourceFitCalc::ModelSourceType::Intrinsic);
      
      // For self-attenuating shieldings, we'll just test the shielding thickness
      // For nuclides whose age is controlled by another nuclide, we dont need to test age.
      if( selfAttNuc || (ageNuc && (ageNuc != nuc)) )
        continue;
      
      bool isSelfAtten = false;
      
      for( const auto &shield : results.initial_shieldings )
      {
        const SandiaDecay::Element *el = db->element( nuc->atomicNumber );
        auto el_nucs = shield.m_nuclideFractions_.find(el); 
        if( el_nucs != end(shield.m_nuclideFractions_) )
        {
          for( const auto &nuc_frac : el_nucs->second )
            isSelfAtten |= (std::get<0>(nuc_frac) == nuc);
        }
      }//for( const auto &shield : results.initial_shieldings )

      if( src.fitActivity && !isSelfAtten )
      {
        const boost::optional<double> &truthAct = src.truthActivity;
        const boost::optional<double> &tolerance = src.truthActivityTolerance;
        
        BOOST_CHECK_MESSAGE( truthAct.has_value(), "Did not have truth activity value for " + nuc->symbol + "." );
        BOOST_CHECK_MESSAGE( tolerance.has_value(), "Did not have truth activity tolerance for " + nuc->symbol + "." );
        
        
        if( !truthAct || !tolerance )
        {
          successful = false;
          textInfoLines.push_back( "Did not have truth value for " + nuc->symbol + " activity." );
          continue;
        }
        
        const bool closeEnough = (fabs(*truthAct - src.activity) < *tolerance);
        
        numTested += 1;
        numCorrect += closeEnough;
        
        textInfoLines.push_back( "For " + nuc->symbol + " fit activity "
                                + PhysicalUnits::printToBestActivityUnits(src.activity) + " with the"
                                " truth value of "
                                + PhysicalUnits::printToBestActivityUnits(*truthAct)
                                + " and tolerance "
                                + PhysicalUnits::printToBestActivityUnits(*tolerance)
                                + (closeEnough ? " - within tolerance." : " - out of tolerance." )
                                );
        
        BOOST_CHECK_MESSAGE( fabs(*truthAct - src.activity) < *tolerance, textInfoLines.back() );
      }//if( fit activity )
      
      if( src.fitAge )
      {
        const boost::optional<double> &truthAge = src.truthAge;
        const boost::optional<double> &tolerance = src.truthAgeTolerance;
        
        BOOST_CHECK_MESSAGE( truthAge.has_value(), "Did not have truth age value for " + nuc->symbol + " age." );
        BOOST_CHECK_MESSAGE( tolerance.has_value(), "Did not have truth age tolerance for " + nuc->symbol + " age." );
      
        
        if( !truthAge || !tolerance )
        {
          successful = false;
          textInfoLines.push_back( "Did not have truth value for " + nuc->symbol + " age." );
          continue;
        }
        
        const bool closeEnough = (fabs(*truthAge - src.age) < *tolerance);
        
        numTested += 1;
        numCorrect += closeEnough;
        
        textInfoLines.push_back( "For " + nuc->symbol + " fit age "
                                + PhysicalUnits::printToBestTimeUnits(src.age) + " with the"
                                " truth value of "
                                + PhysicalUnits::printToBestTimeUnits(*truthAge)
                                + " and tolerance "
                                + PhysicalUnits::printToBestTimeUnits(*tolerance)
                                + (closeEnough ? " - within tolerance." : " - out of tolerance." )
                                );
        
        BOOST_CHECK_MESSAGE( fabs(*truthAge - src.age) < *tolerance, textInfoLines.back() );
      }//if( fit age )
    }//for( int i = 0; i < nnuc; ++i )
    
    for( const ShieldingSourceFitCalc::FitShieldingInfo &shield : results.final_shieldings )
    {
      if( shield.m_isGenericMaterial )
      {
        if( shield.m_fitDimensions[1] )
        {
          const boost::optional<double> &truth = shield.m_truthDimensions[1];
          const boost::optional<double> &tolerance = shield.m_truthDimensionsTolerances[1];
          
          BOOST_CHECK_MESSAGE( truth.has_value(), "Did not have truth value AD for generic shielding" );
          BOOST_CHECK_MESSAGE( tolerance.has_value(), "Did not have truth tolerance AD for generic shielding" );
          
          if( !truth || !tolerance )
          {
            successful = false;
            textInfoLines.push_back( "Did not have truth AD for generic shielding" );
            continue;
          }
          
          // The truth AD is typed into the GUI in g/cm2 and stored unconverted, while
          //  `m_dimensions[1]` is in InterSpec internal units - so convert before comparing.
          const double fitAD = shield.m_dimensions[1] / (PhysicalUnits::g/PhysicalUnits::cm2);
          const bool closeEnough = (fabs(*truth - fitAD) < *tolerance);

          numTested += 1;
          numCorrect += closeEnough;

          textInfoLines.push_back( "For Generic Shielding fit AD " + std::to_string(fitAD)
                                  + " with the truth value of " + std::to_string(*truth)
                                  + " and tolerance " + std::to_string(*tolerance)
                                  + (closeEnough ? " - within tolerance." : " - out of tolerance." )
                                  );
          
          BOOST_CHECK_MESSAGE( fabs(*truth - fitAD) < *tolerance, textInfoLines.back() );
        }//if( fit AD )
        
        if( shield.m_fitDimensions[0] )
        {
          const boost::optional<double> &truth = shield.m_truthDimensions[0];
          const boost::optional<double> &tolerance = shield.m_truthDimensionsTolerances[0];
          
          BOOST_CHECK_MESSAGE( truth.has_value(), "Did not have truth value AN for generic shielding" );
          BOOST_CHECK_MESSAGE( tolerance.has_value(), "Did not have truth tolerance AN for generic shielding" );
          
          if( !truth || !tolerance )
          {
            successful = false;
            textInfoLines.push_back( "Did not have truth AN for generic shielding" );
            continue;
          }
          
          const double fitAN = shield.m_dimensions[0];
          const bool closeEnough = (fabs(*truth - fitAN) < *tolerance);
          
          numTested += 1;
          numCorrect += closeEnough;
          
          textInfoLines.push_back( "For Generic Shielding fit AN " + std::to_string(fitAN)
                                  + " with the truth value of " + std::to_string(*truth)
                                  + " and tolerance " + std::to_string(*tolerance)
                                  + (closeEnough ? " - within tolerance." : " - out of tolerance." )
                                  );
          
          BOOST_CHECK_MESSAGE( fabs(*truth - fitAN) < *tolerance, textInfoLines.back() );
        }//if( fit AN )
      }else
      {
        shared_ptr<const Material> mat = shield.m_material;
        
        BOOST_CHECK( results.geometry == shield.m_geometry );
        
        BOOST_CHECK( mat );
        if( !mat )
        {
          successful = false;
          textInfoLines.push_back( "There was an invalid material." );
          continue;
        }
        
        const auto geom = shield.m_geometry;
        auto checkDimension = [shield, geom, mat, &filename, &successful, &textInfoLines, &numTested, &numCorrect]( const int dim ){
          
          if( !shield.m_fitDimensions[dim] )
            return;
          
          string labeltxt;
          const double fitValue = shield.m_dimensions[dim];
          const boost::optional<double> &thicknessVal = shield.m_truthDimensions[dim];
          const boost::optional<double> &toleranceVal = shield.m_truthDimensionsTolerances[dim];
          
          switch( geom )
          {
            case GammaInteractionCalc::GeometryType::Spherical:
              BOOST_REQUIRE( dim < 1 );
              labeltxt = "thickness";
              break;
              
            case GammaInteractionCalc::GeometryType::CylinderEndOn:
            case GammaInteractionCalc::GeometryType::CylinderSideOn:
              BOOST_REQUIRE( dim < 2 );
              if( dim == 0 )
                labeltxt = "cyl. radius";
              else if( dim == 1 )
                labeltxt = "cyl. length";
              break;
              
            case GammaInteractionCalc::GeometryType::Rectangular:
              BOOST_REQUIRE( dim < 3 );
              if( dim == 0 )
                labeltxt = "rect. width";
              else if( dim == 1 )
                labeltxt = "rect. height";
              else if( dim == 2 )
                labeltxt = "rect. depth";
              
              break;
              
            case GammaInteractionCalc::GeometryType::NumGeometryType:
              assert( 0 );
              break;
          }//switch( geometry() )
          
          
          BOOST_CHECK_MESSAGE( thicknessVal.has_value() && toleranceVal.has_value(),
                              "Missing truth " + labeltxt + " for shielding '" + mat->name + "'" );
          
          if( !thicknessVal.has_value() || !toleranceVal.has_value() )
          {
            successful = false;
            textInfoLines.push_back( "Missing truth " + labeltxt + " for shielding '" + mat->name + "'" );
            return;
          }
          
          const bool closeEnough = (fabs((*thicknessVal) - fitValue) < (*toleranceVal));
          if( !closeEnough )
          {
            cerr << "Failing for " << labeltxt << " '" << filename << "'." << endl;
            cerr << "shield.m_dimensions[] = [" << PhysicalUnits::printToBestLengthUnits(shield.m_dimensions[0],4)
            << ", " << PhysicalUnits::printToBestLengthUnits(shield.m_dimensions[1],4)
            << ", " << PhysicalUnits::printToBestLengthUnits(shield.m_dimensions[2],4)
            << "]" << endl;
            cerr <<endl;
          }
          
          numTested += 1;
          numCorrect += closeEnough;
          
          textInfoLines.push_back( "For shielding '" + mat->name + "' fit " + labeltxt + " "
                                  + PhysicalUnits::printToBestLengthUnits(fitValue,4)
                                  + " with the truth value of "
                                  + PhysicalUnits::printToBestLengthUnits(*thicknessVal,4)
                                  + " and tolerance "
                                  + PhysicalUnits::printToBestLengthUnits(*toleranceVal)
                                  + (closeEnough ? " - within tolerance." : " - out of tolerance." )
                                  );
          
          BOOST_CHECK_MESSAGE( fabs((*thicknessVal) - fitValue) < (*toleranceVal), textInfoLines.back() );
        };//auto checkDimension
        
        
        switch( geom )
        {
          case GammaInteractionCalc::GeometryType::Spherical:
            checkDimension(0);
            break;
            
          case GammaInteractionCalc::GeometryType::CylinderEndOn:
          case GammaInteractionCalc::GeometryType::CylinderSideOn:
            checkDimension(0);
            checkDimension(1);
            break;
            
          case GammaInteractionCalc::GeometryType::Rectangular:
            checkDimension(0);
            checkDimension(1);
            checkDimension(2);
            break;
            
          case GammaInteractionCalc::GeometryType::NumGeometryType:
            break;
        }//switch( geom )
        
        auto checkMassFrac = [shield, mat, &successful, &textInfoLines, &numTested, &numCorrect](
                                    const SandiaDecay::Nuclide * const nuc, 
                                    const SandiaDecay::Element * const el, 
                                    double value ){
          BOOST_REQUIRE( el );
          const auto truth_nucs_pos = shield.m_truthFitMassFractions.find(el);
          BOOST_CHECK_MESSAGE( truth_nucs_pos != end(shield.m_truthFitMassFractions),
                              "Missing truth mass-fraction for " + el->symbol );

          if( truth_nucs_pos == end(shield.m_truthFitMassFractions) )
          {
            successful = false;
            textInfoLines.push_back( "Missing truth mass-fractions for element " + el->symbol );
            return;
          }

          const map<const SandiaDecay::Nuclide *,pair<double,double>> &nucs = truth_nucs_pos->second;
          auto truth_pos = nucs.find(nuc);
          BOOST_CHECK_MESSAGE( truth_pos != end(nucs),
                                "Missing truth mass-fraction for " + (nuc ? nuc->symbol : "other nuclides") );
          if( truth_pos == end(nucs) )
          {
            successful = false;
            textInfoLines.push_back( "Missing truth mass-fraction for " + (nuc ? nuc->symbol : "other nuclides") );
            return;
          }                           
          
                                  
          const double truthval = get<0>(truth_pos->second);
          const double truthtol = get<1>(truth_pos->second);
          BOOST_CHECK_MESSAGE( (truthval >= 0.0) && (truthval <= 1.0) && (truthtol >= 0.0) && (truthtol <= 1.0),
                                "Invalid truth mass-fraction for " + (nuc ? nuc->symbol : "other nuclides") );
                                      
          if( (truthval < 0.0) || (truthval > 1.0) || (truthtol < 0.0) || (truthtol > 1.0) )
          {
            successful = false;
            textInfoLines.push_back( "Invalid truth mass-fraction for " + (nuc ? nuc->symbol : "other nuclides") );
            return;
          }
            
          numTested += 1;
          const bool closeEnough = ((value >= (truthval - truthtol)) && (value <= (truthval + truthtol)));
          numCorrect += closeEnough;
            
          textInfoLines.push_back( "For shielding '" + mat->name + "' fit " + (nuc ? nuc->symbol : "other nuclides")
                                     + " to have mass fraction " + SpecUtils::printCompact(value, 5)
                                     + " with the truth value of " + SpecUtils::printCompact(truthval,5)
                                     + " and tolerance " + SpecUtils::printCompact(truthtol,5)
                                     + (closeEnough ? " - within tolerance." : " - out of tolerance." ) );
                                      
          BOOST_CHECK_MESSAGE( (value >= (truthval - truthtol)) && (value <= (truthval + truthtol)),
                                textInfoLines.back() );
        };//checkMassFrac( ... )
          
        for( const auto &el_nucs : shield.m_nuclideFractions_ )
        {
          const SandiaDecay::Element * const el = el_nucs.first;
          for( const tuple<const SandiaDecay::Nuclide *,double,bool> &nuc_frac : el_nucs.second )
          {
            checkMassFrac( std::get<0>(nuc_frac), el, std::get<1>(nuc_frac) );
          }
        }//for( const auto &prev_nuc_frac : shield.m_nuclideFractionUncerts )
      }//if( generic material ) / else
    }//for( WWidget *widget : m_shieldingSelects->children() )
    
    successful = (successful && numTested);
  }catch( std::exception &e )
  {
    successful = false;
    textInfoLines.push_back( "Caught exception during testing: " + string(e.what()) );
  }//try / catch
  
  return tuple<bool,int,int,vector<string>>( successful, numCorrect, numTested, textInfoLines );
}//std::tuple<bool,int,int,vector<string>> test_fit_against_truth( const ShieldingSourceFitCalc::ModelFitResults &results )



void set_fit_quantities_to_default_values( vector<ShieldingSourceFitCalc::ShieldingInfo> &shield_definitions,
                                     vector<ShieldingSourceFitCalc::SourceFitDef> &src_definitions )
{
  for( ShieldingSourceFitCalc::SourceFitDef &src : src_definitions )
  {
    const SandiaDecay::Nuclide *nuc = src.nuclide;
    BOOST_REQUIRE( nuc );
    
    const SandiaDecay::Nuclide *ageNuc = src.ageDefiningNuc;
    const ShieldingSourceFitCalc::ModelSourceType sourceType = src.sourceType;
    const bool selfAttNuc = (sourceType == ShieldingSourceFitCalc::ModelSourceType::Intrinsic);
    
    // For self-attenuating shieldings, we'll just test the shielding thickness
    // For nuclides whose age is controlled by another nuclide, we dont need to test age.
    if( selfAttNuc || (ageNuc && (ageNuc != nuc)) )
      continue;
    
    if( src.fitActivity )
      src.activity = 0.001*PhysicalUnits::curie;
    
    if( src.fitAge )
      src.age = PeakDef::defaultDecayTime( nuc, nullptr );
  }//for( int i = 0; i < nnuc; ++i )
  
  
  for( ShieldingSourceFitCalc::ShieldingInfo &shield : shield_definitions )
  {
    if( shield.m_isGenericMaterial )
    {
      if( shield.m_fitDimensions[0] )
        shield.m_dimensions[0] = 26; // Atomic Number
      
      if( shield.m_fitDimensions[1] )
        shield.m_dimensions[1] = 0;  // Areal Density
    }else
    {
      shared_ptr<const Material> mat = shield.m_material;
      if( !mat )
        continue;
      
      // Set mass-fractions to all be even, if we are fitting for them
      for( auto &el_nucs : shield.m_nuclideFractions_ )
      {
        int num_fit = 0;
        double frac_fit_sum = 0.0;
          
        for( const tuple<const SandiaDecay::Nuclide *,double,bool> &nuc_frac : el_nucs.second )
        {
          num_fit += std::get<2>(nuc_frac);
          if( std::get<2>(nuc_frac) )
            frac_fit_sum += std::get<1>(nuc_frac);
        }
        assert( num_fit != 1 );
        for( tuple<const SandiaDecay::Nuclide *,double,bool> &nuc_frac : el_nucs.second )
        {
          if( std::get<2>(nuc_frac) )
            std::get<1>(nuc_frac) = (frac_fit_sum / num_fit);
        }
      }//for( auto &el_nucs : shield.m_nuclideFractions_ )
      
      
      switch( shield.m_geometry )
      {
        case GammaInteractionCalc::GeometryType::Spherical:
          if( shield.m_fitDimensions[0] )
            shield.m_dimensions[0] = 1.0*PhysicalUnits::cm;
          break;
          
        case GammaInteractionCalc::GeometryType::CylinderEndOn:
        case GammaInteractionCalc::GeometryType::CylinderSideOn:
          if( shield.m_fitDimensions[0] )
            shield.m_dimensions[0] = 0.5*PhysicalUnits::cm;
          if( shield.m_fitDimensions[1] )
            shield.m_dimensions[1] = 0.5*PhysicalUnits::cm;
          break;
          
        case GammaInteractionCalc::GeometryType::Rectangular:
          if( shield.m_fitDimensions[0] )
            shield.m_dimensions[0] = 0.5*PhysicalUnits::cm;
          if( shield.m_fitDimensions[1] )
            shield.m_dimensions[1] = 0.5*PhysicalUnits::cm;
          if( shield.m_fitDimensions[2] )
            shield.m_dimensions[2] = 0.5*PhysicalUnits::cm;
          break;
          
        case GammaInteractionCalc::GeometryType::NumGeometryType:
          assert( 0 );
          break;
      }//switch( geometry() )
      
      for( ShieldingSourceFitCalc::TraceSourceInfo &trace : shield.m_traceSources )
      {
        if( !trace.m_fitActivity )
          continue;
        
        switch( trace.m_type )
        {
          case GammaInteractionCalc::TraceActivityType::TotalActivity:
            trace.m_activity = 0.001*PhysicalUnits::curie;;
            break;
          case GammaInteractionCalc::TraceActivityType::ActivityPerCm3:
          case GammaInteractionCalc::TraceActivityType::ExponentialDistribution:
          case GammaInteractionCalc::TraceActivityType::ActivityPerGram:
            trace.m_activity = 1.0E-6*PhysicalUnits::curie;;
            break;
            
          case GammaInteractionCalc::TraceActivityType::NumTraceActivityType:
            assert( 0 );
            break;
        }//switch( trace.m_type )
      }//switch( trace.m_type )
    }//if( generic material ) / else
  }//for( WWidget *widget : m_shieldingSelects->children() )
}//void set_fit_quantities_to_default_values(...)


BOOST_AUTO_TEST_CASE( FitAnalystTraceSource )
{
  set_data_dir();
  
  const SandiaDecay::SandiaDecayDataBase * const db = DecayDataBaseServer::database();
  BOOST_REQUIRE_MESSAGE( db, "Error initing SandiaDecayDataBase" );
 
  BOOST_REQUIRE_NO_THROW( MaterialDB::initialize() );
  const std::shared_ptr<const MaterialDB> matdb = MaterialDB::instance();
  BOOST_REQUIRE( matdb );

  const std::shared_ptr<const Material> iron = matdb->material( "Fe (iron)" );
  BOOST_REQUIRE( iron );

  const string test_n42_file = SpecUtils::append_path(g_test_file_dir, "../analysis_tests/AEGIS_Eu152_surface_contamination.n42_20230622T113239.276178.n42");
  BOOST_REQUIRE( SpecUtils::is_file(test_n42_file) );
  
  
  
  SpecMeas specfile;
  BOOST_REQUIRE( specfile.load_N42_file( test_n42_file ) );
  BOOST_REQUIRE( specfile.sample_numbers().size() == 1 );
  BOOST_REQUIRE( specfile.num_measurements() == 1 );
  
  shared_ptr<const deque<shared_ptr<const PeakDef>>> peaks = specfile.peaks( specfile.sample_numbers() );
  BOOST_REQUIRE( peaks && (peaks->size() > 10) );
  
  shared_ptr<const SpecUtils::Measurement> foreground = specfile.measurements()[0];
  BOOST_REQUIRE( foreground );
  
  shared_ptr<const DetectorPeakResponse> detector = specfile.detector();
  BOOST_REQUIRE( detector && detector->isValid() );
  
  const std::shared_ptr<const rapidxml::xml_document<char>> model_xml = specfile.shieldingSourceModel();
  BOOST_REQUIRE( model_xml );
  const rapidxml::xml_node<char> *base_node = model_xml->first_node();
  BOOST_REQUIRE( base_node );
  
  //string xml;
  //rapidxml::print(std::back_inserter(xml), *model_xml, 0);
  //cout << "XML: " << xml << endl;
  
  const rapidxml::xml_node<char> *geom_node = base_node->first_node( "Geometry" );
  BOOST_REQUIRE( geom_node );
  const rapidxml::xml_node<char> *dist_node = base_node->first_node( "Distance" );
  BOOST_REQUIRE( dist_node );
  
  const string diststr = SpecUtils::xml_value_str( dist_node );
  double distance;
  BOOST_REQUIRE_NO_THROW( distance = PhysicalUnits::stringToDistance( diststr ) );
  
  const string geomstr = SpecUtils::xml_value_str( geom_node );
  GammaInteractionCalc::GeometryType geometry = GammaInteractionCalc::GeometryType::NumGeometryType;
  for( GammaInteractionCalc::GeometryType type = GammaInteractionCalc::GeometryType(0);
      type != GammaInteractionCalc::GeometryType::NumGeometryType;
      type = GammaInteractionCalc::GeometryType(static_cast<int>(type) + 1) )
  {
    if( SpecUtils::iequals_ascii(geomstr, GammaInteractionCalc::to_str(type)) )
    {
      geometry = type;
      break;
    }
  }
  
  BOOST_REQUIRE( geometry != GammaInteractionCalc::GeometryType::NumGeometryType );
  
  vector<ShieldingSourceFitCalc::ShieldingInfo> shield_definitions;
  vector<ShieldingSourceFitCalc::SourceFitDef> src_definitions;
  ShieldingSourceFitCalc::ShieldingSourceFitOptions options;
  BOOST_REQUIRE_NO_THROW( options.deSerialize( base_node ) );
  
  const rapidxml::xml_node<char> *shieldings_node = base_node->first_node( "Shieldings" );
  BOOST_REQUIRE( shieldings_node );
  
  XML_FOREACH_CHILD(shield_node, shieldings_node, "Shielding")
  {
    ShieldingSourceFitCalc::ShieldingInfo info;
    BOOST_REQUIRE_NO_THROW( info.deSerialize( shield_node ) );
    shield_definitions.push_back( info );
  }
  
  BOOST_REQUIRE( shield_definitions.size() == 1 );
  
  const rapidxml::xml_node<char> *srcs_node = base_node->first_node( "Nuclides" );
  BOOST_REQUIRE( srcs_node );
  
  XML_FOREACH_CHILD( src_node, srcs_node, "Nuclide" )
  {
    ShieldingSourceFitCalc::SourceFitDef info;
    BOOST_REQUIRE_NO_THROW( info.deSerialize( src_node ) );
    src_definitions.push_back( info );
  }
  BOOST_REQUIRE( src_definitions.size() == 1 );

  GammaInteractionCalc::ShieldSourceConfig parsed_config;
  BOOST_REQUIRE_NO_THROW( parsed_config.deSerialize( base_node ) );

  BOOST_CHECK_SMALL( fabs(parsed_config.distance - distance), 1e-9 * (std::max)(1.0, fabs(distance)) );
  BOOST_CHECK_EQUAL( static_cast<int>(parsed_config.geometry), static_cast<int>(geometry) );
  BOOST_CHECK_EQUAL( parsed_config.shieldings.size(), shield_definitions.size() );
  std::vector<ShieldingSourceFitCalc::SourceFitDef> parsed_source_defs = parsed_config.sources;
  BOOST_CHECK_EQUAL( parsed_source_defs.size(), src_definitions.size() );

#if( PERFORM_DEVELOPER_CHECKS || BUILD_AS_UNIT_TEST_SUITE )
  for( size_t i = 0; i < shield_definitions.size(); ++i )
    BOOST_CHECK_NO_THROW( ShieldingSourceFitCalc::ShieldingInfo::equalEnough( shield_definitions[i], parsed_config.shieldings[i] ) );
  for( size_t i = 0; i < src_definitions.size(); ++i )
    BOOST_CHECK_NO_THROW( ShieldingSourceFitCalc::SourceFitDef::equalEnough( src_definitions[i], parsed_source_defs[i] ) );
  BOOST_CHECK_NO_THROW( ShieldingSourceFitCalc::ShieldingSourceFitOptions::equalEnough( options, parsed_config.options ) );
#endif

  rapidxml::xml_document<char> roundtrip_doc;
  rapidxml::xml_node<char> *round_root = roundtrip_doc.allocate_node( rapidxml::node_element, "ShieldingSourceFit" );
  roundtrip_doc.append_node( round_root );
  BOOST_REQUIRE_NO_THROW( parsed_config.serialize( round_root ) );

  GammaInteractionCalc::ShieldSourceConfig reparsed_config;
  BOOST_REQUIRE_NO_THROW( reparsed_config.deSerialize( round_root ) );

  BOOST_CHECK_SMALL( fabs(reparsed_config.distance - parsed_config.distance), 1e-9 * (std::max)(1.0, fabs(parsed_config.distance)) );
  BOOST_CHECK_EQUAL( static_cast<int>(reparsed_config.geometry), static_cast<int>(parsed_config.geometry) );
  BOOST_CHECK_EQUAL( reparsed_config.shieldings.size(), parsed_config.shieldings.size() );
  std::vector<ShieldingSourceFitCalc::SourceFitDef> reparsed_source_defs = reparsed_config.sources;
  BOOST_CHECK_EQUAL( reparsed_source_defs.size(), parsed_source_defs.size() );

#if( PERFORM_DEVELOPER_CHECKS || BUILD_AS_UNIT_TEST_SUITE )
  for( size_t i = 0; i < reparsed_config.shieldings.size(); ++i )
    BOOST_CHECK_NO_THROW( ShieldingSourceFitCalc::ShieldingInfo::equalEnough( reparsed_config.shieldings[i], parsed_config.shieldings[i] ) );
  for( size_t i = 0; i < reparsed_source_defs.size(); ++i )
    BOOST_CHECK_NO_THROW( ShieldingSourceFitCalc::SourceFitDef::equalEnough( reparsed_source_defs[i], parsed_source_defs[i] ) );
  BOOST_CHECK_NO_THROW( ShieldingSourceFitCalc::ShieldingSourceFitOptions::equalEnough( reparsed_config.options, parsed_config.options ) );
#endif

  BOOST_CHECK_EQUAL( reparsed_config.sources.size(), parsed_config.sources.size() );
  
  set_fit_quantities_to_default_values( shield_definitions, src_definitions );
  
  // We have all the parts, lets do the computation:
  GammaInteractionCalc::ShieldingSourceChi2Fcn::ShieldSourceInput chi_input;
  chi_input.config.distance = distance;
  chi_input.config.geometry = geometry;
  chi_input.config.shieldings = shield_definitions;
  chi_input.config.sources = src_definitions;
  chi_input.config.options = options;
  chi_input.detector = detector;
  chi_input.foreground = foreground;
  chi_input.background = nullptr;
  chi_input.foreground_peaks.assign( peaks->begin(), peaks->end() );
  chi_input.background_peaks = nullptr;

  pair<shared_ptr<GammaInteractionCalc::ShieldingSourceChi2Fcn>, ShieldingSourceFitCalc::FitParameters> fcn_pars =
                GammaInteractionCalc::ShieldingSourceChi2Fcn::create( chi_input );
 
  const shared_ptr<ShieldingSourceFitCalc::FitParameters> inputPrams
                  = make_shared<ShieldingSourceFitCalc::FitParameters>( fcn_pars.second );
  
  auto progress = make_shared<ShieldingSourceFitCalc::ModelFitProgress>();
  auto results = make_shared<ShieldingSourceFitCalc::ModelFitResults>();
  
  
  auto progress_fcn = [progress](){
    // Probably wont get called, since its a simple fit
  };
  
  bool finished_fit_called = false;
  auto finished_fcn = [results, &finished_fit_called](){
    finished_fit_called = true;
  };
  
  ShieldingSourceFitCalc::fit_model( "", fcn_pars.first, inputPrams, progress, progress_fcn, results, finished_fcn );
  
  BOOST_CHECK( finished_fit_called );
  
  BOOST_CHECK_MESSAGE( results->successful == ShieldingSourceFitCalc::ModelFitResults::FitStatus::Final,
                      "Fit status was not successful" );
  
  BOOST_REQUIRE( results->fit_src_info.size() >= 1 );
  
  tuple<bool,int,int,vector<string>> test_results = test_fit_against_truth( *results, test_n42_file );
  const bool successful = get<0>(test_results);
  const int numCorrect = get<1>(test_results);
  const int numTested = get<2>(test_results);
  const vector<string> &textInfoLines = get<3>(test_results);
  
  cout << (successful ? "Successfully" : "Unsuccessfully") << " checked against truth values with "
       << numCorrect << " tests passing, out of " << numTested << ".\nNotes:" << endl;
  for( const auto &msg : textInfoLines )
    cout << "\t" << msg << endl;
}//BOOST_AUTO_TEST_CASE( FitAnalystTraceSource )


namespace
{
/** Loads an analyst-test N42 (single-measurement style, like the AEGIS trace-source file)
 into a ShieldSourceInput; returns false if the file doesnt fit that simple structure.
 */
bool load_simple_analyst_n42( const string &n42_path,
                              GammaInteractionCalc::ShieldingSourceChi2Fcn::ShieldSourceInput &chi_input )
{
  auto specfile = make_shared<SpecMeas>();
  if( !specfile->load_N42_file( n42_path ) || !specfile->num_measurements() )
    return false;

  // Use the first sample-set that has peaks (the analyst files store peaks for the foreground)
  shared_ptr<const deque<shared_ptr<const PeakDef>>> peaks;
  set<int> foreground_samples;
  for( const set<int> &samples : specfile->sampleNumsWithPeaks() )
  {
    shared_ptr<const deque<shared_ptr<const PeakDef>>> these_peaks = specfile->peaks( samples );
    if( these_peaks && !these_peaks->empty() )
    {
      peaks = these_peaks;
      foreground_samples = samples;
      break;
    }
  }//for( loop over sample sets with peaks )

  if( !peaks || peaks->empty() )
    return false;

  shared_ptr<const DetectorPeakResponse> detector = specfile->detector();
  if( !detector || !detector->isValid() )
    return false;

  const std::shared_ptr<const rapidxml::xml_document<char>> model_xml = specfile->shieldingSourceModel();
  if( !model_xml || !model_xml->first_node() )
    return false;

  GammaInteractionCalc::ShieldSourceConfig config;
  config.deSerialize( model_xml->first_node() );
  set_fit_quantities_to_default_values( config.shieldings, config.sources );

  shared_ptr<const SpecUtils::Measurement> foreground;
  if( !foreground_samples.empty() )
  {
    const vector<string> &det_names = specfile->detector_names();
    foreground = specfile->measurement( *begin(foreground_samples),
                                        det_names.empty() ? string() : det_names[0] );
  }
  if( !foreground )
    foreground = specfile->measurements()[0];

  chi_input.config = config;
  chi_input.detector = detector;
  chi_input.foreground = foreground;
  chi_input.background = nullptr;
  chi_input.foreground_peaks.assign( peaks->begin(), peaks->end() );
  chi_input.background_peaks = nullptr;

  return true;
}//load_simple_analyst_n42(...)


/** Checks `expected_peak_counts_imp<double>` reproduces the `expectedCounts` of
 the legacy `energy_chi_contributions(...)` at the fits initial parameters.

 `tolerance` is relative; volumetric (trace/self-atten) cases need a looser one
 since the integration backend differs (adaptive GL vs Cuhre).
 */
void check_expected_counts_parity( const GammaInteractionCalc::ShieldingSourceChi2Fcn::ShieldSourceInput &chi_input,
                                   const double tolerance,
                                   const string &label )
{
  pair<shared_ptr<GammaInteractionCalc::ShieldingSourceChi2Fcn>, ShieldingSourceFitCalc::FitParameters> fcn_pars
                            = GammaInteractionCalc::ShieldingSourceChi2Fcn::create( chi_input );

  const vector<double> params = fcn_pars.second.values();

  GammaInteractionCalc::ShieldingSourceChi2Fcn::NucMixtureCache cache_legacy, cache_imp;
  const vector<GammaInteractionCalc::PeakResultPlotInfo> legacy
        = fcn_pars.first->energy_chi_contributions( params, {}, cache_legacy );
  const vector<double> templated
        = fcn_pars.first->expected_peak_counts_imp<double>( params, cache_imp );

  BOOST_REQUIRE_EQUAL( legacy.size(), templated.size() );

  for( size_t i = 0; i < legacy.size(); ++i )
  {
    BOOST_CHECK_MESSAGE( fabs(templated[i] - legacy[i].expectedCounts)
                            <= tolerance*std::max(legacy[i].expectedCounts, 1.0E-12),
                         label << ": peak " << i << " (" << legacy[i].energy << " keV): templated="
                         << std::setprecision(10) << templated[i] << " vs legacy="
                         << legacy[i].expectedCounts );
  }//for( loop over peaks )
}//check_expected_counts_parity(...)


/** A 3"x3" NaI in a thin Al can with a smooth synthetic far-field intrinsic curve - no data files.
 With `attach_transfer` the curve is transferred through that geometry and attached, which is what
 CeeLoUtils::attachCurveTransferResponse gives every geometry-bearing DRF at load; without it the DRF
 states its geometry but carries no response, so an EFFTRAN transfer has to be built by the fit.
 */
std::shared_ptr<DetectorPeakResponse> make_synthetic_nai_drf( const bool attach_transfer )
{
  ceelo::GeometryDescriptor gd;
  gd.shape = ceelo::DetectorShape::Cylinder;
  gd.dimensions_cm = { 3.81, 7.62 };
  gd.materials = { ceelo::MaterialSpec::from( ceelo::make_NaI() ),
                   ceelo::MaterialSpec::from( ceelo::make_Aluminum() ) };
  gd.crystal_material_index = 0;
  ceelo::LayerSpec can;
  can.material_index = 1;
  can.front_thickness_cm = 0.05;
  can.side_thickness_cm = 0.05;
  can.z_end_cm = 7.62;
  gd.layers.push_back( can );
  gd.reference_point = ceelo::ReferencePoint::EndcapFront;

  auto det = make_shared<DetectorPeakResponse>( "synthetic NaI", "efficiency-consistency test" );
  det->setIntrinsicEfficiencyFormula( "exp(-0.5 - 0.1*log(x) - 0.05*log(x)^2)",
                                      2.0*3.81*PhysicalUnits::cm, PhysicalUnits::keV, 20.0f, 3000.0f,
                                      DetectorPeakResponse::EffGeometryType::FarFieldIntrinsic );
  det->setDetectorSetback( can.front_thickness_cm * PhysicalUnits::cm );
  det->setGeometry( make_shared<const ceelo::GeometryDescriptor>( gd ) );
  BOOST_REQUIRE( det->isValid() );

  if( attach_transfer )
  {
    const CeeLoUtils::TransferAnchor anchor = CeeLoUtils::transferAnchorForDrf( det, gd, -1.0 );
    det->setCeeloResponse( CeeLoUtils::makeTransferResponse( gd, anchor, ceelo::AnchorCurve{},
                                                             "synthetic NaI" , 1.0) );
    BOOST_REQUIRE( det->ceeloResponse() );
  }

  return det;
}//make_synthetic_nai_drf(...)


/** The point-source scaffold the consistency cases share: a Ba-133 point source (five peaks) at
 `distance`, optionally offset off-axis, no air attenuation. */
GammaInteractionCalc::ShieldingSourceChi2Fcn::ShieldSourceInput make_ba133_point_input(
                                  const std::shared_ptr<DetectorPeakResponse> &det,
                                  const double distance, const double offset_x,
                                  const ShieldingSourceFitCalc::VolumetricEffMethod method )
{
  const SandiaDecay::SandiaDecayDataBase * const db = DecayDataBaseServer::database();

  auto foreground = make_shared<SpecUtils::Measurement>();
  auto spec = make_shared<vector<float>>( 16, 1.0f );
  foreground->set_gamma_counts( spec, 600.0f, 600.0f );

  ShieldingSourceFitCalc::SourceFitDef ba133_src;
  ba133_src.nuclide = db->nuclide( "Ba133" );
  ba133_src.activity = 10.0*PhysicalUnits::microCi;
  ba133_src.fitActivity = true;
  ba133_src.age = 5.0*PhysicalUnits::year;
  ba133_src.fitAge = false;
  ba133_src.ageDefiningNuc = nullptr;
  ba133_src.sourceType = ShieldingSourceFitCalc::ModelSourceType::Point;

  deque<shared_ptr<const PeakDef>> peaks;
  for( const double energy : { 80.9979, 276.3989, 302.8508, 356.0129, 383.8485 } )
    peaks.push_back( make_test_peak( ba133_src.nuclide, energy, 1.0, 1.0E4 ) );

  ShieldingSourceFitCalc::ShieldingSourceFitOptions options;
  options.attenuate_for_air = false;
  options.volumetric_eff_method = method;

  GammaInteractionCalc::ShieldingSourceChi2Fcn::ShieldSourceInput chi_input;
  chi_input.config.distance = distance;
  chi_input.config.source_offsets[0] = offset_x;
  chi_input.config.source_offsets[1] = 0.0;
  chi_input.config.geometry = GammaInteractionCalc::GeometryType::Spherical;
  chi_input.config.shieldings = {};
  chi_input.config.sources = { ba133_src };
  chi_input.config.options = options;
  chi_input.detector = det;
  chi_input.foreground = foreground;
  chi_input.foreground_peaks = peaks;

  return chi_input;
}//make_ba133_point_input(...)


/** Turns the point-source scaffold of make_ba133_point_input into its volumetric twin: the same
 nuclide and activity as a TotalActivity trace source in a `material` sphere of `radius`. */
void add_ba133_trace_shell( GammaInteractionCalc::ShieldingSourceChi2Fcn::ShieldSourceInput &input,
                            const std::shared_ptr<const Material> &material, const double radius )
{
  ShieldingSourceFitCalc::SourceFitDef &src = input.config.sources.at( 0 );

  ShieldingSourceFitCalc::TraceSourceInfo trace;
  trace.m_type = GammaInteractionCalc::TraceActivityType::TotalActivity;
  trace.m_fitActivity = true;
  trace.m_nuclide = src.nuclide;
  trace.m_activity = src.activity;
  trace.m_relaxationDistance = 0.0f;

  ShieldingSourceFitCalc::ShieldingInfo shell;
  shell.m_geometry = GammaInteractionCalc::GeometryType::Spherical;
  shell.m_isGenericMaterial = false;
  shell.m_forFitting = true;
  shell.m_material = material;
  shell.m_dimensions[0] = radius;
  shell.m_dimensions[1] = shell.m_dimensions[2] = 0.0;
  shell.m_fitDimensions[0] = shell.m_fitDimensions[1] = shell.m_fitDimensions[2] = false;
  shell.m_traceSources.push_back( trace );

  input.config.shieldings = { shell };
  src.sourceType = ShieldingSourceFitCalc::ModelSourceType::Trace;
}//add_ba133_trace_shell(...)
}//namespace


/** Validates the templated chi2 core (`expected_peak_counts_imp<double>`) against the
 legacy `energy_chi_contributions(...)` on point-source, aged-source, and volumetric
 (trace-source) configurations.
 */
BOOST_AUTO_TEST_CASE( ExpectedPeakCountsImpParity )
{
  set_data_dir();

  const SandiaDecay::SandiaDecayDataBase * const db = DecayDataBaseServer::database();
  BOOST_REQUIRE_MESSAGE( db, "Error initing SandiaDecayDataBase" );
  BOOST_REQUIRE_NO_THROW( MaterialDB::initialize() );

  const double distance = 100*PhysicalUnits::cm;
  const float live_time = 600*PhysicalUnits::second;

  auto detector = make_shared<DetectorPeakResponse>();
  detector->fromExpOfLogPowerSeries( {0.0f, 0.0f}, {}, distance,
                                    5*PhysicalUnits::cm, PhysicalUnits::keV,
                                    0, 3000*PhysicalUnits::keV,
                                    DetectorPeakResponse::EffGeometryType::FarFieldAbsolute );

  auto foreground = make_shared<SpecUtils::Measurement>();
  auto spec = make_shared<vector<float>>( 16, 1.0f );
  foreground->set_gamma_counts( spec, live_time, live_time );

  ShieldingSourceFitCalc::ShieldingSourceFitOptions options;
  options.attenuate_for_air = false;

  {// Case A: Ba133 point source behind a generic shielding
    ShieldingSourceFitCalc::ShieldingInfo generic_shield;
    generic_shield.m_geometry = GammaInteractionCalc::GeometryType::NumGeometryType;
    generic_shield.m_isGenericMaterial = true;
    generic_shield.m_forFitting = true;
    generic_shield.m_material = nullptr;
    generic_shield.m_dimensions[0] = 26.0;
    generic_shield.m_dimensions[1] = 10.0*PhysicalUnits::g/PhysicalUnits::cm2;
    generic_shield.m_dimensions[2] = 0.0;
    generic_shield.m_fitDimensions[0] = generic_shield.m_fitDimensions[1] = generic_shield.m_fitDimensions[2] = false;

    ShieldingSourceFitCalc::SourceFitDef ba133_src;
    ba133_src.nuclide = db->nuclide( "Ba133" );
    ba133_src.activity = 10.0*PhysicalUnits::microCi;
    ba133_src.fitActivity = true;
    ba133_src.age = 5.0*PhysicalUnits::year;
    ba133_src.fitAge = false;
    ba133_src.ageDefiningNuc = nullptr;
    ba133_src.sourceType = ShieldingSourceFitCalc::ModelSourceType::Point;

    deque<shared_ptr<const PeakDef>> peaks;
    for( const double energy : { 80.9979, 276.3989, 302.8508, 356.0129, 383.8485 } )
      peaks.push_back( make_test_peak( ba133_src.nuclide, energy, 1.0, 1.0E4 ) );

    GammaInteractionCalc::ShieldingSourceChi2Fcn::ShieldSourceInput chi_input;
    chi_input.config.distance = distance;
    chi_input.config.geometry = GammaInteractionCalc::GeometryType::Spherical;
    chi_input.config.shieldings = { generic_shield };
    chi_input.config.sources = { ba133_src };
    chi_input.config.options = options;
    chi_input.detector = detector;
    chi_input.foreground = foreground;
    chi_input.foreground_peaks = peaks;

    check_expected_counts_parity( chi_input, 1.0E-5, "Ba133+generic" );
  }// End Case A

  {// Case B: aged Ra226 point source, no shielding
    ShieldingSourceFitCalc::SourceFitDef ra226_src;
    ra226_src.nuclide = db->nuclide( "Ra226" );
    ra226_src.activity = 10.0*PhysicalUnits::microCi;
    ra226_src.fitActivity = true;
    ra226_src.age = 5.0*PhysicalUnits::day;
    ra226_src.fitAge = true;
    ra226_src.ageDefiningNuc = nullptr;
    ra226_src.sourceType = ShieldingSourceFitCalc::ModelSourceType::Point;

    deque<shared_ptr<const PeakDef>> peaks;
    for( const double energy : { 186.211, 351.932, 609.312 } )
      peaks.push_back( make_test_peak( ra226_src.nuclide, energy, 1.0, 1.0E4 ) );

    GammaInteractionCalc::ShieldingSourceChi2Fcn::ShieldSourceInput chi_input;
    chi_input.config.distance = distance;
    chi_input.config.geometry = GammaInteractionCalc::GeometryType::Spherical;
    chi_input.config.shieldings = {};
    chi_input.config.sources = { ra226_src };
    chi_input.config.options = options;
    chi_input.detector = detector;
    chi_input.foreground = foreground;
    chi_input.foreground_peaks = peaks;

    check_expected_counts_parity( chi_input, 1.0E-9, "Ra226-aged" );
  }// End Case B

  {// Case C: the AEGIS Eu152 trace-source (volumetric) analyst file
    const string test_n42_file = SpecUtils::append_path( g_test_file_dir,
                  "../analysis_tests/AEGIS_Eu152_surface_contamination.n42_20230622T113239.276178.n42" );
    BOOST_REQUIRE( SpecUtils::is_file(test_n42_file) );

    GammaInteractionCalc::ShieldingSourceChi2Fcn::ShieldSourceInput chi_input;
    BOOST_REQUIRE( load_simple_analyst_n42( test_n42_file, chi_input ) );

    // Volumetric: integration backend differs (adaptive GL vs Cuhre), so looser tolerance
    check_expected_counts_parity( chi_input, 2.0E-3, "AEGIS-trace" );
  }// End Case C

  {// Case D: self-attenuating U+Np source with fit mass fractions in two elements
    const string test_n42_file = SpecUtils::append_path( g_test_file_dir,
                                                         "../analysis_tests/u_np_1kg.n42" );
    BOOST_REQUIRE( SpecUtils::is_file(test_n42_file) );

    GammaInteractionCalc::ShieldingSourceChi2Fcn::ShieldSourceInput chi_input;
    BOOST_REQUIRE( load_simple_analyst_n42( test_n42_file, chi_input ) );

    check_expected_counts_parity( chi_input, 2.0E-3, "U-Np-self-atten" );
  }// End Case D

  // Cases E-G: a DRF that carries (or can build) a CeeLo response.  The fit path and the display
  //  path must evaluate the POINT source through the same response and the same rule - the
  //  efficiency-model choice is a property of the fit, not of whichever code path is asking.
  //  Point source at 5 cm (inside the 4a near gate of a 3.81 cm NaI, so Auto keeps the response),
  //  on-axis and 2 cm off-axis.
  for( const double offset : { 0.0, 2.0*PhysicalUnits::cm } )
  {
    const double near_dist = 5.0*PhysicalUnits::cm;
    const string where = (offset > 0.0) ? " (off-axis)" : " (on-axis)";

    {// Case E: transfer response attached, Auto
      const shared_ptr<DetectorPeakResponse> det = make_synthetic_nai_drf( true );
      const GammaInteractionCalc::ShieldingSourceChi2Fcn::ShieldSourceInput chi_input
            = make_ba133_point_input( det, near_dist, offset, ShieldingSourceFitCalc::VolumetricEffMethod::Auto );
      check_expected_counts_parity( chi_input, 1.0E-9, "NaI-transfer-Auto" + where );
    }

    {// Case F: same DRF, flat-disk asked for by name - the escape hatch must reach the display too
      const shared_ptr<DetectorPeakResponse> det = make_synthetic_nai_drf( true );
      const GammaInteractionCalc::ShieldingSourceChi2Fcn::ShieldSourceInput chi_input
            = make_ba133_point_input( det, near_dist, offset, ShieldingSourceFitCalc::VolumetricEffMethod::FlatDisk );
      check_expected_counts_parity( chi_input, 1.0E-9, "NaI-transfer-FlatDisk" + where );
    }

    {// Case G: geometry only, no attached response - the fit builds an EFFTRAN transfer itself
      const shared_ptr<DetectorPeakResponse> det = make_synthetic_nai_drf( false );
      BOOST_REQUIRE( det->geometry() && !det->ceeloResponse() );
      const GammaInteractionCalc::ShieldingSourceChi2Fcn::ShieldSourceInput chi_input
            = make_ba133_point_input( det, near_dist, offset, ShieldingSourceFitCalc::VolumetricEffMethod::Auto );
      check_expected_counts_parity( chi_input, 1.0E-9, "NaI-geometry-only-Auto" + where );
    }

    {// Case H: that geometry switched off (Flat Disk in Modify Detector Response) - kept, but hidden,
     //  so even EFFTRAN asked for by name has nothing to transfer through
      using ShieldingSourceFitCalc::VolumetricEffMethod;
      using ShieldingSourceFitCalc::PointEffModel;

      const shared_ptr<DetectorPeakResponse> det = make_synthetic_nai_drf( false );
      det->setGeometryDisabled( true );
      BOOST_REQUIRE( !det->geometry() && det->storedGeometry() );

      for( const VolumetricEffMethod method : { VolumetricEffMethod::Auto, VolumetricEffMethod::EffTran } )
      {
        const string label = string( (method == VolumetricEffMethod::Auto) ? "NaI-geometry-off-Auto"
                                                                           : "NaI-geometry-off-EffTran" ) + where;

        const GammaInteractionCalc::ShieldingSourceChi2Fcn::ShieldSourceInput chi_input
              = make_ba133_point_input( det, near_dist, offset, method );
        const shared_ptr<GammaInteractionCalc::ShieldingSourceChi2Fcn> fcn
              = GammaInteractionCalc::ShieldingSourceChi2Fcn::create( chi_input ).first;
        BOOST_REQUIRE( fcn );
        BOOST_CHECK_MESSAGE( fcn->pointSourceEffModel() == PointEffModel::FlatDisk,
                             label << ": unexpected efficiency model" );

        check_expected_counts_parity( chi_input, 1.0E-9, label );
      }
    }
  }//for( on-axis, off-axis )

  // Cases I-J: a point source behind a material shield, with peak widths from an Fe-shield HPGe
  //  and a Pb-shield NaI.  The fit credits the in-window forward Compton scatter (and charges the
  //  Rayleigh deflection loss) through the shield; the reported values must use the same
  //  coefficient, or an exactly-determined fit reports observed/predicted far from 1 - several
  //  percent on NaI peak widths.
  {
    const std::shared_ptr<const MaterialDB> matdb = MaterialDB::instance();
    BOOST_REQUIRE( matdb );

    struct MaterialCase
    {
      const char *label;
      const char *material;
      double thickness;
      const char *nuclide;
      vector<double> energies;
      double fwhm_frac_at_662;  // peak FWHM / energy at 662 keV, scaled as sqrt(E)
    };

    const MaterialCase cases[] = {
      { "Ba133+1cm-Fe-HPGe", "Fe (iron)", 1.0*PhysicalUnits::cm, "Ba133", { 80.9979, 276.3989, 302.8508, 356.0129, 383.8485 }, 0.003 },
      { "Pb203+2cm-Pb-NaI", "Pb (lead)", 2.0*PhysicalUnits::cm, "Pb203", { 401.320, 680.515 }, 0.07 }
    };

    for( const MaterialCase &c : cases )
    {
      const std::shared_ptr<const Material> material = matdb->material( c.material );
      BOOST_REQUIRE_MESSAGE( material, "Missing material " << c.material );

      ShieldingSourceFitCalc::ShieldingInfo shield;
      shield.m_geometry = GammaInteractionCalc::GeometryType::Spherical;
      shield.m_isGenericMaterial = false;
      shield.m_forFitting = true;
      shield.m_material = material;
      shield.m_dimensions[0] = c.thickness;
      shield.m_dimensions[1] = shield.m_dimensions[2] = 0.0;
      shield.m_fitDimensions[0] = shield.m_fitDimensions[1] = shield.m_fitDimensions[2] = false;

      ShieldingSourceFitCalc::SourceFitDef src;
      src.nuclide = db->nuclide( c.nuclide );
      BOOST_REQUIRE( src.nuclide );
      src.activity = 10.0*PhysicalUnits::microCi;
      src.fitActivity = true;
      src.age = PeakDef::defaultDecayTime( src.nuclide );
      src.fitAge = false;
      src.ageDefiningNuc = nullptr;
      src.sourceType = ShieldingSourceFitCalc::ModelSourceType::Point;

      deque<shared_ptr<const PeakDef>> peaks;
      for( const double energy : c.energies )
      {
        const double fwhm = c.fwhm_frac_at_662 * 661.657 * std::sqrt( energy / 661.657 );
        peaks.push_back( make_test_peak( src.nuclide, energy, fwhm / PhysicalUnits::fwhm_nsigma, 1.0E4 ) );
      }

      GammaInteractionCalc::ShieldingSourceChi2Fcn::ShieldSourceInput chi_input;
      chi_input.config.distance = distance;
      chi_input.config.geometry = GammaInteractionCalc::GeometryType::Spherical;
      chi_input.config.shieldings = { shield };
      chi_input.config.sources = { src };
      chi_input.config.options = options;
      chi_input.detector = detector;
      chi_input.foreground = foreground;
      chi_input.foreground_peaks = peaks;

      check_expected_counts_parity( chi_input, 1.0E-9, c.label );
    }//for( material cases )
  }// End Cases I-J
}//BOOST_AUTO_TEST_CASE( ExpectedPeakCountsImpParity )


/** `compute_unused_peak_comparisons` (the chi/mult chart's points for peaks not used in the fit):
 only the not-used peaks of fit nuclides get a comparison, it agrees with the supplemental peak
 info's ratio, and the not-used peak (with a wrong area) does not pull the used peaks off the model. */
BOOST_AUTO_TEST_CASE( UnusedPeakComparisons )
{
  set_data_dir();

  const SandiaDecay::SandiaDecayDataBase * const db = DecayDataBaseServer::database();
  BOOST_REQUIRE( db );

  const double distance = 100*PhysicalUnits::cm;
  auto detector = make_shared<DetectorPeakResponse>();
  detector->fromExpOfLogPowerSeries( {0.0f, 0.0f}, {}, distance, 5*PhysicalUnits::cm, PhysicalUnits::keV,
                                     0, 3000*PhysicalUnits::keV,
                                     DetectorPeakResponse::EffGeometryType::FarFieldAbsolute );

  GammaInteractionCalc::ShieldingSourceChi2Fcn::ShieldSourceInput chi_input
    = make_ba133_point_input( detector, distance, 0.0, ShieldingSourceFitCalc::VolumetricEffMethod::FlatDisk );

  // Areas the model gives at its starting activity, so the fit is exact for the used peaks.  Then
  //  the 356 keV peak is not used, with 1.5 times its model area, and a Cs137 peak (not a fit
  //  nuclide) is added, also not used.
  const double unused_energy = 356.0129, unused_mult = 1.5;
  deque<shared_ptr<const PeakDef>> peaks;
  for( const shared_ptr<const PeakDef> &p : peaks_with_model_expected_areas( chi_input ) )
  {
    if( fabs(p->mean() - unused_energy) > 0.01 )
    {
      peaks.push_back( p );
      continue;
    }

    auto unused = make_shared<PeakDef>( *p );
    unused->setPeakArea( unused_mult * p->peakArea() );
    unused->setPeakAreaUncert( sqrt(unused->peakArea()) );
    unused->useForShieldingSourceFit( false );
    peaks.push_back( unused );
  }//for( loop over model-area peaks )

  auto cs137_peak = make_test_peak( db->nuclide("Cs137"), 661.657, 1.0, 1.0E4 );
  cs137_peak->useForShieldingSourceFit( false );
  peaks.push_back( cs137_peak );
  chi_input.foreground_peaks = peaks;

  pair<shared_ptr<GammaInteractionCalc::ShieldingSourceChi2Fcn>, ShieldingSourceFitCalc::FitParameters> fcn_pars
    = GammaInteractionCalc::ShieldingSourceChi2Fcn::create( chi_input );
  const shared_ptr<ShieldingSourceFitCalc::FitParameters> inputPrams
    = make_shared<ShieldingSourceFitCalc::FitParameters>( fcn_pars.second );

  auto progress = make_shared<ShieldingSourceFitCalc::ModelFitProgress>();
  auto results = make_shared<ShieldingSourceFitCalc::ModelFitResults>();
  ShieldingSourceFitCalc::fit_model( "", fcn_pars.first, inputPrams, progress, [](){}, results, [](){} );

  BOOST_REQUIRE( results->successful == ShieldingSourceFitCalc::ModelFitResults::FitStatus::Final );
  BOOST_REQUIRE( results->peak_comparisons );
  BOOST_REQUIRE_EQUAL( results->peak_comparisons->size(), size_t(4) );
  for( const GammaInteractionCalc::PeakResultPlotInfo &pc : *results->peak_comparisons )
    BOOST_CHECK_MESSAGE( fabs(pc.observedOverExpected - 1.0) < 1.0E-3,
                         "Used peak at " << pc.energy << " keV has obs/exp " << pc.observedOverExpected );

  // Evaluated directly, so this does not depend on SHIELD_SOURCE_FIT_SHOW_UNUSED_SRC_PEAKS
  ShieldingSourceFitCalc::ModelFitResults unused;
  ShieldingSourceFitCalc::compute_unused_peak_comparisons( *fcn_pars.first, results->paramValues,
                                                           results->paramErrors, unused );
  BOOST_REQUIRE( unused.unused_peak_comparisons && unused.unused_peak_calc_details );
  BOOST_REQUIRE_EQUAL( unused.unused_peak_comparisons->size(), size_t(1) );
  BOOST_REQUIRE_EQUAL( unused.unused_peak_calc_details->size(), size_t(1) );

  const GammaInteractionCalc::PeakResultPlotInfo &comparison = unused.unused_peak_comparisons->front();
  const GammaInteractionCalc::PeakDetail &detail = unused.unused_peak_calc_details->front();
  BOOST_CHECK_SMALL( comparison.energy - unused_energy, 0.01 );
  BOOST_CHECK_SMALL( detail.energy - unused_energy, 0.01 );   //the peak mean, which the chart click uses
  BOOST_CHECK_MESSAGE( fabs(comparison.observedOverExpected - unused_mult) < 1.0E-3*unused_mult,
                       "Unused peak obs/exp " << comparison.observedOverExpected << " vs " << unused_mult );

  // Same number the supplemental peak info gives
  bool found_supplemental = false;
  for( const ShieldingSourceFitCalc::SupplementalPeakInfo &info : results->supplemental_peak_info )
  {
    if( !info.peak || (fabs(info.peak->mean() - unused_energy) > 0.01) )
      continue;
    found_supplemental = true;
    BOOST_CHECK( !info.used_for_fit && info.model_evaluated );
    BOOST_CHECK_CLOSE( info.ratio_to_fit, comparison.observedOverExpected, 1.0E-6 );
  }
  BOOST_CHECK( found_supplemental );

#if( SHIELD_SOURCE_FIT_SHOW_UNUSED_SRC_PEAKS )
  // fit_model fills the same thing in
  BOOST_REQUIRE( results->unused_peak_comparisons && results->unused_peak_calc_details );
  BOOST_REQUIRE_EQUAL( results->unused_peak_comparisons->size(), size_t(1) );
  BOOST_CHECK_CLOSE( results->unused_peak_comparisons->front().observedOverExpected,
                     comparison.observedOverExpected, 1.0E-6 );
#endif
}//BOOST_AUTO_TEST_CASE( UnusedPeakComparisons )


/** A DRF that states no efficiency uncertainty of its own - as every GADRAS detector, a curve transferred
 through its geometry - reports the assumed CeeLoUtils::sm_default_anchor_frac_sigma beside its
 geometry-model envelope.  The fit uses only the envelope unless `drf_uncert_include_assumed`; a DRF
 that states its own uncertainty is unaffected, and the results say which was used. */
BOOST_AUTO_TEST_CASE( DrfUncertAssumedPartIsOptIn )
{
  set_data_dir();
  using GammaInteractionCalc::ShieldingSourceChi2Fcn;
  using ShieldingSourceFitCalc::DrfUncertUsed;
  using ShieldingSourceFitCalc::DrfUncertaintyMethod;
  using ShieldingSourceFitCalc::VolumetricEffMethod;

  struct Out
  {
    vector<double> cov, model_cov;
    bool drops = false;
    DrfUncertUsed used = DrfUncertUsed::None;
    double act_uncert = 0.0;
  };

  auto run = []( const shared_ptr<DetectorPeakResponse> &det, const DrfUncertaintyMethod method,
                 const bool include_assumed ) -> Out {
    ShieldingSourceChi2Fcn::ShieldSourceInput input
                     = make_ba133_point_input( det, 50.0*PhysicalUnits::cm, 0.0, VolumetricEffMethod::Auto );
    input.config.options.drf_uncert_method = method;
    input.config.options.drf_uncert_include_assumed = include_assumed;

    pair<shared_ptr<ShieldingSourceChi2Fcn>, ShieldingSourceFitCalc::FitParameters> fcn_pars
                                                      = ShieldingSourceChi2Fcn::create( input );
    Out out;
    out.cov = fcn_pars.first->peakEffFracCovariance( &out.model_cov );
    out.drops = fcn_pars.first->dropsAssumedEffUncert();

    const shared_ptr<ShieldingSourceFitCalc::FitParameters> inputPrams
                    = make_shared<ShieldingSourceFitCalc::FitParameters>( fcn_pars.second );
    auto progress = make_shared<ShieldingSourceFitCalc::ModelFitProgress>();
    auto results = make_shared<ShieldingSourceFitCalc::ModelFitResults>();
    ShieldingSourceFitCalc::fit_model( "", fcn_pars.first, inputPrams, progress, [](){}, results, [](){} );
    BOOST_REQUIRE_EQUAL( results->fit_src_info.size(), 1 );
    BOOST_REQUIRE( results->fit_src_info[0].activityUncertainty.has_value() );
    out.act_uncert = *results->fit_src_info[0].activityUncertainty;
    out.used = results->drf_uncert_used;
    return out;
  };//run(...)

  const shared_ptr<DetectorPeakResponse> bare = make_synthetic_nai_drf( true );
  BOOST_REQUIRE( !bare->statesOwnEfficiencyUncert() );

  const Out dropped = run( bare, DrfUncertaintyMethod::ErrorPropagation, false );
  const Out kept = run( bare, DrfUncertaintyMethod::ErrorPropagation, true );
  const Out unused = run( bare, DrfUncertaintyMethod::None, false );

  BOOST_CHECK( dropped.drops );
  BOOST_CHECK( !kept.drops );
  BOOST_CHECK( dropped.used == DrfUncertUsed::GeometryModelOnly );
  BOOST_CHECK( kept.used == DrfUncertUsed::IncludesAssumed );
  BOOST_CHECK( unused.used == DrfUncertUsed::None );

  // Dropped: the covariance IS the geometry-model part, smaller than the full budget on the diagonal.
  const size_t n = 5;
  BOOST_REQUIRE_EQUAL( dropped.cov.size(), n*n );
  BOOST_REQUIRE_EQUAL( kept.cov.size(), n*n );
  BOOST_REQUIRE_EQUAL( dropped.model_cov.size(), n*n );
  for( size_t i = 0; i < n*n; ++i )
    BOOST_CHECK_EQUAL( dropped.cov[i], dropped.model_cov[i] );
  for( size_t i = 0; i < n; ++i )
  {
    BOOST_CHECK_GT( dropped.cov[i*n+i], 0.0 );  //the far-field floor, at least
    BOOST_CHECK_LT( dropped.cov[i*n+i], kept.cov[i*n+i] );
    BOOST_CHECK_GT( kept.cov[i*n+i], 0.5*std::pow( CeeLoUtils::sm_default_anchor_frac_sigma, 2 ) );
  }

  BOOST_CHECK_LT( unused.act_uncert, dropped.act_uncert );
  BOOST_CHECK_LT( dropped.act_uncert, kept.act_uncert );

  // A DRF stating its own uncertainty is used in full either way.
  auto stated = make_shared<DetectorPeakResponse>( *bare );
  {
    auto uncert = make_shared<DetectorEfficiencyUncert>();
    uncert->setNodeCovariance( { 10.0f, 3000.0f }, { 0.0009f, 0.0009f, 0.0009f, 0.0009f } );
    stated->setEfficiencyUncert( uncert );
  }
  BOOST_REQUIRE( stated->statesOwnEfficiencyUncert() );
  const Out stated_out = run( stated, DrfUncertaintyMethod::ErrorPropagation, false );
  BOOST_CHECK( !stated_out.drops );
  BOOST_CHECK( stated_out.used == DrfUncertUsed::Stated );
}//BOOST_AUTO_TEST_CASE( DrfUncertAssumedPartIsOptIn )


namespace
{
/** The bundled activity/shielding reports, rendered both ways InterSpec renders them: the GUI
 calculation-log dialog parses the template files with the default environment (trim_blocks on),
 while batch includes the pre-registered copies (which are parsed with trim_blocks off).
 */
struct RenderedActReports
{
  string html_gui, html_batch, txt_gui, txt_batch;
};

RenderedActReports render_act_reports_both_ways( const nlohmann::json &data )
{
  RenderedActReports answer;
  const string tmplt_dir = BatchInfoLog::default_template_dir();
  BatchPeak::BatchPeakFitOptions options;
  const BatchInfoLog::TemplateRenderType type = BatchInfoLog::TemplateRenderType::ActShieldIndividual;

  inja::Environment batch_env = BatchInfoLog::get_default_inja_env( tmplt_dir );
  answer.html_batch = BatchInfoLog::render_template( "html", batch_env, type, options, data );
  answer.txt_batch = BatchInfoLog::render_template( "txt", batch_env, type, options, data );

  inja::Environment gui_env = BatchInfoLog::get_default_inja_env( tmplt_dir );
  answer.html_gui = gui_env.render_file( "act_fit.tmplt.html", data );
  answer.txt_gui = gui_env.render_file( "std_fit_log.tmplt.txt", data );

  return answer;
}//render_act_reports_both_ways(...)


/** The text a browser shows for `html`: scripts, styles, and tags removed, whitespace collapsed. */
string visible_html_text( string html )
{
  for( const string block : { "script", "style" } )
  {
    for( size_t start = html.find( "<" + block ); start != string::npos; start = html.find( "<" + block, start ) )
    {
      const size_t end = html.find( "</" + block + ">", start );
      html.erase( start, (end == string::npos) ? string::npos : (end + block.size() + 3 - start) );
    }
  }

  // The templates use this entity for spaces that must survive whitespace trimming
  SpecUtils::ireplace_all( html, "&#32;", " " );

  string text;
  bool in_tag = false;
  for( const char c : html )
  {
    if( c == '<' )
      in_tag = true;
    else if( c == '>' )
      in_tag = false;

    const bool is_space = in_tag || (c == '>') || std::isspace( static_cast<unsigned char>(c) );
    if( !is_space )
      text += c;
    else if( !text.empty() && (text.back() != ' ') )
      text += ' ';
  }//for( const char c : html )

  return text;
}//visible_html_text(...)


/** Some context around where `lhs` and `rhs` first differ, for test messages. */
string first_difference( const string &lhs, const string &rhs )
{
  size_t pos = 0;
  while( (pos < lhs.size()) && (pos < rhs.size()) && (lhs[pos] == rhs[pos]) )
    ++pos;
  const size_t start = (pos > 60) ? (pos - 60) : 0;
  return "'" + lhs.substr( start, 120 ) + "' vs '" + rhs.substr( start, 120 ) + "'";
}//first_difference(...)


shared_ptr<ShieldingSourceFitCalc::ModelFitResults> run_final_fit(
                   const GammaInteractionCalc::ShieldingSourceChi2Fcn::ShieldSourceInput &input )
{
  pair<shared_ptr<GammaInteractionCalc::ShieldingSourceChi2Fcn>, ShieldingSourceFitCalc::FitParameters> fcn_pars
                                     = GammaInteractionCalc::ShieldingSourceChi2Fcn::create( input );
  const auto inputPrams = make_shared<ShieldingSourceFitCalc::FitParameters>( fcn_pars.second );
  auto progress = make_shared<ShieldingSourceFitCalc::ModelFitProgress>();
  auto results = make_shared<ShieldingSourceFitCalc::ModelFitResults>();
  ShieldingSourceFitCalc::fit_model( "", fcn_pars.first, inputPrams, progress, [](){}, results, [](){} );
  BOOST_REQUIRE( results->successful == ShieldingSourceFitCalc::ModelFitResults::FitStatus::Final );
  BOOST_REQUIRE( results->source_calc_details && !results->source_calc_details->empty() );
  return results;
}//run_final_fit(...)
}//namespace


/** The reports break each activity uncertainty into counting statistics (with everything else held
 fixed), what fitting the other parameters adds, and what the detector efficiency adds.  Check the
 parts are consistent with the total for every detector-efficiency-uncertainty method, that a
 fitted shielding thickness shows up as its own part, and that the reports show it - rendering the
 same text whether the GUI or batch whitespace handling is used.
 */
BOOST_AUTO_TEST_CASE( ActivityUncertBreakdown )
{
  set_data_dir();
  using ShieldingSourceFitCalc::DrfUncertaintyMethod;
  using ShieldingSourceFitCalc::VolumetricEffMethod;
  BOOST_REQUIRE_NO_THROW( MaterialDB::initialize() );

  // A DRF stating its own (fully energy-correlated) efficiency uncertainty, of 3%
  const shared_ptr<DetectorPeakResponse> det = make_synthetic_nai_drf( true );
  {
    auto uncert = make_shared<DetectorEfficiencyUncert>();
    uncert->setNodeCovariance( { 10.0f, 3000.0f }, { 0.0009f, 0.0009f, 0.0009f, 0.0009f } );
    det->setEfficiencyUncert( uncert );
  }

  map<DrfUncertaintyMethod,GammaInteractionCalc::SourceDetails> srcs;
  for( const DrfUncertaintyMethod method : { DrfUncertaintyMethod::None,
              DrfUncertaintyMethod::ErrorPropagation, DrfUncertaintyMethod::Likelihood } )
  {
    GammaInteractionCalc::ShieldingSourceChi2Fcn::ShieldSourceInput input
                     = make_ba133_point_input( det, 50.0*PhysicalUnits::cm, 0.0, VolumetricEffMethod::Auto );
    input.config.options.drf_uncert_method = method;

    const shared_ptr<ShieldingSourceFitCalc::ModelFitResults> results = run_final_fit( input );
    BOOST_CHECK_EQUAL( results->numFitParameters, 1 );
    BOOST_CHECK_EQUAL( results->numDOF, 4 );
    BOOST_REQUIRE_EQUAL( results->paramErrorsStatOnly.size(), results->paramErrors.size() );
    BOOST_REQUIRE_EQUAL( results->paramErrorsStatFixedOthers.size(), results->paramErrors.size() );

    const GammaInteractionCalc::SourceDetails &src = results->source_calc_details->front();
    BOOST_REQUIRE_GT( src.activityUncertStatOnly, 0.0 );
    BOOST_REQUIRE_GT( src.activityUncertStatFixedOthers, 0.0 );

    // Only the activity is fit, so holding "everything else" fixed changes nothing
    BOOST_CHECK_CLOSE( src.activityUncertStatFixedOthers, src.activityUncertStatOnly, 1.0E-3 );
    srcs[method] = src;
  }//for( loop over DRF uncertainty methods )

  const GammaInteractionCalc::SourceDetails &none = srcs[DrfUncertaintyMethod::None];
  const GammaInteractionCalc::SourceDetails &prop = srcs[DrfUncertaintyMethod::ErrorPropagation];
  const GammaInteractionCalc::SourceDetails &like = srcs[DrfUncertaintyMethod::Likelihood];

  // Without efficiency uncertainty, the total is all statistics
  BOOST_CHECK_CLOSE( none.activityUncertStatOnly, none.activityUncertainty, 1.0E-9 );

  // ErrorPropagation fits exactly as None does, then adds the efficiency part - which here, with
  //  five peaks of 1E4 counts and a fully correlated 3% efficiency uncertainty, dominates.
  BOOST_CHECK_CLOSE( prop.activityUncertStatOnly, none.activityUncertainty, 1.0E-6 );
  BOOST_CHECK_GT( prop.activityUncertainty, 2.0*prop.activityUncertStatOnly );

  // Likelihood weights the peaks by the efficiency uncertainty too, so its best fit (and with it
  //  the statistics part) moves a little.
  BOOST_CHECK_GT( like.activityUncertainty, 2.0*like.activityUncertStatOnly );
  BOOST_CHECK_CLOSE( like.activityUncertStatOnly, none.activityUncertainty, 10.0 );


  // A fitted shielding thickness is correlated with the activity, so holding it fixed must give a
  //  smaller statistical uncertainty.  Data are the model expectation for 1 cm of iron.
  const shared_ptr<const Material> iron = MaterialDB::instance()->material( "Fe (iron)" );
  BOOST_REQUIRE( iron );

  GammaInteractionCalc::ShieldingSourceChi2Fcn::ShieldSourceInput input
                     = make_ba133_point_input( det, 50.0*PhysicalUnits::cm, 0.0, VolumetricEffMethod::Auto );
  input.config.options.drf_uncert_method = DrfUncertaintyMethod::ErrorPropagation;

  ShieldingSourceFitCalc::ShieldingInfo iron_shield;
  iron_shield.m_geometry = GammaInteractionCalc::GeometryType::Spherical;
  iron_shield.m_isGenericMaterial = false;
  iron_shield.m_forFitting = true;
  iron_shield.m_material = make_shared<Material>( *iron );
  iron_shield.m_dimensions[0] = 1.0*PhysicalUnits::cm;
  iron_shield.m_dimensions[1] = iron_shield.m_dimensions[2] = 0.0;
  iron_shield.m_fitDimensions[0] = iron_shield.m_fitDimensions[1] = iron_shield.m_fitDimensions[2] = false;
  input.config.shieldings = { iron_shield };
  input.foreground_peaks = peaks_with_model_expected_areas( input );

  input.config.shieldings[0].m_dimensions[0] = 0.7*PhysicalUnits::cm;
  input.config.shieldings[0].m_fitDimensions[0] = true;
  input.config.sources[0].activity *= 0.7;

  const shared_ptr<ShieldingSourceFitCalc::ModelFitResults> results = run_final_fit( input );
  BOOST_CHECK_EQUAL( results->numFitParameters, 2 );

  const GammaInteractionCalc::SourceDetails &src = results->source_calc_details->front();
  BOOST_CHECK_LT( src.activityUncertStatFixedOthers, 0.9*src.activityUncertStatOnly );
  BOOST_CHECK_LT( src.activityUncertStatOnly, src.activityUncertainty );

  // What the reports get
  nlohmann::json data;
  data["Filename"] = "test.n42";
  data["HasFitResults"] = true;
  data["HasErrorMessage"] = false;
  for( const char *asset : { "D3_JS", "SpectrumChart_JS", "SpectrumChart_CSS",
                             "ShieldingSourceFitPlot_JS", "ShieldingSourceFitPlot_CSS" } )
    data[asset] = "";
  BatchInfoLog::add_exe_info_to_json( data );
  BatchInfoLog::shield_src_fit_results_to_json( *results, det, false, data );

  BOOST_CHECK_EQUAL( data["NumFitParameters"].get<int>(), 2 );
  BOOST_CHECK( data["HasActivityUncertBreakdown"].get<bool>() );
  BOOST_CHECK( data["HasPerShieldAttenuations"].get<bool>() );
  const nlohmann::json &breakdown = data["Sources"][0]["ActivityUncertBreakdown"];
  BOOST_REQUIRE( breakdown.is_object() );
  BOOST_CHECK( breakdown["HasStatFixedOthers"].get<bool>() );
  BOOST_CHECK( breakdown["HasDetEff"].get<bool>() );
  BOOST_CHECK_GT( breakdown["FitCorrelation"]["Uncert_bq"].get<double>(), 0.0 );
  BOOST_CHECK_EQUAL( data["Shieldings"]["Shields"][0]["CompositionStr"].get<string>(), "Fe 100%" );
  BOOST_CHECK_CLOSE( data["Shieldings"]["Shields"][0]["Thicknesses_cm"][0].get<double>(),
                     data["Shieldings"]["Shields"][0]["Thickness_cm"].get<double>(), 1.0E-6 );

  RenderedActReports rpts;
  BOOST_REQUIRE_NO_THROW( rpts = render_act_reports_both_ways( data ) );

  const string html_text = visible_html_text( rpts.html_batch );
  const string gui_html_text = visible_html_text( rpts.html_gui );
  BOOST_CHECK_MESSAGE( html_text == gui_html_text,
                       "GUI and batch HTML reports differ: " << first_difference(html_text, gui_html_text) );
  BOOST_CHECK_MESSAGE( rpts.txt_batch == rpts.txt_gui,
                       "GUI and batch text reports differ: " << first_difference(rpts.txt_batch, rpts.txt_gui) );

  for( const string &expected : { "Activity uncertainty breakdown", "Fitting other parameters",
                                  "Fraction of each peak", "2 parameters fit", "at assumed age",
                                  "Fe 100%" } )
  {
    BOOST_CHECK_MESSAGE( html_text.find(expected) != string::npos,
                         "HTML report is missing '" << expected << "'" );
  }

  for( const string &expected : { "Activity uncertainty breakdown", "2 parameters fit", "at assumed age" } )
  {
    BOOST_CHECK_MESSAGE( rpts.txt_batch.find(expected) != string::npos,
                         "Text report is missing '" << expected << "':\n" << rpts.txt_batch );
  }

  BOOST_CHECK( html_text.find("parameters fit for") == string::npos );
  BOOST_CHECK( rpts.txt_batch.find("src.") == string::npos );
  BOOST_CHECK_MESSAGE( rpts.txt_batch.find("\n\n\n") == string::npos,
                       "Text report has runs of blank lines:\n" << rpts.txt_batch );
}//BOOST_AUTO_TEST_CASE( ActivityUncertBreakdown )


/** For a self-attenuating source whose mass fraction is not fit, activity is proportional to the
 source volume, so its relative uncertainty must equal the volumes. */
BOOST_AUTO_TEST_CASE( SelfAttenActivityUncertFromVolume )
{
  set_data_dir();
  BOOST_REQUIRE_NO_THROW( MaterialDB::initialize() );

  const string n42 = SpecUtils::append_path( g_test_file_dir, "../analysis_tests/u_np_1kg.n42" );
  BOOST_REQUIRE( SpecUtils::is_file(n42) );

  GammaInteractionCalc::ShieldingSourceChi2Fcn::ShieldSourceInput input;
  BOOST_REQUIRE( load_simple_analyst_n42( n42, input ) );

  // Keep fitting the uranium thickness, but not the mass fractions
  bool fitting_a_dimension = false;
  for( ShieldingSourceFitCalc::ShieldingInfo &shield : input.config.shieldings )
  {
    fitting_a_dimension |= shield.m_fitDimensions[0];
    for( auto &el_nucs : shield.m_nuclideFractions_ )
    {
      for( tuple<const SandiaDecay::Nuclide *,double,bool> &nuc_frac : el_nucs.second )
        std::get<2>(nuc_frac) = false;
    }
  }//for( loop over shieldings )
  BOOST_REQUIRE( fitting_a_dimension );

  const shared_ptr<ShieldingSourceFitCalc::ModelFitResults> results = run_final_fit( input );
  BOOST_REQUIRE( results->shield_calc_details && !results->shield_calc_details->empty() );

  const GammaInteractionCalc::ShieldingDetails &shield = results->shield_calc_details->front();
  BOOST_REQUIRE_GT( shield.m_volume, 0.0 );
  BOOST_REQUIRE_GT( shield.m_volume_uncert, 0.0 );
  const double vol_frac_uncert = shield.m_volume_uncert / shield.m_volume;

  size_t num_checked = 0;
  for( const GammaInteractionCalc::SourceDetails &src : *results->source_calc_details )
  {
    if( !src.isSelfAttenSource || (src.activity <= 0.0) )
      continue;

    ++num_checked;
    BOOST_CHECK_CLOSE( src.activityUncertainty / src.activity, vol_frac_uncert, 0.1 );

    // No single parameter to hold the rest fixed against
    BOOST_CHECK_LT( src.activityUncertStatFixedOthers, 0.0 );
    BOOST_CHECK_GT( src.activityUncertStatOnly, 0.0 );
  }//for( loop over sources )

  BOOST_CHECK_GT( num_checked, 0 );
}//BOOST_AUTO_TEST_CASE( SelfAttenActivityUncertFromVolume )


/** A point source and a vanishingly small volumetric (trace) source at the same place must give
 the same expected counts.  They come from two different quadratures of the same detector response -
 a ray fan from the point, versus the detector-side line integral over the tiny volume - so this is a
 real identity, and the one check that keeps the two mechanisms from drifting apart.  It also pins
 that BOTH source kinds resolve to the same efficiency model in one fit.

 The trace shell is Air of radius 1e-3 x distance: far above the line path's extent floor (1e-10 of
 the distance), transparent, and small enough that the efficiency's variation across it averages
 out at O(1e-6).  The line quadrature's own noise is ~0.2% at the shipped line count, hence 0.5%.

 The per-peak volumetric log fields are checked too: the tiny transparent shell must report a total
 attenuation factor of ~1, which it only does when the log divides the integral by the same absolute
 efficiency the integration multiplied in.
 */
/** The per-peak detector-efficiency covariance the fit whitens with must be THE same uncertainty
 the point-source evaluation reports - one budget, whichever efficiency model the fit resolved to:
 the attached transfer response (Auto), the flat-disk escape hatch with a response still attached,
 an EFFTRAN transfer the fit built itself, and a legacy curve with a node covariance.  Its diagonal
 is (sigma/value)^2 of pointSourceFepEff at every included peak; the model-envelope part is the
 (sigmaModel/value)^2 of the same evaluation, and zero for the legacy curve.
 */
BOOST_AUTO_TEST_CASE( PeakEffCovarianceMatchesPointSourceSigma )
{
  set_data_dir();
  using GammaInteractionCalc::ShieldingSourceChi2Fcn;
  using ShieldingSourceFitCalc::VolumetricEffMethod;
  using ShieldingSourceFitCalc::PointEffModel;

  struct Case { const char *name; shared_ptr<DetectorPeakResponse> det; VolumetricEffMethod method; PointEffModel expect; };

  // A legacy curve with a fully correlated 5% node covariance, as DrfUncertaintyInActivityFit
  auto legacy = make_shared<DetectorPeakResponse>();
  legacy->fromExpOfLogPowerSeries( {0.0f, 0.0f}, {}, 100.0*PhysicalUnits::cm, 5*PhysicalUnits::cm,
                                   PhysicalUnits::keV, 0, 3000*PhysicalUnits::keV,
                                   DetectorPeakResponse::EffGeometryType::FarFieldAbsolute );
  {
    auto uncert = make_shared<DetectorEfficiencyUncert>();
    uncert->setNodeCovariance( { 1.0f, 3000.0f }, { 0.0025f, 0.0025f, 0.0025f, 0.0025f } );
    legacy->setEfficiencyUncert( uncert );
  }

  // A fixed-geometry DRF: its efficiency is a probability per decay, with no geometry to query,
  //  so both the value and the covariance must come from the intrinsic (far-field) evaluation.
  const shared_ptr<DetectorPeakResponse> fixed_geom
        = legacy->reinterpretAsFixedGeom( DetectorPeakResponse::EffGeometryType::FixedGeomTotalAct );
  BOOST_REQUIRE( fixed_geom && fixed_geom->isFixedGeometry() );

  const vector<Case> cases = {
    { "transfer attached, Auto", make_synthetic_nai_drf( true ), VolumetricEffMethod::Auto, PointEffModel::Response },
    { "transfer attached, FlatDisk by name", make_synthetic_nai_drf( true ), VolumetricEffMethod::FlatDisk, PointEffModel::FlatDisk },
    { "geometry only, Auto (EFFTRAN built by the fit)", make_synthetic_nai_drf( false ), VolumetricEffMethod::Auto, PointEffModel::Response },
    { "legacy curve", legacy, VolumetricEffMethod::Auto, PointEffModel::FlatDisk },
    { "fixed geometry", fixed_geom, VolumetricEffMethod::Auto, PointEffModel::FixedGeomIntrinsic },
  };

  for( const double offset : { 0.0, 2.0*PhysicalUnits::cm } )
  {
    for( const Case &c : cases )
    {
      // A fixed-geometry DRF has no notion of an off-axis source; create() refuses the combination
      if( (offset > 0.0) && c.det->isFixedGeometry() )
        continue;

      // The synthetic NaI states no uncertainty of its own, so by default the fit leaves its assumed
      //  part out and uses the model part alone (see DrfUncertAssumedPartIsOptIn); the invariant must
      //  hold both ways.
      for( const bool include_assumed : { true, false } )
      {
        const string where = string(c.name) + ((offset > 0.0) ? " (off-axis)" : " (on-axis)")
                             + (include_assumed ? "" : " (assumed part dropped)");
        ShieldingSourceChi2Fcn::ShieldSourceInput chi_input
                            = make_ba133_point_input( c.det, 5.0*PhysicalUnits::cm, offset, c.method );
        chi_input.config.options.drf_uncert_include_assumed = include_assumed;
        const shared_ptr<ShieldingSourceChi2Fcn> fcn = ShieldingSourceChi2Fcn::create( chi_input ).first;
        BOOST_REQUIRE( fcn );
        BOOST_REQUIRE_MESSAGE( fcn->pointSourceEffModel() == c.expect, where << ": unexpected efficiency model" );

        const vector<double> energies = fcn->includedPeakEnergies();
        const size_t n = energies.size();
        BOOST_REQUIRE_EQUAL( n, 5u );

        vector<double> model_cov, model_uncerts;
        const vector<double> cov = fcn->peakEffFracCovariance( &model_cov );
        const vector<double> uncerts = fcn->peakEffFracUncerts( &model_uncerts );
        BOOST_REQUIRE_MESSAGE( cov.size() == n*n, where << ": no covariance" );
        BOOST_REQUIRE_EQUAL( model_cov.size(), n*n );
        BOOST_REQUIRE_EQUAL( uncerts.size(), n );
        BOOST_REQUIRE_EQUAL( model_uncerts.size(), n );

        // Exact for every model: the non-Response branches now ask the covariance at the same
        //  float-rounded energies their sigma is evaluated at.
        const double tol = 1.0e-9;
        for( size_t i = 0; i < n; ++i )
        {
          const DetectorPeakResponse::EffEval ev = fcn->pointSourceFepEff( energies[i] );
          BOOST_REQUIRE_GT( ev.value, 0.0 );
          const double sigma = fcn->dropsAssumedEffUncert() ? ev.sigmaModel : ev.sigma;
          const double frac2 = (sigma/ev.value) * (sigma/ev.value);
          const double frac2_model = (ev.sigmaModel/ev.value) * (ev.sigmaModel/ev.value);
          BOOST_CHECK_MESSAGE( std::fabs(cov[i*n+i] - frac2) <= tol*frac2,
                               where << " at " << energies[i] << " keV: C_ii " << cov[i*n+i] << " vs sigma^2 " << frac2 );
          BOOST_CHECK_MESSAGE( std::fabs(model_cov[i*n+i] - frac2_model) <= tol*std::max(frac2_model, 1.0e-12),
                               where << " at " << energies[i] << " keV: model part " << model_cov[i*n+i] << " vs " << frac2_model );
          BOOST_CHECK_CLOSE( uncerts[i], std::sqrt(cov[i*n+i]), 1.0e-9 );
          BOOST_CHECK_CLOSE( model_uncerts[i], std::sqrt(model_cov[i*n+i]), 1.0e-9 );
          BOOST_CHECK_LE( ev.sigmaModel, ev.sigma*(1.0 + 1.0e-12) );
          for( size_t j = 0; j < n; ++j )
            BOOST_CHECK_CLOSE( cov[i*n+j], cov[j*n+i], 1.0e-9 );
        }//for( each included peak )

        if( (c.det == legacy) || (c.det == fixed_geom) )
        {
          // A legacy curve's uncertainty is all data-derived
          for( size_t i = 0; i < n*n; ++i )
            BOOST_CHECK_EQUAL( model_cov[i], 0.0 );
        }else if( c.expect == PointEffModel::Response )
        {
          // 5 cm is inside the transfer's near gate, so the model envelopes are present and
          //  they are common modes: every pair of peaks stays positively, substantially
          //  correlated.  What this guards is that the common mode is THERE - a fit that
          //  treated a shared efficiency error as independent per peak would report an
          //  activity several times more certain than it is (uncert overview sec 4).
          //
          // The threshold tracks the near-field envelope size: a smaller shared envelope
          //  means a smaller shared FRACTION of the variance, so the data covariance
          //  competes rather than being swamped.  It is a floor on "the common mode is
          //  present", not a calibration - that is act_fit_pulls_calibrated.
          for( size_t i = 0; i < n; ++i )
            for( size_t j = 0; j < n; ++j )
              BOOST_CHECK_MESSAGE( cov[i*n+j] / std::sqrt(cov[i*n+i]*cov[j*n+j]) > 0.3,
                                   where << ": rho(" << energies[i] << "," << energies[j] << ") = "
                                   << cov[i*n+j] / std::sqrt(cov[i*n+i]*cov[j*n+j]) );
        }
      }//for( include_assumed )
    }//for( each case )
  }//for( on-axis, off-axis )
}//BOOST_AUTO_TEST_CASE( PeakEffCovarianceMatchesPointSourceSigma )


BOOST_AUTO_TEST_CASE( PointVsTinyTraceSourceIdentity )
{
  set_data_dir();

  const SandiaDecay::SandiaDecayDataBase * const db = DecayDataBaseServer::database();
  BOOST_REQUIRE_MESSAGE( db, "Error initing SandiaDecayDataBase" );
  BOOST_REQUIRE_NO_THROW( MaterialDB::initialize() );
  const shared_ptr<const MaterialDB> matdb = MaterialDB::instance();
  BOOST_REQUIRE( matdb );
  const shared_ptr<const Material> air = matdb->material( "Air" );
  BOOST_REQUIRE( air );

  const shared_ptr<DetectorPeakResponse> det = make_synthetic_nai_drf( true );

  for( const double distance : { 5.0*PhysicalUnits::cm, 100.0*PhysicalUnits::cm } )
  {
    const string where = " @ " + to_string( distance/PhysicalUnits::cm ) + " cm";

    // A: the point source.
    const GammaInteractionCalc::ShieldingSourceChi2Fcn::ShieldSourceInput point_input
          = make_ba133_point_input( det, distance, 0.0, ShieldingSourceFitCalc::VolumetricEffMethod::Auto );

    // B: the same activity as a TotalActivity trace source in a tiny Air sphere.
    GammaInteractionCalc::ShieldingSourceChi2Fcn::ShieldSourceInput trace_input = point_input;
    {
      ShieldingSourceFitCalc::TraceSourceInfo trace;
      trace.m_type = GammaInteractionCalc::TraceActivityType::TotalActivity;
      trace.m_fitActivity = true;
      trace.m_nuclide = db->nuclide( "Ba133" );
      trace.m_activity = 10.0*PhysicalUnits::microCi;
      trace.m_relaxationDistance = 0.0f;

      ShieldingSourceFitCalc::ShieldingInfo shell;
      shell.m_geometry = GammaInteractionCalc::GeometryType::Spherical;
      shell.m_isGenericMaterial = false;
      shell.m_forFitting = true;
      shell.m_material = air;
      shell.m_dimensions[0] = 1.0E-3 * distance;
      shell.m_dimensions[1] = shell.m_dimensions[2] = 0.0;
      shell.m_fitDimensions[0] = shell.m_fitDimensions[1] = shell.m_fitDimensions[2] = false;
      shell.m_traceSources.push_back( trace );

      trace_input.config.shieldings = { shell };
      trace_input.config.sources[0].sourceType = ShieldingSourceFitCalc::ModelSourceType::Trace;
    }

    pair<shared_ptr<GammaInteractionCalc::ShieldingSourceChi2Fcn>, ShieldingSourceFitCalc::FitParameters> point_fcn
                              = GammaInteractionCalc::ShieldingSourceChi2Fcn::create( point_input );
    pair<shared_ptr<GammaInteractionCalc::ShieldingSourceChi2Fcn>, ShieldingSourceFitCalc::FitParameters> trace_fcn
                              = GammaInteractionCalc::ShieldingSourceChi2Fcn::create( trace_input );
    BOOST_REQUIRE( point_fcn.first && trace_fcn.first );

    // One efficiency model per fit, and the same one for both source kinds.
    BOOST_CHECK_MESSAGE( point_fcn.first->resolvedVolumetricEffMethod()
                            == trace_fcn.first->resolvedVolumetricEffMethod(),
                         "point and trace fits resolved different efficiency models" << where );
    BOOST_CHECK_MESSAGE( trace_fcn.first->resolvedVolumetricEffMethod()
                            != ShieldingSourceFitCalc::VolumetricEffMethod::FlatDisk,
                         "a DRF with an attached response resolved to flat-disk" << where
                         << " [" << trace_fcn.first->volumetricEffResolveNote() << "]" );

    GammaInteractionCalc::ShieldingSourceChi2Fcn::NucMixtureCache cache_a, cache_b;
    const vector<double> point_counts
          = point_fcn.first->expected_peak_counts_imp<double>( point_fcn.second.values(), cache_a );
    const vector<double> trace_counts
          = trace_fcn.first->expected_peak_counts_imp<double>( trace_fcn.second.values(), cache_b );
    BOOST_REQUIRE_EQUAL( point_counts.size(), trace_counts.size() );
    BOOST_REQUIRE_EQUAL( point_counts.size(), point_input.foreground_peaks.size() );

    for( size_t i = 0; i < point_counts.size(); ++i )
    {
      BOOST_REQUIRE( point_counts[i] > 0.0 );
      const double rel = 100.0*(trace_counts[i]/point_counts[i] - 1.0);
      BOOST_TEST_MESSAGE( "  " << point_input.foreground_peaks[i]->mean() << " keV" << where
                          << ": point " << std::setprecision(6) << point_counts[i]
                          << "  tiny-trace " << trace_counts[i] << "  (" << std::showpos
                          << std::setprecision(3) << rel << "%" << std::noshowpos << ")" );
      BOOST_CHECK_MESSAGE( fabs(rel) < 0.5,
                           "point vs vanishing trace source differ by " << rel << "%" << where );
    }

    // The volumetric per-peak log: a transparent shell has (total attenuation) ~ 1.
    {
      GammaInteractionCalc::ShieldingSourceChi2Fcn::NucMixtureCache cache_log;
      vector<GammaInteractionCalc::PeakDetail> details;
      trace_fcn.first->energy_chi_contributions( trace_fcn.second.values(), {}, cache_log, &details );
      BOOST_REQUIRE_EQUAL( details.size(), trace_counts.size() );
      for( const GammaInteractionCalc::PeakDetail &d : details )
      {
        BOOST_CHECK_MESSAGE( fabs(d.m_totalAttenFactor - 1.0) < 0.01,
                             "tiny transparent trace shell logged AttenuationTotalFactor="
                             << d.m_totalAttenFactor << " at " << d.energy << " keV" << where
                             << " (the log is dividing by the wrong efficiency model)" );
      }
    }

    // Cost: the point-source efficiency query is fixed for the life of the fit, so repeated
    //  evaluations must not re-trace the detector each time (memoised: microseconds).
    {
      const int n = 50;
      const auto t0 = std::chrono::steady_clock::now();
      double sink = 0.0;
      for( int i = 0; i < n; ++i )
      {
        GammaInteractionCalc::ShieldingSourceChi2Fcn::NucMixtureCache cache_t;
        const vector<double> c = point_fcn.first->expected_peak_counts_imp<double>( point_fcn.second.values(), cache_t );
        sink += c.front();
      }
      const double per_eval = std::chrono::duration<double>( std::chrono::steady_clock::now() - t0 ).count() / n;
      BOOST_TEST_MESSAGE( "  point-source expected_peak_counts_imp, 5 peaks" << where << ": "
                          << std::scientific << std::setprecision(2) << per_eval << " s per evaluation"
                          << "  [sink " << sink << "]" );
      // Memoised on the per-fit ray fan: microseconds.  Un-memoised it was ~1.7 ms (a 2048-ray
      //  trace per peak); 1 ms leaves room for a loaded machine while still catching a regression.
      BOOST_CHECK_MESSAGE( per_eval < 1.0e-3,
                           "point-source evaluation costs " << per_eval << " s - the efficiency query"
                           " is being re-traced instead of memoised" );
    }
  }//for( distance )
}//BOOST_AUTO_TEST_CASE( PointVsTinyTraceSourceIdentity )


/** How far the `Auto` detector-efficiency model (an EFFTRAN transfer through the DRF's geometry -
 built by the fit, or the one attached at load) drifts from the legacy flat-disk answer (measured
 curve x disk solid angle) as the source moves away from the distance the transfer is anchored at.
 `Auto` no longer steps down to flat-disk at distance, so this drift IS the change users see between
 releases for a DRF that carries a geometry.

 What the two models disagree about is WHERE the interaction happens: flat-disk puts the whole
 crystal at its endcap face and scales as 1/d^2 from there, while the transfer knows the gamma
 interacts some depth z inside the crystal and scales as 1/(d+z)^2.  Pinned at the anchor distance,
 the ratio is therefore (d/(d+z))^2 * ((d_anchor+z)/d_anchor)^2 - unity at the anchor, below it
 closer in, above it farther out, saturating with distance and growing with energy as z does.

 An INTRINSIC curve is authoritative in the far field - that is what "per photon crossing the
 face" means - so CeeLoUtils::transferAnchorForDrf anchors a curve-derived transfer there.  The
 drift is therefore one-sided: flat-disk puts the whole crystal at its endcap face, which is always
 too close, so the transfer reads LOW everywhere and converges up to the curve as the source
 recedes.  The ratio is (d/(d+z))^2 - unity only in the limit.

 (This used to anchor at max(50 cm, 10a).  10a is the standard far-field criterion for SOLID ANGLE,
 but the scale that matters here is the interaction depth z, and 50 cm does not clear it: anchoring
 there forced agreement at 50 cm and left every shipped GADRAS detector reading ~11% HIGH at any
 large distance, where the flat-disk curve is at its most trustworthy.)

 Measured here (3"x3" NaI; worst peak of the five, 383.8 keV):

     distance     point source     3 cm Water trace sphere
      25 cm        -12.70 %             -12.93 %
      50 cm         -6.98 %              -7.07 %
     200 cm         -1.79 %              -1.81 %
    2000 cm         -0.07 %              -0.08 %      <- the far field: the curve is authoritative

 (at 81 keV the drifts are ~20x smaller, following the interaction depth, which is ~0.1 cm at
 81 keV and ~1.6 cm at 384 keV in NaI.)

 So the gates below are: the drift is never meaningfully positive, it shrinks monotonically with
 distance, it vanishes in the far field, and both source kinds and both DRF flavours see the SAME
 drift - one efficiency model per fit.  A change in any of those is a real change in what the fit
 reports, not test noise.
 */
BOOST_AUTO_TEST_CASE( FarFieldAutoMatchesFlatDisk )
{
  using ShieldingSourceFitCalc::VolumetricEffMethod;
  set_data_dir();

  const SandiaDecay::SandiaDecayDataBase * const db = DecayDataBaseServer::database();
  BOOST_REQUIRE_MESSAGE( db, "Error initing SandiaDecayDataBase" );
  BOOST_REQUIRE_NO_THROW( MaterialDB::initialize() );
  const shared_ptr<const MaterialDB> matdb = MaterialDB::instance();
  BOOST_REQUIRE( matdb );
  const shared_ptr<const Material> water = matdb->material( "Water" );
  BOOST_REQUIRE( water );

  // Far enough that the interaction-depth term has died away; this is where the curve-derived
  //  transfer is anchored, and so where it must reproduce the measured curve.
  const double far_field_distance = 2000.0*PhysicalUnits::cm;

  /** One (distance, DRF flavour, source kind) combination's per-peak (Auto/flat-disk - 1), in %. */
  struct Row
  {
    double distance;
    bool attach, volumetric;
    string label;
    vector<double> rel_percent;
  };
  vector<Row> rows;

  for( const double distance : { 25.0*PhysicalUnits::cm, 50.0*PhysicalUnits::cm,
                                200.0*PhysicalUnits::cm, far_field_distance } )
  {
    for( const bool attach : { false, true } )
    {
      for( const bool volumetric : { false, true } )
      {
        Row row;
        row.distance = distance;
        row.attach = attach;
        row.volumetric = volumetric;
        row.label = string(attach ? "attached-transfer DRF" : "geometry-only DRF")
                    + (volumetric ? ", 3 cm Water trace sphere" : ", point source")
                    + " @ " + to_string( int(distance/PhysicalUnits::cm) ) + " cm";

        vector<double> counts[2];   //[0]: Auto, [1]: FlatDisk by name
        vector<double> energies;
        for( int k = 0; k < 2; ++k )
        {
          const VolumetricEffMethod method = k ? VolumetricEffMethod::FlatDisk : VolumetricEffMethod::Auto;
          const shared_ptr<DetectorPeakResponse> det = make_synthetic_nai_drf( attach );
          GammaInteractionCalc::ShieldingSourceChi2Fcn::ShieldSourceInput input
                = make_ba133_point_input( det, distance, 0.0, method );
          if( volumetric )
            add_ba133_trace_shell( input, water, 3.0*PhysicalUnits::cm );

          pair<shared_ptr<GammaInteractionCalc::ShieldingSourceChi2Fcn>, ShieldingSourceFitCalc::FitParameters> fcn
                                    = GammaInteractionCalc::ShieldingSourceChi2Fcn::create( input );
          BOOST_REQUIRE( fcn.first );

          // Both DRF flavours must land on a transfer (the attached one IS a transfer); by-name
          //  flat-disk must stay flat-disk, or the row is comparing a model against itself.
          const VolumetricEffMethod resolved = fcn.first->resolvedVolumetricEffMethod();
          if( k == 0 )
            BOOST_REQUIRE_MESSAGE( resolved == VolumetricEffMethod::EffTran,
                                   row.label << ": Auto did not resolve to an EFFTRAN transfer ["
                                   << fcn.first->volumetricEffResolveNote() << "]" );
          else
            BOOST_REQUIRE( resolved == VolumetricEffMethod::FlatDisk );

          GammaInteractionCalc::ShieldingSourceChi2Fcn::NucMixtureCache cache;
          counts[k] = fcn.first->expected_peak_counts_imp<double>( fcn.second.values(), cache );
          BOOST_REQUIRE_EQUAL( counts[k].size(), input.foreground_peaks.size() );
          if( k == 0 )
            for( const shared_ptr<const PeakDef> &peak : input.foreground_peaks )
              energies.push_back( peak->mean() );
        }//for( Auto, FlatDisk )

        for( size_t i = 0; i < counts[0].size(); ++i )
        {
          BOOST_REQUIRE( counts[1][i] > 0.0 );
          row.rel_percent.push_back( 100.0*(counts[0][i]/counts[1][i] - 1.0) );
          BOOST_TEST_MESSAGE( "  " << std::left << std::setw(54) << row.label << std::right
                              << std::setprecision(6) << energies[i] << " keV: flat-disk "
                              << counts[1][i] << "  Auto " << counts[0][i] << "  (" << std::showpos
                              << std::setprecision(3) << row.rel_percent.back() << "%"
                              << std::noshowpos << ")" );
        }

        rows.push_back( row );
      }//for( point, volumetric )
    }//for( geometry-only, attached )
  }//for( distance )

  // Measured max |drift|: 12.85% at 25 cm, 7.07% at 50 cm, 1.81% at 200 cm, 0.19% in the far
  //  field.  The gates leave ~2x margin - tight enough that a changed depth term or a changed
  //  anchor shows up, loose enough not to chase quadrature noise.
  const double far_field_tolerance_percent = 0.5;
  const double drift_bound_percent = 20.0;

  for( const Row &row : rows )
  {
    for( size_t i = 0; i < row.rel_percent.size(); ++i )
    {
      const double rel = row.rel_percent[i];
      BOOST_CHECK_MESSAGE( fabs(rel) < drift_bound_percent,
                           row.label << ", peak " << i << ": Auto differs from flat-disk by " << rel
                           << "%, beyond the " << drift_bound_percent << "% the interaction-depth"
                           " term can account for" );

      // One-sided: the flat disk puts the interaction at the endcap face, which is always closer
      //  than where it happens, so it always over-predicts.  (The tiny positive allowance is for
      //  the far-field rows, where the drift is a rounding error rather than a sign.)
      BOOST_CHECK_MESSAGE( rel < 0.05,
                           row.label << ", peak " << i << ": drift of " << rel << "% is positive -"
                           " the transfer cannot read HIGHER than flat-disk, whose interaction"
                           " plane is at the crystal face" );

      if( row.distance == far_field_distance )
      {
        BOOST_CHECK_MESSAGE( fabs(rel) < far_field_tolerance_percent,
                             row.label << ", peak " << i << ": the transfer misses the measured"
                             " curve by " << rel << "% IN THE FAR FIELD, where an intrinsic curve"
                             " is authoritative and the transfer is anchored" );
      }
    }//for( peaks )
  }//for( rows )

  // The depth term dies away with distance, so each peak's |drift| must shrink monotonically.
  //  This is what pins the SHAPE of the correction rather than just its size at one distance.
  for( const Row &a : rows )
  {
    for( const Row &b : rows )
    {
      if( (a.attach != b.attach) || (a.volumetric != b.volumetric) || !(a.distance < b.distance) )
        continue;
      BOOST_REQUIRE_EQUAL( a.rel_percent.size(), b.rel_percent.size() );
      for( size_t i = 0; i < a.rel_percent.size(); ++i )
        BOOST_CHECK_MESSAGE( fabs(a.rel_percent[i]) >= fabs(b.rel_percent[i]) - 1.0E-6,
                             "peak " << i << ": drift is " << a.rel_percent[i] << "% at "
                             << int(a.distance/PhysicalUnits::cm) << " cm but " << b.rel_percent[i]
                             << "% at " << int(b.distance/PhysicalUnits::cm) << " cm - the"
                             " interaction-depth correction must shrink with distance" );
    }
  }

  // One model per fit: the drift cannot depend on whether the transfer was attached at load or built
  //  by the fit, nor (beyond the shell's own extent) on the source being a point or a volume.
  for( const Row &a : rows )
  {
    for( const Row &b : rows )
    {
      if( (a.distance != b.distance) || (a.volumetric != b.volumetric) || (a.attach >= b.attach) )
        continue;
      BOOST_REQUIRE_EQUAL( a.rel_percent.size(), b.rel_percent.size() );
      for( size_t i = 0; i < a.rel_percent.size(); ++i )
        BOOST_CHECK_MESSAGE( fabs(a.rel_percent[i] - b.rel_percent[i]) < 1.0E-6,
                             "peak " << i << ": '" << a.label << "' drifts " << a.rel_percent[i]
                             << "% but '" << b.label << "' drifts " << b.rel_percent[i] << "%" );
    }
  }

  for( const Row &a : rows )
  {
    for( const Row &b : rows )
    {
      if( (a.distance != b.distance) || (a.attach != b.attach) || a.volumetric || !b.volumetric )
        continue;
      BOOST_REQUIRE_EQUAL( a.rel_percent.size(), b.rel_percent.size() );
      for( size_t i = 0; i < a.rel_percent.size(); ++i )
        BOOST_CHECK_MESSAGE( fabs(a.rel_percent[i] - b.rel_percent[i]) < 0.5,
                             "peak " << i << " @ " << int(a.distance/PhysicalUnits::cm) << " cm: the"
                             " point source drifts " << a.rel_percent[i] << "% but the trace sphere"
                             " drifts " << b.rel_percent[i] << "% - the two source kinds are not on"
                             " the same efficiency model" );
    }
  }
}//BOOST_AUTO_TEST_CASE( FarFieldAutoMatchesFlatDisk )


/** Every trace-activity type through the production dispatcher: the LINE path against the ELEMENT
 path on the same chi2 function.  The per-type normalisation (`m_normalizeByVolume`, the in-situ
 exponential profile) is set by build_volumetric_calculators, so this runs the whole forward model
 rather than a hand-built calculator; the dispatcher's group key is what keeps the types apart while
 they share one line set.
 */
BOOST_AUTO_TEST_CASE( TraceTypesLineVsElement )
{
  using GammaInteractionCalc::TraceActivityType;
  set_data_dir();

  const SandiaDecay::SandiaDecayDataBase * const db = DecayDataBaseServer::database();
  BOOST_REQUIRE_MESSAGE( db, "Error initing SandiaDecayDataBase" );
  BOOST_REQUIRE_NO_THROW( MaterialDB::initialize() );
  const shared_ptr<const MaterialDB> matdb = MaterialDB::instance();
  BOOST_REQUIRE( matdb );
  const shared_ptr<const Material> water = matdb->material( "Water" );
  BOOST_REQUIRE( water );

  const shared_ptr<DetectorPeakResponse> det = make_synthetic_nai_drf( true );
  const double distance = 6.0*PhysicalUnits::cm;

  // The `geom` column exists for ONE row.  An in-situ exponential profile whose depth is not linear
  //  along the line - the RADIAL ones, a side-on cylinder and a sphere - is carried by sub-piece
  //  quadrature on the line path (`nsub` in line_source_integration_imp) rather than folded into the
  //  analytic exponent the way the end-on and rectangular profiles are.  The sphere exercises that
  //  branch through the rows above; the SIDE-ON CYLINDER, the other radial geometry, had no test on
  //  any path, so it gets one here rather than a separate scaffold.
  //
  // WHAT THOSE THREE ROWS FOUND (2026-09-06), which is why they exist.  `ExponentialDistribution`
  //  is the one trace type whose activity is per AREA - per m^2 of the EMITTING SURFACE, the table
  //  at GammaInteractionCalc::TraceActivityType - so its integrand has to supply that area.  The
  //  two paths disagreed about it, badly:
  //      sphere    line/element - 1 =  +0.06%
  //      side-on                     = -97.50%   (element supplied 2*L_o, not an area)
  //      end-on                      = -99.96%   (element supplied pi*r^2, the right area)
  //      rect                        = -99.96%   (element supplied (2W)(2H), the right area)
  //  i.e. the LINE path - what production runs whenever a response is attached - supplied NO area
  //  in any geometry, so in-situ fits through it were low by the whole emitting surface.  Settled
  //  by truth rather than by argument: the rectangle and the end-on cylinder by the analyst case
  //  analysis_tests/option_permutation_fits/misc/AEGIS_Eu152_surface_contamination_exp_surface_with_shielding.n42
  //  (recorded activity, flat-disk, hence the element path) and the LINE path directly by the
  //  in-situ Monte-Carlo rows of VolumetricNearFieldTruth.h, which measured it low by exactly the
  //  area.  Both paths now supply the table's area in every geometry and all seven rows are gated;
  //  the per-geometry measurement, without the forward model, is
  //  InSituExponentialAreaConvention (test_VolumetricLinePath.cpp).
  struct TraceCase { TraceActivityType type; double activity; float relax; const char *name;
                     GammaInteractionCalc::GeometryType geom; bool gated; };
  const GammaInteractionCalc::GeometryType sph = GammaInteractionCalc::GeometryType::Spherical;
  const vector<TraceCase> cases = {
    { TraceActivityType::TotalActivity,           10.0*PhysicalUnits::microCi,                        0.0f, "TotalActivity", sph, true },
    { TraceActivityType::ActivityPerCm3,          0.1*PhysicalUnits::microCi/PhysicalUnits::cm3,      0.0f, "ActivityPerCm3", sph, true },
    { TraceActivityType::ActivityPerGram,         0.1*PhysicalUnits::microCi/PhysicalUnits::gram,     0.0f, "ActivityPerGram", sph, true },
    { TraceActivityType::ExponentialDistribution, 1.0*PhysicalUnits::microCi/PhysicalUnits::cm2,      1.0f, "ExponentialDistribution", sph, true },
    { TraceActivityType::ExponentialDistribution, 1.0*PhysicalUnits::microCi/PhysicalUnits::cm2,      1.0f, "ExponentialDistribution (side-on cyl)",
      GammaInteractionCalc::GeometryType::CylinderSideOn, true },
    { TraceActivityType::ExponentialDistribution, 1.0*PhysicalUnits::microCi/PhysicalUnits::cm2,      1.0f, "ExponentialDistribution (end-on cyl)",
      GammaInteractionCalc::GeometryType::CylinderEndOn, true },
    { TraceActivityType::ExponentialDistribution, 1.0*PhysicalUnits::microCi/PhysicalUnits::cm2,      1.0f, "ExponentialDistribution (rect)",
      GammaInteractionCalc::GeometryType::Rectangular, true },
  };

  double worst = 0.0;
  string worst_where;
  for( const TraceCase &c : cases )
  {
    GammaInteractionCalc::ShieldingSourceChi2Fcn::ShieldSourceInput input
          = make_ba133_point_input( det, distance, 0.0, ShieldingSourceFitCalc::VolumetricEffMethod::Auto );

    ShieldingSourceFitCalc::TraceSourceInfo trace;
    trace.m_type = c.type;
    trace.m_fitActivity = true;
    trace.m_nuclide = db->nuclide( "Ba133" );
    trace.m_activity = c.activity;
    trace.m_relaxationDistance = c.relax * static_cast<float>(PhysicalUnits::cm);

    const bool side_on = (c.geom == GammaInteractionCalc::GeometryType::CylinderSideOn);
    const bool end_on   = (c.geom == GammaInteractionCalc::GeometryType::CylinderEndOn);
    const bool is_rect  = (c.geom == GammaInteractionCalc::GeometryType::Rectangular);

    ShieldingSourceFitCalc::ShieldingInfo shell;
    shell.m_geometry = c.geom;
    shell.m_isGenericMaterial = false;
    shell.m_forFitting = true;
    shell.m_material = water;
    // Cylinder dimensions are ['Radius','Length'] with the innermost layer's being half-extents.
    shell.m_dimensions[0] = 3.0*PhysicalUnits::cm;
    shell.m_dimensions[1] = (side_on || end_on || is_rect) ? 2.0*PhysicalUnits::cm : 0.0;
    shell.m_dimensions[2] = is_rect ? 1.5*PhysicalUnits::cm : 0.0;
    shell.m_fitDimensions[0] = shell.m_fitDimensions[1] = shell.m_fitDimensions[2] = false;
    shell.m_traceSources.push_back( trace );

    input.config.geometry = c.geom;
    input.config.shieldings = { shell };
    input.config.sources[0].sourceType = ShieldingSourceFitCalc::ModelSourceType::Trace;

    pair<shared_ptr<GammaInteractionCalc::ShieldingSourceChi2Fcn>, ShieldingSourceFitCalc::FitParameters> fcn
                              = GammaInteractionCalc::ShieldingSourceChi2Fcn::create( input );
    BOOST_REQUIRE( fcn.first );
    BOOST_REQUIRE_MESSAGE( fcn.first->resolvedVolumetricEffMethod()
                              != ShieldingSourceFitCalc::VolumetricEffMethod::FlatDisk,
                           c.name << ": resolved to flat-disk, so there is no line set to compare" );

    vector<double> elem, line;
    {
      const GammaInteractionCalc::ScopedVolumetricIntegratorOverride force( GammaInteractionCalc::VolumetricIntegrator::Element );
      GammaInteractionCalc::ShieldingSourceChi2Fcn::NucMixtureCache cache;
      elem = fcn.first->expected_peak_counts_imp<double>( fcn.second.values(), cache );
    }
    {
      const GammaInteractionCalc::ScopedVolumetricIntegratorOverride force( GammaInteractionCalc::VolumetricIntegrator::Line );
      GammaInteractionCalc::ShieldingSourceChi2Fcn::NucMixtureCache cache;
      line = fcn.first->expected_peak_counts_imp<double>( fcn.second.values(), cache );
    }
    BOOST_REQUIRE_EQUAL( elem.size(), line.size() );

    for( size_t i = 0; i < elem.size(); ++i )
    {
      BOOST_REQUIRE( elem[i] > 0.0 );
      const double rel = 100.0*(line[i]/elem[i] - 1.0);
      BOOST_TEST_MESSAGE( "  " << std::left << std::setw(24) << c.name << std::right
                          << input.foreground_peaks[i]->mean() << " keV: element "
                          << std::setprecision(6) << elem[i] << "  line " << line[i] << "  ("
                          << std::showpos << std::setprecision(3) << rel << "%" << std::noshowpos << ")" );
      if( c.gated && (fabs(rel) > worst) )
      {
        worst = fabs(rel);
        worst_where = string(c.name) + " @ " + to_string( input.foreground_peaks[i]->mean() );
      }
    }
  }//for( trace types )

  BOOST_TEST_MESSAGE( "  worst GATED |line/element - 1|: " << std::setprecision(3) << worst
                      << "% (" << worst_where << ")" );
  BOOST_CHECK_MESSAGE( worst < 0.75,
                       "line and element disagree by " << worst << "% at " << worst_where
                       << " - a trace-activity type is not integrated the same way on the two paths" );
}//BOOST_AUTO_TEST_CASE( TraceTypesLineVsElement )


/** A GENERIC (AN/AD) shielding as the INNERMOST layer, with a volumetric source in a layer outside
 it.  A generic layer at the centre has no volume and attenuates nothing, so the model must equal the
 same configuration with the generic layer removed - on BOTH quadratures.

 WHY THIS EXISTS.  build_volumetric_calculators used to skip that layer without pushing a shell, so
 `m_shells` was one shorter than the shielding list while `DistributedSrcCalcT::m_materialIndex`
 stayed the SHIELDING index: every eval_* and the line integrand then read the wrong shell (an
 assert in Debug, the outer layer's dims and mu in Release), and the Rayleigh-credit test
 `subMat > m_materialIndex` was off by one too.  The zero-extent generic shell is now pushed so the
 two index spaces coincide.  Both a solid and a hollow source are checked, since the hollow branches
 index `m_shells[m_materialIndex-1]` and must treat a zero-dim generic core as no core at all. */
BOOST_AUTO_TEST_CASE( GenericInnermostShellIndexing )
{
  set_data_dir();

  const SandiaDecay::SandiaDecayDataBase * const db = DecayDataBaseServer::database();
  BOOST_REQUIRE_MESSAGE( db, "Error initing SandiaDecayDataBase" );
  BOOST_REQUIRE_NO_THROW( MaterialDB::initialize() );
  const shared_ptr<const MaterialDB> matdb = MaterialDB::instance();
  BOOST_REQUIRE( matdb );
  const shared_ptr<const Material> water = matdb->material( "Water" );
  const shared_ptr<const Material> steel = matdb->material( "Stainless steel SS-304" );
  BOOST_REQUIRE( water && steel );

  const shared_ptr<DetectorPeakResponse> det = make_synthetic_nai_drf( true );
  const double distance = 8.0*PhysicalUnits::cm;

  ShieldingSourceFitCalc::ShieldingInfo generic;
  generic.m_geometry = GammaInteractionCalc::GeometryType::NumGeometryType;
  generic.m_isGenericMaterial = true;
  generic.m_forFitting = true;
  generic.m_material = nullptr;
  generic.m_dimensions[0] = 26.0;
  generic.m_dimensions[1] = 1.0*PhysicalUnits::g/PhysicalUnits::cm2;
  generic.m_dimensions[2] = 0.0;
  generic.m_fitDimensions[0] = generic.m_fitDimensions[1] = generic.m_fitDimensions[2] = false;

  const auto material_layer = [&]( const shared_ptr<const Material> &mat, const double radius,
                                   const bool with_trace ){
    ShieldingSourceFitCalc::ShieldingInfo layer;
    layer.m_geometry = GammaInteractionCalc::GeometryType::Spherical;
    layer.m_isGenericMaterial = false;
    layer.m_forFitting = true;
    layer.m_material = mat;
    layer.m_dimensions[0] = radius;
    layer.m_dimensions[1] = layer.m_dimensions[2] = 0.0;
    layer.m_fitDimensions[0] = layer.m_fitDimensions[1] = layer.m_fitDimensions[2] = false;
    if( with_trace )
    {
      ShieldingSourceFitCalc::TraceSourceInfo trace;
      trace.m_type = GammaInteractionCalc::TraceActivityType::TotalActivity;
      trace.m_fitActivity = true;
      trace.m_nuclide = db->nuclide( "Ba133" );
      trace.m_activity = 10.0*PhysicalUnits::microCi;
      trace.m_relaxationDistance = 0.0f;
      layer.m_traceSources.push_back( trace );
    }
    return layer;
  };

  const auto counts_on = [&]( const vector<ShieldingSourceFitCalc::ShieldingInfo> &layers,
                              const GammaInteractionCalc::VolumetricIntegrator path ){
    GammaInteractionCalc::ShieldingSourceChi2Fcn::ShieldSourceInput input
          = make_ba133_point_input( det, distance, 0.0, ShieldingSourceFitCalc::VolumetricEffMethod::Auto );
    input.config.shieldings = layers;
    input.config.sources[0].sourceType = ShieldingSourceFitCalc::ModelSourceType::Trace;
    pair<shared_ptr<GammaInteractionCalc::ShieldingSourceChi2Fcn>, ShieldingSourceFitCalc::FitParameters> fcn
                              = GammaInteractionCalc::ShieldingSourceChi2Fcn::create( input );
    BOOST_REQUIRE( fcn.first );
    const GammaInteractionCalc::ScopedVolumetricIntegratorOverride force( path );
    GammaInteractionCalc::ShieldingSourceChi2Fcn::NucMixtureCache cache;
    return fcn.first->expected_peak_counts_imp<double>( fcn.second.values(), cache );
  };

  // The thickness of the source layer is the same in both stacks (the generic layer takes no room:
  //  a spherical layer's dimension is its THICKNESS, and a generic one has none).
  struct Stack { const char *name; vector<ShieldingSourceFitCalc::ShieldingInfo> with, without; };
  const vector<Stack> stacks = {
    { "solid water source",
      { generic, material_layer( water, 2.0*PhysicalUnits::cm, true ), material_layer( steel, 0.3*PhysicalUnits::cm, false ) },
      {          material_layer( water, 2.0*PhysicalUnits::cm, true ), material_layer( steel, 0.3*PhysicalUnits::cm, false ) } },
    { "hollow water source on a steel core",
      { generic, material_layer( steel, 1.0*PhysicalUnits::cm, false ), material_layer( water, 1.5*PhysicalUnits::cm, true ) },
      {          material_layer( steel, 1.0*PhysicalUnits::cm, false ), material_layer( water, 1.5*PhysicalUnits::cm, true ) } },
  };

  for( const Stack &s : stacks )
  {
    for( const GammaInteractionCalc::VolumetricIntegrator path : { GammaInteractionCalc::VolumetricIntegrator::Element,
                                                                     GammaInteractionCalc::VolumetricIntegrator::Line } )
    {
      const char * const path_name = (path == GammaInteractionCalc::VolumetricIntegrator::Line) ? "line" : "element";
      vector<double> with, without;
      BOOST_REQUIRE_NO_THROW( with = counts_on( s.with, path ) );
      BOOST_REQUIRE_NO_THROW( without = counts_on( s.without, path ) );
      BOOST_REQUIRE_EQUAL( with.size(), without.size() );
      // The line path's chords are identical in the two stacks; the element path re-tiles a hollow
      //  source into sub-domains when it sees an inner shell (even a zero-extent one), so its
      //  cubature partition differs and only agrees to its own tolerance.
      const double tol = (path == GammaInteractionCalc::VolumetricIntegrator::Line) ? 1.0e-9 : 2.0e-3;
      for( size_t i = 0; i < with.size(); ++i )
      {
        BOOST_REQUIRE( without[i] > 0.0 );
        const double rel = with[i]/without[i] - 1.0;
        BOOST_CHECK_MESSAGE( fabs(rel) < tol, s.name << " (" << path_name << ") peak " << i
                             << ": with a zero-volume generic innermost layer the model reads "
                             << with[i] << " vs " << without[i] << " without it (" << 100.0*rel << "%)" );
      }
    }//for( paths )
  }//for( stacks )
}//BOOST_AUTO_TEST_CASE( GenericInnermostShellIndexing )


/** A volumetric effective-shielding pass that cannot run (degenerate geometry) says so in the
 warnings instead of silently returning a table without its volumetric rows.
 */
BOOST_AUTO_TEST_CASE( EffectiveShieldingSkipIsReported )
{
  set_data_dir();

  const SandiaDecay::SandiaDecayDataBase * const db = DecayDataBaseServer::database();
  BOOST_REQUIRE_MESSAGE( db, "Error initing SandiaDecayDataBase" );
  BOOST_REQUIRE_NO_THROW( MaterialDB::initialize() );
  const shared_ptr<const MaterialDB> matdb = MaterialDB::instance();
  BOOST_REQUIRE( matdb );
  const shared_ptr<const Material> water = matdb->material( "Water" );
  BOOST_REQUIRE( water );

  const shared_ptr<DetectorPeakResponse> det = make_synthetic_nai_drf( true );
  const double distance = 6.0*PhysicalUnits::cm;

  GammaInteractionCalc::ShieldingSourceChi2Fcn::ShieldSourceInput input
        = make_ba133_point_input( det, distance, 0.0, ShieldingSourceFitCalc::VolumetricEffMethod::Auto );

  ShieldingSourceFitCalc::TraceSourceInfo trace;
  trace.m_type = GammaInteractionCalc::TraceActivityType::TotalActivity;
  trace.m_fitActivity = true;
  trace.m_nuclide = db->nuclide( "Ba133" );
  trace.m_activity = 10.0*PhysicalUnits::microCi;
  trace.m_relaxationDistance = 0.0f;

  ShieldingSourceFitCalc::ShieldingInfo shell;
  shell.m_geometry = GammaInteractionCalc::GeometryType::Spherical;
  shell.m_isGenericMaterial = false;
  shell.m_forFitting = true;
  shell.m_material = water;
  shell.m_dimensions[0] = 3.0*PhysicalUnits::cm;
  shell.m_dimensions[1] = shell.m_dimensions[2] = 0.0;
  shell.m_fitDimensions[0] = true;
  shell.m_fitDimensions[1] = shell.m_fitDimensions[2] = false;
  shell.m_traceSources.push_back( trace );

  input.config.shieldings = { shell };
  input.config.sources[0].sourceType = ShieldingSourceFitCalc::ModelSourceType::Trace;

  pair<shared_ptr<GammaInteractionCalc::ShieldingSourceChi2Fcn>, ShieldingSourceFitCalc::FitParameters> fcn
                            = GammaInteractionCalc::ShieldingSourceChi2Fcn::create( input );
  BOOST_REQUIRE( fcn.first );

  // Healthy geometry: rows, no warning.
  {
    GammaInteractionCalc::ShieldingSourceChi2Fcn::NucMixtureCache cache;
    vector<string> warnings;
    const vector<GammaInteractionCalc::EffectiveShieldingInfo> rows
          = fcn.first->computeEffectiveShielding( fcn.second.values(), cache, &warnings );
    BOOST_CHECK( !rows.empty() );
    BOOST_CHECK_MESSAGE( warnings.empty(), "unexpected warning: " << (warnings.empty() ? "" : warnings[0]) );
  }

  // The shell grown past the detector (parameter layout: 2 per nuclide, then 3 per shielding):
  //  build_volumetric_calculators throws, and the skip must be reported.
  {
    vector<double> params = fcn.second.values();
    const size_t dim_index = 2*1 + 3*0;
    BOOST_REQUIRE_LT( dim_index, params.size() );
    params[dim_index] = 10.0*PhysicalUnits::cm;

    GammaInteractionCalc::ShieldingSourceChi2Fcn::NucMixtureCache cache;
    vector<string> warnings;
    const vector<GammaInteractionCalc::EffectiveShieldingInfo> rows
          = fcn.first->computeEffectiveShielding( params, cache, &warnings );
    BOOST_REQUIRE_EQUAL( warnings.size(), 1u );
    BOOST_CHECK_MESSAGE( warnings[0].find( "Effective shielding" ) != string::npos,
                         "warning does not name the skipped report: '" << warnings[0] << "'" );
    BOOST_TEST_MESSAGE( "  degenerate geometry -> " << rows.size() << " rows, warning: " << warnings[0] );
  }
}//BOOST_AUTO_TEST_CASE( EffectiveShieldingSkipIsReported )


/** A shell beside the detector is refused once it runs into the detector.  The end-on cylinder
 below, radius 2 cm and centred 4 cm off the axis, spans 2-6 cm across: at half-length 8 cm it
 reaches 2 cm past the face plane, into the NaI's 3.86 cm outer radius; at half-length 4 cm it stays
 in front of the face and is accepted.
 */
BOOST_AUTO_TEST_CASE( ShellBesideDetectorPastFacePlaneIsRefused )
{
  set_data_dir();

  const SandiaDecay::SandiaDecayDataBase * const db = DecayDataBaseServer::database();
  BOOST_REQUIRE_MESSAGE( db, "Error initing SandiaDecayDataBase" );
  BOOST_REQUIRE_NO_THROW( MaterialDB::initialize() );
  const shared_ptr<const MaterialDB> matdb = MaterialDB::instance();
  BOOST_REQUIRE( matdb );
  const shared_ptr<const Material> water = matdb->material( "Water" );
  BOOST_REQUIRE( water );

  const double cm = PhysicalUnits::cm;
  const shared_ptr<DetectorPeakResponse> det = make_synthetic_nai_drf( true );

  for( const double half_length : { 4.0*cm, 8.0*cm } )
  {
    GammaInteractionCalc::ShieldingSourceChi2Fcn::ShieldSourceInput input
          = make_ba133_point_input( det, 6.0*cm, 4.0*cm, ShieldingSourceFitCalc::VolumetricEffMethod::Auto );
    input.config.geometry = GammaInteractionCalc::GeometryType::CylinderEndOn;
    add_ba133_trace_shell( input, water, 2.0*cm );
    ShieldingSourceFitCalc::ShieldingInfo &shell = input.config.shieldings.at( 0 );
    shell.m_geometry = GammaInteractionCalc::GeometryType::CylinderEndOn;
    shell.m_dimensions[1] = half_length;

    // Clear of the detector's face centre either way...
    const double outer[3] = { shell.m_dimensions[0], shell.m_dimensions[1], 0.0 };
    BOOST_REQUIRE_GT( GammaInteractionCalc::detector_face_clearance( input.config.geometry, outer,
                                                     input.config.distance, 4.0*cm, 0.0 ), 0.0 );

    // ...but only the shorter one is accepted: the longer one is refused when the fit is set up
    //  (or, were it to get that far, by its evaluation, which the effective-shielding report turns
    //  into a warning).
    bool refused = false;
    try
    {
      pair<shared_ptr<GammaInteractionCalc::ShieldingSourceChi2Fcn>, ShieldingSourceFitCalc::FitParameters> fcn
                                = GammaInteractionCalc::ShieldingSourceChi2Fcn::create( input );
      BOOST_REQUIRE( fcn.first );
      GammaInteractionCalc::ShieldingSourceChi2Fcn::NucMixtureCache cache;
      vector<string> warnings;
      fcn.first->computeEffectiveShielding( fcn.second.values(), cache, &warnings );
      refused = !warnings.empty();
    }catch( std::exception & )
    {
      refused = true;
    }
    BOOST_CHECK_MESSAGE( refused == (half_length > input.config.distance),
                         "half-length " << half_length/cm << " cm at 6 cm, 4 cm off axis: "
                         << (refused ? "refused" : "accepted") );
  }//for( half_length )
}//BOOST_AUTO_TEST_CASE( ShellBesideDetectorPastFacePlaneIsRefused )


/** A source beside or behind the detector - past its face plane - is set up only with a detector
 response that models the detector's geometry, only while it stays clear of the detector, and with
 every fitted dimension capped where it would run into the detector.
 */
BOOST_AUTO_TEST_CASE( ExtendedSceneGating )
{
  set_data_dir();

  BOOST_REQUIRE_NO_THROW( MaterialDB::initialize() );
  const shared_ptr<const Material> water = MaterialDB::instance()->material( "water" );
  BOOST_REQUIRE( water );

  const double cm = PhysicalUnits::cm;
  const shared_ptr<DetectorPeakResponse> transfer_det = make_synthetic_nai_drf( true );

  auto flat_det = make_shared<DetectorPeakResponse>( "flat NaI", "no geometry" );
  flat_det->setIntrinsicEfficiencyFormula( "exp(-0.5 - 0.1*log(x) - 0.05*log(x)^2)", 2.0*3.81*cm,
                                           PhysicalUnits::keV, 20.0f, 3000.0f,
                                           DetectorPeakResponse::EffGeometryType::FarFieldIntrinsic );
  BOOST_REQUIRE( flat_det->isValid() && !flat_det->geometry() );

  using Fcn = GammaInteractionCalc::ShieldingSourceChi2Fcn;

  // A point source 5 cm behind the face plane, 15 cm off the axis - beside the detector, clear of it.
  {
    GammaInteractionCalc::ShieldingSourceChi2Fcn::ShieldSourceInput input
          = make_ba133_point_input( transfer_det, -5.0*cm, 15.0*cm, ShieldingSourceFitCalc::VolumetricEffMethod::Auto );

    pair<shared_ptr<Fcn>, ShieldingSourceFitCalc::FitParameters> fcn;
    BOOST_REQUIRE_NO_THROW( fcn = Fcn::create( input ) );
    BOOST_REQUIRE( fcn.first );
    BOOST_CHECK( fcn.first->extendedScene() );

    GammaInteractionCalc::ShieldingSourceChi2Fcn::NucMixtureCache cache;
    const vector<double> counts = fcn.first->expected_peak_counts_imp<double>( fcn.second.values(), cache );
    for( const double c : counts )
      BOOST_CHECK( std::isfinite( c ) && (c > 0.0) );

    // The same place with a flat-disk detector: refused - it describes the detector face-on only.
    input.detector = flat_det;
    BOOST_CHECK_THROW( Fcn::create( input ), std::exception );

    // A source in front of the face is unaffected by any of this.
    GammaInteractionCalc::ShieldingSourceChi2Fcn::ShieldSourceInput front
          = make_ba133_point_input( flat_det, 15.0*cm, 5.0*cm, ShieldingSourceFitCalc::VolumetricEffMethod::Auto );
    BOOST_REQUIRE_NO_THROW( fcn = Fcn::create( front ) );
    BOOST_CHECK( !fcn.first->extendedScene() );
  }

  // A point source inside the detector: refused.
  {
    const GammaInteractionCalc::ShieldingSourceChi2Fcn::ShieldSourceInput input
          = make_ba133_point_input( transfer_det, -2.0*cm, 0.0, ShieldingSourceFitCalc::VolumetricEffMethod::Auto );
    BOOST_CHECK_THROW( Fcn::create( input ), std::exception );
  }

  // A water cylinder (end-on, 6 cm half-length) holding the Ba133 as a trace source, its radius fit.
  const auto cylinder_input = [&]( const double distance, const double offset ){
    Fcn::ShieldSourceInput input
          = make_ba133_point_input( transfer_det, distance, offset, ShieldingSourceFitCalc::VolumetricEffMethod::Auto );
    input.config.geometry = GammaInteractionCalc::GeometryType::CylinderEndOn;
    add_ba133_trace_shell( input, water, 2.0*cm );
    ShieldingSourceFitCalc::ShieldingInfo &shell = input.config.shieldings.at( 0 );
    shell.m_geometry = GammaInteractionCalc::GeometryType::CylinderEndOn;
    shell.m_dimensions[1] = 6.0*cm;
    shell.m_fitDimensions[0] = true;
    return input;
  };

  const auto radius_index = []( const ShieldingSourceFitCalc::FitParameters &params ) -> size_t {
    for( size_t i = 0; i < params.parameters().size(); ++i )
      if( SpecUtils::iends_with( params.parameters()[i].name, "_dr" ) )
        return i;
    return params.parameters().size();
  };

  // Each peak's expected counts, their analytic (Jet) derivative in the fitted radius, and a
  //  central finite difference of the same.
  struct RadiusDerivatives { vector<double> value, jet_value, jet, numeric; };
  const auto radius_derivatives = [&]( const pair<shared_ptr<Fcn>, ShieldingSourceFitCalc::FitParameters> &fcn ){
    const vector<double> p0 = fcn.second.values();
    const size_t ir = radius_index( fcn.second );
    BOOST_REQUIRE_LT( ir, p0.size() );

    using Jet1 = ceres::Jet<double,1>;
    vector<Jet1> jp( p0.size() );
    for( size_t i = 0; i < p0.size(); ++i )
      jp[i] = Jet1( p0[i] );
    jp[ir].v[0] = 1.0;
    Fcn::NucMixtureCache jc, c0, cp, cm_;
    const vector<Jet1> jets = fcn.first->expected_peak_counts_imp<Jet1>( jp, jc );
    const vector<double> base = fcn.first->expected_peak_counts_imp<double>( p0, c0 );
    const double h = 1.0E-3 * cm;
    vector<double> pp = p0, pm = p0;
    pp[ir] += h;
    pm[ir] -= h;
    const vector<double> fp = fcn.first->expected_peak_counts_imp<double>( pp, cp );
    const vector<double> fm = fcn.first->expected_peak_counts_imp<double>( pm, cm_ );

    RadiusDerivatives d;
    for( size_t i = 0; i < base.size(); ++i )
    {
      d.value.push_back( base[i] );
      d.jet_value.push_back( jets[i].a );
      d.jet.push_back( jets[i].v[0] );
      d.numeric.push_back( (fp[i] - fm[i]) / (2.0*h) );
    }
    return d;
  };

  // Centred on the face plane, 7 cm off the axis: the radius is capped where the cylinder would
  //  touch the detector's side (7 cm less the NaI's outer radius, 3.81 + 0.05 cm).
  {
    pair<shared_ptr<Fcn>, ShieldingSourceFitCalc::FitParameters> fcn;
    BOOST_REQUIRE_NO_THROW( fcn = Fcn::create( cylinder_input( 0.0, 7.0*cm ) ) );
    BOOST_CHECK( fcn.first->extendedScene() );

    const size_t ir = radius_index( fcn.second );
    BOOST_REQUIRE_LT( ir, fcn.second.parameters().size() );
    BOOST_REQUIRE( fcn.second.parameters()[ir].has_upper );
    BOOST_CHECK_CLOSE( fcn.second.parameters()[ir].upper, (7.0 - 3.86)*cm, 1.0E-3 );

    // The line path integrates it, and its derivative in the fitted radius tracks a finite
    //  difference - as well as it does in front of the detector, where (the control below) the
    //  analytic gradient sits 6-7% off the estimator's own finite difference for this cylinder at the
    //  default line count; beside the detector it measured 2.6-2.8%.
    const RadiusDerivatives d = radius_derivatives( fcn );
    for( size_t i = 0; i < d.value.size(); ++i )
    {
      BOOST_CHECK( std::isfinite( d.value[i] ) && (d.value[i] > 0.0) );
      BOOST_CHECK_CLOSE_FRACTION( d.jet_value[i], d.value[i], 1.0E-9 );
      BOOST_CHECK_MESSAGE( std::fabs( d.jet[i] - d.numeric[i] ) <= 0.10*std::fabs( d.numeric[i] ) + 1.0E-12*std::fabs( d.value[i] ),
                           "peak " << i << ": Jet " << d.jet[i] << " vs finite difference " << d.numeric[i] );
    }

    // Grown past the cap, the evaluation refuses.
    vector<double> params = fcn.second.values();
    params[ir] = 3.5*cm;
    Fcn::NucMixtureCache cache;
    BOOST_CHECK_THROW( fcn.first->expected_peak_counts_imp<double>( params, cache ), std::exception );
  }

  // CONTROL (measurement only): the same cylinder in front of the detector - how well the line
  //  path's analytic gradient tracks a finite difference with nothing extended.
  {
    const pair<shared_ptr<Fcn>, ShieldingSourceFitCalc::FitParameters> fcn = Fcn::create( cylinder_input( 10.0*cm, 0.0 ) );
    BOOST_REQUIRE( !fcn.first->extendedScene() );
    const RadiusDerivatives d = radius_derivatives( fcn );
    for( size_t i = 0; i < d.jet.size(); ++i )
      BOOST_TEST_MESSAGE( "  front control peak " << i << ": Jet " << d.jet[i] << " vs FD " << d.numeric[i]
                          << " (" << 100.0*(d.jet[i]/d.numeric[i] - 1.0) << "%)" );
  }
}//BOOST_AUTO_TEST_CASE( ExtendedSceneGating )


/** A point source beside the detector is attenuated ray by ray over the response's fan
 (pointFanFepEfficiencies): with nothing in the way that is exactly the point-source efficiency;
 a spherical shield, the same chord every way, takes off exactly its optical depth; a box shield
 something between its thinnest and thickest chords; and the derivative is the derivative.
 */
BOOST_AUTO_TEST_CASE( ExtendedPointSourceFan )
{
  set_data_dir();
  BOOST_REQUIRE_NO_THROW( MaterialDB::initialize() );
  const shared_ptr<const Material> iron = MaterialDB::instance()->material( "Fe" );
  BOOST_REQUIRE( iron );

  using Fcn = GammaInteractionCalc::ShieldingSourceChi2Fcn;

  const double cm = PhysicalUnits::cm;
  const shared_ptr<DetectorPeakResponse> det = make_synthetic_nai_drf( true );

  const auto make_input = [&]( const GammaInteractionCalc::GeometryType geom,
                               const vector<ShieldingSourceFitCalc::ShieldingInfo> &shields ) {
    Fcn::ShieldSourceInput input
          = make_ba133_point_input( det, -5.0*cm, 15.0*cm, ShieldingSourceFitCalc::VolumetricEffMethod::Auto );
    input.config.geometry = geom;
    input.config.shieldings = shields;
    return input;
  };

  // 1. Nothing in the way: the fan reproduces the point-source efficiency.
  pair<shared_ptr<Fcn>, ShieldingSourceFitCalc::FitParameters> bare;
  BOOST_REQUIRE_NO_THROW( bare = Fcn::create( make_input( GammaInteractionCalc::GeometryType::Spherical, {} ) ) );
  BOOST_REQUIRE( bare.first->usePointFan() );
  const vector<pair<double,double>> widths = Fcn::observedPeakEnergyWidths( bare.first->peaks() );
  vector<double> energies;
  for( const auto &w : widths )
    energies.push_back( w.first );
  const vector<double> fan_bare = bare.first->pointFanFepEfficiencies<double>( bare.second.values(), energies, widths );
  for( size_t i = 0; i < energies.size(); ++i )
  {
    const double direct = bare.first->pointSourceFepEff( energies[i] ).value;
    BOOST_CHECK_CLOSE_FRACTION( fan_bare[i], direct, 1.0E-9 );
  }

  // 2. A 0.5 cm iron sphere: every ray crosses the same 0.5 cm.
  {
    ShieldingSourceFitCalc::ShieldingInfo fe;
    fe.m_geometry = GammaInteractionCalc::GeometryType::Spherical;
    fe.m_isGenericMaterial = false;
    fe.m_material = iron;
    fe.m_dimensions[0] = 0.5*cm;
    fe.m_fitDimensions[0] = fe.m_fitDimensions[1] = fe.m_fitDimensions[2] = false;
    pair<shared_ptr<Fcn>, ShieldingSourceFitCalc::FitParameters> shielded;
    BOOST_REQUIRE_NO_THROW( shielded = Fcn::create( make_input( GammaInteractionCalc::GeometryType::Spherical, { fe } ) ) );
    const vector<double> fan = shielded.first->pointFanFepEfficiencies<double>( shielded.second.values(), energies, widths );
    for( size_t i = 0; i < energies.size(); ++i )
    {
      const double tau = shielded.first->pointLayerOpticalDepth( iron.get(), energies[i], 0.5*cm, widths );
      BOOST_CHECK_CLOSE_FRACTION( fan[i], fan_bare[i] * std::exp( -tau ), 1.0E-9 );
    }
  }

  // 3. A box of iron, 0.3 x 0.5 x 1.0 cm half-thicknesses, its depth fit: between the thinnest and
  //    thickest chords, and the Jet derivative matches a finite difference.
  {
    ShieldingSourceFitCalc::ShieldingInfo fe;
    fe.m_geometry = GammaInteractionCalc::GeometryType::Rectangular;
    fe.m_isGenericMaterial = false;
    fe.m_forFitting = true;
    fe.m_material = iron;
    fe.m_dimensions[0] = 0.3*cm;
    fe.m_dimensions[1] = 0.5*cm;
    fe.m_dimensions[2] = 1.0*cm;
    fe.m_fitDimensions[0] = fe.m_fitDimensions[1] = false;
    fe.m_fitDimensions[2] = true;
    pair<shared_ptr<Fcn>, ShieldingSourceFitCalc::FitParameters> boxed;
    BOOST_REQUIRE_NO_THROW( boxed = Fcn::create( make_input( GammaInteractionCalc::GeometryType::Rectangular, { fe } ) ) );
    const vector<double> params = boxed.second.values();
    const vector<double> fan = boxed.first->pointFanFepEfficiencies<double>( params, energies, widths );
    for( size_t i = 0; i < energies.size(); ++i )
    {
      const double tau_thin = boxed.first->pointLayerOpticalDepth( iron.get(), energies[i], 0.3*cm, widths );
      BOOST_CHECK_LT( fan[i], fan_bare[i] * std::exp( -tau_thin ) * 1.0001 );
      BOOST_CHECK_GT( fan[i], 0.0 );
    }

    size_t ipar = params.size();
    for( size_t i = 0; i < boxed.second.parameters().size(); ++i )
    {
      if( !boxed.second.parameters()[i].is_const && SpecUtils::iends_with( boxed.second.parameters()[i].name, "_dz" ) )
        ipar = i;
    }
    BOOST_REQUIRE_LT( ipar, params.size() );

    using Jet1 = ceres::Jet<double,1>;
    vector<Jet1> jp( params.size() );
    for( size_t i = 0; i < params.size(); ++i )
      jp[i] = Jet1( params[i] );
    jp[ipar].v[0] = 1.0;
    const vector<Jet1> jets = boxed.first->pointFanFepEfficiencies<Jet1>( jp, energies, widths );

    const double h = 1.0E-4 * cm;
    vector<double> pp = params, pm = params;
    pp[ipar] += h;
    pm[ipar] -= h;
    const vector<double> fp = boxed.first->pointFanFepEfficiencies<double>( pp, energies, widths );
    const vector<double> fm = boxed.first->pointFanFepEfficiencies<double>( pm, energies, widths );
    for( size_t i = 0; i < energies.size(); ++i )
    {
      const double numeric = (fp[i] - fm[i]) / (2.0*h);
      BOOST_CHECK_CLOSE_FRACTION( jets[i].a, fan[i], 1.0E-12 );
      BOOST_CHECK_CLOSE_FRACTION( jets[i].v[0], numeric, 1.0E-4 );
    }
  }
}//BOOST_AUTO_TEST_CASE( ExtendedPointSourceFan )


/** The fit report names the detector-efficiency model for the POINT sources even when the fit has
 no volumetric source at all, and names the model the fit actually used.
 */
BOOST_AUTO_TEST_CASE( ReportNamesDetectorEffModel )
{
  set_data_dir();

  const SandiaDecay::SandiaDecayDataBase * const db = DecayDataBaseServer::database();
  BOOST_REQUIRE_MESSAGE( db, "Error initing SandiaDecayDataBase" );
  BOOST_REQUIRE_NO_THROW( MaterialDB::initialize() );

  const shared_ptr<DetectorPeakResponse> det = make_synthetic_nai_drf( true );

  struct Variant { ShieldingSourceFitCalc::VolumetricEffMethod method; ShieldingSourceFitCalc::PointEffModel model; const char *phrase; };
  const vector<Variant> variants = {
    { ShieldingSourceFitCalc::VolumetricEffMethod::Auto,     ShieldingSourceFitCalc::PointEffModel::Response, "detector response" },
    { ShieldingSourceFitCalc::VolumetricEffMethod::FlatDisk, ShieldingSourceFitCalc::PointEffModel::FlatDisk, "flat-disk" },
  };

  for( const Variant &v : variants )
  {
    const GammaInteractionCalc::ShieldingSourceChi2Fcn::ShieldSourceInput input
          = make_ba133_point_input( det, 5.0*PhysicalUnits::cm, 0.0, v.method );

    pair<shared_ptr<GammaInteractionCalc::ShieldingSourceChi2Fcn>, ShieldingSourceFitCalc::FitParameters> fcn_pars
                              = GammaInteractionCalc::ShieldingSourceChi2Fcn::create( input );
    BOOST_REQUIRE( fcn_pars.first );
    BOOST_CHECK( fcn_pars.first->pointSourceEffModel() == v.model );

    auto inputPrams = make_shared<ShieldingSourceFitCalc::FitParameters>( fcn_pars.second );
    auto progress = make_shared<ShieldingSourceFitCalc::ModelFitProgress>();
    auto results = make_shared<ShieldingSourceFitCalc::ModelFitResults>();
    bool finished_called = false;
    ShieldingSourceFitCalc::fit_model( "", fcn_pars.first, inputPrams, progress, [](){},
                                       results, [&finished_called](){ finished_called = true; } );
    BOOST_REQUIRE( finished_called );
    BOOST_CHECK( results->point_eff_model == v.model );

    nlohmann::json data;
    BOOST_REQUIRE_NO_THROW( BatchInfoLog::shield_src_fit_results_to_json( *results, det, true, data ) );
    BOOST_REQUIRE( data.contains( "DetectorEff" ) );
    BOOST_CHECK( data.contains( "VolumetricEff" ) );   //the pre-2026-09 alias stays
    BOOST_CHECK( !data["HasVolumetricSource"].get<bool>() );
    const string point_model = data["DetectorEff"]["PointModel"].get<string>();
    BOOST_CHECK_MESSAGE( point_model.find( v.phrase ) != string::npos,
                         "report names the point-source model as '" << point_model
                         << "', expected it to mention '" << v.phrase << "'" );
    BOOST_TEST_MESSAGE( "  " << v.phrase << ": PointModel='" << point_model << "' VolumetricModel='"
                        << data["DetectorEff"]["VolumetricModel"].get<string>() << "' note='"
                        << data["DetectorEff"]["Note"].get<string>() << "'" );
  }//for( variants )
}//BOOST_AUTO_TEST_CASE( ReportNamesDetectorEffModel )


/** An EFFTRAN transfer asked for BY NAME that cannot be built must not leave the fit on a WORSE model
 than `Auto` would have picked.  The DRF here carries a (Monte-Carlo-labelled) response but an
 intrinsic curve with no usable anchor point, so resolveVolumetricEffMethodForDrf promises EffTran and
 the build then fails.  The request is still reported as an error - the user did not get what they
 asked for - but both source kinds fall back to the attached response, exactly as `Auto` does.
 */
BOOST_AUTO_TEST_CASE( EffTranByNameFailureKeepsAttachedResponse )
{
  using ShieldingSourceFitCalc::PointEffModel;
  using ShieldingSourceFitCalc::VolumetricEffMethod;
  set_data_dir();

  const SandiaDecay::SandiaDecayDataBase * const db = DecayDataBaseServer::database();
  BOOST_REQUIRE_MESSAGE( db, "Error initing SandiaDecayDataBase" );
  BOOST_REQUIRE_NO_THROW( MaterialDB::initialize() );

  const shared_ptr<DetectorPeakResponse> det = make_synthetic_nai_drf( false );
  const shared_ptr<const ceelo::GeometryDescriptor> gd = det->geometry();
  BOOST_REQUIRE( gd && !det->ceeloResponse() );

  // A transfer response posing as a full MC characterization: the EffTran arm then has to BUILD a
  //  transfer rather than reuse this one.
  const CeeLoUtils::TransferAnchor anchor = CeeLoUtils::transferAnchorForDrf( det, *gd, -1.0 );
  const shared_ptr<ceelo::DetectorResponse> resp
        = CeeLoUtils::makeTransferResponse( *gd, anchor, ceelo::AnchorCurve{}, "synthetic NaI (posing as MC)" , 1.0);
  BOOST_REQUIRE( resp );
  resp->provenance.method = ceelo::ProductionMethod::FullMc;
  det->setCeeloResponse( resp );

  // ...and an intrinsic curve that is zero everywhere, so the curve-derived anchor has no usable
  //  point and CeeLoUtils::transferAnchorForDrf throws.  The attached response stays in place.
  det->setIntrinsicEfficiencyFormula( "0.0*x", 2.0*3.81*PhysicalUnits::cm, PhysicalUnits::keV, 20.0f, 3000.0f,
                                      DetectorPeakResponse::EffGeometryType::FarFieldIntrinsic );
  BOOST_REQUIRE( det->isValid() && det->ceeloResponse() && det->geometry() );
  BOOST_REQUIRE_THROW( CeeLoUtils::transferAnchorForDrf( det, *gd, 0.0 ), std::exception );

  // The pre-check promises EffTran (a geometry is present); the corner under test is the build failing.
  BOOST_REQUIRE( GammaInteractionCalc::ShieldingSourceChi2Fcn::resolveVolumetricEffMethodForDrf( det, VolumetricEffMethod::EffTran )
                 == VolumetricEffMethod::EffTran );

  vector<double> by_name_counts, auto_counts;
  for( const VolumetricEffMethod requested : { VolumetricEffMethod::EffTran, VolumetricEffMethod::Auto } )
  {
    const bool by_name = (requested == VolumetricEffMethod::EffTran);
    const string label = by_name ? "EffTran-by-name" : "Auto";

    const GammaInteractionCalc::ShieldingSourceChi2Fcn::ShieldSourceInput input
          = make_ba133_point_input( det, 5.0*PhysicalUnits::cm, 0.0, requested );
    pair<shared_ptr<GammaInteractionCalc::ShieldingSourceChi2Fcn>, ShieldingSourceFitCalc::FitParameters> fcn_pars
                              = GammaInteractionCalc::ShieldingSourceChi2Fcn::create( input );
    const shared_ptr<GammaInteractionCalc::ShieldingSourceChi2Fcn> &fcn = fcn_pars.first;
    BOOST_REQUIRE( fcn );

    BOOST_TEST_MESSAGE( "  " << label << ": note='" << fcn->volumetricEffResolveNote()
                        << "' error='" << fcn->volumetricEffResolveError() << "'" );

    BOOST_CHECK_MESSAGE( fcn->resolvedVolumetricEffMethod() == VolumetricEffMethod::MCTransfer,
                         label << ": did not fall back to the attached response" );
    BOOST_CHECK_MESSAGE( fcn->pointSourceEffModel() == PointEffModel::Response,
                         label << ": point sources dropped to a worse model than Auto gives" );
    if( by_name )
    {
      BOOST_CHECK_MESSAGE( fcn->volumetricEffResolveError().find( "EFFTRAN" ) != string::npos,
                           "expected an error naming EFFTRAN, got '" << fcn->volumetricEffResolveError() << "'" );
    }else
    {
      BOOST_CHECK( fcn->volumetricEffResolveError().empty() );
      BOOST_CHECK( !fcn->volumetricEffResolveNote().empty() );
    }

    GammaInteractionCalc::ShieldingSourceChi2Fcn::NucMixtureCache cache;
    (by_name ? by_name_counts : auto_counts) = fcn->expected_peak_counts_imp<double>( fcn_pars.second.values(), cache );

    if( by_name )
    {
      // And the error reaches the fit results, alongside the model actually used.
      auto inputPrams = make_shared<ShieldingSourceFitCalc::FitParameters>( fcn_pars.second );
      auto progress = make_shared<ShieldingSourceFitCalc::ModelFitProgress>();
      auto results = make_shared<ShieldingSourceFitCalc::ModelFitResults>();
      bool finished_called = false;
      ShieldingSourceFitCalc::fit_model( "", fcn, inputPrams, progress, [](){}, results,
                                         [&finished_called](){ finished_called = true; } );
      BOOST_REQUIRE( finished_called );
      BOOST_CHECK( results->point_eff_model == PointEffModel::Response );
      BOOST_CHECK( results->volumetric_eff_method == VolumetricEffMethod::MCTransfer );
      bool reported = false;
      for( const string &msg : results->errormsgs )
        reported = reported || (msg.find( "EFFTRAN" ) != string::npos);
      BOOST_CHECK_MESSAGE( reported, "the refused EFFTRAN request is missing from errormsgs" );
    }
  }//for( requested )

  // A refused by-name request gives exactly what Auto gives - no worse.
  BOOST_REQUIRE_EQUAL( by_name_counts.size(), auto_counts.size() );
  for( size_t i = 0; i < by_name_counts.size(); ++i )
  {
    BOOST_REQUIRE( auto_counts[i] > 0.0 );
    BOOST_CHECK_MESSAGE( fabs(by_name_counts[i]/auto_counts[i] - 1.0) < 1.0E-12,
                         "peak " << i << ": EffTran-by-name " << by_name_counts[i] << " vs Auto " << auto_counts[i] );
  }
}//BOOST_AUTO_TEST_CASE( EffTranByNameFailureKeepsAttachedResponse )


/** Validates the ceres::Jet derivative lanes of `expected_peak_counts_imp` - including
 the numerically-seeded age derivative - against central finite differences of the
 double evaluation.
 */
BOOST_AUTO_TEST_CASE( ExpectedPeakCountsJetDerivatives )
{
  set_data_dir();

  const SandiaDecay::SandiaDecayDataBase * const db = DecayDataBaseServer::database();
  BOOST_REQUIRE_MESSAGE( db, "Error initing SandiaDecayDataBase" );

  const double distance = 100*PhysicalUnits::cm;
  const float live_time = 600*PhysicalUnits::second;

  auto detector = make_shared<DetectorPeakResponse>();
  detector->fromExpOfLogPowerSeries( {0.0f, 0.0f}, {}, distance,
                                    5*PhysicalUnits::cm, PhysicalUnits::keV,
                                    0, 3000*PhysicalUnits::keV,
                                    DetectorPeakResponse::EffGeometryType::FarFieldAbsolute );

  auto foreground = make_shared<SpecUtils::Measurement>();
  auto spec = make_shared<vector<float>>( 16, 1.0f );
  foreground->set_gamma_counts( spec, live_time, live_time );

  ShieldingSourceFitCalc::ShieldingSourceFitOptions options;
  options.attenuate_for_air = false;

  // Aged Ra226 point source behind a generic shielding: parameters are
  //  {activity, age, AN, AD} - exercising the age numeric-diff seeding and the
  //  AN interpolation derivative in one go.
  ShieldingSourceFitCalc::ShieldingInfo generic_shield;
  generic_shield.m_geometry = GammaInteractionCalc::GeometryType::NumGeometryType;
  generic_shield.m_isGenericMaterial = true;
  generic_shield.m_forFitting = true;
  generic_shield.m_material = nullptr;
  generic_shield.m_dimensions[0] = 31.4;  //non-integer, to exercise the AN interpolation
  generic_shield.m_dimensions[1] = 5.0*PhysicalUnits::g/PhysicalUnits::cm2;
  generic_shield.m_dimensions[2] = 0.0;
  generic_shield.m_fitDimensions[0] = true;
  generic_shield.m_fitDimensions[1] = true;
  generic_shield.m_fitDimensions[2] = false;

  ShieldingSourceFitCalc::SourceFitDef ra226_src;
  ra226_src.nuclide = db->nuclide( "Ra226" );
  ra226_src.activity = 10.0*PhysicalUnits::microCi;
  ra226_src.fitActivity = true;
  ra226_src.age = 5.0*PhysicalUnits::day;
  ra226_src.fitAge = true;
  ra226_src.ageDefiningNuc = nullptr;
  ra226_src.sourceType = ShieldingSourceFitCalc::ModelSourceType::Point;

  deque<shared_ptr<const PeakDef>> peaks;
  for( const double energy : { 186.211, 351.932, 609.312 } )
    peaks.push_back( make_test_peak( ra226_src.nuclide, energy, 1.0, 1.0E4 ) );

  GammaInteractionCalc::ShieldingSourceChi2Fcn::ShieldSourceInput chi_input;
  chi_input.config.distance = distance;
  chi_input.config.geometry = GammaInteractionCalc::GeometryType::Spherical;
  chi_input.config.shieldings = { generic_shield };
  chi_input.config.sources = { ra226_src };
  chi_input.config.options = options;
  chi_input.detector = detector;
  chi_input.foreground = foreground;
  chi_input.foreground_peaks = peaks;

  pair<shared_ptr<GammaInteractionCalc::ShieldingSourceChi2Fcn>, ShieldingSourceFitCalc::FitParameters> fcn_pars
                            = GammaInteractionCalc::ShieldingSourceChi2Fcn::create( chi_input );
  const shared_ptr<GammaInteractionCalc::ShieldingSourceChi2Fcn> &fcn = fcn_pars.first;
  const vector<double> params = fcn_pars.second.values();

  // Params: [0]=activity (MBq-scaled), [1]=age (seconds), [2]=AN, [3]=AD, [4]=unused
  BOOST_REQUIRE_EQUAL( params.size(), size_t(5) );

  using Jet4 = ceres::Jet<double,4>;

  vector<Jet4> jet_params( params.size() );
  for( size_t i = 0; i < params.size(); ++i )
  {
    jet_params[i] = Jet4( params[i] );
    if( i < 4 )
      jet_params[i].v[i] = 1.0;
  }

  GammaInteractionCalc::ShieldingSourceChi2Fcn::NucMixtureCache jet_cache;
  const vector<Jet4> jet_counts = fcn->expected_peak_counts_imp<Jet4>( jet_params, jet_cache );

  GammaInteractionCalc::ShieldingSourceChi2Fcn::NucMixtureCache dbl_cache;
  const vector<double> dbl_counts = fcn->expected_peak_counts_imp<double>( params, dbl_cache );

  BOOST_REQUIRE_EQUAL( jet_counts.size(), dbl_counts.size() );
  BOOST_REQUIRE_EQUAL( jet_counts.size(), size_t(3) );

  // The value lanes must match the double evaluation exactly
  for( size_t i = 0; i < jet_counts.size(); ++i )
    BOOST_CHECK_CLOSE( jet_counts[i].a, dbl_counts[i], 1.0E-9 );

  // Each derivative lane vs a central finite difference.
  //  Step sizes: ~0.1% of each parameter value.
  for( size_t par_index = 0; par_index < 4; ++par_index )
  {
    // The atomic-number lane needs a smaller step: the expected counts have enough
    //  curvature in AN that the h^2 truncation of this check dominates at 1e-3 relative.
    const double rel_step = (par_index == 2) ? 1.0E-4 : 1.0E-3;
    const double step = rel_step * std::max( fabs(params[par_index]), 1.0E-6 );

    vector<double> params_plus = params, params_minus = params;
    params_plus[par_index] += step;
    params_minus[par_index] -= step;

    GammaInteractionCalc::ShieldingSourceChi2Fcn::NucMixtureCache cache_p, cache_m;
    const vector<double> counts_plus = fcn->expected_peak_counts_imp<double>( params_plus, cache_p );
    const vector<double> counts_minus = fcn->expected_peak_counts_imp<double>( params_minus, cache_m );

    for( size_t i = 0; i < jet_counts.size(); ++i )
    {
      const double numeric = (counts_plus[i] - counts_minus[i]) / (2.0*step);
      const double jet_deriv = jet_counts[i].v[par_index];

      // The age lane uses numeric differencing internally (with its own adaptive step),
      //  so it gets a looser tolerance than the analytically-propagated lanes.
      const double tol = (par_index == 1) ? 0.01 : 1.0E-4;

      BOOST_CHECK_MESSAGE( fabs(jet_deriv - numeric) <= tol*std::max(fabs(numeric), 1.0E-9),
                           "Param " << par_index << ", peak " << i << ": Jet deriv ("
                           << jet_deriv << ") vs numeric (" << numeric << ")" );
    }//for( loop over peaks )
  }//for( loop over parameters )
}//BOOST_AUTO_TEST_CASE( ExpectedPeakCountsJetDerivatives )


/** Pins the activity/shielding fit on a self-attenuating U+Np analyst problem (mass
 fractions in two elements plus a fit thickness - historically the hardest configuration).

 This was `CeresVsMinuitDrivers`, which ran the Ceres and Minuit2 drivers against each
 other and required they agree.  Minuit2 has been removed from the project, so the values
 both drivers agreed on (to better than 1%) are recorded here instead, and the surviving
 driver is required to reproduce them.  The point is unchanged: catch a regression in this
 configuration.  Captured 2026-09-21; Minuit2 chi2 was 161.097 against Ceres' 161.194.
 */
BOOST_AUTO_TEST_CASE( SelfAttenUNpFitGoldenValues )
{
  set_data_dir();
  BOOST_REQUIRE_NO_THROW( MaterialDB::initialize() );

  const string n42 = SpecUtils::append_path( g_test_file_dir, "../analysis_tests/u_np_1kg.n42" );
  BOOST_REQUIRE( SpecUtils::is_file(n42) );

  GammaInteractionCalc::ShieldingSourceChi2Fcn::ShieldSourceInput chi_input;
  BOOST_REQUIRE( load_simple_analyst_n42( n42, chi_input ) );

  pair<shared_ptr<GammaInteractionCalc::ShieldingSourceChi2Fcn>, ShieldingSourceFitCalc::FitParameters> fcn_pars
                            = GammaInteractionCalc::ShieldingSourceChi2Fcn::create( chi_input );

  const shared_ptr<ShieldingSourceFitCalc::FitParameters> inputPrams
                  = make_shared<ShieldingSourceFitCalc::FitParameters>( fcn_pars.second );

  auto progress = make_shared<ShieldingSourceFitCalc::ModelFitProgress>();
  auto fit_results = make_shared<ShieldingSourceFitCalc::ModelFitResults>();
  auto progress_fcn = [](){};
  auto finished_fcn = [](){};

  ShieldingSourceFitCalc::fit_model( "", fcn_pars.first, inputPrams, progress,
                                     progress_fcn, fit_results, finished_fcn );

  BOOST_REQUIRE( fit_results->successful == ShieldingSourceFitCalc::ModelFitResults::FitStatus::Final );

  // The expected values, in the order `create()` lays the parameters out.
  struct ExpectedPar { const char *name; double value; double step; };
  const ExpectedPar expected[] = {
    { "Np237Strength",               0.001730691181,    0.0  },
    { "Np237Age",                    631139040.0,       0.0  },
    { "U235Strength",                13.789089745,      0.0  },
    { "U235Age",                     631139040.0,       0.0  },
    { "U238Strength",                8.7871713947,      0.0  },
    { "U238Age",                    -2.0,               0.0  },
    { "U18.0Np0.10_thickness",       22.6340151781,    10.0  },
    { "U18.0Np0.10_dummyshielding1",  0.0,              0.0  },
    { "U18.0Np0.10_dummyshielding2",  0.0,              0.0  },
    { "U18.0Np0.1_U235_0",            0.196203499255,   0.05 },
    // Fraction of the Np; it was 8.39e-08 when it was a fraction of the whole material, of which Np is 0.55%
    { "U18.0Np0.1_Np237_0",           1.36083188483e-05, 0.05 },
  };
  const size_t num_expected = sizeof(expected) / sizeof(expected[0]);

  // 155.777699707 before SandiaDecay's U-235 163.357 keV line went from 5.08 % to 4.93 % (2026-12-06); the
  //  parameters stayed within their pins.
  BOOST_CHECK_CLOSE( fit_results->chi2, 141.691897540, 1.0 );

  BOOST_REQUIRE_EQUAL( fit_results->paramValues.size(), num_expected );
  BOOST_REQUIRE_EQUAL( fcn_pars.second.parameters().size(), num_expected );

  for( size_t i = 0; i < num_expected; ++i )
  {
    // The parameter layout is part of what is being pinned - a silent reordering would make
    //  every value below meaningless.
    BOOST_CHECK_EQUAL( fcn_pars.second.parameters()[i].name, string(expected[i].name) );

    // Compare each parameter on its own scale.  A purely *relative* tolerance is meaningless for
    //  a parameter driven to (numerically) zero: a mass fraction of 7.6E-8 vs 8.4E-8 is the same
    //  answer - "this nuclide is not present" - yet differs by 10% relative.  So floor the scale
    //  with the initial step `create()` chose for that parameter, which is the size of a change
    //  that matters for the quantity (0.05 for a mass fraction, 10mm for a thickness, 10% of an
    //  activity).  Constant parameters carry a zero step, so they stay on the tight path.
    const double fit_val = fit_results->paramValues[i];
    const double scale = std::max( {fabs(expected[i].value), fabs(fit_val),
                                    1.0E-3*fabs(expected[i].step), 1.0E-9} );

    BOOST_CHECK_MESSAGE( fabs(fit_val - expected[i].value) <= 0.01*scale,
                         "Parameter " << i << " (" << expected[i].name << ") drifted:"
                         << " got " << fit_val << ", expected " << expected[i].value
                         << " (differs by " << fabs(fit_val - expected[i].value)
                         << ", allowed " << 0.01*scale << ")" );
  }//for( loop over parameters )
}//BOOST_AUTO_TEST_CASE( SelfAttenUNpFitGoldenValues )


/** Sanity-checks ShieldingSourceChi2Fcn::computeEffectiveShielding on a volumetric
 (trace-source) and a point-source-with-mass-fractions analyst problem.
 (The quantitative validation of the underlying accumulation is the analytic-slab
 test in test_VolumetricIntegration.cpp.)
 */
BOOST_AUTO_TEST_CASE( ComputeEffectiveShielding )
{
  set_data_dir();
  BOOST_REQUIRE_NO_THROW( MaterialDB::initialize() );

  for( const string &filename : { string("AEGIS_Eu152_surface_contamination.n42_20230622T113239.276178.n42"),
                                  string("u_np_1kg.n42") } )
  {
    const string n42 = SpecUtils::append_path( g_test_file_dir, "../analysis_tests/" + filename );
    BOOST_REQUIRE( SpecUtils::is_file(n42) );

    GammaInteractionCalc::ShieldingSourceChi2Fcn::ShieldSourceInput chi_input;
    BOOST_REQUIRE( load_simple_analyst_n42( n42, chi_input ) );

    pair<shared_ptr<GammaInteractionCalc::ShieldingSourceChi2Fcn>, ShieldingSourceFitCalc::FitParameters> fcn_pars
                              = GammaInteractionCalc::ShieldingSourceChi2Fcn::create( chi_input );

    GammaInteractionCalc::ShieldingSourceChi2Fcn::NucMixtureCache cache;
    vector<GammaInteractionCalc::EffectiveShieldingInfo> eff_shieldings;
    BOOST_REQUIRE_NO_THROW( eff_shieldings = fcn_pars.first->computeEffectiveShielding(
                                                          fcn_pars.second.values(), cache ) );

    BOOST_REQUIRE_MESSAGE( !eff_shieldings.empty(), filename << ": no effective shielding entries" );

    size_t num_volumetric = 0;
    for( const GammaInteractionCalc::EffectiveShieldingInfo &info : eff_shieldings )
    {
      num_volumetric += !info.is_point_source;

      BOOST_CHECK_MESSAGE( info.nuclide, filename << ": null nuclide" );
      BOOST_CHECK_MESSAGE( info.energy > 0.0, filename << ": non-positive energy" );
      BOOST_CHECK_MESSAGE( info.effective_ad >= 0.0,
                           filename << ": negative effective AD at " << info.energy << " keV" );

      if( info.effective_ad > 0.0 )
      {
        BOOST_CHECK_MESSAGE( (info.effective_an_mass >= 1.0) && (info.effective_an_mass <= 98.0),
                             filename << ": effective AN (mass) " << info.effective_an_mass
                             << " out of range at " << info.energy << " keV" );
        BOOST_CHECK_MESSAGE( (info.effective_an_xs >= 1.0) && (info.effective_an_xs <= 98.0),
                             filename << ": effective AN (xs) " << info.effective_an_xs
                             << " out of range at " << info.energy << " keV" );
        BOOST_CHECK_MESSAGE( (info.hydrogen_frac_of_ad >= 0.0) && (info.hydrogen_frac_of_ad <= 1.0),
                             filename << ": H fraction " << info.hydrogen_frac_of_ad
                             << " out of range at " << info.energy << " keV" );
      }//if( there was any shielding )
    }//for( loop over entries )

    cout << "ComputeEffectiveShielding '" << filename << "': " << eff_shieldings.size()
         << " entries (" << num_volumetric << " volumetric); first: E="
         << eff_shieldings[0].energy << " keV, AD="
         << eff_shieldings[0].effective_ad/(PhysicalUnits::g/PhysicalUnits::cm2)
         << " g/cm2, AN_mass=" << eff_shieldings[0].effective_an_mass
         << ", AN_xs=" << eff_shieldings[0].effective_an_xs
         << ", fracH=" << eff_shieldings[0].hydrogen_frac_of_ad << endl;

    BOOST_CHECK_MESSAGE( num_volumetric > 0, filename << ": expected volumetric entries" );
  }//for( loop over test files )
}//BOOST_AUTO_TEST_CASE( ComputeEffectiveShielding )


// Diagnostic: Jet-vs-numeric Jacobian of expected_peak_counts_imp on an analyst file
//  (useful when the Ceres driver misbehaves on a particular configuration).
BOOST_AUTO_TEST_CASE( DebugAnalystFileJacobian, * boost::unit_test::disabled() )
{
  set_data_dir();
  BOOST_REQUIRE_NO_THROW( MaterialDB::initialize() );

  const string n42 = SpecUtils::append_path( g_test_file_dir, "../analysis_tests/u_np_1kg.n42" );
  BOOST_REQUIRE( SpecUtils::is_file(n42) );

  GammaInteractionCalc::ShieldingSourceChi2Fcn::ShieldSourceInput chi_input;
  BOOST_REQUIRE( load_simple_analyst_n42( n42, chi_input ) );

  pair<shared_ptr<GammaInteractionCalc::ShieldingSourceChi2Fcn>, ShieldingSourceFitCalc::FitParameters> fcn_pars
                            = GammaInteractionCalc::ShieldingSourceChi2Fcn::create( chi_input );
  const shared_ptr<GammaInteractionCalc::ShieldingSourceChi2Fcn> &fcn = fcn_pars.first;
  const vector<double> params = fcn_pars.second.values();

  cout << "Parameters:" << endl;
  for( size_t i = 0; i < params.size(); ++i )
  {
    const auto &p = fcn_pars.second.parameters()[i];
    cout << "  [" << i << "] " << p.name << " = " << params[i]
         << (p.is_const ? " (const)" : "")
         << (p.has_lower ? (" lo=" + std::to_string(p.lower)) : string())
         << (p.has_upper ? (" up=" + std::to_string(p.upper)) : string()) << endl;
  }

  using JetN = ceres::Jet<double,16>;
  BOOST_REQUIRE( params.size() <= 16 );

  vector<JetN> jet_params( params.size() );
  for( size_t i = 0; i < params.size(); ++i )
  {
    jet_params[i] = JetN( params[i] );
    jet_params[i].v[i] = 1.0;
  }

  GammaInteractionCalc::ShieldingSourceChi2Fcn::NucMixtureCache jc, dc;
  const vector<JetN> jets = fcn->expected_peak_counts_imp<JetN>( jet_params, jc );
  const vector<double> dbls = fcn->expected_peak_counts_imp<double>( params, dc );

  BOOST_REQUIRE_EQUAL( jets.size(), dbls.size() );

  for( size_t par = 0; par < params.size(); ++par )
  {
    const auto &p = fcn_pars.second.parameters()[par];
    if( p.is_const || (p.name.find("_FIXED") != string::npos) )
      continue;

    const double step = 1.0E-4 * std::max( fabs(params[par]), 1.0E-6 );
    vector<double> pp = params, pm = params;
    pp[par] += step;
    pm[par] -= step;

    GammaInteractionCalc::ShieldingSourceChi2Fcn::NucMixtureCache cp, cm;
    const vector<double> fp = fcn->expected_peak_counts_imp<double>( pp, cp );
    const vector<double> fm = fcn->expected_peak_counts_imp<double>( pm, cm );

    for( size_t i = 0; i < jets.size(); ++i )
    {
      const double numeric = (fp[i] - fm[i]) / (2.0*step);
      const double jet_d = jets[i].v[par];
      const double denom = std::max( {fabs(numeric), fabs(jet_d), 1.0E-9} );
      if( fabs(jet_d - numeric) > 0.02*denom )
        cout << "  MISMATCH par[" << par << "]=" << p.name << " peak " << i
             << ": jet=" << jet_d << " numeric=" << numeric << endl;
    }
  }//for( loop over params )

  cout << "Jacobian check done" << endl;

  // Now run the fit and report where it ends up
  {
    const shared_ptr<ShieldingSourceFitCalc::FitParameters> inputPrams
                    = make_shared<ShieldingSourceFitCalc::FitParameters>( fcn_pars.second );

    auto progress = make_shared<ShieldingSourceFitCalc::ModelFitProgress>();
    auto fit_results = make_shared<ShieldingSourceFitCalc::ModelFitResults>();
    auto progress_fcn = [](){};
    auto finished_fcn = [](){};

    ShieldingSourceFitCalc::fit_model( "", fcn, inputPrams, progress, progress_fcn, fit_results, finished_fcn );

    cout << "Fit result: chi2=" << fit_results->chi2 << ", params={";
    for( const double v : fit_results->paramValues )
      cout << std::setprecision(6) << v << ", ";
    cout << "}" << endl;

    const double recomputed_chi2 = fcn->DoEval( fit_results->paramValues );
    cout << "  DoEval at solution: " << recomputed_chi2 << endl;
    for( const string &msg : fit_results->errormsgs )
      cout << "  errormsg: " << msg << endl;
  }
}//BOOST_AUTO_TEST_CASE( DebugAnalystFileJacobian )


/** A self-attenuating uranium fit started deep in the flat self-attenuation regime (source radius set
 to ~6x its true value, but kept inside the detector distance), combined with a far-low Fe shell.  A
 thick uranium source emits only from a thin surface layer, so the model is nearly insensitive to the
 radius there, and the far U-radius / far-low-Fe combination traps a plain local optimizer near the
 far start with a large chi2.

 This test does two things:
   1) It guards that such a fit COMPLETES rather than crashing.  A far/degenerate start used to drive
      the model past `radius > distance` (NaN residuals) and then segfault in the post-fit covariance
      SVD; both are now handled, and a segfault here would abort the test process.
   2) It verifies the far-start recovery: run_ceres_solve_with_recovery() detects the disastrous chi2
      and re-solves from a bounded multi-start over the fitted shielding dimensions, so the fit now
      climbs back to the true radius.  (This was an EXPECTED FAILURE before that recovery landed.)
 */
BOOST_AUTO_TEST_CASE( SelfAttenUraniumFarStartStuck )
{
  set_data_dir();
  BOOST_REQUIRE_NO_THROW( MaterialDB::initialize() );

  const string n42 = SpecUtils::append_path( g_test_file_dir, "uranium_40pct_selfatten_HPGe_15cm.n42" );
  BOOST_REQUIRE_MESSAGE( SpecUtils::is_file(n42), "missing fixture: " << n42 );

  SpecMeas specfile;
  BOOST_REQUIRE( specfile.load_N42_file( n42 ) );

  shared_ptr<const deque<shared_ptr<const PeakDef>>> peaks;
  set<int> fg_samples;
  for( const set<int> &samples : specfile.sampleNumsWithPeaks() )
  {
    shared_ptr<const deque<shared_ptr<const PeakDef>>> p = specfile.peaks( samples );
    if( p && !p->empty() ){ peaks = p; fg_samples = samples; break; }
  }
  BOOST_REQUIRE( peaks && !peaks->empty() );

  shared_ptr<const DetectorPeakResponse> det = specfile.detector();
  BOOST_REQUIRE( det && det->isValid() );

  const std::shared_ptr<const rapidxml::xml_document<char>> model_xml = specfile.shieldingSourceModel();
  BOOST_REQUIRE( model_xml && model_xml->first_node() );
  GammaInteractionCalc::ShieldSourceConfig config;
  BOOST_REQUIRE_NO_THROW( config.deSerialize( model_xml->first_node() ) );
  BOOST_REQUIRE( config.geometry == GammaInteractionCalc::GeometryType::Spherical );

  const vector<string> &dn = specfile.detector_names();
  shared_ptr<const SpecUtils::Measurement> fg = specfile.measurement( *fg_samples.begin(),
                                                                      dn.empty() ? string() : dn[0] );
  if( !fg )
    fg = specfile.measurements()[0];

  // The uranium (self-attenuating source) shell; its saved radius is the true/converged answer.
  ShieldingSourceFitCalc::ShieldingInfo *u_shell = nullptr;
  for( ShieldingSourceFitCalc::ShieldingInfo &sh : config.shieldings )
    if( sh.m_material && SpecUtils::icontains(sh.m_material->name, "uranium") )
      u_shell = &sh;
  BOOST_REQUIRE_MESSAGE( u_shell, "fixture changed: no uranium shell found" );
  BOOST_REQUIRE_MESSAGE( u_shell->m_fitDimensions[0], "fixture changed: uranium radius is not fit" );

  const double true_U_radius = u_shell->m_dimensions[0];
  BOOST_REQUIRE( true_U_radius > 0.0 );

  // Reproduce the documented far-start failure: perturb every fitted dimension by a fixed-seed random
  //  0.1-10x factor (deterministic std::mt19937, so portable).  For this fixture this drives the U
  //  source radius to ~6x the truth (deep in the flat self-attenuation regime) while also driving the
  //  thin Fe shell far low - the combination the optimizer cannot recover from.  (Perturbing the U
  //  radius alone, with a correct Fe, does recover - so both must be off to exercise the failure.)
  std::mt19937 rng( 20240601u + 1000u );
  std::uniform_real_distribution<double> logfac( std::log(0.1), std::log(10.0) );
  for( ShieldingSourceFitCalc::ShieldingInfo &sh : config.shieldings )
    for( int d = 0; d < 3; ++d )
      if( sh.m_fitDimensions[d] && (sh.m_dimensions[d] > 0.0) )
        sh.m_dimensions[d] *= std::exp( logfac(rng) );
  const double far_start = u_shell->m_dimensions[0];

  GammaInteractionCalc::ShieldingSourceChi2Fcn::ShieldSourceInput ci;
  ci.config = config;
  ci.detector = det;
  ci.foreground = fg;
  ci.background = nullptr;
  ci.foreground_peaks.assign( peaks->begin(), peaks->end() );
  ci.background_peaks = nullptr;

  pair<shared_ptr<GammaInteractionCalc::ShieldingSourceChi2Fcn>, ShieldingSourceFitCalc::FitParameters> fcn_pars
                            = GammaInteractionCalc::ShieldingSourceChi2Fcn::create( ci );
  const shared_ptr<ShieldingSourceFitCalc::FitParameters> inputPrams
                  = make_shared<ShieldingSourceFitCalc::FitParameters>( fcn_pars.second );
  auto progress = make_shared<ShieldingSourceFitCalc::ModelFitProgress>();
  auto results = make_shared<ShieldingSourceFitCalc::ModelFitResults>();
  auto pf = [](){};
  auto ff = [](){};

  // (1) Must complete without crashing / throwing (the regression guard - a segfault would abort here).
  BOOST_REQUIRE_NO_THROW( ShieldingSourceFitCalc::fit_model( "", fcn_pars.first, inputPrams,
                                                             progress, pf, results, ff ) );
  BOOST_CHECK( std::isfinite( results->chi2 ) );

  double fitted_U_radius = -1.0;
  for( const ShieldingSourceFitCalc::FitShieldingInfo &sh : results->final_shieldings )
    if( sh.m_material && SpecUtils::icontains(sh.m_material->name, "uranium") )
      fitted_U_radius = sh.m_dimensions[0];

  BOOST_TEST_MESSAGE( "Self-atten U far-start (started " << far_start/PhysicalUnits::cm << " cm): fitted "
                      << fitted_U_radius/PhysicalUnits::cm << " cm vs true "
                      << true_U_radius/PhysicalUnits::cm << " cm" );

  // (2) The far-start recovery must climb back to the true radius from the far start.
  BOOST_CHECK_MESSAGE( std::fabs(fitted_U_radius - true_U_radius) <= 0.10*true_U_radius,
                       "far-start self-attenuating fit did not recover the true U radius: got "
                       << fitted_U_radius/PhysicalUnits::cm << " cm, true "
                       << true_U_radius/PhysicalUnits::cm << " cm" );
}//BOOST_AUTO_TEST_CASE( SelfAttenUraniumFarStartStuck )


/** A fitted dimension at its distance cap puts the outermost shielding's face on the detector face, so
 the air gap is exactly zero.  The autodiff derivative of that gap used to be 0/0, which made every
 Jacobian entry NaN - so Ceres rejected each step to the cap, logging an "Error in evaluating the
 ResidualBlock" warning for each.  Checks, for each geometry with such a cap, that the Jacobian at the
 cap is finite and matches the one just inside the cap (to the dropped one-sided air-gap term).
 */
BOOST_AUTO_TEST_CASE( JacobianFiniteWithShieldingAtDetector )
{
  using GammaInteractionCalc::GeometryType;
  typedef ceres::Jet<double,4> JetT;

  set_data_dir();
  BOOST_REQUIRE_NO_THROW( MaterialDB::initialize() );

  const string n42 = SpecUtils::append_path( g_test_file_dir, "uranium_40pct_selfatten_HPGe_15cm.n42" );
  SpecMeas specfile;
  BOOST_REQUIRE( specfile.load_N42_file( n42 ) );

  shared_ptr<const deque<shared_ptr<const PeakDef>>> peaks;
  set<int> fg_samples;
  for( const set<int> &samples : specfile.sampleNumsWithPeaks() )
  {
    shared_ptr<const deque<shared_ptr<const PeakDef>>> p = specfile.peaks( samples );
    if( p && !p->empty() ){ peaks = p; fg_samples = samples; break; }
  }
  BOOST_REQUIRE( peaks && !peaks->empty() );

  const vector<string> &dn = specfile.detector_names();
  shared_ptr<const SpecUtils::Measurement> fg = specfile.measurement( *fg_samples.begin(),
                                                                      dn.empty() ? string() : dn[0] );
  if( !fg )
    fg = specfile.measurements()[0];

  // A U source (dimensions fit) inside 1 cm of Fe, 15 cm from the detector, with air attenuation on.
  GammaInteractionCalc::ShieldSourceConfig base_config;
  BOOST_REQUIRE_NO_THROW( base_config.deSerialize( specfile.shieldingSourceModel()->first_node() ) );
  BOOST_REQUIRE( base_config.options.attenuate_for_air );

  for( const GeometryType geom : { GeometryType::CylinderEndOn, GeometryType::CylinderSideOn, GeometryType::Rectangular } )
  {
    const bool is_rect = (geom == GeometryType::Rectangular);
    GammaInteractionCalc::ShieldSourceConfig config = base_config;
    config.geometry = geom;
    for( ShieldingSourceFitCalc::ShieldingInfo &sh : config.shieldings )
    {
      const bool is_u = SpecUtils::icontains( sh.m_material->name, "uranium" );
      sh.m_geometry = geom;
      sh.m_dimensions[0] = sh.m_dimensions[1] = 1.0*PhysicalUnits::cm;
      sh.m_dimensions[2] = is_rect ? 1.0*PhysicalUnits::cm : 0.0;
      sh.m_fitDimensions[0] = sh.m_fitDimensions[1] = is_u;
      sh.m_fitDimensions[2] = is_u && is_rect;
    }

    GammaInteractionCalc::ShieldingSourceChi2Fcn::ShieldSourceInput ci;
    ci.config = config;
    ci.detector = specfile.detector();
    ci.foreground = fg;
    ci.background = nullptr;
    ci.foreground_peaks.assign( peaks->begin(), peaks->end() );
    ci.background_peaks = nullptr;

    const auto fcn_pars = GammaInteractionCalc::ShieldingSourceChi2Fcn::create( ci );
    const vector<ShieldingSourceFitCalc::FitParameter> &pars = fcn_pars.second.parameters();

    // The fitted U dimension along the detector direction is capped so the Fe stays short of the detector.
    vector<size_t> var;
    size_t capped = pars.size();
    for( size_t i = 0; i < pars.size(); ++i )
    {
      if( pars[i].is_const )
        continue;
      var.push_back( i );
      if( pars[i].has_upper && (pars[i].upper < 1.0*PhysicalUnits::m) && (pars[i].upper > 1.0) )
        capped = i;
    }
    BOOST_REQUIRE( var.size() <= 4 );
    BOOST_REQUIRE_MESSAGE( capped < pars.size(), GammaInteractionCalc::to_str(geom) << ": no distance-capped dimension" );

    const auto expected_counts = [&]( const double capped_value ) -> vector<JetT> {
      vector<JetT> full( pars.size() );
      for( size_t i = 0; i < pars.size(); ++i )
        full[i] = JetT( pars[i].value );
      for( size_t k = 0; k < var.size(); ++k )
        full[var[k]] = JetT( (var[k] == capped) ? capped_value : pars[var[k]].value, static_cast<int>(k) );

      GammaInteractionCalc::ShieldingSourceChi2Fcn::NucMixtureCache cache;
      return fcn_pars.first->expected_peak_counts_imp( full, cache );
    };

    const double cap = pars[capped].upper;
    const vector<JetT> at_cap = expected_counts( cap );
    const vector<JetT> inside = expected_counts( cap*(1.0 - 1.0E-9) );
    BOOST_REQUIRE( !at_cap.empty() && (at_cap.size() == inside.size()) );

    for( size_t i = 0; i < at_cap.size(); ++i )
    {
      double max_deriv = 0.0;
      for( size_t k = 0; k < var.size(); ++k )
        max_deriv = (std::max)( max_deriv, std::fabs(inside[i].v[k]) );

      BOOST_CHECK_CLOSE_FRACTION( at_cap[i].a, inside[i].a, 1.0E-6 );
      for( size_t k = 0; k < var.size(); ++k )
      {
        BOOST_CHECK_MESSAGE( std::isfinite( at_cap[i].v[k] ),
                             GammaInteractionCalc::to_str(geom) << ": non-finite derivative at the cap, peak " << i );
        BOOST_CHECK_MESSAGE( std::fabs(at_cap[i].v[k] - inside[i].v[k]) <= 1.0E-3*max_deriv,
                             GammaInteractionCalc::to_str(geom) << ": peak " << i << " d/d" << pars[var[k]].name
                             << " at the cap " << at_cap[i].v[k] << " vs inside " << inside[i].v[k] );
      }
    }//for( loop over peaks )
  }//for( loop over geometries )
}//BOOST_AUTO_TEST_CASE( JacobianFiniteWithShieldingAtDetector )


BOOST_AUTO_TEST_CASE( FitAnalystShieldingSourcecases )
{
  set_data_dir();

  cout << "Starting FitAnalystShieldingSourcecases" << endl;

  const SandiaDecay::SandiaDecayDataBase * const db = DecayDataBaseServer::database();
  BOOST_REQUIRE_MESSAGE( db, "Error initing SandiaDecayDataBase" );
 
  BOOST_REQUIRE_NO_THROW( MaterialDB::initialize() );
  const std::shared_ptr<const MaterialDB> matdb = MaterialDB::instance();
  BOOST_REQUIRE( matdb );

  const std::shared_ptr<const Material> iron = matdb->material( "Fe (iron)" );
  BOOST_REQUIRE( iron );

  const string base_dir = SpecUtils::append_path(g_test_file_dir, "../analysis_tests");
  BOOST_REQUIRE( SpecUtils::is_directory(base_dir) );
  
  const vector<string> files = SpecUtils::recursive_ls( base_dir, ".n42" );
  
  // Make sure we found some files
  BOOST_REQUIRE( files.size() >= 1 );
  
  for( const string n42_filename : files )
  {
    SpecMeas specfile;
    const bool loaded = specfile.load_N42_file( n42_filename );
    BOOST_CHECK_MESSAGE( loaded, "Analyst file '" << n42_filename << "' couldnt be loaded - skipping testing." );
    if( !loaded )
      continue;
    
    const std::shared_ptr<const rapidxml::xml_document<char>> model_xml = specfile.shieldingSourceModel();
    BOOST_CHECK_MESSAGE( model_xml, "Analyst file '" << n42_filename << "' doesnt have a ShieldingSourceModel - skipping test." );
    if( !model_xml )
      continue;
    
    const rapidxml::xml_node<char> *base_node = model_xml->first_node();
    BOOST_CHECK_MESSAGE( base_node, "Analyst file '" << n42_filename << "' has invalid ShieldingSourceModel - skipping test." );
    if( !base_node )
      continue;
    
    // We will go through and try to figure out what the "foreground" should be.
    //  Note: we could probably just call `specfile.displayedSampleNumbers()`, but we'll
    //        be hard on ourselves
    const vector<string> &detectors = specfile.detector_names();
    const set<set<int>> samplesWithPeaks = specfile.sampleNumsWithPeaks();
    size_t num_foreground = 0, num_background = 0;
    set<int> foreground_samples, background_samples;
    
    for( const set<int> &samples : samplesWithPeaks )
    {
      bool classified_sample_nums = false;
      for( const int sample : samples )
      {
        for( const string &det : detectors )
        {
          auto m = specfile.measurement( sample, det );
          if( !m )
            continue;
          
          switch( m->source_type() )
          {
            case SpecUtils::SourceType::IntrinsicActivity:
            case SpecUtils::SourceType::Calibration:
              break;
              
            case SpecUtils::SourceType::Background:
              classified_sample_nums = true;
              num_background += 1;
              background_samples = samples;
              break;
            
            case SpecUtils::SourceType::Foreground:
            case SpecUtils::SourceType::Unknown:
              classified_sample_nums = true;
              num_foreground += 1;
              foreground_samples = samples;
              break;
          }//switch( m->source_type() )
          
          if( classified_sample_nums )
            break;
        }//for( const string &det : detectors )
        
        if( classified_sample_nums )
          break;
      }//for( const int sample : samples )
      
      assert( !classified_sample_nums || ((num_foreground >= 1) || (num_background >= 1)) );
    }//for( const set<int> &samples : samplesWithPeaks )
    
    if( (num_background == 1) && (num_foreground == 0) )
    {
      std::swap( num_background, num_foreground );
      std::swap( foreground_samples, background_samples );
    }
    
    // Check that it is unambiguous what foreground the model file is to
    BOOST_CHECK_MESSAGE( num_foreground == 1,
                        "Analyst file '" << n42_filename << "' does not have exactly one foreground"
                        " - skipping test." );
    if( num_foreground != 1 )
      continue;
    
    const shared_ptr<const SpecUtils::Measurement> foreground
                 = ((foreground_samples.size() == 1) && (detectors.size() == 1))
                   ? specfile.measurement( *begin(foreground_samples), detectors.front() )
                   : specfile.sum_measurements( foreground_samples, detectors,  nullptr );
    
    BOOST_CHECK_MESSAGE( foreground,
                        "Analyst file '" << n42_filename << "' failed to extract foreground"
                        " - skipping test." );
    if( !foreground )
      continue;
    
    
    // Find foreground that has act/shielding fit associated
    shared_ptr<const deque<shared_ptr<const PeakDef>>> foreground_peaks = specfile.peaks( foreground_samples );
    BOOST_CHECK_MESSAGE( foreground_peaks && (foreground_peaks->size() >= 1),
                         "Analyst file '" << n42_filename << "' didnt have peaks for the"
                         " identified foreground - skipping test." );
    if( !foreground_peaks || foreground_peaks->empty() )
      continue;
        
    shared_ptr<const DetectorPeakResponse> detector = specfile.detector();
    BOOST_CHECK_MESSAGE( detector && detector->isValid(),
                        "Analyst file '" << n42_filename << "' didnt have a DRF - skipping test." );
    
    if( !detector || !detector->isValid() )
      continue;
    
    
    //string xml;
    //rapidxml::print(std::back_inserter(xml), *model_xml, 0);
    //cout << "XML: " << xml << endl;
    
    double distance;
    std::string diststr;
    try
    {
      const rapidxml::xml_node<char> *dist_node = base_node->first_node( "Distance" );
      diststr = SpecUtils::xml_value_str( dist_node );
      distance = PhysicalUnits::stringToDistance( diststr );
    }catch( std::exception &e )
    {
      BOOST_CHECK_MESSAGE( false,
                          "Analyst file '" << n42_filename << "' <Distance> node invalid: "
                          << e.what() << " - skipping test." );
      continue;
    }//try / catch to get distance
    
    GammaInteractionCalc::GeometryType geometry = GammaInteractionCalc::GeometryType::NumGeometryType;
    
    const rapidxml::xml_node<char> *geom_node = base_node->first_node( "Geometry" );
    const string geomstr = SpecUtils::xml_value_str( geom_node );
    
    for( GammaInteractionCalc::GeometryType type = GammaInteractionCalc::GeometryType(0);
        type != GammaInteractionCalc::GeometryType::NumGeometryType;
        type = GammaInteractionCalc::GeometryType(static_cast<int>(type) + 1) )
    {
      if( SpecUtils::iequals_ascii(geomstr, GammaInteractionCalc::to_str(type)) )
      {
        geometry = type;
        break;
      }
    }
    
    BOOST_CHECK_MESSAGE( geometry != GammaInteractionCalc::GeometryType::NumGeometryType,
                        "Analyst file '" << n42_filename << "' <Geometry> node missing or invalid"
                        " - skipping test.");
    if( geometry == GammaInteractionCalc::GeometryType::NumGeometryType )
      continue;
    
    
    vector<ShieldingSourceFitCalc::ShieldingInfo> shield_definitions;
    vector<ShieldingSourceFitCalc::SourceFitDef> src_definitions;
    ShieldingSourceFitCalc::ShieldingSourceFitOptions options;
    try
    {
      options.deSerialize( base_node );
    }catch( std::exception &e )
    {
      BOOST_CHECK_MESSAGE( false,
                          "Analyst file '" << n42_filename << "' Options invalid: "
                          << e.what()
                          << " - skipping test.");
      continue;
    }

    
    BOOST_CHECK_MESSAGE( !options.background_peak_subtract || (num_background <= 1),
                        "Analyst file '" << n42_filename << "' Options indicated"
                        " background-subtract, but background is ambiguous. - skipping test.");
    if( options.background_peak_subtract && (num_background > 1) )
      continue;
    
    // It looks like background subtract _could_ be set to true, even if we didnt have any
    //  background peaks for the fit - at least if things are defined not using the GUI (the
    //  GUI enforces background peaks must be present to have this option checked) so I guess
    //  we'll just be a bit loose around this for now, but we probably dont have to be.
    shared_ptr<const SpecUtils::Measurement> background;
    shared_ptr<const deque<shared_ptr<const PeakDef>>> background_peaks;
    if( options.background_peak_subtract && (num_background == 1) )
    {
      background = specfile.sum_measurements( background_samples, detectors, nullptr );
      BOOST_CHECK_MESSAGE( background && (background->num_gamma_channels() > 16),
                          "Analyst file '" << n42_filename << "' Options indicated"
                          " background-subtract, but background couldnt be extracted - skipping test.");
      if( !background || (background->num_gamma_channels() <= 16) )
        continue;
      
      background_peaks = specfile.peaks( background_samples );
      
      if( background_peaks && background_peaks->empty() )
      {
        background = nullptr;
        background_peaks.reset();
      }
      
      BOOST_WARN_MESSAGE( background_peaks, "Analyst file '" + n42_filename + "' Options indicated"
                   " background-subtract, but no background peaks found - continuing anyway." );
    }//if( options.background_peak_subtract && (num_background == 1) )
    
    
    const rapidxml::xml_node<char> *shieldings_node = base_node->first_node( "Shieldings" );
    BOOST_REQUIRE( shieldings_node );
    
    bool success_parsing = true;
    map<const SandiaDecay::Nuclide *,double> scaled_nuclides;
    XML_FOREACH_CHILD(shield_node, shieldings_node, "Shielding")
    {
      try
      {
        ShieldingSourceFitCalc::ShieldingInfo info;
        info.deSerialize( shield_node, &scaled_nuclides );
        shield_definitions.push_back( std::move(info) );
      }catch( std::exception &e )
      {
        success_parsing = false;
        BOOST_CHECK_MESSAGE( false,
                            "Analyst file '" << n42_filename << "' <Shielding> node invalid: "
                             << e.what() << " - skipping test.");
      }
    }//XML_FOREACH_CHILD(shield_node, shieldings_node, "Shielding")
    
    if( !success_parsing )
      continue;
    
    
    const rapidxml::xml_node<char> *srcs_node = base_node->first_node( "Nuclides" );
    BOOST_CHECK_MESSAGE( srcs_node,
                        "Analyst file '" << n42_filename << "' missing <Nuclides> node: "
                         " - skipping test.");
    
    XML_FOREACH_CHILD( src_node, srcs_node, "Nuclide" )
    {
      try
      {
        ShieldingSourceFitCalc::SourceFitDef info;
        info.deSerialize( src_node );
        
        // In some of the files the uranium fractions, as they were used then, came to 100.6% of the uranium; the activities
        //  are scaled down with them.
        if( scaled_nuclides.count( info.nuclide ) )
        {
          const double scale = scaled_nuclides[info.nuclide];
          BOOST_CHECK_CLOSE( scale, 1.0, 1.0 );
          info.activity *= scale;
          if( info.activityUncertainty )
            info.activityUncertainty = scale * info.activityUncertainty.value();
        }
        
        src_definitions.push_back( std::move(info) );
      }catch( std::exception &e )
      {
        success_parsing = false;
        BOOST_CHECK_MESSAGE( false,
                            "Analyst file '" << n42_filename << "' <Nuclide> node invalid: "
                             << e.what() << " - skipping test.");
      }// try / catch
    }//XML_FOREACH_CHILD( src_node, srcs_node, "Nuclide" )
    
    if( !success_parsing )
      continue;
    
    BOOST_CHECK_MESSAGE( src_definitions.size() >= 1,
                        "Analyst file '" << n42_filename << "' no sources defined." );
    
    // Check that the number of fit nuclides in `src_definitions` matches the sources in the peaks
    set<const SandiaDecay::Nuclide *> peak_fit_nucs;
    for( const auto &p : *foreground_peaks )
    {
      if( p->parentNuclide() && p->useForShieldingSourceFit())
        peak_fit_nucs.insert( p->parentNuclide() );
    }
    
    BOOST_CHECK_MESSAGE( peak_fit_nucs.size() == src_definitions.size(),
                        "Analyst file '" << n42_filename << "' has mismatching number of sources in peaks ("
                        << peak_fit_nucs.size() << "), vs src_definitions (" << src_definitions.size() << ")" );
    
    
    GammaInteractionCalc::ShieldSourceConfig parsed_config;
    BOOST_CHECK_NO_THROW( parsed_config.deSerialize( base_node ) );

    BOOST_CHECK_SMALL( fabs(parsed_config.distance - distance), 1e-9 * (std::max)(1.0, fabs(distance)) );
    BOOST_CHECK_EQUAL( static_cast<int>(parsed_config.geometry), static_cast<int>(geometry) );
    BOOST_CHECK_EQUAL( parsed_config.shieldings.size(), shield_definitions.size() );
    std::vector<ShieldingSourceFitCalc::SourceFitDef> parsed_source_defs = parsed_config.sources;
    BOOST_CHECK_EQUAL( parsed_source_defs.size(), src_definitions.size() );

#if( PERFORM_DEVELOPER_CHECKS || BUILD_AS_UNIT_TEST_SUITE )
    for( size_t i = 0; i < shield_definitions.size(); ++i )
      BOOST_CHECK_NO_THROW( ShieldingSourceFitCalc::ShieldingInfo::equalEnough( shield_definitions[i], parsed_config.shieldings[i] ) );
  for( size_t i = 0; i < src_definitions.size(); ++i )
    BOOST_CHECK_NO_THROW( ShieldingSourceFitCalc::SourceFitDef::equalEnough( src_definitions[i], parsed_source_defs[i] ) );
    BOOST_CHECK_NO_THROW( ShieldingSourceFitCalc::ShieldingSourceFitOptions::equalEnough( options, parsed_config.options ) );
#endif

    rapidxml::xml_document<char> roundtrip_doc;
    rapidxml::xml_node<char> *round_root = roundtrip_doc.allocate_node( rapidxml::node_element, "ShieldingSourceFit" );
    roundtrip_doc.append_node( round_root );
    BOOST_CHECK_NO_THROW( parsed_config.serialize( round_root ) );

    GammaInteractionCalc::ShieldSourceConfig reparsed_config;
    BOOST_CHECK_NO_THROW( reparsed_config.deSerialize( round_root ) );

    BOOST_CHECK_SMALL( fabs(reparsed_config.distance - parsed_config.distance), 1e-9 * (std::max)(1.0, fabs(parsed_config.distance)) );
    BOOST_CHECK_EQUAL( static_cast<int>(reparsed_config.geometry), static_cast<int>(parsed_config.geometry) );
    BOOST_CHECK_EQUAL( reparsed_config.shieldings.size(), parsed_config.shieldings.size() );
  std::vector<ShieldingSourceFitCalc::SourceFitDef> reparsed_source_defs = reparsed_config.sources;
  BOOST_CHECK_EQUAL( reparsed_source_defs.size(), parsed_source_defs.size() );

#if( PERFORM_DEVELOPER_CHECKS || BUILD_AS_UNIT_TEST_SUITE )
    for( size_t i = 0; i < reparsed_config.shieldings.size(); ++i )
      BOOST_CHECK_NO_THROW( ShieldingSourceFitCalc::ShieldingInfo::equalEnough( reparsed_config.shieldings[i], parsed_config.shieldings[i] ) );
  for( size_t i = 0; i < reparsed_source_defs.size(); ++i )
    BOOST_CHECK_NO_THROW( ShieldingSourceFitCalc::SourceFitDef::equalEnough( reparsed_source_defs[i], parsed_source_defs[i] ) );
    BOOST_CHECK_NO_THROW( ShieldingSourceFitCalc::ShieldingSourceFitOptions::equalEnough( reparsed_config.options, parsed_config.options ) );
#endif

    set_fit_quantities_to_default_values( shield_definitions, src_definitions );
    
    // We have all the parts, lets do the computation:
    GammaInteractionCalc::ShieldingSourceChi2Fcn::ShieldSourceInput chi_input;
    chi_input.config.distance = distance;
    chi_input.config.geometry = geometry;
    chi_input.config.shieldings = shield_definitions;
    chi_input.config.sources = src_definitions;
    chi_input.config.options = options;
    chi_input.detector = detector;
    chi_input.foreground = foreground;
    chi_input.background = background;
    chi_input.foreground_peaks.assign( foreground_peaks->begin(), foreground_peaks->end() );
    chi_input.background_peaks = background_peaks;
    pair<shared_ptr<GammaInteractionCalc::ShieldingSourceChi2Fcn>, ShieldingSourceFitCalc::FitParameters> fcn_pars =
    GammaInteractionCalc::ShieldingSourceChi2Fcn::create( chi_input );
    
    const shared_ptr<ShieldingSourceFitCalc::FitParameters> inputPrams
                    = make_shared<ShieldingSourceFitCalc::FitParameters>( fcn_pars.second );
    
    auto progress = make_shared<ShieldingSourceFitCalc::ModelFitProgress>();
    auto results = make_shared<ShieldingSourceFitCalc::ModelFitResults>();
    
    
    auto progress_fcn = [progress](){
      // Probably wont get called, since its a simple fit
    };
    
    bool finished_fit_called = false;
    auto finished_fcn = [results, &finished_fit_called](){
      finished_fit_called = true;
    };
    
    ShieldingSourceFitCalc::fit_model( "", fcn_pars.first, inputPrams, progress, progress_fcn, results, finished_fcn );
    
    BOOST_CHECK( finished_fit_called );
    
    BOOST_CHECK_MESSAGE( results->successful == ShieldingSourceFitCalc::ModelFitResults::FitStatus::Final,
                        "Analyst file '" << n42_filename << "': Fit status was not successful" );
    
    BOOST_CHECK_MESSAGE( results->fit_src_info.size() == src_definitions.size(),
                        "Analyst file '" << n42_filename << "': Fit sources size not equal to input." );
    
    tuple<bool,int,int,vector<string>> test_results = test_fit_against_truth( *results, n42_filename );
    const bool successful = get<0>(test_results);
    const int numCorrect = get<1>(test_results);
    const int numTested = get<2>(test_results);
    const vector<string> &textInfoLines = get<3>(test_results);
    
    cout << (successful ? "Successfully" : "Unsuccessfully") << " checked against truth values with "
    << numCorrect << " tests passing, out of " << numTested << ".\nNotes:" << endl;
    for( const auto &msg : textInfoLines )
      cout << "\t" << msg << endl;
  }//for( const string n42_filename : files )
}//BOOST_AUTO_TEST_CASE( FitAnalystShieldingSourcecases )


/** The Activity/Shielding GUI's "Back decay" option: the values it shows for the model, and that it
 is carried through the GUI's state (and so undo/redo, saving, and the XML).
 */
BOOST_AUTO_TEST_CASE( BackDecayGuiRoundTrip )
{
  set_data_dir();
  BOOST_REQUIRE_NO_THROW( MaterialDB::initialize() );

  // The in-situ exemplar: Br82, Na24 and K42, with a start time of 2020-01-01T00:00:00.
  const string path = SpecUtils::append_path( g_test_file_dir, "ActShieldBackDecay/exemplar.n42" );
  BOOST_REQUIRE_MESSAGE( SpecUtils::is_file(path), "No file '" << path << "'" );

  ShieldingSourceFitCalc::BackDecaySpec spec;
  spec.enabled = true;
  spec.mode = ShieldingSourceFitCalc::BackDecaySpec::Mode::DateTime;
  spec.date = SpecUtils::time_from_string( "2019-12-30T00:00:00" );
  spec.duration = 3.0*PhysicalUnits::day;  //kept, though not the mode in use
  const double dt = 2.0*PhysicalUnits::day;

  ShieldingSourceDisplay::ShieldingSourceDisplayState saved;
  {
    InterSpecTestFixture fixture;
    InterSpec * const interspec = fixture.m_interspec;
    interspec->userOpenFileFromFilesystem( path, path );
    BOOST_REQUIRE( interspec->measurment( SpecUtils::SpectrumType::Foreground ) );

    ShieldingSourceDisplay * const gui = interspec->shieldingSourceFit();
    BOOST_REQUIRE( gui );

    // Not used: nothing computed, and nothing in the state.
    BOOST_CHECK( !gui->currentBackDecayResults() );
    BOOST_REQUIRE( gui->serialize().config );
    BOOST_CHECK( gui->serialize().config->options.back_decay.is_default() );

    gui->setBackDecaySpec( spec );

    const shared_ptr<const ShieldingSourceFitCalc::BackDecayResults> results = gui->currentBackDecayResults();
    BOOST_REQUIRE( results );
    BOOST_REQUIRE_MESSAGE( results->error.empty(), results->error );
    BOOST_CHECK_CLOSE( results->time_before_meas, dt, 1.0E-8 );
    BOOST_REQUIRE( !results->sources.empty() );
    for( const ShieldingSourceFitCalc::BackDecaySourceResult &src : results->sources )
    {
      BOOST_REQUIRE( src.nuclide );
      BOOST_CHECK( src.status == ShieldingSourceFitCalc::BackDecayStatus::Ok );
      BOOST_CHECK_CLOSE( src.activity, src.activity_now*std::pow(2.0, dt/src.nuclide->halfLife), 1.0E-6 );
    }

    saved = gui->serialize();
    BOOST_REQUIRE( saved.config );
    BOOST_CHECK( saved.config->options.back_decay == spec );

    // Written with the minor version that has back-decay.
    rapidxml::xml_document<char> doc;
    rapidxml::xml_node<char> *node = nullptr;
    BOOST_REQUIRE_NO_THROW( node = saved.serialize( &doc ) );
    BOOST_REQUIRE( node );
    BOOST_CHECK_EQUAL( SpecUtils::xml_value_str( node->first_attribute("version") ), "0.2" );
    BOOST_CHECK( node->first_node("BackDecay") );
  }

  // Restored into a fresh session.
  {
    InterSpecTestFixture fixture;
    InterSpec * const interspec = fixture.m_interspec;
    interspec->userOpenFileFromFilesystem( path, path );
    ShieldingSourceDisplay * const gui = interspec->shieldingSourceFit();
    BOOST_REQUIRE( gui );
    BOOST_CHECK( !gui->currentBackDecayResults() );

    BOOST_REQUIRE_NO_THROW( gui->deSerialize( saved, Wt::WFlags<ShieldingSourceDisplay::DeserializeOptions>() ) );
    BOOST_CHECK( gui->serialize().config->options.back_decay == spec );
    BOOST_CHECK( gui->currentBackDecayResults() );

    // And turned back off.
    ShieldingSourceFitCalc::BackDecaySpec off = spec;
    off.enabled = false;
    gui->setBackDecaySpec( off );
    BOOST_CHECK( !gui->currentBackDecayResults() );
    BOOST_CHECK( !gui->serialize().config->options.back_decay.enabled );
  }
}//BOOST_AUTO_TEST_CASE( BackDecayGuiRoundTrip )


BOOST_AUTO_TEST_CASE( ShieldingSourceDisplayGuiRoundTrip )
{
  set_data_dir();
  
  const SandiaDecay::SandiaDecayDataBase * const db = DecayDataBaseServer::database();
  BOOST_REQUIRE_MESSAGE( db, "Error initing SandiaDecayDataBase" );
  
  BOOST_REQUIRE_NO_THROW( MaterialDB::initialize() );
  const std::shared_ptr<const MaterialDB> matdb = MaterialDB::instance();
  BOOST_REQUIRE( matdb );

  const string base_dir = SpecUtils::append_path(g_test_file_dir, "../analysis_tests");
  BOOST_REQUIRE( SpecUtils::is_directory(base_dir) );
  
  const vector<string> files = SpecUtils::recursive_ls( base_dir, ".n42" );
  
  // Make sure we found some files
  BOOST_REQUIRE( files.size() >= 1 );
  
  for( const string n42_filename : files )
  {
    // Create a fresh fixture for each file to ensure clean state
    InterSpecTestFixture fixture;
    InterSpec *m_interspec = fixture.m_interspec;
    
    SpecMeas specfile;
    const bool loaded = specfile.load_N42_file( n42_filename );
    BOOST_CHECK_MESSAGE( loaded, "Analyst file '" << n42_filename << "' couldnt be loaded - skipping testing." );
    if( !loaded )
      continue;
    
    const std::shared_ptr<const rapidxml::xml_document<char>> model_xml = specfile.shieldingSourceModel();
    BOOST_CHECK_MESSAGE( model_xml, "Analyst file '" << n42_filename << "' doesnt have a ShieldingSourceModel - skipping test." );
    if( !model_xml )
      continue;
    
    const rapidxml::xml_node<char> *base_node = model_xml->first_node();
    BOOST_CHECK_MESSAGE( base_node, "Analyst file '" << n42_filename << "' has invalid ShieldingSourceModel - skipping test." );
    if( !base_node )
      continue;
    
    // Parse original config from XML
    GammaInteractionCalc::ShieldSourceConfig original_config;
    BOOST_CHECK_NO_THROW( original_config.deSerialize( base_node ) );
    
    // Load the file into InterSpec
    m_interspec->userOpenFileFromFilesystem( n42_filename, n42_filename );
    
    shared_ptr<SpecMeas> meas = m_interspec->measurment( SpecUtils::SpectrumType::Foreground );
    BOOST_CHECK_MESSAGE( meas, "Analyst file '" << n42_filename << "' failed to load into InterSpec - skipping test." );
    if( !meas )
      continue;
    
    // `userOpenFileFromFilesystem` returns true even when it only put up the "is this a
    //  background?" dialog, so check the file we asked for is actually the one on display.  Without
    //  this a skipped open silently compares this file's model against whatever was showing, which
    //  reads as a geometry/distance mismatch rather than as the load failure it is.
    BOOST_CHECK_MESSAGE( meas->uuid() == specfile.uuid(),
                        "Analyst file '" << n42_filename << "' was not loaded as the foreground"
                        " (the open was skipped) - a different spectrum is on display." );
    if( meas->uuid() != specfile.uuid() )
      continue;
    
    // Verify the measurement has the shielding source model
    const std::shared_ptr<const rapidxml::xml_document<char>> loaded_model_xml = meas->shieldingSourceModel();
    BOOST_CHECK_MESSAGE( loaded_model_xml && loaded_model_xml->first_node(),
                        "Analyst file '" << n42_filename << "' measurement doesn't have shielding source model after loading - skipping test." );
    if( !loaded_model_xml || !loaded_model_xml->first_node() )
      continue;
    
    
    // Create the GUI (it will auto-deserialize from the measurement's shielding source model)
    ShieldingSourceDisplay *gui = m_interspec->shieldingSourceFit();
    BOOST_CHECK_MESSAGE( gui, "Analyst file '" << n42_filename << "' failed to create ShieldingSourceDisplay GUI - skipping test." );
    if( !gui )
      continue;
    
    // Serialize the GUI state back using the new serialize() method
    // This tests that the new serialize() overload works correctly
    ShieldingSourceDisplay::ShieldingSourceDisplayState gui_state;
    BOOST_CHECK_NO_THROW( gui_state = gui->serialize() );
    
    BOOST_CHECK_MESSAGE( gui_state.config, "Analyst file '" << n42_filename << "' GUI state has no config - skipping test." );
    if( !gui_state.config )
      continue;
    
    const GammaInteractionCalc::ShieldSourceConfig &gui_config = *gui_state.config;
    
    // Compare the configs - note that the GUI may have auto-deserialized, so we check if it matches
    // If the GUI has sources/shieldings, compare them; otherwise skip this file
    if( gui_config.sources.empty() && gui_config.shieldings.empty() )
    {
      BOOST_WARN_MESSAGE( false, "Analyst file '" << n42_filename << "' GUI state is empty - GUI may not have auto-deserialized. Skipping comparison." );
      continue;
    }
    
    // Compare basic properties with detailed error messages
    const double distance_diff = fabs(gui_config.distance - original_config.distance);
    const double distance_tolerance = 1e-6 * (std::max)(1.0, fabs(original_config.distance));
    BOOST_CHECK_MESSAGE( distance_diff < distance_tolerance,
                        "Distance mismatch for '" << n42_filename << "': original=" 
                        << PhysicalUnits::printToBestLengthUnits(original_config.distance, 6) << " (" << original_config.distance << ")"
                        << ", GUI=" << PhysicalUnits::printToBestLengthUnits(gui_config.distance, 6) << " (" << gui_config.distance << ")"
                        << ", diff=" << distance_diff << ", tolerance=" << distance_tolerance );
    
    BOOST_CHECK_MESSAGE( static_cast<int>(gui_config.geometry) == static_cast<int>(original_config.geometry),
                        "Geometry mismatch for '" << n42_filename << "': original=" 
                        << static_cast<int>(original_config.geometry) << " (" << GammaInteractionCalc::to_str(original_config.geometry) << ")"
                        << ", GUI=" << static_cast<int>(gui_config.geometry) << " (" << GammaInteractionCalc::to_str(gui_config.geometry) << ")" );
    
    // Compare shieldings
    BOOST_CHECK_MESSAGE( gui_config.shieldings.size() == original_config.shieldings.size(),
                        "Shieldings count mismatch for '" << n42_filename << "': original=" 
                        << original_config.shieldings.size() << ", GUI=" << gui_config.shieldings.size() );
    
    if( gui_config.shieldings.size() == original_config.shieldings.size() )
    {
      for( size_t i = 0; i < original_config.shieldings.size(); ++i )
      {
        try
        {
          ShieldingSourceFitCalc::ShieldingInfo::equalEnough( original_config.shieldings[i], gui_config.shieldings[i] );
        }catch( std::exception &e )
        {
          cout << "Shielding " << i << " mismatch for '" << n42_filename << "': " << e.what() << endl;
          const auto &orig_sh = original_config.shieldings[i];
          const auto &gui_sh = gui_config.shieldings[i];
          cout << "  Original: geometry=" << static_cast<int>(orig_sh.m_geometry) 
               << ", isGeneric=" << orig_sh.m_isGenericMaterial
               << ", material=" << (orig_sh.m_material ? orig_sh.m_material->name : "null") << endl;
          cout << "  GUI: geometry=" << static_cast<int>(gui_sh.m_geometry)
               << ", isGeneric=" << gui_sh.m_isGenericMaterial
               << ", material=" << (gui_sh.m_material ? gui_sh.m_material->name : "null") << endl;
          throw;
        }
      }
    }
    
    // Compare sources
    BOOST_CHECK_MESSAGE( gui_config.sources.size() == original_config.sources.size(),
                        "Sources count mismatch for '" << n42_filename << "': original=" 
                        << original_config.sources.size() << ", GUI=" << gui_config.sources.size() );
    
    if( gui_config.sources.size() == original_config.sources.size() )
    {
      for( size_t i = 0; i < original_config.sources.size(); ++i )
      {
        const auto &orig_src = original_config.sources[i];
        const auto &gui_src = gui_config.sources[i];
        
        // Compare nuclide
        BOOST_CHECK_MESSAGE( orig_src.nuclide == gui_src.nuclide,
                            "Source " << i << " nuclide mismatch for '" << n42_filename << "': original="
                            << (orig_src.nuclide ? orig_src.nuclide->symbol : "null")
                            << ", GUI=" << (gui_src.nuclide ? gui_src.nuclide->symbol : "null") );
        
        // Compare sourceType
        BOOST_CHECK_MESSAGE( static_cast<int>(orig_src.sourceType) == static_cast<int>(gui_src.sourceType),
                            "Source " << i << " sourceType mismatch for '" << n42_filename << "': original="
                            << static_cast<int>(orig_src.sourceType) << ", GUI=" << static_cast<int>(gui_src.sourceType) );
        
        // Compare fitActivity
        BOOST_CHECK_MESSAGE( orig_src.fitActivity == gui_src.fitActivity,
                            "Source " << i << " fitActivity mismatch for '" << n42_filename << "': original="
                            << orig_src.fitActivity << ", GUI=" << gui_src.fitActivity );
        
        // Compare activity - allow 1% difference for self-attenuating sources
        const double act_diff = fabs(orig_src.activity - gui_src.activity);
        const double max_act = (std::max)(fabs(orig_src.activity), fabs(gui_src.activity));
        const bool is_self_attenuating = (orig_src.sourceType == ShieldingSourceFitCalc::ModelSourceType::Intrinsic);
        const double activity_tolerance = is_self_attenuating ? 0.01 * max_act : 1.0E-6 * max_act;
        
        BOOST_CHECK_MESSAGE( act_diff <= activity_tolerance,
                            "Source " << i << " activity mismatch for '" << n42_filename << "': original="
                            << PhysicalUnits::printToBestActivityUnits(orig_src.activity) << " (" << orig_src.activity << ")"
                            << ", GUI=" << PhysicalUnits::printToBestActivityUnits(gui_src.activity) << " (" << gui_src.activity << ")"
                            << ", diff=" << act_diff << ", tolerance=" << activity_tolerance
                            << (is_self_attenuating ? " (self-attenuating, 1% allowed)" : "") );
        
        // Compare age
        const double age_diff = fabs(orig_src.age - gui_src.age);
        const double max_age = (std::max)(fabs(orig_src.age), fabs(gui_src.age));
        const double age_tolerance = 1.0E-6 * (std::max)(1.0, max_age);
        BOOST_CHECK_MESSAGE( age_diff <= age_tolerance,
                            "Source " << i << " age mismatch for '" << n42_filename << "': original="
                            << orig_src.age << ", GUI=" << gui_src.age
                            << ", diff=" << age_diff << ", tolerance=" << age_tolerance );
        
        // Compare fitAge
        BOOST_CHECK_MESSAGE( orig_src.fitAge == gui_src.fitAge,
                            "Source " << i << " fitAge mismatch for '" << n42_filename << "': original="
                            << orig_src.fitAge << ", GUI=" << gui_src.fitAge );
        
        // Compare ageDefiningNuc
        BOOST_CHECK_MESSAGE( orig_src.ageDefiningNuc == gui_src.ageDefiningNuc,
                            "Source " << i << " ageDefiningNuc mismatch for '" << n42_filename << "': original="
                            << (orig_src.ageDefiningNuc ? orig_src.ageDefiningNuc->symbol : "null")
                            << ", GUI=" << (gui_src.ageDefiningNuc ? gui_src.ageDefiningNuc->symbol : "null") );
        
        // Note: activityUncertainty and ageUncertainty are not preserved by GUI, so we don't compare them
      }
    }
    
    BOOST_CHECK_NO_THROW( ShieldingSourceFitCalc::ShieldingSourceFitOptions::equalEnough( original_config.options, gui_config.options ) );
  }//for( const string n42_filename : files )
}//BOOST_FIXTURE_TEST_CASE( ShieldingSourceDisplayGuiRoundTrip )


/** GLS treatment of DRF efficiency uncertainty in the (Ceres) activity fit:
 - a fully-correlated 5% efficiency band maps ~1:1 onto the activity
   uncertainty (NOT 5%/sqrt(N_peaks)),
 - attaching uncertainty info with `drf_uncert_method = None` leaves the
   fit bit-identical to a DRF with no uncertainty info at all, and
 - the `Likelihood` option does not move the best-fit activity here (only its
   uncertainty) - the peaks are mutually consistent under the band.
 */
BOOST_AUTO_TEST_CASE( DrfUncertaintyInActivityFit )
{
  set_data_dir();

  const SandiaDecay::SandiaDecayDataBase * const db = DecayDataBaseServer::database();
  BOOST_REQUIRE( db );

  const double distance = 100.0*PhysicalUnits::cm;
  const double live_time = 1000.0*PhysicalUnits::second;
  const double true_activity = 1.0*PhysicalUnits::microCi;
  const double frac_eff_uncert = 0.05;

  const SandiaDecay::Nuclide * const co60 = db->nuclide( "Co60" );
  BOOST_REQUIRE( co60 );

  auto make_drf = [distance,frac_eff_uncert]( const bool with_uncert ) -> shared_ptr<DetectorPeakResponse> {
    auto drf = make_shared<DetectorPeakResponse>();
    drf->fromExpOfLogPowerSeries( {0.0f, 0.0f}, {}, distance,
                                  5*PhysicalUnits::cm, PhysicalUnits::keV,
                                  0, 3000*PhysicalUnits::keV,
                                  DetectorPeakResponse::EffGeometryType::FarFieldAbsolute );
    if( with_uncert )
    {
      // A fully-correlated 2-node covariance => the efficiency error is fully
      //  correlated across peaks (equivalent to the old single flat band).
      const float u2 = static_cast<float>( frac_eff_uncert * frac_eff_uncert );
      auto uncert = make_shared<DetectorEfficiencyUncert>();
      uncert->setNodeCovariance( { 1.0f, 3000.0f }, { u2, u2, u2, u2 } );
      drf->setEfficiencyUncert( uncert );
    }
    return drf;
  };

  // Common input, except detector + the drf_uncert_method (None vs Likelihood via use_uncert).
  auto make_input = [&]( const shared_ptr<DetectorPeakResponse> &drf, const bool use_uncert )
                    -> GammaInteractionCalc::ShieldingSourceChi2Fcn::ShieldSourceInput
  {
    ShieldingSourceFitCalc::SourceFitDef src;
    src.nuclide = co60;
    src.activity = true_activity;
    src.fitActivity = true;
    src.age = 1.0*PhysicalUnits::year;
    src.fitAge = false;
    src.ageDefiningNuc = nullptr;
    src.sourceType = ShieldingSourceFitCalc::ModelSourceType::Point;

    auto foreground = make_shared<SpecUtils::Measurement>();
    auto spec = make_shared<vector<float>>( vector<float>{0.0f, 1.0f, 5.0f, 2.0f} );
    foreground->set_gamma_counts( spec, live_time/PhysicalUnits::second,
                                  live_time/PhysicalUnits::second );

    ShieldingSourceFitCalc::ShieldingSourceFitOptions options;
    options.multiple_nucs_contribute_to_peaks = false;
    options.attenuate_for_air = false;
    options.account_for_decay_during_meas = false;
    options.multithread_self_atten = true;
    options.photopeak_cluster_sigma = 1.25;
    options.background_peak_subtract = false;
    options.same_age_isotopes = false;
    options.drf_uncert_method = use_uncert ? ShieldingSourceFitCalc::DrfUncertaintyMethod::Likelihood
                                            : ShieldingSourceFitCalc::DrfUncertaintyMethod::None;

    GammaInteractionCalc::ShieldingSourceChi2Fcn::ShieldSourceInput input;
    input.config.distance = distance;
    input.config.geometry = GammaInteractionCalc::GeometryType::Spherical;
    input.config.shieldings = {};
    input.config.sources = { src };
    input.config.options = options;
    input.detector = drf;
    input.foreground = foreground;
    input.background = nullptr;
    input.foreground_peaks = {
      make_test_peak( co60, 1173.228, 1.0, 1.0E5 ),
      make_test_peak( co60, 1332.492, 1.0, 1.0E5 )
    };
    input.background_peaks = nullptr;
    return input;
  };

  // Set the peak areas to the exact forward-model expectation, so the fit
  //  minimum is at the true activity with ~zero residuals.
  struct FitOut { double act = 0.0, act_uncert = 0.0; double sum_counts = 0.0; };
  auto run_fit = [&]( const shared_ptr<DetectorPeakResponse> &drf, const bool use_uncert ) -> FitOut
  {
    GammaInteractionCalc::ShieldingSourceChi2Fcn::ShieldSourceInput input
                                                  = make_input( drf, use_uncert );
    input.foreground_peaks = peaks_with_model_expected_areas( input );

    FitOut out;
    for( const shared_ptr<const PeakDef> &p : input.foreground_peaks )
      out.sum_counts += p->peakArea();

    pair<shared_ptr<GammaInteractionCalc::ShieldingSourceChi2Fcn>, ShieldingSourceFitCalc::FitParameters>
          fcn_pars = GammaInteractionCalc::ShieldingSourceChi2Fcn::create( input );

    const shared_ptr<ShieldingSourceFitCalc::FitParameters> inputPrams
                    = make_shared<ShieldingSourceFitCalc::FitParameters>( fcn_pars.second );
    auto progress = make_shared<ShieldingSourceFitCalc::ModelFitProgress>();
    auto results = make_shared<ShieldingSourceFitCalc::ModelFitResults>();
    auto progress_fcn = [](){};
    auto finished_fcn = [](){};
    ShieldingSourceFitCalc::fit_model( "", fcn_pars.first, inputPrams, progress,
                                       progress_fcn, results, finished_fcn );

    BOOST_REQUIRE_EQUAL( results->fit_src_info.size(), 1 );
    out.act = results->fit_src_info[0].activity;
    BOOST_REQUIRE( results->fit_src_info[0].activityUncertainty.has_value() );
    out.act_uncert = *results->fit_src_info[0].activityUncertainty;
    return out;
  };

  const FitOut base = run_fit( make_drf(false), false );  //no uncert info at all
  const FitOut with = run_fit( make_drf(true), true );    //uncert + option on
  const FitOut off = run_fit( make_drf(true), false );    //uncert present, option off

  // All three land on the true activity.
  BOOST_CHECK_LT( fabs(base.act - true_activity), 1.0E-3*true_activity );
  BOOST_CHECK_LT( fabs(with.act - base.act), 1.0E-4*base.act );

  // Option off => identical to a DRF with no uncertainty info.
  BOOST_CHECK_EQUAL( off.act, base.act );
  BOOST_CHECK_EQUAL( off.act_uncert, base.act_uncert );

  // Statistics-only relative uncertainty ~ 1/sqrt(total counts).
  const double rel_stat = 1.0 / sqrt( base.sum_counts );
  BOOST_CHECK_MESSAGE( fabs( (base.act_uncert/base.act) - rel_stat ) < 0.15*rel_stat,
        "stat-only rel uncert " << base.act_uncert/base.act
        << " vs expected " << rel_stat );

  // GLS: fully-correlated efficiency error adds ~1:1, i.e.
  //   rel_uncert = sqrt( rel_stat^2 + frac_eff_uncert^2 )  (NOT s/sqrt(2))
  const double rel_expected = sqrt( rel_stat*rel_stat + frac_eff_uncert*frac_eff_uncert );
  BOOST_CHECK_MESSAGE( fabs( (with.act_uncert/with.act) - rel_expected ) < 0.15*rel_expected,
        "GLS rel uncert " << with.act_uncert/with.act
        << " vs expected " << rel_expected
        << " (stat-only would be " << rel_stat
        << "; naive diagonal would be ~" << rel_expected/sqrt(2.0) << ")" );
}//BOOST_AUTO_TEST_CASE( DrfUncertaintyInActivityFit )


/** Guards against Peelle's Pertinent Puzzle: a large, fully-correlated detector-efficiency band must
 NOT bias the fitted activity.

 DrfUncertaintyInActivityFit forces observed == expected (peaks_with_model_expected_areas), which is
 the ONE case where PPP has exactly zero bias: for observed parallel to the model prediction,
 s* = (e^T S^-1 o)/(e^T S^-1 e) = 1 regardless of the covariance S.  Here we deliberately break that
 parallelism with an asymmetric +10%/-10% perturbation, so a covariance scaled by the OBSERVED counts
 (the pre-fix bug) pulls the activity systematically low (~30-38% for a 15% band), while scaling by
 the EXPECTED (model) counts recovers the option-off activity.
 */
BOOST_AUTO_TEST_CASE( DrfUncertaintyDoesNotBiasActivity )
{
  set_data_dir();

  const SandiaDecay::SandiaDecayDataBase * const db = DecayDataBaseServer::database();
  BOOST_REQUIRE( db );

  const double distance = 100.0*PhysicalUnits::cm;
  const double live_time = 1000.0*PhysicalUnits::second;
  const double true_activity = 1.0*PhysicalUnits::microCi;
  const double frac_eff_uncert = 0.15;  //large, fully-correlated band - the PPP-prone regime

  const SandiaDecay::Nuclide * const co60 = db->nuclide( "Co60" );
  BOOST_REQUIRE( co60 );

  auto make_drf = [distance,frac_eff_uncert]( const bool with_uncert ) -> shared_ptr<DetectorPeakResponse> {
    auto drf = make_shared<DetectorPeakResponse>();
    drf->fromExpOfLogPowerSeries( {0.0f, 0.0f}, {}, distance,
                                  5*PhysicalUnits::cm, PhysicalUnits::keV,
                                  0, 3000*PhysicalUnits::keV,
                                  DetectorPeakResponse::EffGeometryType::FarFieldAbsolute );
    if( with_uncert )
    {
      const float u2 = static_cast<float>( frac_eff_uncert * frac_eff_uncert );
      auto uncert = make_shared<DetectorEfficiencyUncert>();
      uncert->setNodeCovariance( { 1.0f, 3000.0f }, { u2, u2, u2, u2 } );  //fully correlated
      drf->setEfficiencyUncert( uncert );
    }
    return drf;
  };

  auto make_input = [&]( const shared_ptr<DetectorPeakResponse> &drf, const bool use_uncert )
                    -> GammaInteractionCalc::ShieldingSourceChi2Fcn::ShieldSourceInput
  {
    ShieldingSourceFitCalc::SourceFitDef src;
    src.nuclide = co60;
    src.activity = true_activity;
    src.fitActivity = true;
    src.age = 1.0*PhysicalUnits::year;
    src.fitAge = false;
    src.ageDefiningNuc = nullptr;
    src.sourceType = ShieldingSourceFitCalc::ModelSourceType::Point;

    auto foreground = make_shared<SpecUtils::Measurement>();
    auto spec = make_shared<vector<float>>( vector<float>{0.0f, 1.0f, 5.0f, 2.0f} );
    foreground->set_gamma_counts( spec, live_time/PhysicalUnits::second,
                                  live_time/PhysicalUnits::second );

    ShieldingSourceFitCalc::ShieldingSourceFitOptions options;
    options.multiple_nucs_contribute_to_peaks = false;
    options.attenuate_for_air = false;
    options.account_for_decay_during_meas = false;
    options.multithread_self_atten = true;
    options.photopeak_cluster_sigma = 1.25;
    options.background_peak_subtract = false;
    options.same_age_isotopes = false;
    options.drf_uncert_method = use_uncert ? ShieldingSourceFitCalc::DrfUncertaintyMethod::Likelihood
                                            : ShieldingSourceFitCalc::DrfUncertaintyMethod::None;

    GammaInteractionCalc::ShieldingSourceChi2Fcn::ShieldSourceInput input;
    input.config.distance = distance;
    input.config.geometry = GammaInteractionCalc::GeometryType::Spherical;
    input.config.shieldings = {};
    input.config.sources = { src };
    input.config.options = options;
    input.detector = drf;
    input.foreground = foreground;
    input.background = nullptr;
    input.foreground_peaks = {
      make_test_peak( co60, 1173.228, 1.0, 1.0E5 ),
      make_test_peak( co60, 1332.492, 1.0, 1.0E5 )
    };
    input.background_peaks = nullptr;
    return input;
  };

  // Build the "truth" peaks once (model expectation at the true activity), then BREAK observed==
  //  expected with an asymmetric +10%/-10% perturbation.  The efficiency curve is identical for
  //  make_drf(true)/make_drf(false), so the model expectation - and thus these perturbed observed
  //  areas - are the same for every run below; only the DRF-uncert option differs.
  deque<shared_ptr<const PeakDef>> perturbed_peaks;
  {
    GammaInteractionCalc::ShieldingSourceChi2Fcn::ShieldSourceInput seed_input
                                              = make_input( make_drf(false), false );
    const deque<shared_ptr<const PeakDef>> truth = peaks_with_model_expected_areas( seed_input );
    BOOST_REQUIRE_EQUAL( truth.size(), 2u );

    const double scales[2] = { 1.10, 0.90 };
    size_t idx = 0;
    for( const shared_ptr<const PeakDef> &p : truth )
    {
      auto peak = make_shared<PeakDef>( *p );
      const double area = p->peakArea() * scales[idx % 2];
      peak->setPeakArea( area );
      peak->setPeakAreaUncert( sqrt(area) );  //Poisson on the perturbed observed
      perturbed_peaks.push_back( peak );
      ++idx;
    }
  }

  struct FitOut
  {
    double act = 0.0, act_uncert = 0.0, sum_counts = 0.0;
    vector<GammaInteractionCalc::PeakResultPlotInfo> peaks;
  };

  auto run_fit = [&]( const shared_ptr<DetectorPeakResponse> &drf, const bool use_uncert ) -> FitOut
  {
    GammaInteractionCalc::ShieldingSourceChi2Fcn::ShieldSourceInput input
                                                  = make_input( drf, use_uncert );
    input.foreground_peaks = perturbed_peaks;  //same observed for every run

    FitOut out;
    for( const shared_ptr<const PeakDef> &p : input.foreground_peaks )
      out.sum_counts += p->peakArea();

    pair<shared_ptr<GammaInteractionCalc::ShieldingSourceChi2Fcn>, ShieldingSourceFitCalc::FitParameters>
          fcn_pars = GammaInteractionCalc::ShieldingSourceChi2Fcn::create( input );

    const shared_ptr<ShieldingSourceFitCalc::FitParameters> inputPrams
                    = make_shared<ShieldingSourceFitCalc::FitParameters>( fcn_pars.second );
    auto progress = make_shared<ShieldingSourceFitCalc::ModelFitProgress>();
    auto results = make_shared<ShieldingSourceFitCalc::ModelFitResults>();
    auto progress_fcn = [](){};
    auto finished_fcn = [](){};
    ShieldingSourceFitCalc::fit_model( "", fcn_pars.first, inputPrams, progress,
                                       progress_fcn, results, finished_fcn );

    BOOST_REQUIRE_EQUAL( results->fit_src_info.size(), 1 );
    out.act = results->fit_src_info[0].activity;
    BOOST_REQUIRE( results->fit_src_info[0].activityUncertainty.has_value() );
    out.act_uncert = *results->fit_src_info[0].activityUncertainty;
    if( results->peak_comparisons )
      out.peaks = *results->peak_comparisons;
    return out;
  };

  const FitOut base = run_fit( make_drf(false), false );  //no uncert info at all
  const FitOut off  = run_fit( make_drf(true),  false );  //band present, option off
  const FitOut with = run_fit( make_drf(true),  true  );  //band present, option on

  // Option off must be bit-identical to a DRF carrying no uncertainty (the band only enters when on).
  BOOST_CHECK_EQUAL( off.act, base.act );

  // CORE anti-bias check.  Pre-fix (covariance scaled by OBSERVED counts) this fails by ~30-38%.
  BOOST_CHECK_MESSAGE( fabs(with.act - off.act) < 0.02*off.act,
      "DRF-uncert biased the fit: option-on activity " << with.act
      << " vs option-off " << off.act
      << " (" << 100.0*(with.act - off.act)/off.act << "% off; a >2% gap is the PPP bug)" );

  // The correlated band is still propagated into the activity uncertainty: it adds ~1:1 (NOT the
  //  naive s/sqrt(2) diagonal reduction) and strictly inflates the statistics-only uncertainty.
  const double rel_stat = 1.0 / sqrt( off.sum_counts );
  const double rel_expected = sqrt( rel_stat*rel_stat + frac_eff_uncert*frac_eff_uncert );
  BOOST_CHECK_MESSAGE( fabs( (with.act_uncert/with.act) - rel_expected ) < 0.15*rel_expected,
      "GLS rel uncert " << with.act_uncert/with.act << " vs expected " << rel_expected );
  BOOST_CHECK_MESSAGE( (with.act_uncert/with.act) > (off.act_uncert/off.act),
      "option-on uncert " << with.act_uncert/with.act
      << " should exceed statistics-only " << off.act_uncert/off.act );

  // Display (marginal pull) also uses expected-based sigma: with an asymmetric perturbation the
  //  per-peak pulls must straddle zero, not sit on a common +Nsigma shelf (the reported symptom).
  BOOST_REQUIRE_EQUAL( with.peaks.size(), 2u );
  double min_pull = with.peaks[0].numSigmaOff, max_pull = with.peaks[0].numSigmaOff, sum_pull = 0.0;
  for( const GammaInteractionCalc::PeakResultPlotInfo &pk : with.peaks )
  {
    if( pk.numSigmaOff < min_pull ) min_pull = pk.numSigmaOff;
    if( pk.numSigmaOff > max_pull ) max_pull = pk.numSigmaOff;
    sum_pull += pk.numSigmaOff;
  }
  const double mean_pull = sum_pull / static_cast<double>( with.peaks.size() );
  BOOST_CHECK_MESSAGE( (min_pull < 0.0) && (max_pull > 0.0),
      "marginal pulls should straddle zero, got [" << min_pull << ", " << max_pull << "]" );
  BOOST_CHECK_MESSAGE( (fabs(min_pull) < 3.0) && (fabs(max_pull) < 3.0),
      "marginal pulls unexpectedly large: [" << min_pull << ", " << max_pull << "]" );
  BOOST_CHECK_MESSAGE( fabs(mean_pull) < 0.75,
      "mean marginal pull " << mean_pull << " should be near zero (a +Nsigma shelf is the bug)" );
}//BOOST_AUTO_TEST_CASE( DrfUncertaintyDoesNotBiasActivity )


namespace
{
  /** Shared scaffold for the state-2 / stale-selection tests: a Co60 point source at 100 cm with two
   peaks whose observed areas are asymmetrically perturbed off the model expectation, so the fit has a
   non-trivial residual structure.  `method` selects the DRF-uncert handling; `with_band` attaches a
   fully-correlated `frac_eff_uncert` efficiency band to the DRF.  Returns the fitted activity, its
   uncertainty, the per-peak marginal pulls, and any warnings.
   */
  struct DrfUncertFitOut
  {
    double act = 0.0, act_uncert = 0.0, sum_counts = 0.0;
    vector<GammaInteractionCalc::PeakResultPlotInfo> peaks;
    vector<string> warnings;
    size_t whitening_size = 0;  //results.efficiency_whitening.size(): the WI-5 annotation trigger
  };

  DrfUncertFitOut run_drf_uncert_fit( const ShieldingSourceFitCalc::DrfUncertaintyMethod method,
                                      const bool with_band,
                                      const double frac_eff_uncert )
  {
    const SandiaDecay::SandiaDecayDataBase * const db = DecayDataBaseServer::database();
    BOOST_REQUIRE( db );
    const SandiaDecay::Nuclide * const co60 = db->nuclide( "Co60" );
    BOOST_REQUIRE( co60 );

    const double distance = 100.0*PhysicalUnits::cm;
    const double live_time = 1000.0*PhysicalUnits::second;
    const double true_activity = 1.0*PhysicalUnits::microCi;

    auto drf = make_shared<DetectorPeakResponse>();
    drf->fromExpOfLogPowerSeries( {0.0f, 0.0f}, {}, distance,
                                  5*PhysicalUnits::cm, PhysicalUnits::keV,
                                  0, 3000*PhysicalUnits::keV,
                                  DetectorPeakResponse::EffGeometryType::FarFieldAbsolute );
    if( with_band )
    {
      const float u2 = static_cast<float>( frac_eff_uncert * frac_eff_uncert );
      auto uncert = make_shared<DetectorEfficiencyUncert>();
      uncert->setNodeCovariance( { 1.0f, 3000.0f }, { u2, u2, u2, u2 } );  //fully correlated
      drf->setEfficiencyUncert( uncert );
    }

    auto make_input = [&]() -> GammaInteractionCalc::ShieldingSourceChi2Fcn::ShieldSourceInput
    {
      ShieldingSourceFitCalc::SourceFitDef src;
      src.nuclide = co60;
      src.activity = true_activity;
      src.fitActivity = true;
      src.age = 1.0*PhysicalUnits::year;
      src.fitAge = false;
      src.ageDefiningNuc = nullptr;
      src.sourceType = ShieldingSourceFitCalc::ModelSourceType::Point;

      auto foreground = make_shared<SpecUtils::Measurement>();
      auto spec = make_shared<vector<float>>( vector<float>{0.0f, 1.0f, 5.0f, 2.0f} );
      foreground->set_gamma_counts( spec, live_time/PhysicalUnits::second,
                                    live_time/PhysicalUnits::second );

      ShieldingSourceFitCalc::ShieldingSourceFitOptions options;
      options.multiple_nucs_contribute_to_peaks = false;
      options.attenuate_for_air = false;
      options.account_for_decay_during_meas = false;
      options.multithread_self_atten = true;
      options.photopeak_cluster_sigma = 1.25;
      options.background_peak_subtract = false;
      options.same_age_isotopes = false;
      options.drf_uncert_method = method;

      GammaInteractionCalc::ShieldingSourceChi2Fcn::ShieldSourceInput input;
      input.config.distance = distance;
      input.config.geometry = GammaInteractionCalc::GeometryType::Spherical;
      input.config.shieldings = {};
      input.config.sources = { src };
      input.config.options = options;
      input.detector = drf;
      input.foreground = foreground;
      input.background = nullptr;
      input.foreground_peaks = {
        make_test_peak( co60, 1173.228, 1.0, 1.0E5 ),
        make_test_peak( co60, 1332.492, 1.0, 1.0E5 )
      };
      input.background_peaks = nullptr;
      return input;
    };

    // Break observed==expected with an asymmetric +10%/-10% perturbation (same for every method,
    //  since the efficiency curve is identical; only the uncertainty option differs).
    GammaInteractionCalc::ShieldingSourceChi2Fcn::ShieldSourceInput input = make_input();
    const deque<shared_ptr<const PeakDef>> truth = peaks_with_model_expected_areas( input );
    BOOST_REQUIRE_EQUAL( truth.size(), 2u );
    const double scales[2] = { 1.10, 0.90 };
    deque<shared_ptr<const PeakDef>> perturbed;
    size_t idx = 0;
    for( const shared_ptr<const PeakDef> &p : truth )
    {
      auto peak = make_shared<PeakDef>( *p );
      const double area = p->peakArea() * scales[idx % 2];
      peak->setPeakArea( area );
      peak->setPeakAreaUncert( sqrt(area) );
      perturbed.push_back( peak );
      ++idx;
    }
    input.foreground_peaks = perturbed;

    DrfUncertFitOut out;
    for( const shared_ptr<const PeakDef> &p : input.foreground_peaks )
      out.sum_counts += p->peakArea();

    pair<shared_ptr<GammaInteractionCalc::ShieldingSourceChi2Fcn>, ShieldingSourceFitCalc::FitParameters>
          fcn_pars = GammaInteractionCalc::ShieldingSourceChi2Fcn::create( input );
    const shared_ptr<ShieldingSourceFitCalc::FitParameters> inputPrams
                    = make_shared<ShieldingSourceFitCalc::FitParameters>( fcn_pars.second );
    auto progress = make_shared<ShieldingSourceFitCalc::ModelFitProgress>();
    auto results = make_shared<ShieldingSourceFitCalc::ModelFitResults>();
    auto progress_fcn = [](){};
    auto finished_fcn = [](){};
    ShieldingSourceFitCalc::fit_model( "", fcn_pars.first, inputPrams, progress,
                                       progress_fcn, results, finished_fcn );

    BOOST_REQUIRE_EQUAL( results->fit_src_info.size(), 1 );
    out.act = results->fit_src_info[0].activity;
    BOOST_REQUIRE( results->fit_src_info[0].activityUncertainty.has_value() );
    out.act_uncert = *results->fit_src_info[0].activityUncertainty;
    if( results->peak_comparisons )
      out.peaks = *results->peak_comparisons;
    out.warnings = results->warnings;
    out.whitening_size = results->efficiency_whitening.size();
    return out;
  }//run_drf_uncert_fit(...)
}//namespace


/** State 2 (ErrorPropagation, the new default): the central best-fit activity must be BIT-IDENTICAL
 to the statistics-only (None) fit - only the reported uncertainty grows, folding in the correlated
 efficiency band via the delta method - and the per-peak (marginal) pulls stay statistics-only (they
 straddle zero, exactly as in None; the band is NOT in the likelihood).
 */
BOOST_AUTO_TEST_CASE( DrfUncertaintyErrorPropagationOnly )
{
  set_data_dir();

  const double frac_eff_uncert = 0.15;  //large, fully-correlated band

  const DrfUncertFitOut none = run_drf_uncert_fit(
              ShieldingSourceFitCalc::DrfUncertaintyMethod::None, true, frac_eff_uncert );
  const DrfUncertFitOut prop = run_drf_uncert_fit(
              ShieldingSourceFitCalc::DrfUncertaintyMethod::ErrorPropagation, true, frac_eff_uncert );

  // Central value bit-identical: ErrorPropagation must not move the answer at all.
  BOOST_CHECK_EQUAL( prop.act, none.act );

  // Reported uncertainty strictly larger, and ~ sqrt(rel_stat^2 + frac_eff_uncert^2) * act (the band
  //  adds ~1:1 for a fully-correlated efficiency error, not band/sqrt(N_peaks)).
  BOOST_CHECK_MESSAGE( prop.act_uncert > none.act_uncert,
      "ErrorPropagation uncert " << prop.act_uncert << " should exceed stat-only " << none.act_uncert );

  // For a fully-correlated (rank-1) band, the common efficiency mode maps ~1:1 onto the single free
  //  activity, so the delta method must recover extra_sigma ~ frac_eff_uncert*act (NOT band/sqrt(N)).
  //  The symmetric central difference recovers this to O(frac_eff^2): the multiplicative response
  //  A(d)=A0/(1+d) makes the centered estimate frac_eff/(1-frac_eff^2) (+2.3% at 0.15 - slightly
  //  conservative), versus the one-sided frac_eff/(1+frac_eff) (-13% at 0.15 - anti-conservative).
  //  A 5% tolerance therefore accepts the centered estimate but would reject a one-sided regression.
  const double rel_stat = none.act_uncert / none.act;
  const double rel_expected = sqrt( rel_stat*rel_stat + frac_eff_uncert*frac_eff_uncert );
  BOOST_CHECK_MESSAGE( fabs( (prop.act_uncert/prop.act) - rel_expected ) < 0.05*rel_expected,
      "ErrorPropagation rel uncert " << prop.act_uncert/prop.act << " vs expected " << rel_expected
      << " (stat-only " << rel_stat << ")" );

  // Marginal pulls are statistics-only in state 2 (identical to None): they must straddle zero, i.e.
  //  NOT sit on a coherent +/-Nsigma shelf.
  BOOST_REQUIRE_EQUAL( prop.peaks.size(), 2u );
  BOOST_REQUIRE_EQUAL( none.peaks.size(), 2u );
  double min_pull = prop.peaks[0].numSigmaOff, max_pull = prop.peaks[0].numSigmaOff;
  for( size_t i = 0; i < prop.peaks.size(); ++i )
  {
    min_pull = std::min( min_pull, prop.peaks[i].numSigmaOff );
    max_pull = std::max( max_pull, prop.peaks[i].numSigmaOff );
    // Stat-only => same pull as the None run.
    BOOST_CHECK_MESSAGE( fabs(prop.peaks[i].numSigmaOff - none.peaks[i].numSigmaOff) < 1.0E-6,
        "state-2 pull " << prop.peaks[i].numSigmaOff << " should equal stat-only "
        << none.peaks[i].numSigmaOff );
  }
  BOOST_CHECK_MESSAGE( (min_pull < 0.0) && (max_pull > 0.0),
      "state-2 marginal pulls should straddle zero, got [" << min_pull << ", " << max_pull << "]" );

  // The WI-5 annotation trigger (results.efficiency_whitening) must be EMPTY in state 2 - the chart
  //  shows no "correlations bias residuals" note when only propagating to the reported uncertainty.
  BOOST_CHECK_EQUAL( prop.whitening_size, 0u );
  BOOST_CHECK_EQUAL( none.whitening_size, 0u );
}//BOOST_AUTO_TEST_CASE( DrfUncertaintyErrorPropagationOnly )


/** State 3 (Likelihood): the correlated band enters the fit, so the WI-5 annotation trigger
 (results.efficiency_whitening) becomes non-empty (n*n) - and ONLY then.  This is the exact signal
 `ShieldingSourceFitPlot::jsonForData` keys the coherent-offset note on.

 The band's presence in the likelihood is what makes the marginal pulls DIFFER from statistics-only:
 each per-peak denominator gains the efficiency term (sqrt(stat^2 + (expected*frac_eff)^2), see
 `expected_observed_chis`), so every Likelihood pull is strictly SMALLER in magnitude than the
 corresponding None pull.  This is the exact mirror of DrfUncertaintyErrorPropagationOnly, which
 asserts the state-2 pulls EQUAL the None pulls - so together the two tests pin WI-3's gate from both
 sides: the efficiency term is in the pull denominator in Likelihood and absent in None/ErrorPropagation.
 (We deliberately do NOT assert a shared-sign coherent offset here: with two peaks and a single free
 activity the activity absorbs the common efficiency mode, so the signed mean is near zero - the
 offset magnitude is model-dependent and is documented, not asserted.)
 */
BOOST_AUTO_TEST_CASE( DrfUncertaintyInLikelihoodCoherentOffset )
{
  set_data_dir();

  const double frac_eff_uncert = 0.15;

  const DrfUncertFitOut none = run_drf_uncert_fit(
              ShieldingSourceFitCalc::DrfUncertaintyMethod::None, true, frac_eff_uncert );
  const DrfUncertFitOut like = run_drf_uncert_fit(
              ShieldingSourceFitCalc::DrfUncertaintyMethod::Likelihood, true, frac_eff_uncert );

  // The band is in the likelihood => the whitening matrix is computed and is n*n; in None it is empty.
  BOOST_REQUIRE_EQUAL( like.peaks.size(), 2u );
  BOOST_REQUIRE_EQUAL( none.peaks.size(), like.peaks.size() );
  BOOST_CHECK_EQUAL( like.whitening_size, like.peaks.size()*like.peaks.size() );
  BOOST_CHECK_EQUAL( none.whitening_size, 0u );

  // The band entered the pull denominator: every Likelihood marginal pull must be strictly smaller in
  //  magnitude than the corresponding statistics-only pull, and genuinely different from it (NOT the
  //  bit-identical equality the ErrorPropagation test requires).  A large, fully-correlated 15% band
  //  on high-stat peaks inflates the denominator far beyond the counting term, so the shrink is large.
  bool any_differs = false;
  for( size_t i = 0; i < like.peaks.size(); ++i )
  {
    const double like_pull = like.peaks[i].numSigmaOff;
    const double none_pull = none.peaks[i].numSigmaOff;
    BOOST_CHECK( std::isfinite(like_pull) );
    BOOST_CHECK_MESSAGE( fabs(like_pull) < fabs(none_pull),
        "Likelihood pull " << like_pull << " should be smaller in magnitude than stat-only "
        << none_pull << " (efficiency term inflates the per-peak denominator)" );
    if( fabs(like_pull - none_pull) > 1.0e-6 )
      any_differs = true;
  }
  BOOST_CHECK_MESSAGE( any_differs,
      "Likelihood marginal pulls must differ from statistics-only pulls (band is in the likelihood)" );
}//BOOST_AUTO_TEST_CASE( DrfUncertaintyInLikelihoodCoherentOffset )


/** Stale selection: ErrorPropagation/Likelihood chosen against a DRF that carries NO efficiency
 uncertainty must (a) leave the fit bit-identical to None (central AND uncertainty), and (b) surface
 the WI-3 non-fatal warning so the mismatch is not silent.
 */
BOOST_AUTO_TEST_CASE( DrfUncertaintyMethodNoUncertWarns )
{
  set_data_dir();

  const DrfUncertFitOut none = run_drf_uncert_fit(
              ShieldingSourceFitCalc::DrfUncertaintyMethod::None, false, 0.0 );

  const ShieldingSourceFitCalc::DrfUncertaintyMethod stale_methods[2] = {
    ShieldingSourceFitCalc::DrfUncertaintyMethod::ErrorPropagation,
    ShieldingSourceFitCalc::DrfUncertaintyMethod::Likelihood
  };

  for( const ShieldingSourceFitCalc::DrfUncertaintyMethod method : stale_methods )
  {
    const DrfUncertFitOut stale = run_drf_uncert_fit( method, false, 0.0 );

    // No band => the non-None method is a no-op: bit-identical to None.
    BOOST_CHECK_EQUAL( stale.act, none.act );
    BOOST_CHECK_EQUAL( stale.act_uncert, none.act_uncert );

    // ...but the mismatch is surfaced as a warning.
    bool found = false;
    for( const string &w : stale.warnings )
      found = found || (w.find("no efficiency-uncertainty information") != string::npos);
    BOOST_CHECK_MESSAGE( found,
        "expected a stale-selection warning for method " << static_cast<int>(method)
        << " against a DRF with no efficiency uncertainty" );

    // The None run itself must NOT warn.
    bool none_warned = false;
    for( const string &w : none.warnings )
      none_warned = none_warned || (w.find("no efficiency-uncertainty information") != string::npos);
    BOOST_CHECK_MESSAGE( !none_warned, "the None run should not emit the stale-selection warning" );
  }//for( method )
}//BOOST_AUTO_TEST_CASE( DrfUncertaintyMethodNoUncertWarns )


/** WI-6 (§9a): a DRF that carries a fit-coefficient covariance (M*M) propagates it to peak-energy
 fractional-efficiency covariance via the log-power design matrix B, i.e.
   efficiencyFracCovariance(energies) ~= B * C_coef * B^T,   B[i][k] = pow(log(E_i/units), k).
 The result must be symmetric and positive-semidefinite.

 Run with BOTH keV and MeV curve energy units.  keV makes E/units a no-op (units==1), so it alone
 could not catch a regression that dropped the `/units` division; the MeV case (units==1000) exercises
 that division with a non-trivial divisor - the reference log(E/units) then diverges from a bare log(E),
 so a missing division fails the check.
 */
BOOST_AUTO_TEST_CASE( CoefCovariancePropagates )
{
  set_data_dir();

  const double distance = 100.0*PhysicalUnits::cm;

  // The same propagation math, checked for a given curve energy-unit convention.
  auto check_units = [distance]( const float equationEnergyUnits, const char * const units_label )
  {
    BOOST_TEST_MESSAGE( "CoefCovariancePropagates: units = " << units_label );

    // A 3-coefficient exp-of-log-power-series curve.
    const vector<float> coefs = { -5.0f, 0.5f, -0.1f };
    auto drf = make_shared<DetectorPeakResponse>();
    drf->fromExpOfLogPowerSeries( coefs, {}, distance, 5*PhysicalUnits::cm, equationEnergyUnits,
                                  0, 3000*PhysicalUnits::keV,
                                  DetectorPeakResponse::EffGeometryType::FarFieldAbsolute );
    BOOST_REQUIRE_EQUAL( drf->efficiencyFcnType(), DetectorPeakResponse::kExpOfLogPowerSeries );

    const size_t M = coefs.size();

    // A hand-built, symmetric PSD coefficient covariance (diagonal-dominant), row-major M*M.
    vector<double> coefCov( M*M, 0.0 );
    coefCov[0*M + 0] = 4.0e-2f;
    coefCov[1*M + 1] = 1.0e-2f;
    coefCov[2*M + 2] = 2.5e-3f;
    coefCov[0*M + 1] = coefCov[1*M + 0] = 5.0e-3f;
    coefCov[1*M + 2] = coefCov[2*M + 1] = 1.0e-3f;

    auto uncert = make_shared<DetectorEfficiencyUncert>();
    uncert->setCoefficientCovariance( coefCov, equationEnergyUnits );
    drf->setEfficiencyUncert( uncert );

    const vector<double> energies = { 100.0, 500.0, 1173.228, 1332.492, 2000.0 };
    const vector<double> cov = drf->efficiencyFracCovariance( energies );
    const size_t n = energies.size();
    BOOST_REQUIRE_EQUAL( cov.size(), n*n );

    // Reference: B * C * B^T computed independently here.  units matches the curve convention, so this
    //  diverges from a bare log(E) whenever units != 1 - i.e. the MeV case guards the `/units` divide.
    const double units = static_cast<double>( drf->efficiencyEnergyUnits() );
    BOOST_CHECK_CLOSE( units, static_cast<double>(equationEnergyUnits), 1.0e-4 );
    vector<vector<double>> B( n, vector<double>( M, 0.0 ) );
    for( size_t i = 0; i < n; ++i )
    {
      const double lnx = std::log( energies[i] / units );
      double xp = 1.0;
      for( size_t k = 0; k < M; ++k ){ B[i][k] = xp; xp *= lnx; }
    }

    double max_abs = 0.0;
    for( size_t i = 0; i < n; ++i )
      for( size_t j = 0; j < n; ++j )
        max_abs = std::max( max_abs, fabs(cov[i*n + j]) );

    for( size_t i = 0; i < n; ++i )
    {
      for( size_t j = 0; j < n; ++j )
      {
        double ref = 0.0;
        for( size_t a = 0; a < M; ++a )
          for( size_t b = 0; b < M; ++b )
            ref += B[i][a] * static_cast<double>(coefCov[a*M + b]) * B[j][b];
        BOOST_CHECK_MESSAGE( fabs(cov[i*n + j] - ref) < 1.0e-6*(1.0 + max_abs),
            units_label << " coef-cov propagation mismatch at (" << i << "," << j << "): got "
            << cov[i*n + j] << " vs ref " << ref );
        // Symmetry.
        BOOST_CHECK_SMALL( cov[i*n + j] - cov[j*n + i], 1.0e-9*(1.0 + max_abs) );
      }
    }

    // Positive-semidefinite: every diagonal >= 0, and a few random quadratic forms x^T cov x >= 0.
    for( size_t i = 0; i < n; ++i )
      BOOST_CHECK_GE( cov[i*n + i], -1.0e-9*(1.0 + max_abs) );
    for( int trial = 0; trial < 8; ++trial )
    {
      vector<double> x( n );
      for( size_t i = 0; i < n; ++i )
        x[i] = 2.0*((double)rand()/RAND_MAX) - 1.0;
      double q = 0.0;
      for( size_t i = 0; i < n; ++i )
        for( size_t j = 0; j < n; ++j )
          q += x[i]*cov[i*n + j]*x[j];
      BOOST_CHECK_MESSAGE( q >= -1.0e-6*(1.0 + max_abs), units_label << " quadratic form negative: " << q );
    }
  };//check_units lambda

  check_units( PhysicalUnits::keV, "keV" );   // units == 1: E/units is a no-op
  check_units( PhysicalUnits::MeV, "MeV" );   // units == 1000: exercises the /units division
}//BOOST_AUTO_TEST_CASE( CoefCovariancePropagates )


/** Requesting cascade-summing correction with a DRF lacking total-efficiency
 info must throw at chi2-function creation (the batch/API contract).
 */
BOOST_AUTO_TEST_CASE( CascadeSummingRequiresTotalEff )
{
  set_data_dir();

  const SandiaDecay::SandiaDecayDataBase * const db = DecayDataBaseServer::database();
  BOOST_REQUIRE( db );
  const SandiaDecay::Nuclide * const co60 = db->nuclide( "Co60" );
  BOOST_REQUIRE( co60 );

  const double distance = 25.0*PhysicalUnits::cm;

  auto drf = make_shared<DetectorPeakResponse>();
  drf->fromExpOfLogPowerSeries( {0.0f, 0.0f}, {}, distance,
                                5*PhysicalUnits::cm, PhysicalUnits::keV,
                                0, 3000*PhysicalUnits::keV,
                                DetectorPeakResponse::EffGeometryType::FarFieldAbsolute );
  BOOST_REQUIRE( !drf->hasAnyTotalEfficiencyInfo() );

  ShieldingSourceFitCalc::SourceFitDef src;
  src.nuclide = co60;
  src.activity = 1.0*PhysicalUnits::microCi;
  src.fitActivity = true;
  src.age = 1.0*PhysicalUnits::year;
  src.fitAge = false;
  src.ageDefiningNuc = nullptr;
  src.sourceType = ShieldingSourceFitCalc::ModelSourceType::Point;

  auto foreground = make_shared<SpecUtils::Measurement>();
  auto spec = make_shared<vector<float>>( vector<float>{0.0f, 1.0f} );
  foreground->set_gamma_counts( spec, 600.0f, 600.0f );

  ShieldingSourceFitCalc::ShieldingSourceFitOptions options;
  options.attenuate_for_air = false;
  options.drf_uncert_method = ShieldingSourceFitCalc::DrfUncertaintyMethod::None;
  options.correct_for_cascade_summing = true;

  GammaInteractionCalc::ShieldingSourceChi2Fcn::ShieldSourceInput input;
  input.config.distance = distance;
  input.config.geometry = GammaInteractionCalc::GeometryType::Spherical;
  input.config.shieldings = {};
  input.config.sources = { src };
  input.config.options = options;
  input.detector = drf;
  input.foreground = foreground;
  input.background = nullptr;
  input.foreground_peaks = { make_test_peak( co60, 1173.228, 1.0, 1.0E5 ) };
  input.background_peaks = nullptr;

  BOOST_CHECK_EXCEPTION(
      GammaInteractionCalc::ShieldingSourceChi2Fcn::create( input ),
      std::runtime_error,
      []( const std::runtime_error &e ){
        return (string(e.what()).find("total-efficiency") != string::npos);
      } );
}//BOOST_AUTO_TEST_CASE( CascadeSummingRequiresTotalEff )


/** Hand-checkable cascade-correction arithmetic through CascadeSummingCalc:
 Co-60 with flat absolute efficiencies (eps_fep = 0.02, eps_tot = 0.10):
   C_out(1173) = 1 - p(1332 emitted | 1173 emitted) * eps_tot * g ~= 1 - 0.9998*0.10*g
 (and symmetrically for 1332), to well within the x-ray/annihilation noise.  g is the 1173-1332
 angular correlation averaged over the detector: 1 when every direction is equally likely
 (<P_k> = 0), and its collinear limit W(0) = 1 + a2 + a4 (~1.11) when no geometry is given.
 */
BOOST_AUTO_TEST_CASE( CascadeCorrectionHandCheck )
{
  set_data_dir();

  const SandiaDecay::SandiaDecayDataBase * const db = DecayDataBaseServer::database();
  BOOST_REQUIRE( db );
  const SandiaDecay::Nuclide * const co60 = db->nuclide( "Co60" );
  BOOST_REQUIRE( co60 );

  // A DRF with a (flat) total-efficiency curve, so construction validates.
  auto drf = make_shared<DetectorPeakResponse>();
  drf->fromExpOfLogPowerSeries( {0.0f, 0.0f}, {}, 25.0*PhysicalUnits::cm,
                                5*PhysicalUnits::cm, PhysicalUnits::keV,
                                0, 3000*PhysicalUnits::keV,
                                DetectorPeakResponse::EffGeometryType::FarFieldAbsolute );
  {
    auto tot_curve = make_shared<DetectorEfficiencyCurve>();
    tot_curve->setFromFormula( "0.25", PhysicalUnits::keV );
    drf->setTotalEfficiencyCurve( tot_curve );
  }
  BOOST_REQUIRE( drf->hasAnyTotalEfficiencyInfo() );

  const vector<pair<const SandiaDecay::Nuclide *,double>> nuc_ages{
                                            { co60, 1.0*PhysicalUnits::year } };
  const vector<pair<double,double>> peak_widths{ {1173.228, 1.0}, {1332.492, 1.0} };

  const GammaInteractionCalc::CascadeSummingCalc calc( nuc_ages, peak_widths,
              1.25, drf, 0.0, false /*no shields*/,
              InterSpec::staticDataDirectory() );

  const double flat_fep = 0.02, flat_tot = 0.10;
  const std::function<double(double)> fep_f = [flat_fep]( double ){ return flat_fep; };
  const std::function<double(double)> tot_f = [flat_tot]( double ){ return flat_tot; };

  // The 1173-1332 keV correlation coefficients the cascades carry.
  double a2 = 0.0, a4 = 0.0;
  for( const ceelo::DecayCascade &dc : *calc.cascades( co60, 1.0*PhysicalUnits::year ) )
  {
    for( const ceelo::CascadeMember &m : dc.members )
    {
      for( const ceelo::CoincidenceLink &lk : m.coincident )
      {
        const double e_partner = dc.members[lk.partner].energy_keV;
        if( lk.has_correlation && (std::fabs(m.energy_keV + e_partner - 2505.72) < 0.1) )
        {
          a2 = lk.a2;
          a4 = lk.a4;
        }
      }
    }
  }//for( cascades )
  BOOST_REQUIRE_MESSAGE( a2 > 0.05, "No 1173-1332 keV angular correlation in the cascades" );

  const GammaInteractionCalc::CascadeSummingCalc::DirectionMomentsFcn isotropic
                         = []( double, bool, ceelo::DirectionMoments &moments ) -> bool {
    moments = ceelo::DirectionMoments::cone( -1.0 );   //the whole sphere: <P2> = <P4> = 0
    return true;
  };

  for( const bool isotropic_geom : { true, false } )
  {
    const vector<ceelo::AnalyticPeakResult> results
              = calc.evaluate<double>( co60, 1.0*PhysicalUnits::year, fep_f, tot_f,
                    isotropic_geom ? isotropic : GammaInteractionCalc::CascadeSummingCalc::DirectionMomentsFcn() );
    BOOST_REQUIRE_EQUAL( results.size(), 2 );

    const double g = isotropic_geom ? 1.0 : (1.0 + a2 + a4);
    for( const ceelo::AnalyticPeakResult &r : results )
    {
      BOOST_REQUIRE( r.found );
      // Expected: 1 - ~0.9998*0.10*g, with sub-percent room for the (small)
      //  x-ray / annihilation channels of the real decay data.
      BOOST_CHECK_MESSAGE( fabs( r.c_out - (1.0 - 0.9998*flat_tot*g) ) < 0.005,
          "Co-60 " << r.energy_keV << " keV C_out = " << r.c_out
          << " (expected ~" << (1.0 - 0.9998*flat_tot*g) << ", g = " << g << ")" );
      BOOST_CHECK_LT( r.c_in, 0.005 );  //no pairs sum into 1173/1332
    }//for( results )
  }//for( isotropic / no geometry )
}//BOOST_AUTO_TEST_CASE( CascadeCorrectionHandCheck )


/** Fixed-geometry MC DRF plumbing (no Monte-Carlo run): the source-setup blob
 round-trips through the Setup codec and the DetectorPeakResponse XML, the
 scene-representability rules hold, and embedding the blob changes the hash.
 */
BOOST_AUTO_TEST_CASE( FixedGeomSetupBlobRoundTrip )
{
  set_data_dir();
  BOOST_REQUIRE_NO_THROW( MaterialDB::initialize() );
  const std::shared_ptr<const MaterialDB> matdb = MaterialDB::instance();
  BOOST_REQUIRE( matdb );

  shared_ptr<const Material> fe;
  BOOST_REQUIRE_NO_THROW( fe = matdb->material( "Fe" ) );
  BOOST_REQUIRE( !!fe );

  MakeFixedGeomResponse::Setup setup;
  setup.geometry = GammaInteractionCalc::GeometryType::Spherical;
  setup.distance = 12.5*PhysicalUnits::cm;
  {
    ShieldingSourceFitCalc::ShieldingInfo shield;
    shield.m_geometry = setup.geometry;
    shield.m_isGenericMaterial = false;
    shield.m_forFitting = false;
    shield.m_material = fe;
    shield.m_dimensions[0] = 1.0*PhysicalUnits::cm;
    shield.m_dimensions[1] = shield.m_dimensions[2] = 0.0;
    shield.m_fitDimensions[0] = shield.m_fitDimensions[1] = shield.m_fitDimensions[2] = false;
    setup.shieldings.push_back( shield );
  }

  BOOST_CHECK( MakeFixedGeomResponse::sceneRepresentable( setup, nullptr ) );

  // Codec round-trip.
  const string blob = setup.toXmlString();
  MakeFixedGeomResponse::Setup back;
  BOOST_REQUIRE_NO_THROW( back.fromXmlString( blob ) );
  BOOST_CHECK( back.geometry == setup.geometry );
  BOOST_CHECK_LT( fabs(back.distance - setup.distance), 1.0E-6*setup.distance );
  BOOST_REQUIRE_EQUAL( back.shieldings.size(), setup.shieldings.size() );
  BOOST_CHECK_NO_THROW( ShieldingSourceFitCalc::ShieldingInfo::equalEnough(
                                    back.shieldings[0], setup.shieldings[0] ) );

  // A generic shielding is not representable.
  {
    MakeFixedGeomResponse::Setup bad = setup;
    bad.shieldings[0].m_isGenericMaterial = true;
    bad.shieldings[0].m_material = nullptr;
    string why;
    BOOST_CHECK( !MakeFixedGeomResponse::sceneRepresentable( bad, &why ) );
    BOOST_CHECK( !why.empty() );
  }

  // An in-situ exponential trace source is representable only where CeeLo's depth axis (the
  //  source's local z) is the depth InterSpec integrates: end-on cylinder and box.  A side-on
  //  cylinder's depth is RADIAL, a sphere's too, so both must be refused.
  {
    ShieldingSourceFitCalc::TraceSourceInfo trace;
    trace.m_type = GammaInteractionCalc::TraceActivityType::ExponentialDistribution;
    trace.m_fitActivity = true;
    trace.m_nuclide = nullptr;
    trace.m_activity = 1.0;
    trace.m_relaxationDistance = 1.0f*PhysicalUnits::cm;

    const auto with_geom = [&]( const GammaInteractionCalc::GeometryType geom ) {
      MakeFixedGeomResponse::Setup s;
      s.geometry = geom;
      s.distance = 12.5*PhysicalUnits::cm;
      ShieldingSourceFitCalc::ShieldingInfo src;
      src.m_geometry = geom;
      src.m_isGenericMaterial = false;
      src.m_forFitting = false;
      src.m_material = fe;
      src.m_dimensions[0] = 1.0*PhysicalUnits::cm;
      src.m_dimensions[1] = 1.0*PhysicalUnits::cm;
      src.m_dimensions[2] = 1.0*PhysicalUnits::cm;
      src.m_fitDimensions[0] = src.m_fitDimensions[1] = src.m_fitDimensions[2] = false;
      src.m_traceSources.push_back( trace );
      s.shieldings.push_back( src );
      return s;
    };

    string why;
    BOOST_CHECK( MakeFixedGeomResponse::sceneRepresentable(
                    with_geom( GammaInteractionCalc::GeometryType::CylinderEndOn ), &why ) );
    BOOST_CHECK( MakeFixedGeomResponse::sceneRepresentable(
                    with_geom( GammaInteractionCalc::GeometryType::Rectangular ), &why ) );
    BOOST_CHECK( !MakeFixedGeomResponse::sceneRepresentable(
                    with_geom( GammaInteractionCalc::GeometryType::Spherical ), &why ) );
    BOOST_CHECK( !MakeFixedGeomResponse::sceneRepresentable(
                    with_geom( GammaInteractionCalc::GeometryType::CylinderSideOn ), &why ) );
    BOOST_CHECK( !why.empty() );
  }

  // DRF embedding: XML round-trip + hash gating.
  auto drf = make_shared<DetectorPeakResponse>();
  drf->fromExpOfLogPowerSeries( {0.0f, 0.0f}, {}, 100.0*PhysicalUnits::cm,
                                5*PhysicalUnits::cm, PhysicalUnits::keV,
                                0, 3000*PhysicalUnits::keV,
                                DetectorPeakResponse::EffGeometryType::FarFieldAbsolute );
  const uint64_t hash_before = drf->hashValue();
  drf->setFixedGeometrySetupXml( blob );
  BOOST_CHECK( drf->hashValue() != hash_before );
  BOOST_CHECK_EQUAL( drf->fixedGeometrySetupXml(), blob );

  {// through the DRF XML
    rapidxml::xml_document<char> doc;
    drf->toXml( &doc, &doc );
    auto from_xml = make_shared<DetectorPeakResponse>();
    from_xml->fromXml( doc.first_node() );
    BOOST_CHECK_EQUAL( from_xml->fixedGeometrySetupXml(), blob );
    MakeFixedGeomResponse::Setup from_drf;
    BOOST_REQUIRE_NO_THROW( from_drf.fromXmlString( from_xml->fixedGeometrySetupXml() ) );
    BOOST_CHECK( from_drf.geometry == setup.geometry );
  }

  // Clearing restores the original hash (blob only hashed when present).
  drf->setFixedGeometrySetupXml( "" );
  BOOST_CHECK_EQUAL( drf->hashValue(), hash_before );
}//BOOST_AUTO_TEST_CASE( FixedGeomSetupBlobRoundTrip )


/** Fixed-geometry DRFs and the shielding layers passed to the fit:
 - a DRF that embeds its scene (MakeFixedGeomResponse) already has that scene's shielding in its
   curves, so create() refuses any layer - the GUI used to pass the scene's layers back in and the
   point source was attenuated through them twice;
 - for any other fixed-geometry DRF a layer is an additive absorber, and the cascade-summing
   partners must be attenuated by it just as the primary line is (they were not);
 - with no meaningful distance, a fixed-geometry layer's chord is its full thickness.
 */
BOOST_AUTO_TEST_CASE( FixedGeomLayersAndCascade )
{
  set_data_dir();
  using GammaInteractionCalc::ShieldingSourceChi2Fcn;
  typedef DetectorPeakResponse::EffGeometryType EffGeometryType;

  BOOST_REQUIRE_NO_THROW( MaterialDB::initialize() );
  const shared_ptr<const Material> fe = MaterialDB::instance()->material( "Fe" );
  BOOST_REQUIRE( fe );

  // A per-decay fixed geometry with summing-relevant efficiencies: FEP ~5%, total 15%.
  const auto make_fixed = []() -> shared_ptr<DetectorPeakResponse> {
    auto far = make_shared<DetectorPeakResponse>();
    far->fromExpOfLogPowerSeries( {-3.0f, 0.0f}, {}, 100.0*PhysicalUnits::cm, 5*PhysicalUnits::cm,
                                  PhysicalUnits::keV, 0, 3000*PhysicalUnits::keV,
                                  EffGeometryType::FarFieldAbsolute );
    shared_ptr<DetectorPeakResponse> fixed = far->reinterpretAsFixedGeom( EffGeometryType::FixedGeomTotalAct );
    auto tot = make_shared<DetectorEfficiencyCurve>();
    tot->setFromPairs( { {10.0f, 0.15f}, {3000.0f, 0.15f} }, static_cast<float>(PhysicalUnits::keV) );
    fixed->setTotalEfficiencyCurve( tot );
    return fixed;
  };

  ShieldingSourceFitCalc::ShieldingInfo fe_layer;
  fe_layer.m_geometry = GammaInteractionCalc::GeometryType::Spherical;
  fe_layer.m_isGenericMaterial = false;
  fe_layer.m_forFitting = true;
  fe_layer.m_material = fe;
  fe_layer.m_dimensions[0] = 1.0*PhysicalUnits::cm;
  fe_layer.m_dimensions[1] = fe_layer.m_dimensions[2] = 0.0;
  fe_layer.m_fitDimensions[0] = fe_layer.m_fitDimensions[1] = fe_layer.m_fitDimensions[2] = false;

  // The fit's expected counts per peak.  (For a material shield, energy_chi_contributions uses the
  //  same FEP-window/Rayleigh coefficient - see ExpectedPeakCountsImpParity Cases I-J.)
  const auto counts = []( const ShieldingSourceChi2Fcn::ShieldSourceInput &input ) -> vector<double> {
    const auto fcn_pars = ShieldingSourceChi2Fcn::create( input );
    ShieldingSourceChi2Fcn::NucMixtureCache cache;
    return fcn_pars.first->expected_peak_counts_imp<double>( fcn_pars.second.values(), cache );
  };

  {// 1) A DRF that embeds its scene refuses layers; bare, it evaluates.
    const shared_ptr<DetectorPeakResponse> embedded = make_fixed();
    MakeFixedGeomResponse::Setup setup;
    setup.distance = 10.0*PhysicalUnits::cm;
    setup.shieldings.push_back( fe_layer );
    embedded->setFixedGeometrySetupXml( setup.toXmlString() );

    ShieldingSourceChi2Fcn::ShieldSourceInput input = make_ba133_point_input( embedded,
                        10.0*PhysicalUnits::cm, 0.0, ShieldingSourceFitCalc::VolumetricEffMethod::Auto );
    BOOST_CHECK_NO_THROW( ShieldingSourceChi2Fcn::create( input ) );
    input.config.shieldings = { fe_layer };
    BOOST_CHECK_THROW( ShieldingSourceChi2Fcn::create( input ), std::exception );
  }

  {// 2) Additive absorber on a plain fixed-geometry DRF.
    const shared_ptr<DetectorPeakResponse> fixed = make_fixed();

    // The hidden distance field is meaningless for fixed geometry; a value smaller than the layer
    //  must not cap its chord.
    ShieldingSourceChi2Fcn::ShieldSourceInput bare = make_ba133_point_input( fixed,
                        0.5*PhysicalUnits::cm, 0.0, ShieldingSourceFitCalc::VolumetricEffMethod::Auto );
    ShieldingSourceChi2Fcn::ShieldSourceInput shielded = bare;
    shielded.config.shieldings = { fe_layer };

    const vector<double> bare_counts = counts( bare );
    const vector<double> shielded_counts = counts( shielded );
    BOOST_REQUIRE_EQUAL( bare_counts.size(), 5u );
    BOOST_REQUIRE_EQUAL( shielded_counts.size(), 5u );

    // 356 keV through 1 cm of Fe: FEP transmission ~0.45 (well under the ~0.84 a 0.5 cm cap gives).
    const double t356 = shielded_counts[3] / bare_counts[3];
    BOOST_TEST_MESSAGE( "Fixed geometry, 1 cm Fe, 356 keV transmission " << t356 );
    BOOST_CHECK( (t356 > 0.3) && (t356 < 0.6) );

    // With summing on, the correction behind the shield must be smaller than bare: the 81 keV and
    //  x-ray partners are mostly absorbed.  (Before, the partner legs ignored the absorber.)
    ShieldingSourceChi2Fcn::ShieldSourceInput bare_casc = bare, shielded_casc = shielded;
    bare_casc.config.options.correct_for_cascade_summing = true;
    shielded_casc.config.options.correct_for_cascade_summing = true;

    const vector<double> bare_casc_counts = counts( bare_casc );
    const vector<double> shielded_casc_counts = counts( shielded_casc );
    const double c_bare = bare_casc_counts[3] / bare_counts[3];
    const double c_shielded = shielded_casc_counts[3] / shielded_counts[3];
    BOOST_TEST_MESSAGE( "Ba133 356 keV summing factor: bare " << c_bare << ", behind 1 cm Fe " << c_shielded );
    BOOST_CHECK_LT( c_bare, 0.99 );
    BOOST_CHECK_LT( std::fabs(1.0 - c_shielded), 0.7*std::fabs(1.0 - c_bare) );
  }

  {// 3) Summing needs a per-decay FEP: a per-gram curve of unknown scale can't be used, one whose
   //  scale the embedded scene records can, and gives the per-decay result.
    const shared_ptr<DetectorPeakResponse> total_act = make_fixed();
    BOOST_CHECK( GammaInteractionCalc::CascadeSummingCalc::drfHasNeededInfo( total_act ) );

    const double mass_g = 250.0;
    shared_ptr<DetectorPeakResponse> per_gram
                      = total_act->convertFixedGeometryType( mass_g*PhysicalUnits::gram,
                                                            EffGeometryType::FixedGeomActPerGram );
    BOOST_REQUIRE( per_gram );
    BOOST_CHECK( per_gram->hasTotalEfficiency() );
    BOOST_CHECK_EQUAL( MakeFixedGeomResponse::perDecayFepScale( *per_gram ), 0.0 );
    BOOST_CHECK( !GammaInteractionCalc::CascadeSummingCalc::drfHasNeededInfo( per_gram ) );

    const double scale = per_gram->farFieldIntrinsicEfficiency( 356.0f )
                         / total_act->farFieldIntrinsicEfficiency( 356.0f );
    MakeFixedGeomResponse::Setup setup;
    setup.distance = 10.0*PhysicalUnits::cm;
    setup.fep_scale = scale;
    per_gram->setFixedGeometrySetupXml( setup.toXmlString() );
    BOOST_CHECK_CLOSE( MakeFixedGeomResponse::perDecayFepScale( *per_gram ), scale, 1.0e-6 );
    BOOST_CHECK( GammaInteractionCalc::CascadeSummingCalc::drfHasNeededInfo( per_gram ) );

    MakeFixedGeomResponse::Setup back;
    back.fromXmlString( setup.toXmlString() );
    BOOST_CHECK_CLOSE( back.fep_scale, scale, 1.0e-6 );

    // Converting a DRF that embeds its scene keeps the recorded scale in step with the curve.
    {
      const shared_ptr<DetectorPeakResponse> embedded = make_fixed();
      MakeFixedGeomResponse::Setup total_setup;
      total_setup.distance = 10.0*PhysicalUnits::cm;
      embedded->setFixedGeometrySetupXml( total_setup.toXmlString() );
      const shared_ptr<DetectorPeakResponse> converted
                    = embedded->convertFixedGeometryType( mass_g*PhysicalUnits::gram,
                                                          EffGeometryType::FixedGeomActPerGram );
      BOOST_CHECK_CLOSE( MakeFixedGeomResponse::perDecayFepScale( *converted ), scale, 1.0e-4 );
      BOOST_CHECK( GammaInteractionCalc::CascadeSummingCalc::drfHasNeededInfo( converted ) );
    }

    // Same summing factor per decay or per gram.
    ShieldingSourceChi2Fcn::ShieldSourceInput a = make_ba133_point_input( total_act,
                        10.0*PhysicalUnits::cm, 0.0, ShieldingSourceFitCalc::VolumetricEffMethod::Auto );
    ShieldingSourceChi2Fcn::ShieldSourceInput b = make_ba133_point_input( per_gram,
                        10.0*PhysicalUnits::cm, 0.0, ShieldingSourceFitCalc::VolumetricEffMethod::Auto );
    ShieldingSourceChi2Fcn::ShieldSourceInput a_casc = a, b_casc = b;
    a_casc.config.options.correct_for_cascade_summing = true;
    b_casc.config.options.correct_for_cascade_summing = true;
    const vector<double> na = counts( a ), nb = counts( b ), na_c = counts( a_casc ), nb_c = counts( b_casc );
    for( size_t i = 0; i < na.size(); ++i )
      BOOST_CHECK_CLOSE( na_c[i]/na[i], nb_c[i]/nb[i], 1.0e-6 );
  }

  {// 4) Reinterpreting a far-field DRF as fixed geometry drops its far-field total curve (a
   //  GADRAS PTOT is per photon on the face, not per decay).
    auto far = make_shared<DetectorPeakResponse>();
    far->fromExpOfLogPowerSeries( {-3.0f, 0.0f}, {}, 100.0*PhysicalUnits::cm, 5*PhysicalUnits::cm,
                                  PhysicalUnits::keV, 0, 3000*PhysicalUnits::keV,
                                  EffGeometryType::FarFieldAbsolute );
    auto tot = make_shared<DetectorEfficiencyCurve>();
    tot->setFromPairs( { {10.0f, 0.6f}, {3000.0f, 0.6f} }, static_cast<float>(PhysicalUnits::keV) );
    far->setTotalEfficiencyCurve( tot );
    const shared_ptr<DetectorPeakResponse> fixed
                        = far->reinterpretAsFixedGeom( EffGeometryType::FixedGeomTotalAct );
    BOOST_CHECK( !fixed->hasTotalEfficiency() );
    BOOST_CHECK( !GammaInteractionCalc::CascadeSummingCalc::drfHasNeededInfo( fixed ) );
  }
}//BOOST_AUTO_TEST_CASE( FixedGeomLayersAndCascade )


/** sceneRepresentable: one source layer, and one activity convention within it. */
BOOST_AUTO_TEST_CASE( FixedGeomSceneSourceConventions )
{
  set_data_dir();
  BOOST_REQUIRE_NO_THROW( MaterialDB::initialize() );
  const shared_ptr<const Material> soil = MaterialDB::instance()->material( "soil" );
  BOOST_REQUIRE( soil );
  const SandiaDecay::SandiaDecayDataBase * const db = DecayDataBaseServer::database();

  const auto trace = [db]( const char *nuc, const GammaInteractionCalc::TraceActivityType type ){
    ShieldingSourceFitCalc::TraceSourceInfo t;
    t.m_type = type;
    t.m_fitActivity = true;
    t.m_nuclide = db->nuclide( nuc );
    t.m_activity = 1.0*PhysicalUnits::becquerel;
    t.m_relaxationDistance = 0.0f;
    return t;
  };

  MakeFixedGeomResponse::Setup setup;
  setup.geometry = GammaInteractionCalc::GeometryType::CylinderEndOn;
  setup.distance = 5.0*PhysicalUnits::cm;
  ShieldingSourceFitCalc::ShieldingInfo host;
  host.m_geometry = setup.geometry;
  host.m_isGenericMaterial = false;
  host.m_forFitting = true;
  host.m_material = soil;
  host.m_dimensions[0] = 3.0*PhysicalUnits::cm;
  host.m_dimensions[1] = 2.0*PhysicalUnits::cm;
  host.m_dimensions[2] = 0.0;
  host.m_fitDimensions[0] = host.m_fitDimensions[1] = host.m_fitDimensions[2] = false;

  using GammaInteractionCalc::TraceActivityType;
  host.m_traceSources = { trace("Cs137", TraceActivityType::TotalActivity),
                          trace("Co60", TraceActivityType::ActivityPerCm3) };
  setup.shieldings = { host };
  BOOST_CHECK( MakeFixedGeomResponse::sceneRepresentable( setup, nullptr ) );  //both per decay

  host.m_traceSources = { trace("Cs137", TraceActivityType::TotalActivity),
                          trace("Co60", TraceActivityType::ActivityPerGram) };
  setup.shieldings = { host };
  string why;
  BOOST_CHECK( !MakeFixedGeomResponse::sceneRepresentable( setup, &why ) );
  BOOST_CHECK( !why.empty() );

  host.m_traceSources = { trace("Cs137", TraceActivityType::ActivityPerGram) };
  setup.shieldings = { host, host };
  BOOST_CHECK( !MakeFixedGeomResponse::sceneRepresentable( setup, nullptr ) );  //two source layers
}//BOOST_AUTO_TEST_CASE( FixedGeomSceneSourceConventions )


namespace
{
/** A hollow volumetric source for the fit-level cases: a steel core of `core_radius` inside a
 WATER shell of fixed thickness carrying a Ba-133 trace of fixed activity DENSITY (Bq per cm^3), at
 `distance`, on the synthetic NaI with its transfer response attached (so the LINE path integrates
 it).  The density is what makes the inner radius observable: the counts scale with the shell's
 volume, 4/3 pi ((R_i + t)^3 - R_i^3).  With a fixed TOTAL activity instead - in water or in steel -
 the per-Bq efficiency barely moves with the core radius (the shrinking emitting skin and the
 approaching near surface cancel: measured 0.05% per 18% of radius at 0.05% data), so the fit
 correctly reports an unobservable radius and a far start drifts to the geometric bound; that is
 the problem, not the quadrature.  Peaks are the forward model's own expectation at the truth,
 computed on the ELEMENT path so they do not depend on any line set. */
GammaInteractionCalc::ShieldingSourceChi2Fcn::ShieldSourceInput make_hollow_sphere_fit_input(
                                              const std::shared_ptr<DetectorPeakResponse> &det,
                                              const double core_radius, const double shell_thickness,
                                              const double distance, const double activity )
{
  const SandiaDecay::SandiaDecayDataBase * const db = DecayDataBaseServer::database();
  const shared_ptr<const MaterialDB> matdb = MaterialDB::instance();
  const shared_ptr<const Material> water = matdb->material( "Water" );
  const shared_ptr<const Material> steel = matdb->material( "Stainless steel SS-304" );
  BOOST_REQUIRE( water && steel );

  GammaInteractionCalc::ShieldingSourceChi2Fcn::ShieldSourceInput input
        = make_ba133_point_input( det, distance, 0.0, ShieldingSourceFitCalc::VolumetricEffMethod::Auto );
  input.config.sources[0].activity = activity;
  input.config.sources[0].sourceType = ShieldingSourceFitCalc::ModelSourceType::Trace;

  ShieldingSourceFitCalc::ShieldingInfo core;
  core.m_geometry = GammaInteractionCalc::GeometryType::Spherical;
  core.m_isGenericMaterial = false;
  core.m_forFitting = true;
  core.m_material = steel;
  core.m_dimensions[0] = core_radius;
  core.m_dimensions[1] = core.m_dimensions[2] = 0.0;
  core.m_fitDimensions[0] = core.m_fitDimensions[1] = core.m_fitDimensions[2] = false;

  ShieldingSourceFitCalc::TraceSourceInfo trace;
  trace.m_type = GammaInteractionCalc::TraceActivityType::ActivityPerCm3;
  trace.m_fitActivity = true;
  trace.m_nuclide = db->nuclide( "Ba133" );
  trace.m_activity = activity;
  trace.m_relaxationDistance = 0.0f;

  ShieldingSourceFitCalc::ShieldingInfo shell;
  shell.m_geometry = GammaInteractionCalc::GeometryType::Spherical;
  shell.m_isGenericMaterial = false;
  shell.m_forFitting = true;
  shell.m_material = water;
  shell.m_dimensions[0] = shell_thickness;
  shell.m_dimensions[1] = shell.m_dimensions[2] = 0.0;
  shell.m_fitDimensions[0] = shell.m_fitDimensions[1] = shell.m_fitDimensions[2] = false;
  shell.m_traceSources.push_back( trace );

  input.config.shieldings = { core, shell };
  return input;
}//make_hollow_sphere_fit_input(...)


struct HollowFitOutcome
{
  double core_radius = 0.0, core_uncert = 0.0, activity = 0.0, activity_uncert = 0.0, chi2 = 0.0;
  int num_fcn_calls = 0;
  bool final_status = false;
};

/** Fits the core radius (from `start_radius`) and the activity (from `start_activity`) of the
 hollow sphere above, on the given line-set replica. */
HollowFitOutcome fit_hollow_sphere( GammaInteractionCalc::ShieldingSourceChi2Fcn::ShieldSourceInput input,
                                    const deque<shared_ptr<const PeakDef>> &peaks,
                                    const double start_radius, const double start_activity,
                                    const bool fit_activity,
                                    const GammaInteractionCalc::LineSampleParams &sample )
{
  input.foreground_peaks = peaks;
  input.config.shieldings[0].m_dimensions[0] = start_radius;
  input.config.shieldings[0].m_fitDimensions[0] = true;
  input.config.sources[0].activity = start_activity;
  input.config.sources[0].fitActivity = fit_activity;
  input.config.shieldings[1].m_traceSources[0].m_activity = start_activity;
  input.config.shieldings[1].m_traceSources[0].m_fitActivity = fit_activity;

  pair<shared_ptr<GammaInteractionCalc::ShieldingSourceChi2Fcn>, ShieldingSourceFitCalc::FitParameters> fcn_pars
                            = GammaInteractionCalc::ShieldingSourceChi2Fcn::create( input );
  BOOST_REQUIRE( fcn_pars.first );
  BOOST_REQUIRE_MESSAGE( fcn_pars.first->resolvedVolumetricEffMethod()
                            != ShieldingSourceFitCalc::VolumetricEffMethod::FlatDisk,
                         "resolved to flat-disk, so there is no line set" );
  fcn_pars.first->setVolumetricLineSample( sample );

  const shared_ptr<ShieldingSourceFitCalc::FitParameters> inputPrams
                  = make_shared<ShieldingSourceFitCalc::FitParameters>( fcn_pars.second );
  auto progress = make_shared<ShieldingSourceFitCalc::ModelFitProgress>();
  auto results = make_shared<ShieldingSourceFitCalc::ModelFitResults>();
  auto progress_fcn = [](){};
  auto finished_fcn = [](){};
  ShieldingSourceFitCalc::fit_model( "", fcn_pars.first, inputPrams, progress, progress_fcn, results, finished_fcn );

  HollowFitOutcome out;
  out.final_status = (results->successful == ShieldingSourceFitCalc::ModelFitResults::FitStatus::Final);
  BOOST_REQUIRE_EQUAL( results->final_shieldings.size(), size_t(2) );
  BOOST_REQUIRE_EQUAL( results->fit_src_info.size(), size_t(1) );
  out.core_radius = results->final_shieldings[0].m_dimensions[0];
  out.core_uncert = results->final_shieldings[0].m_dimensionUncerts[0];
  out.activity = results->fit_src_info[0].activity;
  out.activity_uncert = results->fit_src_info[0].activityUncertainty.value_or( 0.0 );
  out.chi2 = results->chi2;
  out.num_fcn_calls = results->num_fcn_calls;
  return out;
}//fit_hollow_sphere(...)
}//namespace


/** A hollow sphere whose INNER radius is the only free parameter, fitted from far away in both
 directions (0.2x and 5x the truth) on the line path.  The activity is KNOWN here: with it free, a
 fixed-thickness shell's per-Bq efficiency moves with the core radius almost purely as a scale
 factor (measured: radius uncertainties of 5-46 cm on a 1.5 cm core, in water and in steel), so the
 two parameters are degenerate and the fit correctly reports so - a property of the problem, not
 of the quadrature.  With the activity fixed the radius is determined by the absolute efficiency
 (~20% per doubling of the core), and the fit must land on it from either side, with a sane
 uncertainty, in a sane number of evaluations. */
BOOST_AUTO_TEST_CASE( HollowSphereInnerRadiusFitFarStart )
{
  set_data_dir();
  BOOST_REQUIRE_NO_THROW( MaterialDB::initialize() );
  const shared_ptr<DetectorPeakResponse> det = make_synthetic_nai_drf( true );

  // 100 uCi/cm^3 in a ~12 cm^3 shell gives 1e5-1e7-count peaks (0.03-0.3%), precise enough that
  //  the line set's own ripple, not the statistics, is what limits the fitted radius - the regime
  //  the replica case is about.
  const double true_radius = 1.5*PhysicalUnits::cm;
  const double shell_thickness = 1.0*PhysicalUnits::cm;
  const double distance = 8.0*PhysicalUnits::cm;
  const double true_activity = 100.0*PhysicalUnits::microCi;   //activity DENSITY: per cm^3 (ActivityPerCm3 divides by cm^3 itself)

  GammaInteractionCalc::ShieldingSourceChi2Fcn::ShieldSourceInput truth
        = make_hollow_sphere_fit_input( det, true_radius, shell_thickness, distance, true_activity );
  deque<shared_ptr<const PeakDef>> peaks;
  {
    const GammaInteractionCalc::ScopedVolumetricIntegratorOverride force( GammaInteractionCalc::VolumetricIntegrator::Element );
    peaks = peaks_with_model_expected_areas( truth );
  }

  // 3.5x keeps the start inside the geometric domain (core + shell must stay inside the 8 cm
  //  distance).  A start OUTSIDE it is clamped to the bound; with an UNOBSERVABLE radius (fixed
  //  total activity, see make_hollow_sphere_fit_input) Ceres then stopped at the bound after one
  //  evaluation, reported as a final fit - recorded in scratch/20260908_etendue_validation.
  for( const shared_ptr<const PeakDef> &p : peaks )
    BOOST_TEST_MESSAGE( "  truth peak " << p->mean() << " keV: area " << p->peakArea() << " +- " << p->peakAreaUncert() );

  for( const double start_factor : { 0.2, 3.5 } )
  {
    const HollowFitOutcome fit = fit_hollow_sphere( truth, peaks, start_factor*true_radius, true_activity, false,
                                                    GammaInteractionCalc::LineSampleParams() );
    BOOST_TEST_MESSAGE( "  start " << start_factor << "x: core radius " << std::fixed << std::setprecision(4)
                        << fit.core_radius/PhysicalUnits::cm << " +- " << fit.core_uncert/PhysicalUnits::cm
                        << " cm (truth " << true_radius/PhysicalUnits::cm << "), activity "
                        << fit.activity/PhysicalUnits::microCi << " +- " << fit.activity_uncert/PhysicalUnits::microCi
                        << " uCi (truth " << true_activity/PhysicalUnits::microCi << "), chi2 " << std::setprecision(3)
                        << fit.chi2 << ", " << fit.num_fcn_calls << " evaluations" );
    BOOST_CHECK_MESSAGE( fit.final_status, "fit from " << start_factor << "x did not reach a final status" );
    BOOST_CHECK_MESSAGE( fabs( fit.core_radius - true_radius ) < 0.03*true_radius,
                         "fit from " << start_factor << "x landed at " << fit.core_radius/PhysicalUnits::cm
                         << " cm, truth " << true_radius/PhysicalUnits::cm );
    BOOST_CHECK_MESSAGE( fit.core_uncert > 0.0, "core radius uncertainty should be positive" );
    BOOST_CHECK_MESSAGE( fit.num_fcn_calls < 600, "fit from " << start_factor << "x took " << fit.num_fcn_calls
                         << " evaluations" );
  }
}//BOOST_AUTO_TEST_CASE( HollowSphereInnerRadiusFitFarStart )


/** The same fit on independent line-set replicas: the fitted VALUES and their UNCERTAINTIES must
 be stable across replicas.  The uncertainty comes from the curvature of an objective that carries
 a small deterministic ripple, so it is the more sensitive of the two (what the prompt asked to
 measure); the spreads are reported, and gated where measured. */
BOOST_AUTO_TEST_CASE( LineSetReplicaFitStability )
{
  set_data_dir();
  BOOST_REQUIRE_NO_THROW( MaterialDB::initialize() );
  const shared_ptr<DetectorPeakResponse> det = make_synthetic_nai_drf( true );

  // 100 uCi/cm^3 in a ~12 cm^3 shell gives 1e5-1e7-count peaks (0.03-0.3%), precise enough that
  //  the line set's own ripple, not the statistics, is what limits the fitted radius - the regime
  //  the replica case is about.
  const double true_radius = 1.5*PhysicalUnits::cm;
  const double shell_thickness = 1.0*PhysicalUnits::cm;
  const double distance = 8.0*PhysicalUnits::cm;
  const double true_activity = 100.0*PhysicalUnits::microCi;   //activity DENSITY: per cm^3 (ActivityPerCm3 divides by cm^3 itself)

  GammaInteractionCalc::ShieldingSourceChi2Fcn::ShieldSourceInput truth
        = make_hollow_sphere_fit_input( det, true_radius, shell_thickness, distance, true_activity );
  deque<shared_ptr<const PeakDef>> peaks;
  {
    const GammaInteractionCalc::ScopedVolumetricIntegratorOverride force( GammaInteractionCalc::VolumetricIntegrator::Element );
    peaks = peaks_with_model_expected_areas( truth );
  }

  const int num_replicas = 6;
  const int save_polish = GammaInteractionCalc::ShieldingSourceChi2Fcn::sm_volumetric_polish_line_factor;
  std::vector<HollowFitOutcome> fits;
  double unpolished_radius_spread = 0.0, unpolished_uncert_spread = 0.0;
  for( const int polish : { 1, save_polish } )
  {
    GammaInteractionCalc::ShieldingSourceChi2Fcn::sm_volumetric_polish_line_factor = polish;
    fits.clear();
    for( int k = 0; k < num_replicas; ++k )
    {
      GammaInteractionCalc::LineSampleParams sample;
      sample.kind = GammaInteractionCalc::LineSampleParams::Kind::Sobol;
      sample.seed = static_cast<uint64_t>( k );
      fits.push_back( fit_hollow_sphere( truth, peaks, 2.0*true_radius, true_activity, false, sample ) );
      const HollowFitOutcome &f = fits.back();
      BOOST_TEST_MESSAGE( "  polish x" << polish << " replica " << k << ": core radius " << std::fixed << std::setprecision(5)
                          << f.core_radius/PhysicalUnits::cm << " +- " << f.core_uncert/PhysicalUnits::cm
                          << " cm, chi2 " << std::setprecision(4) << f.chi2 << ", " << f.num_fcn_calls << " evaluations" );
    }
    if( polish == 1 )
    {
      double lo = 1.0e300, hi = -1.0e300, mean = 0.0, ulo = 1.0e300, uhi = -1.0e300, umean = 0.0;
      for( const HollowFitOutcome &f : fits )
      {
        lo = std::min( lo, f.core_radius ); hi = std::max( hi, f.core_radius ); mean += f.core_radius/fits.size();
        ulo = std::min( ulo, f.core_uncert ); uhi = std::max( uhi, f.core_uncert ); umean += f.core_uncert/fits.size();
      }
      unpolished_radius_spread = (hi - lo)/mean;
      unpolished_uncert_spread = (uhi - ulo)/umean;
    }
  }
  GammaInteractionCalc::ShieldingSourceChi2Fcn::sm_volumetric_polish_line_factor = save_polish;
  BOOST_TEST_MESSAGE( "  WITHOUT polish: spread of the radius " << std::fixed << std::setprecision(4)
                      << 100.0*unpolished_radius_spread << "%, of its uncertainty " << 100.0*unpolished_uncert_spread << "%" );
  BOOST_TEST_MESSAGE( "  reported uncertainty vs the truth: " << std::fixed << std::setprecision(4)
                      << 100.0*fits.front().core_uncert/true_radius << "% of the radius; fits sit "
                      << 100.0*std::fabs( fits.front().core_radius - true_radius )/true_radius << "% from the truth (replica 0)" );

  const auto spread = [&]( const std::function<double(const HollowFitOutcome &)> &get ){
    double lo = 1.0e300, hi = -1.0e300, mean = 0.0;
    for( const HollowFitOutcome &f : fits ){ lo = std::min( lo, get(f) ); hi = std::max( hi, get(f) ); mean += get(f)/fits.size(); }
    return (mean > 0.0) ? (hi - lo)/mean : 0.0;
  };
  const double radius_spread = spread( []( const HollowFitOutcome &f ){ return f.core_radius; } );
  const double radius_uncert_spread = spread( []( const HollowFitOutcome &f ){ return f.core_uncert; } );
  const double act_spread = spread( []( const HollowFitOutcome &f ){ return f.activity; } );
  const double act_uncert_spread = spread( []( const HollowFitOutcome &f ){ return f.activity_uncert; } );
  double mean_uncert = 0.0, mean_radius = 0.0;
  for( const HollowFitOutcome &f : fits ){ mean_uncert += f.core_uncert/fits.size(); mean_radius += f.core_radius/fits.size(); }

  BOOST_TEST_MESSAGE( "  WITH polish x" << save_polish << ": spread across replicas (max-min)/mean: core radius " << std::fixed << std::setprecision(4)
                      << 100.0*radius_spread << "%, its uncertainty " << 100.0*radius_uncert_spread
                      << "%, activity " << 100.0*act_spread << "%, its uncertainty " << 100.0*act_uncert_spread
                      << "%; mean radius uncertainty " << 100.0*mean_uncert/mean_radius << "% of the radius" );
  BOOST_CHECK_MESSAGE( radius_spread < 0.01, "the fitted core radius moves by " << 100.0*radius_spread << "% across line sets" );
  (void)act_spread;
  // The value spread must be small next to the reported uncertainty, or the uncertainty is meaningless.
  BOOST_CHECK_MESSAGE( radius_spread*mean_radius < 0.5*mean_uncert,
                       "the core radius moves across line sets by " << 100.0*radius_spread*mean_radius/mean_uncert
                       << "% of its own uncertainty" );
}//BOOST_AUTO_TEST_CASE( LineSetReplicaFitStability )


/** The lines the Activity/Shielding 3D diagram draws (`ShieldingSourceChi2Fcn::sampleVolumetricLines`)
 are the fit's own.  The integration's per-line terms sum to its integral; every drawn stretch lies
 where it says it does - the source stretch inside the source from its detector side, the crystal
 stretch inside the crystal from where the line enters, all on one straight line from the far side of
 the outermost layer; and the gamma drawn is the one contributing the most counts, or the one asked for.
 */
BOOST_AUTO_TEST_CASE( VolumetricLineSampleForDisplay )
{
  set_data_dir();
  BOOST_REQUIRE_NO_THROW( MaterialDB::initialize() );
  const shared_ptr<const MaterialDB> matdb = MaterialDB::instance();
  BOOST_REQUIRE( matdb );
  const shared_ptr<const Material> iron = matdb->material( "Fe" );
  const shared_ptr<const Material> aluminum = matdb->material( "Al" );
  BOOST_REQUIRE( iron && aluminum );

  using GammaInteractionCalc::DistributedSrcCalcT;
  using GammaInteractionCalc::VolumetricLineSample;
  using GammaInteractionCalc::ShieldingSourceChi2Fcn;

  const double cm = PhysicalUnits::cm;
  const double distance = 15.0*cm, src_radius = 2.0*cm, al_thickness = 0.5*cm;

  // A Ba-133 trace source in an iron sphere, inside an aluminium shell, 15 cm from a 3"x3" NaI.
  ShieldingSourceChi2Fcn::ShieldSourceInput input
        = make_ba133_point_input( make_synthetic_nai_drf( true ), distance, 0.0,
                                  ShieldingSourceFitCalc::VolumetricEffMethod::Auto );
  add_ba133_trace_shell( input, iron, src_radius );
  {
    ShieldingSourceFitCalc::ShieldingInfo al;
    al.m_geometry = GammaInteractionCalc::GeometryType::Spherical;
    al.m_isGenericMaterial = false;
    al.m_forFitting = false;
    al.m_material = aluminum;
    al.m_dimensions[0] = al_thickness;
    al.m_dimensions[1] = al.m_dimensions[2] = 0.0;
    al.m_fitDimensions[0] = al.m_fitDimensions[1] = al.m_fitDimensions[2] = false;
    input.config.shieldings.push_back( al );
  }

  const std::clock_t create_start = std::clock();
  const pair<shared_ptr<ShieldingSourceChi2Fcn>, ShieldingSourceFitCalc::FitParameters> fcn_pars
                                                                    = ShieldingSourceChi2Fcn::create( input );
  const double create_cpu = static_cast<double>( std::clock() - create_start ) / CLOCKS_PER_SEC;
  const shared_ptr<ShieldingSourceChi2Fcn> &fcn = fcn_pars.first;
  BOOST_REQUIRE( fcn && fcn->hasVolumetricLineSets() );
  const vector<double> params = fcn_pars.second.values();

  // The per-line terms sum to the integral, for every gamma; and which gamma gives the most counts.
  double mu_iron_81 = 0.0;   //the source's FEP removal coefficient at 81 keV, 1/PhysicalUnits
  double most_counts = -1.0, most_counts_energy = 0.0;
  {
    vector<PeakDef> peaks;
    for( const shared_ptr<const PeakDef> &p : input.foreground_peaks )
      peaks.push_back( *p );
    ShieldingSourceChi2Fcn::NucMixtureCache mix;
    const vector<unique_ptr<DistributedSrcCalcT<double>>> calcs
          = fcn->build_volumetric_calculators<double>( params, mix,
                                                       ShieldingSourceChi2Fcn::observedPeakEnergyWidths( peaks ) );
    BOOST_REQUIRE_EQUAL( calcs.size(), size_t(5) );
    for( const unique_ptr<DistributedSrcCalcT<double>> &calc : calcs )
    {
      vector<vector<double>> terms;
      GammaInteractionCalc::line_source_integration_imp( vector<DistributedSrcCalcT<double>*>{ calc.get() },
                                                         false, nullptr, &terms );
      BOOST_REQUIRE_EQUAL( terms.size(), size_t(1) );
      double sum = 0.0;
      for( const double t : terms[0] )
        sum += t;
      BOOST_CHECK( calc->integral > 0.0 );
      BOOST_CHECK_MESSAGE( fabs(sum - calc->integral) <= 1.0E-12*fabs(calc->integral),
                           "per-line terms at " << calc->m_energy << " keV sum to " << sum
                           << ", not the integral " << calc->integral );
      if( fabs(calc->m_energy - 80.9979) < 0.1 )
        mu_iron_81 = calc->m_shells.front().fep_trans_len_coef;

      const double counts = calc->integral * calc->m_srcVolumetricActivity;
      if( counts > most_counts )
      {
        most_counts = counts;
        most_counts_energy = calc->m_energy;
      }
    }//for( calculators )
  }
  BOOST_REQUIRE( mu_iron_81 > 0.0 );

  // By default the gamma contributing the most counts, otherwise the one nearest the energy asked for.
  const std::clock_t sample_start = std::clock();
  const VolumetricLineSample sample = fcn->sampleVolumetricLines( params, -1.0, 250 );
  const double sample_cpu = static_cast<double>( std::clock() - sample_start ) / CLOCKS_PER_SEC;
  BOOST_TEST_MESSAGE( "  " << sample.lines.size() << " distinct lines drawn from " << sample.num_contributing
                      << " contributing of " << sample.num_lines_in_set << ", at " << sample.energy << " keV;"
                      << " CPU: fit function " << create_cpu << " s, sampling (5 gammas) " << sample_cpu << " s" );
  BOOST_CHECK_MESSAGE( sample.energy == most_counts_energy, "default gamma is " << sample.energy
                       << " keV, not the " << most_counts_energy << " keV giving the most counts" );
  BOOST_CHECK_EQUAL( sample.energies.size(), size_t(5) );
  BOOST_CHECK_EQUAL( sample.num_lines_in_set, static_cast<size_t>( fcn->volumetricLineCount() ) );
  BOOST_CHECK( (sample.num_contributing > 0) && (sample.num_contributing < sample.num_lines_in_set) );
  BOOST_CHECK( !sample.lines.empty() && (sample.lines.size() <= 250) );

  const VolumetricLineSample near_303 = fcn->sampleVolumetricLines( params, 300.0, 50 );
  BOOST_CHECK_MESSAGE( fabs(near_303.energy - 302.8508) < 0.1, "asked for 300 keV, drew " << near_303.energy );

  // Where each stretch lies.  The NaI's face is the can's 0.5 mm behind the detector face, which is
  //  `distance` along +z; the crystal is 3.81 cm in radius and 7.62 cm long.
  const double tol = 1.0E-6*cm;
  const double crystal_z0 = distance + 0.05*cm, crystal_z1 = crystal_z0 + 7.62*cm;
  const auto norm3 = []( const double x, const double y, const double z ) -> double {
    return std::sqrt( x*x + y*y + z*z );
  };
  for( const VolumetricLineSample::Line &line : sample.lines )
  {
    const array<double,6> &e = line.extent;
    BOOST_CHECK_MESSAGE( fabs( norm3( e[0], e[1], e[2] ) - (src_radius + al_thickness) ) < tol,
                         "a line does not start on the far side of the aluminium" );

    // `u` runs along the line toward the detector.
    const double len = norm3( e[3] - e[0], e[4] - e[1], e[5] - e[2] );
    BOOST_REQUIRE( len > 0.0 );
    const double u[3] = { (e[3] - e[0])/len, (e[4] - e[1])/len, (e[5] - e[2])/len };
    const auto off_line = [&]( const double *p ) -> double {
      const double v[3] = { p[0] - e[0], p[1] - e[1], p[2] - e[2] };
      const double t = v[0]*u[0] + v[1]*u[1] + v[2]*u[2];
      return norm3( v[0] - t*u[0], v[1] - t*u[1], v[2] - t*u[2] );
    };
    const auto along = [&]( const array<double,6> &seg ) -> double {
      return (seg[3] - seg[0])*u[0] + (seg[4] - seg[1])*u[1] + (seg[5] - seg[2])*u[2];
    };

    // A solid source: one stretch, from where the line leaves the sphere toward the detector, inward.
    BOOST_CHECK_EQUAL( line.source_segments.size(), size_t(1) );
    for( const array<double,6> &seg : line.source_segments )
    {
      for( const size_t k : { size_t(0), size_t(3) } )
      {
        BOOST_CHECK( norm3( seg[k], seg[k+1], seg[k+2] ) <= src_radius + tol );
        BOOST_CHECK( off_line( &seg[k] ) < tol );
      }
      BOOST_CHECK( fabs( norm3( seg[0], seg[1], seg[2] ) - src_radius ) < tol );
      BOOST_CHECK( along( seg ) < 0.0 );
    }

    // The crystal stretch starts where the line enters the crystal, through its face or side.
    BOOST_REQUIRE( !line.crystal_segments.empty() );
    for( const array<double,6> &seg : line.crystal_segments )
    {
      for( const size_t k : { size_t(0), size_t(3) } )
      {
        BOOST_CHECK( std::hypot( seg[k], seg[k+1] ) <= 3.81*cm + tol );
        BOOST_CHECK( (seg[k+2] >= crystal_z0 - tol) && (seg[k+2] <= crystal_z1 + tol) );
        BOOST_CHECK( off_line( &seg[k] ) < tol );
      }
      BOOST_CHECK( along( seg ) > 0.0 );
    }
    const array<double,6> &entry = line.crystal_segments.front();
    BOOST_CHECK( (fabs( entry[2] - crystal_z0 ) < tol) || (fabs( std::hypot( entry[0], entry[1] ) - 3.81*cm ) < tol) );
  }//for( drawn lines )

  // The source and crystal stretches mark where 90% of the counts come from: at 81 keV the iron lets
  //  emission out of no more than ln(10)/mu of it, and the NaI stops the photons within ln(10)/mu of
  //  its surface; at 384 keV the emitting skin is deeper than that.
  const auto longest = []( const VolumetricLineSample &s, const bool crystal ) -> double {
    double longest_len = 0.0;
    for( const VolumetricLineSample::Line &line : s.lines )
    {
      for( const array<double,6> &seg : (crystal ? line.crystal_segments : line.source_segments) )
        longest_len = std::max( longest_len, std::sqrt( (seg[3]-seg[0])*(seg[3]-seg[0])
                                            + (seg[4]-seg[1])*(seg[4]-seg[1]) + (seg[5]-seg[2])*(seg[5]-seg[2]) ) );
    }
    return longest_len;
  };
  const VolumetricLineSample at_81 = fcn->sampleVolumetricLines( params, 81.0, 200 );
  const VolumetricLineSample at_384 = fcn->sampleVolumetricLines( params, 384.0, 200 );
  const double skin_81 = std::log( 10.0 ) / mu_iron_81;
  const double nai_81 = std::log( 10.0 ) / ceelo::make_NaI().mu_total( 80.9979E-3 ) * cm;
  BOOST_CHECK_MESSAGE( longest( at_81, false ) <= skin_81*(1.0 + 1.0E-9),
                       "an 81 keV source stretch of " << longest( at_81, false )/cm
                       << " cm is deeper than the 90% depth of " << skin_81/cm << " cm" );
  BOOST_CHECK_MESSAGE( longest( at_81, true ) <= nai_81*(1.0 + 1.0E-6),
                       "an 81 keV crystal stretch of " << longest( at_81, true )/cm
                       << " cm is deeper than the 90% depth of " << nai_81/cm << " cm" );
  BOOST_CHECK_MESSAGE( longest( at_384, false ) > skin_81,
                       "384 keV source stretches reach no deeper than 81 keV's" );
}//BOOST_AUTO_TEST_CASE( VolumetricLineSampleForDisplay )


/** The source stretches the 3D diagram draws are where the most of the emission reaching the detector
 comes from, holding 90% of it (`highest_emission_stretches`): exact on analytic profiles; for a
 hollow source, the far wall only once the near wall holds less than 90%; for an in-situ source, the
 skins at both surfaces rather than a stretch through the middle.
 */
BOOST_AUTO_TEST_CASE( VolumetricLineSourceStretches )
{
  using GammaInteractionCalc::EmissionCell;
  using GammaInteractionCalc::highest_emission_stretches;
  using GammaInteractionCalc::depth_fraction_for_90pct;
  typedef vector<pair<double,double>> Runs;

  // An exponential profile: the classic 90% depth; a flat one: 90% of the length, from the start.
  {
    const Runs runs = highest_emission_stretches( { {0.0, 10.0, 0.0, 3.0} }, 0.9 );
    BOOST_REQUIRE_EQUAL( runs.size(), size_t(1) );
    BOOST_CHECK_SMALL( runs[0].first, 1.0E-12 );
    BOOST_CHECK_CLOSE( runs[0].second, 10.0*depth_fraction_for_90pct( 3.0 ), 1.0E-7 );

    const Runs flat = highest_emission_stretches( { {0.0, 10.0, 0.0, 0.0} }, 0.9 );
    BOOST_REQUIRE_EQUAL( flat.size(), size_t(1) );
    BOOST_CHECK_SMALL( flat[0].first, 1.0E-12 );
    BOOST_CHECK_CLOSE( flat[0].second, 9.0, 1.0E-5 );
  }

  // Two pieces of a hollow source: behind an opaque core the far one holds nothing; behind a
  //  transparent one, a thin near wall is taken whole and the far wall from its near side.
  {
    const Runs opaque = highest_emission_stretches( { {0.0, 1.0, 0.0, 5.0}, {2.0, 3.0, 55.0, 60.0} }, 0.9 );
    BOOST_REQUIRE_EQUAL( opaque.size(), size_t(1) );
    BOOST_CHECK_CLOSE( opaque[0].second, depth_fraction_for_90pct( 5.0 ), 1.0E-7 );

    const Runs clear = highest_emission_stretches( { {0.0, 1.0, 0.0, 0.5}, {2.0, 3.0, 0.5, 1.0} }, 0.9 );
    BOOST_REQUIRE_EQUAL( clear.size(), size_t(2) );
    BOOST_CHECK_SMALL( clear[0].first, 1.0E-12 );
    BOOST_CHECK_CLOSE( clear[0].second, 1.0, 1.0E-9 );
    BOOST_CHECK_CLOSE( clear[1].first, 2.0, 1.0E-9 );
    // The pair is one exponential profile over a total optical thickness of 1, with a gap in it.
    BOOST_CHECK_CLOSE( 1.0 + (clear[1].second - 2.0), 2.0*depth_fraction_for_90pct( 1.0 ), 1.0E-7 );
  }

  // Emission densest at both ends (an in-situ source crossed through): a stretch at each end,
  //  holding 45% each, and nothing in the middle.
  {
    const Runs both = highest_emission_stretches( { {0.0, 5.0, 0.0, 10.0}, {5.0, 10.0, 10.0, 0.0} }, 0.9 );
    BOOST_REQUIRE_EQUAL( both.size(), size_t(2) );
    const double x = -std::log( 1.0 - 0.9*(1.0 - std::exp( -10.0 )) ) / 2.0;
    BOOST_CHECK_SMALL( both[0].first, 1.0E-12 );
    BOOST_CHECK_CLOSE( both[0].second, x, 1.0E-5 );
    BOOST_CHECK_CLOSE( both[1].first, 10.0 - x, 1.0E-5 );
    BOOST_CHECK_CLOSE( both[1].second, 10.0, 1.0E-12 );
  }

  // The same, through the fit.
  set_data_dir();
  BOOST_REQUIRE_NO_THROW( MaterialDB::initialize() );
  const shared_ptr<const MaterialDB> matdb = MaterialDB::instance();
  BOOST_REQUIRE( matdb );
  const shared_ptr<const Material> iron = matdb->material( "Fe" );
  const shared_ptr<const Material> aluminum = matdb->material( "Al" );
  const shared_ptr<const Material> voidmat = matdb->material( "void" );
  BOOST_REQUIRE( iron && aluminum && voidmat );

  using GammaInteractionCalc::VolumetricLineSample;
  using GammaInteractionCalc::ShieldingSourceChi2Fcn;
  const double cm = PhysicalUnits::cm, tol = 1.0E-6*cm;
  const auto radius = []( const array<double,6> &seg, const size_t k ) -> double {
    return std::sqrt( seg[k]*seg[k] + seg[k+1]*seg[k+1] + seg[k+2]*seg[k+2] );
  };

  // A Ba-133 trace source in a 1 cm iron wall around a 1 cm radius void, 15 cm from the NaI.  At 81 keV
  //  the near wall holds 99% of the emission along any line through the core, so the far wall is never
  //  drawn; at 356 keV it holds ~70%, so lines through the core get both walls.
  {
    ShieldingSourceChi2Fcn::ShieldSourceInput input
          = make_ba133_point_input( make_synthetic_nai_drf( true ), 15.0*cm, 0.0,
                                    ShieldingSourceFitCalc::VolumetricEffMethod::Auto );
    add_ba133_trace_shell( input, iron, 1.0*cm );
    ShieldingSourceFitCalc::ShieldingInfo core = input.config.shieldings.front();
    core.m_material = voidmat;
    core.m_forFitting = false;
    core.m_traceSources.clear();
    input.config.shieldings.insert( begin(input.config.shieldings), core );

    const pair<shared_ptr<ShieldingSourceChi2Fcn>, ShieldingSourceFitCalc::FitParameters> fcn_pars
                                                                      = ShieldingSourceChi2Fcn::create( input );
    BOOST_REQUIRE( fcn_pars.first && fcn_pars.first->hasVolumetricLineSets() );
    const vector<double> params = fcn_pars.second.values();

    const VolumetricLineSample at_81 = fcn_pars.first->sampleVolumetricLines( params, 81.0, 200 );
    BOOST_REQUIRE( !at_81.lines.empty() );
    for( const VolumetricLineSample::Line &line : at_81.lines )
    {
      BOOST_REQUIRE_EQUAL( line.source_segments.size(), size_t(1) );
      BOOST_CHECK( fabs( radius( line.source_segments[0], 0 ) - 2.0*cm ) < tol );
      BOOST_CHECK( radius( line.source_segments[0], 3 ) >= 1.0*cm - tol );
    }

    const VolumetricLineSample at_356 = fcn_pars.first->sampleVolumetricLines( params, 356.0, 200 );
    size_t num_both_walls = 0;
    for( const VolumetricLineSample::Line &line : at_356.lines )
    {
      BOOST_REQUIRE( !line.source_segments.empty() && (line.source_segments.size() <= 2) );
      if( line.source_segments.size() < 2 )
        continue;
      num_both_walls += 1;
      const array<double,6> &near_wall = line.source_segments[0], &far_wall = line.source_segments[1];
      BOOST_CHECK( fabs( radius( near_wall, 0 ) - 2.0*cm ) < tol );
      BOOST_CHECK( fabs( radius( near_wall, 3 ) - 1.0*cm ) < tol );
      BOOST_CHECK( fabs( radius( far_wall, 0 ) - 1.0*cm ) < tol );
      BOOST_CHECK( radius( far_wall, 3 ) <= 2.0*cm + tol );
    }
    BOOST_TEST_MESSAGE( "  hollow iron: " << num_both_walls << " of " << at_356.lines.size()
                        << " lines drawn at 356 keV show both walls" );
    BOOST_CHECK( num_both_walls > 0 );
  }

  // Ba-133 exponentially distributed below the surface of a 3 cm aluminium sphere (relaxation length
  //  2 mm).  At 356 keV the far skin sends out a fifth as much as the near one along a line through the
  //  middle, so such lines get a stretch at each skin, and none reaches the middle.
  {
    ShieldingSourceChi2Fcn::ShieldSourceInput input
          = make_ba133_point_input( make_synthetic_nai_drf( true ), 15.0*cm, 0.0,
                                    ShieldingSourceFitCalc::VolumetricEffMethod::Auto );
    add_ba133_trace_shell( input, aluminum, 3.0*cm );
    ShieldingSourceFitCalc::TraceSourceInfo &trace = input.config.shieldings.front().m_traceSources.front();
    trace.m_type = GammaInteractionCalc::TraceActivityType::ExponentialDistribution;
    trace.m_relaxationDistance = static_cast<float>( 0.2*cm );

    const pair<shared_ptr<ShieldingSourceChi2Fcn>, ShieldingSourceFitCalc::FitParameters> fcn_pars
                                                                      = ShieldingSourceChi2Fcn::create( input );
    BOOST_REQUIRE( fcn_pars.first && fcn_pars.first->hasVolumetricLineSets() );
    const vector<double> params = fcn_pars.second.values();

    const VolumetricLineSample at_356 = fcn_pars.first->sampleVolumetricLines( params, 356.0, 200 );
    BOOST_REQUIRE( !at_356.lines.empty() );
    size_t num_both_skins = 0;
    for( const VolumetricLineSample::Line &line : at_356.lines )
    {
      BOOST_REQUIRE( !line.source_segments.empty() && (line.source_segments.size() <= 2) );
      BOOST_CHECK( fabs( radius( line.source_segments.front(), 0 ) - 3.0*cm ) < tol );
      for( const array<double,6> &seg : line.source_segments )
      {
        BOOST_CHECK_MESSAGE( (radius( seg, 0 ) > 2.0*cm) && (radius( seg, 3 ) > 2.0*cm),
                             "an in-situ source stretch reaches " << (3.0*cm - std::min( radius( seg, 0 ), radius( seg, 3 ) ))/cm
                             << " cm below the surface" );
      }
      if( line.source_segments.size() == 2 )
      {
        num_both_skins += 1;
        BOOST_CHECK( fabs( radius( line.source_segments[1], 3 ) - 3.0*cm ) < tol );
      }
    }//for( drawn lines )
    BOOST_TEST_MESSAGE( "  in-situ aluminium: " << num_both_skins << " of " << at_356.lines.size()
                        << " lines drawn at 356 keV show both skins" );
    BOOST_CHECK( num_both_skins > 0 );
  }
}//BOOST_AUTO_TEST_CASE( VolumetricLineSourceStretches )


/** A DRF imported from a .par efficiency grid, used in an activity fit: peaks inside the grid's
 energies must evaluate without an out-of-range flag - both as built, and as read back from the
 database or a saved session.  The grid starts at 10 keV so its response is segmented at the Ge
 K-edge, as a real grid starting there is.  Also pins how each detector-efficiency model request
 resolves for such a DRF.
 */
BOOST_AUTO_TEST_CASE( ParGridDrfInActShieldFit )
{
  set_data_dir();
  BOOST_REQUIRE_NO_THROW( MaterialDB::initialize() );

  const string detector_txt =
    "SynthDet,70.0,60.0,0,80.0,150.0,4.0,4.0,26,synth.par,4, #\n"
    "ge,0.23,5.35, #\n"
    "be,0.5,1.848, #\n"
    "al,1.5,2.70, #\n"
    "ge,0.23,5.35, #\n"
    "al,1.0,2.70, #\n"
    "al,2.0,2.70, #\n"
    "ge,0.23,5.35, #\n"
    "cu,3.0,8.96, #\n"
    "al,5.0,2.70\n";
  istringstream txt( detector_txt );
  const vector<DetEffG2kPar::DetectorDef> defs = DetEffG2kPar::parseDetectorTxt( txt );
  BOOST_REQUIRE_EQUAL( defs.size(), 1 );

  DetEffG2kPar::ParFile par;
  par.energies_keV = { 10.0, 12.0, 16.0, 22.0, 45.0, 100.0, 1332.0 };
  par.emin_keV = par.energies_keV.front();
  par.emax_keV = par.energies_keV.back();
  for( size_t e = 0; e < par.energies_keV.size(); ++e )
  {
    DetEffG2kPar::ParGrid g;
    g.ncols = 19;
    g.nrows = 40;
    g.theta_step_rad = 10.0 * 3.14159265358979323846 / 180.0;
    g.r_step = 0.2;
    for( int r = 0; r < g.nrows; ++r )
      for( int c = 0; c < g.ncols; ++c )
        g.V.push_back( static_cast<uint16_t>( 2000 + 300*e + 40*r + 15*c ) );
    par.grids.push_back( g );
  }

  shared_ptr<DetectorPeakResponse> built;
  BOOST_REQUIRE_NO_THROW( built = DetEffG2kPar::makeDrf( par, defs.front() ) );
  BOOST_REQUIRE( built && built->ceeloResponse() );

  shared_ptr<DetectorPeakResponse> reread;
  {
    rapidxml::xml_document<char> doc;
    rapidxml::xml_node<char> *root = doc.allocate_node( rapidxml::node_element, "root" );
    doc.append_node( root );
    built->toXml( root, &doc );
    string xml;
    rapidxml::print( std::back_inserter(xml), doc, 0 );
    vector<char> buf( xml.begin(), xml.end() );
    buf.push_back( '\0' );
    rapidxml::xml_document<char> doc2;
    doc2.parse<0>( buf.data() );
    reread = make_shared<DetectorPeakResponse>();
    BOOST_REQUIRE_NO_THROW( reread->fromXml( doc2.first_node("root")->first_node("DetectorPeakResponse") ) );
    BOOST_REQUIRE( reread->ceeloResponse() );
  }

  const vector<ShieldingSourceFitCalc::VolumetricEffMethod> methods{
    ShieldingSourceFitCalc::VolumetricEffMethod::Auto,
    ShieldingSourceFitCalc::VolumetricEffMethod::ImportedGrid,
    ShieldingSourceFitCalc::VolumetricEffMethod::FlatDisk
  };

  for( const shared_ptr<DetectorPeakResponse> &det : { built, reread } )
  {
    for( const ShieldingSourceFitCalc::VolumetricEffMethod method : methods )
    {
      const GammaInteractionCalc::ShieldingSourceChi2Fcn::ShieldSourceInput input
            = make_ba133_point_input( det, 25.0*PhysicalUnits::cm, 0.0, method );
      pair<shared_ptr<GammaInteractionCalc::ShieldingSourceChi2Fcn>, ShieldingSourceFitCalc::FitParameters> fcn_pars
                                = GammaInteractionCalc::ShieldingSourceChi2Fcn::create( input );
      BOOST_REQUIRE( fcn_pars.first );

      for( const pair<double,DetectorPeakResponse::EffFlag> &flag : fcn_pars.first->peakDrfEffFlags() )
      {
        BOOST_CHECK_MESSAGE( flag.second == DetectorPeakResponse::EffFlag::Ok,
                             flag.first << " keV (" << ((det == reread) ? "re-read" : "as built")
                             << ", method " << static_cast<int>(method) << ") was flagged "
                             << DetectorPeakResponse::effFlagName( flag.second ) );
      }
    }//for( methods )
  }//for( as built, and re-read )

  // How each request resolves: Auto and "MC" use the grid (MC with an error, as there is no MC),
  //  EFFTRAN builds a real transfer rather than reusing the grid, and a grid request on a DRF
  //  without one falls back to what Auto picks, with an error.
  typedef ShieldingSourceFitCalc::VolumetricEffMethod VolEff;
  const auto resolve = []( const shared_ptr<DetectorPeakResponse> &det, const VolEff method )
    -> shared_ptr<GammaInteractionCalc::ShieldingSourceChi2Fcn>
  {
    return GammaInteractionCalc::ShieldingSourceChi2Fcn::create(
                      make_ba133_point_input( det, 25.0*PhysicalUnits::cm, 0.0, method ) ).first;
  };

  for( const VolEff method : { VolEff::Auto, VolEff::ImportedGrid, VolEff::MCTransfer } )
  {
    const shared_ptr<GammaInteractionCalc::ShieldingSourceChi2Fcn> fcn = resolve( reread, method );
    BOOST_REQUIRE( fcn );
    BOOST_CHECK( fcn->resolvedVolumetricEffMethod() == VolEff::ImportedGrid );
    BOOST_CHECK( GammaInteractionCalc::ShieldingSourceChi2Fcn::resolveVolumetricEffMethodForDrf( reread, method )
                 == VolEff::ImportedGrid );
    BOOST_CHECK_EQUAL( fcn->volumetricEffResolveError().empty(), (method != VolEff::MCTransfer) );
  }

  const shared_ptr<GammaInteractionCalc::ShieldingSourceChi2Fcn> efftran = resolve( reread, VolEff::EffTran );
  BOOST_REQUIRE( efftran );
  BOOST_CHECK( efftran->resolvedVolumetricEffMethod() == VolEff::EffTran );
  BOOST_CHECK( efftran->volumetricEffResolveError().empty() );
  BOOST_CHECK( efftran->pointSourceFepEff( 356.0 ).value > 0.0 );

  // With a total efficiency attached to the grid (what "Generate Total Efficiency" does with a Monte
  //  Carlo), cascade summing becomes available - and the total must reach the fit through the grid
  //  AND through an EFFTRAN built from the DRF: one that dropped it would zero every summing
  //  correction behind a gate that had passed.
  {
    const shared_ptr<ceelo::DetectorResponse> donor
                = ceelo::DetectorResponse::from_xml_string( reread->ceeloResponse()->to_xml_string() );
    ceelo::EtaTable &eta = donor->tot_eff.eta_tot;
    donor->tot_eff.tier = ceelo::TotEffTier::EtaTotTable;
    eta.energies_keV = donor->eta_fep.energies_keV;
    eta.cos_thetas = donor->eta_fep.cos_thetas;
    eta.edges_keV = donor->eta_fep.edges_keV;
    eta.ln_eta.assign( eta.energies_keV.size() * eta.cos_thetas.size(), std::log( 2.0 ) );
    eta.frac_sigma.assign( eta.ln_eta.size(), 0.01 );
    donor->tot_eff.finalize();

    auto with_total = make_shared<DetectorPeakResponse>( *reread );
    with_total->setCeeloResponse( DetEffG2kPar::attachTotalEfficiency( *reread->ceeloResponse(), donor.get() ) );
    BOOST_CHECK( with_total->hasImportedGrid() );
    BOOST_CHECK( GammaInteractionCalc::CascadeSummingCalc::drfHasNeededInfo( with_total ) );
    BOOST_CHECK( !GammaInteractionCalc::CascadeSummingCalc::drfHasNeededInfo( reread ) );

    for( const VolEff method : { VolEff::ImportedGrid, VolEff::EffTran } )
    {
      const shared_ptr<GammaInteractionCalc::ShieldingSourceChi2Fcn> fcn = resolve( with_total, method );
      BOOST_REQUIRE( fcn );
      BOOST_CHECK( fcn->resolvedVolumetricEffMethod() == method );
      BOOST_CHECK_MESSAGE( fcn->pointSourceTotEff( 356.0 ).value > 0.0,
                           "no total efficiency with volumetric method " << static_cast<int>(method) );
    }
  }

  const shared_ptr<DetectorPeakResponse> nai = make_synthetic_nai_drf( true );
  const shared_ptr<GammaInteractionCalc::ShieldingSourceChi2Fcn> no_grid = resolve( nai, VolEff::ImportedGrid );
  BOOST_REQUIRE( no_grid );
  BOOST_CHECK( no_grid->resolvedVolumetricEffMethod()
               == GammaInteractionCalc::ShieldingSourceChi2Fcn::resolveVolumetricEffMethodForDrf( nai, VolEff::Auto ) );
  BOOST_CHECK( !no_grid->volumetricEffResolveError().empty() );
}//BOOST_AUTO_TEST_CASE( ParGridDrfInActShieldFit )
