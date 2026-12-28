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

/* Tests the LLM/MCP tools that build a detector efficiency function from calibration-source
 spectra (LlmDrfTool.h), as a client calls them: through the tool registry, in a headless session.
 */

#include "InterSpec_config.h"

#include <set>
#include <cmath>
#include <deque>
#include <chrono>
#include <memory>
#include <string>
#include <vector>
#include <fstream>
#include <iostream>
#include <iterator>
#include <algorithm>

#ifndef _WIN32
#include <unistd.h>
#include <sys/stat.h>
#endif

#include <Wt/WApplication.h>
#include <Wt/Test/WTestEnvironment.h>

#define BOOST_TEST_MODULE test_LlmDrfTool_suite
#include <boost/test/included/unit_test.hpp>

#include "SpecUtils/DateTime.h"
#include "SpecUtils/StringAlgo.h"
#include "SpecUtils/Filesystem.h"

#include "SandiaDecay/SandiaDecay.h"

// CeeLo (external_libs/CeeLo/src)
#include "io/DetectorResponse.h"

#include "InterSpec/PeakDef.h"
#include "InterSpec/SpecMeas.h"
#include "InterSpec/InterSpec.h"
#include "InterSpec/LlmConfig.h"
#include "InterSpec/PeakModel.h"
#include "InterSpec/LlmDrfTool.h"
#include "InterSpec/MaterialDB.h"
#include "InterSpec/MakeDrfCalc.h"
#include "InterSpec/InterSpecApp.h"
#include "InterSpec/PhysicalUnits.h"
#include "InterSpec/LlmToolRegistry.h"
#include "InterSpec/PeakFitDetPrefs.h"
#include "InterSpec/MakeDrfWorkspace.h"
#include "InterSpec/SpectrumChartImage.h"
#include "InterSpec/DecayDataBaseServer.h"
#include "InterSpec/DetectorPeakResponse.h"

using namespace std;
using json = nlohmann::json;

namespace
{
void set_data_dir()
{
  static bool s_have_set = false;
  if( s_have_set )
    return;
  s_have_set = true;

  const int argc = boost::unit_test::framework::master_test_suite().argc;
  char ** const argv = boost::unit_test::framework::master_test_suite().argv;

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
    for( const char * const d : { "data", "../data", "../../data", "../../../data" } )
    {
      if( SpecUtils::is_file( SpecUtils::append_path(d, "sandia.decay.xml") ) )
      {
        datadir = d;
        break;
      }
    }
  }//if( datadir.empty() )

  BOOST_REQUIRE_MESSAGE( SpecUtils::is_file( SpecUtils::append_path(datadir, "sandia.decay.xml") ),
                         "sandia.decay.xml not in '" << datadir << "'; pass --datadir=" );
  BOOST_REQUIRE_NO_THROW( InterSpec::setStaticDataDirectory( datadir ) );
  BOOST_REQUIRE_NO_THROW( InterSpec::setWritableDataDirectory( datadir ) );
  BOOST_REQUIRE( DecayDataBaseServer::database() );

  // So raster images are made here, where this build can
  SpectrumChartImage::setDefaultRasterRenderer();
}//set_data_dir()


/** A headless InterSpec session, with the tools a client would have. */
class SessionFixture
{
public:
  std::unique_ptr<Wt::Test::WTestEnvironment> m_env;
  InterSpecApp *m_app = nullptr;
  std::unique_ptr<Wt::WApplication::UpdateLock> m_lock;
  InterSpec *m_interspec = nullptr;
  std::shared_ptr<LlmTools::ToolRegistry> m_registry;

  SessionFixture()
  {
    set_data_dir();
    string app_root = SpecUtils::append_path( InterSpec::staticDataDirectory(), ".." );
    app_root = SpecUtils::lexically_normalize_path( app_root );

    m_env.reset( new Wt::Test::WTestEnvironment( "", "", Wt::EntryPointType::Application ) );
    m_env->setAppRoot( app_root );
    m_app = new InterSpecApp( *m_env );
    m_lock.reset( new Wt::WApplication::UpdateLock( m_app ) );
    m_interspec = m_app->viewer();
    BOOST_REQUIRE( m_interspec );

    const std::shared_ptr<const LlmConfig> config = LlmConfig::load();
    BOOST_REQUIRE( config );
    m_registry = std::make_shared<LlmTools::ToolRegistry>( *config );
  }

  ~SessionFixture()
  {
    m_registry.reset();
    m_lock.reset();
    m_env.reset();  //owns the app
    m_app = nullptr;
    m_interspec = nullptr;
  }

  json call( const string &tool, const json &params = json::object() )
  {
    return m_registry->executeTool( tool, params, m_interspec );
  }

  /** The message of the error a call gives - thrown, or (from the later part of an asynchronous
   tool) returned; fails the test if the call succeeds. */
  string error_of( const string &tool, const json &params )
  {
    try
    {
      const json result = call( tool, params );
      if( result.is_object() && result.contains( "error" ) && result["error"].is_string() )
        return result["error"].get<string>();
      BOOST_ERROR( tool << " should have failed, but gave: " << result.dump().substr( 0, 300 ) );
    }catch( std::exception &e )
    {
      return e.what();
    }
    return "";
  }

  void load( const string &path, const string &type )
  {
    BOOST_REQUIRE_MESSAGE( SpecUtils::is_file( path ), "No spectrum file " << path );
    json result;
    BOOST_REQUIRE_NO_THROW( result = call( "load_spectrum_file", { {"path", path}, {"specType", type} } ) );
    BOOST_REQUIRE_MESSAGE( !result.contains( "error" ), result.dump().substr( 0, 300 ) );
  }
};//class SessionFixture


string example_spectrum( const string &name )
{
  const string dir = SpecUtils::append_path( InterSpec::staticDataDirectory(), "../example_spectra" );
  return SpecUtils::lexically_normalize_path( SpecUtils::append_path( dir, name ) );
}


string detective_x_spectrum( const string &name )
{
  return SpecUtils::append_path( InterSpec::staticDataDirectory(),
                                 "reference_spectra/Common_Field_Nuclides/Detective X/" + name );
}


json ba133_source()
{
  return { {"nuclide", "Ba133"}, {"activity", "10.2 uCi"}, {"activity_uncertainty", "3 %"},
           {"coverage_factor", 2}, {"reference_date", "2009-01-01"}, {"distance", "25 cm"},
           {"distance_uncertainty", "2 mm"}, {"note", "test certificate 123"} };
}


/** The origin a geometry result gives for a field; empty if it has no such field. */
string field_origin( const json &result, const string &name )
{
  for( const json &field : result.at( "fields" ) )
  {
    if( field.at( "name" ) == name )
      return field.at( "origin" ).get<string>();
  }
  return "";
}


string field_value( const json &result, const string &name )
{
  for( const json &field : result.at( "fields" ) )
  {
    if( field.at( "name" ) == name )
      return field.at( "value" ).get<string>();
  }
  return "";
}


/** The rows of a {columns, rows} table of a result, as objects. */
vector<json> table_rows( const json &table )
{
  vector<json> answer;
  const json &columns = table.at( "columns" );
  for( const json &row : table.at( "rows" ) )
  {
    BOOST_REQUIRE_EQUAL( row.size(), columns.size() );
    json obj = json::object();
    for( size_t i = 0; i < columns.size(); ++i )
      obj[columns[i].get<string>()] = row[i];
    answer.push_back( obj );
  }
  return answer;
}//table_rows(...)
}//namespace


// The default DRF that load_spectrum_file puts in place is not a change by the user, so it does not mark the file as modified.
BOOST_AUTO_TEST_CASE( default_drf_does_not_modify_file )
{
  SessionFixture session;
  session.load( example_spectrum( "ba133_source_640s_20100317.n42" ), "Foreground" );

  const shared_ptr<const SpecMeas> meas = session.m_interspec->measurment( SpecUtils::SpectrumType::Foreground );
  BOOST_REQUIRE( meas );
  BOOST_REQUIRE_MESSAGE( meas->detector() && meas->detector()->isValid(), "No default DRF was loaded, so there is nothing to test" );
  BOOST_CHECK( !meas->modified() );
  BOOST_CHECK( !meas->modified_since_decode() );
}//BOOST_AUTO_TEST_CASE( default_drf_does_not_modify_file )


BOOST_AUTO_TEST_CASE( tools_are_offered_to_mcp_clients )
{
  SessionFixture session;

  const map<string,const LlmTools::SharedTool *> mcp_tools = session.m_registry->getToolsForMcp();
  const map<string,const LlmTools::SharedTool *> agent_tools = session.m_registry->getToolsForAgent( AgentType::MainAgent );

  BOOST_REQUIRE_EQUAL( LlmTools::DrfTool::toolNames().size(), 12u );
  for( const string &name : LlmTools::DrfTool::toolNames() )
  {
    const LlmTools::SharedTool * const tool = session.m_registry->getTool( name );
    BOOST_REQUIRE_MESSAGE( tool, "Tool " << name << " is not registered - is it in llm_tools_config.xml?" );
    BOOST_CHECK_MESSAGE( !tool->description.empty(), name << " has no description" );
    BOOST_CHECK_MESSAGE( tool->parameters_schema.is_object(), name << " has no parameter schema" );
    BOOST_CHECK_MESSAGE( mcp_tools.count( name ), name << " is not offered over MCP" );
    // Not yet to the in-app assistant
    BOOST_CHECK_MESSAGE( !agent_tools.count( name ), name << " is offered to the in-app assistant" );
  }

  for( const char * const name : { "drf_chart_image", "drf_geometry_image" } )
  {
    BOOST_CHECK( session.m_registry->getTool( name )->returnsImage );
    BOOST_CHECK( session.m_registry->getTool( name )->isAsync() );
  }
  BOOST_CHECK( session.m_registry->getTool( "get_spectrum_image" )->returnsImage );
  BOOST_CHECK( !session.m_registry->getTool( "drf_fit" )->returnsImage );
  BOOST_CHECK( session.m_registry->getTool( "drf_add_foreground" )->isAsync() );
}//BOOST_AUTO_TEST_CASE( tools_are_offered_to_mcp_clients )


BOOST_AUTO_TEST_CASE( workspace_belongs_to_the_session )
{
  InterSpec *first_viewer = nullptr;
  {
    SessionFixture session;
    first_viewer = session.m_interspec;

    BOOST_CHECK( !LlmTools::DrfTool::workspace( session.m_interspec, false ) );
    BOOST_CHECK( !LlmTools::DrfTool::workspace( nullptr, true ) );

    MakeDrfWorkspace * const ws = LlmTools::DrfTool::workspace( session.m_interspec, true );
    BOOST_REQUIRE( ws );
    BOOST_CHECK( LlmTools::DrfTool::workspace( session.m_interspec, false ) == ws );
    BOOST_CHECK( LlmTools::DrfTool::workspace( session.m_interspec, true ) == ws );

    // A tool call uses the same one
    session.call( "drf_set_detector_geometry", { {"detector_diameter", "5 cm"} } );
    BOOST_CHECK( ws->geometry().defined() );
  }

  // It went with its session (the pointer is only looked up, never used)
  BOOST_CHECK( !LlmTools::DrfTool::workspace( first_viewer, false ) );

  // Another session starts with none
  SessionFixture second;
  BOOST_CHECK( !LlmTools::DrfTool::workspace( second.m_interspec, false ) );
  const json list = second.call( "drf_list" );
  BOOST_CHECK( list.at( "entries" ).empty() );
}//BOOST_AUTO_TEST_CASE( workspace_belongs_to_the_session )


BOOST_AUTO_TEST_CASE( detector_geometry )
{
  SessionFixture session;

  // Nothing to go on
  BOOST_CHECK( !session.error_of( "drf_set_detector_geometry", json::object() ).empty() );
  BOOST_CHECK( !session.error_of( "drf_geometry_image", json::object() ).empty() );

  // Just a diameter
  json result = session.call( "drf_set_detector_geometry", { {"detector_diameter", "63.5 mm"} } );
  BOOST_CHECK( result.at( "applied" ).get<bool>() );
  BOOST_CHECK_EQUAL( result.at( "mode" ), "diameter_only" );
  BOOST_CHECK_EQUAL( field_origin( result, "detector_diameter" ), "given" );
  BOOST_CHECK_EQUAL( field_value( result, "detector_diameter" ), "6.35 cm" );
  BOOST_CHECK_EQUAL( field_origin( result, "setback" ), "assumed_default" );
  BOOST_CHECK_EQUAL( field_origin( result, "efficiency_multiple" ), "assumed_default" );
  BOOST_CHECK( result.contains( "check" ) );  //something was assumed, and that is said
  BOOST_CHECK_EQUAL( result.at( "derived" ).at( "face_to_crystal_distance" ), "0 cm" );

  result = session.call( "drf_set_detector_geometry", { {"detector_diameter", "63.5 mm"}, {"setback", "5 mm"},
                                                        {"efficiency_multiple", 2} } );
  BOOST_CHECK_EQUAL( field_origin( result, "setback" ), "given" );
  BOOST_CHECK_EQUAL( field_origin( result, "efficiency_multiple" ), "given" );
  BOOST_CHECK_EQUAL( result.at( "derived" ).at( "face_to_crystal_distance" ), "5 mm" );

  // A name that is not a field's is said to be, not quietly left unused - at any depth
  BOOST_CHECK( session.error_of( "drf_set_detector_geometry", { {"detector_diameter", "63.5 mm"}, {"set_behind", "5 mm"} } )
                 .find( "'set_behind'" ) != string::npos );
  BOOST_CHECK( session.error_of( "drf_set_detector_geometry", { {"seed_from", { {"source", "workspace"}, {"what", 1} }} } )
                 .find( "'what'" ) != string::npos );
  BOOST_CHECK_EQUAL( session.call( "drf_list" ).at( "detector" ).at( "fields" )[1].at( "value" ), "5 mm" );  //nothing changed

  // A diameter with no units, or both ways of describing the detector at once
  BOOST_CHECK( session.error_of( "drf_set_detector_geometry", { {"detector_diameter", "63.5"} } ).find( "units" ) != string::npos );
  BOOST_CHECK( session.error_of( "drf_set_detector_geometry", { {"detector_diameter", "63.5 mm"}, {"efficiency_multiple", "1,5"} } )
                 .find( "'efficiency_multiple' must be a number" ) != string::npos );
  BOOST_CHECK( !session.error_of( "drf_set_detector_geometry", { {"detector_diameter", "6 cm"}, {"shape", "cylinder"} } ).empty() );
  // The diameter-only image
  BOOST_CHECK( session.error_of( "drf_geometry_image", json::object() ).find( "diameter only" ) != string::npos );

  // A full geometry needs its shape and crystal said, not assumed; and what to do instead is said
  //  to a call that gave only a part of one
  BOOST_CHECK( session.error_of( "drf_set_detector_geometry", { {"diameter", "6 cm"}, {"length", "5 cm"},
                                                                {"crystal_material", "HPGe"} } ).find( "shape" ) != string::npos );
  BOOST_CHECK( session.error_of( "drf_set_detector_geometry", { {"dead_layer", { {"front", "1 mm"} }} } ).find( "seed_from" ) != string::npos );
  BOOST_CHECK( session.error_of( "drf_set_detector_geometry", { {"diameter", "6 cm"}, {"length", "5 cm"},
                                                                {"shape", "cylinder"} } ).find( "crystal_material" ) != string::npos );
  const string crystal_error = session.error_of( "drf_set_detector_geometry", { {"diameter", "6 cm"}, {"length", "5 cm"},
                                                 {"shape", "cylinder"}, {"crystal_material", "Unobtainium"} } );
  BOOST_CHECK( crystal_error.find( "HPGe" ) != string::npos );  //the choices are listed

  const json coax = { {"crystal_material", "hpge"}, {"shape", "coaxial"}, {"diameter", "63.5 mm"}, {"length", "64.5 mm"},
                      {"bore", { {"diameter", "14 mm"}, {"depth", "40 mm"} }},
                      {"dead_layer", { {"front", "0.8 mm"} }},
                      {"layers", json::array( { { {"material", "vacuum"}, {"front", "5 mm"}, {"side", "9.25 mm"} },
                                                { {"material", "Al"}, {"front", "1 mm"}, {"side", "1 mm"} } } )} };
  result = session.call( "drf_set_detector_geometry", coax );
  BOOST_REQUIRE_MESSAGE( result.at( "applied" ).get<bool>(), result.dump() );
  BOOST_CHECK_EQUAL( result.at( "mode" ), "full_geometry" );
  BOOST_CHECK_EQUAL( field_value( result, "crystal_material" ), "HPGe" );
  for( const char * const given : { "crystal_material", "shape", "diameter", "length", "bore.diameter", "bore.depth",
                                    "dead_layer.front", "layers[0]", "layers[1]" } )
    BOOST_CHECK_MESSAGE( field_origin( result, given ) == "given", given << " is " << field_origin( result, given ) );
  // What was not said is shown as assumed, not passed off as known
  for( const char * const assumed : { "front_edge_radius", "bore.rounded_tip", "dead_layer.side", "collimator",
                                      "efficiency_multiple" } )
    BOOST_CHECK_MESSAGE( field_origin( result, assumed ) == "assumed_default", assumed << " is " << field_origin( result, assumed ) );
  BOOST_CHECK_EQUAL( field_origin( result, "distance_reference" ), "fixed" );
  BOOST_CHECK( result.contains( "check" ) );

  const json &derived = result.at( "derived" );
  BOOST_CHECK_CLOSE( derived.at( "active_crystal_volume_cm3" ).get<double>(), 196.0, 5.0 );
  BOOST_CHECK_GT( derived.at( "dead_layer_volume_cm3" ).get<double>(), 1.0 );
  BOOST_CHECK_CLOSE( derived.at( "bore_volume_cm3" ).get<double>(), 6.16, 1.0 );
  BOOST_CHECK_EQUAL( derived.at( "face_to_crystal_distance" ), "6 mm" );

  // A description that is not a detector: said, with the input at fault, and nothing is changed
  json bad = coax;
  bad["bore"]["diameter"] = "70 mm";
  result = session.call( "drf_set_detector_geometry", bad );
  BOOST_CHECK( !result.at( "applied" ).get<bool>() );
  BOOST_REQUIRE_EQUAL( result.at( "problems" ).size(), 1u );
  BOOST_CHECK_EQUAL( result.at( "problems" )[0].at( "field" ), "bore.diameter" );
  BOOST_CHECK_EQUAL( result.at( "problems" )[0].at( "code" ), "bore_size" );

  bad = coax;
  bad["layers"][1]["material"] = "Unobtainium";
  result = session.call( "drf_set_detector_geometry", bad );
  BOOST_CHECK( !result.at( "applied" ).get<bool>() );
  BOOST_CHECK_EQUAL( result.at( "problems" )[0].at( "field" ), "layers[1].material" );

  bad = coax;
  bad["dead_layer"]["front"] = "10 cm";
  result = session.call( "drf_set_detector_geometry", bad );
  BOOST_CHECK( !result.at( "applied" ).get<bool>() );
  BOOST_CHECK_EQUAL( result.at( "problems" )[0].at( "code" ), "dead_layer_too_thick" );
  BOOST_CHECK_EQUAL( result.at( "problems" )[0].at( "field" ), "dead_layer.front" );

  json list = session.call( "drf_list" );
  BOOST_CHECK_EQUAL( list.at( "detector" ).at( "mode" ), "full_geometry" );
  MakeDrfWorkspace * const ws = LlmTools::DrfTool::workspace( session.m_interspec, false );
  BOOST_REQUIRE( ws && ws->geometry().descriptor );

  for( const json bad_part : { json{ {"dead_layer", { {"frnt", "1 mm"} }} }, json{ {"bore", { {"diam", "14 mm"} }} },
                               json{ {"layers", json::array( { { {"material", "Al"}, {"thickness", "1 mm"} } } )} },
                               json{ {"collimator", { {"material", "Pb"}, {"thick", "1 cm"} }} } } )
  {
    json call = coax;
    call.update( bad_part );
    BOOST_CHECK_MESSAGE( session.error_of( "drf_set_detector_geometry", call ).find( "is not a field of" ) != string::npos,
                         bad_part.dump() );
  }

  // Part of the description changed, the rest kept - as it was, and from where it was: what was
  //  given is still given, and what was assumed is still assumed
  const auto length_of = []( const json &result, const string &name ) -> double {
    return PhysicalUnits::stringToDistance( field_value( result, name ) );
  };

  result = session.call( "drf_set_detector_geometry", { {"seed_from", { {"source", "workspace"} }},
                                                        {"dead_layer", { {"side", "0.9 mm"} }} } );
  BOOST_REQUIRE_MESSAGE( result.at( "applied" ).get<bool>(), result.dump() );
  BOOST_CHECK_EQUAL( field_origin( result, "dead_layer.side" ), "given" );
  BOOST_CHECK_CLOSE( length_of( result, "dead_layer.side" ), 0.9*PhysicalUnits::mm, 1.0E-6 );
  BOOST_CHECK_EQUAL( field_origin( result, "dead_layer.front" ), "given" );
  BOOST_CHECK_CLOSE( length_of( result, "dead_layer.front" ), 0.8*PhysicalUnits::mm, 1.0E-4 );  //not taken away
  BOOST_CHECK_EQUAL( field_origin( result, "diameter" ), "given" );
  BOOST_CHECK_CLOSE( length_of( result, "diameter" ), 63.5*PhysicalUnits::mm, 1.0E-4 );
  BOOST_CHECK_EQUAL( field_origin( result, "layers[1]" ), "given" );
  BOOST_CHECK_EQUAL( field_origin( result, "bore.diameter" ), "given" );
  BOOST_CHECK_EQUAL( field_origin( result, "front_edge_radius" ), "assumed_default" );
  BOOST_CHECK_EQUAL( field_origin( result, "efficiency_multiple" ), "assumed_default" );
  BOOST_CHECK( !result.contains( "seeded_from" ) );  //none of it is from anywhere else

  // A dead layer on the back is said only when there is one, and is not lost when something else is changed
  BOOST_CHECK( !ws->geometry().descriptor->dead_layer || (ws->geometry().descriptor->dead_layer->back == 0.0) );
  for( const json &dead : { json{ {"back", "0.6 mm"} }, json{ {"side", "0.9 mm"} } } )
  {
    result = session.call( "drf_set_detector_geometry", { {"seed_from", { {"source", "workspace"} }}, {"dead_layer", dead} } );
    BOOST_REQUIRE_MESSAGE( result.at( "applied" ).get<bool>(), result.dump() );
    BOOST_CHECK_EQUAL( field_origin( result, "dead_layer.back" ), "given" );
    BOOST_CHECK_CLOSE( length_of( result, "dead_layer.back" ), 0.6*PhysicalUnits::mm, 1.0E-4 );
    BOOST_REQUIRE( ws->geometry().descriptor && ws->geometry().descriptor->dead_layer );
    BOOST_CHECK_CLOSE( ws->geometry().descriptor->dead_layer->back, 0.06, 1.0E-4 );
  }

  // The same of the bore, and a collimator
  result = session.call( "drf_set_detector_geometry", { {"seed_from", { {"source", "workspace"} }},
                                                        {"bore", { {"rounded_tip", true} }},
                                                        {"collimator", { {"material", "Pb"}, {"thickness", "2 cm"} }} } );
  BOOST_REQUIRE_MESSAGE( result.at( "applied" ).get<bool>(), result.dump() );
  BOOST_CHECK_CLOSE( length_of( result, "bore.diameter" ), 14.0*PhysicalUnits::mm, 1.0E-4 );
  BOOST_CHECK_CLOSE( length_of( result, "bore.depth" ), 40.0*PhysicalUnits::mm, 1.0E-4 );
  BOOST_CHECK_EQUAL( field_value( result, "bore.rounded_tip" ), "true" );
  BOOST_CHECK_EQUAL( field_origin( result, "bore.rounded_tip" ), "given" );
  BOOST_CHECK_CLOSE( length_of( result, "dead_layer.side" ), 0.9*PhysicalUnits::mm, 1.0E-4 );
  BOOST_CHECK_EQUAL( field_value( result, "collimator.material" ), "Pb" );
  BOOST_CHECK_EQUAL( field_origin( result, "collimator.extension" ), "assumed_default" );

  result = session.call( "drf_set_detector_geometry", { {"seed_from", { {"source", "workspace"} }},
                                                        {"collimator", { {"extension", "3 cm"} }} } );
  BOOST_REQUIRE_MESSAGE( result.at( "applied" ).get<bool>(), result.dump() );
  BOOST_CHECK( SpecUtils::starts_with( field_value( result, "collimator.material" ), "Pb" ) );  //as the materials name it
  BOOST_CHECK_EQUAL( field_origin( result, "collimator.material" ), "given" );
  BOOST_CHECK_CLOSE( length_of( result, "collimator.thickness" ), 2.0*PhysicalUnits::cm, 1.0E-4 );
  BOOST_CHECK_CLOSE( length_of( result, "collimator.extension" ), 3.0*PhysicalUnits::cm, 1.0E-4 );
  BOOST_CHECK_EQUAL( field_origin( result, "collimator.extension" ), "given" );
  BOOST_CHECK_EQUAL( field_value( result, "bore.rounded_tip" ), "true" );

  // An empty object says there is none
  result = session.call( "drf_set_detector_geometry", { {"seed_from", { {"source", "workspace"} }},
                                                        {"collimator", json::object()}, {"bore", json::object()},
                                                        {"dead_layer", json::object()} } );
  BOOST_REQUIRE_MESSAGE( result.at( "applied" ).get<bool>(), result.dump() );
  BOOST_CHECK_EQUAL( field_value( result, "collimator" ), "none" );
  BOOST_CHECK_EQUAL( field_origin( result, "collimator" ), "given" );
  BOOST_CHECK( field_value( result, "bore.diameter" ).find( "none" ) != string::npos );
  BOOST_CHECK_EQUAL( field_origin( result, "bore.diameter" ), "given" );
  BOOST_CHECK_EQUAL( field_value( result, "dead_layer.front" ), "none" );
  BOOST_CHECK_EQUAL( field_origin( result, "dead_layer.front" ), "given" );
  BOOST_CHECK( !result.at( "derived" ).contains( "bore_volume_cm3" ) );

  // Another shape: what does not apply to it goes, and its own dimensions are needed
  result = session.call( "drf_set_detector_geometry", { {"seed_from", { {"source", "workspace"} }}, {"shape", "box"} } );
  BOOST_CHECK( !result.at( "applied" ).get<bool>() );

  // A box takes a dead layer too
  result = session.call( "drf_set_detector_geometry", { {"seed_from", { {"source", "workspace"} }}, {"shape", "box"},
                                                        {"width", "20 mm"}, {"height", "20 mm"}, {"length", "10 mm"},
                                                        {"dead_layer", { {"front", "0.5 mm"}, {"side", "1 mm"} }} } );
  BOOST_REQUIRE_MESSAGE( result.at( "applied" ).get<bool>(), result.dump() );
  BOOST_CHECK_CLOSE( length_of( result, "dead_layer.front" ), 0.5*PhysicalUnits::mm, 1.0E-4 );
  BOOST_CHECK_CLOSE( length_of( result, "dead_layer.side" ), 1.0*PhysicalUnits::mm, 1.0E-4 );
  BOOST_REQUIRE( ws->geometry().descriptor && ws->geometry().descriptor->dead_layer );
  BOOST_CHECK_CLOSE( ws->geometry().descriptor->dead_layer->side, 0.1, 1.0E-6 );

  result = session.call( "drf_set_detector_geometry", coax );
  BOOST_REQUIRE( result.at( "applied" ).get<bool>() );

  // A crystal that a geometry can not be put together again with: kept as it is while nothing is
  //  changed, and said to need giving when something is - not replaced by another
  {
    ceelo::GeometryDescriptor odd = *ws->geometry().descriptor;
    BOOST_REQUIRE( (odd.crystal_material_index >= 0) && (odd.crystal_material_index < static_cast<int>( odd.materials.size() )) );
    odd.materials[static_cast<size_t>( odd.crystal_material_index )].name = "Kryptonite";
    MakeDrfWorkspace::Geometry odd_geom = ws->geometry();
    odd_geom.descriptor = make_shared<const ceelo::GeometryDescriptor>( odd );
    ws->setGeometry( odd_geom );

    result = session.call( "drf_set_detector_geometry", { {"seed_from", { {"source", "workspace"} }} } );
    BOOST_REQUIRE_MESSAGE( result.at( "applied" ).get<bool>(), result.dump() );
    BOOST_CHECK_EQUAL( field_value( result, "crystal_material" ), "Kryptonite" );

    result = session.call( "drf_set_detector_geometry", { {"seed_from", { {"source", "workspace"} }},
                                                          {"dead_layer", { {"front", "1 mm"} }} } );
    BOOST_CHECK( !result.at( "applied" ).get<bool>() );
    BOOST_REQUIRE_EQUAL( result.at( "problems" ).size(), 1u );
    BOOST_CHECK_EQUAL( result.at( "problems" )[0].at( "code" ), "crystal_material_not_supported" );
    BOOST_CHECK_EQUAL( result.at( "problems" )[0].at( "field" ), "crystal_material" );
    BOOST_CHECK( result.at( "problems" )[0].at( "message" ).get<string>().find( "Kryptonite" ) != string::npos );

    result = session.call( "drf_set_detector_geometry", { {"seed_from", { {"source", "workspace"} }},
                                                          {"dead_layer", { {"front", "1 mm"} }}, {"crystal_material", "HPGe"} } );
    BOOST_REQUIRE_MESSAGE( result.at( "applied" ).get<bool>(), result.dump() );
    BOOST_CHECK_EQUAL( field_value( result, "crystal_material" ), "HPGe" );
  }

  // An image of it
  json image = session.call( "drf_geometry_image", { {"format", "svg"} } );
  BOOST_REQUIRE_MESSAGE( image.contains( "_image" ), image.dump().substr( 0, 300 ) );
  BOOST_CHECK_EQUAL( image["_image"].at( "mimeType" ), "image/svg+xml" );
  BOOST_CHECK_GT( image["_image"].at( "base64Data" ).get<string>().size(), 1000u );
  if( SpectrumChartImage::canRenderRaster() )
  {
    image = session.call( "drf_geometry_image", { {"max_size", 500} } );
    BOOST_REQUIRE_MESSAGE( image.contains( "_image" ), image.dump().substr( 0, 300 ) );
    BOOST_CHECK_EQUAL( image["_image"].at( "mimeType" ), "image/png" );
    BOOST_CHECK_EQUAL( image["_image"].at( "widthPx" ), 500 );
  }
  BOOST_CHECK( !session.error_of( "drf_geometry_image", { {"format", "gif"} } ).empty() );
  BOOST_CHECK( session.error_of( "drf_geometry_image", { {"max_size", 50} } ).find( "200" ) != string::npos );
  BOOST_CHECK( session.error_of( "drf_geometry_image", { {"size", 500} } ).find( "'size'" ) != string::npos );

  // From a detector file that gives a geometry
  const string dat = SpecUtils::append_path( InterSpec::staticDataDirectory(), "GenericGadrasDetectors/HPGe 20%/Detector.dat" );
  result = session.call( "drf_set_detector_geometry", { {"seed_from", { {"source", "file"}, {"path", dat} }} } );
  BOOST_REQUIRE_MESSAGE( result.at( "applied" ).get<bool>(), result.dump() );
  BOOST_CHECK_EQUAL( result.at( "mode" ), "full_geometry" );
  BOOST_CHECK_EQUAL( field_origin( result, "diameter" ), "seeded" );
  BOOST_CHECK_EQUAL( field_origin( result, "crystal_material" ), "seeded" );
  BOOST_CHECK( result.at( "seeded_from" ).get<string>().find( "Detector.dat" ) != string::npos );
  // The file says nothing of how many detector elements there are
  BOOST_CHECK_EQUAL( field_origin( result, "efficiency_multiple" ), "assumed_default" );

  // ...and with part of it replaced
  result = session.call( "drf_set_detector_geometry", { {"seed_from", { {"source", "file"}, {"path", dat} }},
                                                        {"dead_layer", { {"front", "1.1 mm"} }} } );
  BOOST_REQUIRE_MESSAGE( result.at( "applied" ).get<bool>(), result.dump() );
  BOOST_CHECK_EQUAL( field_origin( result, "diameter" ), "seeded" );
  BOOST_CHECK_EQUAL( field_origin( result, "dead_layer.front" ), "given" );
  BOOST_CHECK_CLOSE( length_of( result, "dead_layer.front" ), 1.1*PhysicalUnits::mm, 1.0E-6 );

  // ...or one that does not
  const string no_geom = SpecUtils::append_path( InterSpec::staticDataDirectory(), "GenericGadrasDetectors/HPGe 40%/Detector.dat" );
  BOOST_CHECK( !session.error_of( "drf_set_detector_geometry", { {"seed_from", { {"source", "file"}, {"path", no_geom} }} } ).empty() );
  BOOST_CHECK( !session.error_of( "drf_set_detector_geometry", { {"seed_from", { {"source", "nowhere"} }} } ).empty() );

  // Back to just a diameter: the geometry is dropped
  result = session.call( "drf_set_detector_geometry", { {"detector_diameter", "5 cm"} } );
  BOOST_CHECK_EQUAL( result.at( "mode" ), "diameter_only" );
  BOOST_CHECK( !ws->geometry().descriptor );
}//BOOST_AUTO_TEST_CASE( detector_geometry )


BOOST_AUTO_TEST_CASE( add_update_fit_remove )
{
  SessionFixture session;

  // Nothing there yet
  BOOST_CHECK( !session.error_of( "drf_fit", json::object() ).empty() );
  BOOST_CHECK( !session.error_of( "drf_chart_image", json::object() ).empty() );
  BOOST_CHECK( !session.error_of( "drf_remove", { {"all", true} } ).empty() );
  BOOST_CHECK( session.error_of( "drf_add_foreground", { {"sources", json::array( { ba133_source() } )} } ).find( "foreground" ) != string::npos );

  session.load( example_spectrum( "ba133_source_640s_20100317.n42" ), "Foreground" );
  session.load( example_spectrum( "background_20100317.n42" ), "Background" );

  // What a source needs said
  BOOST_CHECK( !session.error_of( "drf_add_foreground", json::object() ).empty() );
  BOOST_CHECK( !session.error_of( "drf_add_foreground", { {"sources", json::array()} } ).empty() );
  {
    json src = ba133_source();
    src.erase( "coverage_factor" );
    BOOST_CHECK( session.error_of( "drf_add_foreground", { {"sources", json::array( { src } )} } ).find( "coverage_factor" ) != string::npos );

    src = ba133_source();
    src["reference_date"] = "3/17/2009";  //which is the month?
    BOOST_CHECK( session.error_of( "drf_add_foreground", { {"sources", json::array( { src } )} } ).find( "ISO" ) != string::npos );

    // A time of day that does not exist is not taken to be midnight
    for( const char * const time : { "24:00:00", "25:20:30", "24:30", "10:60:00", "10:75", "10:20:60" } )
    {
      src["reference_date"] = string("2009-01-01T") + time;
      BOOST_CHECK_MESSAGE( session.error_of( "drf_add_foreground", { {"sources", json::array( { src } )} } ).find( "ISO" ) != string::npos,
                           "No error for the time " << time );
    }

    // When the activity is of has to be said: a date, or that it is as of the measurement
    src = ba133_source();
    src.erase( "reference_date" );
    BOOST_CHECK( session.error_of( "drf_add_foreground", { {"sources", json::array( { src } )} } ).find( "reference_date" ) != string::npos );
    src["reference_date"] = "";
    BOOST_CHECK( session.error_of( "drf_add_foreground", { {"sources", json::array( { src } )} } ).find( "reference_date" ) != string::npos );

    // A misspelled name is not a field
    src = ba133_source();
    src.erase( "activity_uncertainty" );
    src.erase( "coverage_factor" );
    src["activty_uncertainty"] = "3 %";
    BOOST_CHECK( session.error_of( "drf_add_foreground", { {"sources", json::array( { src } )} } ).find( "'activty_uncertainty'" ) != string::npos );
    src = ba133_source();
    src["shielding"] = { {"material", "Al"}, {"thick", "1 mm"} };
    BOOST_CHECK( session.error_of( "drf_add_foreground", { {"sources", json::array( { src } )} } ).find( "'thick'" ) != string::npos );
    BOOST_CHECK( session.error_of( "drf_add_foreground", { {"sources", json::array( { ba133_source() } )}, {"backgroud", "none"} } )
                   .find( "'backgroud'" ) != string::npos );

    // A coverage factor of nothing
    src = ba133_source();
    src.erase( "activity_uncertainty" );
    BOOST_CHECK( session.error_of( "drf_add_foreground", { {"sources", json::array( { src } )} } ).find( "coverage_factor" ) != string::npos );

    // The file says when it was taken; another date is not taken in its place
    BOOST_CHECK( session.error_of( "drf_add_foreground", { {"sources", json::array( { ba133_source() } )},
                                                           {"measurement_date", "2010-03-18"} } ).find( "start time" ) != string::npos );

    src = ba133_source();
    src["nuclide"] = "Xx999";
    BOOST_CHECK( session.error_of( "drf_add_foreground", { {"sources", json::array( { src } )} } ).find( "Xx999" ) != string::npos );

    src = ba133_source();
    src.erase( "distance" );
    BOOST_CHECK( session.error_of( "drf_add_foreground", { {"sources", json::array( { src } )} } ).find( "distance" ) != string::npos );

    src = ba133_source();
    src["activity"] = "10.2";
    BOOST_CHECK( session.error_of( "drf_add_foreground", { {"sources", json::array( { src } )} } ).find( "units" ) != string::npos );

    src = ba133_source();
    BOOST_CHECK( !session.error_of( "drf_add_foreground", { {"sources", json::array( { src, src } )} } ).empty() );
  }
  BOOST_CHECK( !LlmTools::DrfTool::workspace( session.m_interspec, false )
               || LlmTools::DrfTool::workspace( session.m_interspec, false )->entries().empty() );

  // Added: its peaks are fit here, as it had none
  json added = session.call( "drf_add_foreground", { {"sources", json::array( { ba133_source() } )} } );
  BOOST_REQUIRE_MESSAGE( !added.contains( "error" ), added.dump().substr( 0, 400 ) );
  const int ba_entry = added.at( "entry" ).get<int>();
  BOOST_CHECK( !added.at( "replaced_existing_entry" ).get<bool>() );
  BOOST_CHECK_EQUAL( added.at( "file" ), "ba133_source_640s_20100317.n42" );
  BOOST_CHECK_EQUAL( added.at( "peaks_fit_now_for" ), json::array( { "Ba133" } ) );
  BOOST_CHECK( added.at( "existing_peaks_used_for" ).empty() );
  BOOST_CHECK_GT( added.at( "live_time_s" ).get<double>(), 100.0 );
  const string start_time = added.at( "start_time" ).get<string>();
  BOOST_CHECK_MESSAGE( SpecUtils::starts_with( start_time, "2010-" ), "start_time is " << start_time );

  // The source is echoed as it was given, and decayed to the measurement: the whole days from the
  //  first of January 2009 to the day of the spectrum
  const SpecUtils::time_point_t start = SpecUtils::time_from_string( start_time );
  BOOST_REQUIRE( !SpecUtils::is_special( start ) );
  const double num_days = static_cast<double>( (std::chrono::floor<std::chrono::days>( start )
                             - std::chrono::floor<std::chrono::days>( SpecUtils::time_from_string( "2009-01-01T00:00:00" ) )).count() );
  BOOST_CHECK_GT( num_days, 365.0 );
  BOOST_REQUIRE_EQUAL( added.at( "sources" ).size(), 1u );
  const json &src = added.at( "sources" )[0];
  BOOST_CHECK_EQUAL( src.at( "given" ).at( "reference_date" ), "2009-01-01" );
  BOOST_CHECK_EQUAL( src.at( "given" ).at( "coverage_factor" ), 2.0 );
  BOOST_CHECK_EQUAL( src.at( "given" ).at( "activity_uncertainty" ), "3 %" );
  BOOST_CHECK( src.at( "usable" ).get<bool>() );
  BOOST_CHECK_EQUAL( src.at( "at_measurement" ).at( "decay_counted_in" ), "whole days (no time of day was given)" );
  BOOST_CHECK_EQUAL( src.at( "given" ).at( "distance" ), "25 cm" );
  BOOST_CHECK_EQUAL( src.at( "given" ).at( "note" ), "test certificate 123" );
  BOOST_CHECK_EQUAL( src.at( "at_measurement" ).at( "decayed_for_days" ).get<double>(), num_days );
  const SandiaDecay::Nuclide * const ba133 = DecayDataBaseServer::database()->nuclide( "Ba133" );
  BOOST_REQUIRE( ba133 );
  const double given_bq = 10.2E-6 * 3.7E10;
  const double expected_bq = given_bq * std::exp( -std::log(2.0) * num_days*86400.0 / ba133->halfLife );
  BOOST_CHECK_CLOSE( src.at( "at_measurement" ).at( "activity_bq" ).get<double>(), expected_bq, 0.01 );
  BOOST_CHECK_CLOSE( src.at( "at_measurement" ).at( "activity_uncertainty_1sigma_percent" ).get<double>(), 1.5, 1.0E-6 );

  // Its peaks each gave an efficiency
  vector<json> peaks = table_rows( added.at( "peaks" ) );
  BOOST_REQUIRE_GE( peaks.size(), 5u );
  size_t num_used = 0;
  double eff_356 = 0.0;
  for( const json &peak : peaks )
  {
    BOOST_CHECK_EQUAL( peak.at( "nuclide" ), "Ba133" );
    if( peak.at( "status" ) != "used" )
      continue;
    ++num_used;
    BOOST_CHECK_GT( peak.at( "absolute_efficiency" ).get<double>(), 0.0 );
    BOOST_CHECK_LT( peak.at( "absolute_efficiency" ).get<double>(), 0.1 );
    if( fabs( peak.at( "energy_keV" ).get<double>() - 356.01 ) < 0.2 )
      eff_356 = peak.at( "absolute_efficiency" ).get<double>();
  }
  BOOST_CHECK_GE( num_used, 5u );
  BOOST_CHECK_EQUAL( added.at( "efficiency_points" ).get<size_t>(), num_used );
  BOOST_REQUIRE_GT( eff_356, 0.0 );

  // The background was fit at each source peak's energy; there is no Ba133 in it to subtract
  BOOST_REQUIRE( added.at( "background" ).is_object() );
  BOOST_CHECK_EQUAL( added.at( "background" ).at( "file" ), "background_20100317.n42" );
  const vector<json> background_peaks = table_rows( added.at( "background" ).at( "peaks_fit_at_source_energies" ) );
  BOOST_CHECK_EQUAL( background_peaks.size(), peaks.size() );
  for( const json &peak : background_peaks )
  {
    BOOST_CHECK_MESSAGE( peak.at( "error" ).get<string>().empty(), peak.dump() );
    if( peak.at( "energy_keV" ).get<double>() > 250.0 )  //clear of the x-ray region
      BOOST_CHECK_MESSAGE( !peak.at( "subtracted" ).get<bool>(), "A background peak was subtracted: " << peak.dump() );
  }

  // The detector has not been described; that is pointed out, and a fit refused
  BOOST_REQUIRE( added.contains( "warnings" ) );
  BOOST_CHECK( added.at( "warnings" ).dump().find( "drf_set_detector_geometry" ) != string::npos );
  BOOST_CHECK( session.error_of( "drf_fit", json::object() ).find( "described" ) != string::npos );
  session.call( "drf_set_detector_geometry", { {"detector_diameter", "5 cm"} } );

  // Added again: the entry is replaced, and the peaks that are there are used
  added = session.call( "drf_add_foreground", { {"sources", json::array( { ba133_source() } )} } );
  BOOST_CHECK( added.at( "replaced_existing_entry" ).get<bool>() );
  BOOST_CHECK_EQUAL( added.at( "entry" ).get<int>(), ba_entry );
  BOOST_CHECK( added.at( "peaks_fit_now_for" ).empty() );
  BOOST_CHECK_EQUAL( added.at( "existing_peaks_used_for" ), json::array( { "Ba133" } ) );
  BOOST_CHECK_EQUAL( added.at( "workspace_entries" ), 1 );
  BOOST_CHECK_EQUAL( table_rows( added.at( "peaks" ) ).size(), peaks.size() );

  // ...unless it is said not to use the background
  added = session.call( "drf_add_foreground", { {"sources", json::array( { ba133_source() } )}, {"background", "none"} } );
  BOOST_CHECK_EQUAL( added.at( "background" ), "none" );
  BOOST_CHECK( LlmTools::DrfTool::workspace( session.m_interspec, false )->backgrounds().empty() );

  // Another spectrum: the first entry stays, though it is no longer what is displayed
  session.load( detective_x_spectrum( "Cs137_Unshielded.txt" ), "Foreground" );
  added = session.call( "drf_add_foreground", { {"sources", json::array( { { {"nuclide", "Cs137"}, {"activity", "1 uCi"},
                                                           {"reference_date", "measurement"}, {"distance", "1 m"} } } )},
                                                {"background", "none"} } );
  BOOST_REQUIRE_MESSAGE( !added.contains( "error" ), added.dump().substr( 0, 400 ) );
  const int cs_entry = added.at( "entry" ).get<int>();
  BOOST_CHECK_NE( cs_entry, ba_entry );
  BOOST_CHECK_EQUAL( added.at( "workspace_entries" ), 2 );
  BOOST_CHECK_EQUAL( added.at( "sources" )[0].at( "given" ).at( "activity_uncertainty" ), "none given" );
  BOOST_CHECK( SpecUtils::starts_with( added.at( "sources" )[0].at( "given" ).at( "reference_date" ).get<string>(), "measurement" ) );
  BOOST_CHECK( !added.at( "sources" )[0].at( "at_measurement" ).contains( "decayed_for_days" ) );

  json list = session.call( "drf_list" );
  BOOST_REQUIRE_EQUAL( list.at( "entries" ).size(), 2u );
  BOOST_CHECK_EQUAL( list.at( "entries" )[0].at( "entry" ), ba_entry );
  BOOST_CHECK_EQUAL( list.at( "entries" )[0].at( "efficiency_points" ).get<size_t>(), num_used );
  BOOST_CHECK( !list.at( "entries" )[0].contains( "peaks" ) );
  BOOST_CHECK( !list.at( "entries" )[0].contains( "is_displayed_foreground" ) );
  BOOST_CHECK( list.at( "entries" )[1].at( "is_displayed_foreground" ).get<bool>() );
  BOOST_CHECK( list.at( "fit" ).is_string() );
  list = session.call( "drf_list", { {"include_peaks", true} } );
  BOOST_CHECK_EQUAL( list.at( "entries" )[0].at( "peaks" ).at( "rows" ).size(), peaks.size() );

  // The Cs137 with the background too: an entry's background report looks over every entry's points,
  //  and must not take another entry's peak index (the Ba133 has more peaks) as one of its own
  {
    const json cs_source = { {"nuclide", "Cs137"}, {"activity", "1 uCi"}, {"reference_date", "measurement"},
                             {"distance", "1 m"} };
    const json with_back = session.call( "drf_add_foreground", { {"sources", json::array( { cs_source } )} } );
    BOOST_REQUIRE_MESSAGE( !with_back.contains( "error" ), with_back.dump().substr( 0, 400 ) );
    BOOST_CHECK( with_back.at( "background" ).is_object() );
    const json listed = session.call( "drf_list", { {"include_peaks", true} } );
    BOOST_CHECK_MESSAGE( !listed.contains( "error" ), listed.dump().substr( 0, 400 ) );
    session.call( "drf_add_foreground", { {"sources", json::array( { cs_source } )}, {"background", "none"} } );
  }

  // A source corrected: twice the activity, half the efficiency - with no spectrum loaded again
  BOOST_CHECK( !session.error_of( "drf_update_source", { {"entry", ba_entry} } ).empty() );
  BOOST_CHECK( !session.error_of( "drf_update_source", { {"entry", 99}, {"activity", "1 uCi"} } ).empty() );
  BOOST_CHECK( !session.error_of( "drf_update_source", { {"activity", "1 uCi"} } ).empty() );  //which entry?
  BOOST_CHECK( !session.error_of( "drf_update_source", { {"entry", ba_entry}, {"nuclide", "Co60"}, {"activity", "1 uCi"} } ).empty() );
  BOOST_CHECK( session.error_of( "drf_update_source", { {"entry", ba_entry}, {"activity", "20.4 uCi"}, {"activity_uncertainty", "1,5 %"} } )
                 .find( "is not a percentage" ) != string::npos );

  json updated = session.call( "drf_update_source", { {"entry", ba_entry}, {"activity", "20.4 uCi"},
                                                      {"activity_uncertainty", "3 %"}, {"coverage_factor", 2} } );
  double new_eff_356 = 0.0;
  for( const json &peak : table_rows( updated.at( "peaks" ) ) )
  {
    if( fabs( peak.at( "energy_keV" ).get<double>() - 356.01 ) < 0.2 )
      new_eff_356 = peak.at( "absolute_efficiency" ).get<double>();
  }
  BOOST_CHECK_CLOSE( new_eff_356, 0.5*eff_356, 0.05 );
  // What was not given is as it was
  BOOST_CHECK_EQUAL( updated.at( "sources" )[0].at( "given" ).at( "reference_date" ), "2009-01-01" );
  BOOST_CHECK_EQUAL( updated.at( "sources" )[0].at( "given" ).at( "distance" ), "25 cm" );
  BOOST_CHECK_EQUAL( updated.at( "sources" )[0].at( "given" ).at( "note" ), "test certificate 123" );
  BOOST_CHECK_EQUAL( updated.at( "changed" ).size(), 3u );

  // ...the uncertainty and its coverage factor too, when only the activity is corrected
  const auto given_of = []( const json &result ) -> const json & { return result.at( "sources" )[0].at( "given" ); };
  const auto sigma_pct_of = []( const json &result ) -> double {
    return result.at( "sources" )[0].at( "at_measurement" ).at( "activity_uncertainty_1sigma_percent" ).get<double>();
  };
  updated = session.call( "drf_update_source", { {"entry", ba_entry}, {"activity", "15.3 uCi"} } );
  BOOST_CHECK_EQUAL( updated.at( "changed" ), json::array( { "activity" } ) );
  BOOST_CHECK_EQUAL( given_of( updated ).at( "activity_uncertainty" ), "3 %" );
  BOOST_CHECK_EQUAL( given_of( updated ).at( "coverage_factor" ), 2.0 );
  BOOST_CHECK_CLOSE( sigma_pct_of( updated ), 1.5, 1.0E-6 );

  // The coverage factor alone; an uncertainty alone keeps the factor stated before
  updated = session.call( "drf_update_source", { {"entry", ba_entry}, {"coverage_factor", 1} } );
  BOOST_CHECK_CLOSE( sigma_pct_of( updated ), 3.0, 1.0E-6 );
  updated = session.call( "drf_update_source", { {"entry", ba_entry}, {"activity_uncertainty", "0.306 uCi"} } );
  BOOST_CHECK_EQUAL( given_of( updated ).at( "coverage_factor" ), 1.0 );
  BOOST_CHECK_CLOSE( sigma_pct_of( updated ), 2.0, 1.0E-4 );

  // An empty uncertainty takes it away; a new one then needs its coverage factor said
  updated = session.call( "drf_update_source", { {"entry", ba_entry}, {"activity_uncertainty", ""} } );
  BOOST_CHECK_EQUAL( given_of( updated ).at( "activity_uncertainty" ), "none given" );
  BOOST_CHECK( !given_of( updated ).contains( "coverage_factor" ) );
  BOOST_CHECK_EQUAL( sigma_pct_of( updated ), 0.0 );
  BOOST_CHECK( session.error_of( "drf_update_source", { {"entry", ba_entry}, {"activity_uncertainty", "3 %"} } )
                 .find( "coverage_factor" ) != string::npos );
  BOOST_CHECK( session.error_of( "drf_update_source", { {"entry", ba_entry}, {"coverage_factor", 2} } )
                 .find( "activity_uncertainty" ) != string::npos );
  BOOST_CHECK( session.error_of( "drf_update_source", { {"entry", ba_entry}, {"distence", "30 cm"} } )
                 .find( "'distence'" ) != string::npos );

  // A reference with a time of day: the time elapsed, not whole days
  updated = session.call( "drf_update_source", { {"entry", ba_entry}, {"reference_date", "2009-01-01T12:00:00"} } );
  BOOST_CHECK_EQUAL( given_of( updated ).at( "reference_date" ), "2009-01-01T12:00:00" );
  BOOST_CHECK_EQUAL( updated.at( "sources" )[0].at( "at_measurement" ).at( "decay_counted_in" ), "elapsed time" );
  {
    const double elapsed_days = std::chrono::duration<double>( start - SpecUtils::time_from_string( "2009-01-01T12:00:00" ) ).count() / 86400.0;
    BOOST_CHECK_CLOSE( updated.at( "sources" )[0].at( "at_measurement" ).at( "decayed_for_days" ).get<double>(), elapsed_days, 1.0E-4 );
    BOOST_CHECK_NE( elapsed_days, num_days );
  }
  for( const char * const time : { "23:59:59", "00:00:01", "19:05:00" } )
  {
    const string date = string("2009-01-01T") + time;
    updated = session.call( "drf_update_source", { {"entry", ba_entry}, {"reference_date", date + "Z"} } );
    BOOST_CHECK_EQUAL( given_of( updated ).at( "reference_date" ), date );
  }
  updated = session.call( "drf_update_source", { {"entry", ba_entry}, {"reference_date", "2009-01-01"} } );
  BOOST_CHECK_EQUAL( updated.at( "sources" )[0].at( "at_measurement" ).at( "decayed_for_days" ).get<double>(), num_days );

  updated = session.call( "drf_update_source", { {"entry", ba_entry}, {"nuclide", "Ba133"}, {"distance", "30 cm"},
                                                 {"shielding", { {"material", "Al"}, {"thickness", "1 mm"} }} } );
  BOOST_CHECK_EQUAL( updated.at( "sources" )[0].at( "given" ).at( "distance" ), "30 cm" );
  BOOST_CHECK_EQUAL( updated.at( "sources" )[0].at( "given" ).at( "shielding" ).at( "material" ), "Al" );
  updated = session.call( "drf_update_source", { {"entry", ba_entry}, {"shielding", json::object()}, {"distance", "25 cm"},
                                                 {"activity", "10.2 uCi"}, {"activity_uncertainty", "3 %"}, {"coverage_factor", 2} } );
  BOOST_CHECK( !updated.at( "sources" )[0].at( "given" ).contains( "shielding" ) );

  // A source that can not be used says why, and gives no points
  updated = session.call( "drf_update_source", { {"entry", ba_entry}, {"reference_date", "2031-01-01"} } );
  BOOST_CHECK( !updated.at( "sources" )[0].at( "usable" ).get<bool>() );
  BOOST_CHECK( updated.at( "sources" )[0].at( "error" ).get<string>().find( "after" ) != string::npos );
  BOOST_CHECK_EQUAL( updated.at( "efficiency_points" ), 0 );
  session.call( "drf_update_source", { {"entry", ba_entry}, {"reference_date", "2009-01-01"} } );

  // The fit
  json fit = session.call( "drf_fit" );
  const json &eff = fit.at( "efficiency" );
  BOOST_CHECK_GE( eff.at( "coefficients" ).size(), 2u );
  BOOST_CHECK_EQUAL( eff.at( "coefficients" ).size(), eff.at( "uncertainties" ).size() );
  BOOST_CHECK_GT( eff.at( "points_fit" ).get<size_t>(), num_used );
  BOOST_CHECK_EQUAL( eff.at( "points_not_fit" ), 0 );
  BOOST_CHECK_LT( eff.at( "calibrated_energy_range_keV" )[0].get<double>(), 100.0 );
  BOOST_CHECK_GT( eff.at( "calibrated_energy_range_keV" )[1].get<double>(), 600.0 );
  BOOST_CHECK( fit.at( "fwhm" ).is_object() );
  const vector<json> fit_points = table_rows( fit.at( "points" ) );
  BOOST_CHECK_EQUAL( fit_points.size(), eff.at( "points_fit" ).get<size_t>() );
  for( const json &point : fit_points )
  {
    BOOST_CHECK( point.at( "in_fit" ).get<bool>() );
    BOOST_CHECK_EQUAL( point.at( "not_fit_because" ), "" );
    BOOST_CHECK( point.at( "residual_pct" ).is_number() );
    BOOST_REQUIRE( point.at( "measured_over_drf" ).is_number() );
    // The two ways a point is compared with the fit say the same
    BOOST_CHECK_CLOSE( point.at( "measured_over_drf" ).get<double>(), 1.0 + 0.01*point.at( "residual_pct" ).get<double>(), 0.5 );
  }
  BOOST_CHECK_EQUAL( fit.at( "by_source" ).size(), 2u );

  list = session.call( "drf_list" );
  BOOST_REQUIRE( list.at( "fit" ).is_object() );
  BOOST_CHECK_EQUAL( list.at( "fit" ).at( "points_fit" ), eff.at( "points_fit" ) );
  BOOST_CHECK( list.at( "entries" )[0].at( "in_fit" ).get<bool>() );

  // One spectrum left out of the fit, and still compared with it
  fit = session.call( "drf_fit", { {"fit_entries", json::array( { ba_entry } )}, {"efficiency_terms", 3}, {"energy_units", "keV"},
                                   {"fwhm_form", "sqrt_polynomial"}, {"fwhm_terms", 2}, {"air_attenuation", false} } );
  BOOST_CHECK_EQUAL( fit.at( "efficiency" ).at( "coefficients" ).size(), 3u );
  BOOST_CHECK_EQUAL( fit.at( "efficiency" ).at( "points_fit" ).get<size_t>(), num_used );
  BOOST_CHECK_GT( fit.at( "efficiency" ).at( "points_not_fit" ).get<size_t>(), 0u );
  BOOST_CHECK( fit.at( "efficiency" ).at( "equation" ).get<string>().find( "keV" ) != string::npos );
  BOOST_CHECK_EQUAL( fit.at( "fwhm" ).at( "form" ), "sqrt_polynomial" );
  for( const json &point : table_rows( fit.at( "points" ) ) )
  {
    const bool is_ba = (point.at( "entry" ).get<int>() == ba_entry);
    BOOST_CHECK_EQUAL( point.at( "in_fit" ).get<bool>(), is_ba );
    BOOST_CHECK_EQUAL( point.at( "not_fit_because" ), is_ba ? "" : "entry not in fit" );
    BOOST_CHECK( point.at( "residual_pct" ).is_number() );
  }
  for( const json &source : fit.at( "by_source" ) )
    BOOST_CHECK_EQUAL( source.at( "in_fit" ).get<bool>(), source.at( "entry" ).get<int>() == ba_entry );
  list = session.call( "drf_list" );
  BOOST_CHECK( list.at( "entries" )[0].at( "in_fit" ).get<bool>() );
  BOOST_CHECK( !list.at( "entries" )[1].at( "in_fit" ).get<bool>() );

  // A fit that can not be made leaves the one that was
  BOOST_CHECK( !session.error_of( "drf_fit", { {"fit_entries", json::array( { cs_entry } )}, {"efficiency_terms", 6} } ).empty() );
  list = session.call( "drf_list" );
  BOOST_REQUIRE( list.at( "fit" ).is_object() );
  BOOST_CHECK_EQUAL( list.at( "fit" ).at( "points_fit" ), fit.at( "efficiency" ).at( "points_fit" ) );
  BOOST_CHECK( list.at( "entries" )[0].at( "in_fit" ).get<bool>() );

  const json same = session.call( "drf_fit", { {"exclude_entries", json::array( { cs_entry } )}, {"efficiency_terms", 3} } );
  BOOST_CHECK_EQUAL( same.at( "efficiency" ).at( "points_fit" ), fit.at( "efficiency" ).at( "points_fit" ) );

  // Options not given stay as they were - so the Cs137 entry stays left out, until an empty list
  //  says to fit every entry
  fit = session.call( "drf_fit", { {"exclude_points", json::array( { { {"entry", ba_entry}, {"energy_keV", 356.0} } } )} } );
  BOOST_CHECK_EQUAL( fit.at( "efficiency" ).at( "coefficients" ).size(), 3u );
  BOOST_CHECK( fit.at( "efficiency" ).at( "equation" ).get<string>().find( "keV" ) != string::npos );
  for( const json &source : fit.at( "by_source" ) )
    BOOST_CHECK_EQUAL( source.at( "in_fit" ).get<bool>(), source.at( "entry" ).get<int>() == ba_entry );

  fit = session.call( "drf_fit", { {"exclude_entries", json::array()} } );
  size_t num_excluded = 0;
  for( const json &point : table_rows( fit.at( "points" ) ) )
  {
    num_excluded += !point.at( "in_fit" ).get<bool>();
    BOOST_CHECK_EQUAL( point.at( "not_fit_because" ), point.at( "in_fit" ).get<bool>() ? "" : "point excluded" );
  }
  BOOST_CHECK_EQUAL( num_excluded, 1u );
  BOOST_CHECK( !fit.contains( "warnings" ) || (fit.at( "warnings" ).dump().find( "exclude_points" ) == string::npos) );

  // A point to leave out that is no point: said, as nothing was left out for it
  json no_such = session.call( "drf_fit", { {"exclude_points", json::array( { { {"entry", ba_entry}, {"energy_keV", 356.0} },
                                                                              { {"entry", ba_entry}, {"energy_keV", 2000.0} } } )} } );
  BOOST_REQUIRE( no_such.contains( "warnings" ) );
  BOOST_CHECK( no_such.at( "warnings" ).dump().find( "exclude_points" ) != string::npos );
  BOOST_CHECK( no_such.at( "warnings" ).dump().find( "2000" ) != string::npos );
  BOOST_CHECK( session.error_of( "drf_fit", { {"exclude_points", json::array( { { {"entry", ba_entry}, {"energy", 356.0} } } )} } )
                 .find( "'energy'" ) != string::npos );
  BOOST_CHECK( session.error_of( "drf_fit", { {"efficency_terms", 3} } ).find( "'efficency_terms'" ) != string::npos );

  BOOST_CHECK( !session.error_of( "drf_fit", { {"fit_entries", json::array( { ba_entry } )}, {"exclude_entries", json::array( { cs_entry } )} } ).empty() );
  BOOST_CHECK( !session.error_of( "drf_fit", { {"fit_entries", json::array( { 99 } )} } ).empty() );
  BOOST_CHECK( !session.error_of( "drf_fit", { {"efficiency_terms", 12} } ).empty() );
  BOOST_CHECK( !session.error_of( "drf_fit", { {"fwhm_form", "cubic"} } ).empty() );
  BOOST_CHECK( !session.error_of( "drf_fit", { {"energy_units", "eV"} } ).empty() );

  // The image of the fit; made again first if the workspace changed since
  json image = session.call( "drf_chart_image", { {"format", "svg"} } );
  BOOST_REQUIRE_MESSAGE( image.contains( "_image" ), image.dump().substr( 0, 300 ) );
  BOOST_CHECK_EQUAL( image["_image"].at( "mimeType" ), "image/svg+xml" );
  BOOST_CHECK( !image.contains( "fit_recomputed" ) );
  BOOST_CHECK_EQUAL( image.at( "points_not_fit" ), 1 );

  session.call( "drf_update_source", { {"entry", cs_entry}, {"distance", "90 cm"} } );
  BOOST_CHECK( session.call( "drf_list" ).at( "fit" ).is_string() );  //out of date
  image = session.call( "drf_chart_image", { {"format", "svg"}, {"show_fwhm", false} } );
  BOOST_REQUIRE_MESSAGE( image.contains( "_image" ), image.dump().substr( 0, 300 ) );
  BOOST_CHECK( image.contains( "fit_recomputed" ) );
  BOOST_CHECK_EQUAL( image.at( "points_not_fit" ), 1 );  //with the options it had
  if( SpectrumChartImage::canRenderRaster() )
  {
    image = session.call( "drf_chart_image" );
    BOOST_REQUIRE_MESSAGE( image.contains( "_image" ), image.dump().substr( 0, 300 ) );
    BOOST_CHECK_EQUAL( image["_image"].at( "mimeType" ), "image/png" );
    BOOST_CHECK_EQUAL( image["_image"].at( "widthPx" ), 1200 );
  }

  // Saving.  What is asked for has to be somewhere to go, and nothing is replaced unless asked.
  const string out_base = SpecUtils::temp_file_name( "drf_tool_test", SpecUtils::temp_dir() );
  const string n42_path = out_base + ".n42", xml_path = out_base + ".drf.xml", csv_path = out_base + ".csv";
  BOOST_REQUIRE( SpecUtils::is_absolute_path( n42_path ) );

  const json fit_to_save = session.call( "drf_fit", { {"efficiency_terms", 3}, {"energy_units", "keV"},
                             {"exclude_points", json::array( { { {"entry", ba_entry}, {"energy_keV", 356.0} } } )} } );
  BOOST_REQUIRE_MESSAGE( !fit_to_save.contains( "error" ), fit_to_save.dump().substr( 0, 300 ) );

  BOOST_CHECK( session.error_of( "drf_save", { {"n42_path", n42_path} } ).find( "name" ) != string::npos );
  BOOST_CHECK( session.error_of( "drf_save", { {"name", "Test detector"} } ).find( "Nothing to do" ) != string::npos );
  BOOST_CHECK( session.error_of( "drf_save", { {"name", "Test detector"}, {"n42_path", "relative.n42"} } ).find( "absolute" ) != string::npos );
  BOOST_CHECK( session.error_of( "drf_save", { {"name", "Test detector"}, {"n42_path", out_base + "_no_such_dir/a.n42"} } ).find( "does not exist" ) != string::npos );
  BOOST_CHECK( session.error_of( "drf_save", { {"name", "Test detector"}, {"n42_path", xml_path}, {"drf_xml_path", xml_path} } ).find( "same file" ) != string::npos );
  BOOST_CHECK( session.error_of( "drf_save", { {"name", "Test detector"}, {"n42_pth", n42_path} } ).find( "'n42_pth'" ) != string::npos );
  BOOST_CHECK( !SpecUtils::is_file( n42_path ) );

  // One file that can not be written: none is
  BOOST_CHECK( !session.error_of( "drf_save", { {"name", "Test detector"}, {"n42_path", n42_path},
                                                 {"csv_path", out_base + "_no_such_dir/a.csv"} } ).empty() );
  BOOST_CHECK( !SpecUtils::is_file( n42_path ) );
  BOOST_CHECK( session.error_of( "drf_workspace_load", { {"n42_path", "relative.n42"} } ).find( "absolute" ) != string::npos );

  json saved = session.call( "drf_save", { {"name", "Test detector"}, {"description", "made in a test"},
                             {"n42_path", n42_path}, {"drf_xml_path", xml_path}, {"csv_path", csv_path},
                             {"make_active", true} } );
  BOOST_REQUIRE_MESSAGE( !saved.contains( "error" ), saved.dump().substr( 0, 400 ) );
  BOOST_REQUIRE_EQUAL( saved.at( "files" ).size(), 3u );
  for( const json &file : saved.at( "files" ) )
  {
    const string path = file.at( "path" ).get<string>();
    BOOST_CHECK_MESSAGE( SpecUtils::is_file( path ), path << " was not written" );
    BOOST_CHECK_EQUAL( SpecUtils::file_size( path ), file.at( "bytes" ).get<size_t>() );
  }
  BOOST_CHECK( !saved.at( "fit_recomputed" ).get<bool>() );
  BOOST_CHECK( saved.at( "made_active" ).get<bool>() );
  BOOST_CHECK( !saved.at( "added_to_library" ).get<bool>() );
  BOOST_CHECK_EQUAL( saved.at( "fit" ).at( "efficiency_terms" ), 3 );
  {
    const shared_ptr<const SpecMeas> fore = session.m_interspec->measurment( SpecUtils::SpectrumType::Foreground );
    BOOST_REQUIRE( fore && fore->detector() );
    BOOST_CHECK_EQUAL( fore->detector()->name(), "Test detector" );
  }

  // The DRF file is one the DRF tools read
  {
    std::ifstream xml_file( xml_path.c_str() );
    const string xml( (std::istreambuf_iterator<char>( xml_file )), std::istreambuf_iterator<char>() );
    BOOST_CHECK( xml.find( "<DetectorPeakResponse" ) != string::npos );
    BOOST_CHECK( xml.find( "Test detector" ) != string::npos );
  }

  BOOST_CHECK( session.error_of( "drf_save", { {"name", "Test detector"}, {"n42_path", n42_path} } ).find( "already exists" ) != string::npos );
  saved = session.call( "drf_save", { {"name", "Test detector"}, {"n42_path", n42_path}, {"drf_xml_path", xml_path},
                                      {"csv_path", csv_path}, {"overwrite", true} } );
  BOOST_REQUIRE_MESSAGE( !saved.contains( "error" ), saved.dump().substr( 0, 400 ) );
  BOOST_CHECK_EQUAL( saved.at( "files" ).size(), 3u );  // each kind of file InterSpec wrote can be replaced

  // The arguments may come from a prompt-injected LLM: only files with their kind's extension are written,
  //  and only files of that kind InterSpec wrote are replaced - e.g., not a shell profile or key file.
  BOOST_CHECK( session.error_of( "drf_save", { {"name", "Test detector"}, {"csv_path", out_base + "_profile"} } ).find( "ending in .csv" ) != string::npos );
  BOOST_CHECK( session.error_of( "drf_save", { {"name", "Test detector"}, {"drf_xml_path", out_base + ".n42"} } ).find( "ending in .xml" ) != string::npos );
  BOOST_CHECK( session.error_of( "drf_save", { {"name", "Test detector"}, {"csv_path", out_base + ".bat:x.csv"} } ).find( "':'" ) != string::npos );
  BOOST_CHECK( !SpecUtils::is_file( out_base + "_profile" ) );
  {
    const string foreign_path = out_base + "_users_own.csv";
    {
      std::ofstream foreign( foreign_path.c_str(), std::ios::out | std::ios::binary );
      foreign << "a,b,c\r\n1,2,3\r\n";
    }
    const string error = session.error_of( "drf_save", { {"name", "Test detector"}, {"csv_path", foreign_path},
                                                         {"overwrite", true} } );
    BOOST_CHECK_MESSAGE( error.find( "will not be replaced" ) != string::npos, error );
    BOOST_CHECK_EQUAL( SpecUtils::file_size( foreign_path ), 14u );  // untouched
    SpecUtils::remove_file( foreign_path );
  }

#ifndef _WIN32
  {// A symbolic link where a file is saved is replaced, not written through to what it points at
    const string target_path = out_base + "_link_target.csv", link_path = out_base + "_link.csv";
    const string target_text = "# Detector Response Function generated by InterSpec - the link's target\r\n";
    {
      std::ofstream target( target_path.c_str(), std::ios::out | std::ios::binary );
      target << target_text;
    }
    BOOST_REQUIRE( ::symlink( target_path.c_str(), link_path.c_str() ) == 0 );
    const json linked = session.call( "drf_save", { {"name", "Test detector"}, {"csv_path", link_path},
                                                    {"overwrite", true} } );
    BOOST_CHECK_MESSAGE( !linked.contains( "error" ), linked.dump().substr( 0, 400 ) );
    BOOST_CHECK_EQUAL( SpecUtils::file_size( target_path ), target_text.size() );  // untouched
    struct stat link_stat;
    BOOST_CHECK( (::lstat( link_path.c_str(), &link_stat ) == 0) && S_ISREG( link_stat.st_mode ) );
    SpecUtils::remove_file( link_path );
    SpecUtils::remove_file( target_path );
  }
#endif

  // Loading it back: not a file that is not there, or that is not a characterization - which
  //  leave the workspace as it is
  BOOST_CHECK( !session.error_of( "drf_workspace_load", json::object() ).empty() );
  BOOST_CHECK( session.error_of( "drf_workspace_load", { {"n42_path", out_base + "_not_there.n42"} } ).find( "no file" ) != string::npos );
  BOOST_CHECK( session.error_of( "drf_workspace_load", { {"n42_path", example_spectrum( "ba133_source_640s_20100317.n42" )} } )
                 .find( "characterization" ) != string::npos );
  BOOST_CHECK_EQUAL( session.call( "drf_list" ).at( "entries" ).size(), 2u );

  session.call( "drf_remove", { {"all", true} } );
  const json loaded = session.call( "drf_workspace_load", { {"n42_path", n42_path} } );
  BOOST_REQUIRE_MESSAGE( !loaded.contains( "error" ), loaded.dump().substr( 0, 400 ) );
  BOOST_CHECK_MESSAGE( !loaded.contains( "warnings" ), loaded.value( "warnings", json() ).dump() );
  BOOST_REQUIRE_EQUAL( loaded.at( "entries" ).size(), 2u );
  BOOST_CHECK( loaded.at( "sources_from" ).get<string>().find( "source records" ) != string::npos );
  BOOST_CHECK_EQUAL( field_origin( loaded.at( "detector" ), "detector_diameter" ), "seeded" );
  BOOST_REQUIRE( loaded.contains( "compared_with_file" ) );
  BOOST_CHECK_MESSAGE( loaded.at( "compared_with_file" ).at( "reproduces_the_files_curve" ).get<bool>(),
                       loaded.at( "compared_with_file" ).dump() );
  const json &fit_options = loaded.at( "fit_options" );
  BOOST_CHECK_EQUAL( fit_options.at( "efficiency_terms" ), 3 );
  BOOST_CHECK_EQUAL( fit_options.at( "energy_units" ), "keV" );
  BOOST_REQUIRE_EQUAL( fit_options.at( "exclude_points" ).size(), 1u );
  BOOST_CHECK_CLOSE( fit_options.at( "exclude_points" )[0].at( "energy_keV" ).get<double>(), 356.0, 0.1 );

  // The sources are as they were given: the Ba133's certificate values, not just what they come to
  const json &loaded_ba = loaded.at( "entries" )[0].at( "sources" )[0].at( "given" );
  BOOST_CHECK_EQUAL( loaded_ba.at( "nuclide" ), "Ba133" );
  BOOST_CHECK_EQUAL( loaded_ba.at( "reference_date" ), "2009-01-01" );

  // Fit as the file was, the curve is the one that was saved
  const json refit = session.call( "drf_fit", fit_options );
  BOOST_REQUIRE_MESSAGE( !refit.contains( "error" ), refit.dump().substr( 0, 400 ) );
  BOOST_CHECK_EQUAL( refit.at( "efficiency" ).at( "points_fit" ), fit_to_save.at( "efficiency" ).at( "points_fit" ) );
  const json &coefs_then = fit_to_save.at( "efficiency" ).at( "coefficients" );
  const json &coefs_now = refit.at( "efficiency" ).at( "coefficients" );
  BOOST_REQUIRE_EQUAL( coefs_now.size(), coefs_then.size() );
  for( size_t i = 0; i < coefs_then.size(); ++i )
    BOOST_CHECK_CLOSE( coefs_now[i].get<double>(), coefs_then[i].get<double>(), 1.0E-3 );
  // (the terms of this curve, of the energy in keV, cancel: the last bit of its float coefficients is ~1e-5 of it)
  BOOST_CHECK_LT( loaded.at( "compared_with_file" ).at( "max_fractional_difference_from_the_files_curve" ).get<double>(), 1.0E-4 );

  for( const string &path : { n42_path, xml_path, csv_path } )
    SpecUtils::remove_file( path );

  const int loaded_first = loaded.at( "entries" )[0].at( "entry" ).get<int>();
  const int loaded_second = loaded.at( "entries" )[1].at( "entry" ).get<int>();

  // Removing
  BOOST_CHECK( !session.error_of( "drf_remove", json::object() ).empty() );
  BOOST_CHECK( !session.error_of( "drf_remove", { {"entries", json::array( { loaded_second, 99 } )} } ).empty() );
  BOOST_CHECK_EQUAL( session.call( "drf_list" ).at( "entries" ).size(), 2u );  //nothing was removed
  // The fit options kept name entries by id: a removed entry goes from them
  BOOST_CHECK_EQUAL( session.call( "drf_fit", { {"exclude_entries", json::array( { loaded_second } )} } )
                       .at( "fit_options" ).at( "exclude_entries" ), json::array( { loaded_second } ) );
  json removed = session.call( "drf_remove", { {"entries", json::array( { loaded_second } )} } );
  BOOST_CHECK_EQUAL( removed.at( "workspace_entries" ), 1 );
  list = session.call( "drf_list" );
  BOOST_REQUIRE_EQUAL( list.at( "entries" ).size(), 1u );
  BOOST_CHECK_EQUAL( list.at( "entries" )[0].at( "entry" ), loaded_first );
  BOOST_CHECK( !list.at( "fit_options" ).contains( "exclude_entries" ) );
  BOOST_CHECK( !session.call( "drf_fit" ).contains( "error" ) );

  removed = session.call( "drf_remove", { {"all", true} } );
  BOOST_CHECK_EQUAL( removed.at( "removed_entries" ), 1 );
  list = session.call( "drf_list" );
  BOOST_CHECK( list.at( "entries" ).empty() );
  BOOST_CHECK_EQUAL( list.at( "detector" ), "not set" );
}//BOOST_AUTO_TEST_CASE( add_update_fit_remove )


BOOST_AUTO_TEST_CASE( fit_peak_shape )
{
  SessionFixture session;

  // Nothing to fit a shape to
  BOOST_CHECK( !session.error_of( "drf_fit_peak_shape", { {"skew_type", "GaussExp"} } ).empty() );

  session.call( "drf_set_detector_geometry", { {"detector_diameter", "7.62 cm"} } );
  session.load( example_spectrum( "ba133_source_640s_20100317.n42" ), "Foreground" );
  const json added = session.call( "drf_add_foreground", { {"sources", json::array( { ba133_source() } )} } );
  BOOST_REQUIRE_MESSAGE( !added.contains( "error" ), added.dump().substr( 0, 400 ) );
  const int entry = added.at( "entry" ).get<int>();

  json list = session.call( "drf_list" );
  BOOST_CHECK( list.at( "peak_shape" ).is_string() );  //Gaussian, so far

  // What is asked for has to be something
  BOOST_CHECK( session.error_of( "drf_fit_peak_shape", json::object() ).find( "skew_type" ) != string::npos );
  BOOST_CHECK( session.error_of( "drf_fit_peak_shape", { {"skew_type", "Lopsided"} } ).find( "GaussExp" ) != string::npos );
  BOOST_CHECK( !session.error_of( "drf_fit_peak_shape", { {"skew_type", "GaussExp"}, {"fit_to", "some"} } ).empty() );
  BOOST_CHECK( !session.error_of( "drf_fit_peak_shape", { {"skew_type", "GaussExp"}, {"fit_entries", json::array( { 999 } )} } ).empty() );
  BOOST_CHECK( session.error_of( "drf_fit_peak_shape", { {"skew_type", "GaussExp"}, {"skewtype", "x"} } ).find( "'skewtype'" ) != string::npos );
  BOOST_CHECK( !session.error_of( "drf_fit_peak_shape", { {"skew_type", "GaussExp"}, {"apply_to_entries", json::array( { 999 } )} } ).empty() );
  BOOST_CHECK( !session.error_of( "drf_fit_peak_shape", { {"skew_type", "GaussExp"}, {"max_rois", 0} } ).empty() );
  BOOST_CHECK( !session.error_of( "drf_fit_peak_shape", { {"skew_type", "GaussExp"}, {"max_rois", 81} } ).empty() );

  const MakeDrfWorkspace * const ws = LlmTools::DrfTool::workspace( session.m_interspec, false );
  BOOST_REQUIRE( ws && ws->entry( entry ) );
  const size_t num_peaks = ws->entry( entry )->peaks.size();
  BOOST_REQUIRE_GT( num_peaks, 3u );

  const json shape = session.call( "drf_fit_peak_shape", { {"skew_type", "GaussExp"}, {"fit_entries", json::array( { entry } )} } );
  BOOST_REQUIRE_MESSAGE( !shape.contains( "error" ), shape.dump().substr( 0, 400 ) );
  BOOST_CHECK_EQUAL( shape.at( "peak_shape" ).at( "skew_type" ), "GaussExp" );
  BOOST_REQUIRE_EQUAL( shape.at( "peak_shape" ).at( "parameters" ).size(), 1u );
  BOOST_CHECK( shape.at( "peak_shape" ).at( "parameters" )[0].contains( "linear_in_energy" ) );
  BOOST_CHECK_EQUAL( shape.at( "fit_to" ).at( "entries" ), 1 );
  BOOST_CHECK_GT( shape.at( "fit_to" ).at( "peaks" ).get<int>(), 3 );
  BOOST_CHECK_GT( shape.at( "mean_roi_chi2_per_dof" ).at( "as_they_were" ).get<double>(), 0.0 );
  BOOST_CHECK_GT( shape.at( "mean_roi_chi2_per_dof" ).at( "with_this_shape" ).get<double>(), 0.0 );
  BOOST_CHECK_LE( shape.at( "mean_roi_chi2_per_dof" ).at( "with_this_shape" ).get<double>(),
                  1.05*shape.at( "mean_roi_chi2_per_dof" ).at( "as_they_were" ).get<double>() );
  BOOST_REQUIRE_EQUAL( shape.at( "entries" ).size(), 1u );
  BOOST_CHECK_EQUAL( shape.at( "entries" )[0].at( "peaks" ).get<size_t>(), num_peaks );

  // Every peak of the entry has the shape, and keeps what it is a peak of
  BOOST_REQUIRE_EQUAL( ws->entry( entry )->peaks.size(), num_peaks );
  for( const shared_ptr<const PeakDef> &peak : ws->entry( entry )->peaks )
    BOOST_CHECK( peak->skewType() == PeakDef::GaussExp );
  BOOST_REQUIRE( ws->peakShapePrefs() );

  list = session.call( "drf_list" );
  BOOST_CHECK_EQUAL( list.at( "peak_shape" ).at( "skew_type" ), "GaussExp" );
  BOOST_CHECK( list.at( "fit" ).is_string() );  //out of date

  // The displayed foreground shows the refit peaks, and its file fits peaks with the shape: the
  //  entry's peaks have not "changed since", and taking the spectrum again takes the same peaks
  {
    const shared_ptr<const std::deque<shared_ptr<const PeakDef>>> shown = session.m_interspec->peakModel()->peaks();
    BOOST_REQUIRE( shown );
    BOOST_CHECK_EQUAL( shown->size(), num_peaks );
    for( const shared_ptr<const PeakDef> &peak : *shown )
      BOOST_CHECK( peak->skewType() == PeakDef::GaussExp );

    const shared_ptr<const SpecMeas> fore = session.m_interspec->measurment( SpecUtils::SpectrumType::Foreground );
    BOOST_REQUIRE( fore && fore->peakFitDetPrefs() );
    BOOST_CHECK( fore->peakFitDetPrefs()->m_peak_skew_type == PeakDef::GaussExp );
  }
  BOOST_REQUIRE_EQUAL( list.at( "entries" ).size(), 1u );
  BOOST_CHECK( list.at( "entries" )[0].value( "is_displayed_foreground", false ) );
  BOOST_CHECK( !list.at( "entries" )[0].contains( "peaks_changed_since_added" ) );
  BOOST_CHECK( !list.at( "entries" )[0].contains( "own_peak_shape" ) );

  const json again = session.call( "drf_add_foreground", { {"sources", json::array( { ba133_source() } )} } );
  BOOST_REQUIRE_MESSAGE( !again.contains( "error" ), again.dump().substr( 0, 400 ) );
  BOOST_CHECK( again.at( "replaced_existing_entry" ).get<bool>() );
  BOOST_REQUIRE_EQUAL( again.at( "entry" ).get<int>(), entry );
  BOOST_REQUIRE_EQUAL( ws->entry( entry )->peaks.size(), num_peaks );
  for( const shared_ptr<const PeakDef> &peak : ws->entry( entry )->peaks )
    BOOST_CHECK( peak->skewType() == PeakDef::GaussExp );
  BOOST_CHECK( !ws->entry( entry )->ownPeakShape );

  // The DRF records it: peaks fit with it later get the shape
  const json fit = session.call( "drf_fit", { {"efficiency_terms", 3} } );
  BOOST_REQUIRE_MESSAGE( !fit.contains( "error" ), fit.dump().substr( 0, 400 ) );
  const json saved = session.call( "drf_save", { {"name", "Skewed"}, {"make_active", true} } );
  BOOST_REQUIRE_MESSAGE( !saved.contains( "error" ), saved.dump().substr( 0, 400 ) );
  {
    const shared_ptr<const SpecMeas> fore = session.m_interspec->measurment( SpecUtils::SpectrumType::Foreground );
    BOOST_REQUIRE( fore && fore->detector() && fore->detector()->peakFitDetPrefs() );
    BOOST_CHECK( fore->detector()->peakFitDetPrefs()->m_peak_skew_type == PeakDef::GaussExp );
  }

  // A spectrum added afterwards is given the workspace's shape before its peaks are fit
  session.load( example_spectrum( "background_20100317.n42" ), "Foreground" );
  {
    const shared_ptr<SpecMeas> fore = session.m_interspec->measurment( SpecUtils::SpectrumType::Foreground );
    BOOST_REQUIRE( fore );
    fore->setPeakFitDetPrefs( nullptr );
  }
  json k40 = ba133_source();
  k40["nuclide"] = "K40";
  k40["activity"] = "1 uCi";
  const json second = session.call( "drf_add_foreground", { {"sources", json::array( { k40 } )} } );
  BOOST_REQUIRE_MESSAGE( !second.contains( "error" ), second.dump().substr( 0, 400 ) );
  {
    const shared_ptr<const SpecMeas> fore = session.m_interspec->measurment( SpecUtils::SpectrumType::Foreground );
    BOOST_REQUIRE( fore && fore->peakFitDetPrefs() );
    BOOST_CHECK( fore->peakFitDetPrefs()->m_peak_skew_type == PeakDef::GaussExp );
  }
  const int second_entry = second.at( "entry" ).get<int>();
  BOOST_REQUIRE( ws->entry( second_entry ) );
  size_t num_k40 = 0;
  for( const shared_ptr<const PeakDef> &peak : ws->entry( second_entry )->peaks )
  {
    if( peak->parentNuclide() && (peak->parentNuclide()->symbol == "K40") )
    {
      num_k40 += 1;
      BOOST_CHECK_MESSAGE( peak->skewType() == PeakDef::GaussExp, "the K40 peak at " << peak->mean() << " keV has no skew" );
    }
  }
  BOOST_CHECK_GT( num_k40, 0u );

  // A shape for one spectrum alone is its own: the detector's, which the DRF records, is as it was
  const json own = session.call( "drf_fit_peak_shape", { {"skew_type", "ExpGaussExp"}, {"fit_entries", json::array( { entry } )},
                                                         {"apply_to_entries", json::array( { entry } )}, {"max_rois", 6} } );
  BOOST_REQUIRE_MESSAGE( !own.contains( "error" ), own.dump().substr( 0, 400 ) );
  BOOST_CHECK_EQUAL( own.at( "peak_shape" ).at( "skew_type" ), "ExpGaussExp" );
  BOOST_CHECK_LE( own.at( "fit_to" ).at( "rois" ).get<int>(), 6 );
  BOOST_CHECK( own.at( "applied_to" ).get<string>().find( "apply_to_entries" ) != string::npos );
  BOOST_REQUIRE_EQUAL( own.at( "entries" ).size(), 1u );
  for( const shared_ptr<const PeakDef> &peak : ws->entry( entry )->peaks )
    BOOST_CHECK( peak->skewType() == PeakDef::ExpGaussExp );
  list = session.call( "drf_list" );
  BOOST_CHECK_EQUAL( list.at( "peak_shape" ).at( "skew_type" ), "GaussExp" );
  bool own_marked = false;
  for( const json &e : list.at( "entries" ) )
  {
    if( e.at( "entry" ) == entry )
      own_marked = (e.value( "own_peak_shape", string() ) == "ExpGaussExp");
    else
      BOOST_CHECK( !e.contains( "own_peak_shape" ) );
  }
  BOOST_CHECK( own_marked );

  // ...so the DRF still records the detector's
  {
    const json refit = session.call( "drf_fit", { {"efficiency_terms", 3}, {"fit_entries", json::array( { entry } )} } );
    BOOST_REQUIRE_MESSAGE( !refit.contains( "error" ), refit.dump().substr( 0, 400 ) );
    BOOST_REQUIRE( ws->lastFit() && ws->lastFit()->results.peakFitPrefs );
    BOOST_CHECK( ws->lastFit()->results.peakFitPrefs->m_peak_skew_type == PeakDef::GaussExp );
  }

  // NoSkew puts things back
  const json plain = session.call( "drf_fit_peak_shape", { {"skew_type", "NoSkew"} } );
  BOOST_REQUIRE_MESSAGE( !plain.contains( "error" ), plain.dump().substr( 0, 400 ) );
  BOOST_CHECK( plain.at( "peak_shape" ).is_string() );
  for( const shared_ptr<const PeakDef> &peak : ws->entry( entry )->peaks )
    BOOST_CHECK( peak->skewType() == PeakDef::NoSkew );
}//BOOST_AUTO_TEST_CASE( fit_peak_shape )


BOOST_AUTO_TEST_CASE( monte_carlo_response )
{
  SessionFixture session;

  // Nothing to make one for
  BOOST_CHECK( !session.error_of( "drf_generate_mc_response", { {"method", "quick"} } ).empty() );

  // Not for a detector that is only a diameter
  session.call( "drf_set_detector_geometry", { {"detector_diameter", "7.62 cm"} } );
  BOOST_CHECK( session.error_of( "drf_generate_mc_response", { {"method", "quick"} } ).find( "full geometry" ) != string::npos );
  json status = session.call( "drf_generate_mc_response" );
  BOOST_CHECK_EQUAL( status.at( "status" ), "none" );

  const json geometry = { {"crystal_material", "NaI"}, {"shape", "cylinder"}, {"diameter", "7.62 cm"}, {"length", "7.62 cm"},
                          {"layers", json::array( { { {"material", "Al"}, {"front", "0.5 mm"}, {"side", "0.5 mm"} } } )} };
  json result = session.call( "drf_set_detector_geometry", geometry );
  BOOST_REQUIRE_MESSAGE( result.value( "applied", false ), result.dump().substr( 0, 400 ) );

  // Corrected to the measured points, unless said not to be: there have to be some
  BOOST_CHECK( !session.error_of( "drf_generate_mc_response", { {"method", "quick"} } ).empty() );

  session.load( example_spectrum( "ba133_source_640s_20100317.n42" ), "Foreground" );
  const json added = session.call( "drf_add_foreground", { {"sources", json::array( { ba133_source() } )} } );
  BOOST_REQUIRE_MESSAGE( !added.contains( "error" ), added.dump().substr( 0, 400 ) );
  json fit = session.call( "drf_fit", { {"efficiency_terms", 3} } );
  BOOST_REQUIRE_MESSAGE( !fit.contains( "error" ), fit.dump().substr( 0, 400 ) );
  BOOST_CHECK( fit.at( "efficiency" ).at( "drf_response" ).get<string>().find( "instant" ) != string::npos );

  // The summing correction needs a total efficiency, which only a Monte Carlo response has
  BOOST_CHECK( session.error_of( "drf_fit", { {"summing_correction", true}, {"resolving_time_us", 1.0} } )
                 .find( "Monte Carlo" ) != string::npos );
  BOOST_CHECK( !session.call( "drf_list" ).at( "fit_options" ).value( "summing_correction", true ) );
  BOOST_CHECK( !session.error_of( "drf_fit", { {"resolving_time_us", 100.0} } ).empty() );

  // What is, and is not, an option of what
  BOOST_CHECK( !session.error_of( "drf_generate_mc_response", { {"method", "slow"} } ).empty() );
  BOOST_CHECK( !session.error_of( "drf_generate_mc_response", { {"method", "quick"}, {"precision", "sloppy"} } ).empty() );
  BOOST_CHECK( session.error_of( "drf_generate_mc_response", { {"method", "quick"}, {"coverage", "general"} } ).find( "'coverage'" ) != string::npos );
  BOOST_CHECK( session.error_of( "drf_generate_mc_response", { {"method", "full"}, {"off_axis_angles", true} } ).find( "'off_axis_angles'" ) != string::npos );
  BOOST_CHECK( session.error_of( "drf_generate_mc_response", { {"precision", "fast"} } ).find( "method" ) != string::npos );
  BOOST_CHECK( !session.error_of( "drf_generate_mc_response", { {"method", "quick"}, {"cancel", true} } ).empty() );
  BOOST_CHECK( !session.error_of( "drf_generate_mc_response", { {"method", "quick"}, {"wait_seconds", 1000} } ).empty() );
  BOOST_CHECK( session.error_of( "drf_generate_mc_response", { {"method", "quick"}, {"precison", "fast"} } ).find( "'precison'" ) != string::npos );
  BOOST_CHECK_EQUAL( session.call( "drf_generate_mc_response", { {"cancel", true} } ).at( "status" ), "none" );

  // The quickest there is.  With no server threads (here) it is run before the call returns.
  result = session.call( "drf_generate_mc_response", { {"method", "quick"}, {"precision", "fast"}, {"off_axis_angles", false} } );
  BOOST_REQUIRE_MESSAGE( !result.contains( "error" ), result.dump().substr( 0, 400 ) );
  BOOST_REQUIRE_MESSAGE( result.at( "status" ) == "done", result.dump().substr( 0, 400 ) );
  BOOST_CHECK( result.at( "corrected_to_measured" ).get<bool>() );
  BOOST_CHECK_GT( result.at( "nodes" ).get<int>(), 5 );
  BOOST_REQUIRE( result.contains( "measured_over_uncorrected_model" ) );
  for( const json &ratio : result.at( "measured_over_uncorrected_model" ).at( "ratio" ) )
  {
    // The source's activity is not this detector's, so the ratio is only checked to be positive
    BOOST_CHECK_GT( ratio.get<double>(), 0.0 );
  }

  const MakeDrfWorkspace * const ws = LlmTools::DrfTool::workspace( session.m_interspec, false );
  BOOST_REQUIRE( ws && ws->mcResponse() && ws->mcResponse()->response );
  BOOST_CHECK( !ws->mcResponse()->response->grounding.empty() );

  // Asked again, how the last run ended is said again: the call it was given to may not have been heard
  status = session.call( "drf_generate_mc_response" );
  BOOST_CHECK_EQUAL( status.at( "status" ), "done" );
  BOOST_REQUIRE( status.contains( "last_run" ) );
  BOOST_CHECK_EQUAL( status.at( "last_run" ).at( "status" ), "done" );
  BOOST_CHECK( status.at( "last_run" ).contains( "measured_over_uncorrected_model" ) );
  BOOST_CHECK( session.call( "drf_list" ).at( "drf_response" ).get<string>().find( "Monte Carlo" ) != string::npos );
  BOOST_CHECK( !session.call( "drf_list" ).contains( "monte_carlo_run" ) );

  // The DRF is now the Monte Carlo response's: it gives the points fit to back, as it is
  //  corrected to them
  fit = session.call( "drf_fit", { {"efficiency_terms", 3} } );
  BOOST_CHECK( fit.at( "efficiency" ).at( "drf_response" ).get<string>().find( "Monte Carlo" ) != string::npos );
  for( const json &row : fit.at( "by_source" ) )
    BOOST_CHECK_CLOSE( row.at( "weighted_mean_measured_over_drf" ).get<double>(), 1.0, 5.0 );

  // Corrected for summing: each point's factor, the resolving time (entered), and the DRF carries it
  const string summing_n42_path = SpecUtils::temp_file_name( "drf_summing_cal", SpecUtils::temp_dir() ) + ".n42";
  {
    const json summed = session.call( "drf_fit", { {"efficiency_terms", 3}, {"summing_correction", true},
                                                   {"fit_resolving_time", false}, {"resolving_time_us", 1.0} } );
    BOOST_REQUIRE_MESSAGE( !summed.contains( "error" ), summed.dump().substr( 0, 400 ) );
    BOOST_REQUIRE( summed.contains( "summing_correction" ) );
    const json &sc = summed.at( "summing_correction" );
    BOOST_CHECK_CLOSE( sc.at( "resolving_time_us" ).get<double>(), 1.0, 1.0E-6 );
    BOOST_CHECK_EQUAL( sc.at( "resolving_time_from" ).get<string>(), "entered" );
    BOOST_CHECK( summed.at( "fit_options" ).at( "summing_correction" ).get<bool>() );
    BOOST_CHECK( !summed.at( "fit_options" ).at( "fit_resolving_time" ).get<bool>() );

    const json &columns = summed.at( "points" ).at( "columns" );
    const auto col = std::find( begin(columns), end(columns), json("summing_factor") );
    BOOST_REQUIRE( col != end(columns) );
    const size_t factor_index = static_cast<size_t>( col - begin(columns) );
    size_t num_factors = 0;
    for( const json &row : summed.at( "points" ).at( "rows" ) )
    {
      if( !row.at( factor_index ).is_number() )
        continue;
      ++num_factors;
      BOOST_CHECK_GT( row.at( factor_index ).get<double>(), 0.8 );
      BOOST_CHECK_LT( row.at( factor_index ).get<double>(), 1.1 );
    }
    BOOST_CHECK_GT( num_factors, 0u );

    const string xml_path = SpecUtils::temp_file_name( "drf_summing_test", SpecUtils::temp_dir() ) + ".xml";
    const json saved_xml = session.call( "drf_save", { {"name", "summing test"}, {"drf_xml_path", xml_path} } );
    BOOST_REQUIRE_MESSAGE( !saved_xml.contains( "error" ), saved_xml.dump().substr( 0, 400 ) );
    std::ifstream xml_file( xml_path );
    const string xml( (std::istreambuf_iterator<char>( xml_file )), std::istreambuf_iterator<char>() );
    BOOST_CHECK( xml.find( "<PileupResolvingTime" ) != string::npos );
    BOOST_CHECK( xml.find( "sumF=" ) != string::npos );
    SpecUtils::remove_file( xml_path );

    // The characterization file, for the loads at the end
    const json saved_sum = session.call( "drf_save", { {"name", "summing test"}, {"n42_path", summing_n42_path} } );
    BOOST_REQUIRE_MESSAGE( !saved_sum.contains( "error" ), saved_sum.dump().substr( 0, 400 ) );

    // Off again, for what follows
    const json off = session.call( "drf_fit", { {"efficiency_terms", 3}, {"summing_correction", false} } );
    BOOST_CHECK( !off.contains( "summing_correction" ) );
  }

  // Kept with the DRF, and by the file that records the characterization
  const string out_base = SpecUtils::temp_file_name( "drf_mc_test", SpecUtils::temp_dir() );
  const string n42_path = out_base + ".n42";
  json saved = session.call( "drf_save", { {"name", "MC test"}, {"n42_path", n42_path}, {"make_active", true} } );
  BOOST_REQUIRE_MESSAGE( !saved.contains( "error" ), saved.dump().substr( 0, 400 ) );
  BOOST_CHECK( saved.at( "fit" ).at( "drf_response" ).get<string>().find( "Monte Carlo" ) != string::npos );
  {
    const shared_ptr<const SpecMeas> fore = session.m_interspec->measurment( SpecUtils::SpectrumType::Foreground );
    BOOST_REQUIRE( fore && fore->detector() && fore->detector()->ceeloResponse() );
    BOOST_CHECK( fore->detector()->ceeloResponse()->provenance.method == ceelo::ProductionMethod::QuickMcTransfer );
  }

  // Not corrected to the measured points, if asked: it is as the geometry gives it
  result = session.call( "drf_generate_mc_response", { {"method", "quick"}, {"precision", "fast"}, {"off_axis_angles", false},
                                                       {"correct_to_measured", false} } );
  BOOST_REQUIRE_MESSAGE( result.value( "status", string() ) == "done", result.dump().substr( 0, 400 ) );
  BOOST_CHECK( !result.at( "corrected_to_measured" ).get<bool>() );
  BOOST_CHECK( !result.contains( "measured_over_uncorrected_model" ) );
  BOOST_CHECK( ws->mcResponse()->response->grounding.empty() );

  // A response is of the geometry it was made for
  json other = geometry;
  other["length"] = "5 cm";
  result = session.call( "drf_set_detector_geometry", other );
  BOOST_CHECK( result.contains( "monte_carlo_response" ) );
  BOOST_CHECK( !ws->mcResponse() );
  status = session.call( "drf_generate_mc_response" );
  BOOST_CHECK_EQUAL( status.at( "status" ), "none" );
  BOOST_CHECK( !status.contains( "last_run" ) );  //that run was not of this geometry

  // The file saved has the response it was saved with
  session.call( "drf_remove", { {"all", true} } );
  const json loaded = session.call( "drf_workspace_load", { {"n42_path", n42_path} } );
  BOOST_REQUIRE_MESSAGE( !loaded.contains( "error" ), loaded.dump().substr( 0, 400 ) );
  BOOST_CHECK( loaded.at( "drf_response" ).get<string>().find( "Monte Carlo" ) != string::npos );
  const MakeDrfWorkspace * const loaded_ws = LlmTools::DrfTool::workspace( session.m_interspec, false );
  BOOST_REQUIRE( loaded_ws && loaded_ws->mcResponse() );
  BOOST_CHECK_MESSAGE( loaded.at( "compared_with_file" ).at( "reproduces_the_files_curve" ).get<bool>(),
                       loaded.at( "compared_with_file" ).dump() );

  SpecUtils::remove_file( n42_path );

  // A characterization file whose points were corrected for summing loads with the correction on,
  //  and its Monte Carlo response; the same file with only the curve transfer Make Detector Response
  //  attaches without one loads with the correction off - rather than unable to fit
  {
    const json with_mc = session.call( "drf_workspace_load", { {"n42_path", summing_n42_path} } );
    BOOST_REQUIRE_MESSAGE( !with_mc.contains( "error" ), with_mc.dump().substr( 0, 400 ) );
    const MakeDrfWorkspace * const sum_ws = LlmTools::DrfTool::workspace( session.m_interspec, false );
    BOOST_REQUIRE( sum_ws );
    BOOST_CHECK( sum_ws->mcResponse() );
    BOOST_CHECK( sum_ws->fitOptions().summing.enabled );

    SpecMeas file;
    BOOST_REQUIRE( file.load_file( summing_n42_path, SpecUtils::ParserType::Auto ) );
    BOOST_REQUIRE( file.detector() && file.detector()->ceeloResponse() );
    auto drf = make_shared<DetectorPeakResponse>( *file.detector() );
    const ceelo::GeometryDescriptor geom = drf->ceeloResponse()->descriptor;
    drf->setCeeloResponse( nullptr );
    drf->setCeeloResponse( MakeDrfCalc::curveTransferResponse( drf, geom ) );
    file.setDetector( drf );
    const string transfer_path = SpecUtils::temp_file_name( "drf_summing_transfer", SpecUtils::temp_dir() ) + ".n42";
    BOOST_REQUIRE( file.save2012N42File( transfer_path ) );

    const json no_mc = session.call( "drf_workspace_load", { {"n42_path", transfer_path} } );
    BOOST_REQUIRE_MESSAGE( !no_mc.contains( "error" ), no_mc.dump().substr( 0, 400 ) );
    const MakeDrfWorkspace * const transfer_ws = LlmTools::DrfTool::workspace( session.m_interspec, false );
    BOOST_REQUIRE( transfer_ws );
    BOOST_CHECK( !transfer_ws->mcResponse() );
    BOOST_CHECK( !transfer_ws->fitOptions().summing.enabled );
    BOOST_CHECK_MESSAGE( no_mc.value( "warnings", json::array() ).dump().find( "coincidence summing" ) != string::npos,
                         no_mc.dump().substr( 0, 600 ) );
    BOOST_CHECK( no_mc.contains( "compared_with_file" ) );
    const json refit = session.call( "drf_fit", json::object() );
    BOOST_CHECK_MESSAGE( !refit.contains( "error" ), refit.dump().substr( 0, 400 ) );

    SpecUtils::remove_file( transfer_path );
  }
  SpecUtils::remove_file( summing_n42_path );
}//BOOST_AUTO_TEST_CASE( monte_carlo_response )


namespace
{
/** What is wrong with a detector geometry: the error, or the list of problems, of the call; empty if it is applied. */
string geometry_refusal( SessionFixture &session, const json &params )
{
  try
  {
    const json result = session.call( "drf_set_detector_geometry", params );
    return result.value( "applied", false ) ? string() : result.dump();
  }catch( std::exception &e )
  {
    return e.what();
  }
}//geometry_refusal(...)


json coaxial_geometry()
{
  return { {"crystal_material", "HPGe"}, {"shape", "coaxial"}, {"diameter", "63.5 mm"}, {"length", "64.5 mm"}, {"front_edge_radius", "5 mm"},
           {"bore", { {"diameter", "14 mm"}, {"depth", "40 mm"} }}, {"dead_layer", { {"front", "0.8 mm"}, {"side", "0.8 mm"}, {"back", "0.5 mm"} }},
           {"layers", json::array( { { {"material", "vacuum"}, {"front", "5 mm"}, {"side", "9.25 mm"} },
                                     { {"material", "Al"}, {"front", "1 mm"}, {"side", "1 mm"}, {"back", "1 mm"} } } )},
           {"collimator", { {"material", "Pb"}, {"thickness", "2 cm"}, {"extension", "3 cm"} }} };
}//coaxial_geometry()
}//namespace


// A length without a unit is refused, with a message that says that the unit is missing.
BOOST_AUTO_TEST_CASE( lengths_need_unit )
{
  SessionFixture session;

  vector<pair<json,string>> places = { { {{"detector_diameter", "6 cm"}}, "/detector_diameter" }, { {{"detector_diameter", "6 cm"}}, "/setback" } };
  for( const char * const pointer : { "/diameter", "/length", "/front_edge_radius", "/bore/diameter", "/bore/depth", "/dead_layer/front",
                                      "/dead_layer/side", "/dead_layer/back", "/layers/0/front", "/layers/1/side", "/layers/1/back",
                                      "/collimator/thickness", "/collimator/extension" } )
    places.push_back( { coaxial_geometry(), pointer } );
  for( const char * const pointer : { "/width", "/height" } )
    places.push_back( { {{"crystal_material", "NaI"}, {"shape", "box"}, {"width", "5 cm"}, {"height", "10 cm"}, {"length", "40 cm"}}, pointer } );

  for( const pair<json,string> &place : places )
  {
    const string name = place.second.substr( place.second.rfind( '/' ) + 1 );
    BOOST_TEST_CONTEXT( place.second )
    {
      BOOST_CHECK( geometry_refusal( session, place.first ).empty() );
      for( const json &value : { json(1), json("1"), json(" 1.5 "), json(1.5) } )
      {
        json params = place.first;
        params[json::json_pointer( place.second )] = value;
        const string error = geometry_refusal( session, params );
        BOOST_TEST_MESSAGE( place.second << " " << value.dump() << " -> " << error.substr( 0, 400 ) );
        BOOST_CHECK_MESSAGE( SpecUtils::icontains( error, "unit" ) && SpecUtils::contains( error, name.c_str() ), value.dump() << " gives '" << error.substr( 0, 400 ) << "'" );
      }
    }
  }//for( const pair<json,string> &place : places )

  // Sources
  session.load( example_spectrum( "ba133_source_640s_20100317.n42" ), "Foreground" );
  for( const string name : { "distance", "distance_uncertainty", "thickness" } )
  {
    for( const json &value : { json(25), json("25"), json(2.5) } )
    {
      json source = ba133_source();
      if( name == "thickness" )
        source["shielding"] = { {"material", "Al"}, {"thickness", value} };
      else
        source[name] = value;
      const string error = session.error_of( "drf_add_foreground", { {"sources", json::array( {source} )} } );
      BOOST_TEST_MESSAGE( name << " " << value.dump() << " -> " << error );
      BOOST_CHECK_MESSAGE( SpecUtils::icontains( error, "unit" ) && SpecUtils::contains( error, name.c_str() ), name << " " << value.dump() << " gives '" << error << "'" );
      BOOST_CHECK_MESSAGE( SpecUtils::contains( error, ((value.is_string() ? value.get<string>() : value.dump()) + " cm").c_str() ), "'" << error << "' has no example" );
    }
  }
}//BOOST_AUTO_TEST_CASE( lengths_need_unit )


// Zero is the same in all units, also if it is written as 0.0.
BOOST_AUTO_TEST_CASE( zero_lengths )
{
  SessionFixture session;
  for( const json &zero : { json("0 cm"), json("0"), json(0), json(0.0), json("0.0") } )
  {
    BOOST_TEST_CONTEXT( zero.dump() )
    {
      BOOST_CHECK_EQUAL( geometry_refusal( session, { {"detector_diameter", "6 cm"}, {"setback", zero} } ), "" );
      for( const char * const pointer : { "/dead_layer/front", "/layers/0/front", "/front_edge_radius" } )
      {
        json params = coaxial_geometry();
        params[json::json_pointer( pointer )] = zero;
        BOOST_CHECK_EQUAL( geometry_refusal( session, params ), "" );
      }
      json params = coaxial_geometry();
      params["diameter"] = zero;
      BOOST_CHECK( !geometry_refusal( session, params ).empty() );
    }
  }
}//BOOST_AUTO_TEST_CASE( zero_lengths )


// True and false, and the values from a fixed list, may be written in any way that is clear.
BOOST_AUTO_TEST_CASE( boolean_and_listed_value_spellings )
{
  SessionFixture session;

  const auto rounded = [&session]( const json &value ) -> string {
    json params = coaxial_geometry();
    params["bore"]["rounded_tip"] = value;
    const string error = geometry_refusal( session, params );
    BOOST_TEST_MESSAGE( value.dump() << " -> " << (error.empty() ? string("taken") : error) );
    return error.empty() ? field_value( session.call( "drf_list" ).at( "detector" ), "bore.rounded_tip" ) : ("refused: " + error);
  };
  for( const json &value : vector<json>{ true, "True", " yes ", "Y", "on", "enabled", "1", 1, "\"true\"" } )
    BOOST_CHECK_MESSAGE( rounded( value ) == "true", value.dump() );
  for( const json &value : vector<json>{ false, "FalSe", "no ", "n", "OFF", "disabled", "0", 0, "'false'" } )
    BOOST_CHECK_MESSAGE( rounded( value ) == "false", value.dump() );
  for( const json &value : vector<json>{ "maybe", 2, "2", 0.5 } )
  {
    const string answer = rounded( value );
    BOOST_CHECK_MESSAGE( SpecUtils::starts_with( answer, "refused" ) && SpecUtils::contains( answer, "rounded_tip" ), value.dump() << " gives " << answer );
  }

  for( const string shape : { "coaxial", "Coaxial", " COAXIAL ", "coax" } )
  {
    json params = coaxial_geometry();
    params["shape"] = shape;
    BOOST_CHECK_EQUAL( geometry_refusal( session, params ), "" );
  }
  for( const string source : { "workspace", "Workspace", " workspace " } )
    BOOST_CHECK_EQUAL( geometry_refusal( session, { {"seed_from", {{"source", source}}}, {"diameter", "60 mm"} } ), "" );
  // There is no detector response, so these get as far as saying so
  for( const string source : { "current_drf", "Current DRF", "current-drf" } )
  {
    const string error = geometry_refusal( session, { {"seed_from", {{"source", source}}} } );
    BOOST_CHECK_MESSAGE( SpecUtils::contains( error, "loaded" ), source << " gives '" << error << "'" );
  }
  BOOST_CHECK( SpecUtils::contains( geometry_refusal( session, { {"seed_from", {{"source", "current"}}} } ), "must be" ) );

  // A client that is given the progress starts a Monte Carlo run in another way; this gets past the coverage, but does not start one
  const LlmTools::SharedTool * const tool = session.m_registry->getTool( "drf_generate_mc_response" );
  BOOST_REQUIRE( tool && tool->isStreaming() );
  string error;
  try
  {
    tool->asyncStreamingExecutor( { {"method", " Full"}, {"coverage", "Far-Field"}, {"back_coverage", "some"} }, session.m_interspec, nullptr, nullptr,
                                  [&error]( std::variant<json,string> answer ){ error = std::get<string>( answer ); }, []( const json & ){}, nullptr );
  }catch( std::exception &e )
  {
    error = e.what();
  }
  BOOST_CHECK_MESSAGE( SpecUtils::starts_with( error, "back_coverage must be" ), error );
}//BOOST_AUTO_TEST_CASE( boolean_and_listed_value_spellings )
