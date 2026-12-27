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
#include <set>
#include <cctype>
#include <string>
#include <vector>
#include <cstdlib>
#include <fstream>
#include <iostream>

#include <Wt/Utils.h>
#include <Wt/WApplication.h>
#include <Wt/Test/WTestEnvironment.h>

#ifdef _WIN32
#include "winsock2.h"
#include "Windows.h"
#endif

#define BOOST_TEST_MODULE LlmToolRegistry_suite
#include <boost/test/included/unit_test.hpp>

#include "rapidxml/rapidxml.hpp"

#include "SpecUtils/Filesystem.h"
#include "SpecUtils/StringAlgo.h"

#include "SandiaDecay/SandiaDecay.h"

#include "InterSpec/SpecMeas.h"
#include "InterSpec/InterSpec.h"
#include "InterSpec/InterSpecServer.h"
#include "InterSpec/LlmToolGui.h"
#include "InterSpec/InterSpecApp.h"
#include "InterSpec/LlmInterface.h"
#include "InterSpec/LlmToolRegistry.h"
#include "InterSpec/RelActAutoGui.h"
#include "InterSpec/RelActCalcAuto.h"
#include "InterSpec/DecayDataBaseServer.h"
#include "InterSpec/DetectorPeakResponse.h"

#include "external_libs/SpecUtils/3rdparty/nlohmann/json.hpp"

using namespace std;
using namespace boost::unit_test;
using json = nlohmann::json;

// Focused result-JSON helpers have external linkage so their production membership/dedup and
// structured-field policy can be verified without running another expensive spectrum solve.
namespace LlmTools { namespace IsotopicsTool { namespace ResultJsonDetail {
std::vector<const SandiaDecay::Nuclide *> isotopicsResultNuclides(
    const std::vector<RelActCalcAuto::NuclideRelAct> &rel_activities,
    const SandiaDecay::Nuclide *correlation_generated_pu242 );
nlohmann::json massFractionResultToJson(
    const RelActCalcAuto::RelActAutoSolution::MassFractionResult &mass_frac,
    const std::string &nuclide_symbol,
    bool generated_by_correlation );
}}}

// TODO: as of 20251013, need to add tests for: `currie_mda_calc`, `add_analysis_peaks_for_source`, `get_automated_id_results`, and `sources_with_gammas_near_energy` 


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

  const string sandia_deacay_file = SpecUtils::append_path(datadir, "sandia.decay.xml");
  BOOST_REQUIRE_MESSAGE( SpecUtils::is_file( sandia_deacay_file ), "sandia.decay.xml not at '" << sandia_deacay_file << "'" );

  BOOST_REQUIRE_NO_THROW( InterSpec::setStaticDataDirectory( datadir ) );

  // Set the writable data directory for tests - use the same as static data directory for simplicity
  // This is needed for tests that use InterSpec::writableDataDirectory() like list_isotopics_presets
  BOOST_REQUIRE_NO_THROW( InterSpec::setWritableDataDirectory( datadir ) );

  // Make sure we can actually init the decay database
  const SandiaDecay::SandiaDecayDataBase * const db = DecayDataBaseServer::database();
  BOOST_REQUIRE_MESSAGE( db, "Error initing SandiaDecayDataBase" );
  BOOST_REQUIRE_MESSAGE( db->nuclide("U238"), "SandiaDecayDataBase empty?" );
}//void set_data_dir()


// Helper class to manage InterSpec instance for tests
class InterSpecTestFixture
{
public:
  std::unique_ptr<Wt::Test::WTestEnvironment> m_env;
  InterSpecApp *m_app;
  std::unique_ptr<Wt::WApplication::UpdateLock> m_update_lock;
  InterSpec *m_interspec;
  std::shared_ptr<LlmTools::ToolRegistry> m_tool_registry;


  InterSpecTestFixture()
  : m_env( nullptr ),
    m_app( nullptr ),
    m_interspec( nullptr ),
    m_tool_registry( nullptr )
  {
    set_data_dir();

    string wt_app_root = SpecUtils::append_path( InterSpec::staticDataDirectory(), "..");
    wt_app_root = SpecUtils::lexically_normalize_path(wt_app_root);

    // Create a test environment
    const std::string applicationPath = "";
    const std::string configurationFile = ""; //Add a XML config file that makes it so WLogger wont printout anything
    m_env.reset( new Wt::Test::WTestEnvironment( applicationPath, configurationFile, Wt::EntryPointType::Application ) );
    m_env->setAppRoot( wt_app_root );

    // Create the app
    m_app = new InterSpecApp( *m_env );

    m_update_lock.reset( new Wt::WApplication::UpdateLock(m_app) ); //so wApp is avaiable everywhere

    // Get the InterSpec viewer instance
    m_interspec = m_app->viewer();
    BOOST_REQUIRE( m_interspec );

    // Load LLM configuration
    std::shared_ptr<const LlmConfig> llmConfig = LlmConfig::load();
    BOOST_REQUIRE( llmConfig );

    // Create LlmTool for old tests that use llm_gui
    m_interspec->createLlmTool();

    // Also create a direct tool registry for new isotopics tests
    // This allows testing tools even when the LLM API is not enabled
    m_tool_registry = std::make_shared<LlmTools::ToolRegistry>( *llmConfig );
    BOOST_REQUIRE( m_tool_registry );

    // Load a test spectrum file for detector-related tests
    try
    {
      const string datadir = InterSpec::staticDataDirectory();

      {//Begin load foreground
        const string spectrum_file = SpecUtils::append_path( datadir, "reference_spectra/Common_Field_Nuclides/Detective X/Br82_Unshielded.txt" );
        BOOST_REQUIRE( SpecUtils::is_file(spectrum_file) );

        std::shared_ptr<SpecMeas> meas = std::make_shared<SpecMeas>();
        const bool loaded = meas->load_file( spectrum_file, SpecUtils::ParserType::Auto, spectrum_file );

        if( loaded && (meas->num_measurements() > 0) )
        {
          const shared_ptr<const SpecUtils::Measurement> m = meas->measurement_at_index(0);
          BOOST_REQUIRE( !!m );
          m_interspec->setSpectrum( meas, {m->sample_number()}, SpecUtils::SpectrumType::Foreground, {} );
        }
        else
        {
          BOOST_TEST_MESSAGE( "Failed to load test spectrum: " << spectrum_file );
        }
      }//End load foreground


      {//Begin load background
        const string background_file = SpecUtils::append_path( datadir, "reference_spectra/Common_Field_Nuclides/Detective X/background.txt" );
        BOOST_REQUIRE( SpecUtils::is_file(background_file) );

        std::shared_ptr<SpecMeas> meas = std::make_shared<SpecMeas>();
        const bool loaded = meas->load_file( background_file, SpecUtils::ParserType::Auto, background_file );

        if( loaded && (meas->num_measurements() > 0) )
        {
          const shared_ptr<const SpecUtils::Measurement> m = meas->measurement_at_index(0);
          BOOST_REQUIRE( !!m );
          m_interspec->setSpectrum( meas, {m->sample_number()}, SpecUtils::SpectrumType::Background, {} );
        }
        else
        {
          BOOST_TEST_MESSAGE( "Failed to load test background spectrum: " << background_file );
        }
      }//End load background
    }catch( const std::exception &e )
    {
      BOOST_TEST_MESSAGE( "Exception loading test spectrum: " << e.what() );
    }
  }

  ~InterSpecTestFixture()
  {
    m_tool_registry.reset();
    m_update_lock.reset();
    m_env.reset();
    m_interspec = nullptr;
    m_app = nullptr; //deleted when m_env is deleted
  }


  const LlmTools::ToolRegistry &llmToolRegistry()
  {
    BOOST_REQUIRE( m_tool_registry );
    return *m_tool_registry;
  }

};




BOOST_AUTO_TEST_CASE( test_executeListIsotopicsPresets )
{
  InterSpecTestFixture fixture;

  const LlmTools::ToolRegistry &registry = fixture.llmToolRegistry();

  // List presets - no parameters needed
  json result;
  BOOST_REQUIRE_NO_THROW( result = registry.executeTool( "list_isotopics_presets", json::object(), fixture.m_interspec ) );

  // Should return an object with "presets" array
  BOOST_CHECK( result.contains( "presets" ) );
  BOOST_CHECK( result["presets"].is_array() );

  // There should be at least some presets available
  BOOST_CHECK_MESSAGE( result["presets"].size() > 0, "Should have at least some isotopics presets" );

  // Check that presets have expected structure
  bool found_pu_preset = false;
  bool found_u_preset = false;

  for( const auto &preset : result["presets"] )
  {
    // Each preset should have a name
    BOOST_CHECK( preset.contains( "name" ) );
    BOOST_CHECK( preset["name"].is_string() );

    const string preset_name = preset["name"].get<string>();

    if( SpecUtils::icontains( preset_name, "Pu" ) || SpecUtils::icontains( preset_name, "plutonium" ) )
      found_pu_preset = true;
    if( SpecUtils::icontains( preset_name, "U" ) || SpecUtils::icontains( preset_name, "uranium" ) )
      found_u_preset = true;
  }

  BOOST_CHECK_MESSAGE( found_pu_preset || found_u_preset, "Should have at least one Pu or U preset" );

  cout << "Found " << result["presets"].size() << " isotopics presets" << endl;
}


BOOST_AUTO_TEST_CASE( test_correlationGeneratedPu242UsesStructuredLlmRow )
{
  set_data_dir();
  const SandiaDecay::SandiaDecayDataBase * const db = DecayDataBaseServer::database();
  BOOST_REQUIRE( db );
  const SandiaDecay::Nuclide * const pu239 = db->nuclide("Pu239");
  const SandiaDecay::Nuclide * const pu240 = db->nuclide("Pu240");
  const SandiaDecay::Nuclide * const pu242 = db->nuclide("Pu242");
  BOOST_REQUIRE( pu239 && pu240 && pu242 );

  std::vector<RelActCalcAuto::NuclideRelAct> fitted(2);
  fitted[0].source = RelActCalcAuto::SrcVariant(pu239);
  fitted[1].source = RelActCalcAuto::SrcVariant(pu240);
  const auto with_generated
      = LlmTools::IsotopicsTool::ResultJsonDetail::isotopicsResultNuclides(fitted,pu242);
  BOOST_REQUIRE_EQUAL( with_generated.size(),3u );
  BOOST_CHECK_EQUAL( with_generated.back(),pu242 );

  // Defensive deduplication: even a future configuration that directly carries Pu-242 must not
  // emit a second row when a correlation pointer is also supplied.
  fitted.push_back(RelActCalcAuto::NuclideRelAct{});
  fitted.back().source = RelActCalcAuto::SrcVariant(pu242);
  const auto deduplicated
      = LlmTools::IsotopicsTool::ResultJsonDetail::isotopicsResultNuclides(fitted,pu242);
  BOOST_REQUIRE_EQUAL( deduplicated.size(),3u );
  BOOST_CHECK_EQUAL( std::count(deduplicated.begin(),deduplicated.end(),pu242),1 );

  using Solution = RelActCalcAuto::RelActAutoSolution;
  Solution::MassFractionResult structured;
  structured.fraction = 0.0123;
  structured.status = Solution::MassFractionStatus::BoundaryLimited;
  structured.covariance_one_sigma = 2.75;
  structured.covariance_quality = Solution::MassFractionCovarianceQuality::LocallyUnreliable;
  structured.pu242_correlation_extrapolated = true;
  structured.uncorrected_fraction = 0.0;
  structured.diagnostic = "correlation outside validated range; local covariance unreliable";

  Solution::MassFractionProfileResult profile;
  profile.status = Solution::MassFractionProfileStatus::BoundaryLimited;
  profile.reason = Solution::MassFractionProfileReason::AutomaticWeak;
  profile.num_fits = 9;
  profile.message = "bounded profile";
  Solution::MassFractionProfileInterval interval;
  interval.confidence_level = 0.95;
  interval.delta_chi2 = 3.841458820694124;
  interval.lower = 0.001;
  interval.upper = 0.025;
  interval.lower_kind = Solution::MassFractionProfileEndpointKind::PhysicalLimit;
  interval.upper_kind = Solution::MassFractionProfileEndpointKind::LikelihoodCrossing;
  profile.intervals.push_back(interval);
  structured.profile = profile;

  const json row = LlmTools::IsotopicsTool::ResultJsonDetail::massFractionResultToJson(
                                                            structured,"Pu242",true);
  BOOST_CHECK_EQUAL( row.at("nuclide"),"Pu242" );
  BOOST_CHECK( row.at("generated_by_correlation").get<bool>() );
  BOOST_CHECK_CLOSE_FRACTION( row.at("mass_fraction").get<double>(),structured.fraction,1.0e-12 );
  BOOST_CHECK_EQUAL( row.at("mass_fraction_status"),"boundary_limited" );
  BOOST_CHECK_EQUAL( row.at("mass_fraction_covariance_quality"),"locally_unreliable" );
  BOOST_CHECK( !row.contains("mass_fraction_uncert") );
  BOOST_CHECK_CLOSE_FRACTION(
      row.at("mass_fraction_local_gaussian_one_sigma_diagnostic").get<double>(),2.75,1.0e-12 );
  BOOST_CHECK( row.at("pu242_correlation_extrapolated").get<bool>() );
  BOOST_CHECK_EQUAL( row.at("uncorrected_mass_fraction").get<double>(),0.0 );
  BOOST_CHECK_EQUAL( row.at("mass_fraction_profile_reason"),"automatic_weak" );
  BOOST_CHECK_EQUAL( row.at("mass_fraction_profile_status"),"boundary_limited" );
  BOOST_REQUIRE_EQUAL( row.at("mass_fraction_profile_intervals").size(),1u );
  BOOST_CHECK_EQUAL( row.at("mass_fraction_profile_intervals")[0].at("lower_endpoint"),
                     "physical_limit" );
  BOOST_CHECK_EQUAL( row.at("mass_fraction_profile_intervals")[0].at("upper_endpoint"),
                     "likelihood_crossing" );
}


BOOST_AUTO_TEST_CASE( test_massFractionProfileControls_GuiRoundTrip )
{
  InterSpecTestFixture fixture;
  const LlmTools::ToolRegistry &registry = fixture.llmToolRegistry();

  json listed;
  BOOST_REQUIRE_NO_THROW(
      listed = registry.executeTool("list_isotopics_presets", json::object(), fixture.m_interspec) );
  BOOST_REQUIRE( listed.contains("presets") && listed["presets"].is_array() );
  BOOST_REQUIRE( !listed["presets"].empty() );

  string preset_name;
  for( const json &preset : listed["presets"] )
  {
    const string candidate = preset.value("name", "");
    if( SpecUtils::icontains(candidate, "610-775") )
    {
      preset_name = candidate;
      break;
    }
    if( preset_name.empty() )
      preset_name = candidate;
  }
  BOOST_REQUIRE( !preset_name.empty() );
  BOOST_REQUIRE_NO_THROW( registry.executeTool(
      "load_isotopics_preset", json{{"preset", preset_name}}, fixture.m_interspec) );

  RelActAutoGui * const gui = fixture.m_interspec->relActAutoWindow( true );
  BOOST_REQUIRE( gui );
  RelActCalcAuto::Options options = gui->getCalcOptions();
  options.auto_profile_weak_mass_fractions = false;

  size_t forced_curve = options.rel_eff_curves.size();
  size_t forced_source = 0;
  for( size_t curve_index = 0; curve_index < options.rel_eff_curves.size(); ++curve_index )
  {
    for( size_t source_index = 0;
         source_index < options.rel_eff_curves[curve_index].nuclides.size(); ++source_index )
    {
      RelActCalcAuto::NucInputInfo &source
          = options.rel_eff_curves[curve_index].nuclides[source_index];
      if( RelActCalcAuto::nuclide(source.source) )
      {
        source.force_profile_mass_fraction = true;
        forced_curve = curve_index;
        forced_source = source_index;
        break;
      }
    }
    if( forced_curve != options.rel_eff_curves.size() )
      break;
  }
  BOOST_REQUIRE_MESSAGE( forced_curve != options.rel_eff_curves.size(),
                         "Selected isotopics preset contained no nuclide input" );

  BOOST_REQUIRE_NO_THROW( gui->setCalcOptionsGui(options) );
  const RelActCalcAuto::Options restored = gui->getCalcOptions();
  BOOST_CHECK( !restored.auto_profile_weak_mass_fractions );
  BOOST_REQUIRE_GT( restored.rel_eff_curves.size(), forced_curve );
  BOOST_REQUIRE_GT( restored.rel_eff_curves[forced_curve].nuclides.size(), forced_source );
  BOOST_CHECK( restored.rel_eff_curves[forced_curve]
                       .nuclides[forced_source].force_profile_mass_fraction );
}


BOOST_AUTO_TEST_CASE( test_executeLoadIsotopicsPreset )
{
  InterSpecTestFixture fixture;

  const LlmTools::ToolRegistry &registry = fixture.llmToolRegistry();

  // First list presets to get a valid preset name
  json list_result;
  BOOST_REQUIRE_NO_THROW( list_result = registry.executeTool( "list_isotopics_presets", json::object(), fixture.m_interspec ) );
  BOOST_REQUIRE( list_result["presets"].is_array() );
  BOOST_REQUIRE( list_result["presets"].size() > 0 );

  // Find a preset that isn't the current configuration
  string preset_name;
  for( const auto &preset : list_result["presets"] )
  {
    if( preset.contains( "is_current" ) && preset["is_current"].get<bool>() )
      continue;

    preset_name = preset["name"].get<string>();
    break;
  }

  BOOST_REQUIRE_MESSAGE( !preset_name.empty(), "Should have at least one non-current preset to load" );

  // Load the preset
  json params;
  params["preset"] = preset_name;

  json result;
  BOOST_REQUIRE_NO_THROW( result = registry.executeTool( "load_isotopics_preset", params, fixture.m_interspec ) );

  // Check success
  BOOST_CHECK( result.contains( "success" ) );
  BOOST_CHECK( result["success"].get<bool>() == true );

  // Should have configuration details
  BOOST_CHECK( result.contains( "configuration" ) );

  cout << "Successfully loaded preset: " << preset_name << endl;
}


BOOST_AUTO_TEST_CASE( test_executeGetIsotopicsConfig )
{
  InterSpecTestFixture fixture;

  const LlmTools::ToolRegistry &registry = fixture.llmToolRegistry();

  // First load a preset to ensure we have a configuration
  json list_result;
  BOOST_REQUIRE_NO_THROW( list_result = registry.executeTool( "list_isotopics_presets", json::object(), fixture.m_interspec ) );

  string preset_name;
  for( const auto &preset : list_result["presets"] )
  {
    if( preset.contains( "is_current" ) && preset["is_current"].get<bool>() )
      continue;
    preset_name = preset["name"].get<string>();
    break;
  }

  if( !preset_name.empty() )
  {
    json load_params;
    load_params["preset"] = preset_name;
    BOOST_REQUIRE_NO_THROW( registry.executeTool( "load_isotopics_preset", load_params, fixture.m_interspec ) );
  }

  // Now get the configuration
  json result;
  BOOST_REQUIRE_NO_THROW( result = registry.executeTool( "get_isotopics_config", json::object(), fixture.m_interspec ) );

  // If we loaded a preset, should have a config
  if( !preset_name.empty() )
  {
    BOOST_CHECK( result.contains( "has_config" ) );
    BOOST_CHECK( result["has_config"].get<bool>() == true );

    // Check for expected fields
    BOOST_CHECK( result.contains( "nuclides" ) );
    BOOST_CHECK( result["nuclides"].is_array() );

    BOOST_CHECK( result.contains( "rois" ) );
    BOOST_CHECK( result["rois"].is_array() );

    cout << "Config has " << result["nuclides"].size() << " nuclides and "
         << result["rois"].size() << " ROIs" << endl;
  }
}


BOOST_AUTO_TEST_CASE( test_executeGetIsotopicsConfigSchema )
{
  InterSpecTestFixture fixture;

  const LlmTools::ToolRegistry &registry = fixture.llmToolRegistry();

  json result;
  BOOST_REQUIRE_NO_THROW( result = registry.executeTool( "get_isotopics_config_schema", json::object(), fixture.m_interspec ) );

  // Check for expected sections
  BOOST_CHECK( result.contains( "structure" ) );
  BOOST_CHECK( result.contains( "rel_eff_curve" ) );
  BOOST_CHECK( result.contains( "nuclides" ) );
  BOOST_CHECK( result.contains( "rois" ) );
  BOOST_CHECK( result.contains( "global_options" ) );
  BOOST_CHECK( result.contains( "constraints" ) );
  BOOST_CHECK( result.contains( "shielding" ) );

  // Check for enum values
  BOOST_CHECK( result.contains( "rel_eff_eqn_types" ) );
  BOOST_CHECK( result["rel_eff_eqn_types"].is_array() );
  BOOST_CHECK( result["rel_eff_eqn_types"].size() >= 4 ); // LnX, LnY, LnXLnY, FramPhysicalModel

  BOOST_CHECK( result.contains( "fwhm_forms" ) );
  BOOST_CHECK( result["fwhm_forms"].is_array() );

  BOOST_CHECK( result.contains( "skew_types" ) );
  BOOST_CHECK( result["skew_types"].is_array() );

  BOOST_CHECK( result.contains( "continuum_types" ) );
  BOOST_CHECK( result["continuum_types"].is_array() );

  BOOST_CHECK( result.contains( "success" ) );
  BOOST_CHECK( result["success"].get<bool>() == true );

  cout << "Schema includes " << result["rel_eff_eqn_types"].size() << " equation types, "
       << result["fwhm_forms"].size() << " FWHM forms, "
       << result["skew_types"].size() << " skew types" << endl;
}


BOOST_AUTO_TEST_CASE( test_executeModifyIsotopicsNuclides_Add )
{
  InterSpecTestFixture fixture;

  const LlmTools::ToolRegistry &registry = fixture.llmToolRegistry();

  // First reset any existing config
  BOOST_REQUIRE_NO_THROW( registry.executeTool( "reset_isotopics_config", json::object(), fixture.m_interspec ) );

  // Add nuclides to a fresh configuration
  json params;
  params["action"] = "add";
  params["nuclides"] = json::array();

  json nuc1;
  nuc1["name"] = "Pu239";
  nuc1["age"] = "15 years";
  params["nuclides"].push_back( nuc1 );

  json nuc2;
  nuc2["name"] = "Pu240";
  nuc2["age"] = "15 years";
  params["nuclides"].push_back( nuc2 );

  json result;
  BOOST_REQUIRE_NO_THROW( result = registry.executeTool( "modify_isotopics_nuclides", params, fixture.m_interspec ) );

  BOOST_CHECK( result.contains( "success" ) );
  BOOST_CHECK( result["success"].get<bool>() == true );
  BOOST_CHECK( result.contains( "nuclide_count" ) );
  BOOST_CHECK( result["nuclide_count"].get<int>() == 2 );

  // Verify by getting config
  json config;
  BOOST_REQUIRE_NO_THROW( config = registry.executeTool( "get_isotopics_config", json::object(), fixture.m_interspec ) );
  BOOST_CHECK( config["nuclides"].size() == 2 );

  cout << "Added 2 nuclides successfully" << endl;
}


BOOST_AUTO_TEST_CASE( test_executeModifyIsotopicsNuclides_AddDuplicate )
{
  InterSpecTestFixture fixture;

  const LlmTools::ToolRegistry &registry = fixture.llmToolRegistry();

  // Reset and add a nuclide
  BOOST_REQUIRE_NO_THROW( registry.executeTool( "reset_isotopics_config", json::object(), fixture.m_interspec ) );

  json params;
  params["action"] = "add";
  params["nuclides"] = json::array();

  json nuc1;
  nuc1["name"] = "Pu239";
  params["nuclides"].push_back( nuc1 );

  BOOST_REQUIRE_NO_THROW( registry.executeTool( "modify_isotopics_nuclides", params, fixture.m_interspec ) );

  // Try to add the same nuclide again - should fail
  BOOST_CHECK_THROW( registry.executeTool( "modify_isotopics_nuclides", params, fixture.m_interspec ), std::runtime_error );

  cout << "Correctly rejected duplicate nuclide" << endl;
}


BOOST_AUTO_TEST_CASE( test_executeModifyIsotopicsNuclides_Update )
{
  InterSpecTestFixture fixture;

  const LlmTools::ToolRegistry &registry = fixture.llmToolRegistry();

  // Reset and add a nuclide
  BOOST_REQUIRE_NO_THROW( registry.executeTool( "reset_isotopics_config", json::object(), fixture.m_interspec ) );

  json add_params;
  add_params["action"] = "add";
  add_params["nuclides"] = json::array();

  json nuc;
  nuc["name"] = "Pu239";
  nuc["age"] = "10 years";
  add_params["nuclides"].push_back( nuc );

  BOOST_REQUIRE_NO_THROW( registry.executeTool( "modify_isotopics_nuclides", add_params, fixture.m_interspec ) );

  // Pu239's spectrum doesn't change with age, and no other Pu isotope shares its age, so its age can't be fit
  {
    json bad_params;
    bad_params["action"] = "update";
    bad_params["nuclides"] = json::array();
    json bad_nuc;
    bad_nuc["name"] = "Pu239";
    bad_nuc["fit_age"] = true;
    bad_params["nuclides"].push_back( bad_nuc );
    BOOST_CHECK_THROW( registry.executeTool( "modify_isotopics_nuclides", bad_params, fixture.m_interspec ), std::exception );
  }

  // Pu241 (growing in Am241) can have its age fit, which then also applies to Pu239
  json pu241_params;
  pu241_params["action"] = "add";
  pu241_params["nuclides"] = json::array();
  json pu241;
  pu241["name"] = "Pu241";
  pu241["age"] = "10 years";
  pu241_params["nuclides"].push_back( pu241 );
  BOOST_REQUIRE_NO_THROW( registry.executeTool( "modify_isotopics_nuclides", pu241_params, fixture.m_interspec ) );

  // Update the nuclide's age
  json update_params;
  update_params["action"] = "update";
  update_params["nuclides"] = json::array();

  json update_nuc;
  update_nuc["name"] = "Pu239";
  update_nuc["age"] = "20 years";
  update_nuc["fit_age"] = true;
  update_nuc["age_min"] = "5 years";
  update_nuc["age_max"] = "30 years";
  update_params["nuclides"].push_back( update_nuc );

  json result;
  BOOST_REQUIRE_NO_THROW( result = registry.executeTool( "modify_isotopics_nuclides", update_params, fixture.m_interspec ) );

  BOOST_CHECK( result["success"].get<bool>() == true );

  // Verify the update
  json config;
  BOOST_REQUIRE_NO_THROW( config = registry.executeTool( "get_isotopics_config", json::object(), fixture.m_interspec ) );

  BOOST_REQUIRE( config["nuclides"].size() == 2 );
  BOOST_CHECK( config["nuclides"][0]["fit_age"].get<bool>() == true );

  cout << "Updated nuclide age and fit settings successfully" << endl;
}


BOOST_AUTO_TEST_CASE( test_executeModifyIsotopicsNuclides_AgeBoundsAndSameElementAge )
{
  InterSpecTestFixture fixture;

  const LlmTools::ToolRegistry &registry = fixture.llmToolRegistry();
  BOOST_REQUIRE_NO_THROW( registry.executeTool( "reset_isotopics_config", json::object(), fixture.m_interspec ) );

  const auto modify = [&]( const string &action, const json &nuclides ) -> json {
    json params;
    params["action"] = action;
    params["nuclides"] = nuclides;
    return registry.executeTool( "modify_isotopics_nuclides", params, fixture.m_interspec );
  };

  const auto get_nuc = [&]( const string &name ) -> json {
    const json config = registry.executeTool( "get_isotopics_config", json::object(), fixture.m_interspec );
    for( const json &nuc : config["nuclides"] )
    {
      if( nuc["name"] == name )
        return nuc;
    }
    BOOST_FAIL( "Nuclide " + name + " not in config" );
    return json();
  };

  // nucs_of_el_same_age defaults to true
  BOOST_REQUIRE_NO_THROW( modify( "add", json::parse( R"([{"name":"U235","age":"20 years"},{"name":"U238","age":"20 years"}])" ) ) );

  // Setting age fitting for just U235 applies it to U238 too (used to fail, as U238 then differed)
  json result;
  BOOST_REQUIRE_NO_THROW( result = modify( "update", json::parse(
    R"([{"name":"U235","age":"2 days","fit_age":true,"age_min":"1 day","age_max":"5 days"}])" ) ) );
  BOOST_CHECK( result["age_synced"] == json::array( {"U238"} ) );
  BOOST_CHECK( result.contains( "notes" ) );
  BOOST_CHECK( get_nuc( "U238" )["fit_age"].get<bool>() );
  BOOST_CHECK_CLOSE( get_nuc( "U238" )["age_days"].get<double>(), 2.0, 1.0E-6 );
  BOOST_CHECK( get_nuc( "U238" ).contains( "age_min" ) && get_nuc( "U238" ).contains( "age_max" ) );

  // Turning off age fitting removes the bounds (used to fail: bounds set but fit_age false)
  BOOST_REQUIRE_NO_THROW( modify( "update", json::parse( R"([{"name":"U235","fit_age":false}])" ) ) );
  BOOST_CHECK( !get_nuc( "U235" ).contains( "age_min" ) && !get_nuc( "U238" ).contains( "age_max" ) );
  BOOST_CHECK( !get_nuc( "U238" )["fit_age"].get<bool>() );

  // Placeholder values the LLM sent when the API forced every field to be given (from logs)
  BOOST_REQUIRE_NO_THROW( result = modify( "update", json::parse( R"([
    {"name":"U235","age":"2 days","age_max":"","age_min":"","fit_age":false,"max_rel_act":1e12,"min_rel_act":0},
    {"name":"U238","age":"2 days","age_max":"","age_min":"","fit_age":false,"max_rel_act":1e12,"min_rel_act":0}])" ) ) );
  BOOST_CHECK( !result.contains( "age_synced" ) );
  BOOST_REQUIRE_NO_THROW( result = modify( "update", json::parse(
    R"([{"name":"U235","age":"2 days","age_max":"2.001 days","age_min":"1.999 days","fit_age":false}])" ) ) );
  BOOST_CHECK( result.contains( "notes" ) );  //Note that the bounds were ignored
  BOOST_CHECK( !get_nuc( "U235" ).contains( "age_min" ) );

  // An empty bound removes just that bound, while still fitting age
  BOOST_REQUIRE_NO_THROW( modify( "update", json::parse(
    R"([{"name":"U235","fit_age":true,"age_min":"1 day","age_max":"5 days"}])" ) ) );
  BOOST_REQUIRE_NO_THROW( modify( "update", json::parse( R"([{"name":"U235","age_min":""}])" ) ) );
  BOOST_CHECK( !get_nuc( "U238" ).contains( "age_min" ) && get_nuc( "U238" ).contains( "age_max" ) );

  // Conflicting ages for nuclides of the same element is an error, and leaves the config unchanged
  BOOST_CHECK_THROW( modify( "update", json::parse( R"([{"name":"U235","age":"3 days"},{"name":"U238","age":"4 days"}])" ) ),
                     std::exception );
  BOOST_CHECK_CLOSE( get_nuc( "U235" )["age_days"].get<double>(), 2.0, 1.0E-6 );

  // A nuclide added without age settings takes them from the existing nuclides of its element
  BOOST_REQUIRE_NO_THROW( result = modify( "add", json::parse( R"([{"name":"U234"}])" ) ) );
  BOOST_CHECK( result["age_synced"] == json::array( {"U234"} ) );
  BOOST_CHECK_CLOSE( get_nuc( "U234" )["age_days"].get<double>(), 2.0, 1.0E-6 );
  BOOST_CHECK( get_nuc( "U234" )["fit_age"].get<bool>() );

  // Updating a source not in the config names the ones that are
  try
  {
    modify( "update", json::parse( R"([{"name":"U232","age":"2 days"}])" ) );
    BOOST_ERROR( "Expected updating U232 to throw" );
  }catch( const std::exception &e )
  {
    BOOST_CHECK_MESSAGE( string( e.what() ).find( "U234" ) != string::npos, "Message: " << e.what() );
  }

  // Invalid values give a message naming the field and nuclide, and leave the config unchanged
  const vector<pair<string,string>> bad_inputs = {
    { R"([{"name":"U234"},{"name":"U238","age_max":"5 dayz"}])", "age_max" },  //bad unit
    { R"([{"name":"U238","age":"2"}])", "age" },                               //no units
    { R"([{"name":"U238","age_min":2}])", "age_min" },                         //not a string
    { R"([{"name":"U238","fit_age":"maybe"}])", "fit_age" },                   //not a bool
    { R"([{"name":"U238","age":"-2 days"}])", "age" }                          //negative
  };
  for( const pair<string,string> &bad : bad_inputs )
  {
    try
    {
      modify( "update", json::parse( bad.first ) );
      BOOST_ERROR( "Expected " << bad.first << " to throw" );
    }catch( const std::exception &e )
    {
      const string msg = e.what();
      cout << "Invalid input message: " << msg << endl;
      BOOST_CHECK_MESSAGE( (msg.find( bad.second ) != string::npos) && (msg.find( "U238" ) != string::npos),
                           "Input " << bad.first << " gave message: " << msg );
    }
  }//for( const pair<string,string> &bad : bad_inputs )
  BOOST_CHECK( get_nuc( "U238" ).contains( "age_max" ) && get_nuc( "U238" )["fit_age"].get<bool>() );

  // Without nucs_of_el_same_age, nuclides of an element may have different ages
  BOOST_REQUIRE_NO_THROW( registry.executeTool( "modify_isotopics_curve_settings",
                                                json::parse( R"({"nucs_of_el_same_age":false})" ), fixture.m_interspec ) );
  BOOST_REQUIRE_NO_THROW( result = modify( "update", json::parse( R"([{"name":"U235","age":"3 days","fit_age":false}])" ) ) );
  BOOST_CHECK( !result.contains( "age_synced" ) );
  BOOST_CHECK_CLOSE( get_nuc( "U238" )["age_days"].get<double>(), 2.0, 1.0E-6 );
}


// 'age_days' is documented as an alternative to 'age', and get_isotopics_config gives both.
BOOST_AUTO_TEST_CASE( test_executeModifyIsotopicsNuclides_AgeDays )
{
  InterSpecTestFixture fixture;

  const LlmTools::ToolRegistry &registry = fixture.llmToolRegistry();
  BOOST_REQUIRE_NO_THROW( registry.executeTool( "reset_isotopics_config", json::object(), fixture.m_interspec ) );

  const auto modify = [&]( const string &action, const json &nuclides ) -> json {
    return registry.executeTool( "modify_isotopics_nuclides", { {"action", action}, {"nuclides", nuclides} }, fixture.m_interspec );
  };
  const auto config_nuclides = [&]() -> json {
    return registry.executeTool( "get_isotopics_config", json::object(), fixture.m_interspec )["nuclides"];
  };
  const auto check_ages = [&]( const double days ){
    const json nuclides = config_nuclides();
    BOOST_REQUIRE_EQUAL( nuclides.size(), 2 );
    for( const json &nuc : nuclides )
      BOOST_CHECK_CLOSE( nuc["age_days"].get<double>(), days, 1.0E-4 );
  };

  BOOST_REQUIRE_NO_THROW( modify( "add", json::parse( R"([{"name":"U235","age_days":3650},{"name":"U238","age_days":3650}])" ) ) );
  check_ages( 3650.0 );
  BOOST_REQUIRE_NO_THROW( modify( "update", json::parse( R"([{"name":"U235","age_days":12.3456789,"age":""}])" ) ) );
  check_ages( 12.3456789 );

  // The nuclides as get_isotopics_config gives them, so with both 'age' and 'age_days'
  json nuclides = config_nuclides();
  BOOST_REQUIRE( nuclides[0].contains( "age" ) && nuclides[0].contains( "age_days" ) );
  BOOST_REQUIRE_NO_THROW( modify( "update", nuclides ) );
  check_ages( 12.3456789 );

  // Only one of the two changed, or a value that is not a number of days
  const auto check_refused = [&]( const json &bad ){
    try
    {
      modify( "update", bad );
      BOOST_ERROR( "Not refused: " << bad.dump() );
    }catch( const std::exception &e )
    {
      BOOST_CHECK_MESSAGE( string( e.what() ).find( "age_days" ) != string::npos, "Message: " << e.what() );
    }
    check_ages( 12.3456789 );
  };
  for( json &nuc : nuclides )
    nuc["age_days"] = 100.0;
  check_refused( nuclides );
  for( const char * const bad : { R"([{"name":"U235","age_days":"3650"}])", R"([{"name":"U235","age_days":-5}])" } )
    check_refused( json::parse( bad ) );

  // Fluorescence x-rays have no age
  BOOST_CHECK_THROW( modify( "add", json::parse( R"([{"name":"U","age_days":10}])" ) ), std::exception );
}//test_executeModifyIsotopicsNuclides_AgeDays


// The equation type is accepted as named in the tools' schema, and as get_isotopics_config gives it.
BOOST_AUTO_TEST_CASE( test_executeModifyIsotopicsCurveSettings_PhysicalModelNameAndShielding )
{
  InterSpecTestFixture fixture;

  const LlmTools::ToolRegistry &registry = fixture.llmToolRegistry();
  BOOST_REQUIRE_NO_THROW( registry.executeTool( "reset_isotopics_config", json::object(), fixture.m_interspec ) );
  BOOST_REQUIRE_NO_THROW( registry.executeTool( "modify_isotopics_nuclides",
                      json::parse( R"({"action":"add","nuclides":[{"name":"U235"},{"name":"U238"}]})" ), fixture.m_interspec ) );

  const auto modify = [&]( const json &params ) -> json {
    return registry.executeTool( "modify_isotopics_curve_settings", params, fixture.m_interspec );
  };
  const auto curve = [&]() -> json {
    return registry.executeTool( "get_isotopics_config", json::object(), fixture.m_interspec )["rel_eff_curve"];
  };

  for( const char * const name : { "FramPhysicalModel", "FRAM Physical", "FramEmpirical" } )
  {
    BOOST_REQUIRE_NO_THROW( modify( {{"rel_eff_eqn_type", "LnX"}} ) );
    BOOST_CHECK_EQUAL( curve()["rel_eff_eqn_type"].get<string>(), "LnX" );
    BOOST_REQUIRE_NO_THROW( modify( {{"rel_eff_eqn_type", name}} ) );
    const json type = curve()["rel_eff_eqn_type"];
    BOOST_CHECK( type != "LnX" );
    BOOST_REQUIRE_NO_THROW( modify( {{"rel_eff_eqn_type", type}} ) );
    BOOST_CHECK( curve()["rel_eff_eqn_type"] == type );
  }
  BOOST_CHECK_THROW( modify( {{"rel_eff_eqn_type", "Physical-ish"}} ), std::exception );

  const json iron = json::parse( R"({"material":"Iron","thickness":"2 mm","fit_areal_density":false})" );
  const json lead = json::parse( R"({"material":"Lead","thickness":"1 cm"})" );
  BOOST_REQUIRE_NO_THROW( modify( {{"rel_eff_eqn_type", "FramPhysicalModel"}, {"external_attenuation", json::array( {iron} )}} ) );
  BOOST_REQUIRE_EQUAL( curve()["external_attenuation"].size(), 1 );
  BOOST_CHECK( SpecUtils::icontains( curve()["external_attenuation"][0]["material"].get<string>(), "Fe" ) );

  // What is not a layer leaves the current one
  for( const json &bad : vector<json>{ "Lead", 5, json::array( {"Lead"} ), json::array( {lead, {{"thickness", "1 cm"}}} ), {{"thickness", "1 cm"}} } )
  {
    BOOST_CHECK_THROW( modify( {{"external_attenuation", bad}} ), std::exception );
    BOOST_REQUIRE_EQUAL( curve().value( "external_attenuation", json::array() ).size(), 1 );
    BOOST_CHECK( SpecUtils::icontains( curve()["external_attenuation"][0]["material"].get<string>(), "Fe" ) );
  }

  // One layer, not in an array
  json result;
  BOOST_REQUIRE_NO_THROW( result = modify( {{"external_attenuation", lead}} ) );
  BOOST_CHECK_EQUAL( result["changes"].size(), 1 );
  BOOST_REQUIRE_EQUAL( curve().value( "external_attenuation", json::array() ).size(), 1 );
  BOOST_CHECK( SpecUtils::icontains( curve()["external_attenuation"][0]["material"].get<string>(), "Pb" ) );

  // The ways to remove all the layers
  for( const json &none : vector<json>{ json::array(), nullptr } )
  {
    BOOST_REQUIRE_NO_THROW( modify( {{"external_attenuation", json::array( {iron, lead} )}} ) );
    BOOST_CHECK_EQUAL( curve()["external_attenuation"].size(), 2 );
    BOOST_REQUIRE_NO_THROW( modify( {{"external_attenuation", none}} ) );
    BOOST_CHECK( !curve().contains( "external_attenuation" ) );
  }
}//test_executeModifyIsotopicsCurveSettings_PhysicalModelNameAndShielding


BOOST_AUTO_TEST_CASE( test_executeModifyIsotopicsNuclides_Remove )
{
  InterSpecTestFixture fixture;

  const LlmTools::ToolRegistry &registry = fixture.llmToolRegistry();

  // Reset and add nuclides
  BOOST_REQUIRE_NO_THROW( registry.executeTool( "reset_isotopics_config", json::object(), fixture.m_interspec ) );

  json add_params;
  add_params["action"] = "add";
  add_params["nuclides"] = json::array();

  json nuc1;
  nuc1["name"] = "Pu239";
  add_params["nuclides"].push_back( nuc1 );

  json nuc2;
  nuc2["name"] = "Pu240";
  add_params["nuclides"].push_back( nuc2 );

  json nuc3;
  nuc3["name"] = "Pu241";
  add_params["nuclides"].push_back( nuc3 );

  BOOST_REQUIRE_NO_THROW( registry.executeTool( "modify_isotopics_nuclides", add_params, fixture.m_interspec ) );

  // Remove one nuclide
  json remove_params;
  remove_params["action"] = "remove";
  remove_params["nuclides"] = json::array();

  json rem_nuc;
  rem_nuc["name"] = "Pu240";
  remove_params["nuclides"].push_back( rem_nuc );

  json result;
  BOOST_REQUIRE_NO_THROW( result = registry.executeTool( "modify_isotopics_nuclides", remove_params, fixture.m_interspec ) );

  BOOST_CHECK( result["success"].get<bool>() == true );
  BOOST_CHECK( result["nuclide_count"].get<int>() == 2 );

  // Verify
  json config;
  BOOST_REQUIRE_NO_THROW( config = registry.executeTool( "get_isotopics_config", json::object(), fixture.m_interspec ) );
  BOOST_CHECK( config["nuclides"].size() == 2 );

  // Make sure Pu240 is gone
  bool found_pu240 = false;
  for( const auto &n : config["nuclides"] )
  {
    if( n["name"].get<string>() == "Pu240" )
      found_pu240 = true;
  }
  BOOST_CHECK( !found_pu240 );

  cout << "Removed nuclide successfully" << endl;
}


BOOST_AUTO_TEST_CASE( test_executeModifyIsotopicsNuclides_InvalidNuclide )
{
  InterSpecTestFixture fixture;

  const LlmTools::ToolRegistry &registry = fixture.llmToolRegistry();

  BOOST_REQUIRE_NO_THROW( registry.executeTool( "reset_isotopics_config", json::object(), fixture.m_interspec ) );

  // Try to add an invalid nuclide
  json params;
  params["action"] = "add";
  params["nuclides"] = json::array();

  json nuc;
  nuc["name"] = "NotARealNuclide123";
  params["nuclides"].push_back( nuc );

  BOOST_CHECK_THROW( registry.executeTool( "modify_isotopics_nuclides", params, fixture.m_interspec ), std::runtime_error );

  cout << "Correctly rejected invalid nuclide name" << endl;
}


BOOST_AUTO_TEST_CASE( test_executeModifyIsotopicsRois_Add )
{
  InterSpecTestFixture fixture;

  const LlmTools::ToolRegistry &registry = fixture.llmToolRegistry();

  // Reset config
  BOOST_REQUIRE_NO_THROW( registry.executeTool( "reset_isotopics_config", json::object(), fixture.m_interspec ) );

  // Add ROIs
  json params;
  params["action"] = "add";
  params["rois"] = json::array();

  json roi1;
  roi1["lower_energy"] = 120.0;
  roi1["upper_energy"] = 200.0;
  roi1["continuum_type"] = "Linear";
  params["rois"].push_back( roi1 );

  json roi2;
  roi2["lower_energy"] = 300.0;
  roi2["upper_energy"] = 450.0;
  roi2["continuum_type"] = "Quadratic";
  params["rois"].push_back( roi2 );

  json result;
  BOOST_REQUIRE_NO_THROW( result = registry.executeTool( "modify_isotopics_rois", params, fixture.m_interspec ) );

  BOOST_CHECK( result["success"].get<bool>() == true );
  BOOST_CHECK( result["roi_count"].get<int>() == 2 );

  // Verify
  json config;
  BOOST_REQUIRE_NO_THROW( config = registry.executeTool( "get_isotopics_config", json::object(), fixture.m_interspec ) );
  BOOST_CHECK( config["rois"].size() == 2 );

  cout << "Added 2 ROIs successfully" << endl;
}


BOOST_AUTO_TEST_CASE( test_executeModifyIsotopicsRois_OverlapRejected )
{
  InterSpecTestFixture fixture;

  const LlmTools::ToolRegistry &registry = fixture.llmToolRegistry();

  // Reset config
  BOOST_REQUIRE_NO_THROW( registry.executeTool( "reset_isotopics_config", json::object(), fixture.m_interspec ) );

  // Add first ROI
  json params1;
  params1["action"] = "add";
  params1["rois"] = json::array();

  json roi1;
  roi1["lower_energy"] = 100.0;
  roi1["upper_energy"] = 200.0;
  params1["rois"].push_back( roi1 );

  BOOST_REQUIRE_NO_THROW( registry.executeTool( "modify_isotopics_rois", params1, fixture.m_interspec ) );

  // Try to add overlapping ROI
  json params2;
  params2["action"] = "add";
  params2["rois"] = json::array();

  json roi2;
  roi2["lower_energy"] = 150.0;  // Overlaps with first ROI
  roi2["upper_energy"] = 250.0;
  params2["rois"].push_back( roi2 );

  BOOST_CHECK_THROW( registry.executeTool( "modify_isotopics_rois", params2, fixture.m_interspec ), std::runtime_error );

  cout << "Correctly rejected overlapping ROI" << endl;
}


BOOST_AUTO_TEST_CASE( test_executeModifyIsotopicsRois_Update )
{
  InterSpecTestFixture fixture;

  const LlmTools::ToolRegistry &registry = fixture.llmToolRegistry();

  // Reset and add ROI
  BOOST_REQUIRE_NO_THROW( registry.executeTool( "reset_isotopics_config", json::object(), fixture.m_interspec ) );

  json add_params;
  add_params["action"] = "add";
  add_params["rois"] = json::array();

  json roi;
  roi["lower_energy"] = 100.0;
  roi["upper_energy"] = 200.0;
  roi["continuum_type"] = "Linear";
  add_params["rois"].push_back( roi );

  BOOST_REQUIRE_NO_THROW( registry.executeTool( "modify_isotopics_rois", add_params, fixture.m_interspec ) );

  // Update the ROI - change bounds and continuum type
  json update_params;
  update_params["action"] = "update";
  update_params["rois"] = json::array();

  json update_roi;
  update_roi["lower_energy"] = 100.0;
  update_roi["upper_energy"] = 200.0;
  update_roi["new_lower_energy"] = 95.0;
  update_roi["new_upper_energy"] = 210.0;
  update_roi["continuum_type"] = "Quadratic";
  update_params["rois"].push_back( update_roi );

  json result;
  BOOST_REQUIRE_NO_THROW( result = registry.executeTool( "modify_isotopics_rois", update_params, fixture.m_interspec ) );

  BOOST_CHECK( result["success"].get<bool>() == true );

  // Verify the update
  json config;
  BOOST_REQUIRE_NO_THROW( config = registry.executeTool( "get_isotopics_config", json::object(), fixture.m_interspec ) );

  BOOST_REQUIRE( config["rois"].size() == 1 );
  BOOST_CHECK( config["rois"][0]["lower_energy"].get<double>() == 95.0 );
  BOOST_CHECK( config["rois"][0]["upper_energy"].get<double>() == 210.0 );

  cout << "Updated ROI bounds successfully" << endl;
}


BOOST_AUTO_TEST_CASE( test_executeModifyIsotopicsRois_Remove )
{
  InterSpecTestFixture fixture;

  const LlmTools::ToolRegistry &registry = fixture.llmToolRegistry();

  // Reset and add ROIs
  BOOST_REQUIRE_NO_THROW( registry.executeTool( "reset_isotopics_config", json::object(), fixture.m_interspec ) );

  json add_params;
  add_params["action"] = "add";
  add_params["rois"] = json::array();

  json roi1;
  roi1["lower_energy"] = 100.0;
  roi1["upper_energy"] = 200.0;
  add_params["rois"].push_back( roi1 );

  json roi2;
  roi2["lower_energy"] = 300.0;
  roi2["upper_energy"] = 400.0;
  add_params["rois"].push_back( roi2 );

  BOOST_REQUIRE_NO_THROW( registry.executeTool( "modify_isotopics_rois", add_params, fixture.m_interspec ) );

  // Remove one ROI
  json remove_params;
  remove_params["action"] = "remove";
  remove_params["rois"] = json::array();

  json rem_roi;
  rem_roi["lower_energy"] = 100.0;
  rem_roi["upper_energy"] = 200.0;
  remove_params["rois"].push_back( rem_roi );

  json result;
  BOOST_REQUIRE_NO_THROW( result = registry.executeTool( "modify_isotopics_rois", remove_params, fixture.m_interspec ) );

  BOOST_CHECK( result["success"].get<bool>() == true );
  BOOST_CHECK( result["roi_count"].get<int>() == 1 );

  cout << "Removed ROI successfully" << endl;
}


BOOST_AUTO_TEST_CASE( test_executeModifyIsotopicsRois_ReplaceAll )
{
  InterSpecTestFixture fixture;

  const LlmTools::ToolRegistry &registry = fixture.llmToolRegistry();

  // Reset and add ROIs
  BOOST_REQUIRE_NO_THROW( registry.executeTool( "reset_isotopics_config", json::object(), fixture.m_interspec ) );

  json add_params;
  add_params["action"] = "add";
  add_params["rois"] = json::array();

  json roi1;
  roi1["lower_energy"] = 100.0;
  roi1["upper_energy"] = 200.0;
  add_params["rois"].push_back( roi1 );

  BOOST_REQUIRE_NO_THROW( registry.executeTool( "modify_isotopics_rois", add_params, fixture.m_interspec ) );

  // Replace all ROIs with new set
  json replace_params;
  replace_params["action"] = "replace_all";
  replace_params["rois"] = json::array();

  json new_roi1;
  new_roi1["lower_energy"] = 50.0;
  new_roi1["upper_energy"] = 100.0;
  replace_params["rois"].push_back( new_roi1 );

  json new_roi2;
  new_roi2["lower_energy"] = 150.0;
  new_roi2["upper_energy"] = 250.0;
  replace_params["rois"].push_back( new_roi2 );

  json new_roi3;
  new_roi3["lower_energy"] = 300.0;
  new_roi3["upper_energy"] = 400.0;
  replace_params["rois"].push_back( new_roi3 );

  json result;
  BOOST_REQUIRE_NO_THROW( result = registry.executeTool( "modify_isotopics_rois", replace_params, fixture.m_interspec ) );

  BOOST_CHECK( result["success"].get<bool>() == true );
  BOOST_CHECK( result["roi_count"].get<int>() == 3 );

  cout << "Replaced all ROIs successfully" << endl;
}


BOOST_AUTO_TEST_CASE( test_executeModifyIsotopicsCurveSettings_EqnType )
{
  InterSpecTestFixture fixture;

  const LlmTools::ToolRegistry &registry = fixture.llmToolRegistry();

  // Load a preset first
  json list_result;
  BOOST_REQUIRE_NO_THROW( list_result = registry.executeTool( "list_isotopics_presets", json::object(), fixture.m_interspec ) );

  string preset_name;
  for( const auto &preset : list_result["presets"] )
  {
    if( preset.contains( "is_current" ) && preset["is_current"].get<bool>() )
      continue;
    preset_name = preset["name"].get<string>();
    break;
  }

  if( preset_name.empty() )
  {
    cout << "Skipping test - no presets available" << endl;
    return;
  }

  json load_params;
  load_params["preset"] = preset_name;
  BOOST_REQUIRE_NO_THROW( registry.executeTool( "load_isotopics_preset", load_params, fixture.m_interspec ) );

  // Change equation type
  json params;
  params["rel_eff_eqn_type"] = "LnXLnY";
  params["rel_eff_eqn_order"] = 4;

  json result;
  BOOST_REQUIRE_NO_THROW( result = registry.executeTool( "modify_isotopics_curve_settings", params, fixture.m_interspec ) );

  BOOST_CHECK( result["success"].get<bool>() == true );
  BOOST_CHECK( result["rel_eff_eqn_type"].get<string>() == "LnXLnY" );

  cout << "Changed equation type successfully" << endl;
}


BOOST_AUTO_TEST_CASE( test_executeModifyIsotopicsCurveSettings_PhysicalModel )
{
  InterSpecTestFixture fixture;

  const LlmTools::ToolRegistry &registry = fixture.llmToolRegistry();

  // Load a preset that already uses physical model to avoid complex state transitions
  json list_result;
  BOOST_REQUIRE_NO_THROW( list_result = registry.executeTool( "list_isotopics_presets", json::object(), fixture.m_interspec ) );

  // Find a Pu preset - these typically use physical model
  string pu_preset_name;
  for( const auto &preset : list_result["presets"] )
  {
    if( preset.contains( "is_current" ) && preset["is_current"].get<bool>() )
      continue;

    const string name = preset["name"].get<string>();
    if( SpecUtils::icontains( name, "Pu" ) || SpecUtils::icontains( name, "plutonium" ) )
    {
      pu_preset_name = name;
      break;
    }
  }

  if( pu_preset_name.empty() )
  {
    cout << "Skipping test - no Pu preset available" << endl;
    return;
  }

  json load_params;
  load_params["preset"] = pu_preset_name;
  BOOST_REQUIRE_NO_THROW( registry.executeTool( "load_isotopics_preset", load_params, fixture.m_interspec ) );

  // Get current config to verify it uses physical model
  json config;
  BOOST_REQUIRE_NO_THROW( config = registry.executeTool( "get_isotopics_config", json::object(), fixture.m_interspec ) );

  bool already_physical = false;
  if( config.contains( "rel_eff_curve" ) && config["rel_eff_curve"].contains( "rel_eff_eqn_type" ) )
  {
    already_physical = ( config["rel_eff_curve"]["rel_eff_eqn_type"].get<string>() == "FRAM Physical" );
  }

  if( !already_physical )
  {
    cout << "Loaded preset does not use physical model - skipping test" << endl;
    return;
  }

  // Modify physical model settings - just toggle Hoerl
  json params;
  params["use_hoerl"] = !config["rel_eff_curve"].value( "use_hoerl", false );

  json result;
  BOOST_REQUIRE_NO_THROW( result = registry.executeTool( "modify_isotopics_curve_settings", params, fixture.m_interspec ) );

  BOOST_CHECK( result["success"].get<bool>() == true );
  BOOST_CHECK( result["rel_eff_eqn_type"].get<string>() == "FRAM Physical" );

  cout << "Modified physical model settings successfully" << endl;
}


BOOST_AUTO_TEST_CASE( test_executeModifyIsotopicsOptions )
{
  InterSpecTestFixture fixture;

  const LlmTools::ToolRegistry &registry = fixture.llmToolRegistry();

  // Load a preset first
  json list_result;
  BOOST_REQUIRE_NO_THROW( list_result = registry.executeTool( "list_isotopics_presets", json::object(), fixture.m_interspec ) );

  string preset_name;
  for( const auto &preset : list_result["presets"] )
  {
    if( preset.contains( "is_current" ) && preset["is_current"].get<bool>() )
      continue;
    preset_name = preset["name"].get<string>();
    break;
  }

  if( preset_name.empty() )
  {
    cout << "Skipping test - no presets available" << endl;
    return;
  }

  json load_params;
  load_params["preset"] = preset_name;
  BOOST_REQUIRE_NO_THROW( registry.executeTool( "load_isotopics_preset", load_params, fixture.m_interspec ) );

  // Modify options
  json params;
  params["energy_cal_type"] = "NonLinearFit";
  params["fwhm_form"] = "Gadras";
  params["skew_type"] = "NoSkew";
  params["note"] = "Test configuration";
  params["description"] = "Modified by unit test";

  json result;
  BOOST_REQUIRE_NO_THROW( result = registry.executeTool( "modify_isotopics_options", params, fixture.m_interspec ) );

  BOOST_CHECK( result["success"].get<bool>() == true );
  BOOST_CHECK( result["changes"].is_array() );
  BOOST_CHECK( result["changes"].size() >= 3 );

  // Verify by getting config
  json config;
  BOOST_REQUIRE_NO_THROW( config = registry.executeTool( "get_isotopics_config", json::object(), fixture.m_interspec ) );

  BOOST_CHECK( config["energy_cal_type"].get<string>() == "NonLinearFit" );
  BOOST_CHECK( config["skew_type"].get<string>() == "NoSkew" );

  // The additional uncertainty of the branching ratios is a fraction; e.g., 5 (percent) is refused, and nothing is changed
  const auto br_uncert = [&]() -> double {
    return registry.executeTool( "get_isotopics_config", json::object(), fixture.m_interspec )["additional_br_uncert"].get<double>();
  };
  for( const double good : { 0.0, 1.0, 0.05 } )
  {
    BOOST_CHECK_NO_THROW( registry.executeTool( "modify_isotopics_options", {{"additional_br_uncert", good}}, fixture.m_interspec ) );
    BOOST_CHECK_CLOSE( br_uncert(), good, 0.001 );
  }
  for( const double bad : { 5.0, 1.01, -0.01, -3.0 } )
  {
    BOOST_CHECK_THROW( registry.executeTool( "modify_isotopics_options", {{"note", "Not used"}, {"additional_br_uncert", bad}},
                                             fixture.m_interspec ), std::exception );
    BOOST_CHECK_CLOSE( br_uncert(), 0.05, 0.001 );
  }

  cout << "Modified options successfully: " << result["changes"].size() << " changes" << endl;
}


// The tool has a list of choices for the additional uncertainty; any other one must be kept too when the window is open
BOOST_AUTO_TEST_CASE( test_executeModifyIsotopicsOptions_AddUncertWithWindowOpen )
{
  InterSpecTestFixture fixture;
  const LlmTools::ToolRegistry &registry = fixture.llmToolRegistry();
  BOOST_REQUIRE_NO_THROW( registry.executeTool( "load_isotopics_preset", {{"preset", "HPGe U (120-1001 keV)"}}, fixture.m_interspec ) );

  for( const bool window_open : { false, true } )
  {
    if( window_open )
      BOOST_REQUIRE( fixture.m_interspec->relActAutoWindow( true ) );
    for( const double uncert : { 0.05, 0.03 } )
    {
      const json reply = registry.executeTool( "modify_isotopics_options", {{"additional_br_uncert", uncert}}, fixture.m_interspec );
      BOOST_CHECK( reply["success"].get<bool>() );
      const json config = registry.executeTool( "get_isotopics_config", json::object(), fixture.m_interspec );
      BOOST_CHECK_MESSAGE( fabs( config["additional_br_uncert"].get<double>() - uncert ) < 1.0E-6,
                           "Set to " << uncert << " with the window " << (window_open ? "open" : "closed") << ", but it is "
                           << config["additional_br_uncert"].dump() << "; the reply was " << reply.dump() );
    }
  }//for( const bool window_open : { false, true } )
}//test_executeModifyIsotopicsOptions_AddUncertWithWindowOpen


BOOST_AUTO_TEST_CASE( test_executeModifyIsotopicsOptions_BackgroundSubtract )
{
  InterSpecTestFixture fixture;

  const LlmTools::ToolRegistry &registry = fixture.llmToolRegistry();

  // Load a preset first
  json list_result;
  BOOST_REQUIRE_NO_THROW( list_result = registry.executeTool( "list_isotopics_presets", json::object(), fixture.m_interspec ) );

  string preset_name;
  for( const auto &preset : list_result["presets"] )
  {
    if( preset.contains( "is_current" ) && preset["is_current"].get<bool>() )
      continue;
    preset_name = preset["name"].get<string>();
    break;
  }

  if( preset_name.empty() )
  {
    cout << "Skipping test - no presets available" << endl;
    return;
  }

  json load_params;
  load_params["preset"] = preset_name;
  BOOST_REQUIRE_NO_THROW( registry.executeTool( "load_isotopics_preset", load_params, fixture.m_interspec ) );

  // Try to enable background subtraction (should work since fixture loads a background)
  json params;
  params["background_subtract"] = true;

  json result;
  BOOST_REQUIRE_NO_THROW( result = registry.executeTool( "modify_isotopics_options", params, fixture.m_interspec ) );

  BOOST_CHECK( result["success"].get<bool>() == true );

  cout << "Enabled background subtraction successfully" << endl;
}


BOOST_AUTO_TEST_CASE( test_executeModifyIsotopicsConstraints_ActivityRatio )
{
  InterSpecTestFixture fixture;

  const LlmTools::ToolRegistry &registry = fixture.llmToolRegistry();

  // Reset and add nuclides
  BOOST_REQUIRE_NO_THROW( registry.executeTool( "reset_isotopics_config", json::object(), fixture.m_interspec ) );

  json add_nuc_params;
  add_nuc_params["action"] = "add";
  add_nuc_params["nuclides"] = json::array();

  json nuc1;
  nuc1["name"] = "Pu239";
  add_nuc_params["nuclides"].push_back( nuc1 );

  json nuc2;
  nuc2["name"] = "Pu240";
  add_nuc_params["nuclides"].push_back( nuc2 );

  BOOST_REQUIRE_NO_THROW( registry.executeTool( "modify_isotopics_nuclides", add_nuc_params, fixture.m_interspec ) );

  // Add activity ratio constraint
  json params;
  params["action"] = "add";
  params["constraint_type"] = "activity_ratio";
  params["constraints"] = json::array();

  json constraint;
  constraint["nuclide"] = "Pu240";
  constraint["relative_to"] = "Pu239";
  constraint["ratio"] = 0.0612;
  params["constraints"].push_back( constraint );

  json result;
  BOOST_REQUIRE_NO_THROW( result = registry.executeTool( "modify_isotopics_constraints", params, fixture.m_interspec ) );

  BOOST_CHECK( result["success"].get<bool>() == true );
  BOOST_CHECK( result["modified"].size() == 1 );

  cout << "Added activity ratio constraint successfully" << endl;
}


BOOST_AUTO_TEST_CASE( test_executeModifyIsotopicsConstraints_MassFraction )
{
  InterSpecTestFixture fixture;

  const LlmTools::ToolRegistry &registry = fixture.llmToolRegistry();

  // Reset and add nuclides
  BOOST_REQUIRE_NO_THROW( registry.executeTool( "reset_isotopics_config", json::object(), fixture.m_interspec ) );

  json add_nuc_params;
  add_nuc_params["action"] = "add";
  add_nuc_params["nuclides"] = json::array();

  json nuc1;
  nuc1["name"] = "U235";
  add_nuc_params["nuclides"].push_back( nuc1 );

  json nuc2;
  nuc2["name"] = "U238";
  add_nuc_params["nuclides"].push_back( nuc2 );

  BOOST_REQUIRE_NO_THROW( registry.executeTool( "modify_isotopics_nuclides", add_nuc_params, fixture.m_interspec ) );

  // Add mass fraction constraint
  json params;
  params["action"] = "add";
  params["constraint_type"] = "mass_fraction";
  params["constraints"] = json::array();

  json constraint;
  constraint["nuclide"] = "U235";
  constraint["lower_fraction"] = 0.03;
  constraint["upper_fraction"] = 0.20;
  params["constraints"].push_back( constraint );

  json result;
  BOOST_REQUIRE_NO_THROW( result = registry.executeTool( "modify_isotopics_constraints", params, fixture.m_interspec ) );

  BOOST_CHECK( result["success"].get<bool>() == true );
  BOOST_CHECK( result["modified"].size() == 1 );

  cout << "Added mass fraction constraint successfully" << endl;
}


BOOST_AUTO_TEST_CASE( test_executeModifyIsotopicsConstraints_Remove )
{
  InterSpecTestFixture fixture;

  const LlmTools::ToolRegistry &registry = fixture.llmToolRegistry();

  // Reset and add nuclides
  BOOST_REQUIRE_NO_THROW( registry.executeTool( "reset_isotopics_config", json::object(), fixture.m_interspec ) );

  json add_nuc_params;
  add_nuc_params["action"] = "add";
  add_nuc_params["nuclides"] = json::array();

  json nuc1;
  nuc1["name"] = "Pu239";
  add_nuc_params["nuclides"].push_back( nuc1 );

  json nuc2;
  nuc2["name"] = "Pu240";
  add_nuc_params["nuclides"].push_back( nuc2 );

  BOOST_REQUIRE_NO_THROW( registry.executeTool( "modify_isotopics_nuclides", add_nuc_params, fixture.m_interspec ) );

  // Add constraint
  json add_params;
  add_params["action"] = "add";
  add_params["constraint_type"] = "activity_ratio";
  add_params["constraints"] = json::array();

  json constraint;
  constraint["nuclide"] = "Pu240";
  constraint["relative_to"] = "Pu239";
  constraint["ratio"] = 0.0612;
  add_params["constraints"].push_back( constraint );

  BOOST_REQUIRE_NO_THROW( registry.executeTool( "modify_isotopics_constraints", add_params, fixture.m_interspec ) );

  // Remove constraint
  json remove_params;
  remove_params["action"] = "remove";
  remove_params["constraint_type"] = "activity_ratio";
  remove_params["constraints"] = json::array();

  json rem_constraint;
  rem_constraint["nuclide"] = "Pu240";
  remove_params["constraints"].push_back( rem_constraint );

  json result;
  BOOST_REQUIRE_NO_THROW( result = registry.executeTool( "modify_isotopics_constraints", remove_params, fixture.m_interspec ) );

  BOOST_CHECK( result["success"].get<bool>() == true );

  cout << "Removed constraint successfully" << endl;
}


BOOST_AUTO_TEST_CASE( test_executeModifyIsotopicsConstraints_ClearAll )
{
  InterSpecTestFixture fixture;

  const LlmTools::ToolRegistry &registry = fixture.llmToolRegistry();

  // Reset and add nuclides
  BOOST_REQUIRE_NO_THROW( registry.executeTool( "reset_isotopics_config", json::object(), fixture.m_interspec ) );

  json add_nuc_params;
  add_nuc_params["action"] = "add";
  add_nuc_params["nuclides"] = json::array();

  json nuc1;
  nuc1["name"] = "Pu239";
  add_nuc_params["nuclides"].push_back( nuc1 );

  json nuc2;
  nuc2["name"] = "Pu240";
  add_nuc_params["nuclides"].push_back( nuc2 );

  json nuc3;
  nuc3["name"] = "Pu241";
  add_nuc_params["nuclides"].push_back( nuc3 );

  BOOST_REQUIRE_NO_THROW( registry.executeTool( "modify_isotopics_nuclides", add_nuc_params, fixture.m_interspec ) );

  // Add multiple constraints
  json add_params;
  add_params["action"] = "add";
  add_params["constraint_type"] = "activity_ratio";
  add_params["constraints"] = json::array();

  json constraint1;
  constraint1["nuclide"] = "Pu240";
  constraint1["relative_to"] = "Pu239";
  constraint1["ratio"] = 0.0612;
  add_params["constraints"].push_back( constraint1 );

  json constraint2;
  constraint2["nuclide"] = "Pu241";
  constraint2["relative_to"] = "Pu239";
  constraint2["ratio"] = 0.002;
  add_params["constraints"].push_back( constraint2 );

  BOOST_REQUIRE_NO_THROW( registry.executeTool( "modify_isotopics_constraints", add_params, fixture.m_interspec ) );

  // Clear all activity ratio constraints
  json clear_params;
  clear_params["action"] = "clear_all";
  clear_params["constraint_type"] = "activity_ratio";

  json result;
  BOOST_REQUIRE_NO_THROW( result = registry.executeTool( "modify_isotopics_constraints", clear_params, fixture.m_interspec ) );

  BOOST_CHECK( result["success"].get<bool>() == true );
  BOOST_CHECK( result["cleared"].get<int>() == 2 );

  cout << "Cleared all constraints successfully" << endl;
}


BOOST_AUTO_TEST_CASE( test_executeResetIsotopicsConfig )
{
  InterSpecTestFixture fixture;

  const LlmTools::ToolRegistry &registry = fixture.llmToolRegistry();

  // Load a preset first
  json list_result;
  BOOST_REQUIRE_NO_THROW( list_result = registry.executeTool( "list_isotopics_presets", json::object(), fixture.m_interspec ) );

  string preset_name;
  for( const auto &preset : list_result["presets"] )
  {
    if( preset.contains( "is_current" ) && preset["is_current"].get<bool>() )
      continue;
    preset_name = preset["name"].get<string>();
    break;
  }

  if( !preset_name.empty() )
  {
    json load_params;
    load_params["preset"] = preset_name;
    BOOST_REQUIRE_NO_THROW( registry.executeTool( "load_isotopics_preset", load_params, fixture.m_interspec ) );
  }

  // Reset the config
  json result;
  BOOST_REQUIRE_NO_THROW( result = registry.executeTool( "reset_isotopics_config", json::object(), fixture.m_interspec ) );

  BOOST_CHECK( result["success"].get<bool>() == true );

  // Verify config is cleared
  json config;
  BOOST_REQUIRE_NO_THROW( config = registry.executeTool( "get_isotopics_config", json::object(), fixture.m_interspec ) );

  BOOST_CHECK( config["has_config"].get<bool>() == false );

  cout << "Reset isotopics config successfully" << endl;
}


BOOST_AUTO_TEST_CASE( test_executeModifyIsotopicsNuclides_WithXray )
{
  InterSpecTestFixture fixture;

  const LlmTools::ToolRegistry &registry = fixture.llmToolRegistry();

  // Reset config
  BOOST_REQUIRE_NO_THROW( registry.executeTool( "reset_isotopics_config", json::object(), fixture.m_interspec ) );

  // Add x-ray source (element without mass number)
  json params;
  params["action"] = "add";
  params["nuclides"] = json::array();

  json nuc1;
  nuc1["name"] = "Pu239";
  params["nuclides"].push_back( nuc1 );

  json xray;
  xray["name"] = "Pu";  // X-ray source
  params["nuclides"].push_back( xray );

  json result;
  BOOST_REQUIRE_NO_THROW( result = registry.executeTool( "modify_isotopics_nuclides", params, fixture.m_interspec ) );

  BOOST_CHECK( result["success"].get<bool>() == true );
  BOOST_CHECK( result["nuclide_count"].get<int>() == 2 );

  cout << "Added nuclide and x-ray source successfully" << endl;
}


BOOST_AUTO_TEST_CASE( test_executeModifyIsotopicsRois_InvalidBounds )
{
  InterSpecTestFixture fixture;

  const LlmTools::ToolRegistry &registry = fixture.llmToolRegistry();

  // Reset config
  BOOST_REQUIRE_NO_THROW( registry.executeTool( "reset_isotopics_config", json::object(), fixture.m_interspec ) );

  // Try to add ROI with invalid bounds (lower > upper)
  json params;
  params["action"] = "add";
  params["rois"] = json::array();

  json roi;
  roi["lower_energy"] = 200.0;
  roi["upper_energy"] = 100.0;  // Invalid: lower > upper
  params["rois"].push_back( roi );

  BOOST_CHECK_THROW( registry.executeTool( "modify_isotopics_rois", params, fixture.m_interspec ), std::runtime_error );

  cout << "Correctly rejected ROI with invalid bounds" << endl;
}


BOOST_AUTO_TEST_CASE( test_executeModifyIsotopicsRois_LineAnchored )
{
  InterSpecTestFixture fixture;

  const LlmTools::ToolRegistry &registry = fixture.llmToolRegistry();
  BOOST_REQUIRE_NO_THROW( registry.executeTool( "reset_isotopics_config", json::object(), fixture.m_interspec ) );

  const auto modify = [&]( const string &action, const json &rois ) -> json {
    json params;
    params["action"] = action;
    params["rois"] = rois;
    return registry.executeTool( "modify_isotopics_rois", params, fixture.m_interspec );
  };

  // A single-line LineAnchored ROI (lower == upper) with an automatic continuum and extent overrides,
  //  and an overlapping LineAnchored ROI, are accepted, and reported back with the names accepted.
  BOOST_REQUIRE_NO_THROW( modify( "add", json::array( {
    json{ {"lower_energy", 185.71}, {"upper_energy", 185.71}, {"range_type", "LineAnchored"},
          {"continuum_type", "Auto"}, {"lower_edge_peak_coverage_percent", 99.9}, {"upper_edge_sideband_fwhm", 0.75} },
    json{ {"lower_energy", 182.52}, {"upper_energy", 186.0}, {"range_type", "LineAnchored"}, {"continuum_type", "Quadratic"} }
  } ) ) );

  json config;
  BOOST_REQUIRE_NO_THROW( config = registry.executeTool( "get_isotopics_config", json::object(), fixture.m_interspec ) );
  BOOST_REQUIRE_EQUAL( config["rois"].size(), 2 );
  for( const json &roi : config["rois"] )
  {
    BOOST_CHECK_EQUAL( roi["range_type"].get<string>(), "LineAnchored" );
    if( roi["lower_energy"].get<double>() > 185.0 )
    {
      BOOST_CHECK_EQUAL( roi["upper_energy"].get<double>(), roi["lower_energy"].get<double>() );
      BOOST_CHECK_EQUAL( roi["continuum_type"].get<string>(), "Auto" );
      BOOST_REQUIRE( roi.contains( "lower_edge_peak_coverage_percent" ) && roi.contains( "upper_edge_sideband_fwhm" ) );
      BOOST_CHECK_CLOSE( roi["lower_edge_peak_coverage_percent"].get<double>(), 99.9, 1.0E-6 );
      BOOST_CHECK_CLOSE( roi["upper_edge_sideband_fwhm"].get<double>(), 0.75, 1.0E-6 );
    }else
    {
      BOOST_CHECK_EQUAL( roi["continuum_type"].get<string>(), "Quadratic" );
    }
  }//for( const json &roi : config["rois"] )

  // Only a LineAnchored ROI may be a single energy.
  for( const char *type : { "Fixed", "CanBeBrokenUp" } )
    BOOST_CHECK_THROW( modify( "add", json::array( { json{ {"lower_energy", 300.0}, {"upper_energy", 300.0}, {"range_type", type} } } ) ),
                       std::runtime_error );

  // Unknown range types, extent settings on a fixed range, and coverages outside (50, 100) are rejected.
  BOOST_CHECK_THROW( modify( "add", json::array( { json{ {"lower_energy", 300.0}, {"upper_energy", 310.0}, {"range_type", "Bogus"} } } ) ),
                     std::runtime_error );
  BOOST_CHECK_THROW( modify( "add", json::array( { json{ {"lower_energy", 300.0}, {"upper_energy", 310.0}, {"range_type", "Fixed"},
                                                         {"lower_edge_sideband_fwhm", 1.0} } } ) ),
                     std::runtime_error );
  for( const double bad : { 50.0, 100.0, -1.0 } )
    BOOST_CHECK_THROW( modify( "update", json::array( { json{ {"lower_energy", 185.71}, {"upper_energy", 185.71},
                                                              {"lower_edge_peak_coverage_percent", bad} } } ) ),
                       std::runtime_error );

  // A LineAnchored ROI's energies are lines, so changing it to a range needs new bounds - and as a
  //  fixed range, it has no extent settings.
  BOOST_CHECK_THROW( modify( "update", json::array( { json{ {"lower_energy", 185.71}, {"upper_energy", 185.71}, {"range_type", "Fixed"} } } ) ),
                     std::runtime_error );
  BOOST_REQUIRE_NO_THROW( modify( "update", json::array( { json{ {"lower_energy", 185.71}, {"upper_energy", 185.71}, {"range_type", "Fixed"},
                                                                 {"new_lower_energy", 190.0}, {"new_upper_energy", 195.0} } } ) ) );
  BOOST_REQUIRE_NO_THROW( config = registry.executeTool( "get_isotopics_config", json::object(), fixture.m_interspec ) );
  bool found_fixed = false;
  for( const json &roi : config["rois"] )
  {
    if( roi["range_type"].get<string>() != "Fixed" )
      continue;
    found_fixed = true;
    BOOST_CHECK_EQUAL( roi["lower_energy"].get<double>(), 190.0 );
    BOOST_CHECK( !roi.contains( "lower_edge_peak_coverage_percent" ) && !roi.contains( "upper_edge_sideband_fwhm" ) );
  }
  BOOST_CHECK( found_fixed );
}//test_executeModifyIsotopicsRois_LineAnchored


BOOST_AUTO_TEST_CASE( test_executeModifyIsotopicsCurveSettings_InvalidOrderForPhysical )
{
  InterSpecTestFixture fixture;

  const LlmTools::ToolRegistry &registry = fixture.llmToolRegistry();

  // Load a preset first - look for one that uses physical model
  json list_result;
  BOOST_REQUIRE_NO_THROW( list_result = registry.executeTool( "list_isotopics_presets", json::object(), fixture.m_interspec ) );

  string phys_model_preset;
  for( const auto &preset : list_result["presets"] )
  {
    if( preset.contains( "is_current" ) && preset["is_current"].get<bool>() )
      continue;

    // Look for Pu presets as they likely use physical model
    const string name = preset["name"].get<string>();
    if( SpecUtils::icontains( name, "Pu" ) || SpecUtils::icontains( name, "plutonium" ) )
    {
      phys_model_preset = name;
      break;
    }
  }

  if( phys_model_preset.empty() )
  {
    cout << "Skipping test - no Pu preset available for physical model test" << endl;
    return;
  }

  json load_params;
  load_params["preset"] = phys_model_preset;
  BOOST_REQUIRE_NO_THROW( registry.executeTool( "load_isotopics_preset", load_params, fixture.m_interspec ) );

  // Get current config to check if it's using physical model
  json config;
  BOOST_REQUIRE_NO_THROW( config = registry.executeTool( "get_isotopics_config", json::object(), fixture.m_interspec ) );

  // Check if the loaded preset uses physical model - if not, skip
  bool uses_physical = false;
  if( config.contains( "rel_eff_curve" ) && config["rel_eff_curve"].contains( "rel_eff_eqn_type" ) )
  {
    uses_physical = ( config["rel_eff_curve"]["rel_eff_eqn_type"].get<string>() == "FRAM Physical" );
  }

  if( !uses_physical )
  {
    cout << "Loaded preset does not use physical model - skipping test" << endl;
    return;
  }

  // Now try to set order on physical model - should fail
  json order_params;
  order_params["rel_eff_eqn_order"] = 5;

  BOOST_CHECK_THROW( registry.executeTool( "modify_isotopics_curve_settings", order_params, fixture.m_interspec ), std::runtime_error );

  cout << "Correctly rejected equation order for physical model" << endl;
}


// The calculation is given the peaks of the user, for the width of peaks, and to start from; a region peak, which has no width, does not
//  keep it from working, or change the result.
BOOST_AUTO_TEST_CASE( test_isotopics_with_region_peak )
{
  InterSpecTestFixture fixture;
  const LlmTools::ToolRegistry &registry = fixture.llmToolRegistry();
  registry.executeTool( "reset_isotopics_config", json::object(), fixture.m_interspec );
  registry.executeTool( "modify_isotopics_nuclides", json::parse( R"({"action":"add","nuclides":[{"name":"Br82"}]})" ), fixture.m_interspec );
  json rois = json::array();
  for( const double energy : { 554.3, 619.1, 698.4, 776.5, 827.8, 1044.0, 1317.5, 1474.9 } )
    rois.push_back( { {"lower_energy", energy - 7.0}, {"upper_energy", energy + 7.0}, {"continuum_type", "Linear"}, {"range_type", "Fixed"} } );
  registry.executeTool( "modify_isotopics_rois", { {"action", "replace_all"}, {"rois", rois} }, fixture.m_interspec );

  const shared_ptr<PeakModel> pmodel = fixture.m_interspec->peakModel();
  const shared_ptr<const SpecUtils::Measurement> data = fixture.m_interspec->displayedHistogram( SpecUtils::SpectrumType::Foreground );
  BOOST_REQUIRE( pmodel && data );
  vector<shared_ptr<const PeakDef>> gaussians;
  for( const pair<double,double> line : { pair<double,double>{ 554.35, 30000.0 }, { 776.52, 28000.0 }, { 1317.47, 6500.0 }, { 1474.88, 3800.0 } } )
  {
    const shared_ptr<PeakDef> peak = make_shared<PeakDef>( line.first, 0.6 + 0.0003*line.first, line.second );
    peak->continuum()->calc_linear_continuum_eqn( data, line.first, line.first - 7.0, line.first + 7.0, 4, 4 );
    gaussians.push_back( peak );
  }
  const shared_ptr<PeakDef> region = make_shared<PeakDef>( 698.0, 1.0, 1.0 );
  region->m_type = PeakDef::DataDefined;
  region->continuum()->calc_linear_continuum_eqn( data, 698.0, 690.0, 706.0, 4, 4 );
  region->setAreaFromData( data );

  double activity[2] = { 0.0, 0.0 };
  for( const bool with_region : { false, true } )
  {
    vector<shared_ptr<const PeakDef>> peaks = gaussians;
    if( with_region )
      peaks.push_back( region );
    pmodel->setPeaks( peaks );

    json result;
    BOOST_CHECK_NO_THROW( result = registry.executeTool( "perform_isotopics_calculation", json::object(), fixture.m_interspec ) );
    result.erase( "_visuals" );
    BOOST_CHECK_MESSAGE( result.value( "success", false ), (with_region ? "With" : "Without") << " a region peak: " << result.dump().substr( 0, 500 ) );
    if( result.value( "success", false ) )
      activity[with_region] = result["isotopics"][0]["rel_activity"].get<double>();
  }//for( const bool with_region : { false, true } )

  BOOST_CHECK_GT( activity[0], 0.0 );
  BOOST_CHECK_CLOSE( activity[1], activity[0], 0.1 );
}//test_isotopics_with_region_peak


// A configuration must still be usable after changing between a polynomial and the physical model: the physical model has no
//  equation order, and the polynomials no shielding.
BOOST_AUTO_TEST_CASE( test_executeModifyIsotopicsCurveSettings_ChangeModel )
{
  InterSpecTestFixture fixture;
  const LlmTools::ToolRegistry &registry = fixture.llmToolRegistry();
  const auto run = [&]( const char * const tool, const json &params ) -> json {
    json result;
    BOOST_TEST_CONTEXT( tool << " " << params.dump() )
      BOOST_REQUIRE_NO_THROW( result = registry.executeTool( tool, params, fixture.m_interspec ) );
    return result;
  };
  const auto check_calculation = [&]( const string &type ){
    json result = run( "perform_isotopics_calculation", json::object() );
    result.erase( "_visuals" );
    BOOST_CHECK_MESSAGE( result.value( "success", false ), type << " failed: " << result.dump().substr( 0, 500 ) );
  };

  run( "reset_isotopics_config", json::object() );
  run( "modify_isotopics_nuclides", json::parse( R"({"action":"add","nuclides":[{"name":"Br82"}]})" ) );
  json rois = json::array();
  for( const double energy : { 554.3, 619.1, 698.4, 776.5, 827.8, 1044.0, 1317.5, 1474.9 } )
    rois.push_back( { {"lower_energy", energy - 7.0}, {"upper_energy", energy + 7.0}, {"continuum_type", "Linear"}, {"range_type", "Fixed"} } );
  run( "modify_isotopics_rois", { {"action", "replace_all"}, {"rois", rois} } );

  run( "modify_isotopics_curve_settings", { {"rel_eff_eqn_type", "LnX"}, {"rel_eff_eqn_order", 3} } );
  check_calculation( "LnX" );

  // A calculation holds the session, so has to stop if InterSpec is closed
  InterSpecServer::closingFlag()->store( true );
  const json stopped = run( "perform_isotopics_calculation", json::object() );
  InterSpecServer::closingFlag()->store( false );
  BOOST_CHECK_MESSAGE( !stopped.value( "success", true ), stopped.dump().substr( 0, 500 ) );

  run( "modify_isotopics_curve_settings", { {"rel_eff_eqn_type", "FramPhysicalModel"} } );
  check_calculation( "FramPhysicalModel, after LnX" );

  run( "modify_isotopics_curve_settings", json::parse( R"({"external_attenuation":[{"material":"Fe","thickness":"1 mm","fit_areal_density":false}]})" ) );
  run( "modify_isotopics_curve_settings", { {"rel_eff_eqn_type", "LnX"}, {"rel_eff_eqn_order", 3} } );
  check_calculation( "LnX, after FramPhysicalModel with a shield" );

  const auto curve = [&]() -> json { return run( "get_isotopics_config", json::object() )["rel_eff_curve"]; };

  // Giving the type it already has changes nothing else
  run( "modify_isotopics_curve_settings", { {"rel_eff_eqn_type", "LnX"}, {"rel_eff_eqn_order", 4} } );
  run( "modify_isotopics_curve_settings", { {"rel_eff_eqn_type", "LnX"} } );
  BOOST_CHECK_EQUAL( curve().value( "rel_eff_eqn_order", 0 ), 4 );
  run( "modify_isotopics_curve_settings", { {"rel_eff_eqn_type", "LnY"} } );
  BOOST_CHECK_EQUAL( curve().value( "rel_eff_eqn_order", 0 ), 4 );
  run( "modify_isotopics_curve_settings", { {"rel_eff_eqn_type", "FramPhysicalModel"}, {"rel_eff_eqn_order", 0},
                                            {"external_attenuation", json::parse( R"([{"material":"Fe","thickness":"1 mm","fit_areal_density":false}])" )} } );
  run( "modify_isotopics_curve_settings", { {"rel_eff_eqn_type", "FramPhysicalModel"} } );
  BOOST_CHECK_EQUAL( curve().value( "external_attenuation", json::array() ).size(), 1 );

  // Without giving an order, a polynomial must not be left with the order of the physical model, which would make it a constant,
  //  whether or not the window is open
  for( const bool window_open : { false, true } )
  {
    if( window_open )
      BOOST_REQUIRE( fixture.m_interspec->relActAutoWindow( true ) );
    run( "modify_isotopics_curve_settings", { {"rel_eff_eqn_type", "FramPhysicalModel"} } );
    check_calculation( "FramPhysicalModel" );
    run( "modify_isotopics_curve_settings", { {"rel_eff_eqn_type", "LnX"} } );
    BOOST_CHECK_EQUAL( curve().value( "rel_eff_eqn_order", 0 ), 3 );
    check_calculation( "LnX, after FramPhysicalModel" );
  }
}//test_executeModifyIsotopicsCurveSettings_ChangeModel


BOOST_AUTO_TEST_CASE( test_executeIsotopics_Br82_EndToEnd )
{
  cout << "\n\nStarting test_executeIsotopics_Br82_EndToEnd" << endl;

  InterSpecTestFixture fixture;
  LlmTools::ToolRegistry registry( *LlmConfig::load() );

  // Reset any existing configuration
  BOOST_REQUIRE_NO_THROW( registry.executeTool( "reset_isotopics_config", json::object(), fixture.m_interspec ) );

  // Step 1: Add Br82 nuclide
  json add_nuc_params;
  add_nuc_params["action"] = "add";
  add_nuc_params["nuclides"] = json::array({
    {
      {"name", "Br82"}
    }
  });
  BOOST_REQUIRE_NO_THROW( registry.executeTool( "modify_isotopics_nuclides", add_nuc_params, fixture.m_interspec ) );
  cout << "Added Br82 nuclide" << endl;

  // Step 2: Add 10 ROIs with specified energy ranges
  json roi_params;
  roi_params["action"] = "replace_all";
  roi_params["rois"] = json::array({
    {{"lower_energy", 214.7}, {"upper_energy", 228.0}, {"continuum_type", "Linear"}, {"range_type", "Fixed"}},
    {{"lower_energy", 267.5}, {"upper_energy", 279.8}, {"continuum_type", "Linear"}, {"range_type", "Fixed"}},
    {{"lower_energy", 548.1}, {"upper_energy", 562.3}, {"continuum_type", "Linear"}, {"range_type", "Fixed"}},
    {{"lower_energy", 612.7}, {"upper_energy", 625.9}, {"continuum_type", "Linear"}, {"range_type", "Fixed"}},
    {{"lower_energy", 691.86}, {"upper_energy", 706.0}, {"continuum_type", "Linear"}, {"range_type", "Fixed"}},
    {{"lower_energy", 769.6}, {"upper_energy", 783.8}, {"continuum_type", "Linear"}, {"range_type", "Fixed"}},
    {{"lower_energy", 820.9}, {"upper_energy", 835.1}, {"continuum_type", "Linear"}, {"range_type", "Fixed"}},
    {{"lower_energy", 1037.0}, {"upper_energy", 1051.15}, {"continuum_type", "Linear"}, {"range_type", "Fixed"}},
    {{"lower_energy", 1309.25}, {"upper_energy", 1325.4}, {"continuum_type", "Linear"}, {"range_type", "Fixed"}},
    {{"lower_energy", 1466.16}, {"upper_energy", 1480.34}, {"continuum_type", "Linear"}, {"range_type", "Fixed"}}
  });
  BOOST_REQUIRE_NO_THROW( registry.executeTool( "modify_isotopics_rois", roi_params, fixture.m_interspec ) );
  cout << "Added 10 ROIs" << endl;

  // Step 3: Configure curve settings - empirical LnXLnY order 4
  json curve_params;
  curve_params["rel_eff_eqn_type"] = "LnXLnY";
  curve_params["rel_eff_eqn_order"] = 4;
  BOOST_REQUIRE_NO_THROW( registry.executeTool( "modify_isotopics_curve_settings", curve_params, fixture.m_interspec ) );
  cout << "Set rel eff curve to LnXLnY order 4" << endl;

  // Step 4: Configure global options
  json options_params;
  options_params["energy_cal_type"] = "NonLinearFit";
  options_params["fwhm_form"] = "Polynomial_4";
  options_params["skew_type"] = "NoSkew";
  BOOST_REQUIRE_NO_THROW( registry.executeTool( "modify_isotopics_options", options_params, fixture.m_interspec ) );
  cout << "Set options: fit_energy_cal=true, fwhm_form=Polynomial_4, skew_type=NoSkew" << endl;

  // Step 5: Perform the isotopics calculation
  json calc_result;
  BOOST_REQUIRE_NO_THROW( calc_result = registry.executeTool( "perform_isotopics_calculation", json::object(), fixture.m_interspec ) );

  // Check that calculation succeeded
  BOOST_REQUIRE( calc_result.contains("success") );
  BOOST_REQUIRE( calc_result["success"].get<bool>() );
  BOOST_REQUIRE( calc_result.contains("status") );
  BOOST_CHECK( (calc_result["status"] == "Success")
               || (calc_result["status"] == "UsableWithWarnings") );
  BOOST_REQUIRE( calc_result.contains("usable_with_warnings") );
  BOOST_CHECK_EQUAL( calc_result["usable_with_warnings"].get<bool>(),
                     calc_result["status"] == "UsableWithWarnings" );

  // Extract and verify the results
  cout << "\nIsotopics calculation complete!" << endl;

  // Check quality metrics
  BOOST_REQUIRE( calc_result.contains("quality") );
  const json &quality = calc_result["quality"];

  BOOST_REQUIRE( quality.contains("chi2") );
  BOOST_REQUIRE( quality.contains("dof") );

  const double chi2 = quality["chi2"].get<double>();
  const int dof = quality["dof"].get<int>();
  const double chi2_per_dof = chi2 / dof;

  cout << "Chi2/dof = " << chi2 << " / " << dof << " = " << chi2_per_dof << endl;

  // Verify chi2 and dof are in expected ranges (based on actual run results).
  // Values updated after the master RelActAuto improvements (continuum LLS solved in doubles,
  //  scale-invariant/equilibrated covariance, smoothed continuum floor): the fit is now much
  //  better-conditioned - chi2/dof dropped from ~14.3 to ~1.31 (a well-behaved fit).
  // Actual values from run: chi2=362.68, dof=277, chi2/dof=1.309
  BOOST_CHECK_CLOSE( chi2, 362.68, 5.0 );  // within 5%
  BOOST_CHECK_EQUAL( dof, 277 );
  BOOST_CHECK_CLOSE( chi2_per_dof, 1.309, 5.0 );  // within 5%

  // Find and verify Br82 in the results
  BOOST_REQUIRE( calc_result.contains("isotopics") );
  const json &isotopics = calc_result["isotopics"];
  BOOST_REQUIRE( isotopics.is_array() );
  BOOST_REQUIRE( isotopics.size() == 1 );  // Should only have Br82

  bool found_br82 = false;
  for( const auto &nuc : isotopics )
  {
    BOOST_REQUIRE( nuc.contains("nuclide") );
    if( nuc["nuclide"].get<string>() == "Br82" )
    {
      found_br82 = true;

      BOOST_REQUIRE( nuc.contains("rel_activity") );
      BOOST_REQUIRE( nuc.contains("rel_activity_uncert") );

      const double rel_act = nuc["rel_activity"].get<double>();
      const double rel_act_uncert = nuc["rel_activity_uncert"].get<double>();

      cout << "Br82 relative activity = " << rel_act << " +- " << rel_act_uncert << endl;

      // Verify relative activity is in expected range.
      //
      // Re-recorded for the fixed-gauge empirical curve (see EmpiricalBasisTransform in
      // RelActCalcAuto_Conditioning.hpp).  That change pins the efficiency curve to f(E_pivot)=1 and
      // carries the removed scale on the curve's activities, so a *relative* activity is reported in
      // a different normalization than before: 25.46 -> 23.396, a factor of 1.088.  Nothing physical
      // moved - predicted counts are unchanged, so chi2/dof above still matches its original
      // baseline to four digits, and the gauge-invariant mass fraction below is still 1.0.
      //
      // The uncertainty shrinks (0.423 -> 0.136) for the same reason: slot zero is now a fixed
      // parameter, so the activity no longer absorbs the overall curve-normalization direction.  That
      // direction is unobservable for relative activities, so including it was over-reporting.
      //
      // Only ratios of relative activities are physically meaningful; for this single-nuclide fit the
      // absolute value is pure convention.  Assert it loosely, and assert the invariant that actually
      // matters (mass fraction) tightly below.
      BOOST_CHECK_CLOSE( rel_act, 23.396, 5.0 );  // within 5%
      BOOST_CHECK_CLOSE( rel_act_uncert, 0.1363, 10.0 );  // within 10%
      // The relative uncertainty is the gauge-independent way to state the precision.
      BOOST_CHECK_MESSAGE( (rel_act > 0.0) && ((rel_act_uncert/rel_act) < 0.02),
                           "relative activity uncertainty " << (100.0*rel_act_uncert/rel_act)
                           << "% is larger than this well-determined fit should give" );

      // Check that age was not fit (we didn't enable it)
      BOOST_REQUIRE( nuc.contains("age_was_fit") );
      BOOST_CHECK_EQUAL( nuc["age_was_fit"].get<bool>(), false );

      // Check mass fraction is 1.0 (only nuclide)
      BOOST_REQUIRE( nuc.contains("mass_fraction") );
      BOOST_CHECK_CLOSE( nuc["mass_fraction"].get<double>(), 1.0, 0.1 );
      BOOST_REQUIRE( nuc.contains("mass_fraction_covariance_quality") );
      BOOST_REQUIRE( nuc.contains("mass_fraction_status") );
      BOOST_REQUIRE( nuc.contains("mass_fraction_uncertainty_status") );
      BOOST_REQUIRE( nuc.contains("pu242_correlation_extrapolated") );

      // Profile fields are conditional, but when present the LLM surface must preserve the same
      // independently classified interval information exposed by the public structured API.
      if( nuc.contains("mass_fraction_profile_intervals") )
      {
        BOOST_REQUIRE( nuc.contains("mass_fraction_profile_status") );
        BOOST_REQUIRE( nuc.contains("mass_fraction_profile_reason") );
        BOOST_REQUIRE( nuc.contains("mass_fraction_profile_message") );
        BOOST_REQUIRE( nuc.contains("mass_fraction_profile_num_fits") );
        for( const json &interval : nuc["mass_fraction_profile_intervals"] )
        {
          BOOST_CHECK( interval.contains("confidence_level") );
          BOOST_CHECK( interval.contains("delta_chi2") );
          BOOST_CHECK( interval.contains("lower") );
          BOOST_CHECK( interval.contains("upper") );
          BOOST_CHECK( interval.contains("lower_endpoint") );
          BOOST_CHECK( interval.contains("upper_endpoint") );
        }
      }

      break;
    }
  }

  BOOST_REQUIRE( found_br82 );

  cout << "Successfully validated Br82 isotopics calculation!" << endl;
}


// ============================================================================
// Shipped presets on representative spectra: the `perform_isotopics_calculation` result must stay
//  small enough for an MCP client (Claude Code saves tool output over ~25k tokens to a file the model
//  may not be able to read) and leave room in an assistant's context.
// ============================================================================
namespace
{
/** Limit on the serialized result an MCP client receives (`_visuals` is dropped before sending). */
const size_t sm_max_isotopics_result_chars = 20000;

struct ShippedPresetCase
{
  const char *preset;      ///< File name in data/rel_act/, without ".xml"
  const char *foreground;  ///< Relative to the test-file directory
  const char *background;  ///< Relative to the test-file directory; may be nullptr
  const char *drf;         ///< Detector response to load by name, or nullptr to use the file's own
};

#define PU_JRC_DIR "rel_act_auto/pu_610_775/"
const ShippedPresetCase sm_shipped_preset_cases[] = {
  { "HPGe U (120-1001 keV)", "uranium_40pct_selfatten_HPGe_15cm.n42", nullptr, nullptr },
  { "HPGe U (63-205 keV)", "rel_act_auto/planar_u/69_0044623U235.spe", nullptr, "2.5x1.5 Planar HPGe (1%)" },
  { "CZT-std U (130-1010 keV)", "rel_act_auto/czt_u/CZT500_CBNM-446_@20mm_01.cnf", nullptr, "CZT 1cm-1cm-1cm" },
  { "HPGe Pu (120-420 keV)", PU_JRC_DIR "48xmDT-CBNMPu93-10cm-Fe16-Cd00-0.spe", PU_JRC_DIR "mDT-BKG-2017-09-20_summed.n42", "ORTEC MicroDetective_LANL_025cm (7%)" },
  { "HPGe Pu (120-780 keV)", PU_JRC_DIR "48xmDT-CBNMPu93-10cm-Fe16-Cd00-0.spe", PU_JRC_DIR "mDT-BKG-2017-09-20_summed.n42", "ORTEC MicroDetective_LANL_025cm (7%)" },
  { "HPGe Pu (610-775 keV)", PU_JRC_DIR "48xmDT-CBNMPu93-10cm-Fe16-Cd00-0.spe", PU_JRC_DIR "mDT-BKG-2017-09-20_summed.n42", "ORTEC MicroDetective_LANL_025cm (7%)" },
  { "HPGe multiple U objects", "multicurve/easy_two_disk_fore.n42", "multicurve/easy_background_long.n42", "ORTEC Detective-X_LANL_100cm (59%)" },
  { "Multi-enrich U - back higher", "multicurve/easy_two_disk_fore.n42", "multicurve/easy_background_long.n42", "ORTEC Detective-X_LANL_100cm (59%)" },
  { "Multi-enrich U - front higher", "multicurve/easy_two_disk_fore.n42", "multicurve/easy_background_long.n42", "ORTEC Detective-X_LANL_100cm (59%)" }
};
#undef PU_JRC_DIR


const ShippedPresetCase &shippedPresetCase( const string &preset )
{
  for( const ShippedPresetCase &c : sm_shipped_preset_cases )
  {
    if( preset == c.preset )
      return c;
  }
  throw runtime_error( "No test case for preset '" + preset + "'" );
}


/** Appends every number and string under `j` as "path<TAB>value" lines, numbers with full precision. */
void flattenJsonValues( const json &j, const string &path, vector<string> &lines )
{
  if( j.is_object() )
  {
    for( const auto &item : j.items() )
      flattenJsonValues( item.value(), path + "/" + item.key(), lines );
  }else if( j.is_array() )
  {
    for( size_t i = 0; i < j.size(); ++i )
      flattenJsonValues( j[i], path + "/" + std::to_string(i), lines );
  }else if( j.is_number_float() )
  {
    char buffer[64];
    snprintf( buffer, sizeof(buffer), "%.17g", j.get<double>() );
    lines.push_back( path + "\t" + buffer );
  }else
  {
    lines.push_back( path + "\t" + j.dump() );
  }
}//flattenJsonValues(...)


/** Loads the case's spectra the way an MCP client does, loads the preset, and runs the calculation
 with the given `detail` ("compact" or "full"; empty for the default).

 If the environment variable `INTERSPEC_ISOTOPICS_DUMP_DIR` is set, the full result is written to
 "<dir>/<preset>.json", and the isotopic values (at full precision) to "<dir>/<preset>.values.txt",
 so a change to the result's shape can be checked to leave the calculated values bit-identical.
 `INTERSPEC_ISOTOPICS_DETAIL` overrides an empty `detail` (e.g., to measure "full" results).
 */
json runShippedPreset( const ShippedPresetCase &c, string detail = "" )
{
  InterSpecTestFixture fixture;
  BOOST_REQUIRE( !g_test_file_dir.empty() );
  const LlmTools::ToolRegistry &registry = fixture.llmToolRegistry();

  // Start from no background (the fixture loads one), then load the spectra as an MCP client would; a
  //  foreground file with a background sample also loads that as the background.
  BOOST_REQUIRE_NO_THROW( registry.executeTool( "load_spectrum_file",
                            json{ {"path", ""}, {"specType", "Background"} }, fixture.m_interspec ) );

  const string fore_path = SpecUtils::append_path( g_test_file_dir, c.foreground );
  BOOST_REQUIRE_MESSAGE( SpecUtils::is_file( fore_path ), "Missing '" << fore_path << "'" );
  BOOST_REQUIRE_NO_THROW( registry.executeTool( "load_spectrum_file",
                            json{ {"path", fore_path}, {"specType", "Foreground"} }, fixture.m_interspec ) );

  if( c.background )
  {
    const string back_path = SpecUtils::append_path( g_test_file_dir, c.background );
    BOOST_REQUIRE_MESSAGE( SpecUtils::is_file( back_path ), "Missing '" << back_path << "'" );
    BOOST_REQUIRE_NO_THROW( registry.executeTool( "load_spectrum_file",
                              json{ {"path", back_path}, {"specType", "Background"} }, fixture.m_interspec ) );
  }

  if( c.drf )
  {
    json drf_result;
    try
    {
      drf_result = registry.executeTool( "load_detector_efficiency_function", json{ {"identifier", c.drf} }, fixture.m_interspec );
    }catch( std::exception &e )
    {
      BOOST_FAIL( "Failed to load DRF '" << c.drf << "': " << e.what() );
    }
    BOOST_REQUIRE_MESSAGE( drf_result.value( "success", true ), "Failed to load DRF '" << c.drf << "': " << drf_result.dump() );
  }

  BOOST_REQUIRE_NO_THROW( registry.executeTool( "load_isotopics_preset", json{ {"preset", c.preset} }, fixture.m_interspec ) );

  const char * const env_detail = std::getenv( "INTERSPEC_ISOTOPICS_DETAIL" );
  if( detail.empty() && env_detail )
    detail = env_detail;
  const json params = detail.empty() ? json::object() : json{ {"detail", detail} };

  json result;
  BOOST_REQUIRE_NO_THROW( result = registry.executeTool( "perform_isotopics_calculation", params, fixture.m_interspec ) );
  result.erase( "_visuals" );  // As LlmMcpDispatcher and LlmInterface do before sending

  const char * const dump_dir = std::getenv( "INTERSPEC_ISOTOPICS_DUMP_DIR" );
  if( dump_dir && SpecUtils::is_directory( dump_dir ) )
  {
    const string base = SpecUtils::append_path( dump_dir, c.preset );
    {
      ofstream out( base + ".json" );
      out << result.dump();
    }

    vector<string> lines;
    for( const char *key : { "isotopics", "pu242_corrected", "pu242_uncorrected_fit", "profile_results" } )
    {
      if( result.contains( key ) )
        flattenJsonValues( result[key], key, lines );
    }
    ofstream out( base + ".values.txt" );
    for( const string &line : lines )
      out << line << "\n";
  }//if( dump_dir )

  return result;
}//runShippedPreset(...)


/** Mass fractions (first rel. eff. curve) each shipped preset gives on its test spectrum, checked to within
 max(2%, 0.1 sigma) while the tool is under active development (2026-11-27; they were full-precision pins
 before).  The two-disk presets are not here: see sm_truth_mass_fractions and sm_mismatched_presets.  Update them when the calculation (or nuclear data) intentionally changes; run with
 INTERSPEC_ISOTOPICS_DUMP_DIR set to get the new values.

 Re-recorded 2026-11-23 for the RelActAuto solver changes of the cascade-summing merge (smooth weighting of
 lines just outside a ROI, exact energy-calibration inverses): mostly 1e-5 to 1e-4 relative shifts.  "HPGe
 multiple U objects" moved basin: its two-disk spectrum (a 1 mm DU disk in front of 93% HEU) now fits as Obj 1
 pure U-238 and Obj 2 pure U-235 - chi2 1142 for 582 dof, against 2260 for 580 for the old 31%-enriched Obj 1,
 whose uncertainty spanned the whole feasible range.  The CZT value had already moved before (0.106 at
 upgrade/Wt4 35a261b1, against 0.038 recorded).

 Re-recorded 2026-11-27 for "HPGe U (120-1001 keV)" and "CZT-std U (130-1010 keV)" when auto-simplify was
 turned off in the U presets (U235 0.2046 -> 0.2057, with its uncertainty 0.0072 -> 0.0212; CZT 0.03808 ->
 0.03805, the CZT value having drifted from the recorded 0.0406 before that).  "HPGe U (63-205 keV)" gives the
 same mass fractions either way.

 Re-recorded 2026-12-06 for "HPGe U (120-1001 keV)" and "CZT-std U (130-1010 keV)" when SandiaDecay's U-235
 163.357 keV line went from 5.08 % to 4.93 % (the old value was the 163.1 + 163.4 keV doublet, so Th-231's
 163.105 keV line was counted twice): U235 0.2057 -> 0.1983 (0.4 sigma), CZT 0.0381 -> 0.0418 (the CBNM-446
 standard is 4.46 %).  "HPGe U (63-205 keV)" moved 0.04459 -> 0.04455. */
const map<string,vector<pair<string,double>>> sm_expected_mass_fractions = {
  { "CZT-std U (130-1010 keV)", { {"U235", 0.041764357131616137}, {"U238", 0.95823564286838392} } },
  { "HPGe Pu (120-420 keV)", { {"Pu238", 9.293840998526055e-05}, {"Pu239", 0.923192306971821}, {"Pu240", 0.06353425238470363}, {"Pu241", 0.0004909319216582095} } },
  { "HPGe Pu (120-780 keV)", { {"Pu239", 0.9224852766592837}, {"Pu240", 0.06422638546895362}, {"Pu241", 0.0004903886706477549}, {"Pu238", 7.552428048979734e-05} } },
  // Recorded 2026-12-17, after the solver stopped fitting age from these ROIs (only Am241 lines change with
  //  age there, which is degenerate with the Pu241 activity), so the preset's 12.28 y age is used.
  { "HPGe Pu (610-775 keV)", { {"Pu239", 0.92250875276722755}, {"Pu240", 0.061428950456613479}, {"Pu241", 0.0032665811408117383}, {"Pu238", 9.6123597572858209e-05} } },
  { "HPGe U (120-1001 keV)", { {"U235", 0.19834651375721429}, {"U238", 0.80149966926375449}, {"U234", 0.00015381697854737058}, {"U232", 4.8390083873516005e-13} } },
  { "HPGe U (63-205 keV)", { {"U235", 0.044590382732383596}, {"U238", 0.95504163320694813}, {"U234", 0.0003688347720086629} } },
};


/** Presets whose test spectrum is a simulation of what they model, checked against the simulation's truth
 (within 2 sigma) rather than against a recorded value.  "Multi-enrich U - back higher" on
 multicurve/easy_two_disk_fore.n42 (a 1 mm DU disk in front of a 3 mm 93.3% HEU disk; truth from the harness
 named in test_data/multicurve/README.md): its first curve, "Inner", is the back disk.  Its U234 (weak lines;
 fit to ~0 against a true 0.9%) and U232 (an uncertainty far below the model error) are not checked.
 */
const map<string,pair<string,vector<pair<string,double>>>> sm_truth_mass_fractions = {
  { "Multi-enrich U - back higher", { "Inner", { {"U235", 0.933}, {"U238", 0.058} } } }
};


/** Presets run on a test spectrum their model does not describe - both on the stacked two-disk spectrum, which
 only "Multi-enrich U - back higher" models ("HPGe multiple U objects" models objects side by side; "front
 higher" the higher enrichment in front).  They still exercise the tool, and the paths a degenerate fit takes
 (bound-pinned values, curves the data does not separate), but their values come from one of several
 near-equal wrong basins and move with unrelated changes - so only their sanity is checked.
 */
const set<string> sm_mismatched_presets = { "HPGe multiple U objects", "Multi-enrich U - front higher" };


/** The mass-fraction constraint bounds of a shipped preset, by nuclide symbol: a fraction the fit pins at
 one is reported as that bound, exactly, with however many digits it was written with. */
map<string,vector<double>> presetMassFractionBounds( const string &preset )
{
  const string path = SpecUtils::append_path( SpecUtils::append_path( InterSpec::staticDataDirectory(), "rel_act" ),
                                              preset + ".xml" );
  vector<char> data;
  SpecUtils::load_file_data( path.c_str(), data );
  BOOST_REQUIRE_MESSAGE( !data.empty(), "Could not read '" << path << "'" );

  rapidxml::xml_document<char> doc;
  doc.parse<rapidxml::parse_normalize_whitespace | rapidxml::parse_trim_whitespace>( data.data() );
  const rapidxml::xml_node<char> * const base_node = doc.first_node( "RelActCalcAuto" );
  BOOST_REQUIRE( base_node );

  RelActCalcAuto::RelActAutoGuiState state;
  state.deSerialize( base_node );

  map<string,vector<double>> bounds;
  for( const RelActCalcAuto::RelEffCurveInput &curve : state.options.rel_eff_curves )
  {
    for( const RelActCalcAuto::RelEffCurveInput::MassFractionConstraint &constraint : curve.mass_fraction_constraints )
    {
      if( !constraint.nuclide )
        continue;
      bounds[constraint.nuclide->symbol].push_back( constraint.lower_mass_fraction );
      bounds[constraint.nuclide->symbol].push_back( constraint.upper_mass_fraction );
    }
  }
  return bounds;
}//presetMassFractionBounds(...)


void checkShippedPresetResult( const string &preset, const string &detail = "" )
{
  const ShippedPresetCase &c = shippedPresetCase( preset );
  const json result = runShippedPreset( c, detail );

  BOOST_REQUIRE_MESSAGE( result.value( "success", false ), "'" << preset << "' failed: " << result.dump().substr(0,2000) );

  const size_t num_chars = result.dump().size();
  cout << "Preset '" << preset << "': perform_isotopics_calculation result is " << num_chars << " characters" << endl;
  BOOST_CHECK_MESSAGE( num_chars < sm_max_isotopics_result_chars,
                       "Result for '" << preset << "' is " << num_chars << " characters (limit "
                       << sm_max_isotopics_result_chars << ")" );

  // Every fitted U or Pu isotope must still have its mass fraction, with either a usable uncertainty or
  //  the reason there is none (other nuclides, like a Cs137 interference, may have no mass fraction).
  BOOST_REQUIRE( result.contains( "isotopics" ) && result["isotopics"].is_array() );
  BOOST_REQUIRE( !result["isotopics"].empty() );
  size_t num_mass_fractions = 0;
  for( const json &nuc : result["isotopics"] )
  {
    BOOST_REQUIRE( nuc.contains( "nuclide" ) );
    const string nuclide = nuc["nuclide"].get<string>();
    const bool is_actinide = SpecUtils::istarts_with( nuclide, "U2" ) || SpecUtils::istarts_with( nuclide, "Pu2" );
    BOOST_CHECK_MESSAGE( nuc.contains( "mass_fraction" ) || (!is_actinide && nuc.contains( "mass_fraction_error" )),
                         "No mass fraction for " << nuclide );
    if( nuc.contains( "mass_fraction" ) )
    {
      num_mass_fractions += 1;
      BOOST_CHECK( nuc.contains( "mass_fraction_uncert" ) || nuc.contains( "mass_fraction_covariance_quality" ) );
    }
  }
  BOOST_CHECK_MESSAGE( num_mass_fractions > 0, "No mass fractions for '" << preset << "'" );

  // ...reported at full precision: a change to the result's formatting that rounded them would show as few
  //  significant digits (JSON numbers are written in their shortest exact form).  An exact 0 or 1 - a fraction
  //  at its bound - has one, and a fraction pinned at a preset's mass-fraction constraint has that bound's digits.
  const map<string,vector<double>> constraint_bounds = presetMassFractionBounds( preset );
  const auto significant_digits = []( const string &number ) -> size_t {
    size_t num = 0;
    bool leading = true;
    for( const char c : number )
    {
      if( (c == 'e') || (c == 'E') )
        break;
      if( !isdigit( static_cast<unsigned char>(c) ) || (leading && (c == '0')) )
        continue;
      leading = false;
      ++num;
    }
    return num;
  };//significant_digits
  for( const json &nuc : result["isotopics"] )
  {
    if( !nuc.contains( "mass_fraction" ) )
      continue;
    const double value = nuc["mass_fraction"].get<double>();
    const auto bounds_pos = constraint_bounds.find( nuc.value( "nuclide", string() ) );
    const bool at_constraint = (bounds_pos != end(constraint_bounds))
                               && (std::find( begin(bounds_pos->second), end(bounds_pos->second), value ) != end(bounds_pos->second));
    if( (value != 0.0) && (value != 1.0) && !at_constraint )
      BOOST_CHECK_MESSAGE( significant_digits( nuc["mass_fraction"].dump() ) >= 10,
                           preset << " " << nuc.value( "nuclide", string() ) << " mass fraction is reported as "
                           << nuc["mass_fraction"].dump() << " - not at full precision" );
  }

  // A nuclide's mass fraction and its uncertainty (0 if none is reported).
  const auto mass_fraction = [&result, &preset]( const string &nuclide ) -> pair<double,double> {
    const auto nuc_pos = std::find_if( begin(result["isotopics"]), end(result["isotopics"]), [&nuclide]( const json &nuc ){
      return nuc.value( "nuclide", string() ) == nuclide;
    } );
    BOOST_REQUIRE_MESSAGE( nuc_pos != end(result["isotopics"]), "No " << nuclide << " in result for '" << preset << "'" );
    BOOST_REQUIRE( nuc_pos->contains( "mass_fraction" ) );
    const auto uncert_pos = nuc_pos->find( "mass_fraction_uncert" );
    const double uncert = ((uncert_pos != nuc_pos->end()) && uncert_pos->is_number()) ? uncert_pos->get<double>() : 0.0;
    return { (*nuc_pos)["mass_fraction"].get<double>(), uncert };
  };

  const auto truth_pos = sm_truth_mass_fractions.find( preset );
  const auto expected_pos = sm_expected_mass_fractions.find( preset );
  if( sm_mismatched_presets.count( preset ) )
  {
    // Only sanity: each fraction is a fraction, and together they make up the whole.
    double sum = 0.0;
    for( const json &nuc : result["isotopics"] )
    {
      if( !nuc.contains( "mass_fraction" ) )
        continue;
      const double value = nuc["mass_fraction"].get<double>();
      BOOST_CHECK_MESSAGE( (value >= 0.0) && (value <= 1.0), preset << " " << nuc.value( "nuclide", string() )
                           << " mass fraction " << value << " is not in [0, 1]" );
      sum += value;
    }
    BOOST_CHECK_MESSAGE( fabs( sum - 1.0 ) < 1.0E-6, preset << " mass fractions sum to " << sum );
  }else if( truth_pos != end(sm_truth_mass_fractions) )
  {
    // Against the truth: within 2 sigma.
    BOOST_REQUIRE( !result["rel_eff_curves"].empty() );
    BOOST_CHECK_EQUAL( result["rel_eff_curves"][0].value( "name", string() ), truth_pos->second.first );
    for( const pair<string,double> &truth : truth_pos->second.second )
    {
      const pair<double,double> frac = mass_fraction( truth.first );
      // A real uncertainty: one so large that any answer is within it would make the check vacuous.
      BOOST_CHECK_MESSAGE( (frac.second > 0.0) && (frac.second < 0.05),
                           preset << " " << truth.first << " mass-fraction uncertainty " << frac.second
                           << " is not a usable one" );
      BOOST_CHECK_MESSAGE( fabs( frac.first - truth.second ) <= 2.0*frac.second,
                           preset << " " << truth.first << " mass fraction " << frac.first << " +- " << frac.second
                           << " is not within 2 sigma of the truth, " << truth.second );
    }
  }else
  {
    // Against the recorded values.  The tool is still being worked on, so they may move by 2%, or by a tenth of
    //  their uncertainty where that is more (e.g., a fraction at or near zero).
    BOOST_REQUIRE_MESSAGE( expected_pos != end(sm_expected_mass_fractions), "No recorded values for '" << preset << "'" );
    for( const pair<string,double> &expected : expected_pos->second )
    {
      const pair<double,double> frac = mass_fraction( expected.first );
      const double tolerance = std::max( 0.02*fabs( expected.second ), 0.1*frac.second );
      BOOST_CHECK_MESSAGE( fabs( frac.first - expected.second ) <= tolerance,
                           preset << " " << expected.first << " mass fraction " << frac.first << " (+- " << frac.second
                           << ") != expected " << expected.second << " (tolerance " << tolerance << ")" );
    }
  }//if( mismatched ) / else if( against the truth ) / else

  // The fitted curve parameters are reported, one entry per curve
  BOOST_REQUIRE( result.contains( "rel_eff_curves" ) && result["rel_eff_curves"].is_array() );
  BOOST_CHECK( !result["rel_eff_curves"].empty() );
  for( const json &curve : result["rel_eff_curves"] )
  {
    BOOST_CHECK( curve.contains( "form" ) );
    if( curve.contains( "self_attenuation" ) )
      BOOST_CHECK( curve["self_attenuation"].contains( "areal_density_g_cm2" ) );
  }

  // Each fit ROI gives its part of the data chi2; together they make up the overall chi2.
  BOOST_REQUIRE( result.contains( "quality" ) && result.contains( "roi_info" ) );
  const json &roi_info = result["roi_info"];
  BOOST_REQUIRE( roi_info.contains( "rois" ) && !roi_info["rois"].empty() );
  // Only "full" detail lists each ROI's peaks
  const bool full_detail = roi_info.contains( "peak_columns" );
  double sum_roi_chi2 = 0.0;
  for( const json &roi : roi_info["rois"] )
  {
    BOOST_REQUIRE( roi.contains( "chi2" ) && roi.contains( "chi2_per_channel" ) );
    sum_roi_chi2 += roi["chi2"].get<double>();
    BOOST_REQUIRE_EQUAL( roi.contains( "peaks" ), full_detail );
    if( full_detail )
    {
      for( const json &peak : roi["peaks"] )
        BOOST_CHECK_EQUAL( peak.size(), roi_info["peak_columns"].size() );
    }
  }
  const double chi2 = result["quality"]["chi2"].get<double>();
  BOOST_CHECK_MESSAGE( fabs( sum_roi_chi2 - chi2 ) <= 1.0E-3*chi2,
                       "Per-ROI chi2 sum to " << sum_roi_chi2 << ", but overall chi2 is " << chi2 );

  // Observed efficiencies are rows of the given columns
  BOOST_REQUIRE( result.contains( "observed_efficiencies" ) );
  const json &obs_eff = result["observed_efficiencies"];
  BOOST_REQUIRE( obs_eff.contains( "columns" ) );
  vector<json> obs_eff_rows;
  if( obs_eff.contains( "rows" ) )
    obs_eff_rows.push_back( obs_eff["rows"] );
  else if( obs_eff.contains( "rows_by_curve" ) )
    obs_eff_rows = obs_eff["rows_by_curve"].get<vector<json>>();
  BOOST_CHECK( !obs_eff_rows.empty() );
  for( const json &rows : obs_eff_rows )
  {
    for( const json &row : rows )
      BOOST_CHECK_EQUAL( row.size(), obs_eff["columns"].size() );
  }
  const json &columns = obs_eff["columns"];
  BOOST_CHECK_EQUAL( std::find( begin(columns), end(columns), json("fit_amplitude") ) != end(columns), full_detail );
}//checkShippedPresetResult(...)
}//namespace


BOOST_AUTO_TEST_CASE( test_shippedIsotopicsPresetsAllTested )
{
  set_data_dir();
  const string rel_act_dir = SpecUtils::append_path( InterSpec::staticDataDirectory(), "rel_act" );
  const vector<string> files = SpecUtils::ls_files_in_directory( rel_act_dir, ".xml" );
  BOOST_REQUIRE( !files.empty() );
  for( const string &file : files )
  {
    const string preset = SpecUtils::filename( file ).substr( 0, SpecUtils::filename( file ).size() - 4 );
    BOOST_CHECK_NO_THROW( shippedPresetCase( preset ) );
  }
}


BOOST_AUTO_TEST_CASE( test_isotopicsResult_HPGe_U ) { checkShippedPresetResult( "HPGe U (120-1001 keV)" ); }
BOOST_AUTO_TEST_CASE( test_isotopicsResult_HPGe_U_63_205 ) { checkShippedPresetResult( "HPGe U (63-205 keV)" ); }
BOOST_AUTO_TEST_CASE( test_isotopicsResult_CZT_U ) { checkShippedPresetResult( "CZT-std U (130-1010 keV)" ); }
BOOST_AUTO_TEST_CASE( test_isotopicsResult_HPGe_Pu_120_420 ) { checkShippedPresetResult( "HPGe Pu (120-420 keV)" ); }
BOOST_AUTO_TEST_CASE( test_isotopicsResult_HPGe_Pu_120_780 ) { checkShippedPresetResult( "HPGe Pu (120-780 keV)" ); }
BOOST_AUTO_TEST_CASE( test_isotopicsResult_HPGe_Pu_610_775 ) { checkShippedPresetResult( "HPGe Pu (610-775 keV)" ); }
BOOST_AUTO_TEST_CASE( test_isotopicsResult_HPGe_multiple_U ) { checkShippedPresetResult( "HPGe multiple U objects" ); }
BOOST_AUTO_TEST_CASE( test_isotopicsResult_MultiEnrich_back ) { checkShippedPresetResult( "Multi-enrich U - back higher" ); }
BOOST_AUTO_TEST_CASE( test_isotopicsResult_MultiEnrich_front ) { checkShippedPresetResult( "Multi-enrich U - front higher" ); }
BOOST_AUTO_TEST_CASE( test_isotopicsResult_FullDetail ) { checkShippedPresetResult( "HPGe Pu (610-775 keV)", "full" ); }


// `get_isotopics_config` must report areal densities in g/cm2 - the units the tools take them in - so
//  a reported value can be passed back unchanged.
BOOST_AUTO_TEST_CASE( test_isotopicsConfig_ArealDensityInGramsPerCm2 )
{
  InterSpecTestFixture fixture;
  const LlmTools::ToolRegistry &registry = fixture.llmToolRegistry();
  BOOST_REQUIRE_NO_THROW( registry.executeTool( "load_isotopics_preset", json{ {"preset", "HPGe U (120-1001 keV)"} }, fixture.m_interspec ) );

  json config;
  BOOST_REQUIRE_NO_THROW( config = registry.executeTool( "get_isotopics_config", json::object(), fixture.m_interspec ) );
  BOOST_REQUIRE( config.contains( "rel_eff_curve" ) );
  const json &curve = config["rel_eff_curve"];
  BOOST_REQUIRE( curve.contains( "self_attenuation" ) && curve.contains( "external_attenuation" ) );

  // The preset gives 1.25 g/cm2 for both the self-attenuator and the external Fe shield
  const json self_atten = curve["self_attenuation"];
  BOOST_CHECK_CLOSE( self_atten.at( "areal_density" ).get<double>(), 1.25, 1.0E-6 );
  BOOST_CHECK_CLOSE( curve["external_attenuation"].at( 0 ).at( "areal_density" ).get<double>(), 1.25, 1.0E-6 );

  json modify_result;
  BOOST_REQUIRE_NO_THROW( modify_result = registry.executeTool( "modify_isotopics_curve_settings",
                                             json{ {"self_attenuation", self_atten} }, fixture.m_interspec ) );
  BOOST_CHECK_MESSAGE( modify_result.value( "success", true ), modify_result.dump() );

  BOOST_REQUIRE_NO_THROW( config = registry.executeTool( "get_isotopics_config", json::object(), fixture.m_interspec ) );
  BOOST_CHECK_CLOSE( config["rel_eff_curve"]["self_attenuation"].at( "areal_density" ).get<double>(), 1.25, 1.0E-6 );

  // An invalid `detail` is rejected before any solve is started
  BOOST_CHECK_THROW( registry.executeTool( "perform_isotopics_calculation", json{ {"detail", "everything"} }, fixture.m_interspec ),
                     std::exception );
}


// The FWHM form `get_isotopics_config` reports must be one the tools advertise and accept.
BOOST_AUTO_TEST_CASE( test_isotopicsConfig_FwhmFormRoundTrips )
{
  InterSpecTestFixture fixture;
  const LlmTools::ToolRegistry &registry = fixture.llmToolRegistry();
  BOOST_REQUIRE_NO_THROW( registry.executeTool( "load_isotopics_preset", json{ {"preset", "HPGe U (120-1001 keV)"} }, fixture.m_interspec ) );

  json config;
  BOOST_REQUIRE_NO_THROW( config = registry.executeTool( "get_isotopics_config", json::object(), fixture.m_interspec ) );
  const string fwhm_form = config.at( "fwhm_form" ).get<string>();

  json schema;
  BOOST_REQUIRE_NO_THROW( schema = registry.executeTool( "get_isotopics_config_schema", json::object(), fixture.m_interspec ) );
  bool in_schema = false;
  for( const json &form : schema.at( "fwhm_forms" ) )
    in_schema = in_schema || (form.at( "value" ).get<string>() == fwhm_form);
  BOOST_CHECK_MESSAGE( in_schema, "fwhm_form '" << fwhm_form << "' is not in get_isotopics_config_schema" );

  const LlmTools::SharedTool * const tool = registry.getTool( "modify_isotopics_options" );
  BOOST_REQUIRE( tool );
  const json &fwhm_enum = tool->parameters_schema.at( "properties" ).at( "fwhm_form" ).at( "enum" );
  BOOST_CHECK_MESSAGE( std::find( begin(fwhm_enum), end(fwhm_enum), json(fwhm_form) ) != end(fwhm_enum),
                       "fwhm_form '" << fwhm_form << "' is not in modify_isotopics_options' enum" );

  // Both the reported name and the "Polynomial_N" alias are accepted
  for( const pair<string,string> &input_expected : vector<pair<string,string>>{ {"Polynomial_3", "Berstein_3"}, {fwhm_form, fwhm_form} } )
  {
    json modify_result;
    BOOST_REQUIRE_NO_THROW( modify_result = registry.executeTool( "modify_isotopics_options",
                                               json{ {"fwhm_form", input_expected.first} }, fixture.m_interspec ) );
    BOOST_CHECK_MESSAGE( modify_result.value( "success", true ), modify_result.dump() );
    BOOST_REQUIRE_NO_THROW( config = registry.executeTool( "get_isotopics_config", json::object(), fixture.m_interspec ) );
    BOOST_CHECK_EQUAL( config.at( "fwhm_form" ).get<string>(), input_expected.second );
  }
}


// Every material a shipped preset uses must be listed by `get_materials` (elements are given by symbol).
BOOST_AUTO_TEST_CASE( test_getMaterials_IncludesPresetMaterials )
{
  InterSpecTestFixture fixture;
  const LlmTools::ToolRegistry &registry = fixture.llmToolRegistry();

  json materials_result;
  BOOST_REQUIRE_NO_THROW( materials_result = registry.executeTool( "get_materials", json::object(), fixture.m_interspec ) );
  const json &materials = materials_result.at( "materials" );

  const SandiaDecay::SandiaDecayDataBase * const db = DecayDataBaseServer::database();
  BOOST_REQUIRE( db );

  const string rel_act_dir = SpecUtils::append_path( InterSpec::staticDataDirectory(), "rel_act" );
  size_t num_checked = 0;
  for( const string &file : SpecUtils::ls_files_in_directory( rel_act_dir, ".xml" ) )
  {
    const string filename = SpecUtils::filename( file );
    const string preset = filename.substr( 0, filename.size() - 4 );
    BOOST_REQUIRE_NO_THROW( registry.executeTool( "load_isotopics_preset", json{ {"preset", preset} }, fixture.m_interspec ) );

    json config;
    BOOST_REQUIRE_NO_THROW( config = registry.executeTool( "get_isotopics_config", json::object(), fixture.m_interspec ) );

    vector<json> curves;
    if( config.contains( "rel_eff_curve" ) )
      curves.push_back( config["rel_eff_curve"] );
    if( config.contains( "rel_eff_curves" ) )
      curves = config["rel_eff_curves"].get<vector<json>>();

    for( const json &curve : curves )
    {
      vector<json> shields;
      if( curve.contains( "self_attenuation" ) )
        shields.push_back( curve["self_attenuation"] );
      if( curve.contains( "external_attenuation" ) )
      {
        for( const json &shield : curve["external_attenuation"] )
          shields.push_back( shield );
      }

      for( const json &shield : shields )
      {
        if( !shield.contains( "material" ) )
          continue;
        const string material = shield["material"].get<string>();
        const bool is_listed = (std::find( begin(materials), end(materials), json(material) ) != end(materials));
        // Element entries, like "Fe (iron)", are specified by symbol
        const bool is_element = (material.find( " (" ) != string::npos) && db->element( material.substr( 0, material.find( " (" ) ) );
        BOOST_CHECK_MESSAGE( is_listed || is_element, "Preset '" << preset << "' uses material '" << material
                             << "', which get_materials does not list" );
        num_checked += 1;
      }//for( const json &shield : shields )
    }//for( const json &curve : curves )
  }//for( loop over preset files )

  BOOST_CHECK( num_checked > 0 );
}


// The thickness of a shielding needs a unit; true and false, and the values from a fixed list, may be written in any way that is clear.
BOOST_AUTO_TEST_CASE( test_isotopicsUnitsAndSpellings )
{
  InterSpecTestFixture fixture;
  const LlmTools::ToolRegistry &registry = fixture.llmToolRegistry();
  BOOST_REQUIRE_NO_THROW( registry.executeTool( "reset_isotopics_config", json::object(), fixture.m_interspec ) );
  BOOST_REQUIRE_NO_THROW( registry.executeTool( "modify_isotopics_nuclides",
                      json::parse( R"({"action":"add","nuclides":[{"name":"U235","age":"20 years"},{"name":"U238","age":"20 years"}]})" ), fixture.m_interspec ) );
  BOOST_REQUIRE_NO_THROW( registry.executeTool( "modify_isotopics_curve_settings", {{"rel_eff_eqn_type", "FramPhysicalModel"}}, fixture.m_interspec ) );

  // The error of a call; empty if it worked
  const auto refusal = [&]( const string &tool, const json &params ) -> string {
    string error;
    try
    {
      registry.executeTool( tool, params, fixture.m_interspec );
    }catch( std::exception &e )
    {
      error = e.what();
    }
    BOOST_TEST_MESSAGE( tool << " " << params.dump() << " -> " << (error.empty() ? string("taken") : error) );
    return error;
  };//refusal
  const auto config = [&]() -> json {
    return registry.executeTool( "get_isotopics_config", json::object(), fixture.m_interspec );
  };

  // The thickness
  for( const string field : { "external_attenuation", "self_attenuation" } )
  {
    json layer = {{"material", "Uranium"}, {"thickness", "2 mm"}};
    BOOST_CHECK_EQUAL( refusal( "modify_isotopics_curve_settings", {{field, layer}} ), "" );
    const json before = config();
    for( const json &value : { json(2), json(0.5), json("2"), json(" 0.5 ") } )
    {
      layer["thickness"] = value;
      const string error = refusal( "modify_isotopics_curve_settings", {{field, layer}} );
      BOOST_CHECK_MESSAGE( SpecUtils::icontains( error, "unit" ) && SpecUtils::contains( error, "thickness" ), value.dump() << " gives '" << error << "'" );
    }
    BOOST_CHECK( config() == before );
    BOOST_CHECK_EQUAL( refusal( "modify_isotopics_curve_settings", {{field, {{"material", "Uranium"}, {"areal_density", 3.8}}}} ), "" );
  }

  // True and false
  const vector<json> yes_values = { "True", " yes ", "Y", "on", "enabled", "1", 1, "\"true\"" };
  const vector<json> no_values = { "False", "no ", "n", "OFF", "disabled", "0", 0, "'false'" };
  const auto check_boolean = [&]( const string &tool, const json &params, const string &pointer ){
    const auto with = [&]( const json &value ) -> json {
      json answer = params;
      answer[json::json_pointer( pointer )] = value;
      return answer;
    };
    BOOST_TEST_CONTEXT( tool << " " << pointer )
    {
      for( const bool wanted : { true, false } )
      {
        BOOST_CHECK_EQUAL( refusal( tool, with( wanted ) ), "" );
        const json expected = config();
        for( const json &value : (wanted ? yes_values : no_values) )
        {
          BOOST_CHECK_EQUAL( refusal( tool, with( !wanted ) ), "" );
          BOOST_CHECK_EQUAL( refusal( tool, with( value ) ), "" );
          BOOST_CHECK_MESSAGE( config() == expected, value.dump() << " is not " << wanted );
        }
      }
      for( const json &value : vector<json>{ "maybe", 2, "2", 0.5 } )
        BOOST_CHECK( SpecUtils::contains( refusal( tool, with( value ) ), pointer.c_str() + pointer.rfind( '/' ) + 1 ) );
    }
  };//check_boolean

  const json iron = {{"material", "Iron"}, {"thickness", "2 mm"}};
  check_boolean( "modify_isotopics_curve_settings", json::object(), "/nucs_of_el_same_age" );
  check_boolean( "modify_isotopics_curve_settings", json::object(), "/use_hoerl" );
  check_boolean( "modify_isotopics_curve_settings", {{"external_attenuation", json::array( {iron} )}}, "/external_attenuation/0/fit_areal_density" );
  check_boolean( "modify_isotopics_options", json::object(), "/show_ref_lines" );
  check_boolean( "modify_isotopics_options", json::object(), "/background_subtract" );
  const json u235 = {{"name", "U235"}};
  check_boolean( "modify_isotopics_nuclides", {{"action", "update"}, {"nuclides", json::array( {u235} )}}, "/nuclides/0/fit_age" );

  // Values from a list
  const auto check_listed = [&]( const string &tool, const string &field, const string &other, const string &value,
                                 const vector<string> &same, const vector<string> &refused ){
    BOOST_TEST_CONTEXT( tool << " " << field )
    {
      BOOST_CHECK_EQUAL( refusal( tool, {{field, value}} ), "" );
      const json expected = config();
      for( const string &given : same )
      {
        BOOST_CHECK_EQUAL( refusal( tool, {{field, other}} ), "" );
        BOOST_CHECK_EQUAL( refusal( tool, {{field, given}} ), "" );
        BOOST_CHECK_MESSAGE( config() == expected, "'" << given << "' is not '" << value << "'" );
      }
      for( const string &given : refused )
        BOOST_CHECK_MESSAGE( !refusal( tool, {{field, given}} ).empty(), "'" << given << "' is taken" );
    }
  };//check_listed
  check_listed( "modify_isotopics_options", "energy_cal_type", "NoFit", "LinearFit", { "linearfit", " LINEARFIT " }, { "Linear", "fit" } );
  check_listed( "modify_isotopics_options", "fwhm_form", "Gadras", "Berstein_3", { "berstein_3", "Berstein 3", "BERSTEIN-3" }, { "Berstein", "Berstein_33" } );
  check_listed( "modify_isotopics_options", "skew_type", "NoSkew", "GaussExp", { "gaussexp", " GaussExp " }, { "Gauss" } );
  check_listed( "modify_isotopics_curve_settings", "rel_eff_eqn_type", "LnX", "LnY", { "lny", " LNY " }, { "Ln" } );
  for( const string action : { "Update", " UPDATE " } )
    BOOST_CHECK_EQUAL( refusal( "modify_isotopics_nuclides", {{"action", action}, {"nuclides", json::array( {u235} )}} ), "" );
  BOOST_CHECK( !refusal( "modify_isotopics_nuclides", {{"action", "up"}, {"nuclides", json::array( {u235} )}} ).empty() );
}//test_isotopicsUnitsAndSpellings
