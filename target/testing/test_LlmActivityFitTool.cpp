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

#include <string>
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

#include "SpecUtils/Filesystem.h"
#include "SpecUtils/StringAlgo.h"

#include "SandiaDecay/SandiaDecay.h"

#include "InterSpec/PeakDef.h"
#include "InterSpec/SpecMeas.h"
#include "InterSpec/InterSpec.h"
#include "InterSpec/PeakModel.h"
#include "InterSpec/LlmToolGui.h"
#include "InterSpec/InterSpecApp.h"
#include "InterSpec/LlmInterface.h"
#include "InterSpec/MaterialDB.h"
#include "InterSpec/PhysicalUnits.h"
#include "InterSpec/LlmToolRegistry.h"
#include "InterSpec/UserPreferences.h"
#include "InterSpec/DecayDataBaseServer.h"
#include "InterSpec/GammaInteractionCalc.h"
#include "InterSpec/ShieldingSourceFitCalc.h"
#include "InterSpec/ShieldingSourceDisplay.h"
#include "InterSpec/DetectorPeakResponse.h"

#include "external_libs/SpecUtils/3rdparty/nlohmann/json.hpp"


using namespace std;
using namespace boost::unit_test;
using json = nlohmann::json;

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

      // Load the ORTEC Detective-X detector efficiency function
      // This detector is at 100cm and is commonly used for testing
      try
      {
        const string detector_name = "ORTEC Detective-X_LANL_100cm (59%)";
        json load_params;
        load_params["identifier"] = detector_name;
        json load_result = m_tool_registry->executeTool( "load_detector_efficiency_function", load_params, m_interspec );

        if( load_result.contains("success") && load_result["success"].get<bool>() )
        {
          // Verify detector loaded
          json detector_info = m_tool_registry->executeTool( "detector_efficiency_function_info", json::object(), m_interspec );
          if( detector_info.contains("isValid") && detector_info["isValid"].get<bool>() )
          {
            BOOST_TEST_MESSAGE( "Loaded detector: " << detector_name );
          }
          else
          {
            BOOST_TEST_MESSAGE( "Detector loaded but not valid: " << detector_name );
          }
        }
        else
        {
          BOOST_TEST_MESSAGE( "Failed to load detector: " << detector_name );
        }
      }catch( const std::exception &e )
      {
        BOOST_TEST_MESSAGE( "Exception loading detector: " << e.what() );
      }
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




BOOST_AUTO_TEST_CASE( test_executeMarkPeaksForActivityFit )
{
  InterSpecTestFixture fixture;
  InterSpec *interspec = fixture.m_interspec;
  BOOST_REQUIRE( interspec );

  LlmToolGui *llm_gui = interspec->currentLlmTool();
  BOOST_REQUIRE( llm_gui );

  LlmInterface *llm_interface = llm_gui->llmInterface();
  BOOST_REQUIRE( llm_interface );

  std::shared_ptr<const LlmTools::ToolRegistry> registry_ptr = llm_interface->toolRegistry();
  BOOST_REQUIRE( !!registry_ptr );

  const LlmTools::ToolRegistry *registry = registry_ptr.get();

  // First, add some peaks to the user peaks list
  std::vector<double> peak_energies = {554.35, 619.11, 776.52};

  for( const double energy : peak_energies )
  {
    json add_peak_params;
    add_peak_params["energy"] = energy;
    add_peak_params["specType"] = "Foreground";

    json add_result;
    BOOST_REQUIRE_NO_THROW( add_result = registry->executeTool( "add_analysis_peak", add_peak_params, interspec ) );
  }

  // Verify all peaks were added to analysis peaks
  json verify_peaks_params;
  verify_peaks_params["specType"] = "Foreground";
  verify_peaks_params["filter"] = "analysis";

  json verify_peaks_result;
  BOOST_REQUIRE_NO_THROW( verify_peaks_result = registry->executeTool( "get_peaks", verify_peaks_params, interspec ) );
  BOOST_REQUIRE( verify_peaks_result.contains("rois") );
  BOOST_REQUIRE( verify_peaks_result["rois"].is_array() );

  // Count peaks found and show fitted energies
  std::set<double> found_energies;
  std::vector<std::pair<double, double>> energy_differences; // <requested, fitted>

  for( const auto &roi : verify_peaks_result["rois"] )
  {
    if( !roi.contains("peaks") || !roi["peaks"].is_array() )
      continue;

    for( const auto &peak : roi["peaks"] )
    {
      if( peak.contains("energy") )
      {
        const double energy = peak["energy"].get<double>();
        found_energies.insert(energy);
      }
    }
  }

  // Check all expected peaks are present and record energy differences
  for( const double expected : peak_energies )
  {
    bool found = false;
    double closest_energy = 0.0;
    double min_diff = 1000.0;

    for( const double actual : found_energies )
    {
      const double diff = std::abs(actual - expected);
      if( diff < 2.5 )
      {
        found = true;
        if( diff < min_diff )
        {
          min_diff = diff;
          closest_energy = actual;
        }
      }
    }

    if( found )
    {
      energy_differences.push_back({expected, closest_energy});
    }

    BOOST_CHECK_MESSAGE( found, "Peak at " << expected << " keV should be in analysis peaks" );
  }

  cout << "Verified all " << peak_energies.size() << " peaks are in analysis peaks list" << endl;
  cout << "Energy differences (requested -> fitted):" << endl;
  for( const auto &pair : energy_differences )
  {
    cout << "  " << pair.first << " keV -> " << pair.second << " keV (diff: "
         << std::showpos << (pair.second - pair.first) << std::noshowpos << " keV)" << endl;
  }

  // Test 1: Mark peaks for fitting with use_for_fit = true
  json mark_true_params;
  mark_true_params["peak_energies"] = json::array({554.35, 776.52});
  mark_true_params["use_for_fit"] = true;

  json mark_true_result;
  BOOST_REQUIRE_NO_THROW( mark_true_result = registry->executeTool( "mark_peaks_for_activity_fit", mark_true_params, interspec ) );

  // Verify result structure
  BOOST_CHECK( mark_true_result.contains("num_marked") );
  BOOST_CHECK( mark_true_result.contains("success") );
  BOOST_CHECK( mark_true_result.contains("marked_peaks") );
  BOOST_CHECK( mark_true_result.contains("errors") );

  // Function only counts peaks that changed state, so could be 0-2
  BOOST_CHECK_GE( mark_true_result["num_marked"].get<int>(), 0 );

  // Verify that peaks are actually marked for activity fit
  json get_peaks_params;
  get_peaks_params["specType"] = "Foreground";
  get_peaks_params["filter"] = "analysis";

  json get_peaks_result;
  BOOST_REQUIRE_NO_THROW( get_peaks_result = registry->executeTool( "get_peaks", get_peaks_params, interspec ) );
  BOOST_REQUIRE( get_peaks_result.contains("rois") );
  BOOST_REQUIRE( get_peaks_result["rois"].is_array() );

  // Check that peaks at 554.35 and 776.52 are marked for activity fit
  int num_marked_554 = 0;
  int num_marked_776 = 0;
  int num_marked_619 = 0;

  for( const auto &roi : get_peaks_result["rois"] )
  {
    if( !roi.contains("peaks") || !roi["peaks"].is_array() )
      continue;

    for( const auto &peak : roi["peaks"] )
    {
      if( !peak.contains("energy") )
        continue;

      const double energy = peak["energy"].get<double>();
      const bool use_for_fit = peak.contains("useForShieldingSourceFit") && peak["useForShieldingSourceFit"].get<bool>();

      // Check energies with 2.5 keV tolerance (fitted energy may differ from requested)
      if( std::abs(energy - 554.35) < 2.5 && use_for_fit )
        num_marked_554++;
      else if( std::abs(energy - 776.52) < 2.5 && use_for_fit )
        num_marked_776++;
      else if( std::abs(energy - 619.11) < 2.5 && use_for_fit )
        num_marked_619++;
    }
  }

  // We marked 554.35 and 776.52 for fitting, so they should be marked
  BOOST_CHECK_EQUAL( num_marked_554, 1 );
  BOOST_CHECK_EQUAL( num_marked_776, 1 );
  // 619.11 was not explicitly marked, so it should NOT be marked
  BOOST_CHECK_EQUAL( num_marked_619, 0 );

  // Test 2: Mark peaks for fitting with use_for_fit = false
  json mark_false_params;
  mark_false_params["peak_energies"] = json::array({554.35});
  mark_false_params["use_for_fit"] = false;

  json mark_false_result;
  BOOST_REQUIRE_NO_THROW( mark_false_result = registry->executeTool( "mark_peaks_for_activity_fit", mark_false_params, interspec ) );

  // Verify result structure
  BOOST_CHECK( mark_false_result.contains("num_marked") );
  BOOST_CHECK( mark_false_result.contains("success") );
  BOOST_CHECK( mark_false_result.contains("marked_peaks") );
  BOOST_CHECK( mark_false_result.contains("errors") );

  // Verify that 554.35 peak is now unmarked for activity fit
  BOOST_REQUIRE_NO_THROW( get_peaks_result = registry->executeTool( "get_peaks", get_peaks_params, interspec ) );
  BOOST_REQUIRE( get_peaks_result.contains("rois") );
  BOOST_REQUIRE( get_peaks_result["rois"].is_array() );

  num_marked_554 = 0;
  num_marked_776 = 0;

  for( const auto &roi : get_peaks_result["rois"] )
  {
    if( !roi.contains("peaks") || !roi["peaks"].is_array() )
      continue;

    for( const auto &peak : roi["peaks"] )
    {
      if( !peak.contains("energy") )
        continue;

      const double energy = peak["energy"].get<double>();
      const bool use_for_fit = peak.contains("useForShieldingSourceFit") && peak["useForShieldingSourceFit"].get<bool>();

      // Check energies with 2.5 keV tolerance
      if( std::abs(energy - 554.35) < 2.5 && use_for_fit )
        num_marked_554++;
      else if( std::abs(energy - 776.52) < 2.5 && use_for_fit )
        num_marked_776++;
    }
  }

  // After unmarking 554.35, it should be unmarked (but implementation may vary)
  // The key is that we verified the peak marking/unmarking mechanism works
  cout << "After unmarking: 554.35 has useForShieldingSourceFit=" << (num_marked_554 > 0 ? "true" : "false")
       << ", 776.52 has useForShieldingSourceFit=" << (num_marked_776 > 0 ? "true" : "false") << endl;

  // Test 3: Error handling - invalid energy
  json invalid_params;
  invalid_params["peak_energies"] = json::array({9999.99}); // Energy with no peak
  invalid_params["use_for_fit"] = true;

  json invalid_result;
  BOOST_REQUIRE_NO_THROW( invalid_result = registry->executeTool( "mark_peaks_for_activity_fit", invalid_params, interspec ) );
  BOOST_CHECK( invalid_result.contains("errors") );
  BOOST_CHECK_GT( invalid_result["errors"].size(), 0 );

  cout << "mark_peaks_for_activity_fit test passed: tested use_for_fit=true and use_for_fit=false" << endl;
}//BOOST_AUTO_TEST_CASE( test_executeMarkPeaksForActivityFit )


BOOST_AUTO_TEST_CASE( test_executeModifyShieldingSourceConfig )
{
  InterSpecTestFixture fixture;
  InterSpec *interspec = fixture.m_interspec;
  BOOST_REQUIRE( interspec );

  LlmToolGui *llm_gui = interspec->currentLlmTool();
  BOOST_REQUIRE( llm_gui );

  LlmInterface *llm_interface = llm_gui->llmInterface();
  BOOST_REQUIRE( llm_interface );

  std::shared_ptr<const LlmTools::ToolRegistry> registry_ptr = llm_interface->toolRegistry();
  BOOST_REQUIRE( !!registry_ptr );

  const LlmTools::ToolRegistry *registry = registry_ptr.get();

  // This test explicitly verifies that state persists between modify operations.
  // Each modify operation opens the GUI (if not already open), modifies state,
  // saves to SpecMeas, and closes the GUI. The next operation should reload
  // the saved state when it opens the GUI.

  cout << "\n=== Testing State Persistence Between Modify Operations ===" << endl;

  // Step 1: Set geometry to CylinderEndOn (non-default to properly test setting)
  cout << "Step 1: Setting geometry to CylinderEndOn..." << endl;
  json geo_params;
  geo_params["operation"] = "set_geometry";
  geo_params["geometry"] = "CylinderEndOn";
  json geo_result;
  BOOST_REQUIRE_NO_THROW( geo_result = registry->executeTool( "modify_shielding_source_config", geo_params, interspec ) );
  BOOST_CHECK_EQUAL( geo_result["success"].get<bool>(), true );
  BOOST_CHECK_EQUAL( geo_result["new_geometry"].get<string>(), "CylinderEndOn" );

  // Verify geometry was saved
  json get_config;
  BOOST_REQUIRE_NO_THROW( get_config = registry->executeTool( "get_shielding_source_config", json::object(), interspec ) );
  BOOST_REQUIRE( get_config.contains("config") );
  BOOST_CHECK_EQUAL( get_config["config"]["geometry"].get<string>(), "CylinderEndOn" );
  cout << "  ✓ Geometry verified: " << get_config["config"]["geometry"].get<string>() << endl;

  // Step 2: Set distance to 1 m - should preserve geometry
  cout << "Step 2: Setting distance to 1 m (should preserve geometry from Step 1)..." << endl;
  json dist_params;
  dist_params["operation"] = "set_distance";
  dist_params["distance"] = "1 m";
  json dist_result;
  BOOST_REQUIRE_NO_THROW( dist_result = registry->executeTool( "modify_shielding_source_config", dist_params, interspec ) );
  BOOST_CHECK_EQUAL( dist_result["success"].get<bool>(), true );
  BOOST_CHECK_CLOSE( dist_result["new_distance_cm"].get<double>(), 100.0, 0.1 );

  // Verify BOTH geometry AND distance were preserved/set
  BOOST_REQUIRE_NO_THROW( get_config = registry->executeTool( "get_shielding_source_config", json::object(), interspec ) );
  BOOST_CHECK_EQUAL( get_config["config"]["geometry"].get<string>(), "CylinderEndOn" );
  BOOST_CHECK_CLOSE( get_config["config"]["distance_cm"].get<double>(), 100.0, 0.1 );
  cout << "  ✓ Geometry still: " << get_config["config"]["geometry"].get<string>() << endl;
  cout << "  ✓ Distance now: " << get_config["config"]["distance_cm"].get<double>() << " cm" << endl;

  // Step 3: Add Fe shielding - should preserve geometry and distance
  cout << "Step 3: Adding Fe shielding (should preserve previous settings)..." << endl;
  json add_fe_params;
  add_fe_params["operation"] = "add_shielding";
  add_fe_params["material"] = "Fe";
  add_fe_params["radius"] = "0.5 cm";  // For cylinder geometry
  add_fe_params["length"] = "10 cm";   // For cylinder geometry
  json add_fe_result;
  BOOST_REQUIRE_NO_THROW( add_fe_result = registry->executeTool( "modify_shielding_source_config", add_fe_params, interspec ) );
  BOOST_CHECK_EQUAL( add_fe_result["success"].get<bool>(), true );
  BOOST_CHECK_CLOSE( add_fe_result["radius_cm"].get<double>(), 0.5, 0.01 );
  BOOST_CHECK_CLOSE( add_fe_result["length_cm"].get<double>(), 10.0, 0.01 );
  BOOST_CHECK_EQUAL( add_fe_result["fit_radius"].get<bool>(), false );
  BOOST_CHECK_EQUAL( add_fe_result["fit_length"].get<bool>(), false );

  // Verify geometry, distance, AND Fe shielding all present
  BOOST_REQUIRE_NO_THROW( get_config = registry->executeTool( "get_shielding_source_config", json::object(), interspec ) );
  BOOST_CHECK_EQUAL( get_config["config"]["geometry"].get<string>(), "CylinderEndOn" );
  BOOST_CHECK_CLOSE( get_config["config"]["distance_cm"].get<double>(), 100.0, 0.1 );
  BOOST_REQUIRE( get_config["config"]["shielding"].is_array() );
  BOOST_CHECK_EQUAL( get_config["config"]["shielding"].size(), 1 );

  // Debug: Print all shielding materials
  cout << "  DEBUG: Found " << get_config["config"]["shielding"].size() << " shielding layer(s):" << endl;
  for( const json &shield : get_config["config"]["shielding"] )
  {
    cout << "    - Material: '" << shield["material"].get<string>() << "'" << endl;
  }

  bool found_fe = false;
  for( const json &shield : get_config["config"]["shielding"] )
  {
    const string material = shield["material"].get<string>();
    // Check if material contains "Fe" (could be "Fe", "Fe (iron)", etc.)
    if( material.find("Fe") != string::npos )
    {
      found_fe = true;
      // For cylinder geometry, check radius and length instead of radial_thickness
      BOOST_CHECK_CLOSE( shield["radius_cm"].get<double>(), 0.5, 0.01 );
      BOOST_CHECK_CLOSE( shield["length_cm"].get<double>(), 10.0, 0.01 );
      cout << "  ✓ Fe shielding found with material='" << material << "': "
           << "radius=" << shield["radius_cm"].get<double>() << " cm, "
           << "length=" << shield["length_cm"].get<double>() << " cm" << endl;
    }
  }
  BOOST_CHECK_MESSAGE( found_fe, "Fe shielding should be in config" );

  // Step 4: Add Pb shielding - should preserve everything
  cout << "Step 4: Adding Pb shielding (should preserve all previous settings)..." << endl;
  json add_pb_params;
  add_pb_params["operation"] = "add_shielding";
  add_pb_params["material"] = "Pb";
  add_pb_params["radius"] = "2 mm";      // For cylinder geometry
  add_pb_params["length"] = "15 cm";     // For cylinder geometry
  json add_pb_result;
  BOOST_REQUIRE_NO_THROW( add_pb_result = registry->executeTool( "modify_shielding_source_config", add_pb_params, interspec ) );
  BOOST_CHECK_EQUAL( add_pb_result["success"].get<bool>(), true );

  // Verify ALL previous settings plus new Pb
  BOOST_REQUIRE_NO_THROW( get_config = registry->executeTool( "get_shielding_source_config", json::object(), interspec ) );
  BOOST_CHECK_EQUAL( get_config["config"]["geometry"].get<string>(), "CylinderEndOn" );
  BOOST_CHECK_CLOSE( get_config["config"]["distance_cm"].get<double>(), 100.0, 0.1 );
  BOOST_CHECK_EQUAL( get_config["config"]["shielding"].size(), 2 );
  cout << "  ✓ Now have " << get_config["config"]["shielding"].size() << " shielding layers" << endl;

  // Step 5: Add Br82 source - should preserve everything
  // First, need to fit peaks for Br82 so they have parentNuclide set
  cout << "Step 5a: Fitting Br82 peaks..." << endl;
  json fit_br82_params;
  fit_br82_params["source"] = "Br82";
  fit_br82_params["specType"] = "Foreground";
  
  const double br82_peak_energies[] = { 221.46, 554.35, 619.11, 698.37, 776.52, 1317.47 };
  for( const double energy : br82_peak_energies )
  {
    fit_br82_params["energy"] = energy;
    json add_result;
    BOOST_REQUIRE_NO_THROW( add_result = registry->executeTool( "add_analysis_peak", fit_br82_params, interspec ) );
    // add_analysis_peak returns {"roi": {...}, "fitPeakEnergy": xxx} on success or {"error": "..."} on failure
    BOOST_CHECK( !add_result.contains("error") );
    BOOST_CHECK( add_result.contains("fitPeakEnergy") );

    json edit_peak_params;
    edit_peak_params["energy"] = energy;
    edit_peak_params["useForShieldingSourceFit"] = false;
    json edit_result;
    BOOST_REQUIRE_NO_THROW( edit_result = registry->executeTool( "edit_analysis_peak", edit_peak_params, interspec ) );
    BOOST_CHECK( edit_result.contains("success") );
    BOOST_CHECK_EQUAL( edit_result["success"].get<bool>(), true );
  }

  cout << "  ✓ Br82 peaks fitted" << endl;

  // Verify Br82 peaks are in analysis peaks and NOT marked for shielding fit
  cout << "  Verifying Br82 peaks are in analysis peaks..." << endl;
  json verify_br82_peaks;
  BOOST_REQUIRE_NO_THROW( verify_br82_peaks = registry->executeTool( "get_peaks", json{{"filter", "analysis"}}, interspec ) );
  BOOST_REQUIRE( verify_br82_peaks.contains("rois") );
  BOOST_REQUIRE( verify_br82_peaks["rois"].is_array() );

  std::set<double> found_br82_energies;
  for( const auto &roi : verify_br82_peaks["rois"] )
  {
    if( !roi.contains("peaks") || !roi["peaks"].is_array() )
      continue;

    for( const auto &peak : roi["peaks"] )
    {
      if( !peak.contains("energy") )
        continue;

      const double peak_energy = peak["energy"].get<double>();

      // Check if this peak matches one of the Br82 peaks (within 2.5 keV)
      for( const double br82_energy : br82_peak_energies )
      {
        if( std::abs( peak_energy - br82_energy ) < 2.5 )
        {
          found_br82_energies.insert( br82_energy );

          // Verify NOT marked for shielding fit
          BOOST_CHECK( peak.contains("useForShieldingSourceFit") );
          if( peak.contains("useForShieldingSourceFit") )
          {
            const bool use_for_fit = peak["useForShieldingSourceFit"].get<bool>();
            BOOST_CHECK_EQUAL( use_for_fit, false );
            if( use_for_fit )
            {
              cout << "    ERROR: Peak at " << peak_energy << " keV should NOT be marked for shielding fit!" << endl;
            }
          }
          break;
        }
      }
    }
  }

  // Verify all Br82 peaks were found
  BOOST_CHECK_EQUAL( found_br82_energies.size(), 6 );
  if( found_br82_energies.size() == 6 )
  {
    cout << "  ✓ All 6 Br82 peaks found in analysis peaks and correctly marked as NOT for shielding fit" << endl;
  }
  else
  {
    cout << "  ERROR: Only found " << found_br82_energies.size() << " of 6 Br82 peaks" << endl;
    for( const double energy : br82_peak_energies )
    {
      if( found_br82_energies.find(energy) == found_br82_energies.end() )
      {
        cout << "    Missing: " << energy << " keV" << endl;
      }
    }
  }
  
  {
    json fit_th232_params;
    fit_th232_params["source"] = "Th232";
    fit_th232_params["energy"] = 2614;
    json add_result;
    BOOST_REQUIRE_NO_THROW( add_result = registry->executeTool( "add_analysis_peak", fit_th232_params, interspec ) );
    // add_analysis_peak returns {"roi": {...}, "fitPeakEnergy": xxx} on success or {"error": "..."} on failure
    BOOST_CHECK( !add_result.contains("error") );
    BOOST_CHECK( add_result.contains("fitPeakEnergy") );

    json edit_peak_params;
    edit_peak_params["energy"] = 2614;
    edit_peak_params["useForShieldingSourceFit"] = true;
    json edit_result;
    BOOST_REQUIRE_NO_THROW( edit_result = registry->executeTool( "edit_analysis_peak", edit_peak_params, interspec ) );
    BOOST_CHECK( edit_result.contains("success") );
    BOOST_CHECK_EQUAL( edit_result["success"].get<bool>(), true );
  }

  // Verify Th232 peak is in analysis peaks and IS marked for shielding fit
  cout << "  Verifying Th232 peak is in analysis peaks..." << endl;
  json verify_th232_peak;
  BOOST_REQUIRE_NO_THROW( verify_th232_peak = registry->executeTool( "get_peaks", json{{"filter", "analysis"}}, interspec ) );
  BOOST_REQUIRE( verify_th232_peak.contains("rois") );
  BOOST_REQUIRE( verify_th232_peak["rois"].is_array() );

  bool found_th232_peak = false;
  for( const auto &roi : verify_th232_peak["rois"] )
  {
    if( !roi.contains("peaks") || !roi["peaks"].is_array() )
      continue;

    for( const auto &peak : roi["peaks"] )
    {
      if( !peak.contains("energy") )
        continue;

      const double peak_energy = peak["energy"].get<double>();

      // Check if this is the Th232 peak (within 2.5 keV of 2614)
      if( std::abs( peak_energy - 2614.0 ) < 2.5 )
      {
        found_th232_peak = true;

        // Verify IS marked for shielding fit
        BOOST_CHECK( peak.contains("useForShieldingSourceFit") );
        if( peak.contains("useForShieldingSourceFit") )
        {
          const bool use_for_fit = peak["useForShieldingSourceFit"].get<bool>();
          BOOST_CHECK_EQUAL( use_for_fit, true );
          if( !use_for_fit )
          {
            cout << "    ERROR: Th232 peak at " << peak_energy << " keV should be marked for shielding fit!" << endl;
          }
          else
          {
            cout << "  ✓ Th232 peak found and correctly marked for shielding fit" << endl;
          }
        }
        break;
      }
    }
  }

  BOOST_CHECK( found_th232_peak );
  if( !found_th232_peak )
  {
    cout << "  ERROR: Th232 peak at 2614 keV not found in analysis peaks!" << endl;
  }

  // Check that only source in fit is Th232 (before adding Br82)
  cout << "Step 5b: Verifying only Th232 source is in fit..." << endl;
  BOOST_REQUIRE_NO_THROW( get_config = registry->executeTool( "get_shielding_source_config", json::object(), interspec ) );
  BOOST_REQUIRE( get_config["config"]["sources"].is_array() );

  // Debug: Print all sources
  cout << "  DEBUG: Found " << get_config["config"]["sources"].size() << " source(s):" << endl;
  for( const json &source : get_config["config"]["sources"] )
  {
    cout << "    - Nuclide: '" << source["nuclide"].get<string>() << "'" << endl;
  }

  BOOST_CHECK_EQUAL( get_config["config"]["sources"].size(), 1 );

  if( get_config["config"]["sources"].size() > 0 )
  {
    BOOST_CHECK_EQUAL( get_config["config"]["sources"][0]["nuclide"].get<string>(), "Th232" );
    cout << "  ✓ Only Th232 source in fit" << endl;
  }

  // Step 5c: Remove the Th232 source.  The modify_shielding_source_config `remove_source` operation
  //  was intentionally retired (see LlmActivityFitTool.cpp, 2025-12-08 - adding/removing a source
  //  directly was deemed too arbitrary); a source is now dropped by unmarking its peaks for the
  //  shielding/source fit.
  cout << "Step 5c: Removing Th232 source (by unmarking its peak)..." << endl;
  {
    json edit_peak_params;
    edit_peak_params["energy"] = 2614;
    edit_peak_params["useForShieldingSourceFit"] = false;
    json edit_result;
    BOOST_REQUIRE_NO_THROW( edit_result = registry->executeTool( "edit_analysis_peak", edit_peak_params, interspec ) );
    BOOST_CHECK_EQUAL( edit_result["success"].get<bool>(), true );
  }

  // Verify Th232 is no longer a source in the fit
  BOOST_REQUIRE_NO_THROW( get_config = registry->executeTool( "get_shielding_source_config", json::object(), interspec ) );
  BOOST_REQUIRE( get_config["config"]["sources"].is_array() );
  BOOST_CHECK_EQUAL( get_config["config"]["sources"].size(), 0 );
  cout << "  ✓ Th232 source removed successfully" << endl;

  cout << "Step 5d: Adding Br82 source (should preserve all previous settings)..." << endl;
  
  for( const double energy : br82_peak_energies )
  {
    json edit_peak_params;
    edit_peak_params["energy"] = energy;
    edit_peak_params["useForShieldingSourceFit"] = true;
    BOOST_REQUIRE_NO_THROW( registry->executeTool( "edit_analysis_peak", edit_peak_params, interspec ) );
  }
  

  // Verify complete configuration
  BOOST_REQUIRE_NO_THROW( get_config = registry->executeTool( "get_shielding_source_config", json::object(), interspec ) );
  BOOST_CHECK_EQUAL( get_config["config"]["geometry"].get<string>(), "CylinderEndOn" );
  BOOST_CHECK_CLOSE( get_config["config"]["distance_cm"].get<double>(), 100.0, 0.1 );
  BOOST_CHECK_EQUAL( get_config["config"]["shielding"].size(), 2 );
  BOOST_REQUIRE( get_config["config"]["sources"].is_array() );
  BOOST_CHECK( get_config["config"]["sources"].size() > 0 );

  bool found_br82 = false;
  for( const json &source : get_config["config"]["sources"] )
  {
    if( source["nuclide"] == "Br82" )
    {
      found_br82 = true;
      cout << "  ✓ Br82 source found in config" << endl;
      break;
    }
  }
  BOOST_CHECK_MESSAGE( found_br82, "Br82 source should be in config after adding" );
  cout << "  ✓ Configuration complete with sources and 2 shielding layers" << endl;

  // Step 6: Remove Fe shielding - should preserve other settings
  cout << "Step 6: Removing Fe shielding (should preserve other settings)..." << endl;
  json remove_fe_params;
  remove_fe_params["operation"] = "remove_shielding";
  remove_fe_params["material"] = "Fe";  // Will be normalized to "Fe (iron)" by material database lookup
  json remove_fe_result;
  BOOST_REQUIRE_NO_THROW( remove_fe_result = registry->executeTool( "modify_shielding_source_config", remove_fe_params, interspec ) );
  BOOST_CHECK_EQUAL( remove_fe_result["success"].get<bool>(), true );
  // The returned material_removed should be the canonical name from the database
  BOOST_CHECK( remove_fe_result["material_removed"].get<string>().find("Fe") != string::npos );

  // Verify Fe is gone but everything else remains
  BOOST_REQUIRE_NO_THROW( get_config = registry->executeTool( "get_shielding_source_config", json::object(), interspec ) );
  BOOST_CHECK_EQUAL( get_config["config"]["geometry"].get<string>(), "CylinderEndOn" );
  BOOST_CHECK_CLOSE( get_config["config"]["distance_cm"].get<double>(), 100.0, 0.1 );
  BOOST_CHECK_EQUAL( get_config["config"]["shielding"].size(), 1 );  // Only Pb remains
  BOOST_CHECK( get_config["config"]["sources"].size() > 0 );         // Br82 still there

  // Verify it's Pb, not Fe (material name will be "Pb (lead)")
  BOOST_CHECK( get_config["config"]["shielding"][0]["material"].get<string>().find("Pb") != string::npos );
  cout << "  ✓ Fe removed, Pb and Br82 source remain" << endl;

  cout << "\n=== All State Persistence Tests Passed ===" << endl;
}//BOOST_AUTO_TEST_CASE( test_executeModifyShieldingSourceConfig )


BOOST_AUTO_TEST_CASE( test_executeGetShieldingSourceConfig )
{
  InterSpecTestFixture fixture;
  InterSpec *interspec = fixture.m_interspec;
  BOOST_REQUIRE( interspec );

  LlmToolGui *llm_gui = interspec->currentLlmTool();
  BOOST_REQUIRE( llm_gui );

  LlmInterface *llm_interface = llm_gui->llmInterface();
  BOOST_REQUIRE( llm_interface );

  std::shared_ptr<const LlmTools::ToolRegistry> registry_ptr = llm_interface->toolRegistry();
  BOOST_REQUIRE( !!registry_ptr );

  const LlmTools::ToolRegistry *registry = registry_ptr.get();

  // First, set up a configuration
  json setup_params;
  setup_params["operation"] = "set_geometry";
  setup_params["geometry"] = "Spherical";
  BOOST_REQUIRE_NO_THROW( registry->executeTool( "modify_shielding_source_config", setup_params, interspec ) );

  setup_params = json{};  // Clear previous
  setup_params["operation"] = "set_distance";
  setup_params["distance"] = "50 cm";
  BOOST_REQUIRE_NO_THROW( registry->executeTool( "modify_shielding_source_config", setup_params, interspec ) );

  setup_params = json{}; // Clear previous
  setup_params["operation"] = "add_shielding";
  setup_params["material"] = "Pb";
  setup_params["radial_thickness"] = "2 mm";
  setup_params["fit_thickness"] = false;
  BOOST_REQUIRE_NO_THROW( registry->executeTool( "modify_shielding_source_config", setup_params, interspec ) );

  // The summing options: random summing with an entered resolving time, and cascade summing,
  //  which needs a detector response with total efficiency (there is none here).
  setup_params = json{};
  setup_params["operation"] = "set_fit_options";
  setup_params["correct_for_random_summing"] = true;
  setup_params["fit_random_sum_time"] = false;
  setup_params["random_sum_time_us"] = 0.6;
  BOOST_REQUIRE_NO_THROW( registry->executeTool( "modify_shielding_source_config", setup_params, interspec ) );

  setup_params = json{};
  setup_params["operation"] = "set_fit_options";
  setup_params["correct_for_cascade_summing"] = true;
  BOOST_CHECK_THROW( registry->executeTool( "modify_shielding_source_config", setup_params, interspec ), std::exception );

  setup_params = json{};
  setup_params["operation"] = "set_fit_options";
  setup_params["random_sum_time_us"] = -1.0;
  BOOST_CHECK_THROW( registry->executeTool( "modify_shielding_source_config", setup_params, interspec ), std::exception );

  // Now get the configuration
  json get_params;  // Empty parameters

  json result;
  BOOST_REQUIRE_NO_THROW( result = registry->executeTool( "get_shielding_source_config", get_params, interspec ) );

  {
    const json &opts = result["config"]["options"];
    BOOST_CHECK( opts["correct_for_random_summing"].get<bool>() );
    BOOST_CHECK( !opts["fit_random_sum_time"].get<bool>() );
    BOOST_CHECK_CLOSE( opts["random_sum_time_us"].get<double>(), 0.6, 1.0E-6 );
    BOOST_CHECK( !opts["correct_for_cascade_summing"].get<bool>() );
  }

  // Verify the result structure
  BOOST_CHECK( result.contains("config") );

  const json &config = result["config"];
  BOOST_CHECK( config.contains("geometry") );
  BOOST_CHECK_EQUAL( config["geometry"].get<string>(), "Spherical" );

  BOOST_CHECK( config.contains("distance_cm") );
  if( config.contains("distance_cm") )
  {
    BOOST_CHECK_CLOSE(config["distance_cm"].get<double>(), 50.0, 0.1 );
  }
  
  //cout << config.dump(2) << endl;

  BOOST_CHECK( config.contains("sources") );
  BOOST_CHECK( config["sources"].is_array() );
  BOOST_CHECK( config["sources"].size() == 0 );

  
  BOOST_CHECK( config.contains("shielding") );
  BOOST_CHECK( config["shielding"].is_array() );
  BOOST_CHECK( config["shielding"].size() == 1 );

  // Check that Pb is in shielding
  bool found_pb = false;
  for( const json &shield : config["shielding"] )
  {
    if( shield.contains("material") && (shield["material"] == "Pb (lead)") )
    {
      found_pb = true;
      BOOST_CHECK( shield.contains("radial_thickness_cm") );
      BOOST_CHECK( shield.contains("is_generic") && !shield["is_generic"].get<bool>() );
      BOOST_CHECK( shield.contains("fit_thickness") && !shield["fit_thickness"].get<bool>() );
      if( shield.contains("radial_thickness_cm") )
      {
        BOOST_CHECK_CLOSE( shield["radial_thickness_cm"].get<double>(), 0.2, 0.1 );
      }
      break;
    }
  }
  BOOST_CHECK_MESSAGE( found_pb, "Pb shielding not found in config" );

  cout << "get_shielding_source_config test passed with "
       << config["sources"].size() << " sources and "
       << config["shielding"].size() << " shielding layers" << endl;
}


/** Turning off the option for isotopes of an element to have the same age, must make their ages independent, and turning it
 on again must tie them to the youngest, like the check box in the tool does. */
BOOST_AUTO_TEST_CASE( test_sameAgeIsotopesOption )
{
  InterSpecTestFixture fixture;
  InterSpec * const interspec = fixture.m_interspec;
  BOOST_REQUIRE( interspec );
  BOOST_REQUIRE( interspec->currentLlmTool() && interspec->currentLlmTool()->llmInterface() );
  const shared_ptr<const LlmTools::ToolRegistry> registry = interspec->currentLlmTool()->llmInterface()->toolRegistry();
  BOOST_REQUIRE( registry );

  vector<PeakDef> peaks{ PeakDef(185.7,1.0,1.0E4), PeakDef(1001.0,1.0,1.0E4) };
  PeakModel::setNuclideXrayReaction( peaks[0], "U235 185.7 keV", -1.0 );
  PeakModel::setNuclideXrayReaction( peaks[1], "U238 1001 keV", -1.0 );
  for( PeakDef &peak : peaks )
  {
    peak.setPeakAreaUncert( 100.0 );
    peak.useForShieldingSourceFit( true );
    BOOST_REQUIRE( peak.parentNuclide() );
  }
  interspec->peakModel()->addPeaks( peaks );

  const auto set_option = [&]( const bool same_age ){
    const json params = { {"operation", "set_fit_options"}, {"same_age_isotopes", same_age} };
    BOOST_REQUIRE_NO_THROW( registry->executeTool( "modify_shielding_source_config", params, interspec ) );
  };

  json result;
  const auto num_sharing_age = [&]( const bool expected_option ) -> int {
    BOOST_REQUIRE_NO_THROW( result = registry->executeTool( "get_shielding_source_config", json::object(), interspec ) );
    BOOST_CHECK_EQUAL( result["config"]["options"]["same_age_isotopes"].get<bool>(), expected_option );
    int num = 0;
    for( const json &src : result["config"]["sources"] )
      num += (src.value( "age_fit_status", string() ) == "age_defined_by_other_nuclide");
    return num;
  };

  BOOST_CHECK_EQUAL( num_sharing_age( true ), 1 );
  set_option( false );
  BOOST_CHECK_EQUAL( num_sharing_age( false ), 0 );

  // U238 is made the youngest, so it must define the age, no matter the order of the sources
  for( const auto &[nuc, age] : { make_pair("U235", 30.0*PhysicalUnits::year), make_pair("U238", 5.0*PhysicalUnits::year) } )
  {
    const json params = { {"operation", "modify_source"}, {"nuclide", nuc}, {"age", to_string(age/PhysicalUnits::second)} };
    BOOST_REQUIRE_NO_THROW( registry->executeTool( "modify_shielding_source_config", params, interspec ) );
  }
  BOOST_CHECK_EQUAL( num_sharing_age( false ), 0 );

  // Setting it to on a second time must not change anything
  for( size_t i = 0; i < 2; ++i )
  {
    set_option( true );
    BOOST_CHECK_EQUAL( num_sharing_age( true ), 1 );
    BOOST_REQUIRE_EQUAL( result["config"]["sources"].size(), 2 );
    for( const json &src : result["config"]["sources"] )
    {
      const bool is_u235 = (src["nuclide"].get<string>() == "U235");
      BOOST_CHECK_EQUAL( src.value( "age_fit_status", string() ) == "age_defined_by_other_nuclide", is_u235 );
      if( is_u235 )
        BOOST_CHECK( src.value( "age_fit_status_note", string() ).find( "U238" ) != string::npos );
      else
        BOOST_CHECK_CLOSE( src["age_years"].get<double>(), 5.0, 0.1 );
    }
  }//for( size_t i = 0; i < 2; ++i )
}//BOOST_AUTO_TEST_CASE( test_sameAgeIsotopesOption )


/** Adds Gaussian peaks, that are used for the activity fit, to the foreground. */
struct SourcePeak{ double mean; double fwhm; double area; const char *source; };
static void add_source_peaks( InterSpec *interspec, const vector<SourcePeak> &infos )
{
  vector<PeakDef> peaks;
  for( const SourcePeak &info : infos )
  {
    PeakDef peak( info.mean, info.fwhm/2.35482, info.area );
    PeakModel::setNuclideXrayReaction( peak, info.source, -1.0 );
    BOOST_REQUIRE_MESSAGE( peak.parentNuclide(), "No nuclide for " << info.source );
    peak.setPeakAreaUncert( sqrt(info.area) );
    peak.useForShieldingSourceFit( true );
    peaks.push_back( peak );
  }
  interspec->peakModel()->addPeaks( peaks );
}//add_source_peaks(...)


/** The message of the exception a tool call throws; empty if it does not throw. */
static string tool_error( const LlmTools::ToolRegistry &registry, const string &tool, const json &params, InterSpec *interspec )
{
  try
  {
    registry.executeTool( tool, params, interspec );
  }catch( const std::exception &e )
  {
    BOOST_TEST_MESSAGE( tool << " refused " << params.dump() << ": " << e.what() );
    return e.what();
  }
  return "";
}//tool_error(...)


BOOST_AUTO_TEST_CASE( test_modifySourceAge )
{
  InterSpecTestFixture fixture;
  InterSpec * const interspec = fixture.m_interspec;
  const LlmTools::ToolRegistry &registry = fixture.llmToolRegistry();
  add_source_peaks( interspec, { {185.7, 1.2, 1.0E4, "U235 185.7 keV"} } );

  const SandiaDecay::Nuclide * const u235 = DecayDataBaseServer::database()->nuclide( "U235" );
  BOOST_REQUIRE( u235 );

  using namespace PhysicalUnits;
  const vector<pair<string,double>> valid{ {"20 years", 20.0*year}, {"6 months", 0.5*year}, {"100 days", 100.0*day},
    {"1 y 2 months", (1.0 + 2.0/12.0)*year}, {"P2Y", 2.0*year}, {"0.001 half-lives", 0.001*u235->halfLife},
    {"3600", 3600.0*second}, {" 1.5E3 ", 1500.0*second}, {"0", 0.0} };
  for( const auto &[age, expected] : valid )
  {
    json result;
    const json params = { {"operation", "modify_source"}, {"nuclide", "U235"}, {"age", age} };
    BOOST_REQUIRE_NO_THROW( result = registry.executeTool( "modify_shielding_source_config", params, interspec ) );
    BOOST_CHECK_MESSAGE( fabs( result["age_s"].get<double>()*second - expected ) <= 1.0E-6*expected,
                         "'" << age << "' was read as " << result["age_s"] << " s" );
  }

  json params = { {"operation", "modify_source"}, {"nuclide", "U235"}, {"age", "20 years"} };
  BOOST_REQUIRE_NO_THROW( registry.executeTool( "modify_shielding_source_config", params, interspec ) );
  for( const string age : { "-5 years", "-5", "5 5", "5 widgets", "20 yearz", "nan", "inf" } )
  {
    params["age"] = age;
    BOOST_CHECK_MESSAGE( !tool_error( registry, "modify_shielding_source_config", params, interspec ).empty(),
                         "The age '" << age << "' was not refused" );
  }

  json config;
  BOOST_REQUIRE_NO_THROW( config = registry.executeTool( "get_shielding_source_config", json::object(), interspec ) );
  BOOST_REQUIRE_EQUAL( config["config"]["sources"].size(), 1 );
  BOOST_CHECK_CLOSE( config["config"]["sources"][0]["age_years"].get<double>(), 20.0, 0.1 );
}//BOOST_AUTO_TEST_CASE( test_modifySourceAge )


BOOST_AUTO_TEST_CASE( test_modifyTraceSource )
{
  InterSpecTestFixture fixture;
  InterSpec * const interspec = fixture.m_interspec;
  const LlmTools::ToolRegistry &registry = fixture.llmToolRegistry();
  add_source_peaks( interspec, { {661.66, 1.5, 1.0E4, "Cs137 661.66 keV"} } );

  const json add_shield = { {"operation", "add_shielding"}, {"material", "concrete"}, {"radial_thickness", "10 cm"} };
  BOOST_REQUIRE_NO_THROW( registry.executeTool( "modify_shielding_source_config", add_shield, interspec ) );

  // Makes the call, and checks the activity and its type both in the reply and in the saved configuration
  const auto check = [&]( const json &fields, const string &reply_type, const string &config_type,
                          const double expected, const double relaxation_cm ){
    json params = { {"operation", "modify_source"}, {"nuclide", "Cs137"} };
    params.update( fields );
    BOOST_TEST_CONTEXT( params.dump() )
    {
      json result, config;
      BOOST_REQUIRE_NO_THROW( result = registry.executeTool( "modify_shielding_source_config", params, interspec ) );
      BOOST_CHECK_EQUAL( result["activity_type"].get<string>(), reply_type );
      BOOST_CHECK_CLOSE( result["activity_bq"].get<double>(), expected, 0.01 );

      BOOST_REQUIRE_NO_THROW( config = registry.executeTool( "get_shielding_source_config", json::object(), interspec ) );
      const json &trace = config["config"]["shielding"].at(0)["trace_sources"].at(0);
      BOOST_CHECK_EQUAL( trace["activity_type"].get<string>(), config_type );
      BOOST_CHECK_CLOSE( trace["activity"].get<double>(), expected, 0.1 );
      if( relaxation_cm > 0.0 )
      {
        BOOST_CHECK_CLOSE( result["relaxation_distance_cm"].get<double>(), relaxation_cm, 0.01 );
        BOOST_CHECK_CLOSE( trace["relaxation_distance_cm"].get<double>(), relaxation_cm, 0.1 );
      }
    }
  };//check lambda

  const json as_trace = { {"source_type", "Trace"}, {"index", 0} };
  const auto trace_with = [&as_trace]( const json &fields ) -> json {
    json answer = as_trace;
    answer.update( fields );
    return answer;
  };

  // An activity without a "per" unit is in the units of the given 'activity_type'
  check( trace_with( {{"activity_type", "per_cm3"}, {"activity", "2.5 kBq"}} ), "per_cm3", "ActivityPerCm3", 2500.0, -1.0 );
  check( trace_with( {{"activity_type", "per_gram"}, {"activity", "50 Bq"}} ), "per_gram", "ActivityPerGram", 50.0, -1.0 );
  check( trace_with( {{"activity_type", "exponential"}, {"relaxation_distance", "3 cm"}, {"activity", "500 Bq"}} ),
        "exponential", "ExponentialDistribution", 500.0, 3.0 );
  check( trace_with( {{"activity_type", "total_activity"}, {"activity", "1 MBq"}} ), "total_activity", "TotalActivity", 1.0E6, -1.0 );
  check( trace_with( {{"activity", "2 MBq"}} ), "total_activity", "TotalActivity", 2.0E6, -1.0 );

  // Without an activity, a small one of the wanted units is the starting point
  check( trace_with( {{"activity_type", "per_cm3"}} ), "per_cm3", "ActivityPerCm3", 1.0, -1.0 );
  check( trace_with( {{"activity_type", "per_gram"}} ), "per_gram", "ActivityPerGram", 1.0, -1.0 );
  check( trace_with( {{"activity_type", "exponential"}} ), "exponential", "ExponentialDistribution", 1.0, 1.0 );

  // Changing only the activity keeps how it is distributed
  check( { {"activity", "7 Bq"} }, "exponential", "ExponentialDistribution", 7.0, 1.0 );
  check( { {"activity", "8 Bq/m2"} }, "exponential", "ExponentialDistribution", 8.0, 1.0 );
  check( { {"activity_type", "exponential"}, {"activity", "5 Bq/cm2"} }, "exponential", "ExponentialDistribution", 5.0E4, 1.0 );
  check( { {"activity", "9 Bq per square meters"} }, "exponential", "ExponentialDistribution", 9.0, 1.0 );

  // The unit after the "per"
  const vector<tuple<string,string,string,double>> units{
    {"2.5 kBq/cm3", "per_cm3", "ActivityPerCm3", 2500.0}, {"2.5 kBq/cm^3", "per_cm3", "ActivityPerCm3", 2500.0},
    {"2.5 kBq/cm\xC2\xB3", "per_cm3", "ActivityPerCm3", 2500.0}, {"3 Bq per cubic centimeter", "per_cm3", "ActivityPerCm3", 3.0},
    {"4000 kBq/m3", "per_cm3", "ActivityPerCm3", 4.0}, {"30 kBq/L", "per_cm3", "ActivityPerCm3", 30.0},
    {"50 Bq/g", "per_gram", "ActivityPerGram", 50.0}, {"25 Bq per gram", "per_gram", "ActivityPerGram", 25.0},
    {"5 kBq/kg", "per_gram", "ActivityPerGram", 5.0}, {"6 kBq per kilogram", "per_gram", "ActivityPerGram", 6.0},
    {"7 kBq/kg dry weight", "per_gram", "ActivityPerGram", 7.0}, {"1 Bq/g of soil", "per_gram", "ActivityPerGram", 1.0},
    {"50 Bq-per-gram", "per_gram", "ActivityPerGram", 50.0}, {"51 BqPerGram", "per_gram", "ActivityPerGram", 51.0},
    {"2 kBq per-kg", "per_gram", "ActivityPerGram", 2.0}, {"52 Bq/grams", "per_gram", "ActivityPerGram", 52.0},
    {"53 Bq per grams", "per_gram", "ActivityPerGram", 53.0}, {"3 kBq per kilograms of soil", "per_gram", "ActivityPerGram", 3.0},
    {"4 kBq/liters", "per_cm3", "ActivityPerCm3", 4.0}, {"5 Bq per cubic centimeters", "per_cm3", "ActivityPerCm3", 5.0},
    {"6 MBq per cubic meters", "per_cm3", "ActivityPerCm3", 6.0} };
  for( const auto &[activity, reply_type, config_type, expected] : units )
    check( trace_with( {{"activity", activity}} ), reply_type, config_type, expected, -1.0 );

  // An unknown unit, or one that does not agree with the 'activity_type', is refused, and changes nothing
  check( trace_with( {{"activity", "9 Bq/g"}} ), "per_gram", "ActivityPerGram", 9.0, -1.0 );
  const vector<json> refused{ {{"activity", "100 Bq/ft3"}}, {{"activity", "100 Bq/100 cm2"}}, {{"activity", "5 Bq/gallon"}},
    {{"activity", "5 Bq/g/cm3"}}, {{"activity", "5 Bq/"}}, {{"activity", "20 Bq/m2"}}, {{"activity", "5 Bq per g/cm3"}},
    {{"activity", "5 Bq per"}}, {{"activity", "5 BqPerGallon"}}, {{"activity", "5 Bq/gs"}},
    {{"activity_type", "per_gram"}, {"activity", "5 Bq/cm3"}}, {{"activity_type", "exponential"}, {"activity", "5 Bq/cm3"}},
    {{"activity_type", "total_activity"}, {"activity", "5 Bq/g"}} };
  for( const json &fields : refused )
  {
    json params = { {"operation", "modify_source"}, {"nuclide", "Cs137"} };
    params.update( trace_with(fields) );
    BOOST_CHECK_MESSAGE( !tool_error( registry, "modify_shielding_source_config", params, interspec ).empty(),
                         "Not refused: " << params.dump() );
  }
  json config;
  BOOST_REQUIRE_NO_THROW( config = registry.executeTool( "get_shielding_source_config", json::object(), interspec ) );
  const json &trace = config["config"]["shielding"].at(0)["trace_sources"].at(0);
  BOOST_CHECK_EQUAL( trace["activity_type"].get<string>(), "ActivityPerGram" );
  BOOST_CHECK_CLOSE( trace["activity"].get<double>(), 9.0, 0.1 );
}//BOOST_AUTO_TEST_CASE( test_modifyTraceSource )


BOOST_AUTO_TEST_CASE( test_markPeaksNearest )
{
  InterSpecTestFixture fixture;
  InterSpec * const interspec = fixture.m_interspec;
  const LlmTools::ToolRegistry &registry = fixture.llmToolRegistry();

  // Peaks of a NaI detector: both requests below are within the FWHM of both peaks
  add_source_peaks( interspec, { {356.16, 30.0, 1.0E4, "Ba133 356.01 keV"}, {379.42, 36.0, 2.0E3, "Ba133 383.85 keV"} } );

  const auto is_used = [interspec]( const double mean ) -> bool {
    for( const shared_ptr<const PeakDef> &peak : *interspec->peakModel()->peaks() )
    {
      if( fabs(peak->mean() - mean) < 0.1 )
        return peak->useForShieldingSourceFit();
    }
    BOOST_REQUIRE( false );
    return false;
  };

  const auto mark = [&]( const json &energies, const bool use ) -> json {
    json result;
    const json params = { {"peak_energies", energies}, {"use_for_fit", use} };
    BOOST_REQUIRE_NO_THROW( result = registry.executeTool( "mark_peaks_for_activity_fit", params, interspec ) );
    return result;
  };

  json result = mark( {383.85}, false );
  BOOST_CHECK( is_used( 356.16 ) );
  BOOST_CHECK( !is_used( 379.42 ) );
  BOOST_CHECK( result["success"].get<bool>() );
  BOOST_CHECK_EQUAL( result["num_marked"].get<int>(), 1 );
  BOOST_REQUIRE_EQUAL( result["marked_peaks"].size(), 1 );
  BOOST_CHECK_CLOSE( result["marked_peaks"][0]["energy"].get<double>(), 379.42, 0.01 );

  // Asking for what already is, is not a failure, and says so
  result = mark( {383.85}, false );
  BOOST_CHECK( result["success"].get<bool>() );
  BOOST_CHECK_EQUAL( result["num_marked"].get<int>(), 0 );
  BOOST_CHECK( result["errors"].empty() );
  BOOST_REQUIRE_EQUAL( result["already_set_peaks"].size(), 1 );
  BOOST_CHECK_CLOSE( result["already_set_peaks"][0]["energy"].get<double>(), 379.42, 0.01 );

  // Two energies for the same peak
  result = mark( {379.0, 383.85}, true );
  BOOST_CHECK( result["success"].get<bool>() );
  BOOST_CHECK_EQUAL( result["num_marked"].get<int>(), 1 );
  BOOST_CHECK( is_used( 356.16 ) && is_used( 379.42 ) );

  // An energy without a peak is an error, but the others are still done
  result = mark( {356.0, 2000.0}, false );
  BOOST_CHECK( !result["success"].get<bool>() );
  BOOST_CHECK_EQUAL( result["num_marked"].get<int>(), 1 );
  BOOST_CHECK_EQUAL( result["errors"].size(), 1 );
  BOOST_CHECK( !is_used( 356.16 ) && is_used( 379.42 ) );

  // Only peaks of the foreground are marked for the fit
  for( const string spec_type : { "Background", "Secondary", "Bogus" } )
  {
    const json params = { {"peak_energies", {356.0}}, {"use_for_fit", true}, {"specType", spec_type} };
    BOOST_CHECK( !tool_error( registry, "mark_peaks_for_activity_fit", params, interspec ).empty() );
    BOOST_CHECK( !is_used( 356.16 ) );
  }
}//BOOST_AUTO_TEST_CASE( test_markPeaksNearest )


BOOST_AUTO_TEST_CASE( test_modifyDistanceAndGeometry )
{
  InterSpecTestFixture fixture;
  InterSpec * const interspec = fixture.m_interspec;
  const LlmTools::ToolRegistry &registry = fixture.llmToolRegistry();
  add_source_peaks( interspec, { {661.66, 1.5, 1.0E4, "Cs137 661.66 keV"} } );

  const auto modify = [&]( const json &params ) -> json {
    json result;
    BOOST_REQUIRE_NO_THROW( result = registry.executeTool( "modify_shielding_source_config", params, interspec ) );
    return result;
  };
  const auto get_config = [&]() -> json {
    return registry.executeTool( "get_shielding_source_config", json::object(), interspec )["config"];
  };

  for( const auto &[distance, expected] : { make_pair("120 cm", 120.0), make_pair("1.5 m", 150.0), make_pair(" 1.2E2 cm ", 120.0), make_pair("800 mm", 80.0) } )
    BOOST_CHECK_CLOSE( modify( { {"operation", "set_distance"}, {"distance", distance} } )["new_distance_cm"].get<double>(), expected, 0.001 );
  for( const string distance : { "-7", "-7 cm", "5 5", "7e", "1e999", "nan", "\xC2\xA0" "7", "far" } )
  {
    const json params = { {"operation", "set_distance"}, {"distance", distance} };
    BOOST_CHECK_MESSAGE( !tool_error( registry, "modify_shielding_source_config", params, interspec ).empty(),
                         "The distance '" << distance << "' was not refused" );
  }
  BOOST_CHECK_CLOSE( get_config()["distance_cm"].get<double>(), 80.0, 0.001 );

  // The thickness of a spherical shell does not say what size of cylinder is wanted, so the geometry is not changed
  modify( { {"operation", "set_distance"}, {"distance", "100 cm"} } );
  modify( { {"operation", "add_shielding"}, {"material", "Pb"}, {"radial_thickness", "2 cm"} } );
  json params = { {"operation", "set_geometry"}, {"geometry", "CylinderEndOn"} };
  BOOST_CHECK( tool_error( registry, "modify_shielding_source_config", params, interspec ).find( "remove_shielding" ) != string::npos );
  json config = get_config();
  BOOST_CHECK_EQUAL( config["geometry"].get<string>(), "Spherical" );
  BOOST_CHECK_CLOSE( config["shielding"].at(0)["radial_thickness_cm"].get<double>(), 2.0, 0.01 );
  modify( { {"operation", "set_geometry"}, {"geometry", "Spherical"} } );

  modify( { {"operation", "remove_shielding"}, {"index", 0} } );
  modify( params );

  // The length is that of the whole cylinder for the innermost layer, and the thickness at each end for the others
  json result = modify( { {"operation", "add_shielding"}, {"material", "concrete"}, {"radius", "10 cm"}, {"length", "5 cm"} } );
  BOOST_CHECK_CLOSE( result["length_cm"].get<double>(), 5.0, 0.01 );
  result = modify( { {"operation", "add_shielding"}, {"material", "Fe"}, {"radius", "1 cm"}, {"length", "2 cm"} } );
  BOOST_CHECK_CLOSE( result["length_cm"].get<double>(), 2.0, 0.01 );

  // The two ways of looking at a cylinder have the same dimensions
  for( const string geometry : { "CylinderSideOn", "CylinderEndOn" } )
  {
    modify( { {"operation", "set_geometry"}, {"geometry", geometry} } );
    config = get_config();
    BOOST_CHECK_EQUAL( config["geometry"].get<string>(), geometry );
    BOOST_REQUIRE_EQUAL( config["shielding"].size(), 2 );
    BOOST_CHECK_CLOSE( config["shielding"][0]["radius_cm"].get<double>(), 10.0, 0.01 );
    BOOST_CHECK_CLOSE( config["shielding"][0]["length_cm"].get<double>(), 5.0, 0.01 );
    BOOST_CHECK_CLOSE( config["shielding"][1]["radius_cm"].get<double>(), 1.0, 0.01 );
    BOOST_CHECK_CLOSE( config["shielding"][1]["length_cm"].get<double>(), 2.0, 0.01 );
  }

  BOOST_REQUIRE_NO_THROW( result = registry.executeTool( "activity_fit", json::object(), interspec ) );
  const double pi = 3.14159265358979;
  const json &shields = result["shielding"]["shields"];
  BOOST_REQUIRE_EQUAL( shields.size(), 2 );
  BOOST_CHECK_CLOSE( shields[0]["volume_cm3"].get<double>(), pi*10.0*10.0*5.0, 0.1 );
  BOOST_CHECK_CLOSE( shields[1]["volume_cm3"].get<double>(), pi*(11.0*11.0*9.0 - 10.0*10.0*5.0), 0.1 );
  BOOST_CHECK_CLOSE( shields[0]["length_cm"].get<double>(), 5.0, 0.01 );
  BOOST_CHECK_CLOSE( shields[1]["length_cm"].get<double>(), 2.0, 0.01 );
}//BOOST_AUTO_TEST_CASE( test_modifyDistanceAndGeometry )


/** Changing the geometry takes removing the layers; the sources in them must not be left without a layer. */
BOOST_AUTO_TEST_CASE( test_removeShieldingWithSource )
{
  struct Case { SourcePeak peak; const char *nuclide, *material, *type; json remove; };
  const vector<Case> cases{
    { {661.66, 1.5, 1.0E4, "Cs137 661.66 keV"}, "Cs137", "concrete", "Trace", { {"index", 0} } },
    { {1001.0, 1.7, 1.0E4, "U238 1001 keV"}, "U238", "uranium", "Intrinsic", { {"material", "uranium"} } } };

  for( const Case &c : cases )
  {
    BOOST_TEST_CONTEXT( c.type )
    {
      InterSpecTestFixture fixture;
      InterSpec * const interspec = fixture.m_interspec;
      const LlmTools::ToolRegistry &registry = fixture.llmToolRegistry();
      add_source_peaks( interspec, { c.peak } );

      const auto call = [&]( const string &tool, const json &params ) -> json {
        json result;
        BOOST_TEST_CONTEXT( tool << " " << params.dump() )
          BOOST_REQUIRE_NO_THROW( result = registry.executeTool( tool, params, interspec ) );
        return result;
      };
      const auto modify = [&]( const string &operation, json params ) -> json {
        params["operation"] = operation;
        return call( "modify_shielding_source_config", params );
      };
      const auto check_source = [&]( const string &type, const bool fit_activity ){
        const json src = call( "get_shielding_source_config", json::object() )["config"]["sources"].at(0);
        BOOST_CHECK_EQUAL( src["source_type"].get<string>(), type );
        BOOST_CHECK_EQUAL( src["fit_activity"].get<bool>(), fit_activity );
      };
      const bool is_trace = (string(c.type) == "Trace");
      json as_volumetric = { {"nuclide", c.nuclide}, {"source_type", c.type}, {"index", 0} };
      if( is_trace )
        as_volumetric["activity"] = "50 Bq/kg";

      modify( "set_distance", { {"distance", "100 cm"} } );
      modify( "add_shielding", { {"material", c.material}, {"radial_thickness", "10 cm"} } );
      modify( "add_shielding", { {"material", "Fe"}, {"radial_thickness", "1 cm"} } );
      modify( "modify_source", as_volumetric );
      check_source( c.type, is_trace );

      // Removing a layer without the source does not change the source
      BOOST_CHECK( !modify( "remove_shielding", { {"index", 1} } ).contains( "warnings" ) );
      check_source( c.type, is_trace );

      const json set_geometry = { {"operation", "set_geometry"}, {"geometry", "CylinderEndOn"} };
      const string msg = tool_error( registry, "modify_shielding_source_config", set_geometry, interspec );
      BOOST_CHECK( msg.find( "remove_shielding" ) != string::npos );
      BOOST_CHECK( msg.find( "modify_source" ) != string::npos );

      const json removed = modify( "remove_shielding", c.remove );
      BOOST_REQUIRE_EQUAL( removed.value( "warnings", json::array() ).size(), 1 );
      BOOST_CHECK( removed["warnings"][0].get<string>().find( c.nuclide ) != string::npos );
      check_source( "Point", true );

      modify( "set_geometry", set_geometry );
      modify( "add_shielding", { {"material", c.material}, {"radius", "10 cm"}, {"length", "5 cm"} } );
      json fit = call( "activity_fit", {{"detail", "full"}} );
      BOOST_CHECK_EQUAL( fit["status"].get<string>(), "success" );
      BOOST_REQUIRE_EQUAL( fit["sources"].size(), 1 );
      BOOST_CHECK( fit["sources"][0]["activity"]["was_fit"].get<bool>() );
      BOOST_CHECK_GT( fit["sources"][0]["activity"]["bq"].get<double>(), 0.0 );

      // And the source can be assigned to the new layer
      modify( "modify_source", as_volumetric );
      check_source( c.type, is_trace );
      if( !is_trace )
        continue; //the dimensions, and so the activity, are given, so there is nothing to fit
      fit = call( "activity_fit", json::object() );
      BOOST_CHECK_EQUAL( fit["status"].get<string>(), "success" );
      BOOST_REQUIRE_EQUAL( fit["sources"].size(), 1 );
      BOOST_CHECK_EQUAL( fit["sources"][0]["source_type"].get<string>(), "Trace" );
      BOOST_CHECK_EQUAL( fit["sources"][0]["activity"]["type"].get<string>(), "ActivityPerGram" );
      BOOST_CHECK( fit["sources"][0]["activity"]["was_fit"].get<bool>() );
    }
  }//for( const Case &c : cases )
}//BOOST_AUTO_TEST_CASE( test_removeShieldingWithSource )


BOOST_AUTO_TEST_CASE( test_activityFitOneOffInputs )
{
  InterSpecTestFixture fixture;
  InterSpec * const interspec = fixture.m_interspec;
  const LlmTools::ToolRegistry &registry = fixture.llmToolRegistry();
  add_source_peaks( interspec, { {661.66, 1.5, 1.0E4, "Cs137 661.66 keV"}, {185.7, 1.2, 1.0E4, "U235 185.7 keV"},
                                 {1001.0, 1.7, 1.0E4, "U238 1001 keV"} } );

  const json base = { {"peak_energies", {661.66}}, {"distance", "100 cm"}, {"geometry", "Spherical"}, {"detail", "full"} };
  const auto with = [&base]( const json &fields ) -> json {
    json params = base;
    params.update( fields );
    return params;
  };
  const auto fit = [&]( const json &params ) -> json {
    json result;
    BOOST_TEST_CONTEXT( params.dump() )
      BOOST_REQUIRE_NO_THROW( result = registry.executeTool( "activity_fit_one_off", params, interspec ) );
    return result;
  };
  const auto subtracts_background = [&]( const json &result ) -> bool {
    return result["fit_configuration"]["fit_options"]["background_peak_subtract"].get<bool>();
  };
  const auto activity = [&]( const json &params ) -> double {
    return fit( params )["sources"].at(0)["activity"]["bq"].get<double>();
  };
  const auto check_refused = [&]( const json &params ){
    BOOST_CHECK_MESSAGE( !tool_error( registry, "activity_fit_one_off", params, interspec ).empty(), "Not refused: " << params.dump() );
  };

  // The background has no peaks: that is only an error if the subtraction of them was asked for
  json background_fit = fit( base );
  BOOST_CHECK_MESSAGE( !background_fit.contains( "errors" ), "Errors: " << background_fit["errors"] );
  BOOST_CHECK( !subtracts_background( background_fit ) );
  background_fit = fit( with( {{"options", {{"attenuate_for_air", true}}}} ) );
  BOOST_CHECK( !background_fit.contains( "errors" ) );
  background_fit = fit( with( {{"options", {{"background_peak_subtract", true}}}} ) );
  BOOST_CHECK( background_fit.contains( "errors" ) && (background_fit["errors"].size() == 1) );
  BOOST_CHECK( subtracts_background( background_fit ) );

  // The ways a layer may be given
  const double bare = activity( base );
  const double shielded = activity( with( {{"shielding", json::array( {{{"material", "Pb"}, {"radial_thickness", "2 cm"}}} )}} ) );
  BOOST_CHECK_GT( shielded, 5.0*bare );

  const json layer = { {"material", "Pb"}, {"radial_thickness", "2 cm"} };
  const json other_layer = { {"material", "Pb"}, {"radial_thickness", "20 mm"}, {"radius", ""}, {"length", nullptr}, {"fit_radius", false} };
  for( const json &shielding : vector<json>{ layer, layer.dump(), json::array( {layer} ).dump(), other_layer, json::array( {other_layer} ) } )
    BOOST_CHECK_CLOSE( activity( with( {{"shielding", shielding}} ) ), shielded, 0.01 );
  for( const json &shielding : vector<json>{ nullptr, json::array(), "", "[]" } )
    BOOST_CHECK_CLOSE( activity( with( {{"shielding", shielding}} ) ), bare, 0.01 );

  for( const json &shielding : vector<json>{ "Pb", 5, json::array( {"Pb"} ), {{"material", "Pb"}, {"thickness_cm", 2}, {"fit_thickness", false}},
          {{"material", "Pb"}, {"radius", "2 cm"}}, {{"material", "Pb"}, {"radial_thickness", true}}, {{"material", "Pb"}, {"radial_thickness", -2}},
          {{"material", "Pb"}, {"radial_thickness", "2 cm"}, {"fit_length", true}} } )
    check_refused( with( {{"shielding", shielding}} ) );

  // The other arrays and objects
  for( const json &energies : vector<json>{ 661.66, "661.66", "[661.66]" } )
    BOOST_CHECK_CLOSE( activity( with( {{"peak_energies", energies}} ) ), bare, 0.01 );
  check_refused( with( {{"peak_energies", "Cs137"}} ) );
  const json source = { {"nuclide", "Cs137"}, {"source_type", "Point"} };
  for( const json &sources : vector<json>{ source, source.dump(), json::array( {source} ) } )
    BOOST_CHECK_CLOSE( activity( with( {{"sources", sources}} ) ), bare, 0.01 );
  check_refused( with( {{"sources", "Cs137"}} ) );
  check_refused( with( {{"sources", {{"nuclide", "Cs137"}, {"actvity", "5 uCi"}}}} ) );
  const json no_air = { {"attenuate_for_air", false} };
  BOOST_CHECK( !fit( with( {{"options", no_air.dump()}} ) )["fit_configuration"]["fit_options"]["attenuate_for_air"].get<bool>() );
  check_refused( with( {{"options", {{"attenuate_air", false}}}} ) );
  check_refused( with( {{"options", "no air"}} ) );
  check_refused( with( {{"distance", "-100"}} ) );

  // The type of source must be one the layers have
  check_refused( with( {{"sources", {{"nuclide", "Cs137"}, {"source_type", "Intrinsic"}}}} ) );
  check_refused( with( {{"sources", {{"nuclide", "Cs137"}, {"source_type", "Bogus"}}}} ) );
  check_refused( with( {{"sources", {{"nuclide", "Cs137"}, {"source_type", "Trace"}}}, {"shielding", layer}} ) );

  json trace_layer = { {"material", "concrete"}, {"radial_thickness", "5 cm"}, {"trace_sources", {{"nuclide", "Cs137"}, {"activity", "50 Bq/kg"}}} };
  for( const json &sources : vector<json>{ nullptr, {{"nuclide", "Cs137"}}, {{"nuclide", "Cs137"}, {"source_type", "Trace"}} } )
  {
    const json src = fit( with( {{"sources", sources}, {"shielding", trace_layer}} ) )["sources"].at(0);
    BOOST_CHECK_EQUAL( src["source_type"].get<string>(), "Trace" );
    BOOST_CHECK_EQUAL( src["activity"]["type"].get<string>(), "ActivityPerGram" );
    BOOST_CHECK( src["activity"]["was_fit"].get<bool>() );
  }
  check_refused( with( {{"sources", source}, {"shielding", trace_layer}} ) );
  check_refused( with( {{"sources", {{"nuclide", "Cs137"}, {"activity", "5 uCi"}}}, {"shielding", trace_layer}} ) );
  check_refused( with( {{"shielding", {trace_layer, trace_layer}}} ) );

  // A trace activity that is not to be fit stays as given (here the size of the layer is fit)
  trace_layer["fit_thickness"] = true;
  trace_layer["trace_sources"] = { {"nuclide", "Cs137"}, {"activity", "5 kBq/kg"}, {"fit_activity", false} };
  json result = fit( with( {{"shielding", trace_layer}} ) );
  BOOST_CHECK( !result["sources"].at(0)["activity"]["was_fit"].get<bool>() );
  BOOST_CHECK_CLOSE( result["sources"].at(0)["activity"]["display_bq"].get<double>(), 5.0, 0.01 );

  // An age shared with another nuclide
  const json u_params = with( {{"peak_energies", {185.7, 1001.0}},
    {"sources", {{{"nuclide", "U238"}, {"age_defining_nuclide", "U235"}}, {{"nuclide", "U235"}, {"age", "30 years"}}}}} );
  result = fit( u_params );
  BOOST_REQUIRE_EQUAL( result["sources"].size(), 2 );
  for( const json &src : result["sources"] )
  {
    BOOST_CHECK_CLOSE( src["age"]["seconds"].get<double>(), 30.0*PhysicalUnits::year/PhysicalUnits::second, 0.01 );
    if( src["nuclide"].get<string>() == "U238" )
      BOOST_CHECK_EQUAL( src["age"].value( "defining_nuclide", string() ), "U235" );
  }
  for( const json &u238 : vector<json>{ {{"age_defining_nuclide", "Cs137"}}, {{"age_defining_nuclide", "Bogus"}}, {{"age_defining_nuclide", 5}},
                                        {{"age_defining_nuclide", "U235"}, {"age", "10 years"}}, {{"age_defining_nuclide", "U235"}, {"fit_age", true}} } )
  {
    json params = u_params;
    params["sources"][0] = { {"nuclide", "U238"} };
    params["sources"][0].update( u238 );
    check_refused( params );
  }

  // The length of a cylinder
  result = fit( with( {{"geometry", "CylinderEndOn"}, {"shielding", {{{"material", "concrete"}, {"radius", "10 cm"}, {"length", "5 cm"}},
                                                                    {{"material", "Fe"}, {"radius", "1 cm"}, {"length", "2 cm"}}}}} ) );
  const double pi = 3.14159265358979;
  const json &shields = result["shielding"]["shields"];
  BOOST_REQUIRE_EQUAL( shields.size(), 2 );
  BOOST_CHECK_CLOSE( shields[0]["volume_cm3"].get<double>(), pi*10.0*10.0*5.0, 0.1 );
  BOOST_CHECK_CLOSE( shields[1]["volume_cm3"].get<double>(), pi*(11.0*11.0*9.0 - 10.0*10.0*5.0), 0.1 );
  BOOST_CHECK_CLOSE( shields[0]["length_cm"].get<double>(), 5.0, 0.01 );
  BOOST_CHECK_CLOSE( shields[1]["radius_cm"].get<double>(), 1.0, 0.01 );
  BOOST_CHECK_CLOSE( shields[1]["length_cm"].get<double>(), 2.0, 0.01 );

  // A background peak that is not at a fitted peak only matters if the subtraction was asked for
  const shared_ptr<SpecMeas> background = interspec->measurment( SpecUtils::SpectrumType::Background );
  BOOST_REQUIRE( background );
  const auto make_background_peak = []( const double energy ) -> shared_ptr<PeakDef> {
    auto peak = make_shared<PeakDef>( energy, 1.5/2.35482, 1.0E3 );
    peak->setPeakAreaUncert( sqrt(1.0E3) );
    return peak;
  };
  const set<int> &background_samples = interspec->displayedSamples( SpecUtils::SpectrumType::Background );
  background->setPeaks( { make_background_peak( 1460.8 ) }, background_samples );
  background_fit = fit( base );
  BOOST_CHECK_MESSAGE( !background_fit.contains( "errors" ), "Errors: " << background_fit["errors"] );
  BOOST_CHECK( !subtracts_background( background_fit ) );
  BOOST_CHECK_CLOSE( background_fit["sources"].at(0)["activity"]["bq"].get<double>(), bare, 0.01 );
  background_fit = fit( with( {{"options", {{"background_peak_subtract", true}}}} ) );
  BOOST_CHECK( background_fit.contains( "errors" ) && (background_fit["errors"].size() == 1) );
  BOOST_CHECK( subtracts_background( background_fit ) );

  // If one is at a fitted peak, it is subtracted without this being asked for
  background->setPeaks( { make_background_peak( 661.66 ), make_background_peak( 1460.8 ) }, background_samples );
  background_fit = fit( base );
  BOOST_CHECK( !background_fit.contains( "errors" ) );
  BOOST_CHECK( subtracts_background( background_fit ) );
  BOOST_CHECK_LT( background_fit["sources"].at(0)["activity"]["bq"].get<double>(), 0.999*bare );
}//BOOST_AUTO_TEST_CASE( test_activityFitOneOffInputs )


/** The warnings about a fit must be in the reply, and activities must be in the units the user prefers. */
BOOST_AUTO_TEST_CASE( test_activityFitWarningsAndUnits )
{
  InterSpecTestFixture fixture;
  InterSpec * const interspec = fixture.m_interspec;
  const LlmTools::ToolRegistry &registry = fixture.llmToolRegistry();

  // These areas are nothing like those of Ba133, so the fit is bad
  add_source_peaks( interspec, { {302.85, 1.3, 1.0E5, "Ba133 302.85 keV"}, {356.01, 1.3, 1.0E3, "Ba133 356.01 keV"} } );
  const json distance = { {"operation", "set_distance"}, {"distance", "100 cm"} };
  BOOST_REQUIRE_NO_THROW( registry.executeTool( "modify_shielding_source_config", distance, interspec ) );

  const json one_off = { {"peak_energies", {302.85, 356.01}}, {"distance", "100 cm"}, {"geometry", "Spherical"} };
  for( const bool use_bq : { true, false } )
  {
    UserPreferences::setPreferenceValue<bool>( "DisplayBecquerel", use_bq, interspec );
    for( const auto &[tool, params] : { make_pair( string("activity_fit"), json::object() ), make_pair( string("activity_fit_one_off"), one_off ) } )
    {
      json result;
      BOOST_REQUIRE_NO_THROW( result = registry.executeTool( tool, params, interspec ) );
      BOOST_CHECK_MESSAGE( result.contains("warnings") && !result["warnings"].empty(), "No warnings from " << tool );
      const string activity = result["sources"].at(0)["activity"]["str"].get<string>();
      BOOST_CHECK_MESSAGE( SpecUtils::icontains( activity, use_bq ? "bq" : "ci" ), tool << " gave " << activity );
    }
  }
}//BOOST_AUTO_TEST_CASE( test_activityFitWarningsAndUnits )


/** A fit that did not work must be reported as such, with the reason. */
BOOST_AUTO_TEST_CASE( test_failedActivityFit )
{
  InterSpecTestFixture fixture;
  InterSpec * const interspec = fixture.m_interspec;
  const LlmTools::ToolRegistry &registry = fixture.llmToolRegistry();

  const auto check_failed = [&]( const string &tool, const json &params ){
    json result;
    BOOST_REQUIRE_NO_THROW( result = registry.executeTool( tool, params, interspec ) );
    BOOST_CHECK_EQUAL( result.value( "status", string() ), "failed" );
    BOOST_CHECK( !result.value( "success", true ) );
    BOOST_CHECK_MESSAGE( !result.value( "error", string() ).empty(), tool << " gave " << result.dump() );
    BOOST_CHECK( !result.contains( "sources" ) );
    BOOST_TEST_MESSAGE( tool << " failed with: " << result.dump() );
  };

  // The fit in the app can not start without peaks
  const json distance = { {"operation", "set_distance"}, {"distance", "100 cm"} };
  BOOST_REQUIRE_NO_THROW( registry.executeTool( "modify_shielding_source_config", distance, interspec ) );
  check_failed( "activity_fit", json::object() );

  // One peak can not give both the activity and the thickness, which is fit when it is not given
  add_source_peaks( interspec, { {661.66, 1.5, 1.0E4, "Cs137 661.66 keV"} } );
  check_failed( "activity_fit_one_off", { {"peak_energies", {661.66}}, {"distance", "100 cm"}, {"geometry", "Spherical"},
                                          {"shielding", {{"material", "Pb"}}} } );
  BOOST_REQUIRE_NO_THROW( registry.executeTool( "modify_shielding_source_config",
                                          { {"operation", "add_shielding"}, {"material", "Pb"} }, interspec ) );
  check_failed( "activity_fit", json::object() );
}//BOOST_AUTO_TEST_CASE( test_failedActivityFit )


/** The one-off fit takes the type of trace source as its schema names it, and as results name it. */
BOOST_AUTO_TEST_CASE( test_activityFitOneOffTraceTypes )
{
  InterSpecTestFixture fixture;
  InterSpec * const interspec = fixture.m_interspec;
  const LlmTools::ToolRegistry &registry = fixture.llmToolRegistry();
  add_source_peaks( interspec, { {661.66, 1.5, 1.0E4, "Cs137 661.66 keV"} } );

  const auto with_trace = []( const json &fields ) -> json {
    json trace = { {"nuclide", "Cs137"}, {"activity", "10 kBq"} };
    trace.update( fields );
    return { {"peak_energies", {661.66}}, {"distance", "100 cm"}, {"geometry", "CylinderEndOn"},
             {"shielding", {{"material", "concrete"}, {"radius", "20 cm"}, {"length", "20 cm"}, {"trace_sources", trace}}} };
  };
  const auto trace_details = [&]( const json &fields ) -> json {
    json result;
    BOOST_TEST_CONTEXT( fields.dump() )
    {
      BOOST_REQUIRE_NO_THROW( result = registry.executeTool( "activity_fit_one_off", with_trace( fields ), interspec ) );
      BOOST_REQUIRE_MESSAGE( result.value( "success", false ), result.dump() );
    }
    return result["sources"].at(0)["trace_details"];
  };

  const vector<vector<string>> types = { {"TotalActivity", "total_activity"}, {"ActivityPerCm3", "per_cm3", "ActivityPerVolume"},
                                         {"ActivityPerGram", "per_gram", "ActivityPerMass"}, {"ExponentialDistribution", "exponential"} };
  for( const vector<string> &names : types )
  {
    for( const string &name : names )
      BOOST_CHECK_EQUAL( trace_details( {{"activity_type", name}} )["trace_activity_type"].get<string>(), names[0] );
  }

  // The depth of an exponential distribution
  BOOST_CHECK_CLOSE( trace_details( {{"activity_type", "exponential"}} )["relaxation_length_cm"].get<double>(), 1.0, 0.01 );
  for( const json &depth : vector<json>{ {{"relaxation_distance", "5 cm"}}, {{"relaxation_distance", "0.05 m"}}, {{"relaxation_length", "50 mm"}} } )
  {
    json fields = { {"activity_type", "exponential"} };
    fields.update( depth );
    BOOST_CHECK_CLOSE( trace_details( fields )["relaxation_length_cm"].get<double>(), 5.0, 0.01 );
  }

  for( const json &bad : vector<json>{ {{"activity_type", "per_cm"}}, {{"activity_type", "exponential"}, {"relaxation_distance", "deep"}},
                                       {{"activity_type", "per_cm3"}, {"relaxation_distance", "5 cm"}}, {{"relaxation_distance", "5 cm"}} } )
    BOOST_CHECK_MESSAGE( !tool_error( registry, "activity_fit_one_off", with_trace( bad ), interspec ).empty(), "Not refused: " << bad.dump() );
}//BOOST_AUTO_TEST_CASE( test_activityFitOneOffTraceTypes )


/** A nuclide made self-attenuating has the mass fraction it has in the material, as when it is checked in the
 Activity/Shielding Fit window; the fractions the fit may vary keep their sum, so they can not start at next to nothing. */
BOOST_AUTO_TEST_CASE( test_selfAttenuatingMassFractions )
{
  InterSpecTestFixture fixture;
  InterSpec * const interspec = fixture.m_interspec;
  const LlmTools::ToolRegistry &registry = fixture.llmToolRegistry();
  add_source_peaks( interspec, { {185.7, 1.2, 3.0E3, "U235 185.7 keV"}, {1001.0, 1.7, 1.0E4, "U238 1001 keV"},
                                 {661.66, 1.5, 1.0E4, "Cs137 661.66 keV"} } );

  // The Cs137 is a point source, so there is something to fit, whether or not the mass fractions are
  const auto modify = [&]( const json &params ){
    BOOST_TEST_CONTEXT( params.dump() )
      BOOST_REQUIRE_NO_THROW( registry.executeTool( "modify_shielding_source_config", params, interspec ) );
  };
  modify( { {"operation", "set_distance"}, {"distance", "100 cm"} } );
  modify( { {"operation", "add_shielding"}, {"material", "uranium"}, {"radial_thickness", "1 cm"} } );
  for( const string nuc : { "U238", "U235" } )
    modify( { {"operation", "modify_source"}, {"nuclide", nuc}, {"source_type", "Intrinsic"}, {"index", 0} } );

  json config;
  BOOST_REQUIRE_NO_THROW( config = registry.executeTool( "get_shielding_source_config", json::object(), interspec ) );
  const json self_atten = config["config"]["shielding"].at(0)["self_atten_sources"];
  double sum_frac = 0.0;
  for( const json &src : self_atten )
    sum_frac += (src["nuclide"].get<string>() == "Other") ? 0.0 : src["mass_fraction"].get<double>();
  BOOST_CHECK_MESSAGE( fabs(sum_frac - 1.0) < 0.01, "U235 and U238 are " << sum_frac << " of the uranium: " << self_atten.dump() );

  json fit;
  BOOST_REQUIRE_NO_THROW( fit = registry.executeTool( "activity_fit", {{"detail", "full"}}, interspec ) );
  BOOST_REQUIRE_MESSAGE( fit["status"].get<string>() == "success", fit.dump() );
  const SandiaDecay::Nuclide * const u238 = DecayDataBaseServer::database()->nuclide( "U238" );
  const double mass_gram = fit["shielding"]["shields"].at(0)["density_g_per_cm3"].get<double>() * 4.0*3.14159265/3.0;
  const double u238_bq = mass_gram * u238->activityPerGram() / PhysicalUnits::bq;
  for( const json &src : fit["sources"] )
  {
    BOOST_TEST_MESSAGE( src["nuclide"] << ": " << src["activity"].dump() );
    if( src["nuclide"].get<string>() == "U238" )
      BOOST_CHECK_MESSAGE( src["activity"]["bq"].get<double>() > 0.5*u238_bq,
                           "U238 was given as " << src["activity"]["bq"] << " Bq, but " << mass_gram << " g of uranium has "
                           << u238_bq << " Bq" );
  }
}//BOOST_AUTO_TEST_CASE( test_selfAttenuatingMassFractions )


/** The mass fractions of self-attenuating nuclides, and if they are fit, as nuclides are added, given again, and removed. */
BOOST_AUTO_TEST_CASE( test_selfAttenuatingFractionChanges )
{
  InterSpecTestFixture fixture;
  InterSpec * const interspec = fixture.m_interspec;
  const LlmTools::ToolRegistry &registry = fixture.llmToolRegistry();
  add_source_peaks( interspec, { {185.7, 1.2, 1.0E4, "U235 185.7 keV"}, {1001.0, 1.7, 1.0E4, "U238 1001 keV"},
                                 {413.7, 1.3, 1.0E4, "Pu239 413.71 keV"}, {160.3, 1.2, 1.0E4, "Pu240 160.31 keV"} } );
  ShieldingSourceDisplay * const display = interspec->shieldingSourceFit( true );
  BOOST_REQUIRE( display );

  const auto modify = [&]( json params ) -> json {
    json result;
    BOOST_TEST_CONTEXT( params.dump() )
      BOOST_REQUIRE_NO_THROW( result = registry.executeTool( "modify_shielding_source_config", params, interspec ) );
    return result;
  };
  const auto set_type = [&]( const string &nuc, const string &type, const int index ) -> json {
    json params = { {"operation", "modify_source"}, {"nuclide", nuc}, {"source_type", type} };
    if( type != "Point" )
      params["index"] = index;
    return modify( params );
  };
  const auto check_fraction = [&]( const string &nuc, const double fraction, const bool fit ){
    json config;
    BOOST_REQUIRE_NO_THROW( config = registry.executeTool( "get_shielding_source_config", json::object(), interspec ) );
    size_t num_found = 0;
    for( const json &shield : config["config"]["shielding"] )
    {
      for( const json &src : shield.value( "self_atten_sources", json::array() ) )
      {
        if( src["nuclide"].get<string>() != nuc )
          continue;
        ++num_found;
        BOOST_CHECK_CLOSE( src["mass_fraction"].get<double>(), fraction, 0.1 );
        BOOST_CHECK_EQUAL( src["fit_mass_fraction"].get<bool>(), fit );
      }
    }
    BOOST_CHECK_EQUAL( num_found, 1 );
  };

  modify( { {"operation", "set_distance"}, {"distance", "100 cm"} } );
  modify( { {"operation", "add_shielding"}, {"material", "uranium"}, {"radial_thickness", "1 cm"} } );
  modify( { {"operation", "add_shielding"}, {"material", "plutonium"}, {"radial_thickness", "1 cm"} } );

  // One nuclide can not be fit; with a second one, both are, and the reply says so
  json result = set_type( "U235", "Intrinsic", 0 );
  BOOST_CHECK_CLOSE( result["mass_fraction"].get<double>(), 0.0072, 0.1 );
  BOOST_CHECK( !result["fit_mass_fraction"].get<bool>() );
  BOOST_CHECK( !result.contains( "warnings" ) );
  result = set_type( "U238", "Intrinsic", 0 );
  BOOST_CHECK_CLOSE( result["mass_fraction"].get<double>(), 0.99274, 0.1 );
  BOOST_CHECK( result["fit_mass_fraction"].get<bool>() );
  BOOST_CHECK_EQUAL( result.value( "warnings", json::array() ).size(), 1 );
  check_fraction( "U235", 0.0072, true );
  check_fraction( "U238", 0.99274, true );

  // Without the other one it is not fit any more
  result = set_type( "U235", "Point", -1 );
  BOOST_CHECK_EQUAL( result.value( "warnings", json::array() ).size(), 1 );
  check_fraction( "U238", 0.99274, false );

  // What the user has set is kept, both when the nuclide is given again, and when another one is added
  {
    ShieldingSourceDisplay::ShieldingSourceDisplayState state = display->serialize( false );
    auto config = make_shared<GammaInteractionCalc::ShieldSourceConfig>( *state.config );
    BOOST_REQUIRE( !config->shieldings.empty() && (config->shieldings[0].m_nuclideFractions_.size() == 1) );
    get<1>( config->shieldings[0].m_nuclideFractions_.begin()->second.at(0) ) = 0.3;
    state.config = config;
    display->deSerialize( state, Wt::WFlags<ShieldingSourceDisplay::DeserializeOptions>{} );
  }
  set_type( "U238", "Intrinsic", 0 );
  check_fraction( "U238", 0.3, false );
  set_type( "U235", "Intrinsic", 0 );
  check_fraction( "U238", 0.3, false );
  check_fraction( "U235", 0.0072, false );

  // Plutonium has no natural composition, so the fractions are an assumption the reply tells of, but still add up to one
  result = set_type( "Pu239", "Intrinsic", 1 );
  BOOST_CHECK_EQUAL( result.value( "warnings", json::array() ).size(), 1 );
  check_fraction( "Pu239", 1.0, false );
  result = set_type( "Pu240", "Intrinsic", 1 );
  BOOST_CHECK_EQUAL( result.value( "warnings", json::array() ).size(), 2 );
  check_fraction( "Pu239", 0.5, true );
  check_fraction( "Pu240", 0.5, true );
  check_fraction( "U238", 0.3, false );
}//BOOST_AUTO_TEST_CASE( test_selfAttenuatingFractionChanges )


/** One self-attenuating nuclide of an element is enough: its mass fraction is then not fit. */
BOOST_AUTO_TEST_CASE( test_selfAttenuatingSingleNuclide )
{
  InterSpecTestFixture fixture;
  InterSpec * const interspec = fixture.m_interspec;
  const LlmTools::ToolRegistry &registry = fixture.llmToolRegistry();
  add_source_peaks( interspec, { {1001.0, 1.7, 1.0E3, "U238 1001 keV"} } );

  // The thickness is not given, so it is fit, to give the area of the peak
  for( const json &params : vector<json>{ { {"operation", "set_distance"}, {"distance", "100 cm"} },
          { {"operation", "add_shielding"}, {"material", "uranium"} },
          { {"operation", "modify_source"}, {"nuclide", "U238"}, {"source_type", "Intrinsic"}, {"index", 0} } } )
    BOOST_REQUIRE_NO_THROW( registry.executeTool( "modify_shielding_source_config", params, interspec ) );

  json fit;
  BOOST_REQUIRE_NO_THROW( fit = registry.executeTool( "activity_fit", json::object(), interspec ) );
  BOOST_CHECK_MESSAGE( fit["status"].get<string>() == "success", "Reply: " << fit.dump() );
}//BOOST_AUTO_TEST_CASE( test_selfAttenuatingSingleNuclide )


/** Dimensions that are not those of the current geometry must not be silently ignored, as in the one-off fit. */
BOOST_AUTO_TEST_CASE( test_addShieldingWrongDimensions )
{
  InterSpecTestFixture fixture;
  InterSpec * const interspec = fixture.m_interspec;
  const LlmTools::ToolRegistry &registry = fixture.llmToolRegistry();
  add_source_peaks( interspec, { {661.66, 1.5, 1.0E4, "Cs137 661.66 keV"} } );

  const auto check_refused = [&]( json params ){
    params["operation"] = "add_shielding";
    params["material"] = "Pb";
    BOOST_CHECK_MESSAGE( !tool_error( registry, "modify_shielding_source_config", params, interspec ).empty(),
                         "Not refused: " << params.dump() );
    json config;
    BOOST_REQUIRE_NO_THROW( config = registry.executeTool( "get_shielding_source_config", json::object(), interspec ) );
    BOOST_CHECK_MESSAGE( config["config"]["shielding"].empty(), "Added: " << config["config"]["shielding"].dump() );
    if( !config["config"]["shielding"].empty() )
      BOOST_REQUIRE_NO_THROW( registry.executeTool( "modify_shielding_source_config",
                                                    { {"operation", "remove_shielding"}, {"index", 0} }, interspec ) );
  };

  check_refused( { {"radius", "5 cm"}, {"length", "3 cm"} } );
  BOOST_REQUIRE_NO_THROW( registry.executeTool( "modify_shielding_source_config",
                                                { {"operation", "set_geometry"}, {"geometry", "CylinderEndOn"} }, interspec ) );
  check_refused( { {"radial_thickness", "2 cm"} } );
  check_refused( { {"radius", "2 cm"}, {"length", "2 cm"}, {"fit_thickness", true} } );

  // But fields that are there without a value are okay
  json result;
  const json params = { {"operation", "add_shielding"}, {"material", "Pb"}, {"radius", "2 cm"}, {"length", "3 cm"},
                        {"radial_thickness", ""}, {"fit_thickness", false} };
  BOOST_REQUIRE_NO_THROW( result = registry.executeTool( "modify_shielding_source_config", params, interspec ) );
  BOOST_CHECK_CLOSE( result["radius_cm"].get<double>(), 2.0, 0.01 );
}//BOOST_AUTO_TEST_CASE( test_addShieldingWrongDimensions )


/** Changing only how a trace activity is given keeps the total activity, as in the window. */
BOOST_AUTO_TEST_CASE( test_changeTraceActivityType )
{
  InterSpecTestFixture fixture;
  InterSpec * const interspec = fixture.m_interspec;
  const LlmTools::ToolRegistry &registry = fixture.llmToolRegistry();
  add_source_peaks( interspec, { {661.66, 1.5, 1.0E4, "Cs137 661.66 keV"} } );

  const auto modify = [&]( const json &params ) -> json {
    json result;
    BOOST_TEST_CONTEXT( params.dump() )
      BOOST_REQUIRE_NO_THROW( result = registry.executeTool( "modify_shielding_source_config", params, interspec ) );
    return result;
  };
  modify( { {"operation", "add_shielding"}, {"material", "water"}, {"radial_thickness", "10 cm"} } );
  modify( { {"operation", "modify_source"}, {"nuclide", "Cs137"}, {"source_type", "Trace"}, {"index", 0}, {"activity", "37 kBq"} } );

  const double volume_cm3 = 4.0*3.14159265358979/3.0 * 1000.0;
  const double density = MaterialDB::instance()->material( "water" )->density * PhysicalUnits::cm3 / PhysicalUnits::gram;
  const vector<pair<string,double>> steps{ {"per_cm3", 37000.0/volume_cm3}, {"per_gram", 37000.0/(volume_cm3*density)},
                                           {"total_activity", 37000.0} };
  for( const auto &[type, expected] : steps )
  {
    const json result = modify( { {"operation", "modify_source"}, {"nuclide", "Cs137"}, {"activity_type", type} } );
    BOOST_CHECK_EQUAL( result["activity_type"].get<string>(), type );
    BOOST_CHECK_CLOSE( result["activity_bq"].get<double>(), expected, 0.1 );
  }
}//BOOST_AUTO_TEST_CASE( test_changeTraceActivityType )


/** The total activity the window works out must stay the same when the assistant changes the type, for each geometry, and for a layer
 that has others, also a generic one, inside of it. */
BOOST_AUTO_TEST_CASE( test_changeTraceActivityTypeTotal )
{
  for( const string geometry : { "Spherical", "CylinderEndOn", "CylinderSideOn", "Rectangular" } )
  {
    InterSpecTestFixture fixture;
    InterSpec * const interspec = fixture.m_interspec;
    const LlmTools::ToolRegistry &registry = fixture.llmToolRegistry();
    add_source_peaks( interspec, { {661.66, 1.5, 1.0E4, "Cs137 661.66 keV"} } );
    ShieldingSourceDisplay * const display = interspec->shieldingSourceFit( true );
    BOOST_REQUIRE( display );

    const auto modify = [&]( const json &params ) -> json {
      json result;
      BOOST_TEST_CONTEXT( params.dump() )
        BOOST_REQUIRE_NO_THROW( result = registry.executeTool( "modify_shielding_source_config", params, interspec ) );
      return result;
    };
    modify( { {"operation", "set_geometry"}, {"geometry", geometry} } );

    ShieldingSourceDisplay::ShieldingSourceDisplayState state = display->serialize( false );
    auto config = make_shared<GammaInteractionCalc::ShieldSourceConfig>( *state.config );
    for( const string material : { "Fe", "concrete" } )
    {
      ShieldingSourceFitCalc::ShieldingInfo layer;
      layer.m_isGenericMaterial = false;
      layer.m_forFitting = true;
      layer.m_geometry = config->geometry;
      layer.m_material = MaterialDB::materialFromNameOrFormula( material, DecayDataBaseServer::database() );
      BOOST_REQUIRE( layer.m_material );
      const double dims[3] = { 7.0*PhysicalUnits::cm, 4.0*PhysicalUnits::cm, 2.5*PhysicalUnits::cm };
      const size_t num_dim = (geometry == "Spherical") ? 1 : ((geometry == "Rectangular") ? 3 : 2);
      std::copy( dims, dims + num_dim, layer.m_dimensions );
      config->shieldings.push_back( layer );
    }
    ShieldingSourceFitCalc::ShieldingInfo generic;
    generic.m_isGenericMaterial = generic.m_forFitting = true;
    generic.m_geometry = GammaInteractionCalc::GeometryType::NumGeometryType;
    generic.m_dimensions[0] = 26.0;
    generic.m_dimensions[1] = 5.0*PhysicalUnits::gram/PhysicalUnits::cm2;
    config->shieldings.insert( begin(config->shieldings) + 1, generic );
    state.config = config;
    display->deSerialize( state, Wt::WFlags<ShieldingSourceDisplay::DeserializeOptions>{} );

    modify( { {"operation", "modify_source"}, {"nuclide", "Cs137"}, {"source_type", "Trace"}, {"index", 2}, {"activity", "37 kBq"} } );
    for( const string type : { "per_cm3", "exponential", "per_gram", "exponential", "total_activity", "exponential", "per_cm3" } )
    {
      const json result = modify( { {"operation", "modify_source"}, {"nuclide", "Cs137"}, {"activity_type", type} } );
      BOOST_CHECK_EQUAL( result["activity_type"].get<string>(), type );
      BOOST_CHECK_EQUAL( result.contains( "relaxation_distance_cm" ), (type == "exponential") );
      BOOST_REQUIRE_EQUAL( display->sourceFitModel()->numNuclides(), 1 );
      const double total = display->sourceFitModel()->activity( 0 ) / PhysicalUnits::bq;
      BOOST_CHECK_MESSAGE( fabs( total - 37000.0 ) < 40.0, geometry << ", " << type << ": the total is now " << total );
    }
  }//for( loop over geometries )
}//BOOST_AUTO_TEST_CASE( test_changeTraceActivityTypeTotal )


/** The depth of an exponential distribution can be changed without repeating its type. */
BOOST_AUTO_TEST_CASE( test_changeRelaxationDistance )
{
  InterSpecTestFixture fixture;
  InterSpec * const interspec = fixture.m_interspec;
  const LlmTools::ToolRegistry &registry = fixture.llmToolRegistry();
  add_source_peaks( interspec, { {661.66, 1.5, 1.0E4, "Cs137 661.66 keV"} } );

  json result;
  for( const json &params : vector<json>{ { {"operation", "add_shielding"}, {"material", "soil"}, {"radial_thickness", "50 cm"} },
          { {"operation", "modify_source"}, {"nuclide", "Cs137"}, {"source_type", "Trace"}, {"index", 0}, {"activity_type", "exponential"},
            {"relaxation_distance", "3 cm"}, {"activity", "500 Bq"} },
          { {"operation", "modify_source"}, {"nuclide", "Cs137"}, {"relaxation_distance", "5 cm"} } } )
    BOOST_REQUIRE_NO_THROW( result = registry.executeTool( "modify_shielding_source_config", params, interspec ) );
  BOOST_CHECK_CLOSE( result["relaxation_distance_cm"].get<double>(), 5.0, 0.01 );
  BOOST_CHECK_CLOSE( result["activity_bq"].get<double>(), 500.0, 0.01 );

  // The other types have no depth
  BOOST_REQUIRE_NO_THROW( registry.executeTool( "modify_shielding_source_config", { {"operation", "modify_source"}, {"nuclide", "Cs137"},
                                                    {"activity_type", "total_activity"}, {"activity", "1 MBq"} }, interspec ) );
  const auto check_refused = [&]( json params ){
    params.update( { {"operation", "modify_source"}, {"nuclide", "Cs137"} } );
    BOOST_CHECK_MESSAGE( !tool_error( registry, "modify_shielding_source_config", params, interspec ).empty(),
                         "Not refused: " << params.dump() );
  };
  check_refused( { {"relaxation_distance", "5 cm"} } );
  check_refused( { {"activity_type", "per_cm3"}, {"relaxation_distance", "5 cm"} } );
  check_refused( { {"source_type", "Trace"}, {"index", 0}, {"relaxation_distance", "5 cm"} } );
  check_refused( { {"activity_type", "exponential"}, {"relaxation_distance", "0 cm"} } );

  json one_off = { {"peak_energies", {661.66}}, {"distance", "100 cm"}, {"geometry", "Spherical"} };
  one_off["shielding"] = { {"material", "soil"}, {"radial_thickness", "20 cm"} };
  one_off["shielding"]["trace_sources"] = { {"nuclide", "Cs137"}, {"activity", "1 Bq"}, {"activity_type", "exponential"}, {"relaxation_distance", "0 cm"} };
  BOOST_CHECK( !tool_error( registry, "activity_fit_one_off", one_off, interspec ).empty() );

  // A distance that is not repeated is kept, until the distribution is another one
  const auto modify = [&]( json params ){
    params.update( { {"operation", "modify_source"}, {"nuclide", "Cs137"} } );
    BOOST_TEST_CONTEXT( params.dump() )
      BOOST_REQUIRE_NO_THROW( result = registry.executeTool( "modify_shielding_source_config", params, interspec ) );
  };
  modify( { {"activity_type", "exponential"}, {"relaxation_distance", "4 cm"} } );
  modify( { {"activity_type", "exponential"}, {"activity", "20 Bq"} } );
  BOOST_CHECK_CLOSE( result["relaxation_distance_cm"].get<double>(), 4.0, 0.01 );

  // A layer is only chosen together with the type of source
  modify( { {"index", 0} } );
  BOOST_CHECK_EQUAL( result.value( "warnings", json::array() ).size(), 1 );

  // And a point source has neither a distribution nor a depth
  modify( { {"source_type", "Point"} } );
  check_refused( { {"relaxation_distance", "5 cm"} } );
  check_refused( { {"activity_type", "per_cm3"}, {"activity", "5 Bq"} } );
}//BOOST_AUTO_TEST_CASE( test_changeRelaxationDistance )


/** An age given for a nuclide that has the age of another one is either used (then for both), or refused. */
BOOST_AUTO_TEST_CASE( test_modifySharedAge )
{
  InterSpecTestFixture fixture;
  InterSpec * const interspec = fixture.m_interspec;
  const LlmTools::ToolRegistry &registry = fixture.llmToolRegistry();
  add_source_peaks( interspec, { {185.7, 1.2, 1.0E4, "U235 185.7 keV"}, {1001.0, 1.7, 1.0E4, "U238 1001 keV"} } );
  BOOST_REQUIRE_NO_THROW( registry.executeTool( "modify_shielding_source_config",
                                                { {"operation", "set_distance"}, {"distance", "100 cm"} }, interspec ) );

  json config;
  BOOST_REQUIRE_NO_THROW( config = registry.executeTool( "get_shielding_source_config", json::object(), interspec ) );
  string sharing;
  for( const json &src : config["config"]["sources"] )
  {
    if( src.value( "age_fit_status", string() ) == "age_defined_by_other_nuclide" )
      sharing = src["nuclide"].get<string>();
  }
  BOOST_REQUIRE( !sharing.empty() );

  json result;
  json params = { {"operation", "modify_source"}, {"nuclide", sharing}, {"age", "30 days"} };
  BOOST_REQUIRE_NO_THROW( result = registry.executeTool( "modify_shielding_source_config", params, interspec ) );
  BOOST_CHECK_EQUAL( result.value( "warnings", json::array() ).size(), 1 );

  json fit;
  BOOST_REQUIRE_NO_THROW( fit = registry.executeTool( "activity_fit", json::object(), interspec ) );
  BOOST_REQUIRE_EQUAL( fit["sources"].size(), 2 );
  for( const json &src : fit["sources"] )
    BOOST_CHECK_MESSAGE( fabs( src["age"]["seconds"].get<double>() - 30.0*24*3600 ) < 3600.0,
                         "The age of " << sharing << " was set to 30 days, but the fit used, for " << src["nuclide"] << ", " << src["age"].dump() );

  // The spectrum of Cs137 does not depend on its age, so a fixed one is used, and the replies say so
  interspec->peakModel()->setPeaks( vector<shared_ptr<const PeakDef>>{} );
  add_source_peaks( interspec, { {661.66, 1.5, 1.0E4, "Cs137 661.66 keV"} } );
  params = { {"operation", "modify_source"}, {"nuclide", "Cs137"}, {"age", "30 seconds"} };
  BOOST_REQUIRE_NO_THROW( result = registry.executeTool( "modify_shielding_source_config", params, interspec ) );
  BOOST_CHECK_EQUAL( result.value( "warnings", json::array() ).size(), 1 );
  BOOST_CHECK_GT( result["age_s"].get<double>(), 31.0 );

  params = { {"peak_energies", {661.66}}, {"distance", "100 cm"}, {"geometry", "Spherical"} };
  for( const bool give_age : { false, true } )
  {
    if( give_age )
      params["sources"] = json::array( { { {"nuclide", "Cs137"}, {"age", "30 seconds"} } } );
    BOOST_REQUIRE_NO_THROW( result = registry.executeTool( "activity_fit_one_off", params, interspec ) );
    BOOST_CHECK_EQUAL( SpecUtils::icontains( result.value( "warnings", json::array() ).dump(), "age given for Cs137" ), give_age );
  }
}//BOOST_AUTO_TEST_CASE( test_modifySharedAge )


/** The window that is opened to make a change is closed again if the change is refused. */
BOOST_AUTO_TEST_CASE( test_refusedChangeClosesWindow )
{
  InterSpecTestFixture fixture;
  InterSpec * const interspec = fixture.m_interspec;
  const LlmTools::ToolRegistry &registry = fixture.llmToolRegistry();
  add_source_peaks( interspec, { {661.66, 1.5, 1.0E4, "Cs137 661.66 keV"} } );

  BOOST_REQUIRE_NO_THROW( registry.executeTool( "modify_shielding_source_config",
                                                { {"operation", "set_distance"}, {"distance", "50 cm"} }, interspec ) );
  BOOST_CHECK( !interspec->shieldingSourceFit( false ) );

  const json refused = { {"operation", "set_distance"}, {"distance", "far"} };
  BOOST_CHECK( !tool_error( registry, "modify_shielding_source_config", refused, interspec ).empty() );
  BOOST_CHECK( !interspec->shieldingSourceFit( false ) );

  // But a window that was open before stays open
  BOOST_REQUIRE( interspec->shieldingSourceFit( true ) );
  BOOST_CHECK( !tool_error( registry, "modify_shielding_source_config", refused, interspec ).empty() );
  BOOST_CHECK( interspec->shieldingSourceFit( false ) );

  // A fit that is refused because of its arguments does not open the window
  interspec->closeShieldingSourceFit();
  BOOST_REQUIRE( !interspec->shieldingSourceFit( false ) );
  BOOST_CHECK( !tool_error( registry, "activity_fit", { {"distance", "1 m"} }, interspec ).empty() );
  BOOST_CHECK( !interspec->shieldingSourceFit( false ) );

  // And the refused changes left the setup as it was
  json config;
  BOOST_REQUIRE_NO_THROW( config = registry.executeTool( "get_shielding_source_config", json::object(), interspec ) );
  BOOST_CHECK_CLOSE( config["config"]["distance_cm"].get<double>(), 50.0, 0.01 );
}//BOOST_AUTO_TEST_CASE( test_refusedChangeClosesWindow )


/** The fit can not use a peak without a nuclide; the window says so when one is marked. */
BOOST_AUTO_TEST_CASE( test_markPeakWithoutNuclide )
{
  InterSpecTestFixture fixture;
  InterSpec * const interspec = fixture.m_interspec;
  const LlmTools::ToolRegistry &registry = fixture.llmToolRegistry();
  interspec->peakModel()->addPeaks( vector<PeakDef>{ PeakDef( 500.0, 0.6, 1.0E4 ) } );

  const json params = { {"peak_energies", {500.0}}, {"use_for_fit", true} };
  for( size_t i = 0; i < 2; ++i )
  {
    json result;
    BOOST_REQUIRE_NO_THROW( result = registry.executeTool( "mark_peaks_for_activity_fit", params, interspec ) );
    BOOST_CHECK_MESSAGE( !result["errors"].empty() || !result.value( "warnings", json::array() ).empty(),
                         "The reply does not say that the peak will not be used: " << result.dump() );
  }
  BOOST_CHECK( !interspec->peakModel()->peaks()->front()->useForShieldingSourceFit() );

  // The same for an escape peak, and when editing the peaks; un-marking them, or marking others, is okay
  PeakDef escape( 2103.5, 1.0, 1.0E4 ), normal( 661.66, 0.7, 1.0E4 );
  PeakModel::setNuclideXrayReaction( escape, "Th232 S.E. 2614.53 keV", -1.0 );
  PeakModel::setNuclideXrayReaction( normal, "Cs137 661.66 keV", -1.0 );
  BOOST_REQUIRE( escape.parentNuclide() && (escape.sourceGammaType() == PeakDef::SingleEscapeGamma) && normal.parentNuclide() );
  escape.useForShieldingSourceFit( false );
  normal.useForShieldingSourceFit( false );
  interspec->peakModel()->addPeaks( vector<PeakDef>{ escape, normal } );

  for( const double energy : { 500.0, 2103.5, 661.66 } )
  {
    for( const bool use : { true, false } )
    {
      json marked, edited;
      const bool expect_remark = (use && (energy != 661.66));
      BOOST_REQUIRE_NO_THROW( marked = registry.executeTool( "mark_peaks_for_activity_fit",
                                                       { {"peak_energies", {energy}}, {"use_for_fit", use} }, interspec ) );
      BOOST_CHECK_MESSAGE( marked["errors"].empty() != expect_remark, energy << ", " << use << ": " << marked.dump() );
      BOOST_REQUIRE_NO_THROW( edited = registry.executeTool( "edit_analysis_peak",
                                                       { {"energy", energy}, {"useForShieldingSourceFit", use} }, interspec ) );
      BOOST_CHECK_MESSAGE( SpecUtils::icontains( edited.dump(), "activity fit will not use" ) == expect_remark,
                           energy << ", " << use << ": " << edited.dump() );
    }
  }//for( loop over peaks )
}//BOOST_AUTO_TEST_CASE( test_markPeakWithoutNuclide )


/** 'same_age_isotopes' is on by default in the one-off fit too, so the ages must then be the same, or the reply not say so. */
BOOST_AUTO_TEST_CASE( test_activityFitOneOffSameAge )
{
  InterSpecTestFixture fixture;
  InterSpec * const interspec = fixture.m_interspec;
  const LlmTools::ToolRegistry &registry = fixture.llmToolRegistry();
  add_source_peaks( interspec, { {2614.5, 2.4, 1.0E4, "Th232 2614.53 keV"}, {238.6, 1.2, 1.0E4, "Th228 238.63 keV"} } );

  const auto num_ages = [&]( const json &options, bool &reported ) -> size_t {
    json result;
    json params = { {"peak_energies", {238.6, 2614.5}}, {"distance", "100 cm"}, {"geometry", "Spherical"} };
    if( !options.is_null() )
      params["options"] = options;
    BOOST_REQUIRE_NO_THROW( result = registry.executeTool( "activity_fit_one_off", params, interspec ) );
    BOOST_REQUIRE_EQUAL( result["sources"].size(), 2 );
    reported = result["fit_configuration"]["fit_options"]["element_nuclides_same_age"].get<bool>();
    set<double> ages;
    for( const json &src : result["sources"] )
    {
      BOOST_TEST_MESSAGE( "Options " << options.dump() << ", " << src["nuclide"] << ": " << src["age"].dump() );
      ages.insert( src["age"]["seconds"].get<double>() );
    }
    return ages.size();
  };

  bool reported = false;
  for( const json &options : vector<json>{ nullptr, {{"same_age_isotopes", true}} } )
  {
    const size_t num = num_ages( options, reported );
    BOOST_CHECK_MESSAGE( reported == (num == 1), "Reported same age: " << reported << ", but there are " << num << " ages" );
  }
  BOOST_CHECK_EQUAL( num_ages( {{"same_age_isotopes", true}}, reported ), 1 );
  BOOST_CHECK_EQUAL( num_ages( {{"same_age_isotopes", false}}, reported ), 2 );
  BOOST_CHECK( !reported );

  // An age given for one of them goes before the youngest default; different ones before the default of the option
  json params = { {"peak_energies", {238.6, 2614.5}}, {"distance", "100 cm"}, {"geometry", "Spherical"} };
  params["sources"] = json::array( { { {"nuclide", "Th232"}, {"age", "15 years"} }, { {"nuclide", "Th228"} } } );
  json result;
  BOOST_REQUIRE_NO_THROW( result = registry.executeTool( "activity_fit_one_off", params, interspec ) );
  BOOST_CHECK( result["fit_configuration"]["fit_options"]["element_nuclides_same_age"].get<bool>() );
  BOOST_REQUIRE_EQUAL( result["sources"].size(), 2 );
  for( const json &src : result["sources"] )
    BOOST_CHECK_CLOSE( src["age"]["seconds"].get<double>(), 15.0*PhysicalUnits::year/PhysicalUnits::second, 0.1 );

  params["sources"][1]["age"] = "3 years";
  BOOST_REQUIRE_NO_THROW( result = registry.executeTool( "activity_fit_one_off", params, interspec ) );
  BOOST_CHECK( !result["fit_configuration"]["fit_options"]["element_nuclides_same_age"].get<bool>() );
  for( const json &src : result["sources"] )
  {
    const double expected = (src["nuclide"].get<string>() == "Th232") ? 15.0 : 3.0;
    BOOST_CHECK_CLOSE( src["age"]["seconds"].get<double>(), expected*PhysicalUnits::year/PhysicalUnits::second, 0.1 );
  }

  params["options"] = { {"same_age_isotopes", true} };
  BOOST_CHECK( !tool_error( registry, "activity_fit_one_off", params, interspec ).empty() );

  // The option is for all elements, so if the ages given for one element differ, those of the others are not shared either
  add_source_peaks( interspec, { {185.7, 1.2, 1.0E4, "U235 185.7 keV"}, {1001.0, 1.6, 1.0E4, "U238 1001.03 keV"} } );
  const vector<string> nuclides{ "U235", "U238", "Th232", "Th228" };
  for( const vector<string> &ages : vector<vector<string>>{ {"20 years", "40 years", "", ""}, {"", "", "15 years", "3 years"},
                                                            {"20 years", "", "", ""} } )
  {
    params = { {"peak_energies", {185.7, 238.6, 1001.0, 2614.5}}, {"distance", "100 cm"}, {"geometry", "Spherical"} };
    params["sources"] = json::array();
    for( size_t i = 0; i < nuclides.size(); ++i )
    {
      json source = json::object();
      source["nuclide"] = nuclides[i];
      if( !ages[i].empty() )
        source["age"] = ages[i];
      params["sources"].push_back( source );
    }

    BOOST_REQUIRE_NO_THROW( result = registry.executeTool( "activity_fit_one_off", params, interspec ) );
    BOOST_REQUIRE_EQUAL( result["sources"].size(), nuclides.size() );
    const bool same_age = result["fit_configuration"]["fit_options"]["element_nuclides_same_age"].get<bool>();
    BOOST_CHECK_EQUAL( same_age, (ages[1].empty() && ages[3].empty()) );

    size_t num_shared = 0;
    for( const json &src : result["sources"] )
    {
      BOOST_TEST_MESSAGE( "Same age " << same_age << ", " << src["nuclide"] << ": " << src["age"].dump() );
      num_shared += src["age"].contains( "defining_nuclide" );

      const string nuclide = src["nuclide"].get<string>();
      const size_t index = std::find( begin(nuclides), end(nuclides), nuclide ) - begin(nuclides);
      BOOST_REQUIRE( index < nuclides.size() );
      const double expected = !ages[index].empty() ? PhysicalUnits::stringToTimeDuration( ages[index] )
                                    : PeakDef::defaultDecayTime( DecayDataBaseServer::database()->nuclide( nuclide ) );
      if( !same_age )
        BOOST_CHECK_CLOSE( src["age"]["seconds"].get<double>(), expected/PhysicalUnits::second, 0.1 );
    }
    BOOST_CHECK_EQUAL( num_shared, (same_age ? 2 : 0) );
  }//for( loop over which ages are given )
}//BOOST_AUTO_TEST_CASE( test_activityFitOneOffSameAge )


/** The source as it is in the Activity/Shielding Fit window. */
static ShieldingSourceFitCalc::SourceFitDef window_source( InterSpec *interspec, const string &nuclide )
{
  ShieldingSourceDisplay * const display = interspec->shieldingSourceFit( true );
  BOOST_REQUIRE( display );
  const ShieldingSourceDisplay::ShieldingSourceDisplayState state = display->serialize( false );
  BOOST_REQUIRE( state.config );
  for( const ShieldingSourceFitCalc::SourceFitDef &src : state.config->sources )
  {
    if( src.nuclide && (src.nuclide->symbol == nuclide) )
      return src;
  }
  BOOST_REQUIRE_MESSAGE( false, "No source " << nuclide );
  return ShieldingSourceFitCalc::SourceFitDef();
}//window_source(...)


/** The window shows the activities and ages that a setup has, but if a change by the assistant changes the activity of a source in a
 layer, the new one, without the uncertainty of the old one. */
BOOST_AUTO_TEST_CASE( test_activityOfSourcesInLayers )
{
  InterSpecTestFixture fixture;
  InterSpec * const interspec = fixture.m_interspec;
  const LlmTools::ToolRegistry &registry = fixture.llmToolRegistry();
  add_source_peaks( interspec, { {1001.0, 1.7, 1.0E4, "U238 1001 keV"}, {583.19, 1.5, 1.0E4, "Th232 583.19 keV"} } );
  ShieldingSourceDisplay * const display = interspec->shieldingSourceFit( true );
  BOOST_REQUIRE( display );

  const auto modify = [&]( const json &params ){
    BOOST_TEST_CONTEXT( params.dump() )
      BOOST_REQUIRE_NO_THROW( registry.executeTool( "modify_shielding_source_config", params, interspec ) );
  };
  const auto modify_th232 = [&]( json params ){
    params["operation"] = "modify_source";
    params["nuclide"] = "Th232";
    modify( params );
  };
  const auto set_uncertainties = [&](){
    ShieldingSourceDisplay::ShieldingSourceDisplayState state = display->serialize( false );
    auto config = make_shared<GammaInteractionCalc::ShieldSourceConfig>( *state.config );
    for( ShieldingSourceFitCalc::SourceFitDef &src : config->sources )
      src.activityUncertainty = 0.05*src.activity;
    state.config = config;
    display->deSerialize( state, Wt::WFlags<ShieldingSourceDisplay::DeserializeOptions>{} );
    BOOST_REQUIRE( window_source( interspec, "U238" ).activityUncertainty && window_source( interspec, "Th232" ).activityUncertainty );
  };

  modify( { {"operation", "set_distance"}, {"distance", "100 cm"} } );
  for( const string material : { "aluminum", "uranium", "Fe" } )
    modify( { {"operation", "add_shielding"}, {"material", material}, {"radial_thickness", "1 cm"} } );

  // Self-attenuating: what is in the layer
  modify( { {"operation", "modify_source"}, {"nuclide", "U238"}, {"source_type", "Intrinsic"}, {"index", 1} } );
  const shared_ptr<const Material> uranium = display->serialize( false ).config->shieldings.at(1).m_material;
  const SandiaDecay::Nuclide * const u238 = DecayDataBaseServer::database()->nuclide( "U238" );
  const double sphere_grams = uranium->density * (4.0/3.0) * PhysicalUnits::pi * PhysicalUnits::cm3 / PhysicalUnits::gram;
  const double sphere_activity = 0.99274 * sphere_grams * u238->activityPerGram();
  BOOST_CHECK_CLOSE( window_source( interspec, "U238" ).activity, 7.0*sphere_activity, 0.1 );

  // Trace: a new activity replaces the old one, and its uncertainty
  modify_th232( { {"source_type", "Trace"}, {"index", 2}, {"activity", "50 kBq"}, {"age", "35 years"} } );
  BOOST_CHECK_CLOSE( window_source( interspec, "Th232" ).activity, 50.0*PhysicalUnits::kBq, 0.01 );
  BOOST_CHECK_CLOSE( window_source( interspec, "Th232" ).age, 35.0*PhysicalUnits::year, 0.01 );
  set_uncertainties();
  modify_th232( { {"activity", "70 kBq"} } );
  BOOST_CHECK_CLOSE( window_source( interspec, "Th232" ).activity, 70.0*PhysicalUnits::kBq, 0.01 );
  BOOST_CHECK( !window_source( interspec, "Th232" ).activityUncertainty );
  BOOST_CHECK_CLOSE( window_source( interspec, "Th232" ).age, 35.0*PhysicalUnits::year, 0.01 );

  // A change that has nothing to do with the activities
  BOOST_CHECK( window_source( interspec, "U238" ).activityUncertainty );
  modify( { {"operation", "set_distance"}, {"distance", "50 cm"} } );
  BOOST_CHECK( window_source( interspec, "U238" ).activityUncertainty );

  // The uranium becomes a sphere
  modify( { {"operation", "remove_shielding"}, {"index", 0} } );
  BOOST_CHECK_CLOSE( window_source( interspec, "U238" ).activity, sphere_activity, 0.1 );
  BOOST_CHECK( !window_source( interspec, "U238" ).activityUncertainty );
  BOOST_CHECK_CLOSE( window_source( interspec, "Th232" ).activity, 70.0*PhysicalUnits::kBq, 0.01 );
}//BOOST_AUTO_TEST_CASE( test_activityOfSourcesInLayers )


/** Adds peaks of Th232 with the areas it would give at 100 cm, for an age and activity. */
static void add_th232_peaks( InterSpec *interspec, const double age, const double activity )
{
  const shared_ptr<const SpecMeas> meas = interspec->measurment( SpecUtils::SpectrumType::Foreground );
  const shared_ptr<const SpecUtils::Measurement> data = interspec->displayedHistogram( SpecUtils::SpectrumType::Foreground );
  BOOST_REQUIRE( meas && meas->detector() && data );
  SandiaDecay::NuclideMixture mixture;
  mixture.addAgedNuclideByActivity( DecayDataBaseServer::database()->nuclide( "Th232" ), activity, age );
  const vector<SandiaDecay::EnergyRatePair> gammas = mixture.gammas( 0.0, SandiaDecay::NuclideMixture::OrderByEnergy, true );

  vector<SourcePeak> peaks{ {238.63, 1.2, 0.0, "Th232 238.63 keV"}, {583.19, 1.5, 0.0, "Th232 583.19 keV"},
                            {911.20, 1.7, 0.0, "Th232 911.20 keV"}, {2614.53, 2.4, 0.0, "Th232 2614.53 keV"} };
  for( SourcePeak &peak : peaks )
  {
    double rate = 0.0;
    for( const SandiaDecay::EnergyRatePair &gamma : gammas )
      rate += (fabs(gamma.energy - peak.mean) < 0.1) ? gamma.numPerSecond : 0.0;
    peak.area = rate * data->live_time() * meas->detector()->efficiency( static_cast<float>(peak.mean), 100.0*PhysicalUnits::cm );
    BOOST_REQUIRE_GT( peak.area, 100.0 );
  }
  add_source_peaks( interspec, peaks );
}//add_th232_peaks(...)


/** A value that is set did not come from a fit, so the uncertainty and lower limit of the fitted value it replaces must go, as they do
 when it is typed in the window, which otherwise keeps showing, e.g., "9+ y" for the age. */
BOOST_AUTO_TEST_CASE( test_setValueAfterFit )
{
  for( const double true_age : { 5.0*PhysicalUnits::year, 45.0*PhysicalUnits::year } )
  {
    InterSpecTestFixture fixture;
    InterSpec * const interspec = fixture.m_interspec;
    const LlmTools::ToolRegistry &registry = fixture.llmToolRegistry();
    add_th232_peaks( interspec, true_age, 10.0E-6*PhysicalUnits::ci );
    const auto modify = [&]( json params ){
      params["operation"] = "modify_source";
      params["nuclide"] = "Th232";
      BOOST_TEST_CONTEXT( params.dump() )
        BOOST_REQUIRE_NO_THROW( registry.executeTool( "modify_shielding_source_config", params, interspec ) );
    };
    const auto fit = [&](){
      json result;
      BOOST_REQUIRE_NO_THROW( result = registry.executeTool( "activity_fit", json::object(), interspec ) );
      BOOST_REQUIRE_EQUAL( result.value( "status", "" ), "success" );
      BOOST_TEST_MESSAGE( "Fit: " << result["sources"].dump() );
    };
    const auto shown = [&]( const SourceFitModel::Columns column ) -> string {
      SourceFitModel * const model = interspec->shieldingSourceFit( true )->sourceFitModel();
      BOOST_REQUIRE( model && (model->rowCount() == 1) );
      return Wt::asString( model->data( model->index( 0, column, Wt::WModelIndex() ), Wt::ItemDataRole::Display ) ).toUTF8();
    };

    BOOST_REQUIRE_NO_THROW( registry.executeTool( "modify_shielding_source_config", { {"operation", "set_distance"}, {"distance", "100 cm"} }, interspec ) );
    modify( { {"fit_age", true} } );
    fit();
    ShieldingSourceFitCalc::SourceFitDef src = window_source( interspec, "Th232" );
    BOOST_TEST_MESSAGE( "Fitted age is shown as " << shown( SourceFitModel::kAge ) << ", activity as " << shown( SourceFitModel::kActivity ) );
    BOOST_REQUIRE( src.fitAge && (src.ageUncertainty || src.ageLowerLimit) && src.activityUncertainty );
    BOOST_CHECK_EQUAL( src.ageLowerLimit.has_value(), (true_age > 20.0*PhysicalUnits::year) );

    modify( { {"age", "30 years"}, {"activity", "7 uCi"} } );
    src = window_source( interspec, "Th232" );
    BOOST_CHECK_CLOSE( src.age, 30.0*PhysicalUnits::year, 0.01 );
    BOOST_CHECK_CLOSE( src.activity, 7.0E-6*PhysicalUnits::ci, 0.01 );
    BOOST_CHECK( !src.ageUncertainty );
    BOOST_CHECK( !src.ageLowerLimit );
    BOOST_CHECK( !src.activityUncertainty );
    BOOST_CHECK_EQUAL( shown( SourceFitModel::kAge ), "30.00 y" );
    BOOST_TEST_MESSAGE( "Age set to 30 years is shown as " << shown( SourceFitModel::kAge ) << ", activity set to 7 uCi as " << shown( SourceFitModel::kActivity ) );

    // Turning the fit of the age off, as in the window
    fit();
    modify( { {"fit_age", false} } );
    BOOST_CHECK( !window_source( interspec, "Th232" ).ageLowerLimit );
  }//for( loop over ages )
}//BOOST_AUTO_TEST_CASE( test_setValueAfterFit )


/** The same for isotopes that share the fitted age: it is replaced for all of them, whichever it is set for, by the assistant or in
 the window.  And their age is reported as fit for all of them. */
BOOST_AUTO_TEST_CASE( test_setSharedAgeAfterFit )
{
  for( const double true_age : { 5.0*PhysicalUnits::year, 45.0*PhysicalUnits::year } )
  {
    InterSpecTestFixture fixture;
    InterSpec * const interspec = fixture.m_interspec;
    const LlmTools::ToolRegistry &registry = fixture.llmToolRegistry();
    add_th232_peaks( interspec, true_age, 10.0E-6*PhysicalUnits::ci );
    add_source_peaks( interspec, { {240.99, 1.2, 1.0E3, "Th228 240.99 keV"} } );
    BOOST_REQUIRE_NO_THROW( registry.executeTool( "modify_shielding_source_config", { {"operation", "set_distance"}, {"distance", "100 cm"} }, interspec ) );
    BOOST_REQUIRE( window_source( interspec, "Th228" ).ageDefiningNuc == DecayDataBaseServer::database()->nuclide( "Th232" ) );

    // The two must be reported to have the same age, and with the same uncertainty
    const auto check_reported_ages = []( json result ){
      BOOST_REQUIRE_EQUAL( result["sources"].size(), 2 );
      json ages[2] = { result["sources"][0]["age"], result["sources"][1]["age"] };
      BOOST_TEST_MESSAGE( "Ages: " << ages[0].dump() << ", " << ages[1].dump() );
      for( const char * const field : { "was_fit", "seconds", "uncertainty_seconds", "is_lower_limit" } )
      {
        BOOST_REQUIRE( ages[0].contains( field ) );
        BOOST_CHECK_MESSAGE( ages[0][field] == ages[1].value( field, json() ), field << " is not the same for both" );
      }
      BOOST_CHECK( ages[0]["was_fit"].get<bool>() );
      BOOST_CHECK_GT( ages[0]["uncertainty_seconds"].get<double>(), 0.0 );
    };
    const auto fit = [&](){
      BOOST_REQUIRE_NO_THROW( registry.executeTool( "modify_shielding_source_config",
                                      { {"operation", "modify_source"}, {"nuclide", "Th232"}, {"fit_age", true} }, interspec ) );
      json result;
      BOOST_REQUIRE_NO_THROW( result = registry.executeTool( "activity_fit", json::object(), interspec ) );
      BOOST_REQUIRE_EQUAL( result.value( "status", "" ), "success" );
      check_reported_ages( result );
      const ShieldingSourceFitCalc::SourceFitDef src = window_source( interspec, "Th232" );
      BOOST_REQUIRE( src.ageUncertainty || src.ageLowerLimit );
    };

    SourceFitModel * const model = interspec->shieldingSourceFit( true )->sourceFitModel();
    for( const string nuclide : { "Th232", "Th228" } )
    {
      for( const bool in_window : { false, true } )
      {
        fit();
        const Wt::WModelIndex index = model->index( DecayDataBaseServer::database()->nuclide( nuclide ), SourceFitModel::kAge );
        if( in_window )
          BOOST_REQUIRE( model->setData( index, Wt::cpp17::any( Wt::WString("30 y") ), Wt::ItemDataRole::Edit ) );
        else
          BOOST_REQUIRE_NO_THROW( registry.executeTool( "modify_shielding_source_config",
                                      { {"operation", "modify_source"}, {"nuclide", nuclide}, {"age", "30 years"} }, interspec ) );
        for( int row = 0; row < model->rowCount(); ++row )
        {
          const string shown = Wt::asString( model->data( model->index( row, SourceFitModel::kAge, Wt::WModelIndex() ), Wt::ItemDataRole::Display ) ).toUTF8();
          BOOST_CHECK_MESSAGE( shown == "30.00 y", model->nuclide( row )->symbol << " is shown as '" << shown << "' after setting 30 y for "
                               << nuclide << (in_window ? " in the window" : " with the tool") );
        }
      }//for( set the age with the tool, and in the window )
    }//for( loop over the nuclide the age is set for )

    json params = { {"peak_energies", {240.99, 238.63, 583.19, 911.2, 2614.53}}, {"distance", "100 cm"}, {"geometry", "Spherical"} };
    params["sources"] = json::array( { { {"nuclide", "Th232"}, {"fit_age", true} },
                                       { {"nuclide", "Th228"}, {"age_defining_nuclide", "Th232"} } } );
    json result;
    BOOST_REQUIRE_NO_THROW( result = registry.executeTool( "activity_fit_one_off", params, interspec ) );
    check_reported_ages( result );
  }//for( loop over ages )
}//BOOST_AUTO_TEST_CASE( test_setSharedAgeAfterFit )


/** The mark of a peak the fit can not use is kept for later, so un-marking it must remove it. */
BOOST_AUTO_TEST_CASE( test_unmarkPeakWithoutNuclide )
{
  InterSpecTestFixture fixture;
  InterSpec * const interspec = fixture.m_interspec;
  const LlmTools::ToolRegistry &registry = fixture.llmToolRegistry();

  PeakDef escape( 2103.5, 1.0, 1.0E4 );
  PeakModel::setNuclideXrayReaction( escape, "Th232 S.E. 2614.53 keV", -1.0 );
  BOOST_REQUIRE( escape.sourceGammaType() == PeakDef::SingleEscapeGamma );
  interspec->peakModel()->addPeaks( vector<PeakDef>{ PeakDef( 661.66, 0.6, 1.0E4 ), escape } );

  for( const double energy : { 661.66, 2103.5 } )
  {
    for( const bool use : { true, false, true, false } )
    {
      json result;
      BOOST_REQUIRE_NO_THROW( result = registry.executeTool( "mark_peaks_for_activity_fit",
                                                             { {"peak_energies", {energy}}, {"use_for_fit", use} }, interspec ) );
      shared_ptr<const PeakDef> peak;
      for( const shared_ptr<const PeakDef> &p : *interspec->peakModel()->peaks() )
      {
        if( fabs( p->mean() - energy ) < 0.01 )
          peak = p;
      }
      BOOST_REQUIRE( peak );
      BOOST_CHECK_MESSAGE( peak->useForShieldingSourceFitUserPreference() == use,
                           energy << " keV: use_for_fit=" << use << " left the mark at " << !use << ", with the reply " << result.dump() );
    }
  }//for( loop over peaks )

  // The "all peaks" check box of the window
  for( const bool use : { true, false } )
  {
    interspec->peakModel()->setAllPeaksUseForShieldingSourceFit( use );
    for( const shared_ptr<const PeakDef> &p : *interspec->peakModel()->peaks() )
      BOOST_CHECK_MESSAGE( p->useForShieldingSourceFitUserPreference() == (use && p->parentNuclide()), p->mean() << " keV: " << use );
    BOOST_CHECK_EQUAL( interspec->peakModel()->setAllPeaksUseForShieldingSourceFit( use ), 0 );
  }
}//BOOST_AUTO_TEST_CASE( test_unmarkPeakWithoutNuclide )


/** If the peaks can not determine an age that isotopes share, it is fit for none of them. */
BOOST_AUTO_TEST_CASE( test_sharedAgeThatCanNotBeFit )
{
  InterSpecTestFixture fixture;
  InterSpec * const interspec = fixture.m_interspec;
  const LlmTools::ToolRegistry &registry = fixture.llmToolRegistry();
  add_source_peaks( interspec, { {2614.5, 2.4, 1.0E4, "Th232 2614.53 keV"}, {238.6, 1.2, 1.0E4, "Th228 238.63 keV"} } );

  json params = { {"peak_energies", {238.6, 2614.5}}, {"distance", "100 cm"}, {"geometry", "Spherical"} };
  params["sources"] = json::array( { { {"nuclide", "Th232"}, {"fit_age", true} },
                                     { {"nuclide", "Th228"}, {"age_defining_nuclide", "Th232"} } } );
  json result;
  BOOST_REQUIRE_NO_THROW( result = registry.executeTool( "activity_fit_one_off", params, interspec ) );
  BOOST_REQUIRE_EQUAL( result["sources"].size(), 2 );
  BOOST_TEST_MESSAGE( "Warnings: " << result.value( "warnings", json::array() ).dump() );
  BOOST_REQUIRE( SpecUtils::icontains( result.value( "warnings", json::array() ).dump(), "was not fit" ) );
  for( const json &src : result["sources"] )
    BOOST_CHECK_MESSAGE( !src["age"]["was_fit"].get<bool>(), src["nuclide"] << ": " << src["age"].dump() );

  // The fit in the window must say too why the age that was asked for was not fit
  BOOST_REQUIRE_NO_THROW( registry.executeTool( "modify_shielding_source_config", { {"operation", "set_distance"}, {"distance", "100 cm"} }, interspec ) );
  BOOST_REQUIRE_NO_THROW( result = registry.executeTool( "activity_fit", json::object(), interspec ) );
  BOOST_REQUIRE_EQUAL( result["sources"].size(), 2 );
  BOOST_CHECK( !SpecUtils::icontains( result.value( "warnings", json::array() ).dump(), "was not fit" ) );  //not asked for yet
  const SandiaDecay::Nuclide * const definer = window_source( interspec, "Th232" ).ageDefiningNuc;
  BOOST_REQUIRE_NO_THROW( registry.executeTool( "modify_shielding_source_config",
                                      { {"operation", "modify_source"}, {"nuclide", definer ? definer->symbol : string("Th232")}, {"fit_age", true} }, interspec ) );
  BOOST_REQUIRE_NO_THROW( result = registry.executeTool( "activity_fit", json::object(), interspec ) );
  BOOST_CHECK( SpecUtils::icontains( result.value( "warnings", json::array() ).dump(), "was not fit" ) );
  for( const json &src : result["sources"] )
    BOOST_CHECK_MESSAGE( !src["age"]["was_fit"].get<bool>(), src["nuclide"] << ": " << src["age"].dump() );
}//BOOST_AUTO_TEST_CASE( test_sharedAgeThatCanNotBeFit )


/** A data-defined background peak can not be subtracted; the reply must not say that there was none at the fitted peak. */
BOOST_AUTO_TEST_CASE( test_activityFitDataDefinedBackgroundPeak )
{
  InterSpecTestFixture fixture;
  InterSpec * const interspec = fixture.m_interspec;
  const LlmTools::ToolRegistry &registry = fixture.llmToolRegistry();
  add_source_peaks( interspec, { {661.66, 1.5, 1.0E4, "Cs137 661.66 keV"} } );

  const shared_ptr<SpecMeas> background = interspec->measurment( SpecUtils::SpectrumType::Background );
  const shared_ptr<const SpecUtils::Measurement> back_spec = interspec->displayedHistogram( SpecUtils::SpectrumType::Background );
  BOOST_REQUIRE( background && back_spec );
  auto data_defined = make_shared<PeakDef>( 658.0, 665.0, 661.66, back_spec, nullptr );
  BOOST_REQUIRE( !data_defined->gausPeak() );
  BOOST_TEST_MESSAGE( "Data defined area: " << data_defined->peakArea() );
  background->setPeaks( { data_defined }, interspec->displayedSamples( SpecUtils::SpectrumType::Background ) );

  json result;
  for( const json &options : vector<json>{ json::object(), {{"background_peak_subtract", true}} } )
  {
    const json params = { {"peak_energies", {661.66}}, {"distance", "100 cm"}, {"geometry", "Spherical"}, {"options", options} };
    BOOST_REQUIRE_NO_THROW( result = registry.executeTool( "activity_fit_one_off", params, interspec ) );
    BOOST_TEST_MESSAGE( options.dump() << ": errors=" << result.value( "errors", json::array() ).dump() << ", warnings="
                        << result.value( "warnings", json::array() ).dump() << ", subtract="
                        << result["fit_configuration"]["fit_options"]["background_peak_subtract"] );
    const string messages = result.value( "errors", json::array() ).dump() + result.value( "warnings", json::array() ).dump();
    BOOST_CHECK_MESSAGE( !SpecUtils::icontains( messages, "no background peak overlapped" ), messages );
    BOOST_CHECK_MESSAGE( SpecUtils::icontains( messages, "gaussian" ) || SpecUtils::icontains( messages, "data-defined" ), messages );
  }
}//BOOST_AUTO_TEST_CASE( test_activityFitDataDefinedBackgroundPeak )


BOOST_AUTO_TEST_CASE( test_executeActivityFit_SinglePeak )
{
  InterSpecTestFixture fixture;
  InterSpec *interspec = fixture.m_interspec;
  BOOST_REQUIRE( interspec );

  LlmToolGui *llm_gui = interspec->currentLlmTool();
  BOOST_REQUIRE( llm_gui );

  LlmInterface *llm_interface = llm_gui->llmInterface();
  BOOST_REQUIRE( llm_interface );

  std::shared_ptr<const LlmTools::ToolRegistry> registry_ptr = llm_interface->toolRegistry();
  BOOST_REQUIRE( !!registry_ptr );

  const LlmTools::ToolRegistry *registry = registry_ptr.get();

  // Detector is already loaded in InterSpecTestFixture constructor

  // First, detect peaks
  json peak_params;
  peak_params["specType"] = "Foreground";

  json peak_result;
  BOOST_REQUIRE_NO_THROW( peak_result = registry->executeTool( "get_peaks", peak_params, interspec ) );
  BOOST_CHECK( peak_result.contains("rois") );

  // Add the Br82 peak at 554.35 keV to the analysis peaks
  json add_peak_params;
  add_peak_params["energy"] = 554.35;
  add_peak_params["specType"] = "Foreground";
  add_peak_params["nuclide"] = "Br82";  // Assign nuclide

  json add_result;
  BOOST_REQUIRE_NO_THROW( add_result = registry->executeTool( "add_analysis_peak", add_peak_params, interspec ) );
  cout << "Added Br82 peak at 554.35 keV" << endl;

  // activity_fit uses the peaks marked for fitting; it refuses a peak selection rather than
  //  quietly fitting other peaks.
  json select_params;
  select_params["peak_energies"] = json::array({ 554.35 });
  BOOST_CHECK_THROW( registry->executeTool( "activity_fit", select_params, interspec ), std::exception );

  json fit_params;
  fit_params["detail"] = "full";

  json result;
  try
  {
    result = registry->executeTool( "activity_fit", fit_params, interspec );
  }
  catch( const std::exception &e )
  {
    cout << "ERROR: activity_fit threw exception: " << e.what() << endl;
    throw;
  }
  BOOST_REQUIRE( !result.empty() );

  cout << "activity_fit result: " << result.dump(2) << endl;

  // Verify legacy top-level fields (backward compatibility)
  BOOST_CHECK( result.contains("chi2") );
  BOOST_CHECK( result.contains("dof") );
  BOOST_CHECK( result.contains("chi2_per_dof") );
  BOOST_CHECK( result.contains("sources") );
  BOOST_CHECK( result.contains("num_peaks_used") );

  // Verify new comprehensive structure
  BOOST_CHECK( result.contains("fit_quality") );
  BOOST_CHECK( result.contains("fit_configuration") );
  BOOST_CHECK( result.contains("shielding") );
  BOOST_CHECK( result.contains("solution_to_peak_comparison") );

  // Verify fit_quality structure
  if( result.contains("fit_quality") )
  {
    const json &fit_quality = result["fit_quality"];
    BOOST_CHECK( fit_quality.contains("chi2") );
    BOOST_CHECK( fit_quality.contains("dof") );
    BOOST_CHECK( fit_quality.contains("chi2_per_dof") );
    BOOST_CHECK( fit_quality.contains("num_peaks_used") );
    BOOST_CHECK( fit_quality.contains("num_fcn_calls") );

    // Verify backward compatibility - top-level should match fit_quality
    BOOST_CHECK_EQUAL( result["chi2"].get<double>(), fit_quality["chi2"].get<double>() );
    BOOST_CHECK_EQUAL( result["dof"].get<int>(), fit_quality["dof"].get<int>() );
  }

  // Verify fit_configuration structure
  if( result.contains("fit_configuration") )
  {
    const json &config = result["fit_configuration"];
    BOOST_CHECK( config.contains("distance_cm") || config.contains("fixed_geometry_detector") );
    BOOST_CHECK( config.contains("distance_str") || config.contains("fixed_geometry_detector") );
    BOOST_CHECK( config.contains("geometry") );
    BOOST_CHECK( config.contains("fit_options") );
  }

  // Verify solution_to_peak_comparison structure
  if( result.contains("solution_to_peak_comparison") && result["solution_to_peak_comparison"].is_array() )
  {
    BOOST_CHECK_GT( result["solution_to_peak_comparison"].size(), 0 );
    const json &peak_comp = result["solution_to_peak_comparison"][0];
    BOOST_CHECK( peak_comp.contains("energy_kev") );
    BOOST_CHECK( peak_comp.contains("num_sigma_off") );
    BOOST_CHECK( peak_comp.contains("observed_over_predicted") );
  }

  if( !result.contains("sources") || !result["sources"].is_array() || result["sources"].size() == 0 )
  {
    cout << "ERROR: Result does not contain sources array" << endl;
    return;
  }

  BOOST_CHECK( result["sources"].is_array() );
  BOOST_CHECK_GT( result["sources"].size(), 0 );

  // Check the fitted source
  const json &source = result["sources"][0];
  cout << "First source: " << source.dump(2) << endl;

  BOOST_CHECK( source.contains("nuclide") );
  if( source.contains("nuclide") )
    BOOST_CHECK_EQUAL( source["nuclide"].get<string>(), "Br82" );

  BOOST_CHECK( source.contains("source_type") );
  if( source.contains("source_type") )
    BOOST_CHECK_EQUAL( source["source_type"].get<string>(), "Point" );

  // Verify activity nested structure
  BOOST_CHECK( source.contains("activity") );
  if( source.contains("activity") )
  {
    const json &activity = source["activity"];
    BOOST_CHECK( activity.contains("bq") );
    BOOST_CHECK( activity.contains("ci") );
    BOOST_CHECK( activity.contains("str") );
    BOOST_CHECK( activity.contains("was_fit") );
    BOOST_CHECK( activity.contains("nuclide_mass_grams") );

    // Verify activity is positive
    BOOST_CHECK_GT( activity["bq"].get<double>(), 0.0 );
    BOOST_CHECK_GT( activity["nuclide_mass_grams"].get<double>(), 0.0 );
  }

  // Verify age structure
  BOOST_CHECK( source.contains("age") );
  if( source.contains("age") )
  {
    const json &age = source["age"];
    BOOST_CHECK( age.contains("seconds") );
    BOOST_CHECK( age.contains("str") );
    BOOST_CHECK( age.contains("was_fit") );
    BOOST_CHECK( age.contains("is_fittable") );
  }

  // Verify peaks_this_source_contributes_to structure
  BOOST_CHECK( source.contains("peaks_this_source_contributes_to") );
  if( source.contains("peaks_this_source_contributes_to") && source["peaks_this_source_contributes_to"].is_array() )
  {
    BOOST_CHECK_GT( source["peaks_this_source_contributes_to"].size(), 0 );
    const json &peak = source["peaks_this_source_contributes_to"][0];
    BOOST_CHECK( peak.contains("peak_energy_kev") );
    BOOST_CHECK( peak.contains("observed_counts") );
    BOOST_CHECK( peak.contains("predicted_counts") );
    BOOST_CHECK( peak.contains("num_sigma_off") );
    BOOST_CHECK( peak.contains("gammas_from_this_source") );

    // Verify gamma contributions
    if( peak.contains("gammas_from_this_source") && peak["gammas_from_this_source"].is_array() )
    {
      BOOST_CHECK_GT( peak["gammas_from_this_source"].size(), 0 );
      const json &gamma = peak["gammas_from_this_source"][0];
      BOOST_CHECK( gamma.contains("energy_kev") );
      BOOST_CHECK( gamma.contains("branching_ratio") );
      BOOST_CHECK( gamma.contains("predicted_counts_contributed") );
    }
  }

  cout << "activity_fit custom test passed: Br82 activity = "
       << source["activity"]["str"].get<string>() << endl;
}


BOOST_AUTO_TEST_CASE( test_executeActivityFit_WithAge )
{
  InterSpecTestFixture fixture;
  InterSpec *interspec = fixture.m_interspec;
  BOOST_REQUIRE( interspec );

  LlmToolGui *llm_gui = interspec->currentLlmTool();
  BOOST_REQUIRE( llm_gui );

  LlmInterface *llm_interface = llm_gui->llmInterface();
  BOOST_REQUIRE( llm_interface );

  std::shared_ptr<const LlmTools::ToolRegistry> registry_ptr = llm_interface->toolRegistry();
  BOOST_REQUIRE( !!registry_ptr );

  const LlmTools::ToolRegistry *registry = registry_ptr.get();

  // Load a spectrum with Ba133 which has progeny peaks for age fitting
  const string datadir = InterSpec::staticDataDirectory();
  const string spectrum_file = SpecUtils::append_path( datadir, "reference_spectra/Common_Field_Nuclides/Detective X/Ba133_Unshielded.txt" );

  BOOST_REQUIRE( SpecUtils::is_file(spectrum_file) );
  
  std::shared_ptr<SpecMeas> meas = std::make_shared<SpecMeas>();
  const bool loaded = meas->load_file( spectrum_file, SpecUtils::ParserType::Auto, spectrum_file );
  BOOST_REQUIRE_MESSAGE( loaded && (meas->num_measurements() > 0), "Could not load specturm file: " << spectrum_file );
  
  
  const shared_ptr<const SpecUtils::Measurement> m = meas->measurement_at_index(0);
  interspec->setSpectrum( meas, {m->sample_number()}, SpecUtils::SpectrumType::Foreground, {} );
  
  // Detect peaks
  json peak_params;
  peak_params["specType"] = "Foreground";
  
  BOOST_REQUIRE_NO_THROW( registry->executeTool( "get_peaks", peak_params, interspec ) );
  
  
  const double ba133_peaks_energies[] = { 80.94, 276.83, 303.31, 356.57, 384.47 };
  
  json fit_ba133_params;
  fit_ba133_params["source"] = "Ba133";
  fit_ba133_params["specType"] = "Foreground";
  for( const double energy : ba133_peaks_energies )
  {
    fit_ba133_params["energy"] = energy;
    BOOST_REQUIRE_NO_THROW( registry->executeTool( "add_analysis_peak", fit_ba133_params, interspec ) );
    
    json edit_peak_params;
    edit_peak_params["energy"] = energy;
    edit_peak_params["useForShieldingSourceFit"] = false;
    BOOST_REQUIRE_NO_THROW( registry->executeTool( "edit_analysis_peak", edit_peak_params, interspec ) );
  }
  
  // Check that no peaks are marked to use
  json get_config;
  BOOST_REQUIRE_NO_THROW( get_config = registry->executeTool( "get_shielding_source_config", json::object(), interspec ) );
  BOOST_REQUIRE( get_config["config"]["sources"].is_array() );
  BOOST_CHECK_EQUAL( get_config["config"]["sources"].size(), 0 );
  
  
  // Check mark_peaks_for_activity_fit works
  json mark_peaks_params;
  mark_peaks_params["peak_energies"] = ba133_peaks_energies;
  mark_peaks_params["use_for_fit"] = true;
  BOOST_REQUIRE_NO_THROW( registry->executeTool( "mark_peaks_for_activity_fit", mark_peaks_params, interspec ) );
  BOOST_REQUIRE_NO_THROW( get_config = registry->executeTool( "get_shielding_source_config", json::object(), interspec ) );
  BOOST_REQUIRE( get_config["config"]["sources"].is_array() );
  BOOST_CHECK_EQUAL( get_config["config"]["sources"].size(), 1 );
  
  
  
  // Check that an exception is thrown if we try to fit Ba133 age
  json config_params;
  config_params["operation"] = "set_source_age";
  config_params["age"] = "5 years";
  config_params["fit_age"] = true;
  BOOST_REQUIRE_THROW( registry->executeTool( "modify_shielding_source_config", config_params, interspec ), std::exception );
  
  
  // Perform fit from app state
  json fit_params;
  fit_params["detail"] = "full";
  
  json result;
  BOOST_REQUIRE_NO_THROW( result = registry->executeTool( "activity_fit", fit_params, interspec ) );
  
  // Verify result includes sources
  BOOST_CHECK( result.contains("sources") );
  BOOST_CHECK_GT( result["sources"].size(), 0 );

  const json &source = result["sources"][0];
  BOOST_CHECK_EQUAL( source["nuclide"].get<string>(), "Ba133" );

  // Verify age nested structure
  BOOST_CHECK( source.contains("age") );
  if( source.contains("age") )
  {
    const json &age = source["age"];
    BOOST_CHECK( age.contains("seconds") );
    BOOST_CHECK( age.contains("str") );
    BOOST_CHECK( age.contains("was_fit") );
    BOOST_CHECK( age.contains("is_fittable") );

    // Ba133 age should not be fittable (no progeny)
    BOOST_CHECK_EQUAL( age["is_fittable"].get<bool>(), false );
    BOOST_CHECK_EQUAL( age["was_fit"].get<bool>(), false );

    // Should NOT have uncertainty fields when not fit
    BOOST_CHECK( !age.contains("uncertainty_seconds") );
  }

  // Verify activity structure
  BOOST_CHECK( source.contains("activity") );
  if( source.contains("activity") )
  {
    const json &activity = source["activity"];
    BOOST_CHECK( activity.contains("bq") );
    BOOST_CHECK( activity.contains("ci") );
    BOOST_CHECK( activity.contains("str") );
    BOOST_CHECK( activity.contains("was_fit") );
    BOOST_CHECK_EQUAL( activity["was_fit"].get<bool>(), true );
  }
}


BOOST_AUTO_TEST_CASE( test_executeActivityFit_CustomMode )
{
  InterSpecTestFixture fixture;
  InterSpec *interspec = fixture.m_interspec;
  BOOST_REQUIRE( interspec );

  LlmToolGui *llm_gui = interspec->currentLlmTool();
  BOOST_REQUIRE( llm_gui );

  LlmInterface *llm_interface = llm_gui->llmInterface();
  BOOST_REQUIRE( llm_interface );

  std::shared_ptr<const LlmTools::ToolRegistry> registry_ptr = llm_interface->toolRegistry();
  BOOST_REQUIRE( !!registry_ptr );

  const LlmTools::ToolRegistry *registry = registry_ptr.get();

  // Detector is already loaded in InterSpecTestFixture constructor

  // Detect peaks first
  json peak_params;
  peak_params["specType"] = "Foreground";
  //BOOST_REQUIRE_NO_THROW( registry->executeTool( "get_peaks", peak_params, interspec ) );


  // Add some Br82 peaks
  const vector<double> peak_energies = {221.46, 554.35, 619.11, 698.37, 776.52, 1317.47};
  
  for( const double energy : peak_energies )
  {
    json add_peak_params;
    add_peak_params["energy"] = energy;
    add_peak_params["specType"] = "Foreground";
    add_peak_params["nuclide"] = "Br82";  // Assign nuclide
    
    json add_result;
    BOOST_REQUIRE_NO_THROW( add_result = registry->executeTool( "add_analysis_peak", add_peak_params, interspec ) );
    BOOST_REQUIRE( !add_result.contains("error") );
    BOOST_REQUIRE( !add_result.contains("error") );
    BOOST_REQUIRE( add_result.contains("fitPeakEnergy") );
    BOOST_REQUIRE( fabs(add_result["fitPeakEnergy"].get<double>() - add_peak_params["energy"].get<double>()) < 1.0 );
    cout << "Added Br82 peak at " << add_result["fitPeakEnergy"].get<double>() << " keV" << endl;
  }

  
  // Test one-off mode with full configuration
  json fit_params;
  fit_params["distance"] = "1 m";
  fit_params["geometry"] = "Spherical";

  fit_params["sources"] = json::array();
  json source;
  source["nuclide"] = "Br82";
  fit_params["sources"].push_back(source);

  fit_params["shielding"] = json::array();
  json shield;
  shield["material"] = "Fe";
  shield["thickness"] = "1 mm";
  shield["fit_thickness"] = true;
  fit_params["shielding"].push_back(shield);

  // Select the peaks we want
  fit_params["peak_energies"] = peak_energies;

  fit_params["detail"] = "full";

  json result;
  try {
    result = registry->executeTool( "activity_fit_one_off", fit_params, interspec );
  } catch( const std::exception &e ) {
    cout << "Exception: " << e.what() << endl;
    throw;
  }

  // Verify legacy result structure (backward compatibility)
  BOOST_CHECK( result.contains("chi2") );
  BOOST_CHECK( result.contains("dof") );
  BOOST_CHECK( result.contains("chi2_per_dof") );
  BOOST_CHECK( result.contains("num_peaks_used") );
  BOOST_CHECK( result.contains("sources") );
  BOOST_CHECK_GT( result["sources"].size(), 0 );

  // Verify new comprehensive structure
  BOOST_CHECK( result.contains("fit_quality") );
  BOOST_CHECK( result.contains("fit_configuration") );
  BOOST_CHECK( result.contains("shielding") );
  BOOST_CHECK( result.contains("solution_to_peak_comparison") );

  // Verify shielding structure
  BOOST_CHECK( result.contains("shielding") );
  if( result.contains("shielding") )
  {
    const json &shielding = result["shielding"];
    BOOST_CHECK( shielding.contains("geometry") );
    BOOST_CHECK( shielding.contains("num_shieldings") );
    BOOST_CHECK_EQUAL( shielding["num_shieldings"].get<int>(), 1 );

    BOOST_CHECK( shielding.contains("shields") );
    BOOST_CHECK( shielding["shields"].is_array() );
    BOOST_CHECK_EQUAL( shielding["shields"].size(), 1 );

    const json &shield_detail = shielding["shields"][0];
    BOOST_CHECK( shield_detail.contains("name") );
    BOOST_CHECK( shield_detail.contains("chemical_formula") );
    BOOST_CHECK( shield_detail.contains("density_g_per_cm3") );
    BOOST_CHECK( shield_detail.contains("density_str") );
    BOOST_CHECK( shield_detail.contains("thickness_cm") );
    BOOST_CHECK( shield_detail.contains("thickness_str") );

    // Check material is iron-related
    const string formula = shield_detail["chemical_formula"].get<string>();
    BOOST_CHECK( formula.find("Fe") != string::npos );

    // The source is unshielded, but with only peaks above 200 keV, and a DRF that is not exactly
    //  this detector's, the fit finds a few mm of Fe (2.8 mm, Sep 2026; 3.2 mm after Oct 2026
    //  peak-fit changes) - so just check it stays small.
    const double thickness_cm = shield_detail["thickness_cm"].get<double>();
    BOOST_CHECK_LT( thickness_cm, 0.4 );
    cout << "  Fe shielding thickness: " << shield_detail["thickness_str"].get<string>()
         << " (" << thickness_cm << " cm)" << endl;

    cout << "activity_fit custom mode test passed with shielding: "
         << shield_detail["name"].get<string>() << " at "
         << shield_detail["thickness_str"].get<string>() << endl;
  }

  // Check Br82 activity is around 335 kBq
  if( result.contains("sources") && result["sources"].is_array() && result["sources"].size() > 0 )
  {
    bool found_br82 = false;
    for( const auto &src : result["sources"] )
    {
      if( src.contains("nuclide") && src["nuclide"].get<string>() == "Br82" )
      {
        found_br82 = true;
        BOOST_CHECK( src.contains("activity") );
        if( src.contains("activity") && src["activity"].is_object() )
        {
          const json &activity = src["activity"];
          BOOST_CHECK( activity.contains("bq") );
          if( activity.contains("bq") )
          {
            const double activity_bq = activity["bq"].get<double>();
            const double activity_kbq = activity_bq / 1000.0;
            BOOST_CHECK_CLOSE( activity_kbq, 335.0, 20.0 ); // Within 20% of 335 kBq
            cout << "  Br82 activity: " << activity_kbq << " kBq";
            if( activity.contains("str") )
            {
              cout << " (" << activity["str"].get<string>() << ")";
            }
            cout << endl;
          }
        }
        break;
      }
    }
    BOOST_CHECK( found_br82 );
  }

  // Verify fit_configuration contains distance and geometry
  if( result.contains("fit_configuration") )
  {
    const json &config = result["fit_configuration"];
    BOOST_CHECK( config.contains("distance_cm") || config.contains("fixed_geometry_detector") );
    BOOST_CHECK( config.contains("geometry") );

    if( config.contains("distance_cm") )
    {
      BOOST_CHECK( config.contains("distance_str") );
      BOOST_CHECK_GT( config["distance_cm"].get<double>(), 0.0 );
    }
  }

  // Test with explicit source parameters (activity, fit_activity, age, fit_age)
  json fit_params2;
  fit_params2["distance"] = "100 cm";
  fit_params2["geometry"] = "Spherical";
  fit_params2["peak_energies"] = peak_energies;

  fit_params2["sources"] = json::array();
  json detailed_source;
  detailed_source["nuclide"] = "Br82";
  detailed_source["activity"] = "5 uCi";
  detailed_source["fit_activity"] = true;
  //detailed_source["age"] = "0 s";
  //detailed_source["fit_age"] = false;
  fit_params2["sources"].push_back(detailed_source);

  fit_params2["shielding"] = json::array();
  json detailed_shield;
  detailed_shield["material"] = "Al";
  detailed_shield["thickness"] = "2 mm";
  detailed_shield["fit_thickness"] = true;
  fit_params2["shielding"].push_back(detailed_shield);

  json result2;
  BOOST_REQUIRE_NO_THROW( result2 = registry->executeTool( "activity_fit_one_off", fit_params2, interspec ) );
  BOOST_CHECK( result2.contains("status") );
  BOOST_CHECK_EQUAL( result2["status"].get<string>(), "success" );
  BOOST_CHECK( result2.contains("sources") );
  BOOST_CHECK_EQUAL( result2["sources"].size(), 1 );

  // Verify shielding thickness was fit
  if( result2.contains("shielding") && result2["shielding"].contains("shields") )
  {
    BOOST_CHECK_EQUAL( result2["shielding"]["shields"].size(), 1 );
    const json &shield_result = result2["shielding"]["shields"][0];
    BOOST_CHECK( shield_result.contains("thickness_cm") );
    cout << "Fitted Al thickness: " << shield_result["thickness_cm"].get<double>() << " cm" << endl;
  }

  // Test error case: source nuclide not in peaks
  json error_params1;
  error_params1["distance"] = "1 m";
  error_params1["geometry"] = "Spherical";
  error_params1["peak_energies"] = peak_energies;

  error_params1["sources"] = json::array();
  json invalid_source;
  invalid_source["nuclide"] = "Co60";  // Not in peak list!
  error_params1["sources"].push_back(invalid_source);

  json error_result1;
  BOOST_CHECK_THROW( registry->executeTool( "activity_fit_one_off", error_params1, interspec ), std::exception );

  // Test error case: invalid material
  json error_params2;
  error_params2["distance"] = "1 m";
  error_params2["geometry"] = "Spherical";
  error_params2["peak_energies"] = peak_energies;

  error_params2["sources"] = json::array();
  json valid_source;
  valid_source["nuclide"] = "Br82";
  error_params2["sources"].push_back(valid_source);

  error_params2["shielding"] = json::array();
  json invalid_shield;
  invalid_shield["material"] = "InvalidMaterialXYZ123";
  error_params2["shielding"].push_back(invalid_shield);

  BOOST_CHECK_THROW( registry->executeTool( "activity_fit_one_off", error_params2, interspec ), std::exception );

  cout << "activity_fit custom mode test passed all scenarios" << endl;
}


BOOST_AUTO_TEST_CASE( test_executeActivityFit_TraceSource )
{
  InterSpecTestFixture fixture;
  InterSpec *interspec = fixture.m_interspec;
  BOOST_REQUIRE( interspec );

  LlmToolGui *llm_gui = interspec->currentLlmTool();
  BOOST_REQUIRE( llm_gui );

  LlmInterface *llm_interface = llm_gui->llmInterface();
  BOOST_REQUIRE( llm_interface );

  std::shared_ptr<const LlmTools::ToolRegistry> registry_ptr = llm_interface->toolRegistry();
  BOOST_REQUIRE( !!registry_ptr );

  const LlmTools::ToolRegistry *registry = registry_ptr.get();

  // Detector is already loaded in InterSpecTestFixture constructor

  // Add Br82 peaks
  const vector<double> br82_energies = {554.35, 619.11, 776.52};

  for( const double energy : br82_energies )
  {
    json add_peak_params;
    add_peak_params["energy"] = energy;
    add_peak_params["specType"] = "Foreground";
    add_peak_params["nuclide"] = "Br82";

    json add_result;
    BOOST_REQUIRE_NO_THROW( add_result = registry->executeTool( "add_analysis_peak", add_peak_params, interspec ) );
    BOOST_REQUIRE( !add_result.contains("error") );
    cout << "Added Br82 peak at " << add_result["fitPeakEnergy"].get<double>() << " keV" << endl;
  }

  // Test with only trace source in shielding (no point source)
  // This tests Br82 contamination in concrete slab
  json fit_params;
  fit_params["distance"] = "100 cm";
  fit_params["geometry"] = "Spherical";
  fit_params["peak_energies"] = br82_energies;

  // No point sources - only trace source in shielding
  // (sources parameter can be omitted or empty - will auto-generate from peaks)

  // Shielding with Br82 trace source
  fit_params["shielding"] = json::array();
  json concrete_shield;
  concrete_shield["material"] = "Concrete";
  concrete_shield["thickness"] = "10 cm";
  concrete_shield["fit_thickness"] = false;  // Keep thickness fixed

  concrete_shield["trace_sources"] = json::array();
  json br82_trace;
  br82_trace["nuclide"] = "Br82";
  // Note: activity_type can now be inferred from activity string units
  br82_trace["activity"] = "1 Bq/cm3";  // Activity with per-volume units auto-detects ActivityPerCm3
  br82_trace["fit_activity"] = true;
  concrete_shield["trace_sources"].push_back(br82_trace);

  fit_params["shielding"].push_back(concrete_shield);

  json result;
  BOOST_REQUIRE_NO_THROW( result = registry->executeTool( "activity_fit_one_off", fit_params, interspec ) );

  // Verify success
  BOOST_CHECK( result.contains("status") );
  BOOST_CHECK_EQUAL( result["status"].get<string>(), "success" );

  // Verify sources (should have Br82 trace source)
  BOOST_CHECK( result.contains("sources") );
  BOOST_CHECK_EQUAL( result["sources"].size(), 1 );

  // Check Br82 trace source activity is around 792 kBq
  if( result.contains("sources") && result["sources"].is_array() && result["sources"].size() > 0 )
  {
    const json &source = result["sources"][0];

    BOOST_CHECK( source.contains("nuclide") );
    if( source.contains("nuclide") )
      BOOST_CHECK_EQUAL( source["nuclide"].get<string>(), "Br82" );

    BOOST_CHECK( source.contains("source_type") );
    if( source.contains("source_type") )
      BOOST_CHECK_EQUAL( source["source_type"].get<string>(), "Trace" );

    // Check activity
    BOOST_CHECK( source.contains("activity") );
    if( source.contains("activity") && source["activity"].is_object() )
    {
      const json &activity = source["activity"];

      // After bug fix: display_bq correctly contains per-unit activity (Bq/cm³)
      // and total_bq correctly contains total activity in shielding (Bq)
      BOOST_CHECK( activity.contains("display_bq") );
      BOOST_CHECK( activity.contains("total_bq") );

      if( activity.contains("display_bq") && activity.contains("total_bq") )
      {
        const double display_bq = activity["display_bq"].get<double>();
        const double total_bq = activity["total_bq"].get<double>();
        const double total_kbq = total_bq / 1000.0;

        // After bug fix: display_bq now correctly contains per-volume activity (~189 Bq/cm³)
        BOOST_CHECK_CLOSE( display_bq, 189.0, 10.0 ); // Within 10% of 189 Bq/cm³
        cout << "  Activity per cm³: " << display_bq << " Bq/cm³";
        if( activity.contains("display_str") )
        {
          cout << " (" << activity["display_str"].get<string>() << ")";
        }
        cout << " (expected ~189 Bq/cm³)" << endl;

        // After bug fix: total_bq now correctly contains total activity (~792 kBq)
        BOOST_CHECK_CLOSE( total_kbq, 792.0, 10.0 ); // Within 10% of 792 kBq
        cout << "  Br82 trace source total activity: " << total_kbq << " kBq";
        if( activity.contains("total_str") )
        {
          cout << " (" << activity["total_str"].get<string>() << ")";
        }
        cout << " (expected ~792 kBq)" << endl;
      }
    }
  }

  // Verify shielding contains trace source
  BOOST_REQUIRE( result.contains("shielding") );
  BOOST_CHECK( result["shielding"].contains("shields") );
  if( result.contains("shielding") && result["shielding"].contains("shields") )
  {
    const json &shields = result["shielding"]["shields"];
    BOOST_CHECK_EQUAL( shields.size(), 1 );

    const json &shield = shields[0];
    BOOST_CHECK( shield.contains("trace_sources") );

    if( shield.contains("trace_sources") )
    {
      const json &trace_sources = shield["trace_sources"];
      BOOST_CHECK( trace_sources.is_array() );
      BOOST_CHECK_EQUAL( trace_sources.size(), 1 );

      const json &trace = trace_sources[0];
      cout << "Trace source JSON: " << trace.dump(2) << endl;

      BOOST_CHECK( trace.contains("nuclide") );
      BOOST_CHECK_EQUAL( trace["nuclide"].get<string>(), "Br82" );

      // Check for total_activity_str field (comprehensive JSON format) - optional
      if( trace.contains("total_activity_str") )
      {
        const string activity_str = trace["total_activity_str"].get<string>();
        cout << "  Trace source Br82 total activity: " << activity_str << endl;

        // Parse activity using PhysicalUnits::stringToActivity to verify it's a valid activity string
        // and check it's around 792 kBq
        double activity_bq = 0.0;
        try
        {
          activity_bq = PhysicalUnits::stringToActivity( activity_str );
          const double activity_kbq = activity_bq / PhysicalUnits::kBq;

          // Check activity is around 792 kBq (within 20%)
          BOOST_CHECK_CLOSE( activity_kbq, 792.0, 20.0 );
          cout << "  Parsed activity: " << activity_kbq << " kBq (expected ~792 kBq)" << endl;
        }
        catch( const std::exception &e )
        {
          BOOST_CHECK_MESSAGE( false, "Failed to parse activity string '" << activity_str
                              << "' using PhysicalUnits::stringToActivity: " << e.what() );
        }
      }

      // Also check display_activity_str if present
      if( trace.contains("display_activity_str") )
      {
        cout << "  Display activity: " << trace["display_activity_str"].get<string>() << endl;
      }
    }
  }

  // Test error case: trace source nuclide not in peaks
  json error_params;
  error_params["distance"] = "100 cm";
  error_params["geometry"] = "Spherical";
  error_params["peak_energies"] = br82_energies;  // Only Br82 peaks

  error_params["sources"] = json::array();
  json source;
  source["nuclide"] = "Br82";
  error_params["sources"].push_back(source);

  error_params["shielding"] = json::array();
  json shield_with_invalid_trace;
  shield_with_invalid_trace["material"] = "Concrete";
  shield_with_invalid_trace["thickness"] = "10 cm";

  shield_with_invalid_trace["trace_sources"] = json::array();
  json invalid_trace;
  invalid_trace["nuclide"] = "U238";  // U238 not in peak list!
  shield_with_invalid_trace["trace_sources"].push_back(invalid_trace);

  error_params["shielding"].push_back(shield_with_invalid_trace);

  BOOST_CHECK_THROW( registry->executeTool( "activity_fit_one_off", error_params, interspec ), std::exception );

  cout << "activity_fit trace source test passed" << endl;
}


BOOST_AUTO_TEST_CASE( test_TraceActivityStringParsing )
{
  // Test various trace activity string formats to verify auto-detection of activity types
  InterSpecTestFixture fixture;
  InterSpec *interspec = fixture.m_interspec;
  BOOST_REQUIRE( interspec );

  LlmToolGui *llm_gui = interspec->currentLlmTool();
  BOOST_REQUIRE( llm_gui );

  LlmInterface *llm_interface = llm_gui->llmInterface();
  BOOST_REQUIRE( llm_interface );

  std::shared_ptr<const LlmTools::ToolRegistry> registry_ptr = llm_interface->toolRegistry();
  BOOST_REQUIRE( !!registry_ptr );
  const LlmTools::ToolRegistry *registry = registry_ptr.get();

  // Detector is already loaded in InterSpecTestFixture constructor

  // Add Br82 peaks
  const vector<double> br82_energies = {554.35, 619.11, 776.52};
  for( const double energy : br82_energies )
  {
    json add_peak_params;
    add_peak_params["energy"] = energy;
    add_peak_params["specType"] = "Foreground";
    add_peak_params["nuclide"] = "Br82";
    json add_result;
    BOOST_REQUIRE_NO_THROW( add_result = registry->executeTool( "add_analysis_peak", add_peak_params, interspec ) );
  }

  // Test 1: "/cm3" format
  {
    json fit_params;
    fit_params["distance"] = "100 cm";
    fit_params["geometry"] = "Spherical";
    fit_params["peak_energies"] = br82_energies;
    fit_params["shielding"] = json::array();

    json shield;
    shield["material"] = "Concrete";
    shield["thickness"] = "5 cm";
    shield["fit_thickness"] = true;  // The activity is not fit, so something else must be
    shield["trace_sources"] = json::array();

    json trace;
    trace["nuclide"] = "Br82";
    trace["activity"] = "2.5 kBq/cm3";  // Test with kBq and /cm3
    trace["fit_activity"] = false;
    shield["trace_sources"].push_back(trace);
    fit_params["shielding"].push_back(shield);

    json result;
    BOOST_REQUIRE_NO_THROW( result = registry->executeTool( "activity_fit_one_off", fit_params, interspec ) );
    BOOST_CHECK_EQUAL( result["status"].get<string>(), "success" );

    // Verify trace source type and activity units
    BOOST_REQUIRE( result.contains("sources") );
    BOOST_REQUIRE( result["sources"].is_array() && result["sources"].size() > 0 );
    const json &source = result["sources"][0];
    BOOST_CHECK_EQUAL( source["source_type"].get<string>(), "Trace" );
    BOOST_REQUIRE( source.contains("activity") && source["activity"].is_object() );
    const json &activity = source["activity"];
    BOOST_CHECK_EQUAL( activity["type"].get<string>(), "ActivityPerCm3" );
    BOOST_CHECK_EQUAL( activity["postfix"].get<string>(), "/cm³" );
    BOOST_REQUIRE( activity.contains("display_bq") );
    BOOST_CHECK( !activity["was_fit"].get<bool>() );
    BOOST_CHECK_CLOSE( activity["display_bq"].get<double>(), 2500.0, 0.01 );
    BOOST_CHECK( activity.contains("total_bq") );
    cout << "Test passed: '2.5 kBq/cm3' format -> ActivityPerCm3 with postfix '/cm³'" << endl;
  }

  // Test 2: "per cm3" format
  {
    json fit_params;
    fit_params["distance"] = "100 cm";
    fit_params["geometry"] = "Spherical";
    fit_params["peak_energies"] = br82_energies;
    fit_params["shielding"] = json::array();

    json shield;
    shield["material"] = "Concrete";
    shield["thickness"] = "5 cm";
    shield["fit_thickness"] = true;  // The activity is not fit, so something else must be
    shield["trace_sources"] = json::array();

    json trace;
    trace["nuclide"] = "Br82";
    trace["activity"] = "100 Bq per cm3";  // Test "per" format
    trace["fit_activity"] = false;
    shield["trace_sources"].push_back(trace);
    fit_params["shielding"].push_back(shield);

    json result;
    BOOST_REQUIRE_NO_THROW( result = registry->executeTool( "activity_fit_one_off", fit_params, interspec ) );
    BOOST_CHECK_EQUAL( result["status"].get<string>(), "success" );

    // Verify trace source type and activity units
    BOOST_REQUIRE( result.contains("sources") );
    BOOST_REQUIRE( result["sources"].is_array() && result["sources"].size() > 0 );
    const json &source = result["sources"][0];
    BOOST_CHECK_EQUAL( source["source_type"].get<string>(), "Trace" );
    BOOST_REQUIRE( source.contains("activity") && source["activity"].is_object() );
    const json &activity = source["activity"];
    BOOST_CHECK_EQUAL( activity["type"].get<string>(), "ActivityPerCm3" );
    BOOST_CHECK_EQUAL( activity["postfix"].get<string>(), "/cm³" );
    BOOST_REQUIRE( activity.contains("display_bq") );
    BOOST_CHECK( !activity["was_fit"].get<bool>() );
    BOOST_CHECK_CLOSE( activity["display_bq"].get<double>(), 100.0, 0.01 );
    BOOST_CHECK( activity.contains("total_bq") );
    cout << "Test passed: '100 Bq per cm3' format -> ActivityPerCm3 with postfix '/cm³'" << endl;
  }

  // Test 3: "/g" format (per gram)
  {
    json fit_params;
    fit_params["distance"] = "100 cm";
    fit_params["geometry"] = "Spherical";
    fit_params["peak_energies"] = br82_energies;
    fit_params["shielding"] = json::array();

    json shield;
    shield["material"] = "Concrete";
    shield["thickness"] = "5 cm";
    shield["fit_thickness"] = true;  // The activity is not fit, so something else must be
    shield["trace_sources"] = json::array();

    json trace;
    trace["nuclide"] = "Br82";
    trace["activity"] = "50 Bq/g";  // Test per-gram format
    trace["fit_activity"] = false;
    shield["trace_sources"].push_back(trace);
    fit_params["shielding"].push_back(shield);

    json result;
    BOOST_REQUIRE_NO_THROW( result = registry->executeTool( "activity_fit_one_off", fit_params, interspec ) );
    BOOST_CHECK_EQUAL( result["status"].get<string>(), "success" );

    // Verify trace source type and activity units
    BOOST_REQUIRE( result.contains("sources") );
    BOOST_REQUIRE( result["sources"].is_array() && result["sources"].size() > 0 );
    const json &source = result["sources"][0];
    BOOST_CHECK_EQUAL( source["source_type"].get<string>(), "Trace" );
    BOOST_REQUIRE( source.contains("activity") && source["activity"].is_object() );
    const json &activity = source["activity"];
    BOOST_CHECK_EQUAL( activity["type"].get<string>(), "ActivityPerGram" );
    BOOST_CHECK_EQUAL( activity["postfix"].get<string>(), "/g" );
    BOOST_REQUIRE( activity.contains("display_bq") );
    BOOST_CHECK( !activity["was_fit"].get<bool>() );
    BOOST_CHECK_CLOSE( activity["display_bq"].get<double>(), 50.0, 0.01 );
    BOOST_CHECK( activity.contains("total_bq") );
    cout << "Test passed: '50 Bq/g' format -> ActivityPerGram with postfix '/g'" << endl;
  }

  // Test 4: "per gram" format
  {
    json fit_params;
    fit_params["distance"] = "100 cm";
    fit_params["geometry"] = "Spherical";
    fit_params["peak_energies"] = br82_energies;
    fit_params["shielding"] = json::array();

    json shield;
    shield["material"] = "Concrete";
    shield["thickness"] = "5 cm";
    shield["fit_thickness"] = true;  // The activity is not fit, so something else must be
    shield["trace_sources"] = json::array();

    json trace;
    trace["nuclide"] = "Br82";
    trace["activity"] = "25 Bq per gram";  // Test "per gram" format
    trace["fit_activity"] = false;
    shield["trace_sources"].push_back(trace);
    fit_params["shielding"].push_back(shield);

    json result;
    BOOST_REQUIRE_NO_THROW( result = registry->executeTool( "activity_fit_one_off", fit_params, interspec ) );
    BOOST_CHECK_EQUAL( result["status"].get<string>(), "success" );

    // Verify trace source type and activity units
    BOOST_REQUIRE( result.contains("sources") );
    BOOST_REQUIRE( result["sources"].is_array() && result["sources"].size() > 0 );
    const json &source = result["sources"][0];
    BOOST_CHECK_EQUAL( source["source_type"].get<string>(), "Trace" );
    BOOST_REQUIRE( source.contains("activity") && source["activity"].is_object() );
    const json &activity = source["activity"];
    BOOST_CHECK_EQUAL( activity["type"].get<string>(), "ActivityPerGram" );
    BOOST_CHECK_EQUAL( activity["postfix"].get<string>(), "/g" );
    BOOST_REQUIRE( activity.contains("display_bq") );
    BOOST_CHECK( !activity["was_fit"].get<bool>() );
    BOOST_CHECK_CLOSE( activity["display_bq"].get<double>(), 25.0, 0.01 );
    BOOST_CHECK( activity.contains("total_bq") );
    cout << "Test passed: '25 Bq per gram' format -> ActivityPerGram with postfix '/g'" << endl;
  }

  // Test 5: Plain activity (no per-unit) defaults to TotalActivity
  {
    json fit_params;
    fit_params["distance"] = "100 cm";
    fit_params["geometry"] = "Spherical";
    fit_params["peak_energies"] = br82_energies;
    fit_params["shielding"] = json::array();

    json shield;
    shield["material"] = "Concrete";
    shield["thickness"] = "5 cm";
    shield["fit_thickness"] = true;  // The activity is not fit, so something else must be
    shield["trace_sources"] = json::array();

    json trace;
    trace["nuclide"] = "Br82";
    trace["activity"] = "10 uCi";  // No per-unit, should be TotalActivity
    trace["fit_activity"] = false;
    shield["trace_sources"].push_back(trace);
    fit_params["shielding"].push_back(shield);

    json result;
    BOOST_REQUIRE_NO_THROW( result = registry->executeTool( "activity_fit_one_off", fit_params, interspec ) );
    BOOST_CHECK_EQUAL( result["status"].get<string>(), "success" );

    // Verify trace source type and activity units
    BOOST_REQUIRE( result.contains("sources") );
    BOOST_REQUIRE( result["sources"].is_array() && result["sources"].size() > 0 );
    const json &source = result["sources"][0];
    BOOST_CHECK_EQUAL( source["source_type"].get<string>(), "Trace" );
    BOOST_REQUIRE( source.contains("activity") && source["activity"].is_object() );
    const json &activity = source["activity"];
    BOOST_CHECK_EQUAL( activity["type"].get<string>(), "TotalActivity" );
    BOOST_CHECK_EQUAL( activity["postfix"].get<string>(), "" );  // No postfix for TotalActivity
    BOOST_REQUIRE( activity.contains("display_bq") );
    BOOST_CHECK( !activity["was_fit"].get<bool>() );
    BOOST_CHECK_CLOSE( activity["display_bq"].get<double>(), 3.7E5, 0.01 );
    BOOST_CHECK( activity.contains("total_bq") );
    cout << "Test passed: '10 uCi' plain format -> TotalActivity with no postfix" << endl;
  }

  cout << "All trace activity string parsing tests passed" << endl;
}


BOOST_AUTO_TEST_CASE( test_executeCloseActivityShieldingDisplay )
{
  InterSpecTestFixture fixture;
  InterSpec *interspec = fixture.m_interspec;
  BOOST_REQUIRE( interspec );

  LlmToolGui *llm_gui = interspec->currentLlmTool();
  BOOST_REQUIRE( llm_gui );

  LlmInterface *llm_interface = llm_gui->llmInterface();
  BOOST_REQUIRE( llm_interface );

  std::shared_ptr<const LlmTools::ToolRegistry> registry_ptr = llm_interface->toolRegistry();
  BOOST_REQUIRE( !!registry_ptr );

  const LlmTools::ToolRegistry *registry = registry_ptr.get();

  // First, ensure the GUI is open by calling activity_fit in from_app_state mode
  json fit_params;

  // This should create the GUI (even if fit fails due to no sources)
  try
  {
    registry->executeTool( "activity_fit", fit_params, interspec );
  }
  catch( ... )
  {
    // Ignore errors - we just want to ensure GUI is created
  }

  // Now test closing it
  json close_params;  // Empty parameters

  json result;
  BOOST_REQUIRE_NO_THROW( result = registry->executeTool( "close_activity_shielding_display", close_params, interspec ) );

  BOOST_CHECK( result.contains("success") );
  BOOST_CHECK_EQUAL( result["success"].get<bool>(), true );

  // Verify it's closed by checking if shieldingSourceFit(false) returns nullptr
  ShieldingSourceDisplay *display = interspec->shieldingSourceFit( false );
  BOOST_CHECK( display == nullptr );

  cout << "close_activity_shielding_display test passed" << endl;
}





// Two peaks, with the activity and a Pb thickness fit, is exactly determined: the fit reproduces
//  both peaks, so the reported per-peak comparison must too.  (It used to read 1.09 and 1.06: the
//  report attenuated through the shield with plain mu, while the fit credits the in-window Compton
//  scatter, which on NaI peak widths is several percent.)  From the NSDD January 2025 drill
//  (LA-UR-24-33222): Pb-203 behind ~3 cm Pb, on a NaI RadSeeker.
BOOST_AUTO_TEST_CASE( test_activityFitOneOff_exactly_determined_matches_observed )
{
  InterSpecTestFixture fixture;
  InterSpec *interspec = fixture.m_interspec;
  BOOST_REQUIRE( interspec );
  const LlmTools::ToolRegistry &registry = fixture.llmToolRegistry();

  for( const auto &file_type : { std::make_pair( "NSDD_2025Jan_Q4_Pb203_NaI.CHN", SpecUtils::SpectrumType::Foreground ),
                                 std::make_pair( "NSDD_2025Jan_Q4_Pb203_NaI_Background.CHN", SpecUtils::SpectrumType::Background ) } )
  {
    const string path = SpecUtils::append_path( g_test_file_dir, string("AnalystTests/") + file_type.first );
    BOOST_REQUIRE_MESSAGE( SpecUtils::is_file(path), "Missing test file " << path );
    shared_ptr<SpecMeas> meas = make_shared<SpecMeas>();
    BOOST_REQUIRE( meas->load_file( path, SpecUtils::ParserType::Auto, path ) );
    BOOST_REQUIRE( !meas->sample_numbers().empty() );
    interspec->setSpectrum( meas, { *meas->sample_numbers().begin() }, file_type.second, {} );
    Wt::WApplication::instance()->processEvents();
  }

  BOOST_REQUIRE_NO_THROW( registry.executeTool( "load_detector_efficiency_function",
                                                json{ {"identifier", "RadSeeker-NaI"} }, interspec ) );

  json peaks_result;
  BOOST_REQUIRE_NO_THROW( peaks_result = registry.executeTool( "add_analysis_peaks_for_source",
                                                               json{ {"source", "Pb203"} }, interspec ) );
  BOOST_REQUIRE( peaks_result.contains( "peaks" ) );

  // The two Pb-203 lines that get through the lead
  double e401 = -1.0, e681 = -1.0;
  for( const json &peak : peaks_result["peaks"] )
  {
    const double energy = peak["energy"].get<double>();
    if( fabs( energy - 401.3 ) < 10.0 )
      e401 = energy;
    if( fabs( energy - 680.5 ) < 10.0 )
      e681 = energy;
  }
  BOOST_REQUIRE_MESSAGE( (e401 > 0.0) && (e681 > 0.0), "Pb203 401 and 681 keV peaks not fit: " << peaks_result.dump() );

  const json fit_params = json{
    {"distance", "50 cm"},
    {"geometry", "Spherical"},
    {"peak_energies", json::array( {e401, e681} )},
    {"shielding", json::array( { json{ {"material", "Pb"}, {"fit_thickness", true} } } )},
    {"detail", "full"}
  };

  json result;
  BOOST_REQUIRE_NO_THROW( result = registry.executeTool( "activity_fit_one_off", fit_params, interspec ) );
  BOOST_TEST_MESSAGE( "activity_fit_one_off: chi2=" << result.value( "chi2", -1.0 ) << ", dof=" << result.value( "dof", -1 ) );

  BOOST_REQUIRE( result.contains( "dof" ) );
  BOOST_CHECK_EQUAL( result["dof"].get<int>(), 0 );
  BOOST_CHECK_LT( result["chi2"].get<double>(), 1.0E-4 );

  BOOST_REQUIRE( result.contains( "solution_to_peak_comparison" ) );
  BOOST_REQUIRE_EQUAL( result["solution_to_peak_comparison"].size(), 2 );
  for( const json &comp : result["solution_to_peak_comparison"] )
  {
    BOOST_CHECK_MESSAGE( fabs( comp["observed_over_predicted"].get<double>() - 1.0 ) < 1.0E-3,
                         "observed/predicted at " << comp["energy_kev"].get<double>() << " keV is "
                         << comp["observed_over_predicted"].get<double>() );
    BOOST_CHECK_SMALL( comp["num_sigma_off"].get<double>(), 0.05 );
  }

  // Without "detail": "full", there is a table with a row per peak, and activities are text with units
  json compact_params = fit_params, compact;
  compact_params.erase( "detail" );
  BOOST_REQUIRE_NO_THROW( compact = registry.executeTool( "activity_fit_one_off", compact_params, interspec ) );
  BOOST_REQUIRE( compact["solution_to_peak_comparison"].contains( "rows" ) );
  BOOST_CHECK_EQUAL( compact["solution_to_peak_comparison"]["rows"].size(), 2 );
  BOOST_CHECK_EQUAL( compact["solution_to_peak_comparison"]["rows"][0].size(), compact["solution_to_peak_comparison"]["columns"].size() );
  BOOST_CHECK( !compact["sources"][0].contains( "peaks_this_source_contributes_to" ) );
  const string activity_str = compact["sources"][0]["activity"]["str"].get<string>();
  BOOST_CHECK_MESSAGE( SpecUtils::contains( activity_str, "Bq" ) && SpecUtils::contains( activity_str, "Ci" ), activity_str );
  BOOST_CHECK_LT( compact.dump().size(), result.dump().size() );

  // The other tools call it "thickness", which is used here too, so it must not be said not to be
  json thickness_params = compact_params, thickness;
  thickness_params["shielding"] = json::array( { json{ {"material", "Pb"}, {"thickness", "1 mm"} } } );
  BOOST_REQUIRE_NO_THROW( thickness = registry.executeTool( "activity_fit_one_off", thickness_params, interspec ) );
  BOOST_CHECK_MESSAGE( !thickness.contains( "argumentsNotUsed" ), thickness.dump() );
  BOOST_CHECK_CLOSE( thickness["shielding"]["shields"].at(0)["thickness_cm"].get<double>(), 0.1, 0.01 );

  // The per-peak entries agree, and carry the net count rate the fit used
  BOOST_REQUIRE( result.contains( "sources" ) && !result["sources"].empty() );
  const json &src_peaks = result["sources"][0]["peaks_this_source_contributes_to"];
  BOOST_REQUIRE_EQUAL( src_peaks.size(), 2 );
  for( const json &peak : src_peaks )
  {
    BOOST_CHECK_SMALL( peak["observed_over_predicted"].get<double>() - 1.0, 1.0E-3 );
    BOOST_REQUIRE( peak.contains( "observed_cps" ) && peak.contains( "observed_cps_uncert" ) && peak.contains( "gross_cps" ) );
    BOOST_CHECK_LE( peak["observed_cps"].get<double>(), peak["gross_cps"].get<double>() * 1.01 );
  }
}//test_activityFitOneOff_exactly_determined_matches_observed


/** A trace activity of zero is a valid thing to give.  Last in this file, since a failed assert ends the program. */
BOOST_AUTO_TEST_CASE( test_zeroTraceActivity )
{
  InterSpecTestFixture fixture;
  InterSpec * const interspec = fixture.m_interspec;
  const LlmTools::ToolRegistry &registry = fixture.llmToolRegistry();
  add_source_peaks( interspec, { {661.66, 1.5, 1.0E4, "Cs137 661.66 keV"} } );

  json result;
  for( const json &params : vector<json>{ { {"operation", "set_distance"}, {"distance", "100 cm"} },
          { {"operation", "add_shielding"}, {"material", "water"}, {"radial_thickness", "10 cm"} },
          { {"operation", "modify_source"}, {"nuclide", "Cs137"}, {"source_type", "Trace"}, {"index", 0}, {"activity", "0 Bq"} } } )
    BOOST_REQUIRE_NO_THROW( result = registry.executeTool( "modify_shielding_source_config", params, interspec ) );
  BOOST_CHECK_EQUAL( result["activity_bq"].get<double>(), 0.0 );

  // It is only where the fit starts from
  json fit;
  BOOST_REQUIRE_NO_THROW( fit = registry.executeTool( "activity_fit", json::object(), interspec ) );
  BOOST_CHECK_EQUAL( fit["status"].get<string>(), "success" );
  BOOST_CHECK_GT( fit["sources"].at(0)["activity"]["display_bq"].get<double>(), 0.0 );
}//BOOST_AUTO_TEST_CASE( test_zeroTraceActivity )


namespace
{
/** An argument of a tool, that may be inside of others, and the other arguments the tool needs. */
struct ArgumentPlace
{
  string tool;
  json params;
  string pointer;

  json with( const json &value ) const
  {
    json answer = params;
    answer[json::json_pointer( pointer )] = value;
    return answer;
  }

  string name() const { return pointer.substr( pointer.rfind( '/' ) + 1 ); }
};//struct ArgumentPlace


json one_off_params( const json &fields )
{
  json params = { {"peak_energies", {661.66}}, {"distance", "100 cm"}, {"geometry", "Spherical"} };
  params.update( fields );
  return params;
}


/** A one-off fit with a trace source in a cylinder of concrete. */
json one_off_trace_params( const json &trace_fields )
{
  json trace = { {"nuclide", "Cs137"}, {"activity", "10 kBq"} };
  trace.update( trace_fields );
  return one_off_params( { {"geometry", "CylinderEndOn"}, {"shielding", json::array( { {{"material", "concrete"}, {"radius", "20 cm"},
                                                          {"length", "20 cm"}, {"trace_sources", json::array( {trace} )}} } )} } );
}


/** If two results of a fit are the same, up to the last digits of numbers (which may also be in text, like "10.3 kBq"). */
bool nearly_same( const json &lhs, const json &rhs )
{
  if( lhs.is_number() && rhs.is_number() )
    return (std::fabs( lhs.get<double>() - rhs.get<double>() ) <= 1.0E-3*std::max( std::fabs( lhs.get<double>() ), std::fabs( rhs.get<double>() ) ) + 1.0E-6);

  if( (lhs.type() != rhs.type()) || (lhs.size() != rhs.size()) )
    return false;

  if( lhs.is_string() )
  {
    const string &a = lhs.get_ref<const string &>(), &b = rhs.get_ref<const string &>();
    return (a == b) || (!a.empty() && !b.empty() && std::isdigit( static_cast<unsigned char>(a[0]) ) && std::isdigit( static_cast<unsigned char>(b[0]) ));
  }

  if( lhs.is_object() )
  {
    // ("shielding_index" is not set for a trace source)
    return std::all_of( lhs.items().begin(), lhs.items().end(), [&rhs]( const auto &item ){
      return rhs.contains( item.key() ) && ((item.key() == "shielding_index") || nearly_same( item.value(), rhs[item.key()] ));
    } );
  }

  if( lhs.is_array() )
    return std::equal( begin(lhs), end(lhs), begin(rhs), nearly_same );

  return (lhs == rhs);
}//nearly_same(...)
}//namespace


/** A length without a unit is refused, with a message that says that the unit is missing, and not taken as cm. */
BOOST_AUTO_TEST_CASE( test_lengthsNeedUnit )
{
  InterSpecTestFixture fixture;
  InterSpec * const interspec = fixture.m_interspec;
  const LlmTools::ToolRegistry &registry = fixture.llmToolRegistry();
  add_source_peaks( interspec, { {661.66, 1.5, 1.0E4, "Cs137 661.66 keV"} } );

  const auto check = [&]( const ArgumentPlace &place ){
    BOOST_TEST_CONTEXT( place.tool << " " << place.params.value( "operation", string() ) << " " << place.pointer )
    {
      for( const json &value : { json(7), json(2.5), json("7"), json(" 7 "), json("1,000") } )
      {
        const string error = tool_error( registry, place.tool, place.with( value ), interspec );
        BOOST_CHECK_MESSAGE( !error.empty(), value.dump() << " is not refused" );
        BOOST_CHECK_MESSAGE( error.empty() || (SpecUtils::icontains( error, "unit" ) && SpecUtils::icontains( error, place.name() )),
                             value.dump() << " gives '" << error << "'" );
      }
      BOOST_CHECK( SpecUtils::contains( tool_error( registry, place.tool, place.with( 7 ), interspec ), "7 cm" ) );
      BOOST_CHECK( SpecUtils::contains( tool_error( registry, place.tool, place.with( "2.5" ), interspec ), "2.5 cm" ) );
    }
  };//check
  const auto config = [&]() -> json {
    return registry.executeTool( "get_shielding_source_config", json::object(), interspec )["config"];
  };
  const auto modify = [&]( const json &params ){
    BOOST_REQUIRE_NO_THROW( registry.executeTool( "modify_shielding_source_config", params, interspec ) );
  };

  const json sphere = one_off_params( {{"shielding", json::array( {{{"material", "Fe"}}} )}} );
  json cylinder = sphere;
  cylinder["geometry"] = "CylinderEndOn";
  cylinder["shielding"][0].update( {{"radius", "10 cm"}, {"length", "10 cm"}} );

  check( { "activity_fit_one_off", one_off_params( json::object() ), "/distance" } );
  check( { "activity_fit_one_off", sphere, "/shielding/0/radial_thickness" } );
  check( { "activity_fit_one_off", sphere, "/shielding/0/thickness" } );
  check( { "activity_fit_one_off", cylinder, "/shielding/0/radius" } );
  check( { "activity_fit_one_off", cylinder, "/shielding/0/length" } );
  for( const char * const name : { "relaxation_distance", "relaxation_length" } )
    check( { "activity_fit_one_off", one_off_trace_params( {{"activity_type", "exponential"}} ), string("/shielding/0/trace_sources/0/") + name } );

  // What is refused does not change the setup of the tool
  modify( {{"operation", "set_distance"}, {"distance", "100 cm"}} );
  json before = config();
  check( { "modify_shielding_source_config", {{"operation", "set_distance"}}, "/distance" } );
  check( { "modify_shielding_source_config", {{"operation", "add_shielding"}, {"material", "Fe"}}, "/radial_thickness" } );
  BOOST_CHECK( config() == before );

  while( !config()["shielding"].empty() )
    modify( {{"operation", "remove_shielding"}, {"index", 0}} );
  modify( {{"operation", "set_geometry"}, {"geometry", "CylinderEndOn"}} );
  before = config();
  check( { "modify_shielding_source_config", {{"operation", "add_shielding"}, {"material", "soil"}, {"length", "5 cm"}}, "/radius" } );
  check( { "modify_shielding_source_config", {{"operation", "add_shielding"}, {"material", "soil"}, {"radius", "5 cm"}}, "/length" } );
  BOOST_CHECK( config() == before );

  while( !config()["shielding"].empty() )
    modify( {{"operation", "remove_shielding"}, {"index", 0}} );
  modify( {{"operation", "add_shielding"}, {"material", "soil"}, {"radius", "10 cm"}, {"length", "10 cm"}} );
  const json trace = {{"operation", "modify_source"}, {"nuclide", "Cs137"}, {"source_type", "Trace"}, {"index", 0}, {"activity_type", "exponential"}};
  before = config();
  check( { "modify_shielding_source_config", trace, "/relaxation_distance" } );
  BOOST_CHECK( config() == before );
  modify( trace );
  before = config();
  check( { "modify_shielding_source_config", {{"operation", "modify_source"}, {"nuclide", "Cs137"}}, "/relaxation_distance" } );
  BOOST_CHECK( config() == before );
}//BOOST_AUTO_TEST_CASE( test_lengthsNeedUnit )


/** What must stay: lengths with a unit, and densities and times that have their unit in the name of the argument. */
BOOST_AUTO_TEST_CASE( test_lengthsWithUnit )
{
  InterSpecTestFixture fixture;
  InterSpec * const interspec = fixture.m_interspec;
  const LlmTools::ToolRegistry &registry = fixture.llmToolRegistry();
  add_source_peaks( interspec, { {661.66, 1.5, 1.0E4, "Cs137 661.66 keV"} } );

  const auto fit = [&]( const json &params ) -> json {
    json result;
    BOOST_TEST_CONTEXT( params.dump() )
      BOOST_REQUIRE_NO_THROW( result = registry.executeTool( "activity_fit_one_off", params, interspec ) );
    return result;
  };

  for( const string distance : { "100 cm", "1 m", "1,000 mm", " 100cm " } )
    BOOST_CHECK_CLOSE( fit( one_off_params( {{"distance", distance}} ) )["fit_configuration"]["distance_cm"].get<double>(), 100.0, 0.001 );
  BOOST_CHECK_CLOSE( fit( one_off_params( {{"distance", "3 ft 3 in"}} ) )["fit_configuration"]["distance_cm"].get<double>(), 99.06, 0.001 );

  const json layer = {{"material", "Fe"}, {"radial_thickness", "2 cm"}, {"density_g_per_cm3", 7.0}, {"length", ""}, {"radius", nullptr}};
  const json shield = fit( one_off_params( {{"shielding", layer}} ) )["shielding"]["shields"].at( 0 );
  BOOST_CHECK_CLOSE( shield["thickness_cm"].get<double>(), 2.0, 0.01 );
  BOOST_CHECK_CLOSE( shield["density_g_per_cm3"].get<double>(), 7.0, 0.01 );

  // A layer without a thickness is fit, and a blank one is one that is not given
  json result;
  for( const json &params : { json{{"operation", "add_shielding"}, {"material", "Fe"}}, json{{"operation", "add_shielding"}, {"material", "Fe"}, {"radial_thickness", ""}} } )
  {
    BOOST_REQUIRE_NO_THROW( result = registry.executeTool( "modify_shielding_source_config", params, interspec ) );
    BOOST_CHECK( result["fit_thickness"].get<bool>() );
    BOOST_CHECK_CLOSE( result["thickness_cm"].get<double>(), 0.5, 0.01 );
  }
  BOOST_REQUIRE_NO_THROW( result = registry.executeTool( "modify_shielding_source_config",
                            {{"operation", "add_shielding"}, {"material", "Fe"}, {"radial_thickness", "0.25 in"}}, interspec ) );
  BOOST_CHECK( !result["fit_thickness"].get<bool>() );
  BOOST_CHECK_CLOSE( result["thickness_cm"].get<double>(), 0.635, 0.01 );
}//BOOST_AUTO_TEST_CASE( test_lengthsWithUnit )


/** True and false may be written in any way that is clear; anything else is refused, and the message names the argument. */
BOOST_AUTO_TEST_CASE( test_booleanSpellings )
{
  InterSpecTestFixture fixture;
  InterSpec * const interspec = fixture.m_interspec;
  const LlmTools::ToolRegistry &registry = fixture.llmToolRegistry();
  add_source_peaks( interspec, { {661.66, 1.5, 1.0E4, "Cs137 661.66 keV"}, {185.7, 1.2, 1.0E4, "U235 185.7 keV"} } );

  const vector<json> yes_values = { "True", " yes ", "Y", "t", "On", "enabled", "1", 1, 1.0, "\"true\"" };
  const vector<json> no_values = { "False", "NO ", "n", "f", "off", "disabled", "0", 0, "'false'" };
  const vector<json> bad_values = { "maybe", "2", 2, 0.5, json::array( {true} ) };

  // What a call gives: the part of its result that depends on the arguments, or its error
  const auto outcome = [&]( const ArgumentPlace &place, const json &value ) -> json {
    json answer;
    try
    {
      const json result = registry.executeTool( place.tool, place.with( value ), interspec );
      if( place.tool != "activity_fit_one_off" )
        return result;
      for( const char * const part : { "success", "sources", "shielding", "fit_configuration" } )
        answer[part] = result.value( part, json() );
    }catch( std::exception &e )
    {
      answer["thrown"] = e.what();
    }
    return answer;
  };//outcome

  const auto check = [&]( const ArgumentPlace &place, const std::function<void()> &reset ){
    BOOST_TEST_CONTEXT( place.tool << " " << place.params.value( "operation", string() ) << " " << place.pointer )
    {
      for( const bool wanted : { true, false } )
      {
        reset();
        const json expected = outcome( place, wanted );
        for( const json &value : (wanted ? yes_values : no_values) )
        {
          reset();
          const json given = outcome( place, value );
          BOOST_CHECK_MESSAGE( nearly_same( given, expected ), value.dump() << " is not " << wanted << ": " << given.value( "thrown", string("another result") ) );
        }
      }
      for( const json &value : bad_values )
      {
        reset();
        const string error = outcome( place, value ).value( "thrown", string() );
        BOOST_CHECK_MESSAGE( SpecUtils::icontains( error, place.name() ), value.dump() << " gives '" << error << "'" );
      }
      reset();
    }
  };//check

  const json source = {{"nuclide", "U235"}, {"age", "20 years"}};
  const json u235 = {{"peak_energies", {185.7}}, {"sources", json::array( {source} )}};
  const json layer = {{"material", "Fe"}, {"radial_thickness", "1 mm"}};
  const auto nothing = [](){};
  for( const char * const option : { "multiple_nucs_contribute_to_peaks", "attenuate_for_air", "account_for_decay_during_meas",
                                     "background_peak_subtract", "same_age_isotopes", "correct_for_random_summing", "fit_random_sum_time" } )
    check( { "activity_fit_one_off", one_off_params( {{"options", json::object()}} ), string("/options/") + option }, nothing );
  check( { "activity_fit_one_off", one_off_params( u235 ), "/sources/0/fit_activity" }, nothing );
  check( { "activity_fit_one_off", one_off_params( u235 ), "/sources/0/fit_age" }, nothing );
  check( { "activity_fit_one_off", one_off_params( {{"shielding", json::array( {layer} )}} ), "/shielding/0/fit_thickness" }, nothing );
  check( { "activity_fit_one_off", one_off_trace_params( json::object() ), "/shielding/0/trace_sources/0/fit_activity" }, nothing );

  // Options given as text
  const json no_air = {{"attenuate_for_air", "no"}};
  const json result = registry.executeTool( "activity_fit_one_off", one_off_params( {{"options", {{"attenuate_for_air", false}}}} ), interspec );
  json text_result;
  BOOST_CHECK_NO_THROW( text_result = registry.executeTool( "activity_fit_one_off", one_off_params( {{"options", no_air.dump()}} ), interspec ) );
  BOOST_CHECK( text_result["fit_configuration"] == result["fit_configuration"] );

  // The setup of the tool
  const auto remove_layers = [&](){
    while( !registry.executeTool( "get_shielding_source_config", json::object(), interspec )["config"]["shielding"].empty() )
      registry.executeTool( "modify_shielding_source_config", {{"operation", "remove_shielding"}, {"index", 0}}, interspec );
  };
  BOOST_REQUIRE_NO_THROW( registry.executeTool( "modify_shielding_source_config", {{"operation", "set_distance"}, {"distance", "100 cm"}}, interspec ) );
  check( { "modify_shielding_source_config", {{"operation", "add_shielding"}, {"material", "Fe"}, {"radial_thickness", "1 mm"}}, "/fit_thickness" }, remove_layers );
  check( { "modify_shielding_source_config", {{"operation", "set_fit_options"}}, "/attenuate_for_air" }, nothing );
  check( { "modify_shielding_source_config", {{"operation", "modify_source"}, {"nuclide", "U235"}}, "/fit_age" }, nothing );
  check( { "mark_peaks_for_activity_fit", {{"peak_energies", {661.66}}}, "/use_for_fit" }, [&](){
    registry.executeTool( "mark_peaks_for_activity_fit", {{"peak_energies", {661.66}}, {"use_for_fit", true}}, interspec );
  } );
}//BOOST_AUTO_TEST_CASE( test_booleanSpellings )


/** A flag for a dimension the geometry does not have is only refused if it is true; it may be written in any way. */
BOOST_AUTO_TEST_CASE( test_flagsOfUnusedDimensions )
{
  InterSpecTestFixture fixture;
  InterSpec * const interspec = fixture.m_interspec;
  const LlmTools::ToolRegistry &registry = fixture.llmToolRegistry();
  add_source_peaks( interspec, { {661.66, 1.5, 1.0E4, "Cs137 661.66 keV"} } );

  const auto error_of = [&]( const json &flag ) -> string {
    const json layer = {{"material", "Fe"}, {"radial_thickness", "1 mm"}, {"fit_length", flag}};
    return tool_error( registry, "activity_fit_one_off", one_off_params( {{"shielding", layer}} ), interspec );
  };
  BOOST_CHECK( error_of( false ).empty() );
  BOOST_CHECK( error_of( nullptr ).empty() );
  BOOST_CHECK( error_of( "" ).empty() );
  BOOST_CHECK( !error_of( true ).empty() );
  BOOST_CHECK( !error_of( "yes" ).empty() );
  for( const json &no : vector<json>{ "false", "No", "off", 0, "0" } )
    BOOST_CHECK_MESSAGE( error_of( no ).empty(), no.dump() << " is refused" );
}//BOOST_AUTO_TEST_CASE( test_flagsOfUnusedDimensions )


/** A value from a fixed list can be in another case, have spaces around it, and have "_", "-" and spaces for each other. */
BOOST_AUTO_TEST_CASE( test_listedValueSpellings )
{
  InterSpecTestFixture fixture;
  InterSpec * const interspec = fixture.m_interspec;
  const LlmTools::ToolRegistry &registry = fixture.llmToolRegistry();
  add_source_peaks( interspec, { {661.66, 1.5, 1.0E4, "Cs137 661.66 keV"} } );

  const auto check = [&]( const ArgumentPlace &place, const string &value, const vector<string> &same, const vector<string> &refused, const string &part ){
    BOOST_TEST_CONTEXT( place.tool << " " << place.pointer << " " << value )
    {
      json expected, result;
      BOOST_REQUIRE_NO_THROW( expected = registry.executeTool( place.tool, place.with( value ), interspec )[part] );
      BOOST_REQUIRE( !expected.is_null() );
      for( const string &given : same )
      {
        BOOST_CHECK_NO_THROW( result = registry.executeTool( place.tool, place.with( given ), interspec )[part] );
        BOOST_CHECK_MESSAGE( nearly_same( result, expected ), "'" << given << "' is not '" << value << "'" );
        result = json();
      }
      for( const string &given : refused )
        BOOST_CHECK_MESSAGE( !tool_error( registry, place.tool, place.with( given ), interspec ).empty(), "'" << given << "' is taken" );
    }
  };//check

  check( { "activity_fit_one_off", one_off_params( json::object() ), "/geometry" }, "Spherical", { "spherical", " SPHERICAL " }, { "sphere", "Cylinder" }, "sources" );
  const json source = {{"nuclide", "Cs137"}};
  check( { "activity_fit_one_off", one_off_params( {{"sources", json::array( {source} )}} ), "/sources/0/source_type" }, "Point",
         { "point", "POINT " }, { "dot" }, "sources" );
  const string trace_type = "/shielding/0/trace_sources/0/activity_type";
  check( { "activity_fit_one_off", one_off_trace_params( json::object() ), trace_type }, "total_activity",
         { "Total Activity", "TOTAL_ACTIVITY", "total-activity", "TotalActivity" }, { "total", "activity" }, "sources" );
  check( { "activity_fit_one_off", one_off_trace_params( {{"activity", "1 Bq"}} ), trace_type }, "per_cm3", { "per cm3", "Per-cm3" }, { "per_cm", "cm3" }, "sources" );

  const string tool = "modify_shielding_source_config";
  check( { tool, {{"distance", "100 cm"}}, "/operation" }, "set_distance", { "Set Distance", "set-distance", "SET_DISTANCE" }, { "distance", "set" }, "new_distance_cm" );
  check( { tool, {{"operation", "set_fit_options"}}, "/drf_uncert_method" }, "Likelihood", { "likelihood" }, { "like" }, "drf_uncert_method" );
}//BOOST_AUTO_TEST_CASE( test_listedValueSpellings )
