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
#include <limits>
#include <string>
#include <fstream>
#include <iostream>

#include <Wt/Utils.h>
#include <Wt/WLocale.h>
#include <Wt/WApplication.h>
#include <Wt/Test/WTestEnvironment.h>

#ifdef _WIN32
#include "winsock2.h"
#include "Windows.h"
#endif

#define BOOST_TEST_MODULE LlmToolRegistry_suite
#include <boost/test/included/unit_test.hpp>

#include "SpecUtils/DateTime.h"
#include "SpecUtils/Filesystem.h"
#include "SpecUtils/StringAlgo.h"

#include "SandiaDecay/SandiaDecay.h"

#include "InterSpec/SpecMeas.h"
#include "InterSpec/PeakFitDetPrefs.h"
#include "InterSpec/UndoRedoManager.h"
#include "InterSpec/InterSpec.h"
#include "InterSpec/PeakFitUtils.h"
#include "InterSpec/PhysicalUnits.h"
#include "InterSpec/UserPreferences.h"
#include "InterSpec/FitPeaksForNuclidesGui.h"
#include "InterSpec/LlmConfig.h"
#include "InterSpec/LlmToolGui.h"
#include "InterSpec/InterSpecApp.h"
#include "InterSpec/LlmInterface.h"
#include "InterSpec/DrfSelect.h"
#include "InterSpec/PeakDef.h"
#include "InterSpec/PeakModel.h"
#include "InterSpec/AnalystChecks.h"
#include "InterSpec/LlmApiProtocol.h"
#include "InterSpec/LlmToolRegistry.h"
#include "InterSpec/DecayDataBaseServer.h"
#include "InterSpec/DetectorPeakResponse.h"
#include "InterSpec/FitPeaksForNuclides.h"
#include "InterSpec/SpectrumChartImage.h"

#include "external_libs/SpecUtils/3rdparty/nlohmann/json.hpp"

using namespace std;
using namespace boost::unit_test;
using json = nlohmann::json;

// TODO: as of 20251013, need to add tests for: `currie_mda_calc`, `add_analysis_peaks_for_source`, `automated_source_id_results`, and `nuclides_with_primary_gammas_in_energy_range` 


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


BOOST_AUTO_TEST_CASE( test_executeGetMaterials )
{
  InterSpecTestFixture fixture;

  const LlmTools::ToolRegistry &registry = fixture.llmToolRegistry();

  // Get materials - no parameters needed
  json result;
  BOOST_REQUIRE_NO_THROW( result = registry.executeTool("get_materials", json::object(), fixture.m_interspec) );

  // Should return an object with a "materials" array
  BOOST_REQUIRE( result.is_object() );
  BOOST_REQUIRE( result.contains("materials") );
  const json &materials = result["materials"];
  BOOST_CHECK( materials.is_array() );
  BOOST_CHECK( !materials.empty() );

  // Check for some expected materials
  bool found_water = false;
  bool found_air = false;
  bool found_concrete = false;

  for( const auto &material : materials )
  {
    BOOST_CHECK( material.is_string() );
    const string mat_name = material.get<string>();

    if( SpecUtils::icontains(mat_name, "water") )
      found_water = true;
    if( SpecUtils::icontains(mat_name, "air") )
      found_air = true;
    if( SpecUtils::icontains(mat_name, "concrete") )
      found_concrete = true;
  }

  BOOST_CHECK_MESSAGE( found_water, "Materials list should contain water" );
  BOOST_CHECK_MESSAGE( found_air, "Materials list should contain air" );
  BOOST_CHECK_MESSAGE( found_concrete, "Materials list should contain concrete" );
}


BOOST_AUTO_TEST_CASE( test_executeGetMaterialInfo )
{
  InterSpecTestFixture fixture;

  const LlmTools::ToolRegistry &registry = fixture.llmToolRegistry();

  // Test with valid material
  json params;
  params["material"] = "water";

  json result;
  BOOST_REQUIRE_NO_THROW( result = registry.executeTool("get_material_info", params, fixture.m_interspec) );

  // Check required fields
  BOOST_CHECK( result.contains("name") );
  BOOST_CHECK( result.contains("density") );
  BOOST_CHECK( result.contains("effectiveAtomicNumber") );
  BOOST_CHECK( result.contains("massFractionChemicalFormula") );

  // Check density is reasonable for water (should be close to 1.0 g/cm³)
  BOOST_CHECK( result["density"].is_number() );
  const double density = result["density"].get<double>();
  BOOST_CHECK( density > 0.9 && density < 1.1 );

  // Test with another common material
  params["material"] = "air";
  BOOST_REQUIRE_NO_THROW( result = registry.executeTool("get_material_info", params, fixture.m_interspec) );
  BOOST_CHECK( result.contains("density") );

  // Test error handling with invalid material
  params["material"] = "nonexistent_material_12345";
  BOOST_CHECK_THROW( registry.executeTool("get_material_info", params, fixture.m_interspec), std::runtime_error );
}


BOOST_AUTO_TEST_CASE( test_executeGetSourcePhotons )
{
  InterSpecTestFixture fixture;

  const LlmTools::ToolRegistry &registry = fixture.llmToolRegistry();

  // Test with a nuclide
  json params;
  params["Source"] = "Cs137";

  json result;
  BOOST_REQUIRE_NO_THROW( result = registry.executeTool("source_photons", params, fixture.m_interspec) );

  // Should return an object with a "photons" compact table ('columns' header + positional 'rows'),
  // the source/age echoed back, and the prominent (characteristic) energies.
  BOOST_REQUIRE( result.is_object() );
  BOOST_CHECK( result.contains("source") && (result["source"].get<std::string>() == "Cs137") );
  BOOST_CHECK( result.contains("age") );
  BOOST_CHECK( result.contains("prominent_energies_keV") && result["prominent_energies_keV"].is_array() );
  BOOST_REQUIRE( result.contains("photons") && result["photons"].is_object() );
  BOOST_REQUIRE( result["photons"].contains("columns") && result["photons"].contains("rows") );

  const json &columns = result["photons"]["columns"];
  BOOST_REQUIRE( columns.is_array() && (columns.size() == 2) );
  BOOST_CHECK_EQUAL( columns[0].get<std::string>(), "energy_keV" );
  BOOST_CHECK_EQUAL( columns[1].get<std::string>(), "intensity_perBq" );

  const json &photons = result["photons"]["rows"];
  BOOST_CHECK( photons.is_array() );
  BOOST_CHECK( !photons.empty() );

  // Each entry should be [energy, intensity]
  bool found_662 = false;
  for( const auto &entry : photons )
  {
    BOOST_CHECK( entry.is_array() );
    BOOST_CHECK_EQUAL( entry.size(), 2 );
    BOOST_CHECK( entry[0].is_number() ); // energy
    BOOST_CHECK( entry[1].is_number() ); // intensity

    const double energy = entry[0].get<double>();
    const double intensity = entry[1].get<double>();

    // Check for 661.7 keV gamma from Cs137
    if( energy > 661.6 && energy < 661.7 )
    {
      found_662 = true;
      // Cs137 661.7 keV gamma should have intensity of approximately 0.853337
      BOOST_CHECK_MESSAGE( std::abs(intensity - 0.853337) < 0.001,
                          "Cs137 662 keV gamma intensity should be ~0.853337, got " << intensity );
    }
  }

  BOOST_CHECK_MESSAGE( found_662, "Cs137 should have 662 keV gamma" );

  // Test with an element (x-rays) - intensity column should be relative
  params["Source"] = "Pb";
  BOOST_REQUIRE_NO_THROW( result = registry.executeTool("source_photons", params, fixture.m_interspec) );
  BOOST_REQUIRE( result.is_object() && result.contains("photons") );
  BOOST_REQUIRE( result["photons"].is_object() && result["photons"].contains("rows") );
  BOOST_CHECK( !result["photons"]["rows"].empty() );
  BOOST_CHECK_EQUAL( result["photons"]["columns"][1].get<std::string>(), "intensity_rel" );
  BOOST_CHECK( !result.contains("age") );

  // Test with age parameter
  params["Source"] = "U238";
  params["Age"] = "0 seconds";
  BOOST_REQUIRE_NO_THROW( result = registry.executeTool("source_photons", params, fixture.m_interspec) );
  BOOST_REQUIRE( result.is_object() && result.contains("photons") );
  BOOST_CHECK( result["photons"].is_object() && result["photons"]["rows"].is_array() );

  // Test error handling - age with element should fail
  params["Source"] = "Pb";
  params["Age"] = "1 year";
  BOOST_CHECK_THROW( registry.executeTool("source_photons", params, fixture.m_interspec), std::runtime_error );

  // Test error handling - invalid source
  params = json::object();
  params["Source"] = "InvalidNuclide12345";
  BOOST_CHECK_THROW( registry.executeTool("source_photons", params, fixture.m_interspec), std::runtime_error );
}


BOOST_AUTO_TEST_CASE( test_executeGetSourcePhotons_fission )
{
  InterSpecTestFixture fixture;

  const LlmTools::ToolRegistry &registry = fixture.llmToolRegistry();

  // Returns the intensity of the line nearest `energy` (within 1 keV), or -1 if none.
  auto line_intensity = []( const json &result, const double energy ) -> double {
    double best = -1.0, best_de = 1.0;
    for( const json &row : result["photons"]["rows"] )
    {
      const double de = std::abs( row[0].get<double>() - energy );
      if( de < best_de )
      {
        best_de = de;
        best = row[1].get<double>();
      }
    }
    return best;
  };

  // Fresh thermal U-235 fission products; I-131 (364.5), Ba-140/La-140 (537.3/1596.2), and
  //  Te-132/I-132 (667.7/772.6) should all be present.
  json params;
  params["Source"] = "Fission U235 Thermal, 1d buildup";
  params["Age"] = "7 days";
  params["maxResults"] = 400;

  json result;
  BOOST_REQUIRE_NO_THROW( result = registry.executeTool("source_photons", params, fixture.m_interspec) );
  BOOST_REQUIRE( result.is_object() && result.contains("photons") );
  BOOST_CHECK_EQUAL( result["photons"]["columns"][1].get<std::string>(), "intensity_rel" );
  BOOST_CHECK( result.contains("buildup") && result.contains("coolOffTime") );
  BOOST_CHECK( result["source"].get<std::string>().find("U235") != std::string::npos );
  BOOST_REQUIRE( result.contains("prominent_energies_keV") && !result["prominent_energies_keV"].empty() );
  BOOST_CHECK_GT( result["photons"]["rows"].size(), 50 );

  double max_rel = 0.0;
  for( const json &row : result["photons"]["rows"] )
    max_rel = std::max( max_rel, row[1].get<double>() );
  BOOST_CHECK_CLOSE( max_rel, 1.0, 1.0E-3 );

  BOOST_CHECK_GT( line_intensity( result, 364.49 ), 0.01 );
  BOOST_CHECK_GT( line_intensity( result, 1596.2 ), 0.01 );
  BOOST_CHECK_GT( line_intensity( result, 667.71 ), 0.01 );

  // After 10 years of cool-off the short-lived products are gone, and Cs-137 (661.66) dominates.
  params["Age"] = "10 years";
  BOOST_REQUIRE_NO_THROW( result = registry.executeTool("source_photons", params, fixture.m_interspec) );
  BOOST_CHECK_LT( line_intensity( result, 364.49 ), 1.0E-6 );
  BOOST_CHECK_GT( line_intensity( result, 661.66 ), 0.5 );

  // No buildup given - defaults to 1 day, with a note saying so
  params = json::object();
  params["Source"] = "Fission Pu239 Fast";
  BOOST_REQUIRE_NO_THROW( result = registry.executeTool("source_photons", params, fixture.m_interspec) );
  BOOST_CHECK( result["note"].get<std::string>().find("1 day was assumed") != std::string::npos );

  // Spontaneous fission of Cf-252: per-Bq intensities, includes parent decay photons and FPs.
  params = json::object();
  params["Source"] = "Cf252 + Spontaneous Fission";
  params["Age"] = "1 year";
  params["maxResults"] = 600;
  params["includePhotonParent"] = true;
  BOOST_REQUIRE_NO_THROW( result = registry.executeTool("source_photons", params, fixture.m_interspec) );
  BOOST_CHECK_EQUAL( result["photons"]["columns"][1].get<std::string>(), "intensity_perBq" );
  BOOST_REQUIRE_EQUAL( result["photons"]["columns"].size(), 3 );
  bool found_fp_parent = false;
  for( const json &row : result["photons"]["rows"] )
    found_fp_parent |= (row[2].get<std::string>().find("Cf252") == std::string::npos);
  BOOST_CHECK_MESSAGE( found_fp_parent, "Expected fission-product parents (not just Cf252) in the lines" );

  // Alternate spontaneous syntax gives same lines
  params["Source"] = "Fission Cf252 Spontaneous";
  json result2;
  BOOST_REQUIRE_NO_THROW( result2 = registry.executeTool("source_photons", params, fixture.m_interspec) );
  BOOST_CHECK_EQUAL( result2["photons"]["rows"].size(), result["photons"]["rows"].size() );

  // Bad fission inputs
  params = json::object();
  params["Source"] = "Fission U235 Sideways, 1d buildup";
  BOOST_CHECK_THROW( registry.executeTool("source_photons", params, fixture.m_interspec), std::runtime_error );
  params["Source"] = "Fission Xx999 Thermal, 1d buildup";
  BOOST_CHECK_THROW( registry.executeTool("source_photons", params, fixture.m_interspec), std::runtime_error );

  // Cascade sums are only for nuclides
  params["Source"] = "Fission U235 Thermal, 1d buildup";
  params["includeCascadeSumEnergies"] = true;
  BOOST_CHECK_THROW( registry.executeTool("source_photons", params, fixture.m_interspec), std::runtime_error );
}


BOOST_AUTO_TEST_CASE( test_executeAvailableDetectors )
{
  InterSpecTestFixture fixture;

  const LlmTools::ToolRegistry &registry = fixture.llmToolRegistry();

  json params = json::object();

  json result;
  try
  {
    // Note: tool name has typo - "avaiable" instead of "available"
    result = registry.executeTool("available_detector_efficiency_functions", params, fixture.m_interspec);
  }
  catch( const std::exception &e )
  {
    BOOST_TEST_MESSAGE( "Exception calling available_detector_efficiency_functions: " << e.what() );
    throw;
  }

  // Should return an object with "detectors" (plus currentlyLoadedDetector/suggestedDetector), which has
  //  an array of names for each place detectors come from
  BOOST_CHECK( result.is_object() );
  BOOST_REQUIRE( result.contains("detectors") );
  BOOST_REQUIRE( result["detectors"].is_object() );
  BOOST_REQUIRE( result["detectors"].contains("DefaultAvailable") );
  const json &detectors = result["detectors"]["DefaultAvailable"];
  BOOST_REQUIRE( detectors.is_array() && !detectors.empty() );
  for( const json &name : detectors )
    BOOST_CHECK( name.is_string() );

  // Check for presence of specific commonly-used detectors
  const std::vector<std::string> expected_detectors = {
    "ORTEC Detective-DX_LANL_025cm (11%)",
    "ICx/FLIR IdentiFINDER-NGH (10%)",
    "Radiacode 102 DRF",
    "ORTEC Detective-EX100_LANL_025cm (40%)",
    "SAM-Eagle-NaI-3x3",
    "ICx/FLIR IdentiFINDER-LaBr (7%)"
  };

  for( const auto &expected_name : expected_detectors )
  {
    const bool found = (std::find( begin(detectors), end(detectors), json(expected_name) ) != end(detectors));
    BOOST_CHECK_MESSAGE( found, "Expected detector '" << expected_name << "' not found in available detectors" );
  }
}


BOOST_AUTO_TEST_CASE( test_executeLoadDetectorEfficiency )
{
  InterSpecTestFixture fixture;

  const LlmTools::ToolRegistry &registry = fixture.llmToolRegistry();

  // First get available detectors (note: tool name has typo - "avaiable" not "available")
  json available_result;
  BOOST_REQUIRE_NO_THROW( available_result = registry.executeTool("available_detector_efficiency_functions", json::object(), fixture.m_interspec) );

  if( available_result["detectors"].empty() )
  {
    BOOST_TEST_MESSAGE( "No detectors available to test loading" );
    return;
  }

  // Try to load the first available detector
  // Use a specific known-good DRF rather than detectors[0]: the first listed detector can be a
  //  "FLAT" relative-efficiency entry whose display name ("FLAT (1)") does not round-trip through
  //  load_detector_efficiency_function.  This ORTEC DRF is asserted present by
  //  test_executeAvailableDetectors and loads cleanly.
  const string detector_name = "ORTEC Detective-EX100_LANL_025cm (40%)";

  json load_params;
  load_params["identifier"] = detector_name;

  json result;
  BOOST_REQUIRE_NO_THROW( result = registry.executeTool("load_detector_efficiency_function", load_params, fixture.m_interspec) );

  // Check result structure
  BOOST_CHECK( result.contains("success") );
  BOOST_CHECK( result.contains("name") );
  BOOST_CHECK( result.contains("source") );
  BOOST_CHECK( result["success"].get<bool>() == true );
  BOOST_CHECK( result["name"].is_string() );

  // Test error handling with invalid identifier
  load_params["identifier"] = "nonexistent_detector_12345";
  BOOST_CHECK_THROW( registry.executeTool("load_detector_efficiency_function", load_params, fixture.m_interspec), std::runtime_error );

  // From a file saved by the Make Detector Response tool, with all eight coefficients; its energies are in keV
  const string make_drf_path = SpecUtils::temp_file_name( "InterSpec_make_drf", SpecUtils::temp_dir() ) + ".csv";
  {
    ofstream output( make_drf_path.c_str(), ios::out | ios::binary );
    output << "# Detector Response Function generated by InterSpec 20260930T120000\n# Name,From File\n"
              "# Efficiency equation, where x is energy in keV\n"
              "# Name,Relative Eff,eff.c name,c0,c1,c2,c3,c4,c5,c6,c7,p0,p1,p2,Calib Distance,Radius (cm),G factor,GeometryType\n"
              "From File Intrinsic,,,2,-3,0.7,-0.06,1E-4,1E-5,1E-6,-1E-7,,,,0.0,3.81,0.5,FarField\n"
              "# Name,Relative Eff,eff.c name,c0,c1,c2,c3,c4,c5,c6,c7,p0,p1,p2,Calib Distance,Radius (cm),G factor\n"
              "From File Absolute,,,-3,-3,0.7,-0.06,1E-4,1E-5,1E-6,-1E-7,,,,25,3.81,0.0023\n";
  }
  load_params["identifier"] = make_drf_path;
  BOOST_CHECK_NO_THROW( result = registry.executeTool("load_detector_efficiency_function", load_params, fixture.m_interspec) );
  BOOST_CHECK_EQUAL( result.value("name", ""), "From File" );
  BOOST_CHECK( !result.contains("warnings") );

  // The parts of the file that could not be used are told
  {
    ofstream output( make_drf_path.c_str(), ios::out | ios::binary | ios::app );
    output << "Detector setback = 2.5 parsec.\n";
  }
  BOOST_CHECK_NO_THROW( result = registry.executeTool("load_detector_efficiency_function", load_params, fixture.m_interspec) );
  SpecUtils::remove_file( make_drf_path );
  BOOST_CHECK_EQUAL( result.value("name", ""), "From File" );
  BOOST_CHECK_MESSAGE( result.contains("warnings") && SpecUtils::icontains( result["warnings"].dump(), "setback" ), result.dump() );

  // From a formula
  load_params = json{ {"formula", "0.5*(x<50||x>100) + 0.75*(x>=50&&x<=100)"}, {"detectorDiameter", "5 cm"} };
  BOOST_REQUIRE_NO_THROW( result = registry.executeTool("load_detector_efficiency_function", load_params, fixture.m_interspec) );
  BOOST_CHECK( result.value("success", false) );

  // What is wrong with a formula is plain text, not the HTML the GUI uses
  load_params["formula"] = "0.3*exp(-x/500)*(x < < 100)";
  try
  {
    registry.executeTool( "load_detector_efficiency_function", load_params, fixture.m_interspec );
    BOOST_ERROR( "An invalid formula was accepted" );
  }catch( const std::exception &e )
  {
    const string msg = e.what();
    BOOST_CHECK_MESSAGE( SpecUtils::contains( msg, "Expected a value before '<'" ), msg );
    BOOST_CHECK_MESSAGE( SpecUtils::contains( msg, "(x < < 100)" ), msg );
    BOOST_CHECK_MESSAGE( !SpecUtils::contains( msg, "span" ) && !SpecUtils::contains( msg, "&lt;" ), msg );
  }
}


BOOST_AUTO_TEST_CASE( test_executeGetDetectorInfo )
{
  InterSpecTestFixture fixture;

  const LlmTools::ToolRegistry &registry = fixture.llmToolRegistry();

  // First load a detector
  json available_result;
  BOOST_REQUIRE_NO_THROW( available_result = registry.executeTool("available_detector_efficiency_functions", json::object(), fixture.m_interspec) );

  if( available_result["detectors"].empty() )
  {
    BOOST_TEST_MESSAGE( "No detectors available to test getting info" );
    return;
  }

  // Use a specific known-good DRF rather than detectors[0]: the first listed detector can be a
  //  "FLAT" relative-efficiency entry whose display name ("FLAT (1)") does not round-trip through
  //  load_detector_efficiency_function.  This ORTEC DRF is asserted present by
  //  test_executeAvailableDetectors and loads cleanly.
  const string detector_name = "ORTEC Detective-EX100_LANL_025cm (40%)";

  json load_params;
  load_params["identifier"] = detector_name;
  BOOST_REQUIRE_NO_THROW( registry.executeTool("load_detector_efficiency_function", load_params, fixture.m_interspec) );

  // Try to get info about the currently loaded detector
  // Note: In test environment without a foreground spectrum, the detector may not actually be loaded
  //       even though load_detector_efficiency_function returned success
  json info_params = json::object();

  json result;
  try
  {
    result = registry.executeTool("detector_efficiency_function_info", info_params, fixture.m_interspec);

    // If we got here, check the required fields
    BOOST_CHECK( result.contains("name") );
    BOOST_CHECK( result.contains("description") );
    BOOST_CHECK( result.contains("isValid") );
    BOOST_CHECK( result.contains("hasResolutionInfo") );
    BOOST_CHECK( result.contains("geometryType") );
    BOOST_CHECK( result.contains("geometryTypeDescription") );
    BOOST_CHECK( result.contains("isFixedGeometry") );
    BOOST_CHECK( result.contains("lowerEnergy") );
    BOOST_CHECK( result.contains("upperEnergy") );

    BOOST_CHECK( result["isValid"].is_boolean() );
    BOOST_CHECK( result["isValid"].get<bool>() == true );
  }
  catch( const std::exception &e )
  {
    // Expected in test environment - detector load requires a foreground spectrum
    const string msg = e.what();
    BOOST_TEST_MESSAGE( "Cannot test detector info without foreground: " << msg );
    BOOST_CHECK( msg.find("No detector efficiency function currently loaded") != string::npos );
    return;  // Skip remaining tests
  }

  // Test getting info by name
  info_params["name"] = detector_name;
  BOOST_REQUIRE_NO_THROW( result = registry.executeTool("detector_efficiency_function_info", info_params, fixture.m_interspec) );
  BOOST_CHECK( result.contains("name") );

  // Test error handling with invalid detector name
  info_params["name"] = "nonexistent_detector_12345";
  BOOST_CHECK_THROW( registry.executeTool("detector_efficiency_function_info", info_params, fixture.m_interspec), std::runtime_error );
}


BOOST_AUTO_TEST_CASE( test_executePhotopeakDetectionCalc )
{
  InterSpecTestFixture fixture;

  const LlmTools::ToolRegistry &registry = fixture.llmToolRegistry();

  // First load a detector
  json available_result;
  BOOST_REQUIRE_NO_THROW( available_result = registry.executeTool("available_detector_efficiency_functions", json::object(), fixture.m_interspec) );

  if( available_result["detectors"].empty() )
  {
    BOOST_TEST_MESSAGE( "No detectors available to test photopeak detection calculation" );
    return;
  }

  // Load the Detective-EX100 LANL detector
  const string detector_name = "ORTEC Detective-EX100_LANL_025cm (40%)";

  json load_params;
  load_params["identifier"] = detector_name;
  json load_result;
  BOOST_REQUIRE_NO_THROW( load_result = registry.executeTool("load_detector_efficiency_function", load_params, fixture.m_interspec) );
  BOOST_CHECK( load_result["success"].get<bool>() == true );

  // Verify detector loaded
  json detector_info;
  BOOST_REQUIRE_NO_THROW( detector_info = registry.executeTool("detector_efficiency_function_info", json::object(), fixture.m_interspec) );
  BOOST_CHECK( detector_info["isValid"].get<bool>() == true );
  const bool is_fixed_geom = detector_info["isFixedGeometry"].get<bool>();

  // Verify the correct detector is loaded
  BOOST_CHECK_EQUAL( detector_info["name"].get<string>(), "ORTEC Detective-EX100_LANL_025cm (40%)" );

  // Test with Detective-EX100 at 25 cm, Fe shielding 1.0 cm, specific energies
  // Expected values from calibration (the solid angle is at 25 cm from the face PLUS the detector's
  //  setback - as DetectorPeakResponse::efficiency uses; 0.004172 without the setback):
  // 185.0 keV: intrinsic=0.4749, solid_angle=0.004012, shielding_transmission=0.3204
  // 661.7 keV: intrinsic=0.2038, solid_angle=0.004012, shielding_transmission=0.5657
  // 1460.8 keV: intrinsic=0.1072, solid_angle=0.004012, shielding_transmission=0.6791
  json params;
  params["Energies"] = json::array({185.0, 661.7, 1460.8});
  params["Distance"] = "25 cm";

  // Add Fe shielding 1.0 cm thick
  json shielding;
  shielding["Material"] = "iron";
  shielding["Thickness"] = "1.0 cm";
  params["Shielding"] = shielding;

  json result;
  BOOST_REQUIRE_NO_THROW( result = registry.executeTool("photopeak_detection_efficiency", params, fixture.m_interspec) );

  // Result should be an object with "energies" and "results" arrays
  BOOST_REQUIRE( result.is_object() );
  BOOST_REQUIRE( result.contains("energies") );
  BOOST_REQUIRE( result.contains("results") );
  BOOST_REQUIRE( result["energies"].is_array() );
  BOOST_REQUIRE( result["results"].is_array() );
  BOOST_REQUIRE_EQUAL( result["results"].size(), 3 );

  // Verify specific efficiency values for each energy
  const json &results = result["results"];

  // 185.0 keV - verify shielding transmission
  BOOST_CHECK( results[0].contains("energy") );
  BOOST_CHECK_CLOSE( results[0]["energy"].get<double>(), 185.0, 0.1 );

  // Check solid angle fraction (distanceGeometryFactor)
  if( results[0].contains("distanceGeometryFactor") )
  {
    BOOST_CHECK_CLOSE( results[0]["distanceGeometryFactor"].get<double>(), 0.004012, 1.0 );
  }

  // Check shielding transmission
  if( results[0].contains("shieldingAttenuations") && results[0]["shieldingAttenuations"].is_array() && results[0]["shieldingAttenuations"].size() > 0 )
  {
    BOOST_CHECK_CLOSE( results[0]["shieldingAttenuations"][0].get<double>(), 0.3204, 1.0 );
  }

  // Check intrinsic efficiency (allowing wider tolerance for investigation)
  if( results[0].contains("detectorIntrinsicEfficiency") )
  {
    BOOST_CHECK_CLOSE( results[0]["detectorIntrinsicEfficiency"].get<double>(), 0.4749, 5.0 );
  }

  BOOST_REQUIRE( results[0].contains("finalEfficiency") );

  // 661.7 keV - verify shielding transmission
  BOOST_CHECK_CLOSE( results[1]["energy"].get<double>(), 661.7, 0.1 );

  // Check solid angle fraction
  if( results[1].contains("distanceGeometryFactor") )
  {
    BOOST_CHECK_CLOSE( results[1]["distanceGeometryFactor"].get<double>(), 0.004012, 1.0 );
  }

  // Check shielding transmission
  if( results[1].contains("shieldingAttenuations") && results[1]["shieldingAttenuations"].is_array() && results[1]["shieldingAttenuations"].size() > 0 )
  {
    BOOST_CHECK_CLOSE( results[1]["shieldingAttenuations"][0].get<double>(), 0.5657, 1.0 );
  }

  // Check intrinsic efficiency (allowing wider tolerance for investigation)
  if( results[1].contains("detectorIntrinsicEfficiency") )
  {
    BOOST_CHECK_CLOSE( results[1]["detectorIntrinsicEfficiency"].get<double>(), 0.2038, 5.0 );
  }

  BOOST_REQUIRE( results[1].contains("finalEfficiency") );

  // 1460.8 keV - verify shielding transmission
  BOOST_CHECK_CLOSE( results[2]["energy"].get<double>(), 1460.8, 0.1 );

  // Check solid angle fraction
  if( results[2].contains("distanceGeometryFactor") )
  {
    BOOST_CHECK_CLOSE( results[2]["distanceGeometryFactor"].get<double>(), 0.004012, 1.0 );
  }

  // Check shielding transmission
  if( results[2].contains("shieldingAttenuations") && results[2]["shieldingAttenuations"].is_array() && results[2]["shieldingAttenuations"].size() > 0 )
  {
    BOOST_CHECK_CLOSE( results[2]["shieldingAttenuations"][0].get<double>(), 0.6791, 1.0 );
  }

  // Check intrinsic efficiency (allowing wider tolerance for investigation)
  if( results[2].contains("detectorIntrinsicEfficiency") )
  {
    BOOST_CHECK_CLOSE( results[2]["detectorIntrinsicEfficiency"].get<double>(), 0.1072, 5.0 );
  }

  BOOST_REQUIRE( results[2].contains("finalEfficiency") );

  // The detector factor is the DRF's own absolute efficiency at the distance - the same number
  //  every other tool uses - and its relative uncertainty is reported beside it.
  {
    const shared_ptr<SpecMeas> meas = fixture.m_interspec->measurment( SpecUtils::SpectrumType::Foreground );
    const shared_ptr<DetectorPeakResponse> drf = meas ? meas->detector() : nullptr;
    BOOST_REQUIRE( drf && drf->isValid() );
    const float energies[3] = { 185.0f, 661.7f, 1460.8f };
    for( size_t i = 0; i < 3; ++i )
    {
      BOOST_REQUIRE( results[i].contains("detectorAbsoluteEfficiency") );
      BOOST_CHECK_CLOSE( results[i]["detectorAbsoluteEfficiency"].get<double>(),
                         drf->efficiency( energies[i], 25.0*PhysicalUnits::cm ), 1.0e-3 );
      BOOST_CHECK( results[i].contains("detectorEffFracUncert") );
    }
  }

  // Test error handling - no energies
  params = json::object();
  BOOST_CHECK_THROW( registry.executeTool("photopeak_detection_efficiency", params, fixture.m_interspec), std::runtime_error );

  // Test error handling - invalid energy
  params["Energies"] = json::array({-100.0});
  BOOST_CHECK_THROW( registry.executeTool("photopeak_detection_efficiency", params, fixture.m_interspec), std::runtime_error );
}


BOOST_AUTO_TEST_CASE( test_executeGetLoadedSpectra )
{
  InterSpecTestFixture fixture;
  const LlmTools::ToolRegistry &registry = fixture.llmToolRegistry();

  json result;
  BOOST_REQUIRE_NO_THROW( result = registry.executeTool("get_loaded_spectra", {}, fixture.m_interspec) );
  // Result is an object with a "loaded_spectra" array
  BOOST_REQUIRE( result.is_object() );
  BOOST_REQUIRE( result.contains("loaded_spectra") );
  const json &spectra = result["loaded_spectra"];
  BOOST_REQUIRE( spectra.is_array() );
  BOOST_REQUIRE_EQUAL( spectra.size(), 2 );
  BOOST_CHECK( spectra[0].is_string() );
  BOOST_CHECK( spectra[1].is_string() );
  BOOST_CHECK_EQUAL( spectra[0].get<string>(), "Foreground" );
  BOOST_CHECK_EQUAL( spectra[1].get<string>(), "Background" );
}


BOOST_AUTO_TEST_CASE( test_executeGetSpectrumInfo )
{
  InterSpecTestFixture fixture;

  const LlmTools::ToolRegistry &registry = fixture.llmToolRegistry();

  json params = json::object();
  params["specType"] = "Foreground";

  json result;
  BOOST_REQUIRE_NO_THROW( result = registry.executeTool("get_spectrum_info", params, fixture.m_interspec) );

  // Check required fields (using actual field names from implementation)
  BOOST_CHECK( result.is_object() );
  BOOST_CHECK( result.contains("fileName") );
  BOOST_CHECK( result.contains("liveTime") );
  BOOST_CHECK( result.contains("realTime") );
  BOOST_CHECK( result.contains("numChannels") );
  BOOST_CHECK( result.contains("displayedSamples") );

  // Verify Br82 spectrum properties
  const string filename = result["fileName"].get<string>();
  BOOST_CHECK( SpecUtils::icontains(filename, "Br82") );

  BOOST_CHECK( result["liveTime"].is_number() );
  BOOST_CHECK( result["liveTime"].get<double>() > 0.0 );

  BOOST_CHECK( result["numChannels"].is_number() );
  BOOST_CHECK( result["numChannels"].get<int>() > 0 );

  // displayedSamples is an array, or for more than 20 samples a brief range string like "1-196"
  const json &displayed_samples = result["displayedSamples"];
  BOOST_CHECK( displayed_samples.is_array()
               || (displayed_samples.is_string() && !displayed_samples.get<string>().empty()) );

  // Test error handling - invalid spectrum type
  params["specType"] = "InvalidType";
  BOOST_CHECK_THROW( registry.executeTool("get_spectrum_info", params, fixture.m_interspec), std::runtime_error );

  // Test error handling - no Secondary loaded
  params["specType"] = "Secondary";
  BOOST_CHECK_THROW( registry.executeTool("get_spectrum_info", params, fixture.m_interspec), std::runtime_error );
}


BOOST_AUTO_TEST_CASE( test_executeGetCountsInEnergyRange )
{
  InterSpecTestFixture fixture;

  const LlmTools::ToolRegistry &registry = fixture.llmToolRegistry();

  // Test 1: Default (no maxChannels) - should return gross counts only, no per-channel data
  {
    json params;
    params["lowerEnergy"] = 600.0;
    params["upperEnergy"] = 800.0;

    json result;
    BOOST_REQUIRE_NO_THROW( result = registry.executeTool( "get_counts_in_energy_range", params, fixture.m_interspec ) );

    BOOST_CHECK( result.is_object() );
    BOOST_CHECK( result.contains( "foregroundCounts" ) );
    BOOST_CHECK( result.contains( "foregroundCps" ) );
    BOOST_CHECK( result["foregroundCounts"].is_number() );
    BOOST_CHECK( result["foregroundCps"].is_number() );

    const double cps = result["foregroundCps"].get<double>();
    BOOST_CHECK( cps > 0.0 ); // Br82 has major peak at 776.52 keV

    // No per-channel data in single-bin mode
    BOOST_CHECK( !result.contains( "channelEnergies" ) );
    BOOST_CHECK( !result.contains( "foregroundChannelCounts" ) );

    // Background info should still be present
    BOOST_REQUIRE( result.contains( "backgroundInfo" ) );
    BOOST_CHECK( result["backgroundInfo"].contains( "counts" ) );
    BOOST_CHECK( result["backgroundInfo"].contains( "cps" ) );
    BOOST_CHECK( result["backgroundInfo"].contains( "numSigmaCpsRelForeground" ) );
    // No per-channel data for background in single-bin mode
    BOOST_CHECK( !result["backgroundInfo"].contains( "channelCounts" ) );
  }

  // Test 2: maxChannels=1 (explicit single bin) - same as default
  {
    json params;
    params["lowerEnergy"] = 600.0;
    params["upperEnergy"] = 800.0;
    params["maxChannels"] = 1;

    json result;
    BOOST_REQUIRE_NO_THROW( result = registry.executeTool( "get_counts_in_energy_range", params, fixture.m_interspec ) );

    BOOST_CHECK( !result.contains( "channelEnergies" ) );
    BOOST_CHECK( !result.contains( "foregroundChannelCounts" ) );
    BOOST_CHECK( result["foregroundCounts"].get<double>() > 0.0 );
  }

  // Test 3: Large maxChannels (no combining needed)
  {
    json params;
    params["lowerEnergy"] = 600.0;
    params["upperEnergy"] = 800.0;
    params["maxChannels"] = 10000;

    json result;
    BOOST_REQUIRE_NO_THROW( result = registry.executeTool( "get_counts_in_energy_range", params, fixture.m_interspec ) );

    BOOST_REQUIRE( result.contains( "channelEnergies" ) );
    BOOST_REQUIRE( result.contains( "foregroundChannelCounts" ) );
    BOOST_CHECK( result["channelEnergies"].is_array() );
    BOOST_CHECK( result["foregroundChannelCounts"].is_array() );

    const size_t num_bins = result["channelEnergies"].size();
    BOOST_CHECK( num_bins > 1 );
    BOOST_CHECK_EQUAL( result["foregroundChannelCounts"].size(), num_bins );

    // No channelCombineFactor when factor is 1
    BOOST_CHECK( !result.contains( "channelCombineFactor" ) );

    // Sum of per-channel counts should match foregroundCounts
    double channel_sum = 0.0;
    for( const auto &v : result["foregroundChannelCounts"] )
      channel_sum += v.get<double>();
    const double total = result["foregroundCounts"].get<double>();
    BOOST_CHECK_CLOSE( channel_sum, total, 0.1 ); // within 0.1%

    // Energies should be monotonically increasing
    for( size_t i = 1; i < num_bins; ++i )
    {
      BOOST_CHECK( result["channelEnergies"][i].get<double>()
                   > result["channelEnergies"][i - 1].get<double>() );
    }

    // Snapped energy range should include the requested range
    const double lower = result["lowerEnergy"].get<double>();
    const double upper = result["upperEnergy"].get<double>();
    BOOST_CHECK( lower <= 600.0 );
    BOOST_CHECK( upper >= 800.0 );

    // Background should have per-channel data
    BOOST_REQUIRE( result.contains( "backgroundInfo" ) );
    BOOST_REQUIRE( result["backgroundInfo"].contains( "channelCounts" ) );
    BOOST_CHECK_EQUAL( result["backgroundInfo"]["channelCounts"].size(), num_bins );
    BOOST_CHECK( result["backgroundInfo"].contains( "liveTimeScaleFactor" ) );
    BOOST_CHECK( result["backgroundInfo"]["liveTimeScaleFactor"].get<double>() > 0.0 );
  }

  // Test 4: Small maxChannels (combining needed)
  {
    json params;
    params["lowerEnergy"] = 0.0;
    params["upperEnergy"] = 3000.0;
    params["maxChannels"] = 10;

    json result;
    BOOST_REQUIRE_NO_THROW( result = registry.executeTool( "get_counts_in_energy_range", params, fixture.m_interspec ) );

    BOOST_REQUIRE( result.contains( "channelEnergies" ) );
    BOOST_REQUIRE( result.contains( "foregroundChannelCounts" ) );

    const size_t num_bins = result["channelEnergies"].size();
    BOOST_CHECK( num_bins <= 10 );
    BOOST_CHECK( num_bins >= 1 );
    BOOST_CHECK_EQUAL( result["foregroundChannelCounts"].size(), num_bins );

    // channelCombineFactor should be present and be a power of 2
    BOOST_REQUIRE( result.contains( "channelCombineFactor" ) );
    const size_t factor = result["channelCombineFactor"].get<size_t>();
    BOOST_CHECK( factor > 1 );
    // Check power of 2
    BOOST_CHECK_EQUAL( factor & (factor - 1), 0u );

    // Sum should match total
    double channel_sum = 0.0;
    for( const auto &v : result["foregroundChannelCounts"] )
      channel_sum += v.get<double>();
    const double total = result["foregroundCounts"].get<double>();
    BOOST_CHECK_CLOSE( channel_sum, total, 0.1 );
  }

  // Test 5: Error handling - invalid energy range
  {
    json params;
    params["lowerEnergy"] = 800.0;
    params["upperEnergy"] = 600.0;
    BOOST_CHECK_THROW( registry.executeTool( "get_counts_in_energy_range", params, fixture.m_interspec ), std::runtime_error );
  }
}


BOOST_AUTO_TEST_CASE( test_executePeakDetection )
{
  InterSpecTestFixture fixture;

  const LlmTools::ToolRegistry &registry = fixture.llmToolRegistry();

  // We have to manually run hint seard
  InterSpec * const viewer = fixture.m_interspec;
  
  const std::set<int> &foreground_samples = viewer->displayedSamples(SpecUtils::SpectrumType::Foreground);
  const shared_ptr<SpecMeas> foreground_meas = viewer->measurment(SpecUtils::SpectrumType::Foreground);
  const shared_ptr<const SpecUtils::Measurement> foreground_spectrum = viewer->displayedHistogram(SpecUtils::SpectrumType::Foreground);
  
  viewer->searchForHintPeaks( foreground_meas, foreground_samples, foreground_spectrum,
                              foreground_meas ? foreground_meas->peakFitDetPrefs() : nullptr );
  
  
  json params = json::object();
  params["specType"] = "Foreground";

  json result;
  BOOST_REQUIRE_NO_THROW( result = registry.executeTool("get_peaks", params, fixture.m_interspec) );
  BOOST_CHECK( result.is_object() && result.contains("rois") && result["rois"].is_array() );
  

  // Expected major Br82 peaks: 554.35, 619.11, 698.37, 776.52, 827.83, 1044.0, 1317.5, 1474.9
  // Also expect 2614 keV (Tl208 from Th232 contamination)
  const std::vector<double> expected_peaks = {554.35, 619.11, 698.37, 776.52, 827.83, 1044.0, 1317.5, 1474.9, 2614.5};

  std::vector<bool> found_peaks(expected_peaks.size(), false);

  for( const auto &roi : result["rois"] )
  {
    BOOST_REQUIRE( roi.contains("peaks") );
    BOOST_CHECK( roi.contains("continuumType") );
    BOOST_CHECK( roi.contains("lowerEnergy") );
    BOOST_CHECK( roi.contains("upperEnergy") );
    
    for( const auto &peak : roi["peaks"] )
    {
      BOOST_CHECK( peak.is_object() );
      BOOST_CHECK( peak.contains("fwhm") );
      BOOST_CHECK( peak.contains("energy") );
      BOOST_CHECK( peak.contains("amplitude") );
      BOOST_CHECK( peak.contains("cps") ); //Requires a valid live time for this to be present
      BOOST_CHECK( peak.contains("numSigma") ); //Requires amplitudeUncert
      BOOST_CHECK( peak.contains("amplitudeUncert") );//Requires amplitudeUncert
      BOOST_CHECK( peak.contains("cpsUncert") );//Requires alid live time and amplitudeUncert
      
      const double mean = peak["energy"].get<double>();
      const double amplitude = peak["amplitude"].get<double>();
      
      // Check if this matches any expected peak (within 2 keV)
      for( size_t i = 0; i < expected_peaks.size(); ++i )
      {
        if( std::abs(mean - expected_peaks[i]) < 0.5 )
        {
          found_peaks[i] = true;
          break;
        }
      }
    }//for( const auto &peak : roi["peaks"] )
  }//for( const auto &roi : result["rois"] )

  // Should find at least the top 8 Br82 lines
  int num_found = 0;
  for( size_t i = 0; i < 8; ++i )
  {
    if( found_peaks[i] )
      ++num_found;
  }
  BOOST_CHECK_MESSAGE( num_found >= 6, "Should find at least 6 of the top 8 Br82 peaks, found " << num_found );

  // Should also find the 2614 keV line
  BOOST_CHECK_MESSAGE( found_peaks[8], "Should find 2614 keV peak" );

  // Test error handling - invalid spectrum type
  params["specType"] = "InvalidType";
  BOOST_CHECK_THROW( registry.executeTool("get_peaks", params, fixture.m_interspec), std::runtime_error );
}


// Region ("data defined") peaks, in the foreground and the background, do not have a width; the other peaks are the same with them
BOOST_AUTO_TEST_CASE( test_getPeaks_with_region_peaks )
{
  map<int,json> unidentified[2];  //by energy; without, and with, region peaks
  for( const bool with_regions : { false, true } )
  {
    InterSpecTestFixture fixture;
    InterSpec * const viewer = fixture.m_interspec;

    // Ra226, as its lines are also in the background
    const string filename = SpecUtils::append_path( InterSpec::staticDataDirectory(),
                                          "reference_spectra/Common_Field_Nuclides/Detective X/Ra226_Unshielded.txt" );
    const shared_ptr<SpecMeas> foreground = make_shared<SpecMeas>();
    BOOST_REQUIRE( foreground->load_file( filename, SpecUtils::ParserType::Auto, filename ) );
    viewer->setSpectrum( foreground, { foreground->measurement_at_index(size_t(0))->sample_number() }, SpecUtils::SpectrumType::Foreground, {} );

    const auto add_region = [viewer]( const SpecUtils::SpectrumType type, const double lower, const double upper ){
      const shared_ptr<PeakDef> region = make_shared<PeakDef>( 0.5*(lower + upper), 1.0, 1.0 );
      region->m_type = PeakDef::DataDefined;
      region->continuum()->setType( PeakContinuum::Linear );
      region->continuum()->setRange( lower, upper );
      region->continuum()->calc_linear_continuum_eqn( viewer->displayedHistogram(type), region->mean(), lower, upper, 4, 4 );
      region->setAreaFromData( viewer->displayedHistogram(type) );
      viewer->measurment(type)->setPeaks( { region }, viewer->displayedSamples(type) );
    };//add_region

    if( with_regions )
    {
      add_region( SpecUtils::SpectrumType::Foreground, 1110.0, 1130.0 );  //the line at 1120.3 keV
      add_region( SpecUtils::SpectrumType::Background, 600.0, 618.0 );    //the line at 609.3 keV
    }

    json result;
    BOOST_REQUIRE_NO_THROW( result = fixture.llmToolRegistry().executeTool( "get_peaks", {{"filter", "elevated_above_background"}}, viewer ) );
    size_t num_regions = 0;
    set<int> energies;
    for( const json &roi : result.at("rois") )
    {
      for( const json &peak : roi.at("peaks") )
      {
        if( peak.contains("energy") )
          energies.insert( static_cast<int>( std::round( peak["energy"].get<double>() ) ) );
        else
          num_regions += (peak.at("type") == "DataDefined");
      }
    }//for( const json &roi : result.at("rois") )
    BOOST_CHECK_EQUAL( num_regions, (with_regions ? size_t(1) : size_t(0)) );
    BOOST_CHECK_EQUAL( energies.count(1120), (with_regions ? size_t(0) : size_t(1)) );
    BOOST_CHECK( energies.count(609) && energies.count(352) && !energies.count(1461) );

    BOOST_REQUIRE_NO_THROW( result = fixture.llmToolRegistry().executeTool( "get_peaks", {{"filter", "unidentified"}, {"maxResults", 200}}, viewer ) );
    double last_area = std::numeric_limits<double>::max();
    for( const json &peak : result.at("peaks") )
    {
      BOOST_CHECK_LE( peak.at("amplitude").get<double>(), last_area );
      last_area = peak["amplitude"].get<double>();
      unidentified[with_regions][static_cast<int>( std::round( peak.at("energy").get<double>() ) )] = peak;
    }

    // The region peak is not in the short form, and does not take the place of another peak
    BOOST_REQUIRE_NO_THROW( result = fixture.llmToolRegistry().executeTool( "get_peaks", {{"filter", "unidentified"}, {"maxResults", 5}}, viewer ) );
    BOOST_CHECK_EQUAL( result.at("peaks").size(), size_t(5) );
  }//for( const bool with_regions : { false, true } )

  // How much each peak is above the background is given with the right peak
  BOOST_CHECK_EQUAL( unidentified[0].count(1120), size_t(1) );
  unidentified[0].erase( 1120 );
  BOOST_CHECK_EQUAL( unidentified[0].size(), unidentified[1].size() );
  size_t num_elevated = 0;
  for( const pair<const int,json> &energy_peak : unidentified[1] )
  {
    BOOST_REQUIRE_MESSAGE( unidentified[0].count(energy_peak.first), "There is no peak at " << energy_peak.first << " keV without region peaks" );
    const json &without = unidentified[0][energy_peak.first];
    const string key = "elevatedOverBackgroundPeakPercent";
    BOOST_CHECK_EQUAL( energy_peak.second.contains(key), without.contains(key) );
    if( energy_peak.second.contains(key) && without.contains(key) )
    {
      num_elevated += 1;
      BOOST_CHECK_CLOSE( energy_peak.second[key].get<double>(), without[key].get<double>(), 10.0 );  //the search fits the peaks a little differently if there are peaks already
    }
  }//for( const pair<const int,json> &energy_peak : unidentified[1] )
  BOOST_CHECK_GT( num_elevated, size_t(3) );
}//test_getPeaks_with_region_peaks


BOOST_AUTO_TEST_CASE( test_executePeakDetection_energy_range_filtering )
{
  InterSpecTestFixture fixture;

  const LlmTools::ToolRegistry &registry = fixture.llmToolRegistry();

  // Ensure peaks are initialized before filtering
  InterSpec * const viewer = fixture.m_interspec;
  const std::set<int> &foreground_samples = viewer->displayedSamples(SpecUtils::SpectrumType::Foreground);
  const shared_ptr<SpecMeas> foreground_meas = viewer->measurment(SpecUtils::SpectrumType::Foreground);
  const shared_ptr<const SpecUtils::Measurement> foreground_spectrum = viewer->displayedHistogram(SpecUtils::SpectrumType::Foreground);
  viewer->searchForHintPeaks( foreground_meas, foreground_samples, foreground_spectrum,
                              foreground_meas ? foreground_meas->peakFitDetPrefs() : nullptr );

  json params = json::object();
  params["specType"] = "Foreground";
  params["lowerEnergy"] = 750.0;
  params["upperEnergy"] = 850.0;

  json result;
  BOOST_REQUIRE_NO_THROW( result = registry.executeTool("get_peaks", params, fixture.m_interspec) );
  BOOST_REQUIRE( result.contains("rois") );
  BOOST_REQUIRE( result["rois"].is_array() );

  std::vector<double> peak_energies;

  for( const auto &roi : result["rois"] )
  {
    BOOST_REQUIRE( roi.contains("peaks") );

    for( const auto &peak : roi["peaks"] )
    {
      BOOST_REQUIRE( peak.contains("energy") );
      const double energy = peak["energy"].get<double>();
      peak_energies.push_back( energy );

      BOOST_CHECK_GE( energy, 750.0 );
      BOOST_CHECK_LE( energy, 850.0 );
    }
  }

  BOOST_CHECK_MESSAGE( !peak_energies.empty(), "Should return peaks within specified energy range" );

  const auto in_range_peak = std::find_if( peak_energies.begin(), peak_energies.end(),
    []( double e ){ return (std::abs( e - 776.52 ) < 1.0) || (std::abs( e - 827.83 ) < 1.0); } );
  BOOST_CHECK_MESSAGE( in_range_peak != peak_energies.end(), "Expected a Br82 peak near 776 or 828 keV in filtered results" );

  const auto below_range = std::find_if( peak_energies.begin(), peak_energies.end(),
    []( double e ){ return e < 750.0 || e > 850.0; } );
  BOOST_CHECK( below_range == peak_energies.end() );

  // Invalid bounds should throw
  params["lowerEnergy"] = 900.0;
  params["upperEnergy"] = 800.0;
  BOOST_CHECK_THROW( registry.executeTool("get_peaks", params, fixture.m_interspec), std::runtime_error );
}


BOOST_AUTO_TEST_CASE( test_executeGetUserPeaks )
{
  InterSpecTestFixture fixture;

  const LlmTools::ToolRegistry &registry = fixture.llmToolRegistry();

  // Get user peaks when there are none initially
  json params = json::object();
  params["specType"] = "Foreground";
  params["filter"] = "analysis";

  json result;
  BOOST_REQUIRE_NO_THROW( result = registry.executeTool("get_peaks", params, fixture.m_interspec) );

  // Should return an object with rois array (same structure as get_peaks)
  BOOST_CHECK( result.is_object() );
  BOOST_CHECK( result.contains("rois") );
  BOOST_CHECK( result["rois"].is_array() );

  // Initially should have no user peaks (until user manually adds or accepts detected peaks)
  BOOST_CHECK_MESSAGE( result["rois"].empty(), "Should have no user peaks initially" );

  //std::cout << "\n=== User Peaks Test ===\n";
  //std::cout << "Initial user peaks: " << result["rois"].size() << "\n";

  // Fit peaks at specific energies to add them as user peaks
  // Fit peak at 776.52 keV
  json fit_params_776;
  fit_params_776["energy"] = 776.52;
  fit_params_776["specType"] = "Foreground";
  BOOST_REQUIRE_NO_THROW( registry.executeTool("add_analysis_peak", fit_params_776, fixture.m_interspec) );

  // Fit peak at 554.35 keV
  json fit_params_554;
  fit_params_554["energy"] = 554.35;
  fit_params_554["specType"] = "Foreground";
  BOOST_REQUIRE_NO_THROW( registry.executeTool("add_analysis_peak", fit_params_554, fixture.m_interspec) );

  //std::cout << "Fitted peaks at 776.52 keV and 554.35 keV\n";

  // Now get user peaks - should have the fitted peaks
  BOOST_REQUIRE_NO_THROW( result = registry.executeTool("get_peaks", params, fixture.m_interspec) );

  BOOST_CHECK( result.is_object() );
  BOOST_CHECK( result.contains("rois") );
  BOOST_CHECK( result["rois"].is_array() );
  BOOST_CHECK( !result["rois"].empty() );

  //std::cout << "User peaks after fitting: " << result["rois"].size() << " ROIs\n";

  // Verify we can find the fitted peaks
  bool found_776 = false;
  bool found_554 = false;

  for( const auto &roi : result["rois"] )
  {
    BOOST_REQUIRE( roi.contains("peaks") );
    BOOST_CHECK( roi.contains("continuumType") );
    BOOST_CHECK( roi.contains("lowerEnergy") );
    BOOST_CHECK( roi.contains("upperEnergy") );

    for( const auto &peak : roi["peaks"] )
    {
      BOOST_CHECK( peak.is_object() );
      BOOST_CHECK( peak.contains("energy") );
      BOOST_CHECK( peak.contains("amplitude") );
      BOOST_CHECK( peak.contains("fwhm") );

      const double mean = peak["energy"].get<double>();
      const double amplitude = peak["amplitude"].get<double>();

      //std::cout << "  Peak: energy=" << mean << " keV, amplitude=" << amplitude << "\n";

      // Check for 776.52 keV peak
      if( std::abs(mean - 776.52) < 1.0 )
      {
        found_776 = true;
        BOOST_CHECK( amplitude > 0.0 );
      }

      // Check for 554.35 keV peak
      if( std::abs(mean - 554.35) < 1.0 )
      {
        found_554 = true;
        BOOST_CHECK( amplitude > 0.0 );
      }
    }
  }

  //std::cout << "=== End of User Peaks Test ===\n" << std::endl;

  BOOST_CHECK_MESSAGE( found_776, "Should find 776.52 keV Br82 peak in user peaks" );
  BOOST_CHECK_MESSAGE( found_554, "Should find 554.35 keV Br82 peak in user peaks" );

  // Test energy range filtering - get peaks only between 500-600 keV
  params = json::object();
  params["specType"] = "Foreground";
  params["filter"] = "analysis";
  params["lowerEnergy"] = 500.0;
  params["upperEnergy"] = 600.0;
  BOOST_REQUIRE_NO_THROW( result = registry.executeTool("get_peaks", params, fixture.m_interspec) );

  BOOST_CHECK( result.is_object() );
  BOOST_CHECK( result.contains("rois") );
  BOOST_CHECK( result["rois"].is_array() );

  // Should find 554 keV peak but not 776 keV peak
  found_554 = false;
  found_776 = false;
  for( const auto &roi : result["rois"] )
  {
    for( const auto &peak : roi["peaks"] )
    {
      const double mean = peak["energy"].get<double>();
      if( std::abs(mean - 554.35) < 1.0 )
        found_554 = true;
      if( std::abs(mean - 776.52) < 1.0 )
        found_776 = true;
    }
  }
  BOOST_CHECK_MESSAGE( found_554, "Should find 554 keV peak in 500-600 keV range" );
  BOOST_CHECK_MESSAGE( !found_776, "Should NOT find 776 keV peak in 500-600 keV range" );

  // Test with only lower bound
  params = json::object();
  params["specType"] = "Foreground";
  params["filter"] = "analysis";
  params["lowerEnergy"] = 700.0;
  BOOST_REQUIRE_NO_THROW( result = registry.executeTool("get_peaks", params, fixture.m_interspec) );

  found_554 = false;
  found_776 = false;
  for( const auto &roi : result["rois"] )
  {
    for( const auto &peak : roi["peaks"] )
    {
      const double mean = peak["energy"].get<double>();
      if( std::abs(mean - 554.35) < 1.0 )
        found_554 = true;
      if( std::abs(mean - 776.52) < 1.0 )
        found_776 = true;
    }
  }
  BOOST_CHECK_MESSAGE( !found_554, "Should NOT find 554 keV peak above 700 keV" );
  BOOST_CHECK_MESSAGE( found_776, "Should find 776 keV peak above 700 keV" );

  // Test with only upper bound
  params = json::object();
  params["specType"] = "Foreground";
  params["filter"] = "analysis";
  params["upperEnergy"] = 600.0;
  BOOST_REQUIRE_NO_THROW( result = registry.executeTool("get_peaks", params, fixture.m_interspec) );

  found_554 = false;
  found_776 = false;
  for( const auto &roi : result["rois"] )
  {
    for( const auto &peak : roi["peaks"] )
    {
      const double mean = peak["energy"].get<double>();
      if( std::abs(mean - 554.35) < 1.0 )
        found_554 = true;
      if( std::abs(mean - 776.52) < 1.0 )
        found_776 = true;
    }
  }
  BOOST_CHECK_MESSAGE( found_554, "Should find 554 keV peak below 600 keV" );
  BOOST_CHECK_MESSAGE( !found_776, "Should NOT find 776 keV peak below 600 keV" );

  // Test with only lower bound above all peaks - should return no peaks
  params = json::object();
  params["specType"] = "Foreground";
  params["filter"] = "analysis";
  params["lowerEnergy"] = 800.0;
  BOOST_REQUIRE_NO_THROW( result = registry.executeTool("get_peaks", params, fixture.m_interspec) );
  BOOST_CHECK( result.is_object() );
  BOOST_CHECK( result.contains("rois") );
  BOOST_CHECK( result["rois"].is_array() );
  BOOST_CHECK_MESSAGE( result["rois"].empty(), "Should return no peaks when lowerEnergy is 800 keV (above all peaks)" );

  // Test with invalid range (upper < lower) - should throw exception
  params = json::object();
  params["specType"] = "Foreground";
  params["filter"] = "analysis";
  params["lowerEnergy"] = 800.0;
  params["upperEnergy"] = 500.0;
  BOOST_CHECK_THROW( registry.executeTool("get_peaks", params, fixture.m_interspec), std::runtime_error );
}


BOOST_AUTO_TEST_CASE( test_executeGetCharacteristicLines )
{
  // The old 'primary_gammas_for_source' tool is consolidated into the 'prominent_energies_keV'
  // field of 'source_photons' - check that field carries the characteristic energies.
  InterSpecTestFixture fixture;

  const LlmTools::ToolRegistry &registry = fixture.llmToolRegistry();

  // Lambda: returns true if prominent_energies_keV of `source` has an entry within `tol` of `expected`
  const auto has_prominent = [&registry, &fixture]( const std::string &source, const double expected, const double tol ) -> bool {
    json params;
    params["source"] = source;
    params["maxResults"] = 5; //keep result small - prominent energies are unaffected

    json result;
    BOOST_REQUIRE_NO_THROW( result = registry.executeTool("source_photons", params, fixture.m_interspec) );
    BOOST_REQUIRE( result.is_object() );
    BOOST_REQUIRE_MESSAGE( result.contains("prominent_energies_keV"),
                           "source_photons for " << source << " should have prominent_energies_keV" );
    BOOST_REQUIRE( result["prominent_energies_keV"].is_array() );
    BOOST_CHECK( !result["prominent_energies_keV"].empty() );

    for( const auto &energy : result["prominent_energies_keV"] )
    {
      BOOST_CHECK( energy.is_number() );
      if( std::abs(energy.get<double>() - expected) < tol )
        return true;
    }
    return false;
  };

  BOOST_CHECK_MESSAGE( has_prominent("U235", 185.7, 0.5), "U235 should have 185.7 keV as a prominent line" );
  BOOST_CHECK_MESSAGE( has_prominent("Pb", 75.0, 1.0), "Pb should have K-alpha x-ray around 75 keV as a prominent line" );
  BOOST_CHECK_MESSAGE( has_prominent("H(n,g)", 2223.0, 5.0), "H(n,g) should have 2223 keV capture gamma as a prominent line" );

  // The consolidated catalog lookup: sources near 661.7 keV should include Cs137, with its
  // characteristic energy included in the result.
  {
    json params;
    params["energy"] = 661.7;
    params["window"] = 3.0;

    json result;
    BOOST_REQUIRE_NO_THROW( result = registry.executeTool("sources_with_gammas_near_energy", params, fixture.m_interspec) );
    BOOST_REQUIRE( result.is_object() );
    BOOST_CHECK( result.contains("energy_keV") );
    BOOST_CHECK( result.contains("window_keV") );
    BOOST_REQUIRE( result.contains("sources") && result["sources"].is_array() );

    bool found_cs137 = false;
    for( const auto &src : result["sources"] )
    {
      BOOST_REQUIRE( src.is_object() && src.contains("name") && src.contains("energies_keV") );
      if( src["name"].get<std::string>() == "Cs137" )
      {
        found_cs137 = true;
        bool has_662 = false;
        for( const auto &e : src["energies_keV"] )
          has_662 = has_662 || (std::abs(e.get<double>() - 661.66) < 0.5);
        BOOST_CHECK_MESSAGE( has_662, "Cs137 entry should list its 661.66 keV line inside the window" );
      }
    }
    BOOST_CHECK_MESSAGE( found_cs137, "Cs137 should be returned for 661.7 keV catalog lookup" );

    // Default window (expected FWHM) path should also work
    json params_no_window;
    params_no_window["energy"] = 661.7;
    BOOST_REQUIRE_NO_THROW( result = registry.executeTool("sources_with_gammas_near_energy", params_no_window, fixture.m_interspec) );
    BOOST_CHECK( result.contains("window_keV") && (result["window_keV"].get<double>() > 0.0) );
  }

  // Test error handling - invalid source
  json params;
  params["source"] = "InvalidSource12345";
  BOOST_CHECK_THROW( registry.executeTool("source_photons", params, fixture.m_interspec), std::runtime_error );
}


BOOST_AUTO_TEST_CASE( test_executeGetAssociatedSources )
{
  InterSpecTestFixture fixture;

  const LlmTools::ToolRegistry &registry = fixture.llmToolRegistry();

  // Get associated nuclides
  json params = json::object();
  params["source"] = "Br82";

  json result;
//#if( INCLUDE_NOTES_AND_ASSOCIATED_SRCS_WITH_SRC_INFO )
  BOOST_REQUIRE_NO_THROW( result = registry.executeTool("source_info", params, fixture.m_interspec) );
//#else
//  BOOST_REQUIRE_NO_THROW( result = registry.executeTool("sources_associated_with_source", params, fixture.m_interspec) );
//  BOOST_CHECK( result.contains("status") && (result["status"] == "success") );
//#endif
  BOOST_CHECK( result.contains("source") && (result["source"] == "Br82") );
  BOOST_REQUIRE( result.contains("associatedSources") );
  BOOST_REQUIRE( result["associatedSources"].is_array() );

  // Check result["associatedSources"] contains K42 and Na24
  const json &associatedSources = result["associatedSources"];

  bool found_k42 = false;
  bool found_na24 = false;

  for( const auto &source : associatedSources )
  {
    if( source.is_string() )
    {
      const string sourceStr = source.get<string>();
      if( SpecUtils::icontains(sourceStr, "K42") || SpecUtils::icontains(sourceStr, "K-42") )
        found_k42 = true;
      if( SpecUtils::icontains(sourceStr, "Na24") || SpecUtils::icontains(sourceStr, "Na-24") )
        found_na24 = true;
    }
  }

  BOOST_CHECK_MESSAGE( found_k42, "Should find K42 in associated sources for Br82" );
  BOOST_CHECK_MESSAGE( found_na24, "Should find Na24 in associated sources for Br82" );
}


BOOST_AUTO_TEST_CASE( test_executeGetSourceAnalystNotes )
{
  InterSpecTestFixture fixture;

  const LlmTools::ToolRegistry &registry = fixture.llmToolRegistry();

  json params;
  params["source"] = "U235";

  json result;
//#if( INCLUDE_NOTES_AND_ASSOCIATED_SRCS_WITH_SRC_INFO )
  BOOST_REQUIRE_NO_THROW( result = registry.executeTool("source_info", params, fixture.m_interspec) );
//#else
//  BOOST_REQUIRE_NO_THROW( result = registry.executeTool("analyst_notes_for_source", params, fixture.m_interspec) );
//#endif

  // Should return an object
  BOOST_CHECK( result.is_object() );
  BOOST_CHECK( result.contains("source") );
  BOOST_CHECK( result.contains("analystNotes") );

  const string nuclide = result["source"].get<string>();
  BOOST_CHECK( SpecUtils::icontains(nuclide, "U235") || SpecUtils::icontains(nuclide, "U-235") );

  BOOST_CHECK( result["analystNotes"].is_string() );
  const string notes = result["analystNotes"].get<string>();
  // U235 notes should mention enrichment or uranium
  BOOST_CHECK( !notes.empty() );

  // Test with Cs137
  params["source"] = "Cs137";
//#if( INCLUDE_NOTES_AND_ASSOCIATED_SRCS_WITH_SRC_INFO )
  BOOST_REQUIRE_NO_THROW( result = registry.executeTool("source_info", params, fixture.m_interspec) );
//#else
//  BOOST_REQUIRE_NO_THROW( result = registry.executeTool("analyst_notes_for_source", params, fixture.m_interspec) );
//#endif
  BOOST_CHECK( result.contains("analystNotes") );

  // Test error handling - invalid nuclide
  params["source"] = "InvalidNuclide12345";
//#if( INCLUDE_NOTES_AND_ASSOCIATED_SRCS_WITH_SRC_INFO )
  BOOST_CHECK_THROW( registry.executeTool("source_info", params, fixture.m_interspec), std::runtime_error );
//#else
//  BOOST_CHECK_THROW( registry.executeTool("analyst_notes_for_source", params, fixture.m_interspec), std::runtime_error );
//#endif
}


BOOST_AUTO_TEST_CASE( test_executeGetSourceInfo )
{
  InterSpecTestFixture fixture;

  const LlmTools::ToolRegistry &registry = fixture.llmToolRegistry();

  json params;
  params["source"] = "Cs137";

  json result;
  BOOST_REQUIRE_NO_THROW( result = registry.executeTool("source_info", params, fixture.m_interspec) );

  // Check required fields
  BOOST_CHECK( result.is_object() );
  BOOST_CHECK( result.contains("source") );
  BOOST_CHECK( result.contains("atomicNumber") );
  BOOST_CHECK( result.contains("massNumber") );
  BOOST_CHECK( result.contains("isomerNumber") );
  BOOST_CHECK( result.contains("halfLife") );
  BOOST_CHECK( result.contains("atomicMass") );
  BOOST_CHECK( result.contains("associatedSources") );

  // Verify Cs137 properties
  BOOST_CHECK_EQUAL( result["atomicNumber"].get<int>(), 55 );
  BOOST_CHECK_EQUAL( result["massNumber"].get<int>(), 137 );

  BOOST_CHECK( result["halfLife"].is_string() );
  const string halflife = result["halfLife"].get<string>();
  // Cs137 has ~30 year half-life
  BOOST_CHECK( SpecUtils::icontains(halflife, "year") || SpecUtils::icontains(halflife, "y") );

  // Test with a different nuclide
  params["source"] = "Co60";
  BOOST_REQUIRE_NO_THROW( result = registry.executeTool("source_info", params, fixture.m_interspec) );
  BOOST_CHECK_EQUAL( result["atomicNumber"].get<int>(), 27 );
  BOOST_CHECK_EQUAL( result["massNumber"].get<int>(), 60 );

  // Test with x-ray source (element)
  params["source"] = "Pb";
  BOOST_REQUIRE_NO_THROW( result = registry.executeTool("source_info", params, fixture.m_interspec) );

  // Check required fields for element
  BOOST_CHECK( result.is_object() );
  BOOST_CHECK( result.contains("symbol") );
  BOOST_CHECK( result.contains("name") );
  BOOST_CHECK( result.contains("atomicNumber") );
  BOOST_CHECK( result.contains("atomicMass") );
  BOOST_CHECK( result.contains("naturallyOccuringIsotopes") );

  // Verify Pb properties
  BOOST_CHECK_EQUAL( result["symbol"].get<string>(), "Pb" );
  BOOST_CHECK_EQUAL( result["name"].get<string>(), "lead" );
  BOOST_CHECK_EQUAL( result["atomicNumber"].get<int>(), 82 );

  // Check atomic mass is reasonable for Pb (~207 amu)
  BOOST_CHECK( result["atomicMass"].is_number() );
  const double pb_mass = result["atomicMass"].get<double>();
  BOOST_CHECK( pb_mass > 206.0 && pb_mass < 208.0 );

  // Check naturally occurring isotopes array
  BOOST_CHECK( result["naturallyOccuringIsotopes"].is_array() );
  BOOST_CHECK( !result["naturallyOccuringIsotopes"].empty() );

  bool found_pb208 = false;
  double total_abundance = 0.0;

  for( const auto &isotope : result["naturallyOccuringIsotopes"] )
  {
    BOOST_CHECK( isotope.is_object() );
    BOOST_CHECK( isotope.contains("nuclide") );
    BOOST_CHECK( isotope.contains("abundance") );
    BOOST_CHECK( isotope["nuclide"].is_string() );
    BOOST_CHECK( isotope["abundance"].is_number() );

    const string nuclide = isotope["nuclide"].get<string>();
    const double abundance = isotope["abundance"].get<double>();

    // Pb208 is the most abundant (~52%)
    if( nuclide == "Pb208" )
      found_pb208 = true;

    BOOST_CHECK( abundance >= 0.0 && abundance <= 1.0 );
    total_abundance += abundance;
  }

  BOOST_CHECK_MESSAGE( found_pb208, "Pb should have Pb208 in naturally occurring isotopes" );
  // Total abundance should be close to 1.0
  BOOST_CHECK_CLOSE( total_abundance, 1.0, 1.0 );

  // Test error handling - invalid nuclide
  params["source"] = "InvalidNuclide12345";
  BOOST_CHECK_THROW( registry.executeTool("source_info", params, fixture.m_interspec), std::runtime_error );
}


BOOST_AUTO_TEST_CASE( test_executeGetNuclideDecayChain )
{
  InterSpecTestFixture fixture;

  const LlmTools::ToolRegistry &registry = fixture.llmToolRegistry();

  json params;
  params["nuclide"] = "U238";

  json result;
  BOOST_REQUIRE_NO_THROW( result = registry.executeTool("nuclide_decay_chain", params, fixture.m_interspec) );

  // Should return an object with the parent and its decay chain
  BOOST_REQUIRE( result.is_object() );
  BOOST_CHECK( result.contains("Parent") && (result["Parent"].get<string>() == "U238") );
  BOOST_REQUIRE( result.contains("DecayChain") && result["DecayChain"].is_array() );
  const json &chain = result["DecayChain"];
  BOOST_CHECK( !chain.empty() );
  BOOST_CHECK( chain.size() == 21 );

  // U238 decay chain should include Th234, Pa234m, Ra226, Rn222, Pb210, etc.
  bool found_th234 = false;
  bool found_ra226 = false;
  bool found_rn222 = false;

  for( const auto &entry : chain )
  {
    BOOST_CHECK( entry.is_object() );
    BOOST_CHECK( entry.contains("nuclide") );
    BOOST_CHECK( entry.contains("halfLife") );

    const string nuclide = entry["nuclide"].get<string>();
    if( SpecUtils::icontains(nuclide, "Th234") || SpecUtils::icontains(nuclide, "Th-234") )
      found_th234 = true;
    if( SpecUtils::icontains(nuclide, "Ra226") || SpecUtils::icontains(nuclide, "Ra-226") )
      found_ra226 = true;
    if( SpecUtils::icontains(nuclide, "Rn222") || SpecUtils::icontains(nuclide, "Rn-222") )
      found_rn222 = true;

    // Each entry's decays must be for that descendant itself (not the chain parent):
    // e.g., the Ra226 entry should decay to Rn222.
    if( entry.contains("decays") && (nuclide == "Ra226") )
    {
      bool decays_to_rn222 = false;
      for( const auto &decay : entry["decays"] )
        decays_to_rn222 = decays_to_rn222 || (decay["child"].get<string>() == "Rn222");
      BOOST_CHECK_MESSAGE( decays_to_rn222, "Ra226 chain entry should list Rn222 as its decay child" );
    }
  }

  BOOST_CHECK_MESSAGE( found_th234, "U238 chain should include Th234" );
  BOOST_CHECK_MESSAGE( found_ra226, "U238 chain should include Ra226" );
  BOOST_CHECK_MESSAGE( found_rn222, "U238 chain should include Rn222" );

  // Test with a simple chain
  params["nuclide"] = "Cs137";
  BOOST_REQUIRE_NO_THROW( result = registry.executeTool("nuclide_decay_chain", params, fixture.m_interspec) );
  BOOST_REQUIRE( result.is_object() && result.contains("DecayChain") );
  // Cs137 -> Ba137m -> Ba137 (stable)
  BOOST_CHECK( result["DecayChain"].size() >= 2 );

  // Test error handling - invalid nuclide
  params["nuclide"] = "InvalidNuclide12345";
  BOOST_CHECK_THROW( registry.executeTool("nuclide_decay_chain", params, fixture.m_interspec), std::runtime_error );
}


BOOST_AUTO_TEST_CASE( test_executeGetExpectedFwhm )
{
  InterSpecTestFixture fixture;

  const LlmTools::ToolRegistry &registry = fixture.llmToolRegistry();

  // First load a detector
  json available_result;
  BOOST_REQUIRE_NO_THROW( available_result = registry.executeTool("available_detector_efficiency_functions", json::object(), fixture.m_interspec) );

  if( available_result["detectors"].empty() )
  {
    BOOST_TEST_MESSAGE( "No detectors available to test FWHM calculation" );
    return;
  }

  // Use a specific known-good DRF rather than detectors[0]: the first listed detector can be a
  //  "FLAT" relative-efficiency entry whose display name ("FLAT (1)") does not round-trip through
  //  load_detector_efficiency_function.  This ORTEC DRF is asserted present by
  //  test_executeAvailableDetectors and loads cleanly.
  const string detector_name = "ORTEC Detective-EX100_LANL_025cm (40%)";

  json load_params;
  load_params["identifier"] = detector_name;
  BOOST_REQUIRE_NO_THROW( registry.executeTool("load_detector_efficiency_function", load_params, fixture.m_interspec) );

  // Check if detector has resolution info
  json info_result;
  try
  {
    info_result = registry.executeTool("detector_efficiency_function_info", json::object(), fixture.m_interspec);
  }
  catch( const std::exception &e )
  {
    BOOST_TEST_MESSAGE( "Detector not loaded in test environment: " << e.what() );
    return;
  }

  if( !info_result["hasResolutionInfo"].get<bool>() )
  {
    BOOST_TEST_MESSAGE( "Detector does not have resolution info, skipping FWHM test" );
    return;
  }

  // Test FWHM at various energies
  json params;
  params["energy"] = 661.7;

  json result;
  BOOST_REQUIRE_NO_THROW( result = registry.executeTool("get_expected_fwhm", params, fixture.m_interspec) );

  BOOST_CHECK( result.is_object() );
  BOOST_CHECK( result.contains("energy") );
  BOOST_CHECK( result.contains("fwhm") );

  BOOST_CHECK_CLOSE( result["energy"].get<double>(), 661.7, 0.1 );

  const double fwhm_661 = result["fwhm"].get<double>();
  BOOST_CHECK( fwhm_661 > 0.0 );
  BOOST_CHECK( fwhm_661 < 200.0 );  // Should be reasonable for typical detectors

  // Test at 1460 keV
  params["energy"] = 1460.8;
  BOOST_REQUIRE_NO_THROW( result = registry.executeTool("get_expected_fwhm", params, fixture.m_interspec) );
  const double fwhm_1460 = result["fwhm"].get<double>();

  // FWHM should increase with energy for typical detectors
  BOOST_CHECK( fwhm_1460 > fwhm_661 );

  // Test error handling - no detector loaded (after clearing)
  // Note: Can't easily clear detector in test, so skip this check

  // Test error handling - invalid energy
  params["energy"] = -100.0;
  BOOST_CHECK_THROW( registry.executeTool("get_expected_fwhm", params, fixture.m_interspec), std::runtime_error );
}


BOOST_AUTO_TEST_CASE( test_executeSearchSourcesByEnergy )
{
  InterSpecTestFixture fixture;
  const LlmTools::ToolRegistry &registry = fixture.llmToolRegistry();

  // Test basic search with Co-60 energies (1173 and 1332 keV)
  json params;
  json energies_array = json::array();

  json energy1;
  energy1["energy"] = 1173.0;
  energy1["window"] = 0.5;
  energies_array.push_back( energy1 );

  json energy2;
  energy2["energy"] = 1332.0;
  energy2["window"] = 0.75;
  energies_array.push_back( energy2 );

  params["energies"] = energies_array;

  json result;
  try
  {
    result = registry.executeTool("search_sources_by_energy", params, fixture.m_interspec);
  }
  catch( const std::exception &e )
  {
    BOOST_TEST_MESSAGE( "Exception thrown: " << e.what() );
    throw;
  }
  //BOOST_REQUIRE_NO_THROW( result = registry.executeTool("search_sources_by_energy", params, fixture.m_interspec) );

  // Check basic structure
  BOOST_CHECK( result.is_object() );
  BOOST_CHECK( result.contains("sources") );
  BOOST_REQUIRE( result.contains("windows_keV") );
  BOOST_CHECK( result["windows_keV"] == json::array( { 0.5, 0.75 } ) );
  BOOST_CHECK( result["sources"].is_array() );
  BOOST_CHECK( !result["sources"].empty() );

  // Co-60 should be in the results (if any results returned)
  if( !result["sources"].empty() )
  {
    bool found_co60 = false;
    for( const auto& source : result["sources"] )
    {
      BOOST_CHECK( source.contains("source") );
      BOOST_CHECK( source.contains("profile_score") && source["profile_score"].is_number() );
      BOOST_CHECK( source.contains("energy_matches") );
      BOOST_CHECK( source["energy_matches"].is_array() );

      // Print source information to stdout
      std::cout << "\nSource: " << source["source"].get<std::string>() << "\n";
      std::cout << "  Profile score: " << source["profile_score"].get<double>() << "\n";
      std::cout << "  Energy matches (" << source["energy_matches"].size() << "):\n";
      for( const auto& match : source["energy_matches"] )
      {
        std::cout << "    Search: " << match["search_energy"].get<double>() << " keV"
                  << " -> Matched: " << match["matched_energy"].get<double>() << " keV"
                  << " (BR: " << match["relative_br"].get<double>() << ")"
                  << " [" << match["transition"].get<std::string>() << "]\n";
      }

      const std::string source_name = source["source"].get<std::string>();
      if( source_name == "Co60" )
      {
        found_co60 = true;
        BOOST_CHECK( source.contains("half_life") );
        BOOST_CHECK( source.contains("assumed_age") );
        BOOST_CHECK_EQUAL( source["energy_matches"].size(), 2 );

        // Check energy matches
        for( const auto& match : source["energy_matches"] )
        {
          BOOST_CHECK( match.contains("search_energy") );
          BOOST_CHECK( match.contains("matched_energy") );
          BOOST_CHECK( match.contains("relative_br") );
          BOOST_CHECK( match.contains("transition") );
        }
      }
    }

    BOOST_TEST_MESSAGE( "Found " << result["sources"].size() << " sources" );
    BOOST_CHECK_MESSAGE( found_co60, "Did not find Co60 in top results" );
  }

  // Test with different category (using i18n key which is more reliable in test environment)
  params["source_category"] = "isbe-category-nuc-xray-rctn";  // Nuclides, X-rays, Reactions
  BOOST_REQUIRE_NO_THROW( result = registry.executeTool("search_sources_by_energy", params, fixture.m_interspec) );
  BOOST_CHECK( result["sources"].is_array() );

  // Test with single energy (Cs-137 @ 661.7 keV)
  params = json::object();
  energies_array = json::array();
  energy1 = json::object();
  energy1["energy"] = 661.7;
  energies_array.push_back( energy1 );
  params["energies"] = energies_array;
  params["max_results"] = 5;

  BOOST_REQUIRE_NO_THROW( result = registry.executeTool("search_sources_by_energy", params, fixture.m_interspec) );
  BOOST_CHECK( result["sources"].is_array() );
  BOOST_CHECK( result["sources"].size() <= 5 );

  // Test with min_half_life parameter
  params["min_half_life"] = "1 y";
  BOOST_REQUIRE_NO_THROW( result = registry.executeTool("search_sources_by_energy", params, fixture.m_interspec) );
  BOOST_CHECK( result["sources"].is_array() );

  // Test sort_by parameter
  params["sort_by"] = "SumEnergyDifference";
  BOOST_REQUIRE_NO_THROW( result = registry.executeTool("search_sources_by_energy", params, fixture.m_interspec) );
  BOOST_CHECK( result["sources"].is_array() );

  // Test error handling - empty energies array
  params = json::object();
  params["energies"] = json::array();
  BOOST_CHECK_THROW( registry.executeTool("search_sources_by_energy", params, fixture.m_interspec), std::runtime_error );

  // Test error handling - missing energies parameter
  params = json::object();
  BOOST_CHECK_THROW( registry.executeTool("search_sources_by_energy", params, fixture.m_interspec), std::runtime_error );

  // Test error handling - invalid category
  params = json::object();
  params["energies"] = energies_array;
  params["source_category"] = "InvalidCategory";
  BOOST_CHECK_THROW( registry.executeTool("search_sources_by_energy", params, fixture.m_interspec), std::runtime_error );

  // Every documented category, and the labels results give in "categories", can be used as the category
  const vector<string> category_names = {
    "Nuclides + X-rays", "Nuclides, X-rays, Reactions", "Fluorescence x-rays", "Medical Nuclides",
    "Industrial Nuclides", "SNM", "NORM", "Field Encountered Sources", "Field Encountered Nuclides",
    "Nuclear Reactions", "Fission Products", "Alphas", "Beta Endpoint", "Un-aged Nuclides",
    "Medical", "Industrial", "Common", "Fission", "Reactions", "medical nuclides"
  };
  for( const string &name : category_names )
  {
    params["source_category"] = name;
    BOOST_CHECK_NO_THROW( registry.executeTool("search_sources_by_energy", params, fixture.m_interspec) );
  }

  // Test error handling - invalid half-life format
  params["source_category"] = "Nuclides + X-rays";
  params["min_half_life"] = "invalid format";
  BOOST_CHECK_THROW( registry.executeTool("search_sources_by_energy", params, fixture.m_interspec), std::runtime_error );

  // Test error handling - invalid sort_by
  params["min_half_life"] = "100 m";
  params["sort_by"] = "InvalidSort";
  BOOST_CHECK_THROW( registry.executeTool("search_sources_by_energy", params, fixture.m_interspec), std::runtime_error );

  // Test error handling - negative energy
  params = json::object();
  energies_array = json::array();
  energy1 = json::object();
  energy1["energy"] = -100.0;
  energies_array.push_back( energy1 );
  params["energies"] = energies_array;
  BOOST_CHECK_THROW( registry.executeTool("search_sources_by_energy", params, fixture.m_interspec), std::runtime_error );
}

BOOST_AUTO_TEST_CASE( test_executeEditAnalysisPeak )
{
  InterSpecTestFixture fixture;
  const LlmTools::ToolRegistry &registry = fixture.llmToolRegistry();

  json params, result;

  // First, fit multiple Br82 peaks (and nearby Ra226 and K40 peaks) for testing
  // Br82 peaks at: 554, 606.3, 619, 776.5, 1474.9 keV
  // Ra226 peak at: 609.3 keV
  // K40 peak at: 1460 keV

  std::vector<double> peak_energies = {554.0, 606.3, 609.3, 619.0, 776.5, 1460.0, 1474.9};
  std::vector<double> fitted_peak_energies;

  for( const double energy : peak_energies )
  {
    params = json::object();
    params["energy"] = energy;
    params["specType"] = "Foreground";
    // Store the actual fitted energy for use in tests.  add_analysis_peak is an async tool, but in
    //  the unit-test build executeTool() drives it synchronously (see ToolRegistry::executeTool).
    json add_result;
    BOOST_REQUIRE_NO_THROW( add_result = registry.executeTool("add_analysis_peak", params, fixture.m_interspec) );
    if( add_result.contains("fitPeakEnergy") )
    {
      fitted_peak_energies.push_back( add_result["fitPeakEnergy"].get<double>() );
    }
    else
    {
      std::cout << "Warning: Could not fit peak at " << energy << " keV." << std::endl;
    }
  }

  // Verify we have enough peaks to test
  BOOST_REQUIRE( fitted_peak_energies.size() >= 5 );

  // Test 1: Set mean energy (with refit suppressed so we get exact value)
  params = json::object();
  params["energy"] = fitted_peak_energies[0];
  params["meanEnergy"] = 558.0;
  params["refit"] = false;
  BOOST_REQUIRE_NO_THROW( result = registry.executeTool("edit_analysis_peak", params, fixture.m_interspec) );
  BOOST_CHECK( result["success"].get<bool>() );
  BOOST_CHECK( result.contains("modifiedPeak") );
  BOOST_CHECK_CLOSE( result["modifiedPeak"]["energy"].get<double>(), 558.0, 0.1 );
  BOOST_CHECK( result.contains("refitPerformed") );
  BOOST_CHECK( result["refitPerformed"].get<bool>() == false );

  // Verify the peak was actually modified by checking get_peaks (filter=analysis).  The filter is
  //  essential: without it get_peaks returns the full auto-detected peak set (which independently
  //  contains a peak near the original 554 keV), and the "original peak gone" check below would
  //  spuriously fail even though the analysis peak did move.
  json get_peaks_params = json::object();
  get_peaks_params["specType"] = "Foreground";
  get_peaks_params["filter"] = "analysis";
  json peaks_result;
  BOOST_REQUIRE_NO_THROW( peaks_result = registry.executeTool("get_peaks", get_peaks_params, fixture.m_interspec) );

  bool found_modified_peak = false;
  bool found_original_peak = false;
  for( const auto &roi : peaks_result["rois"] )
  {
    for( const auto &peak : roi["peaks"] )
    {
      const double peak_energy = peak["energy"].get<double>();
      if( std::abs(peak_energy - 558.0) < 0.5 )
        found_modified_peak = true;
      if( std::abs(peak_energy - fitted_peak_energies[0]) < 0.5 && std::abs(peak_energy - 558.0) > 0.5 )
        found_original_peak = true;
    }
  }
  BOOST_CHECK_MESSAGE( found_modified_peak, "Should find modified peak at 558 keV" );
  BOOST_CHECK_MESSAGE( !found_original_peak, "Should NOT find original peak after modification" );

  // Set back to original energy
  params = json::object();
  params["energy"] = 558.0;
  params["meanEnergy"] = fitted_peak_energies[0];
  params["refit"] = false;
  BOOST_REQUIRE_NO_THROW( result = registry.executeTool("edit_analysis_peak", params, fixture.m_interspec) );
  BOOST_CHECK( result["success"].get<bool>() );

  // Test 2: Set FWHM (suppress refit)
  params = json::object();
  params["energy"] = fitted_peak_energies[0];
  params["fwhm"] = 5.5;
  params["refit"] = false;
  BOOST_REQUIRE_NO_THROW( result = registry.executeTool("edit_analysis_peak", params, fixture.m_interspec) );
  BOOST_CHECK( result["success"].get<bool>() );
  BOOST_CHECK_CLOSE( result["modifiedPeak"]["fwhm"].get<double>(), 5.5, 0.1 );

  // Test 3: Set amplitude (suppress refit)
  params = json::object();
  params["energy"] = fitted_peak_energies[0];
  params["amplitude"] = 1000.0;
  params["refit"] = false;
  BOOST_REQUIRE_NO_THROW( result = registry.executeTool("edit_analysis_peak", params, fixture.m_interspec) );
  BOOST_CHECK( result["success"].get<bool>() );
  BOOST_CHECK_CLOSE( result["modifiedPeak"]["amplitude"].get<double>(), 1000.0, 1.0 );

  // Test 4: Set uncertainties (suppress refit)
  params = json::object();
  params["energy"] = fitted_peak_energies[0];
  params["meanUncertainty"] = 0.5;
  params["fwhmUncertainty"] = 0.2;
  params["amplitudeUncertainty"] = 50.0;
  params["refit"] = false;
  BOOST_REQUIRE_NO_THROW( result = registry.executeTool("edit_analysis_peak", params, fixture.m_interspec) );
  BOOST_CHECK( result["success"].get<bool>() );
  BOOST_CHECK_CLOSE( result["modifiedPeak"]["amplitudeUncert"].get<double>(), 50.0, 0.5 );

  // Test 5: Set ROI bounds (suppress refit)
  params = json::object();
  params["energy"] = fitted_peak_energies[0];
  params["roiLowerEnergy"] = 540.0;
  params["roiUpperEnergy"] = 565.0;
  params["refit"] = false;
  BOOST_REQUIRE_NO_THROW( result = registry.executeTool("edit_analysis_peak", params, fixture.m_interspec) );
  BOOST_CHECK( result["success"].get<bool>() );
  // Check ROI bounds in the detailed response
  if( result["modifiedPeak"].contains("roiLowerEnergy") )
  {
    BOOST_CHECK( result["modifiedPeak"]["roiLowerEnergy"].get<double>() <= 541.0 );
  }

  // Test 6: Set skew type (auto-refit since we're not suppressing).
  //  Pairs are {input accepted by the tool, canonical serialization PeakDef::to_string() returns}.
  //  The "Bortel" family of models serializes to the "ExGauss" names.
  const std::vector<std::pair<std::string,std::string>> skew_types = {
    {"NoSkew", "NoSkew"}, {"Bortel", "ExGauss"}, {"GaussExp", "GaussExp"},
    {"CrystalBall", "CrystalBall"}, {"ExpGaussExp", "ExpGaussExp"},
    {"DoubleSidedCrystalBall", "DoubleSidedCrystalBall"}, {"GaussPlusBortel", "GaussPlusExGauss"},
    {"DoubleBortel", "DoubleExGauss"}, {"VoigtPlusBortel", "VoigtPlusExGauss"},
    {"GadrasGeneric", "GadrasGeneric"}, {"GadrasCZT", "GadrasCZT"} };
  for( const std::pair<std::string,std::string> &skew_type : skew_types )
  {
    params = json::object();
    params["energy"] = fitted_peak_energies[1];
    params["skewType"] = skew_type.first;
    BOOST_REQUIRE_NO_THROW( result = registry.executeTool("edit_analysis_peak", params, fixture.m_interspec) );
    BOOST_CHECK( result["success"].get<bool>() );
    BOOST_CHECK( result.contains("modifiedPeak") );
    // Verify skewType is in response
    if( result["modifiedPeak"].contains("skewType") )
    {
      BOOST_CHECK_EQUAL( result["modifiedPeak"]["skewType"].get<std::string>(), skew_type.second );
    }
  }

  // Test 7: Set continuum type (auto-refit)
  std::vector<std::string> continuum_types = {"Constant", "Linear", "Quadratic", "Cubic",
    "FlatStep", "LinearStep", "BiLinearStep"};
  for( const std::string &cont_type : continuum_types )
  {
    params = json::object();
    params["energy"] = fitted_peak_energies[2];
    params["continuumType"] = cont_type;
    BOOST_REQUIRE_NO_THROW( result = registry.executeTool("edit_analysis_peak", params, fixture.m_interspec) );
    BOOST_CHECK( result.contains("success") );
    if( result["success"].get<bool>() && result["modifiedPeak"].contains("continuumType") )
    {
      // The LLM tools use the correctly spelled names (not the file-format "Quardratic").
      BOOST_CHECK_EQUAL( result["modifiedPeak"]["continuumType"].get<std::string>(), cont_type );
    }
  }

  // Test 8: Multi-property edit — set skew type + param in one call
  params = json::object();
  params["energy"] = fitted_peak_energies[1];
  params["skewType"] = "CrystalBall";
  params["skewPar0"] = 1.5;
  params["skewPar1"] = 5.0;
  params["fitForSkewPar0"] = false;
  params["fitForSkewPar1"] = false;
  params["refit"] = false;
  BOOST_REQUIRE_NO_THROW( result = registry.executeTool("edit_analysis_peak", params, fixture.m_interspec) );
  BOOST_CHECK( result["success"].get<bool>() );
  if( result["modifiedPeak"].contains("skewParams") )
  {
    BOOST_CHECK_CLOSE( result["modifiedPeak"]["skewParams"]["skewPar0"].get<double>(), 1.5, 1.0 );
    BOOST_CHECK_CLOSE( result["modifiedPeak"]["skewParams"]["skewPar1"].get<double>(), 5.0, 1.0 );
  }
  // Check fit-for flags in the response
  if( result["modifiedPeak"].contains("fitFor") )
  {
    BOOST_CHECK( result["modifiedPeak"]["fitFor"]["skewPar0"].get<bool>() == false );
    BOOST_CHECK( result["modifiedPeak"]["fitFor"]["skewPar1"].get<bool>() == false );
  }

  // Test 8b: GADRAS skew - all six parameters are reachable, and changing to it gives the default
  //  fit-for flags (only the two tail amplitudes fit; the detector characteristics fixed).
  params = json::object();
  params["energy"] = fitted_peak_energies[1];
  params["skewType"] = "GadrasGeneric";
  params["skewPar4"] = 1.5;
  params["skewPar5"] = 2.5;
  params["refit"] = false;
  BOOST_REQUIRE_NO_THROW( result = registry.executeTool("edit_analysis_peak", params, fixture.m_interspec) );
  BOOST_CHECK( result["success"].get<bool>() );
  BOOST_REQUIRE( result["modifiedPeak"].contains("skewParams") && result["modifiedPeak"].contains("fitFor") );
  BOOST_CHECK_CLOSE( result["modifiedPeak"]["skewParams"]["skewPar4"].get<double>(), 1.5, 1.0E-6 );
  BOOST_CHECK_CLOSE( result["modifiedPeak"]["skewParams"]["skewPar5"].get<double>(), 2.5, 1.0E-6 );
  for( int i = 0; i < 6; ++i )
  {
    const std::string key = "skewPar" + std::to_string(i);
    BOOST_CHECK_EQUAL( result["modifiedPeak"]["fitFor"][key].get<bool>(), (i < 2) );
  }

  params = json::object();
  params["energy"] = fitted_peak_energies[1];
  params["fitForSkewPar5"] = true;
  params["refit"] = false;
  BOOST_REQUIRE_NO_THROW( result = registry.executeTool("edit_analysis_peak", params, fixture.m_interspec) );
  BOOST_CHECK( result["success"].get<bool>() );
  BOOST_CHECK( result["modifiedPeak"]["fitFor"]["skewPar5"].get<bool>() );

  // Test 9: Set fit-for flags only (should NOT trigger refit)
  params = json::object();
  params["energy"] = fitted_peak_energies[0];
  params["fitForMean"] = false;
  params["fitForFwhm"] = false;
  BOOST_REQUIRE_NO_THROW( result = registry.executeTool("edit_analysis_peak", params, fixture.m_interspec) );
  BOOST_CHECK( result["success"].get<bool>() );
  BOOST_CHECK( result["refitPerformed"].get<bool>() == false );
  if( result["modifiedPeak"].contains("fitFor") )
  {
    BOOST_CHECK( result["modifiedPeak"]["fitFor"]["mean"].get<bool>() == false );
    BOOST_CHECK( result["modifiedPeak"]["fitFor"]["fwhm"].get<bool>() == false );
  }

  // Reset fit-for flags
  params = json::object();
  params["energy"] = fitted_peak_energies[0];
  params["fitForMean"] = true;
  params["fitForFwhm"] = true;
  BOOST_REQUIRE_NO_THROW( result = registry.executeTool("edit_analysis_peak", params, fixture.m_interspec) );
  BOOST_CHECK( result["success"].get<bool>() );

  // Test 10: Force refit with refit=true on metadata-only change
  params = json::object();
  params["energy"] = fitted_peak_energies[0];
  params["userLabel"] = "Force refit test";
  params["refit"] = true;
  BOOST_REQUIRE_NO_THROW( result = registry.executeTool("edit_analysis_peak", params, fixture.m_interspec) );
  BOOST_CHECK( result["success"].get<bool>() );
  BOOST_CHECK( result["refitPerformed"].get<bool>() == true );

  // Test 11: Source assignment
  params = json::object();
  params["energy"] = fitted_peak_energies[3];
  params["source"] = "Br82";
  BOOST_REQUIRE_NO_THROW( result = registry.executeTool("edit_analysis_peak", params, fixture.m_interspec) );
  BOOST_CHECK( result["success"].get<bool>() );

  // Test 12: Color and label
  params = json::object();
  params["energy"] = fitted_peak_energies[4];
  params["color"] = "rgb(255,0,0)";
  params["userLabel"] = "Test Peak Label";
  BOOST_REQUIRE_NO_THROW( result = registry.executeTool("edit_analysis_peak", params, fixture.m_interspec) );
  BOOST_CHECK( result["success"].get<bool>() );

  // Test 13: Usage flags
  params = json::object();
  params["energy"] = fitted_peak_energies[4];
  params["useForEnergyCalibration"] = true;
  params["useForShieldingSourceFit"] = true;
  params["useForManualRelEff"] = false;
  BOOST_REQUIRE_NO_THROW( result = registry.executeTool("edit_analysis_peak", params, fixture.m_interspec) );
  BOOST_CHECK( result["success"].get<bool>() );
  BOOST_CHECK( result["modifiedPeak"]["useForEnergyCalibration"].get<bool>() == true );
  BOOST_CHECK( result["modifiedPeak"]["useForShieldingSourceFit"].get<bool>() == true );
  BOOST_CHECK( result["modifiedPeak"]["useForManualRelEff"].get<bool>() == false );

  // Test 14: Structural action — SplitFromRoi
  params = json::object();
  params["energy"] = fitted_peak_energies[1];
  params["action"] = "SplitFromRoi";
  BOOST_REQUIRE_NO_THROW( result = registry.executeTool("edit_analysis_peak", params, fixture.m_interspec) );
  BOOST_CHECK( result["success"].get<bool>() );

  // Test 15: Structural action — MergeWithRight
  params = json::object();
  params["energy"] = fitted_peak_energies[1];
  params["action"] = "MergeWithRight";
  BOOST_REQUIRE_NO_THROW( result = registry.executeTool("edit_analysis_peak", params, fixture.m_interspec) );
  BOOST_CHECK( result["success"].get<bool>() );
  BOOST_CHECK( result.contains("peaksInRoi") );

  // Test 16: Structural action — MergeWithLeft.  Use peak [3] (~619 keV): Test 15 above already
  //  merged peaks [1] and [2] (~606 & ~609) into a shared ROI, so a MergeWithLeft on [2] would
  //  throw "Adjacent peak already shares the same ROI".  Peak [3]'s left neighbour is still in a
  //  separate ROI, so this genuinely exercises the merge.
  params = json::object();
  params["energy"] = fitted_peak_energies[3];
  params["action"] = "MergeWithLeft";
  BOOST_REQUIRE_NO_THROW( result = registry.executeTool("edit_analysis_peak", params, fixture.m_interspec) );
  BOOST_CHECK( result["success"].get<bool>() );
  BOOST_CHECK( result.contains("peaksInRoi") );

  // Test 17: Structural action — DeletePeak
  params = json::object();
  params["energy"] = fitted_peak_energies[6];
  params["action"] = "DeletePeak";
  BOOST_REQUIRE_NO_THROW( result = registry.executeTool("edit_analysis_peak", params, fixture.m_interspec) );
  BOOST_CHECK( result["success"].get<bool>() );
  BOOST_CHECK( !result.contains("modifiedPeak") || result["modifiedPeak"].is_null() );

  // Test error: peak not found (already deleted)
  params = json::object();
  params["energy"] = fitted_peak_energies[6];
  params["meanEnergy"] = 1475.0;
  try {
    result = registry.executeTool("edit_analysis_peak", params, fixture.m_interspec);
    BOOST_CHECK( !result["success"].get<bool>() );
  } catch( const std::runtime_error& ) {
    // Exception is also acceptable
  }

  // Test error: invalid structural action
  params = json::object();
  params["energy"] = fitted_peak_energies[0];
  params["action"] = "InvalidAction";
  BOOST_CHECK_THROW( registry.executeTool("edit_analysis_peak", params, fixture.m_interspec), std::exception );

  // Test error: invalid continuum type
  params = json::object();
  params["energy"] = fitted_peak_energies[0];
  params["continuumType"] = "InvalidContinuumType";
  result = registry.executeTool("edit_analysis_peak", params, fixture.m_interspec);
  BOOST_CHECK( !result["success"].get<bool>() );

  // Test error: invalid skew type
  params = json::object();
  params["energy"] = fitted_peak_energies[0];
  params["skewType"] = "InvalidSkewType";
  result = registry.executeTool("edit_analysis_peak", params, fixture.m_interspec);
  BOOST_CHECK( !result["success"].get<bool>() );

  // Test error: skew param index out of range for skew type
  params = json::object();
  params["energy"] = fitted_peak_energies[0];
  params["skewType"] = "Bortel";
  params["skewPar2"] = 1.0;  // Bortel only has 1 parameter (skewPar0)
  params["refit"] = false;
  result = registry.executeTool("edit_analysis_peak", params, fixture.m_interspec);
  BOOST_CHECK( !result["success"].get<bool>() );

  // Test: no-op call (only energy, no properties or action) should succeed trivially
  params = json::object();
  params["energy"] = fitted_peak_energies[0];
  BOOST_REQUIRE_NO_THROW( result = registry.executeTool("edit_analysis_peak", params, fixture.m_interspec) );
  BOOST_CHECK( result["success"].get<bool>() );
  BOOST_CHECK( result["refitPerformed"].get<bool>() == false );
}


BOOST_AUTO_TEST_CASE( test_toolsLoadedFromXml )
{
  using namespace LlmTools;

  // Use a minimal fixture just to set up data directory
  InterSpecTestFixture fixture;

  // Get the registry (tools should already be registered by fixture)
  const LlmTools::ToolRegistry &registry = fixture.llmToolRegistry();

  // Get all registered tools
  const std::map<std::string, SharedTool>& tools = registry.getTools();

  // Check that we have a reasonable number of tools
  BOOST_CHECK_GT( tools.size(), 20 );

  // Define the expected tools (same list as in the validation code)
  const std::vector<std::string> expectedTools = {
    "get_peaks", //Consolidation of the old get_detected_peaks/get_analysis_peaks/get_unidentified_peaks
    "add_analysis_peak",
    "edit_analysis_peak",
    "set_peak_shape",
    "get_spectrum_info",
    "sources_with_gammas_near_energy", //Consolidation of the old sources_with_primary_gammas_* pair
    // These are always included, regardless of INCLUDE_NOTES_AND_ASSOCIATED_SRCS_WITH_SRC_INFO
    //"sources_associated_with_source", //This info now included in "source_info" call
    //"analyst_notes_for_source",       //This info now included in "source_info" call
    "source_info",
    "nuclide_decay_chain",
    "get_automated_id_results",
    "get_loaded_spectra",
    //"add_analysis_peaks_for_source", // Temporarily commenting out until we get this implementation right
    "get_counts_in_energy_range",
    "get_expected_fwhm",
    "currie_mda_calc",
    "source_photons",
    "photopeak_detection_efficiency",
    "get_materials",
    "get_material_info",
    "available_detector_efficiency_functions",
    "load_detector_efficiency_function",
    "detector_efficiency_function_info",
    "search_sources_by_energy",
    "decay_calculator",
    "create_peak_checkpoint",
    "restore_peaks_to_checkpoint",
    "fit_energy_calibration",
    "save_energy_cal_checkpoint",
    "restore_energy_cal_checkpoint"
  };

  // Check that all expected tools are present
  for( const std::string &toolName : expectedTools )
  {
    const SharedTool* tool = registry.getTool(toolName);
    BOOST_REQUIRE_MESSAGE( tool != nullptr, "Tool '" + toolName + "' not found in registry" );

    // Check that tool has a name
    BOOST_CHECK_EQUAL( tool->name, toolName );

    // Check that tool has a description
    BOOST_CHECK_MESSAGE( !tool->description.empty(), "Tool '" + toolName + "' has no description" );

    // Check that tool has a parameters schema (non-null; empty object {} is valid for no-parameter tools)
    BOOST_CHECK_MESSAGE( !tool->parameters_schema.is_null(),
                        "Tool '" + toolName + "' has no parameters schema" );

    // Check that tool has an executor - either the synchronous one, or an async executor for
    //  tools too slow for the GUI thread (e.g. add_analysis_peak).
    BOOST_CHECK_MESSAGE( (tool->executor != nullptr) || (tool->asyncExecutor != nullptr),
                        "Tool '" + toolName + "' has no executor (sync or async)" );
  }

  // Check for unexpected tools (excluding invoke_ tools which are dynamically created)
  for( const auto &[toolName, tool] : tools )
  {
    // Skip invoke_ tools
    if( toolName.find("invoke_") == 0 )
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
    BOOST_WARN_MESSAGE( found, "Unexpected tool '" + toolName + "' found in registry" );
  }

  cout << "Successfully validated " << expectedTools.size() << " tools from XML configuration" << endl;
}


namespace
{
  /** Whether `text` contains `word` with no identifier character (alphanumeric or '_') on either
   side - so e.g. "activity" does not match within "activity_type". */
  bool mentions_word( const std::string &text, const std::string &word )
  {
    const auto is_ident = []( const char c ){ return std::isalnum( static_cast<unsigned char>(c) ) || (c == '_'); };
    for( size_t pos = text.find( word ); pos != std::string::npos; pos = text.find( word, pos + 1 ) )
    {
      const size_t end = pos + word.size();
      if( (pos == 0 || !is_ident( text[pos - 1] )) && (end >= text.size() || !is_ident( text[end] )) )
        return true;
    }
    return false;
  }//mentions_word(...)


  /** Adds the property names in `schema["required"]`, and recursively in any `oneOf`/`anyOf`/
   `allOf`/`not` sub-schemas, to `names`. */
  void collect_required_names( const json &schema, std::set<std::string> &names )
  {
    if( !schema.is_object() )
      return;

    if( schema.contains("required") && schema["required"].is_array() )
    {
      for( const json &n : schema["required"] )
        names.insert( n.get<std::string>() );
    }

    for( const char *key : { "oneOf", "anyOf", "allOf" } )
    {
      if( schema.contains(key) && schema[key].is_array() )
      {
        for( const json &sub : schema[key] )
          collect_required_names( sub, names );
      }
    }

    if( schema.contains("not") )
      collect_required_names( schema["not"], names );
  }//collect_required_names(...)


  /** For each `if`/`then` rule in `rules` (and nested `then.allOf` rules), checks that every
   property the `then` constrains has the condition described in text: either the constrained
   property's description mentions a triggering value/property of the `if`, or a triggering
   property's description mentions the constrained property. */
  void check_rules_described( const std::string &toolName, const json &properties, const json &rules )
  {
    for( const json &rule : rules )
    {
      if( !rule.is_object() || !rule.contains("if") || !rule.contains("then") )
        continue;

      const json &cond = rule["if"];
      const json &then = rule["then"];

      // Triggers: `const`/`enum` string values in `if.properties`, and property names that `if`
      //  requires to be present.
      std::set<std::string> trigger_terms, trigger_props;
      if( cond.contains("properties") )
      {
        for( const auto &[prop, constraint] : cond["properties"].items() )
        {
          trigger_props.insert( prop );
          if( constraint.contains("const") && constraint["const"].is_string() )
            trigger_terms.insert( constraint["const"].get<std::string>() );
          if( constraint.contains("enum") )
          {
            for( const json &v : constraint["enum"] )
              if( v.is_string() )
                trigger_terms.insert( v.get<std::string>() );
          }
        }
      }//if( cond.contains("properties") )

      // A required property is itself the trigger only if its value isn't also constrained (e.g.,
      //  for `source_type` required to be `Intrinsic`, the description must mention `Intrinsic`).
      const std::set<std::string> value_constrained = trigger_props;
      std::set<std::string> required_in_if;
      collect_required_names( cond, required_in_if );
      for( const std::string &prop : required_in_if )
      {
        trigger_props.insert( prop );
        if( !value_constrained.count( prop ) )
          trigger_terms.insert( prop );
      }

      // Targets: properties the `then` requires, forbids, or restricts.
      std::set<std::string> targets;
      collect_required_names( then, targets );
      if( then.contains("properties") )
      {
        for( const auto &[prop, constraint] : then["properties"].items() )
          targets.insert( prop );
      }

      for( const std::string &target : targets )
      {
        if( trigger_props.count( target ) )
          continue;

        BOOST_REQUIRE_MESSAGE( properties.contains( target ),
                              "Tool '" + toolName + "': conditional schema references unknown property '" + target + "'" );
        const std::string target_desc = properties[target].value( "description", "" );

        bool described = false;
        for( const std::string &term : trigger_terms )
        {
          described = described || mentions_word( target_desc, term );

          for( const std::string &prop : trigger_props )
          {
            const std::string prop_desc = properties.contains( prop ) ? properties[prop].value( "description", "" ) : "";
            described = described || (mentions_word( prop_desc, target ) && mentions_word( prop_desc, term ));
          }
        }

        std::string trigger_list;
        for( const std::string &term : trigger_terms )
          trigger_list += (trigger_list.empty() ? "" : "|") + term;

        BOOST_CHECK_MESSAGE( described, "Tool '" + toolName + "': rule '" + trigger_list + " -> " + target
                            + "' is not described in property text" );
      }//for( const std::string &target : targets )

      if( then.contains("allOf") )
        check_rules_described( toolName, properties, then["allOf"] );
    }//for( const json &rule : rules )
  }//check_rules_described(...)
}//namespace


// Conditional (if/then) rules at the top level of a tool's schema are stripped for the Anthropic API
//  (see strip_top_level_schema_combinators), so those models rely on the property descriptions -
//  check every such rule is also stated in the text, and that the stripped schema is acceptable.
BOOST_AUTO_TEST_CASE( test_toolSchemaConditionsDescribedInText )
{
  InterSpecTestFixture fixture;
  const LlmTools::ToolRegistry &registry = fixture.llmToolRegistry();

  size_t num_tools_with_rules = 0;
  for( const auto &[toolName, tool] : registry.getTools() )
  {
    const json &schema = tool.parameters_schema;
    BOOST_REQUIRE_MESSAGE( schema.is_object(), "Tool '" + toolName + "' parameters schema is not an object" );

    const json stripped = strip_top_level_schema_combinators( schema );
    for( const char *key : { "oneOf", "anyOf", "allOf", "not", "if", "then", "else" } )
      BOOST_CHECK_MESSAGE( !stripped.contains(key), "Tool '" + toolName + "': stripped schema still has '" + key + "'" );
    BOOST_CHECK_MESSAGE( schema.empty() || (stripped.value("type", "") == "object"),
                        "Tool '" + toolName + "': schema is not of type 'object'" );

    const json properties = schema.value( "properties", json::object() );
    bool has_rules = false;
    for( const char *key : { "allOf", "anyOf", "oneOf" } )
    {
      if( schema.contains(key) && schema[key].is_array() )
      {
        has_rules = true;
        check_rules_described( toolName, properties, schema[key] );
      }
    }

    // A bare top-level if/then (not wrapped in allOf)
    if( schema.contains("if") && schema.contains("then") )
    {
      has_rules = true;
      check_rules_described( toolName, properties, json::array( { json{ {"if", schema["if"]}, {"then", schema["then"]} } } ) );
    }

    num_tools_with_rules += has_rules;
  }//for( const auto &[toolName, tool] : registry.getTools() )

  // No tool should need them: they are not accepted by all providers, so go in the description instead.
  BOOST_CHECK_EQUAL( num_tools_with_rules, 0 );
}//test_toolSchemaConditionsDescribedInText


// Activity/Shielding Fit Tool Tests
BOOST_AUTO_TEST_CASE( test_agentsLoadedFromXml )
{
  // Load configuration
  std::shared_ptr<const LlmConfig> llmConfig = LlmConfig::load();
  BOOST_REQUIRE( llmConfig );

  // Check that agents were loaded
  BOOST_REQUIRE_MESSAGE( !llmConfig->agents.empty(), "No agents loaded from XML" );

  // Expected agents: one per data/llm_agent_*.xml file shipped with the app.
  const std::set<std::string> expectedAgents = { "MainAgent", "NuclideId", "ActivityFit", "Isotopics",
    "KnowledgeBase", "EnergyCalibration", "InSitu", "SpectrumTimeHistory" };

  // The agents that can do nothing useful without a foreground spectrum (RequiresForeground="true")
  const std::set<std::string> foregroundAgents = { "NuclideId", "ActivityFit", "Isotopics",
    "EnergyCalibration", "InSitu", "SpectrumTimeHistory" };

  cout << "Loaded " << llmConfig->agents.size() << " agents from XML configuration:" << endl;

  std::set<std::string> foundAgents;
  for( const LlmConfig::AgentConfig &agent : llmConfig->agents )
  {
    cout << "  - " << agent.name << " (type: " << static_cast<int>(agent.type) << ")" << endl;
    cout << "    System prompt length: " << agent.systemPrompt.length() << " characters" << endl;

    // Check that agent has a non-empty name
    BOOST_CHECK_MESSAGE( !agent.name.empty(), "Agent has empty name" );

    // Check that agent has a non-empty system prompt
    BOOST_CHECK_MESSAGE( !agent.systemPrompt.empty(),
                        "Agent '" << agent.name << "' has empty system prompt" );

    // Check that system prompt is substantial (at least 100 characters)
    BOOST_CHECK_MESSAGE( agent.systemPrompt.length() >= 100,
                        "Agent '" << agent.name << "' has suspiciously short system prompt: "
                        << agent.systemPrompt.length() << " chars" );

    BOOST_CHECK_MESSAGE( agent.requiresForeground == (foregroundAgents.count(agent.name) > 0),
                        "Agent '" << agent.name << "' has unexpected requiresForeground="
                        << agent.requiresForeground );

    foundAgents.insert( agent.name );
  }

  // Verify we got all expected agents
  BOOST_CHECK_EQUAL( foundAgents.size(), expectedAgents.size() );

  for( const std::string &expectedName : expectedAgents )
  {
    BOOST_CHECK_MESSAGE( foundAgents.count(expectedName) > 0,
                        "Expected agent '" << expectedName << "' not found in loaded agents" );
  }

  // Check for unexpected agents
  for( const std::string &foundName : foundAgents )
  {
    if( expectedAgents.count(foundName) == 0 )
    {
      cout << "WARNING: Unexpected agent found: " << foundName << endl;
    }
  }

  cout << "Successfully validated " << expectedAgents.size() << " agents from XML configuration" << endl;
}


BOOST_AUTO_TEST_CASE( test_agentRequiresForegroundAttribute )
{
  InterSpecTestFixture fixture;
  InterSpec * const interspec = fixture.m_interspec;
  BOOST_REQUIRE( interspec );

  // Parsing: the attribute is optional (defaults to false), so customized agent files without it still load
  const vector<pair<string,bool>> attrib_cases = {
    { "", false },
    { " RequiresForeground=\"1\"", true },
    { " RequiresForeground=\"true\"", true },
    { " RequiresForeground=\"false\"", false }
  };

  for( const pair<string,bool> &attrib_case : attrib_cases )
  {
    const string xml = "<AgentDefinitions version=\"0\">\n"
      "  <Agent name=\"NuclideId\"" + attrib_case.first + ">\n"
      "    <Description>Test agent</Description>\n"
      "    <SystemPrompt><![CDATA[Test prompt]]></SystemPrompt>\n"
      "  </Agent>\n"
      "</AgentDefinitions>\n";

    const string filename = SpecUtils::temp_file_name( "test_agent_requires_fore", SpecUtils::temp_dir() );
    {
      ofstream outfile( filename.c_str(), ios::out | ios::binary );
      BOOST_REQUIRE( outfile.is_open() );
      outfile << xml;
    }

    vector<LlmConfig::AgentConfig> agents;
    BOOST_CHECK_NO_THROW( agents = LlmConfig::loadAgentsFromFile( filename ) );
    SpecUtils::remove_file( filename );

    BOOST_REQUIRE_EQUAL( agents.size(), 1 );
    BOOST_CHECK_MESSAGE( agents[0].requiresForeground == attrib_case.second,
                         "Attribute '" << attrib_case.first << "' gave requiresForeground="
                         << agents[0].requiresForeground );
  }//for( const pair<string,bool> &attrib_case : attrib_cases )

  // Prerequisite check: the fixture loads a foreground, so nothing should be refused
  LlmToolGui * const llm_gui = interspec->currentLlmTool();
  BOOST_REQUIRE( llm_gui );
  LlmInterface * const llm_interface = llm_gui->llmInterface();
  BOOST_REQUIRE( llm_interface );

  BOOST_REQUIRE( interspec->measurment( SpecUtils::SpectrumType::Foreground ) );
  BOOST_CHECK( !llm_interface->subAgentPrerequisiteError( AgentType::NuclideId ) );
  BOOST_CHECK( !llm_interface->subAgentPrerequisiteError( AgentType::KnowledgeBase ) );

  // With no foreground, only agents marked RequiresForeground are refused
  interspec->setSpectrum( nullptr, {}, SpecUtils::SpectrumType::Foreground, {} );
  BOOST_REQUIRE( !interspec->measurment( SpecUtils::SpectrumType::Foreground ) );

  const std::optional<std::string> nuc_id_error = llm_interface->subAgentPrerequisiteError( AgentType::NuclideId );
  BOOST_REQUIRE( nuc_id_error.has_value() );
  BOOST_CHECK( nuc_id_error->find( "NuclideId" ) != string::npos );
  BOOST_CHECK( nuc_id_error->find( "foreground" ) != string::npos );

  BOOST_CHECK( llm_interface->subAgentPrerequisiteError( AgentType::ActivityFit ).has_value() );
  BOOST_CHECK( !llm_interface->subAgentPrerequisiteError( AgentType::KnowledgeBase ) );
}//BOOST_AUTO_TEST_CASE( test_agentRequiresForegroundAttribute )


// ============================================================================
// State Machine Tests
// ============================================================================

BOOST_AUTO_TEST_CASE( test_StateMachineBasicFunctionality )
{
  // Load configuration with state machine (Isotopics agent)
  std::shared_ptr<const LlmConfig> llmConfig = LlmConfig::load();
  BOOST_REQUIRE( llmConfig );

  // NuclideId should now also have a state machine
  const LlmConfig::AgentConfig *nuclideIdAgent = nullptr;
  for( const LlmConfig::AgentConfig &agent : llmConfig->agents )
  {
    if( agent.name == "NuclideId" )
    {
      nuclideIdAgent = &agent;
      break;
    }
  }
  BOOST_REQUIRE_MESSAGE( nuclideIdAgent != nullptr, "NuclideId agent not found in configuration" );
  BOOST_REQUIRE_MESSAGE( nuclideIdAgent->state_machine != nullptr, "NuclideId agent should have a state machine" );
  BOOST_CHECK_EQUAL( nuclideIdAgent->state_machine->getInitialState(), "ASSESS" );

  // Find the Isotopics agent which has a state machine
  const LlmConfig::AgentConfig *isotopicsAgent = nullptr;
  for( const LlmConfig::AgentConfig &agent : llmConfig->agents )
  {
    if( agent.name == "Isotopics" )
    {
      isotopicsAgent = &agent;
      break;
    }
  }

  BOOST_REQUIRE_MESSAGE( isotopicsAgent != nullptr, "Isotopics agent not found in configuration" );
  BOOST_REQUIRE_MESSAGE( isotopicsAgent->state_machine != nullptr, "Isotopics agent should have a state machine" );

  AgentStateMachine *sm = isotopicsAgent->state_machine.get();

  // Test initial state
  BOOST_CHECK_EQUAL( sm->getInitialState(), "ANALYZE_REQUEST" );
  BOOST_CHECK_EQUAL( sm->getCurrentState(), "ANALYZE_REQUEST" );

  // Test state definition retrieval
  const AgentStateMachine::StateDefinition &initialState = sm->getStateDefinition( "ANALYZE_REQUEST" );
  BOOST_CHECK_EQUAL( initialState.name, "ANALYZE_REQUEST" );
  BOOST_CHECK( !initialState.description.empty() );
  BOOST_CHECK( !initialState.prompt_guidance.empty() );
  BOOST_CHECK( !initialState.is_final );

  // Verify allowed transitions are populated (this was the bug we fixed)
  BOOST_CHECK_MESSAGE( !initialState.allowed_transitions.empty(),
                      "ANALYZE_REQUEST state should have allowed transitions" );
  BOOST_CHECK_EQUAL( initialState.allowed_transitions.size(), 1 );
  BOOST_CHECK_EQUAL( initialState.allowed_transitions[0], "SELECT_CONFIGURATION" );

  // Verify required tools are populated
  BOOST_CHECK_MESSAGE( !initialState.suggested_tools.empty(),
                      "ANALYZE_REQUEST state should have required tools" );
  BOOST_CHECK_EQUAL( initialState.suggested_tools.size(), 2 );

  cout << "Initial state validated: " << initialState.name << endl;
  cout << "  Allowed transitions: " << initialState.allowed_transitions.size() << endl;
  cout << "  Suggested tools: " << initialState.suggested_tools.size() << endl;
}

BOOST_AUTO_TEST_CASE( test_StateMachineTransitions )
{
  std::shared_ptr<const LlmConfig> llmConfig = LlmConfig::load();
  BOOST_REQUIRE( llmConfig );

  // Get a copy of the state machine to test transitions
  const LlmConfig::AgentConfig *isotopicsAgent = nullptr;
  for( const LlmConfig::AgentConfig &agent : llmConfig->agents )
  {
    if( agent.name == "Isotopics" )
    {
      isotopicsAgent = &agent;
      break;
    }
  }

  BOOST_REQUIRE( isotopicsAgent != nullptr );
  BOOST_REQUIRE( isotopicsAgent->state_machine != nullptr );

  // Create a copy for testing (to avoid modifying the original)
  std::shared_ptr<AgentStateMachine> sm = isotopicsAgent->state_machine->copy();
  BOOST_REQUIRE( sm );

  // Test valid transition
  BOOST_CHECK( sm->canTransitionTo( "SELECT_CONFIGURATION" ) );
  BOOST_REQUIRE_NO_THROW( sm->transitionTo( "SELECT_CONFIGURATION" ) );
  BOOST_CHECK_EQUAL( sm->getCurrentState(), "SELECT_CONFIGURATION" );

  // Test invalid transition (should be allowed but warned about - soft enforcement)
  BOOST_CHECK( !sm->canTransitionTo( "FINALIZE_RESULTS" ) );

  // Test transition to VALIDATE_CONFIGURATION
  BOOST_CHECK( sm->canTransitionTo( "VALIDATE_CONFIGURATION" ) );
  sm->transitionTo( "VALIDATE_CONFIGURATION" );
  BOOST_CHECK_EQUAL( sm->getCurrentState(), "VALIDATE_CONFIGURATION" );

  // Verify allowed transitions from current state
  std::vector<std::string> allowedTransitions = sm->getAllowedTransitions();
  BOOST_CHECK_EQUAL( allowedTransitions.size(), 2 );
  BOOST_CHECK( std::find( allowedTransitions.begin(), allowedTransitions.end(), "CHECK_INTERFERENCE" ) != allowedTransitions.end() );
  BOOST_CHECK( std::find( allowedTransitions.begin(), allowedTransitions.end(), "SELECT_CONFIGURATION" ) != allowedTransitions.end() );

  // Test reset
  sm->reset();
  BOOST_CHECK_EQUAL( sm->getCurrentState(), sm->getInitialState() );

  cout << "State machine transitions validated" << endl;
}

BOOST_AUTO_TEST_CASE( test_StateMachineFinalState )
{
  std::shared_ptr<const LlmConfig> llmConfig = LlmConfig::load();
  BOOST_REQUIRE( llmConfig );

  const LlmConfig::AgentConfig *isotopicsAgent = nullptr;
  for( const LlmConfig::AgentConfig &agent : llmConfig->agents )
  {
    if( agent.name == "Isotopics" )
    {
      isotopicsAgent = &agent;
      break;
    }
  }

  BOOST_REQUIRE( isotopicsAgent != nullptr );
  BOOST_REQUIRE( isotopicsAgent->state_machine != nullptr );

  AgentStateMachine *sm = isotopicsAgent->state_machine.get();

  // Check that FINALIZE_RESULTS is a final state
  BOOST_CHECK( sm->hasState( "FINALIZE_RESULTS" ) );
  BOOST_CHECK( sm->isFinalState( "FINALIZE_RESULTS" ) );

  const AgentStateMachine::StateDefinition &finalState = sm->getStateDefinition( "FINALIZE_RESULTS" );
  BOOST_CHECK( finalState.is_final );
  BOOST_CHECK( finalState.allowed_transitions.empty() ); // Final states should have no outgoing transitions

  // Check that non-final states are not marked as final
  BOOST_CHECK( !sm->isFinalState( "ANALYZE_REQUEST" ) );
  BOOST_CHECK( !sm->isFinalState( "SELECT_CONFIGURATION" ) );

  cout << "Final state validation passed" << endl;
}

BOOST_AUTO_TEST_CASE( test_StateMachineAllStates )
{
  std::shared_ptr<const LlmConfig> llmConfig = LlmConfig::load();
  BOOST_REQUIRE( llmConfig );

  const LlmConfig::AgentConfig *isotopicsAgent = nullptr;
  for( const LlmConfig::AgentConfig &agent : llmConfig->agents )
  {
    if( agent.name == "Isotopics" )
    {
      isotopicsAgent = &agent;
      break;
    }
  }

  BOOST_REQUIRE( isotopicsAgent != nullptr );
  BOOST_REQUIRE( isotopicsAgent->state_machine != nullptr );

  AgentStateMachine *sm = isotopicsAgent->state_machine.get();

  // Expected states for Isotopics workflow
  std::vector<std::string> expectedStates = {
    "ANALYZE_REQUEST",
    "SELECT_CONFIGURATION",
    "VALIDATE_CONFIGURATION",
    "CHECK_INTERFERENCE",
    "EXECUTE_CALCULATION",
    "EVALUATE_RESULTS",
    "FINALIZE_RESULTS"
  };

  // Verify all expected states exist
  for( const std::string &stateName : expectedStates )
  {
    BOOST_CHECK_MESSAGE( sm->hasState( stateName ),
                        "State '" + stateName + "' should exist in Isotopics state machine" );

    if( sm->hasState( stateName ) )
    {
      const AgentStateMachine::StateDefinition &state = sm->getStateDefinition( stateName );

      // Every state should have a description and guidance
      BOOST_CHECK_MESSAGE( !state.description.empty(),
                          "State '" + stateName + "' should have a description" );
      BOOST_CHECK_MESSAGE( !state.prompt_guidance.empty(),
                          "State '" + stateName + "' should have prompt guidance" );

      // Non-final states should have transitions
      if( !state.is_final )
      {
        BOOST_CHECK_MESSAGE( !state.allowed_transitions.empty(),
                            "Non-final state '" + stateName + "' should have allowed transitions" );
      }

      cout << "  State: " << stateName
           << ", Transitions: " << state.allowed_transitions.size()
           << ", Tools: " << state.suggested_tools.size()
           << ", Final: " << (state.is_final ? "yes" : "no") << endl;
    }
  }

  cout << "All " << expectedStates.size() << " states validated" << endl;
}

BOOST_AUTO_TEST_CASE( test_StateMachinePromptGuidance )
{
  std::shared_ptr<const LlmConfig> llmConfig = LlmConfig::load();
  BOOST_REQUIRE( llmConfig );

  const LlmConfig::AgentConfig *isotopicsAgent = nullptr;
  for( const LlmConfig::AgentConfig &agent : llmConfig->agents )
  {
    if( agent.name == "Isotopics" )
    {
      isotopicsAgent = &agent;
      break;
    }
  }

  BOOST_REQUIRE( isotopicsAgent != nullptr );
  BOOST_REQUIRE( isotopicsAgent->state_machine != nullptr );

  std::shared_ptr<AgentStateMachine> sm = isotopicsAgent->state_machine->copy();
  BOOST_REQUIRE( sm );

  // Test getting guidance for current state
  std::string initialGuidance = sm->getPromptGuidanceForCurrentState();
  BOOST_CHECK( !initialGuidance.empty() );
  BOOST_CHECK( initialGuidance.find( "spectrum" ) != std::string::npos ||
               initialGuidance.find( "request" ) != std::string::npos );

  // Transition to another state and check guidance changes
  sm->transitionTo( "SELECT_CONFIGURATION" );
  std::string configGuidance = sm->getPromptGuidanceForCurrentState();
  BOOST_CHECK( !configGuidance.empty() );
  BOOST_CHECK( configGuidance != initialGuidance ); // Guidance should be different
  BOOST_CHECK( configGuidance.find( "preset" ) != std::string::npos ||
               configGuidance.find( "configuration" ) != std::string::npos );

  cout << "Prompt guidance validation passed" << endl;
}

BOOST_AUTO_TEST_CASE( test_StateMachineEdgeCases )
{
  std::shared_ptr<const LlmConfig> llmConfig = LlmConfig::load();
  BOOST_REQUIRE( llmConfig );

  const LlmConfig::AgentConfig *isotopicsAgent = nullptr;
  for( const LlmConfig::AgentConfig &agent : llmConfig->agents )
  {
    if( agent.name == "Isotopics" )
    {
      isotopicsAgent = &agent;
      break;
    }
  }

  BOOST_REQUIRE( isotopicsAgent != nullptr );
  BOOST_REQUIRE( isotopicsAgent->state_machine != nullptr );

  AgentStateMachine *sm = isotopicsAgent->state_machine.get();

  // Test non-existent state
  BOOST_CHECK( !sm->hasState( "NONEXISTENT_STATE" ) );
  BOOST_CHECK_THROW( sm->getStateDefinition( "NONEXISTENT_STATE" ), std::exception );

  // Test invalid transition
  std::shared_ptr<AgentStateMachine> smCopy = sm->copy();
  BOOST_CHECK( !smCopy->canTransitionTo( "NONEXISTENT_STATE" ) );
  BOOST_CHECK_THROW( smCopy->transitionTo( "NONEXISTENT_STATE" ), std::exception );

  // Test multiple resets
  smCopy->reset();
  std::string firstState = smCopy->getCurrentState();
  smCopy->reset();
  BOOST_CHECK_EQUAL( smCopy->getCurrentState(), firstState );

  // Test copy independence
  smCopy->transitionTo( "SELECT_CONFIGURATION" );
  BOOST_CHECK_EQUAL( smCopy->getCurrentState(), "SELECT_CONFIGURATION" );
  BOOST_CHECK_EQUAL( sm->getCurrentState(), "ANALYZE_REQUEST" ); // Original should be unchanged

  cout << "Edge case validation passed" << endl;
}


// ============================================================================
// Isotopics Tool Tests
// ============================================================================


// ============================================================================
// Currie MDA Calculation Tool Tests
// ============================================================================

BOOST_AUTO_TEST_CASE( test_executeCurrieMdaCalc_Basic )
{
  InterSpecTestFixture fixture;

  const LlmTools::ToolRegistry &registry = fixture.llmToolRegistry();

  // Test basic functionality without nuclide (backward compatibility)
  json params;
  params["energy"] = 661.7;  // Cs137 main gamma

  json result;
  BOOST_REQUIRE_NO_THROW( result = registry.executeTool("currie_mda_calc", params, fixture.m_interspec) );

  // Check basic result structure
  BOOST_CHECK( result.contains("gammaEnergy") );
  BOOST_CHECK( result.contains("roiLowerEnergy") );
  BOOST_CHECK( result.contains("roiUpperEnergy") );
  BOOST_CHECK( result.contains("decisionThreshold") );
  BOOST_CHECK( result.contains("detectionLimit") );
  BOOST_CHECK( result.contains("sourceCounts") );
  BOOST_CHECK( result.contains("peakPresentInData") );

  // Verify energy is correct
  BOOST_CHECK_CLOSE( result["gammaEnergy"].get<double>(), 661.7, 0.1 );

  // Should not have activity fields when nuclide not specified
  BOOST_CHECK( !result.contains("gammasPerBq") );
  BOOST_CHECK( !result.contains("observedActivity") );
}


BOOST_AUTO_TEST_CASE( test_executeCurrieMdaCalc_WithNuclideAndDistance )
{
  InterSpecTestFixture fixture;

  const LlmTools::ToolRegistry &registry = fixture.llmToolRegistry();

  // First load a detector (required for activity calculation)
  json available_result;
  BOOST_REQUIRE_NO_THROW( available_result = registry.executeTool("available_detector_efficiency_functions", json::object(), fixture.m_interspec) );

  if( available_result["detectors"].empty() )
  {
    BOOST_TEST_MESSAGE( "No detectors available to test activity calculation" );
    return;
  }

  // Load a detector
  // Use a specific known-good DRF rather than detectors[0]: the first listed detector can be a
  //  "FLAT" relative-efficiency entry whose display name ("FLAT (1)") does not round-trip through
  //  load_detector_efficiency_function.  This ORTEC DRF is asserted present by
  //  test_executeAvailableDetectors and loads cleanly.
  const string detector_name = "ORTEC Detective-EX100_LANL_025cm (40%)";
  json load_params;
  load_params["identifier"] = detector_name;
  json load_result;
  BOOST_REQUIRE_NO_THROW( load_result = registry.executeTool("load_detector_efficiency_function", load_params, fixture.m_interspec) );

  // Test with nuclide and distance
  json params;
  params["energy"] = 661.7;  // Cs137 main gamma
  params["nuclide"] = "Cs137";
  params["distance"] = "25 cm";

  json result;
  try
  {
    BOOST_REQUIRE_NO_THROW( result = registry.executeTool("currie_mda_calc", params, fixture.m_interspec) );

    // Check that activity fields are present
    BOOST_CHECK( result.contains("gammasPerBq") );
    BOOST_CHECK( result.contains("branchRatio") );
    BOOST_CHECK( result.contains("decisionThresholdActivity") );
    BOOST_CHECK( result.contains("detectionLimitActivity") );

    // Verify gammasPerBq is positive
    const double gammas_per_bq = result["gammasPerBq"].get<double>();
    BOOST_CHECK_GT( gammas_per_bq, 0.0 );

    // Verify branch ratio is reasonable (Cs137 661.7 keV has ~0.85 branching ratio)
    const double br = result["branchRatio"].get<double>();
    BOOST_CHECK_GT( br, 0.5 );
    BOOST_CHECK_LT( br, 1.0 );

    // The detector efficiency uncertainty the limits used is reported, and the caller's own
    //  additional uncertainty (none here) is echoed separately from the combined total.
    BOOST_REQUIRE( result.contains("drfEffFracUncert") );
    BOOST_REQUIRE( result.contains("drfStatesOwnUncert") );
    BOOST_REQUIRE( result.contains("totalSystematicUncertainty") );
    BOOST_CHECK_EQUAL( result["additionalUncertainty"].get<double>(), 0.0 );
    BOOST_CHECK_CLOSE( result["totalSystematicUncertainty"].get<double>(),
                       result["drfEffFracUncert"].get<double>(), 0.5 );
  }
  catch( const std::exception &e )
  {
    // Expected if no foreground spectrum is loaded
    const string msg = e.what();
    BOOST_TEST_MESSAGE( "Cannot test activity calculation without foreground spectrum: " << msg );
    BOOST_CHECK( msg.find("No foreground spectrum loaded") != string::npos || 
                 msg.find("detector") != string::npos );
  }
}


BOOST_AUTO_TEST_CASE( test_executeCurrieMdaCalc_WithShieldingMaterial )
{
  InterSpecTestFixture fixture;

  const LlmTools::ToolRegistry &registry = fixture.llmToolRegistry();

  // Load a detector
  json available_result;
  BOOST_REQUIRE_NO_THROW( available_result = registry.executeTool("available_detector_efficiency_functions", json::object(), fixture.m_interspec) );

  if( available_result["detectors"].empty() )
  {
    BOOST_TEST_MESSAGE( "No detectors available to test shielding" );
    return;
  }

  // Use a specific known-good DRF rather than detectors[0]: the first listed detector can be a
  //  "FLAT" relative-efficiency entry whose display name ("FLAT (1)") does not round-trip through
  //  load_detector_efficiency_function.  This ORTEC DRF is asserted present by
  //  test_executeAvailableDetectors and loads cleanly.
  const string detector_name = "ORTEC Detective-EX100_LANL_025cm (40%)";
  json load_params;
  load_params["identifier"] = detector_name;
  BOOST_REQUIRE_NO_THROW( registry.executeTool("load_detector_efficiency_function", load_params, fixture.m_interspec) );

  // Test with Material/Thickness shielding
  json params;
  params["energy"] = 661.7;
  params["nuclide"] = "Cs137";
  params["distance"] = "25 cm";
  json shielding;
  shielding["Material"] = "Fe";
  shielding["Thickness"] = "1.0 cm";
  params["shielding"] = shielding;

  json result;
  try
  {
    BOOST_REQUIRE_NO_THROW( result = registry.executeTool("currie_mda_calc", params, fixture.m_interspec) );

    // Check that shielding transmission is present and reasonable
    BOOST_CHECK( result.contains("shieldingTransmission") );
    const double shield_trans = result["shieldingTransmission"].get<double>();
    BOOST_CHECK_GT( shield_trans, 0.0 );
    BOOST_CHECK_LE( shield_trans, 1.0 );
  }
  catch( const std::exception &e )
  {
    const string msg = e.what();
    BOOST_TEST_MESSAGE( "Cannot test shielding without foreground spectrum: " << msg );
  }
}


BOOST_AUTO_TEST_CASE( test_executeCurrieMdaCalc_WithShieldingANAD )
{
  InterSpecTestFixture fixture;

  const LlmTools::ToolRegistry &registry = fixture.llmToolRegistry();

  // Load a detector
  json available_result;
  BOOST_REQUIRE_NO_THROW( available_result = registry.executeTool("available_detector_efficiency_functions", json::object(), fixture.m_interspec) );

  if( available_result["detectors"].empty() )
  {
    BOOST_TEST_MESSAGE( "No detectors available to test AN/AD shielding" );
    return;
  }

  // Use a specific known-good DRF rather than detectors[0]: the first listed detector can be a
  //  "FLAT" relative-efficiency entry whose display name ("FLAT (1)") does not round-trip through
  //  load_detector_efficiency_function.  This ORTEC DRF is asserted present by
  //  test_executeAvailableDetectors and loads cleanly.
  const string detector_name = "ORTEC Detective-EX100_LANL_025cm (40%)";
  json load_params;
  load_params["identifier"] = detector_name;
  BOOST_REQUIRE_NO_THROW( registry.executeTool("load_detector_efficiency_function", load_params, fixture.m_interspec) );

  // Test with AN/AD shielding format
  json params;
  params["energy"] = 661.7;
  params["nuclide"] = "Cs137";
  params["distance"] = "25 cm";
  json shielding;
  shielding["AN"] = 26.0;  // Iron atomic number
  shielding["AD"] = 7.87;  // Iron density in g/cm² for 1 cm thickness
  params["shielding"] = shielding;

  json result;
  try
  {
    BOOST_REQUIRE_NO_THROW( result = registry.executeTool("currie_mda_calc", params, fixture.m_interspec) );

    // Check that shielding transmission is present
    BOOST_CHECK( result.contains("shieldingTransmission") );
    const double shield_trans = result["shieldingTransmission"].get<double>();
    BOOST_CHECK_GT( shield_trans, 0.0 );
    BOOST_CHECK_LE( shield_trans, 1.0 );
  }
  catch( const std::exception &e )
  {
    const string msg = e.what();
    BOOST_TEST_MESSAGE( "Cannot test AN/AD shielding without foreground spectrum: " << msg );
  }
}


BOOST_AUTO_TEST_CASE( test_executeCurrieMdaCalc_WithAssertBackgroundSpectrum )
{
  InterSpecTestFixture fixture;

  const LlmTools::ToolRegistry &registry = fixture.llmToolRegistry();

  // Test with assertBackgroundSpectrum=true
  json params;
  params["energy"] = 661.7;
  params["assertBackgroundSpectrum"] = true;

  json result;
  BOOST_REQUIRE_NO_THROW( result = registry.executeTool("currie_mda_calc", params, fixture.m_interspec) );

  // When assertBackgroundSpectrum is true, side channels should be 0
  BOOST_CHECK_EQUAL( result["numLowerSideChannels"].get<int>(), 0 );
  BOOST_CHECK_EQUAL( result["numUpperSideChannels"].get<int>(), 0 );
}


BOOST_AUTO_TEST_CASE( test_executeCurrieMdaCalc_ErrorCases )
{
  InterSpecTestFixture fixture;

  const LlmTools::ToolRegistry &registry = fixture.llmToolRegistry();

  // Test with invalid nuclide
  json params;
  params["energy"] = 661.7;
  params["nuclide"] = "InvalidNuclide123";
  params["distance"] = "25 cm";

  BOOST_CHECK_THROW( registry.executeTool("currie_mda_calc", params, fixture.m_interspec), std::runtime_error );

  // Test with invalid distance
  params["nuclide"] = "Cs137";
  params["distance"] = "invalid distance string";

  BOOST_CHECK_THROW( registry.executeTool("currie_mda_calc", params, fixture.m_interspec), std::runtime_error );

  // Test with invalid shielding format (both Material and AN)
  params["distance"] = "25 cm";
  json shielding;
  shielding["Material"] = "Fe";
  shielding["Thickness"] = "1.0 cm";
  shielding["AN"] = 26.0;  // Should not have both
  params["shielding"] = shielding;

  BOOST_CHECK_THROW( registry.executeTool("currie_mda_calc", params, fixture.m_interspec), std::runtime_error );

  // Test with invalid material
  shielding = json::object();
  shielding["Material"] = "NonexistentMaterial123";
  shielding["Thickness"] = "1.0 cm";
  params["shielding"] = shielding;

  BOOST_CHECK_THROW( registry.executeTool("currie_mda_calc", params, fixture.m_interspec), std::runtime_error );
}


BOOST_AUTO_TEST_CASE( test_executeCurrieMdaCalc_WithAge )
{
  InterSpecTestFixture fixture;

  const LlmTools::ToolRegistry &registry = fixture.llmToolRegistry();

  // Load a detector
  json available_result;
  BOOST_REQUIRE_NO_THROW( available_result = registry.executeTool("available_detector_efficiency_functions", json::object(), fixture.m_interspec) );

  if( available_result["detectors"].empty() )
  {
    BOOST_TEST_MESSAGE( "No detectors available to test age parameter" );
    return;
  }

  // Use a specific known-good DRF rather than detectors[0]: the first listed detector can be a
  //  "FLAT" relative-efficiency entry whose display name ("FLAT (1)") does not round-trip through
  //  load_detector_efficiency_function.  This ORTEC DRF is asserted present by
  //  test_executeAvailableDetectors and loads cleanly.
  const string detector_name = "ORTEC Detective-EX100_LANL_025cm (40%)";
  json load_params;
  load_params["identifier"] = detector_name;
  BOOST_REQUIRE_NO_THROW( registry.executeTool("load_detector_efficiency_function", load_params, fixture.m_interspec) );

  // Test with age parameter
  json params;
  params["energy"] = 661.7;
  params["nuclide"] = "Cs137";
  params["distance"] = "25 cm";
  params["age"] = "1 year";

  json result;
  try
  {
    BOOST_REQUIRE_NO_THROW( result = registry.executeTool("currie_mda_calc", params, fixture.m_interspec) );

    // Should have activity fields
    BOOST_CHECK( result.contains("gammasPerBq") );
    BOOST_CHECK( result.contains("branchRatio") );
  }
  catch( const std::exception &e )
  {
    const string msg = e.what();
    BOOST_TEST_MESSAGE( "Cannot test age parameter without foreground spectrum: " << msg );
  }
}


// Dose Calculation Tests
BOOST_AUTO_TEST_CASE( test_executeCalculateDose_BasicNoShielding )
{
  InterSpecTestFixture fixture;

  const LlmTools::ToolRegistry &registry = fixture.llmToolRegistry();

  // Test Co60, 0.5 yr old, 100 µCi, 1m, no shielding
  // Expected: 115.42 µrem/hr (from DoseCalcWidget::runtime_sanity_checks)
  json params;
  params["nuclide"] = "Co60";
  params["activity"] = "100 uCi";
  params["distance"] = "1 m";
  params["age"] = "0.5 y";

  json result;
  BOOST_REQUIRE_NO_THROW( result = registry.executeTool("calculate_dose", params, fixture.m_interspec) );

  // Check that result contains expected fields
  BOOST_REQUIRE( result.contains("success") );
  BOOST_CHECK( result["success"].get<bool>() == true );
  BOOST_REQUIRE( result.contains("dose_rate_Sv_per_hr") );
  BOOST_REQUIRE( result.contains("dose_rate_si_str") );
  BOOST_REQUIRE( result.contains("dose_rate_REM_per_hr") );
  BOOST_REQUIRE( result.contains("dose_rate_REM_str") );
  BOOST_REQUIRE( result.contains("nuclide") );
  BOOST_REQUIRE( result.contains("distance") );
  BOOST_REQUIRE( result.contains("activity") );
  BOOST_REQUIRE( result.contains("age") );

  // Check numeric dose values
  const double dose_rem_hr = result["dose_rate_REM_per_hr"].get<double>();
  const string rem_hr_str = result["dose_rate_REM_str"].get<string>();

  // Expected is 115.42 µrem/hr, allow 2% tolerance
  BOOST_CHECK_CLOSE( dose_rem_hr, 115.42e-6, 2.0 );

  // Verify the formatted string is reasonable
  BOOST_CHECK( rem_hr_str.find("rem/hr") != string::npos || rem_hr_str.find("rem/h") != string::npos );

  BOOST_TEST_MESSAGE( "Co60 dose rate (no shielding): " << rem_hr_str << " (" << dose_rem_hr << " rem/hr)" );
}


BOOST_AUTO_TEST_CASE( test_executeCalculateDose_WithMaterialShielding )
{
  InterSpecTestFixture fixture;

  const LlmTools::ToolRegistry &registry = fixture.llmToolRegistry();

  // Test Cs137, 0.5 yr old, 100 µCi, 1m, with Fe shielding
  // Using thickness to achieve ~5 g/cm² (Fe density is ~7.87 g/cm³, so 0.636 cm ≈ 5 g/cm²)
  json params;
  params["nuclide"] = "Cs137";
  params["activity"] = "100 uCi";
  params["distance"] = "1 m";
  //params["age"] = "0.5 y"; //Use default age
  params["material"] = "Fe";
  params["thickness"] = "0.636 cm";

  json result;
  BOOST_REQUIRE_NO_THROW( result = registry.executeTool("calculate_dose", params, fixture.m_interspec) );

  BOOST_REQUIRE( result.contains("success") );
  BOOST_CHECK( result["success"].get<bool>() == true );
  BOOST_REQUIRE( result.contains("shielding") );

  // Check dose values
  BOOST_REQUIRE( result.contains("dose_rate_REM_per_hr") );
  BOOST_REQUIRE( result.contains("dose_rate_Sv_per_hr") );

  const double dose_rem_hr = result["dose_rate_REM_per_hr"].get<double>();
  const double dose_sv_hr = result["dose_rate_Sv_per_hr"].get<double>();

  // Expected dose for Cs137, 100 µCi, 1m, 5 g/cm² Fe shielding, 25.19 µrem/hr
  const double expected_rem_hr = 25.19e-6;  // rem/hr
  BOOST_CHECK_CLOSE( dose_rem_hr, expected_rem_hr, 2.0 );

  // Check shielding info
  const json &shielding = result["shielding"];
  BOOST_REQUIRE( shielding.contains("arealDensity_g_cm2") );
  BOOST_REQUIRE( shielding.contains("atomicNumber") );

  const double ad = shielding["arealDensity_g_cm2"].get<double>();
  const double an = shielding["atomicNumber"].get<double>();

  // Check areal density is close to 5 g/cm² (within 10% tolerance)
  BOOST_CHECK_CLOSE( ad, 5.0, 10.0 );

  // Check atomic number is close to 26 (iron)
  BOOST_CHECK_CLOSE( an, 26.0, 1.0 );

  BOOST_TEST_MESSAGE( "Cs137 with Fe shielding: " << result["dose_rate_REM_str"].get<string>() );
  BOOST_TEST_MESSAGE( "  Areal density: " << ad << " g/cm²" );
  BOOST_TEST_MESSAGE( "  Atomic number: " << an );
}


BOOST_AUTO_TEST_CASE( test_executeCalculateDose_WithArealDensityShielding )
{
  InterSpecTestFixture fixture;

  const LlmTools::ToolRegistry &registry = fixture.llmToolRegistry();

  // Test Cs137 with direct areal density/atomic number specification
  json params;
  params["nuclide"] = "Cs137";
  params["activity"] = "100 uCi";
  params["distance"] = "100 cm";
  // params["age"] = "0.5 y";  //Use the default age
  params["arealDensity"] = 5.0;  // g/cm²
  params["atomicNumber"] = 26.0;  // Iron

  json result;
  BOOST_REQUIRE_NO_THROW( result = registry.executeTool("calculate_dose", params, fixture.m_interspec) );

  BOOST_REQUIRE( result.contains("success") );
  BOOST_CHECK( result["success"].get<bool>() == true );
  BOOST_REQUIRE( result.contains("shielding") );

  const json &shielding = result["shielding"];
  BOOST_CHECK_CLOSE( shielding["arealDensity_g_cm2"].get<double>(), 5.0, 0.1 );
  BOOST_CHECK_CLOSE( shielding["atomicNumber"].get<double>(), 26.0, 0.1 );

  // Check dose values
  BOOST_REQUIRE( result.contains("dose_rate_REM_per_hr") );
  BOOST_REQUIRE( result.contains("dose_rate_Sv_per_hr") );

  const double dose_rem_hr = result["dose_rate_REM_per_hr"].get<double>();
  const double dose_sv_hr = result["dose_rate_Sv_per_hr"].get<double>();

  // Expected dose for Cs137, 100 µCi, 1m, 5 g/cm² Fe shielding, default age: 25.19 µrem/hr
  const double expected_rem_hr = 25.19e-6;  // rem/hr
  BOOST_CHECK_CLOSE( dose_rem_hr, expected_rem_hr, 2.0 );

  BOOST_TEST_MESSAGE( "Cs137 with AD/AN shielding: " << result["dose_rate_REM_str"].get<string>() );
}


BOOST_AUTO_TEST_CASE( test_executeCalculateDose_DefaultAge )
{
  InterSpecTestFixture fixture;

  const LlmTools::ToolRegistry &registry = fixture.llmToolRegistry();

  // Test F18 without specifying age (should use default, which is 0 for this nuclide)
  json params;
  params["nuclide"] = "F18";
  params["activity"] = "100 uCi";
  params["distance"] = "2 m";
  // Note: age not specified, should use PeakDef::defaultDecayTime

  json result;
  BOOST_REQUIRE_NO_THROW( result = registry.executeTool("calculate_dose", params, fixture.m_interspec) );

  BOOST_REQUIRE( result.contains("success") );
  BOOST_CHECK( result["success"].get<bool>() == true );
  BOOST_REQUIRE( result.contains("age") );

  // Verify age was set (should be the default for F18)
  const string age_str = result["age"].get<string>();
  BOOST_CHECK( !age_str.empty() );

  // Check dose values
  BOOST_REQUIRE( result.contains("dose_rate_REM_per_hr") );
  BOOST_REQUIRE( result.contains("dose_rate_Sv_per_hr") );

  const double dose_rem_hr = result["dose_rate_REM_per_hr"].get<double>();
  const double dose_sv_hr = result["dose_rate_Sv_per_hr"].get<double>();

  // Expected dose for F18, 100 µCi, 2m, no shielding, default age: 13.29 µrem/hr
  const double expected_rem_hr = 13.29e-6;  // rem/hr
  BOOST_CHECK_CLOSE( dose_rem_hr, expected_rem_hr, 2.0 );

  BOOST_TEST_MESSAGE( "F18 with default age (" << age_str << "): " << result["dose_rate_REM_str"].get<string>() );
}


BOOST_AUTO_TEST_CASE( test_executeCalculateDose_ErrorCases )
{
  InterSpecTestFixture fixture;

  const LlmTools::ToolRegistry &registry = fixture.llmToolRegistry();

  // Test missing required parameter (nuclide)
  json params1;
  params1["distance"] = "1 m";
  params1["activity"] = "1 uCi";
  BOOST_CHECK_THROW( registry.executeTool("calculate_dose", params1, fixture.m_interspec), std::exception );

  // Test invalid nuclide
  json params2;
  params2["nuclide"] = "InvalidNuclide123";
  params2["distance"] = "1 m";
  params2["activity"] = "1 uCi";
  BOOST_CHECK_THROW( registry.executeTool("calculate_dose", params2, fixture.m_interspec), std::exception );

  // Test invalid distance format
  json params3;
  params3["nuclide"] = "Co60";
  params3["distance"] = "invalid distance";
  params3["activity"] = "1 uCi";
  BOOST_CHECK_THROW( registry.executeTool("calculate_dose", params3, fixture.m_interspec), std::exception );

  // Test invalid activity format
  json params4;
  params4["nuclide"] = "Co60";
  params4["distance"] = "1 m";
  params4["activity"] = "invalid activity";
  BOOST_CHECK_THROW( registry.executeTool("calculate_dose", params4, fixture.m_interspec), std::exception );

  // Test unknown material
  json params5;
  params5["nuclide"] = "Co60";
  params5["distance"] = "1 m";
  params5["activity"] = "1 uCi";
  params5["material"] = "UnknownMaterial123";
  params5["thickness"] = "1 cm";
  BOOST_CHECK_THROW( registry.executeTool("calculate_dose", params5, fixture.m_interspec), std::exception );
}


// The "void" material has no elements (atomic number zero) and no density, so any thickness of it
//  is zero areal density - no shield.  It used to make calculate_dose throw.
BOOST_AUTO_TEST_CASE( test_executeCalculateDose_VoidMaterial )
{
  InterSpecTestFixture fixture;

  const LlmTools::ToolRegistry &registry = fixture.llmToolRegistry();

  json params;
  params["nuclide"] = "Cs137";
  params["activity"] = "100 uCi";
  params["distance"] = "1 m";
  params["age"] = "1 y";

  json unshielded;
  BOOST_REQUIRE_NO_THROW( unshielded = registry.executeTool("calculate_dose", params, fixture.m_interspec) );

  params["material"] = "void";
  params["thickness"] = "1 cm";
  json result;
  BOOST_REQUIRE_NO_THROW( result = registry.executeTool("calculate_dose", params, fixture.m_interspec) );

  BOOST_REQUIRE( result.contains("dose_rate_REM_per_hr") && unshielded.contains("dose_rate_REM_per_hr") );
  BOOST_CHECK_CLOSE( result["dose_rate_REM_per_hr"].get<double>(),
                     unshielded["dose_rate_REM_per_hr"].get<double>(), 1.0E-6 );
}


BOOST_AUTO_TEST_CASE( test_executeCalculateDose_WithMaterialAndArealDensity )
{
  InterSpecTestFixture fixture;

  const LlmTools::ToolRegistry &registry = fixture.llmToolRegistry();

  // Test Cs137 with material + thickness
  json params_thickness;
  params_thickness["nuclide"] = "Cs137";
  params_thickness["activity"] = "100 uCi";
  params_thickness["distance"] = "100 cm";
  //params_thickness["age"] = "0.5 y";  // Use default age
  params_thickness["material"] = "Fe";
  params_thickness["thickness"] = "0.636 cm";  // Fe density = 7.87 g/cm³, so 0.636 cm * 7.87 = ~5.0 g/cm²

  json result_thickness;
  BOOST_REQUIRE_NO_THROW( result_thickness = registry.executeTool("calculate_dose", params_thickness, fixture.m_interspec) );

  BOOST_REQUIRE( result_thickness.contains("success") );
  BOOST_CHECK( result_thickness["success"].get<bool>() == true );
  BOOST_REQUIRE( result_thickness.contains("shielding") );

  const json &shielding_thickness = result_thickness["shielding"];
  const double ad_thickness = shielding_thickness["arealDensity_g_cm2"].get<double>();
  const double an_thickness = shielding_thickness["atomicNumber"].get<double>();

  BOOST_TEST_MESSAGE( "Cs137 with Fe + thickness: " << result_thickness["dose_rate_REM_str"].get<string>() );
  BOOST_TEST_MESSAGE( "  Areal density: " << ad_thickness << " g/cm²" );
  BOOST_TEST_MESSAGE( "  Atomic number: " << an_thickness );

  // Now test the same scenario with material + arealDensity
  json params_ad;
  params_ad["nuclide"] = "Cs137";
  params_ad["activity"] = "100 uCi";
  params_ad["distance"] = "100 cm";
  //params_ad["age"] = "0.5 y";   // Use default age
  params_ad["material"] = "Fe";
  params_ad["arealDensity"] = 5.0;  // Directly specify the areal density in g/cm²

  json result_ad;
  BOOST_REQUIRE_NO_THROW( result_ad = registry.executeTool("calculate_dose", params_ad, fixture.m_interspec) );

  BOOST_REQUIRE( result_ad.contains("success") );
  BOOST_CHECK( result_ad["success"].get<bool>() == true );
  BOOST_REQUIRE( result_ad.contains("shielding") );

  const json &shielding_ad = result_ad["shielding"];
  const double ad_direct = shielding_ad["arealDensity_g_cm2"].get<double>();
  const double an_direct = shielding_ad["atomicNumber"].get<double>();

  BOOST_TEST_MESSAGE( "Cs137 with Fe + arealDensity: " << result_ad["dose_rate_REM_str"].get<string>() );
  BOOST_TEST_MESSAGE( "  Areal density: " << ad_direct << " g/cm²" );
  BOOST_TEST_MESSAGE( "  Atomic number: " << an_direct );

  // Both methods should produce the same atomic number (Fe)
  BOOST_CHECK_CLOSE( an_direct, an_thickness, 0.1 );
  BOOST_CHECK_CLOSE( an_direct, 26.0, 0.1 );

  // Areal density from thickness should be close to 5.0 g/cm² (depends on Fe density)
  BOOST_CHECK_CLOSE( ad_thickness, 5.0, 2.0 );  // Allow 2% tolerance

  // Direct areal density should be exactly 5.0 g/cm²
  BOOST_CHECK_CLOSE( ad_direct, 5.0, 0.1 );

  // Check that both methods give the same numeric dose values
  const double dose_thickness_rem = result_thickness["dose_rate_REM_per_hr"].get<double>();
  const double dose_ad_rem = result_ad["dose_rate_REM_per_hr"].get<double>();
  const double dose_thickness_sv = result_thickness["dose_rate_Sv_per_hr"].get<double>();
  const double dose_ad_sv = result_ad["dose_rate_Sv_per_hr"].get<double>();

  // Expected dose for Cs137, 100 µCi, 1m, 5 g/cm² Fe shielding is approximately 25.19 µrem/hr (251.95 nSv/hr)
  // Convert to rem/hr: 25.19 µrem/hr = 25.19e-6 rem/hr
  // Convert to Sv/hr: 251.95 nSv/hr = 251.95e-9 Sv/hr
  const double expected_rem_hr = 25.19e-6;  // rem/hr
  const double expected_sv_hr = 251.95e-9;  // Sv/hr

  // Check that calculated dose is close to expected value (within 2% tolerance)
  BOOST_CHECK_CLOSE( dose_ad_rem, expected_rem_hr, 2.0 );
  BOOST_CHECK_CLOSE( dose_ad_sv, expected_sv_hr, 2.0 );

  // Both methods should give nearly identical numeric results (within 0.5% since areal densities are very close)
  BOOST_CHECK_CLOSE( dose_thickness_rem, dose_ad_rem, 0.5 );
  BOOST_CHECK_CLOSE( dose_thickness_sv, dose_ad_sv, 0.5 );

  // Get formatted strings for display
  const string dose_thickness_str = result_thickness["dose_rate_REM_str"].get<string>();
  const string dose_ad_str = result_ad["dose_rate_REM_str"].get<string>();
  const string dose_sv_str = result_ad["dose_rate_si_str"].get<string>();

  // Note: Formatted strings may differ slightly due to small differences in areal density
  // We verify numeric values are close instead

  BOOST_TEST_MESSAGE( "Dose (thickness method): " << dose_thickness_str << " (" << dose_thickness_rem << " rem/hr)" );
  BOOST_TEST_MESSAGE( "Dose (arealDensity method): " << dose_ad_str << " (" << dose_ad_rem << " rem/hr)" );
  BOOST_TEST_MESSAGE( "Dose (Sv units): " << dose_sv_str << " (" << dose_ad_sv << " Sv/hr)" );
  BOOST_TEST_MESSAGE( "Areal density (thickness): " << ad_thickness << " g/cm²" );
  BOOST_TEST_MESSAGE( "Areal density (direct): " << ad_direct << " g/cm²" );
}


// Helper to find a nuclide entry in a JSON array by symbol
static json find_nuclide_in_array( const json &arr, const string &symbol )
{
  for( const auto &entry : arr )
  {
    if( entry.contains( "nuclide" ) && (entry["nuclide"].get<string>() == symbol) )
      return entry;
  }
  return json();
}


BOOST_AUTO_TEST_CASE( test_decayCalculator_ForwardDuration_Co60 )
{
  // Co60 has a half-life of ~5.2714 years.
  // After exactly 1 half-life, the activity should be halved.
  // Co60 decays to Ni60 (stable), so progeny should include Ni60.
  InterSpecTestFixture fixture;
  const LlmTools::ToolRegistry &registry = fixture.llmToolRegistry();

  const SandiaDecay::SandiaDecayDataBase * const db = DecayDataBaseServer::database();
  BOOST_REQUIRE( db );
  const SandiaDecay::Nuclide * const co60 = db->nuclide( "Co60" );
  BOOST_REQUIRE( co60 );

  const double halfLife = co60->halfLife; // in SandiaDecay seconds

  json params;
  params["nuclide"] = "Co60";
  params["activity"] = "1 mCi";
  params["time_duration"] = "1 half-life";

  json result;
  BOOST_REQUIRE_NO_THROW( result = registry.executeTool( "decay_calculator", params, fixture.m_interspec ) );

  BOOST_CHECK_EQUAL( result["direction"].get<string>(), "forward" );
  BOOST_CHECK( result.contains( "final_activities" ) );
  BOOST_CHECK( result["final_activities"].is_array() );

  // Find Co60 in the final activities and verify it's approximately half
  const json co60_final = find_nuclide_in_array( result["final_activities"], "Co60" );
  BOOST_REQUIRE_MESSAGE( !co60_final.empty(), "Co60 should be in final_activities after 1 half-life" );

  const double co60_final_act = PhysicalUnits::stringToActivity( co60_final["activity"].get<string>() );
  const double expected_act = 0.5 * PhysicalUnits::stringToActivity( "1 mCi" );
  BOOST_CHECK_CLOSE( co60_final_act, expected_act, 1.0 ); // 1% tolerance

  // Ni60 is the stable daughter of Co60; stable nuclides have zero activity and are
  // filtered out of final_activities by the decay calculator (activity < 1e-15 threshold).
  const json ni60_final = find_nuclide_in_array( result["final_activities"], "Ni60" );
  BOOST_TEST_MESSAGE( "Ni60 (stable daughter) " << (ni60_final.empty() ? "correctly absent from" : "present in") << " final_activities" );

  BOOST_TEST_MESSAGE( "Co60 forward 1 half-life: final activity = " << co60_final["activity"].get<string>() );
}


BOOST_AUTO_TEST_CASE( test_decayCalculator_ForwardDuration_TwoHalfLives )
{
  // After 2 half-lives, activity should be 1/4 of original
  InterSpecTestFixture fixture;
  const LlmTools::ToolRegistry &registry = fixture.llmToolRegistry();

  json params;
  params["nuclide"] = "Co60";
  params["activity"] = "100 uCi";
  params["time_duration"] = "2 half-lives";

  json result;
  BOOST_REQUIRE_NO_THROW( result = registry.executeTool( "decay_calculator", params, fixture.m_interspec ) );

  BOOST_CHECK_EQUAL( result["direction"].get<string>(), "forward" );

  const json co60_final = find_nuclide_in_array( result["final_activities"], "Co60" );
  BOOST_REQUIRE( !co60_final.empty() );

  const double co60_final_act = PhysicalUnits::stringToActivity( co60_final["activity"].get<string>() );
  const double expected_act = 0.25 * PhysicalUnits::stringToActivity( "100 uCi" );
  BOOST_CHECK_CLOSE( co60_final_act, expected_act, 1.0 );

  BOOST_TEST_MESSAGE( "Co60 forward 2 half-lives: " << co60_final["activity"].get<string>() );
}


BOOST_AUTO_TEST_CASE( test_decayCalculator_BackDecayDuration )
{
  // Back-decay: negative time duration means we want to find what original activity was.
  // If current activity is 0.5 mCi of Co60, and we go back 1 half-life,
  // the original activity should have been ~1.0 mCi.
  InterSpecTestFixture fixture;
  const LlmTools::ToolRegistry &registry = fixture.llmToolRegistry();

  json params;
  params["nuclide"] = "Co60";
  params["activity"] = "0.5 mCi";
  params["time_duration"] = "-1 half-life";

  json result;
  BOOST_REQUIRE_NO_THROW( result = registry.executeTool( "decay_calculator", params, fixture.m_interspec ) );

  BOOST_CHECK_EQUAL( result["direction"].get<string>(), "back_decay" );
  BOOST_CHECK( result.contains( "initial_activities" ) );
  BOOST_CHECK( result.contains( "final_activities" ) );

  // Initial activities (before decay) should show Co60 at ~1.0 mCi
  const json co60_initial = find_nuclide_in_array( result["initial_activities"], "Co60" );
  BOOST_REQUIRE_MESSAGE( !co60_initial.empty(), "Co60 should be in initial_activities for back-decay" );

  const double co60_init_act = PhysicalUnits::stringToActivity( co60_initial["activity"].get<string>() );
  const double expected_init = PhysicalUnits::stringToActivity( "1.0 mCi" );
  BOOST_CHECK_CLOSE( co60_init_act, expected_init, 1.0 );

  // Final activities (after decay) should show Co60 at ~0.5 mCi
  const json co60_final = find_nuclide_in_array( result["final_activities"], "Co60" );
  BOOST_REQUIRE( !co60_final.empty() );

  const double co60_final_act = PhysicalUnits::stringToActivity( co60_final["activity"].get<string>() );
  const double expected_final = PhysicalUnits::stringToActivity( "0.5 mCi" );
  BOOST_CHECK_CLOSE( co60_final_act, expected_final, 1.0 );

  BOOST_TEST_MESSAGE( "Co60 back-decay 1 half-life: initial=" << co60_initial["activity"].get<string>()
                     << ", final=" << co60_final["activity"].get<string>() );
}


BOOST_AUTO_TEST_CASE( test_decayCalculator_ForwardDates )
{
  // Use start_date/end_date to specify decay.
  // Cs137 half-life is ~30.08 y. Use a known time span.
  InterSpecTestFixture fixture;
  const LlmTools::ToolRegistry &registry = fixture.llmToolRegistry();

  const SandiaDecay::SandiaDecayDataBase * const db = DecayDataBaseServer::database();
  BOOST_REQUIRE( db );
  const SandiaDecay::Nuclide * const cs137 = db->nuclide( "Cs137" );
  BOOST_REQUIRE( cs137 );

  // Use dates ~10 years apart: 2010-01-01 to 2020-01-01
  json params;
  params["nuclide"] = "Cs137";
  params["activity"] = "1 mCi";
  params["start_date"] = "2010-01-01";
  params["end_date"] = "2020-01-01";
  params["include_progeny"] = true;

  json result;
  BOOST_REQUIRE_NO_THROW( result = registry.executeTool( "decay_calculator", params, fixture.m_interspec ) );

  BOOST_CHECK_EQUAL( result["direction"].get<string>(), "forward" );
  BOOST_CHECK( result.contains( "final_activities" ) );

  // Compute expected: activity * exp(-lambda * dt)
  // dt is roughly 10 years = 10 * 365.25 * 24 * 3600 seconds
  const SpecUtils::time_point_t t0 = SpecUtils::time_from_string( "2010-01-01" );
  const SpecUtils::time_point_t t1 = SpecUtils::time_from_string( "2020-01-01" );
  BOOST_REQUIRE( !SpecUtils::is_special( t0 ) );
  BOOST_REQUIRE( !SpecUtils::is_special( t1 ) );

  const double dt_seconds = std::chrono::duration<double>( t1 - t0 ).count();
  const double decay_factor = std::exp( -cs137->decayConstant() * dt_seconds );
  const double initial_act = PhysicalUnits::stringToActivity( "1 mCi" );
  const double expected_final = initial_act * decay_factor;

  const json cs137_final = find_nuclide_in_array( result["final_activities"], "Cs137" );
  BOOST_REQUIRE( !cs137_final.empty() );

  const double cs137_final_act = PhysicalUnits::stringToActivity( cs137_final["activity"].get<string>() );
  BOOST_CHECK_CLOSE( cs137_final_act, expected_final, 1.0 );

  // Ba137m should be present (secular equilibrium daughter) since include_progeny is true
  const json ba137m_final = find_nuclide_in_array( result["final_activities"], "Ba137m" );
  BOOST_CHECK_MESSAGE( !ba137m_final.empty(), "Ba137m should be present as Cs137 daughter" );

  BOOST_TEST_MESSAGE( "Cs137 forward 10y via dates: " << cs137_final["activity"].get<string>() );
}


BOOST_AUTO_TEST_CASE( test_decayCalculator_BackDecayDates )
{
  // Back-decay via dates: end_date before start_date
  // If end_date is 2010-01-01 and start_date is 2020-01-01, thats -10 years
  InterSpecTestFixture fixture;
  const LlmTools::ToolRegistry &registry = fixture.llmToolRegistry();

  const SandiaDecay::SandiaDecayDataBase * const db = DecayDataBaseServer::database();
  BOOST_REQUIRE( db );
  const SandiaDecay::Nuclide * const cs137 = db->nuclide( "Cs137" );
  BOOST_REQUIRE( cs137 );

  json params;
  params["nuclide"] = "Cs137";
  params["activity"] = "1 mCi";
  params["start_date"] = "2020-01-01";
  params["end_date"] = "2010-01-01";

  json result;
  BOOST_REQUIRE_NO_THROW( result = registry.executeTool( "decay_calculator", params, fixture.m_interspec ) );

  BOOST_CHECK_EQUAL( result["direction"].get<string>(), "back_decay" );
  BOOST_CHECK( result.contains( "initial_activities" ) );

  // Back-decay 10 years: initial activity should be higher than current
  const json cs137_initial = find_nuclide_in_array( result["initial_activities"], "Cs137" );
  BOOST_REQUIRE( !cs137_initial.empty() );

  const double cs137_init_act = PhysicalUnits::stringToActivity( cs137_initial["activity"].get<string>() );
  const double current_act = PhysicalUnits::stringToActivity( "1 mCi" );

  // After 10 years of decay from the initial, we should get back to ~1 mCi
  const SpecUtils::time_point_t t0 = SpecUtils::time_from_string( "2010-01-01" );
  const SpecUtils::time_point_t t1 = SpecUtils::time_from_string( "2020-01-01" );
  const double dt_seconds = std::chrono::duration<double>( t1 - t0 ).count();
  const double decay_factor = std::exp( -cs137->decayConstant() * dt_seconds );
  const double expected_initial = current_act / decay_factor;

  BOOST_CHECK_CLOSE( cs137_init_act, expected_initial, 1.0 );
  BOOST_CHECK_GT( cs137_init_act, current_act ); // initial should be greater for back-decay

  BOOST_TEST_MESSAGE( "Cs137 back-decay 10y via dates: initial=" << cs137_initial["activity"].get<string>() );
}


BOOST_AUTO_TEST_CASE( test_decayCalculator_ForwardWithProgeny_U238 )
{
  // U238 has a long decay chain. After decaying for a few half-lives of Th234 (~24.1 days),
  // we should see Th234 and Pa234m in the progeny.
  InterSpecTestFixture fixture;
  const LlmTools::ToolRegistry &registry = fixture.llmToolRegistry();

  const SandiaDecay::SandiaDecayDataBase * const db = DecayDataBaseServer::database();
  BOOST_REQUIRE( db );
  const SandiaDecay::Nuclide * const th234 = db->nuclide( "Th234" );
  BOOST_REQUIRE( th234 );

  // Decay for 5 half-lives of Th234 (~120 days) so Th234 reaches near-equilibrium
  json params;
  params["nuclide"] = "U238";
  params["activity"] = "1 uCi";
  params["time_duration"] = "120 days";
  params["include_progeny"] = true;

  json result;
  BOOST_REQUIRE_NO_THROW( result = registry.executeTool( "decay_calculator", params, fixture.m_interspec ) );

  BOOST_CHECK_EQUAL( result["direction"].get<string>(), "forward" );

  // Check that Th234 and Pa234m are present as progeny
  const json th234_final = find_nuclide_in_array( result["final_activities"], "Th234" );
  BOOST_CHECK_MESSAGE( !th234_final.empty(), "Th234 should appear as U238 progeny after 120 days" );

  const json pa234m_final = find_nuclide_in_array( result["final_activities"], "Pa234m" );
  BOOST_CHECK_MESSAGE( !pa234m_final.empty(), "Pa234m should appear as U238 progeny after 120 days" );

  // Th234 should be in approximate secular equilibrium with U238 (activity ~= U238 activity)
  if( !th234_final.empty() )
  {
    const double th234_act = PhysicalUnits::stringToActivity( th234_final["activity"].get<string>() );
    const double u238_act = PhysicalUnits::stringToActivity( "1 uCi" );
    // After ~5 Th234 half-lives, Th234 should be within ~3% of secular equilibrium
    BOOST_CHECK_CLOSE( th234_act, u238_act, 5.0 );
  }

  BOOST_TEST_MESSAGE( "U238 forward 120d: found Th234 and Pa234m progeny" );
}


BOOST_AUTO_TEST_CASE( test_decayCalculator_WithInitialAge )
{
  // Test initial_age: U238 with 1 year of initial aging should already have Th234 progeny
  // even at t=0 in the mixture. Decaying further should maintain equilibrium.
  InterSpecTestFixture fixture;
  const LlmTools::ToolRegistry &registry = fixture.llmToolRegistry();

  json params;
  params["nuclide"] = "U238";
  params["activity"] = "1 uCi";
  params["time_duration"] = "1 day";
  params["initial_age"] = "1 y";
  params["include_progeny"] = true;

  json result;
  BOOST_REQUIRE_NO_THROW( result = registry.executeTool( "decay_calculator", params, fixture.m_interspec ) );

  BOOST_CHECK( result.contains( "initial_age" ) );

  // After 1 year of aging + 1 day, Th234 should be in secular equilibrium
  const json th234_final = find_nuclide_in_array( result["final_activities"], "Th234" );
  BOOST_CHECK_MESSAGE( !th234_final.empty(), "Th234 should be present with 1y initial age" );

  if( !th234_final.empty() )
  {
    const double th234_act = PhysicalUnits::stringToActivity( th234_final["activity"].get<string>() );
    const double u238_act = PhysicalUnits::stringToActivity( "1 uCi" );
    BOOST_CHECK_CLOSE( th234_act, u238_act, 2.0 );
  }

  BOOST_TEST_MESSAGE( "U238 with 1y initial age: Th234 in secular equilibrium" );
}


BOOST_AUTO_TEST_CASE( test_decayCalculator_HalfLifeNotation )
{
  // Test "3hl" shorthand notation
  InterSpecTestFixture fixture;
  const LlmTools::ToolRegistry &registry = fixture.llmToolRegistry();

  json params;
  params["nuclide"] = "Co60";
  params["activity"] = "8 mCi";
  params["time_duration"] = "3hl";

  json result;
  BOOST_REQUIRE_NO_THROW( result = registry.executeTool( "decay_calculator", params, fixture.m_interspec ) );

  // After 3 half-lives, activity should be 1/8 of original
  const json co60_final = find_nuclide_in_array( result["final_activities"], "Co60" );
  BOOST_REQUIRE( !co60_final.empty() );

  const double co60_final_act = PhysicalUnits::stringToActivity( co60_final["activity"].get<string>() );
  const double expected = PhysicalUnits::stringToActivity( "1 mCi" ); // 8 mCi / 8 = 1 mCi
  BOOST_CHECK_CLOSE( co60_final_act, expected, 1.0 );

  BOOST_TEST_MESSAGE( "Co60 forward 3hl: " << co60_final["activity"].get<string>() );
}


// The time zones that two times are given with must be used: the same moment may be written with different ones.
BOOST_AUTO_TEST_CASE( test_decayCalculator_TimeZones )
{
  InterSpecTestFixture fixture;
  const LlmTools::ToolRegistry &registry = fixture.llmToolRegistry();

  const auto time_span = [&]( const string &start, const string &end ) -> double {
    const json params{ {"nuclide", "F18"}, {"activity", "1 mCi"}, {"start_date", start}, {"end_date", end} };
    json result;
    try
    {
      result = registry.executeTool( "decay_calculator", params, fixture.m_interspec );
    }catch( const std::exception &e )
    {
      BOOST_TEST_MESSAGE( start << " to " << end << ": " << e.what() );
      return 0.0;  //the tool refuses to decay by no time
    }
    BOOST_TEST_MESSAGE( start << " to " << end << ": " << result.dump() );
    const double span = PhysicalUnits::stringToTimeDuration( result["time_span"].get<string>() );
    return (result["direction"] == "forward") ? span : -span;
  };//time_span

  const double hour = PhysicalUnits::hour;
  const vector<tuple<string,string,double>> examples{
    { "2024-01-15T10:00:00-05:00", "2024-01-15T15:00:00Z", 0.0 },
    { "2024-01-15T10:00:00-05:00", "2024-01-15T17:00:00Z", 2.0*hour },
    { "2024-01-15T17:00:00Z", "2024-01-15T10:00:00-05:00", -2.0*hour },
    { "2024-01-15T10:00:00+05:30", "2024-01-15T10:00:00Z", 5.5*hour },
    { "2024-01-15T23:00:00-05:00", "2024-01-16T05:00:00+00:00", 1.0*hour },
    { "2024-01-15 10:00 AM -0500", "2024-01-15 5:00 PM UTC", 2.0*hour },
    { "20240115T100000-05", "20240115T170000Z", 2.0*hour },
    { "2024-01-15 10:00:00 EST", "2024-01-15 15:00:00 EST", 5.0*hour },
    { "2024-01-15 10:00:00 EST", "2024-01-15 17:00:00 UTC", 0.0 },  //refused, as it does not know EST
    { "2024-01-15T10:00:00", "2024-01-15T17:00:00Z", 7.0*hour },     //as written, as the other one is not known
    // As before, if both have the same one, or none
    { "2024-01-15T10:00:00-05:00", "2024-01-15T15:00:00-05:00", 5.0*hour },
    { "2024-01-15T10:00:00Z", "2024-01-15T15:00:00Z", 5.0*hour },
    { "2024-01-15T10:00:00", "2024-01-15T15:00:00", 5.0*hour },
    { "2024-01-15", "2024-01-16", 24.0*hour }
  };
  for( const tuple<string,string,double> &example : examples )
  {
    const double span = time_span( get<0>(example), get<1>(example) );
    BOOST_CHECK_MESSAGE( fabs( span - get<2>(example) ) < 0.01*hour, get<0>(example) << " to " << get<1>(example) << " was taken as "
                         << span/hour << " hours instead of " << get<2>(example)/hour );
  }

  // The reply says so if a time zone was not used
  const json params{ {"nuclide", "F18"}, {"activity", "1 mCi"}, {"start_date", "2024-01-15T10:00:00"}, {"end_date", "2024-01-15T17:00:00Z"} };
  BOOST_CHECK( registry.executeTool( "decay_calculator", params, fixture.m_interspec ).contains( "note" ) );
}//BOOST_AUTO_TEST_CASE( test_decayCalculator_TimeZones )


BOOST_AUTO_TEST_CASE( test_decayCalculator_ErrorCases )
{
  InterSpecTestFixture fixture;
  const LlmTools::ToolRegistry &registry = fixture.llmToolRegistry();

  // Missing nuclide
  {
    json params;
    params["activity"] = "1 mCi";
    params["time_duration"] = "1 y";
    BOOST_CHECK_THROW( registry.executeTool( "decay_calculator", params, fixture.m_interspec ), std::exception );
  }

  // Invalid nuclide
  {
    json params;
    params["nuclide"] = "NotANuclide";
    params["activity"] = "1 mCi";
    params["time_duration"] = "1 y";
    BOOST_CHECK_THROW( registry.executeTool( "decay_calculator", params, fixture.m_interspec ), std::exception );
  }

  // Missing both time_duration and date pair
  {
    json params;
    params["nuclide"] = "Co60";
    params["activity"] = "1 mCi";
    BOOST_CHECK_THROW( registry.executeTool( "decay_calculator", params, fixture.m_interspec ), std::exception );
  }

  // A date that can not be parsed
  {
    json params;
    params["nuclide"] = "Co60";
    params["activity"] = "1 mCi";
    params["start_date"] = "a while ago";
    BOOST_CHECK_THROW( registry.executeTool( "decay_calculator", params, fixture.m_interspec ), std::exception );
  }

  // Zero time span
  {
    json params;
    params["nuclide"] = "Co60";
    params["activity"] = "1 mCi";
    params["time_duration"] = "0 s";
    BOOST_CHECK_THROW( registry.executeTool( "decay_calculator", params, fixture.m_interspec ), std::exception );
  }

  BOOST_TEST_MESSAGE( "All decay_calculator error cases passed" );
}


// A time of day that can not be read must not become the start of that day; an answer for the time that was given is fine too.
BOOST_AUTO_TEST_CASE( test_decayCalculator_InvalidTimeOfDay )
{
  InterSpecTestFixture fixture;
  const LlmTools::ToolRegistry &registry = fixture.llmToolRegistry();

  struct Example{ string start_date, end_date, time_span; };  // time_span is empty if there is no such time
  const vector<Example> examples{
    { "2024-01-15T24:00:00", "2024-01-17", "24 h" },
    { "2024-01-15", "2024-01-15T24:00:00", "24 h" },
    { "2024-01-15T25:20:30", "2024-01-17", "" },
    { "2024-01-15T10:75:00", "2024-01-17", "" },
    { "2024-01-15", "2024-01-17 noon", "60 h" }
  };
  for( const Example &example : examples )
  {
    BOOST_TEST_CONTEXT( example.start_date << " to " << example.end_date )
    {
      const json params{ {"nuclide", "Tc99m"}, {"activity", "1 mCi"}, {"start_date", example.start_date}, {"end_date", example.end_date} };
      json result;
      try
      {
        result = registry.executeTool( "decay_calculator", params, fixture.m_interspec );
      }catch( const std::exception & )
      {
        continue;  // Refused
      }

      BOOST_CHECK_MESSAGE( !example.time_span.empty(), "Accepted: " << result.dump() );
      if( !example.time_span.empty() )
        BOOST_CHECK_CLOSE( PhysicalUnits::stringToTimeDuration( result["time_span"].get<string>() ),
                           PhysicalUnits::stringToTimeDuration( example.time_span ), 0.1 );
    }
  }//for( const Example &example : examples )

  // Times that are fine
  for( const string end_date : { "2024-01-16T06:30:00", "2024-01-16T06:30:00Z", "2024-01-16 06:30", "2024-01-16T06:30:00.0" } )
  {
    const json params{ {"nuclide", "Tc99m"}, {"activity", "1 mCi"}, {"start_date", "2024-01-15"}, {"end_date", end_date} };
    json result;
    BOOST_REQUIRE_NO_THROW( result = registry.executeTool( "decay_calculator", params, fixture.m_interspec ) );
    BOOST_CHECK_CLOSE( PhysicalUnits::stringToTimeDuration( result["time_span"].get<string>() ), 30.5*PhysicalUnits::hour, 0.1 );
  }
}//test_decayCalculator_InvalidTimeOfDay


BOOST_AUTO_TEST_CASE( test_decayCalculator_BqUnits )
{
  // Test with Bq units to verify unit handling works both ways
  InterSpecTestFixture fixture;
  const LlmTools::ToolRegistry &registry = fixture.llmToolRegistry();

  json params;
  params["nuclide"] = "Cs137";
  params["activity"] = "37000 Bq";
  params["time_duration"] = "1 half-life";

  json result;
  BOOST_REQUIRE_NO_THROW( result = registry.executeTool( "decay_calculator", params, fixture.m_interspec ) );

  const json cs137_final = find_nuclide_in_array( result["final_activities"], "Cs137" );
  BOOST_REQUIRE( !cs137_final.empty() );

  const double cs137_final_act = PhysicalUnits::stringToActivity( cs137_final["activity"].get<string>() );
  const double expected = 0.5 * PhysicalUnits::stringToActivity( "37000 Bq" );
  BOOST_CHECK_CLOSE( cs137_final_act, expected, 1.0 );

  BOOST_TEST_MESSAGE( "Cs137 forward 1hl with Bq: " << cs137_final["activity"].get<string>() );
}


BOOST_AUTO_TEST_CASE( test_decayCalculator_IncludeProgeny )
{
  // By default (include_progeny=false), forward decay should only return the parent nuclide.
  // With include_progeny=true, progeny should also be present.
  InterSpecTestFixture fixture;
  const LlmTools::ToolRegistry &registry = fixture.llmToolRegistry();

  // First: default (no include_progeny) - should only have Cs137, not Ba137m
  {
    json params;
    params["nuclide"] = "Cs137";
    params["activity"] = "1 mCi";
    params["time_duration"] = "1 y";

    json result;
    BOOST_REQUIRE_NO_THROW( result = registry.executeTool( "decay_calculator", params, fixture.m_interspec ) );

    BOOST_CHECK_EQUAL( result["direction"].get<string>(), "forward" );

    const json cs137_final = find_nuclide_in_array( result["final_activities"], "Cs137" );
    BOOST_CHECK_MESSAGE( !cs137_final.empty(), "Cs137 should be in final_activities" );

    const json ba137m_final = find_nuclide_in_array( result["final_activities"], "Ba137m" );
    BOOST_CHECK_MESSAGE( ba137m_final.empty(),
      "Ba137m should NOT be in final_activities when include_progeny is false (default)" );

    BOOST_TEST_MESSAGE( "Cs137 forward 1y without progeny: only parent returned" );
  }

  // Second: include_progeny=true - should have both Cs137 and Ba137m
  {
    json params;
    params["nuclide"] = "Cs137";
    params["activity"] = "1 mCi";
    params["time_duration"] = "1 y";
    params["include_progeny"] = true;

    json result;
    BOOST_REQUIRE_NO_THROW( result = registry.executeTool( "decay_calculator", params, fixture.m_interspec ) );

    BOOST_CHECK_EQUAL( result["direction"].get<string>(), "forward" );

    const json cs137_final = find_nuclide_in_array( result["final_activities"], "Cs137" );
    BOOST_CHECK_MESSAGE( !cs137_final.empty(), "Cs137 should be in final_activities" );

    const json ba137m_final = find_nuclide_in_array( result["final_activities"], "Ba137m" );
    BOOST_CHECK_MESSAGE( !ba137m_final.empty(),
      "Ba137m should be in final_activities when include_progeny is true" );

    BOOST_TEST_MESSAGE( "Cs137 forward 1y with progeny: parent + daughters returned" );
  }

  // Third: include_progeny should be ignored for back-decay (progeny always included)
  {
    json params;
    params["nuclide"] = "Cs137";
    params["activity"] = "1 mCi";
    params["time_duration"] = "-1 y";
    params["include_progeny"] = false;

    json result;
    BOOST_REQUIRE_NO_THROW( result = registry.executeTool( "decay_calculator", params, fixture.m_interspec ) );

    BOOST_CHECK_EQUAL( result["direction"].get<string>(), "back_decay" );

    // For back-decay, progeny should still be present regardless of include_progeny
    const json ba137m_final = find_nuclide_in_array( result["final_activities"], "Ba137m" );
    BOOST_CHECK_MESSAGE( !ba137m_final.empty(),
      "Ba137m should be in final_activities for back-decay even with include_progeny=false" );

    BOOST_TEST_MESSAGE( "Cs137 back-decay ignores include_progeny: progeny still present" );
  }
}


// Helper to load a spectrum file into the InterSpec fixture as foreground
static void load_spectrum_as_foreground( InterSpec *interspec, const std::string &filepath )
{
  BOOST_REQUIRE( SpecUtils::is_file( filepath ) );

  std::shared_ptr<SpecMeas> meas = std::make_shared<SpecMeas>();
  const bool loaded = meas->load_file( filepath, SpecUtils::ParserType::Auto, filepath );
  BOOST_REQUIRE_MESSAGE( loaded && (meas->num_measurements() > 0),
    "Failed to load spectrum: " << filepath );

  const std::shared_ptr<const SpecUtils::Measurement> m = meas->measurement_at_index( 0 );
  BOOST_REQUIRE( !!m );
  interspec->setSpectrum( meas, {m->sample_number()}, SpecUtils::SpectrumType::Foreground, {} );
}//load_spectrum_as_foreground(...)


// Helper to find a peak nearest to a given energy in the result JSON
static json find_peak_near_energy( const json &result, const double target_energy, const double tolerance = 2.0 )
{
  if( !result.contains( "modifiedPeak" ) || result["modifiedPeak"].is_null() )
    return json();

  const double peak_energy = result["modifiedPeak"]["energy"].get<double>();
  if( std::abs( peak_energy - target_energy ) < tolerance )
    return result["modifiedPeak"];

  return json();
}//find_peak_near_energy(...)


// The LLM/MCP "fit peaks for nuclides" uses the skew type of the peak-fit prefs, like the GUI does
//  (e.g., a GADRAS detector's peak shape) - it used to always fit with no skew.
BOOST_AUTO_TEST_CASE( test_fitPeaksForNuclides_uses_prefs_skew )
{
  InterSpecTestFixture fixture;

  const string test_file = SpecUtils::append_path( g_test_file_dir, "SimpleActivityCalc/Ra226 Shielded.n42" );
  load_spectrum_as_foreground( fixture.m_interspec, test_file );

  const shared_ptr<SpecMeas> meas = fixture.m_interspec->measurment( SpecUtils::SpectrumType::Foreground );
  BOOST_REQUIRE( meas );

  auto prefs = meas->peakFitDetPrefs() ? make_shared<PeakFitDetPrefs>( *meas->peakFitDetPrefs() )
                                       : make_shared<PeakFitDetPrefs>();
  prefs->m_peak_skew_type = PeakDef::SkewType::GadrasGeneric;
  prefs->m_roi_independent_skew = false;
  const double skew[6] = { 3.8, 0.0, 0.0, 0.0, 0.0, 0.0 };  // the HPGe_Planar50 Detector.dat shape
  for( size_t i = 0; i < 6; ++i )
    prefs->m_lower_energy_skew[i] = skew[i];
  meas->setPeakFitDetPrefs( prefs );

  AnalystChecks::FitPeaksForNuclideOptions fit_options;
  fit_options.sources = { "Ra226" };
  fit_options.specType = SpecUtils::SpectrumType::Foreground;

  const AnalystChecks::FitPeaksForNuclideStatus fit_status
    = AnalystChecks::fit_peaks_for_nuclides( fit_options, fixture.m_interspec );
  BOOST_REQUIRE( !fit_status.fitPeaks.empty() );

  // Only the Ra226 peaks are fit; peaks already in the file for other sources are kept as they were
  size_t num_ra226 = 0;
  for( const shared_ptr<const PeakDef> &p : fit_status.fitPeaks )
  {
    if( !p->parentNuclide() || (p->parentNuclide()->symbol != "Ra226") )
      continue;

    num_ra226 += 1;
    BOOST_TEST_INFO( "peak at " << p->mean() << " keV, skew=" << PeakDef::to_string(p->skewType()) );
    BOOST_CHECK( p->skewType() == PeakDef::SkewType::GadrasGeneric );
    if( p->skewType() == PeakDef::SkewType::GadrasGeneric )
      BOOST_CHECK_CLOSE( p->coefficient( PeakDef::SkewPar0 ), skew[0], 1.0E-6 );
  }
  BOOST_CHECK( num_ra226 >= 3 );
}//test_fitPeaksForNuclides_uses_prefs_skew


// ... and the kind of fit the user chose, as every other fit for sources does; never for HPGe
BOOST_AUTO_TEST_CASE( test_fitPeaksForNuclides_uses_the_chosen_fit )
{
  typedef PeakFitUtils::CoarseResolutionType T;
  InterSpecTestFixture fixture;
  InterSpec * const viewer = fixture.m_interspec;
  load_spectrum_as_foreground( viewer, SpecUtils::append_path( g_test_file_dir, "AnalystTests/NSDD_2025Jan_Q4_Pb203_NaI.CHN" ) );

  AnalystChecks::FitPeaksForNuclideOptions options;
  options.sources = { "Pb203" };
  options.specType = SpecUtils::SpectrumType::Foreground;
  options.doNotAddPeaksToUserSession = true;

  using FitPeaksForNuclidesGui::FitMethod;
  BOOST_CHECK( FitPeaksForNuclidesGui::fit_method_pref( viewer ) == FitMethod::Automatic );
  UserPreferences::setPreferenceValue( "FitSourcesMethod", 17, viewer );   // from a later version, say
  BOOST_CHECK( FitPeaksForNuclidesGui::fit_method_pref( viewer ) == FitMethod::Automatic );

  vector<vector<double>> areas;
  for( const FitMethod method : { FitMethod::Standard, FitMethod::WholeNuclide, FitMethod::Automatic } )
  {
    UserPreferences::setPreferenceValue( "FitSourcesMethod", static_cast<int>(method), viewer );
    BOOST_CHECK( FitPeaksForNuclidesGui::fit_method_pref( viewer ) == method );
    BOOST_CHECK_EQUAL( FitPeaksForNuclidesGui::use_scene_fit( method, T::Low ), method != FitMethod::Standard );
    BOOST_CHECK_EQUAL( FitPeaksForNuclidesGui::use_scene_fit( method, T::LowOrMedRes ), method != FitMethod::Standard );
    BOOST_CHECK_EQUAL( FitPeaksForNuclidesGui::use_scene_fit( method, T::CZT ), method == FitMethod::WholeNuclide );
    BOOST_CHECK( !FitPeaksForNuclidesGui::use_scene_fit( method, T::High ) );

    const AnalystChecks::FitPeaksForNuclideStatus status = AnalystChecks::fit_peaks_for_nuclides( options, viewer );
    BOOST_REQUIRE( !status.fitPeaks.empty() );
    areas.emplace_back();
    for( const shared_ptr<const PeakDef> &p : status.fitPeaks )
      areas.back().push_back( p->amplitude() );
  }
  UserPreferences::setPreferenceValue( "FitSourcesMethod", static_cast<int>(FitMethod::Automatic), viewer );
  BOOST_CHECK_MESSAGE( areas[0] != areas[1], "the tool did not use the fit the user chose" );
  BOOST_CHECK_MESSAGE( areas[2] == areas[1], "a NaI spectrum was not fit with the whole-nuclide fit by default" );
}//test_fitPeaksForNuclides_uses_the_chosen_fit


BOOST_AUTO_TEST_CASE( test_editAnalysisPeak_Ra226 )
{
  InterSpecTestFixture fixture;
  const LlmTools::ToolRegistry &registry = fixture.llmToolRegistry();

  // Load the Ra226 spectrum
  const string test_file = SpecUtils::append_path( g_test_file_dir,
    "SimpleActivityCalc/Ra226 Shielded.n42" );
  load_spectrum_as_foreground( fixture.m_interspec, test_file );

  // Fit peaks for Ra226 using the synchronous C++ API
  AnalystChecks::FitPeaksForNuclideOptions fit_options;
  fit_options.sources = { "Ra226" };
  fit_options.specType = SpecUtils::SpectrumType::Foreground;

  const AnalystChecks::FitPeaksForNuclideStatus fit_status
    = AnalystChecks::fit_peaks_for_nuclides( fit_options, fixture.m_interspec );

  BOOST_REQUIRE_MESSAGE( !fit_status.fitPeaks.empty(),
    "Should have fit at least some Ra226 peaks" );

  BOOST_TEST_MESSAGE( "Fit " << fit_status.fitPeaks.size() << " Ra226 peaks" );

  // Collect the fitted peak energies, and identify single-peak and multi-peak ROIs
  std::vector<double> all_peak_energies;
  std::map<const PeakContinuum *, std::vector<double>> roi_peaks; // continuum ptr -> peak energies

  for( const std::shared_ptr<const PeakDef> &p : fit_status.fitPeaks )
  {
    all_peak_energies.push_back( p->mean() );
    roi_peaks[p->continuum().get()].push_back( p->mean() );
  }

  BOOST_TEST_MESSAGE( "Peak energies:" );
  for( const double e : all_peak_energies )
    BOOST_TEST_MESSAGE( "  " << e << " keV" );

  // Find a single-peak ROI and a multi-peak ROI for targeted testing
  double single_peak_energy = 0;
  double multi_peak_energy_1 = 0;
  double multi_peak_energy_2 = 0;

  for( const auto &entry : roi_peaks )
  {
    if( entry.second.size() == 1 && single_peak_energy == 0 )
      single_peak_energy = entry.second.front();
    else if( entry.second.size() >= 2 && multi_peak_energy_1 == 0 )
    {
      multi_peak_energy_1 = entry.second[0];
      multi_peak_energy_2 = entry.second[1];
    }
  }

  BOOST_REQUIRE_MESSAGE( single_peak_energy > 0,
    "Need at least one single-peak ROI for testing" );
  BOOST_TEST_MESSAGE( "Single-peak ROI at: " << single_peak_energy << " keV" );

  if( multi_peak_energy_1 > 0 )
  {
    BOOST_TEST_MESSAGE( "Multi-peak ROI at: " << multi_peak_energy_1
      << " and " << multi_peak_energy_2 << " keV" );
  }

  json params, result;


  // === Test: No-op call (just energy, no changes) ===
  params = json::object();
  params["energy"] = single_peak_energy;
  BOOST_REQUIRE_NO_THROW( result = registry.executeTool( "edit_analysis_peak", params, fixture.m_interspec ) );
  BOOST_CHECK( result["success"].get<bool>() );
  BOOST_CHECK( result["refitPerformed"].get<bool>() == false );
  BOOST_CHECK( result.contains( "modifiedPeak" ) );


  // === Test: Pure refit (energy + refit=true) on single-peak ROI ===
  // Note: refit may fail for some narrow peaks, so we check
  //  for success but don't require it; the important thing is it doesn't crash.
  params = json::object();
  params["energy"] = single_peak_energy;
  params["refit"] = true;
  BOOST_REQUIRE_NO_THROW( result = registry.executeTool( "edit_analysis_peak", params, fixture.m_interspec ) );
  BOOST_CHECK( result["success"].get<bool>() );
  if( result["success"].get<bool>() )
  {
    // Refit may or may not have been performed (depends on data availability)
    BOOST_CHECK( result.contains( "modifiedPeak" ) );
    if( result["refitPerformed"].get<bool>() )
    {
      // Peak should still be near the original energy
      BOOST_CHECK_SMALL( std::abs( result["modifiedPeak"]["energy"].get<double>() - single_peak_energy ), 2.0 );
    }
  }


  // === Test: Set skew type (suppress refit to avoid fit failures on narrow peaks) ===
  params = json::object();
  params["energy"] = single_peak_energy;
  params["skewType"] = "Bortel";
  params["refit"] = false;
  BOOST_REQUIRE_NO_THROW( result = registry.executeTool( "edit_analysis_peak", params, fixture.m_interspec ) );
  BOOST_CHECK( result["success"].get<bool>() );
  BOOST_CHECK_EQUAL( result["refitPerformed"].get<bool>(), false );
  if( result["modifiedPeak"].contains( "skewType" ) )
  {
    // PeakDef::to_string(Bortel) returns "ExGauss"
    BOOST_CHECK_EQUAL( result["modifiedPeak"]["skewType"].get<string>(), "ExGauss" );
  }
  // Verify skew parameters are in the response
  if( result["modifiedPeak"].contains( "skewParams" ) )
    BOOST_CHECK( result["modifiedPeak"]["skewParams"].contains( "skewPar0" ) );

  // Set back to NoSkew
  params = json::object();
  params["energy"] = single_peak_energy;
  params["skewType"] = "NoSkew";
  params["refit"] = false;
  BOOST_REQUIRE_NO_THROW( result = registry.executeTool( "edit_analysis_peak", params, fixture.m_interspec ) );
  BOOST_CHECK( result["success"].get<bool>() );


  // === Test: Set skew type + params + fitFor in one call, no refit ===
  params = json::object();
  params["energy"] = single_peak_energy;
  params["skewType"] = "CrystalBall";
  params["skewPar0"] = 2.0;
  params["skewPar1"] = 8.0;
  params["fitForSkewPar0"] = false;
  params["fitForSkewPar1"] = false;
  params["refit"] = false;
  BOOST_REQUIRE_NO_THROW( result = registry.executeTool( "edit_analysis_peak", params, fixture.m_interspec ) );
  BOOST_CHECK( result["success"].get<bool>() );
  BOOST_CHECK( result["refitPerformed"].get<bool>() == false );
  if( result["modifiedPeak"].contains( "skewType" ) )
    BOOST_CHECK_EQUAL( result["modifiedPeak"]["skewType"].get<string>(), "CrystalBall" );
  if( result["modifiedPeak"].contains( "skewParams" ) )
  {
    BOOST_CHECK_CLOSE( result["modifiedPeak"]["skewParams"]["skewPar0"].get<double>(), 2.0, 0.1 );
    BOOST_CHECK_CLOSE( result["modifiedPeak"]["skewParams"]["skewPar1"].get<double>(), 8.0, 0.1 );
  }
  if( result["modifiedPeak"].contains( "fitFor" ) )
  {
    BOOST_CHECK_EQUAL( result["modifiedPeak"]["fitFor"]["skewPar0"].get<bool>(), false );
    BOOST_CHECK_EQUAL( result["modifiedPeak"]["fitFor"]["skewPar1"].get<bool>(), false );
  }

  // Reset skew
  params = json::object();
  params["energy"] = single_peak_energy;
  params["skewType"] = "NoSkew";
  params["refit"] = false;
  BOOST_REQUIRE_NO_THROW( result = registry.executeTool( "edit_analysis_peak", params, fixture.m_interspec ) );
  BOOST_CHECK( result["success"].get<bool>() );


  // === Test: Set continuum type (suppress refit to avoid potential fit issues) ===
  params = json::object();
  params["energy"] = single_peak_energy;
  params["continuumType"] = "Quadratic";
  params["refit"] = false;
  BOOST_REQUIRE_NO_THROW( result = registry.executeTool( "edit_analysis_peak", params, fixture.m_interspec ) );
  BOOST_CHECK( result["success"].get<bool>() );
  BOOST_CHECK_EQUAL( result["refitPerformed"].get<bool>(), false );
  if( result["modifiedPeak"].contains( "continuumType" ) )
  {
    BOOST_CHECK_EQUAL( result["modifiedPeak"]["continuumType"].get<string>(), "Quadratic" );
  }

  // Reset continuum to Linear
  params = json::object();
  params["energy"] = single_peak_energy;
  params["continuumType"] = "Linear";
  params["refit"] = false;
  BOOST_REQUIRE_NO_THROW( result = registry.executeTool( "edit_analysis_peak", params, fixture.m_interspec ) );
  BOOST_CHECK( result["success"].get<bool>() );


  // === Test: Set fit-for flags only — should NOT refit ===
  params = json::object();
  params["energy"] = single_peak_energy;
  params["fitForMean"] = false;
  params["fitForFwhm"] = false;
  params["fitForAmplitude"] = true;
  BOOST_REQUIRE_NO_THROW( result = registry.executeTool( "edit_analysis_peak", params, fixture.m_interspec ) );
  BOOST_CHECK( result["success"].get<bool>() );
  BOOST_CHECK_EQUAL( result["refitPerformed"].get<bool>(), false );
  if( result["modifiedPeak"].contains( "fitFor" ) )
  {
    BOOST_CHECK_EQUAL( result["modifiedPeak"]["fitFor"]["mean"].get<bool>(), false );
    BOOST_CHECK_EQUAL( result["modifiedPeak"]["fitFor"]["fwhm"].get<bool>(), false );
    BOOST_CHECK_EQUAL( result["modifiedPeak"]["fitFor"]["amplitude"].get<bool>(), true );
  }

  // Reset fit-for flags
  params = json::object();
  params["energy"] = single_peak_energy;
  params["fitForMean"] = true;
  params["fitForFwhm"] = true;
  BOOST_REQUIRE_NO_THROW( result = registry.executeTool( "edit_analysis_peak", params, fixture.m_interspec ) );
  BOOST_CHECK( result["success"].get<bool>() );


  // === Test: Set mean energy + suppress refit ===
  const double original_energy = result["modifiedPeak"]["energy"].get<double>();
  const double shifted_energy = original_energy + 0.5;

  params = json::object();
  params["energy"] = original_energy;
  params["meanEnergy"] = shifted_energy;
  params["refit"] = false;
  BOOST_REQUIRE_NO_THROW( result = registry.executeTool( "edit_analysis_peak", params, fixture.m_interspec ) );
  BOOST_CHECK( result["success"].get<bool>() );
  BOOST_CHECK_EQUAL( result["refitPerformed"].get<bool>(), false );
  BOOST_CHECK_CLOSE( result["modifiedPeak"]["energy"].get<double>(), shifted_energy, 0.1 );

  // Put it back
  params = json::object();
  params["energy"] = shifted_energy;
  params["meanEnergy"] = original_energy;
  params["refit"] = false;
  BOOST_REQUIRE_NO_THROW( result = registry.executeTool( "edit_analysis_peak", params, fixture.m_interspec ) );
  BOOST_CHECK( result["success"].get<bool>() );


  // === Test: Set ROI bounds with refit suppressed ===
  params = json::object();
  params["energy"] = single_peak_energy;
  params["roiLowerEnergy"] = single_peak_energy - 15.0;
  params["roiUpperEnergy"] = single_peak_energy + 15.0;
  params["refit"] = false;
  BOOST_REQUIRE_NO_THROW( result = registry.executeTool( "edit_analysis_peak", params, fixture.m_interspec ) );
  BOOST_CHECK( result["success"].get<bool>() );
  BOOST_CHECK_EQUAL( result["refitPerformed"].get<bool>(), false );
  if( result["modifiedPeak"].contains( "roiLowerEnergy" ) )
  {
    BOOST_CHECK( result["modifiedPeak"]["roiLowerEnergy"].get<double>() <= (single_peak_energy - 14.0) );
    BOOST_CHECK( result["modifiedPeak"]["roiUpperEnergy"].get<double>() >= (single_peak_energy + 14.0) );
  }


  // === Test: Metadata-only changes — no refit ===
  params = json::object();
  params["energy"] = single_peak_energy;
  params["userLabel"] = "Ra226 test peak";
  params["color"] = "#00FF00";
  BOOST_REQUIRE_NO_THROW( result = registry.executeTool( "edit_analysis_peak", params, fixture.m_interspec ) );
  BOOST_CHECK( result["success"].get<bool>() );
  BOOST_CHECK_EQUAL( result["refitPerformed"].get<bool>(), false );


  // === Test: Usage flags ===
  params = json::object();
  params["energy"] = single_peak_energy;
  params["useForShieldingSourceFit"] = true;
  params["useForEnergyCalibration"] = false;
  params["useForManualRelEff"] = false;
  BOOST_REQUIRE_NO_THROW( result = registry.executeTool( "edit_analysis_peak", params, fixture.m_interspec ) );
  BOOST_CHECK( result["success"].get<bool>() );
  BOOST_CHECK_EQUAL( result["modifiedPeak"]["useForShieldingSourceFit"].get<bool>(), true );
  BOOST_CHECK_EQUAL( result["modifiedPeak"]["useForEnergyCalibration"].get<bool>(), false );
  BOOST_CHECK_EQUAL( result["modifiedPeak"]["useForManualRelEff"].get<bool>(), false );


  // === Test: Multi-property edit in one call (fwhm + amplitude + label, suppress refit) ===
  params = json::object();
  params["energy"] = single_peak_energy;
  params["fwhm"] = 3.0;
  params["amplitude"] = 500.0;
  params["userLabel"] = "Manually set params";
  params["refit"] = false;
  BOOST_REQUIRE_NO_THROW( result = registry.executeTool( "edit_analysis_peak", params, fixture.m_interspec ) );
  BOOST_CHECK( result["success"].get<bool>() );
  BOOST_CHECK_EQUAL( result["refitPerformed"].get<bool>(), false );
  BOOST_CHECK_CLOSE( result["modifiedPeak"]["fwhm"].get<double>(), 3.0, 0.1 );
  BOOST_CHECK_CLOSE( result["modifiedPeak"]["amplitude"].get<double>(), 500.0, 1.0 );


  // === Test: Force refit on metadata-only change ===
  // Refit to get the peak back to good parameters first
  params = json::object();
  params["energy"] = single_peak_energy;
  params["refit"] = true;
  BOOST_REQUIRE_NO_THROW( result = registry.executeTool( "edit_analysis_peak", params, fixture.m_interspec ) );
  BOOST_CHECK( result["success"].get<bool>() );
  // The refit should have been attempted (may or may not succeed fully)
  // Now test that refit flag is honored for metadata-only change
  params = json::object();
  params["energy"] = single_peak_energy;
  params["userLabel"] = "Force refit test";
  params["refit"] = true;
  BOOST_REQUIRE_NO_THROW( result = registry.executeTool( "edit_analysis_peak", params, fixture.m_interspec ) );
  BOOST_CHECK( result["success"].get<bool>() );


  // === Tests on multi-peak ROI (if available) ===
  if( multi_peak_energy_1 > 0 )
  {
    // Edit one peak in a multi-peak ROI — verify sibling peaks are also in result
    params = json::object();
    params["energy"] = multi_peak_energy_1;
    params["skewType"] = "Bortel";
    params["refit"] = false;  // suppress refit to avoid fit failures on narrow peaks
    BOOST_REQUIRE_NO_THROW( result = registry.executeTool( "edit_analysis_peak", params, fixture.m_interspec ) );
    BOOST_CHECK( result["success"].get<bool>() );

    // The peaksInRoi should contain at least 2 peaks (the edited one + siblings)
    BOOST_CHECK( result.contains( "peaksInRoi" ) );
    if( result.contains( "peaksInRoi" ) && result["peaksInRoi"].is_array() )
    {
      BOOST_CHECK_GE( result["peaksInRoi"].size(), 2u );
      BOOST_TEST_MESSAGE( "Multi-peak ROI edit returned " << result["peaksInRoi"].size() << " peaks" );
    }

    // Reset skew on the multi-peak ROI peak
    params = json::object();
    params["energy"] = multi_peak_energy_1;
    params["skewType"] = "NoSkew";
    params["refit"] = false;
    BOOST_REQUIRE_NO_THROW( result = registry.executeTool( "edit_analysis_peak", params, fixture.m_interspec ) );
    BOOST_CHECK( result["success"].get<bool>() );

    // Set continuum type on multi-peak ROI (suppress refit)
    params = json::object();
    params["energy"] = multi_peak_energy_1;
    params["continuumType"] = "Quadratic";
    params["refit"] = false;
    BOOST_REQUIRE_NO_THROW( result = registry.executeTool( "edit_analysis_peak", params, fixture.m_interspec ) );
    BOOST_CHECK( result["success"].get<bool>() );
    if( result.contains( "peaksInRoi" ) )
      BOOST_CHECK_GE( result["peaksInRoi"].size(), 2u );

    // Set fit-for flags on one peak in multi-peak ROI (no refit expected)
    params = json::object();
    params["energy"] = multi_peak_energy_2;
    params["fitForMean"] = false;
    BOOST_REQUIRE_NO_THROW( result = registry.executeTool( "edit_analysis_peak", params, fixture.m_interspec ) );
    BOOST_CHECK( result["success"].get<bool>() );
    BOOST_CHECK_EQUAL( result["refitPerformed"].get<bool>(), false );
  }
  else
  {
    BOOST_TEST_MESSAGE( "No multi-peak ROI found in Ra226 fit — skipping multi-peak tests" );
  }


  // === Test: Structural actions ===
  // SplitFromRoi (only meaningful if multi-peak ROI exists)
  if( multi_peak_energy_1 > 0 )
  {
    params = json::object();
    params["energy"] = multi_peak_energy_1;
    params["action"] = "SplitFromRoi";
    BOOST_REQUIRE_NO_THROW( result = registry.executeTool( "edit_analysis_peak", params, fixture.m_interspec ) );
    BOOST_CHECK( result["success"].get<bool>() );
    // After split, should be exactly 1 peak in its ROI
    if( result.contains( "peaksInRoi" ) )
      BOOST_CHECK_EQUAL( result["peaksInRoi"].size(), 1u );

    // MergeWithRight to re-merge
    params = json::object();
    params["energy"] = multi_peak_energy_1;
    params["action"] = "MergeWithRight";
    BOOST_REQUIRE_NO_THROW( result = registry.executeTool( "edit_analysis_peak", params, fixture.m_interspec ) );
    BOOST_CHECK( result["success"].get<bool>() );
    if( result.contains( "peaksInRoi" ) )
      BOOST_CHECK_GE( result["peaksInRoi"].size(), 2u );
  }


  // === Test: Error cases ===

  // Invalid skew param index for type
  params = json::object();
  params["energy"] = single_peak_energy;
  params["skewType"] = "Bortel";   // 1 parameter only
  params["skewPar2"] = 1.0;        // Invalid for Bortel
  params["refit"] = false;
  result = registry.executeTool( "edit_analysis_peak", params, fixture.m_interspec );
  BOOST_CHECK_EQUAL( result["success"].get<bool>(), false );
  BOOST_TEST_MESSAGE( "Expected error: " << result["message"].get<string>() );

  // Invalid continuum type
  params = json::object();
  params["energy"] = single_peak_energy;
  params["continuumType"] = "NotAType";
  result = registry.executeTool( "edit_analysis_peak", params, fixture.m_interspec );
  BOOST_CHECK_EQUAL( result["success"].get<bool>(), false );

  // Invalid skew type
  params = json::object();
  params["energy"] = single_peak_energy;
  params["skewType"] = "NotASkew";
  result = registry.executeTool( "edit_analysis_peak", params, fixture.m_interspec );
  BOOST_CHECK_EQUAL( result["success"].get<bool>(), false );

  // ROI bounds invalid (lower >= upper)
  params = json::object();
  params["energy"] = single_peak_energy;
  params["roiLowerEnergy"] = single_peak_energy + 10.0;
  params["roiUpperEnergy"] = single_peak_energy - 10.0;
  params["refit"] = false;
  result = registry.executeTool( "edit_analysis_peak", params, fixture.m_interspec );
  BOOST_CHECK_EQUAL( result["success"].get<bool>(), false );

  // Invalid structural action
  params = json::object();
  params["energy"] = single_peak_energy;
  params["action"] = "NotAnAction";
  BOOST_CHECK_THROW( registry.executeTool( "edit_analysis_peak", params, fixture.m_interspec ), std::exception );

  // Energy not near any peak
  params = json::object();
  params["energy"] = 50.0;  // Very low energy, unlikely to have a peak
  params["skewType"] = "Bortel";
  result = registry.executeTool( "edit_analysis_peak", params, fixture.m_interspec );
  BOOST_CHECK_EQUAL( result["success"].get<bool>(), false );


  // === Test: DeletePeak ===
  // Delete one peak, then verify it's gone
  const double delete_energy = all_peak_energies.back();
  params = json::object();
  params["energy"] = delete_energy;
  params["action"] = "DeletePeak";
  BOOST_REQUIRE_NO_THROW( result = registry.executeTool( "edit_analysis_peak", params, fixture.m_interspec ) );
  BOOST_CHECK( result["success"].get<bool>() );

  // Verify it's gone — trying to edit at that energy should fail
  params = json::object();
  params["energy"] = delete_energy;
  params["userLabel"] = "Should fail";
  result = registry.executeTool( "edit_analysis_peak", params, fixture.m_interspec );
  BOOST_CHECK_EQUAL( result["success"].get<bool>(), false );

  BOOST_TEST_MESSAGE( "All edit_analysis_peak Ra226 tests passed" );
}//test_editAnalysisPeak_Ra226



namespace
{
  /** Loads the spectrum used by the add_analysis_peak tests - HPGe uranium, with the Pa-234m lines at
   742.81, 766.36, and 786.27 keV - as the foreground, and removes the analysis peaks saved in the
   file, so each test starts from a known state. */
  void load_uranium_without_peaks( InterSpec *interspec )
  {
    load_spectrum_as_foreground( interspec,
                                 SpecUtils::append_path( g_test_file_dir, "uranium_40pct_selfatten_HPGe_15cm.n42" ) );
    BOOST_REQUIRE( interspec->peakModel() );
    interspec->peakModel()->removeAllPeaks();
  }
}//namespace


// Legacy (single number `energy`) add_analysis_peak calls must behave exactly as before explicit-ROI
//  mode was added; this also prints the results, for comparing across code changes.
BOOST_AUTO_TEST_CASE( test_addAnalysisPeak_legacy_unchanged )
{
  InterSpecTestFixture fixture;
  const LlmTools::ToolRegistry &registry = fixture.llmToolRegistry();
  load_uranium_without_peaks( fixture.m_interspec );

  for( const double energy : { 766.4, 1001.0, 742.8 } )
  {
    json params = json::object();
    params["energy"] = energy;
    json result;
    BOOST_REQUIRE_NO_THROW( result = registry.executeTool( "add_analysis_peak", params, fixture.m_interspec ) );
    BOOST_CHECK( result.contains("_visuals") );
    result.erase( "_visuals" );  // the SVG preview of the fit
    BOOST_TEST_MESSAGE( "LEGACY_RESULT " << energy << ": " << result.dump() );

    BOOST_REQUIRE_MESSAGE( result.contains("fitPeakEnergy"), "No fit at " << energy << ": " << result.dump() );
    BOOST_CHECK_LT( fabs( result["fitPeakEnergy"].get<double>() - energy ), 1.0 );

    std::set<std::string> keys;
    for( const auto &[key, value] : result.items() )
      keys.insert( key );
    const std::set<std::string> expected_keys{ "roi", "fitPeakEnergy", "status" };
    BOOST_CHECK_MESSAGE( keys == expected_keys, "Unexpected keys in legacy result: " << result.dump() );
  }//for( const double energy : ... )
}//test_addAnalysisPeak_legacy_unchanged


namespace
{
  /** The analysis peaks of the displayed foreground. */
  std::vector<std::shared_ptr<const PeakDef>> foreground_peaks( InterSpec *interspec )
  {
    const std::shared_ptr<const std::deque<std::shared_ptr<const PeakDef>>> peaks = interspec->peakModel()->peaks();
    return peaks ? std::vector<std::shared_ptr<const PeakDef>>( begin(*peaks), end(*peaks) )
                 : std::vector<std::shared_ptr<const PeakDef>>{};
  }

  /** The foreground analysis peak nearest `energy`, if within `tolerance` keV. */
  std::shared_ptr<const PeakDef> foreground_peak_near( InterSpec *interspec, const double energy, const double tolerance = 1.0 )
  {
    std::shared_ptr<const PeakDef> nearest;
    for( const std::shared_ptr<const PeakDef> &p : foreground_peaks( interspec ) )
    {
      if( !nearest || (fabs(p->mean() - energy) < fabs(nearest->mean() - energy)) )
        nearest = p;
    }
    return (nearest && (fabs(nearest->mean() - energy) <= tolerance)) ? nearest : nullptr;
  }

  /** Runs add_analysis_peak, requiring the result is not an error. */
  json add_peak_ok( const LlmTools::ToolRegistry &registry, const json &params, InterSpec *interspec )
  {
    json result;
    BOOST_REQUIRE_NO_THROW( result = registry.executeTool( "add_analysis_peak", params, interspec ) );
    BOOST_REQUIRE_MESSAGE( !result.contains("error") && result.contains("roi"),
                           "add_analysis_peak " << params.dump() << " failed: " << result.dump() );
    result.erase( "_visuals" );
    BOOST_TEST_MESSAGE( "add_analysis_peak " << params.dump() << " -> " << result.dump() );
    return result;
  }

  /** Runs add_analysis_peak, requiring it fails (either by throwing, or with an 'error' field), with a
   message containing `phrase` (case-insensitive). */
  void add_peak_fails( const LlmTools::ToolRegistry &registry, const json &params, InterSpec *interspec,
                       const std::string &phrase )
  {
    std::string error_msg;
    try
    {
      const json result = registry.executeTool( "add_analysis_peak", params, interspec );
      BOOST_CHECK_MESSAGE( result.contains("error"), "Expected an error for " << params.dump() << ", got: " << result.dump() );
      if( result.contains("error") )
        error_msg = result["error"].get<std::string>();
    }catch( const std::exception &e )
    {
      error_msg = e.what();
    }

    BOOST_TEST_MESSAGE( "Expected error for " << params.dump() << ": " << error_msg );
    BOOST_CHECK_MESSAGE( SpecUtils::icontains( error_msg, phrase ),
                         "Error for " << params.dump() << " was '" << error_msg << "', expected it to contain '" << phrase << "'" );
  }
}//namespace


// The example from the tool's design: one call creating a 702-800 keV ROI, with a linear continuum,
//  and the three Pa-234m peaks.
BOOST_AUTO_TEST_CASE( test_addAnalysisPeak_explicit_roi )
{
  InterSpecTestFixture fixture;
  const LlmTools::ToolRegistry &registry = fixture.llmToolRegistry();
  load_uranium_without_peaks( fixture.m_interspec );

  const double truth[3] = { 742.81, 766.36, 786.27 };

  json params = json::object();
  params["energy"] = json::array( { 742.8, 766.4, 786.25 } );
  params["roiLowerEnergy"] = 702.0;
  params["roiUpperEnergy"] = 800.0;
  params["continuumType"] = "Linear";
  params["source"] = "U238";
  const json result = add_peak_ok( registry, params, fixture.m_interspec );

  // Response shape
  BOOST_CHECK( result.contains("fitPeakEnergy") );
  BOOST_CHECK( !result.contains("removedPeaks") );
  BOOST_CHECK_EQUAL( result["status"].get<std::string>(), "success" );
  const json &roi = result["roi"];
  BOOST_CHECK_CLOSE( roi["lowerEnergy"].get<double>(), 702.0, 0.01 );
  BOOST_CHECK_CLOSE( roi["upperEnergy"].get<double>(), 800.0, 0.01 );
  BOOST_CHECK_EQUAL( roi["continuumType"].get<std::string>(), "Linear" );
  BOOST_REQUIRE_EQUAL( roi["peaks"].size(), 3 );
  for( size_t i = 0; i < 3; ++i )
  {
    BOOST_CHECK_LT( fabs( roi["peaks"][i]["energy"].get<double>() - truth[i] ), 0.5 );
    BOOST_CHECK_EQUAL( roi["peaks"][i]["source"]["nuclide"].get<std::string>(), "U238" );
  }

  // In the analysis peaks, the three peaks share one Linear continuum covering the requested range
  const std::vector<std::shared_ptr<const PeakDef>> peaks = foreground_peaks( fixture.m_interspec );
  BOOST_REQUIRE_EQUAL( peaks.size(), 3 );
  const std::shared_ptr<const PeakContinuum> cont = peaks[0]->continuum();
  for( size_t i = 0; i < 3; ++i )
  {
    BOOST_CHECK( peaks[i]->continuum() == cont );
    BOOST_CHECK( peaks[i]->gausPeak() );
    BOOST_CHECK_LT( fabs( peaks[i]->mean() - truth[i] ), 0.5 );
    BOOST_REQUIRE( peaks[i]->parentNuclide() );
    BOOST_CHECK_EQUAL( peaks[i]->parentNuclide()->symbol, "U238" );
  }
  BOOST_CHECK( cont->type() == PeakContinuum::OffsetType::Linear );
  BOOST_CHECK_CLOSE( cont->lowerEnergy(), 702.0, 0.01 );
  BOOST_CHECK_CLOSE( cont->upperEnergy(), 800.0, 0.01 );
}//test_addAnalysisPeak_explicit_roi


// An existing analysis peak at a requested energy is replaced (and the new peak, without a source given,
//  keeps the replaced peak's source), peaks elsewhere are untouched, and the change can be undone.
BOOST_AUTO_TEST_CASE( test_addAnalysisPeak_explicit_roi_replaces_overlapping )
{
  InterSpecTestFixture fixture;
  const LlmTools::ToolRegistry &registry = fixture.llmToolRegistry();
  load_uranium_without_peaks( fixture.m_interspec );

  json params = json::object();
  params["energy"] = 766.4;
  params["source"] = "U238";
  add_peak_ok( registry, params, fixture.m_interspec );

  params = json::object();
  params["energy"] = 1001.0;
  add_peak_ok( registry, params, fixture.m_interspec );

  const std::shared_ptr<const PeakDef> orig_766 = foreground_peak_near( fixture.m_interspec, 766.4 );
  const std::shared_ptr<const PeakDef> orig_1001 = foreground_peak_near( fixture.m_interspec, 1001.0 );
  BOOST_REQUIRE( orig_766 && orig_1001 );
  BOOST_REQUIRE( orig_766->parentNuclide() );
  const std::vector<std::shared_ptr<const PeakDef>> peaks_before = foreground_peaks( fixture.m_interspec );

  params = json::object();
  params["energy"] = json::array( { 742.8, 766.4, 786.25 } );
  params["roiLowerEnergy"] = 702.0;
  params["roiUpperEnergy"] = 800.0;
  const json result = add_peak_ok( registry, params, fixture.m_interspec );

  BOOST_REQUIRE( result.contains("removedPeaks") );
  BOOST_REQUIRE_EQUAL( result["removedPeaks"].size(), 1 );
  BOOST_CHECK_LT( fabs( result["removedPeaks"][0]["energy"].get<double>() - orig_766->mean() ), 0.01 );
  BOOST_CHECK_EQUAL( result["removedPeaks"][0]["source"].get<std::string>(), "U238" );

  const std::vector<std::shared_ptr<const PeakDef>> peaks_after = foreground_peaks( fixture.m_interspec );
  BOOST_CHECK_EQUAL( peaks_after.size(), 4 );
  BOOST_CHECK( std::find( begin(peaks_after), end(peaks_after), orig_766 ) == end(peaks_after) );
  BOOST_CHECK( std::find( begin(peaks_after), end(peaks_after), orig_1001 ) != end(peaks_after) );

  // The replacement 766 keV peak keeps the U238 source, the other new peaks have none
  const std::shared_ptr<const PeakDef> new_766 = foreground_peak_near( fixture.m_interspec, 766.4 );
  BOOST_REQUIRE( new_766 );
  BOOST_REQUIRE( new_766->parentNuclide() );
  BOOST_CHECK_EQUAL( new_766->parentNuclide()->symbol, "U238" );
  const std::shared_ptr<const PeakDef> new_742 = foreground_peak_near( fixture.m_interspec, 742.8 );
  BOOST_REQUIRE( new_742 );
  BOOST_CHECK( !new_742->parentNuclide() );
  BOOST_CHECK( new_742->continuum() == new_766->continuum() );

  // Undo restores the peaks from before the explicit-ROI call
  UndoRedoManager * const undo = fixture.m_interspec->undoRedoManager();
  BOOST_TEST_MESSAGE( "Undo manager " << (undo ? "present" : "absent") << ", canUndo=" << (undo && undo->canUndo()) );
  BOOST_REQUIRE_MESSAGE( undo && undo->canUndo(), "Undo/redo is not available in the test environment" );
  undo->executeUndo();
  const std::vector<std::shared_ptr<const PeakDef>> peaks_undone = foreground_peaks( fixture.m_interspec );
  BOOST_CHECK_EQUAL( peaks_undone.size(), peaks_before.size() );
  BOOST_CHECK( foreground_peak_near( fixture.m_interspec, 742.8 ) == nullptr );
  const std::shared_ptr<const PeakDef> undone_766 = foreground_peak_near( fixture.m_interspec, 766.4 );
  BOOST_REQUIRE( undone_766 );
  BOOST_CHECK_CLOSE( undone_766->mean(), orig_766->mean(), 1.0E-6 );
  BOOST_CHECK_CLOSE( undone_766->continuum()->lowerEnergy(), orig_766->continuum()->lowerEnergy(), 1.0E-6 );
}//test_addAnalysisPeak_explicit_roi_replaces_overlapping


// With both ROI bounds given, an existing ROI overlapping the new one is: left as-is if none of its
//  peaks are inside the new ROI (they just share an edge); combined if all its peaks are inside, or at
//  least half of it is (its peaks are then fit with the requested ones); and otherwise refused.
BOOST_AUTO_TEST_CASE( test_addAnalysisPeak_explicit_roi_overlap_rules )
{
  InterSpecTestFixture fixture;
  const LlmTools::ToolRegistry &registry = fixture.llmToolRegistry();
  load_uranium_without_peaks( fixture.m_interspec );

  json params = json::object();
  params["energy"] = json::array( { 742.8 } );
  params["roiLowerEnergy"] = 730.0;
  params["roiUpperEnergy"] = 760.0;
  params["source"] = "U238";
  add_peak_ok( registry, params, fixture.m_interspec );
  const std::shared_ptr<const PeakDef> orig_742 = foreground_peak_near( fixture.m_interspec, 742.8 );
  BOOST_REQUIRE( orig_742 );

  // Shares 755-760 keV with the 730-760 keV ROI, but neither has a peak in the other: both kept
  params = json::object();
  params["energy"] = json::array( { 766.4, 786.25 } );
  params["roiLowerEnergy"] = 755.0;
  params["roiUpperEnergy"] = 800.0;
  json result = add_peak_ok( registry, params, fixture.m_interspec );
  BOOST_CHECK( !result.contains("removedPeaks") );
  BOOST_CHECK_EQUAL( foreground_peaks( fixture.m_interspec ).size(), 3 );
  BOOST_CHECK( foreground_peak_near( fixture.m_interspec, 742.8 ) == orig_742 );

  // Contains the 766 keV peak of the 755-800 keV ROI, but not its 786 keV peak, and covers only a
  //  third of it: refused
  params = json::object();
  params["energy"] = json::array( { 766.4 } );
  params["roiLowerEnergy"] = 760.0;
  params["roiUpperEnergy"] = 775.0;
  add_peak_fails( registry, params, fixture.m_interspec, "less than half of it" );
  BOOST_CHECK_EQUAL( foreground_peaks( fixture.m_interspec ).size(), 3 );

  // Contains all the peaks of the 730-760 keV ROI (although only a third of its range): its peak is
  //  replaced by the requested one at the same energy, keeping the source
  params = json::object();
  params["energy"] = json::array( { 742.8 } );
  params["roiLowerEnergy"] = 736.0;
  params["roiUpperEnergy"] = 750.0;
  result = add_peak_ok( registry, params, fixture.m_interspec );
  BOOST_REQUIRE( result.contains("removedPeaks") );
  BOOST_REQUIRE_EQUAL( result["removedPeaks"].size(), 1 );
  BOOST_CHECK_LT( fabs( result["removedPeaks"][0]["energy"].get<double>() - orig_742->mean() ), 0.02 );
  const std::shared_ptr<const PeakDef> new_742 = foreground_peak_near( fixture.m_interspec, 742.8 );
  BOOST_REQUIRE( new_742 && (new_742 != orig_742) );
  BOOST_CHECK_EQUAL( new_742->sourceName(), "U238" );
  BOOST_CHECK_CLOSE( new_742->continuum()->lowerEnergy(), 736.0, 0.01 );
  BOOST_CHECK_CLOSE( new_742->continuum()->upperEnergy(), 750.0, 0.01 );
  BOOST_CHECK_EQUAL( foreground_peaks( fixture.m_interspec ).size(), 3 );

  // Covers over half of the 755-800 keV ROI, but not its 786 keV peak, which would be co-fit:
  //  refused, rather than silently deleting or distorting a peak outside the given range
  params = json::object();
  params["energy"] = json::array( { 770.0 } );
  params["roiLowerEnergy"] = 752.0;
  params["roiUpperEnergy"] = 782.0;
  add_peak_fails( registry, params, fixture.m_interspec, "is outside the ROI" );
  BOOST_CHECK_EQUAL( foreground_peaks( fixture.m_interspec ).size(), 3 );

  // Covering the whole 755-800 keV ROI, a new peak is added to it: the existing peaks are co-fit
  //  (not replaced), all in one ROI
  const std::shared_ptr<const PeakDef> orig_786 = foreground_peak_near( fixture.m_interspec, 786.25 );
  BOOST_REQUIRE( orig_786 );
  params = json::object();
  params["energy"] = json::array( { 776.0 } );
  params["roiLowerEnergy"] = 755.0;
  params["roiUpperEnergy"] = 800.0;
  params["DoNotAddToAnalysisPeaks"] = true;
  result = add_peak_ok( registry, params, fixture.m_interspec );
  BOOST_CHECK( !result.contains("removedPeaks") );
  BOOST_CHECK_EQUAL( result["roi"]["peaks"].size(), 3 );
  BOOST_CHECK( foreground_peak_near( fixture.m_interspec, 786.25 ) == orig_786 );  // DoNotAdd: unchanged
}//test_addAnalysisPeak_explicit_roi_overlap_rules


// Default ROI range/continuum, a single number with ROI parameters, DoNotAddToAnalysisPeaks, and the
//  background spectrum.
BOOST_AUTO_TEST_CASE( test_addAnalysisPeak_explicit_roi_defaults_and_options )
{
  InterSpecTestFixture fixture;
  const LlmTools::ToolRegistry &registry = fixture.llmToolRegistry();
  load_uranium_without_peaks( fixture.m_interspec );

  // An array of energies with nothing else: the ROI and its continuum are chosen from the data by the
  //  policy every peak fit shares (PeakRoiPolicy) - here a step continuum, as the dominant 766 keV line
  //  has a clear step under it - with the ROI past the outer peaks.
  json params = json::object();
  params["energy"] = json::array( { 786.25, 742.8, 766.4 } );  // order shouldnt matter
  params["DoNotAddToAnalysisPeaks"] = true;
  json result = add_peak_ok( registry, params, fixture.m_interspec );
  {
    const json &roi = result["roi"];
    BOOST_REQUIRE_EQUAL( roi["peaks"].size(), 3 );
    BOOST_CHECK_EQUAL( roi["continuumType"].get<std::string>(), "FlatStepCDF" );
    const double low_fwhm = roi["peaks"][0]["fwhm"].get<double>();
    const double high_fwhm = roi["peaks"][2]["fwhm"].get<double>();
    BOOST_CHECK_LE( roi["lowerEnergy"].get<double>(), 742.8 - 1.4*low_fwhm );
    BOOST_CHECK_GE( roi["upperEnergy"].get<double>(), 786.25 + 1.4*high_fwhm );
    BOOST_CHECK_GT( roi["lowerEnergy"].get<double>(), 700.0 );
    BOOST_CHECK_LT( roi["upperEnergy"].get<double>(), 830.0 );
  }

  // DoNotAddToAnalysisPeaks: nothing added
  BOOST_CHECK( foreground_peaks( fixture.m_interspec ).empty() );

  // A single number, with ROI parameters, is explicit ROI mode
  params = json::object();
  params["energy"] = 766.4;
  params["roiLowerEnergy"] = 755.0;
  params["roiUpperEnergy"] = 777.0;
  params["continuumType"] = "Quadratic";
  result = add_peak_ok( registry, params, fixture.m_interspec );
  BOOST_CHECK( result.contains("fitPeakEnergy") );
  BOOST_CHECK_CLOSE( result["roi"]["lowerEnergy"].get<double>(), 755.0, 0.01 );
  BOOST_CHECK_CLOSE( result["roi"]["upperEnergy"].get<double>(), 777.0, 0.01 );
  BOOST_CHECK_EQUAL( result["roi"]["continuumType"].get<std::string>(), "Quadratic" );
  BOOST_REQUIRE_EQUAL( result["roi"]["peaks"].size(), 1 );
  BOOST_CHECK_LT( fabs( result["roi"]["peaks"][0]["energy"].get<double>() - 766.36 ), 0.5 );
  BOOST_CHECK_EQUAL( foreground_peaks( fixture.m_interspec ).size(), 1 );

  // A CDF-step continuum (its integral depends on the peaks, so needs care when starting the fit)
  params = json::object();
  params["energy"] = json::array( { 766.4 } );
  params["roiLowerEnergy"] = 755.0;
  params["roiUpperEnergy"] = 777.0;
  params["continuumType"] = "FlatStepCDF";
  params["DoNotAddToAnalysisPeaks"] = true;
  result = add_peak_ok( registry, params, fixture.m_interspec );
  BOOST_CHECK_EQUAL( result["roi"]["continuumType"].get<std::string>(), "FlatStepCDF" );
  BOOST_CHECK( !result.contains("removedPeaks") );  // nothing is removed when not adding peaks
  BOOST_CHECK_EQUAL( foreground_peaks( fixture.m_interspec ).size(), 1 );
  BOOST_REQUIRE_EQUAL( result["roi"]["peaks"].size(), 1 );
  BOOST_CHECK_LT( fabs( result["roi"]["peaks"][0]["energy"].get<double>() - 766.36 ), 0.5 );

  // Arrays given as JSON strings, and a per-peak source array
  params = json::object();
  params["energy"] = "[742.8, 786.25]";
  params["source"] = json::array( { "U238", "" } );
  params["roiLowerEnergy"] = 735.0;
  params["roiUpperEnergy"] = 750.0;
  add_peak_fails( registry, params, fixture.m_interspec, "not inside the ROI" );
  params["roiUpperEnergy"] = 754.0;
  params["energy"] = "[742.8, 749.5]";
  result = add_peak_ok( registry, params, fixture.m_interspec );
  BOOST_REQUIRE_EQUAL( result["roi"]["peaks"].size(), 2 );
  BOOST_CHECK_EQUAL( result["roi"]["peaks"][0]["source"]["nuclide"].get<std::string>(), "U238" );
  BOOST_CHECK( !result["roi"]["peaks"][1].contains("source") );

  // Background spectrum: the K-40 line of the Detective-X background (loading the foreground above
  //  unloaded the fixture's background)
  {
    const std::string back_file = SpecUtils::append_path( InterSpec::staticDataDirectory(),
                                    "reference_spectra/Common_Field_Nuclides/Detective X/background.txt" );
    auto back_meas = std::make_shared<SpecMeas>();
    BOOST_REQUIRE( back_meas->load_file( back_file, SpecUtils::ParserType::Auto, back_file ) );
    const std::shared_ptr<const SpecUtils::Measurement> m = back_meas->measurement_at_index( 0 );
    BOOST_REQUIRE( m );
    fixture.m_interspec->setSpectrum( back_meas, {m->sample_number()}, SpecUtils::SpectrumType::Background, {} );
  }
  params = json::object();
  params["energy"] = json::array( { 1460.8 } );
  params["roiLowerEnergy"] = 1450.0;
  params["roiUpperEnergy"] = 1472.0;
  params["specType"] = "Background";
  params["source"] = "K40";
  const size_t num_fore_before = foreground_peaks( fixture.m_interspec ).size();
  result = add_peak_ok( registry, params, fixture.m_interspec );
  BOOST_CHECK_LT( fabs( result["roi"]["peaks"][0]["energy"].get<double>() - 1460.8 ), 1.0 );
  BOOST_CHECK_EQUAL( foreground_peaks( fixture.m_interspec ).size(), num_fore_before );

  const std::shared_ptr<SpecMeas> back = fixture.m_interspec->measurment( SpecUtils::SpectrumType::Background );
  BOOST_REQUIRE( back );
  const auto back_peaks = back->peaks( fixture.m_interspec->displayedSamples( SpecUtils::SpectrumType::Background ) );
  BOOST_REQUIRE( back_peaks );
  BOOST_REQUIRE_EQUAL( back_peaks->size(), 1 );
  BOOST_CHECK_LT( fabs( back_peaks->front()->mean() - 1460.8 ), 1.0 );
  BOOST_REQUIRE( back_peaks->front()->parentNuclide() );
  BOOST_CHECK_EQUAL( back_peaks->front()->parentNuclide()->symbol, "K40" );
}//test_addAnalysisPeak_explicit_roi_defaults_and_options


// Invalid explicit-ROI requests give errors an LLM can act on, and change nothing.
BOOST_AUTO_TEST_CASE( test_addAnalysisPeak_explicit_roi_invalid_inputs )
{
  InterSpecTestFixture fixture;
  const LlmTools::ToolRegistry &registry = fixture.llmToolRegistry();
  load_uranium_without_peaks( fixture.m_interspec );
  InterSpec * const interspec = fixture.m_interspec;

  auto base_params = [](){
    json params = json::object();
    params["energy"] = json::array( { 742.8, 766.4, 786.25 } );
    params["roiLowerEnergy"] = 702.0;
    params["roiUpperEnergy"] = 800.0;
    return params;
  };

  json params = base_params();
  params["roiLowerEnergy"] = 800.0;
  params["roiUpperEnergy"] = 702.0;
  add_peak_fails( registry, params, interspec, "must be less than" );

  params = base_params();
  params["roiUpperEnergy"] = 780.0;
  add_peak_fails( registry, params, interspec, "is not inside the ROI" );

  params = base_params();
  params["roiUpperEnergy"] = 1.0E6;
  add_peak_fails( registry, params, interspec, "past the spectrum energy range" );

  params = base_params();
  params["energy"] = json::array( { 1.0E6 } );
  add_peak_fails( registry, params, interspec, "outside the spectrum energy range" );

  params = base_params();
  json eleven = json::array();
  for( int i = 0; i < 11; ++i )
    eleven.push_back( 705.0 + 8.0*i );
  params["energy"] = eleven;
  add_peak_fails( registry, params, interspec, "At most 10 peaks" );

  params = base_params();
  params["continuumType"] = "Hyperbolic";
  add_peak_fails( registry, params, interspec, "Invalid continuumType" );

  params = base_params();
  params["continuumType"] = "External";
  add_peak_fails( registry, params, interspec, "External" );

  params = base_params();
  params["source"] = json::array( { "U238", "U238" } );
  add_peak_fails( registry, params, interspec, "one entry per energy" );

  params = base_params();
  params["energy"] = json::array( { 766.4, 766.5 } );
  add_peak_fails( registry, params, interspec, "within half a FWHM" );

  params = base_params();
  params["energy"] = json::array( { 766.4 } );
  params["roiLowerEnergy"] = 766.0;
  params["roiUpperEnergy"] = 767.0;
  add_peak_fails( registry, params, interspec, "too few to fit" );

  params = base_params();
  params["source"] = "NotARealNuclide";
  add_peak_fails( registry, params, interspec, "not a valid nuclide" );

  BOOST_CHECK( foreground_peaks( interspec ).empty() );

  // A data-defined peak in the range is refused
  {
    const std::shared_ptr<const SpecUtils::Measurement> data = interspec->displayedHistogram( SpecUtils::SpectrumType::Foreground );
    BOOST_REQUIRE( data );
    const PeakDef data_defined( 760.0, 772.0, 766.4, data, nullptr );
    BOOST_REQUIRE( !data_defined.gausPeak() );
    interspec->peakModel()->addNewPeak( data_defined );
    BOOST_REQUIRE_EQUAL( foreground_peaks( interspec ).size(), 1 );

    add_peak_fails( registry, base_params(), interspec, "data-defined" );
    BOOST_CHECK_EQUAL( foreground_peaks( interspec ).size(), 1 );
  }
}//test_addAnalysisPeak_explicit_roi_invalid_inputs


// When two peaks overlap in the data, fitting one, and then the other, puts both peaks into a single
//  ROI, as a user double-clicking to add a peak next to an existing one would - whether the second peak
//  is given as a number (the peak search) or an array (exactly the requested peak).
BOOST_AUTO_TEST_CASE( test_addAnalysisPeak_sequential_overlapping_peaks )
{
  InterSpecTestFixture fixture;
  const LlmTools::ToolRegistry &registry = fixture.llmToolRegistry();
  InterSpec * const interspec = fixture.m_interspec;

  // Eu-152 1085.84 and 1089.74 keV, which overlap on the Detective-X HPGe
  load_spectrum_as_foreground( interspec, SpecUtils::append_path( InterSpec::staticDataDirectory(),
                                  "reference_spectra/Common_Field_Nuclides/Detective X/Eu152_Unshielded.txt" ) );

  const double e1 = 1085.84, e2 = 1089.74;
  std::map<bool,double> second_peak_areas;
  for( const bool second_as_array : { false, true } )
  {
    interspec->peakModel()->removeAllPeaks();

    json params = json::object();
    params["energy"] = e1;
    params["source"] = "Eu152";
    add_peak_ok( registry, params, interspec );
    BOOST_REQUIRE_EQUAL( foreground_peaks( interspec ).size(), 1 );

    params = json::object();
    params["energy"] = second_as_array ? json( json::array( { e2, e1 } ) ) : json( e2 );
    if( second_as_array )
      params["source"] = json::array( { "", "" } );  // e1 keeps its source, as it is replaced
    const json second = add_peak_ok( registry, params, interspec );

    const std::vector<std::shared_ptr<const PeakDef>> peaks = foreground_peaks( interspec );
    const std::shared_ptr<const PeakDef> p1 = foreground_peak_near( interspec, e1 );
    const std::shared_ptr<const PeakDef> p2 = foreground_peak_near( interspec, e2 );
    BOOST_TEST_INFO( "second peak " << (second_as_array ? "as array" : "as number") );
    BOOST_REQUIRE( p1 && p2 );
    BOOST_CHECK_EQUAL( peaks.size(), 2 );
    BOOST_CHECK( p1->continuum() == p2->continuum() );
    BOOST_CHECK_EQUAL( second["roi"]["peaks"].size(), 2 );
    BOOST_CHECK_EQUAL( p1->sourceName(), "Eu152" );
    BOOST_CHECK_LT( fabs( p2->mean() - e2 ), 0.3 );
    second_peak_areas[second_as_array] = p2->amplitude();
  }//for( const bool second_as_array : { false, true } )

  // A one-element array with no ROI parameters is the same as a number (the peak search).  Then
  //  check an explicit second peak, alone in the array, is combined with the existing ROI, giving
  //  about the same area as the peak search did.
  interspec->peakModel()->removeAllPeaks();
  json params = json::object();
  params["energy"] = json::array( { e1 } );
  params["source"] = "Eu152";
  add_peak_ok( registry, params, interspec );
  params = json::object();
  params["energy"] = json::array( { e2 } );
  params["continuumType"] = "Linear";  // makes it an explicit-ROI request
  const json second = add_peak_ok( registry, params, interspec );
  const std::shared_ptr<const PeakDef> p1 = foreground_peak_near( interspec, e1 );
  const std::shared_ptr<const PeakDef> p2 = foreground_peak_near( interspec, e2 );
  BOOST_REQUIRE( p1 && p2 );
  BOOST_CHECK( p1->continuum() == p2->continuum() );
  BOOST_CHECK_EQUAL( p1->sourceName(), "Eu152" );
  BOOST_CHECK( !second.contains("removedPeaks") );  // the existing peak was co-fit, not replaced
  BOOST_CHECK_CLOSE( p2->amplitude(), second_peak_areas[false], 15.0 );
  BOOST_TEST_MESSAGE( "1089.7 keV area: search " << second_peak_areas[false] << ", array of both "
                      << second_peak_areas[true] << ", explicit alone " << p2->amplitude() );
}//test_addAnalysisPeak_sequential_overlapping_peaks


// Several explicit-ROI calls prepared before any commits (as when an LLM makes parallel tool calls,
//  which are all started before the background fits finish) all succeed if they don't interact, and
//  a later one fails cleanly if an earlier one changed the peaks it depends on.
BOOST_AUTO_TEST_CASE( test_addAnalysisPeak_parallel_commits )
{
  InterSpecTestFixture fixture;
  InterSpec * const interspec = fixture.m_interspec;
  load_uranium_without_peaks( interspec );

  const auto make_opts = []( const std::vector<double> &energies ){
    AnalystChecks::FitPeakOptions opts;
    AnalystChecks::FitPeakOptions::ExplicitRoi roi;
    roi.energies = energies;
    opts.explicitRoi = roi;
    return opts;
  };

  // Independent ROIs
  {
    const std::vector<std::vector<double>> requests{ { 742.8, 766.4, 786.25 }, { 1001.0 }, { 258.2 } };
    std::vector<AnalystChecks::ExplicitRoiPreparedFit> prepared;
    for( const std::vector<double> &energies : requests )
      BOOST_REQUIRE_NO_THROW( prepared.push_back( AnalystChecks::prepare_explicit_roi_fit( make_opts(energies), interspec ) ) );
    for( AnalystChecks::ExplicitRoiPreparedFit &fit : prepared )
      BOOST_REQUIRE_NO_THROW( AnalystChecks::run_explicit_roi_fit( fit ) );
    for( AnalystChecks::ExplicitRoiPreparedFit &fit : prepared )
      BOOST_CHECK_NO_THROW( AnalystChecks::commit_explicit_roi_fit( fit, interspec ) );
    BOOST_CHECK_EQUAL( foreground_peaks( interspec ).size(), 5 );
  }

  // Two requests that both combine with the 1001 keV peak: the second fails, without changing anything
  {
    std::vector<AnalystChecks::ExplicitRoiPreparedFit> prepared;
    for( const std::vector<double> &energies : { std::vector<double>{ 1001.0 }, std::vector<double>{ 1001.0 } } )
      BOOST_REQUIRE_NO_THROW( prepared.push_back( AnalystChecks::prepare_explicit_roi_fit( make_opts(energies), interspec ) ) );
    for( AnalystChecks::ExplicitRoiPreparedFit &fit : prepared )
      BOOST_REQUIRE_NO_THROW( AnalystChecks::run_explicit_roi_fit( fit ) );
    BOOST_CHECK_NO_THROW( AnalystChecks::commit_explicit_roi_fit( prepared[0], interspec ) );
    const std::vector<std::shared_ptr<const PeakDef>> before = foreground_peaks( interspec );
    BOOST_CHECK_THROW( AnalystChecks::commit_explicit_roi_fit( prepared[1], interspec ), std::exception );
    BOOST_CHECK( foreground_peaks( interspec ) == before );
  }
}//test_addAnalysisPeak_parallel_commits


// The source aliases ('nuclide', etc.) work for multiple peaks too; a source array with a single
//  number gives a clear error, not a JSON type error.
BOOST_AUTO_TEST_CASE( test_addAnalysisPeak_source_params )
{
  InterSpecTestFixture fixture;
  const LlmTools::ToolRegistry &registry = fixture.llmToolRegistry();
  load_uranium_without_peaks( fixture.m_interspec );

  json params = json::object();
  params["energy"] = json::array( { 742.8, 766.4 } );
  params["nuclide"] = "U238";
  params["roiUpperEnergy"] = 776.0;
  json result = add_peak_ok( registry, params, fixture.m_interspec );
  for( const json &peak : result["roi"]["peaks"] )
    BOOST_CHECK_EQUAL( peak["source"]["nuclide"].get<std::string>(), "U238" );

  // A single energy with a one-element source array: the peak search, with the source
  params = json::object();
  params["energy"] = 1001.0;
  params["source"] = json::array( { "U238" } );
  result = add_peak_ok( registry, params, fixture.m_interspec );
  BOOST_CHECK( result.contains("fitPeakEnergy") );
  const std::shared_ptr<const PeakDef> p1001 = foreground_peak_near( fixture.m_interspec, 1001.0 );
  BOOST_REQUIRE( p1001 );
  BOOST_CHECK_EQUAL( p1001->sourceName(), "U238" );

  params = json::object();
  params["energy"] = 258.2;
  params["source"] = json::array( { "U238", "U238" } );
  add_peak_fails( registry, params, fixture.m_interspec, "one entry per energy" );

  // 'energies' alias
  params = json::object();
  params["energies"] = json::array( { 258.2 } );
  result = add_peak_ok( registry, params, fixture.m_interspec );
  BOOST_CHECK_LT( fabs( result["fitPeakEnergy"].get<double>() - 258.2 ), 1.0 );
}//test_addAnalysisPeak_source_params


// Requested peaks too close to resolve are refused; a peak forced where there is none is kept, but
//  flagged, and not used for activity or relative-efficiency fits.
BOOST_AUTO_TEST_CASE( test_addAnalysisPeak_weak_and_close_peaks )
{
  InterSpecTestFixture fixture;
  const LlmTools::ToolRegistry &registry = fixture.llmToolRegistry();
  load_uranium_without_peaks( fixture.m_interspec );

  // 748.2 keV has no peak (see test_addAnalysisPeak_explicit_roi_defaults_and_options)
  json params = json::object();
  params["energy"] = json::array( { 742.8, 748.2 } );
  params["roiLowerEnergy"] = 735.0;
  params["roiUpperEnergy"] = 754.0;
  const json result = add_peak_ok( registry, params, fixture.m_interspec );
  BOOST_REQUIRE( result.contains("warnings") );
  const std::shared_ptr<const PeakDef> empty_peak = foreground_peak_near( fixture.m_interspec, 748.2, 3.0 );
  BOOST_REQUIRE( empty_peak );
  if( empty_peak->amplitude() <= 0.0 )
  {
    BOOST_CHECK( !empty_peak->useForShieldingSourceFitUserPreference() );
    BOOST_CHECK( !empty_peak->useForManualRelEffUserPreference() );
  }
  BOOST_TEST_MESSAGE( "Forced empty peak: area " << empty_peak->amplitude() << ", warnings " << result["warnings"].dump() );

  // Within half a FWHM
  params = json::object();
  params["energy"] = json::array( { 766.0, 766.6 } );
  add_peak_fails( registry, params, fixture.m_interspec, "within half a FWHM" );
}//test_addAnalysisPeak_weak_and_close_peaks


// On a NaI spectrum: the ROI and continuum defaults, and the resolution estimate, are reasonable.
BOOST_AUTO_TEST_CASE( test_addAnalysisPeak_explicit_roi_nai )
{
  InterSpecTestFixture fixture;
  const LlmTools::ToolRegistry &registry = fixture.llmToolRegistry();
  load_spectrum_as_foreground( fixture.m_interspec, SpecUtils::append_path( InterSpec::staticDataDirectory(),
                                  "reference_spectra/Common_Field_Nuclides/IdentiFINDER-R500-NaI/Co60_Unshielded.txt" ) );
  fixture.m_interspec->peakModel()->removeAllPeaks();

  json params = json::object();
  params["energy"] = json::array( { 1173.2, 1332.5 } );
  params["source"] = "Co60";
  const json result = add_peak_ok( registry, params, fixture.m_interspec );
  const json &roi = result["roi"];
  BOOST_REQUIRE_EQUAL( roi["peaks"].size(), 2 );
  BOOST_CHECK_EQUAL( roi["continuumType"].get<std::string>(), "FlatStepCDF" );  // PeakRoiPolicy: a clear step under 1173 keV
  for( size_t i = 0; i < 2; ++i )
  {
    const double energy = roi["peaks"][i]["energy"].get<double>();
    const double fwhm = roi["peaks"][i]["fwhm"].get<double>();
    BOOST_CHECK_LT( fabs( energy - (i ? 1332.5 : 1173.2) ), 20.0 );
    BOOST_CHECK( (fwhm > 40.0) && (fwhm < 120.0) );  // ~7% resolution
  }
  // The default bounds are at least a FWHM past the outer peaks (PeakRoiPolicy's scintillator ROI core
  //  is 1.25 FWHM of its own width estimate, past the requested energies)
  BOOST_CHECK_LT( roi["lowerEnergy"].get<double>(), 1173.2 - 1.0*roi["peaks"][0]["fwhm"].get<double>() );
  BOOST_CHECK_GT( roi["upperEnergy"].get<double>(), 1332.5 + 1.0*roi["peaks"][1]["fwhm"].get<double>() );
}//test_addAnalysisPeak_explicit_roi_nai


// Each peak of a ROI gets its own line of a nuclide, even if the one next to it is much stronger
BOOST_AUTO_TEST_CASE( test_addAnalysisPeak_explicit_roi_nai_sources )
{
  InterSpecTestFixture fixture;
  const LlmTools::ToolRegistry &registry = fixture.llmToolRegistry();
  load_spectrum_as_foreground( fixture.m_interspec, SpecUtils::append_path( InterSpec::staticDataDirectory(),
                                  "reference_spectra/Common_Field_Nuclides/IdentiFINDER-R500-NaI/Ba133_Unshielded.txt" ) );

  for( const json &source : { json( "Ba133" ), json::array( { "Ba133 356.02 keV", "Ba133 383.85 keV" } ) } )
  {
    fixture.m_interspec->peakModel()->removeAllPeaks();
    json params = json::object();
    params["energy"] = json::array( { 356.0, 383.85 } );
    params["source"] = source;
    const json result = add_peak_ok( registry, params, fixture.m_interspec );
    const json &peaks = result["roi"]["peaks"];
    BOOST_REQUIRE_EQUAL( peaks.size(), 2 );
    BOOST_CHECK_LT( fabs( peaks[0]["source"]["energy"].get<double>() - 356.01 ), 0.02 );
    BOOST_CHECK_LT( fabs( peaks[1]["source"]["energy"].get<double>() - 383.85 ), 0.02 );
  }

  json params = json::object();
  params["energy"] = 380.0;
  params["source"] = "Ba133 383.85 keV";
  BOOST_REQUIRE_NO_THROW( registry.executeTool( "edit_analysis_peak", params, fixture.m_interspec ) );
  const std::shared_ptr<const PeakDef> peak = foreground_peak_near( fixture.m_interspec, 380.0, 15.0 );
  BOOST_REQUIRE( peak );
  BOOST_CHECK_LT( fabs( peak->gammaParticleEnergy() - 383.85 ), 0.02 );
}//test_addAnalysisPeak_explicit_roi_nai_sources


// Replacing or combining with an existing ROI keeps its continuum type if the user fixed that continuum
//  (a parameter not fit for); otherwise the ROI policy chooses it again (as a double-click does).
BOOST_AUTO_TEST_CASE( test_addAnalysisPeak_keeps_continuum_type )
{
  InterSpecTestFixture fixture;
  const LlmTools::ToolRegistry &registry = fixture.llmToolRegistry();
  load_uranium_without_peaks( fixture.m_interspec );

  json params = json::object();
  params["energy"] = json::array( { 1001.0 } );
  params["continuumType"] = "FlatStep";
  add_peak_ok( registry, params, fixture.m_interspec );

  // A continuum type given without fixing anything is not kept
  params = json::object();
  params["energy"] = json::array( { 1001.0, 1010.0 } );
  json result = add_peak_ok( registry, params, fixture.m_interspec );
  BOOST_CHECK_NE( result["roi"]["continuumType"].get<std::string>(), "FlatStep" );

  // A fixed continuum keeps its type
  fixture.m_interspec->peakModel()->removeAllPeaks();
  params = json::object();
  params["energy"] = json::array( { 1001.0 } );
  params["continuumType"] = "FlatStep";
  add_peak_ok( registry, params, fixture.m_interspec );

  const std::shared_ptr<const PeakDef> peak_1001 = foreground_peak_near( fixture.m_interspec, 1001.0 );
  BOOST_REQUIRE( peak_1001 );
  params = json::object();
  params["energy"] = peak_1001->mean();
  params["fitForContinuumCoef0"] = false;
  params["refit"] = false;
  BOOST_REQUIRE_NO_THROW( result = registry.executeTool( "edit_analysis_peak", params, fixture.m_interspec ) );
  BOOST_REQUIRE( result["success"].get<bool>() );

  params = json::object();
  params["energy"] = json::array( { 1001.0, 1010.0 } );
  result = add_peak_ok( registry, params, fixture.m_interspec );
  BOOST_CHECK_EQUAL( result["roi"]["continuumType"].get<std::string>(), "FlatStep" );
}//test_addAnalysisPeak_keeps_continuum_type


BOOST_AUTO_TEST_CASE( test_compact_rate_literals )
{
  // Rates print with at least two significant figures, and no digits that would cost characters.
  BOOST_CHECK_EQUAL( LlmTools::compact_rate( 0.0026999999999999997 ).dump(), "0.0027" );
  BOOST_CHECK_EQUAL( LlmTools::compact_rate( 909.27 ).dump(), "909" );
  BOOST_CHECK_EQUAL( LlmTools::compact_rate( 1234.5 ).dump(), "1235" );
  BOOST_CHECK_EQUAL( LlmTools::compact_rate( 1.23456E-05 ).dump(), "1.2e-05" );
  BOOST_CHECK_EQUAL( LlmTools::compact_rate( 3.14159 ).dump(), "3.1" );
  BOOST_CHECK_EQUAL( LlmTools::compact_rate( 2.99999 ).dump(), "3" );
  BOOST_CHECK_EQUAL( LlmTools::compact_rate( 12.34 ).dump(), "12" );
  BOOST_CHECK_EQUAL( LlmTools::compact_rate( 0.0 ).dump(), "0" );
  BOOST_CHECK( LlmTools::compact_rate( std::numeric_limits<double>::quiet_NaN() ).is_null() );

  const json j = { {"cps", LlmTools::compact_rate( 0.0026999999999999997 )} };
  BOOST_CHECK_EQUAL( j.dump(), "{\"cps\":0.0027}" );
}//test_compact_rate_literals


namespace
{
  /** Displays a `test_data/AnalystTests/` spectrum as the foreground, with no background. */
  void load_analyst_test_foreground( InterSpec *interspec, const std::string &filename )
  {
    const string path = SpecUtils::append_path( g_test_file_dir, "AnalystTests/" + filename );
    BOOST_REQUIRE_MESSAGE( SpecUtils::is_file(path), "Missing test file " << path );

    shared_ptr<SpecMeas> meas = make_shared<SpecMeas>();
    BOOST_REQUIRE( meas->load_file( path, SpecUtils::ParserType::Auto, path ) );
    BOOST_REQUIRE( !meas->sample_numbers().empty() );

    interspec->setSpectrum( nullptr, {}, SpecUtils::SpectrumType::Background, {} );
    interspec->setSpectrum( meas, { *meas->sample_numbers().begin() }, SpecUtils::SpectrumType::Foreground, {} );
    Wt::WApplication::instance()->processEvents();
  }//load_analyst_test_foreground(...)

  // NSDD January 2025 drill (LA-UR-24-33222): unshielded Pb-203 on HPGe.
  const char * const sm_q567 = "NSDD_2025Jan_Q567_Pb203_HPGe.CHN";
}//namespace


BOOST_AUTO_TEST_CASE( test_peak_rates_compact )
{
  InterSpecTestFixture fixture;
  const LlmTools::ToolRegistry &registry = fixture.llmToolRegistry();
  load_analyst_test_foreground( fixture.m_interspec, sm_q567 );

  const double live_time = fixture.m_interspec->displayedHistogram( SpecUtils::SpectrumType::Foreground )->live_time();
  BOOST_REQUIRE( live_time > 0.0 );

  json result;
  BOOST_REQUIRE_NO_THROW( result = registry.executeTool( "get_peaks", json{ {"filter", "all"} }, fixture.m_interspec ) );
  BOOST_REQUIRE( result.contains( "rois" ) );

  size_t num_peaks = 0;
  for( const json &roi : result["rois"] )
  {
    for( const json &peak : roi["peaks"] )
    {
      if( !peak.contains( "cps" ) )
        continue;
      num_peaks += 1;

      // The rate is the area over the live time, compactly printed
      const double exact = peak["amplitude"].get<double>() / live_time;
      BOOST_CHECK_EQUAL( peak["cps"].dump(), LlmTools::compact_rate( exact ).dump() );
      BOOST_CHECK_LE( peak["cps"].dump().size(), std::max( size_t(6), std::to_string( static_cast<long long>(exact) ).size() ) );
      BOOST_CHECK( peak.contains( "cpsUncert" ) );
    }
  }//for( rois )
  BOOST_CHECK_GT( num_peaks, 3 );

  // Peaks from add_analysis_peaks_for_source carry the rate uncertainty too
  BOOST_REQUIRE_NO_THROW( result = registry.executeTool( "add_analysis_peaks_for_source", json{ {"source", "Pb203"} },
                                                         fixture.m_interspec ) );
  BOOST_REQUIRE( result.contains( "peaks" ) && !result["peaks"].empty() );
  for( const json &peak : result["peaks"] )
  {
    BOOST_CHECK( peak.contains( "cps" ) );
    BOOST_CHECK( peak.contains( "cpsUncert" ) );
  }
}//test_peak_rates_compact


BOOST_AUTO_TEST_CASE( test_no_511_for_gammaless_nuclides )
{
  InterSpecTestFixture fixture;
  const LlmTools::ToolRegistry &registry = fixture.llmToolRegistry();

  for( const char * const nuc : { "H3", "P32" } )
  {
    json result;
    BOOST_REQUIRE_NO_THROW( result = registry.executeTool( "source_photons", json{ {"source", nuc} }, fixture.m_interspec ) );
    BOOST_CHECK_MESSAGE( !result.contains( "prominent_energies_keV" ) || result["prominent_energies_keV"].empty(),
                         nuc << " should have no prominent energies: " << result.dump() );
    BOOST_CHECK_MESSAGE( result["photons"]["rows"].empty(), nuc << " should have no photon rows: " << result.dump() );
  }

  // A 511 keV lookup names annihilation, and the common positron emitters, not beta emitters
  json result;
  BOOST_REQUIRE_NO_THROW( result = registry.executeTool( "sources_with_gammas_near_energy",
                                                         json{ {"energy", 511.0}, {"window", 1.0} }, fixture.m_interspec ) );
  BOOST_TEST_MESSAGE( "sources_with_gammas_near_energy(511): " << result.dump() );
  BOOST_CHECK( result.contains( "annihilation_note" ) );
  BOOST_REQUIRE( !result["sources"].empty() );

  // Na22, the most common field cause (an instrument check source), first
  BOOST_CHECK_EQUAL( result["sources"][0]["name"].get<string>(), "Na22" );

  set<string> names;
  bool past_emitters = false;
  double previous_yield = std::numeric_limits<double>::infinity();
  for( size_t i = 0; i < result["sources"].size(); ++i )
  {
    const json &src = result["sources"][i];
    const string name = src["name"].get<string>();
    names.insert( name );

    // Every annihilation (511.0 keV) entry is a positron emitter, with its yield; after Na22 they
    //  are in order of yield, then the sources with a real gamma near 511 keV, unlabelled.
    bool has_511_0 = false;
    for( const json &e : src["energies_keV"] )
      has_511_0 = has_511_0 || (std::fabs( e.get<double>() - 511.0 ) < 0.05);

    if( src.contains( "annihilation_511_per_decay" ) )
    {
      const double yield = src["annihilation_511_per_decay"].get<double>();
      BOOST_CHECK_MESSAGE( !past_emitters, name << " is a positron emitter listed after a non-emitter" );
      BOOST_CHECK_GE( yield, 0.1 );
      if( i > 1 )
        BOOST_CHECK_MESSAGE( yield <= previous_yield, name << " is out of yield order" );
      if( i > 0 )
        previous_yield = yield;
    }else
    {
      past_emitters = true;
      BOOST_CHECK_MESSAGE( !has_511_0, name << " lists 511.0 keV but carries no annihilation_511_per_decay" );
    }
  }//for( loop over sources )

  BOOST_CHECK( names.count( "Na22" ) );
  BOOST_CHECK( names.count( "F18" ) );
  for( const char * const not_there : { "H3", "C14", "P32", "Ni63", "S35", "B11", "Si28", "Cl36" } )
    BOOST_CHECK_MESSAGE( !names.count( not_there ), not_there << " should not be listed for 511 keV" );

  // Rb82 decays by positron emission (its listed 511.9 keV is annihilation); Rh106's 511.86 keV is
  //  a real gamma, from a beta- decay.
  for( const json &src : result["sources"] )
  {
    if( src["name"].get<string>() == "Rb82" )
      BOOST_CHECK( src.contains( "annihilation_511_per_decay" ) );
    if( src["name"].get<string>() == "Rh106" )
      BOOST_CHECK( !src.contains( "annihilation_511_per_decay" ) );
  }
}//test_no_511_for_gammaless_nuclides


BOOST_AUTO_TEST_CASE( test_currie_roi_and_continuum_warning )
{
  InterSpecTestFixture fixture;
  const LlmTools::ToolRegistry &registry = fixture.llmToolRegistry();
  load_analyst_test_foreground( fixture.m_interspec, sm_q567 );

  // On the 279 keV backscatter / Compton-edge plateau: ROI of +-1.25 FWHM of this spectrum's
  //  peaks (~0.7 keV), and a warning that the straight-line continuum does not hold there.
  json result;
  BOOST_REQUIRE_NO_THROW( result = registry.executeTool( "currie_mda_calc", json{ {"energy", 143.7} }, fixture.m_interspec ) );
  BOOST_TEST_MESSAGE( "currie_mda_calc(143.7): " << result.dump() );
  BOOST_REQUIRE( result.contains( "fwhmUsed_keV" ) );
  const double fwhm = result["fwhmUsed_keV"].get<double>();
  BOOST_CHECK_GT( fwhm, 0.5 );
  BOOST_CHECK_LT( fwhm, 0.85 );
  BOOST_CHECK( result.contains( "fwhmSource" ) );
  const double half_width = 0.5*(result["roiUpperEnergy"].get<double>() - result["roiLowerEnergy"].get<double>());
  BOOST_CHECK_CLOSE( half_width, 1.25*fwhm, 1.0 );
  BOOST_CHECK( result.contains( "sideChannelChi2PerDof" ) );
  BOOST_CHECK( result.contains( "continuumWarning" ) );

  // The 85k-count 279 keV peak's tails reach the side channels: the peak is clearly there, but the
  //  straight-line continuum is biased high, which is said, as being about the net counts.
  BOOST_REQUIRE_NO_THROW( result = registry.executeTool( "currie_mda_calc", json{ {"energy", 279.15} }, fixture.m_interspec ) );
  BOOST_TEST_MESSAGE( "currie_mda_calc(279.15): " << result.dump() );
  BOOST_CHECK( result["peakPresentInData"].get<bool>() );
  BOOST_CHECK_GT( result["sideChannelChi2PerDof"].get<double>(), 4.0 );
  BOOST_REQUIRE( result.contains( "continuumWarning" ) );
  const string warning = result["continuumWarning"].get<string>();
  BOOST_CHECK( SpecUtils::icontains( warning, "tails" ) );
  BOOST_CHECK( SpecUtils::icontains( warning, "279.1" ) );
  BOOST_CHECK( SpecUtils::icontains( warning, "clearly present" ) );

  // A clean, flat continuum (where the absent Pb-214 295.2 keV line would be): no warning.
  BOOST_REQUIRE_NO_THROW( result = registry.executeTool( "currie_mda_calc", json{ {"energy", 295.22} }, fixture.m_interspec ) );
  BOOST_CHECK( !result["peakPresentInData"].get<bool>() );
  BOOST_CHECK_LT( result["sideChannelChi2PerDof"].get<double>(), 4.0 );
  BOOST_CHECK_MESSAGE( !result.contains( "continuumWarning" ), "Unexpected warning at 295.22 keV: " << result.dump() );
}//test_currie_roi_and_continuum_warning


BOOST_AUTO_TEST_CASE( test_analyst_checks_json )
{
  InterSpecTestFixture fixture;
  const LlmTools::ToolRegistry &registry = fixture.llmToolRegistry();
  load_analyst_test_foreground( fixture.m_interspec, sm_q567 );

  // A broad Compton feature, never fit as a peak, still gets its parent
  json result;
  BOOST_REQUIRE_NO_THROW( result = registry.executeTool( "compton_scatter_peak_check", json{ {"energy", 140.0} }, fixture.m_interspec ) );
  BOOST_TEST_MESSAGE( "compton_scatter_peak_check(140): " << result.dump() );
  BOOST_CHECK( result["FeatureType"].get<string>() != "None" );
  BOOST_CHECK( result.contains( "reason" ) );
  BOOST_REQUIRE( result.contains( "kinematicParents" ) && !result["kinematicParents"].empty() );
  BOOST_CHECK_SMALL( result["kinematicParents"][0]["parentEnergy_keV"].get<double>() - 279.15, 0.5 );
  // The per-parent rating is the region's, named so it isn't read as a second verdict
  BOOST_CHECK( result["kinematicParents"][0].contains( "regionConfidence" ) );
  BOOST_CHECK( !result["kinematicParents"][0].contains( "confidence" ) );

  // No negative escape energies; the threshold is stated
  BOOST_REQUIRE_NO_THROW( result = registry.executeTool( "escape_peak_check", json{ {"energy", 170.0} }, fixture.m_interspec ) );
  BOOST_TEST_MESSAGE( "escape_peak_check(170): " << result.dump() );
  BOOST_CHECK( !result.contains( "potentialSingleEscapePeakEnergy" ) );
  BOOST_CHECK( !result.contains( "potentialDoubleEscapePeakEnergy" ) );
  BOOST_CHECK( result["belowPairProductionThreshold"].get<bool>() );
  BOOST_CHECK( result.contains( "notes" ) && !result["notes"].empty() );
  BOOST_CHECK( result.contains( "xrayEscapes" ) );

  // A line summing with itself is a random sum, whatever the dead time
  BOOST_REQUIRE_NO_THROW( result = registry.executeTool( "sum_peak_check", json{ {"energy", 558.34} }, fixture.m_interspec ) );
  BOOST_TEST_MESSAGE( "sum_peak_check(558.34): " << result.dump() );
  BOOST_REQUIRE( result.contains( "sumPeakInfo" ) );
  BOOST_CHECK_EQUAL( result["sumPeakInfo"]["sumType"].get<string>(), "RandomSum" );
  BOOST_CHECK( result["sumPeakInfo"].contains( "reason" ) );

  // A probe where no peak passes the automated thresholds returns a measurement, not an error
  BOOST_REQUIRE_NO_THROW( result = registry.executeTool( "add_analysis_peak",
                                    json{ {"energy", 143.7}, {"DoNotAddToAnalysisPeaks", true} }, fixture.m_interspec ) );
  result.erase( "_visuals" );
  BOOST_TEST_MESSAGE( "add_analysis_peak probe(143.7): " << result.dump() );
  BOOST_CHECK( !result.contains( "error" ) );
  BOOST_CHECK_EQUAL( result["status"].get<string>(), "not_significant" );
  BOOST_CHECK( result.contains( "reason" ) );
  BOOST_CHECK( result.contains( "fixedPositionFit" ) );

  // When the search finds a neighboring peak instead, that must not read as there being a peak at the energy
  bool found_neighbor = false;
  for( double energy = 281.5; energy < 285.0; energy += 0.5 )
  {
    BOOST_REQUIRE_NO_THROW( result = registry.executeTool( "add_analysis_peak",
                                    json{ {"energy", energy}, {"DoNotAddToAnalysisPeaks", true} }, fixture.m_interspec ) );
    const string status = result["status"].get<string>();
    if( status == "not_significant" )
      continue;

    BOOST_REQUIRE( result.contains( "roi" ) && !result["roi"]["peaks"].empty() );
    const double offset = fabs( result["fitPeakEnergy"].get<double>() - energy );
    const double fwhm = result["roi"]["peaks"][0]["fwhm"].get<double>();
    BOOST_TEST_MESSAGE( "Probe at " << energy << " keV: " << status << ", " << offset << " keV off, FWHM " << fwhm );
    if( offset > 1.05*fwhm )
    {
      found_neighbor = true;
      BOOST_CHECK_EQUAL( status, "not_at_requested_energy" );
      BOOST_CHECK( result.contains( "warnings" ) && !result["warnings"].empty() );
    }else if( offset < 0.95*fwhm )
    {
      BOOST_CHECK_EQUAL( status, "success" );
    }
  }//for( loop over energies next to the 279 keV peak )
  BOOST_CHECK( found_neighbor );

  // Without a detector efficiency function, it is said that the efficiencies are only of the shielding
  BOOST_REQUIRE_NO_THROW( result = registry.executeTool( "photopeak_detection_efficiency",
                                    json{ {"energies", {100, 1000}} }, fixture.m_interspec ) );
  BOOST_CHECK( result.contains( "note" ) );
}//test_analyst_checks_json


// The assistant may write a comma that separates thousands; any other one is refused, as it may be a decimal one, or separate two numbers
BOOST_AUTO_TEST_CASE( test_thousands_separators_in_numbers )
{
  const auto value_of = []( const std::optional<double> &value ) -> double { return value.value_or( -1.0 ); };
  BOOST_CHECK_EQUAL( value_of( LlmTools::number_from_text( "1,460" ) ), 1460.0 );
  BOOST_CHECK_EQUAL( value_of( LlmTools::number_from_text( "1,332.5 keV" ) ), 1332.5 );
  BOOST_CHECK_EQUAL( value_of( LlmTools::number_from_text( "1,234,567" ) ), 1234567.0 );
  BOOST_CHECK_EQUAL( value_of( LlmTools::number_from_text( "3,600 s" ) ), 3600.0 );
  BOOST_CHECK_EQUAL( value_of( LlmTools::plain_number( "12,500.5" ) ), 12500.5 );

  // Also if the user has decimal commas, as it is not the user who writes these
  InterSpecTestFixture fixture;
  for( const char * const locale : { "en-US", "de-DE" } )
  {
    fixture.m_app->setLocale( Wt::WLocale( locale ) );
    for( const char * const text : { "1,500 cm", "15,000 mm", "15 m" } )
    {
      double distance = -1.0;
      BOOST_CHECK_NO_THROW( distance = LlmTools::parse_length( text, "distance" ) );
      BOOST_CHECK_MESSAGE( fabs(distance - 1500.0*PhysicalUnits::cm) < 1.0E-6, "In " << locale << ", '" << text << "' is " << distance/PhysicalUnits::cm << " cm" );
    }
    BOOST_CHECK_THROW( LlmTools::parse_length( "2,5 cm", "distance" ), std::exception );
  }
}//test_thousands_separators_in_numbers


BOOST_AUTO_TEST_CASE( test_other_commas_in_numbers )
{
  for( const char * const text : { "2,5", "661,7", "1,50", "0,500", "1,5000", "1,500,5", "1.500,5", "1, 460", "1,460,", "661.7,1332.5", "1,460-1,500" } )
  {
    BOOST_CHECK_MESSAGE( !LlmTools::number_from_text( text ), "'" << text << "' is read as a number" );
    BOOST_CHECK_MESSAGE( !LlmTools::plain_number( text ), "'" << text << "' is read as a number" );
  }
  BOOST_CHECK_EQUAL( LlmTools::number_from_text( "1460" ).value_or( -1.0 ), 1460.0 );
  BOOST_CHECK_EQUAL( LlmTools::number_from_text( "1.46 MeV" ).value_or( -1.0 ), 1460.0 );
}//test_other_commas_in_numbers


// Text given for a number must be the number as a whole: "1,460" used to be 1, and "0.7 MeV" to be 0.7 keV.
BOOST_AUTO_TEST_CASE( test_numbers_given_as_text )
{
  InterSpecTestFixture fixture;
  const LlmTools::ToolRegistry &registry = fixture.llmToolRegistry();

  const auto counts = [&]( const json &lower, const json &upper ) -> double {
    json result;
    BOOST_REQUIRE_NO_THROW( result = registry.executeTool( "get_counts_in_energy_range",
                                          {{"lowerEnergy", lower}, {"upperEnergy", upper}}, fixture.m_interspec ) );
    return result["foregroundCounts"].get<double>();
  };

  const double expected = counts( 700, 800 );
  BOOST_CHECK_GT( expected, 100.0 );
  BOOST_CHECK_EQUAL( counts( "700", " 8.0E2 " ), expected );
  BOOST_CHECK_EQUAL( counts( "700 keV", "800keV" ), expected );
  BOOST_CHECK_EQUAL( counts( "0.7 MeV", "0.8 MeV" ), expected );

  for( const char * const text : { "1,46", "1 460", "700 cm", "95%", "700-800", "7e", "", "seven" } )
  {
    BOOST_CHECK_THROW( registry.executeTool( "get_counts_in_energy_range", {{"lowerEnergy", 1}, {"upperEnergy", text}},
                                             fixture.m_interspec ), std::exception );
    BOOST_CHECK_THROW( registry.executeTool( "photopeak_detection_efficiency", {{"Energies", {text}}}, fixture.m_interspec ),
                       std::exception );
    BOOST_CHECK_THROW( registry.executeTool( "mark_peaks_for_activity_fit", {{"peak_energies", {text}}, {"use_for_fit", true}},
                                             fixture.m_interspec ), std::exception );
  }

  // "1,46" is not 1 keV for the energy calibration either; the message says what was wrong
  try
  {
    registry.executeTool( "fit_energy_calibration", {{"specType", "Foreground"}, {"peak_energies", {"1,46"}}}, fixture.m_interspec );
    BOOST_ERROR( "Fit an energy calibration to '1,46'" );
  }catch( const std::exception &e )
  {
    BOOST_CHECK_MESSAGE( SpecUtils::icontains( e.what(), "'1,46'" ), e.what() );
  }
}//test_numbers_given_as_text


// More than an int can hold is just a large number.
BOOST_AUTO_TEST_CASE( test_very_large_counts )
{
  InterSpecTestFixture fixture;
  const LlmTools::ToolRegistry &registry = fixture.llmToolRegistry();

  json params = {{"lowerEnergy", 600}, {"upperEnergy", 700}, {"maxChannels", 1000000}};
  json expected, result;
  BOOST_REQUIRE_NO_THROW( expected = registry.executeTool( "get_counts_in_energy_range", params, fixture.m_interspec ) );
  BOOST_REQUIRE( expected.contains( "channelEnergies" ) );
  for( const json &val : { json(3000000000), json(1.0E300) } )
  {
    params["maxChannels"] = val;
    BOOST_REQUIRE_NO_THROW( result = registry.executeTool( "get_counts_in_energy_range", params, fixture.m_interspec ) );
    BOOST_CHECK( result == expected );

    BOOST_REQUIRE_NO_THROW( result = registry.executeTool( "source_photons", {{"source", "Co60"}, {"maxResults", val}},
                                                           fixture.m_interspec ) );
    BOOST_CHECK_GT( result["photons"]["rows"].size(), 2 );
    BOOST_REQUIRE_NO_THROW( result = registry.executeTool( "get_peaks", {{"filter", "unidentified"}, {"maxResults", val}},
                                                           fixture.m_interspec ) );
    BOOST_CHECK_GT( result["peaks"].size(), 5 );
  }
}//test_very_large_counts


// An argument the tool does not have is an error, rather than the tool quietly doing something else; names are found whatever their
//  case, and null is the same as leaving the argument out.
BOOST_AUTO_TEST_CASE( test_argument_names )
{
  InterSpecTestFixture fixture;
  InterSpec * const interspec = fixture.m_interspec;
  const LlmTools::ToolRegistry &registry = fixture.llmToolRegistry();

  const auto error_of = [&]( const string &tool, const json &params ) -> string {
    try
    {
      const json result = registry.executeTool( tool, params, interspec );
      return result.contains( "error" ) ? result["error"].get<string>() : string();
    }catch( const std::exception &e )
    {
      return e.what();
    }
  };
  const auto result_of = [&]( const string &tool, const json &params ) -> json {
    json result;
    BOOST_TEST_CONTEXT( tool << " " << params.dump() )
      BOOST_REQUIRE_NO_THROW( result = registry.executeTool( tool, params, interspec ) );
    return result;
  };

  // calculate_dose: a shield that is not completely given
  const json source = {{"nuclide", "Cs137"}, {"activity", "1 mCi"}, {"distance", "1 m"}};
  const auto dose = [&]( const json &fields ) -> double {
    json params = source;
    params.update( fields );
    return result_of( "calculate_dose", params )["dose_rate_REM_per_hr"].get<double>();
  };
  const auto dose_error = [&]( const json &fields ) -> string {
    json params = source;
    params.update( fields );
    return error_of( "calculate_dose", params );
  };

  const double unshielded = dose( json::object() );
  const double shielded = dose( {{"material", "Pb"}, {"thickness", "2 cm"}} );
  BOOST_CHECK_LT( shielded, 0.3*unshielded );
  BOOST_CHECK( SpecUtils::icontains( dose_error( {{"atomicNumber", 82}, {"thickness", "2 cm"}} ), "material" ) );
  BOOST_CHECK( SpecUtils::icontains( dose_error( {{"thickness", "2 cm"}} ), "material" ) );
  BOOST_CHECK( SpecUtils::icontains( dose_error( {{"atomicNumber", 82}} ), "arealDensity" ) );
  BOOST_CHECK( SpecUtils::icontains( dose_error( {{"shieldingMaterial", "Pb"}, {"thickness", "2 cm"}} ), "'shieldingMaterial'" ) );
  BOOST_CHECK_EQUAL( dose( {{"Material", "Pb"}, {" THICKNESS", "2 cm"}} ), shielded );
  BOOST_CHECK_EQUAL( dose( {{"material", nullptr}, {"thickness", ""}, {"arealDensity", nullptr}, {"atomicNumber", nullptr},
                            {"age", nullptr}, {"notes", nullptr}, {"_client", "x"}} ), unshielded );

  // Arguments inside of an object of their own; but not if that leaves two values for one of them
  BOOST_CHECK_EQUAL( dose( {{"shielding", {{"material", "Pb"}, {"thickness", "2 cm"}}}} ), shielded );
  BOOST_CHECK_EQUAL( result_of( "calculate_dose", {{"arguments", source}} )["dose_rate_REM_per_hr"].get<double>(), unshielded );
  BOOST_CHECK( SpecUtils::icontains( dose_error( {{"other", {{"distance", "2 m"}}}} ), "'other'" ) );

  // The background, which does not have the Br82 line, was asked for
  const json fore = result_of( "add_analysis_peak", {{"energy", 776.5}, {"DoNotAddToAnalysisPeaks", true}} );
  BOOST_CHECK_EQUAL( fore["status"].get<string>(), "success" );
  for( const char * const name : { "specType", "spectype" } )
  {
    json params = {{"energy", 776.5}, {"DoNotAddToAnalysisPeaks", true}};
    params[name] = "Bogus";
    BOOST_CHECK( SpecUtils::icontains( error_of( "add_analysis_peak", params ), "Bogus" ) );
  }

  BOOST_CHECK( SpecUtils::icontains( error_of( "modify_shielding_source_config",
                                {{"operation", "add_shielding"}, {"material", "Fe"}, {"thickness", "2 cm"}} ), "radial_thickness" ) );
  BOOST_CHECK( SpecUtils::icontains( error_of( "get_counts_in_energy_range",
                                {{"lowerEnergy", 600}, {"upperEnergy", 700}, {"channel_limit", 10}} ), "'channel_limit'" ) );
  BOOST_CHECK( SpecUtils::icontains( error_of( "activity_fit", {{"distance", "50 cm"}} ), "'distance'" ) );

  // Names that are not in the descriptions of the tools, but are understood
  BOOST_CHECK_EQUAL( error_of( "search_sources_by_energy", {{"energy", 776.5}, {"window", 1.0}} ), "" );
  BOOST_CHECK( !SpecUtils::icontains( error_of( "set_workflow_state", {{"new_state", "x"}} ), "'new_state'" ) );
  for( const char * const name : { "nuclide", "element", "xray", "x-ray", "reaction" } )
    BOOST_CHECK( !SpecUtils::icontains( error_of( "add_analysis_peak", {{"energies", {776.5}}, {"DoNotAddToAnalysisPeaks", true},
                                                                        {name, "Br82"}} ), "is not a" ) );

  // The two tools to edit a peak have different descriptions, but take the same arguments
  BOOST_REQUIRE_EQUAL( result_of( "add_analysis_peak", {{"energy", 776.5}, {"source", "Br82"}} )["status"].get<string>(), "success" );
  BOOST_CHECK_EQUAL( error_of( "edit_analysis_peak", {{"energy", 776.5}, {"continuumType", "Linear"}} ), "" );
  BOOST_CHECK_EQUAL( error_of( "set_peak_shape", {{"energy", 776.5}, {"userLabel", "a label"}} ), "" );

  // Lists that are given as something else
  const json calibration = {{"specType", "Foreground"}, {"peak_energies", {776.5}}};
  const auto calibration_error = [&]( const json &fields ) -> string {
    json params = calibration;
    params.update( fields );
    return error_of( "fit_energy_calibration", params );
  };
  BOOST_CHECK( SpecUtils::icontains( calibration_error( {{"fit_coefficients", "gain"}} ), "'fit_coefficients'" ) );
  for( const json &everything : { json("Everything"), json::array( {"Everything"} ) } )  // a lone value is taken as a list of one
    BOOST_CHECK( SpecUtils::icontains( calibration_error( {{"propagate_to", everything}} ), "'Everything'" ) );
  BOOST_CHECK_EQUAL( calibration_error( {{"fit_coefficients", "[false, true]"}, {"propagate_to", "[]"}} ), "" );

  // Some clients always give an argument
  BOOST_CHECK_EQUAL( error_of( "get_loaded_spectra", {{"random_string", "x"}} ), "" );
}//test_argument_names


// The age can be in half-lives, as in the description of the tool, and arguments that are not used can be null or empty.
BOOST_AUTO_TEST_CASE( test_sourcePhotons_unused_arguments_and_ages )
{
  InterSpecTestFixture fixture;
  const LlmTools::ToolRegistry &registry = fixture.llmToolRegistry();
  const auto photons = [&]( const json &params ) -> json {
    json result;
    BOOST_TEST_CONTEXT( params.dump() )
      BOOST_REQUIRE_NO_THROW( result = registry.executeTool( "source_photons", params, fixture.m_interspec ) );
    return result;
  };

  const json expected = photons( {{"source", "Co60"}} );
  BOOST_CHECK_GT( expected["photons"]["rows"].size(), 2 );
  for( const char * const name : { "age", "maxResults", "includeCascadeSumEnergies", "includePhotonParent", "sortOrder", "minEnergy", "maxEnergy" } )
    BOOST_CHECK( photons( {{"source", "Co60"}, {name, nullptr}} ) == expected );
  BOOST_CHECK( photons( {{"source", "Co60"}, {"age", ""}} ) == expected );
  BOOST_CHECK_EQUAL( photons( {{"source", "Co60"}, {"maxEnergy", 1200}, {"minEnergy", 1100}} )["photons"]["rows"].size(), 1 );

  const SandiaDecay::Nuclide * const cs137 = DecayDataBaseServer::database()->nuclide( "Cs137" );
  BOOST_REQUIRE( cs137 );
  const string five_half_lives = to_string( 5.0*cs137->halfLife/PhysicalUnits::second ) + " s";
  BOOST_CHECK( photons( {{"source", "Cs137"}, {"age", "5 half-lives"}} ) == photons( {{"source", "Cs137"}, {"age", five_half_lives}} ) );
  photons( {{"source", "Cf252 + Spontaneous Fission"}, {"age", "2 half-lives"}, {"maxResults", 5}} );

  for( const json &age : { json("-1 y"), json("old"), json("5"), json(5) } )
    BOOST_CHECK_THROW( registry.executeTool( "source_photons", {{"source", "Cs137"}, {"age", age}}, fixture.m_interspec ), std::exception );
  // The half-life of U235 is no measure for how long ago it fissioned
  BOOST_CHECK_THROW( registry.executeTool( "source_photons", {{"source", "Fission U235 Thermal, 1d buildup"}, {"age", "5 half-lives"}},
                                           fixture.m_interspec ), std::exception );
}//test_sourcePhotons_unused_arguments_and_ages


BOOST_AUTO_TEST_CASE( test_listed_materials_exist )
{
  InterSpecTestFixture fixture;
  const LlmTools::ToolRegistry &registry = fixture.llmToolRegistry();
  const json listed = registry.executeTool( "get_materials", json::object(), fixture.m_interspec );
  BOOST_REQUIRE_GT( listed["materials"].size(), 50 );
  for( const json &name : listed["materials"] )
    BOOST_CHECK_NO_THROW( registry.executeTool( "get_material_info", {{"material", name}}, fixture.m_interspec ) );
}//test_listed_materials_exist


// A distance, age, or shielding of another JSON type than described is used, or is an error; it used to be ignored.
BOOST_AUTO_TEST_CASE( test_efficiency_and_mda_argument_types )
{
  InterSpecTestFixture fixture;
  const LlmTools::ToolRegistry &registry = fixture.llmToolRegistry();
  BOOST_REQUIRE_NO_THROW( registry.executeTool( "load_detector_efficiency_function",
                                    {{"identifier", "ORTEC Detective-EX100_LANL_025cm (40%)"}}, fixture.m_interspec ) );

  const auto efficiency = [&]( const json &distance ) -> json {
    json result;
    BOOST_REQUIRE_NO_THROW( result = registry.executeTool( "photopeak_detection_efficiency",
                                          {{"Energies", {661.7}}, {"Distance", distance}}, fixture.m_interspec ) );
    return result;
  };
  const json expected_eff = efficiency( "100 cm" );
  BOOST_CHECK( expected_eff["results"][0].contains( "detectorAbsoluteEfficiency" ) );
  BOOST_CHECK( efficiency( "1 m" ) == expected_eff );
  BOOST_CHECK( efficiency( nullptr ) == efficiency( "" ) );
  BOOST_CHECK( efficiency( "" ) != expected_eff );
  for( const json &distance : { json(-5), json(true), json::array( {100} ), json("far") } )
    BOOST_CHECK_THROW( registry.executeTool( "photopeak_detection_efficiency", {{"Energies", {661.7}}, {"Distance", distance}},
                                             fixture.m_interspec ), std::exception );

  const json base = {{"energy", 661.66}, {"nuclide", "Cs137"}, {"distance", "100 cm"}};
  const auto currie = [&]( const json &fields ) -> json {
    json params = base;
    params.update( fields );
    json result;
    BOOST_TEST_CONTEXT( params.dump() )
      BOOST_REQUIRE_NO_THROW( result = registry.executeTool( "currie_mda_calc", params, fixture.m_interspec ) );
    return result;
  };

  const json unshielded = currie( json::object() );
  const json lead = {{"Material", "Pb"}, {"Thickness", "2 cm"}}, iron = {{"Material", "Fe"}, {"Thickness", "1 cm"}};
  const json shielded = currie( {{"shielding", lead}} );
  const auto limit_of = []( const json &result ) -> double {
    const string text = result.value( "detectionLimitActivity", "" );  // like "12.3 kBq (0.33 uCi)"
    return PhysicalUnits::stringToActivity( SpecUtils::trim_copy( text.substr( 0, text.find( '(' ) ) ) );
  };
  BOOST_CHECK_GT( limit_of( shielded ), 5.0*limit_of( unshielded ) );
  BOOST_CHECK( currie( {{"shielding", lead.dump()}} ) == shielded );
  BOOST_CHECK( currie( {{"shielding", json::array( {lead} )}} ) == shielded );
  BOOST_CHECK( currie( {{"distance", "1 m"}} ) == unshielded );
  BOOST_CHECK( currie( {{"shielding", nullptr}, {"age", ""}} ) == unshielded );
  BOOST_CHECK( currie( {{"shielding", ""}, {"age", nullptr}} ) == unshielded );
  BOOST_CHECK( currie( {{"age", "1 minute"}} ) != unshielded );
  BOOST_CHECK_CLOSE( currie( {{"shielding", json::array( {lead, iron} )}} )["shieldingTransmission"].get<double>(),
                     shielded["shieldingTransmission"].get<double>()
                     * currie( {{"shielding", iron}} )["shieldingTransmission"].get<double>(), 0.01 );

  for( const json &bad : { json{{"distance", true}}, json{{"distance", -5}}, json{{"nuclide", 137}}, json{{"age", 5}},
                           json{{"shielding", "2 cm of lead"}}, json{{"shielding", 5}}, json{{"shielding", {{"Material", "Pb"}}}} } )
  {
    json params = base;
    params.update( bad );
    BOOST_CHECK_THROW( registry.executeTool( "currie_mda_calc", params, fixture.m_interspec ), std::exception );
  }

  // The energy range of a detector efficiency can be text too
  json detector = {{"formula", "0.5"}, {"detectorDiameter", "5 cm"}, {"lowerEnergy", "50"}, {"upperEnergy", "3000 keV"}}, info;
  BOOST_REQUIRE_NO_THROW( registry.executeTool( "load_detector_efficiency_function", detector, fixture.m_interspec ) );
  BOOST_REQUIRE_NO_THROW( info = registry.executeTool( "detector_efficiency_function_info", json::object(), fixture.m_interspec ) );
  BOOST_CHECK_CLOSE( info["lowerEnergy"].get<double>(), 50.0, 0.001 );
  BOOST_CHECK_CLOSE( info["upperEnergy"].get<double>(), 3000.0, 0.001 );
  detector["upperEnergy"] = "3,00";
  BOOST_CHECK_THROW( registry.executeTool( "load_detector_efficiency_function", detector, fixture.m_interspec ), std::exception );
}//test_efficiency_and_mda_argument_types


// Either end of the energy range of an image can be left out, and the range can be inside of another object.
BOOST_AUTO_TEST_CASE( test_spectrum_image_arguments )
{
  // Only the description of the image is looked at
  SpectrumChartImage::setRasterRenderer( []( int, int, const string &, const Wt::WColor &,
                                             const std::function<void( Wt::WPaintDevice & )> & ) -> string { return "image"; } );

  InterSpecTestFixture fixture;
  const LlmTools::ToolRegistry &registry = fixture.llmToolRegistry();
  const shared_ptr<const SpecUtils::Measurement> fore = fixture.m_interspec->displayedHistogram( SpecUtils::SpectrumType::Foreground );
  BOOST_REQUIRE( fore );

  const auto check = [&]( const json &params, const double lower, const double upper, const bool subtracted ){
    json result;
    BOOST_TEST_CONTEXT( params.dump() )
    {
      BOOST_REQUIRE_NO_THROW( result = registry.executeTool( "get_spectrum_image", params, fixture.m_interspec ) );
      BOOST_REQUIRE( result.contains( "description" ) );
      const string desc = result["description"].get<string>();
      char expected[64];
      snprintf( expected, sizeof(expected), " %.1f-%.1f keV", lower, upper );
      BOOST_CHECK_MESSAGE( SpecUtils::contains( desc, expected ), "'" << desc << "' does not have '" << expected << "'" );
      BOOST_CHECK_EQUAL( SpecUtils::icontains( desc, "subtracted" ), subtracted );
    }
  };

  // The spectrum starts a little below zero, but an image is never asked to
  const double min_energy = std::max( 0.0f, fore->gamma_energy_min() ), max_energy = fore->gamma_energy_max();
  check( json::object(), fore->gamma_energy_min(), max_energy, false );
  check( {{"energy_range", json::object()}}, fore->gamma_energy_min(), max_energy, false );
  check( {{"energy_range", {{"min_keV", 600}, {"max_keV", 700}}}}, 600, 700, false );
  check( {{"energy_range", {{"min_keV", 1000}}}}, 1000, max_energy, false );
  check( {{"energy_range", {{"max_keV", 300}, {"min_keV", nullptr}}}}, min_energy, 300, false );
  check( {{"energy_range", "{\"min_keV\": \"600\", \"max_keV\": 700}"}}, 600, 700, false );
  check( {{"image_range", {{"energy_range", {{"min_keV", 600}, {"max_keV", 700}}}}}}, 600, 700, false );
  check( {{"background_subtract", "true"}, {"max_size", "400"}}, fore->gamma_energy_min(), max_energy, true );

  for( const json &range : { json{{"min_keV", 700}, {"max_keV", 600}}, json{{"min_keV", 10000}}, json{{"min", 600}, {"max", 700}},
                             json::array( {600, 700} ), json("600-700") } )
    BOOST_CHECK_THROW( registry.executeTool( "get_spectrum_image", {{"energy_range", range}}, fixture.m_interspec ), std::exception );

  SpectrumChartImage::setRasterRenderer( nullptr );
}//test_spectrum_image_arguments


// What is given with a formula, or with pairs of energy and efficiency, is used, or is an error.
BOOST_AUTO_TEST_CASE( test_load_detector_efficiency_arguments )
{
  InterSpecTestFixture fixture;
  const LlmTools::ToolRegistry &registry = fixture.llmToolRegistry();

  const auto load = [&]( const json &params ) -> json {
    json result;
    BOOST_TEST_CONTEXT( params.dump() )
      BOOST_REQUIRE_NO_THROW( result = registry.executeTool( "load_detector_efficiency_function", params, fixture.m_interspec ) );
    return result;
  };
  const auto error_of = [&]( const string &tool, const json &params ) -> string {
    try
    {
      registry.executeTool( tool, params, fixture.m_interspec );
    }catch( const std::exception &e )
    {
      return e.what();
    }
    return "";
  };
  const auto load_error = [&]( const json &params ) -> string {
    return error_of( "load_detector_efficiency_function", params );
  };
  const auto current = [&]() -> shared_ptr<const DetectorPeakResponse> {
    const shared_ptr<const SpecMeas> meas = fixture.m_interspec->measurment( SpecUtils::SpectrumType::Foreground );
    BOOST_REQUIRE( meas && meas->detector() );
    return meas->detector();
  };

  // An absolute efficiency, as a formula or as pairs
  json formula = {{"formula", "0.001"}, {"detectorDiameter", "5.08 cm"}, {"geometryType", "FarFieldAbsolute"},
                  {"characterizationDistance", "25 cm"}};
  json pairs = {{"energyEfficiencyPairs", {{{"energy", 50}, {"efficiency", 0.001}}, {{"energy", 3000}, {"efficiency", 0.001}}}},
                {"detectorDiameter", "5.08 cm"}, {"geometryType", "FarFieldAbsolute"}, {"characterizationDistance", "25 cm"}};
  const json formula_info = load( formula );
  const double solid_angle = DetectorPeakResponse::fractionalSolidAngle( 5.08*PhysicalUnits::cm, 25.0*PhysicalUnits::cm );
  BOOST_CHECK_CLOSE( current()->farFieldIntrinsicEfficiency( 661.66f ), 0.001/solid_angle, 0.5 ); //0.5% for the air
  BOOST_CHECK_CLOSE( current()->efficiency( 661.66f, 25.0*PhysicalUnits::cm ), 0.001, 0.5 );
  BOOST_CHECK( load( pairs )["efficienciesAtStandardEnergies"] == formula_info["efficienciesAtStandardEnergies"] );
  formula["characterizationDistance"] = "250 mm";
  BOOST_CHECK( load( formula )["efficienciesAtStandardEnergies"] == formula_info["efficienciesAtStandardEnergies"] );

  formula.erase( "characterizationDistance" );
  pairs["characterizationDistance"] = 0;
  BOOST_CHECK( SpecUtils::contains( load_error( formula ), "characterizationDistance" ) );
  BOOST_CHECK( SpecUtils::contains( load_error( pairs ), "characterizationDistance" ) );

  // The energies of the pairs in MeV
  const auto with_pairs = []( const json &energies, const json &units ) -> json {
    return json{ {"detectorDiameter", "5.08 cm"}, {"energyUnits", units},
                 {"energyEfficiencyPairs", {{{"energy", energies[0]}, {"efficiency", 0.9}},
                                            {{"energy", energies[1]}, {"efficiency", 0.3}},
                                            {{"energy", energies[2]}, {"efficiency", 0.05}}}} };
  };
  const json kev_info = load( with_pairs( {59.5, 662, 2614}, "keV" ) );
  BOOST_CHECK_CLOSE( current()->farFieldIntrinsicEfficiency( 662.0f ), 0.3, 0.01 );
  for( const json &params : { with_pairs( {0.0595, 0.662, 2.614}, "MeV" ), with_pairs( {"0.0595", " 0.662 ", 2.614}, "mev" ),
                              with_pairs( {"0.0595 MeV", "662 keV", 2.614}, "MeV" ), with_pairs( {59.5, 662, "2.614 MeV"}, nullptr ) } )
  {
    const json info = load( params );
    BOOST_CHECK_CLOSE( current()->farFieldIntrinsicEfficiency( 662.0f ), 0.3, 0.01 );
    BOOST_CHECK_CLOSE( info["lowerEnergy"].get<double>(), kev_info["lowerEnergy"].get<double>(), 0.001 );
    BOOST_CHECK_CLOSE( info["upperEnergy"].get<double>(), kev_info["upperEnergy"].get<double>(), 0.001 );
  }
  BOOST_CHECK( SpecUtils::contains( load_error( with_pairs( {59.5, 662, 2614}, "GeV" ) ), "energyUnits" ) );

  // The diameter that is reported can be given back
  for( const json &diameter : { json("5.08 cm"), json("2 in"), json(" 50.8mm ") } )
  {
    const json info = load( {{"formula", "0.5"}, {"detectorDiameter", diameter}} );
    BOOST_CHECK_CLOSE( current()->detectorDiameter(), 5.08*PhysicalUnits::cm, 0.001 );
    load( {{"formula", "0.5"}, {"detectorDiameter", info["detectorDiameter"]}} );
    BOOST_CHECK_CLOSE( current()->detectorDiameter(), 5.08*PhysicalUnits::cm, 0.001 );
  }

  // A file with many detectors: the error has their names, one of which can then be used
  const string path = SpecUtils::append_path( InterSpec::staticDataDirectory(), "common_drfs.tsv" );
  const string name = "ORTEC Detective-X_LANL_100cm (59%)", quoted_name = "'" + name + "'";
  BOOST_CHECK( SpecUtils::contains( load_error( {{"identifier", path}} ), quoted_name.c_str() ) );
  BOOST_CHECK( SpecUtils::contains( load_error( {{"identifier", path}, {"detectorName", "ORTEC Detective-X_LANL_100cm"}} ), quoted_name.c_str() ) );
  BOOST_CHECK( SpecUtils::contains( error_of( "detector_efficiency_function_info", {{"name", path}} ), quoted_name.c_str() ) );
  BOOST_CHECK_EQUAL( load( {{"identifier", path}, {"detectorName", name}} )["name"].get<string>(), name );

  // The same for a table that a spreadsheet program saved as Windows-1252, where "\xE9" is an accented "e": the LLM can
  //  only be sent valid UTF-8
  const string table_path = SpecUtils::temp_file_name( "InterSpec_win1252", SpecUtils::temp_dir() ) + ".tsv";
  const auto write_table = [&]( const string &contents ){
    ofstream output( table_path.c_str(), ios::out | ios::binary );
    output << contents;
  };
  const string row = "\t10%\t\xC9talon\t-8\t-0.5\t0\t0\t0\t0\t0\t0\t\t\t\t25\t2.54\n";
  const string utf8_name = "D\xC3\xA9tecteur B (10%)", utf8_listed = "'" + utf8_name + "' (\xC3\x89talon";
  write_table( "D\xE9tecteur A" + row + "D\xE9tecteur B" + row );
  for( const string &error : { load_error( {{"identifier", table_path}} ),
                               load_error( {{"identifier", table_path}, {"detectorName", "D\xC3\xA9tecteur"}} ),
                               error_of( "detector_efficiency_function_info", {{"name", table_path}} ),
                               error_of( "drf_set_detector_geometry",
                                 {{"seed_from", {{"source", "library_drf"}, {"identifier", table_path}}}} ) } )
  {
    BOOST_CHECK_MESSAGE( SpecUtils::contains( error, utf8_listed.c_str() ), error );
    BOOST_CHECK_MESSAGE( SpecUtils::valid_utf8( error.data(), error.size() ), error );
  }
  json info = json::object();
  BOOST_CHECK_NO_THROW( info = load( {{"identifier", table_path}, {"detectorName", utf8_name}} ) );
  BOOST_CHECK_EQUAL( info.value( "name", "" ), utf8_name );
  BOOST_CHECK_NO_THROW( info.dump() );

  // And with only one detector, which doesnt need to be named
  write_table( "D\xE9tecteur B" + row );
  BOOST_CHECK_NO_THROW( info = load( {{"identifier", table_path}} ) );
  BOOST_CHECK_EQUAL( info.value( "name", "" ), utf8_name );
  BOOST_CHECK_NO_THROW( info.dump() );
  SpecUtils::remove_file( table_path );
}//test_load_detector_efficiency_arguments


BOOST_AUTO_TEST_CASE( test_search_sources_min_half_life )
{
  InterSpecTestFixture fixture;
  const LlmTools::ToolRegistry &registry = fixture.llmToolRegistry();
  const auto search = [&]( const json &min_half_life ) -> json {
    json result;
    BOOST_TEST_CONTEXT( min_half_life.dump() )
      BOOST_REQUIRE_NO_THROW( result = registry.executeTool( "search_sources_by_energy",
              {{"energies", {{{"energy", 1332.5}, {"window", 1.0}}}}, {"max_results", 500}, {"min_half_life", min_half_life}},
              fixture.m_interspec ) );
    return result["sources"];
  };

  const json all = search( "0 s" ), of_default = search( "100 m" );
  BOOST_CHECK_GT( all.size(), of_default.size() );
  BOOST_CHECK( search( 0 ) == all );
  BOOST_CHECK( search( 0.0 ) == all );
  BOOST_CHECK( search( "0" ) == all );
  BOOST_CHECK( search( nullptr ) == of_default );
  for( const json &bad : { json(10), json("10"), json(true) } )
    BOOST_CHECK_THROW( registry.executeTool( "search_sources_by_energy",
              {{"energies", {{{"energy", 1332.5}}}}, {"min_half_life", bad}}, fixture.m_interspec ), std::exception );
}//test_search_sources_min_half_life


// A 'source_category' or 'sort_by' that can not be used is refused, not replaced by the default.
BOOST_AUTO_TEST_CASE( test_search_sources_category_and_sort_types )
{
  InterSpecTestFixture fixture;
  const LlmTools::ToolRegistry &registry = fixture.llmToolRegistry();
  const auto search = [&]( const char * const name, const json &value ) -> json {
    json params = {{"energies", {{{"energy", 661.7}, {"window", 1.0}}}}, {"max_results", 5}};
    if( name )
      params[name] = value;
    const json result = registry.executeTool( "search_sources_by_energy", params, fixture.m_interspec );
    BOOST_TEST_MESSAGE( params.dump() << " gave " << result.value( "sources", json::array() ).size() << " sources" );
    return result;
  };

  json of_default;
  BOOST_REQUIRE_NO_THROW( of_default = search( nullptr, nullptr ) );
  for( const char * const name : { "source_category", "sort_by" } )
  {
    json result;
    BOOST_REQUIRE_NO_THROW( result = search( name, nullptr ) );
    BOOST_CHECK( result["sources"] == of_default["sources"] );
    BOOST_CHECK_THROW( search( name, "Not one of them" ), std::exception );
  }

  for( const json &bad : vector<json>{ json::array( {"Medical Nuclides"} ), json::array( {"SNM", "NORM"} ), 5, true, {{"name", "SNM"}} } )
  {
    BOOST_CHECK_THROW( search( "source_category", bad ), std::exception );
    BOOST_CHECK_THROW( search( "sort_by", bad ), std::exception );
  }
  BOOST_CHECK_THROW( search( "sort_by", json::array( {"SumEnergyDifference"} ) ), std::exception );

  // The names the LLM is told must work, also when InterSpec is used in another language
  const json names = registry.getTool( "search_sources_by_energy" )->parameters_schema.at( "properties" ).at( "source_category" ).at( "enum" );
  BOOST_REQUIRE_GT( names.size(), 10 );
  for( const string language : { "", "fr" } )
  {
    fixture.m_app->setLocale( Wt::WLocale( language ) );
    for( const json &name : names )
    {
      BOOST_TEST_CONTEXT( "Language '" << language << "', category " << name )
        BOOST_CHECK_NO_THROW( search( "source_category", name ) );
    }
    BOOST_CHECK_NO_THROW( search( "source_category", "Medical" ) );  //what results call it
  }
  BOOST_CHECK_NO_THROW( search( "source_category", "Nucl\xC3\xA9ides m\xC3\xA9""dicaux" ) );  //the name in the window
}//test_search_sources_category_and_sort_types


// Earlier versions exported the name of a detector as it was in a table saved by a spreadsheet program, where "\xE9" can be an
//  accented "e".  The LLM can only be sent valid UTF-8.
BOOST_AUTO_TEST_CASE( test_load_detector_from_link_not_utf8 )
{
  InterSpecTestFixture fixture;
  DetectorPeakResponse drf( "Detecteur", "Description" );
  drf.setIntrinsicEfficiencyFormula( "0.5", 5.08*PhysicalUnits::cm, PhysicalUnits::keV, 0.0f, 0.0f,
                                     DetectorPeakResponse::EffGeometryType::FarFieldIntrinsic );
  string url = drf.toAppUrl();
  BOOST_REQUIRE( SpecUtils::contains( url, "Detecteur" ) );
  SpecUtils::ireplace_all( url, "Detecteur", "D%E9tecteur" );

  json info;
  BOOST_REQUIRE_NO_THROW( info = fixture.llmToolRegistry().executeTool( "load_detector_efficiency_function", {{"identifier", url}}, fixture.m_interspec ) );
  BOOST_CHECK_EQUAL( info.value( "name", "" ), "D\xC3\xA9tecteur" );
  BOOST_CHECK_NO_THROW( info.dump() );
}//test_load_detector_from_link_not_utf8


// The same for a detector that an earlier version put in the database of previously used detectors.
BOOST_AUTO_TEST_CASE( test_previously_used_detector_not_utf8 )
{
  InterSpecTestFixture fixture;
  InterSpec * const interspec = fixture.m_interspec;
  const LlmTools::ToolRegistry &registry = fixture.llmToolRegistry();
  const auto drf = make_shared<DetectorPeakResponse>( "Vieux d\xE9tecteur", "\xC9talon" );
  drf->setIntrinsicEfficiencyFormula( "0.5", 5.08*PhysicalUnits::cm, PhysicalUnits::keV, 0.0f, 0.0f,
                                      DetectorPeakResponse::EffGeometryType::FarFieldIntrinsic );
  const uint64_t hash = drf->hashValue();
  BOOST_REQUIRE( DrfSelect::updateLastUsedTimeOrAddToDb( drf, interspec->user().id(), interspec->sql() ) );

  json listed;
  BOOST_REQUIRE_NO_THROW( listed = registry.executeTool( "available_detector_efficiency_functions", json::object(), interspec ) );
  BOOST_CHECK_NO_THROW( listed.dump() );
  const string name = "Vieux d\xC3\xA9tecteur";
  const json previous = listed["detectors"].value( "UserPreviouslyUsed", json::array() );
  BOOST_REQUIRE_MESSAGE( std::find( begin(previous), end(previous), json(name) ) != end(previous), "'" << name << "' is not listed" );
  BOOST_REQUIRE( listed.contains( "detectorDescriptions" ) );
  BOOST_CHECK_EQUAL( listed["detectorDescriptions"].value( name, "" ), "\xC3\x89talon" );

  // It must load by the listed name, and be the same detector
  json info;
  BOOST_REQUIRE_NO_THROW( info = registry.executeTool( "load_detector_efficiency_function", {{"identifier", name}}, interspec ) );
  BOOST_CHECK_EQUAL( info.value( "name", "" ), name );
  BOOST_CHECK_NO_THROW( info.dump() );
  const shared_ptr<const DetectorPeakResponse> loaded = interspec->measurment( SpecUtils::SpectrumType::Foreground )->detector();
  BOOST_REQUIRE( loaded );
  BOOST_CHECK_EQUAL( loaded->hashValue(), hash );
}//test_previously_used_detector_not_utf8


// One peak is not enough to fit both the offset and the gain, however many times it is given.
BOOST_AUTO_TEST_CASE( test_energy_calibration_repeated_peak )
{
  InterSpecTestFixture fixture;
  const LlmTools::ToolRegistry &registry = fixture.llmToolRegistry();
  for( const double energy : { 554.35, 776.52 } )
  {
    json result;
    BOOST_REQUIRE_NO_THROW( result = registry.executeTool( "add_analysis_peak", {{"energy", energy}, {"source", "Br82"}}, fixture.m_interspec ) );
    BOOST_REQUIRE_EQUAL( result.value( "status", "" ), "success" );
  }

  const auto calibration = [&]() -> shared_ptr<const SpecUtils::EnergyCalibration> {
    return fixture.m_interspec->displayedHistogram( SpecUtils::SpectrumType::Foreground )->energy_calibration();
  };
  const shared_ptr<const SpecUtils::EnergyCalibration> original = calibration();
  BOOST_REQUIRE( original && original->valid() );

  for( const json &energies : { json::array( {776.5, 776.4} ), json::array( {776.5, 776.5} ), json::array( {554.3, 776.5, 780.0} ) } )
  {
    BOOST_CHECK_THROW( registry.executeTool( "fit_energy_calibration", {{"specType", "Foreground"}, {"peak_energies", energies}},
                                             fixture.m_interspec ), std::exception );
    BOOST_CHECK( calibration() == original );
  }

  json result;
  BOOST_REQUIRE_NO_THROW( result = registry.executeTool( "fit_energy_calibration",
                            {{"specType", "Foreground"}, {"peak_energies", {776.5, 554.3}}}, fixture.m_interspec ) );
  BOOST_CHECK_EQUAL( result["per_peak_results"].size(), 2 );
  BOOST_CHECK( calibration() != original );
  BOOST_CHECK_SMALL( calibration()->lower_energy() - original->lower_energy(), 5.0f );
  BOOST_CHECK_CLOSE( calibration()->upper_energy(), original->upper_energy(), 1.0 );
}//test_energy_calibration_repeated_peak


// A background peak is fit with the peak-fit settings of the foreground, if the background has none of its own, as when
//  the user fits one on the chart.  (Last in this file, since a failed assert ends the program.)
BOOST_AUTO_TEST_CASE( test_addAnalysisPeak_background_fit_settings )
{
  using SpecUtils::SpectrumType;
  InterSpecTestFixture fixture;
  InterSpec * const interspec = fixture.m_interspec;
  const shared_ptr<SpecMeas> foreground = interspec->measurment( SpectrumType::Foreground );
  const shared_ptr<SpecMeas> background = interspec->measurment( SpectrumType::Background );
  BOOST_REQUIRE( foreground && background );
  BOOST_REQUIRE( !background->peakFitDetPrefs() );

  auto prefs = foreground->peakFitDetPrefs() ? make_shared<PeakFitDetPrefs>( *foreground->peakFitDetPrefs() )
                                             : make_shared<PeakFitDetPrefs>();
  prefs->m_det_type = PeakFitUtils::CoarseResolutionType::High;
  prefs->m_peak_skew_type = PeakDef::SkewType::GadrasGeneric;
  prefs->m_roi_independent_skew = false;
  prefs->m_lower_energy_skew[0] = 3.8;
  foreground->setPeakFitDetPrefs( prefs );

  json result;
  BOOST_REQUIRE_NO_THROW( result = fixture.llmToolRegistry().executeTool( "add_analysis_peak",
                    {{"energy", 1460.8}, {"specType", "Background"}, {"source", "K40"}}, interspec ) );
  BOOST_REQUIRE_EQUAL( result.value( "status", "" ), "success" );
  const auto peaks = background->peaks( interspec->displayedSamples( SpectrumType::Background ) );
  BOOST_REQUIRE( peaks && (peaks->size() == 1) );
  BOOST_CHECK_SMALL( peaks->front()->mean() - 1460.8, 1.0 );
  BOOST_CHECK_EQUAL( PeakDef::to_string( peaks->front()->skewType() ), PeakDef::to_string( PeakDef::SkewType::GadrasGeneric ) );

  // Also when its energy range is given, and when the skew is changed later
  const auto background_peak = [&]() -> shared_ptr<const PeakDef> {
    const auto current = background->peaks( interspec->displayedSamples( SpectrumType::Background ) );
    BOOST_REQUIRE( current && (current->size() == 1) );
    return current->front();
  };
  background->setPeaks( {}, interspec->displayedSamples( SpectrumType::Background ) );
  BOOST_REQUIRE_NO_THROW( result = fixture.llmToolRegistry().executeTool( "add_analysis_peak",
      {{"energy", 1460.8}, {"specType", "Background"}, {"source", "K40"}, {"roiLowerEnergy", 1450.0}, {"roiUpperEnergy", 1472.0}}, interspec ) );
  BOOST_CHECK_EQUAL( PeakDef::to_string( background_peak()->skewType() ), PeakDef::to_string( PeakDef::SkewType::GadrasGeneric ) );

  for( const string skew : { "NoSkew", "GadrasGeneric" } )
    BOOST_REQUIRE_NO_THROW( result = fixture.llmToolRegistry().executeTool( "edit_analysis_peak",
           {{"energy", 1460.8}, {"specType", "Background"}, {"skewType", skew}, {"refit", false}}, interspec ) );
  BOOST_CHECK_EQUAL( PeakDef::to_string( background_peak()->skewType() ), PeakDef::to_string( PeakDef::SkewType::GadrasGeneric ) );
  BOOST_CHECK_CLOSE( background_peak()->coefficient( PeakDef::CoefficientType::SkewPar0 ), 3.8, 0.01 );
}//test_addAnalysisPeak_background_fit_settings


// The same spectrum as the foreground and as the background: an edited peak must be fit the same way in both, also if the user set
//  the type of detector of the foreground to something else than the spectrum looks like.
BOOST_AUTO_TEST_CASE( test_editAnalysisPeak_background_fit_settings )
{
  using SpecUtils::SpectrumType;
  InterSpecTestFixture fixture;
  InterSpec * const interspec = fixture.m_interspec;
  const shared_ptr<SpecMeas> foreground = interspec->measurment( SpectrumType::Foreground );
  const auto background = make_shared<SpecMeas>();
  static_cast<SpecUtils::SpecFile &>( *background ) = static_cast<const SpecUtils::SpecFile &>( *foreground );
  interspec->setSpectrum( background, interspec->displayedSamples( SpectrumType::Foreground ), SpectrumType::Background, {} );
  background->setDetector( foreground->detector() );
  BOOST_REQUIRE( !background->peakFitDetPrefs() );

  auto prefs = foreground->peakFitDetPrefs() ? make_shared<PeakFitDetPrefs>( *foreground->peakFitDetPrefs() )
                                             : make_shared<PeakFitDetPrefs>();
  prefs->m_det_type = PeakFitUtils::CoarseResolutionType::Low;
  foreground->setPeakFitDetPrefs( prefs );

  const set<int> samples = interspec->displayedSamples( SpectrumType::Foreground );
  vector<shared_ptr<const PeakDef>> fits;
  for( const char * const type : { "Foreground", "Background" } )
  {
    const shared_ptr<SpecMeas> meas = (type == string("Foreground")) ? foreground : background;
    auto continuum = make_shared<PeakContinuum>();
    continuum->setRange( 768.0, 785.0 );
    PeakDef peak( 776.5, 0.8, 2.0E4 );
    peak.setContinuum( continuum );
    continuum->calc_linear_continuum_eqn( interspec->displayedHistogram( SpectrumType::Foreground ), 776.5, 768.0, 785.0, 3, 3 );
    if( meas == foreground )
      interspec->peakModel()->addPeaks( vector<PeakDef>{ peak } );
    else
      meas->setPeaks( { make_shared<const PeakDef>( peak ) }, samples );

    json result;
    BOOST_REQUIRE_NO_THROW( result = fixture.llmToolRegistry().executeTool( "edit_analysis_peak",
           {{"energy", 776.5}, {"specType", type}, {"fwhm", 8.0}, {"refit", true}}, interspec ) );  //the type decides how far from this it may go
    const auto peaks = meas->peaks( samples );
    BOOST_REQUIRE( peaks && (peaks->size() == 1) );
    fits.push_back( peaks->front() );
    BOOST_TEST_MESSAGE( type << ": mean " << fits.back()->mean() << ", FWHM " << fits.back()->fwhm() << ", area " << fits.back()->amplitude()
                        << " +- " << fits.back()->amplitudeUncert() );
  }
  BOOST_CHECK_CLOSE( fits[0]->mean(), fits[1]->mean(), 1.0E-6 );
  BOOST_CHECK_CLOSE( fits[0]->fwhm(), fits[1]->fwhm(), 1.0E-6 );
  BOOST_CHECK_CLOSE( fits[0]->amplitude(), fits[1]->amplitude(), 1.0E-6 );
}//test_editAnalysisPeak_background_fit_settings


// Text that is not base64, or not in the standard alphabet, used to be decoded to a corrupted file without an error.
BOOST_AUTO_TEST_CASE( test_base64_param )
{
  using LlmTools::decode_base64_param;

  string bytes;
  for( int i = 0; i < 256; ++i )
    bytes += static_cast<char>( i );

  for( const size_t len : { 1, 2, 3, 4, 100, 254, 255, 256 } )  //all amounts of padding
  {
    const string data = bytes.substr( 256 - len );
    const string base64 = Wt::Utils::base64Encode( data, false );
    BOOST_CHECK( decode_base64_param( base64 ) == data );
    BOOST_CHECK( decode_base64_param( Wt::Utils::base64Encode( data, true ) ) == data );  //with line breaks
    BOOST_CHECK( decode_base64_param( "data:application/octet-stream;base64," + base64 ) == data );
    BOOST_CHECK( decode_base64_param( "data:;base64," + base64 + "\n" ) == data );

    string url_safe = base64;
    std::replace( begin(url_safe), end(url_safe), '+', '-' );
    std::replace( begin(url_safe), end(url_safe), '/', '_' );
    BOOST_CHECK( decode_base64_param( url_safe ) == data );
    while( url_safe.back() == '=' )
      url_safe.pop_back();
    BOOST_CHECK( decode_base64_param( url_safe ) == data );
  }//for( loop over lengths )

  for( const string bad : { "", " ", "=", "====", "A", "AAAAA", "AA=", "AAA==", "AAAA=", "AA==AA==", "!!!not base64!!!",
                            "Energy,Counts\n10,4\n", "data:text/plain,hello", "data:application/octet-stream;base64",
                            "data:;base64,", "AAAA\xC3\xA9" } )
    BOOST_CHECK_THROW( decode_base64_param( bad ), std::runtime_error );

  // Images sent with a prompt are read the same way
  const string png = "iVBORw0KGgoAAAANSUhEUgAAAAEAAAABCAYAAAAfFcSJAAAADUlEQVR42mNk+M9QDwADhgGAWjR9awAAAABJRU5ErkJggg==";
  string url_safe_png = png;
  std::replace( begin(url_safe_png), end(url_safe_png), '+', '-' );
  for( const string given : { png, "data:image/png;base64," + png, url_safe_png } )
  {
    vector<LlmToolCall::ImageContent> images;
    BOOST_REQUIRE_NO_THROW( images = LlmTools::images_from_mcp_param( json::array( { {{"base64Data", given}} } ), 100000 ) );
    BOOST_REQUIRE_EQUAL( images.size(), 1u );
    BOOST_CHECK_EQUAL( images[0].base64Data, png );
    BOOST_CHECK_EQUAL( images[0].mimeType, "image/png" );
  }
}//test_base64_param


namespace
{
/** The error a tool gives for its arguments, thrown or returned; empty if it takes them. */
string refusal_of( InterSpecTestFixture &fixture, const string &tool, const json &params )
{
  string error;
  try
  {
    const json result = fixture.llmToolRegistry().executeTool( tool, params, fixture.m_interspec );
    if( result.is_object() && result.contains( "error" ) )
      error = result["error"].dump();
  }catch( const std::exception &e )
  {
    error = string( "threw: " ) + e.what();
  }
  BOOST_TEST_MESSAGE( tool << " " << params.dump() << " -> " << (error.empty() ? string("taken") : error) );
  return error;
}//refusal_of(...)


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


/** The places of a distance, thickness, or diameter; a detector response, that is not for a fixed geometry, must be loaded. */
vector<ArgumentPlace> length_places()
{
  const json lead = {{"Material", "Pb"}, {"Thickness", "1 cm"}};
  return {
    { "sum_peak_check", {{"energy", 1330.8}}, "/distance" },
    { "currie_mda_calc", {{"energy", 661.66}, {"nuclide", "Cs137"}}, "/distance" },
    { "currie_mda_calc", {{"energy", 661.66}, {"nuclide", "Cs137"}, {"distance", "100 cm"}, {"shielding", lead}}, "/shielding/Thickness" },
    { "calculate_dose", {{"nuclide", "Cs137"}, {"activity", "1 uCi"}}, "/distance" },
    { "calculate_dose", {{"nuclide", "Cs137"}, {"activity", "1 uCi"}, {"distance", "1 m"}, {"material", "water"}}, "/thickness" },
    { "photopeak_detection_efficiency", {{"Energies", {661.7}}}, "/Distance" },
    { "photopeak_detection_efficiency", {{"Energies", {661.7}}, {"Shielding", lead}}, "/Shielding/Thickness" },
    { "photopeak_detection_efficiency", {{"Energies", {661.7}}, {"Shielding", json::array( {lead, lead} )}}, "/Shielding/1/Thickness" },
    { "load_detector_efficiency_function", {{"formula", "0.5"}}, "/detectorDiameter" },
    { "load_detector_efficiency_function", {{"formula", "0.000001"}, {"detectorDiameter", "5 cm"}, {"geometryType", "FarFieldAbsolute"}},
      "/characterizationDistance" }
  };
}//length_places()


void load_far_field_detector( InterSpecTestFixture &fixture )
{
  BOOST_REQUIRE_NO_THROW( fixture.llmToolRegistry().executeTool( "load_detector_efficiency_function",
                                    {{"identifier", "ORTEC Detective-EX100_LANL_025cm (40%)"}}, fixture.m_interspec ) );
}
}//namespace


// A distance without a unit is refused, with a message that says that the unit is missing, and not taken as cm.
BOOST_AUTO_TEST_CASE( test_distance_needs_unit )
{
  InterSpecTestFixture fixture;
  load_far_field_detector( fixture );

  for( const ArgumentPlace &place : length_places() )
  {
    BOOST_TEST_CONTEXT( place.tool << " " << place.pointer )
    {
      for( const json &value : { json(7), json(2.5), json("7"), json(" 7 "), json("1,000"), json("2.5e1") } )
      {
        const string error = refusal_of( fixture, place.tool, place.with( value ) );
        BOOST_CHECK_MESSAGE( !error.empty(), value.dump() << " is not refused" );
        BOOST_CHECK_MESSAGE( error.empty() || (SpecUtils::icontains( error, "unit" ) && SpecUtils::icontains( error, place.name() )),
                             value.dump() << " gives '" << error << "'" );
      }

      // The example has the number that was given
      BOOST_CHECK( SpecUtils::contains( refusal_of( fixture, place.tool, place.with( 7 ) ), "7 cm" ) );
      BOOST_CHECK( SpecUtils::contains( refusal_of( fixture, place.tool, place.with( "2.5" ) ), "2.5 cm" ) );
    }
  }//for( const ArgumentPlace &place : length_places() )
}//test_distance_needs_unit


// Zero is the same in all units.
BOOST_AUTO_TEST_CASE( test_zero_distance_needs_no_unit )
{
  InterSpecTestFixture fixture;
  load_far_field_detector( fixture );

  for( const ArgumentPlace &place : length_places() )
  {
    if( !SpecUtils::icontains( place.name(), "thickness" ) )
      continue;

    const json expected = fixture.llmToolRegistry().executeTool( place.tool, place.with( "0 cm" ), fixture.m_interspec );
    for( const json &zero : { json("0"), json(0), json(0.0), json("0.0"), json(" 0 ") } )
    {
      BOOST_TEST_CONTEXT( place.tool << " " << place.pointer << " " << zero.dump() )
      {
        json result;
        BOOST_CHECK_NO_THROW( result = fixture.llmToolRegistry().executeTool( place.tool, place.with( zero ), fixture.m_interspec ) );
        BOOST_CHECK( result == expected );
      }
    }
  }//for( const ArgumentPlace &place : length_places() )
}//test_zero_distance_needs_no_unit


// What must stay: lengths with a unit are taken, however they are written, and areal densities and the like are plain numbers.
BOOST_AUTO_TEST_CASE( test_distance_with_unit )
{
  InterSpecTestFixture fixture;
  load_far_field_detector( fixture );

  for( const ArgumentPlace &place : length_places() )
  {
    BOOST_TEST_CONTEXT( place.tool << " " << place.pointer )
    {
      for( const string value : { "7 cm", "7cm", " 70 mm ", "0.07 m", "2.5 in", "1 ft 3 in", "1,000 mm" } )
        BOOST_CHECK( refusal_of( fixture, place.tool, place.with( value ) ).empty() );

      for( const json &value : { json("far"), json("7 parsnips"), json("7 cm 5"), json(true), json::array( {7} ) } )
        BOOST_CHECK( !refusal_of( fixture, place.tool, place.with( value ) ).empty() );
    }
  }//for( const ArgumentPlace &place : length_places() )

  // (the detector response is another one now, but that does not matter for these)
  const json generic = {{"AN", 82}, {"AD", 11.35}}, generic_text = {{"AN", "82"}, {"AD", "11.35 g/cm2"}};
  const auto run = [&]( const string &tool, const json &params ) -> json {
    json result;
    BOOST_TEST_CONTEXT( tool << " " << params.dump() )
      BOOST_REQUIRE_NO_THROW( result = fixture.llmToolRegistry().executeTool( tool, params, fixture.m_interspec ) );
    return result;
  };
  BOOST_CHECK( run( "photopeak_detection_efficiency", {{"Energies", {661.7}}, {"Shielding", generic}} )
               == run( "photopeak_detection_efficiency", {{"Energies", {661.7}}, {"Shielding", generic_text}} ) );
  const json dose = {{"nuclide", "Cs137"}, {"activity", "1 uCi"}, {"distance", "1 m"}, {"atomicNumber", 82}, {"arealDensity", 11.35}};
  json dose_text = dose;
  dose_text["arealDensity"] = "11.35";
  BOOST_CHECK( run( "calculate_dose", dose ) == run( "calculate_dose", dose_text ) );

  // An optional distance that is left blank is one that is not given
  BOOST_CHECK( run( "photopeak_detection_efficiency", {{"Energies", {661.7}}, {"Distance", ""}} )
               == run( "photopeak_detection_efficiency", {{"Energies", {661.7}}} ) );
  BOOST_CHECK( run( "sum_peak_check", {{"energy", 1330.8}, {"distance", ""}} ) == run( "sum_peak_check", {{"energy", 1330.8}} ) );
}//test_distance_with_unit


// The descriptions the model gets must not say that a unit can be left out.
BOOST_AUTO_TEST_CASE( test_descriptions_ask_for_unit )
{
  InterSpecTestFixture fixture;

  std::function<void( const string &, const json & )> check = [&check]( const string &where, const json &schema ){
    if( schema.is_object() && schema.contains( "description" ) && schema["description"].is_string() )
    {
      const string text = schema["description"].get<string>();
      for( const char * const phrase : { "assumes cm", "cm is assumed", "assumed to be cm", "assumed to be in cm" } )
        BOOST_CHECK_MESSAGE( !SpecUtils::icontains( text, phrase ), where << ": " << text );
    }
    if( schema.is_structured() )
    {
      for( const auto &item : schema.items() )
        check( where + "/" + item.key(), item.value() );
    }
  };//check

  for( const auto &name_tool : fixture.llmToolRegistry().getTools() )
    check( name_tool.first, name_tool.second.parameters_schema );

  for( const pair<string,string> &place : vector<pair<string,string>>{ {"currie_mda_calc", "distance"}, {"photopeak_detection_efficiency", "distance"},
        {"load_detector_efficiency_function", "detectorDiameter"}, {"load_detector_efficiency_function", "characterizationDistance"},
        {"activity_fit_one_off", "distance"} } )
  {
    const LlmTools::SharedTool * const tool = fixture.llmToolRegistry().getTool( place.first );
    BOOST_REQUIRE( tool );
    const string text = tool->parameters_schema["properties"][place.second]["description"].get<string>();
    BOOST_CHECK_MESSAGE( SpecUtils::icontains( text, "with unit" ), place.first << ": " << text );
  }
}//test_descriptions_ask_for_unit


namespace
{
/** The ways to write true and false that can only mean that. */
const vector<json> &yes_values()
{
  static const vector<json> answer{ "true", "True", " TRUE ", "yes", "Yes", "y", "T", "on", "enabled", "1", 1, 1.0, "\"true\"", "'Yes'", "true\n" };
  return answer;
}

const vector<json> &no_values()
{
  static const vector<json> answer{ "false", "FalSe", " false", "no", "NO ", "N", "f", "Off", "disabled", "0", 0, 0.0, "\"False\"", "'no'" };
  return answer;
}

const vector<json> &not_booleans()
{
  static const vector<json> answer{ "maybe", "yes please", "truee", "2", 2, -1, 0.5, "10", json::array( {true} ), {{"value", true}} };
  return answer;
}
}//namespace


// True and false may be written in any way that is clear, for every tool; anything else is refused, and the message names the argument.
BOOST_AUTO_TEST_CASE( test_boolean_spellings )
{
  // Only the description of the image is looked at
  SpectrumChartImage::setRasterRenderer( []( int, int, const string &, const Wt::WColor &,
                                             const std::function<void( Wt::WPaintDevice & )> & ) -> string { return "image"; } );

  InterSpecTestFixture fixture;
  load_far_field_detector( fixture );

  const vector<ArgumentPlace> places = {
    { "decay_calculator", {{"nuclide", "Cs137"}, {"activity", "1 mCi"}, {"time_duration", "10 years"}}, "/include_progeny" },
    { "source_photons", {{"source", "Co60"}}, "/includePhotonParent" },
    { "source_photons", {{"source", "Co60"}}, "/includeCascadeSumEnergies" },
    { "photopeak_detection_efficiency", {{"Energies", {59.5}}, {"Distance", "3 m"}}, "/IncludeAirAttenuation" },
    { "currie_mda_calc", {{"energy", 661.66}}, "/assertBackgroundSpectrum" },
    { "get_spectrum_info", {{"specType", "Foreground"}}, "/fileInfo" },
    { "get_spectrum_image", json::object(), "/background_subtract" }
  };

  for( const ArgumentPlace &place : places )
  {
    const auto run = [&]( const json &value ) -> json {
      json result;
      BOOST_CHECK_NO_THROW( result = fixture.llmToolRegistry().executeTool( place.tool, place.with( value ), fixture.m_interspec ) );
      return result;
    };

    BOOST_TEST_CONTEXT( place.tool << " " << place.pointer )
    {
      const json yes_result = run( true ), no_result = run( false );
      BOOST_REQUIRE( yes_result != no_result );
      for( const json &value : yes_values() )
        BOOST_CHECK_MESSAGE( run( value ) == yes_result, value.dump() << " is not true" );
      for( const json &value : no_values() )
        BOOST_CHECK_MESSAGE( run( value ) == no_result, value.dump() << " is not false" );
      for( const json &value : not_booleans() )
      {
        const string error = refusal_of( fixture, place.tool, place.with( value ) );
        BOOST_CHECK_MESSAGE( SpecUtils::icontains( error, place.name() ), value.dump() << " gives '" << error << "'" );
      }
    }
  }//for( const ArgumentPlace &place : places )

  SpectrumChartImage::setRasterRenderer( nullptr );
}//test_boolean_spellings


// "True" and 1 in this array used to be read as false, so that another part of the calibration was fit, or none.
BOOST_AUTO_TEST_CASE( test_energy_calibration_boolean_spellings )
{
  // The calibration after a fit, from the same start each time
  const auto fit = []( const json &which ) -> vector<float> {
    InterSpecTestFixture fixture;
    for( const double energy : { 554.35, 776.52 } )
      BOOST_REQUIRE_NO_THROW( fixture.llmToolRegistry().executeTool( "add_analysis_peak", {{"energy", energy}, {"source", "Br82"}}, fixture.m_interspec ) );
    if( !refusal_of( fixture, "fit_energy_calibration",
                     {{"specType", "Foreground"}, {"peak_energies", {554.3, 776.5}}, {"fit_coefficients", which}} ).empty() )
      return {};
    return fixture.m_interspec->displayedHistogram( SpecUtils::SpectrumType::Foreground )->energy_calibration()->coefficients();
  };//fit

  const vector<float> offset = fit( {true, false} ), gain = fit( {false, true} ), both = fit( {true, true} );
  BOOST_REQUIRE( !offset.empty() && !gain.empty() && !both.empty() && (offset != gain) && (offset != both) && (gain != both) );
  for( const json &which : { json::array( {"False", "True"} ), json::array( {"no", "Yes"} ), json::array( {0, 1} ), json::array( {"off", " true "} ) } )
    BOOST_CHECK_MESSAGE( fit( which ) == gain, which.dump() );
  BOOST_CHECK( fit( {1, 0} ) == offset );
  BOOST_CHECK( fit( {"yes", 1} ) == both );
  BOOST_CHECK( fit( {"maybe", true} ).empty() );
  BOOST_CHECK( fit( {2, true} ).empty() );
}//test_energy_calibration_boolean_spellings


// A value from a fixed list can be in another case, have spaces around it, and have "_", "-" and spaces for each other.
BOOST_AUTO_TEST_CASE( test_listed_value_spellings )
{
  SpectrumChartImage::setRasterRenderer( []( int, int, const string &, const Wt::WColor &,
                                             const std::function<void( Wt::WPaintDevice & )> & ) -> string { return "image"; } );

  InterSpecTestFixture fixture;
  BOOST_REQUIRE_NO_THROW( fixture.llmToolRegistry().executeTool( "add_analysis_peak", {{"energy", 776.52}, {"source", "Br82"}}, fixture.m_interspec ) );

  struct ListedValue
  {
    ArgumentPlace place;
    string value;
    vector<string> same, refused;
  };

  const json search = {{"energies", {{{"energy", 661.66}, {"window", 1.0}}}}, {"max_results", 3}};
  const json formula = {{"formula", "0.0000001*x"}, {"detectorDiameter", "5 cm"}, {"characterizationDistance", "25 cm"}};
  const vector<ListedValue> values = {
    { { "get_peaks", {{"filter", "analysis"}}, "/specType" }, "Foreground", { "foreground", " FOREGROUND " }, { "fore", "Foregrounds" } },
    { { "get_peaks", json::object(), "/filter" }, "analysis", { "Analysis", " analysis " }, { "analyse" } },
    { { "get_identified_sources", json::object(), "/specType" }, "Background", { "background", "BACKGROUND " }, { "back" } },
    { { "escape_peak_check", {{"energy", 776.52}}, "/specType" }, "Foreground", { "foreground" }, { "fore" } },
    { { "source_photons", {{"source", "Ba133"}}, "/sortOrder" }, "intensity", { "Intensity", " INTENSITY" }, { "intensities", "int" } },
    { { "search_sources_by_energy", search, "/source_category" }, "Medical Nuclides",
      { "medical nuclides", "Medical_Nuclides", " medical-nuclides " }, { "Medicine", "Nuclides" } },
    { { "search_sources_by_energy", search, "/sort_by" }, "SumEnergyDifference", { "sumenergydifference" }, { "EnergyDifference" } },
    { { "load_detector_efficiency_function", formula, "/geometryType" }, "FarFieldAbsolute", { "farfieldabsolute", " FarFieldAbsolute " }, { "FarField" } },
    { { "load_detector_efficiency_function", formula, "/energyUnits" }, "MeV", { "mev", " MeV " }, { "M" } },
    { { "get_spectrum_image", json::object(), "/y_axis_scale" }, "linear", { "Linear", " LINEAR " }, { "lin" } },
    { { "get_spectrum_image", json::object(), "/format" }, "png", { "PNG", "Png " }, { "p", "image/png" } }
  };

  for( const ListedValue &value : values )
  {
    const auto run = [&]( const json &given ) -> json {
      json result;
      BOOST_CHECK_NO_THROW( result = fixture.llmToolRegistry().executeTool( value.place.tool, value.place.with( given ), fixture.m_interspec ) );
      return result;
    };

    BOOST_TEST_CONTEXT( value.place.tool << " " << value.place.pointer )
    {
      const json expected = run( value.value );
      BOOST_REQUIRE( !expected.is_null() );
      for( const string &same : value.same )
        BOOST_CHECK_MESSAGE( run( same ) == expected, "'" << same << "' is not '" << value.value << "'" );
      for( const string &refused : value.refused )
        BOOST_CHECK_MESSAGE( !refusal_of( fixture, value.place.tool, value.place.with( refused ) ).empty(), "'" << refused << "' is taken" );
    }
  }//for( const ListedValue &value : values )

  SpectrumChartImage::setRasterRenderer( nullptr );
}//test_listed_value_spellings


// The tool of the MCP server that starts one of the assistant's agents is not in the configuration file of the tools.
BOOST_AUTO_TEST_CASE( test_agent_name_spellings )
{
  InterSpecTestFixture fixture;

  LlmConfig config = *LlmConfig::load();
  config.mcpServer.allowAgentInvocation = true;
  config.llmApi.enabled = true;
  config.llmApi.providers.resize( 1 );
  config.llmApi.activeProviderIndex = 0;
  config.llmApi.providers[0].apiEndpoint = "http://localhost:1/unused";
  const LlmTools::ToolRegistry registry( config );
  const LlmTools::SharedTool * const tool = registry.getTool( "invoke_agent" );
  BOOST_REQUIRE( tool );

  // Without a prompt nothing is sent, but the name is looked at first
  const auto error_of = [&]( const string &name ) -> string {
    string error;
    tool->asyncStreamingExecutor( {{"agent_type", name}}, fixture.m_interspec, nullptr, nullptr,
                                  [&error]( std::variant<json,string> answer ){ error = std::get<string>( answer ); }, []( const json & ){}, nullptr );
    return error;
  };
  for( const string name : { "NuclideId", "nuclideid", " NUCLIDEID " } )
    BOOST_CHECK_EQUAL( error_of( name ), "Empty prompt: nothing to submit." );
  for( const string name : { "Nuclide", "" } )
    BOOST_CHECK( SpecUtils::starts_with( error_of( name ), "Unknown agent type" ) );
}//test_agent_name_spellings


// A weak line can be the peak when shielding removes the source's stronger lines, so these are given with it
BOOST_AUTO_TEST_CASE( test_searchGivesStrongerLines )
{
  InterSpecTestFixture fixture;
  const LlmTools::ToolRegistry &registry = fixture.llmToolRegistry();

  json result;
  BOOST_REQUIRE_NO_THROW( result = registry.executeTool( "search_sources_by_energy",
                      json{ {"energies", {302.85, 383.85}}, {"window", 0.5}, {"max_results", 50} }, fixture.m_interspec ) );

  bool found_xe133 = false, found_ba133 = false;
  for( const json &source : result["sources"] )
  {
    const string name = source["source"].get<string>();
    const json &match = source["energy_matches"][0];
    if( name == "Xe133" )
    {
      found_xe133 = true;
      BOOST_CHECK_LT( match["relative_br"].get<double>(), 0.01 );
      BOOST_REQUIRE( match.contains( "stronger_lines_keV" ) );
      BOOST_TEST_MESSAGE( "Xe133 303 keV: stronger lines " << match["stronger_lines_keV"].dump() );
      BOOST_CHECK_LT( match["stronger_lines_keV"][0].get<double>(), 302.85 );
      BOOST_REQUIRE( match.contains( "stronger_lines_hidden_by" ) );
      BOOST_TEST_MESSAGE( "Xe133: stronger lines are hidden by " << match["stronger_lines_hidden_by"] );
      BOOST_CHECK( SpecUtils::contains( match["stronger_lines_hidden_by"].get<string>(), "Pb" ) );
    }else if( name == "Ba133" )
    {
      found_ba133 = true;
      // No shield hides 356 keV while leaving 303 keV
      BOOST_CHECK( match.contains( "stronger_lines_keV" ) );
      BOOST_CHECK( !match.contains( "stronger_lines_hidden_by" ) );
    }
  }//for( const json &source : result["sources"] )
  BOOST_CHECK( found_xe133 );
  BOOST_CHECK( found_ba133 );

  // K42's 312.6 keV line is weak too, but its strongest line is at higher energy, where shielding does less
  BOOST_REQUIRE_NO_THROW( result = registry.executeTool( "search_sources_by_energy",
                      json{ {"energies", {312.6}}, {"window", 0.5}, {"max_results", 100} }, fixture.m_interspec ) );
  bool found_k42 = false;
  for( const json &source : result["sources"] )
  {
    if( source["source"] != "K42" )
      continue;
    found_k42 = true;
    BOOST_CHECK( source["energy_matches"][0].contains( "stronger_lines_keV" ) );
    BOOST_CHECK( !source["energy_matches"][0].contains( "stronger_lines_hidden_by" ) );
  }
  BOOST_CHECK( found_k42 );

  // Xe133 is made together with Xe133m, and outlives it, so there can be more of it than has grown in: hiding its stronger lines
  //  is then enough, and there is no need to also hide the 233 keV line of Xe133m.  Peaks of both are seen together, behind lead.
  BOOST_REQUIRE_NO_THROW( result = registry.executeTool( "search_sources_by_energy",
                      json{ {"energies", {233.22, 302.85, 383.85}}, {"window", 0.5}, {"max_results", 50} }, fixture.m_interspec ) );
  bool found_xe133m = false;
  for( const json &source : result["sources"] )
  {
    if( source["source"] != "Xe133m" )
      continue;
    found_xe133m = true;
    const json &matches = source["energy_matches"];
    BOOST_REQUIRE_EQUAL( matches.size(), 3 );

    // Xe133m emits this line itself
    BOOST_REQUIRE( matches[0].contains( "stronger_lines_hidden_by" ) );
    BOOST_CHECK( !SpecUtils::contains( matches[0]["stronger_lines_hidden_by"].get<string>(), "grows in" ) );

    for( size_t i = 1; i < 3; ++i )
    {
      BOOST_CHECK_CLOSE( matches[i]["stronger_lines_keV"][0].get<double>(), 233.2, 0.1 );
      BOOST_REQUIRE( matches[i].contains( "stronger_lines_hidden_by" ) );
      const string hidden_by = matches[i]["stronger_lines_hidden_by"].get<string>();
      BOOST_TEST_MESSAGE( "Xe133m, " << matches[i]["matched_energy"] << " keV: " << hidden_by );
      BOOST_CHECK( SpecUtils::contains( hidden_by, "more Xe133 than grows in from Xe133m" ) );
      const double mm_needed = std::stod( hidden_by );
      BOOST_CHECK( (mm_needed > 3.0) && (mm_needed < 7.0) );
    }
  }//for( const json &source : result["sources"] )
  BOOST_CHECK( found_xe133m );

  // This is only for isomers: more Tl208 or U235 than comes from these sources would be evidence of some other source
  const vector<pair<string,double>> not_isomers{ {"Th232", 583.19}, {"Pu239", 205.31} };
  for( const pair<string,double> &name_energy : not_isomers )
  {
    BOOST_REQUIRE_NO_THROW( result = registry.executeTool( "search_sources_by_energy",
          json{ {"energies", {name_energy.second}}, {"window", 0.5}, {"max_results", 500} }, fixture.m_interspec ) );
    bool found = false;
    for( const json &source : result["sources"] )
    {
      if( source["source"] != name_energy.first )
        continue;
      found = true;
      BOOST_CHECK( source["energy_matches"][0].contains( "stronger_lines_keV" ) );
      BOOST_CHECK( !source["energy_matches"][0].contains( "stronger_lines_hidden_by" ) );
    }
    BOOST_CHECK_MESSAGE( found, name_energy.first << " is not in the results" );
  }//for( loop over sources with progeny that are not their ground state )
}//test_searchGivesStrongerLines


// What LLMs were seen to get slightly wrong is fixed, or they are told, rather than being ignored
BOOST_AUTO_TEST_CASE( test_argumentsMatchedToSchema )
{
  InterSpecTestFixture fixture;
  const LlmTools::ToolRegistry &registry = fixture.llmToolRegistry();
  load_analyst_test_foreground( fixture.m_interspec, sm_q567 );

  const auto count_peaks = []( const json &result ) -> size_t {
    size_t num_peaks = 0;
    for( const json &roi : result["rois"] )
      num_peaks += roi["peaks"].size();
    return num_peaks;
  };

  json all, result;
  BOOST_REQUIRE_NO_THROW( all = registry.executeTool( "get_peaks", json::object(), fixture.m_interspec ) );
  const size_t num_all = count_peaks( all );
  BOOST_REQUIRE_GT( num_all, 4 );
  BOOST_CHECK( !all.contains( "smallerPeaksNotShown" ) );
  BOOST_CHECK( !all.contains( "argumentsNotUsed" ) );

  // A name and an enum value that differ in case and underscores, and a number as a string; the limit
  //  applies to every filter, and what is left out is said
  BOOST_REQUIRE_NO_THROW( result = registry.executeTool( "get_peaks",
                          json{ {"max_results", "3"}, {"spec_type", "foreground"} }, fixture.m_interspec ) );
  BOOST_CHECK_EQUAL( count_peaks( result ), 3 );
  BOOST_REQUIRE( result.contains( "smallerPeaksNotShown" ) );
  BOOST_CHECK_EQUAL( result["smallerPeaksNotShown"].get<size_t>(), num_all - 3 );
  BOOST_CHECK( !result.contains( "argumentsNotUsed" ) );

  double smallest_shown = std::numeric_limits<double>::max();
  for( const json &roi : result["rois"] )
  {
    for( const json &peak : roi["peaks"] )
      smallest_shown = std::min( smallest_shown, peak["amplitude"].get<double>() );
  }
  size_t num_larger = 0;
  for( const json &roi : all["rois"] )
  {
    for( const json &peak : roi["peaks"] )
      num_larger += (peak["amplitude"].get<double>() > smallest_shown);
  }
  BOOST_CHECK_EQUAL( num_larger, 2 );

  // An argument the tool does not have is refused, with the ones it does have (see also test_argument_names)
  try
  {
    registry.executeTool( "get_peaks", json{ {"minimum", 100} }, fixture.m_interspec );
    BOOST_ERROR( "get_peaks with an argument it does not have should fail" );
  }catch( const std::exception &e )
  {
    BOOST_CHECK_MESSAGE( SpecUtils::contains( e.what(), "'minimum'" ), e.what() );
    BOOST_CHECK_MESSAGE( SpecUtils::contains( e.what(), "'lowerEnergy'" ), e.what() );
  }

  try
  {
    registry.executeTool( "get_expected_fwhm", json{ {"keV", 661.7} }, fixture.m_interspec );
    BOOST_ERROR( "get_expected_fwhm without an energy should fail" );
  }catch( const std::exception &e )
  {
    BOOST_CHECK_MESSAGE( SpecUtils::contains( e.what(), "'keV'" ), e.what() );
  }

  // Units added to a name are not a reason to lose the argument, but how it was taken is said
  BOOST_REQUIRE_NO_THROW( result = registry.executeTool( "get_expected_fwhm", json{ {"energy_keV", 661.7} }, fixture.m_interspec ) );
  BOOST_CHECK_CLOSE( result["energy"].get<double>(), 661.7, 0.001 );
  BOOST_CHECK( result.contains( "argumentsInterpreted" ) );
  BOOST_REQUIRE_NO_THROW( result = registry.executeTool( "sum_peak_check", json{ {"energy", 558.34}, {"distance_cm", 20} },
                                                         fixture.m_interspec ) );
  BOOST_REQUIRE( result.contains( "argumentsInterpreted" ) );
  BOOST_CHECK( SpecUtils::contains( result["argumentsInterpreted"][0].get<string>(), "'distance'" ) );

  // ... though anything else added can mean something else
  BOOST_CHECK_THROW( registry.executeTool( "get_peaks", json{ {"lowerEnergyUncertainty", 2500} }, fixture.m_interspec ), std::exception );

  // An array as a string, plain energies, and a lone value for an array
  for( const json &energies : { json( "[279.2]" ), json::array( { 279.2 } ), json( 279.2 ),
                                json::array( { json{ {"energy", 279.2}, {"window", 1.0} } } ) } )
  {
    BOOST_REQUIRE_NO_THROW( result = registry.executeTool( "search_sources_by_energy",
                            json{ {"energies", energies}, {"window", 1.0} }, fixture.m_interspec ) );
    BOOST_CHECK( !result["sources"].empty() );
    BOOST_CHECK( result["windows_keV"] == json::array( { 1.0 } ) );
  }

  // Numbers do not have the digits past the precision of a float
  BOOST_REQUIRE_NO_THROW( result = registry.executeTool( "currie_mda_calc", json{ {"energy", 59.54} }, fixture.m_interspec ) );
  BOOST_CHECK_EQUAL( result["gammaEnergy"].dump(), "59.54" );

  // A tool that does not exist
  try
  {
    registry.executeTool( "get_peak_checkpoint", json::object(), fixture.m_interspec );
    BOOST_ERROR( "A tool that does not exist should fail" );
  }catch( const std::exception &e )
  {
    BOOST_CHECK_MESSAGE( SpecUtils::contains( e.what(), "create_peak_checkpoint" ), e.what() );
  }
}//test_argumentsMatchedToSchema


BOOST_AUTO_TEST_CASE( test_countsInSeveralRanges )
{
  InterSpecTestFixture fixture;
  const LlmTools::ToolRegistry &registry = fixture.llmToolRegistry();
  load_analyst_test_foreground( fixture.m_interspec, sm_q567 );

  json table, single;
  BOOST_REQUIRE_NO_THROW( table = registry.executeTool( "get_counts_in_energy_range",
                          json{ {"ranges", json::array( { json::array({270, 290}), json::array({390, 410}) } )} }, fixture.m_interspec ) );
  BOOST_REQUIRE_EQUAL( table["rows"].size(), 2 );
  BOOST_CHECK_EQUAL( table["columns"].size(), table["rows"][0].size() );

  BOOST_REQUIRE_NO_THROW( single = registry.executeTool( "get_counts_in_energy_range",
                                   json{ {"lowerEnergy", 390}, {"upperEnergy", 410} }, fixture.m_interspec ) );
  BOOST_CHECK_EQUAL( table["rows"][1][0].get<double>(), single["lowerEnergy"].get<double>() );
  BOOST_CHECK_CLOSE( table["rows"][1][2].get<double>(), single["foregroundCounts"].get<double>(), 0.5 );

  BOOST_CHECK_THROW( registry.executeTool( "get_counts_in_energy_range", json{ {"ranges", json::array( { 270, 290 } )} },
                                           fixture.m_interspec ), std::exception );
  BOOST_CHECK_THROW( registry.executeTool( "get_counts_in_energy_range", json::object(), fixture.m_interspec ), std::exception );
}//test_countsInSeveralRanges


BOOST_AUTO_TEST_CASE( test_mdaUnitsAndMissingInputs )
{
  InterSpecTestFixture fixture;
  const LlmTools::ToolRegistry &registry = fixture.llmToolRegistry();
  load_analyst_test_foreground( fixture.m_interspec, sm_q567 );

  // Without a distance the limits are still given in counts, with why there is no activity
  json result;
  BOOST_REQUIRE_NO_THROW( result = registry.executeTool( "currie_mda_calc",
                          json{ {"energy", 661.66}, {"nuclide", "Cs137"} }, fixture.m_interspec ) );
  BOOST_CHECK( result.contains( "detectionLimit" ) );
  BOOST_CHECK( result.contains( "noActivityGiven" ) );
  BOOST_CHECK( !result.contains( "detectionLimitActivity" ) );

  BOOST_REQUIRE_NO_THROW( registry.executeTool( "load_detector_efficiency_function",
                          json{ {"identifier", "ORTEC Detective-EX100_LANL_025cm (40%)"} }, fixture.m_interspec ) );

  // The ways a shielding layer gets written all give the same answer, which has its units
  const vector<json> same_layers = {
    json{ {"material", "Fe"}, {"thickness", "1 cm"} },
    json{ {"Material", "Fe"}, {"Thickness", "10 mm"} },
    json{ {"material", "Fe"}, {"arealDensity", 7.874} },
    json{ {"material", "Fe"}, {"thickness", "7.874 g/cm2"} }
  };

  double first_transmission = -1.0;
  for( const json &layer : same_layers )
  {
    json params{ {"energy", 661.66}, {"nuclide", "Cs137"}, {"distance", "1 m"}, {"shielding", json::array( { layer } )} };
    BOOST_REQUIRE_NO_THROW( result = registry.executeTool( "currie_mda_calc", params, fixture.m_interspec ) );
    BOOST_REQUIRE( result.contains( "shieldingTransmission" ) );
    const double transmission = result["shieldingTransmission"].get<double>();
    if( first_transmission < 0.0 )
      first_transmission = transmission;
    BOOST_CHECK_CLOSE( transmission, first_transmission, 0.5 );

    BOOST_REQUIRE( result["detectionLimitActivity"].is_string() );
    const string limit = result["detectionLimitActivity"].get<string>();
    BOOST_CHECK_MESSAGE( SpecUtils::contains( limit, "Bq" ) && SpecUtils::contains( limit, "Ci" ), limit );

    params["energies"] = json::array( { 661.66 } );
    params.erase( "energy" );
    params.erase( "nuclide" );
    BOOST_REQUIRE_NO_THROW( result = registry.executeTool( "photopeak_detection_efficiency", params, fixture.m_interspec ) );
    BOOST_CHECK_CLOSE( result["results"][0]["shieldingAttenuations"][0].get<double>(), first_transmission, 0.5 );
  }//for( const json &layer : same_layers )

  // Two layers multiply
  const json two_layers{ {"energy", 661.66}, {"nuclide", "Cs137"}, {"distance", "1 m"},
                         {"shielding", json::array( { same_layers[0], same_layers[1] } )} };
  BOOST_REQUIRE_NO_THROW( result = registry.executeTool( "currie_mda_calc", two_layers, fixture.m_interspec ) );
  BOOST_CHECK_CLOSE( result["shieldingTransmission"].get<double>(), first_transmission*first_transmission, 1.0 );

  const json bad_layer{ {"energy", 661.66}, {"nuclide", "Cs137"}, {"distance", "1 m"}, {"shielding", json{ {"material", "Fe"} } } };
  BOOST_CHECK_THROW( registry.executeTool( "currie_mda_calc", bad_layer, fixture.m_interspec ), std::exception );

  // An areal density given as the thickness, for the dose tool
  const json dose_params{ {"nuclide", "Co60"}, {"distance", "1 m"}, {"activity", "1 mCi"}, {"material", "Fe"} };
  json with_ad = dose_params, with_thickness = dose_params, dose_ad, dose_thickness;
  with_ad["arealDensity"] = 20;
  with_thickness["thickness"] = "20 g/cm2";
  BOOST_REQUIRE_NO_THROW( dose_ad = registry.executeTool( "calculate_dose", with_ad, fixture.m_interspec ) );
  BOOST_REQUIRE_NO_THROW( dose_thickness = registry.executeTool( "calculate_dose", with_thickness, fixture.m_interspec ) );
  BOOST_CHECK_CLOSE( dose_ad["dose_rate_Sv_per_hr"].get<double>(), dose_thickness["dose_rate_Sv_per_hr"].get<double>(), 0.01 );
}//test_mdaUnitsAndMissingInputs


BOOST_AUTO_TEST_CASE( test_decayToToday )
{
  InterSpecTestFixture fixture;
  const LlmTools::ToolRegistry &registry = fixture.llmToolRegistry();

  const json params{ {"nuclide", "Co60"}, {"activity", "10 uCi"}, {"start_date", "2020-01-15"} };
  json with_today = params, implied, today;
  with_today["end_date"] = "today";
  BOOST_REQUIRE_NO_THROW( implied = registry.executeTool( "decay_calculator", params, fixture.m_interspec ) );
  BOOST_REQUIRE_NO_THROW( today = registry.executeTool( "decay_calculator", with_today, fixture.m_interspec ) );
  BOOST_CHECK_EQUAL( implied["direction"].get<string>(), "forward" );
  BOOST_CHECK_EQUAL( implied["start_date"].get<string>(), "2020-01-15" );
  BOOST_CHECK_EQUAL( implied["end_date"].get<string>(), today["end_date"].get<string>() );
  BOOST_CHECK( implied["final_activities"] == today["final_activities"] );

  // An activity given for today, and an earlier date, decays back
  const json back{ {"nuclide", "Co60"}, {"activity", "10 uCi"}, {"end_date", "2020-01-15"} };
  BOOST_REQUIRE_NO_THROW( today = registry.executeTool( "decay_calculator", back, fixture.m_interspec ) );
  BOOST_CHECK_EQUAL( today["direction"].get<string>(), "back_decay" );

  // Progeny are listed strongest first, without ones some 1E-20 of the parent
  const json chain{ {"nuclide", "Pu241"}, {"activity", "1 Ci"}, {"time_duration", "20 y"}, {"include_progeny", true} };
  BOOST_REQUIRE_NO_THROW( today = registry.executeTool( "decay_calculator", chain, fixture.m_interspec ) );
  BOOST_REQUIRE_GE( today["final_activities"].size(), 2 );
  BOOST_CHECK_EQUAL( today["final_activities"][0]["nuclide"].get<string>(), "Pu241" );
  BOOST_CHECK_EQUAL( today["final_activities"][1]["nuclide"].get<string>(), "Am241" );
  BOOST_CHECK( today.contains( "progeny_below_1E-12_not_listed" ) );
}//test_decayToToday


BOOST_AUTO_TEST_CASE( test_loadDetectorByPartOfName )
{
  InterSpecTestFixture fixture;
  const LlmTools::ToolRegistry &registry = fixture.llmToolRegistry();
  load_analyst_test_foreground( fixture.m_interspec, sm_q567 );

  json result;
  BOOST_REQUIRE_NO_THROW( result = registry.executeTool( "load_detector_efficiency_function",
                                    json{ {"identifier", "Detective-X"} }, fixture.m_interspec ) );
  BOOST_CHECK_MESSAGE( SpecUtils::contains( result.dump(), "Detective-X_LANL" ), result.dump() );
  BOOST_REQUIRE( result.contains( "warnings" ) );
  BOOST_CHECK( SpecUtils::contains( result["warnings"].dump(), "Detective-X" ) );

  // Another relative efficiency is another detector: it is suggested, but not loaded
  const shared_ptr<const DetectorPeakResponse> before = fixture.m_interspec->measurment( SpecUtils::SpectrumType::Foreground )->detector();
  try
  {
    registry.executeTool( "load_detector_efficiency_function", json{ {"identifier", "Canberra Falcon5000_LANL_025cm (40%)"} },
                          fixture.m_interspec );
    BOOST_ERROR( "A detector of another efficiency was loaded" );
  }catch( const std::exception &e )
  {
    BOOST_CHECK_MESSAGE( SpecUtils::contains( e.what(), "Canberra Falcon5000_LANL_025cm (18%)" ), e.what() );
  }
  BOOST_CHECK( fixture.m_interspec->measurment( SpecUtils::SpectrumType::Foreground )->detector() == before );

  // Part of a word, or a part several detectors share, does not say which is meant
  for( const char * const name : { "HPGe 4", "HPGe" } )
    BOOST_CHECK_THROW( registry.executeTool( "load_detector_efficiency_function", json{ {"identifier", name} },
                                             fixture.m_interspec ), std::exception );
}//test_loadDetectorByPartOfName


// The arguments a tool uses are not said to be unused, or refused, for how they are written; and ones it does not use are not
//  quietly left out.
BOOST_AUTO_TEST_CASE( test_otherSpellingsOfArguments )
{
  InterSpecTestFixture fixture;
  InterSpec * const interspec = fixture.m_interspec;
  const LlmTools::ToolRegistry &registry = fixture.llmToolRegistry();

  const auto result_of = [&]( const string &tool, const json &params ) -> json {
    json result;
    BOOST_TEST_CONTEXT( tool << " " << params.dump() )
      BOOST_REQUIRE_NO_THROW( result = registry.executeTool( tool, params, interspec ) );
    return result;
  };
  const auto error_of = [&]( const string &tool, const json &params ) -> string {
    try
    {
      registry.executeTool( tool, params, interspec );
    }catch( const std::exception &e )
    {
      return e.what();
    }
    return "";
  };

  result_of( "load_detector_efficiency_function", {{"identifier", "ORTEC Detective-EX100_LANL_025cm (40%)"}} );

  // Shielding layers
  const auto transmission = [&]( const json &layer ) -> double {
    const json result = result_of( "photopeak_detection_efficiency", {{"energies", {661.66}}, {"distance", "1 m"},
                                                                      {"shielding", json::array( { layer } )}} );
    BOOST_CHECK_MESSAGE( !result.contains( "argumentsNotUsed" ), result.dump() );
    return result["results"][0]["shieldingAttenuations"][0].get<double>();
  };
  const double generic = transmission( {{"arealDensity", 20}, {"atomicNumber", 26}} );
  BOOST_CHECK_EQUAL( transmission( {{"AD", 20}, {"AN", 26}} ), generic );
  BOOST_CHECK_EQUAL( transmission( {{"material", ""}, {"thickness", 0}, {"arealDensity", 20}, {"atomicNumber", 26}} ), generic );
  const double iron = transmission( {{"material", "Fe"}, {"thickness", "1 cm"}} );
  BOOST_CHECK_EQUAL( transmission( {{"material", "Fe"}, {"radial_thickness", "1 cm"}} ), iron );
  BOOST_CHECK_EQUAL( transmission( {{"material", "Fe"}, {"thickness", "1 cm"}, {"arealDensity", 0}, {"atomicNumber", 0}} ), iron );
  BOOST_CHECK_EQUAL( transmission( {{"material", "Fe"}, {"thickness", "1 cm"}, {"arealDensity", ""}, {"atomicNumber", nullptr}} ), iron );
  BOOST_CHECK( SpecUtils::contains( error_of( "photopeak_detection_efficiency", {{"energies", {661.66}},
                                       {"shielding", {{{"material", "Fe"}, {"depth", "1 cm"}}}}} ), "'depth'" ) );

  // A list as text; not if it can also be read as one number
  for( const char * const energies : { "911,969", "1,332.5" } )
    BOOST_CHECK( SpecUtils::contains( error_of( "photopeak_detection_efficiency", {{"energies", energies}, {"distance", "1 m"}} ), "JSON array" ) );
  const json listed = result_of( "photopeak_detection_efficiency", {{"energies", "911, 969"}, {"distance_cm", "100"}, {"includeAirAttenuation", false}} );
  BOOST_REQUIRE_EQUAL( listed["results"].size(), 2 );
  BOOST_CHECK_EQUAL( listed["results"][0]["energy"].get<double>(), 911.0 );
  BOOST_CHECK_CLOSE( listed["results"][0]["finalEfficiency"].get<double>(),
                     result_of( "photopeak_detection_efficiency", {{"energies", {911}}, {"distance", "1 m"}, {"IncludeAirAttenuation", false}}
                              )["results"][0]["finalEfficiency"].get<double>(), 0.001 );

  // An "m" added to the name of a time is not meters
  BOOST_CHECK( SpecUtils::contains( error_of( "decay_calculator", {{"nuclide", "Co60"}, {"activity", "1 uCi"}, {"time_duration_m", 6}} ),
                                    "'time_duration_m'" ) );

  // Two spellings of one argument: neither quietly wins
  BOOST_CHECK( !error_of( "get_peaks", {{"max_results", 5}, {"max-results", 9}} ).empty() );

  // Much too deeply nested JSON is refused, rather than overflowing the stack
  BOOST_CHECK( !error_of( "search_sources_by_energy", {{"energies", string( 200000, '[' )}} ).empty() );

  // A tool's own explanation is given for arguments that belong to another tool
  BOOST_CHECK( SpecUtils::contains( error_of( "activity_fit", {{"distance", "50 cm"}} ), "modify_shielding_source_config" ) );
  BOOST_CHECK( SpecUtils::contains( error_of( "get_peaks", {{"minimum", 100}} ), "was not made" ) );

  // The shape of a peak, named like the result gives it; but not other names
  BOOST_REQUIRE_EQUAL( result_of( "add_analysis_peak", {{"energy", 776.5}, {"source", "Br82"}} )["status"].get<string>(), "success" );
  const json shape = result_of( "set_peak_shape", {{"energy", 776.5}, {"skewType", "Bortel"}, {"skewParams", {{"skewPar0", 1.25}}},
                                                   {"fit_for_skew_par0", false}} );
  BOOST_CHECK_MESSAGE( SpecUtils::contains( shape.dump(), "\"skewPar0\":1.25" ), shape.dump() );
  BOOST_CHECK( SpecUtils::contains( error_of( "set_peak_shape", {{"energy", 776.5}, {"skewParam0", 1.25}} ), "'skewParam0'" ) );
  BOOST_CHECK( SpecUtils::contains( error_of( "set_peak_shape", {{"energy", 776.5}, {"skewPar9", 1.25}} ), "'skewPar9'" ) );
}//test_otherSpellingsOfArguments


// Seven digits of a longitude can be off by tens of meters
BOOST_AUTO_TEST_CASE( test_positionsKeepTheirDigits )
{
  InterSpecTestFixture fixture;
  const shared_ptr<SpecMeas> meas = fixture.m_interspec->measurment( SpecUtils::SpectrumType::Foreground );
  BOOST_REQUIRE( meas );
  BOOST_REQUIRE( !meas->measurements().empty() );
  meas->set_position( -106.5234567, 35.0567891, SpecUtils::time_point_t{}, meas->measurements().front() );
  fixture.m_interspec->setSpectrum( meas, meas->sample_numbers(), SpecUtils::SpectrumType::Foreground, {} );

  json info;
  BOOST_REQUIRE_NO_THROW( info = fixture.llmToolRegistry().executeTool( "get_spectrum_info", json::object(), fixture.m_interspec ) );
  BOOST_REQUIRE_MESSAGE( info.contains( "gpsLongitude" ), info.dump() );
  BOOST_CHECK_SMALL( info["gpsLongitude"].get<double>() - -106.5234567, 1.0E-6 );
  BOOST_CHECK_SMALL( info["gpsLatitude"].get<double>() - 35.0567891, 1.0E-6 );
}//test_positionsKeepTheirDigits


// Lines of Th232 that are only background are not evidence of it, or of any other source; and of a source, Th228 is told from Th232
//  only by lines that should have been seen.
BOOST_AUTO_TEST_CASE( test_backgroundLevelPeaks )
{
  InterSpecTestFixture fixture;
  InterSpec * const interspec = fixture.m_interspec;
  const LlmTools::ToolRegistry &registry = fixture.llmToolRegistry();

  const auto load_foreground = [&]( const string &filename ){
    const string path = SpecUtils::append_path( InterSpec::staticDataDirectory(),
                                                "reference_spectra/Common_Field_Nuclides/Detective X/" + filename );
    const shared_ptr<SpecMeas> meas = make_shared<SpecMeas>();
    BOOST_REQUIRE( meas->load_file( path, SpecUtils::ParserType::Auto, path ) );
    interspec->setSpectrum( meas, meas->sample_numbers(), SpecUtils::SpectrumType::Foreground, {} );
  };
  const auto fit = [&]( const json &params ) -> json {
    json result;
    BOOST_REQUIRE_NO_THROW( result = registry.executeTool( "add_analysis_peaks_for_source", params, interspec ) );
    BOOST_REQUIRE_MESSAGE( result.contains( "peaks" ) && !result["peaks"].empty(), params.dump() << ": " << result.dump() );
    BOOST_TEST_MESSAGE( "At background level: " << result.value( "backgroundLevelPeaks_keV", json::array() ).dump()
                        << "; " << result.value( "backgroundLevelPeaks_note", "" ) << "; " << result.value( "Th228_or_Th232", "" ) );
    return result;
  };

  // The background's peaks have not been searched for: that is said, rather than looking like all peaks are above it
  const json natural = {{"source", nullptr}, {"options", {"FitNormPeaks"}}};
  load_foreground( "background.txt" );
  const shared_ptr<SpecMeas> background = interspec->measurment( SpecUtils::SpectrumType::Background );
  BOOST_REQUIRE( background );
  if( !background->automatedSearchPeaks( interspec->displayedSamples( SpecUtils::SpectrumType::Background ) ) )
    BOOST_CHECK( SpecUtils::contains( fit( natural ).value( "backgroundLevelPeaks_note", "" ), "Not checked" ) );

  BOOST_REQUIRE_NO_THROW( registry.executeTool( "get_peaks", {{"specType", "Background"}}, interspec ) );
  BOOST_REQUIRE( background->automatedSearchPeaks( interspec->displayedSamples( SpecUtils::SpectrumType::Background ) ) );

  const json of_background = fit( natural );
  BOOST_CHECK( of_background.value( "backgroundLevelPeaks_keV", json::array() ).size() > 10 );
  BOOST_CHECK( !of_background.contains( "Th228_or_Th232" ) );

  const vector<pair<const char *,bool>> sources = { {"Th228_Unshielded.txt", true}, {"Th228_Shielded.txt", true},
                                                    {"Th232_Unshielded.txt", false}, {"Th232_Shielded.txt", false} };
  for( const pair<const char *,bool> &source : sources )
  {
    load_foreground( source.first );
    BOOST_REQUIRE_NO_THROW( registry.executeTool( "get_peaks", json::object(), interspec ) );
    BOOST_CHECK_MESSAGE( fit( {{"source", "Th232"}} ).contains( "Th228_or_Th232" ) == source.second, source.first );
  }
}//test_backgroundLevelPeaks


// The default list of lines has the ones a shielded source is seen by, however weak they are next to the strongest
BOOST_AUTO_TEST_CASE( test_sourcePhotonsOfShieldedSources )
{
  InterSpecTestFixture fixture;
  const LlmTools::ToolRegistry &registry = fixture.llmToolRegistry();

  const auto energies = [&]( const json &params ) -> vector<double> {
    json result;
    BOOST_REQUIRE_NO_THROW( result = registry.executeTool( "source_photons", params, fixture.m_interspec ) );
    vector<double> answer;
    for( const json &row : result["photons"]["rows"] )
      answer.push_back( row[0].get<double>() );
    if( result.contains( "weakerLinesNotShown" ) )
      BOOST_TEST_MESSAGE( params.dump() << ": " << answer.size() << " lines, " << result["weakerLinesNotShown"] << " not shown" );
    return answer;
  };
  const auto has = []( const vector<double> &lines, const double energy ) -> bool {
    return std::any_of( begin(lines), end(lines), [energy]( const double e ){ return fabs(e - energy) < 0.6; } );
  };

  const vector<pair<string,vector<double>>> expected = {
    { "Pu239", { 51.6, 129.3, 375.0, 413.7, 645.9, 658.9, 717.7, 769.1 } },
    { "Am241", { 59.5, 662.4, 722.0 } },
    { "Pu241", { 148.6, 208.0, 662.4, 722.0 } },
    { "U235", { 143.8, 185.7, 205.3 } },
    { "U238", { 63.3, 766.4, 1001.0, 1737.7, 1831.3 } },
    { "Ra226", { 186.2, 351.9, 609.3, 1764.5, 2204.1, 2447.7 } },
    { "Th232", { 238.6, 583.2, 911.2, 969.0, 1588.2, 2614.5 } },
    { "Eu152", { 121.8, 344.3, 1408.0 } }
  };
  for( const pair<string,vector<double>> &source : expected )
  {
    const vector<double> lines = energies( {{"source", source.first}} );
    BOOST_CHECK_LE( lines.size(), 100 );
    for( const double energy : source.second )
      BOOST_CHECK_MESSAGE( has( lines, energy ), source.first << " list does not have " << energy << " keV" );
  }

  // A number that is asked for is of the most intense lines
  const vector<double> three = energies( {{"source", "Ba133"}, {"maxResults", 3}, {"minEnergy", 100}} );
  BOOST_REQUIRE_EQUAL( three.size(), 3 );
  BOOST_CHECK( has( three, 356.0 ) && has( three, 302.9 ) && has( three, 383.8 ) );
}//test_sourcePhotonsOfShieldedSources


// For a fixed geometry the activity needs no distance, and is per what the efficiency is for
BOOST_AUTO_TEST_CASE( test_mdaFixedGeometry )
{
  InterSpecTestFixture fixture;
  const LlmTools::ToolRegistry &registry = fixture.llmToolRegistry();
  load_analyst_test_foreground( fixture.m_interspec, sm_q567 );

  json detector{ {"formula", "0.01"}, {"geometryType", "FixedGeomTotalAct"} }, result;
  BOOST_REQUIRE_NO_THROW( registry.executeTool( "load_detector_efficiency_function", detector, fixture.m_interspec ) );
  const json params{ {"energy", 661.66}, {"nuclide", "Cs137"} };
  BOOST_REQUIRE_NO_THROW( result = registry.executeTool( "currie_mda_calc", params, fixture.m_interspec ) );
  BOOST_CHECK( !result.contains( "noActivityGiven" ) );
  BOOST_REQUIRE_MESSAGE( result.contains( "detectionLimitActivity" ), result.dump() );

  // The limit in counts, over the efficiency, intensity, and live time
  const double live_time = fixture.m_interspec->displayedHistogram( SpecUtils::SpectrumType::Foreground )->live_time();
  const string limit = result["detectionLimitActivity"].get<string>();
  const double activity = PhysicalUnits::stringToActivity( limit.substr( 0, limit.find( " (" ) ) ) / PhysicalUnits::becquerel;
  BOOST_CHECK_CLOSE( activity, result["detectionLimit"].get<double>() / (0.01 * result["branchRatio"].get<double>() * live_time), 0.5 );

  json with_distance = params;
  with_distance["distance"] = "1 m";
  BOOST_CHECK_THROW( registry.executeTool( "currie_mda_calc", with_distance, fixture.m_interspec ), std::exception );

  detector["geometryType"] = "FixedGeomActPerM2";
  BOOST_REQUIRE_NO_THROW( registry.executeTool( "load_detector_efficiency_function", detector, fixture.m_interspec ) );
  BOOST_REQUIRE_NO_THROW( result = registry.executeTool( "currie_mda_calc", params, fixture.m_interspec ) );
  BOOST_CHECK_MESSAGE( SpecUtils::contains( result["detectionLimitActivity"].get<string>(), "Bq/m2" ), result["detectionLimitActivity"] );

  // An energy the nuclide has no line at is an error, also when there would be no activity
  BOOST_CHECK_THROW( registry.executeTool( "currie_mda_calc", json{ {"energy", 700}, {"nuclide", "Cs137"} }, fixture.m_interspec ), std::exception );
}//test_mdaFixedGeometry


// Stronger lines are only given for gammas and x-rays, and only ones that could be in the spectrum
BOOST_AUTO_TEST_CASE( test_strongerLinesThatCanBeSeen )
{
  InterSpecTestFixture fixture;
  const LlmTools::ToolRegistry &registry = fixture.llmToolRegistry();

  json result;
  BOOST_REQUIRE_NO_THROW( result = registry.executeTool( "search_sources_by_energy",
                json{ {"energies", {5443.0}}, {"window", 5}, {"source_category", "Alphas"}, {"max_results", 50} }, fixture.m_interspec ) );
  BOOST_REQUIRE( !result["sources"].empty() );
  for( const json &source : result["sources"] )
    BOOST_CHECK_MESSAGE( !source["energy_matches"][0].contains( "stronger_lines_keV" ), source.dump() );

  const shared_ptr<const SpecUtils::Measurement> spectrum = fixture.m_interspec->displayedHistogram( SpecUtils::SpectrumType::Foreground );
  BOOST_REQUIRE_NO_THROW( result = registry.executeTool( "search_sources_by_energy",
                json{ {"energies", {662.0}}, {"window", 1}, {"max_results", 100}, {"min_branching_ratio", 0} }, fixture.m_interspec ) );
  size_t num_checked = 0;
  for( const json &source : result["sources"] )
  {
    for( const json &energy : source["energy_matches"][0].value( "stronger_lines_keV", json::array() ) )
    {
      num_checked += 1;
      BOOST_CHECK_GE( energy.get<double>(), spectrum->gamma_energy_min() - 0.1 );
      BOOST_CHECK_LE( energy.get<double>(), spectrum->gamma_energy_max() + 0.1 );
    }
  }
  BOOST_CHECK_GT( num_checked, 10 );
}//test_strongerLinesThatCanBeSeen
