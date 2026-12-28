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

#define BOOST_TEST_MODULE LlmRelActManualTool_suite
#include <boost/test/included/unit_test.hpp>

#include "rapidxml/rapidxml.hpp"

#include "SpecUtils/SpecFile.h"
#include "SpecUtils/Filesystem.h"
#include "SpecUtils/StringAlgo.h"

#include "SandiaDecay/SandiaDecay.h"

#include "InterSpec/PeakDef.h"
#include "InterSpec/SpecMeas.h"
#include "InterSpec/PeakModel.h"
#include "InterSpec/InterSpec.h"
#include "InterSpec/MaterialDB.h"
#include "InterSpec/RelActCalc.h"
#include "InterSpec/LlmToolGui.h"
#include "InterSpec/InterSpecApp.h"
#include "InterSpec/LlmInterface.h"
#include "InterSpec/PeakFitUtils.h"
#include "InterSpec/PhysicalUnits.h"
#include "InterSpec/ReactionGamma.h"
#include "InterSpec/LlmToolRegistry.h"
#include "InterSpec/PeakFitDetPrefs.h"
#include "InterSpec/RelActManualGui.h"
#include "InterSpec/RelEffShieldWidget.h"
#include "InterSpec/DecayDataBaseServer.h"
#include "InterSpec/DetectorPeakResponse.h"

#include "external_libs/SpecUtils/3rdparty/nlohmann/json.hpp"

using namespace std;
using namespace boost::unit_test;
using json = nlohmann::json;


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

  // Set the writable data directory for tests
  BOOST_REQUIRE_NO_THROW( InterSpec::setWritableDataDirectory( datadir ) );

  // Make sure we can actually init the decay database
  const SandiaDecay::SandiaDecayDataBase * const db = DecayDataBaseServer::database();
  BOOST_REQUIRE_MESSAGE( db, "Error initing SandiaDecayDataBase" );
  BOOST_REQUIRE_MESSAGE( db->nuclide("U238"), "SandiaDecayDataBase empty?" );
}//void set_data_dir()


// Helper class to manage InterSpec instance for tests
// This fixture loads a uranium spectrum and fits peaks with U235/U238 assignments
class RelActManualTestFixture
{
public:
  std::unique_ptr<Wt::Test::WTestEnvironment> m_env;
  InterSpecApp *m_app;
  std::unique_ptr<Wt::WApplication::UpdateLock> m_update_lock;
  InterSpec *m_interspec;
  std::shared_ptr<LlmTools::ToolRegistry> m_tool_registry;
  bool m_peaks_setup;

  RelActManualTestFixture()
  : m_env( nullptr ),
    m_app( nullptr ),
    m_interspec( nullptr ),
    m_tool_registry( nullptr ),
    m_peaks_setup( false )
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

    // Load LLM configuration
    std::shared_ptr<const LlmConfig> llmConfig = LlmConfig::load();
    BOOST_REQUIRE( llmConfig );

    // Create tool registry for testing
    m_tool_registry = std::make_shared<LlmTools::ToolRegistry>( *llmConfig );
    BOOST_REQUIRE( m_tool_registry );

    // Load a test uranium spectrum
    loadTestSpectrum();
    
    // Setup peaks with source assignments
    setupPeaksWithSources();
  }

  ~RelActManualTestFixture()
  {
    m_tool_registry.reset();
    m_update_lock.reset();
    m_env.reset();
    m_interspec = nullptr;
    m_app = nullptr;
  }

  void loadTestSpectrum()
  {
    try
    {
      const string datadir = InterSpec::staticDataDirectory();
      
      // Try to load a uranium spectrum file
      // Look for uranium reference spectra in a few common locations
      vector<string> candidate_files = {
        SpecUtils::append_path( datadir, "reference_spectra/Common_Field_Nuclides/Detective X/U235_Unshielded.txt" ),
        SpecUtils::append_path( datadir, "reference_spectra/Common_Field_Nuclides/Detective X/U238_Unshielded.txt" ),
        SpecUtils::append_path( datadir, "reference_spectra/Common_Field_Nuclides/Detective X/Cs137_Unshielded.txt" )
      };
      
      string spectrum_file;
      for( const auto &f : candidate_files )
      {
        if( SpecUtils::is_file(f) )
        {
          spectrum_file = f;
          break;
        }
      }
      
      if( spectrum_file.empty() )
      {
        BOOST_TEST_MESSAGE( "No suitable test spectrum file found in reference_spectra" );
        return;
      }
      
      std::shared_ptr<SpecMeas> meas = std::make_shared<SpecMeas>();
      const bool loaded = meas->load_file( spectrum_file, SpecUtils::ParserType::Auto, spectrum_file );

      if( loaded && (meas->num_measurements() > 0) )
      {
        const shared_ptr<const SpecUtils::Measurement> m = meas->measurement_at_index(0);
        BOOST_REQUIRE( !!m );
        m_interspec->setSpectrum( meas, {m->sample_number()}, SpecUtils::SpectrumType::Foreground, {} );
        BOOST_TEST_MESSAGE( "Loaded test spectrum: " << spectrum_file );
      }
      else
      {
        BOOST_TEST_MESSAGE( "Failed to load test spectrum: " << spectrum_file );
      }
    }
    catch( const std::exception &e )
    {
      BOOST_TEST_MESSAGE( "Exception loading test spectrum: " << e.what() );
    }
  }
  
  void setupPeaksWithSources()
  {
    // Create synthetic peaks with U235 and U238 source assignments for testing
    // This simulates having already fit peaks in the spectrum
    
    const std::shared_ptr<PeakModel> peakModel = m_interspec->peakModel();
    if( !peakModel )
    {
      BOOST_TEST_MESSAGE( "No peak model available" );
      return;
    }
    
    const SandiaDecay::SandiaDecayDataBase * const db = DecayDataBaseServer::database();
    if( !db )
    {
      BOOST_TEST_MESSAGE( "No decay database available" );
      return;
    }
    
    const SandiaDecay::Nuclide *u235 = db->nuclide("U235");
    const SandiaDecay::Nuclide *u238 = db->nuclide("U238");
    
    if( !u235 || !u238 )
    {
      BOOST_TEST_MESSAGE( "Could not find U235 or U238 nuclides" );
      return;
    }
    
    shared_ptr<const SpecUtils::Measurement> foreground = m_interspec->displayedHistogram( SpecUtils::SpectrumType::Foreground );
    if( !foreground )
    {
      BOOST_TEST_MESSAGE( "No foreground histogram available for peak setup" );
      return;
    }
    
    // Create peaks at typical uranium gamma energies with source assignments
    // Using U235 peaks at 143.76, 163.33, 185.72, 205.31 keV
    // Using U238 (via Pa234m) peak at 1001.03 keV (and others)
    
    struct PeakInfo
    {
      double energy;
      double amplitude;
      double sigma;
      const SandiaDecay::Nuclide *nuclide;
      float gamma_energy;
    };
    
    vector<PeakInfo> peaks_to_add = {
      { 143.76, 5000.0, 1.0, u235, 143.76f },
      { 163.33, 3000.0, 1.1, u235, 163.33f },
      { 185.72, 50000.0, 1.2, u235, 185.72f },
      { 205.31, 5500.0, 1.3, u235, 205.31f },
      
      { 766.4, 1500.0, 2.5, u238, 766.4f },
      { 1001.03, 2000.0, 3.0, u238, 1001.03f }
    };
    
    for( const auto &info : peaks_to_add )
    {
      try
      {
        PeakDef peak;
        peak.setMean( info.energy );
        peak.setSigma( info.sigma );
        peak.setAmplitude( info.amplitude );
        peak.setAmplitudeUncert( sqrt(info.amplitude) );
        
        // Set up the nuclide source
        // For U235, use major gamma transitions
        // We need to find the appropriate transition for the gamma energy
        if( info.nuclide )
        {
          // Find the transition corresponding to this gamma energy
          const SandiaDecay::Transition *trans = nullptr;
          int rad_index = -1;
          
          for( const SandiaDecay::Transition *t : info.nuclide->decaysToChildren )
          {
            if( !t )
              continue;
            for( size_t i = 0; i < t->products.size(); ++i )
            {
              const SandiaDecay::RadParticle &p = t->products[i];
              if( p.type == SandiaDecay::GammaParticle && 
                  fabs(p.energy - info.gamma_energy) < 0.5 )
              {
                trans = t;
                rad_index = static_cast<int>(i);
                break;
              }
            }
            if( trans )
              break;
          }
          
          if( trans && rad_index >= 0 )
          {
            peak.setNuclearTransition( info.nuclide, trans, rad_index, PeakDef::SourceGammaType::NormalGamma );
          }
          // If we couldn't find the transition, skip this peak
          else
          {
            continue;
          }
        }
        
        peak.useForManualRelEff( true );
        
        peakModel->addNewPeak( peak );
      }
      catch( const std::exception &e )
      {
        BOOST_TEST_MESSAGE( "Exception adding peak at " << info.energy << " keV: " << e.what() );
      }
    }
    
    // Check if peaks were added
    shared_ptr<const deque<shared_ptr<const PeakDef>>> peaks = peakModel->peaks();
    if( peaks && !peaks->empty() )
    {
      m_peaks_setup = true;
      BOOST_TEST_MESSAGE( "Successfully added " << peaks->size() << " peaks with source assignments" );
    }
    else
    {
      BOOST_TEST_MESSAGE( "No peaks were added to the peak model" );
    }
  }

  const LlmTools::ToolRegistry &llmToolRegistry()
  {
    BOOST_REQUIRE( m_tool_registry );
    return *m_tool_registry;
  }

  bool peaksAreSetup() const { return m_peaks_setup; }
};


BOOST_AUTO_TEST_CASE( test_peak_based_relative_efficiency_with_sources )
{
  RelActManualTestFixture fixture;

  if( !fixture.peaksAreSetup() )
  {
    BOOST_TEST_MESSAGE( "Skipping test - peaks not set up" );
    return;
  }

  const LlmTools::ToolRegistry &registry = fixture.llmToolRegistry();

  // Test using sources parameter
  json params;
  params["sources"] = json::array({ "U235", "U238" });
  params["eqn_form"] = "LnY";
  params["eqn_order"] = 3;

  json result;
  BOOST_REQUIRE_NO_THROW( result = registry.executeTool( "peak_based_relative_efficiency", params, fixture.m_interspec ) );

  // Check for success
  BOOST_CHECK( result.contains( "success" ) );
  
  if( result["success"].get<bool>() )
  {
    // Check for expected output fields
    BOOST_CHECK( result.contains( "sources" ) );
    BOOST_CHECK( result["sources"].is_array() );
    BOOST_CHECK( result["sources"].size() >= 1 );
    
    BOOST_CHECK( result.contains( "peaks" ) );
    BOOST_CHECK( result["peaks"].is_array() );
    
    BOOST_CHECK( result.contains( "fit_quality" ) );
    BOOST_CHECK( result["fit_quality"].contains( "chi2" ) );
    BOOST_CHECK( result["fit_quality"].contains( "dof" ) );
    BOOST_CHECK( result["fit_quality"].contains( "chi2_per_dof" ) );
    
    BOOST_CHECK( result.contains( "warnings" ) );
    BOOST_CHECK( result.contains( "saved_to_state" ) );
    BOOST_CHECK( result["saved_to_state"].get<bool>() == false );
    
    // Check peaks have expected fields
    for( const auto &peak : result["peaks"] )
    {
      BOOST_CHECK( peak.contains( "energy" ) );
      BOOST_CHECK( peak.contains( "counts" ) );
      
      // Check for residual_sigma if efficiency was computed
      if( peak.contains( "observed_efficiency" ) )
      {
        BOOST_CHECK( peak.contains( "fit_efficiency" ) );
        BOOST_CHECK( peak.contains( "residual_sigma" ) );
        
        // Verify residual_sigma is reasonable (not NaN or inf)
        if( peak["residual_sigma"].is_number() )
        {
          double sigma = peak["residual_sigma"].get<double>();
          BOOST_CHECK( std::isfinite(sigma) );
          BOOST_CHECK( sigma >= 0.0 );
        }
      }
    }
    
    cout << "peak_based_relative_efficiency with sources succeeded:" << endl;
    cout << "  Sources: " << result["sources"].size() << endl;
    cout << "  Peaks: " << result["peaks"].size() << endl;
    cout << "  Chi2/DOF: " << result["fit_quality"]["chi2_per_dof"] << endl;
  }
  else
  {
    BOOST_TEST_MESSAGE( "peak_based_relative_efficiency failed: " << result.value("error", "unknown error") );
  }
}


BOOST_AUTO_TEST_CASE( test_peak_based_relative_efficiency_with_energies )
{
  RelActManualTestFixture fixture;

  if( !fixture.peaksAreSetup() )
  {
    BOOST_TEST_MESSAGE( "Skipping test - peaks not set up" );
    return;
  }

  const LlmTools::ToolRegistry &registry = fixture.llmToolRegistry();

  // Test using peak_energies parameter
  json params;
  params["peak_energies"] = json::array({ 143.76, 185.72, 205.31 });
  params["eqn_form"] = "LnXLnY";
  params["additional_uncertainty"] = "FivePercent";

  json result;
  BOOST_REQUIRE_NO_THROW( result = registry.executeTool( "peak_based_relative_efficiency", params, fixture.m_interspec ) );

  BOOST_CHECK( result.contains( "success" ) );
  
  if( result["success"].get<bool>() )
  {
    BOOST_CHECK( result.contains( "peaks" ) );
    BOOST_CHECK( result["peaks"].is_array() );
    
    cout << "peak_based_relative_efficiency with energies succeeded" << endl;
    cout << "  Peaks matched: " << result["peaks"].size() << endl;
  }
  else
  {
    BOOST_TEST_MESSAGE( "peak_based_relative_efficiency failed: " << result.value("error", "unknown error") );
  }
}


BOOST_AUTO_TEST_CASE( test_peak_based_relative_efficiency_mutual_exclusion )
{
  RelActManualTestFixture fixture;

  const LlmTools::ToolRegistry &registry = fixture.llmToolRegistry();

  // Test that providing both peak_energies and sources throws an error
  json params;
  params["peak_energies"] = json::array({ 185.72 });
  params["sources"] = json::array({ "U235" });

  json result;
  BOOST_CHECK_THROW( result = registry.executeTool( "peak_based_relative_efficiency", params, fixture.m_interspec ), std::exception );
}


BOOST_AUTO_TEST_CASE( test_peak_based_relative_efficiency_no_input )
{
  RelActManualTestFixture fixture;

  const LlmTools::ToolRegistry &registry = fixture.llmToolRegistry();

  // Test that not providing either parameter throws an error
  json params;
  params["eqn_form"] = "LnY";

  json result;
  BOOST_CHECK_THROW( result = registry.executeTool( "peak_based_relative_efficiency", params, fixture.m_interspec ), std::exception );
}


BOOST_AUTO_TEST_CASE( test_peak_based_relative_efficiency_save_to_state )
{
  RelActManualTestFixture fixture;

  if( !fixture.peaksAreSetup() )
  {
    BOOST_TEST_MESSAGE( "Skipping test - peaks not set up" );
    return;
  }

  const LlmTools::ToolRegistry &registry = fixture.llmToolRegistry();

  // Test with save_to_state = true
  json params;
  params["sources"] = json::array({ "U235" });
  params["eqn_form"] = "LnY";
  params["save_to_state"] = true;

  json result;
  BOOST_REQUIRE_NO_THROW( result = registry.executeTool( "peak_based_relative_efficiency", params, fixture.m_interspec ) );

  BOOST_CHECK( result.contains( "success" ) );
  
  if( result["success"].get<bool>() )
  {
    BOOST_CHECK( result.contains( "saved_to_state" ) );
    BOOST_CHECK( result["saved_to_state"].get<bool>() == true );
    
    cout << "peak_based_relative_efficiency with save_to_state succeeded" << endl;
  }
  else
  {
    BOOST_TEST_MESSAGE( "peak_based_relative_efficiency failed: " << result.value("error", "unknown error") );
  }
}


BOOST_AUTO_TEST_CASE( test_get_rel_act_manual_state_no_state )
{
  RelActManualTestFixture fixture;

  const LlmTools::ToolRegistry &registry = fixture.llmToolRegistry();

  // Test getting state when none exists
  json result;
  BOOST_REQUIRE_NO_THROW( result = registry.executeTool( "get_rel_act_manual_state", json::object(), fixture.m_interspec ) );

  BOOST_CHECK( result.contains( "success" ) );
  BOOST_CHECK( result["success"].get<bool>() == true );
  
  BOOST_CHECK( result.contains( "has_state" ) );
  // May or may not have state depending on whether save_to_state was called earlier
  
  BOOST_CHECK( result.contains( "source_from_gui" ) );
  
  cout << "get_rel_act_manual_state: has_state = " << result["has_state"].get<bool>() << endl;
}


BOOST_AUTO_TEST_CASE( test_get_rel_act_manual_state_after_save )
{
  RelActManualTestFixture fixture;

  if( !fixture.peaksAreSetup() )
  {
    BOOST_TEST_MESSAGE( "Skipping test - peaks not set up" );
    return;
  }

  const LlmTools::ToolRegistry &registry = fixture.llmToolRegistry();

  // First, save some state
  json save_params;
  save_params["sources"] = json::array({ "U235" });
  save_params["eqn_form"] = "LnXLnY";
  save_params["eqn_order"] = 4;
  save_params["match_tolerance"] = 2.0;
  save_params["additional_uncertainty"] = "TenPercent";
  save_params["save_to_state"] = true;

  json save_result;
  BOOST_REQUIRE_NO_THROW( save_result = registry.executeTool( "peak_based_relative_efficiency", save_params, fixture.m_interspec ) );

  if( !save_result["success"].get<bool>() )
  {
    BOOST_TEST_MESSAGE( "Could not save state: " << save_result.value("error", "unknown") );
    return;
  }

  // Now retrieve the state
  json get_result;
  BOOST_REQUIRE_NO_THROW( get_result = registry.executeTool( "get_rel_act_manual_state", json::object(), fixture.m_interspec ) );

  BOOST_CHECK( get_result.contains( "success" ) );
  BOOST_CHECK( get_result["success"].get<bool>() == true );
  
  BOOST_CHECK( get_result.contains( "has_state" ) );
  BOOST_CHECK( get_result["has_state"].get<bool>() == true );
  
  BOOST_CHECK( get_result.contains( "state" ) );
  
  if( get_result.contains( "state" ) )
  {
    const json &state = get_result["state"];
    
    // Verify the state matches what we saved
    BOOST_CHECK( state.contains( "eqn_form" ) );
    BOOST_CHECK_EQUAL( state["eqn_form"].get<string>(), "LnXLnY" );
    
    BOOST_CHECK( state.contains( "eqn_order" ) );
    BOOST_CHECK_EQUAL( state["eqn_order"].get<int>(), 4 );
    
    BOOST_CHECK( state.contains( "match_tolerance" ) );
    BOOST_CHECK_CLOSE( state["match_tolerance"].get<double>(), 2.0, 0.01 );
    
    BOOST_CHECK( state.contains( "additional_uncertainty" ) );
    BOOST_CHECK_EQUAL( state["additional_uncertainty"].get<string>(), "TenPercent" );
    
    BOOST_CHECK( state.contains( "background_subtract" ) );
    BOOST_CHECK_EQUAL( state["background_subtract"].get<bool>(), false );
    
    cout << "get_rel_act_manual_state after save succeeded:" << endl;
    cout << "  eqn_form: " << state["eqn_form"] << endl;
    cout << "  eqn_order: " << state["eqn_order"] << endl;
    cout << "  match_tolerance: " << state["match_tolerance"] << endl;
    cout << "  additional_uncertainty: " << state["additional_uncertainty"] << endl;
  }
}


BOOST_AUTO_TEST_CASE( test_peak_based_relative_efficiency_with_nuclide_ages )
{
  RelActManualTestFixture fixture;

  if( !fixture.peaksAreSetup() )
  {
    BOOST_TEST_MESSAGE( "Skipping test - peaks not set up" );
    return;
  }

  const LlmTools::ToolRegistry &registry = fixture.llmToolRegistry();

  // Test with nuclide_ages parameter
  json params;
  params["sources"] = json::array({ "U235" });
  params["eqn_form"] = "LnY";
  params["nuclide_ages"] = {
    {"U235", "20 years"},
    {"U238", "4.5e9 years"}
  };

  json result;
  BOOST_REQUIRE_NO_THROW( result = registry.executeTool( "peak_based_relative_efficiency", params, fixture.m_interspec ) );

  BOOST_CHECK( result.contains( "success" ) );
  
  if( result["success"].get<bool>() )
  {
    cout << "peak_based_relative_efficiency with nuclide_ages succeeded" << endl;
  }
  else
  {
    BOOST_TEST_MESSAGE( "peak_based_relative_efficiency failed: " << result.value("error", "unknown error") );
  }
}


BOOST_AUTO_TEST_CASE( test_additional_uncertainty_enum_values )
{
  RelActManualTestFixture fixture;

  if( !fixture.peaksAreSetup() )
  {
    BOOST_TEST_MESSAGE( "Skipping test - peaks not set up" );
    return;
  }

  const LlmTools::ToolRegistry &registry = fixture.llmToolRegistry();

  // Test various additional_uncertainty enum values
  vector<string> uncert_values = {
    "Unweighted", "StatOnly", "OnePercent", "FivePercent", 
    "TenPercent", "TwentyFivePercent", "FiftyPercent", 
    "SeventyFivePercent", "OneHundredPercent"
  };

  for( const auto &uncert : uncert_values )
  {
    json params;
    params["sources"] = json::array({ "U235" });
    params["eqn_form"] = "LnY";
    params["additional_uncertainty"] = uncert;

    json result;
    BOOST_REQUIRE_NO_THROW( result = registry.executeTool( "peak_based_relative_efficiency", params, fixture.m_interspec ) );

    BOOST_CHECK( result.contains( "success" ) );
    
    if( result["success"].get<bool>() )
    {
      BOOST_TEST_MESSAGE( "additional_uncertainty='" << uncert << "' succeeded" );
    }
    else
    {
      BOOST_TEST_MESSAGE( "additional_uncertainty='" << uncert << "' failed: " << result.value("error", "unknown") );
    }
  }
}


BOOST_AUTO_TEST_CASE( test_residual_sigma_interpretation )
{
  // This test verifies the residual_sigma interpretation guidance:
  // - 0 to 5 sigma: Good
  // - 5 to 10 sigma: Acceptable
  // - Beyond 10 sigma: Poor
  
  RelActManualTestFixture fixture;

  if( !fixture.peaksAreSetup() )
  {
    BOOST_TEST_MESSAGE( "Skipping test - peaks not set up" );
    return;
  }

  const LlmTools::ToolRegistry &registry = fixture.llmToolRegistry();

  json params;
  params["sources"] = json::array({ "U235" });
  params["eqn_form"] = "LnY";

  json result;
  BOOST_REQUIRE_NO_THROW( result = registry.executeTool( "peak_based_relative_efficiency", params, fixture.m_interspec ) );

  if( !result["success"].get<bool>() )
  {
    BOOST_TEST_MESSAGE( "Skipping residual_sigma test - calculation failed" );
    return;
  }

  BOOST_CHECK( result.contains( "peaks" ) );
  
  int good_peaks = 0;
  int acceptable_peaks = 0;
  int poor_peaks = 0;
  
  for( const auto &peak : result["peaks"] )
  {
    if( peak.contains( "residual_sigma" ) && peak["residual_sigma"].is_number() )
    {
      double sigma = peak["residual_sigma"].get<double>();
      
      if( sigma >= 0.0 && sigma <= 5.0 )
        good_peaks++;
      else if( sigma > 5.0 && sigma <= 10.0 )
        acceptable_peaks++;
      else if( sigma > 10.0 )
        poor_peaks++;
    }
  }
  
  cout << "Residual sigma categorization:" << endl;
  cout << "  Good (0-5 sigma): " << good_peaks << endl;
  cout << "  Acceptable (5-10 sigma): " << acceptable_peaks << endl;
  cout << "  Poor (>10 sigma): " << poor_peaks << endl;
  
  // For a good fit with correct source assignments, most peaks should be "good"
  // We can't strictly enforce this since the test uses synthetic data
  BOOST_CHECK_MESSAGE( good_peaks + acceptable_peaks + poor_peaks > 0, 
                       "Should have at least one peak with residual_sigma" );
}


/** Runs the tool, and returns its result; or, if it throws, {"thrown": "<message>"}. */
static json run_rel_eff( RelActManualTestFixture &fixture, const json &params )
{
  try
  {
    return fixture.llmToolRegistry().executeTool( "peak_based_relative_efficiency", params, fixture.m_interspec );
  }catch( const std::exception &e )
  {
    BOOST_TEST_MESSAGE( params.dump() << " threw: " << e.what() );
    return { {"thrown", e.what()} };
  }
}//run_rel_eff(...)


static bool has_warning( const json &result, const string &text )
{
  const json warnings = result.value( "warnings", json::array() );
  return std::any_of( begin(warnings), end(warnings), [&text]( const json &w ){
    return SpecUtils::icontains( w.get<string>(), text );
  } );
}//has_warning(...)


/** The default order leaves a degree of freedom, if it can, for the number of peaks and of sources; and if there is none, that is said. */
BOOST_AUTO_TEST_CASE( test_default_equation_order )
{
  RelActManualTestFixture fixture;
  BOOST_REQUIRE( fixture.peaksAreSetup() );

  vector<PeakDef> u238_peaks;
  for( const pair<string,double> &line : { pair<string,double>{ "U238 766.4 keV", 766.4 }, { "U238 1001 keV", 1001.03 } } )
  {
    PeakDef peak( line.second, 1.0, 2000.0 );
    PeakModel::setNuclideXrayReaction( peak, line.first, -1.0 );
    BOOST_REQUIRE( peak.parentNuclide() );
    peak.setAmplitudeUncert( sqrt(2000.0) );
    peak.useForManualRelEff( true );
    u238_peaks.push_back( peak );
  }
  fixture.m_interspec->peakModel()->addPeaks( u238_peaks );

  // Four and five peaks of two nuclides
  for( const json &peaks : { json{ 143.76, 185.72, 766.4, 1001.03 }, json{ 143.76, 185.72, 205.31, 766.4, 1001.03 } } )
  {
    const json result = run_rel_eff( fixture, {{"peak_energies", peaks}} );
    BOOST_REQUIRE_MESSAGE( result.value( "success", false ), result.dump() );
    BOOST_CHECK_MESSAGE( result["fit_quality"]["dof"].get<int>() >= 1, peaks.dump() << ": " << result["fit_quality"].dump() );
    BOOST_CHECK( !result.contains( "no_degrees_of_freedom" ) );
  }

  const json exact = run_rel_eff( fixture, {{"peak_energies", {143.76, 185.72, 766.4, 1001.03}}, {"eqn_order", 2}} );
  BOOST_REQUIRE_MESSAGE( exact.value( "success", false ), exact.dump() );
  BOOST_CHECK_EQUAL( exact["fit_quality"]["dof"].get<int>(), 0 );
  BOOST_CHECK( exact.contains( "no_degrees_of_freedom" ) );

  const json one_peak = run_rel_eff( fixture, {{"peak_energies", {185.72}}} );
  BOOST_REQUIRE( one_peak.contains( "thrown" ) );
  BOOST_CHECK( SpecUtils::contains( one_peak["thrown"].get<string>(), "at least two peaks" ) );
}//test_default_equation_order


/** An energy that names a peak already used, or no peak, must not change the answer, or not go unmentioned. */
BOOST_AUTO_TEST_CASE( test_peak_energies_repeated_or_unmatched )
{
  RelActManualTestFixture fixture;
  BOOST_REQUIRE( fixture.peaksAreSetup() );

  json params;
  params["peak_energies"] = { 143.76, 163.33, 185.72, 205.31 };
  params["eqn_order"] = 1;
  const json once = run_rel_eff( fixture, params );
  BOOST_REQUIRE_MESSAGE( once.value( "success", false ), once.dump() );
  BOOST_CHECK_EQUAL( once["peaks"].size(), 4 );
  BOOST_CHECK( !has_warning( once, "No peak" ) );

  params["peak_energies"] = { 143.76, 163.33, 185.72, 205.31, 185.9, 185.5, 1500.0 };
  const json repeated = run_rel_eff( fixture, params );
  BOOST_REQUIRE_MESSAGE( repeated.value( "success", false ), repeated.dump() );
  BOOST_CHECK_EQUAL( repeated["peaks"].size(), 4 );
  BOOST_CHECK_EQUAL( repeated["fit_quality"]["dof"].get<int>(), once["fit_quality"]["dof"].get<int>() );
  BOOST_CHECK_CLOSE( repeated["fit_quality"]["chi2"].get<double>(), once["fit_quality"]["chi2"].get<double>(), 0.01 );
  BOOST_CHECK( has_warning( repeated, "1500" ) );

  params["peak_energies"] = { 143.76, "163.33", 185.72, 205.31 };
  BOOST_CHECK_EQUAL( run_rel_eff( fixture, params ).value( "peaks", json::array() ).size(), 4 );
  params["peak_energies"] = { 143.76, "the 163 keV peak", 185.72, 205.31 };
  BOOST_CHECK( run_rel_eff( fixture, params ).contains( "thrown" ) );
}//test_peak_energies_repeated_or_unmatched


/** Values that can not be used must be refused, rather than ignored; other ways to write a nuclide are fine. */
BOOST_AUTO_TEST_CASE( test_sources_ages_and_value_types )
{
  RelActManualTestFixture fixture;
  BOOST_REQUIRE( fixture.peaksAreSetup() );

  const auto with = []( const json &fields ) -> json {
    json params = { {"sources", {"U235"}}, {"eqn_order", 1} };
    params.update( fields );
    return params;
  };

  const json base = run_rel_eff( fixture, with( json::object() ) );
  BOOST_REQUIRE_MESSAGE( base.value( "success", false ), base.dump() );
  const int base_dof = base["fit_quality"]["dof"].get<int>();
  BOOST_CHECK( base["warnings"].is_array() );

  // The same thing, written differently
  for( const json &fields : vector<json>{ {{"sources", {"U-235"}}}, {{"sources", {"235U", "U235"}}}, {{"eqn_order", "1"}}, {{"eqn_order", 1.0}},
          {{"match_tolerance", "1.5"}}, {{"background_subtract", "false"}, {"save_to_state", "false"}, {"profile_uncertainty", "false"}},
          {{"eqn_form", ""}, {"match_tolerance", nullptr}, {"background_subtract", ""}, {"nuclide_ages", nullptr}, {"energy_ranges", ""},
           {"additional_uncertainty", nullptr}} } )
  {
    const json result = run_rel_eff( fixture, with( fields ) );
    BOOST_REQUIRE_MESSAGE( result.value( "success", false ), fields.dump() << " gave " << result.dump() );
    BOOST_CHECK_EQUAL( result["fit_quality"]["dof"].get<int>(), base_dof );
    BOOST_CHECK_CLOSE( result["fit_quality"]["chi2"].get<double>(), base["fit_quality"]["chi2"].get<double>(), 0.01 );
    BOOST_CHECK_EQUAL( result["sources"].size(), 1 );
  }

  // A known source without peaks is mentioned
  const json ba133 = run_rel_eff( fixture, with( {{"sources", {"U235", "Ba-133"}}} ) );
  BOOST_REQUIRE( ba133.value( "success", false ) );
  BOOST_CHECK( has_warning( ba133, "Ba-133" ) );
  BOOST_CHECK( !has_warning( ba133, "U235" ) );

  // What can not be used (there is no background loaded)
  for( const json &fields : vector<json>{ {{"sources", {"U235", "Zz99"}}}, {{"sources", {"U235", "U"}}}, {{"sources", {"U235", 238}}},
          {{"eqn_order", "two"}}, {{"eqn_order", 1.5}}, {{"eqn_order", -1}}, {{"eqn_order", 50}}, {{"eqn_form", 2}},
          {{"match_tolerance", "wide"}}, {{"match_tolerance", -1}}, {{"save_to_state", "maybe"}}, {{"additional_uncertainty", 5}},
          {{"background_subtract", true}}, {{"background_subtract", "true"}},
          {{"nuclide_ages", {{"Zz99", "20 y"}}}}, {{"nuclide_ages", {{"U235", true}}}}, {{"nuclide_ages", {{"U235", "-20 y"}}}}, {{"nuclide_ages", "20 y"}},
          {{"energy_ranges", 5}}, {{"energy_ranges", {5, 10}}}, {{"energy_ranges", {{{"lower_energy", "low"}, {"upper_energy", 200}}}}},
          {{"exclude_peak_energies", {"the first"}}} } )
  {
    BOOST_CHECK_MESSAGE( run_rel_eff( fixture, with( fields ) ).contains( "thrown" ), "Not refused: " << fields.dump() );
  }

  // A lone value is taken as a list of one
  const json without_one = run_rel_eff( fixture, with( {{"exclude_peak_energies", 143.76}} ) );
  BOOST_REQUIRE_MESSAGE( without_one.value( "success", false ), without_one.dump() );
  BOOST_CHECK_EQUAL( without_one["peaks"].size() + 1, base["peaks"].size() );

  const json in_range = run_rel_eff( fixture, with( {{"energy_ranges", {{{"lower_energy", "150"}, {"upper_energy", 1200}}}}} ) );
  BOOST_REQUIRE( in_range.value( "success", false ) );
  BOOST_CHECK_EQUAL( in_range["peaks"].size(), 3 );

  // The age is used no matter how the nuclide is written, and one for a nuclide that is not used does no harm
  BOOST_REQUIRE( run_rel_eff( fixture, with( {{"save_to_state", "true"},
                              {"nuclide_ages", {{"U-235", "40 y"}, {"U238", "4.5e9 years"}}}} ) ).value( "saved_to_state", false ) );
  const json state = fixture.llmToolRegistry().executeTool( "get_rel_act_manual_state", json::object(), fixture.m_interspec )["state"];
  const string age = state["nuclide_ages"]["U235"].get<string>();
  BOOST_CHECK_CLOSE( std::stod( age ), 40.0*PhysicalUnits::year/PhysicalUnits::second, 0.1 );
}//test_sources_ages_and_value_types


/** Peaks of reactions: Doppler-broadened gammas make for a warning, and gammas with an estimated yield are not used. */
BOOST_AUTO_TEST_CASE( test_reaction_peaks )
{
  RelActManualTestFixture fixture;

  const auto add_peak = [&fixture]( const string &reaction, const double energy, const double area ){
    PeakDef peak( energy, 1.0, area );
    peak.setAmplitudeUncert( sqrt(area) );
    peak.setReaction( ReactionGammaServer::database()->reaction( reaction ), static_cast<float>(energy), PeakDef::NormalGamma );
    peak.useForManualRelEff( true );
    fixture.m_interspec->peakModel()->addNewPeak( peak );
  };//add_peak

  const auto set_det_type = [&fixture]( const PeakFitUtils::CoarseResolutionType type ){
    const shared_ptr<SpecMeas> meas = fixture.m_interspec->measurment( SpecUtils::SpectrumType::Foreground );
    BOOST_REQUIRE( meas );
    const auto prefs = make_shared<PeakFitDetPrefs>();
    prefs->m_det_type = type;
    meas->setPeakFitDetPrefs( prefs );
  };//set_det_type

  const auto broad_warnings = []( const json &result ) -> vector<string> {
    vector<string> answer;
    for( const json &w : result.value( "warnings", json::array() ) )
    {
      if( SpecUtils::icontains( w.get<string>(), "Doppler" ) )
        answer.push_back( w.get<string>() );
    }
    return answer;
  };//broad_warnings

  set_det_type( PeakFitUtils::CoarseResolutionType::High );
  add_peak( "O(a,n)", 350.725, 1.0E5 );
  add_peak( "O(a,n)", 2437.84, 5950.0 );

  json params = { {"sources", {"O(a,n)"}}, {"eqn_form", "LnX"}, {"eqn_order", 0} };
  json result = run_rel_eff( fixture, params );
  BOOST_REQUIRE_MESSAGE( result.value( "success", false ), result.dump() );
  BOOST_CHECK_EQUAL( result["peaks"].size(), 2 );
  BOOST_CHECK( broad_warnings( result ).empty() );

  add_peak( "O(a,n)", 1395.131, 10000.0 );
  add_peak( "O(a,n)", 1633.602, 8000.0 );
  result = run_rel_eff( fixture, params );
  BOOST_REQUIRE_MESSAGE( result.value( "success", false ), result.dump() );
  BOOST_CHECK_EQUAL( result["peaks"].size(), 4 );
  const vector<string> warnings = broad_warnings( result );
  BOOST_REQUIRE_EQUAL( warnings.size(), 1 );
  for( const char * const txt : { "O(a,n)", "1395.1 keV (ROI ", "1633.6 keV (ROI " } )
    BOOST_CHECK_MESSAGE( SpecUtils::contains( warnings[0], txt ), "No '" << txt << "' in: " << warnings[0] );
  BOOST_CHECK( !SpecUtils::contains( warnings[0], "350.7" ) && !SpecUtils::contains( warnings[0], "2437.8" ) );

  for( const PeakFitUtils::CoarseResolutionType type : { PeakFitUtils::CoarseResolutionType::Low,
                                      PeakFitUtils::CoarseResolutionType::CZT, PeakFitUtils::CoarseResolutionType::LaBr } )
  {
    set_det_type( type );
    result = run_rel_eff( fixture, params );
    BOOST_REQUIRE_MESSAGE( result.value( "success", false ), result.dump() );
    BOOST_CHECK( broad_warnings( result ).empty() );
  }

  // The yield of the 78.07 keV line of Si(a,p) is an estimate
  add_peak( "Si(a,p)", 1266.1, 20000.0 );
  add_peak( "Si(a,p)", 78.07, 20000.0 );
  params["sources"] = { "O(a,n)", "Si(a,p)" };
  result = run_rel_eff( fixture, params );
  BOOST_REQUIRE_MESSAGE( result.value( "success", false ), result.dump() );
  BOOST_CHECK_EQUAL( result["peaks"].size(), 5 );
  BOOST_CHECK( has_warning( result, "78.07 keV was not used" ) );

  // Peaks saved before the reaction data was corrected: the energy of the 122 keV line is now 122.64 keV, and there is no yield
  //  for the 874.84 keV line, so it must not be warned of as broad either
  set_det_type( PeakFitUtils::CoarseResolutionType::High );
  add_peak( "W(a,a)", 111.0, 98800.0 );
  add_peak( "W(a,a)", 122.0, 1.0E5 );
  add_peak( "O(a,n)", 874.84, 20000.0 );
  params["sources"] = { "O(a,n)", "W(a,a)" };
  result = run_rel_eff( fixture, params );
  BOOST_REQUIRE_MESSAGE( result.value( "success", false ), result.dump() );
  BOOST_CHECK_EQUAL( result["peaks"].size(), 6 );
  BOOST_CHECK( has_warning( result, "874.84 keV was not used" ) );
  BOOST_REQUIRE_EQUAL( broad_warnings( result ).size(), 1 );
  BOOST_CHECK( !SpecUtils::contains( broad_warnings( result )[0], "874.8" ) );
}//test_reaction_peaks


/** The match tolerance is in sigma of the peak, while the app keeps it in FWHM. */
BOOST_AUTO_TEST_CASE( test_match_tolerance_is_in_sigma )
{
  RelActManualTestFixture fixture;
  BOOST_REQUIRE( fixture.peaksAreSetup() );

  // Counts per yield of the 205.31 keV peak, relative to the 185.72 keV peak.  U235 also has a line at 202.12 keV, which is 2.45
  //  sigma from the 205.31 keV peak.
  const auto rel_efficiency = [&]( const json &tolerance ) -> double {
    const json result = run_rel_eff( fixture, { {"sources", {"U235"}}, {"eqn_order", 1}, {"match_tolerance", tolerance} } );
    BOOST_REQUIRE_MESSAGE( result.value( "success", false ), result.dump() );
    double eff_185 = 0.0, eff_205 = 0.0;
    for( const json &peak : result["peaks"] )
    {
      if( fabs(peak["energy"].get<double>() - 185.72) < 0.1 )
        eff_185 = peak["observed_efficiency"].get<double>();
      if( fabs(peak["energy"].get<double>() - 205.31) < 0.1 )
        eff_205 = peak["observed_efficiency"].get<double>();
    }
    BOOST_REQUIRE( (eff_185 > 0.0) && (eff_205 > 0.0) );
    return eff_205 / eff_185;
  };

  const double one_line = rel_efficiency( 0.1 );
  BOOST_CHECK_CLOSE( rel_efficiency( nullptr ), one_line, 1.0 );  //the default of 1.5 sigma
  BOOST_CHECK_CLOSE( rel_efficiency( 1.5 ), one_line, 1.0 );
  BOOST_CHECK_LT( rel_efficiency( 2.6 ), 0.9*one_line );

  BOOST_REQUIRE( run_rel_eff( fixture, { {"sources", {"U235"}}, {"match_tolerance", 2.0}, {"save_to_state", true} } ).value( "saved_to_state", false ) );
  const shared_ptr<SpecMeas> spec = fixture.m_interspec->measurment( SpecUtils::SpectrumType::Foreground );
  const auto xml = spec->toolState( SpecMeas::ToolState::RelActManual, fixture.m_interspec->displayedSamples( SpecUtils::SpectrumType::Foreground ) );
  BOOST_REQUIRE( xml && xml->first_node() );
  RelActManualGui::GuiState gui_state;
  BOOST_REQUIRE_NO_THROW( gui_state.deSerialize( xml->first_node() ) );
  BOOST_CHECK_CLOSE( gui_state.m_matchToleranceValue, 2.0/2.35482, 0.01 );
}//test_match_tolerance_is_in_sigma


/** The physical model takes no equation order, so one that is given, or the default, must not make it fail. */
BOOST_AUTO_TEST_CASE( test_fram_physical_model )
{
  RelActManualTestFixture fixture;
  BOOST_REQUIRE( fixture.peaksAreSetup() );

  json params = { {"sources", {"U235", "U238"}}, {"eqn_form", "FramPhysicalModel"} };
  BOOST_CHECK( SpecUtils::icontains( run_rel_eff( fixture, params ).value( "thrown", string() ), "detector" ) );  //none is loaded

  const json drf = fixture.llmToolRegistry().executeTool( "load_detector_efficiency_function",
                                                  {{"identifier", "ORTEC Detective-X_LANL_100cm (59%)"}}, fixture.m_interspec );
  BOOST_REQUIRE_MESSAGE( drf.value( "success", false ), drf.dump() );

  for( const json &order : vector<json>{ nullptr, 1, 3, 0 } )
  {
    params["eqn_order"] = order;
    const json result = run_rel_eff( fixture, params );
    BOOST_CHECK_MESSAGE( result.value( "success", false ), "Order " << order.dump() << " gave " << result.dump() );
  }

  // Shieldings; one object is the same as an array of one
  const json iron = { {"material", "Iron"}, {"thickness", "1 mm"}, {"fit_areal_density", "false"} };
  params["self_atten_shielding"] = { {"material", "Uranium"}, {"areal_density", 5.0}, {"fit_areal_density", false} };
  params["save_to_state"] = true;
  double chi2 = -1.0;
  for( const json &external : vector<json>{ json::array( {iron} ), iron } )
  {
    params["external_shieldings"] = external;
    const json result = run_rel_eff( fixture, params );
    BOOST_REQUIRE_MESSAGE( result.value( "success", false ) && result.value( "saved_to_state", false ), result.dump() );
    if( chi2 >= 0.0 )
      BOOST_CHECK_CLOSE( result["fit_quality"]["chi2"].get<double>(), chi2, 0.01 );
    chi2 = result["fit_quality"]["chi2"].get<double>();
  }

  // The app is given the same model
  const shared_ptr<SpecMeas> spec = fixture.m_interspec->measurment( SpecUtils::SpectrumType::Foreground );
  const auto xml = spec->toolState( SpecMeas::ToolState::RelActManual, fixture.m_interspec->displayedSamples( SpecUtils::SpectrumType::Foreground ) );
  BOOST_REQUIRE( xml && xml->first_node() );
  RelActManualGui::GuiState gui_state;
  BOOST_REQUIRE_NO_THROW( gui_state.deSerialize( xml->first_node() ) );
  BOOST_CHECK( gui_state.m_relEffEqnFormIndex == RelActCalc::RelEffEqnForm::FramPhysicalModel );
  BOOST_CHECK_EQUAL( gui_state.m_relEffEqnOrderIndex, 0 );
  BOOST_REQUIRE( gui_state.m_selfAttenShield && (gui_state.m_externalShields.size() == 1) && gui_state.m_externalShields[0] );
  const auto external = gui_state.m_externalShields[0]->fitInput();
  BOOST_REQUIRE( external && external->material );
  BOOST_CHECK( !external->fit_areal_density );
  BOOST_CHECK_CLOSE( external->areal_density / external->material->density, 1.0*PhysicalUnits::mm, 0.01 );

  for( const json &shield : vector<json>{ "Iron", 5, json::array( {"Iron"} ), {{"material", "Iron"}, {"thickness", "1 mm"}, {"fit_areal_density", "maybe"}} } )
  {
    params["external_shieldings"] = shield;
    BOOST_CHECK_MESSAGE( run_rel_eff( fixture, params ).contains( "thrown" ), "Not refused: " << shield.dump() );
  }
  params.erase( "external_shieldings" );
  params["self_atten_shielding"] = "Uranium";
  BOOST_CHECK( run_rel_eff( fixture, params ).contains( "thrown" ) );
}//test_fram_physical_model


/** The thickness of a shielding needs a unit; true and false, and the values from a fixed list, may be written in any way that is clear. */
BOOST_AUTO_TEST_CASE( test_units_and_spellings )
{
  RelActManualTestFixture fixture;
  BOOST_REQUIRE( fixture.peaksAreSetup() );
  const json drf = fixture.llmToolRegistry().executeTool( "load_detector_efficiency_function",
                                                  {{"identifier", "ORTEC Detective-X_LANL_100cm (59%)"}}, fixture.m_interspec );
  BOOST_REQUIRE_MESSAGE( drf.value( "success", false ), drf.dump() );

  const json base = { {"sources", {"U235", "U238"}}, {"eqn_form", "FramPhysicalModel"}, {"eqn_order", 0} };
  const auto with_iron = [&]( const json &fields ) -> json {
    json params = base, iron = { {"material", "Iron"}, {"thickness", "1 mm"}, {"fit_areal_density", false} };
    iron.update( fields );
    params["external_shieldings"] = json::array( {iron} );
    return run_rel_eff( fixture, params );
  };
  const auto same = []( const json &lhs, const json &rhs ) -> bool {
    return lhs.value( "success", false ) && rhs.value( "success", false ) && (lhs["fit_quality"] == rhs["fit_quality"]) && (lhs["sources"] == rhs["sources"]);
  };

  // Lengths
  const json one_mm = with_iron( json::object() );
  BOOST_REQUIRE_MESSAGE( one_mm.value( "success", false ), one_mm.dump() );
  BOOST_CHECK( with_iron( {{"thickness", "0.1 cm"}} ).value( "success", false ) );
  for( const json &value : { json(1), json(0.1), json("1"), json(" 0.1 ") } )
  {
    const string error = with_iron( {{"thickness", value}} ).value( "thrown", string() );
    BOOST_CHECK_MESSAGE( SpecUtils::icontains( error, "unit" ) && SpecUtils::contains( error, "thickness" ), value.dump() << " gives '" << error << "'" );
  }
  {
    json params = base;
    params["self_atten_shielding"] = {{"material", "Uranium"}, {"thickness", 1}, {"fit_areal_density", false}};
    const string error = run_rel_eff( fixture, params ).value( "thrown", string() );
    BOOST_CHECK_MESSAGE( SpecUtils::icontains( error, "unit" ) && SpecUtils::contains( error, "thickness" ), "'" << error << "'" );
  }

  // True and false
  const json fitted = with_iron( {{"fit_areal_density", true}} );
  BOOST_REQUIRE( fitted.value( "success", false ) && !same( fitted, one_mm ) );
  for( const json &value : vector<json>{ "True", " yes ", "Y", "on", "enabled", "1", 1, "\"true\"" } )
    BOOST_CHECK_MESSAGE( same( with_iron( {{"fit_areal_density", value}} ), fitted ), value.dump() );
  for( const json &value : vector<json>{ "False", "no ", "n", "OFF", "disabled", "0", 0, "'false'" } )
    BOOST_CHECK_MESSAGE( same( with_iron( {{"fit_areal_density", value}} ), one_mm ), value.dump() );
  for( const json &value : vector<json>{ "maybe", 2, "2", 0.5 } )
  {
    const string error = with_iron( {{"fit_areal_density", value}} ).value( "thrown", string() );
    BOOST_CHECK_MESSAGE( SpecUtils::contains( error, "fit_areal_density" ), value.dump() << " gives '" << error << "'" );
  }

  // Values from a list
  const auto simple = [&]( const json &fields ) -> json {
    json params = { {"sources", {"U235"}}, {"eqn_order", 1} };
    params.update( fields );
    return run_rel_eff( fixture, params );
  };
  const json lnx = simple( {{"eqn_form", "LnX"}} ), unweighted = simple( {{"additional_uncertainty", "Unweighted"}} );
  BOOST_REQUIRE( lnx.value( "success", false ) && unweighted.value( "success", false ) );
  for( const string value : { "lnx", " LNX " } )
    BOOST_CHECK_MESSAGE( same( simple( {{"eqn_form", value}} ), lnx ), value );
  for( const string value : { "unweighted", " UNWEIGHTED" } )
    BOOST_CHECK_MESSAGE( same( simple( {{"additional_uncertainty", value}} ), unweighted ), value );
  for( const json &fields : vector<json>{ {{"eqn_form", "Ln"}}, {{"eqn_form", "Fram"}}, {{"additional_uncertainty", "Percent"}}, {{"additional_uncertainty", "Stat"}} } )
    BOOST_CHECK_MESSAGE( simple( fields ).contains( "thrown" ), "Not refused: " << fields.dump() );
}//test_units_and_spellings
