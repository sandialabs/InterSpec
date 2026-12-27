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
#include <array>
#include <tuple>
#include <chrono>
#include <string>
#include <thread>
#include <fstream>
#include <variant>
#include <iostream>
#include <algorithm>

#include <Wt/Utils.h>
#include <Wt/WText.h>
#include <Wt/WLineEdit.h>
#include <Wt/WResource.h>
#include <Wt/WPushButton.h>
#include <Wt/WApplication.h>
#include <Wt/Test/WTestEnvironment.h>

#ifdef _WIN32
#include "winsock2.h"
#include "Windows.h"
#endif

#define BOOST_TEST_MODULE AnalystChecks_suite
#include <boost/test/included/unit_test.hpp>

#include "SpecUtils/Filesystem.h"
#include "SpecUtils/StringAlgo.h"

#include "SandiaDecay/SandiaDecay.h"

#include "InterSpec/InterSpec.h"
#include "InterSpec/PeakDef.h"
#include "InterSpec/PeakFit.h"
#include "InterSpec/SpecMeas.h"
#include "InterSpec/PeakModel.h"
#include "InterSpec/InterSpecApp.h"
#include "InterSpec/UserPreferences.h"
#include "InterSpec/AnalystChecks.h"
#include "InterSpec/PhysicalUnits.h"
#include "InterSpec/PeakFitUtils.h"
#include "InterSpec/UndoRedoManager.h"
#include "InterSpec/MoreNuclideInfo.h"
#include "InterSpec/ShieldingSelect.h"
#include "InterSpec/PeakFitDetPrefs.h"
#include "InterSpec/ReferenceLineInfo.h"
#include "InterSpec/DecayDataBaseServer.h"
#include "InterSpec/DetectorPeakResponse.h"
#include "InterSpec/ReferencePhotopeakDisplay.h"

using namespace std;
using namespace boost::unit_test;

std::string g_test_file_dir;

// Set the static data directory
void set_data_dir()
{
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
  }

  SpecUtils::ireplace_all( datadir, "%20", " " );
  SpecUtils::ireplace_all( g_test_file_dir, "%20", " " );

  // Search for the data directory if not specified
  if( datadir.empty() )
  {
    for( const auto &d : { "data", "../data", "../../data", "../../../data", "/Users/wcjohns/rad_ana/InterSpec/data" } )
    {
      if( SpecUtils::is_file( SpecUtils::append_path(d, "sandia.decay.xml") ) )
      {
        datadir = d;
        break;
      }
    }
  }

  // Search for test file directory if not specified
  if( g_test_file_dir.empty() )
  {
    const vector<string> candidate_test_dirs{
      "test_data",
      "../test_data",
      "target/testing/test_data",
      "../target/testing/test_data",
      "../../target/testing/test_data"
      , "../../../target/testing/test_data"
    };
    
    for( const auto &d : candidate_test_dirs )
    {
      if( SpecUtils::is_directory(d) )
      {
        g_test_file_dir = d;
        break;
      }
    }
  }

  if( datadir.empty() )
    throw runtime_error( "Could not find data directory" );

  if( g_test_file_dir.empty() )
    throw runtime_error( "Could not find test file directory" );

  // Initialize the decay database
  DecayDataBaseServer::setDecayXmlFile( SpecUtils::append_path(datadir, "sandia.decay.xml") );
  const SandiaDecay::SandiaDecayDataBase *db = DecayDataBaseServer::database();
  if( !db )
    throw runtime_error( "Failed to load decay database" );

  // Set other data directories
  InterSpec::setStaticDataDirectory( datadir );
}


// Helper class to manage InterSpec instance for tests
class InterSpecTestFixture
{
public:
  std::unique_ptr<Wt::Test::WTestEnvironment> m_env;
  InterSpecApp *m_app;
  std::unique_ptr<Wt::WApplication::UpdateLock> m_update_lock;
  InterSpec *m_interspec;

  InterSpecTestFixture( const bool phone = false )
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
    if( phone )
      m_env->setParameterMap( { {"isphone", {"1"}} } );

    // Create the app
    m_app = new InterSpecApp( *m_env );

    m_update_lock.reset( new Wt::WApplication::UpdateLock(m_app) );

    // Get the InterSpec viewer instance
    m_interspec = m_app->viewer();
    BOOST_REQUIRE( m_interspec );

    // Each session auto-saves its state into the user database (one per test process) and the next
    //  restores it, so without this a fixture can start with a previous session's spectrum
    //  already displayed - which makes `InterSpec::userOpenFile` treat the file we want as a
    //  possible background and only show a dialog no headless test answers.
    UserPreferences::setPreferenceValue<bool>( "AutoSaveSpectraToDb", false, m_interspec );

    // Load the Co56 test spectrum for escape peak tests
    const string test_file = SpecUtils::append_path( g_test_file_dir, "AnalystTests/escape_peak_check_Co56_Shielded_Fulcrum40h.n42" );
    BOOST_REQUIRE( SpecUtils::is_file(test_file) );

    m_interspec->userOpenFileFromFilesystem( test_file, test_file );
    Wt::WApplication::instance()->processEvents();

    shared_ptr<SpecMeas> meas = m_interspec->measurment( SpecUtils::SpectrumType::Foreground );
    BOOST_REQUIRE( meas );
    BOOST_REQUIRE_MESSAGE( meas->filename() == test_file,
                          "Fixture spectrum was not loaded as the foreground: expected '"
                          << test_file << "', got '" << meas->filename() << "'" );
  }

  ~InterSpecTestFixture()
  {
    m_update_lock.reset();
    m_env.reset();
    m_interspec = nullptr;
  }
};


// A DRF the user picks once the spectrum is loaded brings its peak-fit prefs (e.g., a GADRAS
//  detector's peak shape) - unless the user set the spectrum's prefs in the GUI.
BOOST_FIXTURE_TEST_CASE( test_drf_change_adopts_peak_fit_prefs, InterSpecTestFixture )
{
  const shared_ptr<SpecMeas> meas = m_interspec->measurment( SpecUtils::SpectrumType::Foreground );
  BOOST_REQUIRE( meas );

  auto drf = make_shared<DetectorPeakResponse>();
  BOOST_REQUIRE_NO_THROW( drf->fromGadrasDirectory(
                            SpecUtils::append_path( g_test_file_dir, "gadras_detectors/CZT_1.5x2x2_text" ) ) );
  BOOST_REQUIRE( drf->peakFitDetPrefs() );

  m_interspec->detectorChanged().emit( drf );
  BOOST_REQUIRE( meas->peakFitDetPrefs() );
  BOOST_CHECK( meas->peakFitDetPrefs()->m_peak_skew_type == PeakDef::SkewType::GadrasCZT );
  BOOST_CHECK( meas->peakFitDetPrefs()->m_source == PeakFitDetPrefs::LoadingSource::FromDetectorPeakResponse );
  for( size_t i = 0; i < 6; ++i )
    BOOST_CHECK( meas->peakFitDetPrefs()->m_lower_energy_skew[i] == drf->peakFitDetPrefs()->m_lower_energy_skew[i] );

  // A DRF without prefs (or no DRF) doesnt leave the previous DRF's peak shape with the spectrum
  auto plain_drf = make_shared<DetectorPeakResponse>( *drf );
  plain_drf->setPeakFitDetPrefs( nullptr );
  m_interspec->detectorChanged().emit( plain_drf );
  BOOST_REQUIRE( meas->peakFitDetPrefs() );
  BOOST_CHECK( meas->peakFitDetPrefs()->m_source != PeakFitDetPrefs::LoadingSource::FromDetectorPeakResponse );
  BOOST_CHECK( meas->peakFitDetPrefs()->m_peak_skew_type != PeakDef::SkewType::GadrasCZT );

  m_interspec->detectorChanged().emit( drf );
  BOOST_CHECK( meas->peakFitDetPrefs()->m_peak_skew_type == PeakDef::SkewType::GadrasCZT );
  m_interspec->detectorChanged().emit( nullptr );
  BOOST_CHECK( meas->peakFitDetPrefs()->m_peak_skew_type != PeakDef::SkewType::GadrasCZT );

  // Prefs the user set themselves are kept
  auto user_prefs = make_shared<PeakFitDetPrefs>();
  user_prefs->m_peak_skew_type = PeakDef::SkewType::Bortel;
  user_prefs->m_source = PeakFitDetPrefs::LoadingSource::UserInputInGui;
  meas->setPeakFitDetPrefs( user_prefs );
  m_interspec->detectorChanged().emit( drf );
  BOOST_CHECK( meas->peakFitDetPrefs() == user_prefs );
  m_interspec->detectorChanged().emit( plain_drf );
  BOOST_CHECK( meas->peakFitDetPrefs() == user_prefs );
}//test_drf_change_adopts_peak_fit_prefs


// A DRF change that leaves the spectrum's prefs with an Unknown detector type keeps the type already
//  classified from the spectrum's data, or else classifies it from the cached hint peaks.
BOOST_FIXTURE_TEST_CASE( test_drf_change_keeps_classified_det_type, InterSpecTestFixture )
{
  // HPGe spectrum with no detector metadata, so its default prefs leave the type Unknown
  const string path = SpecUtils::append_path( g_test_file_dir,
                                   "rel_act_auto/pu_610_775/48xmDT-CBNMPu93-10cm-Fe16-Cd00-0.spe" );
  const shared_ptr<SpecMeas> meas = make_shared<SpecMeas>();
  BOOST_REQUIRE( meas->load_file( path, SpecUtils::ParserType::Auto, path ) );
  m_interspec->setSpectrum( meas, { *meas->sample_numbers().begin() }, SpecUtils::SpectrumType::Foreground, {} );
  Wt::WApplication::instance()->processEvents();
  const set<int> samples = m_interspec->displayedSamples( SpecUtils::SpectrumType::Foreground );
  const shared_ptr<const SpecUtils::Measurement> data
                                    = m_interspec->displayedHistogram( SpecUtils::SpectrumType::Foreground );
  BOOST_REQUIRE( data );

  auto czt_drf = make_shared<DetectorPeakResponse>();
  BOOST_REQUIRE_NO_THROW( czt_drf->fromGadrasDirectory(
                            SpecUtils::append_path( g_test_file_dir, "gadras_detectors/CZT_1.5x2x2_text" ) ) );
  BOOST_REQUIRE( czt_drf->peakFitDetPrefs() );
  auto typeless_prefs = make_shared<PeakFitDetPrefs>( *czt_drf->peakFitDetPrefs() );
  typeless_prefs->m_det_type = PeakFitUtils::CoarseResolutionType::Unknown;
  auto typeless_drf = make_shared<DetectorPeakResponse>( *czt_drf );
  typeless_drf->setPeakFitDetPrefs( typeless_prefs );
  auto plain_drf = make_shared<DetectorPeakResponse>( *czt_drf );
  plain_drf->setPeakFitDetPrefs( nullptr );

  // No hint peaks yet: going back to the default prefs leaves the type Unknown
  meas->setAutomatedSearchPeaks( samples, make_shared<SpecMeas::PeakDeque>() );
  m_interspec->detectorChanged().emit( typeless_drf );
  BOOST_REQUIRE( meas->peakFitDetPrefs() );
  BOOST_CHECK( meas->peakFitDetPrefs()->m_det_type == PeakFitUtils::CoarseResolutionType::Unknown );
  m_interspec->detectorChanged().emit( plain_drf );
  BOOST_REQUIRE( meas->peakFitDetPrefs() );
  BOOST_CHECK( meas->peakFitDetPrefs()->m_det_type == PeakFitUtils::CoarseResolutionType::Unknown );

  // A type classified from the data (as the hint-peak search writes back) survives a DRF whose prefs
  //  give none; the DRF's peak shape is still taken, and they stay marked as from the DRF.
  auto classified = make_shared<PeakFitDetPrefs>( *meas->peakFitDetPrefs() );
  classified->m_det_type = PeakFitUtils::CoarseResolutionType::High;
  classified->m_source = PeakFitDetPrefs::LoadingSource::FromSpectralData;
  meas->setPeakFitDetPrefs( classified );
  m_interspec->detectorChanged().emit( typeless_drf );
  BOOST_REQUIRE( meas->peakFitDetPrefs() );
  BOOST_CHECK( meas->peakFitDetPrefs()->m_det_type == PeakFitUtils::CoarseResolutionType::High );
  BOOST_CHECK( meas->peakFitDetPrefs()->m_peak_skew_type == PeakDef::SkewType::GadrasCZT );
  BOOST_CHECK( meas->peakFitDetPrefs()->m_source == PeakFitDetPrefs::LoadingSource::FromDetectorPeakResponse );

  // The DRF-changed signal can fire again for the same DRF (loading a default DRF does); still High
  m_interspec->detectorChanged().emit( typeless_drf );
  BOOST_CHECK( meas->peakFitDetPrefs()->m_det_type == PeakFitUtils::CoarseResolutionType::High );

  // Reverting from the DRF's prefs to the defaults classifies from the cached hint peaks
  auto prefs_for_search = make_shared<PeakFitDetPrefs>();
  prefs_for_search->m_det_type = PeakFitUtils::CoarseResolutionType::High;
  const vector<shared_ptr<const PeakDef>> found
             = ExperimentalAutomatedPeakSearch::search_for_peaks( data, nullptr, nullptr, true, prefs_for_search );
  BOOST_REQUIRE( found.size() > 10 );
  meas->setAutomatedSearchPeaks( samples, make_shared<SpecMeas::PeakDeque>( begin(found), end(found) ) );
  m_interspec->detectorChanged().emit( plain_drf );
  BOOST_REQUIRE( meas->peakFitDetPrefs() );
  BOOST_CHECK( meas->peakFitDetPrefs()->m_det_type == PeakFitUtils::CoarseResolutionType::High );
  BOOST_CHECK( meas->peakFitDetPrefs()->m_source == PeakFitDetPrefs::LoadingSource::FromSpectralData );
  BOOST_CHECK( meas->peakFitDetPrefs()->m_peak_skew_type != PeakDef::SkewType::GadrasCZT );
}//test_drf_change_keeps_classified_det_type


BOOST_FIXTURE_TEST_CASE( test_escape_peak_check_in_range_peaks, InterSpecTestFixture )
{
  // Test 1: Check 2087.24 keV is single escape of 2598.41 keV
  {
    AnalystChecks::EscapePeakCheckOptions options;
    options.energy = 2087.24;
    options.specType = SpecUtils::SpectrumType::Foreground;

    AnalystChecks::EscapePeakCheckStatus result = AnalystChecks::escape_peak_check( options, m_interspec );

    BOOST_CHECK( result.parentPeak.has_value() );
    if( result.parentPeak.has_value() )
    {
      BOOST_CHECK_EQUAL( AnalystChecks::to_string(result.parentPeak->escapeType), AnalystChecks::to_string(AnalystChecks::EscapePeakType::SingleEscape) );
      BOOST_CHECK_CLOSE( result.parentPeak->parentPeakEnergy, 2598.41, 1.0 ); // Within 1%
      BOOST_CHECK( result.parentPeak->sourceLabel.has_value() || result.parentPeak->userLabel.has_value() );
    }

    // Check potential energies are calculated correctly
    BOOST_REQUIRE( result.potentialSingleEscapePeakEnergy.has_value() );
    BOOST_REQUIRE( result.potentialDoubleEscapePeakEnergy.has_value() );
    BOOST_CHECK_CLOSE( *result.potentialSingleEscapePeakEnergy, 2087.24 - 510.9989, 0.1 );
    BOOST_CHECK_CLOSE( *result.potentialDoubleEscapePeakEnergy, 2087.24 - 2*510.9989, 0.1 );
    BOOST_CHECK( !result.belowPairProductionThreshold );
    BOOST_CHECK_CLOSE( result.potentialParentPeakSingleEscape, 2087.24 + 510.9989, 0.1 );
    BOOST_CHECK_CLOSE( result.potentialParentPeakDoubleEscape, 2087.24 + 2*510.9989, 0.1 );
  }

  // Test 2: Check 1576.38 keV is double escape of 2598.41 keV (NOT single escape of 2087.24)
  {
    AnalystChecks::EscapePeakCheckOptions options;
    options.energy = 1576.38;
    options.specType = SpecUtils::SpectrumType::Foreground;

    AnalystChecks::EscapePeakCheckStatus result = AnalystChecks::escape_peak_check( options, m_interspec );

    BOOST_CHECK( result.parentPeak.has_value() );
    if( result.parentPeak.has_value() )
    {
      BOOST_CHECK_EQUAL( AnalystChecks::to_string(result.parentPeak->escapeType), AnalystChecks::to_string(AnalystChecks::EscapePeakType::DoubleEscape) );
      BOOST_CHECK_CLOSE( result.parentPeak->parentPeakEnergy, 2598.41, 1.0 ); // Within 1%

      // Make sure it's NOT identified as single escape of 2087.24
      BOOST_CHECK( fabs(result.parentPeak->parentPeakEnergy - 2087.24) > 10.0 );
    }
  }
}


BOOST_FIXTURE_TEST_CASE( test_escape_peak_check_above_range_peaks, InterSpecTestFixture )
{
  // Test single escape peaks with parent above detector range
  const vector<double> single_escape_energies = {2690.87, 2742.35, 2761.96};
  const vector<string> expected_nuclide_labels = { "Co56 S.E. 3201.96 keV", "Co56 S.E. 3253.42 keV", "Co56 S.E. 3272.99 keV"};
  assert( single_escape_energies.size() == expected_nuclide_labels.size() );
  BOOST_REQUIRE_EQUAL( single_escape_energies.size(), expected_nuclide_labels.size() );

  for( size_t i = 0; i < single_escape_energies.size(); ++i )
  {
    const double energy = single_escape_energies[i];
      
    AnalystChecks::EscapePeakCheckOptions options;
    options.energy = energy;
    options.specType = SpecUtils::SpectrumType::Foreground;

    AnalystChecks::EscapePeakCheckStatus result = AnalystChecks::escape_peak_check( options, m_interspec );

    BOOST_CHECK_MESSAGE( result.parentPeak.has_value(),
                         "Single escape peak at " << energy << " keV should have parent identified" );

    if( result.parentPeak.has_value() )
    {
      BOOST_CHECK_EQUAL( AnalystChecks::to_string(result.parentPeak->escapeType), AnalystChecks::to_string(AnalystChecks::EscapePeakType::SingleEscape) );
      BOOST_CHECK_MESSAGE( result.parentPeak->parentPeakEnergy > 3000.0,
                           "Parent should be above 3000 keV for " << energy << " keV peak" );
      BOOST_CHECK( result.parentPeak->sourceLabel.has_value() );
      if( result.parentPeak->sourceLabel.has_value() )
      {
        BOOST_CHECK( !result.parentPeak->userLabel.has_value() );
        BOOST_CHECK_EQUAL( result.parentPeak->sourceLabel.value(), expected_nuclide_labels[i] );
      }
    }
  }
}


BOOST_FIXTURE_TEST_CASE( test_escape_peak_check_normal_peaks, InterSpecTestFixture )
{
  // Test a peak that is NOT an escape peak
  AnalystChecks::EscapePeakCheckOptions options;
  options.energy = 846.77;  // Co56 full-energy peak
  options.specType = SpecUtils::SpectrumType::Foreground;

  AnalystChecks::EscapePeakCheckStatus result = AnalystChecks::escape_peak_check( options, m_interspec );

  // Should not find a parent peak
  BOOST_CHECK( !result.parentPeak.has_value() );

  // But should still calculate potential energies
  BOOST_CHECK_CLOSE( result.potentialParentPeakSingleEscape, 846.77 + 510.9989, 0.1 );
  BOOST_CHECK_CLOSE( result.potentialParentPeakDoubleEscape, 846.77 + 2*510.9989, 0.1 );
}


BOOST_FIXTURE_TEST_CASE( test_escape_peak_check_search_windows, InterSpecTestFixture )
{
  AnalystChecks::EscapePeakCheckOptions options;
  options.energy = 1500.0;
  options.specType = SpecUtils::SpectrumType::Foreground;

  AnalystChecks::EscapePeakCheckStatus result = AnalystChecks::escape_peak_check( options, m_interspec );

  BOOST_CHECK( !result.parentPeak.has_value() );  // There is a 2015 keV peak we want to make sure we arent catching
    
  // Check that search windows are reasonable
  // Window should be max(1.0, min(0.5*fwhm, 15.0))
  BOOST_CHECK_GE( result.singleEscapeSearchWindow, 1.0 );
  BOOST_CHECK_LE( result.singleEscapeSearchWindow, 15.0 );

  BOOST_CHECK_GE( result.doubleEscapeSearchWindow, 1.0 );
  BOOST_CHECK_LE( result.doubleEscapeSearchWindow, 15.0 );

  BOOST_CHECK_GE( result.singleEscapeParentSearchWindow, 1.0 );
  BOOST_CHECK_LE( result.singleEscapeParentSearchWindow, 15.0 );

  BOOST_CHECK_GE( result.doubleEscapeParentSearchWindow, 1.0 );
  BOOST_CHECK_LE( result.doubleEscapeParentSearchWindow, 15.0 );
}


BOOST_FIXTURE_TEST_CASE( test_escape_peak_potential_energies, InterSpecTestFixture )
{
  // Test with arbitrary energy
  const double test_energy = 2000.0;
  const double electron_rest_mass = 510.9989;

  AnalystChecks::EscapePeakCheckOptions options;
  options.energy = test_energy;
  options.specType = SpecUtils::SpectrumType::Foreground;

  AnalystChecks::EscapePeakCheckStatus result = AnalystChecks::escape_peak_check( options, m_interspec );

  // Verify potential energy calculations
  BOOST_REQUIRE( result.potentialSingleEscapePeakEnergy.has_value() );
  BOOST_REQUIRE( result.potentialDoubleEscapePeakEnergy.has_value() );
  BOOST_CHECK_CLOSE( *result.potentialSingleEscapePeakEnergy, test_energy - electron_rest_mass, 0.01 );
  BOOST_CHECK_CLOSE( *result.potentialDoubleEscapePeakEnergy, test_energy - 2*electron_rest_mass, 0.01 );
  BOOST_CHECK_CLOSE( result.potentialParentPeakSingleEscape, test_energy + electron_rest_mass, 0.01 );
  BOOST_CHECK_CLOSE( result.potentialParentPeakDoubleEscape, test_energy + 2*electron_rest_mass, 0.01 );
}


BOOST_FIXTURE_TEST_CASE( test_sum_peak_check, InterSpecTestFixture )
{
  // Load spectrum with summing peaks - not that this spectrum was incorrectly simulated and only has random-summing
  //  NOT cascade summing - however, we'll use it for the moment.
  const string test_file = SpecUtils::append_path( g_test_file_dir, "AnalystTests/Ba133_Cs137_RandomSummingOnly.n42" );

  BOOST_REQUIRE_MESSAGE( SpecUtils::is_file(test_file),
                        "Test file not found: " << test_file );

  m_interspec->userOpenFileFromFilesystem( test_file, test_file );

  // Give the app a moment to load the file
  const shared_ptr<SpecMeas> sum_meas = m_interspec->measurment( SpecUtils::SpectrumType::Foreground );
  BOOST_REQUIRE( sum_meas );
  // The fixture already loaded a different spectrum, so this open can be turned into a
  //  "is this a background?" prompt and silently skipped, leaving the fixture's spectrum on
  //  display - which would test the wrong data rather than fail.
  BOOST_REQUIRE_MESSAGE( sum_meas->filename() == test_file,
                        "Sum-peak spectrum was not loaded as the foreground: expected '"
                        << test_file << "', got '" << sum_meas->filename() << "'" );

  // Helper lambda to check sum peak results
  auto check_sum_peak = []( const double energy,
                            const AnalystChecks::SumPeakType expected_type,
                            const double expected_peak1_energy,
                            const double expected_peak2_energy,
                            InterSpec *interspec,
                            const string &description ) {
    AnalystChecks::SumPeakCheckOptions options;
    options.energy = energy;
    options.specType = SpecUtils::SpectrumType::Foreground;

    AnalystChecks::SumPeakCheckStatus result = AnalystChecks::sum_peak_check( options, interspec );

    BOOST_CHECK_MESSAGE( result.sumPeakInfo.has_value(),
                        description << ": Peak at " << energy << " keV should be identified as a sum peak" );

    if( result.sumPeakInfo.has_value() )
    {
      const AnalystChecks::SumPeakInfo &info = *result.sumPeakInfo;

      BOOST_CHECK_MESSAGE( info.sumType == expected_type,
                          description << ": Expected sum type " << AnalystChecks::to_string(expected_type)
                          << " but got " << AnalystChecks::to_string(info.sumType) << " (" << info.reason << ")" );

      BOOST_REQUIRE_MESSAGE( info.firstPeak && info.secondPeak,
                            description << ": Contributing peaks should be present" );

      if( info.firstPeak && info.secondPeak )
      {
        const double e1 = info.firstPeak->mean();
        const double e2 = info.secondPeak->mean();

        // Check if the energies match (in either order)
        const bool match1 = (fabs(e1 - expected_peak1_energy) < 2.0) && (fabs(e2 - expected_peak2_energy) < 2.0);
        const bool match2 = (fabs(e1 - expected_peak2_energy) < 2.0) && (fabs(e2 - expected_peak1_energy) < 2.0);

        BOOST_CHECK_MESSAGE( match1 || match2,
                            description << ": Expected peaks at " << expected_peak1_energy
                            << " and " << expected_peak2_energy << " keV, but got "
                            << e1 << " and " << e2 << " keV" );

        // Check that the sum is close to the target energy
        BOOST_CHECK_MESSAGE( fabs((e1 + e2) - energy) < 3.0,
                            description << ": Sum of contributing peaks (" << (e1 + e2)
                            << " keV) should match target energy (" << energy << " keV)" );
      }

      // Check that appropriate labels are generated
      const bool has_label = info.userLabel.has_value();
      BOOST_CHECK_MESSAGE( has_label,
                          description << ": Should have either userLabel" );
    }
  };

  // Test 1: 1323.2 keV peak should be random sum of 661.6 + 661.6 keV (Cs-137 self-sum)
  check_sum_peak( 1323.2, AnalystChecks::SumPeakType::RandomSum, 661.6, 661.6, m_interspec,
                  "Test 1: Cs-137 self-sum" );

  // Test 2: 712 keV peak is random sum of 356 + 356 keV (Ba-133 self-sum)
  check_sum_peak( 712.0, AnalystChecks::SumPeakType::RandomSum, 356.0, 356.0, m_interspec,
                  "Test 2: Ba-133 356 keV self-sum" );

  // Test 3: 1017 keV peak is random sum of 661.6 + 356 keV
  check_sum_peak( 1017.0, AnalystChecks::SumPeakType::RandomSum, 661.6, 356.0, m_interspec,
                  "Test 3: Cs-137 + Ba-133 sum" );

  // Test 4: 964 keV peak is random sum of 302.8 + 661.6 keV
  check_sum_peak( 964.0, AnalystChecks::SumPeakType::RandomSum, 302.8, 661.6, m_interspec,
                  "Test 4: Ba-133 302.8 + Cs-137 sum" );

  // Test 5: 437.1 keV peak is cascade-sum or unknown of 356 + 81 keV
  // Test with different distances to verify cascade detection is disabled at large distances
  // Note: This might be cascade-sum if Ba-133 has these as coincident gammas, or unknown
  {
    // Test 5a: No distance specified - cascade detection enabled
    {
      AnalystChecks::SumPeakCheckOptions options;
      options.energy = 437.1;
      options.specType = SpecUtils::SpectrumType::Foreground;
      // distance not specified

      AnalystChecks::SumPeakCheckStatus result = AnalystChecks::sum_peak_check( options, m_interspec );

      BOOST_CHECK_MESSAGE( result.sumPeakInfo.has_value(),
                          "Test 5a: Peak at 437.1 keV should be identified as a sum peak (no distance)" );

      if( result.sumPeakInfo.has_value() )
      {
        const AnalystChecks::SumPeakInfo &info = *result.sumPeakInfo;

        // 356 + 81 keV is a Ba-133 cascade, but this spectrum was simulated with random summing only
        //  (at 53% dead time), which accounts for nearly all of the 437 keV rate.
        const bool valid_type = (info.sumType == AnalystChecks::SumPeakType::RandomSum) ||
                                (info.sumType == AnalystChecks::SumPeakType::CascadeAndRandomSum);
        BOOST_CHECK_MESSAGE( valid_type,
                            "Test 5a: Expected RandomSum or CascadeAndRandomSum (no distance), got "
                            << AnalystChecks::to_string(info.sumType) << " - " << info.reason );

        if( info.firstPeak && info.secondPeak )
        {
          const double e1 = info.firstPeak->mean();
          const double e2 = info.secondPeak->mean();

          const bool match1 = (fabs(e1 - 356.0) < 2.0) && (fabs(e2 - 81.0) < 2.0);
          const bool match2 = (fabs(e1 - 81.0) < 2.0) && (fabs(e2 - 356.0) < 2.0);

          BOOST_CHECK_MESSAGE( match1 || match2,
                              "Test 5a: Expected peaks at 356 and 81 keV, got "
                              << e1 << " and " << e2 << " keV" );
        }
      }
    }

    // Test 5b: Small distance (5 cm) - cascade detection enabled
    {
      AnalystChecks::SumPeakCheckOptions options;
      options.energy = 437.1;
      options.specType = SpecUtils::SpectrumType::Foreground;
      options.distance = 5.0 * PhysicalUnits::cm;

      AnalystChecks::SumPeakCheckStatus result = AnalystChecks::sum_peak_check( options, m_interspec );

      BOOST_CHECK_MESSAGE( result.sumPeakInfo.has_value(),
                          "Test 5b: Peak at 437.1 keV should be identified as a sum peak (5 cm)" );

      if( result.sumPeakInfo.has_value() )
      {
        const AnalystChecks::SumPeakInfo &info = *result.sumPeakInfo;

        // Should get same result as no distance
        const bool valid_type = (info.sumType == AnalystChecks::SumPeakType::RandomSum) ||
                                (info.sumType == AnalystChecks::SumPeakType::CascadeAndRandomSum);
        BOOST_CHECK_MESSAGE( valid_type,
                            "Test 5b: Expected RandomSum or CascadeAndRandomSum (5 cm), got "
                            << AnalystChecks::to_string(info.sumType) << " - " << info.reason );

        if( info.firstPeak && info.secondPeak )
        {
          const double e1 = info.firstPeak->mean();
          const double e2 = info.secondPeak->mean();

          const bool match1 = (fabs(e1 - 356.0) < 2.0) && (fabs(e2 - 81.0) < 2.0);
          const bool match2 = (fabs(e1 - 81.0) < 2.0) && (fabs(e2 - 356.0) < 2.0);

          BOOST_CHECK_MESSAGE( match1 || match2,
                              "Test 5b: Expected peaks at 356 and 81 keV, got "
                              << e1 << " and " << e2 << " keV" );
        }
      }
    }

    // Test 5c: Large distance (100 cm) - cascade detection disabled, should be RandomSum if detected
    {
      AnalystChecks::SumPeakCheckOptions options;
      options.energy = 437.1;
      options.specType = SpecUtils::SpectrumType::Foreground;
      options.distance = 100.0 * PhysicalUnits::cm;

      AnalystChecks::SumPeakCheckStatus result = AnalystChecks::sum_peak_check( options, m_interspec );

      // At 100 cm, cascade detection is disabled
      // The peak might still be detected as a sum, but should be RandomSum (not CascadeSum)
      if( result.sumPeakInfo.has_value() )
      {
        const AnalystChecks::SumPeakInfo &info = *result.sumPeakInfo;

        // Should NOT be CascadeSum at this distance
        BOOST_CHECK_MESSAGE( (info.sumType != AnalystChecks::SumPeakType::CascadeSum)
                             && (info.sumType != AnalystChecks::SumPeakType::CascadeAndRandomSum),
                            "Test 5c: At 100 cm, should NOT be a cascade sum, got "
                            << AnalystChecks::to_string(info.sumType) );

        // If detected as a sum peak, should be RandomSum or Unknown
        const bool valid_type = (info.sumType == AnalystChecks::SumPeakType::RandomSum) ||
                               (info.sumType == AnalystChecks::SumPeakType::Unknown);
        BOOST_CHECK_MESSAGE( valid_type,
                            "Test 5c: At 100 cm, expected RandomSum or Unknown, got "
                            << AnalystChecks::to_string(info.sumType) );
      }
    }
  }

  // Test 6: 658.15 keV peak is random sum of 302.85 + 356.02 keV
  check_sum_peak( 658.15, AnalystChecks::SumPeakType::RandomSum, 302.85, 356.02, m_interspec,
                  "Test 6: Ba-133 302.85 + 356.02 sum" );

  // Test 7: 302.8 keV is NOT a sum peak
  {
    AnalystChecks::SumPeakCheckOptions options;
    options.energy = 302.8;
    options.specType = SpecUtils::SpectrumType::Foreground;

    AnalystChecks::SumPeakCheckStatus result = AnalystChecks::sum_peak_check( options, m_interspec );

    BOOST_CHECK_MESSAGE( !result.sumPeakInfo.has_value(),
                        "Test 7: Peak at 302.8 keV should NOT be identified as a sum peak" );
  }

  // Test 8: 661.64 keV is NOT a sum peak (Cs-137 full-energy peak)
  {
    AnalystChecks::SumPeakCheckOptions options;
    options.energy = 661.64;
    options.specType = SpecUtils::SpectrumType::Foreground;

    AnalystChecks::SumPeakCheckStatus result = AnalystChecks::sum_peak_check( options, m_interspec );

    BOOST_CHECK_MESSAGE( !result.sumPeakInfo.has_value(),
                        "Test 8: Peak at 661.64 keV (Cs-137 full-energy) should NOT be identified as a sum peak" );
  }

  // Test 9: Check search window is reasonable
  {
    AnalystChecks::SumPeakCheckOptions options;
    options.energy = 1000.0;
    options.specType = SpecUtils::SpectrumType::Foreground;

    AnalystChecks::SumPeakCheckStatus result = AnalystChecks::sum_peak_check( options, m_interspec );

    // Search window should be max(1.0, min(0.5*fwhm, 15.0))
    BOOST_CHECK_GE( result.searchWindow, 1.0 );
    BOOST_CHECK_LE( result.searchWindow, 15.0 );
  }
}


// ---------------------------------------------------------------------------------------------
// beta_continuum_check tests.
//
// Test PCFs (copied from the peak_fit_accuracy_inject_compact benchmark) each contain the
// source foreground record, a matched-live-time "Background" record, and a 10x-longer
// "Background" record.
// ---------------------------------------------------------------------------------------------

namespace
{
  /** Loads `filename` (relative to AnalystTests/) as both displayed Foreground and Background: the
   non-"Background" record becomes the foreground (or the short background record, when
   `background_as_foreground`), and the longest-live-time "Background" record the background. */
  void load_pcf_fore_and_back( InterSpec * const interspec, const std::string &filename,
                               const bool background_as_foreground = false )
  {
    const string path = SpecUtils::append_path( g_test_file_dir, "AnalystTests/" + filename );
    BOOST_REQUIRE( SpecUtils::is_file(path) );

    shared_ptr<SpecMeas> fore_meas = make_shared<SpecMeas>();
    BOOST_REQUIRE( fore_meas->load_file( path, SpecUtils::ParserType::Auto, path ) );
    shared_ptr<SpecMeas> back_meas = make_shared<SpecMeas>();
    BOOST_REQUIRE( back_meas->load_file( path, SpecUtils::ParserType::Auto, path ) );

    int fore_sample = -999, short_bkg_sample = -999, long_bkg_sample = -999;
    float short_bkg_lt = (std::numeric_limits<float>::max)(), long_bkg_lt = -1.0f;
    for( size_t i = 0; i < fore_meas->num_measurements(); ++i )
    {
      const shared_ptr<const SpecUtils::Measurement> m = fore_meas->measurement_at_index( static_cast<int>(i) );
      BOOST_REQUIRE( !!m );
      if( SpecUtils::icontains( m->title(), "Background" ) )
      {
        if( m->live_time() > long_bkg_lt )
        {
          long_bkg_lt = m->live_time();
          long_bkg_sample = m->sample_number();
        }
        if( m->live_time() < short_bkg_lt )
        {
          short_bkg_lt = m->live_time();
          short_bkg_sample = m->sample_number();
        }
      }else if( fore_sample == -999 )
      {
        fore_sample = m->sample_number();
      }
    }//for( measurements )

    BOOST_REQUIRE( fore_sample != -999 );
    BOOST_REQUIRE( long_bkg_sample != -999 );

    const int use_fore_sample = background_as_foreground ? short_bkg_sample : fore_sample;
    BOOST_REQUIRE( use_fore_sample != -999 );

    interspec->setSpectrum( fore_meas, {use_fore_sample}, SpecUtils::SpectrumType::Foreground, {} );
    Wt::WApplication::instance()->processEvents();
    interspec->setSpectrum( back_meas, {long_bkg_sample}, SpecUtils::SpectrumType::Background, {} );
    Wt::WApplication::instance()->processEvents();
  }//load_pcf_fore_and_back(...)
}//namespace


BOOST_FIXTURE_TEST_CASE( test_beta_continuum_sr90_hpge, InterSpecTestFixture )
{
  load_pcf_fore_and_back( m_interspec, "BetaCheck/detx_sr90_unshielded.pcf" );

  const AnalystChecks::BetaContinuumCheckOptions options;
  const AnalystChecks::BetaContinuumCheckStatus result
      = AnalystChecks::beta_continuum_check( options, m_interspec );

  BOOST_TEST_MESSAGE( "Sr90 HPGe: verdict=" << AnalystChecks::to_string(result.verdict)
                      << ", elevSigma=" << result.continuumElevationSigma
                      << ", eTerm=" << (result.terminationEnergy ? *result.terminationEnergy : -1.0)
                      << ", eChar=" << (result.characteristicEnergy ? *result.characteristicEnergy : -1.0)
                      << ", nGammaPeaks=" << result.elevatedGammaPeaks.size() );

  BOOST_CHECK_EQUAL( AnalystChecks::to_string(result.verdict),
                     AnalystChecks::to_string(AnalystChecks::BetaContinuumVerdict::BremLike) );
  BOOST_CHECK( result.elevatedGammaPeaks.empty() );
  BOOST_REQUIRE( result.terminationEnergy.has_value() );
  BOOST_CHECK_GT( *result.terminationEnergy, 500.0 );
  BOOST_CHECK_LT( *result.terminationEnergy, 2450.0 );

  bool have_sr90 = false;
  for( const AnalystChecks::BetaContinuumCandidateNuclide &candidate : result.candidateNuclides )
    have_sr90 = (have_sr90 || (candidate.nuclide == "Sr90"));
  BOOST_CHECK_MESSAGE( have_sr90, "Sr90 should be among the candidate nuclides" );
}//test_beta_continuum_sr90_hpge


BOOST_FIXTURE_TEST_CASE( test_beta_continuum_sr90_nai, InterSpecTestFixture )
{
  load_pcf_fore_and_back( m_interspec, "BetaCheck/nai3x3_sr90_unshielded.pcf" );

  const AnalystChecks::BetaContinuumCheckOptions options;
  const AnalystChecks::BetaContinuumCheckStatus result
      = AnalystChecks::beta_continuum_check( options, m_interspec );

  BOOST_TEST_MESSAGE( "Sr90 NaI: verdict=" << AnalystChecks::to_string(result.verdict)
                      << ", elevSigma=" << result.continuumElevationSigma
                      << ", eTerm=" << (result.terminationEnergy ? *result.terminationEnergy : -1.0)
                      << ", eChar=" << (result.characteristicEnergy ? *result.characteristicEnergy : -1.0)
                      << ", nGammaPeaks=" << result.elevatedGammaPeaks.size() );

  BOOST_CHECK_EQUAL( AnalystChecks::to_string(result.verdict),
                     AnalystChecks::to_string(AnalystChecks::BetaContinuumVerdict::BremLike) );
  BOOST_CHECK( result.elevatedGammaPeaks.empty() );
  BOOST_REQUIRE( result.terminationEnergy.has_value() );

  bool have_sr90 = false;
  for( const AnalystChecks::BetaContinuumCandidateNuclide &candidate : result.candidateNuclides )
    have_sr90 = (have_sr90 || (candidate.nuclide == "Sr90"));
  BOOST_CHECK_MESSAGE( have_sr90, "Sr90 should be among the candidate nuclides" );
}//test_beta_continuum_sr90_nai


BOOST_FIXTURE_TEST_CASE( test_beta_continuum_cs137_not_brem, InterSpecTestFixture )
{
  load_pcf_fore_and_back( m_interspec, "BetaCheck/detx_cs137_shielded.pcf" );

  const AnalystChecks::BetaContinuumCheckOptions options;
  const AnalystChecks::BetaContinuumCheckStatus result
      = AnalystChecks::beta_continuum_check( options, m_interspec );

  BOOST_TEST_MESSAGE( "Cs137 shielded HPGe: verdict=" << AnalystChecks::to_string(result.verdict)
                      << ", nGammaPeaks=" << result.elevatedGammaPeaks.size() );

  BOOST_CHECK_EQUAL( AnalystChecks::to_string(result.verdict),
                     AnalystChecks::to_string(AnalystChecks::BetaContinuumVerdict::NotBremLike) );

  bool have_662 = false;
  for( const AnalystChecks::BetaContinuumPeakInfo &peak : result.elevatedGammaPeaks )
    have_662 = (have_662 || (fabs(peak.energy - 661.66) < 3.0));
  BOOST_CHECK_MESSAGE( have_662, "661.66 keV should be among the elevated gamma peaks" );
}//test_beta_continuum_cs137_not_brem


BOOST_FIXTURE_TEST_CASE( test_beta_continuum_background_as_foreground, InterSpecTestFixture )
{
  // The short "Background" record as foreground, the long one as background: nothing is elevated.
  load_pcf_fore_and_back( m_interspec, "BetaCheck/detx_cs137_shielded.pcf", true );

  const AnalystChecks::BetaContinuumCheckOptions options;
  const AnalystChecks::BetaContinuumCheckStatus result
      = AnalystChecks::beta_continuum_check( options, m_interspec );

  BOOST_TEST_MESSAGE( "Background-as-foreground: verdict=" << AnalystChecks::to_string(result.verdict)
                      << ", elevSigma=" << result.continuumElevationSigma );

  BOOST_CHECK_EQUAL( AnalystChecks::to_string(result.verdict),
                     AnalystChecks::to_string(AnalystChecks::BetaContinuumVerdict::NoContinuumElevation) );
  BOOST_CHECK_LT( result.continuumElevationSigma, 8.0 );
}//test_beta_continuum_background_as_foreground


BOOST_FIXTURE_TEST_CASE( test_beta_continuum_tl204_xrays, InterSpecTestFixture )
{
  // Tl-204's EC branch gives Hg K x-rays (~69-83 keV); these are reported but must not veto.
  load_pcf_fore_and_back( m_interspec, "BetaCheck/nai3x3_tl204_unshielded.pcf" );

  const AnalystChecks::BetaContinuumCheckOptions options;
  const AnalystChecks::BetaContinuumCheckStatus result
      = AnalystChecks::beta_continuum_check( options, m_interspec );

  BOOST_TEST_MESSAGE( "Tl204 NaI: verdict=" << AnalystChecks::to_string(result.verdict)
                      << ", eTerm=" << (result.terminationEnergy ? *result.terminationEnergy : -1.0)
                      << ", nXrayPeaks=" << result.xrayRegionPeaks.size()
                      << ", nGammaPeaks=" << result.elevatedGammaPeaks.size() );

  const bool brem_or_ambiguous = (result.verdict == AnalystChecks::BetaContinuumVerdict::BremLike)
                                 || (result.verdict == AnalystChecks::BetaContinuumVerdict::Ambiguous);
  BOOST_CHECK_MESSAGE( brem_or_ambiguous, "Tl204 should grade BremLike or Ambiguous, got "
                       << AnalystChecks::to_string(result.verdict) );

  BOOST_REQUIRE( result.terminationEnergy.has_value() );
  BOOST_CHECK_LT( *result.terminationEnergy, 950.0 ); // Tl-204 endpoint is 763.7 keV
}//test_beta_continuum_tl204_xrays


BOOST_FIXTURE_TEST_CASE( test_beta_continuum_no_background, InterSpecTestFixture )
{
  // Direct test of the worker-safe overload: null background must yield BackgroundNotLoaded,
  // and the check must be deterministic (identical results for identical inputs).
  const string path = SpecUtils::append_path( g_test_file_dir,
                                    "AnalystTests/BetaCheck/detx_sr90_unshielded.pcf" );
  BOOST_REQUIRE( SpecUtils::is_file(path) );

  shared_ptr<SpecMeas> meas = make_shared<SpecMeas>();
  BOOST_REQUIRE( meas->load_file( path, SpecUtils::ParserType::Auto, path ) );
  BOOST_REQUIRE( meas->num_measurements() > 0 );

  AnalystChecks::BetaContinuumCheckInput input;
  input.foreground = meas->measurement_at_index( 0 );
  input.expectedFwhm = []( const double energy ) -> float {
    return static_cast<float>( 2.0 + 0.03*std::sqrt(energy) );
  };

  const AnalystChecks::BetaContinuumCheckStatus first = AnalystChecks::beta_continuum_check( input );
  BOOST_CHECK_EQUAL( AnalystChecks::to_string(first.verdict),
                     AnalystChecks::to_string(AnalystChecks::BetaContinuumVerdict::BackgroundNotLoaded) );
  BOOST_CHECK( !first.warnings.empty() );

  const AnalystChecks::BetaContinuumCheckStatus second = AnalystChecks::beta_continuum_check( input );
  BOOST_CHECK_EQUAL( AnalystChecks::to_string(first.verdict), AnalystChecks::to_string(second.verdict) );
}//test_beta_continuum_no_background


// ---------------------------------------------------------------------------------------------
// Data-driven beta_continuum_check harness.
//
// Reads test_data/AnalystTests/beta_check_cases.csv (see that file for the column format) and
// runs the check on every row, so new brem spectra / shielded-gamma negatives / x-ray-machine
// spectra can be added without touching C++.
// ---------------------------------------------------------------------------------------------

namespace
{
  /** Resolve a manifest sample selector to a sample number of `meas`.
   'auto' = first record not titled "Background"; 'auto-bkg' = the "Background" record with the
   longest (prefer_long) or shortest live time, falling back to longest/shortest-live-time record
   overall; otherwise the integer sample number. */
  int resolve_manifest_sample( const std::shared_ptr<SpecMeas> &meas, const std::string &selector,
                               const bool prefer_long )
  {
    if( (selector != "auto") && (selector != "auto-bkg") )
      return std::stoi( selector );

    int best_sample = -999, best_any_sample = -999;
    float best_lt = prefer_long ? -1.0f : (std::numeric_limits<float>::max)();
    float best_any_lt = best_lt;

    for( size_t i = 0; i < meas->num_measurements(); ++i )
    {
      const shared_ptr<const SpecUtils::Measurement> m = meas->measurement_at_index( static_cast<int>(i) );
      if( !m )
        continue;
      const bool is_bkg = SpecUtils::icontains( m->title(), "Background" );
      const bool better_any = prefer_long ? (m->live_time() > best_any_lt) : (m->live_time() < best_any_lt);

      if( selector == "auto" )
      {
        if( !is_bkg )
          return m->sample_number();
      }else if( is_bkg )
      {
        const bool better = prefer_long ? (m->live_time() > best_lt) : (m->live_time() < best_lt);
        if( better )
        {
          best_lt = m->live_time();
          best_sample = m->sample_number();
        }
      }

      if( better_any )
      {
        best_any_lt = m->live_time();
        best_any_sample = m->sample_number();
      }
    }//for( measurements )

    if( best_sample != -999 )
      return best_sample;
    if( best_any_sample != -999 )
      return best_any_sample;  //'auto'/'auto-bkg' with no matching titles: any record
    throw std::runtime_error( "No usable record for selector '" + selector + "'" );
  }//resolve_manifest_sample(...)


  std::vector<std::string> split_csv_row( const std::string &line )
  {
    std::vector<std::string> fields;
    std::string field;
    for( const char c : line )
    {
      if( c == ',' )
      {
        fields.push_back( field );
        field.clear();
      }else
      {
        field += c;
      }
    }
    fields.push_back( field );
    for( std::string &f : fields )
      SpecUtils::trim( f );
    return fields;
  }//split_csv_row(...)
}//namespace


BOOST_FIXTURE_TEST_CASE( test_beta_continuum_case_manifest, InterSpecTestFixture )
{
  const string manifest_path = SpecUtils::append_path( g_test_file_dir,
                                                       "AnalystTests/beta_check_cases.csv" );
  BOOST_REQUIRE( SpecUtils::is_file(manifest_path) );

  std::ifstream manifest( manifest_path.c_str() );
  BOOST_REQUIRE( manifest.is_open() );

  size_t num_cases = 0, num_skipped = 0;
  string line;
  while( std::getline( manifest, line ) )
  {
    SpecUtils::trim( line );
    if( line.empty() || (line[0] == '#') )
      continue;

    const vector<string> fields = split_csv_row( line );
    BOOST_REQUIRE_MESSAGE( fields.size() >= 8, "Manifest row needs 8 columns: " << line );

    const string &fore_file = fields[0], &fore_sel = fields[1];
    const string &back_file = fields[2], &back_sel = fields[3];
    const string &allowed = fields[4], &min_term = fields[5], &max_term = fields[6];
    const string &note = fields[7];

    const auto resolve_path = [&]( const string &f ) -> string {
      if( SpecUtils::is_file(f) )
        return f;
      return SpecUtils::append_path( g_test_file_dir, "AnalystTests/" + f );
    };

    const string fore_path = resolve_path( fore_file );
    const string back_path = resolve_path( back_file );

    // Rows may reference spectra outside this repository (e.g. the benchmark dataset repo), which
    //  are not available on CI or a fresh checkout - skip those rows instead of failing.
    if( !SpecUtils::is_file(fore_path) || !SpecUtils::is_file(back_path) )
    {
      num_skipped += 1;
      BOOST_TEST_MESSAGE( "[beta manifest] skipping '" << note << "': spectrum file not available ("
                          << (SpecUtils::is_file(fore_path) ? back_file : fore_file) << ")" );
      continue;
    }

    num_cases += 1;

    shared_ptr<SpecMeas> fore_meas = make_shared<SpecMeas>();
    BOOST_REQUIRE_MESSAGE( fore_meas->load_file( fore_path, SpecUtils::ParserType::Auto, fore_file ),
                           "Failed to load " << fore_file );
    shared_ptr<SpecMeas> back_meas = make_shared<SpecMeas>();
    BOOST_REQUIRE_MESSAGE( back_meas->load_file( back_path, SpecUtils::ParserType::Auto, back_file ),
                           "Failed to load " << back_file );

    // Foreground 'auto-bkg' means the shortest-live-time background record (null tests).
    const int fore_sample = resolve_manifest_sample( fore_meas, fore_sel, false );
    const int back_sample = resolve_manifest_sample( back_meas, back_sel, true );

    m_interspec->setSpectrum( fore_meas, {fore_sample}, SpecUtils::SpectrumType::Foreground, {} );
    Wt::WApplication::instance()->processEvents();
    m_interspec->setSpectrum( back_meas, {back_sample}, SpecUtils::SpectrumType::Background, {} );
    Wt::WApplication::instance()->processEvents();

    const AnalystChecks::BetaContinuumCheckOptions options;
    AnalystChecks::BetaContinuumCheckStatus result;
    BOOST_REQUIRE_NO_THROW( result = AnalystChecks::beta_continuum_check( options, m_interspec ) );

    const string verdict = AnalystChecks::to_string( result.verdict );
    BOOST_TEST_MESSAGE( "[beta manifest] " << note << " (" << fore_file << "): verdict=" << verdict
        << " elevSigma=" << result.continuumElevationSigma
        << " eTerm=" << (result.terminationEnergy ? *result.terminationEnergy : -1.0)
        << " eChar=" << (result.characteristicEnergy ? *result.characteristicEnergy : -1.0)
        << " nGammaPk=" << result.elevatedGammaPeaks.size()
        << " nXrayPk=" << result.xrayRegionPeaks.size() );

    // Verdict must be one of the '|'-separated allowed values.
    vector<string> allowed_verdicts;
    SpecUtils::split( allowed_verdicts, allowed, "|" );
    const bool verdict_ok = (std::find( begin(allowed_verdicts), end(allowed_verdicts), verdict )
                             != end(allowed_verdicts));
    BOOST_CHECK_MESSAGE( verdict_ok, note << ": verdict '" << verdict
                         << "' not in allowed set '" << allowed << "'" );

    if( (min_term != "-") && !min_term.empty() )
    {
      BOOST_CHECK_MESSAGE( result.terminationEnergy && (*result.terminationEnergy >= std::stod(min_term)),
                           note << ": terminationEnergy below " << min_term << " keV" );
    }
    if( (max_term != "-") && !max_term.empty() )
    {
      BOOST_CHECK_MESSAGE( result.terminationEnergy && (*result.terminationEnergy <= std::stod(max_term)),
                           note << ": terminationEnergy above " << max_term << " keV" );
    }

    // Optional 9th column: a nuclide that must appear among the consistency candidates.
    if( (fields.size() >= 9) && !fields[8].empty() && (fields[8] != "-") )
    {
      bool have_candidate = false;
      for( const AnalystChecks::BetaContinuumCandidateNuclide &candidate : result.candidateNuclides )
        have_candidate = (have_candidate || (candidate.nuclide == fields[8]));
      BOOST_CHECK_MESSAGE( have_candidate, note << ": '" << fields[8]
                           << "' missing from ConsistentPureBetaNuclides" );
    }
  }//while( manifest rows )

  BOOST_TEST_MESSAGE( "[beta manifest] ran " << num_cases << " cases (" << num_skipped
                      << " skipped for missing spectrum files)" );
  BOOST_CHECK_GT( num_cases, 0 );
}//test_beta_continuum_case_manifest


namespace
{
  /** Loads a spectrum from `test_data/AnalystTests/` as the foreground, and optionally another as
   the background.  (Not `userOpenFileFromFilesystem`, which may ask if a second file is a background.) */
  shared_ptr<SpecMeas> load_analyst_test_spectrum( InterSpec * const interspec, const std::string &filename,
                                                   const std::string &background_filename = "" )
  {
    const auto load = [interspec]( const std::string &name, const SpecUtils::SpectrumType type ) -> shared_ptr<SpecMeas> {
      const string path = SpecUtils::append_path( g_test_file_dir, "AnalystTests/" + name );
      BOOST_REQUIRE_MESSAGE( SpecUtils::is_file(path), "Missing test file " << path );

      shared_ptr<SpecMeas> meas = make_shared<SpecMeas>();
      BOOST_REQUIRE( meas->load_file( path, SpecUtils::ParserType::Auto, path ) );
      BOOST_REQUIRE( !meas->sample_numbers().empty() );

      interspec->setSpectrum( meas, { *meas->sample_numbers().begin() }, type, {} );
      Wt::WApplication::instance()->processEvents();
      return meas;
    };

    shared_ptr<SpecMeas> foreground = load( filename, SpecUtils::SpectrumType::Foreground );
    if( !background_filename.empty() )
      load( background_filename, SpecUtils::SpectrumType::Background );
    return foreground;
  }//load_analyst_test_spectrum(...)


  // NSDD "Flavor of the Month" January 2025 drill (LA-UR-24-33222): an unshielded Pb-203 HPGe
  //  spectrum (8192 channels, 6.6% dead time), with Tl K x-rays, 279.2, 401.3 and 680.5 keV lines.
  const char * const sm_q567_file = "NSDD_2025Jan_Q567_Pb203_HPGe.CHN";
}//namespace


BOOST_AUTO_TEST_CASE( test_characteristic_gammas_of_gammaless_nuclides )
{
  set_data_dir();

  // SandiaDecay lists a zero-rate 511 keV entry for every nuclide; for one with no photons at all
  //  that used to come out as its "characteristic" line.
  for( const char * const nuc : { "H3", "P32", "C14", "S35" } )
  {
    const vector<float> gammas = AnalystChecks::get_characteristic_gammas( nuc );
    BOOST_CHECK_MESSAGE( gammas.empty(), nuc << " should have no characteristic gammas, got " << gammas.size()
                         << (gammas.empty() ? string() : (" starting with " + std::to_string(gammas[0]))) );
  }

  const vector<float> cs137 = AnalystChecks::get_characteristic_gammas( "Cs137" );
  BOOST_REQUIRE( !cs137.empty() );
  BOOST_CHECK( std::any_of( begin(cs137), end(cs137), []( const float e ){ return fabs(e - 661.66f) < 0.5f; } ) );

  // A source's only gamma is characteristic of it, however weak (Po210: 803 keV in 1E-5 of decays)
  const vector<float> po210 = AnalystChecks::get_characteristic_gammas( "Po210" );
  BOOST_CHECK_MESSAGE( std::any_of( begin(po210), end(po210), []( const float e ){ return fabs(e - 803.1f) < 0.5f; } ),
                       "Po210 should have its 803 keV line as characteristic" );

  // The importance helper on photons that are never emitted
  BOOST_CHECK( AnalystChecks::cacl_estimated_gamma_importance( { {511.0f, 0.0f} } ).empty() );
  const vector<tuple<float,float,float>> one = AnalystChecks::cacl_estimated_gamma_importance( { {511.0f, 0.0f}, {100.0f, 2.0f} } );
  BOOST_REQUIRE_EQUAL( one.size(), 1 );
  BOOST_CHECK_CLOSE( std::get<2>(one[0]), 1.0f, 1.0E-4 );
}//test_characteristic_gammas_of_gammaless_nuclides


BOOST_FIXTURE_TEST_CASE( test_positron_emitters_for_511, InterSpecTestFixture )
{
  const vector<AnalystChecks::AnnihilationSource> sources = AnalystChecks::positron_emitters_for_annihilation( m_interspec );
  BOOST_REQUIRE( !sources.empty() );

  map<string,double> yields;
  for( size_t i = 0; i < sources.size(); ++i )
  {
    BOOST_REQUIRE( sources[i].nuclide );
    BOOST_CHECK_GE( sources[i].photons511PerDecay, 0.1 );
    if( i )
      BOOST_CHECK_GE( sources[i-1].photons511PerDecay, sources[i].photons511PerDecay );
    yields[sources[i].nuclide->symbol] = sources[i].photons511PerDecay;
  }

  BOOST_REQUIRE( yields.count( "Na22" ) );
  BOOST_CHECK_CLOSE( yields["Na22"], 1.8, 5.0 );
  BOOST_REQUIRE( yields.count( "F18" ) );
  BOOST_CHECK_CLOSE( yields["F18"], 1.93, 5.0 );
  BOOST_CHECK( yields.count( "Ga68" ) || yields.count( "Ge68" ) );
  BOOST_CHECK( !yields.count( "H3" ) );
  BOOST_CHECK( !yields.count( "Cs137" ) );
  BOOST_CHECK( !yields.count( "Cl36" ) );  // beta+ in ~1E-5 of decays

  // A nuclide may have 511.0 keV (annihilation) as a characteristic line only if it is a real
  //  positron emitter - not, e.g., Cl36, whose trace annihilation photons are its only gamma-ray-energy
  //  photons.  (Rh106's 511.86 keV is a real gamma, so is not in this window.)
  const vector<AnalystChecks::AnnihilationSource> any_positrons
                                 = AnalystChecks::positron_emitters_for_annihilation( m_interspec, 1.0E-12 );
  map<string,double> any_yields;
  for( const AnalystChecks::AnnihilationSource &src : any_positrons )
    any_yields[src.nuclide->symbol] = src.photons511PerDecay;

  size_t num_checked = 0;
  for( const auto &item : AnalystChecks::get_nuclides_with_characteristics_in_energy_range( 510.95, 511.05, m_interspec ) )
  {
    if( !std::holds_alternative<const SandiaDecay::Nuclide *>(item) )
      continue;
    const string symbol = std::get<const SandiaDecay::Nuclide *>(item)->symbol;
    num_checked += 1;
    BOOST_CHECK_MESSAGE( any_yields.count( symbol ) && (any_yields[symbol] >= AnalystChecks::sm_min_annihilation_photons_per_decay),
                         symbol << " has 511 keV as a characteristic line, with only "
                         << (any_yields.count( symbol ) ? any_yields[symbol] : 0.0) << " annihilation photons per decay" );
  }
  BOOST_CHECK_GT( num_checked, 2 );

  const vector<float> cl36 = AnalystChecks::get_characteristic_gammas( "Cl36" );
  BOOST_CHECK( std::none_of( begin(cl36), end(cl36), []( const float e ){ return fabs(e - 511.0f) < 1.0f; } ) );
}//test_positron_emitters_for_511


BOOST_FIXTURE_TEST_CASE( test_expected_fwhm_checks_drf, InterSpecTestFixture )
{
  const shared_ptr<SpecMeas> meas = load_analyst_test_spectrum( m_interspec, sm_q567_file );
  meas->setDetector( nullptr );

  // The spectrum's own peaks: about 0.55 keV at 70 keV, and 0.8 keV at 279 keV.
  string source;
  const float fwhm_no_drf = AnalystChecks::get_expected_fwhm( 143.7, m_interspec, &source );
  BOOST_TEST_MESSAGE( "Q567 FWHM at 143.7 keV, no DRF: " << fwhm_no_drf << " (" << source << ")" );
  BOOST_CHECK_GT( fwhm_no_drf, 0.5f );
  BOOST_CHECK_LT( fwhm_no_drf, 0.85f );
  BOOST_CHECK( SpecUtils::icontains( source, "fit to" ) );

  // A generic DRF, whose ~1.6 keV FWHM is twice what this detector does, is overruled by the peaks.
  auto generic = make_shared<DetectorPeakResponse>( "Generic HPGe", "" );
  generic->setIntrinsicEfficiencyFormula( "1.0", 5.0*PhysicalUnits::cm, PhysicalUnits::keV, 0.0f, 0.0f,
                                          DetectorPeakResponse::EffGeometryType::FarFieldIntrinsic );
  generic->setFwhmCoefficients( { 1.54f, 0.264f, 0.33f }, DetectorPeakResponse::ResolutionFnctForm::kGadrasResolutionFcn );
  meas->setDetector( generic );

  const float fwhm_generic = AnalystChecks::get_expected_fwhm( 143.7, m_interspec, &source );
  BOOST_TEST_MESSAGE( "Q567 FWHM at 143.7 keV, generic DRF: " << fwhm_generic << " (" << source << ")" );
  BOOST_CHECK_LT( fwhm_generic, 0.9f );
  BOOST_CHECK( SpecUtils::icontains( source, "not for this detector" ) );

  // A DRF that agrees with the peaks is used as is.
  auto matching = make_shared<DetectorPeakResponse>( "Matching HPGe", "" );
  matching->setIntrinsicEfficiencyFormula( "1.0", 5.0*PhysicalUnits::cm, PhysicalUnits::keV, 0.0f, 0.0f,
                                           DetectorPeakResponse::EffGeometryType::FarFieldIntrinsic );
  matching->setFwhmCoefficients( { 0.25f, 1.6f }, DetectorPeakResponse::ResolutionFnctForm::kSqrtPolynomial );
  meas->setDetector( matching );

  const float fwhm_matching = AnalystChecks::get_expected_fwhm( 143.7, m_interspec, &source );
  BOOST_TEST_MESSAGE( "Q567 FWHM at 143.7 keV, matching DRF: " << fwhm_matching << " (" << source << ")" );
  BOOST_CHECK_EQUAL( source, "detector response function" );
  BOOST_CHECK_CLOSE( fwhm_matching, matching->peakResolutionFWHM( 143.7f ), 1.0E-3 );

  BOOST_CHECK_THROW( AnalystChecks::get_expected_fwhm( -100.0, m_interspec ), std::exception );
}//test_expected_fwhm_checks_drf


BOOST_FIXTURE_TEST_CASE( test_compton_kinematics_without_candidate, InterSpecTestFixture )
{
  load_analyst_test_spectrum( m_interspec, sm_q567_file );

  // 133-146 keV is the backscatter / Compton-edge plateau of the 279.2 keV line (E_bs = 133.4,
  //  E_edge = 145.8 keV), a broad feature the peak search does not fit.
  for( const double energy : { 133.0, 140.0, 146.0 } )
  {
    AnalystChecks::ComptonPeakCheckOptions options;
    options.energy = energy;
    const AnalystChecks::ComptonPeakCheckStatus result = AnalystChecks::compton_peak_check( options, m_interspec );

    BOOST_TEST_MESSAGE( "Compton " << energy << " keV: " << AnalystChecks::to_string(result.type) << ", "
                        << AnalystChecks::to_string(result.confidence) << " - " << result.reason );
    BOOST_CHECK( !result.reason.empty() );
    BOOST_REQUIRE_MESSAGE( !result.kinematicParents.empty(), "No Compton parent for " << energy << " keV" );

    const AnalystChecks::ComptonKinematicParent &best = result.kinematicParents.front();
    BOOST_CHECK_SMALL( best.parentEnergy - 279.15, 0.5 );
    BOOST_CHECK_CLOSE( best.backscatterEnergy, 133.4, 0.2 );
    BOOST_CHECK_CLOSE( best.comptonEdgeEnergy, 145.8, 0.2 );
    BOOST_CHECK( best.feature != AnalystChecks::ComptonScatterType::None );
    BOOST_CHECK_GE( static_cast<int>(best.confidence), static_cast<int>(AnalystChecks::ComptonScatterConfidence::Likely) );
    if( result.noCandidatePeak )
    {
      BOOST_CHECK( result.type != AnalystChecks::ComptonScatterType::None );
      BOOST_CHECK_GE( static_cast<int>(result.confidence), static_cast<int>(AnalystChecks::ComptonScatterConfidence::Likely) );
    }
  }//for( energies )

  // Nothing scatters to 600 keV: it is above every backscatter region, and at no Compton edge.
  AnalystChecks::ComptonPeakCheckOptions options;
  options.energy = 600.0;
  const AnalystChecks::ComptonPeakCheckStatus none = AnalystChecks::compton_peak_check( options, m_interspec );
  BOOST_CHECK( none.kinematicParents.empty() );
  BOOST_CHECK( none.noCandidatePeak );
  BOOST_CHECK( !none.reason.empty() );
}//test_compton_kinematics_without_candidate


BOOST_FIXTURE_TEST_CASE( test_escape_check_thresholds_and_xrays, InterSpecTestFixture )
{
  load_analyst_test_spectrum( m_interspec, sm_q567_file );

  AnalystChecks::EscapePeakCheckOptions options;

  // 170 keV is below the pair-production threshold; its would-be S.E. parent, 681 keV, is a real
  //  Pb-203 line, but is also below the threshold.
  {
    options.energy = 170.0;
    const AnalystChecks::EscapePeakCheckStatus result = AnalystChecks::escape_peak_check( options, m_interspec );
    BOOST_CHECK( result.belowPairProductionThreshold );
    BOOST_CHECK( !result.potentialSingleEscapePeakEnergy.has_value() );
    BOOST_CHECK( !result.potentialDoubleEscapePeakEnergy.has_value() );
    BOOST_CHECK( !result.parentPeak.has_value() );
    BOOST_REQUIRE( result.peakAtPotentialSingleEscapeParent.has_value() );
    BOOST_CHECK_SMALL( result.peakAtPotentialSingleEscapeParent->peak->mean() - 680.6, 1.5 );
    BOOST_REQUIRE( !result.notes.empty() );
    bool mentions_threshold = false;
    for( const string &note : result.notes )
      mentions_threshold = mentions_threshold || SpecUtils::icontains( note, "1022" );
    BOOST_CHECK( mentions_threshold );
    BOOST_CHECK( SpecUtils::icontains( result.detectorMaterialAssumed, "Ge" ) );
  }

  // 391.4 keV is where a Ge K-alpha escape of the 401.3 keV line would be - at 401 keV the escape is
  //  far too rare to make a peak, so it is listed but not plausible.
  {
    options.energy = 391.44;
    const AnalystChecks::EscapePeakCheckStatus result = AnalystChecks::escape_peak_check( options, m_interspec );
    bool found_ge_ka = false;
    for( const AnalystChecks::XrayEscapeInfo &x : result.xrayEscapes )
    {
      if( (x.element == "Ge") && (x.line == "Ka") )
      {
        found_ge_ka = true;
        BOOST_REQUIRE( x.parentPeak.has_value() );
        BOOST_CHECK_SMALL( x.parentPeak->peak->mean() - 401.32, 1.0 );
        BOOST_CHECK( !x.plausible );
        BOOST_CHECK_LT( x.maxEscapeFraction, 0.01 );
      }
    }//for( x-ray escapes )
    BOOST_CHECK( found_ge_ka );
  }

  // 350.02 keV (a Tl K-alpha + 279 keV sum) is 10.98 keV - a Ge K-beta escape - below the 361.6 keV
  //  sum peak, but is bigger than it, so it is not that peak's escape.
  {
    options.energy = 350.02;
    const AnalystChecks::EscapePeakCheckStatus result = AnalystChecks::escape_peak_check( options, m_interspec );
    BOOST_CHECK( result.belowPairProductionThreshold );
    BOOST_REQUIRE( !result.xrayEscapes.empty() );
    for( const AnalystChecks::XrayEscapeInfo &x : result.xrayEscapes )
      BOOST_CHECK_MESSAGE( !x.plausible, "350.02 keV should not be a plausible " << x.element << " " << x.line << " escape" );
  }
}//test_escape_check_thresholds_and_xrays


// The detector of the background is that of the foreground, so if the user sets its type for the foreground, the x-ray escape peaks of
//  the background are those of the same crystal - unless the background has settings of its own.
BOOST_FIXTURE_TEST_CASE( test_xray_escape_background_det_type, InterSpecTestFixture )
{
  using SpecUtils::SpectrumType;
  using PeakFitUtils::CoarseResolutionType;
  load_analyst_test_spectrum( m_interspec, sm_q567_file );

  const shared_ptr<SpecMeas> foreground = m_interspec->measurment( SpectrumType::Foreground );
  const auto background = make_shared<SpecMeas>();
  static_cast<SpecUtils::SpecFile &>( *background ) = static_cast<const SpecUtils::SpecFile &>( *foreground );
  m_interspec->setSpectrum( background, m_interspec->displayedSamples( SpectrumType::Foreground ), SpectrumType::Background, {} );
  BOOST_REQUIRE( !background->peakFitDetPrefs() );

  const auto material = [this]( const SpectrumType type ) -> string {
    AnalystChecks::EscapePeakCheckOptions options;
    options.energy = 60.0;
    options.specType = type;
    const AnalystChecks::EscapePeakCheckStatus result = AnalystChecks::escape_peak_check( options, m_interspec );
    BOOST_REQUIRE( !result.xrayEscapes.empty() );
    return result.detectorMaterialAssumed + ", " + result.xrayEscapes.front().element;
  };//material

  const auto set_type = [this]( const CoarseResolutionType type ){
    const shared_ptr<SpecMeas> meas = m_interspec->measurment( SpectrumType::Foreground );
    auto prefs = meas->peakFitDetPrefs() ? make_shared<PeakFitDetPrefs>( *meas->peakFitDetPrefs() ) : make_shared<PeakFitDetPrefs>();
    prefs->m_det_type = type;
    meas->setPeakFitDetPrefs( prefs );
  };//set_type

  for( const CoarseResolutionType type : { CoarseResolutionType::High, CoarseResolutionType::CZT, CoarseResolutionType::LaBr, CoarseResolutionType::Low } )
  {
    set_type( type );
    const string fore = material( SpectrumType::Foreground ), back = material( SpectrumType::Background );
    BOOST_TEST_MESSAGE( "Foreground: " << fore << "; background: " << back );
    BOOST_CHECK_EQUAL( fore, back );
  }//for( loop over types )

  auto own_prefs = make_shared<PeakFitDetPrefs>();
  own_prefs->m_det_type = CoarseResolutionType::CZT;
  background->setPeakFitDetPrefs( own_prefs );
  BOOST_CHECK( SpecUtils::icontains( material( SpectrumType::Background ), "CZT" ) || SpecUtils::icontains( material( SpectrumType::Background ), "CdZnTe" ) );

  // If the files say that they are from different detectors, each has its own type, and not that of the foreground.
  const auto load = [this]( const string &name, const SpecUtils::DetectorType det_type, const SpectrumType type ){
    const auto meas = make_shared<SpecMeas>();
    BOOST_REQUIRE( meas->load_file( SpecUtils::append_path( g_test_file_dir, "AnalystTests/" + name ), SpecUtils::ParserType::Auto, name ) );
    meas->set_detector_type( det_type );
    m_interspec->setSpectrum( meas, { *meas->sample_numbers().begin() }, type, {} );
  };//load

  const string nai_file = "NSDD_2025Jan_Q4_Pb203_NaI.CHN";
  const auto hpge = SpecUtils::DetectorType::DetectiveEx, nai = SpecUtils::DetectorType::IdentiFinderNG, unknown = SpecUtils::DetectorType::Unknown;
  for( const auto fore_type : { hpge, unknown } )
  {
    load( sm_q567_file, fore_type, SpectrumType::Foreground );
    if( fore_type == unknown )  //InterSpec then finds the type from the spectrum, once its search for peaks is done
      set_type( CoarseResolutionType::High );
    load( nai_file, nai, SpectrumType::SecondForeground );
    BOOST_CHECK_EQUAL( material( SpectrumType::Foreground ), "Ge (HPGe), Ge" );
    BOOST_CHECK( SpecUtils::istarts_with( material( SpectrumType::SecondForeground ), "NaI" ) );
  }

  load( nai_file, nai, SpectrumType::Foreground );
  load( sm_q567_file, hpge, SpectrumType::SecondForeground );
  BOOST_CHECK( SpecUtils::istarts_with( material( SpectrumType::Foreground ), "NaI" ) );
  BOOST_CHECK_EQUAL( material( SpectrumType::SecondForeground ), "Ge (HPGe), Ge" );
}//test_xray_escape_background_det_type


namespace
{
  /** Displays a spectrum of the AnalystTests folder, as if it was from this type of detector. */
  shared_ptr<SpecMeas> display_from_detector( InterSpec * const interspec, const string &name, const SpecUtils::DetectorType det_type,
                                              const SpecUtils::SpectrumType type )
  {
    const auto meas = make_shared<SpecMeas>();
    BOOST_REQUIRE( meas->load_file( SpecUtils::append_path( g_test_file_dir, "AnalystTests/" + name ), SpecUtils::ParserType::Auto, name ) );
    meas->set_detector_type( det_type );
    interspec->setSpectrum( meas, { *meas->sample_numbers().begin() }, type, {} );
    return meas;
  }//display_from_detector(...)

  /** The mean and FWHM of the peak that is fit near an energy, or zeros if there is none; the peaks are taken away again. */
  pair<double,double> fit_one_peak( InterSpec * const interspec, const double energy, const SpecUtils::SpectrumType type, const bool double_click )
  {
    const shared_ptr<PeakModel> model = interspec->peakModel();
    model->setPeaks( deque<shared_ptr<const PeakDef>>{}, type );
    if( double_click )
    {
      const Wt::WFlags<Wt::KeyboardModifier> mods = (type == SpecUtils::SpectrumType::Foreground) ? Wt::KeyboardModifier::None
                             : ((type == SpecUtils::SpectrumType::Background) ? Wt::KeyboardModifier::Alt : Wt::KeyboardModifier::Shift);
      interspec->searchForSinglePeak( energy, "", mods );
    }else
    {
      AnalystChecks::FitPeakOptions options;
      options.energy = energy;
      options.specType = type;
      try
      {
        AnalystChecks::fit_user_peak( options, interspec );
      }catch( std::exception & )
      {
      }
    }//if( double_click ) / else

    pair<double,double> answer( 0.0, 0.0 );
    const shared_ptr<const deque<shared_ptr<const PeakDef>>> peaks = model->peaks( type );
    if( peaks && !peaks->empty() )
      answer = { peaks->front()->mean(), peaks->front()->fwhm() };
    model->setPeaks( deque<shared_ptr<const PeakDef>>{}, type );
    return answer;
  }//fit_one_peak(...)
}//namespace


// A peak of a background, or a secondary, is fit as for its own detector if the files say that this is another kind than that of the
//  foreground; the same peak is fit as when the foreground is from the same kind of detector.
BOOST_FIXTURE_TEST_CASE( test_fit_peak_of_other_detector, InterSpecTestFixture )
{
  using SpecUtils::SpectrumType;
  using PeakFitUtils::CoarseResolutionType;
  const string nai_file = "NSDD_2025Jan_Q4_Pb203_NaI.CHN";
  const auto hpge = SpecUtils::DetectorType::DetectiveEx, nai = SpecUtils::DetectorType::IdentiFinderNG;

  const auto check = [this]( const string &other_file, const SpecUtils::DetectorType other_type, const string &fore_file,
                             const SpecUtils::DetectorType fore_type, const vector<double> &energies ){
    for( const SpectrumType type : { SpectrumType::Background, SpectrumType::SecondForeground } )
    {
      for( const bool double_click : { true, false } )
      {
        for( const double energy : energies )
        {
          display_from_detector( m_interspec, other_file, other_type, SpectrumType::Foreground );
          display_from_detector( m_interspec, other_file, other_type, type );
          const pair<double,double> same = fit_one_peak( m_interspec, energy, type, double_click );
          BOOST_CHECK_SMALL( same.first - energy, 0.03*energy );

          // The detector response of the foreground, with its FWHM, is not that of the other detector either
          for( const bool with_drf : { false, true } )
          {
            const shared_ptr<SpecMeas> foreground = display_from_detector( m_interspec, fore_file, fore_type, SpectrumType::Foreground );
            if( with_drf )
            {
              const shared_ptr<const DetectorPeakResponse> generic = (fore_type == SpecUtils::DetectorType::DetectiveEx)
                             ? DetectorPeakResponse::getGenericHPGeDetector() : DetectorPeakResponse::getGenericNaIDetector();
              BOOST_REQUIRE( generic && generic->hasResolutionInfo() );
              foreground->setDetector( make_shared<DetectorPeakResponse>( *generic ) );
            }
            display_from_detector( m_interspec, other_file, other_type, type );
            const pair<double,double> other = fit_one_peak( m_interspec, energy, type, double_click );
            BOOST_TEST_MESSAGE( other_file << ", " << SpecUtils::descriptionText( type ) << ", " << (double_click ? "double-click" : "assistant")
                                << ", at " << energy << " keV: with a foreground of the same kind " << same.first << " keV, FWHM " << same.second
                                << "; of the other kind" << (with_drf ? " with a response " : " ") << other.first << " keV, FWHM " << other.second );
            // The ROI also depends on the peaks of the search in the background, if it is done by then, so these are not quite the same
            BOOST_CHECK_SMALL( other.first - same.first, 0.1*same.second );
            BOOST_CHECK_CLOSE( other.second, same.second, 20.0 );
          }//for( const bool with_drf : { false, true } )
        }//for( const double energy : energies )
      }//for( loop over ways to fit )
    }//for( loop over types of spectra )
  };//check

  check( sm_q567_file, hpge, nai_file, nai, { 279.2, 401.3, 680.5 } );
  check( nai_file, nai, sm_q567_file, hpge, { 279.2, 401.3 } );
}//test_fit_peak_of_other_detector


// So are all the peaks of a source; and a peak to edit is looked for within the FWHM of its own detector
BOOST_FIXTURE_TEST_CASE( test_fit_source_of_other_detector, InterSpecTestFixture )
{
  using SpecUtils::SpectrumType;
  const string nai_file = "NSDD_2025Jan_Q4_Pb203_NaI.CHN";
  const auto hpge = SpecUtils::DetectorType::DetectiveEx, nai = SpecUtils::DetectorType::IdentiFinderNG;
  const SpectrumType type = SpectrumType::SecondForeground;

  for( const bool nai_second : { true, false } )
  {
    enum Foreground{ SameKind, OtherKind, OtherKindWithDrf };
    vector<shared_ptr<const PeakDef>> fits[3];
    for( const Foreground fore : { SameKind, OtherKind, OtherKindWithDrf } )
    {
      const bool nai_fore = ((fore == SameKind) == nai_second);
      const shared_ptr<SpecMeas> foreground = display_from_detector( m_interspec, nai_fore ? nai_file : string(sm_q567_file), nai_fore ? nai : hpge,
                                                                     SpectrumType::Foreground );
      if( fore == OtherKindWithDrf )
        foreground->setDetector( make_shared<DetectorPeakResponse>( *(nai_fore ? DetectorPeakResponse::getGenericNaIDetector()
                                                                                : DetectorPeakResponse::getGenericHPGeDetector()) ) );
      display_from_detector( m_interspec, nai_second ? nai_file : string(sm_q567_file), nai_second ? nai : hpge, type );

      AnalystChecks::FitPeaksForNuclideOptions options;
      options.sources = { "Pb203" };
      options.specType = type;
      BOOST_REQUIRE_NO_THROW( AnalystChecks::fit_peaks_for_nuclides( options, m_interspec ) );
      const shared_ptr<const deque<shared_ptr<const PeakDef>>> peaks = m_interspec->peakModel()->peaks( type );
      BOOST_REQUIRE( peaks && !peaks->empty() );
      fits[fore].assign( begin(*peaks), end(*peaks) );

      if( nai_second )
      {
        AnalystChecks::EditAnalysisPeakOptions edit_options;
        edit_options.energy = 286.0;  //the peak is at 279.7 keV, with a FWHM of 20 keV
        edit_options.specType = type;
        edit_options.userLabel = "test";
        const AnalystChecks::EditAnalysisPeakStatus edit = AnalystChecks::edit_analysis_peak( edit_options, m_interspec );
        BOOST_CHECK_MESSAGE( edit.success, "Could not edit the peak: " << edit.message );
      }
    }//for( loop over foregrounds )

    for( const Foreground fore : { OtherKind, OtherKindWithDrf } )
    {
      BOOST_TEST_CONTEXT( (nai_second ? "NaI" : "HPGe") << " secondary, foreground of the other kind" << ((fore == OtherKind) ? "" : " with a response") )
      {
        BOOST_CHECK_EQUAL( fits[fore].size(), fits[SameKind].size() );
        for( const shared_ptr<const PeakDef> &same : fits[SameKind] )
        {
          shared_ptr<const PeakDef> nearest = fits[fore].front();
          for( const shared_ptr<const PeakDef> &p : fits[fore] )
          {
            if( fabs( p->mean() - same->mean() ) < fabs( nearest->mean() - same->mean() ) )
              nearest = p;
          }
          BOOST_TEST_MESSAGE( "At " << same->mean() << " keV: area " << same->peakArea() << ", and " << nearest->peakArea() << " with a foreground of the other kind" );
          BOOST_CHECK_CLOSE( nearest->peakArea(), same->peakArea(), 2.0 );
          BOOST_CHECK_CLOSE( nearest->fwhm(), same->fwhm(), 2.0 );
        }
      }//BOOST_TEST_CONTEXT
    }//for( loop over foregrounds of the other kind )
  }//for( const bool nai_second : { true, false } )
}//test_fit_source_of_other_detector


// The settings a file has of its own come first; and those of the foreground are used for a spectrum from the same detector, or that does
//  not say what it is from.
BOOST_FIXTURE_TEST_CASE( test_fit_peak_keeps_set_det_type, InterSpecTestFixture )
{
  using SpecUtils::SpectrumType;
  using PeakFitUtils::CoarseResolutionType;
  const auto hpge = SpecUtils::DetectorType::DetectiveEx, nai = SpecUtils::DetectorType::IdentiFinderNG, unknown = SpecUtils::DetectorType::Unknown;

  const auto with_type = []( const CoarseResolutionType type ) -> shared_ptr<PeakFitDetPrefs> {
    const auto prefs = make_shared<PeakFitDetPrefs>();
    prefs->m_det_type = type;
    prefs->m_source = PeakFitDetPrefs::LoadingSource::UserInputInGui;
    return prefs;
  };

  for( const bool double_click : { true, false } )
  {
    BOOST_TEST_CONTEXT( (double_click ? "Double-click" : "Assistant") )
    {
      // The HPGe spectrum is not fit well as if it was from NaI, which shows what is used.
      for( const auto second_type : { hpge, unknown } )
      {
        display_from_detector( m_interspec, sm_q567_file, hpge, SpectrumType::Foreground );
        m_interspec->measurment( SpectrumType::Foreground )->setPeakFitDetPrefs( with_type( CoarseResolutionType::High ) );
        const shared_ptr<SpecMeas> second = display_from_detector( m_interspec, sm_q567_file, second_type, SpectrumType::SecondForeground );
        BOOST_REQUIRE( !second->peakFitDetPrefs() );
        BOOST_CHECK_SMALL( fit_one_peak( m_interspec, 279.2, SpectrumType::SecondForeground, double_click ).first - 279.2, 1.0 );

        m_interspec->measurment( SpectrumType::Foreground )->setPeakFitDetPrefs( with_type( CoarseResolutionType::Low ) );
        BOOST_CHECK_EQUAL( fit_one_peak( m_interspec, 279.2, SpectrumType::SecondForeground, double_click ).first, 0.0 );
      }//for( loop over what the file of the secondary says )

      display_from_detector( m_interspec, "NSDD_2025Jan_Q4_Pb203_NaI.CHN", nai, SpectrumType::Foreground );
      const shared_ptr<SpecMeas> second = display_from_detector( m_interspec, sm_q567_file, hpge, SpectrumType::SecondForeground );
      second->setPeakFitDetPrefs( with_type( CoarseResolutionType::High ) );
      BOOST_CHECK_SMALL( fit_one_peak( m_interspec, 279.2, SpectrumType::SecondForeground, double_click ).first - 279.2, 1.0 );
      second->setPeakFitDetPrefs( with_type( CoarseResolutionType::Low ) );
      BOOST_CHECK_EQUAL( fit_one_peak( m_interspec, 279.2, SpectrumType::SecondForeground, double_click ).first, 0.0 );
    }//BOOST_TEST_CONTEXT
  }//for( loop over ways to fit )

  // Another model of the same kind of detector also gets the settings of the foreground, like the skew of the peaks
  display_from_detector( m_interspec, sm_q567_file, hpge, SpectrumType::Foreground );
  const shared_ptr<PeakFitDetPrefs> skewed = with_type( CoarseResolutionType::High );
  skewed->m_peak_skew_type = PeakDef::SkewType::Bortel;
  m_interspec->measurment( SpectrumType::Foreground )->setPeakFitDetPrefs( skewed );
  display_from_detector( m_interspec, sm_q567_file, SpecUtils::DetectorType::DetectiveX, SpectrumType::SecondForeground );
  for( const bool double_click : { true, false } )
  {
    m_interspec->peakModel()->setPeaks( deque<shared_ptr<const PeakDef>>{}, SpectrumType::SecondForeground );
    if( double_click )
    {
      m_interspec->searchForSinglePeak( 279.2, "", Wt::KeyboardModifier::Shift );
    }else
    {
      AnalystChecks::FitPeakOptions options;
      options.energy = 279.2;
      options.specType = SpectrumType::SecondForeground;
      BOOST_CHECK_NO_THROW( AnalystChecks::fit_user_peak( options, m_interspec ) );
    }
    const shared_ptr<const deque<shared_ptr<const PeakDef>>> peaks = m_interspec->peakModel()->peaks( SpectrumType::SecondForeground );
    BOOST_REQUIRE( peaks && (peaks->size() == 1) );
    BOOST_CHECK( peaks->front()->skewType() == PeakDef::SkewType::Bortel );
  }//for( const bool double_click : { true, false } )
}//test_fit_peak_keeps_set_det_type


// The related peak of an escape, or sum, peak is searched for within a window that goes by the resolution of the spectrum the peak is in,
//  and not by that of the foreground.
BOOST_FIXTURE_TEST_CASE( test_escape_sum_window_of_other_detector, InterSpecTestFixture )
{
  using SpecUtils::SpectrumType;
  const string nai_file = "NSDD_2025Jan_Q4_Pb203_NaI.CHN", nai_background = "NSDD_2025Jan_Q4_Pb203_NaI_Background.CHN";
  const auto hpge = SpecUtils::DetectorType::DetectiveEx, nai = SpecUtils::DetectorType::IdentiFinderNG;

  const auto escape = [this]( const double energy, const SpectrumType type ) -> AnalystChecks::EscapePeakCheckStatus {
    AnalystChecks::EscapePeakCheckOptions options;
    options.energy = energy;
    options.specType = type;
    return AnalystChecks::escape_peak_check( options, m_interspec );
  };
  const auto sum_window = [this]( const double energy, const SpectrumType type ) -> double {
    AnalystChecks::SumPeakCheckOptions options;
    options.energy = energy;
    options.specType = type;
    return AnalystChecks::sum_peak_check( options, m_interspec ).searchWindow;
  };

  for( const SpectrumType type : { SpectrumType::Background, SpectrumType::SecondForeground } )
  {
    // The 1460 keV peak of K40 is at 1465 keV here; a single escape peak of it would be at about 949.8 keV
    double escape_windows[2] = { 0.0, 0.0 }, sum_windows[2] = { 0.0, 0.0 };
    for( const bool same_kind : { true, false } )
    {
      display_from_detector( m_interspec, same_kind ? nai_file : string(sm_q567_file), same_kind ? nai : hpge, SpectrumType::Foreground );
      display_from_detector( m_interspec, nai_background, nai, type );
      const AnalystChecks::EscapePeakCheckStatus check = escape( 949.8, type );
      const std::optional<AnalystChecks::EscapeCheckPeak> &parent = check.peakAtPotentialSingleEscapeParent;
      escape_windows[same_kind] = check.singleEscapeParentSearchWindow;
      sum_windows[same_kind] = sum_window( 949.8, type );
      BOOST_TEST_MESSAGE( SpecUtils::descriptionText( type ) << " NaI, foreground " << (same_kind ? "NaI" : "HPGe") << ": escape window "
                          << escape_windows[same_kind] << " keV, parent "
                          << (parent ? std::to_string( parent->peak->mean() ) : string( "none" ))
                          << "; sum window " << sum_windows[same_kind] << " keV" );
      BOOST_CHECK( parent && (fabs( parent->peak->mean() - 1465.0 ) < 3.0) );
    }//for( const bool same_kind : { true, false } )
    BOOST_CHECK_CLOSE( escape_windows[0], escape_windows[1], 10.0 );
    BOOST_CHECK_CLOSE( sum_windows[0], sum_windows[1], 10.0 );

    // The other way around: the windows for a HPGe spectrum are not those of a NaI foreground
    for( const bool same_kind : { true, false } )
    {
      display_from_detector( m_interspec, same_kind ? string(sm_q567_file) : nai_file, same_kind ? hpge : nai, SpectrumType::Foreground );
      display_from_detector( m_interspec, sm_q567_file, hpge, type );
      escape_windows[same_kind] = escape( 949.8, type ).singleEscapeParentSearchWindow;
      sum_windows[same_kind] = sum_window( 558.34, type );
      BOOST_TEST_MESSAGE( SpecUtils::descriptionText( type ) << " HPGe, foreground " << (same_kind ? "HPGe" : "NaI") << ": escape window "
                          << escape_windows[same_kind] << " keV; sum window " << sum_windows[same_kind] << " keV" );
    }//for( const bool same_kind : { true, false } )
    BOOST_CHECK_CLOSE( escape_windows[0], escape_windows[1], 10.0 );
    BOOST_CHECK_CLOSE( sum_windows[0], sum_windows[1], 10.0 );
  }//for( loop over types of spectra )
}//test_escape_sum_window_of_other_detector


BOOST_FIXTURE_TEST_CASE( test_sum_check_xray_cascade_and_pileup, InterSpecTestFixture )
{
  load_analyst_test_spectrum( m_interspec, sm_q567_file );

  // The sum checks need the peaks attributed to Pb203.
  AnalystChecks::FitPeaksForNuclideOptions fit_options;
  fit_options.sources = { "Pb203" };
  const AnalystChecks::FitPeaksForNuclideStatus fit_status = AnalystChecks::fit_peaks_for_nuclides( fit_options, m_interspec );
  BOOST_REQUIRE( !fit_status.fitPeaks.empty() );

  const auto check = [this]( const double energy ) -> AnalystChecks::SumPeakCheckStatus {
    AnalystChecks::SumPeakCheckOptions options;
    options.energy = energy;
    const AnalystChecks::SumPeakCheckStatus result = AnalystChecks::sum_peak_check( options, m_interspec );
    if( result.sumPeakInfo )
      BOOST_TEST_MESSAGE( "Sum " << energy << " keV: " << AnalystChecks::to_string(result.sumPeakInfo->sumType)
                          << " - " << result.sumPeakInfo->reason << "; tau=" << (result.pileupTau ? *result.pileupTau : -1.0)
                          << " (" << result.pileupTauSource << ")" );
    return result;
  };

  // A line can only sum with itself randomly: one Pb-203 decay emits at most one 279 keV gamma.
  {
    const AnalystChecks::SumPeakCheckStatus result = check( 558.34 );
    BOOST_REQUIRE( result.sumPeakInfo.has_value() );
    BOOST_CHECK( result.sumPeakInfo->sumType == AnalystChecks::SumPeakType::RandomSum );
    BOOST_CHECK( !result.sumPeakInfo->reason.empty() );
  }

  // Tl K x-rays (from the electron capture) are emitted with the 279 keV gamma.
  for( const double energy : { 350.02, 352.06, 361.61 } )
  {
    const AnalystChecks::SumPeakCheckStatus result = check( energy );
    BOOST_REQUIRE_MESSAGE( result.sumPeakInfo.has_value(), "No sum found at " << energy << " keV" );
    const AnalystChecks::SumPeakInfo &info = *result.sumPeakInfo;
    BOOST_CHECK_MESSAGE( (info.sumType == AnalystChecks::SumPeakType::CascadeSum)
                         || (info.sumType == AnalystChecks::SumPeakType::CascadeAndRandomSum),
                         energy << " keV: expected a cascade sum, got " << AnalystChecks::to_string(info.sumType)
                         << " - " << info.reason );
    BOOST_CHECK( info.cascadeNuclide.has_value() && (*info.cascadeNuclide == "Pb203") );
    BOOST_CHECK( info.coincidenceType.has_value() && (*info.coincidenceType == "x-ray-gamma") );
    BOOST_CHECK( info.coincidenceFraction.has_value() && (*info.coincidenceFraction > 0.01) );
  }//for( Tl K x-ray + 279 keV sums )

  // Two K x-rays in one decay - the EC K-capture's, and the 279 keV transition's K-conversion's -
  //  sum to 143.7 keV (Ka2 70.83 + Ka1 72.87).  There is no fitted peak there, so no observed rate.
  {
    const AnalystChecks::SumPeakCheckStatus result = check( 143.7 );
    BOOST_REQUIRE( result.sumPeakInfo.has_value() );
    const AnalystChecks::SumPeakInfo &info = *result.sumPeakInfo;
    BOOST_CHECK_MESSAGE( info.sumType == AnalystChecks::SumPeakType::CascadeSum,
                         "143.7 keV: expected CascadeSum, got " << AnalystChecks::to_string(info.sumType) << " - " << info.reason );
    BOOST_CHECK( info.coincidenceType.has_value() && (*info.coincidenceType == "x-ray-x-ray") );
    BOOST_REQUIRE( info.coincidenceFraction.has_value() );
    // ~0.78 EC-K x 0.13 K-conversions, x 2 x 0.49 x 0.29 (Ka1, Ka2 per vacancy)
    BOOST_CHECK_GT( *info.coincidenceFraction, 0.015 );
    BOOST_CHECK_LT( *info.coincidenceFraction, 0.05 );
    BOOST_CHECK( !info.observedSumCps.has_value() );
    BOOST_CHECK( info.expectedRandomSumCps.has_value() );
    BOOST_CHECK( SpecUtils::icontains( info.reason, "no fitted peak" ) );
    BOOST_CHECK( !SpecUtils::icontains( info.reason, "could not be" ) );
  }

  // The pile-up constant from the 558 keV self-sum: 0.46 cps / (909 cps)^2 ~ 5.6E-7 s.
  {
    const AnalystChecks::SumPeakCheckStatus result = check( 352.06 );
    BOOST_REQUIRE( result.pileupTau.has_value() );
    BOOST_CHECK( !result.pileupTauIsUpperBound );
    BOOST_CHECK_GT( *result.pileupTau, 0.5*5.6E-7 );
    BOOST_CHECK_LT( *result.pileupTau, 2.0*5.6E-7 );
    BOOST_REQUIRE( result.sumPeakInfo && result.sumPeakInfo->expectedRandomSumCps );
    BOOST_CHECK_GT( *result.sumPeakInfo->expectedRandomSumCps, 0.3 );
    BOOST_CHECK_LT( *result.sumPeakInfo->expectedRandomSumCps, 3.0 );
  }
}//test_sum_check_xray_cascade_and_pileup


// A region peak with a nuclide can be one of the two peaks of a sum
BOOST_FIXTURE_TEST_CASE( test_sum_check_with_region_peak, InterSpecTestFixture )
{
  load_analyst_test_spectrum( m_interspec, sm_q567_file );
  const shared_ptr<const SpecUtils::Measurement> data = m_interspec->displayedHistogram( SpecUtils::SpectrumType::Foreground );
  const shared_ptr<PeakDef> region = make_shared<PeakDef>( 279.2, 1.0, 1.0 );
  region->m_type = PeakDef::DataDefined;
  region->continuum()->calc_linear_continuum_eqn( data, 279.2, 275.0, 283.0, 4, 4 );
  region->setAreaFromData( data );
  BOOST_REQUIRE( PeakModel::setNuclideXrayReaction( *region, "Pb203 279.20 keV", -1.0 ) != PeakModel::SetGammaSource::FailedSourceChange );
  m_interspec->peakModel()->setPeaks( vector<shared_ptr<const PeakDef>>{ region } );

  for( const double energy : { 352.06, 558.34 } )  //with a Tl K x-ray, and with itself
  {
    AnalystChecks::SumPeakCheckOptions options;
    options.energy = energy;
    AnalystChecks::SumPeakCheckStatus result;
    BOOST_CHECK_NO_THROW( result = AnalystChecks::sum_peak_check( options, m_interspec ) );
    BOOST_CHECK_MESSAGE( result.sumPeakInfo.has_value(), "No sum found at " << energy << " keV" );
  }
}//test_sum_check_with_region_peak


BOOST_FIXTURE_TEST_CASE( test_fit_user_peak_probe_reports_why, InterSpecTestFixture )
{
  load_analyst_test_spectrum( m_interspec, sm_q567_file );

  // On the 279 keV backscatter plateau there is no peak the automated thresholds accept; a probe
  //  says why, and gives what the data show there.
  AnalystChecks::FitPeakOptions options;
  options.energy = 143.7;
  options.doNotAddToAnalysisPeaks = true;
  const AnalystChecks::FitPeakStatus probe = AnalystChecks::fit_user_peak( options, m_interspec );
  BOOST_CHECK( !probe.significant );
  BOOST_REQUIRE( probe.diagnostic.has_value() );
  BOOST_TEST_MESSAGE( "Probe at 143.7 keV: " << probe.diagnostic->reason << "; fixed fit "
                      << probe.diagnostic->fixedFitArea << " +- " << probe.diagnostic->fixedFitAreaUncert );
  BOOST_CHECK( !probe.diagnostic->reason.empty() );
  BOOST_CHECK( probe.diagnostic->fixedFitValid );
  BOOST_CHECK_GT( probe.diagnostic->fixedFitAreaUncert, 0.0 );
  BOOST_CHECK_GT( probe.diagnostic->expectedFwhm, 0.4 );
  BOOST_CHECK_LT( probe.diagnostic->expectedFwhm, 1.0 );
  BOOST_CHECK( m_interspec->measurment( SpecUtils::SpectrumType::Foreground )->peaks(
                 m_interspec->displayedSamples( SpecUtils::SpectrumType::Foreground ) )->empty() );

  // Without the probe flag it is an error, whose message says why.
  options.doNotAddToAnalysisPeaks = false;
  try
  {
    AnalystChecks::fit_user_peak( options, m_interspec );
    BOOST_CHECK_MESSAGE( false, "Expected adding a peak at 143.7 keV to fail" );
  }catch( std::exception &e )
  {
    const string msg = e.what();
    BOOST_CHECK( SpecUtils::icontains( msg, "Could not fit peak" ) );
    BOOST_CHECK( SpecUtils::icontains( msg, "DoNotAddToAnalysisPeaks" ) );
  }

  // A real peak is still just fit.
  options.energy = 279.15;
  options.doNotAddToAnalysisPeaks = true;
  const AnalystChecks::FitPeakStatus real = AnalystChecks::fit_user_peak( options, m_interspec );
  BOOST_CHECK( real.significant );
  BOOST_REQUIRE( real.fitPeak );
  BOOST_CHECK_SMALL( real.fitPeak->mean() - 279.15, 0.3 );
}//test_fit_user_peak_probe_reports_why


// A spectrum without detector metadata keeps its load-time peak-fit prefs' Unknown detector type until
//  something classifies it; editing a peak's FWHM, with the refit that follows, must classify it too.
//  With Unknown the refit kept the FWHM within half the given value, rather than going back to the data.
BOOST_FIXTURE_TEST_CASE( test_edit_peak_refit_classifies_unknown_det_type, InterSpecTestFixture )
{
  const shared_ptr<SpecMeas> meas = load_analyst_test_spectrum( m_interspec, sm_q567_file );
  BOOST_REQUIRE( meas );
  auto prefs = meas->peakFitDetPrefs() ? make_shared<PeakFitDetPrefs>( *meas->peakFitDetPrefs() )
                                       : make_shared<PeakFitDetPrefs>();
  prefs->m_det_type = PeakFitUtils::CoarseResolutionType::Unknown;
  meas->setPeakFitDetPrefs( prefs );

  AnalystChecks::FitPeakOptions fit_options;
  fit_options.energy = 279.15;
  const AnalystChecks::FitPeakStatus fit = AnalystChecks::fit_user_peak( fit_options, m_interspec );
  BOOST_REQUIRE( fit.significant && fit.fitPeak );
  const double fit_fwhm = fit.fitPeak->fwhm();

  AnalystChecks::EditAnalysisPeakOptions edit_options;
  edit_options.energy = fit.fitPeak->mean();
  edit_options.fwhm = 2.5 * fit_fwhm;
  const AnalystChecks::EditAnalysisPeakStatus edit = AnalystChecks::edit_analysis_peak( edit_options, m_interspec );
  BOOST_REQUIRE( edit.success && edit.refitPerformed && edit.modifiedPeak.has_value() );
  const double edit_fwhm = (*edit.modifiedPeak)->fwhm();
  BOOST_TEST_MESSAGE( "279 keV FWHM: fit " << fit_fwhm << ", after setting " << 2.5*fit_fwhm << " and refitting "
                      << edit_fwhm );
  BOOST_CHECK_CLOSE( edit_fwhm, fit_fwhm, 5.0 );
  BOOST_CHECK( meas->peakFitDetPrefs()->m_det_type == PeakFitUtils::CoarseResolutionType::Unknown );
}//test_edit_peak_refit_classifies_unknown_det_type


// A candidate peak near a strong line's backscatter peak, when a weaker (here spurious) peak matches
//  its energy even better, is judged against the parent that could have produced it.  From the NSDD
//  January 2025 drill: Pb-203 behind ~3 cm Pb on NaI, where add-peaks-for-source fits a 5-sigma
//  "279 keV" peak (transmission ~4E-7, so not real), and 190 keV is the 681 keV line's backscatter
//  peak (E_bs = 185.8 keV).
BOOST_FIXTURE_TEST_CASE( test_compton_candidate_uses_plausible_parent, InterSpecTestFixture )
{
  load_analyst_test_spectrum( m_interspec, "NSDD_2025Jan_Q4_Pb203_NaI.CHN", "NSDD_2025Jan_Q4_Pb203_NaI_Background.CHN" );

  AnalystChecks::FitPeaksForNuclideOptions fit_options;
  fit_options.sources = { "Pb203" };
  const AnalystChecks::FitPeaksForNuclideStatus fit_status = AnalystChecks::fit_peaks_for_nuclides( fit_options, m_interspec );
  BOOST_REQUIRE( !fit_status.fitPeaks.empty() );

  AnalystChecks::ComptonPeakCheckOptions options;
  options.energy = 190.0;
  const AnalystChecks::ComptonPeakCheckStatus result = AnalystChecks::compton_peak_check( options, m_interspec );

  BOOST_CHECK( !result.reason.empty() );
  BOOST_TEST_MESSAGE( "Compton 190 keV (Q4 NaI): " << AnalystChecks::to_string(result.type) << ", "
                      << AnalystChecks::to_string(result.confidence) << ", noCandidate=" << result.noCandidatePeak
                      << ", parent=" << (result.parentInfo ? result.parentInfo->parentEnergy : -1.0)
                      << " - " << result.reason );

  BOOST_REQUIRE( !result.kinematicParents.empty() );
  BOOST_CHECK_SMALL( result.kinematicParents.front().parentEnergy - 680.5, 5.0 );

  // The verdict is about the 681 keV line, not the spurious 279 keV peak the candidate outweighs
  BOOST_REQUIRE_MESSAGE( !result.noCandidatePeak, "Expected a fitted candidate peak near 190 keV" );
  BOOST_REQUIRE( result.parentInfo.has_value() );
  BOOST_CHECK_SMALL( result.parentInfo->parentEnergy - 680.5, 5.0 );
  BOOST_CHECK( result.type != AnalystChecks::ComptonScatterType::None );
  BOOST_CHECK( result.confidence != AnalystChecks::ComptonScatterConfidence::No );
  BOOST_CHECK( !SpecUtils::icontains( result.reason, "larger than its kinematic parent" ) );

  // A verdict below VeryLikely names the criteria that held it there
  if( result.confidence != AnalystChecks::ComptonScatterConfidence::VeryLikely )
    BOOST_CHECK_MESSAGE( SpecUtils::icontains( result.reason, "rather than VeryLikely because of:" ), result.reason );
}//test_compton_candidate_uses_plausible_parent


// A real line at twice a line's energy is not that line's random sum, and must not be taken as a
//  self-sum peak when measuring the pile-up rate: Eu-152 has a real 688.67 keV line at 2 x 344.28 keV.
BOOST_FIXTURE_TEST_CASE( test_sum_check_real_line_at_twice_energy, InterSpecTestFixture )
{
  const string path = SpecUtils::append_path( g_test_file_dir,
                          "../analysis_tests/AEGIS_Eu152_surface_contamination.n42_20230622T113239.276178.n42" );
  BOOST_REQUIRE_MESSAGE( SpecUtils::is_file(path), "Missing test file " << path );
  shared_ptr<SpecMeas> meas = make_shared<SpecMeas>();
  BOOST_REQUIRE( meas->load_file( path, SpecUtils::ParserType::Auto, path ) );
  BOOST_REQUIRE( !meas->sample_numbers().empty() );
  m_interspec->setSpectrum( meas, meas->displayedSampleNumbers().empty() ? set<int>{ *meas->sample_numbers().begin() }
                                                                          : meas->displayedSampleNumbers(),
                            SpecUtils::SpectrumType::Foreground, {} );
  Wt::WApplication::instance()->processEvents();

  AnalystChecks::FitPeaksForNuclideOptions fit_options;
  fit_options.sources = { "Eu152" };
  AnalystChecks::fit_peaks_for_nuclides( fit_options, m_interspec );

  AnalystChecks::SumPeakCheckOptions options;
  options.energy = 688.67;
  const AnalystChecks::SumPeakCheckStatus result = AnalystChecks::sum_peak_check( options, m_interspec );
  if( result.sumPeakInfo )
  {
    BOOST_TEST_MESSAGE( "Sum 688.67 keV (Eu152): " << AnalystChecks::to_string(result.sumPeakInfo->sumType)
                        << " - " << result.sumPeakInfo->reason );
    BOOST_CHECK_MESSAGE( result.sumPeakInfo->sumType != AnalystChecks::SumPeakType::RandomSum,
                         "The real Eu152 688.67 keV line was called a random sum: " << result.sumPeakInfo->reason );
  }

  // Whatever tau is, it is not "measured" from 688.67 = 2 x 344.28, so not above the dead-time bound
  const shared_ptr<const SpecUtils::Measurement> spec = m_interspec->displayedHistogram( SpecUtils::SpectrumType::Foreground );
  BOOST_REQUIRE( spec );
  if( result.pileupTau && !result.pileupTauIsUpperBound
      && (spec->real_time() > spec->live_time()) && (spec->gamma_count_sum() > 0.0) )
  {
    BOOST_TEST_MESSAGE( "tau = " << *result.pileupTau << " (" << result.pileupTauSource << ")" );
    BOOST_CHECK_LE( *result.pileupTau, (spec->real_time() - spec->live_time()) / spec->gamma_count_sum() );
    BOOST_CHECK( !SpecUtils::icontains( result.pileupTauSource, "2 x 344" ) );
  }
}//test_sum_check_real_line_at_twice_energy


// Reference lines come back from a saved state as they were: with their shielding (which may be a chemical formula), and
//  their color; and a set of lines that can not be restored doesnt take the others with it.
BOOST_FIXTURE_TEST_CASE( test_ref_lines_state_round_trip, InterSpecTestFixture )
{
  ReferencePhotopeakDisplay * const ref_lines = m_interspec->referenceLinesWidget();
  BOOST_REQUIRE( ref_lines );
  ref_lines->clearAllLines();
  ref_lines->setNuclideAndAge( "Eu152", "" );
  ref_lines->persistCurentLines();
  ref_lines->setNuclideAndAge( "Co60", "" );
  ref_lines->persistCurentLines();
  ref_lines->setNuclideAndAge( "Cs137", "" );
  ref_lines->setShieldingMaterialAndThickness( "C0.5H0.2Ni0.6 d=1.2", "1 cm" );
  Wt::WColor session_color( "#123456" );
  ref_lines->setCurrentColor( session_color );
  BOOST_REQUIRE( ref_lines->currentlyShowingNuclide().m_input.m_shielding_att );
  const double trans = ref_lines->currentlyShowingNuclide().m_input.m_shielding_att( 661.7f );
  BOOST_REQUIRE( (trans > 0.0) && (trans < 0.99) );

  string xml;
  ref_lines->serialize( xml );
  ref_lines->clearAllLines();

  // As if saved in another session, with a color not seen in this one, and a persisted source this version doesnt know
  const Wt::WColor saved_color( 1, 200, 30 );
  BOOST_REQUIRE( SpecUtils::icontains( xml, session_color.cssText(false) ) && SpecUtils::icontains( xml, "Eu152" ) );
  SpecUtils::ireplace_all( xml, session_color.cssText(false).c_str(), saved_color.cssText(false).c_str() );
  string removed_material_xml = xml;
  SpecUtils::ireplace_all( xml, "Eu152", "NotASource" );
  ref_lines->deSerialize( xml );

  const RefLineInput &restored = ref_lines->currentlyShowingNuclide().m_input;
  BOOST_CHECK( ref_lines->currentlyShowingNuclide().m_validity == ReferenceLineInfo::InputValidity::Valid );
  BOOST_CHECK_EQUAL( restored.m_input_txt, "Cs137" );
  BOOST_CHECK_EQUAL( restored.m_shielding_name, "C0.5H0.2Ni0.6 d=1.2" );
  BOOST_REQUIRE( restored.m_shielding_att );
  BOOST_CHECK_CLOSE( restored.m_shielding_att( 661.7f ), trans, 1.0E-3 );
  BOOST_CHECK_EQUAL( restored.m_color.cssText(false), saved_color.cssText(false) );
  BOOST_REQUIRE_EQUAL( ref_lines->persistedNuclides().size(), 1u );
  BOOST_CHECK_EQUAL( ref_lines->persistedNuclides()[0].m_input.m_input_txt, "Co60" );

  // The shielding of the current source is a material that has since been removed.  Released versions only wrote its name
  //  to the state, so then neither the source, nor the shielding, can be restored, but the other sources are still shown.
  SpecUtils::ireplace_all( removed_material_xml, "C0.5H0.2Ni0.6 d=1.2", "My removed steel" );
  const string def_close_tag = "</MaterialDefinition>";
  const size_t def_start = removed_material_xml.find( "<MaterialDefinition" );
  const size_t def_end = removed_material_xml.find( def_close_tag );
  BOOST_REQUIRE( (def_start != string::npos) && (def_end != string::npos) );
  removed_material_xml.erase( def_start, def_end + def_close_tag.size() - def_start );

  Wt::WPushButton *clear_btn = nullptr;
  const std::function<void(Wt::WWidget *)> find_clear = [&]( Wt::WWidget *w ){
    Wt::WPushButton * const button = dynamic_cast<Wt::WPushButton *>( w );
    if( button && ((button->text().key() == "Clear") || (button->text().key() == "ClearAll")) )
      clear_btn = button;
    for( Wt::WWidget * const child : w->children() )
      find_clear( child );
  };
  find_clear( ref_lines );
  BOOST_REQUIRE( clear_btn );

  const shared_ptr<size_t> num_displayed = make_shared<size_t>( 0 );  //signal is emitted after the lines are drawn
  ref_lines->displayingNuclide().connect( ref_lines, [num_displayed](){ ++(*num_displayed); } );

  for( const char *prev_material : { "", "Fe (iron)" } )
  {
    ref_lines->clearAllLines();
    ref_lines->setShieldingMaterialAndThickness( prev_material, "1 cm" );
    *num_displayed = 0;
    string state = removed_material_xml;
    ref_lines->deSerialize( state );
    BOOST_CHECK_EQUAL( *num_displayed, 1u );
    BOOST_REQUIRE_EQUAL( ref_lines->persistedNuclides().size(), 2u );
    BOOST_CHECK_EQUAL( ref_lines->persistedNuclides()[0].m_input.m_input_txt, "Eu152" );
    BOOST_CHECK_EQUAL( ref_lines->persistedNuclides()[1].m_input.m_input_txt, "Co60" );
    BOOST_CHECK( ref_lines->currentlyShowingNuclide().m_validity != ReferenceLineInfo::InputValidity::Valid );
    BOOST_CHECK( !ref_lines->shieldingSelect()->currentMaterial() );
    BOOST_CHECK( clear_btn->isEnabled() );
  }//for( shielding before loading the state )
}//test_ref_lines_state_round_trip


// The CSV file of fission-product lines: their name has a comma in it.
BOOST_FIXTURE_TEST_CASE( test_ref_lines_csv_of_fission_source, InterSpecTestFixture )
{
  ReferencePhotopeakDisplay * const ref_lines = m_interspec->referenceLinesWidget();
  BOOST_REQUIRE( ref_lines );

  Wt::WResource *csv = nullptr;
  const std::function<void(Wt::WWidget *)> find_csv = [&]( Wt::WWidget *w ){
    const Wt::WPushButton * const button = dynamic_cast<const Wt::WPushButton *>( w );
    if( button && button->link().resource() )
      csv = button->link().resource().get();
    for( Wt::WWidget * const child : w->children() )
      find_csv( child );
  };
  find_csv( ref_lines );
  BOOST_REQUIRE( csv );

  ref_lines->clearAllLines();
  ref_lines->setNuclideAndAge( "Fission U235 Thermal, 1d buildup", "" );
  BOOST_REQUIRE( ref_lines->currentlyShowingNuclide().m_source_type == ReferenceLineInfo::SourceType::FissionRefLines );

  std::stringstream strm;
  csv->write( strm );
  const string contents = strm.str();
  BOOST_CHECK_MESSAGE( SpecUtils::istarts_with( contents, "FissionProductLines,\"Fission U235 Thermal, 1d buildup\"\r\nTimeAfterFission," ),
                       "CSV starts with '" << contents.substr( 0, 120 ) << "'" );
  BOOST_CHECK( SpecUtils::icontains( contents, "\r\nEnergy (keV),Rel. Yield,Parent" ) );
}//test_ref_lines_csv_of_fission_source


// The associated nuclides are read in another thread the first time, and shown once that is done; the lines may have
//  changed, or the tool been closed, by then (loading a state does this, when the tool tabs are hidden).
BOOST_FIXTURE_TEST_CASE( test_ref_lines_change_before_nuc_info_loaded, InterSpecTestFixture )
{
  // Lets the session run what other threads post to it, until the nuclide information is loaded.
  const auto let_nuc_info_load = [this](){
    for( size_t i = 0, nloaded = 0; (i < 600) && (nloaded < 10); ++i )
    {
      m_update_lock.reset();
      m_env->endRequest();
      std::this_thread::sleep_for( std::chrono::milliseconds(50) );
      m_env->startRequest();
      m_update_lock.reset( new Wt::WApplication::UpdateLock( m_app ) );
      nloaded += (MoreNuclideInfo::more_nuc_info_db_status() == MoreNuclideInfo::InfoStatus::Inited);
    }
    BOOST_REQUIRE( MoreNuclideInfo::more_nuc_info_db_status() == MoreNuclideInfo::InfoStatus::Inited );
  };//let_nuc_info_load(...)

  const std::function<size_t(Wt::WWidget *)> num_assoc_lists = [&num_assoc_lists]( Wt::WWidget *w ) -> size_t {
    const Wt::WText * const text = dynamic_cast<const Wt::WText *>( w );
    size_t answer = (text && (text->text().key() == "rpd-assoc-nucs")) ? 1 : 0;
    for( Wt::WWidget * const child : w->children() )
      answer += num_assoc_lists( child );
    return answer;
  };//num_assoc_lists(...)

  ReferencePhotopeakDisplay *ref_lines = m_interspec->referenceLinesWidget();
  BOOST_REQUIRE( ref_lines );
  BOOST_REQUIRE( MoreNuclideInfo::MoreNucInfoDb::instance() );
  let_nuc_info_load();

  MoreNuclideInfo::MoreNucInfoDb::remove_global_instance();  //as when InterSpec starts
  ref_lines->setNuclideAndAge( "Co60", "" );
  ref_lines->setNuclideAndAge( "U235", "" );
  string xml;
  ref_lines->serialize( xml );
  let_nuc_info_load();
  BOOST_CHECK_EQUAL( num_assoc_lists( ref_lines ), 1u );

  // Without lines, hiding the tool tabs deletes the tool
  ref_lines->clearAllLines();
  m_interspec->setToolTabsVisible( false );
  Wt::WApplication::instance()->processEvents();
  BOOST_REQUIRE( !m_interspec->referenceLinesWidget() );

  MoreNuclideInfo::MoreNucInfoDb::remove_global_instance();
  m_interspec->showGammaLinesWindow();
  ref_lines = m_interspec->referenceLinesWidget();
  BOOST_REQUIRE( ref_lines );
  ref_lines->deSerialize( xml );
  BOOST_CHECK_EQUAL( ref_lines->currentlyShowingNuclide().m_input.m_input_txt, "U235" );
  m_interspec->closeGammaLinesWindow();
  BOOST_REQUIRE( !m_interspec->referenceLinesWidget() );
  let_nuc_info_load();
}//test_ref_lines_change_before_nuc_info_loaded


// Peaks the LLM tools add get a color per source, the way showing reference lines for each source in
//  turn would: new sources in one call each get their own color, peaks of a source whose reference
//  lines are showing take the lines' color, and other sources avoid that color.
BOOST_FIXTURE_TEST_CASE( test_added_peaks_colored_per_source, InterSpecTestFixture )
{
  load_analyst_test_spectrum( m_interspec, "Ba133_Cs137_RandomSummingOnly.n42" );

  ReferencePhotopeakDisplay * const ref_lines = m_interspec->referenceLinesWidget();
  BOOST_REQUIRE( ref_lines );
  const shared_ptr<PeakModel> pmodel = m_interspec->peakModel();
  BOOST_REQUIRE( pmodel );

  const auto same_rgb = []( const Wt::WColor &lhs, const Wt::WColor &rhs ) -> bool {
    return (lhs.red() == rhs.red()) && (lhs.green() == rhs.green()) && (lhs.blue() == rhs.blue());
  };

  // The distinct colors of the analysis peaks of each source
  const auto source_colors = [&]() -> map<string,vector<Wt::WColor>> {
    map<string,vector<Wt::WColor>> answer;
    const shared_ptr<const deque<shared_ptr<const PeakDef>>> peaks = pmodel->peaks();
    for( size_t i = 0; peaks && (i < peaks->size()); ++i )
    {
      const shared_ptr<const PeakDef> &p = (*peaks)[i];
      if( p->sourceName().empty() )
        continue;
      vector<Wt::WColor> &colors = answer[p->sourceName()];
      const Wt::WColor &c = p->lineColor();
      if( std::none_of( begin(colors), end(colors), [&]( const Wt::WColor &o ){ return same_rgb(c, o) && (c.isDefault() == o.isDefault()); } ) )
        colors.push_back( c );
    }
    return answer;
  };

  // Each source has exactly one, non-default, color, which no other source shares.
  const auto check_one_color_per_source = [&]( const map<string,vector<Wt::WColor>> &colors ) {
    for( const auto &src_colors : colors )
    {
      BOOST_REQUIRE_MESSAGE( src_colors.second.size() == 1, src_colors.first << " has "
                             << src_colors.second.size() << " colors" );
      BOOST_CHECK_MESSAGE( !src_colors.second[0].isDefault(), src_colors.first << " has no color" );
      for( const auto &other : colors )
      {
        BOOST_CHECK_MESSAGE( (other.first == src_colors.first) || !same_rgb( other.second[0], src_colors.second[0] ),
                             src_colors.first << " and " << other.first << " have the same color, "
                             << src_colors.second[0].cssText() );
      }
    }//for( const auto &src_colors : colors )
  };

  // Show Co60 reference lines; peaks of other sources mustnt take their color.
  ref_lines->setNuclideAndAge( "Co60", "" );
  const Wt::WColor co60_color = ref_lines->currentlyShowingNuclide().m_input.m_color;
  BOOST_REQUIRE( !co60_color.isDefault() );

  // Two new sources in one call get two colors
  AnalystChecks::FitPeaksForNuclideOptions fit_options;
  fit_options.sources = { "Ba133", "Cs137" };
  BOOST_REQUIRE( !AnalystChecks::fit_peaks_for_nuclides( fit_options, m_interspec ).fitPeaks.empty() );

  map<string,vector<Wt::WColor>> colors = source_colors();
  BOOST_REQUIRE( colors.count("Ba133") && colors.count("Cs137") );
  check_one_color_per_source( colors );
  for( const auto &src_colors : colors )
    BOOST_CHECK_MESSAGE( !same_rgb( src_colors.second[0], co60_color ), src_colors.first << " took the Co60 lines' color" );
  const Wt::WColor ba133_color = colors["Ba133"][0];

  // Reference lines then shown for a source take the color of its peaks
  ref_lines->setNuclideAndAge( "Cs137", "" );
  BOOST_CHECK( same_rgb( ref_lines->currentlyShowingNuclide().m_input.m_color, colors["Cs137"][0] ) );

  // Peaks of a source whose reference lines are showing take the lines' color (with the color cache
  //  for the source cleared, so the color can only come from the lines)
  pmodel->removeAllPeaks();
  Wt::WColor cs137_line_color( "#123456" );
  ref_lines->setCurrentColor( cs137_line_color );
  ref_lines->updateColorCacheForSource( "Cs137", Wt::WColor() );
  BOOST_REQUIRE( !AnalystChecks::fit_peaks_for_nuclides( fit_options, m_interspec ).fitPeaks.empty() );
  colors = source_colors();
  BOOST_REQUIRE( colors.count("Ba133") && colors.count("Cs137") );
  check_one_color_per_source( colors );
  BOOST_CHECK( same_rgb( colors["Cs137"][0], cs137_line_color ) );
  BOOST_CHECK( same_rgb( colors["Ba133"][0], ba133_color ) );  // remembered from before

  // Two sources new to this session, in one explicit ROI, get two colors
  pmodel->removeAllPeaks();
  AnalystChecks::FitPeakOptions roi_options;
  roi_options.explicitRoi = AnalystChecks::FitPeakOptions::ExplicitRoi{};
  roi_options.explicitRoi->energies = { 276.40, 302.85 };
  roi_options.explicitRoi->sources = { "Eu152", "Pb212" };
  roi_options.energy = 276.40;
  BOOST_REQUIRE_NO_THROW( AnalystChecks::fit_user_peak( roi_options, m_interspec ) );
  colors = source_colors();
  BOOST_REQUIRE( colors.count("Eu152") && colors.count("Pb212") );
  check_one_color_per_source( colors );
  BOOST_CHECK( !same_rgb( colors["Pb212"][0], cs137_line_color ) );
  const Wt::WColor eu152_color = colors["Eu152"][0];

  // Changing a lone peak's source gives it the color of the new source's other peaks...
  AnalystChecks::EditAnalysisPeakOptions edit_options;
  edit_options.energy = 302.85;
  edit_options.source = "Eu152";
  BOOST_REQUIRE( AnalystChecks::edit_analysis_peak( edit_options, m_interspec ).success );
  colors = source_colors();
  BOOST_REQUIRE( colors.count("Eu152") && !colors.count("Pb212") );
  BOOST_CHECK_EQUAL( colors["Eu152"].size(), 1u );
  BOOST_CHECK( same_rgb( colors["Eu152"][0], eu152_color ) );

  // ... but a peak keeps its own color - one differing from the other peaks of its old source ...
  const Wt::WColor own_color( "#654321" );
  edit_options.source.reset();
  edit_options.color = own_color.cssText();
  BOOST_REQUIRE( AnalystChecks::edit_analysis_peak( edit_options, m_interspec ).success );
  edit_options.color.reset();
  edit_options.source = "Pb212";
  BOOST_REQUIRE( AnalystChecks::edit_analysis_peak( edit_options, m_interspec ).success );
  colors = source_colors();
  BOOST_REQUIRE( colors.count("Pb212") );
  BOOST_CHECK( same_rgb( colors["Pb212"][0], own_color ) );

  // ... while a lone peak's color is taken as its source's, so it gets a color for the new source.
  edit_options.source = "Ba133";
  BOOST_REQUIRE( AnalystChecks::edit_analysis_peak( edit_options, m_interspec ).success );
  colors = source_colors();
  BOOST_REQUIRE( colors.count("Ba133") && !colors.count("Pb212") );
  check_one_color_per_source( colors );
  BOOST_CHECK( !same_rgb( colors["Ba133"][0], own_color ) );

  // Without a reference lines widget, sources still get their own colors.  The lines must be cleared
  //  first, or hiding the tool tabs moves the widget into its own window, rather than deleting it.
  ref_lines->clearAllLines();
  m_interspec->setToolTabsVisible( false );
  Wt::WApplication::instance()->processEvents();
  BOOST_REQUIRE( !m_interspec->referenceLinesWidget() );
  pmodel->removeAllPeaks();
  BOOST_REQUIRE( !AnalystChecks::fit_peaks_for_nuclides( fit_options, m_interspec ).fitPeaks.empty() );
  colors = source_colors();
  BOOST_REQUIRE( colors.count("Ba133") && colors.count("Cs137") );
  check_one_color_per_source( colors );
}//test_added_peaks_colored_per_source


// Fitting the peaks of a source can take minutes, so it is stopped if the session ends, or closing InterSpec would wait for it.
BOOST_FIXTURE_TEST_CASE( test_source_peak_fit_can_be_stopped, InterSpecTestFixture )
{
  load_analyst_test_spectrum( m_interspec, "Ba133_Cs137_RandomSummingOnly.n42" );

  AnalystChecks::FitPeaksForNuclideOptions fit_options;
  fit_options.sources = { "Ba133" };
  fit_options.doNotAddPeaksToUserSession = true;
  BOOST_REQUIRE( !AnalystChecks::fit_peaks_for_nuclides( fit_options, m_interspec ).fitPeaks.empty() );

  // This is done when the session ends
  m_interspec->measurment( SpecUtils::SpectrumType::Foreground )->cancel_in_progress_peak_search();
  BOOST_CHECK_THROW( AnalystChecks::fit_peaks_for_nuclides( fit_options, m_interspec ), std::exception );
}//test_source_peak_fit_can_be_stopped


/** Lets a test enter text as the user does, and see what is shown. */
struct RefLinesAccess : public ReferencePhotopeakDisplay
{
  static void enter_nuclide( ReferencePhotopeakDisplay &display, const string &text )
  {
    Wt::WLineEdit * const edit = display.*(&RefLinesAccess::m_nuclideEdit);
    edit->setText( Wt::WString::fromUTF8(text) );
    edit->changed().emit();
  }

  static void enter_age( ReferencePhotopeakDisplay &display, const string &text )
  {
    Wt::WLineEdit * const edit = display.*(&RefLinesAccess::m_ageEdit);
    edit->setText( Wt::WString::fromUTF8(text) );
    edit->changed().emit();
  }

  static void enter_shielding_thickness( ReferencePhotopeakDisplay &display, const string &text )
  {
    Wt::WLineEdit * const edit = (display.*(&RefLinesAccess::m_shieldingSelect))->thicknessEdit();
    edit->setText( Wt::WString::fromUTF8(text) );
    edit->changed().emit();
  }

  static string age( const ReferencePhotopeakDisplay &display ){ return (display.*(&RefLinesAccess::m_ageEdit))->text().toUTF8(); }

  static string clear_button_key( const ReferencePhotopeakDisplay &display ){ return (display.*(&RefLinesAccess::m_clearLines))->text().key(); }
};//struct RefLinesAccess


// The button to clear the lines has another text on phones than on desktops, whatever was done before.
BOOST_AUTO_TEST_CASE( test_ref_lines_clear_button_text )
{
  for( const bool phone : { false, true } )
  {
    BOOST_TEST_CONTEXT( (phone ? "Phone" : "Desktop") )
    {
      InterSpecTestFixture fixture( phone );
      BOOST_REQUIRE_EQUAL( fixture.m_interspec->isPhone(), phone );
      if( !fixture.m_interspec->referenceLinesWidget() )
        fixture.m_interspec->showGammaLinesWindow();
      ReferencePhotopeakDisplay * const ref_lines = fixture.m_interspec->referenceLinesWidget();
      BOOST_REQUIRE( ref_lines );

      const string one = phone ? "Remove" : "Clear", all = phone ? "RemoveAll" : "ClearAll";
      BOOST_CHECK_EQUAL( RefLinesAccess::clear_button_key( *ref_lines ), one );
      ref_lines->setNuclideAndAge( "Cs137", "" );
      BOOST_CHECK_EQUAL( RefLinesAccess::clear_button_key( *ref_lines ), one );
      ref_lines->clearAllLines();
      BOOST_CHECK_EQUAL( RefLinesAccess::clear_button_key( *ref_lines ), one );

      ref_lines->setNuclideAndAge( "Cs137", "" );
      ref_lines->persistCurentLines();
      BOOST_CHECK_EQUAL( RefLinesAccess::clear_button_key( *ref_lines ), all );
      ref_lines->clearAllLines();
      BOOST_CHECK_EQUAL( RefLinesAccess::clear_button_key( *ref_lines ), one );
    }//BOOST_TEST_CONTEXT
  }//for( const bool phone : { false, true } )
}//test_ref_lines_clear_button_text


// While the thickness of the shielding is blank, or not finished, the lines are shown without shielding, so it must also be
//  possible to save them, and to show or hide the tool tabs, which moves the lines to another widget.
BOOST_FIXTURE_TEST_CASE( test_ref_lines_state_with_incomplete_shielding, InterSpecTestFixture )
{
  for( const char *thickness : { "", "1 c" } )
  {
    BOOST_TEST_CONTEXT( "Thickness '" << thickness << "'" )
    {
      m_interspec->setToolTabsVisible( true );
      ReferencePhotopeakDisplay *ref_lines = m_interspec->referenceLinesWidget();
      BOOST_REQUIRE( ref_lines );
      ref_lines->clearAllLines();
      ref_lines->setNuclideAndAge( "Co60", "" );
      ref_lines->persistCurentLines();
      ref_lines->setNuclideAndAge( "Cs137", "" );
      ref_lines->setShieldingMaterialAndThickness( "Fe (iron)", "1 cm" );
      BOOST_REQUIRE( ref_lines->currentlyShowingNuclide().m_input.m_shielding_att );

      BOOST_REQUIRE_NO_THROW( RefLinesAccess::enter_shielding_thickness( *ref_lines, thickness ) );
      BOOST_CHECK( ref_lines->currentlyShowingNuclide().m_validity == ReferenceLineInfo::InputValidity::Valid );
      BOOST_CHECK( !ref_lines->currentlyShowingNuclide().m_input.m_shielding_att );

      string xml;
      BOOST_CHECK_NO_THROW( ref_lines->serialize( xml ) );
      if( !xml.empty() )
      {
        BOOST_CHECK_NO_THROW( ref_lines->deSerialize( xml ) );
        BOOST_CHECK_EQUAL( ref_lines->currentlyShowingNuclide().m_input.m_input_txt, "Cs137" );
        BOOST_CHECK_EQUAL( ref_lines->persistedNuclides().size(), 1u );
      }

      BOOST_CHECK_NO_THROW( m_interspec->setToolTabsVisible( false ) );
      Wt::WApplication::instance()->processEvents();
      BOOST_CHECK( !m_interspec->toolTabsVisible() );
      ref_lines = m_interspec->referenceLinesWidget();
      BOOST_REQUIRE( ref_lines );
      BOOST_CHECK_EQUAL( ref_lines->currentlyShowingNuclide().m_input.m_input_txt, "Cs137" );
      BOOST_CHECK_EQUAL( ref_lines->persistedNuclides().size(), 1u );
    }//BOOST_TEST_CONTEXT
  }//for( loop over thicknesses )

  // Undo back to when the thickness was not finished
  vector<string> messages;
  m_interspec->messageLogged().connect( [&messages]( const Wt::WString &msg, int ){ messages.push_back( msg.toUTF8() ); } );
  UndoRedoManager * const undo = m_interspec->undoRedoManager();
  ReferencePhotopeakDisplay * const ref_lines = m_interspec->referenceLinesWidget();
  BOOST_REQUIRE( undo && ref_lines );
  ref_lines->setShieldingMaterialAndThickness( "Fe (iron)", "1 cm" );
  RefLinesAccess::enter_shielding_thickness( *ref_lines, "1 c" );
  RefLinesAccess::enter_shielding_thickness( *ref_lines, "2 cm" );
  BOOST_REQUIRE( ref_lines->currentlyShowingNuclide().m_input.m_shielding_att );
  undo->executeUndo();
  BOOST_CHECK( !ref_lines->currentlyShowingNuclide().m_input.m_shielding_att );
  const Wt::WLineEdit * const thickness = ref_lines->shieldingSelect()->thicknessEdit();
  BOOST_CHECK_EQUAL( thickness->text().toUTF8(), "" );
  for( size_t i = 0; (i < 3) && (thickness->text() != "1 cm"); ++i )
    undo->executeUndo();
  BOOST_CHECK_EQUAL( thickness->text().toUTF8(), "1 cm" );
  BOOST_CHECK( ref_lines->currentlyShowingNuclide().m_input.m_shielding_att );
  BOOST_CHECK_MESSAGE( messages.empty(), messages[0] );
}//test_ref_lines_state_with_incomplete_shielding


// A source starts with its own default age, not with the one of the source before it; but an age the user entered for it stays.
BOOST_FIXTURE_TEST_CASE( test_ref_lines_age_of_nuclide_mixture, InterSpecTestFixture )
{
  ReferencePhotopeakDisplay * const ref_lines = m_interspec->referenceLinesWidget();
  BOOST_REQUIRE( ref_lines );
  ref_lines->clearAllLines();

  const auto age_in_years = [ref_lines]() -> double {
    if( ref_lines->currentlyShowingNuclide().m_validity != ReferenceLineInfo::InputValidity::Valid )
      return -1.0;  //no lines are shown
    return PhysicalUnits::stringToTimeDuration( ref_lines->currentlyShowingNuclide().m_input.m_age ) / PhysicalUnits::year;
  };

  RefLinesAccess::enter_nuclide( *ref_lines, "Pu low burnup" );
  BOOST_REQUIRE( ref_lines->currentlyShowingNuclide().m_source_type == ReferenceLineInfo::SourceType::NuclideMixture );
  BOOST_CHECK_CLOSE( age_in_years(), 20.0, 0.1 );  //its "default-age"

  for( const char *previous : { "Mo99", "Fission U235 Thermal, 1d buildup", "U238", "Cs137", "Pb", "background", "Pu high burnup" } )
  {
    BOOST_TEST_CONTEXT( "Previous source " << previous )
    {
      RefLinesAccess::enter_nuclide( *ref_lines, previous );
      BOOST_REQUIRE( ref_lines->currentlyShowingNuclide().m_validity == ReferenceLineInfo::InputValidity::Valid );
      if( string(previous) == "Pu high burnup" )
      {
        RefLinesAccess::enter_age( *ref_lines, "3 y" );
        BOOST_CHECK_CLOSE( age_in_years(), 3.0, 0.1 );
      }

      RefLinesAccess::enter_nuclide( *ref_lines, "Pu low burnup" );
      BOOST_CHECK_CLOSE( age_in_years(), 20.0, 0.1 );
    }//BOOST_TEST_CONTEXT
  }//for( loop over previous sources )

  // The age of the user stays, also if the same name is entered again, as for nuclides
  RefLinesAccess::enter_age( *ref_lines, "5 y" );
  BOOST_CHECK_CLOSE( age_in_years(), 5.0, 0.1 );
  RefLinesAccess::enter_nuclide( *ref_lines, "Pu low burnup" );
  BOOST_CHECK_CLOSE( age_in_years(), 5.0, 0.1 );

  // And the other tools can say what age to use
  ref_lines->setNuclideAndAge( "Mo99", "" );
  ref_lines->setNuclideAndAge( "Pu low burnup", "7 y" );
  BOOST_CHECK_CLOSE( age_in_years(), 7.0, 0.1 );
}//test_ref_lines_age_of_nuclide_mixture


BOOST_AUTO_TEST_CASE( test_characteristic_gammas_of_unknown_element )
{
  set_data_dir();

  BOOST_CHECK( !AnalystChecks::get_characteristic_gammas( "Pb xray" ).empty() );

  // These used to dereference a null element
  for( const char * const name : { "iron xrays", "Foo x-ray", "Foo" } )
    BOOST_CHECK_THROW( AnalystChecks::get_characteristic_gammas( name ), std::exception );
}//test_characteristic_gammas_of_unknown_element


namespace
{
  /** Loads one of the "Common_Field_Nuclides" reference spectra, given as "<detector>/<file name>". */
  void load_reference_spectrum( InterSpec * const interspec, const string &name, const SpecUtils::SpectrumType type )
  {
    const string path = SpecUtils::append_path( InterSpec::staticDataDirectory(),
                                                "reference_spectra/Common_Field_Nuclides/" + name );
    const shared_ptr<SpecMeas> meas = make_shared<SpecMeas>();
    BOOST_REQUIRE_MESSAGE( meas->load_file( path, SpecUtils::ParserType::Auto, path ), "Could not load " << path );
    BOOST_REQUIRE( !meas->sample_numbers().empty() );
    interspec->setSpectrum( meas, { *meas->sample_numbers().begin() }, type, {} );
    Wt::WApplication::instance()->processEvents();
  }//load_reference_spectrum(...)


  AnalystChecks::EditAnalysisPeakStatus edit_peak( InterSpec * const interspec, const double energy,
                                      const std::function<void(AnalystChecks::EditAnalysisPeakOptions &)> &set_options,
                                      const SpecUtils::SpectrumType type = SpecUtils::SpectrumType::Foreground )
  {
    AnalystChecks::EditAnalysisPeakOptions options;
    options.energy = energy;
    options.specType = type;
    set_options( options );
    return AnalystChecks::edit_analysis_peak( options, interspec );
  }//edit_peak(...)
}//namespace


// Editing a peak of the background, or secondary, spectrum used to change the foreground's peak instead.
BOOST_FIXTURE_TEST_CASE( test_edit_peak_of_background_and_secondary, InterSpecTestFixture )
{
  using SpecUtils::SpectrumType;
  typedef AnalystChecks::EditAnalysisPeakOptions Options;
  typedef deque<shared_ptr<const PeakDef>> PeakDeque;

  load_reference_spectrum( m_interspec, "Detective X/Cs137_Unshielded.txt", SpectrumType::Foreground );
  load_reference_spectrum( m_interspec, "Detective X/background.txt", SpectrumType::Background );
  load_reference_spectrum( m_interspec, "Detective X/background.txt", SpectrumType::SecondForeground );

  const auto peaks_of = [this]( const SpectrumType type ) -> PeakDeque {
    const shared_ptr<const PeakDeque> peaks = m_interspec->peakModel()->peaks( type );
    return peaks ? *peaks : PeakDeque{};
  };

  const auto fit_peak = [this]( const double energy, const SpectrumType type ){
    AnalystChecks::FitPeakOptions options;
    options.energy = energy;
    options.specType = type;
    options.explicitRoi = AnalystChecks::FitPeakOptions::ExplicitRoi{};
    options.explicitRoi->energies = { energy };
    BOOST_REQUIRE_NO_THROW( AnalystChecks::fit_user_peak( options, m_interspec ) );
  };

  for( const SpectrumType type : { SpectrumType::Foreground, SpectrumType::Background, SpectrumType::SecondForeground } )
  {
    fit_peak( 1460.82, type );
    BOOST_REQUIRE_EQUAL( peaks_of( type ).size(), 1 );
  }

  for( const SpectrumType type : { SpectrumType::Background, SpectrumType::SecondForeground } )
  {
    const SpectrumType other_type = (type == SpectrumType::Background) ? SpectrumType::SecondForeground : SpectrumType::Background;
    const PeakDeque foreground_peaks = peaks_of( SpectrumType::Foreground ), other_peaks = peaks_of( other_type );
    const auto check_others_unchanged = [&](){
      BOOST_CHECK( peaks_of( SpectrumType::Foreground ) == foreground_peaks );
      BOOST_CHECK( peaks_of( other_type ) == other_peaks );
    };
    const double area = peaks_of( type ).front()->amplitude();

    AnalystChecks::EditAnalysisPeakStatus edit
                        = edit_peak( m_interspec, 1460.82, []( Options &opt ){ opt.userLabel = "potassium"; }, type );
    BOOST_CHECK_MESSAGE( edit.success, edit.message );
    BOOST_REQUIRE_EQUAL( peaks_of( type ).size(), 1 );
    BOOST_CHECK_EQUAL( peaks_of( type ).front()->userLabel(), "potassium" );
    check_others_unchanged();

    // The refit is to the peak's own spectrum
    edit = edit_peak( m_interspec, 1460.82, [area]( Options &opt ){ opt.amplitude = 3.0*area; opt.refit = false; }, type );
    BOOST_CHECK( edit.success );
    BOOST_REQUIRE_EQUAL( peaks_of( type ).size(), 1 );
    BOOST_CHECK_CLOSE( peaks_of( type ).front()->amplitude(), 3.0*area, 1.0E-6 );
    edit = edit_peak( m_interspec, 1460.82, []( Options &opt ){ opt.refit = true; }, type );
    BOOST_CHECK( edit.success && edit.refitPerformed );
    BOOST_REQUIRE_EQUAL( peaks_of( type ).size(), 1 );
    BOOST_CHECK_CLOSE( peaks_of( type ).front()->amplitude(), area, 5.0 );
    BOOST_CHECK_EQUAL( peaks_of( type ).front()->userLabel(), "potassium" );
    check_others_unchanged();

    // Merging, splitting, and deleting
    for( const double energy : { 609.31, 583.19 } )
      fit_peak( energy, type );
    BOOST_REQUIRE_EQUAL( peaks_of( type ).size(), 3 );

    const auto action = [&]( const double energy, const AnalystChecks::EditPeakStructuralAction act ){
      edit = edit_peak( m_interspec, energy, [act]( Options &opt ){ opt.structuralAction = act; }, type );
      BOOST_CHECK_MESSAGE( edit.success, edit.message );
      check_others_unchanged();
    };

    action( 609.31, AnalystChecks::EditPeakStructuralAction::MergeWithLeft );
    BOOST_REQUIRE( edit.modifiedPeak.has_value() );
    BOOST_CHECK_SMALL( (*edit.modifiedPeak)->mean() - 609.31, 1.0 );
    BOOST_CHECK_EQUAL( edit.peaksInRoi.size(), 2 );
    PeakDeque peaks = peaks_of( type );
    BOOST_REQUIRE_EQUAL( peaks.size(), 3 );
    BOOST_CHECK( std::is_sorted( begin(peaks), end(peaks), &PeakDef::lessThanByMeanShrdPtr ) );
    BOOST_CHECK( peaks[0]->continuum() == peaks[1]->continuum() );

    action( 583.19, AnalystChecks::EditPeakStructuralAction::SplitFromRoi );
    peaks = peaks_of( type );
    BOOST_REQUIRE_EQUAL( peaks.size(), 3 );
    BOOST_CHECK( peaks[0]->continuum() != peaks[1]->continuum() );

    action( 583.19, AnalystChecks::EditPeakStructuralAction::DeletePeak );
    peaks = peaks_of( type );
    BOOST_REQUIRE_EQUAL( peaks.size(), 2 );
    BOOST_CHECK_SMALL( peaks[0]->mean() - 609.31, 1.0 );
  }//for( const SpectrumType type : { SpectrumType::Background, SpectrumType::SecondForeground } )

  // A spectrum that is also displayed as the foreground shares its list of peaks with it, so the rows of
  //  the "Peak Manager" have to follow.
  const shared_ptr<PeakModel> pmodel = m_interspec->peakModel();
  int num_rows = pmodel->rowCount(), num_other_changes = 0;
  Wt::Signals::connection connections[] = {
    pmodel->rowsInserted().connect( [&num_rows]( const Wt::WModelIndex &, int first, int last ){ num_rows += 1 + last - first; } ),
    pmodel->rowsRemoved().connect( [&num_rows]( const Wt::WModelIndex &, int first, int last ){ num_rows -= 1 + last - first; } ),
    pmodel->backgroundPeaksChanged().connect( [&num_other_changes](){ num_other_changes += 1; } ),
    pmodel->secondaryPeaksChanged().connect( [&num_other_changes](){ num_other_changes += 1; } )
  };

  int num_sharing = 0;
  for( const SpectrumType type : { SpectrumType::Background, SpectrumType::SecondForeground } )
  {
    m_interspec->setSpectrum( m_interspec->measurment( SpectrumType::Foreground ),
                              m_interspec->displayedSamples( SpectrumType::Foreground ), type, {} );
    num_sharing += 1;
    BOOST_REQUIRE( pmodel->peaks( type ) == pmodel->peaks() );
    BOOST_REQUIRE_EQUAL( pmodel->npeaks(), 1 );
    num_other_changes = 0;

    const auto check_rows = [&]( const size_t num_expected ){
      BOOST_CHECK_EQUAL( peaks_of( type ).size(), num_expected );
      BOOST_CHECK_EQUAL( pmodel->rowCount(), static_cast<int>(num_expected) );
      BOOST_CHECK_EQUAL( num_rows, static_cast<int>(num_expected) );
      BOOST_CHECK( pmodel->sortedPeaks() == peaks_of( type ) );
      BOOST_CHECK_EQUAL( num_other_changes, num_sharing );  // the chart draws the peaks of each spectrum
      num_other_changes = 0;
    };

    AnalystChecks::EditAnalysisPeakStatus edit
                        = edit_peak( m_interspec, 1460.82, []( Options &opt ){ opt.userLabel = "shared"; }, type );
    BOOST_CHECK_MESSAGE( edit.success, edit.message );
    check_rows( 1 );
    BOOST_REQUIRE( !pmodel->sortedPeaks().empty() );
    BOOST_CHECK_EQUAL( pmodel->sortedPeaks().front()->userLabel(), "shared" );

    fit_peak( 661.66, type );
    check_rows( 2 );

    edit = edit_peak( m_interspec, 661.66, []( Options &opt ){
      opt.structuralAction = AnalystChecks::EditPeakStructuralAction::DeletePeak;
    }, type );
    BOOST_CHECK_MESSAGE( edit.success, edit.message );
    check_rows( 1 );

    PeakDef peak = *peaks_of( type ).front();
    peak.makeUniqueNewContinuum();
    peak.setMean( 1300.0 );
    peak.continuum()->setRange( 1290.0, 1310.0 );
    m_interspec->addPeak( peak, false, type );
    check_rows( 2 );

    // The peak can still be removed through its row
    BOOST_CHECK_NO_THROW( pmodel->removePeak( pmodel->index( 0, 0 ) ) );
    BOOST_CHECK_EQUAL( pmodel->npeaks(), 1 );
    BOOST_CHECK( pmodel->sortedPeaks() == peaks_of( type ) );
  }//for( const SpectrumType type : { SpectrumType::Background, SpectrumType::SecondForeground } )

  for( Wt::Signals::connection &connection : connections )
    connection.disconnect();
}//test_edit_peak_of_background_and_secondary


// Values that make no sense used to be stored in the peak when it wasnt refit.
BOOST_FIXTURE_TEST_CASE( test_edit_peak_refuses_bad_values, InterSpecTestFixture )
{
  typedef AnalystChecks::EditAnalysisPeakOptions Options;
  const double inf = std::numeric_limits<double>::infinity(), nan = std::numeric_limits<double>::quiet_NaN();

  load_reference_spectrum( m_interspec, "Detective X/Ba133_Unshielded.txt", SpecUtils::SpectrumType::Foreground );
  AnalystChecks::FitPeakOptions fit_options;
  fit_options.explicitRoi = AnalystChecks::FitPeakOptions::ExplicitRoi{};
  fit_options.explicitRoi->energies = { 276.40, 302.85 };
  fit_options.explicitRoi->lowerEnergy = 270.0;
  fit_options.explicitRoi->upperEnergy = 310.0;
  fit_options.energy = 276.40;
  BOOST_REQUIRE_NO_THROW( AnalystChecks::fit_user_peak( fit_options, m_interspec ) );

  const deque<shared_ptr<const PeakDef>> orig_peaks = *m_interspec->peakModel()->peaks();
  BOOST_REQUIRE_EQUAL( orig_peaks.size(), 2 );

  const vector<pair<string,std::function<void(Options &)>>> bad_edits = {
    { "zero FWHM", []( Options &opt ){ opt.fwhm = 0.0; } },
    { "negative FWHM", []( Options &opt ){ opt.fwhm = -2.0; } },
    { "NaN FWHM", [nan]( Options &opt ){ opt.fwhm = nan; } },
    { "infinite FWHM", [inf]( Options &opt ){ opt.fwhm = inf; } },
    { "negative area", []( Options &opt ){ opt.amplitude = -500.0; } },
    { "infinite area", [inf]( Options &opt ){ opt.amplitude = inf; } },
    { "negative area uncertainty", []( Options &opt ){ opt.amplitudeUncertainty = -5.0; } },
    { "mean below spectrum", []( Options &opt ){ opt.meanEnergy = -100.0; } },
    { "mean above spectrum", []( Options &opt ){ opt.meanEnergy = 1.0E6; } },
    { "mean outside of the ROI", []( Options &opt ){ opt.meanEnergy = 700.0; } },
    { "huge ROI", []( Options &opt ){ opt.roiLowerEnergy = -1.0E9; opt.roiUpperEnergy = 1.0E9; } },
    { "ROI without the peak", []( Options &opt ){ opt.roiLowerEnergy = 800.0; opt.roiUpperEnergy = 810.0; } },
    { "ROI without the other peak", []( Options &opt ){ opt.roiLowerEnergy = 290.0; } },
    { "reversed ROI", []( Options &opt ){ opt.roiLowerEnergy = 310.0; opt.roiUpperEnergy = 290.0; } }
  };
  for( const pair<string,std::function<void(Options &)>> &bad : bad_edits )
  {
    for( const bool refit : { false, true } )
    {
      const AnalystChecks::EditAnalysisPeakStatus edit = edit_peak( m_interspec, 302.85, [&]( Options &opt ){
        bad.second( opt );
        opt.refit = refit;
      } );
      BOOST_CHECK_MESSAGE( !edit.success, "Accepted " << bad.first );
      BOOST_CHECK_MESSAGE( *m_interspec->peakModel()->peaks() == orig_peaks, "Peaks were changed by " << bad.first );
      BOOST_TEST_MESSAGE( bad.first << ": " << edit.message );
    }
  }//for( loop over bad edits )

  // Good values still work, including moving a peak together with its ROI
  BOOST_CHECK( edit_peak( m_interspec, 302.85, []( Options &opt ){ opt.roiLowerEnergy = 268.0; opt.roiUpperEnergy = 312.0; } ).success );
  BOOST_CHECK( edit_peak( m_interspec, 302.85, []( Options &opt ){
    opt.structuralAction = AnalystChecks::EditPeakStructuralAction::SplitFromRoi;
  } ).success );
  BOOST_CHECK( edit_peak( m_interspec, 302.85, []( Options &opt ){
    opt.meanEnergy = 356.01;
    opt.roiLowerEnergy = 350.0;
    opt.roiUpperEnergy = 362.0;
  } ).success );
  BOOST_REQUIRE_EQUAL( m_interspec->peakModel()->npeaks(), 2 );
  BOOST_CHECK_SMALL( m_interspec->peakModel()->peakPtr( 1 )->mean() - 356.01, 0.5 );
}//test_edit_peak_refuses_bad_values


// A refit that moves a peak by more than 0.5 keV was thrown away, while the result said that the peak was refit.
BOOST_FIXTURE_TEST_CASE( test_edit_peak_refit_moves_mean, InterSpecTestFixture )
{
  typedef AnalystChecks::EditAnalysisPeakOptions Options;
  const shared_ptr<PeakModel> pmodel = m_interspec->peakModel();

  load_reference_spectrum( m_interspec, "IdentiFINDER-R500-NaI/Cs137_Unshielded.txt", SpecUtils::SpectrumType::Foreground );
  AnalystChecks::FitPeakOptions fit_options;
  fit_options.energy = 661.66;
  BOOST_REQUIRE_NO_THROW( AnalystChecks::fit_user_peak( fit_options, m_interspec ) );
  BOOST_REQUIRE_EQUAL( pmodel->npeaks(), 1 );
  const PeakDef cs137 = pmodel->peak( 0 );

  BOOST_REQUIRE( edit_peak( m_interspec, cs137.mean(), [&]( Options &opt ){ opt.meanEnergy = cs137.mean() - 15.0; opt.refit = false; } ).success );
  AnalystChecks::EditAnalysisPeakStatus edit = edit_peak( m_interspec, cs137.mean() - 15.0, []( Options &opt ){ opt.refit = true; } );
  BOOST_CHECK( edit.success && edit.refitPerformed );
  BOOST_REQUIRE_EQUAL( pmodel->npeaks(), 1 );
  BOOST_CHECK_SMALL( pmodel->peak( 0 ).mean() - cs137.mean(), 0.5 );
  BOOST_CHECK_CLOSE( pmodel->peak( 0 ).amplitude(), cs137.amplitude(), 2.0 );
  BOOST_REQUIRE( edit.modifiedPeak.has_value() );
  BOOST_CHECK_EQUAL( (*edit.modifiedPeak)->mean(), pmodel->peak( 0 ).mean() );

  // Two peaks that share a ROI, both moved
  load_reference_spectrum( m_interspec, "IdentiFINDER-R500-NaI/Ba133_Unshielded.txt", SpecUtils::SpectrumType::Foreground );
  BOOST_REQUIRE_EQUAL( pmodel->npeaks(), 0 );
  fit_options.explicitRoi = AnalystChecks::FitPeakOptions::ExplicitRoi{};
  fit_options.explicitRoi->energies = { 300.0, 360.0 };
  fit_options.explicitRoi->sources = { "Ba133 302.85 keV", "Ba133 356.01 keV" };
  fit_options.explicitRoi->lowerEnergy = 250.0;
  fit_options.explicitRoi->upperEnergy = 420.0;
  fit_options.energy = 300.0;
  BOOST_REQUIRE_NO_THROW( AnalystChecks::fit_user_peak( fit_options, m_interspec ) );
  BOOST_REQUIRE_EQUAL( pmodel->npeaks(), 2 );
  const PeakDef first = pmodel->peak( 0 ), second = pmodel->peak( 1 );

  for( const double mean : { first.mean(), second.mean() } )
    BOOST_REQUIRE( edit_peak( m_interspec, mean, [&]( Options &opt ){ opt.meanEnergy = mean - 6.0; opt.refit = false; } ).success );
  edit = edit_peak( m_interspec, second.mean() - 6.0, []( Options &opt ){ opt.refit = true; } );
  BOOST_CHECK( edit.success && edit.refitPerformed );
  BOOST_CHECK_EQUAL( edit.peaksInRoi.size(), 2 );
  BOOST_REQUIRE_EQUAL( pmodel->npeaks(), 2 );
  BOOST_CHECK( pmodel->peak( 0 ).continuum() == pmodel->peak( 1 ).continuum() );
  BOOST_CHECK_SMALL( pmodel->peak( 0 ).mean() - first.mean(), 1.0 );
  BOOST_CHECK_SMALL( pmodel->peak( 1 ).mean() - second.mean(), 1.0 );
  BOOST_CHECK_CLOSE( pmodel->peak( 1 ).amplitude(), second.amplitude(), 5.0 );
  BOOST_CHECK_SMALL( pmodel->peak( 0 ).gammaParticleEnergy() - 302.85f, 0.1f );
  BOOST_CHECK_SMALL( pmodel->peak( 1 ).gammaParticleEnergy() - 356.01f, 0.1f );
  BOOST_REQUIRE( edit.modifiedPeak.has_value() );
  BOOST_CHECK_EQUAL( (*edit.modifiedPeak)->mean(), pmodel->peak( 1 ).mean() );
}//test_edit_peak_refit_moves_mean


namespace
{
  // A Gaussian peak with its own region, as if it was fit before
  shared_ptr<PeakDef> earlier_peak( const shared_ptr<const SpecUtils::Measurement> &data, const double mean, const double fwhm, const double area,
                                    const double lower, const double upper, const string &source )
  {
    const shared_ptr<PeakDef> peak = make_shared<PeakDef>( mean, fwhm/PhysicalUnits::fwhm_nsigma, area );
    peak->setAmplitudeUncert( sqrt(area) );
    peak->continuum()->calc_linear_continuum_eqn( data, mean, lower, upper, 4, 4 );
    if( !source.empty() )
      BOOST_REQUIRE( PeakModel::setNuclideXrayReaction( *peak, source, -1.0 ) != PeakModel::SetGammaSource::FailedSourceChange );
    return peak;
  }//earlier_peak(...)


  // Fits the peaks of a source (or only of the background, if empty), with these peaks there from before; gives all peaks there are then
  deque<shared_ptr<const PeakDef>> fit_with_earlier_peaks( InterSpec * const interspec, const string &source,
                                    const Wt::WFlags<FitPeaksForNuclides::FitSrcPeaksOptions> flags, const vector<shared_ptr<const PeakDef>> &earlier )
  {
    interspec->peakModel()->setPeaks( earlier );
    AnalystChecks::FitPeaksForNuclideOptions options;
    if( !source.empty() )
      options.sources = { source };
    options.fitSrcPeaksOptions = flags;
    BOOST_REQUIRE_NO_THROW( AnalystChecks::fit_peaks_for_nuclides( options, interspec ) );
    return *interspec->peakModel()->peaks();
  }//fit_with_earlier_peaks(...)
}//namespace


// Fitting the peaks of a source also works if the spectrum has a region peak.  A region peak, and the peaks that share its region, stay
//  as they are, whatever is asked for the existing peaks; and no peaks are fit in its region.
BOOST_FIXTURE_TEST_CASE( test_fit_source_peaks_with_region_peak, InterSpecTestFixture )
{
  using FitPeaksForNuclides::FitSrcPeaksOptions;
  const shared_ptr<PeakModel> pmodel = m_interspec->peakModel();
  load_reference_spectrum( m_interspec, "Detective X/Br82_Unshielded.txt", SpecUtils::SpectrumType::Foreground );
  const shared_ptr<const SpecUtils::Measurement> data = m_interspec->displayedHistogram( SpecUtils::SpectrumType::Foreground );
  BOOST_REQUIRE( data );

  // Fits the peaks of Br82, with these peaks there from before; gives no peaks if the fit fails
  const auto fit = [&]( const vector<shared_ptr<const PeakDef>> &existing, const Wt::WFlags<FitSrcPeaksOptions> flags ) -> deque<shared_ptr<const PeakDef>> {
    pmodel->setPeaks( existing );
    AnalystChecks::FitPeaksForNuclideOptions options;
    options.sources = { "Br82" };
    options.fitSrcPeaksOptions = flags;
    try
    {
      AnalystChecks::fit_peaks_for_nuclides( options, m_interspec );
    }catch( std::exception &e )
    {
      BOOST_ERROR( "Failed with: " << e.what() );
      return {};
    }
    return *pmodel->peaks();
  };//fit

  const auto region_peak = [&data]( const double lower, const double upper ) -> shared_ptr<PeakDef> {
    const shared_ptr<PeakDef> peak = make_shared<PeakDef>( 0.5*(lower + upper), 1.0, 1.0 );
    peak->m_type = PeakDef::DataDefined;
    peak->continuum()->calc_linear_continuum_eqn( data, 0.5*(lower + upper), lower, upper, 4, 4 );
    peak->setAreaFromData( data );
    return peak;
  };//region_peak

  const vector<double> lines = { 554.35, 619.11, 698.37, 776.52, 827.83, 1044.0, 1317.47, 1474.88 };
  const auto near_line = []( const deque<shared_ptr<const PeakDef>> &peaks, const double energy ) -> shared_ptr<const PeakDef> {
    for( const shared_ptr<const PeakDef> &p : peaks )
    {
      if( p->gausPeak() && (fabs( p->mean() - energy ) < 1.5) )
        return p;
    }
    return nullptr;
  };//near_line

  struct RegionCase{ const char *name; double lower, upper; bool with_source; bool with_gaussian; };
  const RegionCase cases[] = {
    { "around a line", 690.0, 706.0, false, false },
    { "around a line, with the source", 690.0, 706.0, true, false },
    { "around a line, with a Gaussian peak of the source", 690.0, 706.0, false, true },
    { "away from the lines", 880.0, 900.0, false, false },
    { "at a high energy", 1755.0, 1775.0, false, false }
  };
  const pair<const char *,Wt::WFlags<FitSrcPeaksOptions>> modes[] = {
    { "default", {} },
    { "refit existing peaks", FitSrcPeaksOptions::ExistingPeaksAsFreePeak },
    { "leave existing regions", FitSrcPeaksOptions::DoNotUseExistingRois },
    { "with background peaks", FitSrcPeaksOptions::FitNormBkgrndPeaks }
  };

  for( const pair<const char *,Wt::WFlags<FitSrcPeaksOptions>> &mode : modes )
  {
    const deque<shared_ptr<const PeakDef>> alone = fit( {}, mode.second );
    for( const double energy : lines )
      BOOST_REQUIRE_MESSAGE( near_line( alone, energy ), "No peak was fit at " << energy << " keV without a region peak; " << mode.first );

    for( const RegionCase &c : cases )
    {
      BOOST_TEST_CONTEXT( "Region peak " << c.name << "; " << mode.first )
      {
        const shared_ptr<PeakDef> region = region_peak( c.lower, c.upper );
        if( c.with_source )
          BOOST_REQUIRE( PeakModel::setNuclideXrayReaction( *region, "Br82 698.37 keV", -1.0 ) != PeakModel::SetGammaSource::FailedSourceChange );
        vector<shared_ptr<const PeakDef>> existing{ region };
        if( c.with_gaussian )
        {
          const shared_ptr<PeakDef> gaus = make_shared<PeakDef>( *near_line( alone, 698.37 ) );
          gaus->setContinuum( region->continuum() );
          existing.push_back( gaus );
        }
        const double area = region->peakArea();
        const vector<double> continuum_pars = region->continuum()->parameters();

        const deque<shared_ptr<const PeakDef>> peaks = fit( existing, mode.second );
        BOOST_TEST_MESSAGE( "Region peak " << c.name << "; " << mode.first << ": " << peaks.size() << " peaks, and " << alone.size()
                            << " without a region peak" );
        if( peaks.empty() )
          continue;

        for( const shared_ptr<const PeakDef> &orig : existing )
          BOOST_CHECK_MESSAGE( std::find( begin(peaks), end(peaks), orig ) != end(peaks),
                               "The " << (orig->gausPeak() ? "Gaussian" : "region") << " peak that was there is gone" );
        BOOST_CHECK_CLOSE( region->peakArea(), area, 1.0E-6 );
        BOOST_CHECK( region->continuum()->parameters() == continuum_pars );
        BOOST_CHECK( (region->lowerX() == c.lower) && (region->upperX() == c.upper) );

        for( const shared_ptr<const PeakDef> &p : peaks )
        {
          if( std::find( begin(existing), end(existing), p ) == end(existing) )
            BOOST_CHECK_MESSAGE( p->gausPeak() && ((p->mean() < c.lower) || (p->mean() > c.upper)),
                                 "A peak was fit at " << p->mean() << " keV, in the region" );
        }

        for( const double energy : lines )
        {
          if( (energy > c.lower) && (energy < c.upper) )
            continue;
          const shared_ptr<const PeakDef> peak = near_line( peaks, energy );
          BOOST_CHECK_MESSAGE( peak, "No peak was fit at " << energy << " keV" );
          if( peak )
            BOOST_CHECK_CLOSE( peak->peakArea(), near_line( alone, energy )->peakArea(), 5.0 );
        }
      }//BOOST_TEST_CONTEXT
    }//for( const RegionCase &c : cases )
  }//for( loop over what to do with existing peaks )
}//test_fit_source_peaks_with_region_peak


// The same for scintillators, which are fit in another way (the whole spectrum at once): with a region peak, or a peak of another source,
//  there from before.
BOOST_FIXTURE_TEST_CASE( test_fit_source_peaks_scintillator_with_existing_peaks, InterSpecTestFixture )
{
  using FitPeaksForNuclides::FitSrcPeaksOptions;
  const shared_ptr<PeakModel> pmodel = m_interspec->peakModel();

  const pair<const char *,Wt::WFlags<FitSrcPeaksOptions>> modes[] = {
    { "default", {} },
    { "refit existing peaks", FitSrcPeaksOptions::ExistingPeaksAsFreePeak },
    { "leave existing regions", FitSrcPeaksOptions::DoNotUseExistingRois },
    { "with background peaks", FitSrcPeaksOptions::FitNormBkgrndPeaks }
  };

  for( const string detector : { "RadSeeker-CL-LaBr", "IdentiFINDER-NG" } )
  {
    load_reference_spectrum( m_interspec, detector + "/Co60_Unshielded.txt", SpecUtils::SpectrumType::Foreground );
    const shared_ptr<const SpecUtils::Measurement> data = m_interspec->displayedHistogram( SpecUtils::SpectrumType::Foreground );
    BOOST_REQUIRE( data );

    for( const pair<const char *,Wt::WFlags<FitSrcPeaksOptions>> &mode : modes )
    {
      const auto near_line = []( const deque<shared_ptr<const PeakDef>> &peaks, const double energy ) -> shared_ptr<const PeakDef> {
        for( const shared_ptr<const PeakDef> &p : peaks )
        {
          if( p->gausPeak() && (fabs( p->mean() - energy ) < 15.0) )
            return p;
        }
        return nullptr;
      };//near_line

      const deque<shared_ptr<const PeakDef>> alone = fit_with_earlier_peaks( m_interspec, "Co60", mode.second, {} );
      for( const double energy : { 1173.23, 1332.49 } )
        BOOST_REQUIRE_MESSAGE( near_line( alone, energy ), detector << ", " << mode.first << ": no peak at " << energy << " keV without an earlier peak" );

      struct Case{ const char *name; double lower, upper; bool with_source; };
      for( const Case &c : { Case{ "around a line", 1115.0, 1235.0, false }, Case{ "around a line, with the source", 1115.0, 1235.0, true },
                             Case{ "away from the lines", 700.0, 760.0, false }, Case{ "away from the lines, with the source", 700.0, 760.0, true } } )
      {
        BOOST_TEST_CONTEXT( detector << ", region peak " << c.name << "; " << mode.first )
        {
          const shared_ptr<PeakDef> region = make_shared<PeakDef>( 0.5*(c.lower + c.upper), 1.0, 1.0 );
          region->m_type = PeakDef::DataDefined;
          region->continuum()->calc_linear_continuum_eqn( data, region->mean(), c.lower, c.upper, 4, 4 );
          region->setAreaFromData( data );
          if( c.with_source )
            BOOST_REQUIRE( PeakModel::setNuclideXrayReaction( *region, "Co60 1173.23 keV", -1.0 ) != PeakModel::SetGammaSource::FailedSourceChange );

          const deque<shared_ptr<const PeakDef>> peaks = fit_with_earlier_peaks( m_interspec, "Co60", mode.second, { region } );
          BOOST_CHECK_MESSAGE( std::find( begin(peaks), end(peaks), region ) != end(peaks), "The region peak that was there is gone" );
          for( const shared_ptr<const PeakDef> &p : peaks )
          {
            if( p == region )
              continue;
            BOOST_CHECK_MESSAGE( p->gausPeak() && ((p->mean() < c.lower) || (p->mean() > c.upper)), "A peak was fit at " << p->mean() << " keV, in the region" );
            BOOST_CHECK_MESSAGE( (p->upperX() <= (c.lower + 0.01)) || (p->lowerX() >= (c.upper - 0.01)), "The region of the peak at " << p->mean()
                                   << " keV, " << p->lowerX() << " to " << p->upperX() << " keV, overlaps the one of the region peak" );
          }
          for( const double energy : { 1173.23, 1332.49 } )
          {
            if( (energy < c.lower) || (energy > c.upper) )
            {
              BOOST_CHECK_MESSAGE( near_line( peaks, energy ), "No peak was fit at " << energy << " keV" );
              if( near_line( peaks, energy ) )
                BOOST_CHECK_CLOSE( near_line( peaks, energy )->peakArea(), near_line( alone, energy )->peakArea(), 10.0 );
            }
          }//for( loop over lines )
        }//BOOST_TEST_CONTEXT
      }//for( loop over region peaks )

      BOOST_TEST_CONTEXT( detector << ", the same source fit again; " << mode.first )
      {
        const deque<shared_ptr<const PeakDef>> peaks = fit_with_earlier_peaks( m_interspec, "Co60", mode.second, { begin(alone), end(alone) } );
        BOOST_CHECK_EQUAL( peaks.size(), alone.size() );
      }

      BOOST_TEST_CONTEXT( detector << ", a peak of another source; " << mode.first )
      {
        const shared_ptr<const PeakDef> earlier = earlier_peak( data, 661.66, 30.0, 2000.0, 610.0, 710.0, "Cs137 661.66 keV" );
        const deque<shared_ptr<const PeakDef>> peaks = fit_with_earlier_peaks( m_interspec, "Co60", mode.second, { earlier } );
        for( const shared_ptr<const PeakDef> &p : alone )
        {
          const bool has_room = (((p->mean() + p->fwhm()) < earlier->lowerX()) || ((p->mean() - p->fwhm()) > earlier->upperX()));
          const bool is_significant = (p->amplitude() > 4.0*p->amplitudeUncert());
          BOOST_CHECK_MESSAGE( !has_room || !is_significant || near_line( peaks, p->mean() ), "No peak was fit at " << p->mean() << " keV" );
        }
      }
    }//for( loop over what to do with existing peaks )
  }//for( const string detector : ... )
}//test_fit_source_peaks_scintillator_with_existing_peaks


// The same, if the region peak is where the fit would add an escape peak: only the one at 2598.5 - 511 keV is left out
BOOST_FIXTURE_TEST_CASE( test_fit_source_escape_peak_with_region_peak, InterSpecTestFixture )
{
  const shared_ptr<PeakModel> pmodel = m_interspec->peakModel();
  load_reference_spectrum( m_interspec, "Detective X/Co56_Unshielded.txt", SpecUtils::SpectrumType::Foreground );
  const shared_ptr<PeakDef> region = make_shared<PeakDef>( 2087.5, 1.0, 1.0 );
  region->m_type = PeakDef::DataDefined;
  region->continuum()->calc_linear_continuum_eqn( m_interspec->displayedHistogram( SpecUtils::SpectrumType::Foreground ), 2087.5, 2077.5, 2097.5, 4, 4 );
  region->setAreaFromData( m_interspec->displayedHistogram( SpecUtils::SpectrumType::Foreground ) );

  size_t num_peaks[2] = { 0, 0 };
  for( const bool with_region : { false, true } )
  {
    pmodel->setPeaks( with_region ? vector<shared_ptr<const PeakDef>>{ region } : vector<shared_ptr<const PeakDef>>{} );
    AnalystChecks::FitPeaksForNuclideOptions options;
    options.sources = { "Co56" };
    BOOST_REQUIRE_NO_THROW( AnalystChecks::fit_peaks_for_nuclides( options, m_interspec ) );

    const deque<shared_ptr<const PeakDef>> peaks = *pmodel->peaks();
    num_peaks[with_region] = peaks.size();
    const auto num_fit_near = [&peaks]( const double energy, const double tolerance ) -> size_t {
      return std::count_if( begin(peaks), end(peaks), [=]( const shared_ptr<const PeakDef> &p ){
        return p->gausPeak() && (fabs(p->mean() - energy) < tolerance);
      } );
    };
    BOOST_CHECK_EQUAL( num_fit_near( 2087.5, 10.0 ), size_t(with_region ? 0 : 1) );
    BOOST_CHECK_EQUAL( num_fit_near( 1576.5, 1.5 ), size_t(1) );  //the double escape peak
    BOOST_CHECK_EQUAL( std::count( begin(peaks), end(peaks), region ), (with_region ? 1 : 0) );
  }//for( const bool with_region : { false, true } )
  BOOST_CHECK_EQUAL( num_peaks[0], num_peaks[1] );
}//test_fit_source_escape_peak_with_region_peak


// The background peaks are also fit if there is a peak of another source.  They used to be left out where only the progeny of the
//  background nuclides have lines (e.g., at 609, 911, 1764, and 2614 keV), as these lines were looked up for an age of zero.
BOOST_FIXTURE_TEST_CASE( test_fit_background_peaks_with_peak_of_other_source, InterSpecTestFixture )
{
  using FitPeaksForNuclides::FitSrcPeaksOptions;
  load_reference_spectrum( m_interspec, "Detective X/Cs137_Unshielded.txt", SpecUtils::SpectrumType::Foreground );
  const shared_ptr<const SpecUtils::Measurement> data = m_interspec->displayedHistogram( SpecUtils::SpectrumType::Foreground );

  const auto near_line = []( const deque<shared_ptr<const PeakDef>> &peaks, const double energy ) -> shared_ptr<const PeakDef> {
    for( const shared_ptr<const PeakDef> &p : peaks )
    {
      if( fabs( p->mean() - energy ) < 1.0 )
        return p;
    }
    return nullptr;
  };//near_line

  const vector<double> lines = { 238.63, 351.93, 583.19, 609.31, 911.20, 968.97, 1120.29, 1460.82, 1764.49, 2614.51 };
  const deque<shared_ptr<const PeakDef>> alone = fit_with_earlier_peaks( m_interspec, "", FitSrcPeaksOptions::FitNormBkgrndPeaks, {} );
  for( const double energy : lines )
    BOOST_REQUIRE_MESSAGE( near_line( alone, energy ), "No peak was fit at " << energy << " keV without an earlier peak" );

  // For the second one, the earlier peak must not be in a region of the background peaks, or it is fit again together with them
  const tuple<const char *,Wt::WFlags<FitSrcPeaksOptions>,shared_ptr<const PeakDef>> cases[] = {
    { "default", {}, earlier_peak( data, 661.66, 1.9, 20000.0, 655.0, 668.0, "Cs137 661.66 keV" ) },
    { "refit existing peaks", FitSrcPeaksOptions::ExistingPeaksAsFreePeak, earlier_peak( data, 1350.0, 2.3, 50.0, 1344.0, 1356.0, "" ) }
  };

  for( const tuple<const char *,Wt::WFlags<FitSrcPeaksOptions>,shared_ptr<const PeakDef>> &c : cases )
  {
    BOOST_TEST_CONTEXT( get<0>(c) )
    {
      const shared_ptr<const PeakDef> &earlier = get<2>(c);
      const deque<shared_ptr<const PeakDef>> peaks = fit_with_earlier_peaks( m_interspec, "", get<1>(c) | FitSrcPeaksOptions::FitNormBkgrndPeaks, { earlier } );
      BOOST_TEST_MESSAGE( get<0>(c) << ": " << peaks.size() << " peaks with an earlier one, and " << alone.size() << " without" );
      BOOST_CHECK( std::find( begin(peaks), end(peaks), earlier ) != end(peaks) );
      for( const double energy : lines )
      {
        const shared_ptr<const PeakDef> peak = near_line( peaks, energy );
        BOOST_CHECK_MESSAGE( peak, "No peak was fit at " << energy << " keV" );
        if( peak )
          BOOST_CHECK_CLOSE( peak->peakArea(), near_line( alone, energy )->peakArea(), 10.0 );
      }
    }//BOOST_TEST_CONTEXT
  }//for( loop over cases )
}//test_fit_background_peaks_with_peak_of_other_source


// An escape peak follows the rules for the lines of the source: none is added where there already is a peak, its region does not overlap the
//  one of a peak next to it, and it is replaced if the same source is fit again.
BOOST_FIXTURE_TEST_CASE( test_fit_source_escape_peak_with_existing_peak, InterSpecTestFixture )
{
  using FitPeaksForNuclides::FitSrcPeaksOptions;
  load_reference_spectrum( m_interspec, "Detective X/Co56_Unshielded.txt", SpecUtils::SpectrumType::Foreground );
  const shared_ptr<const SpecUtils::Measurement> data = m_interspec->displayedHistogram( SpecUtils::SpectrumType::Foreground );

  const auto num_near = []( const deque<shared_ptr<const PeakDef>> &peaks, const double energy ) -> size_t {
    return std::count_if( begin(peaks), end(peaks), [energy]( const shared_ptr<const PeakDef> &p ){ return fabs(p->mean() - energy) < 1.5; } );
  };

  const auto check_no_overlaps = []( const deque<shared_ptr<const PeakDef>> &peaks ){
    for( const shared_ptr<const PeakDef> &a : peaks )
    {
      BOOST_CHECK_MESSAGE( (a->mean() >= a->lowerX()) && (a->mean() <= a->upperX()), "The peak at " << a->mean()
                           << " keV is not in its region: " << a->lowerX() << " to " << a->upperX() << " keV" );
      for( const shared_ptr<const PeakDef> &b : peaks )
      {
        if( (a->continuum() != b->continuum()) && (a->lowerX() <= b->lowerX()) && (a->mean() <= b->mean()) )
          BOOST_CHECK_MESSAGE( a->upperX() <= (b->lowerX() + 0.01), "The regions of the peaks at " << a->mean() << " and " << b->mean()
                               << " keV overlap: " << a->lowerX() << " to " << a->upperX() << ", and " << b->lowerX() << " to " << b->upperX() << " keV" );
      }
    }
  };//check_no_overlaps

  const deque<shared_ptr<const PeakDef>> alone = fit_with_earlier_peaks( m_interspec, "Co56", {}, {} );
  const double single_escape = 2598.5 - 511.0, double_escape = 2598.5 - 2*511.0;
  BOOST_REQUIRE_EQUAL( num_near( alone, single_escape ), size_t(1) );
  BOOST_REQUIRE_EQUAL( num_near( alone, double_escape ), size_t(1) );
  check_no_overlaps( alone );

  const pair<const char *,Wt::WFlags<FitSrcPeaksOptions>> modes[] = {
    { "default", {} },
    { "refit existing peaks", FitSrcPeaksOptions::ExistingPeaksAsFreePeak },
    { "leave existing regions", FitSrcPeaksOptions::DoNotUseExistingRois }
  };

  for( const pair<const char *,Wt::WFlags<FitSrcPeaksOptions>> &mode : modes )
  {
    for( const double energy : { single_escape, double_escape } )
    {
      BOOST_TEST_CONTEXT( "A peak without a source at " << energy << " keV; " << mode.first )
      {
        const shared_ptr<const PeakDef> earlier = earlier_peak( data, energy, 2.8, 200.0, energy - 10.0, energy + 10.0, "" );
        const deque<shared_ptr<const PeakDef>> peaks = fit_with_earlier_peaks( m_interspec, "Co56", mode.second, { earlier } );
        BOOST_CHECK_EQUAL( num_near( peaks, energy ), size_t(1) );
        BOOST_CHECK_EQUAL( num_near( peaks, (energy == single_escape) ? double_escape : single_escape ), size_t(1) );
        if( !mode.second.test( FitSrcPeaksOptions::ExistingPeaksAsFreePeak ) )
          BOOST_CHECK( std::find( begin(peaks), end(peaks), earlier ) != end(peaks) );
        check_no_overlaps( peaks );
      }//BOOST_TEST_CONTEXT
    }//for( const double energy : { single_escape, double_escape } )

    BOOST_TEST_CONTEXT( "A peak next to the escape peak; " << mode.first )
    {
      const shared_ptr<const PeakDef> earlier = earlier_peak( data, 2101.0, 2.8, 50.0, 2092.0, 2110.0, "" );
      const deque<shared_ptr<const PeakDef>> peaks = fit_with_earlier_peaks( m_interspec, "Co56", mode.second, { earlier } );
      BOOST_CHECK_EQUAL( num_near( peaks, single_escape ), size_t(1) );
      BOOST_CHECK_EQUAL( num_near( peaks, 2101.0 ), size_t(1) );
      check_no_overlaps( peaks );
    }//BOOST_TEST_CONTEXT

    BOOST_TEST_CONTEXT( "The same source fit again; " << mode.first )
    {
      const deque<shared_ptr<const PeakDef>> peaks = fit_with_earlier_peaks( m_interspec, "Co56", mode.second, { begin(alone), end(alone) } );
      BOOST_CHECK_EQUAL( peaks.size(), alone.size() );
      check_no_overlaps( peaks );
    }//BOOST_TEST_CONTEXT
  }//for( loop over what to do with existing peaks )

  // A peak near the escape peak shares its region if the existing peaks are fit again, also if there is no signal at its energy, or if its
  //  region reaches into the one of the line at 2113 keV, or if it is in that one itself.  The peak at 890 keV is not near anything.
  const shared_ptr<const PeakDef> elsewhere = earlier_peak( data, 890.0, 1.8, 100.0, 884.0, 896.0, "" );
  for( const double energy : { 2077.5, 2094.0, 2096.0, 2108.5 } )
  {
    BOOST_TEST_CONTEXT( "A peak without a source at " << energy << " keV that shares the region of the escape peak" )
    {
      const double half_width = (energy > 2100.0) ? 14.0 : 10.0;
      const shared_ptr<const PeakDef> earlier = earlier_peak( data, energy, 2.8, 50.0, energy - half_width, energy + half_width, "" );
      const deque<shared_ptr<const PeakDef>> peaks = fit_with_earlier_peaks( m_interspec, "Co56", FitSrcPeaksOptions::ExistingPeaksAsFreePeak,
                                                                             { elsewhere, earlier } );
      BOOST_CHECK_EQUAL( peaks.size(), alone.size() + 2 );
      BOOST_CHECK_EQUAL( num_near( peaks, single_escape ), size_t(1) );
      BOOST_CHECK_EQUAL( num_near( peaks, energy ), size_t(1) );
      BOOST_CHECK_EQUAL( num_near( peaks, 2113.0 ), size_t(1) );
      BOOST_CHECK( std::find( begin(peaks), end(peaks), elsewhere ) != end(peaks) );
      check_no_overlaps( peaks );
    }//BOOST_TEST_CONTEXT
  }//for( loop over energies near the escape peak )

  // The region of an existing peak that is further away reaches over the escape peak, or ends close to it, on one side or on both
  const auto escape_area = []( const deque<shared_ptr<const PeakDef>> &peaks, const double energy ) -> double {
    for( const shared_ptr<const PeakDef> &p : peaks )
    {
      if( fabs(p->mean() - energy) < 1.5 )
        return p->amplitude();
    }
    return 0.0;
  };//escape_area
  const vector<vector<array<double,3>>> wide_regions{  // Mean, lower, and upper energy
    { {2098.5, 2084.5, 2112.5} }, { {2076.5, 2064.5, 2088.5} }, { {1565.0, 1552.0, 1578.0} }, { {2060.0, 2050.0, 2090.0} },
    { {1565.7, 1559.3, 1575.2} }, { {2075.5, 2067.5, 2083.5}, {2099.0, 2091.0, 2107.0} },
    { {2098.5, 2084.5, 2107.0}, {2074.0, 2064.0, 2084.0} }
  };
  for( const vector<array<double,3>> &regions : wide_regions )
  {
    BOOST_TEST_CONTEXT( "Region from " << regions.front()[1] << " to " << regions.front()[2] << " keV" )
    {
      vector<shared_ptr<const PeakDef>> earlier{ elsewhere };
      for( const array<double,3> &region : regions )
        earlier.push_back( earlier_peak( data, region[0], 2.8, 50.0, region[1], region[2], "" ) );
      const deque<shared_ptr<const PeakDef>> peaks = fit_with_earlier_peaks( m_interspec, "Co56", FitSrcPeaksOptions::ExistingPeaksAsFreePeak, earlier );
      BOOST_CHECK_EQUAL( peaks.size(), alone.size() + earlier.size() );
      for( const double energy : { single_escape, double_escape } )
      {
        BOOST_CHECK_EQUAL( num_near( peaks, energy ), size_t(1) );
        BOOST_CHECK_CLOSE( escape_area( peaks, energy ), escape_area( alone, energy ), 10.0 );
      }
      for( const shared_ptr<const PeakDef> &peak : earlier )
        BOOST_CHECK_EQUAL( num_near( peaks, peak->mean() ), size_t(1) );
      BOOST_CHECK( std::find( begin(peaks), end(peaks), elsewhere ) != end(peaks) );
      check_no_overlaps( peaks );
    }//BOOST_TEST_CONTEXT
  }//for( loop over regions of existing peaks that are further away )

  // A region with an earlier escape peak of the source, and a peak without a source: both are still there afterwards
  for( const double energy : { 2094.0, 2101.0 } )
  {
    const shared_ptr<PeakDef> escape = earlier_peak( data, single_escape, 2.8, 235.0, 2080.0, energy + 6.0, "Co56 2598.5 keV S.E." );
    const shared_ptr<PeakDef> other = earlier_peak( data, energy, 2.8, 50.0, 2080.0, energy + 6.0, "" );
    other->setContinuum( escape->continuum() );
    for( const pair<const char *,Wt::WFlags<FitSrcPeaksOptions>> &mode : { modes[0], modes[1] } )
    {
      BOOST_TEST_CONTEXT( "A region with the escape peak and a peak at " << energy << " keV; " << mode.first )
      {
        const deque<shared_ptr<const PeakDef>> peaks = fit_with_earlier_peaks( m_interspec, "Co56", mode.second, { elsewhere, escape, other } );
        BOOST_CHECK_EQUAL( peaks.size(), alone.size() + 2 );
        BOOST_CHECK_EQUAL( num_near( peaks, single_escape ), size_t(1) );
        BOOST_CHECK_EQUAL( num_near( peaks, energy ), size_t(1) );
        check_no_overlaps( peaks );
      }//BOOST_TEST_CONTEXT
    }
  }//for( const double energy : { 2094.0, 2101.0 } )

  // An earlier escape peak of the source that the fit does not find is not lost.  The region of the last one reaches into the one of the
  //  line at 977 keV.
  const tuple<double,double,const char *> weak_escapes[] = {
    { 1523.8, 10.0, "Co56 2034.8 keV S.E." }, { 1012.8, 9.0, "Co56 2034.8 keV D.E." }, { 749.3, 8.0, "Co56 1771.4 keV D.E." },
    { 1504.2, 8.0, "Co56 2015.2 keV S.E." }, { 993.2, 16.0, "Co56 2015.2 keV D.E." }
  };
  for( const tuple<double,double,const char *> &weak : weak_escapes )
  {
    BOOST_TEST_CONTEXT( "Earlier peak " << get<2>(weak) )
    {
      const double energy = get<0>(weak), half_width = get<1>(weak);
      BOOST_REQUIRE_EQUAL( num_near( alone, energy ), size_t(0) );
      const shared_ptr<const PeakDef> earlier = earlier_peak( data, energy, 2.5, 40.0, energy - half_width, energy + half_width, get<2>(weak) );
      const deque<shared_ptr<const PeakDef>> peaks = fit_with_earlier_peaks( m_interspec, "Co56", FitSrcPeaksOptions::ExistingPeaksAsFreePeak, { earlier } );
      BOOST_CHECK_EQUAL( peaks.size(), alone.size() + 1 );
      BOOST_CHECK_EQUAL( num_near( peaks, energy ), size_t(1) );
      check_no_overlaps( peaks );
    }//BOOST_TEST_CONTEXT
  }//for( loop over escape peaks the fit does not find )

  // Detectors other than HPGe are fit in another way, which does not give the weak double escape peak at 813.9 keV; but an earlier peak next
  //  to it must not change the other peaks, nor get lost
  load_reference_spectrum( m_interspec, "CZT_H3D_M400/Y88_Unshielded.txt", SpecUtils::SpectrumType::Foreground );
  const shared_ptr<const SpecUtils::Measurement> czt_data = m_interspec->displayedHistogram( SpecUtils::SpectrumType::Foreground );
  for( const double energy : { 826.0, 829.75 } )
  {
    BOOST_TEST_CONTEXT( "A peak without a source at " << energy << " keV for Y88" )
    {
      const shared_ptr<const PeakDef> earlier = earlier_peak( czt_data, energy, 6.3, 820.0, energy - 10.0, energy + 10.0, "" );
      const deque<shared_ptr<const PeakDef>> peaks = fit_with_earlier_peaks( m_interspec, "Y88", FitSrcPeaksOptions::ExistingPeaksAsFreePeak, { earlier } );
      for( const double line : { 898.04, 1836.06 } )
        BOOST_CHECK_EQUAL( num_near( peaks, line ), size_t(1) );
      BOOST_CHECK_EQUAL( num_near( peaks, energy ), size_t(1) );
      check_no_overlaps( peaks );
    }//BOOST_TEST_CONTEXT
  }//for( loop over energies of the earlier peak )
}//test_fit_source_escape_peak_with_existing_peak
