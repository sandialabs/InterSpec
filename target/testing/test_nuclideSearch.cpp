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

#include <map>
#include <deque>
#include <tuple>
#include <cmath>
#include <chrono>
#include <random>
#include <string>
#include <thread>
#include <vector>
#include <cstdlib>
#include <functional>

#include <Wt/WApplication.h>
#include <Wt/Test/WTestEnvironment.h>

#define BOOST_TEST_DYN_LINK
#define BOOST_TEST_MODULE nuclideSearch_suite
//#include <boost/test/unit_test.hpp>
#include <boost/test/included/unit_test.hpp>

#include "SandiaDecay/SandiaDecay.h"

#include "SpecUtils/SpecFile.h"
#include "SpecUtils/StringAlgo.h"
#include "SpecUtils/Filesystem.h"
#include "SpecUtils/EnergyCalibration.h"

#include "InterSpec/SpecMeas.h"
#include "InterSpec/InterSpec.h"
#include "InterSpec/InterSpecApp.h"
#include "InterSpec/UndoRedoManager.h"
#include "InterSpec/RowStretchTreeView.h"
#include "InterSpec/DecayDataBaseServer.h"
#include "InterSpec/DetectorPeakResponse.h"
#include "InterSpec/IsotopeSearchByEnergy.h"
#include "InterSpec/IsotopeSearchByEnergyModel.h"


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



BOOST_AUTO_TEST_CASE( testNuclideSearch )
{
  set_data_dir();

  shared_ptr<IsotopeSearchByEnergyModel::SearchWorkingSpace> orig_workingspace
      = make_shared<IsotopeSearchByEnergyModel::SearchWorkingSpace>();

  orig_workingspace->energies = { 121.886, 244.983, 344.534 };
  orig_workingspace->windows = { 2.03, 2.04, 2.1 };
  //orig_workingspace->detector_response_function = std::shared_ptr<const DetectorPeakResponse>;
  //orig_workingspace->user_peaks = std::vector<std::shared_ptr<const PeakDef>>;
  //orig_workingspace->automated_search_peaks = std::vector<std::shared_ptr<const PeakDef>>;
  //orig_workingspace->displayed_measurement  =  std::shared_ptr<const SpecUtils::Measurement>;
  //orig_workingspace->foreground = std::shared_ptr<SpecMeas>;
  //orig_workingspace->foreground_samplenums = std::set<int>;
  //orig_workingspace->fitPrefs = ...;  // Using default (nullptr) for test
  //orig_workingspace->error_msg = string;
  //orig_workingspace->matches = std::vector< std::vector<IsotopeMatch> > ;
  orig_workingspace->sortColumn = IsotopeSearchByEnergyModel::Column::ParentIsotope;
  orig_workingspace->sortOrder = Wt::SortOrder::Ascending;
  //orig_workingspace->undoSentry = std::shared_ptr<void>
  //orig_workingspace->searchdoneCallback = searchdoneCallback

  // The Nuclide Search "min relative BR" filter normalizes each line to the strongest *gamma*
  //  (plus annihilation) of the aged nuclide, not the strongest *photon* (see
  //  relative_br_reference_rate() in IsotopeSearchByEnergyModel.cpp).  This deliberately excludes
  //  the intense low-energy K/L x-rays that the vacancy/cascade model can make the single most
  //  intense photon; those would otherwise shrink the relative BR of the gammas users search on.
  //  For Eu152 the reference is the 121.8 keV gamma (rate 505), so the 244.7 keV gamma (rate 134)
  //  has a relative BR of ~0.265 (= 134/505).  It is the limiting line of the three energies
  //  searched here, so setting min-rel-BR just below/above ~0.265 toggles whether Eu152 matches.
  const double minHalfLife = 0.0;
  Wt::WFlags<IsotopeSearchByEnergyModel::RadSource> radiation;
  radiation |= IsotopeSearchByEnergyModel::RadSource::NuclideGammaOrXray;

  const std::vector<const SandiaDecay::Element *> elements;
  const std::vector<const SandiaDecay::Nuclide *> nuclides;
  const std::vector<const ReactionGamma::Reaction *> reactions;

  // Leave empty: setSearchEnergies takes a std::function, and only posts to the WServer
  //  when this is non-empty.  (An empty boost::function wrapped in a std::function is itself
  //  non-empty, which would trigger a post to a non-existent WServer and crash.)
  std::function< void(void) > updatefcn;

  const auto has_nuc = []( const vector<vector<IsotopeSearchByEnergyModel::IsotopeMatch>> &matches, const string &nuc) -> bool {
    for( const auto &match : matches )
    {
      for( const IsotopeSearchByEnergyModel::IsotopeMatch &iso : match )
      {
        if( iso.m_nuclide && iso.m_nuclide->symbol == nuc )
          return true;
      }
    }
    return false;
  };

  // Set min-rel-BR below the 244 keV Eu152 line (~0.265) but above the ~0.22 needed for the
  //  handful of nuclides that coincidentally have a photon in all three windows (Ac220, Np228,
  //  Pa224).  Only Eu152 should match, on all three searched energies.
  double min_rel_br = 0.24;
  shared_ptr<IsotopeSearchByEnergyModel::SearchWorkingSpace> workingspace
      = make_shared<IsotopeSearchByEnergyModel::SearchWorkingSpace>( *orig_workingspace );

  IsotopeSearchByEnergyModel::setSearchEnergies( workingspace, min_rel_br, minHalfLife, radiation,
                                elements, nuclides, reactions, "", updatefcn );

  BOOST_CHECK( workingspace->matches.size() == 1 );
  if( workingspace->matches.size() > 0 )
  {
    const std::vector<IsotopeSearchByEnergyModel::IsotopeMatch> &match = workingspace->matches[0];
    BOOST_CHECK_EQUAL( match.size(), 3 );
    BOOST_REQUIRE( match.size() > 0 && match[0].m_nuclide );
    BOOST_CHECK( match[0].m_nuclide->symbol == "Eu152" );
  }

  // Set min-rel-BR just above the 244 keV Eu152 line: we shouldn't get any result.
  min_rel_br = 0.28;
  workingspace = make_shared<IsotopeSearchByEnergyModel::SearchWorkingSpace>( *orig_workingspace );
  IsotopeSearchByEnergyModel::setSearchEnergies( workingspace, min_rel_br, minHalfLife, radiation,
                                elements, nuclides, reactions, "", updatefcn );

  BOOST_CHECK( workingspace->matches.empty() );


  // We'll check a little more complicated decay: the 1001 keV line of U238.  Aged to its default
  //  decay time (daughters in equilibrium), the 1001 keV line (from Pa234m) is normalized to the
  //  strongest gamma of the aged mixture (the 63.3 keV line, rate 367), giving a relative
  //  branching ratio of ~0.228 (= 83.7/367).
  orig_workingspace->energies = { 1000.99 };
  orig_workingspace->windows = { 1.0 };

  min_rel_br = 0.19; //actual value is ~0.228
  workingspace = make_shared<IsotopeSearchByEnergyModel::SearchWorkingSpace>( *orig_workingspace );
  IsotopeSearchByEnergyModel::setSearchEnergies( workingspace, min_rel_br, minHalfLife, radiation,
                                elements, nuclides, reactions, "", updatefcn );
  BOOST_CHECK( has_nuc( workingspace->matches, "U238") );

  min_rel_br = 0.25;
  workingspace = make_shared<IsotopeSearchByEnergyModel::SearchWorkingSpace>( *orig_workingspace );
  IsotopeSearchByEnergyModel::setSearchEnergies( workingspace, min_rel_br, minHalfLife, radiation,
                                elements, nuclides, reactions, "", updatefcn );
  BOOST_CHECK( !has_nuc( workingspace->matches, "U238") );
}//BOOST_AUTO_TEST_CASE( testNuclideSearch )


/** When the energy is only matched by fluorescence x-rays of the element, the nearest one must be given. */
BOOST_AUTO_TEST_CASE( testNearestFluorescenceXray )
{
  set_data_dir();

  const SandiaDecay::SandiaDecayDataBase * const db = DecayDataBaseServer::database();
  const SandiaDecay::Nuclide * const po210 = db->nuclide( "Po210" );
  const SandiaDecay::Element * const po = db->element( "Po" );
  BOOST_REQUIRE( po210 && po && (po->xrays.size() > 2) );

  // Only give the gamma of Po210, so the x-rays can only be found as fluorescence x-rays
  const IsotopeSearchByEnergyModel::NucToEnergiesMap candidates{ { po210, { 803.13 } } };
  for( const SandiaDecay::EnergyIntensityPair &xray : po->xrays )
  {
    IsotopeSearchByEnergyModel::SearchResults answer;
    IsotopeSearchByEnergyModel::nuclidesWithAllEnergies( candidates, { xray.energy, 803.13 }, { 5.0, 1.0 }, 0.0, false,
                                                         nullptr, nullptr, {}, {}, answer );
    BOOST_REQUIRE_EQUAL( answer.size(), 1u );
    BOOST_REQUIRE_EQUAL( answer[0].size(), 2u );
    BOOST_REQUIRE( answer[0][0].m_xray );
    BOOST_CHECK_SMALL( answer[0][0].m_xray->energy - xray.energy, 1.0E-3 );
    BOOST_CHECK_SMALL( answer[0][0].m_distance, 1.0E-3 );
  }//for( loop over x-rays )

  // None are within 1 keV of this
  IsotopeSearchByEnergyModel::SearchResults answer;
  IsotopeSearchByEnergyModel::nuclidesWithAllEnergies( candidates, { 60.0, 803.13 }, { 1.0, 1.0 }, 0.0, false,
                                                       nullptr, nullptr, {}, {}, answer );
  BOOST_CHECK( answer.empty() );
}//BOOST_AUTO_TEST_CASE( testNearestFluorescenceXray )


/** A session, with a flat spectrum displayed. */
struct SessionFixture
{
  unique_ptr<Wt::Test::WTestEnvironment> m_env;
  InterSpecApp *m_app = nullptr;
  unique_ptr<Wt::WApplication::UpdateLock> m_update_lock;
  InterSpec *m_interspec = nullptr;

  explicit SessionFixture( const string &writable_dir )
  {
    set_data_dir();
    InterSpec::setWritableDataDirectory( writable_dir );
    m_env.reset( new Wt::Test::WTestEnvironment( "", "", Wt::EntryPointType::Application ) );
    m_env->setAppRoot( SpecUtils::lexically_normalize_path( SpecUtils::append_path( InterSpec::staticDataDirectory(), ".." ) ) );
    m_app = new InterSpecApp( *m_env );  //owned by `m_env`
    m_update_lock.reset( new Wt::WApplication::UpdateLock( m_app ) );
    m_interspec = m_app->viewer();
    BOOST_REQUIRE( m_interspec );

    const shared_ptr<SpecUtils::EnergyCalibration> cal = make_shared<SpecUtils::EnergyCalibration>();
    cal->set_polynomial( 3000, { 0.0f, 1.0f }, {} );
    const shared_ptr<SpecUtils::Measurement> meas = make_shared<SpecUtils::Measurement>();
    meas->set_gamma_counts( make_shared<vector<float>>( 3000, 10.0f ), 300.0f, 300.0f );
    meas->set_energy_calibration( cal );
    meas->set_sample_number( 1 );
    const shared_ptr<SpecMeas> spec = make_shared<SpecMeas>();
    spec->add_measurement( meas, true );
    m_interspec->setSpectrum( spec, { 1 }, SpecUtils::SpectrumType::Foreground, {} );
  }//SessionFixture constructor

  ~SessionFixture()
  {
    m_update_lock.reset();
    m_env.reset();
    InterSpec::setWritableDataDirectory( "" );
  }

  /** Lets the session run what other threads post to it, until `done` returns true; false if this takes too long. */
  bool run_posted( const std::function<bool()> &done )
  {
    for( size_t i = 0; i < 1200; ++i )
    {
      m_update_lock.reset();
      m_env->endRequest();
      std::this_thread::sleep_for( std::chrono::milliseconds(50) );
      m_env->startRequest();
      m_update_lock.reset( new Wt::WApplication::UpdateLock( m_app ) );
      if( done() )
        return true;
    }
    return false;
  }//run_posted(...)
};//struct SessionFixture


/** Lets a test use the parts of the tool that the user would click on. */
struct SearchAccess : public IsotopeSearchByEnergy
{
  static RowStretchTreeView *results( IsotopeSearchByEnergy &search ){ return search.*(&SearchAccess::m_results); }
  static shared_ptr<IsotopeSearchByEnergyModel> model( IsotopeSearchByEnergy &search ){ return search.*(&SearchAccess::m_model); }
};//struct SearchAccess


/** Redoing the selection of a result, when there are no results, because the search was not done yet. */
BOOST_AUTO_TEST_CASE( testRedoSelectWithoutResults )
{
  string error_msg;  //must outlive the session
  SessionFixture session( "" );
  IsotopeSearchByEnergy * const search = session.m_interspec->nuclideSearch();
  UndoRedoManager * const undo_manager = session.m_interspec->undoRedoManager();
  BOOST_REQUIRE( search && undo_manager && session.m_interspec->referenceLinesWidget() );
  RowStretchTreeView * const results = SearchAccess::results( *search );
  const shared_ptr<IsotopeSearchByEnergyModel> model = SearchAccess::model( *search );
  BOOST_REQUIRE( results && model );

  session.m_interspec->messageLogged().connect( session.m_interspec, [&error_msg]( const Wt::WString &msg, int ){
    if( SpecUtils::icontains( msg.toUTF8(), "error" ) )
      error_msg += msg.toUTF8();
  } );

  search->search_categories();
  const auto start_search = [&]( const double energy ){
    UndoRedoManager::EventLoopSentry sentry;
    search->searches().at(0)->setEnergy( energy );
    search->searches().at(0)->setWindow( 1.0 );
    search->startSearch( false );
  };

  start_search( 661.66 );
  BOOST_REQUIRE( session.run_posted( [&]() -> bool { return (model->rowCount() > 0); } ) );
  const Wt::WModelIndex first_row = model->index( 0, 0 );
  BOOST_REQUIRE( model->nuclide( first_row ) );
  {
    UndoRedoManager::EventLoopSentry sentry;
    results->setSelectedIndexes( { first_row } );
  }

  start_search( 54321.0 );
  BOOST_REQUIRE( session.run_posted( [&]() -> bool { return (model->rowCount() == 0); } ) );

  // An index of a row that does not exist any more
  BOOST_CHECK_NO_THROW( BOOST_CHECK( !model->nuclide( first_row ) ) );
  BOOST_CHECK_NO_THROW( BOOST_CHECK( !model->xrayElement( first_row ) ) );
  BOOST_CHECK_NO_THROW( BOOST_CHECK( !model->reaction( first_row ) ) );
  BOOST_CHECK_NO_THROW( BOOST_CHECK_EQUAL( model->assumedAge( first_row ), -1.0 ) );

  // Undo the last search, and the selection, and then redo the selection before the undone search has its results
  for( const bool undo : { true, true, false } )
  {
    UndoRedoManager::EventLoopSentry sentry;
    if( undo )
      undo_manager->executeUndo();
    else
      undo_manager->executeRedo();
  }
  BOOST_REQUIRE_EQUAL( model->rowCount(), 0 );
  BOOST_CHECK_EQUAL( error_msg, "" );
  BOOST_CHECK( results->selectedIndexes().empty() );

  // The results do still arrive, and redoing the selection when they are there does select the row
  BOOST_REQUIRE( session.run_posted( [&]() -> bool { return (model->rowCount() > 0); } ) );
  for( const bool undo : { true, false } )
  {
    UndoRedoManager::EventLoopSentry sentry;
    if( undo )
      undo_manager->executeUndo();
    else
      undo_manager->executeRedo();
  }
  BOOST_REQUIRE_EQUAL( results->selectedIndexes().size(), 1u );
  BOOST_CHECK_EQUAL( results->selectedIndexes().begin()->row(), 0 );
  BOOST_CHECK_EQUAL( error_msg, "" );
}//BOOST_AUTO_TEST_CASE( testRedoSelectWithoutResults )


BOOST_AUTO_TEST_CASE( NuclideNames )
{
  set_data_dir();
  const SandiaDecay::SandiaDecayDataBase * const db = DecayDataBaseServer::database();
  BOOST_REQUIRE( db );

  const pair<string,string> names[] = {
    // The isomer flag between the mass number and the element
    { "99mTc", "Tc99m" }, { "137mBa", "Ba137m" }, { "166mHo", "Ho166m" }, { "242mAm", "Am242m" }, { "93mMo", "Mo93m" },
    { "178m2Hf", "Hf178m2" }, { "99m-Tc", "Tc99m" }, { "99mTechnetium", "Tc99m" },
    { "Tc99m", "Tc99m" }, { "Tc-99m", "Tc99m" }, { "99Tc", "Tc99" }, { "Tc99 meta", "Tc99m" },
    { "Tc99 metastable", "Tc99m" }, { "Hf178 meta2", "Hf178m2" },

    // Elements that start with an "m"
    { "56Mn", "Mn56" }, { "28Mg", "Mg28" }, { "99Mo", "Mo99" }, { "99mo", "Mo99" }, { "256Md", "Md256" },

    // "metal" does not mean metastable
    { "U235 metal", "U235" }, { "Pu239 metal", "Pu239" }, { "uranium 238 metal", "U238" }, { "In115 metallic", "In115" },

    // Times, activities, and masses are not nuclides
    { "115min", "" }, { "99 mTcx", "" }, { "28mCi", "" }
  };

  for( const pair<string,string> &val : names )
  {
    const SandiaDecay::Nuclide * const nuc = db->nuclide( val.first );
    const string symbol = nuc ? nuc->symbol : string();
    BOOST_CHECK_MESSAGE( symbol == val.second, "'" << val.first << "' was read as '" << symbol
                         << "', but expected '" << val.second << "'" );
  }
}//BOOST_AUTO_TEST_CASE( NuclideNames )


// A data file that can not be used must be reported, and leave the database empty.
BOOST_AUTO_TEST_CASE( InvalidDecayXml )
{
  const auto num_nuclides = []( const string &xml ) -> size_t {
    vector<char> data( begin(xml), end(xml) );
    data.push_back( '\0' );
    SandiaDecay::SandiaDecayDataBase db;
    db.initialize( data );
    BOOST_CHECK_EQUAL( db.initialized(), !db.nuclides().empty() );
    return db.nuclides().size();
  };

  // Used to crash
  BOOST_CHECK_EQUAL( num_nuclides( "" ), 0 );
  BOOST_CHECK_EQUAL( num_nuclides( "<!-- nothing here -->" ), 0 );
  BOOST_CHECK_EQUAL( num_nuclides( "<document></document>" ), 0 );

  // More transitions than there is room for would leave the nuclides pointing to freed memory
  const auto doc_with_transitions = []( const size_t num ) -> string {
    string xml = "<document>"
      "<nuclide symbol=\"Co60\" atomicNumber=\"27\" massNumber=\"60\" isomerNumber=\"0\" atomicMass=\"59.9\" halfLife=\"1.66E8\"/>"
      "<nuclide symbol=\"Ni60\" atomicNumber=\"28\" massNumber=\"60\" isomerNumber=\"0\" atomicMass=\"59.9\" halfLife=\"INF\"/>";
    for( size_t i = 0; i < num; ++i )
      xml += "<transition parent=\"Co60\" child=\"Ni60\" mode=\"b-\" branchRatio=\"1.0\"/>";
    return xml + "</document>";
  };

  BOOST_CHECK_EQUAL( num_nuclides( doc_with_transitions(1) ), 2 );
  BOOST_CHECK_EQUAL( num_nuclides( doc_with_transitions(4300) ), 2 );
  BOOST_CHECK_EQUAL( num_nuclides( doc_with_transitions(4301) ), 0 );
}//BOOST_AUTO_TEST_CASE( InvalidDecayXml )
