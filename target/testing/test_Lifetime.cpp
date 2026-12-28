/* InterSpec: an application to analyze spectral gamma radiation data.

 Tests written for the review of object lifetimes and thread safety of 2026-12-25.  Each case makes one sequence
 of events that the review found to go wrong; they are made to be run one at a time, under AddressSanitizer:

   ASAN_OPTIONS="detect_container_overflow=0:detect_odr_violation=0:print_stacktrace=1" \
     ./test_Lifetime --run_test=NAME -- --datadir=/path/to/data

 A case that shows its defect ends the program (a memory error, or the watchdog reporting a deadlock).
 */

#include "InterSpec_config.h"

#include <map>
#include <mutex>
#include <atomic>
#include <chrono>
#include <future>
#include <memory>
#include <string>
#include <thread>
#include <vector>
#include <fstream>
#include <sstream>
#include <cstdlib>
#include <iostream>
#include <typeinfo>
#include <filesystem>
#include <functional>

#define BOOST_TEST_MODULE Lifetime_suite
#include <boost/test/included/unit_test.hpp>

#include <Wt/WText.h>
#include <Wt/WServer.h>
#include <Wt/WComboBox.h>
#include <Wt/Json/Array.h>
#include <Wt/Json/Value.h>
#include <Wt/WIOService.h>
#include <Wt/WApplication.h>
#include <Wt/WPushButton.h>
#include <Wt/Json/Serializer.h>
#include <Wt/WContainerWidget.h>
#include <Wt/Test/WTestEnvironment.h>

#include "SpecUtils/SpecFile.h"
#include "SpecUtils/Filesystem.h"
#include "SpecUtils/StringAlgo.h"

#include "InterSpec/PeakDef.h"
#include "InterSpec/AppUtils.h"
#include "InterSpec/SpecMeas.h"
#include "InterSpec/PeakModel.h"
#include "InterSpec/InterSpec.h"
#include "InterSpec/AuxWindow.h"
#include "InterSpec/WidgetUtils.h"
#include "InterSpec/InterSpecApp.h"
#include "InterSpec/SimpleDialog.h"
#include "InterSpec/InterSpecServer.h"
#include "InterSpec/UserPreferences.h"
#include "InterSpec/SpecMeasManager.h"
#include "InterSpec/UndoRedoManager.h"
#include "InterSpec/PeakSearchGuiUtils.h"
#include "InterSpec/SpectraFileModel.h"
#include "InterSpec/IsotopeSearchByEnergy.h"
#include "InterSpec/DecayDataBaseServer.h"
#include "InterSpec/SpecFileQueryDbCache.h"
#include "InterSpec/FileDragUploadResource.h"
#include "InterSpec/D3SpectrumDisplayDiv.h"
#include "InterSpec/GammaInteractionCalc.h"
#include "InterSpec/IsotopeSearchByEnergyModel.h"

#if( USE_REMOTE_RID )
#include "InterSpec/RemoteRid.h"
#include "InterSpec/ExternalRidResult.h"
#endif

#if( USE_REL_ACT_TOOL )
#include "InterSpec/RelActManualGui.h"
#include "InterSpec/RelActCalcManual.h"
#endif

#if( USE_BATCH_GUI_TOOLS )
#include "InterSpec/BatchRelActAuto.h"
#include "InterSpec/BatchGuiAnaWidget.h"
#endif

#if( USE_LLM_INTERFACE )
#include "InterSpec/LlmConfig.h"
#include "InterSpec/LlmInterface.h"
#include "InterSpec/LlmSubAgentFollowup.h"
#include "InterSpec/LlmConversationHistory.h"
#endif

using namespace std;

// Access to what WResource::handle(...) uses to keep a resource alive during a request (naming a private member in an
//  explicit instantiation is allowed)
template<class Tag, typename Tag::type M> struct MemberAccess { friend typename Tag::type get( Tag ){ return M; } };
struct ResourceUseCount { typedef int Wt::WResource::*type; friend type get( ResourceUseCount ); };
struct ResourceUseDone { typedef std::condition_variable_any Wt::WResource::*type; friend type get( ResourceUseDone ); };
struct ResourceMutex { typedef std::shared_ptr<std::recursive_mutex> Wt::WResource::*type; friend type get( ResourceMutex ); };
template struct MemberAccess<ResourceUseCount, &Wt::WResource::useCount_>;
template struct MemberAccess<ResourceUseDone, &Wt::WResource::useDone_>;
template struct MemberAccess<ResourceMutex, &Wt::WResource::mutex_>;
// Access to the mutex that the SpecMeasManager locks to open a file, or when it is destroyed
struct DestructMutex { typedef std::shared_ptr<std::mutex> SpecMeasManager::*type; friend type get( DestructMutex ); };
template struct MemberAccess<DestructMutex, &SpecMeasManager::m_destructMutex>;
#if( USE_REMOTE_RID )
// Access to the resources of a session, to find one whose class is only known in RemoteRid.cpp
struct ExposedResources { typedef std::map<std::string,Wt::WResource *> Wt::WApplication::*type; friend type get( ExposedResources ); };
template struct MemberAccess<ExposedResources, &Wt::WApplication::exposedResources_>;
// And to its signals, to do what the browser does when it has the result of an external analysis
struct ExposedSignals { typedef std::map<std::string,Wt::EventSignalBase *> Wt::WApplication::*type; friend type get( ExposedSignals ); };
template struct MemberAccess<ExposedSignals, &Wt::WApplication::exposedSignals_>;
#endif

namespace
{
string command_line_arg( const string &prefix )
{
  const int argc = boost::unit_test::framework::master_test_suite().argc;
  char ** const argv = boost::unit_test::framework::master_test_suite().argv;
  for( int i = 1; i < argc; ++i )
  {
    if( SpecUtils::istarts_with( string(argv[i]), prefix ) )
      return string(argv[i]).substr( prefix.size() );
  }
  return "";
}

void set_data_dir()
{
  static bool s_have_set = false;
  if( s_have_set )
    return;
  s_have_set = true;
  const string datadir = command_line_arg( "--datadir=" );
  BOOST_REQUIRE_MESSAGE( SpecUtils::is_file( SpecUtils::append_path(datadir, "sandia.decay.xml") ),
                         "sandia.decay.xml not in '" << datadir << "'" );
  BOOST_REQUIRE_NO_THROW( InterSpec::setStaticDataDirectory( datadir ) );
  BOOST_REQUIRE( DecayDataBaseServer::database() );
}

/** Ends the program, saying `what` is stuck, unless destroyed within the time. */
class Watchdog
{
  std::promise<void> m_done;
  std::thread m_thread;
public:
  Watchdog( const string &what, const std::chrono::seconds wait )
  {
    std::shared_future<void> done = m_done.get_future().share();
    m_thread = std::thread( [done, what, wait](){
      if( done.wait_for( wait ) == std::future_status::ready )
        return;
      cerr << "\n\n**** WATCHDOG: deadlock: " << what << " ****\n" << endl;
      const string cmd = "sample " + std::to_string( getpid() ) + " 1 -mayDie 2>/dev/null | head -400 > /tmp/lifetime_deadlock_"
                         + std::to_string( getpid() ) + ".txt";
      if( std::getenv( "LIFETIME_SAMPLE" ) )
        std::system( cmd.c_str() );
      std::_Exit( 99 );
    } );
  }
  ~Watchdog(){ m_done.set_value(); m_thread.join(); }
};//class Watchdog


/** The token the session of SessionFixture is opened with, as a native launcher does. */
const char * const ns_session_token = "test-lifetime-token";

/** The JSON array a native launcher gives to `open_file_in_session`; the backslashes of a Windows path get escaped. */
string json_file_list( const string &path )
{
  Wt::Json::Array files;
  files.push_back( Wt::Json::Value( Wt::WString::fromUTF8(path) ) );
  return Wt::Json::serialize( files );
}


class SessionFixture
{
public:
  unique_ptr<Wt::Test::WTestEnvironment> m_env;
  InterSpecApp *m_app = nullptr;
  unique_ptr<Wt::WApplication::UpdateLock> m_lock;

  SessionFixture()
  {
    set_data_dir();
    const string app_root = SpecUtils::append_path( InterSpec::staticDataDirectory(), ".." );
    m_env.reset( new Wt::Test::WTestEnvironment( "", "", Wt::EntryPointType::Application ) );
    m_env->setAppRoot( SpecUtils::lexically_normalize_path( app_root ) );
    m_env->setParameterMap( { {"externalid", {ns_session_token}} } );
    m_app = new InterSpecApp( *m_env );
    m_lock.reset( new Wt::WApplication::UpdateLock( m_app ) );
    BOOST_REQUIRE( m_app->viewer() );
    UserPreferences::setPreferenceValue<bool>( "AutoSaveSpectraToDb", false, m_app->viewer() );
  }

  ~SessionFixture()
  {
    end_session();
  }

  void end_session()
  {
    m_lock.reset();
    m_env.reset();
    m_app = nullptr;
  }

  /** Lets the session run what other threads have posted to it, `num` times 20 ms, or until `done`. */
  void pump( const int num, const std::function<bool()> &done = nullptr )
  {
    for( int i = 0; (i < num) && !(done && done()); ++i )
    {
      m_lock.reset();
      m_env->endRequest();
      std::this_thread::sleep_for( std::chrono::milliseconds(20) );
      m_env->startRequest();
      m_lock.reset( new Wt::WApplication::UpdateLock( m_app ) );
    }
  }

  shared_ptr<SpecMeas> load_spectrum()
  {
    const string path = SpecUtils::append_path( InterSpec::staticDataDirectory(),
                                "reference_spectra/Common_Field_Nuclides/Detective X/Br82_Unshielded.txt" );
    const auto meas = make_shared<SpecMeas>();
    BOOST_REQUIRE( meas->load_file( path, SpecUtils::ParserType::Auto, path ) );
    m_app->viewer()->setSpectrum( meas, { *begin(meas->sample_numbers()) }, SpecUtils::SpectrumType::Foreground, {} );
    return meas;
  }

  /** The chart of the main window. */
  D3SpectrumDisplayDiv *main_chart()
  {
    const std::function<D3SpectrumDisplayDiv *(Wt::WWidget *)> find = [&find]( Wt::WWidget *w ) -> D3SpectrumDisplayDiv * {
      if( D3SpectrumDisplayDiv * const chart = dynamic_cast<D3SpectrumDisplayDiv *>( w ) )
        return chart;
      for( Wt::WWidget * const child : w->children() )
      {
        if( D3SpectrumDisplayDiv * const chart = find( child ) )
          return chart;
      }
      return nullptr;
    };
    return find( m_app->viewer() );
  }

  void clear_session()
  {
    m_app->miscSignalHandler( "clearSession" );
  }

  /** The number of windows and dialogs there are. */
  size_t num_dialogs() const
  {
    size_t num = 0;
    for( Wt::WWidget * const w : m_app->domRoot()->children() )
      num += (dynamic_cast<AuxWindow *>(w) || dynamic_cast<SimpleDialog *>(w));
    return num;
  }

  size_t num_peaks() const
  {
    const shared_ptr<const deque<shared_ptr<const PeakDef>>> peaks = m_app->viewer()->peakModel()->peaks();
    return peaks ? peaks->size() : size_t(0);
  }

  /** Runs `fcn` in another thread, while the session is free to run what gets posted to it. */
  void run_outside_session( const std::function<void()> &fcn )
  {
    Watchdog dog( "a thread outside of the session waits for it", std::chrono::seconds(60) );
    std::atomic<bool> done{ false };
    std::thread other( [&](){ fcn(); done = true; } );
    pump( 1500, [&done](){ return done.load(); } );
    BOOST_CHECK( done );
    other.join();
  }
};//class SessionFixture


/** Runs `fcn` on the server's threads and waits for all work given to them before it. */
void wait_for_workers()
{
  // Every thread of the pool is given something that waits for the others
  Wt::WIOService &io = Wt::WServer::instance()->ioService();
  const int n = std::max( 1, io.threadCount() );
  auto count = make_shared<std::atomic<int>>( 0 );
  vector<std::future<void>> done;
  for( int i = 0; i < n; ++i )
  {
    auto p = make_shared<std::promise<void>>();
    done.push_back( p->get_future() );
    boost::asio::post( io, [p, count, n](){
      ++(*count);
      for( int t = 0; (t < 30000) && (count->load() < n); ++t )
        std::this_thread::sleep_for( std::chrono::milliseconds(1) );
      p->set_value();
    } );
  }
  for( std::future<void> &f : done )
    f.wait();
}


/** Keeps all threads of the server busy, so they only get to what is given to them after this once it is destroyed. */
class BusyWorkers
{
  std::promise<void> m_done;
public:
  BusyWorkers()
  {
    const std::shared_future<void> done = m_done.get_future().share();
    Wt::WIOService &io = Wt::WServer::instance()->ioService();
    for( int i = 0; i < io.threadCount(); ++i )
      boost::asio::post( io, [done](){ done.wait(); } );
  }
  ~BusyWorkers(){ m_done.set_value(); }
};//class BusyWorkers


/** The nuclide search tool, used like the user does. */
struct NuclideSearchAccess : public IsotopeSearchByEnergy
{
  /** Reads in the categories, as when the tool is first shown. */
  static void render_first( IsotopeSearchByEnergy &tool ){ (tool.*(&NuclideSearchAccess::render))( Wt::RenderFlag::Full ); }
  static bool searching( IsotopeSearchByEnergy &tool ){ return !(tool.*(&NuclideSearchAccess::m_searching))->isHidden(); }

  /** The energy of the first result, or zero if there is none. */
  static double first_result( IsotopeSearchByEnergy &tool )
  {
    const shared_ptr<IsotopeSearchByEnergyModel> model = tool.*(&NuclideSearchAccess::m_model);
    if( !model->rowCount() )
      return 0.0;
    return stod( Wt::asString( model->data( model->index( 0, IsotopeSearchByEnergyModel::Energy ) ) ).toUTF8() );
  }
};//struct NuclideSearchAccess


#if( USE_REL_ACT_TOOL )
/** The "Isotopics from peaks" tool, used like the user does. */
struct RelActManualAccess : public RelActManualGui
{
  /** Selects an order for the equation, which starts a calculation, as the event loop does after the event. */
  static void set_order( RelActManualGui &tool, const int index )
  {
    (tool.*(&RelActManualAccess::m_relEffEqnOrder))->setCurrentIndex( index );
    (tool.*(&RelActManualAccess::relEffEqnOrderChanged))();
    (tool.*(&RelActManualAccess::render))( Wt::RenderFlag::Update );
  }
};//struct RelActManualAccess
#endif
}//namespace


/** "Search for peaks", then "Clear Session..." while the search goes on. */
BOOST_FIXTURE_TEST_CASE( PeakSearchThenClearSession, SessionFixture )
{
  load_spectrum();
  PeakSearchGuiUtils::automated_search_for_peaks( m_app->viewer(), true );
  clear_session();
  const size_t num_before = num_dialogs();
  wait_for_workers();
  pump( 50 );
  BOOST_CHECK( m_app->viewer() );
  BOOST_CHECK_EQUAL( num_dialogs(), num_before );  //The new viewer is not told about the search

  // And without clearing the session, the peaks found are shown in a window, instead of the dialog to wait
  load_spectrum();
  PeakSearchGuiUtils::automated_search_for_peaks( m_app->viewer(), true );
  BOOST_CHECK_EQUAL( num_dialogs(), num_before + 1 );
  const std::function<Wt::WWidget *()> results_window = [this]() -> Wt::WWidget * {
    for( Wt::WWidget * const w : m_app->domRoot()->children() )
    {
      if( dynamic_cast<AuxWindow *>(w) )
        return w;
    }
    return nullptr;
  };
  pump( 1500, [&](){ return !!results_window(); } );
  BOOST_CHECK( results_window() );
}


/** Dragging out a ROI, then "Clear Session..." before the fit is done. */
BOOST_FIXTURE_TEST_CASE( DragRoiThenClearSession, SessionFixture )
{
  load_spectrum();
  D3SpectrumDisplayDiv * const chart = main_chart();
  BOOST_REQUIRE( chart );
  chart->performDragCreateRoiWork( 540.0, 570.0, -1, false, -1.0, -1.0, SpecUtils::SpectrumType::Foreground );
  clear_session();
  m_lock.reset();
  m_env->endRequest();
  wait_for_workers();
  m_env->startRequest();
  m_lock.reset( new Wt::WApplication::UpdateLock( m_app ) );
  pump( 5 );
}


/** Dragging out a ROI: the last fit of a drag adds the peaks last shown. */
BOOST_FIXTURE_TEST_CASE( DragRoiAddsPeaksLastShown, SessionFixture )
{
  load_spectrum();
  D3SpectrumDisplayDiv * const chart = main_chart();
  BOOST_REQUIRE( chart );
  const auto pump_until_fit = [this](){
    m_lock.reset();
    m_env->endRequest();
    wait_for_workers();
    m_env->startRequest();
    m_lock.reset( new Wt::WApplication::UpdateLock( m_app ) );
    pump( 5 );
  };

  const auto foreground = SpecUtils::SpectrumType::Foreground;
  chart->performDragCreateRoiWork( 540.0, 566.0, -1, false, -1.0, -1.0, foreground );
  pump_until_fit();
  BOOST_CHECK_EQUAL( num_peaks(), 0 );
  chart->performDragCreateRoiWork( 545.0, 565.0, 1, true, -1.0, -1.0, foreground );
  pump_until_fit();
  BOOST_REQUIRE_EQUAL( num_peaks(), 1 );
  const shared_ptr<const PeakDef> peak = m_app->viewer()->peakModel()->peaks()->front();
  BOOST_CHECK_CLOSE( peak->mean(), 554.35, 0.1 );
  BOOST_CHECK_CLOSE( peak->lowerX(), 540.0, 0.3 );  //of the first fit
  BOOST_CHECK_CLOSE( peak->upperX(), 566.0, 0.3 );

  // The peaks shown are for one drag only
  chart->performDragCreateRoiWork( 610.0, 626.0, 1, true, -1.0, -1.0, foreground );
  pump_until_fit();
  BOOST_REQUIRE_EQUAL( num_peaks(), 2 );
  BOOST_CHECK_CLOSE( m_app->viewer()->peakModel()->peaks()->back()->mean(), 619.1, 0.1 );
}


/** Dragging out a ROI, then the session ends before the fit is done. */
BOOST_FIXTURE_TEST_CASE( DragRoiThenSessionEnds, SessionFixture )
{
  load_spectrum();
  D3SpectrumDisplayDiv * const chart = main_chart();
  BOOST_REQUIRE( chart );
  // The server's threads are busy with something else, so the fits only get their turn a little later
  Wt::WIOService &io = Wt::WServer::instance()->ioService();
  for( int i = 0; i < io.threadCount(); ++i )
    boost::asio::post( io, [](){ std::this_thread::sleep_for( std::chrono::seconds(4) ); } );
  for( int i = 0; i < 4; ++i )
    chart->performDragCreateRoiWork( 540.0, 570.0 + i, -1, false, -1.0, -1.0, SpecUtils::SpectrumType::Foreground );
  end_session();
}


/** A spectrum is loaded with the Welcome window open, and the session cleared before the posted closing of it. */
BOOST_FIXTURE_TEST_CASE( WelcomeThenClearSession, SessionFixture )
{
  const size_t num_before = num_dialogs();
  m_app->viewer()->showWelcomeDialog( true );
  load_spectrum();
  clear_session();
  pump( 10 );

  // And without clearing the session, the window is closed
  m_app->viewer()->showWelcomeDialog( true );
  BOOST_CHECK_EQUAL( num_dialogs(), num_before + 1 );
  load_spectrum();
  pump( 10 );
  BOOST_CHECK_EQUAL( num_dialogs(), num_before );
}


/** At the start of a session the Welcome window is made in a post. */
BOOST_FIXTURE_TEST_CASE( ShowWelcomeThenClearSession, SessionFixture )
{
  UserPreferences::setPreferenceValue<bool>( "ShowSplashScreen", true, m_app->viewer() );
  const size_t num_before = num_dialogs();
  m_app->viewer()->showWelcomeDialog( false );
  clear_session();
  pump( 1 );
  BOOST_CHECK_EQUAL( num_dialogs(), num_before );
  
  m_app->viewer()->showWelcomeDialog( false );
  pump( 10 );
  BOOST_CHECK_EQUAL( num_dialogs(), num_before + 1 );
}


/** A large file is dropped, for which a dialog is shown while it is parsed; the session is cleared, or ends, before that.
 The uploaded copy of the file must be there until it is parsed, and be deleted in all cases.
 */
BOOST_FIXTURE_TEST_CASE( DropLargeFileThenClearSession, SessionFixture )
{
  // All .txt files are treated as large ones, as they may take long to parse
  const string original = SpecUtils::append_path( InterSpec::staticDataDirectory(),
                                "reference_spectra/Common_Field_Nuclides/Detective X/Br82_Unshielded.txt" );
  const auto foreground = SpecUtils::SpectrumType::Foreground;
  const size_t num_before = num_dialogs();

  string path;
  const auto drop_copy = [&](){
    path = SpecUtils::temp_file_name( "dropped", InterSpecApp::tempDirectory() );
    BOOST_REQUIRE( std::filesystem::copy_file( original, path ) );
    m_app->viewer()->fileManager()->handleFileDrop( "Br82.txt", path, foreground,
                                                    std::make_shared<const SpooledFile>( path ) );
    BOOST_CHECK( SpecUtils::is_file( path ) );
  };

  drop_copy();
  BOOST_CHECK_EQUAL( num_dialogs(), num_before + 1 );
  clear_session();
  pump( 20, [&](){ return !SpecUtils::is_file( path ); } );
  pump( 5 );
  BOOST_CHECK( !m_app->viewer()->measurment( foreground ) );
  BOOST_CHECK_EQUAL( num_dialogs(), num_before );
  BOOST_CHECK( !SpecUtils::is_file( path ) );

  drop_copy();
  BOOST_CHECK_EQUAL( num_dialogs(), num_before + 1 );
  pump( 500, [&](){ return !!m_app->viewer()->measurment( foreground ); } );
  pump( 5 );
  BOOST_CHECK( m_app->viewer()->measurment( foreground ) );
  BOOST_CHECK_EQUAL( num_dialogs(), num_before );
  BOOST_CHECK( !SpecUtils::is_file( path ) );

  // The server's threads are busy with something else, so the file only gets its turn after the session has ended
  Wt::WIOService &io = Wt::WServer::instance()->ioService();
  for( int i = 0; i < io.threadCount(); ++i )
    boost::asio::post( io, [](){ std::this_thread::sleep_for( std::chrono::seconds(2) ); } );
  drop_copy();
  end_session();
  for( int i = 0; (i < 100) && SpecUtils::is_file( path ); ++i )
    std::this_thread::sleep_for( std::chrono::milliseconds(50) );
  BOOST_CHECK( !SpecUtils::is_file( path ) );
}


/** The undo history is trimmed 100 ms after it gets too long. */
BOOST_FIXTURE_TEST_CASE( UndoTrimThenClearSession, SessionFixture )
{
  UndoRedoManager * const undo = UndoRedoManager::instance();
  BOOST_REQUIRE( undo );
  UndoRedoManager::setMaxUndoRedoSteps( 5 );
  load_spectrum();
  pump( 3 );
  int num_undone = 0;
  for( int i = 0; i < 40; ++i )
    undo->addUndoRedoStep( [&num_undone](){ ++num_undone; }, [](){}, "Test" );
  pump( 20 );
  for( int i = 0; (i < 100) && undo->canUndo(); ++i )
    undo->executeUndo();
  BOOST_CHECK_EQUAL( num_undone, 5 );

  for( int i = 0; i < 40; ++i )
    undo->addUndoRedoStep( [](){}, [](){}, "Test" );
  clear_session();
  pump( 20 );
  UndoRedoManager::setMaxUndoRedoSteps( 250 );
}


/** Several threads get information for files, as a Spectrum File Query search does. */
BOOST_AUTO_TEST_CASE( FileQueryCacheThreads )
{
  set_data_dir();
  const string dir = SpecUtils::temp_file_name( "lifetime_query", SpecUtils::temp_dir() );
  filesystem::create_directories( dir );
  vector<string> files;
  for( int i = 0; i < 4000; ++i )
  {
    files.push_back( SpecUtils::append_path( dir, "f" + std::to_string(i) + ".txt" ) );
    ofstream f( files.back().c_str() );
    f << "not a spectrum " << i << endl;
  }

  {
    SpecFileQueryDbCache cache( true, dir, {} );
    BOOST_REQUIRE( cache.caching_enabled() );
    std::atomic<size_t> next{ 0 };
    vector<std::thread> threads;
    // Reading ahead is stopped before a search starts, but both use the database the same way
    const vector<string> read_ahead( begin(files) + 3500, end(files) );
    files.resize( 3500 );
    threads.emplace_back( [&](){ cache.cache_results( vector<string>( read_ahead ) ); } );
    for( int t = 0; t < 8; ++t )
      threads.emplace_back( [&](){
        for( size_t i = next++; i < files.size(); i = next++ )
          cache.spec_file_info( files[i] );
      } );
    for( std::thread &t : threads )
      t.join();
  }
  filesystem::remove_all( dir );
}


/** A native launcher (macOS, Electron, ...) looks up the session by its token, and opens a file in it, while the user
 clears the session. */
BOOST_FIXTURE_TEST_CASE( FindInstanceWhileClearing, SessionFixture )
{
  const string path = SpecUtils::append_path( InterSpec::staticDataDirectory(),
                                "reference_spectra/Common_Field_Nuclides/Detective X/Br82_Unshielded.txt" );
  const string session_id = m_app->sessionId();
  Watchdog dog( "InterSpecApp::sessionIdFromExternalToken() against InterSpecApp::setupWidgets()", std::chrono::seconds(60) );
  std::atomic<bool> stop{ false }, found{ true };
  std::atomic<int> num{ 0 }, num_opened{ -100 };
  std::thread launcher( [&](){
    while( !stop )
    {
      InterSpecApp::sessionIdFromExternalToken( "not-a-token" );
      found = (found && (InterSpecApp::sessionIdFromExternalToken( ns_session_token ) == session_id));
      ++num;
    }
  } );
  std::thread opener( [&](){
    num_opened = InterSpecServer::open_file_in_session( ns_session_token, json_file_list(path).c_str() );
  } );

  std::this_thread::sleep_for( std::chrono::milliseconds(200) );  //the file now waits for this session
  BOOST_CHECK_GT( num, 0 );            //but the look-up does not
  BOOST_CHECK_EQUAL( num_opened, -100 );
  clear_session();

  stop = true;
  launcher.join();
  BOOST_CHECK( found );
  pump( 1500, [&](){ return num_opened != -100; } );
  opener.join();
  BOOST_CHECK_EQUAL( num_opened, 1 );
  BOOST_CHECK( m_app->viewer()->measurment( SpecUtils::SpectrumType::Foreground ) );
}


/** What the functions the native launchers use return. */
BOOST_FIXTURE_TEST_CASE( OpenInSessionFromLauncher, SessionFixture )
{
  using InterSpecServer::open_file_in_session;
  using InterSpecServer::pass_app_url_to_session;
  string spectrum = SpecUtils::append_path( InterSpec::staticDataDirectory(),
                                "reference_spectra/Common_Field_Nuclides/Detective X/Br82_Unshielded.txt" );
#ifndef _WIN32
  // On Windows the path has backslashes anyway; elsewhere, a file name can have them
  const string with_backslashes = SpecUtils::temp_file_name( "lifetime_spectrum", SpecUtils::temp_dir() ) + "\\a\\data.txt";
  filesystem::copy_file( spectrum, with_backslashes );
  spectrum = with_backslashes;
#endif
  const string not_spectrum = SpecUtils::temp_file_name( "lifetime_not_spectrum", SpecUtils::temp_dir() ) + ".txt";
  {
    ofstream f( not_spectrum.c_str() );
    f << "This is not a spectrum" << endl;
  }

  int opened = -100, invalid_file = -100, invalid_json = -100;
  bool url_used = false, bad_url_used = true, was_run = false, threw = false;
  const string session_id = m_app->sessionId();
  run_outside_session( [&](){
    opened = open_file_in_session( ns_session_token, json_file_list(spectrum).c_str() );
    invalid_file = open_file_in_session( ns_session_token, json_file_list(not_spectrum).c_str() );
    invalid_json = open_file_in_session( ns_session_token, "not json" );
    url_used = pass_app_url_to_session( ns_session_token, "interspec://decay/chain?nuclide=U238" );
    bad_url_used = pass_app_url_to_session( ns_session_token, "interspec://not-a-tool/abc" );
    bool right_app = false;
    was_run = InterSpecApp::runInSession( session_id, [&right_app]( InterSpecApp *app ){
      right_app = (app && (app == Wt::WApplication::instance()));
    } );
    was_run = (was_run && right_app);
    try
    {
      InterSpecApp::runInSession( session_id, []( InterSpecApp * ){ throw runtime_error( "test" ); } );
    }catch( std::exception &e )
    {
      threw = (string("test") == e.what());
    }
  } );
  BOOST_CHECK_EQUAL( opened, 1 );
  BOOST_CHECK_EQUAL( invalid_file, 0 );
  BOOST_CHECK_EQUAL( invalid_json, -1 );
  BOOST_CHECK( url_used );
  BOOST_CHECK( !bad_url_used );
  BOOST_CHECK( was_run );
  BOOST_CHECK( threw );
  SpecUtils::remove_file( not_spectrum );
#ifndef _WIN32
  SpecUtils::remove_file( with_backslashes );
#endif

  const vector<InterSpecApp::RunningSession> sessions = InterSpecApp::runningSessions();
  BOOST_REQUIRE_EQUAL( sessions.size(), 1 );
  BOOST_CHECK_EQUAL( sessions[0].session_id, session_id );
  BOOST_CHECK_EQUAL( sessions[0].external_token, ns_session_token );
  BOOST_CHECK( sessions[0].start_time == m_app->startTime() );

  // The session ends, while someone waits for it; the server's threads are busy, so it does not get its turn before that
  Watchdog dog( "InterSpecApp::runInSession(), when the session ended", std::chrono::seconds(60) );
  Wt::WIOService &io = Wt::WServer::instance()->ioService();
  for( int i = 0; i < io.threadCount(); ++i )
    boost::asio::post( io, [](){ std::this_thread::sleep_for( std::chrono::seconds(2) ); } );
  bool returned = true, run_after_end = false;
  std::thread waiting( [&](){
    returned = InterSpecApp::runInSession( session_id, [&]( InterSpecApp * ){ run_after_end = true; } );
  } );
  std::this_thread::sleep_for( std::chrono::milliseconds(200) );
  end_session();
  waiting.join();
  BOOST_CHECK( !returned );
  BOOST_CHECK( !run_after_end );
  BOOST_CHECK( InterSpecApp::runningSessions().empty() );
}


/** An upload is received while the window with its resource is closed.  Unless told to keep it, Wt gives up the session
 lock before calling `handleRequest`; if that takes the lock again, the destructor, which has the lock, waits for the
 request, which waits for the lock. */
BOOST_FIXTURE_TEST_CASE( UploadWhileResourceIsDeleted, SessionFixture )
{
  Watchdog dog( "FileDragUploadResource::handleRequest() against ~FileDragUploadResource()", std::chrono::seconds(20) );

  auto resource = make_unique<FileDragUploadResource>();
  FileDragUploadResource * const ptr = resource.get();
  std::atomic<bool> in_use{ false }, closing{ false }, handled{ false };

  m_lock.reset();
  m_env->endRequest();

  // The thread of the upload does what WResource::handle(...) does: with the lock of the session it marks the resource
  //  as in use, lets go of the lock if the resource did not ask to keep it, and calls handleRequest(...).
  std::thread request( [&](){
    m_app->attachThread( true );
    {
      auto lock = make_unique<Wt::WApplication::UpdateLock>( m_app );
      {
        std::unique_lock<std::recursive_mutex> l( *(ptr->*get(ResourceMutex())) );
        ptr->*get(ResourceUseCount()) += 1;
      }
      in_use = true;
      if( ptr->takesUpdateLock() )
      {
        std::this_thread::sleep_for( std::chrono::milliseconds(200) );  //the other request now waits for the lock
      }else
      {
        lock.reset();
        while( !closing )
          std::this_thread::yield();
      }
      std::stringstream strm;
      ptr->write( strm );
      handled = true;
      std::unique_lock<std::recursive_mutex> l( *(ptr->*get(ResourceMutex())) );
      ptr->*get(ResourceUseCount()) -= 1;
      (ptr->*get(ResourceUseDone())).notify_one();
    }
    m_app->attachThread( false );
  } );
  while( !in_use )
    std::this_thread::yield();

  m_env->startRequest();       // Another request of the session was waiting for the lock, and gets it ...
  closing = true;
  BOOST_CHECK( handled );      // (once the upload is done, as that kept the lock)
  resource.reset();            // ... and it closes the window, or clears the session
  m_env->endRequest();
  request.join();
  m_env->startRequest();
  m_lock.reset( new Wt::WApplication::UpdateLock( m_app ) );
}


/** A file dropped on the app is opened by the request that uploads it. */
BOOST_FIXTURE_TEST_CASE( UploadedFileIsOpened, SessionFixture )
{
  const string orig = SpecUtils::append_path( InterSpec::staticDataDirectory(),
                                "reference_spectra/Common_Field_Nuclides/Detective X/Br82_Unshielded.txt" );
  SpecMeas meas;
  BOOST_REQUIRE( meas.load_file( orig, SpecUtils::ParserType::Auto, orig ) );
  const string spool_name = SpecUtils::temp_file_name( "lifetime_upload", SpecUtils::temp_dir() );
  BOOST_REQUIRE( meas.save2012N42File( spool_name ) );

  FileDragUploadResource * const resource = m_app->viewer()->fileManager()->foregroundDragNDrop();
  BOOST_REQUIRE( resource );
  BOOST_CHECK( resource->takesUpdateLock() );  //so Wt calls `handleRequest` with the lock, as we have here

  Wt::Http::UploadedFileMap files;
  files.insert( { "file", Wt::Http::UploadedFile( spool_name, "Br82.n42", "" ) } );
  std::stringstream strm;
  resource->write( strm, Wt::Http::ParameterMap(), files );
  const shared_ptr<SpecMeas> opened = m_app->viewer()->measurment( SpecUtils::SpectrumType::Foreground );
  BOOST_REQUIRE( opened );
  BOOST_CHECK_CLOSE( opened->gamma_count_sum(), meas.gamma_count_sum(), 0.01 );
}


#if( USE_REMOTE_RID )
/** The browser gets the file for an external analysis, while the session is busy, or closes the tool: the request must
 not need the lock of the session, as the destructor of the resource waits for the request. */
BOOST_FIXTURE_TEST_CASE( ExternalRidInputWithoutSessionLock, SessionFixture )
{
  load_spectrum();
  InterSpec * const viewer = m_app->viewer();
  UserPreferences::setPreferenceValue<int>( "AlwaysCallExternalRid",
                                  static_cast<int>(ExternalRidAuotCallPref::AlwaysUseRestWithToast), viewer );
  UserPreferences::setPreferenceValue<string>( "ExternalRidUrl", "http://localhost:1", viewer );
  RemoteRid::startAutomatedOnLoadAnalysis( viewer );
  UserPreferences::setPreferenceValue<int>( "AlwaysCallExternalRid", 0, viewer );
  UserPreferences::setPreferenceValue<string>( "ExternalRidUrl", "", viewer );

  Wt::WResource *resource = nullptr;
  Wt::WApplication &app = *m_app;
  for( const auto &id_resource : app.*get(ExposedResources()) )
  {
    if( SpecUtils::contains( typeid(*id_resource.second).name(), "RestRidInputResource" ) )
      resource = id_resource.second;
  }
  BOOST_REQUIRE( resource );
  BOOST_CHECK( !resource->takesUpdateLock() );  //so Wt calls `handleRequest` without the lock

  Watchdog dog( "RestRidInputResource::handleRequest() waits for the session", std::chrono::seconds(20) );
  std::stringstream strm;
  std::thread request( [&](){ resource->write( strm ); } );
  request.join();
  BOOST_CHECK( SpecUtils::contains( strm.str(), "synthesizeBackground" ) );
  BOOST_CHECK( SpecUtils::contains( strm.str(), "<RadInstrumentData" ) );
}
#endif


/** What a posted function captured is let go of with the lock of the session, and not after it, by another thread. */
BOOST_FIXTURE_TEST_CASE( PostedFunctionIsDestroyedInSession, SessionFixture )
{
  std::atomic<int> num_run{ 0 }, num_in_session{ 0 }, num_outside{ 0 };
  const int num_posts = 50;
  for( int i = 0; i < num_posts; ++i )
  {
    const shared_ptr<int> captured( new int( i ), [&]( int *value ){
      (Wt::WApplication::instance() ? num_in_session : num_outside) += 1;
      delete value;
    } );
    AppUtils::post_to_session( m_app->sessionId(), [captured, &num_run](){ num_run += (*captured >= 0); },
                               std::chrono::milliseconds( i % 3 ) );
  }
  pump( 500, [&](){ return (num_in_session + num_outside) == num_posts; } );
  BOOST_CHECK_EQUAL( num_run, num_posts );
  BOOST_CHECK_EQUAL( num_in_session, num_posts );
  BOOST_CHECK_EQUAL( num_outside, 0 );

  // There is no such session
  std::promise<void> fallback_called;
  bool ran = false;
  AppUtils::post_to_session( "not-a-session", [&ran](){ ran = true; }, std::chrono::milliseconds(0),
                             [&fallback_called](){ fallback_called.set_value(); } );
  BOOST_CHECK( fallback_called.get_future().wait_for( std::chrono::seconds(20) ) == std::future_status::ready );
  BOOST_CHECK( !ran );
}


#if( USE_BATCH_GUI_TOOLS && USE_REL_ACT_TOOL )
/** The batch analysis of isotopics, that runs in another thread, must not use the background the user is working with. */
BOOST_FIXTURE_TEST_CASE( BatchIsotopicsCopiesBackground, SessionFixture )
{
  const shared_ptr<SpecMeas> fore = load_spectrum();
  const shared_ptr<SpecMeas> back = make_shared<SpecMeas>();
  back->uniqueCopyContents( *fore );
  back->set_filename( "a_background.n42" );
  const set<int> samples = back->sample_numbers();
  m_app->viewer()->setSpectrum( back, samples, SpecUtils::SpectrumType::Background, {} );
  const auto peak = make_shared<const PeakDef>( 554.0, 1.0, 100.0 );
  back->setPeaks( { peak }, samples );

  const auto widget = m_app->root()->addNew<BatchGuiIsotopicsByNuclidesWidget>();
  const BatchRelActAuto::Options options = widget->getIsotopicsOptions();
  BOOST_CHECK( options.background_subtract );
  BOOST_CHECK( options.background_subtract_samples == samples );
  const shared_ptr<SpecMeas> used = options.cached_background_subtract_spec;
  BOOST_REQUIRE( used );
  BOOST_CHECK( used != back );
  BOOST_CHECK_EQUAL( used->filename(), "a_background.n42" );
  BOOST_CHECK_EQUAL( used->gamma_count_sum(), back->gamma_count_sum() );

  back->setPeaks( {}, samples );
  BOOST_REQUIRE( used->peaks( samples ) );
  BOOST_CHECK_EQUAL( used->peaks( samples )->size(), 1 );
}
#endif


#if( USE_LLM_INTERFACE )
/** "Ask Followup Question", whose LlmInterface was made for an InterSpec that is then replaced. */
BOOST_FIXTURE_TEST_CASE( LlmInterfaceOutlivesInterSpec, SessionFixture )
{
  const string config_dir = SpecUtils::temp_file_name( "lifetime_llm", SpecUtils::temp_dir() );
  BOOST_REQUIRE( SpecUtils::create_directory( config_dir ) == 1 );
  {
    ofstream out( SpecUtils::append_path( config_dir, "llm_config.xml" ).c_str() );
    out << "<LlmConfig version=\"0\"><LlmApi version=\"1\"><Enabled>true</Enabled><ApiProvider active=\"true\">"
           "<ApiEndpoint>http://localhost:1/v1/chat/completions</ApiEndpoint><BearerToken>x</BearerToken>"
           "<Model active=\"true\"><Name>test-model</Name></Model></ApiProvider></LlmApi>"
           "<McpServer version=\"1\"><Enabled>false</Enabled><BearerToken>x</BearerToken></McpServer></LlmConfig>";
  }
  LlmConfig::setConfigDirectory( config_dir );
  const std::shared_ptr<const LlmConfig> config = LlmConfig::load();
  BOOST_REQUIRE( config && config->llmApi.enabled );
  const size_t num_before = num_dialogs();
  const shared_ptr<LlmInteraction> interaction = LlmInteraction::createUserInteractionForMainConvo( "A question" );
  LlmSubAgentFollowup::start( interaction );
  BOOST_CHECK_EQUAL( num_dialogs(), num_before + 1 );
  clear_session();
  pump( 1 );
  BOOST_CHECK_EQUAL( num_dialogs(), num_before );

  // The user closes the dialog, and clears the session before the post that then deletes the LlmSubAgentFollowup
  for( const bool clear : { true, false } )
  {
    LlmSubAgentFollowup::start( interaction );
    SimpleDialog *dialog = nullptr;  //the last one
    for( Wt::WWidget * const w : m_app->domRoot()->children() )
    {
      if( dynamic_cast<SimpleDialog *>( w ) )
        dialog = dynamic_cast<SimpleDialog *>( w );
    }
    BOOST_REQUIRE( dialog );
    Wt::WPushButton *cancel = nullptr;
    for( Wt::WWidget * const w : dialog->footer()->children() )
    {
      Wt::WPushButton * const button = dynamic_cast<Wt::WPushButton *>( w );
      if( button && (button->text() == "Cancel") )
        cancel = button;
    }
    BOOST_REQUIRE( cancel );
    cancel->clicked().emit( Wt::WMouseEvent() );
    if( clear )
      clear_session();
    pump( 5 );
    BOOST_CHECK_EQUAL( num_dialogs(), num_before );
  }//for( const bool clear : { true, false } )

  LlmSubAgentFollowup::start( interaction );
  end_session();
}
#endif


/** A widget removed for deletion on the next pass of the event loop, when the session ends before that. */
BOOST_FIXTURE_TEST_CASE( RemoveLaterThenSessionEnds, SessionFixture )
{
  Wt::WContainerWidget * const parent = m_app->root()->addNew<Wt::WContainerWidget>();
  Wt::WContainerWidget * const child = parent->addNew<Wt::WContainerWidget>();
  child->addNew<Wt::WPushButton>( "A button" )->clicked().connect( [](){} );
  Wt::WApplication::instance()->processEvents();
  WidgetUtils::removeWidgetLater( child );
  end_session();
}


/** A file no longer displayed is written to a temporary file by another thread, which then has the last reference to
 it: its destructor calls back into the header of the file, from that thread; meanwhile the file is closed. */
BOOST_FIXTURE_TEST_CASE( FileClosedWhileSavedToTemp, SessionFixture )
{
  const string path = SpecUtils::append_path( InterSpec::staticDataDirectory(),
                                "reference_spectra/Common_Field_Nuclides/Detective X/Br82_Unshielded.txt" );
  SpecMeas orig;
  BOOST_REQUIRE( orig.load_file( path, SpecUtils::ParserType::Auto, path ) );

  for( int i = 0; i < 400; ++i )
  {
    auto header = make_shared<SpectraFileHeader>( false, m_app->viewer() );
    auto meas = make_shared<SpecMeas>();
    meas->uniqueCopyContents( orig );
    header->setFile( "a_file.n42", meas );
    header->saveToFileSystem( meas );
    meas.reset();
    std::this_thread::sleep_for( std::chrono::microseconds( 250*(i % 100) ) );
    header.reset();
  }
  wait_for_workers();

  // If the file is not closed, what was changed while it was written is not lost, although only the writing thread has it then
  auto header = make_shared<SpectraFileHeader>( false, m_app->viewer() );
  {
    auto meas = make_shared<SpecMeas>();
    meas->uniqueCopyContents( orig );
    header->setFile( "a_file.n42", meas );
    header->saveToFileSystem( meas );
    meas->set_measurement_location_name( "Changed later" );
  }
  wait_for_workers();
  BOOST_CHECK( !header->measurementIfInMemory() );
  const shared_ptr<SpecMeas> reopened = header->parseFile();
  BOOST_REQUIRE( reopened );
  BOOST_CHECK_EQUAL( reopened->measurement_location_name(), "Changed later" );

  // The header is let go of by the session, and then removes its temporary file
  const string temp_file = header->m_fileSystemLocation;
  BOOST_CHECK( SpecUtils::is_file( temp_file ) );
  header.reset();
  pump( 100, [&](){ return !SpecUtils::is_file( temp_file ); } );
  BOOST_CHECK( !SpecUtils::is_file( temp_file ) );
}


/** Peaks of a CSV file are fit in another thread, which must not keep the mutex of the SpecMeasManager, that the session needs
 to open a file or to be cleared. */
BOOST_FIXTURE_TEST_CASE( ClearSessionWhileFittingCsvPeaks, SessionFixture )
{
  load_spectrum();
  const string csv = SpecUtils::temp_file_name( "lifetime_peaks", SpecUtils::temp_dir() ) + ".csv";
  {
    ofstream f( csv.c_str() );
    f << "Centroid,  Net_Area,   Net_Area,      Peak, FWHM,   FWHM,Reduced, ROI_Total,ROI\r\n"
      << "     keV,    Counts,Uncertainty,       CPS,  keV,Percent,Chi_Sqr,    Counts,ID#,  File, LiveTime, Date, Time\r\n";
    for( int i = 0; i < 900; ++i )
      f << (100 + 3*i) << ".00, 1000.0, 50.0, 1.0, " << (1.0 + 0.001*i) << ", 0.2, 1.0, 2000.0, " << (i+1) << ", a.n42, 1000\r\n";
  }

  BOOST_CHECK( m_app->viewer()->fileManager()->handleNonSpectrumFile( "peaks.csv", csv, SpecUtils::SpectrumType::Foreground ) );
  const shared_ptr<std::mutex> mutex = (*m_app->viewer()->fileManager()).*get(DestructMutex());
  int num_locked = 0;
  for( int i = 0; i < 100; ++i )
  {
    std::this_thread::sleep_for( std::chrono::milliseconds(2) );
    if( mutex->try_lock() )
      mutex->unlock();
    else
      ++num_locked;
  }
  BOOST_CHECK_LT( num_locked, 10 );  //the fits take about half a second

  // The fits, or the posting of their results, may go on when the session is cleared
  clear_session();
  wait_for_workers();
  pump( 5 );
  BOOST_CHECK( m_app->viewer() );
  SpecUtils::remove_file( csv );
}


/** The user goes to another file, so this one is written to a temporary file by another thread, and comes right back, and
 works on its peaks: the SpecMeas has its mutex for the writing, but changing the peaks does not take it. */
BOOST_FIXTURE_TEST_CASE( PeaksChangedWhileSavedToTemp, SessionFixture )
{
  load_spectrum();
  const shared_ptr<SpecMeas> meas = m_app->viewer()->measurment( SpecUtils::SpectrumType::Foreground );
  BOOST_REQUIRE( meas );
  const shared_ptr<PeakModel> model = m_app->viewer()->peakModel();
  for( int i = 0; i < 300; ++i )
    model->addPeaks( vector<PeakDef>{ PeakDef( 100.0 + 5*i, 1.0, 100.0 ) } );

  auto header = make_shared<SpectraFileHeader>( false, m_app->viewer() );
  header->setFile( "a_file.n42", meas );

  for( int i = 0; i < 40; ++i )
  {
    header->saveToFileSystem( meas );
    for( int j = 0; j < 40; ++j )
    {
      const shared_ptr<const PeakDef> peak = model->peaks()->at( static_cast<size_t>( (7*j) % 200 ) );
      model->removePeaks( { peak } );
      model->addPeaks( vector<PeakDef>{ PeakDef( *peak ) } );
    }
  }
  wait_for_workers();

  // What is written are the peaks there are when it is asked for
  header->saveToFileSystem( meas );
  model->removePeaks( { model->peaks()->front() } );
  wait_for_workers();
  SpecMeas written;
  BOOST_REQUIRE( written.load_file( header->m_fileSystemLocation, SpecUtils::ParserType::N42_2012 ) );
  const set<int> samples = m_app->viewer()->displayedSamples( SpecUtils::SpectrumType::Foreground );
  BOOST_REQUIRE( written.peaks( samples ) );
  BOOST_CHECK_EQUAL( written.peaks( samples )->size(), 300 );
  BOOST_CHECK_EQUAL( num_peaks(), 299 );
  
  // And without another thread, the peaks of the file itself
  const string direct = SpecUtils::temp_file_name( "lifetime_direct", SpecUtils::temp_dir() );
  BOOST_REQUIRE( meas->save2012N42File( direct ) );
  SpecMeas written_direct;
  BOOST_REQUIRE( written_direct.load_file( direct, SpecUtils::ParserType::N42_2012 ) );
  BOOST_REQUIRE( written_direct.peaks( samples ) );
  BOOST_CHECK_EQUAL( written_direct.peaks( samples )->size(), 299 );
  SpecUtils::remove_file( direct );
}


#if( USE_LLM_INTERFACE )
/** The assistant works on a conversation, that is also in the file, while another thread writes the file to a temporary file
 (e.g., the assistant has opened another file, and there now is too much in memory). */
BOOST_FIXTURE_TEST_CASE( AssistantAnswersWhileSavedToTemp, SessionFixture )
{
  const shared_ptr<SpecMeas> meas = load_spectrum();
  const set<int> samples = m_app->viewer()->displayedSamples( SpecUtils::SpectrumType::Foreground );

  LlmToolCall::ImageContent image;
  image.base64Data = "iVBORw0KGgoAAAANSUhEUgAAAAEAAAABCAYAAAAfFcSJAAAADUlEQVR42mNk+M9QDwADhgGAWjR9awAAAABJRU5ErkJggg==";
  image.mimeType = "image/png";
  image.caption = "Photo A";
  image.widthPx = image.heightPx = 1;

  LlmConversationHistory history;
  const shared_ptr<LlmInteraction> convo = history.addUserMessageToMainConversation( "Which nuclides are there?", { image } );
  const auto add_turn = [&history,&convo](){
    LlmToolCall call( "get_peaks", "id", nlohmann::json{ {"specType", "Foreground"} } );
    call.status = LlmToolCall::CallStatus::Success;
    call.content = string( 200, 'x' );
    history.addToolResults( { call }, "{}", convo );
  };
  while( convo->responses.size() < 200 )
    add_turn();
  meas->setLlmConversationHistory( samples, make_shared<vector<shared_ptr<LlmInteraction>>>( history.getConversations() ) );

  // What is written is what there is when it is asked for, as for the peaks
  auto header = make_shared<SpectraFileHeader>( false, m_app->viewer() );
  header->setFile( "a_file.n42", meas );
  {
    const BusyWorkers busy;
    header->saveToFileSystem( meas );
    add_turn();
    convo->finishTime = std::chrono::system_clock::now();
  }
  wait_for_workers();
  SpecMeas written;
  BOOST_REQUIRE( written.load_file( header->m_fileSystemLocation, SpecUtils::ParserType::N42_2012 ) );
  const shared_ptr<vector<shared_ptr<LlmInteraction>>> read_back = written.llmConversationHistory( samples );
  BOOST_REQUIRE( read_back && (read_back->size() == 1) );
  BOOST_REQUIRE_EQUAL( read_back->front()->responses.size(), 200 );  //the rest would crash, if the other thread uses `convo`
  BOOST_CHECK( !read_back->front()->finishTime.has_value() );

  // Going back to the file gives the conversation that goes on, and not a copy
  BOOST_REQUIRE( meas->llmConversationHistory( samples ) );
  BOOST_CHECK( meas->llmConversationHistory( samples )->front() == convo );

  // The part of the file with the conversations, as the session writes it, or as another thread does: the last to let go of
  //  the file writes it too, and a batch analysis writes a copy of it.
  const auto written_by = []( SpecMeas &file, const bool other_thread ) -> string {
    const string path = SpecUtils::temp_file_name( "lifetime_convo", SpecUtils::temp_dir() );
    bool wrote = false;
    if( other_thread )
      std::thread( [&](){ wrote = file.save2012N42File( path ); } ).join();
    else
      wrote = file.save2012N42File( path );
    BOOST_REQUIRE( wrote );
    vector<char> data;
    SpecUtils::load_file_data( path.c_str(), data );
    SpecUtils::remove_file( path );
    const string xml = data.data(), end_tag = "</LlmConversationHistory>";
    const size_t start = xml.find( "<LlmConversationHistory" ), end = xml.find( end_tag );
    BOOST_REQUIRE( (start != string::npos) && (end != string::npos) );
    return xml.substr( start, end + end_tag.size() - start );
  };
  const auto num_turns = []( const string &xml ){
    size_t num = 0;
    for( size_t pos = xml.find( "<Response " ); pos != string::npos; pos = xml.find( "<Response ", pos + 1 ) )
      ++num;
    return num;
  };

  BOOST_CHECK_EQUAL( num_turns( written_by( *meas, false ) ), 201 );
  BOOST_CHECK_EQUAL( num_turns( written_by( *meas, true ) ), 200 );
  SpecMeas copy;
  copy.uniqueCopyContents( *meas );
  add_turn();
  BOOST_CHECK_EQUAL( num_turns( written_by( copy, true ) ), 201 );
  const auto store = [&](){
    meas->setLlmConversationHistory( samples, make_shared<vector<shared_ptr<LlmInteraction>>>( history.getConversations() ) );
  };
  store();
  add_turn();
  BOOST_CHECK_EQUAL( num_turns( written_by( *meas, true ) ), 202 );
  BOOST_CHECK_EQUAL( num_turns( written_by( *meas, false ) ), 203 );

  // Nothing of the conversation is lost if another thread writes it
  history.addAutoReplyMessage( "Go on <please> & \"thanks\"", convo );
  history.addErrorMessage( "No answer", "{\"a\":1}", convo, LlmInteractionError::ErrorType::Timeout );
  LlmToolCall sub_agent( "invoke_NuclideId", "id2", nlohmann::json{ {"task", "\xC2\xB5" "Ci & <Cs137>"}, {"num", 0.1} } );
  sub_agent.status = LlmToolCall::CallStatus::Error;
  sub_agent.executionDuration = std::chrono::milliseconds( 1234 );
  sub_agent.extra_content = nlohmann::json{ {"signature", "abc"} };
  sub_agent.sub_agent_conversation = LlmInteraction::createAgent( LlmInteraction::Type::System, "Find it", AgentType::NuclideId, nullptr );
  sub_agent.sub_agent_conversation->finishTime = std::chrono::system_clock::now();
  history.addToolCalls( { sub_agent }, "{}", convo, std::chrono::milliseconds( 5 ), "I will look" );
  history.addAssistantMessageWithThinking( "It is Cs137", "Hmm", "raw", convo, true );
  LlmConversationHistory::addTokenUsage( convo, 100, 20, 120, 50, 10, 0.0000123 );
  history.addUserMessageToMainConversation( "Thanks" )->finishTime = std::chrono::system_clock::now();
  history.applySummary( "It was Cs137", 1 );
  store();
  BOOST_CHECK_EQUAL( num_turns( written_by( *meas, true ) ), 210 );  //203, the 5 added above, the sub-agents one, and the summary
  BOOST_CHECK_EQUAL( written_by( *meas, true ), written_by( *meas, false ) );

  // Whether the user's images are written is decided when the file is written, not when the conversation is stored
  const bool save_images = LlmConversationHistory::saveUserImages();
  for( const bool save : { true, false } )
  {
    LlmConversationHistory::setSaveUserImages( save );
    const string by_other_thread = written_by( *meas, true ), by_session = written_by( *meas, false );
    LlmConversationHistory::setSaveUserImages( save_images );
    BOOST_CHECK_EQUAL( by_other_thread, by_session );
    BOOST_CHECK_EQUAL( by_other_thread.find( image.base64Data ) != string::npos, save );
  }

  for( int i = 0; i < 20; ++i )
  {
    header->saveToFileSystem( meas );
    const auto start = std::chrono::steady_clock::now();
    while( std::chrono::steady_clock::now() < (start + std::chrono::milliseconds(200)) )
    {
      for( int j = 0; j < 200; ++j )
        add_turn();
      convo->responses.resize( 200 );
      convo->responses.shrink_to_fit();
    }
  }
  wait_for_workers();
}
#endif //#if( USE_LLM_INTERFACE )


/** The user changes the energy while a search for nuclides goes on: the result of that search comes after the new one was
 started, or even after the new one is done, and must not be shown. */
BOOST_FIXTURE_TEST_CASE( OlderNuclideSearchIsDropped, SessionFixture )
{
  IsotopeSearchByEnergy * const tool = m_app->viewer()->nuclideSearch();
  BOOST_REQUIRE( tool );
  NuclideSearchAccess::render_first( *tool );
  const auto pump_until_done = [&](){ pump( 1500, [&](){ return !NuclideSearchAccess::searching( *tool ); } ); };

  const auto start = std::chrono::steady_clock::now();
  tool->setNextSearchEnergy( 1332.5, 1.0 );
  pump_until_done();
  BOOST_CHECK_CLOSE( NuclideSearchAccess::first_result( *tool ), 1332.5, 0.1 );
  const auto duration = std::chrono::steady_clock::now() - start;

  tool->setNextSearchEnergy( 661.7, 1.0 );
  std::this_thread::sleep_for( 2*duration );  //its result now waits for this thread to let go of the session
  {
    const BusyWorkers busy;
    tool->setNextSearchEnergy( 1460.8, 1.0 );
    pump( 10 );
    BOOST_CHECK_CLOSE( NuclideSearchAccess::first_result( *tool ), 1332.5, 0.1 );
    BOOST_CHECK( NuclideSearchAccess::searching( *tool ) );
  }
  pump_until_done();
  BOOST_CHECK( !NuclideSearchAccess::searching( *tool ) );
  BOOST_CHECK_CLOSE( NuclideSearchAccess::first_result( *tool ), 1460.8, 0.1 );
}


/** Several searches for nuclides at once (e.g., also of other sessions), with different limits for the nuclides. */
BOOST_AUTO_TEST_CASE( EnergyToNuclideLimitsOfOthers )
{
  set_data_dir();
  const double year = 365.25*24*3600*SandiaDecay::second;
  const auto list_size = [year]( const bool strict ){
    return EnergyToNuclideServer::energyToNuclide( strict ? 100*year : year, strict ? 0.5 : 0.1 )->size();
  };
  const vector<size_t> expected{ list_size( false ), list_size( true ) };
  BOOST_CHECK_GT( expected[1], 0 );
  BOOST_CHECK_GT( expected[0], expected[1] );

  std::atomic<int> num_wrong{ 0 };
  vector<std::thread> threads;
  for( size_t t = 0; t < 8; ++t )
    threads.emplace_back( [&, t](){
      for( int i = 0; i < 20; ++i )
        num_wrong += (list_size( t % 2 ) != expected[t % 2]);
    } );
  for( std::thread &t : threads )
    t.join();
  BOOST_CHECK_EQUAL( num_wrong, 0 );
}


#if( USE_REL_ACT_TOOL )
/** The user changes an option of "Isotopics from peaks" while a solution is worked out, which then comes after the new one
 was started. */
BOOST_FIXTURE_TEST_CASE( OlderIsotopicsSolutionIsDropped, SessionFixture )
{
  load_spectrum();
  const SandiaDecay::Nuclide * const br82 = DecayDataBaseServer::database()->nuclide( "Br82" );
  vector<PeakDef> peaks;
  for( const double energy : { 554.35, 619.11, 698.37, 776.52, 827.83, 1044.0, 1317.48, 1474.88 } )
  {
    PeakDef peak( energy, 0.8, 10000.0 );
    peak.setAmplitudeUncert( 100.0 );
    PeakModel::setNuclide( peak, PeakDef::SourceGammaType::NormalGamma, br82, energy );
    peaks.push_back( peak );
  }
  m_app->viewer()->peakModel()->setPeaks( peaks );

  RelActManualGui * const tool = m_app->viewer()->relActManualWidget( true );
  BOOST_REQUIRE( tool );
  const auto pump_until_done = [&](){ pump( 1500, [&](){ return !!tool->currentSolution(); } ); };

  const auto start = std::chrono::steady_clock::now();
  RelActManualAccess::set_order( *tool, 1 );
  pump_until_done();
  BOOST_REQUIRE( tool->currentSolution() );
  const size_t first_order = tool->currentSolution()->m_input.eqn_order;
  const auto duration = std::chrono::steady_clock::now() - start;

  RelActManualAccess::set_order( *tool, 2 );
  std::this_thread::sleep_for( 2*duration );  //its result now waits for this thread to let go of the session
  {
    const BusyWorkers busy;
    RelActManualAccess::set_order( *tool, 3 );
    pump( 10 );
    BOOST_CHECK( !tool->currentSolution() );
  }
  pump_until_done();
  BOOST_REQUIRE( tool->currentSolution() );
  BOOST_CHECK_EQUAL( tool->currentSolution()->m_input.eqn_order, first_order + 2 );
}
#endif


#if( USE_REMOTE_RID )
/** The user goes to the next file while the external analysis of a file goes on; the result, and suggestions made with it,
 must only be shown for the file it is of.  And of two analyses of the same file, only the last one started counts. */
BOOST_FIXTURE_TEST_CASE( ExternalRidOfPreviousFile, SessionFixture )
{
  InterSpec * const viewer = m_app->viewer();
  string received;
  viewer->externalRidResultsRecieved().connect( [&received]( const shared_ptr<const ExternalRidResults> &results ){
    received += (results ? results->isotopeString : string("error")) + ";";
  } );
  const auto result_json = []( const string &nuclide ){
    return "{\"code\":0,\"isotopeString\":\"" + nuclide + "\",\"isotopes\":[{\"name\":\"" + nuclide
           + "\",\"confidence\":9.4,\"confidenceStr\":\"H\",\"countRate\":3.1,\"type\":\"Industrial\"}]}";
  };
  const auto set_pref = [viewer]( const ExternalRidAuotCallPref pref ){
    UserPreferences::setPreferenceValue<int>( "AlwaysCallExternalRid", static_cast<int>(pref), viewer );
  };

  const auto open_background = [viewer](){
    const string path = SpecUtils::append_path( InterSpec::staticDataDirectory(), "../example_spectra/background_20100317.n42" );
    const auto meas = make_shared<SpecMeas>();
    BOOST_REQUIRE( meas->load_file( path, SpecUtils::ParserType::Auto, path ) );
    viewer->setSpectrum( meas, { *begin(meas->sample_numbers()) }, SpecUtils::SpectrumType::Background, {} );
  };
  const string search_path = SpecUtils::append_path( InterSpec::staticDataDirectory(), "../example_spectra/passthrough.n42" );
  const auto search_file = make_shared<SpecMeas>();
  BOOST_REQUIRE( search_file->load_file( search_path, SpecUtils::ParserType::Auto, search_path ) );
  BOOST_REQUIRE( search_file->passthrough() && (search_file->sample_numbers().size() > 10) );
  const auto open_search_file = [viewer,search_file](){  //all of it is analyzed
    viewer->setSpectrum( search_file, {}, SpecUtils::SpectrumType::Foreground, {} );
  };
  const auto open_search_sample = [viewer,search_file]( const int index ){  //only this sample is analyzed
    const int sample = *std::next( begin(search_file->sample_numbers()), index );
    viewer->setSpectrum( search_file, {sample}, SpecUtils::SpectrumType::Foreground, {} );
  };

  // With a web service, the browser gives the result to a signal that is made for each analysis
  UserPreferences::setPreferenceValue<string>( "ExternalRidUrl", "http://localhost:1", viewer );
  const auto result_signals = [this](){
    std::map<string,Wt::EventSignalBase *> answer;
    Wt::WApplication &app = *m_app;
    for( const auto &name_signal : app.*get(ExposedSignals()) )
    {
      if( SpecUtils::iends_with( name_signal.first, ".analysis_results" ) )
        answer.insert( name_signal );
    }
    return answer;
  };
  const auto new_result_signal = [&]( const std::function<void()> &start ) -> Wt::EventSignalBase * {
    const std::map<string,Wt::EventSignalBase *> before = result_signals();
    Wt::EventSignalBase *answer = nullptr;
    start();
    pump( 500, [&](){
      for( const auto &name_signal : result_signals() )
        answer = (before.count( name_signal.first ) ? answer : name_signal.second);
      return !!answer;
    } );
    return answer;
  };
  const auto browser_has_result = [&]( Wt::EventSignalBase * const signal, const string &nuclide, const int request ){
    const auto result_signal = dynamic_cast<Wt::JSignal<string,int> *>( signal );
    BOOST_REQUIRE( result_signal );
    result_signal->emit( result_json( nuclide ), request );
  };

  set_pref( ExternalRidAuotCallPref::AlwaysUseRestWithToast );
  Wt::EventSignalBase * const first = new_result_signal( [this](){ load_spectrum(); } );
  Wt::EventSignalBase * const second = new_result_signal( [this](){ load_spectrum(); } );
  browser_has_result( second, "Co60", 1 );
  BOOST_CHECK_EQUAL( received, "Co60;" );
  browser_has_result( first, "Cs137", 1 );
  BOOST_CHECK_EQUAL( received, "Co60;" );

  // The background is opened after the foreground: this starts another analysis of the same foreground
  received = "";
  Wt::EventSignalBase * const without_back = new_result_signal( [this](){ load_spectrum(); } );
  Wt::EventSignalBase * const with_back = new_result_signal( open_background );
  browser_has_result( with_back, "Am241", 1 );
  browser_has_result( without_back, "Ba133", 1 );
  BOOST_CHECK_EQUAL( received, "Am241;" );

  // All of a search-mode file is analyzed, and then one sample of it
  received = "";
  Wt::EventSignalBase * const whole_file = new_result_signal( open_search_file );
  Wt::EventSignalBase * const one_sample = new_result_signal( [&](){ open_search_sample( 6 ); } );
  browser_has_result( one_sample, "Co60", 1 );
  browser_has_result( whole_file, "Cs137", 1 );
  BOOST_CHECK_EQUAL( received, "Co60;" );

  // Choosing samples on the time chart does not start another analysis, so the result for the whole file is still used
  received = "";
  viewer->setSpectrum( nullptr, {}, SpecUtils::SpectrumType::Foreground, {} );
  Wt::EventSignalBase * const whole_file_again = new_result_signal( open_search_file );
  viewer->changeDisplayedSampleNums( { *std::next( begin(search_file->sample_numbers()), 5 ) },
                                     SpecUtils::SpectrumType::Foreground );
  pump( 10 );
  browser_has_result( whole_file_again, "Cs137", 1 );
  BOOST_CHECK_EQUAL( received, "Cs137;" );
  viewer->setSpectrum( nullptr, {}, SpecUtils::SpectrumType::Background, {} );
  load_spectrum();
  pump( 10 );
  set_pref( ExternalRidAuotCallPref::DoNotCall );

  // The same for the tool, which has one signal
  received = "";
  UserPreferences::setPreferenceValue<bool>( "ExternalRidWarn", false, viewer );
  Wt::EventSignalBase * const tool = new_result_signal( [viewer](){ viewer->createRemoteRidWindow(); } );
  BOOST_REQUIRE( viewer->remoteRid() );
  vector<Wt::WPushButton *> submit_buttons;  //for the web service, and the executable
  const std::function<void(Wt::WWidget *)> find_buttons = [&]( Wt::WWidget *w ){
    Wt::WPushButton * const button = dynamic_cast<Wt::WPushButton *>( w );
    if( button && (button->text().key() == "rr-submit-ana-btn") )
      submit_buttons.push_back( button );
    for( Wt::WWidget * const child : w->children() )
      find_buttons( child );
  };
  find_buttons( viewer->remoteRid() );
  BOOST_REQUIRE( !submit_buttons.empty() );
  Wt::WPushButton * const submit = submit_buttons.front();
  submit->clicked().emit( Wt::WMouseEvent() );
  browser_has_result( tool, "Ba133", 1 );
  BOOST_CHECK_EQUAL( received, "Ba133;" );
  submit->clicked().emit( Wt::WMouseEvent() );
  load_spectrum();
  browser_has_result( tool, "Cs137", 2 );
  BOOST_CHECK_EQUAL( received, "Ba133;" );
  submit->clicked().emit( Wt::WMouseEvent() );
  load_spectrum();
  submit->clicked().emit( Wt::WMouseEvent() );
  browser_has_result( tool, "Cs137", 3 );
  BOOST_CHECK_EQUAL( received, "Ba133;" );
  browser_has_result( tool, "Co60", 4 );
  BOOST_CHECK_EQUAL( received, "Ba133;Co60;" );

#if( !defined(_WIN32) && !BUILD_FOR_WEB_DEPLOYMENT )
  // And with an executable: it identifies Cs137 the first time it is called, Co60 the second time, and so on
  //  (With AddressSanitizer on macOS, the new process rarely stops on a lock of the sanitizer, before the script has started; a
  //  check for "started..." then fails, and there is a crash report "crashed on child side of fork pre-exec".)
  received = "";
  const string dir = SpecUtils::temp_file_name( "lifetime_rid", SpecUtils::temp_dir() );
  filesystem::create_directories( dir );
  const auto path = [&dir]( const string &name ){ return SpecUtils::append_path( dir, name ); };
  {
    ofstream script( path("rid.sh").c_str() );
    script << "#!/bin/sh\n"
           << "n=1\n"
           << "while [ -e started$n ]; do n=$((n+1)); done\n"
           << "touch started$n\n"
           << "while [ -e rid.sh ] && [ ! -e finish$n ]; do sleep 0.02; done\n"  //ends when `dir` is removed, too
           << "cat result$n\n";
    ofstream( path("result1").c_str() ) << result_json( "Cs137" );
    ofstream( path("result2").c_str() ) << result_json( "Co60" );
    ofstream( path("result3").c_str() ) << result_json( "Ba133" );
    ofstream( path("result4").c_str() ) << result_json( "Am241" );
    ofstream( path("result5").c_str() ) << result_json( "Cs137" );
    ofstream( path("result6").c_str() ) << result_json( "Co60" );
    ofstream( path("result7").c_str() ) << result_json( "Ba133" );
    ofstream( path("result8").c_str() ) << result_json( "Am241" );
  }
  filesystem::permissions( path("rid.sh"), filesystem::perms::owner_all );
  UserPreferences::setPreferenceValue<string>( "ExternalRidExe", path("rid.sh"), viewer );
  set_pref( ExternalRidAuotCallPref::AlwaysUseExeWithToast );
  load_spectrum();
  pump( 1500, [&](){ return SpecUtils::is_file( path("started1") ); } );
  load_spectrum();
  pump( 1500, [&](){ return SpecUtils::is_file( path("started2") ); } );
  BOOST_CHECK( SpecUtils::is_file( path("started2") ) );
  ofstream( path("finish2").c_str() ) << "x";
  pump( 1500, [&](){ return !received.empty(); } );
  BOOST_CHECK_EQUAL( received, "Co60;" );
  ofstream( path("finish1").c_str() ) << "x";
  pump( 50 );
  BOOST_CHECK_EQUAL( received, "Co60;" );

  // Two analyses of the same foreground, of which the second one is done first
  const auto same_foreground = [&]( const std::function<void()> &start_older, const std::function<void()> &start_newer,
                                    const string &older_number, const string &newer_number ){
    received = "";
    start_older();
    pump( 1500, [&](){ return SpecUtils::is_file( path("started" + older_number) ); } );
    start_newer();
    pump( 1500, [&](){ return SpecUtils::is_file( path("started" + newer_number) ); } );
    BOOST_CHECK( SpecUtils::is_file( path("started" + newer_number) ) );
    ofstream( path("finish" + newer_number).c_str() ) << "x";
    pump( 1500, [&](){ return !received.empty(); } );
    ofstream( path("finish" + older_number).c_str() ) << "x";
    pump( 50 );
  };
  same_foreground( [this](){ load_spectrum(); }, open_background, "3", "4" );
  BOOST_CHECK_EQUAL( received, "Am241;" );
  same_foreground( open_search_file, [&](){ open_search_sample( 6 ); }, "5", "6" );
  BOOST_CHECK_EQUAL( received, "Co60;" );
  set_pref( ExternalRidAuotCallPref::DoNotCall );

  // In the tool, the same file is submitted twice
  viewer->deleteRemoteRidWindow();
  pump( 5 );
  viewer->createRemoteRidWindow();
  submit_buttons.clear();
  find_buttons( viewer->remoteRid() );
  BOOST_REQUIRE_EQUAL( submit_buttons.size(), 2 );
  for( const string name : { "started7", "started8" } )
  {
    submit_buttons.back()->clicked().emit( Wt::WMouseEvent() );
    pump( 1500, [&](){ return SpecUtils::is_file( path(name) ); } );
    BOOST_CHECK( SpecUtils::is_file( path(name) ) );
  }
  ofstream( path("finish8").c_str() ) << "x";
  pump( 1500, [&](){ return (received != "Co60;"); } );
  ofstream( path("finish7").c_str() ) << "x";
  pump( 50 );
  BOOST_CHECK_EQUAL( received, "Co60;Am241;" );
  filesystem::remove_all( dir );
#endif

  UserPreferences::setPreferenceValue<string>( "ExternalRidUrl", "", viewer );
  UserPreferences::setPreferenceValue<string>( "ExternalRidExe", "", viewer );
}
#endif


/** The time limit of an activity fit runs out just as the fit ends: too late to cancel the timer, but what it does only gets
 its turn once the fit is gone. */
BOOST_FIXTURE_TEST_CASE( ActivityFitTimeLimitAfterFit, SessionFixture )
{
  using GammaInteractionCalc::ShieldingSourceChi2Fcn;
  struct TestFit : public ShieldingSourceChi2Fcn
  {
    TestFit() : ShieldingSourceChi2Fcn( 1.0, 1.0, 1.0, {}, nullptr, {}, GammaInteractionCalc::GeometryType::Spherical, {} ){}
  };

  auto fit = make_unique<TestFit>();
  fit->fittingIsStarting( 1 );
  for( int i = 0; (i < 1000) && (fit->currentCancelStatus() == ShieldingSourceChi2Fcn::CalcStatus::NotCanceled); ++i )
    std::this_thread::sleep_for( std::chrono::milliseconds(10) );
  BOOST_CHECK( fit->currentCancelStatus() == ShieldingSourceChi2Fcn::CalcStatus::Timeout );

  // While all threads are busy two timers run out: the first one then makes all threads busy again, and the second one, of the
  //  fit, has to wait for them.
  Wt::WIOService &io = Wt::WServer::instance()->ioService();
  std::promise<void> fit_is_gone;
  std::atomic<int> num_waiting{ 0 };
  boost::asio::deadline_timer timer( io );
  auto busy = make_unique<BusyWorkers>();
  timer.expires_from_now( boost::posix_time::milliseconds(1) );
  const std::shared_future<void> gone = fit_is_gone.get_future().share();
  for( int i = 0; i < io.threadCount(); ++i )
    timer.async_wait( [gone, &num_waiting]( const boost::system::error_code & ){ ++num_waiting; gone.wait(); } );
  fit = make_unique<TestFit>();
  fit->fittingIsStarting( 10 );
  std::this_thread::sleep_for( std::chrono::milliseconds(200) );
  busy.reset();
  for( int i = 0; (i < 1000) && (num_waiting < io.threadCount()); ++i )
    std::this_thread::sleep_for( std::chrono::milliseconds(10) );
  fit->fittingIsFinished();
  BOOST_CHECK( fit->currentCancelStatus() == ShieldingSourceChi2Fcn::CalcStatus::NotCanceled );
  fit.reset();
  fit_is_gone.set_value();
  wait_for_workers();
}
