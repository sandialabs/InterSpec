/* Generator of the schema-11 database fixtures in target/testing/test_data/db_upgrade/ (v11_*.sqlite).

 Schema 11 is what the InterSpec v1.0.12 release uses (built with Wt 3.7.1).  Its saved-state model is older
 than v1.0.13's: no auto-saved work, and a session that ends while connected to a stored state overwrites
 that state and marks it `kEndOfSessionHEAD` (StateType 4) - which v1.0.13 re-used as
 `kUserStateAutoSavedWork`, without converting existing rows.

 Must be built against the v1.0.12 release source (`git archive v1.0.12`, with its submodules) and Wt
 3.7.1: it was added as a target to that source's target/testing/CMakeLists.txt (it is not part of this
 repository's build), and run once per fixture as:
   INTERSPEC_DB_FIXTURE=split  INTERSPEC_DB_FIXTURE_OUT=<dir>/v11_split_users.sqlite \
       ./generate_v11_fixtures -- --datadir=<v1.0.12 source>/data
   INTERSPEC_DB_FIXTURE=single INTERSPEC_DB_FIXTURE_OUT=<dir>/v11_single_user.sqlite \
       ./generate_v11_fixtures -- --datadir=<v1.0.12 source>/data

 To build v1.0.12 with a current toolchain (Xcode 26, CMake 4, Wt 3.7.1 at <prefix>):
   - configure with -DCMAKE_POLICY_VERSION_MINIMUM=3.5 (its pugixml asks for an old CMake), and
     -DCMAKE_CXX_FLAGS="-D_LIBCPP_ENABLE_CXX17_REMOVED_BINARY_FUNCTION -D_LIBCPP_ENABLE_CXX17_REMOVED_UNARY_BINARY_FUNCTION"
     (its formula parser uses std::binary_function);
   - in src/ZipArchive.cpp, `ios::streampos` -> `std::streampos`;
   - in the top-level CMakeLists.txt, link InterSpecLib to <prefix>/lib/libwttest.a instead of ${Wt_HTTP_LIBRARY},
     and drop wthttp from ${Wt_LIBRARIES} (`list(FILTER Wt_LIBRARIES EXCLUDE REGEX "wthttp")`), as v1.0.12 always
     linked the HTTP server (the WServer members it then lacks are stubbed below).

 The database is made the way a new v1.0.12 install makes it (DataBaseVersionUpgrade::checkAndUpgradeVersion),
 then real InterSpec sessions, as different OS users and devices, store states and tags, end sessions, and
 open unsaved spectra - the scenarios of generate_v12_fixtures.cpp, less the auto-saved work.
 */

#include "InterSpec_config.h"

#include <map>
#include <string>
#include <vector>
#include <memory>
#include <cstdlib>
#include <iostream>

#define BOOST_TEST_MODULE GenerateV11DbFixtures
#include <boost/test/included/unit_test.hpp>

#include <Wt/WApplication>
#include <Wt/Http/Request>
#include <Wt/Dbo/Dbo>
#include <Wt/WServer>
#include <Wt/WTextArea>
#include <Wt/WLineEdit>
#include <Wt/Test/WTestEnvironment>

#include "SpecUtils/SpecFile.h"
#include "SpecUtils/DateTime.h"
#include "SpecUtils/Filesystem.h"
#include "SpecUtils/StringAlgo.h"
#include "SpecUtils/EnergyCalibration.h"

#include "InterSpec/PeakDef.h"
#include "InterSpec/SpecMeas.h"
#include "InterSpec/DrfSelect.h"
#include "InterSpec/PeakModel.h"
#include "InterSpec/InterSpec.h"
#include "InterSpec/ColorTheme.h"
#include "InterSpec/InterSpecApp.h"
#include "InterSpec/InterSpecUser.h"
#include "InterSpec/DataBaseUtils.h"
#include "InterSpec/PhysicalUnits.h"
#include "InterSpec/SpecMeasManager.h"
#include "InterSpec/SpectraFileModel.h"
#include "InterSpec/DetectorPeakResponse.h"
#include "InterSpec/DataBaseVersionUpgrade.h"

using namespace std;

// v1.0.12's library always contains its HTTP server start-up code (InterSpecServer.cpp), which uses these
//  members of Wt::WServer that the test environment's WServer (libwttest) lacks; they are never called here.
namespace Wt
{
  void WServer::setServerConfiguration( int, char *[], const std::string & )
  {
    throw std::logic_error( "No HTTP server in the fixture generator" );
  }

  bool WServer::start()
  {
    throw std::logic_error( "No HTTP server in the fixture generator" );
  }

  void WServer::stop()
  {
  }

  int WServer::httpPort() const
  {
    return 0;
  }
}//namespace Wt


namespace
{
string g_app_root;

void set_test_data_dir()
{
  const int argc = boost::unit_test::framework::master_test_suite().argc;
  char ** const argv = boost::unit_test::framework::master_test_suite().argv;
  string datadir;
  for( int i = 1; i < argc; ++i )
  {
    const string arg = argv[i];
    if( SpecUtils::istarts_with( arg, "--datadir=" ) )
      datadir = arg.substr( 10 );
  }
  BOOST_REQUIRE( SpecUtils::is_file( SpecUtils::append_path( datadir, "sandia.decay.xml" ) ) );
  InterSpec::setStaticDataDirectory( datadir );
  g_app_root = SpecUtils::lexically_normalize_path( SpecUtils::append_path( datadir, ".." ) );
}//set_test_data_dir()


/** A 16-channel, single-record spectrum file - small, so the fixture databases stay small. */
shared_ptr<SpecMeas> tiny_file( const string &filename, const string &serial, const int seed )
{
  auto counts = make_shared<vector<float>>( 16 );
  for( size_t i = 0; i < counts->size(); ++i )
    (*counts)[i] = static_cast<float>( ((i * 7) + (seed * 3)) % 23 + 1 );

  auto cal = make_shared<SpecUtils::EnergyCalibration>();
  cal->set_polynomial( 16, {0.0f, 187.5f}, {} );

  auto m = make_shared<SpecUtils::Measurement>();
  m->set_gamma_counts( counts, 299.0f, 300.0f );
  m->set_energy_calibration( cal );
  m->set_sample_number( 1 );
  m->set_source_type( SpecUtils::SourceType::Foreground );
  m->set_start_time( SpecUtils::time_from_string( "2020-01-0" + std::to_string(1 + (seed % 9)) + "T10:00:00" ) );

  auto meas = make_shared<SpecMeas>();
  meas->add_measurement( m, false );
  meas->set_instrument_id( serial );
  meas->cleanup_after_load( SpecUtils::SpecFile::CleanupAfterLoadFlags::StandardCleanup
                           | SpecUtils::SpecFile::CleanupAfterLoadFlags::DontChangeOrReorderSamples );
  meas->set_filename( filename );
  meas->set_uuid( filename + "-uuid" );
  return meas;
}//tiny_file(...)


/** v1.0.12 has `prepareForEndOfSession()` protected; this exposes it. */
class FixtureApp : public InterSpecApp
{
public:
  explicit FixtureApp( const Wt::WEnvironment &env ) : InterSpecApp( env ) {}
  using InterSpecApp::prepareForEndOfSession;
};//class FixtureApp


/** One InterSpec session, as OS user `osUser`, on a desktop, phone ("isphone"), or tablet ("istablet"). */
class Session
{
public:
  unique_ptr<Wt::Test::WTestEnvironment> m_env;
  FixtureApp *m_app = nullptr;
  unique_ptr<Wt::WApplication::UpdateLock> m_lock;
  InterSpec *m_viewer = nullptr;
  int m_seed = 0;

  Session( const string &osUser, const string &deviceParam )
  {
    setenv( "USER", osUser.c_str(), 1 );  //InterSpecApp::userNameFromOS() reads USER first
    m_env.reset( new Wt::Test::WTestEnvironment( "", "", Wt::Application ) );
    m_env->setAppRoot( g_app_root );
    Wt::Http::ParameterMap params;
    params["restore"] = { "0" };
    if( !deviceParam.empty() )
      params[deviceParam] = { "1" };
    m_env->setParameterMap( params );
    // v1.0.12 tells phones and tablets apart only by their user agent (the URL parameters are for iOS builds)
    if( deviceParam == "isphone" )
      m_env->setUserAgent( "Mozilla/5.0 (iPhone; CPU iPhone OS 16_6 like Mac OS X) AppleWebKit/605.1.15"
                           " (KHTML, like Gecko) Version/16.6 Mobile/15E148 Safari/604.1" );
    else if( deviceParam == "istablet" )
      m_env->setUserAgent( "Mozilla/5.0 (iPad; CPU OS 12_2 like Mac OS X) AppleWebKit/605.1.15"
                           " (KHTML, like Gecko) Mobile/15E148" );
    m_app = new FixtureApp( *m_env );
    m_lock.reset( new Wt::WApplication::UpdateLock( m_app ) );
    m_viewer = m_app->viewer();
    BOOST_REQUIRE( m_viewer );
    InterSpecUser::setPreferenceValue( m_viewer->m_user, "AutoSaveSpectraToDb", true, m_viewer );
    BOOST_TEST_MESSAGE( "Session as '" << m_viewer->m_user->userName() << "'" );
  }

  ~Session()
  {
    m_lock.reset();
    m_env.reset();
  }

  shared_ptr<SpecMeas> show( const string &filename, const string &serial = "SN-0" )
  {
    const shared_ptr<SpecMeas> meas = tiny_file( filename, serial, ++m_seed );
    m_viewer->fileManager()->addFile( meas->filename(), meas );
    m_viewer->setSpectrum( meas, {1}, SpecUtils::SpectrumType::Foreground, 0 );
    BOOST_REQUIRE( m_viewer->measurment( SpecUtils::SpectrumType::Foreground ) == meas );
    return meas;
  }

  /** Opens a file and stores it as an opened-but-not-stored spectrum (as auto-saving does). */
  shared_ptr<SpecMeas> showUnsaved( const string &filename, const string &serial = "SN-0" )
  {
    const shared_ptr<SpecMeas> meas = show( filename, serial );
    const shared_ptr<SpectraFileHeader> header = m_viewer->fileManager()->model()->fileHeader( meas );
    BOOST_REQUIRE( header );
    header->saveToDatabase( meas );
    return meas;
  }

  void addPeak( const double energy )
  {
    PeakDef peak( energy, 20.0, 1000.0 );
    peak.continuum()->setRange( energy - 100.0, energy + 100.0 );
    m_viewer->peakModel()->addNewPeak( peak );
  }

  /** Like the "Store As..." dialog: v1.0.12 takes the name and description from its widgets. */
  long long storeAs( const string &name, const string &desc = "" )
  {
    unique_ptr<Wt::WLineEdit> nameEdit( new Wt::WLineEdit() );
    nameEdit->setText( Wt::WString::fromUTF8( name ) );
    unique_ptr<Wt::WTextArea> descEdit( new Wt::WTextArea() );
    descEdit->setText( Wt::WString::fromUTF8( desc ) );
    m_viewer->finishStoreStateInDb( nameEdit.get(), descEdit.get(), nullptr, false, Wt::Dbo::ptr<UserState>() );
    const long long id = m_viewer->currentAppStateDbId();
    BOOST_REQUIRE( id >= 0 );
    return id;
  }

  void tag( const string &name )
  {
    const long long parent = m_viewer->currentAppStateDbId();
    BOOST_REQUIRE( parent >= 0 );
    std::shared_ptr<DataBaseUtils::DbSession> sql = m_viewer->sql();
    Wt::Dbo::ptr<UserState> state;
    {
      DataBaseUtils::DbTransaction transaction( *sql );
      state = sql->session()->find<UserState>().where( "id = ?" ).bind( parent ).resultValue();
      transaction.commit();
    }
    unique_ptr<Wt::WLineEdit> nameEdit( new Wt::WLineEdit() );
    nameEdit->setText( Wt::WString::fromUTF8( name ) );
    m_viewer->finishStoreStateInDb( nameEdit.get(), nullptr, nullptr, false, state );
  }

  /** Stores the connected state again ("Store"), after more work. */
  void store( const double energy )
  {
    addPeak( energy );
    m_viewer->stateSave();
  }

  /** What v1.0.12 does when a session ends: if connected to a stored state, that state is overwritten with
   the current work, and marked kEndOfSessionHEAD (StateType 4); otherwise a kEndOfSessionTemp state is
   saved.  (It first turns the users previous kEndOfSessionHEAD state back into a user-saved one.)
   */
  void endOfSession()
  {
    m_app->prepareForEndOfSession();
  }

  shared_ptr<DetectorPeakResponse> addDrf( const string &name, const string &formula )
  {
    auto drf = make_shared<DetectorPeakResponse>( name, "Fixture detector " + name );
    drf->setIntrinsicEfficiencyFormula( formula, 5.0f*PhysicalUnits::cm, PhysicalUnits::keV,
                                        0.0f, 0.0f, DetectorPeakResponse::EffGeometryType::FarField );
    DrfSelect::updateLastUsedTimeOrAddToDb( drf, m_viewer->m_user.id(), m_viewer->sql() );
    return drf;
  }

  /** Prefer `drf` for spectra with the serial number of `meas`. */
  void preferDrf( shared_ptr<DetectorPeakResponse> drf, shared_ptr<SpecMeas> meas )
  {
    DrfSelect::setUserPrefferedDetector( drf, m_viewer->sql(), m_viewer->m_user,
                                         UseDrfPref::UseDetectorSerialNumber, meas );
  }

  void addColorTheme( const string &name, const ColorTheme::PredefinedColorTheme base )
  {
    const unique_ptr<ColorTheme> theme = ColorTheme::predefinedTheme( base );
    BOOST_REQUIRE( theme );
    ColorThemeInfo *info = new ColorThemeInfo();
    info->user = m_viewer->m_user;
    info->theme_name = name;
    info->theme_description = "Fixture theme " + name;
    info->creation_time = Wt::WDateTime::fromString( "2021-03-04T05:06:07", "yyyy-MM-ddTHH:mm:ss" );
    info->modified_time = info->creation_time;
    info->json_data = ColorTheme::toJson( *theme );

    std::shared_ptr<DataBaseUtils::DbSession> sql = m_viewer->sql();
    DataBaseUtils::DbTransaction transaction( *sql );
    sql->session()->add( info );
    transaction.commit();
  }

  void addShieldingModel( const string &name )
  {
    ShieldingSourceModel *model = new ShieldingSourceModel();
    model->user = m_viewer->m_user;
    model->name = name;
    model->description = "Fixture model";
    model->creationTime = Wt::WDateTime::fromString( "2020-06-07T08:09:10", "yyyy-MM-ddTHH:mm:ss" );
    model->serializeTime = model->creationTime;
    model->xmlData = "<ShieldingSourceFit version=\"0\"></ShieldingSourceFit>";

    std::shared_ptr<DataBaseUtils::DbSession> sql = m_viewer->sql();
    DataBaseUtils::DbTransaction transaction( *sql );
    sql->session()->add( model );
    transaction.commit();
  }
};//class Session


/** Sets a users access times (given as "YYYY-MM-DD HH:MM:SS"), in the text format Wt 3 wrote them in:
 the date/time separator, and fractional seconds, are copied from the users current access time.
 */
void set_access_times( const string &user, string first, string previous, string current )
{
  DataBaseUtils::DbSession db;
  DataBaseUtils::DbTransaction transaction( db );

  // Use the separator, and fractional seconds, Wt 3 used when it wrote this users current access time.
  const string example = db.session()->query<string>( "SELECT CAST(currentAccessStartUTC AS TEXT) FROM InterSpecUser" )
                           .where( "userName = ?" ).bind( user ).resultValue();
  BOOST_REQUIRE_MESSAGE( example.size() >= 19, "Unexpected time format '" << example << "' for " << user );
  const char sep = example[10];
  const string frac = (example.size() > 19) ? example.substr( 19 ) : string();
  for( string *t : { &first, &previous, &current } )
  {
    (*t)[10] = sep;
    if( !frac.empty() && (frac[0] == '.') )
      *t += "." + string( frac.size() - 1, '0' );
  }

  db.session()->execute( "UPDATE InterSpecUser SET firstAccessUTC = ?, previousAccessUTC = ?, currentAccessStartUTC = ?"
                         " WHERE userName = ?" ).bind( first ).bind( previous ).bind( current ).bind( user );
  transaction.commit();
}//set_access_times(...)


void make_split_users_fixture()
{
  // Group "mobile": an iPad used before iPadOS 13 ("mobile_tablet"), between iPadOS 13 and the 2021
  //  user-agent fix (plain "mobile", deviceType 0), and since ("mobile_tablet", most recent).
  {
    Session s( "mobile", "istablet" );
    const auto meas = s.show( "ipad_fore.n42", "SN-SHARED" );
    s.addPeak( 661.7 );
    s.storeAs( "iPad survey", "Stored on the iPad" );
    s.tag( "iPad survey - tag" );
    s.showUnsaved( "ipad_unsaved.n42", "SN-TAB" );
    s.endOfSession();

    const auto shared = s.addDrf( "Shared DRF", "exp(-2.0 - 0.001*x)" );
    s.addDrf( "Tablet DRF", "exp(-2.5 - 0.001*x)" );
    s.preferDrf( shared, meas );
    s.addColorTheme( "Shared theme", ColorTheme::DarkColorTheme );
    InterSpecUser::setPreferenceValue<int>( s.m_viewer->m_user, "SpecFileQueryMaxSize", 50, s.m_viewer );
    InterSpecUser::setPreferenceValue( s.m_viewer->m_user, "ShowVerticalGridlines", false, s.m_viewer );
  }

  {
    Session s( "mobile", "" );
    const auto meas = s.show( "mac_ua_fore.n42", "SN-SHARED" );
    s.addPeak( 356.0 );
    s.storeAs( "Mac-UA survey", "Stored while iPadOS reported a Mac" );
    s.tag( "Mac-UA survey - tag" );
    s.showUnsaved( "mac_ua_unsaved.n42", "SN-OLD" );
    const auto oldmeas = s.showUnsaved( "mac_ua_unsaved2.n42", "SN-OLD" );
    s.endOfSession();

    const auto shared = s.addDrf( "Shared DRF", "exp(-2.0 - 0.001*x)" );
    s.addDrf( "Old iPad DRF", "exp(-3.0 - 0.001*x)" );
    s.preferDrf( shared, meas );     // Same rule as the survivor has: dropped
    s.preferDrf( shared, oldmeas );  // A rule the survivor lacks, to its own copy of a shared DRF: remapped
    s.addColorTheme( "Shared theme", ColorTheme::DarkColorTheme );
    s.addColorTheme( "Old theme", ColorTheme::DefaultColorTheme );
    s.addShieldingModel( "Old model" );
    InterSpecUser::setPreferenceValue( s.m_viewer->m_user, "ShowVerticalGridlines", true, s.m_viewer );
  }

  // Group "pixel": only ever a phone
  {
    Session s( "pixel", "isphone" );
    s.show( "pixel_fore.n42", "SN-PIX" );
    s.addPeak( 1173.2 );
    s.storeAs( "Phone survey" );
    s.endOfSession();
    InterSpecUser::setPreferenceValue<int>( s.m_viewer->m_user, "SpecFileQueryMaxSize", 60, s.m_viewer );
  }

  // Group "dev": a developer's desktop (most recent), with `?isphone=1` and `?istablet=1` sessions
  {
    Session s( "dev", "isphone" );
    s.show( "dev_phone_fore.n42", "SN-DEV" );
    s.storeAs( "Dev phone state" );
    s.endOfSession();
    s.addDrf( "Dev DRF", "exp(-1.5 - 0.002*x)" );
    InterSpecUser::setPreferenceValue<int>( s.m_viewer->m_user, "SpecFileQueryMaxSize", 55, s.m_viewer );
  }

  {
    Session s( "dev", "istablet" );
    s.show( "dev_tablet_fore.n42", "SN-DEV" );
    s.storeAs( "Dev tablet state" );
    s.tag( "Dev tablet state - tag" );
    InterSpecUser::setPreferenceValue<int>( s.m_viewer->m_user, "SpecFileQueryMaxSize", 40, s.m_viewer );
  }

  {
    Session s( "dev", "" );
    s.show( "dev_fore.n42", "SN-DEV" );
    s.addPeak( 511.0 );
    s.storeAs( "Dev desktop state" );
    s.store( 1460.8 );  //"Store" over it once
    s.endOfSession();
    s.addDrf( "Dev DRF", "exp(-1.5 - 0.002*x)" );
    InterSpecUser::setPreferenceValue<int>( s.m_viewer->m_user, "SpecFileQueryMaxSize", 30, s.m_viewer );
  }

  // Group "bob": a desktop user, and a different desktop user literally named "bob_phone" - not a split
  {
    Session s( "bob", "" );
    s.show( "bob_fore.n42", "SN-BOB" );
    s.storeAs( "Bob state" );
  }

  {
    Session s( "bob_phone", "" );
    s.show( "bob_phone_fore.n42", "SN-BOB" );
    s.storeAs( "Bob-phone state" );
  }

  // A single desktop user, untouched
  {
    Session s( "solo", "" );
    s.show( "solo_fore.n42", "SN-SOLO" );
    s.storeAs( "Solo state" );
    s.endOfSession();
  }

  set_access_times( "mobile_tablet", "2018-05-01 12:00:00", "2026-10-30 09:00:00", "2026-11-01 09:00:00" );
  set_access_times( "mobile",        "2019-10-01 12:00:00", "2021-01-15 09:00:00", "2021-02-01 09:00:00" );
  set_access_times( "pixel_phone",   "2023-03-01 12:00:00", "2026-09-01 09:00:00", "2026-09-02 09:00:00" );
  set_access_times( "dev",           "2024-01-01 12:00:00", "2026-11-19 09:00:00", "2026-11-20 09:00:00" );
  set_access_times( "dev_phone",     "2024-02-01 12:00:00", "2026-11-18 09:00:00", "2026-11-19 09:00:00" );
  set_access_times( "dev_tablet",    "2023-12-01 12:00:00", "2026-05-01 09:00:00", "2026-06-01 09:00:00" );
  set_access_times( "bob",           "2022-01-01 12:00:00", "2026-01-01 09:00:00", "2026-01-02 09:00:00" );
  set_access_times( "bob_phone",     "2022-02-01 12:00:00", "2026-02-01 09:00:00", "2026-02-02 09:00:00" );
  set_access_times( "solo",          "2022-03-01 12:00:00", "2026-03-01 09:00:00", "2026-03-02 09:00:00" );
}//make_split_users_fixture()


void make_single_user_fixture()
{
  // The usual case: one desktop user
  {
    Session s( "analyst", "" );
    const auto meas = s.show( "analyst_fore.n42", "SN-AN" );
    s.addPeak( 661.7 );
    s.storeAs( "Analyst state", "With a tag and auto-saved work" );
    s.tag( "Analyst state - tag" );
    s.store( 1460.8 );
    s.addPeak( 1001.0 );  //Unstored work, which ending the session (connected) stores into the state
    s.showUnsaved( "analyst_unsaved.n42", "SN-AN" );
    s.endOfSession();
    const auto drf = s.addDrf( "Analyst DRF", "exp(-2.2 - 0.001*x)" );
    s.preferDrf( drf, meas );
    s.addColorTheme( "Analyst theme", ColorTheme::DarkColorTheme );
    s.addShieldingModel( "Analyst model" );
    InterSpecUser::setPreferenceValue<int>( s.m_viewer->m_user, "SpecFileQueryMaxSize", 35, s.m_viewer );
  }
  set_access_times( "analyst", "2022-04-06 04:51:50", "2026-09-23 06:44:48", "2026-09-24 06:44:48" );
}//make_single_user_fixture()
}//namespace


BOOST_AUTO_TEST_CASE( GenerateFixture )
{
  const char * const out_env = getenv( "INTERSPEC_DB_FIXTURE_OUT" );
  const char * const which_env = getenv( "INTERSPEC_DB_FIXTURE" );
  if( !out_env || !which_env )
  {
    BOOST_TEST_MESSAGE( "INTERSPEC_DB_FIXTURE and INTERSPEC_DB_FIXTURE_OUT not set; nothing to do." );
    return;
  }

  BOOST_REQUIRE_EQUAL( DB_SCHEMA_VERSION, 11 );
  const string out = out_env, which = which_env;
  BOOST_REQUIRE( (which == "split") || (which == "single") );
  BOOST_REQUIRE_MESSAGE( !SpecUtils::is_file( out ), "'" << out << "' already exists" );

  set_test_data_dir();

  // Make the database the way a new InterSpec v1.0.12 install does: tables, and the schema version
  DataBaseUtils::setPreferenceDatabaseFile( out );
  DataBaseVersionUpgrade::checkAndUpgradeVersion();

  if( which == "split" )
    make_split_users_fixture();
  else
    make_single_user_fixture();

  BOOST_TEST_MESSAGE( "Wrote " << out << " (" << SpecUtils::file_size( out ) << " bytes)" );
}//GenerateFixture
