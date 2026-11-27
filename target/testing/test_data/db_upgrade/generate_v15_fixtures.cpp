/* Generator of the schema-15 database fixtures in target/testing/test_data/db_upgrade/.

 Must be built and run against a schema-15 InterSpec (before the version-16 upgrade existed); it drives
 real InterSpec sessions (in the unit-test build's in-memory database) as different OS users and
 devices, the way older InterSpec versions split one person into "<user>", "<user>_phone", and
 "<user>_tablet", then copies the database out with `VACUUM INTO`.

 It was built, in place of test_DbUserMerge.cpp (it is not part of the build), and run as:
   INTERSPEC_DB_FIXTURE_OUT=<dir> ./test_DbUserMerge -- --datadir=<InterSpec>/data
 */

#include "InterSpec_config.h"

#include <set>
#include <map>
#include <string>
#include <vector>
#include <memory>
#include <cstdlib>
#include <iostream>

#define BOOST_TEST_MODULE GenerateDbUserMergeFixtures
#include <boost/test/included/unit_test.hpp>

#include <Wt/WApplication.h>
#include <Wt/Http/Request.h>
#include <Wt/Dbo/Dbo.h>
#include <Wt/Dbo/SqlConnection.h>
#include <Wt/Dbo/SqlConnectionPool.h>
#include <Wt/Test/WTestEnvironment.h>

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
#include "InterSpec/UserPreferences.h"
#include "InterSpec/SpecMeasManager.h"
#include "InterSpec/SpectraFileModel.h"
#include "InterSpec/DetectorPeakResponse.h"

using namespace std;

namespace
{
string g_app_root;

void set_test_data_dir()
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


/** One InterSpec session, as OS user `osUser`, on a desktop, phone ("isphone"), or tablet ("istablet"). */
class Session
{
public:
  unique_ptr<Wt::Test::WTestEnvironment> m_env;
  InterSpecApp *m_app = nullptr;
  unique_ptr<Wt::WApplication::UpdateLock> m_lock;
  InterSpec *m_viewer = nullptr;
  int m_seed = 0;

  Session( const string &osUser, const string &deviceParam )
  {
#ifdef _WIN32
    _putenv_s( "USER", osUser.c_str() );  //InterSpecApp::userNameFromOS() reads USER first
#else
    setenv( "USER", osUser.c_str(), 1 );
#endif
    m_env.reset( new Wt::Test::WTestEnvironment( "", "", Wt::EntryPointType::Application ) );
    m_env->setAppRoot( g_app_root );
    Wt::Http::ParameterMap params;
    params["restore"] = { "0" };
    if( !deviceParam.empty() )
      params[deviceParam] = { "1" };
    m_env->setParameterMap( params );
    m_app = new InterSpecApp( *m_env );
    m_lock.reset( new Wt::WApplication::UpdateLock( m_app ) );
    m_viewer = m_app->viewer();
    BOOST_REQUIRE( m_viewer );
    UserPreferences::setPreferenceValue<bool>( "AutoSaveSpectraToDb", true, m_viewer );
    BOOST_TEST_MESSAGE( "Session as '" << m_viewer->user()->userName() << "'" );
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
    m_viewer->setSpectrum( meas, {1}, SpecUtils::SpectrumType::Foreground, {} );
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

  long long storeAs( const string &name, const string &desc = "" )
  {
    m_viewer->finishStoreStateInDb( name, desc, Wt::Dbo::ptr<UserState>() );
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
    m_viewer->finishStoreStateInDb( name, "", state );
  }

  /** Modifies the connected state's work and saves it as auto-saved work (like switching spectra). */
  void autoSaveWork( const double energy )
  {
    addPeak( energy );
    m_viewer->saveStateAtForegroundChange( false );
  }

  void endOfSession()
  {
    m_viewer->saveStateForEndOfSession();
  }

  shared_ptr<DetectorPeakResponse> addDrf( const string &name, const string &formula )
  {
    auto drf = make_shared<DetectorPeakResponse>( name, "Fixture detector " + name );
    drf->setIntrinsicEfficiencyFormula( formula, 5.0f*PhysicalUnits::cm, PhysicalUnits::keV,
                                        0.0f, 0.0f, DetectorPeakResponse::EffGeometryType::FarFieldIntrinsic );
    BOOST_REQUIRE( DrfSelect::updateLastUsedTimeOrAddToDb( drf, m_viewer->user().id(), m_viewer->sql() ) );
    return drf;
  }

  /** Prefer `drf` for spectra with the serial number of `meas`. */
  void preferDrf( shared_ptr<DetectorPeakResponse> drf, shared_ptr<SpecMeas> meas )
  {
    DrfSelect::setUserPrefferedDetector( drf, m_viewer->sql(), m_viewer->user(),
                                         UseDrfPref::UseDetectorSerialNumber, meas );
  }

  void addColorTheme( const string &name, const ColorTheme::PredefinedColorTheme base )
  {
    const unique_ptr<ColorTheme> theme = ColorTheme::predefinedTheme( base );
    BOOST_REQUIRE( theme );
    auto info = make_unique<ColorThemeInfo>();
    info->user = m_viewer->user();
    info->theme_name = name;
    info->theme_description = "Fixture theme " + name;
    info->creation_time = Wt::WDateTime::fromString( "2021-03-04T05:06:07", "yyyy-MM-ddTHH:mm:ss" );
    info->modified_time = info->creation_time;
    info->json_data = ColorTheme::toJson( *theme );

    std::shared_ptr<DataBaseUtils::DbSession> sql = m_viewer->sql();
    DataBaseUtils::DbTransaction transaction( *sql );
    sql->session()->add( std::move(info) );
    transaction.commit();
  }

  void addShieldingModel( const string &name )
  {
    auto model = make_unique<ShieldingSourceModel>();
    model->user = m_viewer->user();
    model->name = name;
    model->description = "Fixture model";
    model->creationTime = Wt::WDateTime::fromString( "2020-06-07T08:09:10", "yyyy-MM-ddTHH:mm:ss" );
    model->serializeTime = model->creationTime;
    model->xmlData = "<ShieldingSourceFit version=\"0\"></ShieldingSourceFit>";

    std::shared_ptr<DataBaseUtils::DbSession> sql = m_viewer->sql();
    DataBaseUtils::DbTransaction transaction( *sql );
    sql->session()->add( std::move(model) );
    transaction.commit();
  }
};//class Session


void execute( const string &sql )
{
  DataBaseUtils::DbSession db;
  DataBaseUtils::DbTransaction transaction( db );
  db.session()->execute( sql );
  transaction.commit();
}


void set_access_times( const string &user, const string &first, const string &previous, const string &current )
{
  DataBaseUtils::DbSession db;
  DataBaseUtils::DbTransaction transaction( db );
  db.session()->execute( "UPDATE InterSpecUser SET firstAccessUTC = ?, previousAccessUTC = ?, currentAccessStartUTC = ?"
                         " WHERE userName = ?" ).bind( first ).bind( previous ).bind( current ).bind( user );
  transaction.commit();
}


/** Copies the in-memory database to `path`, then empties it. */
void write_database_and_clear( const string &path )
{
  if( SpecUtils::is_file( path ) )
    BOOST_REQUIRE( SpecUtils::remove_file( path ) );

  // The unit-test build's in-memory database never gets the registry (DataBaseVersionUpgrade makes
  //  it in the app), so stamp it as InterSpec 15 would have.
  execute( "CREATE TABLE IF NOT EXISTS InterSpecRegistry(schema_version INTEGER)" );
  execute( "DELETE FROM InterSpecRegistry" );
  execute( "INSERT INTO InterSpecRegistry(schema_version) VALUES (15)" );

  Wt::Dbo::SqlConnectionPool *pool = DataBaseUtils::databaseConnectionPool();
  std::unique_ptr<Wt::Dbo::SqlConnection> conn = pool->getConnection();
  conn->executeSql( "VACUUM INTO '" + path + "'" );
  pool->returnConnection( std::move(conn) );
  BOOST_REQUIRE( SpecUtils::is_file( path ) );
  BOOST_TEST_MESSAGE( "Wrote " << path << " (" << SpecUtils::file_size(path) << " bytes)" );

  // Deleting the users cascades to everything that belongs to them (Wt turns on SQLite foreign keys).
  execute( "DELETE FROM InterSpecUser" );
  execute( "DELETE FROM DetectorPeakResponse" );
}//write_database_and_clear(...)
}//namespace


BOOST_AUTO_TEST_CASE( GenerateFixtures )
{
  const char * const outdir_env = getenv( "INTERSPEC_DB_FIXTURE_OUT" );
  if( !outdir_env )
  {
    BOOST_TEST_MESSAGE( "INTERSPEC_DB_FIXTURE_OUT not set; nothing to do." );
    return;
  }

  BOOST_REQUIRE_EQUAL( DB_SCHEMA_VERSION, 15 );

  set_test_data_dir();
  const string outdir = outdir_env;
  BOOST_REQUIRE( SpecUtils::is_directory( outdir ) );

  // ---------------------------------------------------------------------------------------------
  //  v15_split_users.sqlite
  // ---------------------------------------------------------------------------------------------

  // Group "mobile": an iPad used before iPadOS 13 ("mobile_tablet"), between iPadOS 13 and the 2021
  //  user-agent fix (plain "mobile", deviceType 0), and since ("mobile_tablet", most recent).
  {
    Session s( "mobile", "istablet" );
    const auto meas = s.show( "ipad_fore.n42", "SN-SHARED" );
    s.addPeak( 661.7 );
    s.storeAs( "iPad survey", "Stored on the iPad" );
    s.tag( "iPad survey - tag" );
    s.autoSaveWork( 1460.8 );
    s.showUnsaved( "ipad_unsaved.n42", "SN-TAB" );
    s.endOfSession();

    const auto shared = s.addDrf( "Shared DRF", "exp(-2.0 - 0.001*x)" );
    s.addDrf( "Tablet DRF", "exp(-2.5 - 0.001*x)" );
    s.preferDrf( shared, meas );
    s.addColorTheme( "Shared theme", ColorTheme::DarkColorTheme );
    UserPreferences::setPreferenceValue<int>( "LlmSidePanelPct", 50, s.m_viewer );
    UserPreferences::setPreferenceValue<bool>( "ShowVerticalGridlines", false, s.m_viewer );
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
    UserPreferences::setPreferenceValue<bool>( "ShowVerticalGridlines", true, s.m_viewer );
  }

  // Group "pixel": only ever a phone
  {
    Session s( "pixel", "isphone" );
    s.show( "pixel_fore.n42", "SN-PIX" );
    s.addPeak( 1173.2 );
    s.storeAs( "Phone survey" );
    s.endOfSession();
    UserPreferences::setPreferenceValue<int>( "LlmSidePanelPct", 60, s.m_viewer );
  }

  // Group "dev": a developer's desktop (most recent), with `?isphone=1` and `?istablet=1` sessions
  {
    Session s( "dev", "isphone" );
    s.show( "dev_phone_fore.n42", "SN-DEV" );
    s.storeAs( "Dev phone state" );
    s.endOfSession();
    s.addDrf( "Dev DRF", "exp(-1.5 - 0.002*x)" );
    UserPreferences::setPreferenceValue<int>( "LlmSidePanelPct", 55, s.m_viewer );
  }

  {
    Session s( "dev", "istablet" );
    s.show( "dev_tablet_fore.n42", "SN-DEV" );
    s.storeAs( "Dev tablet state" );
    s.tag( "Dev tablet state - tag" );
    UserPreferences::setPreferenceValue<int>( "LlmSidePanelPct", 40, s.m_viewer );
  }

  {
    Session s( "dev", "" );
    s.show( "dev_fore.n42", "SN-DEV" );
    s.addPeak( 511.0 );
    s.storeAs( "Dev desktop state" );
    s.autoSaveWork( 583.2 );
    s.endOfSession();
    s.addDrf( "Dev DRF", "exp(-1.5 - 0.002*x)" );
    UserPreferences::setPreferenceValue<int>( "LlmSidePanelPct", 30, s.m_viewer );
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

  set_access_times( "mobile_tablet", "2018-05-01T12:00:00", "2026-10-30T09:00:00", "2026-11-01T09:00:00" );
  set_access_times( "mobile",        "2019-10-01T12:00:00", "2021-01-15T09:00:00", "2021-02-01T09:00:00" );
  set_access_times( "pixel_phone",   "2023-03-01T12:00:00", "2026-09-01T09:00:00", "2026-09-02T09:00:00" );
  set_access_times( "dev",           "2024-01-01T12:00:00", "2026-11-19T09:00:00", "2026-11-20T09:00:00" );
  set_access_times( "dev_phone",     "2024-02-01T12:00:00", "2026-11-18T09:00:00", "2026-11-19T09:00:00" );
  set_access_times( "dev_tablet",    "2023-12-01T12:00:00", "2026-05-01T09:00:00", "2026-06-01T09:00:00" );
  set_access_times( "bob",           "2022-01-01T12:00:00", "2026-01-01T09:00:00", "2026-01-02T09:00:00" );
  set_access_times( "bob_phone",     "2022-02-01T12:00:00", "2026-02-01T09:00:00", "2026-02-02T09:00:00" );
  set_access_times( "solo",          "2022-03-01T12:00:00", "2026-03-01T09:00:00", "2026-03-02T09:00:00" );

  write_database_and_clear( SpecUtils::append_path( outdir, "v15_split_users.sqlite" ) );

  // ---------------------------------------------------------------------------------------------
  //  v15_single_user.sqlite: the usual case - one desktop user
  // ---------------------------------------------------------------------------------------------
  {
    Session s( "analyst", "" );
    const auto meas = s.show( "analyst_fore.n42", "SN-AN" );
    s.addPeak( 661.7 );
    s.storeAs( "Analyst state", "With a tag and auto-saved work" );
    s.tag( "Analyst state - tag" );
    s.autoSaveWork( 1001.0 );
    s.showUnsaved( "analyst_unsaved.n42", "SN-AN" );
    s.endOfSession();
    const auto drf = s.addDrf( "Analyst DRF", "exp(-2.2 - 0.001*x)" );
    s.preferDrf( drf, meas );
    s.addColorTheme( "Analyst theme", ColorTheme::DarkColorTheme );
    UserPreferences::setPreferenceValue<int>( "LlmSidePanelPct", 35, s.m_viewer );
  }
  set_access_times( "analyst", "2022-04-06T04:51:50", "2026-09-23T06:44:48", "2026-09-24T06:44:48" );

  write_database_and_clear( SpecUtils::append_path( outdir, "v15_single_user.sqlite" ) );
}//GenerateFixtures
