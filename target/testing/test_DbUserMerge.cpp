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

#include <set>
#include <map>
#include <cmath>
#include <random>
#include <string>
#include <vector>
#include <memory>
#include <cstdlib>
#include <fstream>
#include <filesystem>
#include <iostream>
#include <algorithm>
#include <stdexcept>

#define BOOST_TEST_MODULE TestDbUserMerge
#include <boost/test/included/unit_test.hpp>

#include <nlohmann/json.hpp>

#include <Wt/WApplication.h>
#include <Wt/Http/Request.h>
#include <Wt/Dbo/Dbo.h>
#include <Wt/Dbo/backend/Sqlite3.h>
#include <Wt/Test/WTestEnvironment.h>

#include "SpecUtils/SpecFile.h"
#include "SpecUtils/Filesystem.h"
#include "SpecUtils/StringAlgo.h"
#include "SpecUtils/EnergyCalibration.h"

#include "InterSpec/PeakDef.h"
#include "InterSpec/SpecMeas.h"
#include "InterSpec/PeakModel.h"
#include "InterSpec/InterSpec.h"
#include "InterSpec/InterSpecApp.h"
#include "InterSpec/InterSpecUser.h"
#include "InterSpec/DataBaseUtils.h"
#include "InterSpec/PhysicalUnits.h"
#include "InterSpec/SpecMeasManager.h"
#include "InterSpec/UserPreferences.h"
#include "InterSpec/SpectraFileModel.h"
#include "InterSpec/UserStatePackage.h"
#include "InterSpec/DetectorPeakResponse.h"
#include "InterSpec/DataBaseVersionUpgrade.h"

using namespace std;

/** Tests of upgrading the database to schema 16: the `UserState.Provenance` and `UserFileInDb.OtherFileOfState_id`
 columns, restoring InterSpec v1.0.12's kEndOfSessionHEAD states (StateType 4) to user-saved states, and
 (non-web builds) merging the per-device users older versions made - "<name>", "<name>_phone", and
 "<name>_tablet" - into one user.

 The databases in test_data/db_upgrade/ were made by driving real InterSpec sessions as different OS users and
 devices: v11_* by the InterSpec v1.0.12 release, v12_* by v1.0.14 (both built with Wt 3, as released), and
 v15_* by a development version (the generate_v*_fixtures.cpp next to them have how).  The central check is
 that every row of every table comes through the upgrade unchanged, except for exactly the changes the
 upgrade is meant to make - so no user data can quietly go missing - and that the app can then use it all.
 */

#if( USE_DB_TO_STORE_SPECTRA && USE_SQLITE3_DB && !BUILD_FOR_WEB_DEPLOYMENT )

namespace
{
string g_datadir, g_testfiledir, g_app_root;

/** The fixture database the "AppSessionsOnFixture" test case uses ("--fixture=<name>"). */
string g_app_fixture;

void set_dirs()
{
  static bool s_have_set = false;
  if( s_have_set )
    return;
  s_have_set = true;

  const int argc = boost::unit_test::framework::master_test_suite().argc;
  char ** const argv = boost::unit_test::framework::master_test_suite().argv;
  for( int i = 1; i < argc; ++i )
  {
    const string arg = argv[i];
    if( SpecUtils::istarts_with( arg, "--datadir=" ) )
      g_datadir = arg.substr( 10 );
    else if( SpecUtils::istarts_with( arg, "--testfiledir=" ) )
      g_testfiledir = arg.substr( 14 );
    else if( SpecUtils::istarts_with( arg, "--fixture=" ) )
      g_app_fixture = arg.substr( 10 );
  }
  SpecUtils::ireplace_all( g_datadir, "%20", " " );
  SpecUtils::ireplace_all( g_testfiledir, "%20", " " );

  if( g_datadir.empty() )
  {
    for( const char * const d : { "data", "../data", "../../data", "../../../data" } )
    {
      if( SpecUtils::is_file( SpecUtils::append_path( d, "sandia.decay.xml" ) ) )
      {
        g_datadir = d;
        break;
      }
    }
  }//if( g_datadir.empty() )

  if( g_testfiledir.empty() )
    g_testfiledir = SpecUtils::append_path( g_datadir, "../target/testing/test_data" );

  BOOST_REQUIRE_MESSAGE( SpecUtils::is_file( SpecUtils::append_path( g_datadir, "sandia.decay.xml" ) ),
                         "No data directory at '" << g_datadir << "'" );
  InterSpec::setStaticDataDirectory( g_datadir );
  g_app_root = SpecUtils::lexically_normalize_path( SpecUtils::append_path( g_datadir, ".." ) );
}//set_dirs()


/** A copy of a fixture database, in a new temporary directory; removed (with its backup) when done. */
struct TempDb
{
  string dir, path;

  explicit TempDb( const string &fixture, const bool keep = false )
    : m_keep( keep )
  {
    set_dirs();
    const string src = SpecUtils::append_path( g_testfiledir, "db_upgrade/" + fixture );
    BOOST_REQUIRE_MESSAGE( SpecUtils::is_file( src ), "No fixture database at '" << src << "'" );

    std::random_device rd;
    dir = SpecUtils::append_path( SpecUtils::temp_dir(),
                                  "InterSpec_DbUserMerge_" + std::to_string( rd() ) + std::to_string( rd() ) );
    BOOST_REQUIRE( SpecUtils::create_directory( dir ) == 1 );
    path = SpecUtils::append_path( dir, "InterSpecUserData.db" );

    std::ifstream input( src.c_str(), ios::in | ios::binary );
    std::ofstream output( path.c_str(), ios::out | ios::binary );
    BOOST_REQUIRE( input && output );
    output << input.rdbuf();
    output.close();
    BOOST_REQUIRE( SpecUtils::file_size( path ) == SpecUtils::file_size( src ) );
  }

  string backupPath() const
  {
    return DataBaseVersionUpgrade::userMergeBackupPath( path );
  }

  ~TempDb()
  {
    if( m_keep )
      return;
    for( const string &f : { path, backupPath(), path + "-journal" } )
    {
      if( SpecUtils::is_file( f ) )
        SpecUtils::remove_file( f );
    }
    SpecUtils::remove_file( dir );  //rmdir of the (now empty) directory
  }

private:
  bool m_keep;
};//struct TempDb


std::unique_ptr<Wt::Dbo::Session> open_db( const string &path )
{
  auto session = std::make_unique<Wt::Dbo::Session>();
  session->setConnection( std::make_unique<Wt::Dbo::backend::Sqlite3>( path ) );
  mapDbClasses( session.get() );
  return session;
}


void execute( const string &path, const string &sql )
{
  const auto session = open_db( path );
  Wt::Dbo::Transaction transaction( *session );
  session->execute( sql );
  transaction.commit();
}


/** Every row of a table, as SQL literals (SQLite's `quote()`), by row id (or, without an id column, by row). */
struct Table
{
  vector<string> columns;
  map<string,vector<string>> rows;

  size_t col( const string &name ) const
  {
    const auto pos = std::find( begin(columns), end(columns), name );
    BOOST_REQUIRE_MESSAGE( pos != end(columns), "No column " << name );
    return static_cast<size_t>( pos - begin(columns) );
  }

  bool has( const string &id ) const { return rows.count( id ) > 0; }

  string value( const string &id, const string &column ) const
  {
    const auto pos = rows.find( id );
    BOOST_REQUIRE_MESSAGE( pos != end(rows), "No row " << id );
    return pos->second.at( col( column ) );
  }

  /** The ids of rows with `column` equal to `literal`. */
  vector<string> where( const string &column, const string &literal ) const
  {
    vector<string> answer;
    const size_t c = col( column );
    for( const auto &id_row : rows )
    {
      if( id_row.second.at( c ) == literal )
        answer.push_back( id_row.first );
    }
    return answer;
  }
};//struct Table

typedef map<string,Table> Dump;


Dump dump_db( const string &path )
{
  const auto session = open_db( path );
  Wt::Dbo::Transaction transaction( *session );

  const Wt::Dbo::collection<string> table_names = session->query<string>(
            "SELECT name FROM sqlite_master WHERE type = 'table' AND name NOT LIKE 'sqlite_%'" ).resultList();
  const vector<string> tables( table_names.begin(), table_names.end() );

  Dump answer;
  for( const string &name : tables )
  {
    Table &table = answer[name];
    const Wt::Dbo::collection<string> cols = session->query<string>(
                                     "SELECT name FROM pragma_table_info(?) ORDER BY cid" ).bind( name ).resultList();
    table.columns.assign( cols.begin(), cols.end() );

    string expr;
    for( const string &c : table.columns )
      expr += (expr.empty() ? "" : " || char(31) || ") + string( "quote(\"" ) + c + "\")";

    const Wt::Dbo::collection<string> rows = session->query<string>( "SELECT (" + expr + ") FROM \"" + name + "\"" ).resultList();
    const auto id_pos = std::find( begin(table.columns), end(table.columns), "id" );
    for( const string &row : rows )
    {
      vector<string> values( 1 );
      for( const char c : row )
      {
        if( c == '\x1f' )
          values.emplace_back();
        else
          values.back() += c;
      }
      BOOST_REQUIRE_EQUAL( values.size(), table.columns.size() );

      const string key = (id_pos == end(table.columns)) ? row : values[id_pos - begin(table.columns)];
      table.rows[key] = values;
    }
  }//for( loop over tables )

  transaction.commit();
  return answer;
}//dump_db(...)


/** A SQL text literal, e.g. "'mobile'" for mobile. */
string lit( const string &text )
{
  string answer = "'";
  for( const char c : text )
  {
    answer += c;
    if( c == '\'' )
      answer += '\'';
  }
  return answer + "'";
}


/** The text of a SQL text literal; "" for NULL. */
string text( const string &literal )
{
  if( literal == "NULL" )
    return "";
  BOOST_REQUIRE( (literal.size() >= 2) && (literal.front() == '\'') && (literal.back() == '\'') );
  string answer;
  for( size_t i = 1; (i + 1) < literal.size(); ++i )
  {
    answer += literal[i];
    if( (literal[i] == '\'') && ((i + 2) < literal.size()) && (literal[i+1] == '\'') )
      ++i;
  }
  return answer;
}


map<string,string> user_ids( const Dump &dump )
{
  map<string,string> answer;
  const Table &users = dump.at( "InterSpecUser" );
  for( const auto &id_row : users.rows )
    answer[text( id_row.second.at( users.col( "userName" ) ) )] = id_row.first;
  return answer;
}


/** Checks each `after` row of `table` equals its `before` row, except for the columns in `except`. */
void check_same_row( const Dump &before, const Dump &after, const string &table, const string &id,
                     const set<string> &except )
{
  const Table &b = before.at( table ), &a = after.at( table );
  BOOST_REQUIRE_MESSAGE( a.has( id ), table << " row " << id << " is missing" );
  for( const string &column : b.columns )
  {
    if( except.count( column ) )
      continue;
    BOOST_CHECK_MESSAGE( b.value( id, column ) == a.value( id, column ),
                         table << " row " << id << " column " << column << " changed from "
                         << b.value( id, column ).substr( 0, 80 ) << " to " << a.value( id, column ).substr( 0, 80 ) );
  }
}//check_same_row(...)


/** Integrity a merge must preserve: every reference to a user, state, file, or detector resolves, and each
 file that is part of a state belongs to exactly one state.
 */
void check_integrity( const Dump &dump )
{
  const Table &users = dump.at( "InterSpecUser" );
  for( const auto &name_table : dump )
  {
    const Table &table = name_table.second;
    if( std::find( begin(table.columns), end(table.columns), "InterSpecUser_id" ) == end(table.columns) )
      continue;
    for( const auto &id_row : table.rows )
    {
      const string user = id_row.second.at( table.col( "InterSpecUser_id" ) );
      BOOST_CHECK_MESSAGE( (user == "NULL") || users.has( user ),
                           name_table.first << " row " << id_row.first << " refers to missing user " << user );
    }
  }//for( loop over tables )

  const Table &states = dump.at( "UserState" ), &files = dump.at( "UserFileInDb" );
  map<string,int> uses;
  for( const auto &id_row : states.rows )
  {
    const string parent = id_row.second.at( states.col( "SnapshotTagParent_id" ) );
    BOOST_CHECK_MESSAGE( (parent == "NULL") || states.has( parent ), "State " << id_row.first << " has a missing parent" );

    set<string> state_files;
    for( const char *c : { "ForegroundId", "BackgroundId", "SecondForegroundId" } )
    {
      const string f = id_row.second.at( states.col( c ) );
      if( (f == "NULL") || (f == "-1") )
        continue;
      BOOST_CHECK_MESSAGE( files.has( f ), "State " << id_row.first << " refers to missing file " << f );
      state_files.insert( f );
    }
    for( const string &f : state_files )
      uses[f] += 1;
  }//for( loop over states )

  // The states other (not displayed) files, once the schema 16 column is there
  if( std::find( begin(files.columns), end(files.columns), "OtherFileOfState_id" ) != end(files.columns) )
  {
    for( const auto &id_row : files.rows )
    {
      const string state = id_row.second.at( files.col( "OtherFileOfState_id" ) );
      if( state == "NULL" )
        continue;
      BOOST_CHECK_MESSAGE( states.has( state ), "File " << id_row.first << " is an other file of missing state " << state );
      uses[id_row.first] += 1;
    }
  }//if( the files have the OtherFileOfState_id column )

  for( const auto &id_row : files.rows )
  {
    if( id_row.second.at( files.col( "IsPartOfSaveState" ) ) == "1" )
      BOOST_CHECK_MESSAGE( uses[id_row.first] == 1, "State file " << id_row.first << " is used by " << uses[id_row.first] << " states" );
  }

  const Table &data = dump.at( "UserFileInDbData" );
  for( const auto &id_row : data.rows )
    BOOST_CHECK_MESSAGE( files.has( id_row.second.at( data.col( "UserFileInDb_id" ) ) ), "Orphaned file data " << id_row.first );

  const Table &drfs = dump.at( "DetectorPeakResponse" ), &rules = dump.at( "UseDrfPref" );
  for( const auto &id_row : rules.rows )
  {
    const string drf = id_row.second.at( rules.col( "DrfIndex" ) );
    BOOST_CHECK_MESSAGE( drfs.has( drf ), "Detector rule " << id_row.first << " refers to missing detector " << drf );
    if( drfs.has( drf ) )
      BOOST_CHECK_EQUAL( drfs.value( drf, "InterSpecUser_id" ), id_row.second.at( rules.col( "InterSpecUser_id" ) ) );
  }
}//check_integrity(...)


bool equal_dumps( const Dump &lhs, const Dump &rhs )
{
  if( lhs.size() != rhs.size() )
    return false;
  for( const auto &name_table : lhs )
  {
    const auto pos = rhs.find( name_table.first );
    if( (pos == end(rhs)) || (pos->second.columns != name_table.second.columns)
        || (pos->second.rows != name_table.second.rows) )
      return false;
  }
  return true;
}


/** One app session, as OS user `osUser`, on a desktop, phone ("isphone"), or tablet ("istablet"). */
class Session
{
public:
  unique_ptr<Wt::Test::WTestEnvironment> m_env;
  InterSpecApp *m_app = nullptr;
  unique_ptr<Wt::WApplication::UpdateLock> m_lock;
  InterSpec *m_viewer = nullptr;

  Session( const string &osUser, const string &deviceParam )
  {
    set_dirs();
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
    BOOST_REQUIRE( m_viewer && m_viewer->user() );
  }

  ~Session()
  {
    m_lock.reset();
    m_env.reset();
  }

  string userName() const { return m_viewer->user()->userName(); }

  int sidePanelPct() const { return UserPreferences::preferenceValue<int>( "LlmSidePanelPct", m_viewer ); }

  /** The user's top-level saved states, and their child states, by name. */
  map<string,Wt::Dbo::ptr<UserState>> states()
  {
    map<string,Wt::Dbo::ptr<UserState>> answer;
    std::shared_ptr<DataBaseUtils::DbSession> sql = m_viewer->sql();
    DataBaseUtils::DbTransaction transaction( *sql );
    const Wt::Dbo::collection<Wt::Dbo::ptr<UserState>> states = sql->session()->find<UserState>()
      .where( "InterSpecUser_id = ? AND StateType <> ?" )
      .bind( m_viewer->user().id() ).bind( int(UserState::kEndOfSessionTemp) );
    for( const Wt::Dbo::ptr<UserState> &state : states )
      answer[state->name.toUTF8()] = state;
    transaction.commit();
    return answer;
  }

  /** Loads a state, returning the foreground file name and number of peaks. */
  pair<string,size_t> load( Wt::Dbo::ptr<UserState> state )
  {
    BOOST_REQUIRE_NO_THROW( m_viewer->loadStateFromDb( state ) );
    const shared_ptr<SpecMeas> fore = m_viewer->measurment( SpecUtils::SpectrumType::Foreground );
    BOOST_REQUIRE( fore );
    return make_pair( fore->filename(), m_viewer->peakModel()->npeaks() );
  }
};//class Session
}//namespace


// Runs first: points the app's database (which can only be set once per process) at an upgraded copy of the
//  split-users fixture, then checks the merged users through real sessions - logins, preferences per device,
//  and loading the merged-in states.
BOOST_AUTO_TEST_CASE( AppSessionsAfterUpgrade )
{
  static TempDb db( "v15_split_users.sqlite", true );  //the apps database for the rest of the process
  DataBaseUtils::setPreferenceDatabaseFile( db.path );
  DataBaseVersionUpgrade::checkAndUpgradeVersion();
  BOOST_CHECK( SpecUtils::is_file( db.backupPath() ) );

  {
    Session s( "mobile", "istablet" );
    BOOST_CHECK_EQUAL( s.userName(), "mobile" );
    BOOST_CHECK_EQUAL( s.sidePanelPct(), 50 );

    map<string,Wt::Dbo::ptr<UserState>> states = s.states();
    const map<string,pair<string,size_t>> expected{
      { "iPad survey",          { "ipad_fore.n42",   1 } },
      { "iPad survey - tag",    { "ipad_fore.n42",   1 } },
      { "Mac-UA survey",        { "mac_ua_fore.n42", 1 } },
      { "Mac-UA survey - tag",  { "mac_ua_fore.n42", 1 } }
    };
    for( const auto &name_result : expected )
    {
      BOOST_REQUIRE_MESSAGE( states.count( name_result.first ), "Missing state '" << name_result.first << "'" );
      BOOST_CHECK( s.load( states[name_result.first] ) == name_result.second );
    }
  }

  {
    Session s( "dev", "isphone" );
    BOOST_CHECK_EQUAL( s.userName(), "dev" );
    BOOST_CHECK_EQUAL( s.sidePanelPct(), 30 );  // the kept (desktop) user's preferences, on any device
    UserPreferences::setPreferenceValue<int>( "LlmSidePanelPct", 70, s.m_viewer );
  }

  {
    Session s( "dev", "" );
    BOOST_CHECK_EQUAL( s.sidePanelPct(), 70 );  // one value per user, whatever the device
    map<string,Wt::Dbo::ptr<UserState>> states = s.states();
    BOOST_REQUIRE( states.count( "Dev desktop state" ) && states.count( "Dev phone state" )
                   && states.count( "Dev tablet state" ) && states.count( "Dev tablet state - tag" ) );
    BOOST_CHECK( s.load( states["Dev desktop state"] ) == make_pair( string("dev_fore.n42"), size_t(1) ) );
    BOOST_CHECK( s.load( states["Dev phone state"] ) == make_pair( string("dev_phone_fore.n42"), size_t(0) ) );
    BOOST_CHECK( s.load( states["Dev tablet state - tag"] ) == make_pair( string("dev_tablet_fore.n42"), size_t(0) ) );
  }

  {
    Session s( "dev", "istablet" );
    BOOST_CHECK_EQUAL( s.sidePanelPct(), 70 );
  }

  {
    Session s( "pixel", "isphone" );
    BOOST_CHECK_EQUAL( s.userName(), "pixel" );
    BOOST_CHECK_EQUAL( s.sidePanelPct(), 60 );
  }

  {
    Session s( "pixel", "" );  // a desktop session of the same person (no new user)
    BOOST_CHECK_EQUAL( s.userName(), "pixel" );
    BOOST_CHECK_EQUAL( s.sidePanelPct(), 60 );
  }

  // Every session found its (merged) user; none made a new one.
  {
    DataBaseUtils::DbSession sql;
    DataBaseUtils::DbTransaction transaction( sql );
    const int nusers = sql.session()->query<int>( "SELECT count(*) FROM InterSpecUser" ).resultValue();
    transaction.commit();
    BOOST_CHECK_EQUAL( nusers, 6 );
  }
}//AppSessionsAfterUpgrade


// Before any merge, a login picks the most recently used of a person's per-device users.
BOOST_AUTO_TEST_CASE( LoginPicksMostRecentUnmergedUser )
{
  TempDb db( "v15_split_users.sqlite" );
  const map<string,string> ids = user_ids( dump_db( db.path ) );

  const auto session = open_db( db.path );
  Wt::Dbo::Transaction transaction( *session );
  const auto login = [&session]( const string &name ) -> string {
    const Wt::Dbo::ptr<InterSpecUser> user = InterSpecUser::findForLogin( *session, name );
    return user ? std::to_string( user.id() ) : string( "none" );
  };

  BOOST_CHECK_EQUAL( login( "mobile" ), ids.at( "mobile_tablet" ) );  // used 2026, over "mobile" (2021)
  BOOST_CHECK_EQUAL( login( "dev" ), ids.at( "dev" ) );
  BOOST_CHECK_EQUAL( login( "pixel" ), ids.at( "pixel_phone" ) );
  BOOST_CHECK_EQUAL( login( "bob" ), ids.at( "bob" ) );              // "bob_phone" was made on a desktop
  BOOST_CHECK_EQUAL( login( "bob_phone" ), ids.at( "bob_phone" ) );
  BOOST_CHECK_EQUAL( login( "nobody" ), "none" );
  transaction.commit();
}//LoginPicksMostRecentUnmergedUser


// The usual case - one desktop user: only the new column, and the version, change.
BOOST_AUTO_TEST_CASE( SingleUserUpgradeOnlyAddsColumn )
{
  TempDb db( "v15_single_user.sqlite" );
  const Dump before = dump_db( db.path );
  DataBaseVersionUpgrade::checkAndUpgradeVersion( db.path );
  const Dump after = dump_db( db.path );

  BOOST_CHECK( !SpecUtils::is_file( db.backupPath() ) );
  BOOST_CHECK_EQUAL( after.at( "InterSpecRegistry" ).rows.size(), 1 );
  BOOST_CHECK_EQUAL( after.at( "InterSpecRegistry" ).rows.begin()->second.at( 0 ), "16" );

  for( const auto &name_table : before )
  {
    if( name_table.first == "InterSpecRegistry" )
      continue;

    // The columns schema 16 adds, which are NULL for every existing row
    static const map<string,string> added{ { "UserState", "Provenance" }, { "UserFileInDb", "OtherFileOfState_id" } };

    const Table &b = name_table.second, &a = after.at( name_table.first );
    const map<string,string>::const_iterator added_pos = added.find( name_table.first );
    if( added_pos != end(added) )
    {
      vector<string> columns = b.columns;
      columns.push_back( added_pos->second );
      BOOST_CHECK( a.columns == columns );
      BOOST_REQUIRE_EQUAL( a.rows.size(), b.rows.size() );
      for( const auto &id_row : b.rows )
      {
        check_same_row( before, after, name_table.first, id_row.first, {} );
        BOOST_CHECK_EQUAL( a.value( id_row.first, added_pos->second ), "NULL" );
      }
    }else
    {
      BOOST_CHECK_MESSAGE( (a.columns == b.columns) && (a.rows == b.rows), "Table " << name_table.first << " changed" );
    }
  }//for( loop over tables )

  // Upgrading again changes nothing.
  DataBaseVersionUpgrade::checkAndUpgradeVersion( db.path );
  BOOST_CHECK( equal_dumps( after, dump_db( db.path ) ) );
}//SingleUserUpgradeOnlyAddsColumn


// The split users are merged, row by row exactly as intended; nothing else changes.
BOOST_AUTO_TEST_CASE( SplitUsersAreMerged )
{
  TempDb db( "v15_split_users.sqlite" );
  const Dump before = dump_db( db.path );
  DataBaseVersionUpgrade::checkAndUpgradeVersion( db.path );
  const Dump after = dump_db( db.path );

  BOOST_CHECK_EQUAL( after.at( "InterSpecRegistry" ).rows.begin()->second.at( 0 ), "16" );

  const map<string,string> ids = user_ids( before );
  const Table &b_users = before.at( "InterSpecUser" ), &a_users = after.at( "InterSpecUser" );

  // Each users id, to the id of the user it is now part of.
  map<string,string> into;
  for( const auto &name_id : ids )
    into[name_id.second] = name_id.second;
  into[ids.at( "mobile" )] = ids.at( "mobile_tablet" );
  into[ids.at( "dev_phone" )] = ids.at( "dev" );
  into[ids.at( "dev_tablet" )] = ids.at( "dev" );
  const set<string> merged_away{ ids.at( "mobile" ), ids.at( "dev_phone" ), ids.at( "dev_tablet" ) };

  // --- The users: names, and usage statistics summed
  const map<string,string> final_names{
    { ids.at( "mobile_tablet" ), "mobile" }, { ids.at( "pixel_phone" ), "pixel" }, { ids.at( "dev" ), "dev" },
    { ids.at( "bob" ), "bob" }, { ids.at( "bob_phone" ), "bob_phone" }, { ids.at( "solo" ), "solo" }
  };
  BOOST_CHECK_EQUAL( a_users.rows.size(), final_names.size() );
  for( const auto &id_name : final_names )
  {
    const string &id = id_name.first;
    BOOST_REQUIRE( a_users.has( id ) );
    BOOST_CHECK_EQUAL( text( a_users.value( id, "userName" ) ), id_name.second );
    check_same_row( before, after, "InterSpecUser", id,
                    { "userName", "deviceType", "accessCount", "spectraFilesOpened", "totalTimeInApp", "firstAccessUTC" } );
    BOOST_CHECK_EQUAL( a_users.value( id, "deviceType" ), "0" );  // never again taken for a per-device user

    long long access = 0, files = 0, time = 0;
    string first;
    for( const auto &from_to : into )
    {
      if( from_to.second != id )
        continue;
      access += std::stoll( b_users.value( from_to.first, "accessCount" ) );
      files += std::stoll( b_users.value( from_to.first, "spectraFilesOpened" ) );
      time += std::stoll( b_users.value( from_to.first, "totalTimeInApp" ) );
      const string f = text( b_users.value( from_to.first, "firstAccessUTC" ) );
      if( first.empty() || (f < first) )
        first = f;
    }
    BOOST_CHECK_EQUAL( std::stoll( a_users.value( id, "accessCount" ) ), access );
    BOOST_CHECK_EQUAL( std::stoll( a_users.value( id, "spectraFilesOpened" ) ), files );
    BOOST_CHECK_EQUAL( std::stoll( a_users.value( id, "totalTimeInApp" ) ), time );
    BOOST_CHECK_EQUAL( text( a_users.value( id, "firstAccessUTC" ) ), first );
  }//for( loop over remaining users )
  BOOST_CHECK_EQUAL( text( a_users.value( ids.at( "mobile_tablet" ), "firstAccessUTC" ) ), "2018-05-01T12:00:00" );
  BOOST_CHECK_EQUAL( text( a_users.value( ids.at( "dev" ), "firstAccessUTC" ) ), "2023-12-01T12:00:00" );

  // --- States: the merged-away users end-of-session states are gone; everything else moved, with provenance
  const Table &b_states = before.at( "UserState" ), &a_states = after.at( "UserState" );
  const string eos = std::to_string( int( UserState::kEndOfSessionTemp ) );
  set<string> removed_states;
  for( const auto &id_row : b_states.rows )
  {
    if( merged_away.count( id_row.second.at( b_states.col( "InterSpecUser_id" ) ) )
        && (id_row.second.at( b_states.col( "StateType" ) ) == eos) )
      removed_states.insert( id_row.first );
  }
  BOOST_CHECK_EQUAL( removed_states.size(), 2 );  // mobile's and dev_phone's

  size_t num_eos_kept = 0;
  for( const auto &id_row : b_states.rows )
  {
    const string &id = id_row.first;
    const string old_user = id_row.second.at( b_states.col( "InterSpecUser_id" ) );
    if( removed_states.count( id ) )
    {
      BOOST_CHECK_MESSAGE( !a_states.has( id ), "End-of-session state " << id << " of a merged-away user remains" );
      continue;
    }

    num_eos_kept += (id_row.second.at( b_states.col( "StateType" ) ) == eos);
    check_same_row( before, after, "UserState", id, { "InterSpecUser_id" } );
    BOOST_CHECK_EQUAL( a_states.value( id, "InterSpecUser_id" ), into.at( old_user ) );

    const string provenance = a_states.value( id, "Provenance" );
    if( !merged_away.count( old_user ) )
    {
      BOOST_CHECK_EQUAL( provenance, "NULL" );
      continue;
    }

    const nlohmann::json events = nlohmann::json::parse( text( provenance ) );
    BOOST_REQUIRE( events.is_array() && (events.size() == 1) );
    BOOST_CHECK_EQUAL( events[0].value( "event", "" ), "merged-user" );
    const string device_type = b_users.value( old_user, "deviceType" );
    BOOST_CHECK_EQUAL( events[0].value( "from_device", "" ),
                       (device_type == "1") ? "phone" : ((device_type == "2") ? "tablet" : "desktop") );
    BOOST_CHECK( !events[0].contains( "from_user" ) );  // no user names: provenance goes along with exports
    BOOST_CHECK( !events[0].value( "utc", "" ).empty() );
  }//for( loop over states )
  BOOST_CHECK_EQUAL( num_eos_kept, 4 );  // mobile_tablet's, pixel_phone's, dev's, solo's

  // --- Spectrum files: only those of the removed states are gone; the rest moved, byte-for-byte
  const Table &b_files = before.at( "UserFileInDb" ), &a_files = after.at( "UserFileInDb" );
  set<string> removed_files;
  for( const string &state : removed_states )
  {
    for( const char *c : { "ForegroundId", "BackgroundId", "SecondForegroundId" } )
    {
      const string f = b_states.value( state, c );
      if( (f != "NULL") && (f != "-1") )
        removed_files.insert( f );
    }
  }
  BOOST_CHECK( !removed_files.empty() );

  for( const auto &id_row : b_files.rows )
  {
    if( removed_files.count( id_row.first ) )
    {
      BOOST_CHECK( !a_files.has( id_row.first ) );
      continue;
    }
    check_same_row( before, after, "UserFileInDb", id_row.first, { "InterSpecUser_id" } );
    BOOST_CHECK_EQUAL( a_files.value( id_row.first, "InterSpecUser_id" ),
                       into.at( id_row.second.at( b_files.col( "InterSpecUser_id" ) ) ) );
  }

  const Table &b_data = before.at( "UserFileInDbData" ), &a_data = after.at( "UserFileInDbData" );
  for( const auto &id_row : b_data.rows )
  {
    if( removed_files.count( id_row.second.at( b_data.col( "UserFileInDb_id" ) ) ) )
      BOOST_CHECK( !a_data.has( id_row.first ) );
    else
      check_same_row( before, after, "UserFileInDbData", id_row.first, {} );
  }
  BOOST_CHECK_EQUAL( a_data.rows.size() + removed_files.size(), b_data.rows.size() );

  // --- Detector responses: the merged-away copies of ones the kept user has are gone, the rest moved
  const Table &b_drfs = before.at( "DetectorPeakResponse" ), &a_drfs = after.at( "DetectorPeakResponse" );
  const auto drf_id = [&]( const string &user, const string &name ) -> string {
    for( const auto &id_row : b_drfs.rows )
    {
      if( (id_row.second.at( b_drfs.col( "InterSpecUser_id" ) ) == ids.at( user ))
          && (text( id_row.second.at( b_drfs.col( "m_name" ) ) ) == name) )
        return id_row.first;
    }
    BOOST_FAIL( "No detector '" << name << "' for " << user );
    return "";
  };

  const string shared_kept = drf_id( "mobile_tablet", "Shared DRF" ), shared_dup = drf_id( "mobile", "Shared DRF" );
  const string dev_kept = drf_id( "dev", "Dev DRF" ), dev_dup = drf_id( "dev_phone", "Dev DRF" );
  const string old_ipad = drf_id( "mobile", "Old iPad DRF" ), tablet_drf = drf_id( "mobile_tablet", "Tablet DRF" );
  BOOST_REQUIRE_EQUAL( b_drfs.value( shared_kept, "Hash" ), b_drfs.value( shared_dup, "Hash" ) );
  BOOST_REQUIRE_EQUAL( b_drfs.value( dev_kept, "Hash" ), b_drfs.value( dev_dup, "Hash" ) );

  BOOST_CHECK( !a_drfs.has( shared_dup ) );
  BOOST_CHECK( !a_drfs.has( dev_dup ) );
  BOOST_CHECK_EQUAL( a_drfs.rows.size(), b_drfs.rows.size() - 2 );
  for( const auto &kept_dup : { make_pair( shared_kept, shared_dup ), make_pair( dev_kept, dev_dup ) } )
  {
    check_same_row( before, after, "DetectorPeakResponse", kept_dup.first, { "m_lastUsedUtc" } );
    const long long last_used = std::max( std::stoll( b_drfs.value( kept_dup.first, "m_lastUsedUtc" ) ),
                                          std::stoll( b_drfs.value( kept_dup.second, "m_lastUsedUtc" ) ) );
    BOOST_CHECK_EQUAL( std::stoll( a_drfs.value( kept_dup.first, "m_lastUsedUtc" ) ), last_used );
  }
  check_same_row( before, after, "DetectorPeakResponse", old_ipad, { "InterSpecUser_id" } );
  BOOST_CHECK_EQUAL( a_drfs.value( old_ipad, "InterSpecUser_id" ), ids.at( "mobile_tablet" ) );
  check_same_row( before, after, "DetectorPeakResponse", tablet_drf, {} );

  // --- "Use this detector for" rules: the duplicate is gone, the other points at the kept detector
  const Table &b_rules = before.at( "UseDrfPref" ), &a_rules = after.at( "UseDrfPref" );
  const auto rule_id = [&]( const string &user, const string &criteria ) -> string {
    for( const auto &id_row : b_rules.rows )
    {
      if( (id_row.second.at( b_rules.col( "InterSpecUser_id" ) ) == ids.at( user ))
          && (text( id_row.second.at( b_rules.col( "Criteria" ) ) ) == criteria) )
        return id_row.first;
    }
    BOOST_FAIL( "No rule '" << criteria << "' for " << user );
    return "";
  };
  check_same_row( before, after, "UseDrfPref", rule_id( "mobile_tablet", "SN-SHARED" ), {} );
  BOOST_CHECK( !a_rules.has( rule_id( "mobile", "SN-SHARED" ) ) );
  const string old_rule = rule_id( "mobile", "SN-OLD" );
  BOOST_CHECK_EQUAL( b_rules.value( old_rule, "DrfIndex" ), shared_dup );
  check_same_row( before, after, "UseDrfPref", old_rule, { "InterSpecUser_id", "DrfIndex" } );
  BOOST_CHECK_EQUAL( a_rules.value( old_rule, "InterSpecUser_id" ), ids.at( "mobile_tablet" ) );
  BOOST_CHECK_EQUAL( a_rules.value( old_rule, "DrfIndex" ), shared_kept );
  BOOST_CHECK_EQUAL( a_rules.rows.size(), b_rules.rows.size() - 1 );

  // --- Color themes: the identical one is gone, the other moved
  const Table &b_themes = before.at( "ColorThemeInfo" ), &a_themes = after.at( "ColorThemeInfo" );
  for( const auto &id_row : b_themes.rows )
  {
    const string user = id_row.second.at( b_themes.col( "InterSpecUser_id" ) );
    const string name = text( id_row.second.at( b_themes.col( "ThemeName" ) ) );
    if( (user == ids.at( "mobile" )) && (name == "Shared theme") )
    {
      BOOST_CHECK( !a_themes.has( id_row.first ) );
      continue;
    }
    check_same_row( before, after, "ColorThemeInfo", id_row.first, { "InterSpecUser_id" } );
    BOOST_CHECK_EQUAL( a_themes.value( id_row.first, "InterSpecUser_id" ), into.at( user ) );
  }
  BOOST_CHECK_EQUAL( a_themes.rows.size(), b_themes.rows.size() - 1 );

  // --- Activity/Shielding models (and their file links) moved
  const Table &b_models = before.at( "ShieldingSourceModel" );
  BOOST_REQUIRE_EQUAL( b_models.rows.size(), 1 );
  for( const auto &id_row : b_models.rows )
  {
    check_same_row( before, after, "ShieldingSourceModel", id_row.first, { "InterSpecUser_id" } );
    BOOST_CHECK_EQUAL( after.at( "ShieldingSourceModel" ).value( id_row.first, "InterSpecUser_id" ), ids.at( "mobile_tablet" ) );
  }
  BOOST_CHECK( after.at( "shielding_source_model" ).rows == before.at( "shielding_source_model" ).rows );

  // --- Preferences: the kept users', unchanged; the others' are gone
  const Table &b_opts = before.at( "UserOption" ), &a_opts = after.at( "UserOption" );
  const auto option_value = [&]( const string &user, const string &name ) -> string {
    for( const auto &id_row : a_opts.rows )
    {
      if( (id_row.second.at( a_opts.col( "InterSpecUser_id" ) ) == ids.at( user ))
          && (text( id_row.second.at( a_opts.col( "name" ) ) ) == name) )
        return text( id_row.second.at( a_opts.col( "value" ) ) );
    }
    return "none";
  };

  BOOST_CHECK_EQUAL( option_value( "mobile_tablet", "LlmSidePanelPct" ), "50" );
  BOOST_CHECK_EQUAL( option_value( "mobile_tablet", "ShowVerticalGridlines" ), "0" );  // not the merged-away "1"
  BOOST_CHECK_EQUAL( option_value( "pixel_phone", "LlmSidePanelPct" ), "60" );
  BOOST_CHECK_EQUAL( option_value( "dev", "LlmSidePanelPct" ), "30" );              // not dev_phone's 55

  for( const auto &id_row : b_opts.rows )
  {
    const string user = id_row.second.at( b_opts.col( "InterSpecUser_id" ) );
    if( merged_away.count( user ) )
      BOOST_CHECK_MESSAGE( !a_opts.has( id_row.first ), "A preference of merged-away user " << user << " remains" );
    else
      check_same_row( before, after, "UserOption", id_row.first, {} );
  }

  // --- The database is consistent, and every table is accounted for
  check_integrity( after );
  for( const auto &name_table : before )
  {
    static const set<string> checked{ "InterSpecRegistry", "InterSpecUser", "UserState", "UserFileInDb",
      "UserFileInDbData", "DetectorPeakResponse", "UseDrfPref", "ColorThemeInfo", "ShieldingSourceModel",
      "shielding_source_model", "UserOption" };
    BOOST_CHECK_MESSAGE( checked.count( name_table.first ), "Table " << name_table.first << " is not checked" );
  }

  // --- The backup is the database exactly as it was
  BOOST_REQUIRE( SpecUtils::is_file( db.backupPath() ) );
  BOOST_CHECK( equal_dumps( before, dump_db( db.backupPath() ) ) );

  // --- And starting again changes nothing
  DataBaseVersionUpgrade::checkAndUpgradeVersion( db.path );
  BOOST_CHECK( equal_dumps( after, dump_db( db.path ) ) );
  BOOST_CHECK( equal_dumps( before, dump_db( db.backupPath() ) ) );
}//SplitUsersAreMerged


// A per-device user that appears later (e.g., an older InterSpec ran on the database) is merged on the next
//  start-up; the original backup is kept.
BOOST_AUTO_TEST_CASE( LaterSplitUserIsMerged )
{
  TempDb db( "v15_split_users.sqlite" );
  const Dump original = dump_db( db.path );
  DataBaseVersionUpgrade::checkAndUpgradeVersion( db.path );
  const Dump upgraded = dump_db( db.path );
  const string pixel = user_ids( upgraded ).at( "pixel" );

  // A tablet user for "pixel", used more recently than the phone one.
  execute( db.path, "INSERT INTO InterSpecUser (userName, deviceType, accessCount, spectraFilesOpened,"
                    " firstAccessUTC, previousAccessUTC, currentAccessStartUTC, totalTimeInApp)"
                    " VALUES ('pixel_tablet', 2, 3, 1, '2025-01-01T00:00:00', '2027-01-01T00:00:00',"
                    " '2027-01-02T00:00:00', 1000)" );
  const string tablet = user_ids( dump_db( db.path ) ).at( "pixel_tablet" );
  execute( db.path, "INSERT INTO UserOption (name, value, type, InterSpecUser_id) VALUES ('ShowVerticalGridlines',"
                    " '1', " + std::to_string( int(UserOption::Boolean) ) + ", " + tablet + ")" );

  DataBaseVersionUpgrade::checkAndUpgradeVersion( db.path );
  const Dump after = dump_db( db.path );

  const map<string,string> ids = user_ids( after );
  BOOST_CHECK( !ids.count( "pixel_tablet" ) && !ids.count( "pixel_phone" ) );
  BOOST_REQUIRE( ids.count( "pixel" ) );
  BOOST_CHECK_EQUAL( ids.at( "pixel" ), tablet );  // the more recent one is kept
  BOOST_CHECK( !after.at( "InterSpecUser" ).has( pixel ) );
  BOOST_CHECK_EQUAL( after.at( "InterSpecUser" ).value( tablet, "accessCount" ), "4" );

  // The phone user's saved state moved; its preferences did not
  const Table &states = after.at( "UserState" );
  BOOST_CHECK_EQUAL( states.where( "InterSpecUser_id", pixel ).size(), 0 );
  const vector<string> moved = states.where( "Name", lit( "Phone survey" ) );
  BOOST_REQUIRE_EQUAL( moved.size(), 1 );
  BOOST_CHECK_EQUAL( states.value( moved.front(), "InterSpecUser_id" ), tablet );

  const Table &opts = after.at( "UserOption" );
  set<string> tablet_prefs;
  for( const string &id : opts.where( "InterSpecUser_id", tablet ) )
    tablet_prefs.insert( text( opts.value( id, "name" ) ) );
  BOOST_CHECK( (tablet_prefs == set<string>{ "ShowVerticalGridlines" }) );  // only the kept user's
  BOOST_CHECK_EQUAL( opts.where( "InterSpecUser_id", pixel ).size(), 0 );

  check_integrity( after );

  // The backup from the first merge is kept, not overwritten.
  BOOST_CHECK( equal_dumps( original, dump_db( db.backupPath() ) ) );
}//LaterSplitUserIsMerged


// A per-device user whose name is also the base of other per-device users ("carol_tablet", the tablet login of
//  "carol", alongside "carol_tablet_phone", the phone login of "carol_tablet") is merged into "carol" only - not
//  also into "carol_tablet", which would merge and rename it twice, leaving no "carol" to log in as.
BOOST_AUTO_TEST_CASE( PerDeviceUserIsMergedOnce )
{
  TempDb db( "v15_split_users.sqlite" );
  DataBaseVersionUpgrade::checkAndUpgradeVersion( db.path );

  const auto add_user = [&db]( const string &name, const int device, const string &current_access ){
    execute( db.path, "INSERT INTO InterSpecUser (userName, deviceType, accessCount, spectraFilesOpened,"
                      " firstAccessUTC, previousAccessUTC, currentAccessStartUTC, totalTimeInApp)"
                      " VALUES ('" + name + "', " + std::to_string( device ) + ", 1, 0, '2025-01-01T00:00:00',"
                      " '2025-06-01T00:00:00', '" + current_access + "', 100)" );
    return user_ids( dump_db( db.path ) ).at( name );
  };

  // The tablet user is the most recently used, so it is the one kept (and renamed) for "carol"
  const string carol = add_user( "carol", int(InterSpecDeviceType::Desktop), "2026-01-01T00:00:00" );
  const string carol_tablet = add_user( "carol_tablet", int(InterSpecDeviceType::Tablet), "2027-01-01T00:00:00" );
  const string tablet_phone = add_user( "carol_tablet_phone", int(InterSpecDeviceType::Phone), "2026-06-01T00:00:00" );

  DataBaseVersionUpgrade::checkAndUpgradeVersion( db.path );
  const Dump after = dump_db( db.path );
  const map<string,string> ids = user_ids( after );

  BOOST_REQUIRE( ids.count( "carol" ) );
  BOOST_CHECK_EQUAL( ids.at( "carol" ), carol_tablet );
  BOOST_CHECK( !after.at( "InterSpecUser" ).has( carol ) );

  BOOST_REQUIRE( ids.count( "carol_tablet" ) );
  BOOST_CHECK_EQUAL( ids.at( "carol_tablet" ), tablet_phone );
  BOOST_CHECK( !ids.count( "carol_tablet_phone" ) );

  check_integrity( after );
}//PerDeviceUserIsMergedOnce


// A merge that fails part way leaves that persons users exactly as they were (and logins keep working);
//  the next start-up merges them.
BOOST_AUTO_TEST_CASE( FailedMergeChangesNothing )
{
  TempDb db( "v15_split_users.sqlite" );
  const Dump before = dump_db( db.path );
  const map<string,string> ids = user_ids( before );

  DataBaseVersionUpgrade::setUserMergeTestHook( []( const string &name ){
    if( name == "dev" )
      throw std::runtime_error( "test failure" );
  } );
  DataBaseVersionUpgrade::checkAndUpgradeVersion( db.path );
  DataBaseVersionUpgrade::setUserMergeTestHook( nullptr );
  const Dump after = dump_db( db.path );

  // The other people were merged...
  const map<string,string> after_ids = user_ids( after );
  BOOST_CHECK( after_ids.count( "mobile" ) && !after_ids.count( "mobile_tablet" ) && after_ids.count( "pixel" ) );

  // ... but every row of dev, dev_phone, and dev_tablet is as it was.
  const set<string> dev_users{ ids.at( "dev" ), ids.at( "dev_phone" ), ids.at( "dev_tablet" ) };
  for( const auto &name_table : before )
  {
    const Table &b = name_table.second;
    if( std::find( begin(b.columns), end(b.columns), "InterSpecUser_id" ) == end(b.columns) )
      continue;
    for( const auto &id_row : b.rows )
    {
      if( !dev_users.count( id_row.second.at( b.col( "InterSpecUser_id" ) ) ) )
        continue;
      check_same_row( before, after, name_table.first, id_row.first, {} );
    }
  }
  for( const string &user : dev_users )
    check_same_row( before, after, "InterSpecUser", user, {} );
  const Table &a_states = after.at( "UserState" );
  for( const auto &id_row : a_states.rows )
  {
    if( dev_users.count( id_row.second.at( a_states.col( "InterSpecUser_id" ) ) ) )
      BOOST_CHECK_EQUAL( id_row.second.at( a_states.col( "Provenance" ) ), "NULL" );
  }
  check_integrity( after );

  // Logins carry on with the most recently used of them.
  {
    const auto session = open_db( db.path );
    Wt::Dbo::Transaction transaction( *session );
    const Wt::Dbo::ptr<InterSpecUser> dev = InterSpecUser::findForLogin( *session, "dev" );
    BOOST_REQUIRE( dev );
    BOOST_CHECK_EQUAL( std::to_string( dev.id() ), ids.at( "dev" ) );
    transaction.commit();
  }

  // The next start-up merges them.
  DataBaseVersionUpgrade::checkAndUpgradeVersion( db.path );
  const map<string,string> final_ids = user_ids( dump_db( db.path ) );
  BOOST_CHECK( final_ids.count( "dev" ) && !final_ids.count( "dev_phone" ) && !final_ids.count( "dev_tablet" ) );
  check_integrity( dump_db( db.path ) );

  // The backup is still the database as it was before any of this.
  BOOST_CHECK( equal_dumps( before, dump_db( db.backupPath() ) ) );
}//FailedMergeChangesNothing


// Users that only need renaming (the only user of a phone or tablet - every iOS and Android install) need no
//  backup; the renamed user is not taken for a per-device one again, even if its own name ends in "_tablet".
BOOST_AUTO_TEST_CASE( RenameOnlyNeedsNoBackup )
{
  for( const pair<string,string> &old_new : { make_pair( string("analyst_phone"), string("analyst") ),
                                               make_pair( string("x_tablet_tablet"), string("x_tablet") ) } )
  {
    TempDb db( "v15_single_user.sqlite" );
    const int device = SpecUtils::iends_with( old_new.first, "_phone" ) ? 1 : 2;
    execute( db.path, "UPDATE InterSpecUser SET userName = " + lit( old_new.first )
                      + ", deviceType = " + std::to_string( device ) );
    const Dump before = dump_db( db.path );

    DataBaseVersionUpgrade::checkAndUpgradeVersion( db.path );
    const Dump after = dump_db( db.path );
    BOOST_CHECK( !SpecUtils::is_file( db.backupPath() ) );

    const map<string,string> ids = user_ids( after );
    BOOST_REQUIRE_EQUAL( ids.size(), 1 );
    BOOST_REQUIRE( ids.count( old_new.second ) );
    BOOST_CHECK_EQUAL( ids.at( old_new.second ), user_ids( before ).at( old_new.first ) );
    BOOST_CHECK_EQUAL( after.at( "InterSpecUser" ).value( ids.at( old_new.second ), "deviceType" ), "0" );
    BOOST_CHECK( after.at( "UserState" ).rows.size() == before.at( "UserState" ).rows.size() );
    BOOST_CHECK( after.at( "UserFileInDbData" ).rows == before.at( "UserFileInDbData" ).rows );

    // And it stays that way.
    DataBaseVersionUpgrade::checkAndUpgradeVersion( db.path );
    BOOST_CHECK( equal_dumps( after, dump_db( db.path ) ) );

    const auto session = open_db( db.path );
    Wt::Dbo::Transaction transaction( *session );
    const Wt::Dbo::ptr<InterSpecUser> user = InterSpecUser::findForLogin( *session, old_new.second );
    BOOST_REQUIRE( user );
    BOOST_CHECK_EQUAL( std::to_string( user.id() ), ids.at( old_new.second ) );
    transaction.commit();
  }
}//RenameOnlyNeedsNoBackup


// A database from a newer InterSpec is not touched: no backup, no merge.
BOOST_AUTO_TEST_CASE( NewerDatabaseIsLeftAlone )
{
  TempDb db( "v15_split_users.sqlite" );
  execute( db.path, "UPDATE InterSpecRegistry SET schema_version = " + std::to_string( DB_SCHEMA_VERSION + 1 ) );
  const Dump before = dump_db( db.path );

  DataBaseVersionUpgrade::checkAndUpgradeVersion( db.path );
  BOOST_CHECK( equal_dumps( before, dump_db( db.path ) ) );
  BOOST_CHECK( !SpecUtils::is_file( db.backupPath() ) );
}//NewerDatabaseIsLeftAlone


// Without a backup, nothing is merged; once one can be made, the merge happens.
BOOST_AUTO_TEST_CASE( NoBackupNoMerge )
{
  TempDb db( "v15_split_users.sqlite" );
  const Dump before = dump_db( db.path );

  BOOST_REQUIRE( SpecUtils::create_directory( db.backupPath() ) == 1 );  // the backup can not be written there
  DataBaseVersionUpgrade::checkAndUpgradeVersion( db.path );
  BOOST_CHECK( SpecUtils::is_directory( db.backupPath() ) );
  BOOST_CHECK( !SpecUtils::is_file( db.backupPath() + ".partial" ) );

  const Dump after = dump_db( db.path );
  BOOST_CHECK_EQUAL( after.at( "InterSpecRegistry" ).rows.begin()->second.at( 0 ), "16" );  // the schema is upgraded
  BOOST_CHECK( after.at( "InterSpecUser" ).rows == before.at( "InterSpecUser" ).rows );      // but no user merged
  BOOST_REQUIRE_EQUAL( after.at( "UserFileInDb" ).rows.size(), before.at( "UserFileInDb" ).rows.size() );
  for( const auto &id_row : before.at( "UserFileInDb" ).rows )  //(the upgrade adds a column)
  {
    check_same_row( before, after, "UserFileInDb", id_row.first, {} );
    BOOST_CHECK_EQUAL( after.at( "UserFileInDb" ).value( id_row.first, "OtherFileOfState_id" ), "NULL" );
  }
  BOOST_CHECK( after.at( "UserOption" ).rows == before.at( "UserOption" ).rows );
  BOOST_CHECK_EQUAL( after.at( "UserState" ).rows.size(), before.at( "UserState" ).rows.size() );

  std::error_code ec;
  std::filesystem::remove( db.backupPath(), ec );
  BOOST_REQUIRE( !ec );
  DataBaseVersionUpgrade::checkAndUpgradeVersion( db.path );
  const map<string,string> ids = user_ids( dump_db( db.path ) );
  BOOST_CHECK( ids.count( "mobile" ) && !ids.count( "mobile_tablet" ) && !ids.count( "dev_phone" ) );
  BOOST_CHECK( SpecUtils::is_file( db.backupPath() ) );
}//NoBackupNoMerge


// The upgraded schema is what a new database gets: the same columns in every table, and the same foreign keys
//  for the spectrum files (including that deleting a state cascades to its other files).
BOOST_AUTO_TEST_CASE( UpgradedSchemaMatchesFresh )
{
  TempDb db( "v15_single_user.sqlite" );
  DataBaseVersionUpgrade::checkAndUpgradeVersion( db.path );

  const string fresh_path = SpecUtils::append_path( db.dir, "fresh.db" );
  {
    const auto session = open_db( fresh_path );
    Wt::Dbo::Transaction transaction( *session );
    session->createTables();
    transaction.commit();
  }

  const auto query_strings = []( const string &path, const string &sql ) -> set<string> {
    const auto session = open_db( path );
    Wt::Dbo::Transaction transaction( *session );
    const Wt::Dbo::collection<string> values = session->query<string>( sql ).resultList();
    const set<string> answer( values.begin(), values.end() );
    transaction.commit();
    return answer;
  };

  const set<string> tables = query_strings( fresh_path, "SELECT name FROM sqlite_master WHERE type = 'table'" );
  BOOST_REQUIRE( tables.count( "UserState" ) && tables.count( "UserFileInDb" ) );
  for( const string &table : tables )
  {
    const string sql = "SELECT name FROM pragma_table_info('" + table + "')";
    BOOST_CHECK_MESSAGE( query_strings( db.path, sql ) == query_strings( fresh_path, sql ),
                         "Table " << table << " has different columns once upgraded" );
  }

  const string fk_sql = "SELECT \"table\" || '|' || \"from\" || '|' || \"to\" || '|' || on_delete"
                        " FROM pragma_foreign_key_list('UserFileInDb')";
  const set<string> fresh_fks = query_strings( fresh_path, fk_sql );
  BOOST_CHECK( fresh_fks.count( "UserState|OtherFileOfState_id|id|CASCADE" ) );
  BOOST_CHECK( query_strings( db.path, fk_sql ) == fresh_fks );

  // Deleting a state, in the upgraded database, deletes its other files
  const Dump before = dump_db( db.path );
  BOOST_REQUIRE( !before.at( "UserState" ).rows.empty() && !before.at( "UserFileInDb" ).rows.empty() );
  const string state = before.at( "UserState" ).rows.begin()->first;
  const string file = before.at( "UserFileInDb" ).rows.begin()->first;
  execute( db.path, "UPDATE UserFileInDb SET OtherFileOfState_id = " + state + " WHERE id = " + file );
  BOOST_CHECK_EQUAL( dump_db( db.path ).at( "UserFileInDb" ).value( file, "OtherFileOfState_id" ), state );
  execute( db.path, "DELETE FROM UserState WHERE id = " + state );
  BOOST_CHECK( !dump_db( db.path ).at( "UserFileInDb" ).has( file ) );

  SpecUtils::remove_file( fresh_path );
}//UpgradedSchemaMatchesFresh


// A merged-away users end-of-session state is removed along with its other (not displayed) files.  (The
//  fixtures predate other files, so the schema 16 columns are added as the upgrade does, and other files made.)
BOOST_AUTO_TEST_CASE( MergeRemovesOtherFilesOfRemovedStates )
{
  TempDb db( "v15_split_users.sqlite" );
  const Dump fixture = dump_db( db.path );
  const map<string,string> ids = user_ids( fixture );
  const string eos = std::to_string( int( UserState::kEndOfSessionTemp ) );

  // An end-of-session state of a merged-away user, and one of a kept user
  const Table &states = fixture.at( "UserState" );
  string removed_state, kept_state;
  for( const auto &id_row : states.rows )
  {
    if( id_row.second.at( states.col( "StateType" ) ) != eos )
      continue;
    const string user = id_row.second.at( states.col( "InterSpecUser_id" ) );
    if( (user == ids.at( "mobile" )) && removed_state.empty() )
      removed_state = id_row.first;
    if( (user == ids.at( "solo" )) && kept_state.empty() )
      kept_state = id_row.first;
  }//for( loop over states )
  BOOST_REQUIRE( !removed_state.empty() && !kept_state.empty() );

  execute( db.path, "ALTER TABLE UserState ADD COLUMN Provenance text;" );
  execute( db.path, "ALTER TABLE \"UserFileInDb\" ADD COLUMN \"OtherFileOfState_id\" bigint"
                    " CONSTRAINT \"fk_UserFileInDb_OtherFileOfState\" REFERENCES \"UserState\" (\"id\")"
                    " ON DELETE CASCADE DEFERRABLE INITIALLY DEFERRED;" );

  map<string,string> other_file_of;  //state id -> the id of its other file
  {
    const auto session = open_db( db.path );
    Wt::Dbo::Transaction transaction( *session );
    for( const string &state_id : { removed_state, kept_state } )
    {
      const Wt::Dbo::ptr<UserState> state = session->load<UserState>( std::stoll( state_id ) );
      std::unique_ptr<UserFileInDb> file = std::make_unique<UserFileInDb>();
      file->user = state->user;
      file->uuid = "other-file-" + state_id;
      file->filename = "other.n42";
      file->isPartOfSaveState = true;
      file->otherFileOfState = state;
      const Wt::Dbo::ptr<UserFileInDb> dbfile = session->add( std::move( file ) );

      std::unique_ptr<UserFileInDbData> data = std::make_unique<UserFileInDbData>();
      data->fileInfo = dbfile;
      data->fileData.assign( 10, 'x' );
      session->add( std::move( data ) );
      session->flush();
      other_file_of[state_id] = std::to_string( dbfile.id() );
    }//for( loop over the two states )
    transaction.commit();
  }
  check_integrity( dump_db( db.path ) );

  DataBaseVersionUpgrade::checkAndUpgradeVersion( db.path );
  const Dump after = dump_db( db.path );
  check_integrity( after );

  const Table &files = after.at( "UserFileInDb" ), &data = after.at( "UserFileInDbData" );
  BOOST_CHECK( !after.at( "UserState" ).has( removed_state ) );
  BOOST_CHECK( !files.has( other_file_of[removed_state] ) );
  BOOST_CHECK( data.where( "UserFileInDb_id", other_file_of[removed_state] ).empty() );
  BOOST_REQUIRE( files.has( other_file_of[kept_state] ) );
  BOOST_CHECK_EQUAL( files.value( other_file_of[kept_state], "OtherFileOfState_id" ), kept_state );
  BOOST_CHECK_EQUAL( data.where( "UserFileInDb_id", other_file_of[kept_state] ).size(), 1 );
}//MergeRemovesOtherFilesOfRemovedStates


// A backup that is not a good database (e.g., an interrupted copy) is made again, not trusted.
BOOST_AUTO_TEST_CASE( CorruptBackupIsRemade )
{
  TempDb db( "v15_split_users.sqlite" );
  const Dump before = dump_db( db.path );
  {
    std::ofstream junk( db.backupPath().c_str(), ios::out | ios::binary );
    junk << "SQLite format 3" << string( 5000, '\x5a' );
  }

  DataBaseVersionUpgrade::checkAndUpgradeVersion( db.path );
  BOOST_REQUIRE( SpecUtils::is_file( db.backupPath() ) );
  BOOST_CHECK( equal_dumps( before, dump_db( db.backupPath() ) ) );
  BOOST_CHECK( !SpecUtils::is_file( db.backupPath() + ".partial" ) );
  BOOST_CHECK( user_ids( dump_db( db.path ) ).count( "mobile" ) );
}//CorruptBackupIsRemade


BOOST_AUTO_TEST_CASE( BackupPathNaming )
{
  BOOST_CHECK_EQUAL( DataBaseVersionUpgrade::userMergeBackupPath( "InterSpecUserData.db" ),
                     "InterSpecUserData_before_user_merge.db" );
  BOOST_CHECK_EQUAL( DataBaseVersionUpgrade::userMergeBackupPath( "/a/b.c/data.sqlite" ),
                     SpecUtils::append_path( "/a/b.c", "data_before_user_merge.sqlite" ) );
  BOOST_CHECK_EQUAL( DataBaseVersionUpgrade::userMergeBackupPath( "/a/b.c/noext" ),
                     SpecUtils::append_path( "/a/b.c", "noext_before_user_merge" ) );
  BOOST_CHECK_EQUAL( DataBaseVersionUpgrade::userMergeBackupPath( ":memory:" ), "" );
  BOOST_CHECK_EQUAL( DataBaseVersionUpgrade::userMergeBackupPath( "" ), "" );
}//BackupPathNaming


BOOST_AUTO_TEST_CASE( ProvenanceEvents )
{
  string provenance;
  UserState::addProvenanceEvent( provenance, "imported", { { "package_file", "a.ispkg" } } );
  UserState::addProvenanceEvent( provenance, "merged-user", { { "from_user", "x\xff" } } );  //invalid UTF-8

  const nlohmann::json events = nlohmann::json::parse( provenance );
  BOOST_REQUIRE( events.is_array() && (events.size() == 2) );
  BOOST_CHECK_EQUAL( events[0].value( "event", "" ), "imported" );
  BOOST_CHECK_EQUAL( events[0].value( "package_file", "" ), "a.ispkg" );
  BOOST_CHECK_EQUAL( events[1].value( "event", "" ), "merged-user" );
  BOOST_CHECK( !events[1].value( "utc", "" ).empty() );

  // A value that isnt a JSON array is kept, not lost.
  string odd = "not json";
  UserState::addProvenanceEvent( odd, "imported", {} );
  const nlohmann::json odd_events = nlohmann::json::parse( odd );
  BOOST_REQUIRE( odd_events.is_array() && (odd_events.size() == 1) );
  BOOST_CHECK_EQUAL( odd_events[0].value( "previous", "" ), "not json" );
}//ProvenanceEvents


// ---------------------------------------------------------------------------------------------
//  Every fixture: upgrading the databases that released, and development, versions wrote
// ---------------------------------------------------------------------------------------------
namespace
{
  /** The fixture databases, and the schema version each was written with. */
  const vector<pair<string,int>> &all_fixtures()
  {
    static const vector<pair<string,int>> fixtures{
      { "v11_single_user.sqlite", 11 }, { "v11_split_users.sqlite", 11 },  // InterSpec v1.0.12 (Wt 3)
      { "v12_single_user.sqlite", 12 }, { "v12_split_users.sqlite", 12 },  // InterSpec v1.0.13 and v1.0.14 (Wt 3)
      { "v15_single_user.sqlite", 15 }, { "v15_split_users.sqlite", 15 }   // unreleased Wt 4 development versions
    };
    return fixtures;
  }


  /** For each user of a fixture, the user it ends up part of; every split-users fixture has the same users
   (see the generate_v*_fixtures.cpp).
   */
  map<string,string> merged_into( const Dump &before )
  {
    const map<string,string> ids = user_ids( before );
    map<string,string> into;
    for( const auto &name_id : ids )
      into[name_id.second] = name_id.second;
    if( ids.count( "mobile_tablet" ) )
    {
      into[ids.at( "mobile" )] = ids.at( "mobile_tablet" );
      into[ids.at( "dev_phone" )] = ids.at( "dev" );
      into[ids.at( "dev_tablet" )] = ids.at( "dev" );
    }
    return into;
  }


  /** For each table: its columns, and for each whether it may be left out of an INSERT (it is nullable, or
   has a default).
   */
  map<string,map<string,bool>> schema_of( const string &path )
  {
    map<string,map<string,bool>> answer;
    const auto session = open_db( path );
    Wt::Dbo::Transaction transaction( *session );
    const Wt::Dbo::collection<string> tables = session->query<string>(
            "SELECT name FROM sqlite_master WHERE type = 'table' AND name NOT LIKE 'sqlite_%'" ).resultList();
    for( const string &table : vector<string>( tables.begin(), tables.end() ) )
    {
      typedef std::tuple<string,int,int> Col;  // name, notnull, has default
      const Wt::Dbo::collection<Col> cols = session->query<Col>(
          "SELECT name, \"notnull\", (dflt_value IS NOT NULL) FROM pragma_table_info(?)" ).bind( table ).resultList();
      for( const Col &c : cols )
        answer[table][std::get<0>( c )] = (!std::get<1>( c ) || std::get<2>( c ));
    }
    transaction.commit();
    return answer;
  }


  /** Every foreign key, as "table|column|referenced table|referenced column|on delete". */
  set<string> foreign_keys_of( const string &path )
  {
    set<string> answer;
    const auto session = open_db( path );
    Wt::Dbo::Transaction transaction( *session );
    const Wt::Dbo::collection<string> keys = session->query<string>(
        "SELECT m.name || '|' || f.\"from\" || '|' || f.\"table\" || '|' || f.\"to\" || '|' || f.on_delete"
        " FROM sqlite_master m, pragma_foreign_key_list(m.name) f WHERE m.type = 'table'" ).resultList();
    answer.insert( keys.begin(), keys.end() );
    transaction.commit();
    return answer;
  }


  /** A new database, made the way the app makes one (tables, and the schema version). */
  string make_fresh_database( const string &dir )
  {
    const string path = SpecUtils::append_path( dir, "fresh.db" );
    if( !SpecUtils::is_file( path ) )
      DataBaseVersionUpgrade::checkAndUpgradeVersion( path );
    BOOST_REQUIRE( SpecUtils::is_file( path ) );
    return path;
  }


  /** Checks the upgraded database `path` has everything a new database has: every table and column, and
   every foreign key - and that any column it has that a new database doesnt can be left out of an INSERT.
   */
  void check_schema_like_new( const string &path, const string &fresh_path )
  {
    const map<string,map<string,bool>> fresh = schema_of( fresh_path ), upgraded = schema_of( path );
    for( const auto &table_cols : fresh )
    {
      const auto pos = upgraded.find( table_cols.first );
      BOOST_REQUIRE_MESSAGE( pos != end(upgraded), "Upgraded database has no table " << table_cols.first );
      for( const auto &col : table_cols.second )
        BOOST_CHECK_MESSAGE( pos->second.count( col.first ), "Table " << table_cols.first << " has no column " << col.first );
      for( const auto &col : pos->second )
      {
        if( !table_cols.second.count( col.first ) )
          BOOST_CHECK_MESSAGE( col.second, "Table " << table_cols.first << " has an extra column " << col.first
                               << " that inserts cant leave out" );
      }
    }//for( loop over new-database tables )

    const set<string> fresh_keys = foreign_keys_of( fresh_path ), upgraded_keys = foreign_keys_of( path );
    for( const string &key : fresh_keys )
      BOOST_CHECK_MESSAGE( upgraded_keys.count( key ), "Upgraded database lacks foreign key " << key );
    BOOST_CHECK( fresh_keys.count( "UserFileInDb|OtherFileOfState_id|UserState|id|CASCADE" ) );
  }//check_schema_like_new(...)


  /** Rows of `table` that belong to a user: a kept users rows are unchanged (but for `keptExcept` columns);
   a merged-away users rows are either gone (duplicates of what the kept user has), or moved to the user
   they were merged into (unchanged but for `movedExcept` columns).
   */
  void check_user_rows( const Dump &before, const Dump &after, const string &table, const map<string,string> &into,
                        const set<string> &keptExcept, set<string> movedExcept )
  {
    movedExcept.insert( "InterSpecUser_id" );
    const Table &b = before.at( table ), &a = after.at( table );
    for( const auto &id_row : b.rows )
    {
      const string user = id_row.second.at( b.col( "InterSpecUser_id" ) );
      const auto pos = into.find( user );
      BOOST_REQUIRE_MESSAGE( pos != end(into), table << " row " << id_row.first << " has an unknown user " << user );
      if( pos->second == user )
      {
        check_same_row( before, after, table, id_row.first, keptExcept );
      }else if( a.has( id_row.first ) )
      {
        check_same_row( before, after, table, id_row.first, movedExcept );
        BOOST_CHECK_EQUAL( a.value( id_row.first, "InterSpecUser_id" ), pos->second );
      }
    }//for( loop over rows )
  }//check_user_rows(...)
}//namespace


// Each fixture - written by InterSpec v1.0.12 and v1.0.14 (Wt 3), and development versions - is upgraded to a
//  database with everything a new database has, keeping every row of every table, changed only as intended:
//  the merge of per-device users (moving rows to the kept user, removing the merged-away users end-of-session
//  states, duplicate detector responses, and preferences), the added columns, and old StateType-4 states
//  (InterSpec v1.0.12's kEndOfSessionHEAD) made user-saved states again.  A second upgrade changes nothing.
BOOST_AUTO_TEST_CASE( EveryFixtureUpgradesKeepingTheData )
{
  for( const pair<string,int> &fixture : all_fixtures() )
  {
    BOOST_TEST_CONTEXT( "Fixture " << fixture.first )
    {
      TempDb db( fixture.first );
      const string fresh_path = make_fresh_database( db.dir );

      const Dump before = dump_db( db.path );
      BOOST_REQUIRE_EQUAL( before.at( "InterSpecRegistry" ).rows.size(), 1 );
      BOOST_CHECK_EQUAL( before.at( "InterSpecRegistry" ).rows.begin()->second.at( 0 ), std::to_string( fixture.second ) );

      DataBaseVersionUpgrade::checkAndUpgradeVersion( db.path );
      const Dump after = dump_db( db.path );
      BOOST_CHECK_EQUAL( after.at( "InterSpecRegistry" ).rows.begin()->second.at( 0 ), "16" );
      check_integrity( after );
      check_schema_like_new( db.path, fresh_path );

      const map<string,string> into = merged_into( before );
      set<string> merged_away, kept_users;
      for( const auto &from_to : into )
      {
        if( from_to.first != from_to.second )
          merged_away.insert( from_to.first );
        kept_users.insert( from_to.second );
      }

      // --- Users: just the kept ones
      const Table &a_users = after.at( "InterSpecUser" );
      BOOST_CHECK_EQUAL( a_users.rows.size(), kept_users.size() );
      for( const string &user : kept_users )
        BOOST_CHECK_MESSAGE( a_users.has( user ), "Kept user " << user << " is missing" );

      // --- States: all kept but the merged-away users end-of-session states; old kEndOfSessionHEAD states
      //  (a parent-less StateType 4) become user-saved states again
      const Table &b_states = before.at( "UserState" ), &a_states = after.at( "UserState" );
      const string eos = std::to_string( int( UserState::kEndOfSessionTemp ) );
      const string head = std::to_string( int( UserState::kUserStateAutoSavedWork ) );  //(was kEndOfSessionHEAD)
      const string user_saved = std::to_string( int( UserState::kUserSaved ) );
      set<string> removed_states, removed_files;
      size_t num_heads = 0;
      for( const auto &id_row : b_states.rows )
      {
        const string &id = id_row.first;
        const string user = id_row.second.at( b_states.col( "InterSpecUser_id" ) );
        const string type = id_row.second.at( b_states.col( "StateType" ) );
        const bool parentless = (id_row.second.at( b_states.col( "SnapshotTagParent_id" ) ) == "NULL");
        if( merged_away.count( user ) && (type == eos) )
        {
          removed_states.insert( id );
          BOOST_CHECK_MESSAGE( !a_states.has( id ), "End-of-session state " << id << " of a merged-away user remains" );
          for( const char *c : { "ForegroundId", "BackgroundId", "SecondForegroundId" } )
          {
            const string f = id_row.second.at( b_states.col( c ) );
            if( (f != "NULL") && (f != "-1") )
              removed_files.insert( f );
          }
          continue;
        }//if( a merged-away users end-of-session state )

        check_same_row( before, after, "UserState", id, { "InterSpecUser_id", "Provenance", "StateType" } );
        BOOST_CHECK_EQUAL( a_states.value( id, "InterSpecUser_id" ), into.at( user ) );
        if( (type == head) && parentless )
        {
          num_heads += 1;
          BOOST_CHECK_EQUAL( a_states.value( id, "StateType" ), user_saved );
        }else
        {
          BOOST_CHECK_EQUAL( a_states.value( id, "StateType" ), type );
        }
        if( !merged_away.count( user ) )
          BOOST_CHECK_EQUAL( a_states.value( id, "Provenance" ), "NULL" );
        else
          BOOST_CHECK( a_states.value( id, "Provenance" ) != "NULL" );
      }//for( loop over states )
      BOOST_CHECK_EQUAL( a_states.rows.size() + removed_states.size(), b_states.rows.size() );
      if( fixture.first == "v11_split_users.sqlite" )  //(its users sessions ended while in a stored state)
        BOOST_CHECK_MESSAGE( num_heads > 0, "Expected the v1.0.12 fixture to have kEndOfSessionHEAD states" );
      else if( fixture.second > 11 )
        BOOST_CHECK_EQUAL( num_heads, 0 );

      // --- Spectrum files: all but those of the removed states, byte-for-byte
      const Table &b_files = before.at( "UserFileInDb" ), &a_files = after.at( "UserFileInDb" );
      for( const auto &id_row : b_files.rows )
      {
        if( removed_files.count( id_row.first ) )
        {
          BOOST_CHECK_MESSAGE( !a_files.has( id_row.first ), "File " << id_row.first << " of a removed state remains" );
          continue;
        }
        check_same_row( before, after, "UserFileInDb", id_row.first, { "InterSpecUser_id" } );
        BOOST_CHECK_EQUAL( a_files.value( id_row.first, "InterSpecUser_id" ),
                           into.at( id_row.second.at( b_files.col( "InterSpecUser_id" ) ) ) );
        BOOST_CHECK_EQUAL( a_files.value( id_row.first, "OtherFileOfState_id" ), "NULL" );
      }//for( loop over files )

      const Table &b_data = before.at( "UserFileInDbData" ), &a_data = after.at( "UserFileInDbData" );
      for( const auto &key_row : b_data.rows )  //(keyed by the whole row - it has no id column)
      {
        const bool removed = removed_files.count( key_row.second.at( b_data.col( "UserFileInDb_id" ) ) );
        BOOST_CHECK_MESSAGE( a_data.has( key_row.first ) != removed, "Spectrum data of file "
                             << key_row.second.at( b_data.col( "UserFileInDb_id" ) ) << (removed ? " remains" : " changed") );
      }

      // --- Everything else that belongs to a user
      check_user_rows( before, after, "DetectorPeakResponse", into, { "m_lastUsedUtc" }, { "m_lastUsedUtc" } );
      check_user_rows( before, after, "UseDrfPref", into, {}, { "DrfIndex" } );
      check_user_rows( before, after, "ColorThemeInfo", into, {}, {} );
      check_user_rows( before, after, "ShieldingSourceModel", into, {}, {} );
      check_user_rows( before, after, "UserOption", into, {}, {} );
      for( const auto &key_row : before.at( "shielding_source_model" ).rows )
        BOOST_CHECK( after.at( "shielding_source_model" ).has( key_row.first ) );

      static const set<string> checked{ "InterSpecRegistry", "InterSpecUser", "UserState", "UserFileInDb",
        "UserFileInDbData", "DetectorPeakResponse", "UseDrfPref", "ColorThemeInfo", "ShieldingSourceModel",
        "shielding_source_model", "UserOption" };
      for( const auto &name_table : before )
        BOOST_CHECK_MESSAGE( checked.count( name_table.first ), "Table " << name_table.first << " is not checked" );

      // --- A merge backs up the database first, exactly as it was
      if( !merged_away.empty() )
      {
        BOOST_REQUIRE( SpecUtils::is_file( db.backupPath() ) );
        BOOST_CHECK( equal_dumps( before, dump_db( db.backupPath() ) ) );
      }

      // --- And starting again changes nothing
      DataBaseVersionUpgrade::checkAndUpgradeVersion( db.path );
      BOOST_CHECK( equal_dumps( after, dump_db( db.path ) ) );

      SpecUtils::remove_file( fresh_path );
    }//BOOST_TEST_CONTEXT
  }//for( loop over fixtures )
}//EveryFixtureUpgradesKeepingTheData


// A new database, made by the upgrade code (as the app does on first start), is stamped as the current
//  version and has exactly what Wt::Dbo creates; starting again changes nothing.
BOOST_AUTO_TEST_CASE( NewDatabaseThroughUpgrade )
{
  TempDb db( "v15_single_user.sqlite" );  //(for its temporary directory)
  const string path = make_fresh_database( db.dir );
  const Dump made = dump_db( path );
  BOOST_REQUIRE_EQUAL( made.at( "InterSpecRegistry" ).rows.size(), 1 );
  BOOST_CHECK_EQUAL( made.at( "InterSpecRegistry" ).rows.begin()->second.at( 0 ), std::to_string( DB_SCHEMA_VERSION ) );

  const string dbo_path = SpecUtils::append_path( db.dir, "dbo.db" );
  {
    const auto session = open_db( dbo_path );
    Wt::Dbo::Transaction transaction( *session );
    session->createTables();
    transaction.commit();
  }
  map<string,map<string,bool>> made_schema = schema_of( path );
  made_schema.erase( "InterSpecRegistry" );
  BOOST_CHECK( made_schema == schema_of( dbo_path ) );
  BOOST_CHECK( foreign_keys_of( path ) == foreign_keys_of( dbo_path ) );

  DataBaseVersionUpgrade::checkAndUpgradeVersion( path );
  BOOST_CHECK( equal_dumps( made, dump_db( path ) ) );

  SpecUtils::remove_file( path );
  SpecUtils::remove_file( dbo_path );
}//NewDatabaseThroughUpgrade


// An upgrade interrupted part way through the version 16 step (some of its columns added, but the version not
//  yet updated) completes when started again; and a development database stamped as version 16 before all of
//  that steps changes existed gets them.
BOOST_AUTO_TEST_CASE( InterruptedAndEarlyVersion16Upgrades )
{
  const string add_provenance = "ALTER TABLE UserState ADD COLUMN Provenance text;";
  const string add_other = "ALTER TABLE \"UserFileInDb\" ADD COLUMN \"OtherFileOfState_id\" bigint"
                           " CONSTRAINT \"fk_UserFileInDb_OtherFileOfState\" REFERENCES \"UserState\" (\"id\")"
                           " ON DELETE CASCADE DEFERRABLE INITIALLY DEFERRED;";

  for( const vector<string> &already : { vector<string>{ add_provenance }, vector<string>{ add_other },
                                         vector<string>{ add_provenance, add_other } } )
  {
    BOOST_TEST_CONTEXT( "Already done: " << already.size() << " statement(s), first '" << already.front() << "'" )
    {
      TempDb v15( "v15_single_user.sqlite" );  //(the version just before 16)
      const string fresh_path = make_fresh_database( v15.dir );
      for( const string &sql : already )
        execute( v15.path, sql );
      const Dump before = dump_db( v15.path );
      DataBaseVersionUpgrade::checkAndUpgradeVersion( v15.path );
      const Dump after = dump_db( v15.path );
      BOOST_CHECK_EQUAL( after.at( "InterSpecRegistry" ).rows.begin()->second.at( 0 ), "16" );
      check_schema_like_new( v15.path, fresh_path );
      check_integrity( after );
      for( const auto &id_row : before.at( "UserState" ).rows )
        check_same_row( before, after, "UserState", id_row.first, {} );
      SpecUtils::remove_file( fresh_path );
    }//BOOST_TEST_CONTEXT
  }//for( loop over what was already done )

  // A development database stamped 16 before `OtherFileOfState_id` was added to the step (and with a
  //  v1.0.12-style kEndOfSessionHEAD state, as the step also converts those)
  {
    TempDb db( "v15_single_user.sqlite" );
    const string fresh_path = make_fresh_database( db.dir );
    execute( db.path, add_provenance );
    execute( db.path, "UPDATE InterSpecRegistry SET schema_version = 16" );
    const Dump stamped = dump_db( db.path );
    string top_state;
    for( const auto &id_row : stamped.at( "UserState" ).rows )
    {
      if( (id_row.second.at( stamped.at( "UserState" ).col( "SnapshotTagParent_id" ) ) == "NULL")
          && (id_row.second.at( stamped.at( "UserState" ).col( "StateType" ) ) == std::to_string( int(UserState::kUserSaved) )) )
        top_state = id_row.first;
    }
    BOOST_REQUIRE( !top_state.empty() );
    execute( db.path, "UPDATE UserState SET StateType = 4 WHERE id = " + top_state );

    DataBaseVersionUpgrade::checkAndUpgradeVersion( db.path );
    const Dump after = dump_db( db.path );
    BOOST_CHECK_EQUAL( after.at( "InterSpecRegistry" ).rows.begin()->second.at( 0 ), "16" );
    check_schema_like_new( db.path, fresh_path );
    BOOST_CHECK_EQUAL( after.at( "UserState" ).value( top_state, "StateType" ), std::to_string( int(UserState::kUserSaved) ) );
    check_integrity( after );
    SpecUtils::remove_file( fresh_path );
  }
}//InterruptedAndEarlyVersion16Upgrades


// Starting InterSpec on a current database whose version is missing, or is an older one (it was closed before the
//  upgrade it had done was recorded), only corrects the version: nothing the user has is lost.
BOOST_AUTO_TEST_CASE( WrongRecordedVersionKeepsData )
{
  for( const string damage : { "DELETE FROM InterSpecRegistry",
                               "DROP TABLE InterSpecRegistry",
                               "INSERT INTO InterSpecRegistry(schema_version) VALUES (8)",
                               "UPDATE InterSpecRegistry SET schema_version = 5",
                               "UPDATE InterSpecRegistry SET schema_version = 8",
                               "UPDATE InterSpecRegistry SET schema_version = 14" } )
  {
    BOOST_TEST_CONTEXT( damage )
    {
      TempDb db( "v15_single_user.sqlite" );
      DataBaseVersionUpgrade::checkAndUpgradeVersion( db.path );
      execute( db.path, "INSERT INTO ColorThemeInfo(version,ThemeName,ThemeDescription,JsonData) VALUES (0,'mine','d','{}')" );
      Dump before = dump_db( db.path );
      BOOST_REQUIRE( !before.at( "ColorThemeInfo" ).rows.empty() );

      execute( db.path, damage );

      BOOST_CHECK_NO_THROW( DataBaseVersionUpgrade::checkAndUpgradeVersion( db.path ) );
      Dump after = dump_db( db.path );
      BOOST_CHECK( after.at( "InterSpecRegistry" ).has( "16" ) );
      before.erase( "InterSpecRegistry" );
      after.erase( "InterSpecRegistry" );
      BOOST_CHECK( equal_dumps( before, after ) );
    }//BOOST_TEST_CONTEXT
  }//for( loop over kinds of damage )
}//WrongRecordedVersionKeepsData


// If the version can not be read (e.g., another program had the database locked at that moment), the database is
//  not taken for an old one, and changed.
BOOST_AUTO_TEST_CASE( UnreadableVersionChangesNothing )
{
  TempDb db( "v15_single_user.sqlite" );
  DataBaseVersionUpgrade::checkAndUpgradeVersion( db.path );
  execute( db.path, "INSERT INTO ColorThemeInfo(version,ThemeName,ThemeDescription,JsonData) VALUES (0,'mine','d','{}')" );

  // A registry that has the expected column, and can be written to, but gives an error (integer overflow) when read.
  execute( db.path, "DROP TABLE InterSpecRegistry" );
  execute( db.path, "CREATE VIEW InterSpecRegistry AS SELECT abs(-9223372036854775808) AS schema_version" );
  for( const char * const event : { "INSERT", "DELETE" } )
    execute( db.path, "CREATE TRIGGER on_" + string(event) + " INSTEAD OF " + event + " ON InterSpecRegistry BEGIN SELECT 1; END" );

  BOOST_CHECK_THROW( DataBaseVersionUpgrade::checkAndUpgradeVersion( db.path ), std::exception );

  const auto session = open_db( db.path );
  Wt::Dbo::Transaction transaction( *session );
  BOOST_CHECK_EQUAL( session->query<int>( "SELECT count(*) FROM ColorThemeInfo WHERE ThemeName = 'mine'" ).resultValue(), 1 );
  transaction.commit();
}//UnreadableVersionChangesNothing


namespace
{
  /** A 16-channel, single-record spectrum file (as the fixture generators make). */
  shared_ptr<SpecMeas> tiny_file( const string &filename )
  {
    auto counts = make_shared<vector<float>>( 16, 5.0f );
    auto cal = make_shared<SpecUtils::EnergyCalibration>();
    cal->set_polynomial( 16, {0.0f, 187.5f}, {} );

    auto m = make_shared<SpecUtils::Measurement>();
    m->set_gamma_counts( counts, 299.0f, 300.0f );
    m->set_energy_calibration( cal );
    m->set_sample_number( 1 );
    m->set_source_type( SpecUtils::SourceType::Foreground );

    auto meas = make_shared<SpecMeas>();
    meas->add_measurement( m, false );
    meas->cleanup_after_load( SpecUtils::SpecFile::CleanupAfterLoadFlags::StandardCleanup
                             | SpecUtils::SpecFile::CleanupAfterLoadFlags::DontChangeOrReorderSamples );
    meas->set_filename( filename );
    meas->set_uuid( filename + "-uuid" );
    return meas;
  }//tiny_file(...)


  /** The top-level state a state is, or is a child of. */
  long long top_level_of( const Table &states, string id )
  {
    while( states.value( id, "SnapshotTagParent_id" ) != "NULL" )
      id = states.value( id, "SnapshotTagParent_id" );
    return std::stoll( id );
  }
}//namespace


// Run once per fixture (as its own process, as the apps database can only be set once; the fixture is given
//  as "--fixture=<name>"): the fixture is upgraded, then every remaining user signs in, and every one of their
//  saved states (tags, auto-saved work, and end-of-session states too) loads, connecting to its top-level state.
//  Then the new kinds of work are done on the upgraded data: "Store As..." with other files, "Store" over a
//  state the old version wrote, "Tag...", deleting a state, exporting and importing one - and every detector
//  response the old version stored loads.
BOOST_AUTO_TEST_CASE( AppSessionsOnFixture )
{
  set_dirs();
  if( g_app_fixture.empty() )
  {
    BOOST_TEST_MESSAGE( "No --fixture=<name> given; nothing to do." );
    return;
  }

  static TempDb db( g_app_fixture, true );  //the apps database for the rest of the process
  DataBaseUtils::setPreferenceDatabaseFile( db.path );
  DataBaseVersionUpgrade::checkAndUpgradeVersion();
  const Dump upgraded = dump_db( db.path );
  BOOST_CHECK_EQUAL( upgraded.at( "InterSpecRegistry" ).rows.begin()->second.at( 0 ), "16" );

  const Table &users = upgraded.at( "InterSpecUser" ), &states = upgraded.at( "UserState" );
  const Table &files = upgraded.at( "UserFileInDb" );
  const string user_saved = std::to_string( int(UserState::kUserSaved) );

  string worker;  //A user with a top-level state, to do new work with
  for( const auto &id_row : users.rows )
  {
    const string name = text( id_row.second.at( users.col( "userName" ) ) );
    BOOST_TEST_CONTEXT( "User " << name )
    {
      Session s( name, "" );
      BOOST_REQUIRE_EQUAL( s.userName(), name );

      // Every state of the user loads (end-of-session states too)
      for( const auto &state_row : states.rows )
      {
        if( state_row.second.at( states.col( "InterSpecUser_id" ) ) != id_row.first )
          continue;

        const string fg = state_row.second.at( states.col( "ForegroundId" ) );
        std::shared_ptr<DataBaseUtils::DbSession> sql = s.m_viewer->sql();
        Wt::Dbo::ptr<UserState> state;
        {
          DataBaseUtils::DbTransaction transaction( *sql );
          state = sql->session()->find<UserState>().where( "id = ?" ).bind( std::stoll( state_row.first ) ).resultValue();
          transaction.commit();
        }
        BOOST_REQUIRE( state );

        BOOST_TEST_CONTEXT( "State " << state_row.first << " '" << text( state_row.second.at( states.col( "Name" ) ) ) << "'" )
        {
          BOOST_REQUIRE_NO_THROW( s.m_viewer->loadStateFromDb( state ) );
          const shared_ptr<SpecMeas> fore = s.m_viewer->measurment( SpecUtils::SpectrumType::Foreground );
          BOOST_REQUIRE( fore );
          BOOST_CHECK_EQUAL( fore->filename(), text( files.value( fg, "Filename" ) ) );

          const long long top = top_level_of( states, state_row.first );
          if( states.value( std::to_string( top ), "StateType" ) == user_saved )
            BOOST_CHECK_EQUAL( s.m_viewer->currentAppStateDbId(), top );
          else
            BOOST_CHECK_EQUAL( s.m_viewer->currentAppStateDbId(), -1 );  //An end-of-session state with no parent

          if( worker.empty() && (top == std::stoll( state_row.first )) && (state_row.second.at( states.col( "StateType" ) ) == user_saved) )
            worker = name;
        }//BOOST_TEST_CONTEXT
      }//for( loop over states )

      // Every detector response the user has loads, and gives an efficiency
      std::shared_ptr<DataBaseUtils::DbSession> sql = s.m_viewer->sql();
      DataBaseUtils::DbTransaction transaction( *sql );
      const Wt::Dbo::collection<Wt::Dbo::ptr<DetectorPeakResponse>> drfs = sql->session()->find<DetectorPeakResponse>()
        .where( "InterSpecUser_id = ?" ).bind( std::stoll( id_row.first ) );
      for( const Wt::Dbo::ptr<DetectorPeakResponse> &drf : drfs )
      {
        BOOST_CHECK_MESSAGE( drf->isValid(), "Detector response '" << drf->name() << "' isnt valid" );
        const double eff = drf->isValid() ? drf->efficiency( 661.7f, 25.0*PhysicalUnits::cm ) : 0.0;
        BOOST_CHECK_MESSAGE( std::isfinite( eff ) && (eff > 0.0), "Detector response '" << drf->name() << "' gives efficiency " << eff );
      }
      transaction.commit();
    }//BOOST_TEST_CONTEXT
  }//for( loop over users )

  BOOST_REQUIRE_MESSAGE( !worker.empty(), "No user with a stored state" );

  // New work, on top of the old versions data
  {
    Session s( worker, "" );
    std::shared_ptr<DataBaseUtils::DbSession> sql = s.m_viewer->sql();
    const auto find_state = [&]( const long long id ) -> Wt::Dbo::ptr<UserState> {
      DataBaseUtils::DbTransaction transaction( *sql );
      Wt::Dbo::ptr<UserState> state = sql->session()->find<UserState>().where( "id = ?" ).bind( id ).resultValue();
      transaction.commit();
      BOOST_REQUIRE( state );
      return state;
    };

    // The first of the users top-level states, as written by the old version
    long long old_state = -1;
    for( const auto &state_row : states.rows )
    {
      if( (old_state < 0) && (state_row.second.at( states.col( "InterSpecUser_id" ) ) == user_ids( upgraded ).at( worker ))
          && (state_row.second.at( states.col( "SnapshotTagParent_id" ) ) == "NULL")
          && (state_row.second.at( states.col( "StateType" ) ) == user_saved) )
        old_state = std::stoll( state_row.first );
    }
    BOOST_REQUIRE( old_state >= 0 );

    // "Store" over it
    BOOST_REQUIRE_NO_THROW( s.m_viewer->loadStateFromDb( find_state( old_state ) ) );
    BOOST_REQUIRE_EQUAL( s.m_viewer->currentAppStateDbId(), old_state );
    const string fore_name = s.m_viewer->measurment( SpecUtils::SpectrumType::Foreground )->filename();
    PeakDef peak( 1000.0, 20.0, 1000.0 );
    peak.continuum()->setRange( 900.0, 1100.0 );
    s.m_viewer->peakModel()->addNewPeak( peak );
    const size_t npeaks = s.m_viewer->peakModel()->npeaks();
    s.m_viewer->stateSave();
    check_integrity( dump_db( db.path ) );

    // "Store As..." with an other file, then "Store", and "Tag..."
    const shared_ptr<SpecMeas> other = tiny_file( "after_upgrade.n42" );
    const shared_ptr<SpectraFileHeader> other_header = s.m_viewer->fileManager()->addFile( other->filename(), other );
    s.m_viewer->finishStoreStateInDb( "After upgrade", "", Wt::Dbo::ptr<UserState>(), { other_header } );
    const long long new_state = s.m_viewer->currentAppStateDbId();
    BOOST_REQUIRE( (new_state >= 0) && (new_state != old_state) );
    s.m_viewer->stateSave();
    s.m_viewer->finishStoreStateInDb( "After upgrade - tag", "", find_state( new_state ) );
    Dump now = dump_db( db.path );
    check_integrity( now );
    BOOST_CHECK_EQUAL( now.at( "UserFileInDb" ).where( "OtherFileOfState_id", std::to_string( new_state ) ).size(), 1 );
    const vector<string> new_children = now.at( "UserState" ).where( "SnapshotTagParent_id", std::to_string( new_state ) );
    BOOST_REQUIRE_EQUAL( new_children.size(), 1 );
    BOOST_CHECK_EQUAL( now.at( "UserFileInDb" ).where( "OtherFileOfState_id", new_children.front() ).size(), 1 );

    // The old state, as stored over, loads with its work
    BOOST_REQUIRE_NO_THROW( s.m_viewer->loadStateFromDb( find_state( old_state ) ) );
    BOOST_CHECK_EQUAL( s.m_viewer->measurment( SpecUtils::SpectrumType::Foreground )->filename(), fore_name );
    BOOST_CHECK_EQUAL( s.m_viewer->peakModel()->npeaks(), npeaks );

    // Export the old state, and import it back as a copy
    DataBaseUtils::DbSession export_session;
    const long long user_id = s.m_viewer->user().id();
    const UserStatePackage::StateFiles package = UserStatePackage::stateFiles( export_session, user_id, old_state );
    const string folder = SpecUtils::append_path( db.dir, "exported_state" );
    for( const auto &path_data : package.files )
    {
      const string path = SpecUtils::append_path( folder, path_data.first );
      std::filesystem::create_directories( std::filesystem::path( path ).parent_path() );
      std::ofstream out( path.c_str(), ios::out | ios::binary );
      out.write( path_data.second->data(), static_cast<std::streamsize>( path_data.second->size() ) );
    }
    UserStatePackage::StateInfo info;
    BOOST_REQUIRE_NO_THROW( info = UserStatePackage::readStateFolder( folder, true ) );
    vector<long long> imported;
    BOOST_REQUIRE_NO_THROW( imported = UserStatePackage::importStates( { info }, export_session, user_id, "test" ) );
    BOOST_REQUIRE_EQUAL( imported.size(), 1 );
    BOOST_REQUIRE_NO_THROW( s.m_viewer->loadStateFromDb( find_state( imported.front() ) ) );
    BOOST_CHECK_EQUAL( s.m_viewer->measurment( SpecUtils::SpectrumType::Foreground )->filename(), fore_name );
    std::filesystem::remove_all( folder );

    // Delete the new state (and its tag)
    BOOST_REQUIRE_NO_THROW( UserState::removeFromDatabase( find_state( new_state ), *sql ) );
    now = dump_db( db.path );
    check_integrity( now );
    BOOST_CHECK( !now.at( "UserState" ).has( std::to_string( new_state ) ) );
    BOOST_CHECK( now.at( "UserFileInDb" ).where( "OtherFileOfState_id", std::to_string( new_state ) ).empty() );
  }
}//AppSessionsOnFixture

#else

BOOST_AUTO_TEST_CASE( NotApplicable )
{
  BOOST_TEST_MESSAGE( "The per-device user merge is only built for non-web builds with SQLite3." );
}

#endif
