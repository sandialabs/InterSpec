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

#include "SpecUtils/Filesystem.h"
#include "SpecUtils/StringAlgo.h"

#include "InterSpec/SpecMeas.h"
#include "InterSpec/PeakModel.h"
#include "InterSpec/InterSpec.h"
#include "InterSpec/InterSpecApp.h"
#include "InterSpec/InterSpecUser.h"
#include "InterSpec/DataBaseUtils.h"
#include "InterSpec/UserPreferences.h"
#include "InterSpec/DataBaseVersionUpgrade.h"

using namespace std;

/** Tests of the database schema 16 upgrade: the `UserState.Provenance` column, and (non-web builds) merging
 the per-device users older versions made - "<name>", "<name>_phone", and "<name>_tablet" - into one user.

 The schema-15 databases in test_data/db_upgrade/ were made by driving real InterSpec 15 sessions as different
 OS users and devices (generate_v15_fixtures.cpp, next to them, has how).  The central check is that every row
 of every table comes through the upgrade unchanged, except for exactly the changes the merge is meant to
 make - so no user data can quietly go missing.
 */

#if( USE_DB_TO_STORE_SPECTRA && USE_SQLITE3_DB && !BUILD_FOR_WEB_DEPLOYMENT )

namespace
{
string g_datadir, g_testfiledir, g_app_root;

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

    const Table &b = name_table.second, &a = after.at( name_table.first );
    if( name_table.first == "UserState" )
    {
      vector<string> columns = b.columns;
      columns.push_back( "Provenance" );
      BOOST_CHECK( a.columns == columns );
      BOOST_REQUIRE_EQUAL( a.rows.size(), b.rows.size() );
      for( const auto &id_row : b.rows )
      {
        check_same_row( before, after, "UserState", id_row.first, {} );
        BOOST_CHECK_EQUAL( a.value( id_row.first, "Provenance" ), "NULL" );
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
  BOOST_CHECK( after.at( "UserFileInDb" ).rows == before.at( "UserFileInDb" ).rows );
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

#else

BOOST_AUTO_TEST_CASE( NotApplicable )
{
  BOOST_TEST_MESSAGE( "The per-device user merge is only built for non-web builds with SQLite3." );
}

#endif
