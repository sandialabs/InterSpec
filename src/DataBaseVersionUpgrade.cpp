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
#include <regex>
#include <tuple>
#include <string>
#include <vector>
#include <cassert>
#include <iostream>
#include <iterator>
#include <algorithm>

#ifdef _WIN32
#include <io.h>
#include <fcntl.h>
#else
#include <fcntl.h>
#include <unistd.h>
#endif

#include <Wt/Dbo/Dbo.h>
#include <Wt/Dbo/SqlConnection.h>

#if( USE_MYSQL_DB )
#include <Wt/Dbo/backend/MySQL.h>
#endif

#if( USE_SQLITE3_DB )
#include <Wt/Dbo/backend/Sqlite3.h>
#endif

#include "SpecUtils/Filesystem.h"
#include "SpecUtils/StringAlgo.h"

#include "InterSpec/InterSpecUser.h"
#include "InterSpec/DataBaseUtils.h"
#include "InterSpec/InterSpecApp.h"
#include "InterSpec/DetectorPeakResponse.h"
#include "InterSpec/DataBaseVersionUpgrade.h"


namespace DataBaseVersionUpgrade
{
  /** Returns whether `table` currently has a column named `column`.

   Asks the database catalog (`pragma_table_info` for SQLite3, `information_schema.columns`
   for MySQL).  Returns false if `table` itself doesnt exist, and logs-and-returns false if
   the query fails - so callers must tolerate the subsequent `ALTER TABLE` failing, making a
   false negative a logged no-op rather than an aborted start-up.
   */
  bool tableHasColumn( const std::string &table, const std::string &column,
                       std::shared_ptr<Wt::Dbo::Session> sqlSession );

  /** The query for the number (zero or one) of columns named `column` in `table`; see #tableHasColumn. */
  std::string columnCountQuery( const std::string &table, const std::string &column );

  /** Adds a column to a table, if it does not already have it - e.g., if InterSpec was closed after a previous
   upgrade added it, but before that upgrade was recorded in the InterSpecRegistry table.
   */
  void addColumnIfMissing( const std::string &table, const std::string &column, const std::string &definition,
                           std::shared_ptr<Wt::Dbo::Session> sqlSession );

  /** Adds the `DetectorPeakResponse.m_drfExtra` column, if it is not already present.

   Used by both the version 13 and version 14 upgrade steps, so that neither aborts start-up
   on a database that already has the column.
   */
  void addDrfExtraColumn( std::shared_ptr<Wt::Dbo::Session> sqlSession );

  /** The schema changes of the version 16 upgrade step; safe to run again (see definition). */
  void applyVersion16Changes( std::shared_ptr<Wt::Dbo::Session> sqlSession );

#if( !BUILD_FOR_WEB_DEPLOYMENT && USE_SQLITE3_DB )
  /** If there are per-device users to merge (into a database InterSpec can upgrade), copies the database to
   #userMergeBackupPath now - before the schema upgrade, so the copy is the database exactly as it was.
   */
  void backupIfUsersToMerge( const ConnectionMaker &makeConnection, const std::string &dbFile );
#endif


  /** Applies the schema upgrade steps; returns the resulting schema version (higher than DB_SCHEMA_VERSION for
   a database written by a newer InterSpec, which is left alone).
   */
  int upgradeSchema( const ConnectionMaker &database )
  {
    //Synchronize database here
    //Set up the session; open the database.
    
    //Synchronizes database schema is up to date...if not, does table modifications
    //to keep database in sync with what Interspec requires.
    //Incremental updates are done to upgrade database to latest version
    //Make sure query works both in sqlite and mysql
    //firefox/sqlite UI editor: https://code.google.com/p/sqlite-manager/
    //sqllite/mysql simulator: http://sqlfiddle.com/#!7/c6d5b
    //Mysql check: http://www.piliapp.com/mysql-syntax-check/
    
    
    int version = 0;
    
    {
      try
      {
        try
        {
          // Only a brand new database lacks the registry; existing databases are brought up to
          //  date by the upgrade steps below (createTables() would just throw on the first table).
          //  Dbo requires mapping the classes before the session runs its first query.
          std::shared_ptr<Wt::Dbo::Session> sqlSession = getSession( database );
          mapDbClasses( sqlSession.get() );
          if( !tableHasColumn( "InterSpecRegistry", "schema_version", sqlSession ) )
          {
            sqlSession->createTables();
            setDBVersion( DB_SCHEMA_VERSION, sqlSession );
            std::cout << "Created new database tables (schema version " << DB_SCHEMA_VERSION << ")"
                      << std::endl;
          }
        }catch( std::exception &e )
        {
          std::cout << "Failed to create database tables: " << e.what() << std::endl;
        }
        
        std::shared_ptr<Wt::Dbo::Session> sqlSession = getSession( database );
        Wt::Dbo::Transaction transaction( *sqlSession );
        // If the registry, or its row, is missing (e.g., InterSpec was closed while writing it), start from
        //  version 0; the upgrade steps leave alone what a database already has.
        const int has_registry = sqlSession->query<int>( columnCountQuery("InterSpecRegistry", "schema_version") );
        if( has_registry > 0 )
          version = sqlSession->query<int>("select coalesce(max(schema_version), 0) from InterSpecRegistry");
        transaction.commit();
      }catch( std::exception &e )
      {
        // E.g., another program has the database locked.  This says nothing about how old the database is, so
        //  dont go on to upgrade it.
        throw std::runtime_error( "Could not read the version of InterSpec's database: " + std::string(e.what()) );
      } //catch
    } //get version
    
    std::cerr << "INTERSPEC DB VERSION: " << version << std::endl;

    if( version > DB_SCHEMA_VERSION )
    {
      // All the upgrade steps below are guarded on `version < N`, so a database written by a newer
      //  build silently falls through them all, and then Dbo throws on the first query against a
      //  table whose columns dont match.  We cant downgrade, so just make the reason obvious.
      std::cerr << "Database is version " << version << ", but this build of InterSpec expects "
                << DB_SCHEMA_VERSION << " - it was written by a newer version of InterSpec, and"
                   " can not be downgraded.  Expect database errors." << std::endl;
      return version;
    }//if( version > DB_SCHEMA_VERSION )

    if( version == DB_SCHEMA_VERSION )
    {
      // A development database stamped as version 16 before all of the version 16 changes existed;
      //  (re-)apply them - they each check whether they are needed.
      std::shared_ptr<Wt::Dbo::Session> sqlSession = getSession( database );
      if( !tableHasColumn( "UserFileInDb", "OtherFileOfState_id", sqlSession ) )
        applyVersion16Changes( sqlSession );

      std::cerr<<"No need to update database, everything in sync"<<std::endl;
      return version;
    } //no need to update database

    
    if( version<4 && version<DB_SCHEMA_VERSION )
    {
      //20190717: removed support for upgrading versions less than 4 to remove
      //          requirement of needing sqlite3.h header available.
#if( USE_SQLITE3_DB )
      //ToDo: rename existing database file, and create a new database
      std::cerr << "Upgrading sqlite3 databases below version 4 no longer supported - things will likely fail" << std::endl;
#elif( USE_MYSQL_DB )
      std::cerr << "Upgrading MySQL databases below version 4 no longer supported - things will likely fail" << std::endl;
#endif
    }
    
    /* I *believe* there to be NO InterSpec instalations with a version less
       than 5, so we could safely delete everything above here, but I guess I'll
       leave in as template code for future upgrades.
     */
    if( version<5 && version<DB_SCHEMA_VERSION )
    {
      try
      {
        std::shared_ptr<Wt::Dbo::Session> sqlSession = getSession( database );

        executeSQL("ALTER TABLE UserState ADD COLUMN SnapshotTagParent_id bigint",sqlSession);
            
        version = 5;
        setDBVersion( version, sqlSession );
        std::cout << "DB_SCHEMA_VERSION has been upgraded to " << version << std::endl;
      }catch( std::exception &e )
      {
        const std::string errormsg = e.what();
        std::cerr << "DB_SCHEMA_VERSION 5 : Failed to add SnapshotTagParent to table UserState."
                  << errormsg << std::endl;
        
        if( errormsg.find("duplicate") != std::string::npos )
        {
          try
          {
            std::shared_ptr<Wt::Dbo::Session> sqlSession = getSession( database );
            version = 5;
            setDBVersion( version, sqlSession );
            std::cout << "DB_SCHEMA_VERSION has been set to " << version << std::endl;
          }catch( std::exception &ee )
          {
            std::cerr << "DB_SCHEMA_VERSION 5 : Failed to force version to 5: "
                      << ee.what() << std::endl;
          }
        }//if( the error message indicated column was already in schema )
      }//try / catch( add SnapshotTagParent_id column )
    }//if (version<5 && version<DB_SCHEMA_VERSION)
    
    
    /* Version 6 created 20181018.  Adds table "InterSpecGlobalSetting" to hold
       options that should be globally applied on application startup, like
       the mapping from serial number to detector version, or update to
       sandia.decay.xml.
     */
    if( version<6 && version<DB_SCHEMA_VERSION )
    {
      //For a while we had a table "InterSpecGlobalSetting" but this got removed 20191015, so the upgrade code also got removed.
      std::shared_ptr<Wt::Dbo::Session> sqlSession = getSession( database );
      version = 7;  //This should have been 6, so 
      setDBVersion( version, sqlSession );
    }//if( version<6 && version<DB_SCHEMA_VERSION )
    
    //Skipping version 7, due to accidentally marging version 6 as 7 into DB
    //  (although version 6 was never distributed so it would have been fine,
    //   but just to be thorough)
    
    if( version<8 && version<DB_SCHEMA_VERSION )
    {
      std::shared_ptr<Wt::Dbo::Session> sqlSession = getSession( database );
        
      //The following has only been checked for SQLite3
      const char *sql_statement = R"sql(create table if not exists "ColorThemeInfo" (
      "id" integer primary key autoincrement,
      "version" integer not null,
      "InterSpecUser_id" bigint,
      "ThemeName" text not null,
      "ThemeDescription" text not null,
      "CreationTime" text,
      "ModifiedTime" text,
      "JsonData" text not null,
      constraint "fk_ColorThemeInfo_InterSpecUser" foreign key ("InterSpecUser_id") references "InterSpecUser" ("id") on delete cascade deferrable initially deferred
      ))sql";
        
      executeSQL( sql_statement, sqlSession );
      
      version = 8;
      setDBVersion( version, sqlSession );
    }//if( version<6 && version<DB_SCHEMA_VERSION )
    
    
    if( version<9 && version<DB_SCHEMA_VERSION )
    {
      std::shared_ptr<Wt::Dbo::Session> sqlSession = getSession( database );
      
      //The following has only been checked for SQLite3.  Positions 'ColorThemeJson'
      //  after the previous last column, witch I think Dbo needs.
      addColumnIfMissing( "UserState", "ColorThemeJson", "text", sqlSession );
      
      version = 9;
      setDBVersion( version, sqlSession );
    }//if( version<6 && version<DB_SCHEMA_VERSION )
    
    
    if( version<10 && version<DB_SCHEMA_VERSION )
    {
      /*
      try
      {
        std::shared_ptr<Wt::Dbo::Session> sqlSession = getSession( database );
        sqlSession->mapClass<UseDrfPref>( "UseDrfPref" );
        sqlSession->createTables();
        std::cout << "Created the UseDrfPref Table" << std::endl;
      }catch( std::exception &e )
      {
        //Get error Class 13InterSpecUser was not mapped
        std::cerr << "DB_SCHEMA_VERSION 10: Failed to create UseDrfPref table: "
        << e.what() << std::endl
        << "I guess we'll go on, but things will probably blow up." << std::endl;
      }
      */
      
      std::shared_ptr<Wt::Dbo::Session> sqlSession = getSession( database );
      
      const char *sql_statement = R"Delim(create table if not exists "UseDrfPref" (
      "id" integer primary key autoincrement,
      "version" integer not null,
      "InterSpecUser_id" bigint,
      "MatchField" integer not null,
      "Flags" integer not null,
      "DrfIndex" bigint not null,
      "Criteria" text not null,
      constraint "fk_UseDrfPref_InterSpecUser" foreign key ("InterSpecUser_id") references "InterSpecUser" ("id") on delete cascade deferrable initially deferred
      ))Delim";
      executeSQL( sql_statement, sqlSession );
      

      addColumnIfMissing( "DetectorPeakResponse", "m_flags", "bigint default 0 not null", sqlSession );
      addColumnIfMissing( "DetectorPeakResponse", "m_expOfLogPowerSeriesUncerts", "text default \"\" not null", sqlSession );
      addColumnIfMissing( "DetectorPeakResponse", "m_resolutionUncerts", "text default \"\" not null", sqlSession );
      addColumnIfMissing( "DetectorPeakResponse", "m_lowerEnergy", "double precision default 0 not null", sqlSession );
      addColumnIfMissing( "DetectorPeakResponse", "m_upperEnergy", "double precision default 0 not null", sqlSession );
      addColumnIfMissing( "DetectorPeakResponse", "m_createdUtc", "bigint default 0 not null", sqlSession );
      addColumnIfMissing( "DetectorPeakResponse", "m_lastUsedUtc", "bigint default 0 not null", sqlSession );
      
      version = 10;
      setDBVersion( version, sqlSession );
    }//if( version<6 && version<DB_SCHEMA_VERSION )
    
    
    if( version<11 && version<DB_SCHEMA_VERSION )
    {
      std::shared_ptr<Wt::Dbo::Session> sqlSession = getSession( database );
      
      //The following has only been checked for SQLite3.  Positions 'ColorThemeJson'
      //  after the previous last column, witch I think Dbo needs.
      addColumnIfMissing( "UserState", "GammaXsToolUri", "text", sqlSession );
      addColumnIfMissing( "UserState", "DoseCalcToolUri", "text", sqlSession );
      addColumnIfMissing( "UserState", "OneOverR2ToolUri", "text", sqlSession );
      addColumnIfMissing( "UserState", "UnitsConverterToolUri", "text", sqlSession );
      addColumnIfMissing( "UserState", "NucDecayInfoUri", "text", sqlSession );
      addColumnIfMissing( "UserState", "EnergyRangeSumUri", "text", sqlSession );
      addColumnIfMissing( "UserState", "FluxToolUri", "text", sqlSession );
      
      version = 11;
      setDBVersion( version, sqlSession );
    }//if( version<11 && version<DB_SCHEMA_VERSION )
    
    if( version<12 && version<DB_SCHEMA_VERSION )
    {
      std::shared_ptr<Wt::Dbo::Session> sqlSession = getSession( database );
      
      //The following has only been checked for SQLite3.  Positions 'ColorThemeJson'
      //  after the previous last column, witch I think Dbo needs.
      addColumnIfMissing( "UserState", "DetectionSensitivityToolUri", "text", sqlSession );
      addColumnIfMissing( "UserState", "SimpleMdaUri", "text", sqlSession );
      
      version = 12;
      setDBVersion( version, sqlSession );
    }//if( version<11 && version<DB_SCHEMA_VERSION )

    if( version<13 && version<DB_SCHEMA_VERSION )
    {
      std::shared_ptr<Wt::Dbo::Session> sqlSession = getSession( database );

      // Holds a `<DrfExtra>` XML fragment with optional DRF extensions
      //  (efficiency uncertainty, total efficiency, and future additions).
      //  The following has only been checked for SQLite3.
      addDrfExtraColumn( sqlSession );

      version = 13;
      setDBVersion( version, sqlSession );
    }//if( version<13 && version<DB_SCHEMA_VERSION )

    if( version<14 && version<DB_SCHEMA_VERSION )
    {
      // Version 13 added `m_drfExtra`, but some databases ended up stamped as version 13 without
      //  ever receiving the column - the registry is written in a few places based only on whether
      //  `Session::createTables()` threw, so a database can be marked current without its schema
      //  actually matching.  Re-check, and add the column if it is missing.  A database that
      //  upgraded normally through the version 13 block above already has it, so this is a no-op.
      std::shared_ptr<Wt::Dbo::Session> sqlSession = getSession( database );

      addDrfExtraColumn( sqlSession );

      version = 14;
      setDBVersion( version, sqlSession );
    }//if( version<14 && version<DB_SCHEMA_VERSION )

    if( version<15 && version<DB_SCHEMA_VERSION )
    {
      std::shared_ptr<Wt::Dbo::Session> sqlSession = getSession( database );

      // Holds the Batch Decay tool's URI-encoded state so it can be saved/restored with app state.
      //  The following has only been checked for SQLite3.  (Column order doesnt matter to Dbo, which
      //  names the columns in every statement.)
      addColumnIfMissing( "UserState", "DecayBatchUri", "text", sqlSession );

      version = 15;
      setDBVersion( version, sqlSession );
    }//if( version<15 && version<DB_SCHEMA_VERSION )

    if( version<16 && version<DB_SCHEMA_VERSION )
    {
      std::shared_ptr<Wt::Dbo::Session> sqlSession = getSession( database );

      applyVersion16Changes( sqlSession );

      version = 16;
      setDBVersion( version, sqlSession );
    }//if( version<16 && version<DB_SCHEMA_VERSION )

    /// ******************************************************************
    /// DB_SCHEMA_VERSION is at 16.  Add Version 17 here.  Update InterSpecUser.h!
    /// ******************************************************************

    return version;
  }//int upgradeSchema( const ConnectionMaker &database )


  /** Upgrades the schema, then (non-web builds) merges per-device users. */
  void upgradeDatabase( const ConnectionMaker &makeConnection, const std::string &dbFile )
  {
#if( !BUILD_FOR_WEB_DEPLOYMENT && USE_SQLITE3_DB )
    backupIfUsersToMerge( makeConnection, dbFile );
#endif

    const int version = upgradeSchema( makeConnection );

#if( !BUILD_FOR_WEB_DEPLOYMENT && USE_SQLITE3_DB )
    // Not for a database from a newer InterSpec, or one whose upgrade failed.
    if( version == DB_SCHEMA_VERSION )
    {
      try
      {
        mergeDeviceSplitUsers( makeConnection, dbFile );
      }catch( std::exception &e )
      {
        std::cerr << "Failed to merge per-device users: " << e.what() << std::endl;
      }
    }//if( version == DB_SCHEMA_VERSION )
#else
    (void)version;
    (void)dbFile;
#endif
  }//void upgradeDatabase(...)


  void checkAndUpgradeVersion()
  {
    const ConnectionMaker makeConnection = [](){
      return std::unique_ptr<Wt::Dbo::SqlConnection>( DataBaseUtils::getDatabaseConnection() );
    };

#if( USE_SQLITE3_DB )
    const std::string dbFile = DataBaseUtils::preferenceDatabaseFile();
#else
    const std::string dbFile;
#endif

    upgradeDatabase( makeConnection, dbFile );
  }//void checkAndUpgradeVersion()


#if( USE_SQLITE3_DB )
  void checkAndUpgradeVersion( const std::string &sqliteFile )
  {
    const ConnectionMaker makeConnection = [sqliteFile](){
      return std::unique_ptr<Wt::Dbo::SqlConnection>( new Wt::Dbo::backend::Sqlite3( sqliteFile ) );
    };

    upgradeDatabase( makeConnection, sqliteFile );
  }//void checkAndUpgradeVersion( const std::string &sqliteFile )
#endif
  
  
  std::shared_ptr<Wt::Dbo::Session> getSession( const ConnectionMaker &makeConnection )
  {
    // In Wt4, Session::setConnection() takes ownership of the connection via unique_ptr.
    // We create a fresh connection for each session, letting the session own it.
    std::unique_ptr<Wt::Dbo::SqlConnection> conn = makeConnection();
    conn->setProperty( "show-queries", "true" );

    std::shared_ptr<Wt::Dbo::Session> sqlSession = std::make_shared<Wt::Dbo::Session>();
    sqlSession->setConnection( std::move(conn) );

    return sqlSession;
  }//shared_ptr<Session> getSession( const ConnectionMaker &makeConnection )

  
  
  //Convenience function to execute SQL commands
  void executeSQL( const std::string &sql, std::shared_ptr<Wt::Dbo::Session> sqlSession)
  {
    Wt::Dbo::Transaction transaction( *sqlSession );
    sqlSession->execute(sql);
    transaction.commit();
  } //executeSQL(std::string sql, std::shared_ptr<Wt::Dbo::Session> m_sqlSession)


  std::string columnCountQuery( const std::string &table, const std::string &column )
  {
    // Note: dont be tempted to probe this with something like
    //   `select count("column") from "table"`
    //  - SQLite treats a double-quoted identifier that doesnt resolve as a string literal, so
    //  that query happily succeeds for a column that isnt there.  Ask the catalog instead.
#if( USE_MYSQL_DB && !USE_SQLITE3_DB )
    return "select count(*) from information_schema.columns"
           " where table_schema=database() and table_name='" + table + "'"
           " and column_name='" + column + "'";
#elif( USE_SQLITE3_DB )
    return "select count(*) from pragma_table_info('" + table + "')"
           " where name='" + column + "'";
#else
#error "Either a SQLITE3 or MySQL database must be selected"
#endif
  }//std::string columnCountQuery( const string &table, const string &column )


  bool tableHasColumn( const std::string &table, const std::string &column,
                       std::shared_ptr<Wt::Dbo::Session> sqlSession )
  {
    try
    {
      Wt::Dbo::Transaction transaction( *sqlSession );
      const int num_matching = sqlSession->query<int>( columnCountQuery(table, column) );
      transaction.commit();

      return (num_matching > 0);
    }catch( std::exception &e )
    {
      std::cerr << "Failed to check if '" << table << "' has column '" << column << "': "
                << e.what() << std::endl;
      return false;
    }
  }//bool tableHasColumn( const string &table, const string &column, shared_ptr<Session> )


  void addColumnIfMissing( const std::string &table, const std::string &column, const std::string &definition,
                           std::shared_ptr<Wt::Dbo::Session> sqlSession )
  {
    if( !tableHasColumn( table, column, sqlSession ) )
      executeSQL( "ALTER TABLE " + table + " ADD COLUMN " + column + " " + definition + ";", sqlSession );
  }//void addColumnIfMissing(...)


  /** The changes of DB_SCHEMA_VERSION 16 (other than the per-device user merge, see #mergeDeviceSplitUsers).
   Each checks whether it is needed, so this is safe to run again.
   */
  void applyVersion16Changes( std::shared_ptr<Wt::Dbo::Session> sqlSession )
  {
    // Where a state came from, if not made in this database (see `UserState::provenance`).
    if( !tableHasColumn( "UserState", "Provenance", sqlSession ) )
      executeSQL( "ALTER TABLE UserState ADD COLUMN Provenance text;", sqlSession );

    // The state a spectrum file is one of the other (open, but not displayed) files of (see
    //  `UserFileInDb::otherFileOfState`).  Equivalent to the foreign key Wt::Dbo makes for a new database
    //  (which it writes as a table constraint, that ADD COLUMN can not take).  Dbo makes no index for it.
    if( !tableHasColumn( "UserFileInDb", "OtherFileOfState_id", sqlSession ) )
    {
#if( USE_MYSQL_DB && !USE_SQLITE3_DB )
      executeSQL( "ALTER TABLE UserFileInDb ADD COLUMN OtherFileOfState_id bigint;", sqlSession );
      executeSQL( "ALTER TABLE UserFileInDb ADD CONSTRAINT fk_UserFileInDb_OtherFileOfState"
                  " FOREIGN KEY (OtherFileOfState_id) REFERENCES UserState (id) ON DELETE CASCADE;", sqlSession );
#else
      executeSQL( "ALTER TABLE \"UserFileInDb\" ADD COLUMN \"OtherFileOfState_id\" bigint"
                  " CONSTRAINT \"fk_UserFileInDb_OtherFileOfState\" REFERENCES \"UserState\" (\"id\")"
                  " ON DELETE CASCADE DEFERRABLE INITIALLY DEFERRED;", sqlSession );
#endif
    }//if( !tableHasColumn( "UserFileInDb", "OtherFileOfState_id", sqlSession ) )

    // InterSpec v1.0.12 and earlier marked the stored state a session ended in as `kEndOfSessionHEAD`
    //  (StateType 4), and turned it back into a user-saved state at the start of the next session;
    //  v1.0.13 re-used the value 4 for auto-saved work without converting these, so a database last used by
    //  v1.0.12 can have a stored state that is now taken to be auto-saved work, and hidden from the user.
    //  Auto-saved work always has a parent state, so a parent-less StateType 4 is such a state.
    executeSQL( "UPDATE UserState SET StateType = " + std::to_string( int(UserState::kUserSaved) )
                + " WHERE StateType = " + std::to_string( int(UserState::kUserStateAutoSavedWork) )
                + " AND SnapshotTagParent_id IS NULL;", sqlSession );
  }//void applyVersion16Changes( std::shared_ptr<Wt::Dbo::Session> sqlSession )


  void addDrfExtraColumn( std::shared_ptr<Wt::Dbo::Session> sqlSession )
  {
    if( tableHasColumn( "DetectorPeakResponse", "m_drfExtra", sqlSession ) )
      return;

    try
    {
      // Note the '' (a real SQL string literal) rather than "" - SQLite only accepts the latter
      //  as an empty string by way of its double-quoted-identifier fallback, which a build with
      //  SQLITE_DQS=0 turns off.
      const char *sql_statement = "ALTER TABLE DetectorPeakResponse ADD COLUMN m_drfExtra text default '' not null;";
      executeSQL( sql_statement, sqlSession );
    }catch( std::exception &e )
    {
      // Dont let this abort start-up; without the column, saving DRFs to the database will fail,
      //  but the rest of the application is still usable.
      std::cerr << "Failed to add 'm_drfExtra' column to DetectorPeakResponse: " << e.what() << std::endl;

      // Only a developer-side concern if the table is actually present - a database that doesnt
      //  have the table at all will get it, with the column, from `Session::createTables()`.
      assert( !tableHasColumn( "DetectorPeakResponse", "m_name", sqlSession ) );
    }
  }//void addDrfExtraColumn( std::shared_ptr<Wt::Dbo::Session> sqlSession )


#if( !BUILD_FOR_WEB_DEPLOYMENT && USE_SQLITE3_DB )
  namespace
  {
#if( BUILD_AS_UNIT_TEST_SUITE )
    std::function<void(const std::string &)> ns_userMergeTestHook;
#endif

    /** An `InterSpecUser` row, as the merge needs it. */
    struct UserRow
    {
      long long id = -1;
      std::string name;
      int deviceType = 0;
      long long accessCount = 0, filesOpened = 0, totalTime = 0;
      std::string firstAccess, previousAccess, currentAccess;  // ISO strings, so compare chronologically
    };//struct UserRow


    /** Whether `lhs` was used more recently than `rhs` (ties go to the later made user). */
    bool used_more_recently( const UserRow &lhs, const UserRow &rhs )
    {
      return std::tie( lhs.currentAccess, lhs.previousAccess, lhs.id )
               > std::tie( rhs.currentAccess, rhs.previousAccess, rhs.id );
    }


    std::vector<long long> query_ids( Wt::Dbo::Session &session, const std::string &sql, const long long arg )
    {
      const Wt::Dbo::collection<long long> ids = session.query<long long>( sql ).bind( arg ).resultList();
      return std::vector<long long>( ids.begin(), ids.end() );
    }


    long long query_count( Wt::Dbo::Session &session, const std::string &sql, const long long arg )
    {
      return session.query<long long>( sql ).bind( arg ).resultValue();
    }


    /** Every (table, column) that refers to a user: each "InterSpecUser_id" column (DetectorPeakResponse's has
     no foreign key), and each column with a foreign key to InterSpecUser.  Looked up, rather than listed, so a
     table added later is moved too, rather than deleted along with the merged-away user (the foreign keys
     cascade).
     */
    std::vector<std::pair<std::string,std::string>> user_columns( Wt::Dbo::Session &session )
    {
      typedef std::tuple<std::string,std::string> Row;  // name, sql
      const Wt::Dbo::collection<Row> result
        = session.query<Row>( "SELECT name, COALESCE(sql, '') FROM sqlite_master WHERE type = 'table'" ).resultList();
      const std::vector<Row> tables( result.begin(), result.end() );

      // As Wt::Dbo (and the upgrade steps above) write them, e.g.:
      //  constraint "fk_UserOption_InterSpecUser" foreign key ("InterSpecUser_id") references "InterSpecUser" ("id")
      const std::regex fk_re( "foreign\\s+key\\s*\\(\\s*\"?([A-Za-z0-9_]+)\"?\\s*\\)\\s*references\\s+\"?InterSpecUser\"?\\s*\\(",
                              std::regex::icase );

      std::vector<std::pair<std::string,std::string>> answer;
      for( const Row &table : tables )
      {
        const std::string &name = std::get<0>(table), &sql = std::get<1>(table);
        if( name == "InterSpecUser" )
          continue;

        std::set<std::string> columns;
        const long long has_user_id = session.query<long long>( "SELECT count(*) FROM pragma_table_info(?)"
                                                                " WHERE name = 'InterSpecUser_id'" )
                                        .bind( name ).resultValue();
        if( has_user_id > 0 )
          columns.insert( "InterSpecUser_id" );

        for( std::sregex_iterator it( sql.begin(), sql.end(), fk_re ), end; it != end; ++it )
          columns.insert( (*it)[1].str() );

        for( const std::string &column : columns )
          answer.emplace_back( name, column );
      }//for( loop over tables )

      return answer;
    }//user_columns(...)


    /** Deletes a state, its child states, and the spectrum files no other state uses - like
     `UserState::removeFromDatabase`, but with plain SQL (this runs before any session, on its own connection).
     */
    void remove_state_rows( Wt::Dbo::Session &session, const long long stateId )
    {
      for( const long long child : query_ids( session, "SELECT id FROM UserState WHERE SnapshotTagParent_id = ?", stateId ) )
      {
        if( child != stateId )
          remove_state_rows( session, child );
      }

      typedef std::tuple<long long,long long,long long> FileIds;
      const FileIds files = session.query<FileIds>( "SELECT COALESCE(ForegroundId, -1), COALESCE(BackgroundId, -1),"
                                                    " COALESCE(SecondForegroundId, -1) FROM UserState WHERE id = ?" )
                              .bind( stateId ).resultValue();

      std::set<long long> file_ids;
      for( const long long id : { std::get<0>(files), std::get<1>(files), std::get<2>(files) } )
      {
        if( id >= 0 )
          file_ids.insert( id );
      }

      for( const long long file_id : file_ids )
      {
        const long long num_other_states = session.query<long long>( "SELECT count(*) FROM UserState WHERE"
                                      " (ForegroundId = ? OR BackgroundId = ? OR SecondForegroundId = ?) AND id <> ?" )
          .bind( file_id ).bind( file_id ).bind( file_id ).bind( stateId ).resultValue();
        if( num_other_states != 0 )
          continue;

        session.execute( "DELETE FROM UserFileInDbData WHERE UserFileInDb_id = ?" ).bind( file_id );
        session.execute( "DELETE FROM UserFileInDb WHERE id = ?" ).bind( file_id );
      }//for( loop over the states files )

      // The states other (not displayed) files belong only to it; deleted explicitly, rather than relying on
      //  the foreign key cascade.
      for( const long long file_id : query_ids( session, "SELECT id FROM UserFileInDb WHERE OtherFileOfState_id = ?", stateId ) )
      {
        session.execute( "DELETE FROM UserFileInDbData WHERE UserFileInDb_id = ?" ).bind( file_id );
        session.execute( "DELETE FROM UserFileInDb WHERE id = ?" ).bind( file_id );
      }

      session.execute( "DELETE FROM UserState WHERE id = ?" ).bind( stateId );
    }//remove_state_rows(...)


    /** Removes the merged-in copies of detector responses the kept user already has (same hash), pointing
     the "use this detector for" rules at the kept copy, which gets the later last-used time.
     */
    void remove_duplicate_drfs( Wt::Dbo::Session &session, const long long userId,
                                const std::set<long long> &keptUsersOwn )
    {
      typedef std::tuple<long long,long long,long long> Row;  // id, Hash, m_lastUsedUtc
      const Wt::Dbo::collection<Row> result = session.query<Row>( "SELECT id, Hash, m_lastUsedUtc"
                         " FROM DetectorPeakResponse WHERE InterSpecUser_id = ? ORDER BY m_lastUsedUtc DESC, id DESC" )
                         .bind( userId ).resultList();
      const std::vector<Row> rows( result.begin(), result.end() );

      std::map<long long,long long> kept;  // hash to id
      for( const Row &row : rows )
      {
        if( keptUsersOwn.count( std::get<0>(row) ) && !kept.count( std::get<1>(row) ) )
          kept[std::get<1>(row)] = std::get<0>(row);
      }

      for( const Row &row : rows )
      {
        const long long id = std::get<0>(row), hash = std::get<1>(row), last_used = std::get<2>(row);
        if( keptUsersOwn.count( id ) || (hash == 0) )
          continue;

        const std::map<long long,long long>::const_iterator pos = kept.find( hash );
        if( pos == kept.end() )
        {
          kept[hash] = id;
          continue;
        }

        session.execute( "UPDATE DetectorPeakResponse SET m_lastUsedUtc = MAX(m_lastUsedUtc, ?) WHERE id = ?" )
          .bind( last_used ).bind( pos->second );
        session.execute( "UPDATE UseDrfPref SET DrfIndex = ? WHERE InterSpecUser_id = ? AND DrfIndex = ?" )
          .bind( pos->second ).bind( userId ).bind( id );
        session.execute( "DELETE FROM DetectorPeakResponse WHERE id = ?" ).bind( id );
      }//for( loop over detector responses )
    }//remove_duplicate_drfs(...)


    /** Removes merged-in "use this detector for" rules for a serial number or model the kept user has a rule for. */
    void remove_duplicate_drf_rules( Wt::Dbo::Session &session, const long long userId,
                                     const std::set<long long> &keptUsersOwn )
    {
      typedef std::tuple<long long,int,std::string> Row;  // id, MatchField, Criteria
      const Wt::Dbo::collection<Row> result = session.query<Row>( "SELECT id, MatchField, Criteria FROM UseDrfPref"
                                                    " WHERE InterSpecUser_id = ? ORDER BY id DESC" ).bind( userId ).resultList();
      const std::vector<Row> rows( result.begin(), result.end() );

      std::set<std::pair<int,std::string>> kept;
      for( const Row &row : rows )
      {
        if( keptUsersOwn.count( std::get<0>(row) ) )
          kept.insert( std::make_pair( std::get<1>(row), std::get<2>(row) ) );
      }

      for( const Row &row : rows )
      {
        if( keptUsersOwn.count( std::get<0>(row) ) )
          continue;
        if( !kept.insert( std::make_pair( std::get<1>(row), std::get<2>(row) ) ).second )
          session.execute( "DELETE FROM UseDrfPref WHERE id = ?" ).bind( std::get<0>(row) );
      }
    }//remove_duplicate_drf_rules(...)


    /** Removes merged-in color themes identical (name and definition) to one the kept user has. */
    void remove_duplicate_themes( Wt::Dbo::Session &session, const long long userId,
                                  const std::set<long long> &keptUsersOwn )
    {
      typedef std::tuple<long long,std::string,std::string> Row;  // id, ThemeName, JsonData
      const Wt::Dbo::collection<Row> result = session.query<Row>( "SELECT id, ThemeName, JsonData FROM ColorThemeInfo"
                                                    " WHERE InterSpecUser_id = ? ORDER BY id DESC" ).bind( userId ).resultList();
      const std::vector<Row> rows( result.begin(), result.end() );

      std::set<std::pair<std::string,std::string>> kept;
      for( const Row &row : rows )
      {
        if( keptUsersOwn.count( std::get<0>(row) ) )
          kept.insert( std::make_pair( std::get<1>(row), std::get<2>(row) ) );
      }

      for( const Row &row : rows )
      {
        if( keptUsersOwn.count( std::get<0>(row) ) )
          continue;
        if( !kept.insert( std::make_pair( std::get<1>(row), std::get<2>(row) ) ).second )
          session.execute( "DELETE FROM ColorThemeInfo WHERE id = ?" ).bind( std::get<0>(row) );
      }
    }//remove_duplicate_themes(...)


    std::set<long long> owned_ids( Wt::Dbo::Session &session, const std::string &table, const long long userId )
    {
      const std::vector<long long> ids = query_ids( session, "SELECT id FROM \"" + table + "\" WHERE InterSpecUser_id = ?", userId );
      return std::set<long long>( ids.begin(), ids.end() );
    }


    /** Merges `members` (users of one person; see #mergeDeviceSplitUsers) into the most recently used of them,
     named `name`, in one transaction.  Throws, having changed nothing, on error.
     */
    void merge_users( Wt::Dbo::Session &session, const std::string &name, std::vector<UserRow> members )
    {
      assert( !members.empty() );
      std::sort( members.begin(), members.end(), &used_more_recently );
      const UserRow kept = members.front();
      const std::vector<UserRow> others( members.begin() + 1, members.end() );  // most recently used first

      Wt::Dbo::Transaction transaction( session );
      try
      {
        const std::vector<std::pair<std::string,std::string>> columns = user_columns( session );

        // The others' end-of-session states would only be resumed by the kept user - in place of its own.
        for( const UserRow &other : others )
        {
          const std::vector<long long> eos_states = query_ids( session, "SELECT id FROM UserState"
                  " WHERE InterSpecUser_id = ? AND StateType = " + std::to_string( int(UserState::kEndOfSessionTemp) ), other.id );
          for( const long long state_id : eos_states )
          {
            if( query_count( session, "SELECT count(*) FROM UserState WHERE id = ?", state_id ) )
              remove_state_rows( session, state_id );
          }
        }//for( loop over others )

        // Record where the moved states came from - by device, not user name (the provenance goes along when a
        //  state is exported).
        for( const UserRow &other : others )
        {
          const char * const from_device = (other.deviceType == static_cast<int>( InterSpecDeviceType::Phone )) ? "phone"
                          : ((other.deviceType == static_cast<int>( InterSpecDeviceType::Tablet )) ? "tablet" : "desktop");
          typedef std::tuple<long long,std::string> Row;
          const Wt::Dbo::collection<Row> result = session.query<Row>( "SELECT id, COALESCE(Provenance, '')"
                                                     " FROM UserState WHERE InterSpecUser_id = ?" ).bind( other.id ).resultList();
          std::vector<Row> rows( result.begin(), result.end() );
          for( Row &row : rows )
          {
            UserState::addProvenanceEvent( std::get<1>(row), "merged-user", { {"from_device", from_device} } );
            session.execute( "UPDATE UserState SET Provenance = ? WHERE id = ?" )
              .bind( std::get<1>(row) ).bind( std::get<0>(row) );
          }
        }//for( loop over others )

        // What the kept user already has takes precedence over the others' copies.
        const std::set<long long> own_drfs = owned_ids( session, "DetectorPeakResponse", kept.id );
        const std::set<long long> own_rules = owned_ids( session, "UseDrfPref", kept.id );
        const std::set<long long> own_themes = owned_ids( session, "ColorThemeInfo", kept.id );

        // Preferences are the kept user's; the others' go.
        for( const UserRow &other : others )
          session.execute( "DELETE FROM UserOption WHERE InterSpecUser_id = ?" ).bind( other.id );

        // Everything else moves to the kept user.
        for( const UserRow &other : others )
        {
          for( const std::pair<std::string,std::string> &col : columns )
            session.execute( "UPDATE \"" + col.first + "\" SET \"" + col.second + "\" = ? WHERE \"" + col.second + "\" = ?" )
              .bind( kept.id ).bind( other.id );
        }

        remove_duplicate_drfs( session, kept.id, own_drfs );
        remove_duplicate_drf_rules( session, kept.id, own_rules );
        remove_duplicate_themes( session, kept.id, own_themes );

        // Usage statistics are of the person, so add them up.
        long long access_count = 0, files_opened = 0, total_time = 0;
        std::string first_access = kept.firstAccess;
        for( const UserRow &member : members )
        {
          access_count += member.accessCount;
          files_opened += member.filesOpened;
          total_time += member.totalTime;
          if( !member.firstAccess.empty() && (first_access.empty() || (member.firstAccess < first_access)) )
            first_access = member.firstAccess;
        }

        // Marked as made on a desktop, so it is never again taken for a per-device user (e.g., one whose own
        //  name ends in "_tablet").
        session.execute( "UPDATE InterSpecUser SET accessCount = ?, spectraFilesOpened = ?, totalTimeInApp = ?,"
                         " firstAccessUTC = ?, deviceType = 0 WHERE id = ?" )
          .bind( access_count ).bind( files_opened ).bind( total_time ).bind( first_access ).bind( kept.id );

        // Nothing may still refer to the others: deleting them would cascade to it.
        for( const UserRow &other : others )
        {
          for( const std::pair<std::string,std::string> &col : columns )
          {
            if( query_count( session, "SELECT count(*) FROM \"" + col.first + "\" WHERE \"" + col.second + "\" = ?", other.id ) )
              throw std::runtime_error( "rows of user '" + other.name + "' remain in " + col.first );
          }

          session.execute( "DELETE FROM InterSpecUser WHERE id = ?" ).bind( other.id );
        }//for( loop over others )

        // Renamed last, so the name is never used by two users at once.
        session.execute( "UPDATE InterSpecUser SET userName = ? WHERE id = ?" ).bind( name ).bind( kept.id );

#if( BUILD_AS_UNIT_TEST_SUITE )
        if( ns_userMergeTestHook )
          ns_userMergeTestHook( name );
#endif

        transaction.commit();
      }catch( std::exception & )
      {
        try
        {
          transaction.rollback();
        }catch( std::exception &e )
        {
          std::cerr << "Failed to roll back merging users into '" << name << "': " << e.what() << std::endl;
        }
        throw;
      }//try / catch
    }//merge_users(...)


    /** The users older versions made per device, by the name they are merged into; each with the users to merge
     (the "<name>_phone" made on a phone, "<name>_tablet" made on a tablet, and "<name>" itself, if any).
     */
    std::map<std::string,std::vector<UserRow>> device_split_users( Wt::Dbo::Session &session )
    {
      typedef std::tuple<long long,std::string,int,long long,long long,long long,std::string,std::string,std::string> Row;

      std::vector<UserRow> users;
      {
        Wt::Dbo::Transaction transaction( session );
        const Wt::Dbo::collection<Row> result = session.query<Row>( "SELECT id, userName, deviceType, accessCount,"
                          " spectraFilesOpened, COALESCE(totalTimeInApp, 0), COALESCE(firstAccessUTC, ''),"
                          " COALESCE(previousAccessUTC, ''), COALESCE(currentAccessStartUTC, '') FROM InterSpecUser" ).resultList();
        for( const Row &row : result )
        {
          UserRow user;
          std::tie( user.id, user.name, user.deviceType, user.accessCount, user.filesOpened, user.totalTime,
                    user.firstAccess, user.previousAccess, user.currentAccess ) = row;
          users.push_back( user );
        }
        transaction.commit();
      }

      std::map<std::string,std::vector<UserRow>> groups;
      std::set<long long> grouped_ids;
      for( const UserRow &user : users )
      {
        const std::string suffix = (user.deviceType == static_cast<int>( InterSpecDeviceType::Phone )) ? "_phone"
                             : ((user.deviceType == static_cast<int>( InterSpecDeviceType::Tablet )) ? "_tablet" : "");
        // (Case sensitive: InterSpec appended exactly these.)
        if( !suffix.empty() && (user.name.size() > suffix.size())
            && (user.name.compare( user.name.size() - suffix.size(), suffix.size(), suffix ) == 0) )
        {
          groups[user.name.substr( 0, user.name.size() - suffix.size() )].push_back( user );
          grouped_ids.insert( user.id );
        }
      }

      // The "<name>" user itself, unless it is already the per-device user of a shorter name: e.g., a
      //  tablet user "x_tablet" is the tablet login of "x" only (logging in as "x_tablet" on a tablet looked
      //  for "x_tablet_tablet"), so it must not also be put with an "x_tablet_phone" - in two groups, it would
      //  be merged and renamed twice.
      for( const UserRow &user : users )
      {
        const std::map<std::string,std::vector<UserRow>>::iterator pos = groups.find( user.name );
        if( (pos != groups.end()) && !grouped_ids.count( user.id ) )
          pos->second.push_back( user );
      }

#if( PERFORM_DEVELOPER_CHECKS )
      {// Every user is in at most one group
        std::set<long long> seen;
        for( const std::pair<const std::string,std::vector<UserRow>> &group : groups )
        {
          for( const UserRow &member : group.second )
          {
            const bool inserted = seen.insert( member.id ).second;
            assert( inserted );
          }
        }
      }
#endif

      return groups;
    }//device_split_users(...)


    /** Whether any of the sets of users has more than one (rather than one only to be renamed, which needs no
     backup - e.g., every phone and tablet).
     */
    bool any_to_merge( const std::map<std::string,std::vector<UserRow>> &groups )
    {
      return std::any_of( begin(groups), end(groups),
                          []( const std::pair<const std::string,std::vector<UserRow>> &g ){ return g.second.size() > 1; } );
    }


    /** Whether `path` is a complete, uncorrupted, SQLite database. */
    bool database_file_ok( const std::string &path )
    {
      try
      {
        Wt::Dbo::Session session;
        session.setConnection( std::unique_ptr<Wt::Dbo::SqlConnection>( new Wt::Dbo::backend::Sqlite3( path ) ) );
        Wt::Dbo::Transaction transaction( session );
        const Wt::Dbo::collection<std::string> result
                          = session.query<std::string>( "SELECT quick_check FROM pragma_quick_check" ).resultList();
        const std::vector<std::string> lines( result.begin(), result.end() );
        transaction.commit();
        return (lines.size() == 1) && (lines.front() == "ok");
      }catch( std::exception & )
      {
      }
      return false;
    }//database_file_ok(...)


    /** Asks the OS to write the file to storage (SQLite does not, for VACUUM INTO); best effort. */
    void flush_to_storage( const std::string &path )
    {
#ifdef _WIN32
      const int fd = _wopen( SpecUtils::convert_from_utf8_to_utf16( path ).c_str(), _O_RDWR | _O_BINARY );
      if( fd >= 0 )
      {
        _commit( fd );
        _close( fd );
      }
#else
      const int fd = ::open( path.c_str(), O_RDONLY );
      if( fd >= 0 )
      {
        ::fsync( fd );
        ::close( fd );
      }
#endif
    }//flush_to_storage(...)


    /** Copies the database to #userMergeBackupPath, unless a good copy is already there.  Returns whether there is
     a good copy (or nothing to copy, for an in-memory database).

     The copy is made beside it, checked, and flushed to storage, then renamed into place - so an interrupted copy
     (the app killed, power lost) is never taken for a backup.
     */
    bool backup_database( const ConnectionMaker &makeConnection, const std::string &dbFile )
    {
      const std::string backup = userMergeBackupPath( dbFile );
      if( backup.empty() )
        return true;

      if( SpecUtils::is_file( backup ) )
      {
        if( database_file_ok( backup ) )
        {
          std::cerr << "Keeping the existing database backup '" << backup << "'." << std::endl;
          return true;
        }

        std::cerr << "The existing database backup '" << backup << "' is incomplete; making it again." << std::endl;
        if( !SpecUtils::remove_file( backup ) )
          return false;
      }//if( there is a backup already )

      const std::string partial = backup + ".partial";
      if( SpecUtils::is_file( partial ) )
        SpecUtils::remove_file( partial );  //left by an interrupted earlier attempt

      // VACUUM INTO (SQLite 3.27+) writes a consistent copy of the database, through SQLite.
      std::string quoted;
      for( const char c : partial )
      {
        quoted += c;
        if( c == '\'' )
          quoted += '\'';
      }

      bool ok = false;
      try
      {
        std::unique_ptr<Wt::Dbo::SqlConnection> connection = makeConnection();
        connection->executeSql( "VACUUM INTO '" + quoted + "'" );
        ok = database_file_ok( partial );
        if( !ok )
          std::cerr << "The database backup '" << partial << "' is not a good copy." << std::endl;
      }catch( std::exception &e )
      {
        std::cerr << "Failed to back up the database to '" << partial << "': " << e.what() << std::endl;
      }

      if( ok )
      {
        flush_to_storage( partial );
        ok = SpecUtils::rename_file( partial, backup );
      }

      if( !ok )
      {
        if( SpecUtils::is_file( partial ) )
          SpecUtils::remove_file( partial );
        return false;
      }

      std::cerr << "Backed up the database to '" << backup << "', before merging users." << std::endl;
      return true;
    }//backup_database(...)
  }//namespace


  std::string userMergeBackupPath( const std::string &dbFile )
  {
    if( dbFile.empty() || (dbFile == ":memory:") || SpecUtils::istarts_with( dbFile, "file::memory:" ) )
      return "";

    const std::string dir = SpecUtils::parent_path( dbFile );
    const std::string name = SpecUtils::filename( dbFile );
    const size_t dot = name.rfind( '.' );
    const bool has_ext = (dot != std::string::npos) && (dot != 0);
    const std::string backup_name = (has_ext ? name.substr( 0, dot ) : name) + "_before_user_merge"
                                    + (has_ext ? name.substr( dot ) : std::string());

    return dir.empty() ? backup_name : SpecUtils::append_path( dir, backup_name );
  }//userMergeBackupPath(...)


  void backupIfUsersToMerge( const ConnectionMaker &makeConnection, const std::string &dbFile )
  {
    try
    {
      Wt::Dbo::Session session;
      session.setConnection( makeConnection() );

      int version = 0;
      {
        Wt::Dbo::Transaction transaction( session );
        version = session.query<int>( "SELECT schema_version FROM InterSpecRegistry" ).resultValue();
        transaction.commit();
      }

      if( (version > 0) && (version <= DB_SCHEMA_VERSION) && any_to_merge( device_split_users( session ) ) )
        backup_database( makeConnection, dbFile );
    }catch( std::exception & )
    {
      // A new database (no tables yet); nothing to back up.
    }
  }//backupIfUsersToMerge(...)


  size_t mergeDeviceSplitUsers( const ConnectionMaker &makeConnection, const std::string &dbFile )
  {
    // A session of our own, not echoing queries (there can be many).
    Wt::Dbo::Session session;
    session.setConnection( makeConnection() );

    const std::map<std::string,std::vector<UserRow>> groups = device_split_users( session );
    if( groups.empty() )
      return 0;

    if( any_to_merge( groups ) && !backup_database( makeConnection, dbFile ) )
    {
      std::cerr << "Not merging the per-device users, as the database could not be backed up first." << std::endl;
      return 0;
    }

    size_t num_merged = 0;
    for( const std::pair<const std::string,std::vector<UserRow>> &group : groups )
    {
      std::string names;
      for( const UserRow &user : group.second )
        names += (names.empty() ? "'" : ", '") + user.name + "'";

      try
      {
        merge_users( session, group.first, group.second );
        num_merged += group.second.size() - 1;
        std::cerr << "Merged users " << names << " into '" << group.first << "'." << std::endl;
      }catch( std::exception &e )
      {
        std::cerr << "Failed to merge users " << names << " into '" << group.first << "' (left as they were): "
                  << e.what() << std::endl;
      }
    }//for( loop over groups )

    return num_merged;
  }//mergeDeviceSplitUsers(...)


#if( BUILD_AS_UNIT_TEST_SUITE )
  void setUserMergeTestHook( std::function<void(const std::string &)> hook )
  {
    ns_userMergeTestHook = std::move( hook );
  }
#endif
#endif //#if( !BUILD_FOR_WEB_DEPLOYMENT && USE_SQLITE3_DB )


  //Sets the DB registry with the schema version
  void setDBVersion(int version, std::shared_ptr<Wt::Dbo::Session> sqlSession)
  {
    {//add version to registry
      // All in one transaction, so the registry is never left without a version (e.g., if InterSpec is killed)
      Wt::Dbo::Transaction transaction( *sqlSession );
      std::cerr<<"Initializing registry to set DB version: "<<version<<std::endl;
      executeSQL("CREATE TABLE IF NOT EXISTS InterSpecRegistry(schema_version INTEGER);", sqlSession);
      executeSQL("DELETE FROM InterSpecRegistry",sqlSession);
      sqlSession->execute("INSERT INTO InterSpecRegistry(schema_version) VALUES (?)").bind(version);
      transaction.commit();
    }//add version to registry
  } //setDBVersion(int version, std::shared_ptr<Wt::Dbo::Session> m_sqlSession)

  
}//namespace DataBaseVersionUpgrade


using namespace Wt;
using namespace std;
