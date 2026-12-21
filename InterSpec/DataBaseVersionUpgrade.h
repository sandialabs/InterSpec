#ifndef DataBaseVersionUpgrade_h
#define DataBaseVersionUpgrade_h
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
#include <memory>
#include <functional>

#include <Wt/Dbo/Dbo.h>

namespace DataBaseVersionUpgrade
{
  /** Makes a new connection to the database being upgraded. */
  typedef std::function<std::unique_ptr<Wt::Dbo::SqlConnection>()> ConnectionMaker;

  /** Brings InterSpec's database (DataBaseUtils::preferenceDatabaseFile) up to #DB_SCHEMA_VERSION; call once
   at start-up, before any session uses the database.

   On non-web builds this also merges the per-device users older versions made - "<name>_phone" and
   "<name>_tablet" - into "<name>" (see #mergeDeviceSplitUsers); it does so on every start-up that finds
   such users (normally only the first one after upgrading from schema 15 or earlier).
   */
  void checkAndUpgradeVersion();

#if( USE_SQLITE3_DB )
  /** The same as #checkAndUpgradeVersion, but for the SQLite3 database file at `sqliteFile`, using connections
   of its own (it does not use, or affect, DataBaseUtils' database).  For testing.
   */
  void checkAndUpgradeVersion( const std::string &sqliteFile );
#endif

#if( !BUILD_FOR_WEB_DEPLOYMENT && USE_SQLITE3_DB )
  /** Merges each set of users older InterSpec versions made for one person - "<name>" (desktop), and
   "<name>_phone" / "<name>_tablet" (made with that device type) - into one user named "<name>":

   - the most recently used of them is kept, with its preferences (the others' are removed), so the app carries
     on looking as the person last saw it;
   - every saved state, tag, auto-saved work, spectrum file, detector response, color theme, etc. of the
     others is moved to the kept user - except their end-of-session states, which are removed, and their
     copies of detector responses, "use this detector for" rules, and color themes the kept user already has;
     moved states get a provenance event recording the kind of device they came from;
   - usage counts and time are summed, the earliest first-access time kept, and the kept user is marked as made
     on a desktop (so it is never again taken for a per-device user).

   A set of one (e.g., the only user of a phone) is just renamed.  Before merging any set of more, the database
   file is copied to #userMergeBackupPath - checked, and flushed to storage, before it is put there; a good
   existing copy is kept.  If the copy can not be made, nothing is merged (InterSpecUser::findForLogin then keeps
   using the most recent user).  Each set is merged in its own transaction; on any error that set is left as it
   was.

   Not compiled for web deployments, which keep their per-device users (and the names they log in with).
   Returns the number of users merged away.
   */
  size_t mergeDeviceSplitUsers( const ConnectionMaker &makeConnection, const std::string &dbFile );

  /** Where the database is copied to before users are first merged, e.g.,
   "InterSpecUserData_before_user_merge.db" for "InterSpecUserData.db"; empty for an in-memory database.
   */
  std::string userMergeBackupPath( const std::string &dbFile );

#if( BUILD_AS_UNIT_TEST_SUITE )
  /** Called with the merged-into user name just before each set of users is committed; throwing from it
   makes that merge roll back.  For testing failures; pass an empty function to clear.
   */
  void setUserMergeTestHook( std::function<void(const std::string &)> hook );
#endif
#endif //#if( !BUILD_FOR_WEB_DEPLOYMENT && USE_SQLITE3_DB )

  void executeSQL( const std::string &sql,
                   std::shared_ptr<Wt::Dbo::Session> session);
  
  void setDBVersion( int version,
                     std::shared_ptr<Wt::Dbo::Session> session );
   
  std::shared_ptr<Wt::Dbo::Session> getSession( const ConnectionMaker &makeConnection );
}//namespace DataBaseVersionUpgrade

#endif
