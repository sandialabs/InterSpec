#ifndef InterSpecUser_h
#define InterSpecUser_h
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

#include <chrono>
#include <string>
#include <vector>
#include <utility>

#include <Wt/WAny.h>
#include <boost/date_time.hpp>

#include <Wt/Dbo/Dbo.h>
//#include <Wt/Dbo/weak_ptr.h>  //usable with Wt 3.3.1, but not currently using
#include <Wt/Dbo/SqlTraits.h>
#include <Wt/Dbo/collection.h>
#include <Wt/Dbo/WtSqlTraits.h>

// Wt 4 removed built-in Dbo sql_value_traits for boost::posix_time types.
// Wt4_TODO: Migrate time fields to std::chrono and remove these traits.
namespace Wt { namespace Dbo {
template<>
struct sql_value_traits<boost::posix_time::ptime, void>
{
  static const bool specialized = true;
  static std::string type( SqlConnection *conn, int size );
  static void bind( const boost::posix_time::ptime &v, SqlStatement *statement, int column, int size );
  static bool read( boost::posix_time::ptime &v, SqlStatement *statement, int column, int size );
};
template<>
struct sql_value_traits<boost::posix_time::time_duration, void>
{
  static const bool specialized = true;
  static std::string type( SqlConnection *conn, int size );
  static void bind( const boost::posix_time::time_duration &v, SqlStatement *statement, int column, int size );
  static bool read( boost::posix_time::time_duration &v, SqlStatement *statement, int column, int size );
};
} } // namespace Wt::Dbo

class SpecMeas;
class InterSpec;
struct UserState;
struct UseDrfPref;
class UserFileInDb;
class ColorThemeInfo;
class UserFileInDbData;
struct ShieldingSourceModel;

namespace DataBaseUtils{ class DbSession; }

class DataStr : public std::vector<unsigned char>{ public: };
typedef DataStr FileData_t;

class UserOption;
class InterSpecUser;


/** This database tracks user preferences, use statistics, files opened, and explicitly saved states.
 
 Even though InterSpec is primarily a single user "native" (e.g., local only - no internet) application on
 Windows/Linux/macOS/iOS/Android, it can still be a web-application, that could have multiple users,
 so this database design accommodates that.  The database uses the `Wt::Dbo` ORM framework
 to interact with the database.
 
 Tracking user stats and preferences is pretty straight-forward via the `InterSpecUser` and
 `UserOption` structs.
 
 Tracking user-saved states, and files users opened but didn't explicitly save, uses the following model:
 - The user can explicitly save state (via "Store As..." menu item).  This saves the opened foreground,
 background, and secondary spectrum, as well as any of their fit peaks, the Activity/Shielding source
 model, energy calibration, and Rel. Eff. tool states.  It also stores displayed sample numbers, current
 user options, spectrum energy range and some other things.  The user gets to name the state, and add a
 description.  The user may also choose to save other spectrum files that are open, but not displayed
 (`UserState::otherFiles`); loading the state brings these back into memory, without displaying them.
 - The app is then "connected" to that state: every file of the state (foreground, background, secondary,
 and other files) holds the state's id (`SpecMeas::dbStateId()`), regardless of which of its samples are
 displayed.  Whenever one of these files is the foreground, the app is connected; if the user switches to
 another foreground file, and later back to one of the state's files, they are again connected.
 - The files of the connected state are those open files holding its id; saving the state, or any of its
 children (tag, auto-saved work, end-of-session), saves the displayed files plus the state's other open files.
 A file of the state that the user removed from the file manager is no longer part of it, once the state is
 next stored; a file of the state that isnt open for any other reason (e.g., it failed to load) keeps its
 stored copy.
 - While connected, the user can save over the state (via the "Store" menu item), which updates the
 stored state in the database to current values (including the currently displayed sample numbers).
 - While connected, users can also create a "tag" state, which creates a immutable tag in the database,
 that wont be modified.  If the user loads a tag state, makes changes, and saves them, it will save the
 overall (parent) state, and the tag will not be modified.  When user looks to open previous stored states,
 the tagged states will be listed under the parent state.
 - While connected, the user can also create a whole new saved state (via "Store As..." menu item) that
 will be totally independent of the original; the app is then connected to the new state.
 - Every state exclusively owns the `UserFileInDb` rows it references; only saving that state writes to
 them, and only removing that state deletes them (see `UserFileInDb::isOwnedByState`).
 - If connected, and additional changes have been made, and the user changes foreground file, loads
 another state, or ends their session, then a `UserState::UserStateType::kUserStateAutoSavedWork`
 child state is saved (replacing any previous one), that the user can pick back up from, if they choose.
 Explicitly storing the state removes this auto-saved child, so an auto-saved child is always newer than
 its parent state.
 - If not connected, and the user changes foreground, or ends a session, the spectrum files will be updated
 in the database (as rows not part of any state), to include their current changes (if the
 "AutoSaveSpectraToDb" user preference is true).
 - If user loads a spectrum file, the database is checked to see if it is part of a user-saved state, or a spectrum
 file that was loaded previously, but not explicitly saved.  If found, it will be presented to user to pick up from
 where they left off.
 - Loading a state never modifies the database.  Loading a child state (tag, auto-saved work, or
 end-of-session) shows its contents, but connects to its top-level user-saved parent state.
 - When a users session is over, and if the "AutoSaveSpectraToDb" user preference is true, a
 `UserState::UserStateType::kEndOfSessionTemp` state is saved - which will either not a have a
 parent if not connected to a user-saved state, or will have the connected user saved state as a parent.
 This state will be auto-loaded next-time the user starts the app.
 */


//The database this InterSpec is using; if higher than database registry, will
//  automatically update tables at next execution
//  See DataBaseVersionUpgrade.cpp/.h
#define DB_SCHEMA_VERSION 16


namespace Wt
{
  class WSpinBox;
  class WCheckBox;
  class WRadioButton;
  class WApplication;
  class WDoubleSpinBox;
  
  namespace Dbo
  {
    //Remove optimistic concurrency for UserOption and InterSpecUser classes
    //  to avoid "Stale object" exceptions when the same user has multiple
    //  sessions of the app open.  A related issue not dealt with is that
    //  one session will overwrite whats saved in another one, and stuff wont be
    //  propagated between them
    template<>
    struct dbo_traits<UserOption> : public dbo_default_traits
    {
      static const char *versionField() { return 0; }
    };
  
    template<>
    struct dbo_traits<InterSpecUser> : public dbo_default_traits
    {
      static const char *versionField() { return 0; }
    };
    
    //Specialize for OnoeToOne mapping between UserFileInDb and UserFileInDbData
    //  Note we are not removing optimistic concurrency from these classes,
    //  so you should be ready to catch the Wt::Dbo::StaleObjectException
    //  when saving to the database
    template<>
    struct dbo_traits<UserFileInDbData> : public dbo_default_traits
    {
      typedef ptr<UserFileInDb> IdType;
      static IdType invalidId() { return ptr<UserFileInDb>(); }
      static const char *surrogateIdField() { return 0; }
    };
    
    //We have to specialize sql_value_traits<FileData_t, void> so that for MySQL
    //  not just a BLOB will be used, but a MEDIUMBLOB (a pain!)
    template<>
    struct sql_value_traits<FileData_t, void>
    {
      static const bool specialized = true;
      static const char *type(SqlConnection *conn, int size);
      static void bind(const FileData_t& v,
                       SqlStatement *statement, int column, int size);
      static bool read(FileData_t& v, SqlStatement *statement,
                       int column, int size);
    };
    
    //specialize UserFileInDb to be indexed off of "UUID" and "Filename" as well
  }//namespace Dbo
}//namespace Wt


/** Converts from std::chrono to boost ptime.
 
 A (temporary?) function to help smooth converting the code from using boost::posix_time to
 std::chrono.
 */
boost::posix_time::ptime to_ptime( const std::chrono::system_clock::time_point &rhs );


/** Converts from boost ptime to std::chrono.
 
 A (temporary?) function to help smooth converting the code from using boost::posix_time to
 std::chrono.
 */
std::chrono::system_clock::time_point to_time_point( const boost::posix_time::ptime &rhs );


//mapDbClasses(...) Maps the database classes to Dbo::Session
void mapDbClasses( Wt::Dbo::Session *session );


class UserOption
{
public:
  enum DataType{ String, Decimal, Integer, Boolean };

  //Note, SQLite does not impose any length restrictions on string fields,
  // even if they are declared with something like VARCHAR(255).
  static const size_t sm_max_name_str_len = 30;
  static const size_t sm_max_value_str_len = 4096;
  
  Wt::Dbo::ptr<InterSpecUser> m_user;
  
  DataType m_type;
  std::string m_name;
  std::string m_value;
  
  //value(): throws runtime_error if m_name or m_value is empty;
  Wt::cpp17::any value() const;
  
  template<class Action>
  void persist( Action &a )
  {
    Wt::Dbo::field( a, m_name, "name", sm_max_name_str_len );
    Wt::Dbo::field( a, m_value, "value", sm_max_value_str_len );
    Wt::Dbo::field( a, m_type, "type" );
    Wt::Dbo::belongsTo( a, m_user, "InterSpecUser", Wt::Dbo::OnDeleteCascade );
  }//void persist( Action &a )
};//class UserOption


/** The kind of device a session is on (from InterSpecApp::isPhone / isTablet).

 At namespace scope (rather than in InterSpecUser), with a fixed underlying type, so other headers can declare
 it (`enum class InterSpecDeviceType : int;`) without including this one.  The values are stored in the
 database (InterSpecUser's "deviceType" column), so must not change.
 */
enum class InterSpecDeviceType : int
{
  Desktop = 0,
  Phone = 1,
  Tablet = 2
};


/** The user information in the database.
 
 This stores preferences, saved states, previously opened spectra, and use statistics.
 This struct should be treated as a view into the database, not a persistent object in memory; that is,
 the `InterSpec::m_user` Wt::Dbo::ptr may change where it points in memory when things are
 refreshed from the database.  Because of this, we cant store any information in this class, that isnt
 backed by the database.
 */
class InterSpecUser
{
  //Right now access to the InterSpecUser class should only be done from the
  //  the main gui thread or when you have a active DataBaseUtils::DbTransaction
  //  in order to avoid potential multithreading issue.
public:
  using DeviceType = InterSpecDeviceType;

  /** The file name of the default preferences XML file.  File name is relative
      to InterSpec::dataDirectory(), and has a default value of
      "default_preferences.xml".
   */
  static const std::string sm_defaultPreferenceFile;
  
public:
  //InterSpecUser(): default constructor necessary for Wt::Dbo to be able to
  //  construct InterSpecUser objects to later call persist(...) on to read
  //  from the database.  The conseuence of this is if the userName() of a
  //  InterSpecUser object is empty, it is an invalid object.
  InterSpecUser();
  
  //InterSpecUser(): constructor for a new user.  No preferences will be
  //  associated for this user.
  InterSpecUser( const std::string &username, DeviceType type );

  /** The user to use for `userName`: before database schema 16, InterSpec gave phones and tablets their
   own user ("<userName>_phone", "<userName>_tablet"); the database upgrade merges those
   into "<userName>" on non-web builds (see DataBaseVersionUpgrade), but if that has not happened (e.g.,
   it failed), this returns the most recently used of them, so the user carries on where they were.
   Returns a null pointer if there is no such user.  Must be called within a transaction.
   */
  static Wt::Dbo::ptr<InterSpecUser> findForLogin( Wt::Dbo::Session &session, const std::string &userName );
  
  const std::string &userName() const;
  
  /** The device the user was made on, on web deployments; on other builds Desktop since schema 16, as a user
   is for every device.  Only used to recognize the per-device users older versions made.
   */
  DeviceType deviceType() const;
  
  /** The number of new InterSpec sessions that has been created for this user. */
  int accessCount() const;
  
  /** Approximate total amount of time user has actively used the app before the current session.
   
   Counts time between user generated events in the app, but only if less than 5 minutes between interactions.
   See #InterSpecApp::notify for implementation of when time is added.
   
   This value is only incremented #InterSpecApp::prepareForEndOfSession, so it does not include time from the current session.
   */
  std::chrono::steady_clock::time_point::duration totalTimeInApp() const;
  
  /** Approximate number of spectrum files opened.
   
   The count is only incremented if #SpecMeasManager::checkIfPreviouslyOpened is called after opening a file, which is only
   called some of the time from #SpecMeasManager::displayFile, specifically I think only when files are opened from the
   filesystem.
   */
  int numSpectraFilesOpened() const;
  
  /** The UTC time when this user was first created in the database. */
  std::chrono::system_clock::time_point firstAccessUTC() const;
  
  
  //startingNewSession(): increments access counts, and updates previous and
  //  current timestamps.  Should be called at the begining of a new InterSpec.
  //  Should only be called from within an active transaction.
  void startingNewSession();
 
  //addUsageTimeDuration(): add a access time duration.
  //  Should only be called from within an active transaction.
  void addUsageTimeDuration( const std::chrono::steady_clock::time_point::duration &duration );
 
  //incrementSpectraFileOpened(): increments m_spectraFilesOpened, and is
  //  intended to be called whenever a new spectrum file is opened.
  //  Should only be called from within an active transaction.
  //  Currently only called from SpecMeasManager::checkIfPreviouslyOpened(...)
  //  (e.g. when a user selects to display a new file)
  void incrementSpectraFileOpened();
  
  //userFiles(): useful to a users previously saved files
  const Wt::Dbo::collection< Wt::Dbo::ptr<UserFileInDb> > &userFiles() const;
  
  template<class Action>
  void persist( Action &a )
  {
    Wt::Dbo::field( a, m_userName, "userName" );
    Wt::Dbo::field( a, m_deviceType, "deviceType" );
    Wt::Dbo::field( a, m_accessCount, "accessCount" );
    Wt::Dbo::field( a, m_spectraFilesOpened, "spectraFilesOpened" );
    Wt::Dbo::field( a, m_firstAccessUTC, "firstAccessUTC" );
    Wt::Dbo::field( a, m_previousAccessUTC, "previousAccessUTC" );
    Wt::Dbo::field( a, m_currentAccessStartUTC, "currentAccessStartUTC" );
    Wt::Dbo::field( a, m_totalTimeInApp, "totalTimeInApp" );  //shows up as milliseconds in the sqlite3 database it looks like.
    
    Wt::Dbo::hasMany( a, m_userFiles, Wt::Dbo::ManyToOne, "InterSpecUser" );
    Wt::Dbo::hasMany( a, m_dbPreferences, Wt::Dbo::ManyToOne, "InterSpecUser" );
    Wt::Dbo::hasMany( a, m_shieldSrcModels, Wt::Dbo::ManyToOne,"InterSpecUser");
    Wt::Dbo::hasMany( a, m_colorThemes, Wt::Dbo::ManyToOne,"InterSpecUser");
    Wt::Dbo::hasMany( a, m_drfPref, Wt::Dbo::ManyToOne,"InterSpecUser");
  }//void persist( Action &a )
  
  std::chrono::system_clock::time_point currentAccessStartUTC() const;
  
  const Wt::Dbo::collection< Wt::Dbo::ptr<UserOption> > &preferences() const;
  const Wt::Dbo::collection< Wt::Dbo::ptr<ShieldingSourceModel> > &shieldSrcModels() const;
  //
  //const Wt::Dbo::collection< Wt::Dbo::ptr<UserState> > &userStates() const;
  const Wt::Dbo::collection< Wt::Dbo::ptr<ColorThemeInfo> >   &colorThemes() const;
  const Wt::Dbo::collection< Wt::Dbo::ptr<UseDrfPref> > &drfPrefs() const;
  
protected:
  void incrementAccessCount();
  void setCurrentAccessTime( const std::chrono::system_clock::time_point &utcTime );
  void setPreviousAccessTime( const std::chrono::system_clock::time_point &utcTime );
  
    
  std::string m_userName;
  int m_deviceType;  //an InterSpecDeviceType, as stored in the database
  int m_accessCount;
  int m_spectraFilesOpened;
  boost::posix_time::ptime m_firstAccessUTC;
  boost::posix_time::ptime m_previousAccessUTC;
  boost::posix_time::ptime m_currentAccessStartUTC;
  boost::posix_time::time_duration m_totalTimeInApp;
  
  
  Wt::Dbo::collection< Wt::Dbo::ptr<UserFileInDb> >         m_userFiles;
  Wt::Dbo::collection< Wt::Dbo::ptr<UserOption> >           m_dbPreferences;
  Wt::Dbo::collection< Wt::Dbo::ptr<ShieldingSourceModel> > m_shieldSrcModels;
  Wt::Dbo::collection< Wt::Dbo::ptr<ColorThemeInfo> >       m_colorThemes;
  
  /** TODO: (20241029) `m_userStates` doesnt appear to actually contain anything - I think a Wt::Dbo::hasMany(...) line needs to be added into the persist function*/
  //Wt::Dbo::collection< Wt::Dbo::ptr<UserState> >            m_userStates;

  Wt::Dbo::collection< Wt::Dbo::ptr<UseDrfPref> >           m_drfPref;
  
//  Wt::Dbo::collection< Wt::Dbo::ptr<DbUserState::Spectrum> > m_spectrums;
  
  friend class InterSpec;
};//struct InterSpecUser


//We will separate UserFileInDb and UserFileInDbData classes to maybye speed
//  up the queries so the spectrum data wont be loaded during searches
class UserFileInDb
{
public:
  //sm_maxFileSizeBytes: maximum size of spectrum file we'll save to the
  //  database.  Dictated by MySQL medium blob size (a choice in
  //  sql_value_traits<FileData_t>).
  const static size_t sm_maxFileSizeBytes = 16777215;
  const static int sm_maxUuidLength = 40;
  const static int sm_maxSessionIdLength = 32;

  /** The `sessionID` given to a spectrum file imported from a package as one that is not part of a saved
   state (see UserStatePackage), instead of an app sessions id (which never has a '-').  Such a row holds
   work brought in from elsewhere, so it is only written when it is the row the user opened: it is never
   picked as a files stand-alone entry to write to, when work on a saved states copy of that file is saved
   (see SpectraFileHeader::writableDbEntry).
   */
  static const char * const sm_importedSessionId;

public:
  UserFileInDb();
  
  Wt::Dbo::ptr<InterSpecUser> user;

  /** The state this row is one of the "other" files of: a file that was open, but not displayed, when the
   state was saved (see `UserState::otherFiles`).  Null for every other row, including a states displayed
   foreground/background/secondary files, which the state refers to by id.
   */
  Wt::Dbo::ptr<UserState> otherFileOfState;

  std::string uuid;
  std::string filename;
  std::string description;
  
  // TODO: as of 20250227, `SpectraFileHeader->m_riidSummary` doesnt get saved to the database - we should add this.
  
  bool userHasModified;
  Wt::WDateTime uploadTime;
  Wt::WDateTime serializeTime;
  std::string sessionID;
  
  int numSamples;
  bool isPassthrough;
  double totalLiveTime;
  double totalRealTime;
  double totalGammaCounts;
  double totalNeutronCounts;
  int numDetectors;
  bool hasNeutronDetector;
  Wt::WDateTime measurementsStartTime;
  
  bool isPartOfSaveState;
  
  Wt::Dbo::ptr<UserFileInDb> snapshotParent;
  Wt::Dbo::collection< Wt::Dbo::ptr<UserFileInDb> > snapshots;
  
  Wt::Dbo::collection< Wt::Dbo::ptr<UserFileInDbData> > filedata;
//Could use below instead of collection with newer Wt
//  Wt::Dbo::weak_ptr<UserFileInDbData> filedata;
  
  Wt::Dbo::collection<Wt::Dbo::ptr<ShieldingSourceModel> > modelsUsedWith;
  
  /** Returns the number of `UserState` rows, other than `excludeStateId`, whose foreground, background,
   secondary foreground, or one of whose other (not displayed) files, is the `UserFileInDb` with id `fileId`.

   Must be called within an active transaction.
   */
  static size_t numStatesUsingFile( Wt::Dbo::Session &session,
                                    const long long int fileId,
                                    const long long int excludeStateId = -1 );

  /** Returns true if `file` belongs to a saved state (i.e., it is marked `isPartOfSaveState`, has a
   `snapshotParent`, is the `snapshotParent` of other rows, or is referenced by any `UserState`).

   Only saving that state may write to such a row, and only removing that state may delete it; the generic
   spectrum-file auto-saving (#SpectraFileHeader::saveToDatabase) must never modify or delete it.

   Must be called within an active transaction.
   */
  static bool isOwnedByState( const Wt::Dbo::ptr<UserFileInDb> &file, Wt::Dbo::Session &session );

  /** Fills out the descriptive fields of this entry from `meas` (UUID, filename, sample and detector info,
   live/real time, counts, start time), and marks it as being part of a saved state.

   Leaves `uploadTime` alone if it is already valid.
   */
  void setInfoForSaveState( const SpecMeas &meas,
                            const Wt::Dbo::ptr<InterSpecUser> &owner,
                            const std::string &sessionId );

  
  template<class Action>
  void persist( Action &a )
  {
    Wt::Dbo::belongsTo( a, user, "InterSpecUser", Wt::Dbo::OnDeleteCascade );
    
    Wt::Dbo::belongsTo( a, snapshotParent, "SnapshotParent", Wt::Dbo::OnDeleteCascade );
    Wt::Dbo::hasMany( a, snapshots, Wt::Dbo::ManyToOne, "SnapshotParent" );

    // Added in DB_SCHEMA_VERSION 16
    Wt::Dbo::belongsTo( a, otherFileOfState, "OtherFileOfState", Wt::Dbo::OnDeleteCascade );

    Wt::Dbo::hasMany( a, filedata, Wt::Dbo::ManyToOne, "UserFileInDb" );
//    Wt::Dbo::hasOne( a, filedata, "UserFileInDb" );
    Wt::Dbo::hasMany( a, modelsUsedWith,
                      Wt::Dbo::ManyToMany, "shielding_source_model" );
    
    Wt::Dbo::field( a, uploadTime,      "UploadTime" );
    Wt::Dbo::field( a, uuid,            "UUID", sm_maxUuidLength );
    Wt::Dbo::field( a, filename,        "Filename" );
    Wt::Dbo::field( a, description,     "Description" );
    bool vestigual = false;
    Wt::Dbo::field( a, vestigual,  "WriteProtected" );
    Wt::Dbo::field( a, userHasModified, "UserHasModified" );
    Wt::Dbo::field( a, sessionID,       "SessionID", sm_maxSessionIdLength );
    
    Wt::Dbo::field( a, numSamples,            "NumSamples" );
    Wt::Dbo::field( a, isPassthrough,         "IsPassthrough" );
    Wt::Dbo::field( a, totalLiveTime,         "TotalLiveTime" );
    Wt::Dbo::field( a, totalRealTime,         "TotalRealTime" );
    Wt::Dbo::field( a, totalGammaCounts,      "TotalGammaCounts" );
    Wt::Dbo::field( a, totalNeutronCounts,    "TotalNeutronCounts" );
    Wt::Dbo::field( a, numDetectors,          "NumDetectors" );
    Wt::Dbo::field( a, hasNeutronDetector,    "HasNeutronDetector" );
    Wt::Dbo::field( a, measurementsStartTime, "MeasurementsStartTime" );
    Wt::Dbo::field( a, isPartOfSaveState,     "IsPartOfSaveState" );
    
    
    if( a.getsValue() )
    {
      serializeTime = Wt::WDateTime::currentDateTime();
      Wt::Dbo::field( a, serializeTime, "SerializeTime" );
    }//if( saving to DB )
    
    if( a.setsValue() || a.isSchema() )
    {
      Wt::Dbo::field( a, serializeTime, "SerializeTime" );
    }//if( reading from DB )
  }//void persist( Action &a )
};//class UserFileInDb


#if( HAS_ZLIB_SUPPORT && !IOS && !ANDROID )
//Some example compression ratios for boost binary files:
//  compressed: 367780 bytes  vs 659168   bytes; savings: 44% (Ba133 example file)
//  compressed: 4051514 bytes vs 70129153 bytes; savings: 94% (passthrough example file)
//  compressed: 4817 bytes    vs 7775     bytes; savings: 38% (1024 channel file)
//  compressed: 130361 bytes  vs 197899   bytes; savings: 34% ("2011_11_07_15_31_130 - airplane at altitude.SPE")
//  compressed: 65806 bytes   vs 99409    bytes; savings: 34% ("Alphas on Boron.Chn")
//  compressed: 94017 bytes   vs 198993   bytes; savings: 53% ("detector problem at 548.spc")
//  compressed: 66315 bytes   vs 99429    bytes; savings: 33% ("fertilizer_TexasA&M.chn")
//I have not yet looked at how much, or if, time the compressing saves when
//  placing into or reading from the database

//ALLOW_SAVE_TO_DB_COMPRESSION: use gzip compression to save to database.
//  Could probably allow for iOS and Android, but I havent tested this...
#define ALLOW_SAVE_TO_DB_COMPRESSION 0

#endif //HAS_ZLIB_SUPPORT

 
class FileToLargeForDbException : public std::exception
{
public:
  // Note: declared before `m_msg`, so they are initialized before it (it is made from them).
  const size_t m_saveSize, m_limit;

  /** The name of the file that was too large; may be empty. */
  const std::string m_filename;

  const std::string m_msg;

  FileToLargeForDbException( const size_t saveSize, const size_t limit,
                             const std::string &filename = std::string() );

  virtual const char* what() const noexcept
  {
    return m_msg.c_str();
  }
  
  /** Performs localization of the error message, at this point, not when it was thrown. */
  Wt::WString message() const;
};//class FileToLargeForDbException

class UserFileInDbData
{
public:
  enum SerializedFileFormat
  {
    k2012N42
  };//enum SerializedFileFormat
  
  const static SerializedFileFormat sm_defaultSerializationFormat;
  
public:
  UserFileInDbData();
  Wt::Dbo::ptr<UserFileInDb> fileInfo;
  
  //gzipCompressed: only set true when writing if ALLOW_SAVE_TO_DB_COMPRESSION
  //  has been set.
  bool gzipCompressed;
  
  //So we can choose to save files to the datbase in something besides native
  //  binary format
  SerializedFileFormat fileFormat;
  
  //fileData: the actual data of the serialized SpecMeas object, may be
  //  compressed.
  FileData_t fileData;
  
  //setFileData(...): serializes spectrumFile to fileData as a binary native
  //  file format.
  //  Will throw FileToLargeForDbException if serialization is larger than
  //  UserFileInDb::sm_maxFileSizeBytes.
  //  Will throw runtime_error if any other issues.
  void setFileData( std::shared_ptr<const SpecMeas> spectrumFile,
                    const SerializedFileFormat format );

  //setFileData(...): same as other setFileData(...) function, but instead
  //  sets the data from a file on the filesystem.  Will throw if the file
  //  reading fails for any reason.
  void setFileData( const std::string &path,
                    const SerializedFileFormat format );
  
  //decodeSpectrum(): de-serializes data currently in fileData.
  //  Will throw if de-serialization fails, otherwise will always return
  //  a valid SpecMeas object.
  std::shared_ptr<SpecMeas> decodeSpectrum() const;
  
  template<class Action>
  void persist( Action &a )
  {
    Wt::Dbo::id( a, fileInfo, "UserFileInDb", Wt::Dbo::OnDeleteCascade );
    Wt::Dbo::field( a, gzipCompressed, "gzipCompressed" );
    Wt::Dbo::field( a, fileFormat, "FileFormat" );
    Wt::Dbo::field( a, fileData, "FileData" );
  }//void persist( Action &a )
};//class UserFileInDbData


class ColorThemeInfo
{
  /** The current user color theme is determined by a (int) user preference,
      "ColorThemeIndex", which holds the index of of the of the entry in this
      table to use.  The 'InterSpecUser_id' must also match current user.
   */
public:
  Wt::Dbo::ptr<InterSpecUser> user;
  
  Wt::WString theme_name;
  Wt::WString theme_description;
  
  Wt::WDateTime creation_time;
  Wt::WDateTime modified_time;
  
  /** The JSON representation of the ColorTheme class. */
  std::string json_data;
  
  template<class Action>
  void persist( Action &a )
  {
    Wt::Dbo::belongsTo( a, user, "InterSpecUser", Wt::Dbo::OnDeleteCascade );
    Wt::Dbo::field( a, theme_name, "ThemeName" );
    Wt::Dbo::field( a, theme_description, "ThemeDescription" );
    
    //For some reason on Anddroid I've gotten an exception before - I guess the
    //  timestamps arent that important so we'll just live with it.
    try{
      Wt::Dbo::field( a, creation_time, "CreationTime" );
    }catch(...){
      std::cerr << "Caught exception getting ColorThemeInfo creation time from database" << std::endl;
    }
    try{
      Wt::Dbo::field( a, modified_time, "ModifiedTime" );
    }catch(...){
      std::cerr << "Caught exception getting ColorThemeInfo modified time from database" << std::endl;
    }
    
    Wt::Dbo::field( a, json_data, "JsonData" );
  }//void persist( Action &a )
};//class ColorThemeInfo


struct ShieldingSourceModel
{
  ShieldingSourceModel()
  {}
  
  Wt::Dbo::ptr<InterSpecUser> user;
  Wt::WString name;
  Wt::WString description;
    
  Wt::WDateTime creationTime;
  Wt::WDateTime serializeTime;

  Wt::Dbo::collection<Wt::Dbo::ptr<UserFileInDb> > filesUsedWith;
  
  std::string xmlData;
  
  void shallowEquals( const ShieldingSourceModel &rhs );
  
  template<class Action>
  void persist( Action &a )
  {
    Wt::Dbo::belongsTo( a, user, "InterSpecUser", Wt::Dbo::OnDeleteCascade );
    Wt::Dbo::hasMany( a, filesUsedWith,
                      Wt::Dbo::ManyToMany, "shielding_source_model" );
  
    Wt::Dbo::field( a, name, "Name", 255 );
    Wt::Dbo::field( a, description, "Description", 511 );
    
    bool vestigual = false;
    Wt::Dbo::field( a, vestigual, "WriteProtected" );
    
    Wt::Dbo::field( a, creationTime, "CreationTime" );
    Wt::Dbo::field( a, serializeTime, "SerializeTime" );
    Wt::Dbo::field( a, xmlData, "XmlData" );
  }//void persist( Action &a )
};//struct ShieldingSourceModel


/**
 A struct to roughly handle saving the users state to the database, and allow restoring the state.

 Design decision: all variables are left to be public variables since nothing significant would be
 gained by making them private, and doing so would add a  lot of boilerplate code.
 */
struct UserState
{
  enum UserStateType
  {
    /** A session automatically saved at the end of a session, or by the "Store EoS" menu item in development builds.
     This state will be deleted at the next end-of-session (i.e., when user quits app, or cleanup when tab is closed happens).
     
     Note that the states `UserState::snapshotTagParent` field may point to a user-saved state, or if the current
     foreground isnt part of a user-saved-state, then it will be nullptr.
     */
    kEndOfSessionTemp,
    
    /** The user saved this state, through the "Store", or "Store As..." menu items. */
    kUserSaved,
    
    /** No longer used - but needs be kept around to keep values the same as before. */
    kForTest,
    
    kUndefinedStateType,
    
    /** State automatically saved, when connected to a user-saved state with unsaved changes, and the user
     loads a different foreground file, loads a different state, or exits.
     It is treated kinda as a tag - e.g., `UserState::snapshotTagParent` will point back to the original
     user-saved state - but there is at most one of these per user-saved state: it is replaced the next time
     work is auto-saved, and removed when the user explicitly stores the parent state.
     */
    kUserStateAutoSavedWork
  };//enum UserStateType
  
  enum CurrentTab
  {
    kPeakInfo,
    kGammaLines,
    kCalibration,
    kIsotopeSearch,
    kFileTab,
#if( USE_TERMINAL_WIDGET )
    kTerminalTab,
#endif
#if( USE_REL_ACT_TOOL )
    kRelActManualTab,
#endif
#if( USE_LLM_INTERFACE )
    kLlmAssistantTab,
#endif
    kNoTabs
  };//enum CurrentTab

  enum FeatureMarkers
  {
    kEscapePeaks = 0x1,
    kCompPeak    = 0x2,
    kComptonEdge = 0x4,
    kSumPeak     = 0x8
  };//enum FeatureMarkers
  
  enum ShowingWindows
  {
    kEnergyCalibration = 0x1,
    kDrfSelectSelect = 0x2
    //etc..
  };//enum ShowingWindows
  
  enum SpectrumSubtractMode
  {
    kNoSpectrumSubtract,
    kBackgorundSubtract,
    kContinuumSubtract
  };//enum SpectrumSubtractMode
  
  enum ShownDisplayFeatures
  {
    kDockedWindows          = 0x1,
    kLogSpectrumCounts      = 0x2,
    kVerticalGridLines      = 0x4,
    kHorizontalGridLines    = 0x8,
    kSpectrumLegend         = 0x10,
    kTimeSeriesLegend       = 0x20,
    kShowingShieldSourceFit = 0x40,
    kShowingEnergySearch    = 0x80
#if( USE_TERMINAL_WIDGET )
  , kShowingTerminalWidget  = 0x0100
#endif
#if( USE_REL_ACT_TOOL )
  , kShowingRelActManual    = 0x0200
  , kShowingRelActAuto      = 0x0400
#endif
  , kShowingMultimedia      = 0x000800
  , kShowingGammaXsTool     = 0x001000
  , kShowingDoseCalcTool    = 0x002000
  , kShowing1OverR2Tool     = 0x004000
  , kShowingUnitConvertTool = 0x008000
  , kShowingNucDecayInfo    = 0x010000
  , kShowingEnergyRangeSum  = 0x020000
  , kShowingFluxTool        = 0x040000
#if( USE_DETECTION_LIMIT_TOOL )
  , kShowingDetectionSens   = 0x080000
  , kShowingSimpleMda       = 0x100000
#endif //USE_DETECTION_LIMIT_TOOL
#if( USE_LLM_INTERFACE )
  , kShowingLlmAssistant    = 0x200000
#endif //USE_LLM_INTERFACE
  , kShowingDecayBatch      = 0x400000
  };//enum ShownDisplayFeatures
  
  //UserState(): default constructor, initializes values to reasonable defaults
  UserState();
  
  /** A state may hold at most this many other (not displayed) files (see #otherFiles) - or rather, at most
   `3 + sm_maxOtherFiles` files in all, counting its displayed ones.
   */
  static constexpr size_t sm_maxOtherFiles = 100;

  /** Removes a state, and all of its tags and associated files (including its other files), from the
   database.

   Files that are (erroneously) also referenced by another state are not removed.

   Throws exception on error.
   */
  static void removeFromDatabase( Wt::Dbo::ptr<UserState> state,
                                 DataBaseUtils::DbSession &session );

  /** Appends an event to a `provenance` value (a JSON array of objects): `{"event": event, "utc": <now>,
   <details>...}`.  A `provenance` that is not a JSON array is kept, as the "previous" value of the event.
   */
  static void addProvenanceEvent( std::string &provenance, const std::string &event,
                                  const std::vector<std::pair<std::string,std::string>> &details );
  
  Wt::Dbo::ptr<InterSpecUser> user;
    
  Wt::Dbo::ptr<UserState> snapshotTagParent;
  Wt::Dbo::collection< Wt::Dbo::ptr<UserState> > snapshotTags;
    
  UserStateType stateType;
  
  Wt::WDateTime creationTime;
  Wt::WDateTime serializeTime;
  
  Wt::WString name;
  Wt::WString description;
  
  //The following indices should probably be converted over to being proper
  //  pointers/collections (or maybe Dbo::weak_ptr), so as to not run into
  //  issues with Wt::Dbo optimizations (e.g. indices not normally assigned
  //  until last recursive Transaction is committed).
  int foregroundId;
  int backgroundId;
  int secondForegroundId;
  int shieldSourceModelId;

  /** Never written, or used; the other files of a state are #otherFiles.  Still mapped to the database, as
   the (not null) column exists in all databases.
   */
  std::string otherSpectraCsvIds;

  /** The spectrum files that were open, but not displayed, when the state was saved; loading the state puts
   them back into memory (but does not display them).  Each belongs to only this state (see
   `UserFileInDb::otherFileOfState`).  Added in DB_SCHEMA_VERSION 16.
   */
  Wt::Dbo::collection< Wt::Dbo::ptr<UserFileInDb> > otherFiles;

  std::string foregroundSampleNumsCsvIds;
  std::string secondForegroundSampleNumsCsvIds;
  std::string backgroundSampleNumsCsvIds;
  std::string showingDetectorNumbersCsv;
  
  double energyAxisMinimum, energyAxisMaximum;
  double countsAxisMinimum, countsAxisMaximum;
  
  // TODO: should add time chart limits here - if showing
  
  /** deprecated */
  int displayBinFactor;
  
  int shownDisplayFeatures;  //bitwise or of ShownDisplayFeatures
  
  SpectrumSubtractMode backgroundSubMode;
  CurrentTab currentTab;
  std::string gammaLinesXml;
  std::string isotopeSearchEnergiesXml;
  
  std::string gammaXsToolUri;
  std::string doseCalcToolUri;
  std::string oneOverR2ToolUri;
  std::string unitsConverterToolUri;
  std::string nucDecayInfoUri;
  std::string energyRangeSumUri;
  std::string fluxToolUri;
  std::string detectionSensitivityToolUri;
  std::string simpleMdaUri;
  std::string decayBatchUri;

  int showingMarkers;        //bitwise or of FeatureMarkers (not implemented yet)
  int disabledNotifications; //bitwise or of (0x1<<WarningWidget::WarningMsgLevel)
  int showingPeakLabels;     //bitwise or of (1 << PeakLabelType)
  int showingWindows;        //(not implemented yet)
  
  std::string userOptionsJson;

  // Note: we are including the whole color theme definition here, and not a link to the theme in
  //   the database.  
  std::string colorThemeJson;

  /** Where this state came from, if not made in this database: a JSON array of events, oldest first (e.g.,
   imported from a package, or merged in from another user by the schema 16 upgrade); see
   #addProvenanceEvent.  Empty for states made here.  Not shown to the user; added in schema 16.
   */
  std::string provenance;
  
  template<class Action>
  void persist( Action &a )
  {
    Wt::Dbo::belongsTo( a, user, "InterSpecUser", Wt::Dbo::OnDeleteCascade );
      
    Wt::Dbo::belongsTo( a, snapshotTagParent, "SnapshotTagParent", Wt::Dbo::OnDeleteCascade );
    Wt::Dbo::hasMany( a, snapshotTags, Wt::Dbo::ManyToOne, "SnapshotTagParent" );
    Wt::Dbo::hasMany( a, otherFiles, Wt::Dbo::ManyToOne, "OtherFileOfState" );

    Wt::Dbo::field( a, stateType, "StateType" );
    Wt::Dbo::field( a, name, "Name", 127 );
    Wt::Dbo::field( a, description, "Description", 255 );
    bool vestigual = false;
    Wt::Dbo::field( a, vestigual, "WriteProtected" );
    Wt::Dbo::field( a, creationTime, "CreationTime" );
    Wt::Dbo::field( a, serializeTime, "SerializeTime" );
    Wt::Dbo::field( a, foregroundId, "ForegroundId" );
    Wt::Dbo::field( a, backgroundId, "BackgroundId" );
    Wt::Dbo::field( a, secondForegroundId, "SecondForegroundId" );
    Wt::Dbo::field( a, shieldSourceModelId, "ShieldSourceModelId" );
    Wt::Dbo::field( a, otherSpectraCsvIds, "OtherSpectraCsvIds", 255 );
    
    Wt::Dbo::field( a, foregroundSampleNumsCsvIds,
                                      "ForegroundSampleNumsCsvIds", 127 );
    Wt::Dbo::field( a, secondForegroundSampleNumsCsvIds,
                                      "SecondForegroundSampleNumsCsvIds", 127 );
    Wt::Dbo::field( a, backgroundSampleNumsCsvIds,
                                      "BackgroundSampleNumsCsvIds", 127 );
    Wt::Dbo::field( a, showingDetectorNumbersCsv,
                                      "ShowingDetectorNumbersCsv", 127 );
    
    Wt::Dbo::field( a, energyAxisMinimum, "EnergyAxisMinimum" );
    Wt::Dbo::field( a, energyAxisMaximum, "EnergyAxisMaximum" );
    Wt::Dbo::field( a, countsAxisMinimum, "CountsAxisMinimum" );
    Wt::Dbo::field( a, countsAxisMaximum, "CountsAxisMaximum" );
    Wt::Dbo::field( a, displayBinFactor,  "DisplayBinFactor" );
    
    Wt::Dbo::field( a, shownDisplayFeatures, "ShownDisplayFeatures" );
    Wt::Dbo::field( a, backgroundSubMode, "BackgroundSubMode" );
    Wt::Dbo::field( a, currentTab, "CurrentTab" );
    Wt::Dbo::field( a, gammaLinesXml, "GammaLinesXml" );
    Wt::Dbo::field( a, isotopeSearchEnergiesXml, "IsotopeSearchEnergiesXml" );
    Wt::Dbo::field( a, showingMarkers, "ShowingMarkers" );
    Wt::Dbo::field( a, disabledNotifications, "DisabledNotifications" );
    Wt::Dbo::field( a, showingPeakLabels, "ShowingPeakLabels" );
    Wt::Dbo::field( a, showingWindows, "ShowingWindows" );
    Wt::Dbo::field( a, userOptionsJson, "UserOptions" );
    Wt::Dbo::field( a, colorThemeJson, "ColorThemeJson" );
    
    Wt::Dbo::field( a, gammaXsToolUri, "GammaXsToolUri" );
    Wt::Dbo::field( a, doseCalcToolUri, "DoseCalcToolUri" );
    Wt::Dbo::field( a, oneOverR2ToolUri, "OneOverR2ToolUri" );
    Wt::Dbo::field( a, unitsConverterToolUri, "UnitsConverterToolUri" );
    Wt::Dbo::field( a, nucDecayInfoUri, "NucDecayInfoUri" );
    Wt::Dbo::field( a, energyRangeSumUri, "EnergyRangeSumUri" );
    Wt::Dbo::field( a, fluxToolUri, "FluxToolUri" );
    Wt::Dbo::field( a, detectionSensitivityToolUri, "DetectionSensitivityToolUri" );
    Wt::Dbo::field( a, simpleMdaUri, "SimpleMdaUri" );
    Wt::Dbo::field( a, decayBatchUri, "DecayBatchUri" );
    Wt::Dbo::field( a, provenance, "Provenance" );
  }//void persist( Action &a )
};//struct UserState



struct UseDrfPref
{
  enum UseDrfType
  {
    UseDetectorSerialNumber = 0,
    UseDetectorModelName = 1
  };

  Wt::Dbo::ptr<InterSpecUser> m_user;
  UseDrfType m_field;
  std::string m_criteria;
  int m_flags;
  long long m_drfIndex;
  
  template<class Action>
  void persist( Action &a )
  {
    Wt::Dbo::belongsTo( a, m_user, "InterSpecUser", Wt::Dbo::OnDeleteCascade );
    Wt::Dbo::field( a, m_field, "MatchField" );
    Wt::Dbo::field( a, m_flags, "Flags" );
    Wt::Dbo::field( a, m_drfIndex, "DrfIndex" );
    Wt::Dbo::field( a, m_criteria, "Criteria" );
  }
};//struct UseDrfPref

#endif //InterSpecUser_h


