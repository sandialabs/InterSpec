#ifndef SpectraFileModel_h
#define SpectraFileModel_h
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
#include <set>
#include <mutex>
#include <deque>
#include <atomic>
#include <memory>
#include <vector>
#include <string>
#include <sstream>

#include <Wt/WAny.h>

#include <Wt/WString.h>
#include <Wt/Dbo/Dbo.h>
#include <Wt/Dbo/ptr.h>
#include <Wt/WDateTime.h>
#include <Wt/WResource.h>
#include <Wt/WDateTime.h>
#include <Wt/WModelIndex.h>
#include <Wt/Dbo/Session.h>
#include <Wt/Dbo/WtSqlTraits.h>
#include <Wt/WContainerWidget.h>
#include <Wt/WAbstractItemModel.h>

#include "InterSpec/SpecMeas.h"
#include "InterSpec/AuxWindow.h"
#include "InterSpec/InterSpecUser.h"
#include "InterSpec/SpecMeasManager.h"


//The basic goal of the classes in this file is to a way to manage user
//  uploaded files, with a way to manage them on disk, display summaries of them
//  on screen, and load them from disk into SpecUtils::SpecFile objects if they have
//  been flushed out of memorry.


namespace Wt
{
  class JSlot;
  class WObject;
  class WTreeView;
  class WFileUpload;
  class WApplication;
} // namespace Wt

namespace SpecUtils{ class SpecFile; }
namespace SpecUtils{ class Measurement; }
namespace SpecUtils{ enum class SourceType : int; }
namespace SpecUtils{ enum class SpectrumType : int; }
namespace SpecUtils{ enum class SaveSpectrumAsType : int; }

class PopupDiv;
class PopupDivMenu;
class InterSpec;
class SpecMeasManager;
class PopupDivMenuItem;
class SpectraFileHeader;



//SpectraHeader should be renamed MeasurementHeader
class SpectraHeader
{
  //Holds information about a single spectra for display purposes

public:
  SpectraHeader();
  SpectraHeader( const std::vector<std::shared_ptr<const SpecUtils::Measurement>> &sample_measurements );
  virtual ~SpectraHeader();

  void init( const std::vector<std::shared_ptr<const SpecUtils::Measurement>> &sample_measurements );

  float live_time;
  float real_time;
  /** Live time of the records with gamma data, and the neutron live time; for count rates. */
  float gamma_live_time_;
  float neutron_live_time_;
  bool contained_neutron_;
  int  sample_number;
  double gamma_counts_;
  double neutron_counts_;
  SpecUtils::SourceType spectra_type;
  Wt::WString speed_;
  std::vector<Wt::WString> detector_names;
  std::vector<int> detector_numbers_;
  std::string  remarks;
  /** The first non-empty title of the samples records. */
  std::string title;
  Wt::WDateTime start_time;
  bool is_derived_data;
};//struct SpectraHeader


//SpectraFileHeader should be renamed SpecFileHeader
class SpectraFileHeader : public std::enable_shared_from_this<SpectraFileHeader>
{
  //Holds information about a spectra file, as well as keeps a copy of the
  //  SpecMeas in a temporary file if SpecMeasManager::sm_maxTempCacheSize has
  //  been exceeded causing the SpecMeas object to be removed from memory.
  //  If the user prefernces want it, on the destruction of the
  //  SpectraFileHeader, the SpecMeas will be placed into the database (same
  //  one as m_user is in) for access in subsequent sessions.
  //  (note that the database isnt just always used instread of temporary
  //   files, for performance - although I have yet to actually properly
  
  //
  //XXX - should convert shared_ptr<SpecMeas> to
  //      shared_ptr<const SpecUtils::SpecFile> wherever possible, as currently
  //      all caching mechanisms implicitly rely on SpecUtils::SpecFile not being
  //      changed out of this class
public:
  SpectraFileHeader( bool keepInMemmory, InterSpec *viewer );

  virtual ~SpectraFileHeader() noexcept(true);

  void setFile( const std::string &displayFileName, std::shared_ptr<SpecMeas> meas );
  
  //setFile thows std::runtime_error(..) on failure.  File passed in does
  //  not need to persist on the file system past calling this function.
  std::shared_ptr<SpecMeas> setFile( const std::string &displayFileName,
                                     const std::string &fileSystemLocation,
                                     SpecUtils::ParserType parseType = SpecUtils::ParserType::Auto );

  //setMeasurmentInfo(...) takes care of setting all the information,
  //  and serializing the the SpecMeas to a temporary location on file
  void setMeasurmentInfo( std::shared_ptr<SpecMeas> measurment );

  /** Re-reads the cached display information (name, times, counts, per-sample info, RIID summary,
   UUID) from `measurment`, e.g., after the user edited its meta-information.

   Unlike #setMeasurmentInfo, does not change the upload time, database state, caching, or
   temporary-file state.  Callers should use SpectraFileModel::refreshFileHeader so views update.
   */
  void refreshDisplayInfo( const std::shared_ptr<const SpecMeas> &measurment );

  //saveToFileSystem(...): If there is currently a file pointed to by
  //  m_fileSystemLocation, than it will be deleted, once the new one is written.
  //  If 'measurment' and measurementIfInMemory() are non-null, they must
  //  be equal (passing in a pointer can help keep object in
  //  m_weakMeasurmentPtr)
  //  If errors are encountered, the previous file is kept, and the SpecMeas is
  //  kept in memory (see errorSavingCallback(...)), so no work is lost; no
  //  exceptions are thrown.
  //  The saving is actually done in a thread owned by WServer, and
  //  m_fileSystemLocation is not updated until it is done.
  void saveToFileSystem( std::shared_ptr<SpecMeas> measurment )  const;

  //saveToFileSystemImmediately(...): saves (in calling thread) the passed in
  //  SpecMeas object; if a copy of the SpecMeas object in memmory can be
  //  obtained vai measurementIfInMemory(), then the passed in SpecMeas
  //  object _must_ be the same, or it will not be saved.
  //  If the file cant be written, the previous one is kept, and the user is
  //  told their recent changes may be lost; no exceptions are thrown.
  //Note that this function is needed (as apposed to saveToFileSystem(...))
  //  because it appears by the time the SpecMeas destructor is called, the
  //  std::shared_ptr's have all already lost their references to the
  //  SpecMeas object, meaning m_weakMeasurmentPtr is already been reset to
  //  not to point to anything.
  //  -we could still save in a background thread if we made a copy of the
  //   SpecMeas object being deleted, and then saved it in another thread,
  //   its just not totally obvious if that would be worth the while (although
  //   making the copy is fairly cheap - I *think*)
  void saveToFileSystemImmediately( SpecMeas *meas ) const;

  /** Makes `info` be saved, with #saveToFileSystemImmediately, when it is destructed - by whichever thread lets go of the
   last reference to it, unless this object is gone by then.  Replaces the SpecMeas, if any, this was called for before.
   */
  void saveWhenDeleted( const std::shared_ptr<SpecMeas> &info ) const;

  /** Undoes #saveWhenDeleted; does not wait if the saving has already started. */
  void dontSaveWhenDeleted() const;

  //errorSavingCallback(...): gets called, from a WServer thread, when there is
  //  an error saving to native file.  Keeps the measurment in memory instead, by
  //  setting m_cachedMeasurement equal to meas - unless this object has been
  //  given a different SpecMeas since the save was started.
  void errorSavingCallback( std::string fileLocation,
                            std::shared_ptr<SpecMeas> meas ) const;

  std::shared_ptr<SpecMeas> parseFile() const;
  
  int numSamples() const;
  Wt::WString displayName() const;
  const Wt::WDateTime &uploadTime() const;
  float totalLiveTime() const;
  float totalRealTime() const;
  float totalGammaCounts() const;
  float totalNeutronCounts() const;
  int numDetectors() const;
  const std::string &riidSummary() const;
  bool hasNeutronDetector() const;
  const Wt::WDateTime &spectrumTime() const;
  bool passthrough() const;

  void releaseCacheReference();
  void setKeepCachedInMemmorry( bool cache = true );

  std::shared_ptr<SpecMeas> measurementIfInMemory() const;

  /** The database id of the saved state this file belongs to (see `SpecMeas::dbStateId()`), or -1; works
   whether or not the file is currently in memory.
   */
  long long int dbStateId() const;

  /** Sets the saved state this file belongs to (see `SpecMeas::setDbStateId(...)`), whether or not the file
   is currently in memory; a value less than zero disconnects it.

   If you hold the files `SpecMeas`, prefer setting the id on it directly, as a `SpecMeas` being destructed
   (on another thread) as this is called, may write its old value back.
   */
  void setDbStateId( const long long int stateId );

#if( USE_DB_TO_STORE_SPECTRA )
  //Experimental DB section
  //A lot more work hase to be done to this code, including:
  //  --Making sure all ways a SpecMeas can be modified are accounted for
  //  [DONE]--Create method so that either the SpecMeas get saved only when the users
  //    session is terminating, or a mechanism so that if a file is too large
  //    for the database, then it will be stored as a temporary file on the
  //    filesystem
  //  [DONE]--Add in an option for the user to allow saving spectra to the database
  //  [DONE]--Add in mechanism to check if the user has previously loaded a spectrum,
  //    and if they had made any changes to it; if they did, notify them of this
  //  [DONE]--Add in compile time option to choose between a MySQL or a SQLite3
  //    database, and of course deal with passwords and such
  //  [DONE]--Investigate if using compression would be helpful, see
  //    http://www.boost.org/doc/libs/1_44_0/libs/iostreams/doc/classes/gzip.html#examples
  //  --Do a performance check to make sure database interactions arent
  //    happening in the main GUI thread, and that DB operations arent too
  //    expensive.
  //  --Verify that when a UserFileInDb gets deleted, so does its
  //    UserFileInDbData (and same with InterSpecUser and UserFileInDb)
  //  [DONE]--Use temporary files for caching the measurments, and the database
  //    only for long term storage
  
  //saveToDatabase(...): saves the SpecMeas to the database if it has been
  //  modified since last save, or never saved at all.
  //  Never writes to (or deletes) a database entry that belongs to a saved state
  //  (see UserFileInDb::isOwnedByState); if m_fileDbEntry is such an entry, this
  //  object is disconnected from it, and a new standalone entry is created.
  //  Will throw runtime_error if spectrum is too large to save in database, or
  //  there are other issues with the database.
  //  A Wt::Dbo::StaleObjectException may be thrown if you are concurrently
  //  saving the same file from another session (unlikely)
  //  Does not consult m_candidateForSavingToDb.
  void saveToDatabase( std::shared_ptr<const SpecMeas> meas ) const;
  
  static void saveToDatabase( std::shared_ptr<SpecMeas> meas,
                              std::shared_ptr<SpectraFileHeader> header );
  
  //saveToDatabaseWorker(...): an exception safe version of the above.  If
  //  the operation fails a message is printed out to the user.
  static void saveToDatabaseWorker( std::shared_ptr<SpecMeas> measurment,
                                    std::shared_ptr<SpectraFileHeader> header );
  
  //saveToDatabaseFromTempFile(): saves the SpecMeas to the database,
  //  essentially just coping the file to the UserFileInDbData object.
  //  Like saveToDatabase(), never writes to an entry belonging to a saved state.
  //  This funtions is useful when the spectrum is no longer in memory, but you
  //  want to save it to the database.
  //  A Wt::Dbo::StaleObjectException may be thrown if you are concurrently
  //  saving the same file from another session (unlikely)
  //  Does not consult m_candidateForSavingToDb.
  void saveToDatabaseFromTempFile() const;
  
  //saveToDatabaseFromTempFileWorker(): an exception safe version of the above.
  //  If the operation fails a message is printed out to the user.
  void saveToDatabaseFromTempFileWorker() const;

  //readFromDataBase(): reads serialized data from the database and
  //  de-serializes it.  Returned pointer should always be valid.
  //  Throws exception on error.
  std::shared_ptr<SpecMeas> readFromDataBase() const;
  
  //setBasicFileInDbInfo(...): sets the simple (integers, floats, timestamps)
  //  to UserFileInDb; does not serialize the SpecMeas data or deal with
  //  the UserFileInDbData object
  void setBasicFileInDbInfo( UserFileInDb *info ) const;
  
  //setDbEntry(...): deletes database entry represented by m_fileDbEntry (if it
  //  exists, doesnt equal entry, and does not belong to a saved state) and then
  //  associate the spectrum represented by this object to 'entry' via setting
  //  m_fileDbEntry to `entry`.  Does not
  //  check that 'entry' is a correct UserFileInDb object, and does not
  //  serialize the SpecMeas object, nor mark it as modified.  May throw
  //  exception if 'entry' is invalid, or there are errors righting to database.
  void setDbEntry( Wt::Dbo::ptr<UserFileInDb> entry );
  
  /** Disconnects the file from its database entry - without deleting the current `m_fileDbEntry` entry. */
  void clearDbEntry();
  
  //dbEntry(): returns m_fileDbEntry, which may be empty
  Wt::Dbo::ptr<UserFileInDb> dbEntry();
  
  //setNotACandiateForSavingToDb(...): call this so that the SpecMeas object
  //  represetnted by *this will not be saved to the database when the
  //  SpectraFileHeader destructor is called.
  void setNotACandiateForSavingToDb();
  
  //candidateForSavingToDb(): returns m_candidateForSavingToDb and-ed with if
  //  the user preference says if it should be saved
  bool candidateForSavingToDb() const;

  //shouldSaveToDb(): returns m_candidateForSavingToDb and-ed with if the user
  //  preference says if it should be saved
  bool shouldSaveToDb() const;
  
  std::shared_ptr<SpecMeas> resetFromDatabase( Wt::Dbo::ptr<UserFileInDb> dbfile );
#endif
  
  
protected:
#if( USE_DB_TO_STORE_SPECTRA )
  /** Returns a fresh copy of `m_fileDbEntry`, if it is a database entry this object may write to (i.e., it is not
   part of a saved state).  Otherwise clears `m_fileDbEntry` (without deleting the database entry) and returns
   a null pointer; `wasStateRow` is set to true if the entry belonged to a saved state.
   */
  Wt::Dbo::ptr<UserFileInDb> writableDbEntry( bool &wasStateRow ) const;
#endif
  
  //initFile(): will return empty pointers in case of failure. Does not throw.
  std::shared_ptr<SpecMeas> initFile( const std::string &filename,
                                        const SpecUtils::ParserType parseTypeconst,
                                        std::string orig_file_ending ) throw();

public:
//  protected:
  //The below must remain public for the sake of
  //  SpectraFileModel::toRawIndex()/fromRawIndex(),
  //  or SpectraFileModel be made a friend class
  mutable std::string m_fileSystemLocation;
  mutable Wt::Dbo::ptr<UserFileInDb> m_fileDbEntry;
  
  InterSpec *m_viewer;
  
  std::string m_displayName;
  std::string m_uuid;
  Wt::WDateTime m_uploadTime;
  int m_numSamples;
  bool m_isPassthrough;
  
  /** TODO: as of 20250227, `m_riidSummary` doesnt get saved to the database (into the `UserFileInDb` class/table) - we should add this. */
  std::string m_riidSummary;

  float m_totalLiveTime;
  float m_totalRealTime;
  float m_totalGammaCounts;
  float m_totalNeutronCounts;
  /** Sum of the records `neutron_live_time()`; for the neutron count rate. */
  float m_totalNeutronLiveTime;
  int m_numDetectors;
  bool m_hasNeutronDetector;
  Wt::WDateTime m_spectrumTime;
  std::vector<SpectraHeader>     m_samples;
  
  /** The title for a single-sample file; for multiple samples, the title only if all records share it. */
  std::string m_title;
  /** Manufacturer and model, or if neither are known, the detector type. */
  std::string m_instrument;
  std::string m_serialNumber;
  std::string m_locationName;
  size_t m_numChannels;
  
  //m_modifiedSinceDecode: only updated when writing to file, or database, and
  //  exists to catch the edge case where the SpecMeas object has been written
  //  to file and not in memory, but it was requested to save the SpecMeas
  //  object to the database (to fill out UserFileInDb::userHasModified).
  mutable bool m_modifiedSinceDecode;
  
  //If caching is enable the SpecUtils::SpecFile object will be kept in memory
  //  even if no where else references the object
  bool m_keepCache;
  mutable std::shared_ptr<SpecMeas> m_cachedMeasurement;

  //m_candidateForSavingToDb: we may not always want to save the spectrum to
  //  the database, even if the user preference is to save it.  This variable
  //  indicates this.  An example of this would be if we opened a file spectrum
  //  file in a previous session, and then re-opened it in this one, and the
  //  user decides to use there previous version of the spectra cause maybe
  //  they had done some peak id or something.
  //  Also, just because this variable is true doesnt mean we will save the file
  //  to the database (user preference may be to not)
  bool m_candidateForSavingToDb;
  
  //This weak pointer tracks if the SpecUtils::SpecFile object cooresping to
  //  this SpectraFileHeader exists anywhere in memmory, if so parseFile()
  //  will return this, rather than re-parsing the spectrum
  mutable std::weak_ptr<SpecMeas> m_weakMeasurmentPtr;

  mutable std::recursive_mutex m_mutex; //XXX - right now only used in a couple select places
  typedef std::lock_guard<std::recursive_mutex>  RecursiveLock;

  Wt::Dbo::ptr<InterSpecUser> m_user;
  std::shared_ptr<DataBaseUtils::DbSession> m_sql;  //same as m_viewer uses
  
  
  std::string m_appId;
  mutable Wt::WApplication *m_app;

  /** Keeps the UserState database id (see #SpecMeas::dbStateId) when the file is removed from memory, and written
   back to disk.  This will be restored when the file is parsed back in.
   
   Value in this variable is only valid if the measurement is not in memory.
   
   This variable is only accessed or modified when there is a lock on `m_mutex`, and is mutable so that
   it can be set and cleared in `saveToFileSystem(...)` / `saveToFileSystemImmediately(...)` and `parseFile()`.
   */
  mutable long long int m_userStateDbId;

  /** Set when #setDbStateId set `m_userStateDbId` while the file was not in memory - possibly as its last
   `SpecMeas` was being destructed (on another thread), so `saveToFileSystemImmediately(...)` must then not
   overwrite it with that `SpecMeas`'s (old) value.  Only accessed under a lock on `m_mutex`.
   */
  mutable bool m_userStateDbIdSetDirectly;
  
  /** Identifies the last call to #saveWhenDeleted; what earlier calls set up does nothing.
   
   This is used, rather than keeping the connection to `SpecMeas::aboutToBeDeleted()`, as Wt's signals are not thread
   safe: the connection can not be disconnected while another thread is destructing the SpecMeas.
   */
  mutable std::atomic<int> m_saveWhenDeletedId;
};//class SpectraFileHeader


//SpectraFileModel should be renamed SpecFileModel
class SpectraFileModel : public Wt::WAbstractItemModel
{
  //This class creates a 2 level model where the first level (labeled
  //  FileHeaderLevel) cooresponds to spectrum files (stored as
  //  SpectraFileHeader's), the sublevel to this (labeled SampleLevel)
  //  cooresponds to one sample Measurement (stored as SpectraHeader's), which
  //  may coorespond to more than one detector.
  //  If there is only one sample in a file, the SampleLevel will not exist.
  //
  //WModelIndex's for FileHeaderLevel have an invalid parent, and row
  //  cooresponding to its place in m_spectra.
  //WModelIndex's for SampleLevel have a parent cooresponding to its respective
  //  FileHeaderLevel with the internal pointer pointing to that parent
  //
  //Could consider adding another level to the model to coorespond to a spectrum
  //  (eg when a sample had multiple detectors).
  //

public:
  /** The table columns, in display order; `kDisplayName` must stay first, as it is the tree column. */
  enum DisplayFields
  {
    kDisplayName,
    kTitle,
    kNumMeasurements,
    kLiveTime,
    kRealTime,
    kGammaCounts,
    kGammaCps,
    kNeutronCounts,
    kNeutronCps,
    kSpectrumTime,
    kNumDetectors,
    kSourceType,
    kNumChannels,
    kInstrument,
    kSerialNumber,
    kLocationName,
    kRiidResult,
    kUploadTime,
    NumDisplayFields
  };//enum DisplayFields
  
  /** Stable (not translated) key for a column, used to store which columns the user wants shown. */
  static const char *columnKey( const DisplayFields field );
  
  /** Parses the comma-separated column keys (see #columnKey) into which columns should be shown;
   unknown keys are ignored.  `kDisplayName` is always shown.
   */
  static std::vector<bool> visibleColumnsFromString( const std::string &keys );
  
  /** Inverse of #visibleColumnsFromString; `kDisplayName` is never included. */
  static std::string visibleColumnsToString( const std::vector<bool> &visible );

  enum Level
  {
    FileHeaderLevel,
//    MeasurementLevel,
    SampleLevel,
    InvalidLevel
  };

  SpectraFileModel();
  ~SpectraFileModel();
  
  virtual int columnCount( const Wt::WModelIndex &parent = Wt::WModelIndex() ) const;
  virtual int rowCount( const Wt::WModelIndex &parent = Wt::WModelIndex() ) const;
  virtual Wt::cpp17::any data( const Wt::WModelIndex &index,
                           Wt::ItemDataRole role = Wt::ItemDataRole::Display ) const;
  std::shared_ptr<SpectraFileHeader> fileHeader( int row );
  Wt::WModelIndex index( std::shared_ptr<SpectraFileHeader> header ) const;

  //fileHeader: a convience function to avoid calling index(...) first.
  //  Results may not be valid pointer
  std::shared_ptr<SpectraFileHeader> fileHeader( std::shared_ptr<const SpecUtils::SpecFile> measinfo );
  
#if( USE_DB_TO_STORE_SPECTRA )
  //dbEntry: a convience function for calling SpectraFileHeader::dbEntry(...)
  Wt::Dbo::ptr<UserFileInDb> dbEntry( std::shared_ptr<const SpecUtils::SpecFile> measinfo );
#endif
  
  
  //Following fnct untested wcjohns 20120807
  Wt::WModelIndex index( std::shared_ptr<const SpecUtils::SpecFile> measinfo ) const;

  /** After the meta-information of an in-memory file was edited (e.g., file name, or a record's
   live time), re-reads the files cached display info, and emits layoutAboutToBeChanged() and
   layoutChanged() so views (Spectrum Manager, Spectrum Files tab) update.

   Does nothing if `meas` is not in this model.

   TODO: SpectraFileHeader::refreshDisplayInfo rebuilds all of the per-sample entries, which is
     relatively slow for large search-mode files - and this is called on every meta-info edit.
     (Sample selections survive it as long as the number of samples doesnt change, since the
     rebuilt entries then reuse the same addresses #toRawIndex gives out.)  Updating the existing
     entries in place, when the samples are unchanged, would be better.
   */
  void refreshFileHeader( const std::shared_ptr<const SpecUtils::SpecFile> &meas );

  std::shared_ptr<const SpectraFileHeader> fileHeader( int row ) const;
  int addRow( std::shared_ptr<SpectraFileHeader> fileInfo );
  virtual bool removeRows( int row, int count,
                           const Wt::WModelIndex &parent = Wt::WModelIndex() );

  Level level( const Wt::WModelIndex &index ) const;

  virtual Wt::WModelIndex parent( const Wt::WModelIndex &index ) const;
  virtual Wt::WModelIndex index( int row, int column,
                             const Wt::WModelIndex &parent = Wt::WModelIndex()
                                                             ) const;
  virtual Wt::cpp17::any headerData( int section,
                                 Wt::Orientation orientation = Wt::Orientation::Horizontal,
                                 Wt::ItemDataRole role = Wt::ItemDataRole::Display ) const;
  virtual void sort( int column, Wt::SortOrder order = Wt::SortOrder::Ascending );
  virtual void *toRawIndex( const Wt::WModelIndex &index ) const;
  virtual Wt::WModelIndex fromRawIndex( void *rawIndex ) const;

  virtual Wt::WFlags<Wt::ItemFlag> flags( const Wt::WModelIndex &index ) const;
  
  /** Sets the file name (file-level `kDisplayName`), or a title (see #isEditable), via
   `SpecMeasManager::setFileName(...)` / `SpecMeasManager::setSampleTitle(...)`, so the edit is undoable.
   */
  virtual bool setData( const Wt::WModelIndex &index, const Wt::cpp17::any &value,
                        Wt::ItemDataRole role = Wt::ItemDataRole::Edit );
  
  /** If the user may edit the cell: a files name, the title of a single-sample file, or the title of a sample. */
  bool isEditable( const Wt::WModelIndex &index ) const;

protected:
  std::vector< std::shared_ptr<SpectraFileHeader> > m_spectra;
};//class SpectraFileModel

#endif


