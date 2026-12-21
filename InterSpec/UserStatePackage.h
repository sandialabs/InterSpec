#ifndef UserStatePackage_h
#define UserStatePackage_h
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
#include <memory>
#include <string>
#include <vector>
#include <iosfwd>
#include <utility>

#include "InterSpec/InterSpecUser.h"

#if( !USE_DB_TO_STORE_SPECTRA )
static_assert( 0, "UserStatePackage.h should only be included when USE_DB_TO_STORE_SPECTRA is enabled" );
#endif

namespace DataBaseUtils
{
  class DbSession;
}

/** Saved app states (`UserState` rows, and the spectrum files they own) written to, and read from,
 files - so they can be moved to another InterSpec as a package (see UserLibraryPackage).

 In a package, each top-level user-saved state is a folder:
 \verbatim
   app_states/<state name>/
     state.xml               the state's database fields, and its spectrum files' fields
     spectra/<file>.n42      each spectrum file, as stored in the database (N42-2012, with InterSpec's info);
                             the displayed files, and the other files open (not displayed) when it was saved
     tags/<tag name>/...     each tag, laid out the same way (state.xml, spectra/)
     autosaved/...           the state's auto-saved work, if it has any
 \endverbatim

 Database row ids are not written; importing a state gives it, its tags, and every spectrum file new rows,
 owned by the importing user.  Everything else round-trips unchanged.

 A spectrum file that is not part of any saved state (one InterSpec kept as it was opened and worked on;
 "Spectra opened, but not explicitly stored" in the "Previous..." window) can be in a package too, as a
 folder of its own:
 \verbatim
   app_spectra/<file name>/
     spectrum.xml            the spectrum file's database fields
     <file>.n42              the spectrum file, as stored in the database
 \endverbatim
 Importing it adds it back as such a spectrum (again a new row, not part of a state).

 Nothing here touches a widget; the database functions use the session passed in, and may be called off
 the session thread (with a session that only that thread uses).
 */
namespace UserStatePackage
{
  /** "app_state": the UserLibrary::AssetType id of a saved state in a package. */
  extern const char * const TypeId;

  /** "app_states": the folder states are in, in a package. */
  extern const char * const PackageFolder;

  /** "state.xml" */
  extern const char * const StateFileName;

  /** ".state.ispkg" */
  extern const char * const FileExtension;

  /** The version of "state.xml" written; a newer one is not read (XmlUtils::FormatTooNew). */
  extern const int StateXmlVersion;

  /** "app_spectrum": the UserLibrary::AssetType id of a spectrum file that is not part of a saved state. */
  extern const char * const SpectrumTypeId;

  /** "app_spectra": the folder such spectrum files are in, in a package. */
  extern const char * const SpectrumPackageFolder;

  /** "spectrum.xml" */
  extern const char * const SpectrumFileName;

  /** ".spectrum.ispkg" */
  extern const char * const SpectrumFileExtension;

  /** The version of "spectrum.xml" written; a newer one is not read (XmlUtils::FormatTooNew). */
  extern const int SpectrumXmlVersion;


  /** A spectrum file of a state (or one that is not part of a state): its `UserFileInDb` fields, and where
   it is in the state's (or its own) folder.
   */
  struct SpectrumFile
  {
    /** In the state's folder, '/' separated, e.g. "spectra/Ba133.n42". */
    std::string path;

    /** The `UserFileInDb` fields; row ids, the owner, `sessionID`, and `isPartOfSaveState` are not used. */
    UserFileInDb info;

    /** The N42 contents (without the trailing '\0' the database stores); null when not read. */
    std::shared_ptr<const std::string> data;
  };//struct SpectrumFile


  /** A state, as in "state.xml": its fields, its spectrum files, and its tags (and auto-saved work). */
  struct StateInfo
  {
    /** The state's folder: absolute when read from disk; for a child, relative to its parent's folder
     when written into a package (e.g. "tags/My Tag").
     */
    std::string folder;

    /** The `UserState` fields; the row ids (`foregroundId`, ...), owner, and parent are not used. */
    UserState state;

    /** The `path` of the foreground, background, and secondary spectrum files; empty when none.
     The same file may fill more than one role.
     */
    std::string foregroundFile, backgroundFile, secondForegroundFile;

    /** The `path` of each of the state's other files (open, but not displayed, when it was saved; see
     `UserState::otherFiles`), in the order they are loaded.  Never also a displayed file.
     */
    std::vector<std::string> otherFiles;

    std::vector<SpectrumFile> files;

    /** Tags and auto-saved work of a top-level state, oldest first; always empty for those themselves. */
    std::vector<StateInfo> children;

    /** Total bytes of the spectrum files of this state and its children (when their data is read). */
    size_t numBytes() const;
  };//struct StateInfo


  // ---------------------------------------------------------------------------------------------
  //  Sizes, from the database
  // ---------------------------------------------------------------------------------------------

  /** Bytes of spectrum data stored for each of a user's spectrum files (by `UserFileInDb` id).
   Does not read the data itself.  Must be called within a transaction.
   */
  std::map<long long,size_t> spectrumFileBytes( Wt::Dbo::Session &session, const long long userId );

  /** For each of a user's top-level saved states (by `UserState` id): the bytes of its spectrum files and
   those of its tags and auto-saved work (what exporting it carries, including their other, not displayed,
   files), counting each file once.  Uses three queries for all states.  Must be called within a transaction.
   */
  std::map<long long,size_t> stateBytes( Wt::Dbo::Session &session, const long long userId,
                                         const std::map<long long,size_t> &fileBytes );


  // ---------------------------------------------------------------------------------------------
  //  Export
  // ---------------------------------------------------------------------------------------------

  /** The files of a top-level, user-saved, state (and of its tags and auto-saved work), as they go into a
   package: paths relative to the state's folder ("state.xml", "spectra/x.n42", "tags/t/state.xml", ...).
   */
  struct StateFiles
  {
    /** A suggested folder name for the state (its name, made safe as a file name). */
    std::string folderName;

    /** The state's name, as the user gave it. */
    std::string name;

    std::vector<std::pair<std::string,std::shared_ptr<const std::string>>> files;

    size_t numBytes() const;
  };//struct StateFiles

  /** The folder name a state of this name is given in a package (before making it unique). */
  std::string folderNameFor( const std::string &stateName );

  /** Reads a state of the user from the database.  Throws if it is not a top-level user-saved state of
   that user, or on a database error.
   */
  StateFiles stateFiles( DataBaseUtils::DbSession &session, const long long userId, const long long stateId );

  /** The files of a spectrum file of the user that is not part of a saved state, as they go into a package:
   "spectrum.xml", and its N42 file; `name` is the spectrum's file name.  Throws if there is no such file,
   if it belongs to a saved state (those are exported with their state), or on a database error.
   */
  StateFiles spectrumFiles( DataBaseUtils::DbSession &session, const long long userId, const long long fileId );

  /** The file name a package of these states, and spectrum files not part of a state, is offered under: for
   one state its name (e.g. "My State.state.ispkg"), for one spectrum file its name (e.g.
   "Ba133.spectrum.ispkg"); for several the date ("user_spectra_20261124_InterSpec.ispkg" if only spectrum
   files, else "user_states_20261124_InterSpec.ispkg").
   */
  std::string packageFileName( const std::vector<std::string> &stateNames,
                               const std::vector<std::string> &spectrumNames = std::vector<std::string>() );

  /** Writes a package of top-level user-saved states (with their tags and auto-saved work), and of spectrum
   files that are not part of a state (see #spectrumFiles), to `output`.  Reads each from the database in
   its own transaction.  Throws if one can not be read, if there are none, or if the package would be larger
   than a package may be when imported.
   */
  void writePackage( DataBaseUtils::DbSession &session, const long long userId,
                     const std::vector<long long> &stateIds,
                     const std::vector<long long> &spectrumFileIds, std::ostream &output );

  /** A package of just states. */
  void writePackage( DataBaseUtils::DbSession &session, const long long userId,
                     const std::vector<long long> &stateIds, std::ostream &output );

  /** The same SHA-256 UserLibrary::sha256OfItem gives a folder with these files once written out. */
  std::string folderSha256( const StateFiles &files );

  /** A size for display, e.g. "830 kB", "12.4 MB". */
  std::string bytesText( const size_t bytes );


  // ---------------------------------------------------------------------------------------------
  //  Reading, and importing
  // ---------------------------------------------------------------------------------------------

  /** Reads a state's folder (its "state.xml", and its tags' and auto-saved work's), and checks every
   spectrum file it refers to is inside the folder, not too large, and (if `readFiles`) is readable N42
   (its contents then set as SpectrumFile::data).

   Throws XmlUtils::FormatTooNew if written by a newer InterSpec, and std::runtime_error (with an English
   reason) for anything else wrong.
   */
  StateInfo readStateFolder( const std::string &folder, const bool readFiles );

  /** The name of the state in a "state.xml" file; empty if it can not be read.  Never throws. */
  std::string stateName( const std::string &stateXmlPath );

  /** How a state from a package compares with the copy of it the user already has, if any. */
  struct LocalCopy
  {
    /** Which copies have been saved since they were last the same (when one was exported, then imported to
     the other's database - which importing records; see `importStates`).
     */
    enum class Changes
    {
      NoCopy,    ///< the user has no copy
      Same,      ///< saved at the same time, with the same tags
      Local,     ///< the user's copy was saved since
      Incoming,  ///< the package's copy was saved since
      Both,      ///< both were
      Unknown    ///< saved at different times, but it is not known when they were last the same; see `localSavedLater`
    };

    Changes changes = Changes::NoCopy;

    long long localId = -1;           ///< the user's copy (a top-level saved state)
    std::string localName;            ///< it may have been renamed
    Wt::WDateTime localSaved;         ///< its SerializeTime (UTC)
    bool localSavedLater = false;     ///< whether it was saved after the package's copy

    /** Tags (matched by when they were made) only one of the copies has. */
    size_t tagsOnlyIncoming = 0, tagsOnlyLocal = 0;
  };//struct LocalCopy

  /** The user's copy of `state`: their top-level saved state made at the same time (whatever its name now; if
   there are several, one saved at the same time, else the one of the same name, else the last saved), and how
   the two compare.  Must be called within a transaction.
   */
  LocalCopy findLocalCopy( const StateInfo &state, Wt::Dbo::Session &session, const long long userId );

  /** The package states are imported from, as recorded in each imported state's provenance
   (`UserState::provenance`).  Any field may be empty.
   */
  struct ImportSource
  {
    std::string packageFile;          ///< the file's name, as dropped
    std::string packageId, packageName;
    std::string packageSha256;        ///< of the package file
    std::string packageCreated;       ///< when exported (ISO 8601, UTC)
    std::string packageCreatedWith;   ///< the InterSpec that exported it
  };//struct ImportSource

  /** Adds states (read with SpectrumFile::data) to the database as the user's: each top-level state,
   its tags and auto-saved work, and a new copy of every spectrum file they use.  Each state's provenance
   (as it came, if any) gets an "imported" event, from `source`, recording when the state was last saved (so
   #findLocalCopy can later tell which copies changed since).

   Each top-level state is added in a transaction of its own (so the database - one connection, for every
   session - is never held for long); if one fails, those already added are removed again, and the error
   thrown.  Returns the new top-level states' ids.
   */
  std::vector<long long> importStates( const std::vector<StateInfo> &states,
                                       DataBaseUtils::DbSession &session,
                                       const long long userId,
                                       const std::string &sessionId,
                                       const ImportSource &source = ImportSource() );

  /** Like #importStates, for the states' folders (see #readStateFolder): each is read just before it is added,
   so only one state's spectra are in memory at a time.
   */
  std::vector<long long> importStateFolders( const std::vector<std::string> &folders,
                                             DataBaseUtils::DbSession &session,
                                             const long long userId,
                                             const std::string &sessionId,
                                             const ImportSource &source = ImportSource() );


  // ---------------------------------------------------------------------------------------------
  //  Spectrum files that are not part of a state: reading, and importing
  // ---------------------------------------------------------------------------------------------

  /** Reads such a spectrum file's folder (its "spectrum.xml"), and checks its N42 file is inside the folder,
   not too large, and (if `readFile`) readable (its contents then set as SpectrumFile::data).  Throws like
   #readStateFolder.
   */
  SpectrumFile readSpectrumFolder( const std::string &folder, const bool readFile );

  /** The file name of the spectrum in a "spectrum.xml" file; empty if it can not be read.  Never throws. */
  std::string spectrumName( const std::string &spectrumXmlPath );

  /** The user's copy of a spectrum file from a package: their spectrum file, not part of a state, with the
   same UUID (i.e. made from the same original file).  `changes` is `Same` if it was saved at the same time,
   else `Unknown` (see `localSavedLater`); if there are several, one saved at the same time, else the last
   saved.  Must be called within a transaction.
   */
  LocalCopy findLocalSpectrumCopy( const SpectrumFile &file, Wt::Dbo::Session &session, const long long userId );

  /** Adds the spectrum files in these folders (see #readSpectrumFolder) to the database as the user's, each
   a new row that is not part of a state, keeping when it was last saved.  Each is read just before it is
   added, in a transaction of its own; if one fails, those already added are removed again, and the error
   thrown.  Returns the new `UserFileInDb` ids.

   The rows are marked as imported (`UserFileInDb::sm_importedSessionId`): the user can open them and carry on
   from them, but InterSpec never picks one to save other work on the same spectrum file into.
   */
  std::vector<long long> importSpectrumFolders( const std::vector<std::string> &folders,
                                                DataBaseUtils::DbSession &session,
                                                const long long userId );


  // ---------------------------------------------------------------------------------------------
  //  The XML form (exposed for testing)
  // ---------------------------------------------------------------------------------------------

  /** A spectrum file's "spectrum.xml": its path, and `UserFileInDb` fields (not its data). */
  std::string toSpectrumXml( const SpectrumFile &file );

  /** Parses "spectrum.xml" contents.  Throws like #readStateFolder. */
  SpectrumFile fromSpectrumXml( const std::string &xml );

  /** A state's "state.xml": `info.state`'s fields, its spectrum files' fields (not their data), and the
   folders of `info.children`.
   */
  std::string toStateXml( const StateInfo &info );

  /** Parses "state.xml" contents; children are listed by folder only (see StateInfo::folder).  Throws
   like #readStateFolder.
   */
  StateInfo fromStateXml( const std::string &xml );

  /** The database columns of `UserState` and `UserFileInDb` deliberately not written to "state.xml"
   (row ids, owner/parent links, and vestigial or session-specific columns).
   */
  const std::vector<std::string> &stateColumnsNotExported();
  const std::vector<std::string> &fileColumnsNotExported();

  /** The database columns of `UserState` and `UserFileInDb` that "state.xml" carries ("spectrum.xml"
   carries the same `UserFileInDb` columns).
   */
  const std::vector<std::string> &stateColumnsExported();
  const std::vector<std::string> &fileColumnsExported();
}//namespace UserStatePackage

#endif //UserStatePackage_h
