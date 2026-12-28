#ifndef SpecMeasManager_h
#define SpecMeasManager_h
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
#include <deque>
#include <mutex>
#include <memory>
#include <vector>
#include <string>
#include <fstream>
#include <functional>

#include <Wt/WAny.h>
#include <boost/asio/deadline_timer.hpp>

#include <Wt/WString.h>
#include <Wt/WResource.h>
#include <Wt/WDateTime.h>
#include <Wt/WModelIndex.h>
#include <Wt/Dbo/Session.h>
#include <Wt/WContainerWidget.h>
#include <Wt/Dbo/SqlConnection.h>
#include <Wt/WAbstractItemModel.h>
#include <Wt/Core/observing_ptr.hpp>

#include "InterSpec/InterSpec.h"
#include "InterSpec/SpecMeas.h"
#include "InterSpec/AuxWindow.h"
#include "InterSpec/SpectraFileModel.h"

// Some forward declarations
namespace SpecUtils{ enum class ParserType : int; }
namespace SpecUtils{ enum class SpectrumType : int; }

namespace Wt
{
  class JSlot;
  class WObject;
  class WCheckBox;
  class WTreeView;
  class WFileUpload;
  class WButtonGroup;
  class WApplication;
  class WSelectionBox;
  class WContainerWidget;
}//namespace Wt

class PopupDiv;
class SpecMeas;
class SpooledFile;
class UserFileInDb;
class PopupDivMenu;
class SpectraHeader;
class InterSpec;
class SimpleDialog;
class DbFileBrowser;
class BatchGuiDialog;
class SpecMeasManager;
class DrfImportWidget;
class SpectraFileModel;
class PopupDivMenuItem;
class SpectraFileHeader;
class RowStretchTreeView;
class FileDragUploadResource;
class SpecificSpectrumResource;

namespace SpecUtils{ enum class SpectrumType : int; }

namespace DataBaseUtils
{
  class DbSession;
}


class SpecMeasManager : public Wt::WObject
{
public:
  SpecMeasManager( InterSpec *viewer );
  void  startSpectrumManager();
  
  /** Closes the Spectrum Manager window, if open, keeping its table for the next time it opens. */
  void deleteSpectrumManager();
  
  virtual ~SpecMeasManager();
  SpectraFileModel *model();
  const SpectraFileModel *model() const;
  std::shared_ptr<SpectraFileModel> modelShared();
  RowStretchTreeView *treeView();
  const RowStretchTreeView *treeView() const;
  const InterSpec *viewer() const;

  //setFile(): returns the row in m_fileModel of the new file
  //  thows std::runtime_error(..) on failure
  int setFile( const std::string &displayName,
               const std::string &fileLocation,
                std::shared_ptr<SpectraFileHeader> &header,
                std::shared_ptr<SpecMeas> &Measurement,
                SpecUtils::ParserType parseType = SpecUtils::ParserType::Auto );

  /** Tells the user a file could not be opened.  If `looks_like_drf`, then `errormsg` is what is wrong with it as a
   detector efficiency file, and not as a spectrum file.
   */
  static void displayInvalidFileMsg( std::string filename, std::string errormsg, const bool looks_like_drf = false );
  
  //Adds measurment to the file model, and user database, returning a header for
  //  it.  The measurment is not checked to see if its appropriate for
  //  displaying or working with; that is, conditions such as multiple
  //  calibrations are not checked for.
  //  If the measurement is already in the file model, its existing header is returned.
  std::shared_ptr<SpectraFileHeader> addFile( const std::string &displayName,
                                      std::shared_ptr<SpecMeas> measurement );

  static void fileTooLarge( const ::int64_t size_tried );

  //loadFromFileSystem(...) loads a file from disk, as if it were uploaded.
  //  Returns whether or not file was loaded.
  bool loadFromFileSystem( const std::string &filename, SpecUtils::SpectrumType type,
                           SpecUtils::ParserType parseType = SpecUtils::ParserType::Auto );
  
  
  void selectionChanged();
  void removeSelected();
  
  /** Removes the file from the SpectraFileModel (and the in-memory cache).

   If `undisplay` is true, the file is first un-displayed from every spectrum type (foreground,
   background, secondary) showing it - a displayed file should always be in the model, so only pass
   false for a file you know isnt displayed.  Also keeps the SpectraFileHeader from saving the file
   to disk when the SpecMeas is destructed.  No-op if `header` isnt in the model.
   */
  void removeFile( const std::shared_ptr<SpectraFileHeader> &header, const bool undisplay );
  
  /** For each spectrum type `replaced` is displayed as, displays `replacement` instead - with the
   same sample numbers if `replacement` has them all, or else its default ones.

   For when a file is replaced by another version of itself (e.g., resuming previous work), so the
   file can then be removed without un-displaying it from, e.g., the background.
   */
  void displayInPlaceOf( const std::shared_ptr<SpecMeas> &replaced,
                         const std::shared_ptr<SpecMeas> &replacement );
  
  //removeSpecMeas(): removes the entry cooresponding to the passed in SpecMeas
  //  from the SpectraFileModel; see `removeFile(...)`.
  void removeSpecMeas( std::shared_ptr<const SpecMeas> meas,
                       const bool undisplay );
  
#if( USE_DB_TO_STORE_SPECTRA )
  void removeSpecMeas( Wt::Dbo::ptr<UserFileInDb> row );
#endif
  void removeAllFiles();
  void newFileFromSelection();
  void sumSelectedSpectra();
  std::shared_ptr<SpecMeas> selectedToSpecMeas() const;
  
  /** Renames `meas` (i.e., sets `SpecFile::filename()`), with undo/redo, and refreshes the displays.
   
   Line breaks and leading/trailing whitespace are removed, and a name that only differs from the current one
   by these counts as unchanged.  Returns false if the name is empty, unchanged, or could not be set.
   */
  bool setFileName( const std::shared_ptr<SpecMeas> &meas, const std::string &name );
  
  /** Sets the title of every record (i.e., all detectors) of sample number `sample` of `meas`, with undo/redo
   (which restores each records own previous title), and refreshes the displays.
   
   Line breaks and leading/trailing whitespace are removed; an empty title clears it.  If the title equals
   (by these rules) the samples first non-empty title - what the displays show - nothing is changed, so
   leaving an editor without edits never rewrites the records.  Returns false if nothing was changed.
   */
  bool setSampleTitle( const std::shared_ptr<SpecMeas> &meas, const int sample, const std::string &title );
  void unDisplay( SpecUtils::SpectrumType type );
  
  //the loadSelected() with second argument helps keep from having to parse
  //  the file twice when SpectraHeader is not cacheing the SpecMeas obj.
  void loadSelected( const SpecUtils::SpectrumType type, const bool doPreviousEnergyRangeCheck );
  void loadSelected( const SpecUtils::SpectrumType type, std::shared_ptr<SpecMeas> ptr,
                     const bool doPreviousEnergyRangeCheck  );

  void startQuickUpload();
  void finishQuickUpload( Wt::WFileUpload *upload, const SpecUtils::SpectrumType type );

  
  //handleNonSpectrumFile(): if a file couldnt be parsed, this function will
  //  look at the file, and try to suggest to the user what type of file it...
  //  If it returns true, then it could determine the file type, and notified
  //  the user.  If false, the file type is not known.
  //  Meant to be called from within the event loop.
  bool handleNonSpectrumFile( const std::string &displayName,
                              const std::string &fileLocation,
                              SpecUtils::SpectrumType type );
  
  /** Handles parsing multiple DRF CSV/TSV files when dropped onto the app.
   
   Will parse file and prompt user to select a DRF, and if they also want to save the file for later use.
   
   @param input The input CSV/TSV file containing one or more DRFs.  See #DetectorPeakResponse::parseMultipleRelEffDrfCsv
          for a description of the file contents.
   @param displayName The display name (on the users system) of the DRF file.
   @param fileLocation The spool file location of the \p input stream; used for copying the file into the apps writable data
          directory if the user chooses to save it for later.
   
   @param[out] error_msg Why there are no DRFs, if the file has some, but they could not be read; else not changed.
   
   @returns True if file contained DRFs and option of selecting one will be presented to the user.
   */
  bool handleMultipleDrfCsv( std::istream &input,
                             const std::string &displayName,
                             const std::string &fileLocation,
                             std::string &error_msg );
 
  /** Reads in GammaQuant CSV of detector efficiencies.
   
   The first cell must be "Detector ID", then rows through "Coefficient h".
   Each column is a different detector, with the first column being the labels ("Detector ID", "Calibration Geometry",
   "Comments", ..., "Coefficient h").
   
   See #handleMultipleDrfCsv for `error_msg`.
   */
  bool handleGammaQuantDrfCsv( std::istream &input,
                             const std::string &displayName,
                             const std::string &fileLocation,
                             std::string &error_msg );
  
  /** Reads a CALp file from input stream and then either applies the CALp to current spectra, or prompts the user how to apply it.
   Function may return asynchronously to the CALp being applied, as the application may prompt user for options/input.
   
   @param input The input CALp stream; will usually be an std::ifstream of a CALp file
   @param dialog The dialog to use for interacting with the user.  Must be valid.  Dialog contents will be cleared and replaced, only
          if this function returns true.  Dialog will be accepted (e.g. `WDialog::done(Accepted)` called) if \p autoApply is true, and
          the application is unambiguous.
   @param autoApply For unambiguous cases (e.g., CALp matches data detector) if the CALp should be applied, without bothering
          to prompt the user.  If auto applied, the dialog will be accepted.
   
   @returns True if dialog was modified, or CALp is accepted, or the CALp _may_ be applied, or an error message about the file (such
          as it is an invalid CALp file) will be given to the user.  Returns false if the CALp is not even considered for application and no
          error message will be presented to the user, and input \p dialog was not modified.
          (not a very clean mechanism, but it works for the current two use cases of this function)
   */
  bool handleCALpFile( std::istream &input, SimpleDialog *dialog, bool autoApply );
  
#if( USE_REL_ACT_TOOL )
  bool handleRelActAutoXmlFile( std::istream &input, SimpleDialog *dialog );
#endif
  
  /** Handles the Shielding/Source fit XML file */
  bool handleShieldingSourceFile( std::istream &input, SimpleDialog *dialog );
  
  /** Handles Source.lib files dropped onto the app. */
  bool handleSourceLibFile( std::istream &input, SimpleDialog *dialog );
  
  /** Shows the `DrfImportWidget` dialog for a dropped detector-efficiency file that has options to
   choose (an ISOCS .ecc, ANGLE file, efficiency CSV, GADRAS Detector.dat, or a .par grid or its
   DETECTOR.txt).  Returns false, without closing any open dialog, if it can not be read as such a
   file, and sets `error_msg` to the reason.
   */
  bool openDrfImportDialog( const std::string &displayName, std::shared_ptr<const std::string> data,
                            std::ifstream &infile, SpecUtils::SpectrumType type, std::string &error_msg );

  /** A file from #drfDragNDrop: added to the DRF import dialog if one is open (so both halves of
   a dropped pair end up in it), else opens one; anything that is not a DRF file is handled as a
   normal foreground drop.

   See #handleFileDrop for `file`.
   */
  void handleDrfFileDrop( const std::string &displayName, const std::string &spoolName,
                          std::shared_ptr<const SpooledFile> file = nullptr );

  /** Some input files contain duplicate data - we will ask the user how they want to handle
   this, first handling "Derived Data", then "Multiple Energy Calibration Types", then
   "Multiple Virtual Detectors"
   */
  enum class VariantChecksToDo
  {
    /** No checks for things like multiple energy cals, derived data, or virtual detectors. */
    None = 0,
    
    /** RSI systems may have multiple Virtual Detectors (ex "VD1", "VD2", etc) defined, that may be sums of
     multiple detection elements, or not, or be overlapping, or whatever - so lets alert the user, and let them
     choose what to do.
     */
    MultiVirtualDets = 1,
    
    /** Some spectrum files will include both linear and compressed spectra, or multiple energy ranges of
     the same data.  The user may want to only load one of these, so they arent seeing duplicate data.
     */
    MultiEnergyCalsAndMultiVirtualDets = 2,
    
    /** For some files, the user may just want to see the derived data.
     Or perhaps just the raw data, without the essentially duplicate derived data.
     */
    DerivedDataAndMultiEnergyAndMultipleVirtualDets = 3
  };//enum class VariantChecksToDo

  /** Load a file from disk, as the overload above does, but with `viewingChecks` selecting which
   "how do you want to view this file" questions may be asked; `VariantChecksToDo::None` for when
   there is no one to answer them (e.g., an unattended benchmark run).
   */
  bool loadFromFileSystem( const std::string &filename, SpecUtils::SpectrumType type,
                           SpecUtils::ParserType parseType, VariantChecksToDo viewingChecks );
  
  // displayFile(...) displays the file passed in as specified type, if it can.
  //  --if kForground is specified and the measurment contains a background
  //    spectrum then the background will be loaded as well (as seperate graph).
  //  --if SpecUtils::SpectrumType::SecondForeground is specified, then only non-bakcground and
  //    non-calibration spectra will be displayed.
  //  --if SpecUtils::SpectrumType::Background is specified and the number of measurments is greater
  //    than 1, the first spectrum in the file will be loaded while warning user
  //For all cases, if the file contains a calibration measurment, it will not be
  //loaded and the user will be notified of this.
  //Function may throw runtime_error in case of fileModelRow doesnt coorespond
  //  to measement_ptr, or other inconsistencies or failed logic
  //
  //Note that the spectrum should not be assumed to have been loaded after this
  //  function call completes, but may be completed later after some
  //  (asyncronous) interactions with the user.
  //
  //If fileModelRow is negative AND measement_ptr is empty, then current
  //  spectrum will be unloaded
  //if checkIfPreviouslyOpened is specified, then the database will be searched
  //  to see if the user has previously worked with the same spectrum file, and
  //  if so either prompt them if they would like to resume with that work (if
  //  any had taken place) or associate the SpectraFileHeader with that DB
  //  entry if no work had taken place.  If the found matching SpectraFileHeader
  //  has been loaded in the current session, and has not been modified, then
  //  that SpectraFileHeader will be displayed rather than the one passed in.
  //If doPreviousEnergyRangeCheck is true then will be checked if this spectrum
  //  is a candidate to keep the energy calibration the same as the current
  //  foreground, and if it is, the user will be prompted about this.
  //If checkIfAppropriateForViewing is true, then SpecMeas will be checked if
  //  it has multiple binnings specified for the same data, and if so, prompt
  //  the user which one they would like to keep.
  //TODO: modify SpectraFileModel to return row of a given MeasurmentInfo
  //      pointer, which would remove need to pass in fileModelRow into this fcn
  void displayFile( int fileModelRow,
                    std::shared_ptr<SpecMeas> measement_ptr,
                    const SpecUtils::SpectrumType type,
                    bool checkIfPreviouslyOpened,
                    const bool doPreviousEnergyRangeCheck,
                    const VariantChecksToDo viewingChecks
                    );

  /** Returns the file the Spectrum Manager selection is from; nullptr if nothing, or more than
   one file, is selected.
   */
  std::shared_ptr<SpectraFileHeader> selectedFile() const;
  
  /** Returns the files with a file-level row selected in the Spectrum Manager (rows of only
   individual records arent included).
   */
  std::vector<std::shared_ptr<SpectraFileHeader> > getSelectedFiles() const;
  
  /** The sample numbers selected in the Spectrum Manager, for when a single file is selected (see
   `samplesForIndexes(...)` for how a selected file row is interpreted).
   */
  std::set<int> selectedSampleNumbers() const;
  void setDisplayedToSelected();

  void displayIsBeingShown();
  void displayIsBeingHidden();
  
  //clearTempSpectrumInfoCache(): clears the m_tempSpectrumInfoCache after
  //  trying to save them to disk
  void clearTempSpectrumInfoCache();
  
  //addToTempSpectrumInfoCache(...): places the SpecMeas into
  //  m_tempSpectrumInfoCache (if not already in) so it will remain in memorry.
  //  The function then goes through m_tempSpectrumInfoCache and deletes older
  //  SpecMeas objects until memorry taken up is less than sm_maxTempCacheSize.
  void addToTempSpectrumInfoCache( std::shared_ptr<const SpecMeas> meas ) const;
  
  //removeFromSpectrumInfoCache(...): removes the passed in spectrum from
  //  the cache, allowing it to be destructed and memorry be reclaimed.
  //  If saveToDisk is specified then it will be first saved to disk for
  //  later access (to avoid doing this from within the SpecMeas destructor).
  void removeFromSpectrumInfoCache( std::shared_ptr<const SpecMeas> meas,
                                    bool saveToDisk ) const;

  //serializeToTempFile(...): intended to be called right before a
  //  SpecMeas object is expected to be destructed in order to save it to a
  //  temporary file or the database, so that if the user loads it later it can
  //  be read from disk and be in its current state.  Note that this would
  //  happen anyway from the SpecMeas destructor, but this allows it to be more
  //  efficient and to happen in a seperate thread.
  void serializeToTempFile( std::shared_ptr<const SpecMeas> meas ) const;
  void uploadSpectrum();
  
  
  void startSaveSelected();
  
#if( USE_DB_TO_STORE_SPECTRA )
  //setDbEntry(...): analagous to setFile(...)
  int setDbEntry( Wt::Dbo::ptr<UserFileInDb> dbfile,
                  std::shared_ptr<SpectraFileHeader> &header,
                  std::shared_ptr<SpecMeas> &measurement,
                  bool enforceUser );
  
  //checkIfPreviouslyOpened(...): checks if the user has previously opened this
  //  file, and if appropriate prompts them if they would like to use there
  //  last session with the spectrum.
  //The mutex and bool ptr are to avoid a race condition when this function is
  //  called from outside the event loop
  //  (e.g. boost::asio::post( WServer::instance()->ioService(), ...) ),
  //  where the WApplication could get terminated while the function is executing.
  //  The bool indicates if SpecMeasManager has destructed, and if not the mutex
  //  will keep it from destructing.
  void checkIfPreviouslyOpened( const std::string sessionID,
                                std::shared_ptr<SpectraFileHeader> header,
                                SpecUtils::SpectrumType type,
                                std::shared_ptr< std::mutex > mutex,
                                std::shared_ptr<bool> destructed );
  
  
  void showPreviousSpecFileUsesDialog( std::shared_ptr<SpectraFileHeader> header,
                                   const SpecUtils::SpectrumType type,
                                   const std::vector<Wt::Dbo::ptr<UserFileInDb>> &modifiedFiles,
                                   const std::vector<Wt::Dbo::ptr<UserFileInDb>> &unModifiedFiles,
                                   const std::vector<Wt::Dbo::ptr<UserState>> &userStatesWithFile );
  
  
  
  void userCanceledResumeFromPreviousOpened( std::shared_ptr<SpectraFileHeader> header );
  
  //saveToDatabase(...): saves the SpecMeas to the database in another thread;
  //  must be called from a thread where WApplication::instance() is available
  //  to ensure thread safety.
  void saveToDatabase( std::shared_ptr<const SpecMeas> meas ) const;

  
  /** Shows the "Previously Stored States" window; an already open one is replaced, so the window
   lists what is in the database now (e.g. states imported since it was opened).
   */
  void browsePrevSpectraAndStatesDb();

  /** Closes the "Previously Stored States" window, if it is open.  Idempotent. */
  void closePrevSpectraAndStatesDb();
#endif
  
  //Some resources to enable drag-n-drop of spectrum files to various widgets.
  //  Call FileDragUploadResource::addDragNDropToWidget( WWebWidget * ) to
  //  enable a widgets drag-n-drop support.
  FileDragUploadResource *dragNDrop( SpecUtils::SpectrumType type );
  FileDragUploadResource *foregroundDragNDrop();
  FileDragUploadResource *secondForegroundDragNDrop();
  FileDragUploadResource *backgroundDragNDrop();
#if( USE_BATCH_GUI_TOOLS )
  FileDragUploadResource *batchDragNDrop();
#endif

  /** The upload target when the two halves of a detector definition (Detector.dat and
   Efficiency.csv, or a .par and its DETECTOR.txt) are dropped onto the app together; see
   `isDrfPair` in src/js_inline/InterSpec.js.
   */
  FileDragUploadResource *drfDragNDrop();

  /** Whether the file starts like a ZIP archive does. */
  static bool isZipFile( const std::string &path );

  //handleZippedFile:  presents the user with a dialog to extract and use one
  //  of the spectrum files in a zip archive.  Returns true if a valid zip file.
  //  'name' is the display name of the original file, while 'spoolName' is
  //  is the actual file on disk.  If spectrum_type is not SpecUtils::SpectrumType::Foreground,
  //  SpecUtils::SpectrumType::SecondForeground, or SpecUtils::SpectrumType::Background, then user will be given option of what
  //  to open it as.
  //  See #handleFileDrop for 'file'; the dialog holds on to it until it is closed.
  // ToDo: having SpecUtils::SpectrumType potentially be invalid feels very wrong - should fix signature of function up
  bool handleZippedFile( const std::string &name,
                         const std::string &spoolName,
                         const SpecUtils::SpectrumType spectrum_type,
                         std::shared_ptr<const SpooledFile> file = nullptr );
  
  //group should have three buttons coorespnding SpecUtils::SpectrumType::Foreground, SpecUtils::SpectrumType::Background, and
  //  SpecUtils::SpectrumType::SecondForeground.
  //if index is valid, open the file that row cooreponds to; if not, will open
  //  the selected row (if none selected open nothin, but that shouldnt ever
  //  happen)
  void extractAndOpenFromZip( const std::string &spoolName,
                              Wt::WButtonGroup *group,
                              Wt::WTreeView *table,
                              AuxWindow *window,
                              Wt::WModelIndex index );
  
  /** Called by FileDragUploadResource, as files are being uploaded; if file is larger than `sm_minNumBytesShowUploadProgressDialog`,
   then will create a status message dialog, `m_processingUploadDialog`.
   */
  void handleDataRecievedStatus( uint64_t num_bytes_recieved, uint64_t num_bytes_total, SpecUtils::SpectrumType type );
  
  //Handles a file dropped onto the application, or finishes opening files from
  //  filesystem URL.
  //  If 'file' is given, it is held on to for as long as 'spoolName' may still get read, which then usually deletes it;
  //  otherwise the file is not deleted after opening.
  //  Note: This function may return immediately, and do the actual work in a later event of the session.
  //        If you want to complete the parsing/opening of the file before returning, call
  //        #handleFileDropWorker.
  void handleFileDrop( const std::string &name,
                       const std::string &spoolName,
                       SpecUtils::SpectrumType type,
                       std::shared_ptr<const SpooledFile> file = nullptr );
  
  /** Parses + displays a dropped/uploaded spectrum file.

   Must be called in the session, whose application is `app`.

   The caller is responsible for any "please wait" UI feedback and for
   dismissing it when this returns (see `handleFileDrop`, also for `file`).
   */
  void handleFileDropWorker( const std::string &name,
                       const std::string &spoolName,
                       SpecUtils::SpectrumType type,
                       Wt::WApplication *app,
                       std::shared_ptr<const SpooledFile> file = nullptr );

#if( USE_BATCH_GUI_TOOLS )
  /** Shows the batch analysis dialog; wired to the batch drag-n-drop resource. */
  void showBatchDialog();

  /** Shows the batch analysis dialog with `meas` already in the "Input Files" area, and offering
   the option of adding other files currently open in InterSpec.

   If the dialog is already showing, `meas` is added to it (adding the same file twice is a no-op).
   */
  void showBatchDialogForFile( std::shared_ptr<SpecMeas> meas );

  void handleBatchDialogFinished();

  /** Whether the batch analysis dialog is showing. */
  bool isBatchDialogShown() const;
#endif

#if( USE_QR_CODES )
  /** Opens the spectrum of a "RADDATA://G0/..." (or "interspec://G0/...") URI.
   
   The URI may be percent-encoded, or not: the text of some QR codes is not.
   */
  void handleSpectrumUrl( const std::string &url );
  void displaySpectrumQrCode( const SpecUtils::SpectrumType type );
  void multiSpectrumDialogDone();
#endif
  
protected:
  //Called from inside displayFile(...) to see if there are options for
  //  displaying the file the user should select before continuing.
  //
  //Returns true if the user needs to be prompted, false if loading file can
  //  be continued.
  //
  //Throws exception if any input is invalid.
  bool checkForAndPromptUserForDisplayOptions( std::shared_ptr<SpectraFileHeader> header,
                                              std::shared_ptr<SpecMeas> measement_ptr,
                                              const SpecUtils::SpectrumType type,
                                              const bool checkIfPreviouslyOpened,
                                              const bool doPreviousEnergyRangeCheck,
                                              VariantChecksToDo viewingChecks );

  void selectEnergyBinning( const std::string binning,
                            std::shared_ptr<SpectraFileHeader> header,
                            std::shared_ptr<SpecMeas> meas,
                            const SpecUtils::SpectrumType type,
                            const bool checkIfPreviouslyOpened,
                            const bool doPreviousEnergyRangeCheck );
  
  enum class DerivedDataToKeep{ All, RawOnly, DerivedOnly };
  void selectDerivedDataChoice( const DerivedDataToKeep tokeep,
                           std::shared_ptr<SpectraFileHeader> header,
                           std::shared_ptr<SpecMeas> meas,
                           const SpecUtils::SpectrumType type,
                           const bool checkIfPreviouslyOpened,
                           const bool doPreviousEnergyRangeCheck );
  
  /** Displays the file, after the user chose which detectors to use: the detectors in `to_hide` are
   removed from the file if `remove_data` is true (or if not displaying as the foreground), and
   otherwise are just not displayed (see "View" -> "Detectors" menu).  An empty `to_hide` uses all
   detectors.
   */
  void selectVirtualDetectorChoice( const std::set<std::string> to_hide,
                           const bool remove_data,
                           std::shared_ptr<SpectraFileHeader> header,
                           std::shared_ptr<SpecMeas> meas,
                           const SpecUtils::SpectrumType type,
                           const bool checkIfPreviouslyOpened,
                           const bool doPreviousEnergyRangeCheck );
  
  void handleCancelPreviousStatesDialog( AuxWindow *dialog );
  void handleClosePreviousStatesDialogAfterSelect( AuxWindow *dialog );
  
  /** Deletes the dialog, but only if the passed in dialog is the same as `m_processingUploadDialog` */
  void checkCloseUploadDialog( SimpleDialog *dialog, Wt::WApplication *app );
  
private:
  Wt::WContainerWidget *createButtonBar();
  Wt::WContainerWidget *createTreeViewDiv();
  
  /** Which table columns the user wants shown (the "SpecMgrColumns" preference), indexed by
   `SpectraFileModel::DisplayFields`.
   */
  std::vector<bool> shownColumns() const;
  
  /** Shows or hides a table column, saving the choice to the "SpecMgrColumns" preference. */
  void setColumnShown( const int column, const bool shown );
  
  /** Sets the table column widths, and hides the columns the user doesnt want shown. */
  void updateColumnLayout();
  void closeNonSpecFileDialog();

  /** Categorizes a file dropped on the app, when it could not be parsed as a spectrum file.

   Classification is done from the first 1024 bytes of the file only; it never opens dialogs,
   posts to the io_service, or reads past the header.  The dispatcher in `handleNonSpectrumFile`
   uses the result to route to the appropriate handler, which may still ultimately reject the
   file (e.g., header looks like XML, but `parseEccFile` then fails).
   */
  enum class NonSpecFileKind
  {
    Unknown,             ///< no match — caller should return false to indicate file not handled
    Empty,               ///< <128 bytes; user has already been notified
    ReadFailed,          ///< initial header read failed; user has already been notified
    Icd2,                ///< N42 with ICD2 markers
    ArchiveZip,          ///< zip / xlsx / docx / apk / etc
    ArchiveOther,        ///< rar, tar, 7z, gz
    Document,            ///< pdf, ps, tif
    Image,               ///< gif, jpg, png, bmp, svg, heic
    PeakCsvInterSpec,    ///< PeakEasy/InterSpec peak CSV
    PeakCsvGadras,       ///< GADRAS peak CSV
    PeakFitDetPrefsXml,
    DrfRelEffCsv,        ///< single-DRF InterSpec rel-eff CSV
    DrfXml,              ///< single <DetectorPeakResponse> XML
    DrfMultipleCsv,      ///< multi-DRF rel-eff CSV
    DrfGammaQuantCsv,
    CalpFile,
    RelActAutoXml,
    DrfImportFile,       ///< DRF file with options: .ecc, ANGLE, eff. CSV, Detector.dat, .par, DETECTOR.txt
    ShieldingSourceXml,
    SourceLib,
    BatchDecayCsv,       ///< nuclide/activity list for the Batch Decay tool (see DecayBatchCalc::parse_csv)
    ColorThemeJson       ///< color theme exported from the "Color Themes" window (see ColorTheme::toJson)
#if( USE_LLM_INTERFACE )
    , LlmConfigXml       ///< `llm_config.xml` provider/MCP config for the LLM assistant
#endif
  };

  struct NonSpecFileClassification
  {
    /** Ordered list of candidate kinds, most-likely first.  The dispatcher in
     `handleNonSpectrumFile` tries each in turn until one returns "handled" (`true`).
     Empty when the file isn't recognized.

     Most real files match exactly one kind; the list form exists so that header-pattern
     overlaps (e.g., a file that looks XML and also vaguely matches a CSV column pattern)
     don't silently commit to the first guess.  If a handler returns `false`
     ("this isn't actually my file type"), the dispatcher resets the stream and tries
     the next candidate.
     */
    std::vector<NonSpecFileKind> candidates;

    /** Set only when `Image` is among the candidates; static-storage MIME-type string. */
    const char *imageMimeType = nullptr;
  };

  /** Classify a candidate non-spectrum file from its first \p headerLen bytes.

   Pure content-based classification — no app state (foreground / open windows) is considered.
   The dispatcher in `handleNonSpectrumFile` gates state-dependent kinds (peak CSV, CALp,
   RelActAuto, Source.lib) after classification.

   For binary/unambiguous formats (archives, images, documents, ICD2 N42), the result has
   exactly one candidate.  For content-pattern formats (XML, CSV column patterns), every
   matching pattern is appended in priority order so the dispatcher can fall through on
   parse failure.

   @param header   Pointer to a buffer holding the first \p headerLen bytes of the file.
   @param headerLen Number of valid bytes in \p header (≤ 1024 by convention).
   @param fileSize Full file size in bytes.
   */
  NonSpecFileClassification classifyNonSpecFileHeader(
      const uint8_t *header, size_t headerLen, size_t fileSize ) const;

  /** Creates an empty `SimpleDialog`, registers it as `m_nonSpecFileDialog` (replacing any
   prior instance via `closeNonSpecFileDialog`), wires the `finished()` signal to clear the
   member, and adds the standard Close button.  Returns the new dialog.

   No title, body, or undo/redo step is added; callers do that.
   */
  SimpleDialog *createBareNonSpecDialog();

  /** Creates (or replaces) `m_nonSpecFileDialog` with the standard "Not a spectrum file" title,
   the supplied body text, and a Close button, and registers the undo/redo step that re-opens
   the dialog on redo (memory-cached file data for files ≤10 MB).

   \p infile is borrowed and only used synchronously within this call; the helper does not
   retain a reference past return.
   */
  SimpleDialog *showNonSpecInfoDialog( const Wt::WString &bodyText,
                                       const std::string &displayName,
                                       size_t fileSize,
                                       std::ifstream &infile,
                                       SpecUtils::SpectrumType type );

  /** Like \c showNonSpecInfoDialog but uses \c UploadedImgDisplay as the body. */
  SimpleDialog *showImageDialog( const std::string &displayName,
                                 const char *mimeType,
                                 size_t fileSize,
                                 std::ifstream &infile,
                                 SpecUtils::SpectrumType type );

  /** Creates an empty `SimpleDialog`, registers it as `m_nonSpecFileDialog`, and invokes
   \p body with the new dialog.  If \p body returns true, the dialog is left in whatever state
   the body set it to and an undo/redo step is registered when \p registerUndoRedoOnSuccess is
   true.  If \p body returns false, the dialog is torn down cleanly via
   `closeNonSpecFileDialog()` and this method returns false.

   \p infile is borrowed and only used synchronously within this call; the helper does not
   retain a reference past return.  The \p body callable is expected to do the same.
   */
  bool runWithNonSpecDialog( const std::string &displayName,
                             size_t fileSize,
                             std::ifstream &infile,
                             SpecUtils::SpectrumType type,
                             bool registerUndoRedoOnSuccess,
                             std::function<bool(SimpleDialog *)> body );

  /** Reads a CSV of candidate peaks (PeakEasy/InterSpec or GADRAS format) and queues a peak
   fit against the current foreground.  No dialog is shown on success; on parse failure, the
   standard info dialog is shown with the error text.

   \p infile is borrowed and only used synchronously within this call.
   */
  bool tryFitPeaksFromCsv( NonSpecFileKind kind,
                           std::ifstream &infile,
                           const std::string &displayName,
                           size_t fileSize,
                           SpecUtils::SpectrumType type );

  /** Reads a standalone `<PeakFitDetPrefs>` XML and applies it to the current foreground.
   Returns true on success, false on parse failure (so the caller can fall through to other
   classification candidates if any).  Resets the stream on failure.
   */
  bool tryLoadPeakFitDetPrefsXml( std::ifstream &infile );

  /** Reads an InterSpec rel-eff CSV DRF or a `<DetectorPeakResponse>` XML and offers it to
   the user as a DRF.  Returns true if a DRF was offered; false if parsing failed, with the reason in `error_msg`,
   if the file is a DRF.
   */
  bool tryLoadSingleDrf( NonSpecFileKind kind,
                         const std::string &fileLocation,
                         std::ifstream &infile,
                         std::string &error_msg );

  /** Opens the Batch Decay tool populated from a nuclide/activity CSV.  Returns false, having done
   nothing, if the whole file does not parse as batch-decay input (so the next candidate is tried).
   */
  bool tryOpenBatchDecayCsv( std::ifstream &infile, size_t fileSize );

  /** If the file parses as a color theme, opens the "Color Themes" window asking the user to import
   it, and returns true; returns false (with nothing shown) otherwise.
   */
  bool tryImportColorThemeJson( std::ifstream &infile, size_t fileSize );

  /** Registers an undo/redo step on the currently active `m_nonSpecFileDialog` such that
   undo closes the dialog and redo re-opens it.  For files ≤10 MB, file data is cached in
   memory so the redo can re-invoke `handleNonSpectrumFile` against a temporary file; for
   files >64 KB, the cached data is dropped after 5 minutes to bound memory usage.

   No-op if no `UndoRedoManager` is available.
   */
  void registerNonSpecDialogUndoRedo( SimpleDialog *dialog,
                                      const std::string &displayName,
                                      size_t fileSize,
                                      std::ifstream &infile,
                                      SpecUtils::SpectrumType type );
  
protected:
  /** Maps model indexes (file and/or record rows) to the files, and their sample numbers, they
   select.  A file row means all of its records, unless any of its record rows are also in
   `indexes`, in which case only those records are used (e.g., the user selected the file, then
   de-selected some of its records).
   */
  std::map<std::shared_ptr<SpectraFileHeader>,std::set<int>>
                               samplesForIndexes( const Wt::WModelIndexSet &indexes ) const;
  
  /** Connected to `InterSpec::displayedSpectrumChanged()`: makes sure a displayed spectrum file
   is in the file model, adding it if not.  The "Spectrum Files" tab, swapping spectra, stepping
   through samples, and saving states, all require a displayed file to be in the model.
   */
  void ensureInFileModel( const std::shared_ptr<SpecMeas> &meas );
  
  Wt::Core::observing_ptr<AuxWindow> m_spectrumManagerWindow;
  
  /** The Spectrum Manager table.  It is owned by `m_spectrumManagerWindow` while that is open,
   and by `m_parkedTreeView` otherwise; it can only be null during session teardown.
   */
  Wt::Core::observing_ptr<RowStretchTreeView> m_treeView;
  std::unique_ptr<Wt::WWidget> m_parkedTreeView;
  
  std::shared_ptr<SpectraFileModel> m_fileModel;
  Wt::WFileUpload  *m_fileUpload;
  InterSpec   *m_viewer;
  Wt::WContainerWidget *m_spectrumManagertreeDiv;
  
  Wt::WPushButton *m_setButton;
  Wt::WMenuItem  *m_setAsForeground;
  Wt::WMenuItem  *m_setAsBackground;
  Wt::WMenuItem  *m_setAsSecForeground;
  Wt::WPushButton *m_combineToNewFileButton;
  Wt::WPushButton *m_subsetOfMeasToNewFileButton;
  Wt::WPushButton *m_sumSpectraButton;
  Wt::WPushButton *m_saveButton;
  Wt::WPushButton *m_deleteButton;
  Wt::WPushButton *m_removeForeButton;
  Wt::WPushButton *m_removeBackButton;
  Wt::WPushButton *m_removeFore2Button;
  
  Wt::WContainerWidget *m_infoHandler;
  std::vector< std::string > m_labelTags;
  
  std::unique_ptr<FileDragUploadResource> m_foregroundDragNDrop;
  std::unique_ptr<FileDragUploadResource> m_secondForegroundDragNDrop;
  std::unique_ptr<FileDragUploadResource> m_backgroundDragNDrop;
#if( USE_BATCH_GUI_TOOLS )
  std::unique_ptr<FileDragUploadResource> m_batchDragNDrop;
#endif

  /** See #drfDragNDrop. */
  std::unique_ptr<FileDragUploadResource> m_drfDragNDrop;

  /** The widget of the open dialog from #openDrfImportDialog, if any. */
  Wt::Core::observing_ptr<DrfImportWidget> m_drfImportWidget;
  
  Wt::Core::observing_ptr<SimpleDialog> m_multiUrlSpectrumDialog;
  
  //m_sql same as m_viewer->sql();
  std::shared_ptr<DataBaseUtils::DbSession> m_sql;
  
  std::shared_ptr<std::mutex> m_destructMutex;
  std::shared_ptr<bool> m_destructed;
  
  /** Dialog shown when user loads a file that has been previously either explicitly saved state, or automatically saved. */
  Wt::Core::observing_ptr<AuxWindow> m_previousStatesDialog;

#if( USE_DB_TO_STORE_SPECTRA )
  /** The "Previously Stored States" window (File > Previous...); at most one is open. */
  Wt::Core::observing_ptr<DbFileBrowser> m_dbFileBrowser;
#endif
  
  /** Dialog created when a file is uploading, from `handleDataRecievedStatus()`, letting the user know that something is going on.
   On the client-side there is an upload status that is shown, but for large files the upload status in JS can be significantly off from what
   the server is seeing, leading to a potentially long gap between the client-side status, and when the file actually finishes uploading and
   is being parsed (which another dialog will be shown for parsing large files) - so this dialog covers this time gap to keep the user informed.
   */
  Wt::Core::observing_ptr<SimpleDialog> m_processingUploadDialog;
  
  /** Timer used to make sure the dialog is destroyed, even if upload stalls-out; reset in every call to `handleDataRecievedStatus()`,
   with a timeout of 30 seconds.
   
   Did not use a `Wt::WTimer` so we dont effect the DOM when creating and resetting timer, as the WTimer gets inserted into the DOM, and
   maybe also added to the client-side JS (but I didnt check if creating/resetting a WTimer would cause a network request, but a quick glance at
   the Wt source code did look like this might be the case, but also maybe not if its server-side only connection)
   */
  std::unique_ptr<boost::asio::deadline_timer> m_processingUploadTimer;

  /** Dialog created when a non-spectrum file is dropped on the app. */
  Wt::Core::observing_ptr<SimpleDialog> m_nonSpecFileDialog;

#if( USE_BATCH_GUI_TOOLS )
  /** Dialog created when a batch of files is dropped on the app. */
  BatchGuiDialog *m_batchDialog;
#endif
  
#if( !defined(MAX_SPECTRUM_MEMMORY_SIZE_MB) ||  MAX_SPECTRUM_MEMMORY_SIZE_MB < 0 )
  static const size_t sm_maxTempCacheSize = 0;
#else
  static const size_t sm_maxTempCacheSize = 1024 * 1024 * MAX_SPECTRUM_MEMMORY_SIZE_MB;
#endif

  const static size_t sm_minNumBytesShowUploadProgressDialog = 100 * 1024;
  
  mutable std::deque< std::shared_ptr<const SpecMeas> > m_tempSpectrumInfoCache;
};//class SpecMeasManager

#endif
