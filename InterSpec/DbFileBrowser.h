#ifndef DbFileBrowser_h
#define DbFileBrowser_h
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
#include <memory>
#include <vector>

#include <Wt/Core/observing_ptr.hpp>

#include "InterSpec/AuxWindow.h"
#include "InterSpec/InterSpecUser.h"
#include "InterSpec/SpectraFileModel.h"

class GroupBox;

namespace Wt
{
  class WTree;
  class WCheckBox;
  class WPushButton;
}//namespace Wt

namespace SpecUtils{ enum class SpectrumType : int; }

/**
 Widget to hold all the UI components to show the snapshot/spectra (used in both
 load dialog and welcome dialog).
 
 ToDo:
   - add signals when there is an error, or a selection is made
 
 */
class SnapshotBrowser : public Wt::WContainerWidget
{
public:
  SnapshotBrowser( SpecMeasManager *manager,
                   InterSpec *viewer,
                   std::shared_ptr<SpectraFileHeader> header,
                   Wt::WContainerWidget *buttonBar = nullptr );
  
   Wt::Signal<> &finished();
  
  void loadSnapshotSelected();
  void loadSpectraSelected();

  int numSnaphots() const;
  
  /**  Returns query to find user states.
   
   @param user A pointer to the user the state must belong to
   @param session The DbSession to use
   @param header If a non-null (i.e., valid) header is passed in, then the query returns all of the
          snapshots that contain that specific spectrum. If a header is nullptr, then query returns
          all saved states for the user (just the upper level states, not their snapshots).
   @returns All states belonging to the user that contained the specified spectrum file, or if no
          spectrum file was specified, all user saved states.
   
   
   Note, I'm pretty sure you need an active transaction before calling this function - e.g.,
   \code
   DataBaseUtils::DbTransaction transaction( *m_session );
   \endcode
   */
  static Wt::Dbo::collection<Wt::Dbo::ptr<UserState> >
  get_user_states_collection( Wt::Dbo::ptr<InterSpecUser> user,
                              std::shared_ptr<DataBaseUtils::DbSession> &session,
                              std::shared_ptr<const SpectraFileHeader> header );
  
  /** Returns the number of saved states available. */
  static size_t num_saved_states( InterSpec *viewer,
                                 std::shared_ptr<DataBaseUtils::DbSession> session,
                                 std::shared_ptr<const SpectraFileHeader> header );
  
protected:
  void selectionChanged();
  void startDeleteSelected();
  void startEditSelected();
  
  void deleteSelected();

  // The rest is only used with a button bar (the "Previous..." window): sizes, exporting states, and a
  //  select mode to export or delete several states (and unsaved spectra) at once.

  /** Shows a checkbox on each state (and unsaved spectrum) row, and Export/Delete buttons for them. */
  void setSelectMode( const bool select );

  /** Checks, or un-checks, every enabled checkbox. */
  void setAllChecked( const bool checked );

  /** Updates the summary text, the Export/Delete buttons, and what Export writes, from what is checked. */
  void updateCheckedSummary();

  void startDeleteChecked();
  void deleteChecked();

  /** Removes a node, and its descendants, from the tree and from every lookup. */
  void removeTreeNode( Wt::WTreeNode *node );

  /** Reads the states and files that are not in memory after a change to them failed (see `DataBaseUtils::forgetChanges`)
   from the database, as this widget uses them without a transaction. */
  void readFromDbAgain();

  /** The database ids of the spectrum files open in this session now (they can not be deleted). */
  std::set<long long> openFileIds() const;

  /** The checked top-level states (by tree row), and unsaved spectra. */
  std::vector<Wt::WTreeNode *> checkedStateNodes() const;
  std::vector<Wt::WTreeNode *> checkedFileNodes() const;

  /** Bytes of the spectra of a state, or of a top-level state with its tags and auto-saved work. */
  size_t stateBytes( const Wt::Dbo::ptr<UserState> &state, const bool withChildren ) const;

  /** Bytes of the unsaved spectra still listed. */
  size_t unsavedBytes() const;

  /** The label of the "unsaved spectra" node, with how many there are and their size. */
  void updateUnsavedNodeLabel();

  /** Serves a package of saved states, and of unsaved spectra (see UserStatePackage), generated when requested. */
  class ExportResource;
  
  std::map < Wt::WTreeNode *, Wt::Dbo::ptr < UserState > > m_UserStateLookup;
  std::map < Wt::WTreeNode *, Wt::Dbo::ptr < UserFileInDb > > m_UserFileInDbLookup;
  
  void addSpectraNodes(Wt::Dbo::collection< Wt::Dbo::ptr<UserState> >::const_iterator versionIterator, Wt::WTreeNode *versionNode);

  /** Adds a node for one of a states spectrum files; `roleTxt` is e.g. "Foreground", or "not displayed". */
  void addSpectrumNode( Wt::WTreeNode *stateNode, const Wt::Dbo::ptr<UserFileInDb> &file, const Wt::WString &roleTxt );
  
  std::shared_ptr<SpecMeas> retrieveMeas( const int dbid );
  
  std::shared_ptr<DataBaseUtils::DbSession> m_session;
  SpecMeasManager  *m_manager;
  InterSpec        *m_viewer;
  Wt::WPushButton  *m_loadSnapshotButton;
  Wt::WPushButton  *m_loadSpectraButton;
  Wt::WPushButton  *m_renameButton;
  std::shared_ptr<Wt::WButtonGroup> m_buttonGroup;
  GroupBox *m_buttonbox;
  Wt::WTree        *m_snapshotTable;
  Wt::WText        *m_descriptionLabel;
  Wt::WText        *m_timeLabel;
  Wt::WGridLayout  *m_relatedSpectraLayout;
  std::shared_ptr<SpectraFileHeader> m_header;
  
  Wt::Signal<> m_finished;
  Wt::Core::observing_ptr<AuxWindow> m_editWindow;
  
  int m_nrows;

  /** A button bar was given: rows can be edited, exported, and deleted. */
  bool m_manageMode;

  /** For the export resources only (they run off the session thread); never used by this widget. */
  std::shared_ptr<DataBaseUtils::DbSession> m_exportSql;

  std::map<long long,size_t> m_fileBytes;   ///< spectrum file id -> bytes stored
  std::map<long long,size_t> m_stateBytes;  ///< top-level state id -> bytes, with its tags and auto-saved work

  /** State id -> its other (not displayed) files, ordered by id (see `UserState::otherFiles`). */
  std::map<long long,std::vector<Wt::Dbo::ptr<UserFileInDb>>> m_otherFiles;

  std::map<Wt::WTreeNode *,Wt::WCheckBox *> m_stateChecks;  ///< top-level state rows
  std::map<Wt::WTreeNode *,Wt::WCheckBox *> m_fileChecks;   ///< unsaved spectrum rows
  std::set<long long> m_openFileIds;        ///< spectrum files open in this session (not exportable, or deletable)

  Wt::WTreeNode *m_unsavedNode;
  Wt::WCheckBox *m_unsavedAllCheck;
  Wt::WCheckBox *m_selectModeCb;
  Wt::WText *m_summaryTxt;
  Wt::WContainerWidget *m_allNone;
  Wt::WPushButton *m_exportBtn;
  Wt::WPushButton *m_deleteBtn;
};//class SnapshotBrowser


/** Widget that displays the passed-in spectra in the database, so the user can choose if
 they want to load any of them.
 
 @param modifiedFiles The files in the database to display
 @param type How to load the selected spectrum as (foreground, background, secondary)
 @param model The SpectraFileModel to use for performing operations
 @param manager The SpecMeasManager to use for performing operations
 @param header The optional SpectraFileHeader to remove when loading a database entry file.
 @param parent The Wt parent of this widget
 
 TODO: Make this a MVC widget (e.g., a WTableView) so we can potentially display all users spectra files in the database, without putting a million things into the DOM.  Not sure if we should then make it backed by a DB query, or a vector holding all informations.  This would let us have it be sortable, etc.  Would need to implement a custom delegate, at least for the load column.  After doing this we should make DbFileBrowser have the same imlementation as SpecMeasManager::showPreviousSpecFileUsesDialog(), so users can browse all their auto-saved spectra.  Then we should also maybe let users filter thier selection and such.
 */
class AutosavedSpectrumBrowser : public Wt::WContainerWidget
{
public:
  AutosavedSpectrumBrowser( const std::vector<Wt::Dbo::ptr<UserFileInDb>> &modifiedFiles,
                            SpecUtils::SpectrumType type,
                            SpectraFileModel *model,
                            SpecMeasManager *manager,
                            std::shared_ptr<SpectraFileHeader> header );
  
  Wt::Signal<> &loadedASpectrum();
  
protected:
  void entryWasLoaded();
  
  Wt::Signal<> m_loadedASpectrum;
};//class AutosavedSpectrumBrowser


/**
 Main class to load snapshot/spectra.  Uses SnapshotBrowser to fill in the UI
 */
class DbFileBrowser : public AuxWindow
{
  friend class AuxWindow;

public:
  int numSnapshots() const;

protected:
  // Constructor is protected; use AuxWindow::make<DbFileBrowser>() to create.
  DbFileBrowser( SpecMeasManager *manager, InterSpec *viewer,
                 std::shared_ptr<SpectraFileHeader> header );

  SnapshotBrowser *m_factory;
};

#endif //DbFileBrowser_h
