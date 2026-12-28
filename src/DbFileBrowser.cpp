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

#include <sstream>
#include <functional>

#include <Wt/WTree.h>
#include <Wt/WText.h>
#include <Wt/Utils.h>
#include <Wt/WImage.h>
#include <Wt/WLabel.h>
#include <Wt/WAnchor.h>
#include <Wt/WServer.h>
#include <Wt/Dbo/ptr.h>
#include <Wt/WCheckBox.h>
#include <Wt/WLineEdit.h>
#include <Wt/WMenuItem.h>
#include <Wt/WResource.h>
#include <Wt/Http/Response.h>
#include <Wt/WTextArea.h>
#include <Wt/WTreeNode.h>
#include <Wt/WIconPair.h>
#include <Wt/WModelIndex.h>
#include <Wt/WGridLayout.h>
#include <Wt/WPushButton.h>
#include <Wt/WApplication.h>
#include <Wt/WEnvironment.h>
#include <Wt/WButtonGroup.h>
#include <Wt/WRadioButton.h>


#include "InterSpec/AuxWindow.h"
#include "InterSpec/InterSpec.h"
#include "InterSpec/SimpleDialog.h"
#include "InterSpec/InterSpecApp.h"
#include "InterSpec/WarningWidget.h"
#include "InterSpec/DbFileBrowser.h"
#include "InterSpec/GroupBox.h"
#include "InterSpec/DataBaseUtils.h"
#include "InterSpec/SpecMeasManager.h"
#include "InterSpec/WidgetUtils.h"
#include "InterSpec/SpectraFileModel.h"
#include "InterSpec/UserStatePackage.h"
#include "InterSpec/RowStretchTreeView.h"
#include "InterSpec/UserLibraryPackage.h"


using namespace std;
using namespace Wt;

namespace
{
  // The time and snapshot descriptions, if totally blank, take up no space, so if you select the
  //  bottom most snapshot, then suddenly the time/description will take up space, shrinking the
  //  table, and causing newly selected state to not be visible.  A way to fix this is to always
  //  have the time/description take up space via a "&nbsp;", but I'm not sure I like all this
  //  wasted space, so we'll leave this kinda wierdness alone for now
  const char * const ns_empty_descrip_label = "";// "&nbsp;";


  /** Adds a checkbox (shown only in select mode, by CSS) before a tree row's label.  Clicking it does
   not select (or, double-clicking, load) the row.
   */
  WCheckBox *add_row_checkbox( WTreeNode *node )
  {
    WText * const label = node ? node->label() : nullptr;
    WContainerWidget * const row = label ? dynamic_cast<WContainerWidget *>( label->parent() ) : nullptr;
    if( !row )
      return nullptr;

    WCheckBox *cb = row->insertBefore( std::make_unique<WCheckBox>(), label );
    cb->addStyleClass( "SnapshotSelectCb" );
    cb->clicked().preventPropagation();
    cb->doubleClicked().preventPropagation();
    return cb;
  }//add_row_checkbox(...)
}//namespace


/** Writes a package of saved states, and of spectrum files that are not part of a state
 (UserStatePackage::writePackage), when requested.  Runs off the session thread, so it holds only plain
 values and a database session nothing else uses.
 */
class SnapshotBrowser::ExportResource : public Wt::WResource
{
public:
  ExportResource( std::shared_ptr<DataBaseUtils::DbSession> sql, const long long userId,
                  std::vector<long long> stateIds, std::vector<long long> fileIds, const std::string &filename )
    : WResource(),
      m_sql( std::move( sql ) ),
      m_userId( userId ),
      m_stateIds( std::move( stateIds ) ),
      m_fileIds( std::move( fileIds ) ),
      m_sessionId( wApp ? wApp->sessionId() : string() )
  {
    suggestFileName( WString::fromUTF8( filename ), ContentDisposition::Attachment );
  }

  virtual ~ExportResource()
  {
    beingDeleted();
  }

  virtual void handleRequest( const Wt::Http::Request &, Wt::Http::Response &response ) override
  {
    try
    {
      if( !m_sql )
        throw runtime_error( "the database is not available" );

      // Not "application/zip": browsers and download managers may unzip it, or add ".zip".
      response.setMimeType( "application/octet-stream" );

      // Every state and spectrum file is read (and the package's size checked) before anything is written,
      //  so a failure is still an error response.
      UserStatePackage::writePackage( *m_sql, m_userId, m_stateIds, m_fileIds, response.out() );
    }catch( std::exception &e )
    {
      cerr << "SnapshotBrowser::ExportResource: " << e.what() << endl;
      response.setStatus( 500 );
      response.setMimeType( "text/plain" );
      response.out() << "Could not export: " << e.what();

      const string msg = e.what();
      Wt::WServer * const server = Wt::WServer::instance();
      if( server && !m_sessionId.empty() )
      {
        server->post( m_sessionId, [msg](){
          passMessage( WString::tr("sb-export-failed").arg( Wt::Utils::htmlEncode( WString::fromUTF8( msg ) ) ),
                       WarningWidget::WarningMsgHigh );
          if( wApp )
            wApp->triggerUpdate();
        } );
      }//if( server )
    }//try / catch
  }//handleRequest(...)

private:
  const std::shared_ptr<DataBaseUtils::DbSession> m_sql;
  const long long m_userId;
  const std::vector<long long> m_stateIds;
  const std::vector<long long> m_fileIds;  ///< spectrum files that are not part of a state
  const std::string m_sessionId;
};//class SnapshotBrowser::ExportResource


namespace
{
/** A class representing a spectrum file in the database; it displays very basic information
 about the spectrum file, and allows the user the ability to load it into InterSpec
 */
class DbSpecFileItem : public WContainerWidget
{
public:
  DbSpecFileItem( SpecUtils::SpectrumType type,
                  SpectraFileModel *model,
                  SpecMeasManager *manager,
                  Dbo::ptr<UserFileInDb> dbentry,
                  std::shared_ptr<SpectraFileHeader> header )
  : WContainerWidget(),
  m_type( type ),
  m_model( model ),
  m_manager( manager ),
  m_dbentry( dbentry ),
  m_header( header ),
  m_loadedASelection()
  {
    if( !m_dbentry || !m_model )
      throw runtime_error( "DbSpecFileItem: invalid input or no wApp" );
    
    addStyleClass( "DbSpecFileItem" );
    InterSpec *viewer = InterSpec::instance();
    if( viewer )
      viewer->useMessageResourceBundle( "DbFileBrowser" );
    
    const int secondsOffset = wApp->environment().timeZoneOffset().count() * 60;
    Wt::WDateTime uploadTime = dbentry->uploadTime.addSecs(secondsOffset);
    
    WString msg;
    if( dbentry->userHasModified )
      msg = WString::tr("sb-loaded-modified-label").arg( uploadTime.toString( DATE_TIME_FORMAT_STR ) );
    else
      msg = WString::tr("sb-loaded-label").arg( uploadTime.toString( DATE_TIME_FORMAT_STR ) );
    
    WText *txt = addNew<WText>( msg );
    txt->addStyleClass( "DbSpecFileItemTxt" );

    WPushButton *button = addNew<WPushButton>( WString::tr("sb-resume-from-btn") );
    button->addStyleClass( "DbSpecFileItemButton" );
    button->clicked().connect( this, &DbSpecFileItem::dorevert );
    button->setFocus();
  }//DbSpecFileItem(...)
  
  
  void dorevert()
  {
    assert( wApp );
    
    if( !m_header || m_dbentry->userHasModified )
    {
      if( m_header )
        m_header->setNotACandiateForSavingToDb();
      
      // We display the resumed copy first, then put it in place of the just-opened copy
      //  (`m_header`) anywhere else that is still displayed (e.g., as background), and then remove
      //  the just-opened copy, so nothing displayed is left out of the file model.
      const shared_ptr<SpecMeas> justOpened = m_header ? m_header->measurementIfInMemory() : nullptr;
      const auto removeJustOpened = [this, justOpened]( const shared_ptr<SpecMeas> &resumed ){
        if( !m_header )
          return;
        m_manager->displayInPlaceOf( justOpened, resumed );
        m_manager->removeFile( m_header, true );
      };
      
      //go through and make sure file isnt already open
      for( int row = 0; row < m_model->rowCount(); ++row )
      {
        std::shared_ptr<SpectraFileHeader> header = m_model->fileHeader( row );
        Wt::Dbo::ptr<UserFileInDb> entry = header ? header->dbEntry() : Wt::Dbo::ptr<UserFileInDb>();
        
        if( (header != m_header) && entry && (entry.id() == m_dbentry.id()) )
        {
          std::shared_ptr<SpecMeas> measurement = header->parseFile();
          m_manager->displayFile( row, measurement, m_type, false, false, SpecMeasManager::VariantChecksToDo::None );
          removeJustOpened( measurement );
          m_loadedASelection.emit();
          
          return;
        }//if( entry.id() == m_dbentry.id() )
      }//for( int row = 0; row < m_model->rowCount(); ++row )
      
      try
      {
        std::shared_ptr< SpectraFileHeader > header;
        std::shared_ptr< SpecMeas >  measurement;
        const int modelRow = m_manager->setDbEntry( m_dbentry, header, measurement, true );
        m_manager->displayFile( modelRow, measurement, m_type, false, false, SpecMeasManager::VariantChecksToDo::None );
        removeJustOpened( measurement );
        m_loadedASelection.emit();
      }catch( exception &e )
      {
        cerr << "\n\nDbSpecFileItem::dorevert()\n\tCaught: " << e.what() << "\n\n";
        passMessage( WString::tr("sb-err-displaying-measurement"),
                    WarningWidget::WarningMsgHigh );
      }//try / catch
    }else
    {
      m_header->setDbEntry( m_dbentry );
    }//if( m_dbentry->userHasModified )
  }//void dorevert()
  
  ~DbSpecFileItem() noexcept(true)
  {
    try
    {
      m_dbentry.reset();
    }catch(...)
    {
      cerr << "DbSpecFileItem destructor caught exception doing m_dbentry.reset()" << endl;
    }
    
    try
    {
      m_header.reset();
    }catch(...)
    {
      cerr << "DbSpecFileItem destructo caught exception doing m_header.reset()" << endl;
    }
  }//~DbSpecFileItem()
  
  SpecUtils::SpectrumType m_type;
  SpectraFileModel *m_model;
  SpecMeasManager *m_manager;
  Dbo::ptr<UserFileInDb> m_dbentry;
  std::shared_ptr<SpectraFileHeader> m_header;
  Wt::Signal<> m_loadedASelection;
};//class DbSpecFileItem

}//namespace



DbFileBrowser::DbFileBrowser( SpecMeasManager *manager,
                              InterSpec *viewer,
                              std::shared_ptr<SpectraFileHeader> header)
: AuxWindow( WString::tr("smm-prev-states-window-title"),
            (AuxWindowProperties::DisableCollapse
            | AuxWindowProperties::EnableResize
            | AuxWindowProperties::SetCloseable) ),
  m_factory( nullptr )
{
  wApp->useStyleSheet( "InterSpec_resources/DbFileBrowser.css" );
  
  if( viewer )
    viewer->useMessageResourceBundle( "DbFileBrowser" );
  
  WGridLayout *layout = stretcher();
  layout->setContentsMargins(0, 0, 0, 0);
  
  try
  {
    auto factoryOwner = std::make_unique<SnapshotBrowser>( manager, viewer, header, footer() );
    m_factory = factoryOwner.get();
    layout->addWidget( std::move(factoryOwner), 0, 0 );

    m_factory->finished().connect( this, &AuxWindow::deleteSelf );
  }catch( std::exception &e )
  {
    m_factory = nullptr;
    layout->addWidget( std::make_unique<WText>( WString::tr("sb-err-creating-browser").arg(e.what()) ), 0, 0 );
  }catch( ... )
  {
    layout->addWidget( std::make_unique<WText>( WString::tr("sb-unexpected-issue") ), 0, 0 );
  }
  
  WPushButton *cancel = addCloseButtonToFooter();
  cancel->clicked().connect( this, &AuxWindow::hide );
  
  rejectWhenEscapePressed();
  
  finished().connect( this, &AuxWindow::deleteSelf );

  const int width = std::min( 500, static_cast<int>(0.95*viewer->renderedWidth()) );
  const int height = std::min( 475, static_cast<int>(0.95*viewer->renderedHeight()) );
  resize( WLength(width), WLength(height) );
  
  centerWindow();
  show();
}//DbFileBrowser


int DbFileBrowser::numSnapshots() const
{
  return m_factory ? m_factory->numSnaphots() : 0;
}


Dbo::collection< Dbo::ptr<UserState> >
SnapshotBrowser::get_user_states_collection( Dbo::ptr<InterSpecUser> user,
                                             std::shared_ptr<DataBaseUtils::DbSession> &session,
                                             std::shared_ptr<const SpectraFileHeader> header )
{
  Dbo::collection< Dbo::ptr<UserState> > query;
  
  if( !session || !user )
    return query;
  
  if( header && !header->m_uuid.empty())
  { //uuid filter for snapshots with foreground uuid
    const char *stateQueryTxt = "A.InterSpecUser_id = ? AND A.StateType = ? AND A.SnapshotTagParent_id IS NULL";
    query = session->session()->query<Dbo::ptr<UserState> >(
              "SELECT DISTINCT A FROM UserState A JOIN UserFileInDb B "
              "ON (A.ForegroundId = B.id OR A.BackgroundId = B.id OR A.SecondForegroundId = B.id"
              " OR B.OtherFileOfState_id = A.id) "
              "AND B.UUID = ? "
              "LEFT JOIN UserState C "
              "ON (C.ForegroundId = B.id OR C.BackgroundId = B.id OR C.SecondForegroundId = B.id) "
              "AND C.SnapshotTagParent_id = A.id")
            .bind(header->m_uuid)
            .where(stateQueryTxt)
            .bind( user.id() )
            .bind(int(UserState::kUserSaved));
  }else
  {
    //No related hash/uuid filtering
    const char *stateQueryTxt = "InterSpecUser_id = ? AND StateType = ? AND SnapshotTagParent_id IS NULL";
    query = session->session()->find<UserState>()
            .where( stateQueryTxt )
            .bind( user.id() ).bind(int(UserState::kUserSaved));
  }//uuid filter for snapshots with foreground uuid
  
  return query;
}//get_user_states_collection(...)


size_t SnapshotBrowser::num_saved_states( InterSpec *viewer,
                                          shared_ptr<DataBaseUtils::DbSession> session,
                                          shared_ptr<const SpectraFileHeader> header )
{
  if( !session || !viewer )
    return 0;
  
  size_t num_states = 0;
  
  try
  {
    DataBaseUtils::DbTransaction transaction( *session );
    
    Dbo::collection< Dbo::ptr<UserState> > query = SnapshotBrowser::get_user_states_collection( viewer->user(), session, header );
    
    num_states = query.size();
    
    transaction.commit();
  }catch( std::exception &e )
  {
    cerr << "\n\n\nSnapshotBrowser::num_saved_states: caught exception I wasnt expecting to:\n\t" << e.what() << "\n\n\n" << endl;
  }//
  
  return num_states;
}//size_t num_saved_states(...)


/*
SnapshotBrowser is the refactored class to create the UI for loading snapshot/spectra
*/
SnapshotBrowser::SnapshotBrowser( SpecMeasManager *manager,
                                  InterSpec *viewer,
                                  std::shared_ptr<SpectraFileHeader> header,
                                  Wt::WContainerWidget *buttonBar )
  : WContainerWidget(),
    m_manager( manager ),
    m_viewer( viewer ),
    m_loadSnapshotButton( nullptr ),
    m_loadSpectraButton( nullptr ),
    m_buttonGroup( nullptr ),
    m_buttonbox( nullptr ),
    m_snapshotTable( nullptr ),
    m_descriptionLabel( nullptr ),
    m_timeLabel( nullptr ),
    m_relatedSpectraLayout( nullptr ),
    m_header( header ),
    m_finished(),
    m_editWindow( nullptr ),
    m_nrows( 0 ),
    m_manageMode( buttonBar != nullptr ),
    m_exportSql( nullptr ),
    m_unsavedNode( nullptr ),
    m_unsavedAllCheck( nullptr ),
    m_selectModeCb( nullptr ),
    m_summaryTxt( nullptr ),
    m_allNone( nullptr ),
    m_exportBtn( nullptr ),
    m_deleteBtn( nullptr )
{
  wApp->useStyleSheet( "InterSpec_resources/DbFileBrowser.css" );
  
  addStyleClass( "SnapshotBrowser" );
  m_viewer->useMessageResourceBundle( "DbFileBrowser" );
  
  const int secondsOffset = wApp->environment().timeZoneOffset().count() * 60;
  std::unique_ptr<WContainerWidget> ownedFooter;
  WContainerWidget *footer = buttonBar;
  if( !footer )
  {
    ownedFooter = std::make_unique<WContainerWidget>();
    footer = ownedFooter.get();
  }

  footer->addStyleClass( "SnapshotBrowserFooter" );
  
  WGridLayout *layout = setLayout( std::make_unique<WGridLayout>() );
  layout->setContentsMargins( 0, 0, 0, 0 );
  layout->setVerticalSpacing( 0 );
  
  //We have to create a independent Dbo::Session for this class since the
  //  m_viewer->m_user.session() could be used in other threads, messing
  //  things up (Dbo::Session is not thread safe).
  m_session.reset( new DataBaseUtils::DbSession( *m_viewer->sql() ) );

  if( m_manageMode )
  {
    try
    {
      m_exportSql = std::make_shared<DataBaseUtils::DbSession>( *m_viewer->sql() );
    }catch( std::exception &e )
    {
      cerr << "SnapshotBrowser: could not open a database session for exports: " << e.what() << endl;
    }

    // Spectrum files open now: listed as unsaved spectra, they can not be deleted.
    m_openFileIds = openFileIds();
  }//if( m_manageMode )
  
  int row = 0;
  if( m_header && !m_header->m_uuid.empty() )
  {
    {
      auto txtOwner = std::make_unique<WText>( WString::tr("sb-resume-from-prev") );
      txtOwner->addStyleClass( "ResumeWorkTxt" );
      layout->addWidget( std::move(txtOwner), row++, 0 );
    }
  }//if( we want to load a specific state )
  
  try
  {
    Dbo::ptr<InterSpecUser> user = m_viewer->user();
    auto tablecontainerOwner = std::make_unique<WContainerWidget>();
    WContainerWidget *tablecontainer = tablecontainerOwner.get();

    {
      auto snapshotTableOwner = std::make_unique<WTree>();
      m_snapshotTable = snapshotTableOwner.get();
      m_snapshotTable->addStyleClass( "SnapshotTable" );

      WGridLayout *tablelayout = tablecontainer->setLayout( std::make_unique<WGridLayout>() );
      tablelayout->setContentsMargins( 0, 0, 0, 0 );
      tablelayout->setVerticalSpacing( 0 );
      tablelayout->addWidget( std::move(snapshotTableOwner), 0, 0 );
      tablelayout->setRowStretch(0, 1);
      tablelayout->setColumnStretch(0, 1);
    }

    m_snapshotTable->itemSelectionChanged().connect( this, &SnapshotBrowser::selectionChanged );

    {
      auto rootOwner = std::make_unique<Wt::WTreeNode>( "Root" );
      Wt::WTreeNode *root_raw = rootOwner.get();
      m_snapshotTable->setTreeRoot( std::move(rootOwner) );
      root_raw->expand();
    }
    m_snapshotTable->setSelectionMode(Wt::SelectionMode::Single);
    m_snapshotTable->treeRoot()->setNodeVisible( false ); //makes the tree look like a table! :)
    Wt::WTreeNode *root = m_snapshotTable->treeRoot();
    
    DataBaseUtils::DbTransaction transaction( *m_session );

    // The other (not displayed) files of all the states, looked up once
    m_otherFiles.clear();
    if( user )
    {
      Dbo::collection<Dbo::ptr<UserFileInDb>> other_files = m_session->session()->find<UserFileInDb>()
        .where( "InterSpecUser_id = ? AND OtherFileOfState_id IS NOT NULL" )
        .bind( user.id() )
        .orderBy( "id" );
      for( const Dbo::ptr<UserFileInDb> &file : other_files )
        m_otherFiles[file->otherFileOfState.id()].push_back( file );
    }//if( user )

    if( m_manageMode && user )
    {
      m_fileBytes = UserStatePackage::spectrumFileBytes( *m_session->session(), user.id() );
      m_stateBytes = UserStatePackage::stateBytes( *m_session->session(), user.id(), m_fileBytes );
    }
    
    Dbo::collection< Dbo::ptr<UserState> > query = SnapshotBrowser::get_user_states_collection( user, m_session, m_header );
    
    // If we are displaying all user states, lets also display auto-saved spectra not associated
    //   with a saved-state
    size_t num_autosaved_spectra = 0;
    Dbo::collection< Dbo::ptr<UserFileInDb> > autosaved_files_query;
    if( !m_header || m_header->m_uuid.empty() )
    {
      autosaved_files_query = m_session->session()->find<UserFileInDb>()
        .where( "InterSpecUser_id = ? AND IsPartOfSaveState = 0 AND SnapshotParent_id IS NULL" )
        .bind( user.id() );
      
      num_autosaved_spectra = autosaved_files_query.size();
    }//
    
    m_nrows = static_cast<int>( query.size() ); //save for future query
    if( num_autosaved_spectra )
      m_nrows += 1;
    
    if( m_nrows == 0 )
      layout->addWidget( std::make_unique<WLabel>( WString::tr("sb-no-saved-states") ), row++, 0 );
    
    //Some sudo-styling for if we want to style this - or if we implement this as a WTreeView
    //  most of this styling comes along much easier (so I think this should be what is done
    //  sometime in the future).
    //if( !wApp->styleSheet().isDefined("snapshotrow") )
    //{
    //  // We would add these rules to InterSpec.css
    //  wApp->styleSheet().addRule( "li.SnapshotRow > .Wt-item", "height: 30px; line-height: 30px;", "snapshotrow" );
    //  wApp->styleSheet().addRule( ".SnapshotRow", "text-overflow: ellipsis; white-space: nowrap; overflow: hidden;" );
    //  wApp->styleSheet().addRule( ".SnapshotRow .Wt-expand", "height: 30px; padding-top: 5px" );
    //  wApp->styleSheet().addRule( ".SnapshotRow div.Wt-item.Wt-trunk,"
    //                              ".Wt-tree.Wt-trunk,"
    //                              ".Wt-tree .Wt-item.Wt-trunk",
    //                              "background-image: none !important;" );
    //  //Make table alternate row colors using:
    //  wApp->styleSheet().addRule( "ul.Wt-root > li.SnapshotRow", "color: white; background: rgb(41,42,44) !important;" );
    //  wApp->styleSheet().addRule( "ul.Wt-root > li.SnapshotRow:nth-child(odd)", "background: rgb(30,32,34) !important;" );
    //}
    
    auto spectrumLoaderCallback = [this](){ loadSpectraSelected(); };
    
    // First we will add a node to show auto-saved spectra not associated with a save-state
    if( num_autosaved_spectra )
    {
      size_t num_unsaved = 0;
      auto unsavedNodeOwner = std::make_unique<Wt::WTreeNode>( WString::tr("sb-unsaved-spectra-parent-node-label") );
      Wt::WTreeNode *unsavedNode = root->addChildNode( std::move(unsavedNodeOwner) );
      unsavedNode->setChildCountPolicy( Wt::ChildCountPolicy::Enabled );
      unsavedNode->setToolTip( WString::tr("sb-tt-unsaved-spectra-node") );
      m_unsavedNode = unsavedNode;

      if( m_manageMode )
      {
        m_unsavedAllCheck = add_row_checkbox( unsavedNode );
        if( m_unsavedAllCheck )
        {
          m_unsavedAllCheck->setToolTip( WString::tr("sb-tt-select-all-unsaved") );
          m_unsavedAllCheck->changed().connect( this, [this](){
            for( pair<WTreeNode * const,WCheckBox *> &cb : m_fileChecks )
            {
              if( cb.second->isEnabled() )
                cb.second->setChecked( m_unsavedAllCheck->isChecked() );
            }
            updateCheckedSummary();
          } );
        }//if( m_unsavedAllCheck )
      }//if( m_manageMode )
      
      for( Dbo::collection<Dbo::ptr<UserFileInDb>>::const_iterator file_iter = autosaved_files_query.begin();
          file_iter != autosaved_files_query.end(); ++file_iter )
      {
        ++num_unsaved;
        Dbo::ptr<UserFileInDb> file = *file_iter;
        
        Wt::WDateTime uploadTime = file->uploadTime.addSecs(secondsOffset);
        
        WString txt = WString::tr("sb-unsaved-spectrum-node")
          .arg(file->filename)
          .arg( uploadTime.toString(DATE_TIME_FORMAT_STR) );
        
        // Plain text: the file name is the user's (or from a package), not markup.
        Wt::WTreeNode *spectraNode = unsavedNode->addChildNode( std::make_unique<Wt::WTreeNode>( WString() ) );
        if( spectraNode->label() )
        {
          spectraNode->label()->setTextFormat( Wt::TextFormat::Plain );
          spectraNode->label()->setText( txt );
        }
        
        WString tt = WString::tr("sb-tt-unsaved-spectrum-node")
          .arg( file->filename )
          .arg( file->measurementsStartTime.toString(DATE_TIME_FORMAT_STR) )
          .arg( uploadTime.toString(DATE_TIME_FORMAT_STR) )
          .arg( file->numSamples )
          .arg( file->totalRealTime );
        spectraNode->setToolTip( tt );
        
        spectraNode->setChildCountPolicy( Wt::ChildCountPolicy::Disabled );
        
        WText *label = spectraNode->label();
        WContainerWidget *row = label ? dynamic_cast<WContainerWidget *>(label->parent()) : nullptr;
        assert( row );
        if( row )
        {
          row->doubleClicked().connect( this, [this, spectrumLoaderCallback, spectraNode](){
            const set<WTreeNode *> sets = m_snapshotTable->selectedNodes();
            if( !sets.empty() && ((*begin(sets)) == spectraNode) )
              spectrumLoaderCallback();
          } );
        }//if( rowDiv )
        
        m_UserFileInDbLookup[spectraNode] = file;

        if( m_manageMode )
        {
          WCheckBox * const cb = add_row_checkbox( spectraNode );
          if( cb )
          {
            m_fileChecks[spectraNode] = cb;
            if( m_openFileIds.count( file.id() ) )
            {
              cb->disable();
              cb->setToolTip( WString::tr("sb-tt-file-open") );
            }
            cb->changed().connect( this, &SnapshotBrowser::updateCheckedSummary );
          }
        }//if( m_manageMode )
      }//for( loop over unsaved spectra )

      if( m_manageMode )
        updateUnsavedNodeLabel();
      
      // Only expand the node these spectra are under, if we dont have any explicitly saved states
      if( m_nrows <= 1 )
        unsavedNode->expand();
      else
        unsavedNode->collapse();
    }//if( we also want to show auto-saved spectra not associated with a save-state )
    
    auto stateLoaderCallback = [this](){ loadSnapshotSelected(); };
    
    // Now list the explicitly saved states
    for( Dbo::collection< Dbo::ptr<UserState> >::const_iterator snapshot_iter = query.begin();
        snapshot_iter != query.end(); ++snapshot_iter )
    {
      const Dbo::ptr<UserState> &snapshot = *snapshot_iter;
      // Names are user text (maybe from someone else's package), not markup: the label is made plain
      //  before it is given the name.
      Wt::WTreeNode *snapshotNode = root->addChildNode( std::make_unique<Wt::WTreeNode>( WString() ) );
      if( snapshotNode->label() )
      {
        snapshotNode->label()->setTextFormat( Wt::TextFormat::Plain );
        snapshotNode->label()->setText( snapshot->name );
      }
    
      //snapshotNode->addStyleClass( "SnapshotRow" );
      
      // We will go-around Wt::WTreeNode API to hack in a way to customize display and options
      //  each row in the table can have by assuming the row is implemented as a WContainerWidget,
      //  which seems to always be true, at least for Wt 3.3.4.
      // \TODO: sub-class WTreeNode in order to allow customization, which is probably a cleaner
      //       solution, or we could use a WTreeView instead of WTree, which is probably best
      //       solution.
      WContainerWidget *rowDiv = nullptr;
      if( snapshotNode->label() )
        rowDiv = dynamic_cast<WContainerWidget *>( snapshotNode->label()->parent() );
      
      if( !rowDiv && snapshotNode->label() )
      {
        //In case Wt changes in new versions
#if( PERFORM_DEVELOPER_CHECKS )
        log_developer_error( __func__, "nsnapshotNode->label()->parent() Is Not a WContainerWidget" );
#endif
        cerr << "\n\nsnapshotNode->label()->parent() Is Not a WContainerWidget\n\n" << endl;
      }//if( Wt has changed with new version )
      
      // Add ability to double click on a row to load this state
      if( rowDiv )
      {
        rowDiv->doubleClicked().connect( this, [this,stateLoaderCallback,snapshotNode](){
          const set<WTreeNode *> sets = m_snapshotTable->selectedNodes();
          if( !sets.empty() && ((*begin(sets)) == snapshotNode) )
            stateLoaderCallback();
#if( PERFORM_DEVELOPER_CHECKS )
          else
            log_developer_error( __func__, "Got double click on SnapshotBrowser state but that wasnt what was selected." );
#endif
        } );
      }//if( rowDiv )
      
      
      // If a 'buttonBar' was specified to this constructor, then this browser is NOT on the
      //  InterSpec introductory screen, but instantiated by the "InterSpec" --> "Previous" menu.
      if( buttonBar && rowDiv )
      {
        WImage *delBtn = rowDiv->addNew<WImage>( "InterSpec_resources/images/minus_min_black.svg" );
        delBtn->resize( WLength(16), WLength(16) );
        delBtn->addStyleClass( "DelSnapshotBtn" );
        delBtn->setToolTip( WString::tr("sb-tt-del-state") );
        delBtn->clicked().connect( this, &SnapshotBrowser::startDeleteSelected );
        delBtn->doubleClicked().preventPropagation();

        WImage *editBtn = rowDiv->addNew<WImage>( "InterSpec_resources/images/edit_black.svg" );
        editBtn->resize( WLength(16), WLength(16) );
        editBtn->addStyleClass( "DelSnapshotBtn" );
        editBtn->setToolTip( WString::tr("sb-tt-edit-state") );
        editBtn->clicked().connect( this, &SnapshotBrowser::startEditSelected );
        editBtn->doubleClicked().preventPropagation();

        // Export this state, with its tags: the package is made when the link is followed.
        auto resource = std::make_shared<ExportResource>( m_exportSql, user.id(), vector<long long>{ snapshot.id() },
                                                  vector<long long>(),
                                                  UserStatePackage::packageFileName( { snapshot->name.toUTF8() } ) );
        WLink link( resource );
        link.setTarget( LinkTarget::NewWindow );
        WAnchor *exportBtn = rowDiv->addNew<WAnchor>( link );
        WImage *exportImg = exportBtn->addNew<WImage>( "InterSpec_resources/images/download_small.svg" );
        exportImg->resize( WLength(16), WLength(16) );
        exportBtn->addStyleClass( "DelSnapshotBtn" );
        exportBtn->setToolTip( WString::tr("sb-tt-export-state") );
        exportBtn->doubleClicked().preventPropagation();

        WCheckBox * const cb = add_row_checkbox( snapshotNode );
        if( cb )
        {
          m_stateChecks[snapshotNode] = cb;
          cb->changed().connect( this, &SnapshotBrowser::updateCheckedSummary );
        }
      }//if( buttonBar && rowDiv )
      
      snapshotNode->setChildCountPolicy(Wt::ChildCountPolicy::Disabled);
      
      const Wt::WDateTime serializeTime = snapshot->serializeTime.addSecs(secondsOffset);
      WString tooltip = serializeTime.toString(DATE_TIME_FORMAT_STR)
                        + (snapshot->description.empty() ? "" : " -- ")
                        + snapshot->description;
      snapshotNode->setToolTip( tooltip );
      
      //Add to lookup table (the HEAD)
      m_UserStateLookup[snapshotNode] = snapshot;
      
      //If not root, then return how many versions
      typedef Dbo::collection< Dbo::ptr<UserState> > Snapshots;
      Snapshots snapshots;
      
      //Create HEAD
      const char *explicitSaveIcon = "InterSpec_resources/images/time.svg";
      auto headIconsOwner = std::make_unique<Wt::WIconPair>( explicitSaveIcon, explicitSaveIcon );
      headIconsOwner->icon1()->addStyleClass( "Wt-icon SnapshotIcon" );
      headIconsOwner->icon2()->addStyleClass( "Wt-icon SnapshotIcon" );

      Wt::WTreeNode *head_node = snapshotNode->addChildNode(
        std::make_unique<Wt::WTreeNode>( WString::tr("sb-state-HEAD-label"), std::move(headIconsOwner) ) );
      
      tooltip = serializeTime.toString(DATE_TIME_FORMAT_STR)
                + (snapshot->description.empty() ? "" : " -- ")
                + snapshot->description;
      head_node->setToolTip( tooltip );
      
      head_node->setChildCountPolicy(Wt::ChildCountPolicy::Disabled);
      
      //Add to lookup table (also the HEAD)
      m_UserStateLookup[head_node] = snapshot;
      addSpectraNodes( snapshot_iter, head_node );
      
      if( m_header && !m_header->m_uuid.empty())
        snapshotNode->expand();
      
      snapshots = m_session->session()->find<UserState>()
        .where( "SnapshotTagParent_id = ? AND (StateType = ? OR StateType = ?)" )
        .bind( snapshot.id() )
        .bind(int(UserState::kUserSaved))
        .bind(int(UserState::kUserStateAutoSavedWork))
        .orderBy( "id desc" );
      
      for( Dbo::collection<Dbo::ptr<UserState>>::const_iterator version_iter = snapshots.begin();
          version_iter != snapshots.end(); ++version_iter )
      {
        const Dbo::ptr<UserState> &version = *version_iter;
        
        const char *icon = "InterSpec_resources/images/tag.svg";
        Wt::WString name = version->name;
        if( version->stateType == UserState::kUserStateAutoSavedWork )
        {
          icon = "InterSpec_resources/images/continue_arrow.svg";
          const WString explanation = WString::tr("sb-state-auto-saved-label");
          name = name.empty() ? WString(explanation)
                              : WString("{1} - {2}").arg(explanation).arg(version->name);
        }//
        
        auto tagIconOwner = std::make_unique<Wt::WIconPair>( icon, icon );
        tagIconOwner->icon1()->addStyleClass( "Wt-icon SnapshotIcon" );
        tagIconOwner->icon2()->addStyleClass( "Wt-icon SnapshotIcon" );

        Wt::WTreeNode *versionNode = snapshotNode->addChildNode(
          std::make_unique<Wt::WTreeNode>( WString(), std::move(tagIconOwner) ) );
        if( versionNode->label() )
        {
          versionNode->label()->setTextFormat( Wt::TextFormat::Plain );
          versionNode->label()->setText( name );
        }
        
        const Wt::WDateTime serializeTime = version->serializeTime.addSecs(secondsOffset);
        tooltip = serializeTime.toString(DATE_TIME_FORMAT_STR)
                  + (version->description.empty() ? "" : " -- ")
                  + version->description;
        versionNode->setToolTip( tooltip );
        
        versionNode->setChildCountPolicy( Wt::ChildCountPolicy::Disabled );
        
        m_UserStateLookup[versionNode] = *version_iter;
        
        addSpectraNodes( version_iter, versionNode );
      }//for( loop over snapshots )
      
      
      if( m_header && !m_header->m_uuid.empty() )
      {
        snapshotNode->expand();
        head_node->expand();
      }
    }//for( loop over query )
    
    transaction.commit();
    layout->addWidget( std::move(tablecontainerOwner), ++row, 0 );
    layout->setRowStretch( row, 1 );

    // How much is stored; in select mode, what is checked (with "All"/"None").
    if( m_manageMode )
    {
      auto summaryOwner = std::make_unique<WContainerWidget>();
      summaryOwner->addStyleClass( "SnapshotSummary" );
      m_summaryTxt = summaryOwner->addNew<WText>();
      m_summaryTxt->addStyleClass( "SnapshotSummaryTxt" );
      m_allNone = summaryOwner->addNew<WContainerWidget>();
      m_allNone->addStyleClass( "SnapshotAllNone" );
      WPushButton *all = m_allNone->addNew<WPushButton>( WString::tr("sb-select-all") );
      all->addStyleClass( "LinkBtn" );
      all->clicked().connect( this, [this](){ setAllChecked( true ); } );
      WPushButton *none = m_allNone->addNew<WPushButton>( WString::tr("sb-select-none") );
      none->addStyleClass( "LinkBtn" );
      none->clicked().connect( this, [this](){ setAllChecked( false ); } );
      m_allNone->hide();
      layout->addWidget( std::move(summaryOwner), ++row, 0 );
    }//if( m_manageMode )

    {
      auto timeLabelOwner = std::make_unique<WText>( ns_empty_descrip_label );
      m_timeLabel = timeLabelOwner.get();
      m_timeLabel->addStyleClass( "SnapshotTime" );
      layout->addWidget( std::move(timeLabelOwner), ++row, 0 );
    }

    {
      auto descLabelOwner = std::make_unique<WText>( ns_empty_descrip_label );
      m_descriptionLabel = descLabelOwner.get();
      m_descriptionLabel->addStyleClass( "SnapshotDesc" );
      layout->addWidget( std::move(descLabelOwner), ++row, 0 );
    }

    {
      auto buttonboxOwner = std::make_unique<GroupBox>( WString::tr("sb-open-spectrum-as") );
      m_buttonbox = buttonboxOwner.get();
      m_buttonbox->setOffsets(10);
      m_buttonGroup = std::make_shared<WButtonGroup>();

      for( int i = 0; i < 3; ++i )
      {
        WString name;
        switch( SpecUtils::SpectrumType(i) )
        {
          case SpecUtils::SpectrumType::Foreground:       name = WString::tr("Foreground"); break;
          case SpecUtils::SpectrumType::SecondForeground: name = WString::tr("Secondary") ; break;
          case SpecUtils::SpectrumType::Background:       name = WString::tr("Background"); break;
        }//switch( SpecUtils::SpectrumType(i) )

        WRadioButton *button = m_buttonbox->addNew<WRadioButton>( name );
        button->setMargin( 10, Wt::Side::Right );
        button->setInline(false);
        m_buttonGroup->addButton( button, i );
      }//for( int i = 0; i < 3; ++i )

      m_buttonGroup->setSelectedButtonIndex( 0 );
      m_buttonbox->setHidden(true);
      layout->addWidget( std::move(buttonboxOwner), ++row, 0 );
    }

    if( m_manageMode )
    {
      // On phones the footer is the window's header, with the back button on its left: there, the
      //  checkbox goes at the start of the summary line instead.
      WContainerWidget * const select_parent = (m_viewer->isPhone() && m_summaryTxt)
                                                 ? dynamic_cast<WContainerWidget *>( m_summaryTxt->parent() )
                                                 : nullptr;
      if( select_parent )
        m_selectModeCb = select_parent->insertWidget( 0, std::make_unique<WCheckBox>( WString::tr("sb-select-mode") ) );
      else
        m_selectModeCb = footer->addNew<WCheckBox>( WString::tr("sb-select-mode") );
      m_selectModeCb->addStyleClass( "SnapshotSelectMode" );
      m_selectModeCb->setToolTip( WString::tr("sb-tt-select-mode") );
      m_selectModeCb->changed().connect( this, [this](){ setSelectMode( m_selectModeCb->isChecked() ); } );
    }//if( m_manageMode )

    m_loadSpectraButton = footer->addNew<WPushButton>( WString::tr("sb-load-spectrum-only") );
    WidgetUtils::applyButtonRole( m_loadSpectraButton, WidgetUtils::ButtonRole::Neutral );
    m_loadSpectraButton->clicked().connect( this, [this](){ loadSpectraSelected(); } );
    m_loadSpectraButton->disable();

    m_loadSnapshotButton = footer->addNew<WPushButton>( WString::tr("sb-load-app-state") );
    WidgetUtils::applyButtonRole( m_loadSnapshotButton, WidgetUtils::ButtonRole::Affirm );
    m_loadSnapshotButton->clicked().connect( this, [this](){ loadSnapshotSelected(); } );
    m_loadSnapshotButton->setDefault(true);
    //m_loadSnapshotButton->setIcon( "InterSpec_resources/images/time.svg" );
    m_loadSnapshotButton->disable();

    if( m_manageMode )
    {
      m_deleteBtn = footer->addNew<WPushButton>( WString::tr("sb-delete-checked").arg( 0 ) );
      WidgetUtils::applyButtonRole( m_deleteBtn, WidgetUtils::ButtonRole::Destructive );
      m_deleteBtn->clicked().connect( this, &SnapshotBrowser::startDeleteChecked );
      m_deleteBtn->hide();

      m_exportBtn = footer->addNew<WPushButton>( WString::tr("sb-export-checked").arg( 0 ) );
      WidgetUtils::applyButtonRole( m_exportBtn, WidgetUtils::ButtonRole::Affirm );
      m_exportBtn->setToolTip( WString::tr("sb-tt-export-checked") );
      m_exportBtn->hide();

      updateCheckedSummary();
    }//if( m_manageMode )

    if( !buttonBar )
    {
      layout->addWidget( std::move(ownedFooter), layout->rowCount()+1, 0 );
      m_loadSpectraButton->setFloatSide( Wt::Side::Right );
      m_loadSnapshotButton->setFloatSide( Wt::Side::Right );
    }
  }catch( std::exception &e )
  {
    // ownedFooter (if set) will be automatically cleaned up when it goes out of scope
    
    // Remove and clear all children widgets so we dont leak memory
    clear();
    
    m_loadSnapshotButton = nullptr;
    m_loadSpectraButton = nullptr;
    m_buttonGroup = nullptr;
    m_buttonbox = nullptr;
    m_snapshotTable = nullptr;
    m_descriptionLabel = nullptr;
    m_timeLabel = nullptr;
    m_relatedSpectraLayout = nullptr;
    //m_header = header ),
    //m_finished(),
    m_editWindow = nullptr;
    m_nrows = 0;
    m_manageMode = false;
    m_stateChecks.clear();
    m_fileChecks.clear();
    m_unsavedNode = nullptr;
    m_unsavedAllCheck = nullptr;
    m_selectModeCb = nullptr;
    m_summaryTxt = nullptr;
    m_allNone = nullptr;
    m_exportBtn = nullptr;
    m_deleteBtn = nullptr;
    
    WText *txt = addNew<WText>( WString::tr("sb-err-making-browser-txt") );
    txt->addStyleClass( "ErrorTxt" );
    txt->setAttributeValue( "style", "font-weight: bold; font-size: 22px;" );
    
    passMessage( WString::tr("sb-err-making-browser-msg").arg(e.what()),
                WarningWidget::WarningMsgHigh );
    cerr << "\n\nSnapshotModel caught: " << e.what() << endl << endl;
  }//try / catch
}//SnapshotBrowser


Wt::Signal<> &SnapshotBrowser::finished()
{
  return m_finished;
}


void SnapshotBrowser::addSpectraNodes(Dbo::collection< Dbo::ptr<UserState> >::const_iterator versionIterator, Wt::WTreeNode *versionNode)
{
  //add in foreground/background/2ndfore
  typedef Dbo::collection< Dbo::ptr<UserFileInDb> > Spectras;
  
  for( int i = 0; i < 3; i++ )
  {
    //loop through each SpecUtils::SpectrumType because sometimes there can be one spectra that is in multiple types
    Spectras spectras = m_session->session()->find< UserFileInDb >()
                                  .where( " id = ? OR id = ? OR id = ?")
                                  .bind( (*versionIterator)->foregroundId )
                                  .bind( (*versionIterator)->backgroundId )
                                  .bind( (*versionIterator)->secondForegroundId );
    
    SpecUtils::SpectrumType spectratype = SpecUtils::SpectrumType(i);
    
    for( Dbo::collection< Dbo::ptr<UserFileInDb> >::const_iterator spectraIterator = spectras.begin();
        spectraIterator != spectras.end(); ++spectraIterator )
    {
      if ((*versionIterator)->foregroundId==spectraIterator->id() && spectratype==SpecUtils::SpectrumType::Foreground)
      {
        //icon = make_unique<Wt::WIconPair>("InterSpec_resources/images/shape_move_forwards.png","InterSpec_resources/images/shape_move_forwards.png");
      }else if ((*versionIterator)->backgroundId==spectraIterator->id() && spectratype==SpecUtils::SpectrumType::Background)
      {
        //icon = make_unique<Wt::WIconPair>("InterSpec_resources/images/shape_move_backwards.png","InterSpec_resources/images/shape_move_backwards.png");
      }else if ((*versionIterator)->secondForegroundId==spectraIterator->id() && spectratype==SpecUtils::SpectrumType::SecondForeground)
      {
        //icon = make_unique<Wt::WIconPair>("InterSpec_resources/images/shape_move_front.png","InterSpec_resources/images/shape_move_front.png");
      }else
      {
        //nothing found, so just return
        continue;
      }
      
      addSpectrumNode( versionNode, *spectraIterator, WString::fromUTF8( descriptionText(spectratype) ) );
      break;
    } //iterate through the spectra contained in this snapshot
  } //for( int i = 0; i < 3; i++ ) -- loop through SpecUtils::SpectrumType
  
  // The other files of the state (open, but not displayed, when it was saved)
  const map<long long,vector<Dbo::ptr<UserFileInDb>>>::const_iterator other_pos = m_otherFiles.find( versionIterator->id() );
  if( other_pos != end(m_otherFiles) )
  {
    for( const Dbo::ptr<UserFileInDb> &file : other_pos->second )
      addSpectrumNode( versionNode, file, WString::tr("sb-other-file-label") );
  }
} //void SnapshotBrowser::addSpectraNodes(Dbo::collection< Dbo::ptr<UserState> >::const_iterator versionIterator, Wt::WTreeNode *versionNode)


void SnapshotBrowser::addSpectrumNode( Wt::WTreeNode *stateNode, const Wt::Dbo::ptr<UserFileInDb> &file,
                                       const Wt::WString &roleTxt )
{
  if( !file )
    return;
  
  // Bold the spectrum that is pulled in
  const bool isHeaderFile = (m_header && !m_header->m_uuid.empty() && (file->uuid == m_header->m_uuid));
  const string pre = isHeaderFile ? "<b>" : "";
  const string post = isHeaderFile ? "</b>" : "";
  
  // The file name may come from someone else's package (see UserStatePackage): shown as text.
  const auto nodeTxt = pre + " " + Wt::Utils::htmlEncode( file->filename )
                       + " <i>(" + Wt::Utils::htmlEncode( roleTxt.toUTF8() ) + ")</i>" + post;
  Wt::WTreeNode *spectraNode = stateNode->addChildNode( std::make_unique<Wt::WTreeNode>( nodeTxt ) );
  
  // Hack in letting user double click on row to load just the spectrum
  auto label = spectraNode->label();
  WContainerWidget *rowDiv = label ? dynamic_cast<WContainerWidget *>( label->parent() ) : nullptr;
  if( rowDiv )
  {
    rowDiv->doubleClicked().connect( this, [this,spectraNode](){
      const set<WTreeNode *> sets = m_snapshotTable->selectedNodes();
      if( !sets.empty() && ((*begin(sets)) == spectraNode) )
        loadSpectraSelected();
#if( PERFORM_DEVELOPER_CHECKS )
      else
        log_developer_error( __func__, "Got double click on SnapshotBrowser spectrum but that wasnt what was selected." );
#endif
    } );
  }//if( rowDive )
  
  const int secondsOffset = wApp->environment().timeZoneOffset().count() * 60;
  const Wt::WDateTime serializeTime = file->serializeTime.addSecs(secondsOffset);
  WString tooltip = serializeTime.toString(DATE_TIME_FORMAT_STR);
  if( !(file->description).empty() )
    tooltip += " -- " + file->description;
  
  spectraNode->setToolTip( tooltip );
  
  //Add to lookup table (also the HEAD)
  m_UserFileInDbLookup[spectraNode] = file;
}//void addSpectrumNode(...)

//Updates the buttons when a row is selected
void SnapshotBrowser::selectionChanged()
{
  const int secondsOffset = wApp->environment().timeZoneOffset().count() * 60;
  
  std::set<Wt::WTreeNode *> sets = m_snapshotTable->selectedNodes();
  
  Wt::WTreeNode *selectedTreeNode = nullptr;
  if( !sets.empty() ) //Should only select one row at a time
    selectedTreeNode = *sets.begin();
  
  Wt::Dbo::ptr<UserState> userstate;
  Wt::Dbo::ptr<UserFileInDb> dbfile;
  const auto statepos = m_UserStateLookup.find(selectedTreeNode);
  if( statepos != end(m_UserStateLookup) )
    userstate = statepos->second;
  
  const auto filepos = m_UserFileInDbLookup.find(selectedTreeNode);
  if( filepos != end(m_UserFileInDbLookup) )
    dbfile = filepos->second;
  
  if( userstate ) //UserState clicked
  {
    const Wt::WDateTime serializeTime = userstate->serializeTime.addSecs(secondsOffset);
    
    m_buttonbox->disable();
    m_buttonbox->hide();
    m_loadSnapshotButton->enable();
    m_loadSpectraButton->disable();
    m_descriptionLabel->setText( "<i>" + Wt::Utils::htmlEncode( userstate->description ) + "</i>" );
    string time_txt = "<b>" + serializeTime.toString(DATE_TIME_FORMAT_STR).toUTF8() + "</b>";
    if( m_manageMode )  //a top-level row: with its tags and auto-saved work
      time_txt += " \xC2\xB7 " + UserStatePackage::bytesText( stateBytes( userstate, m_stateChecks.count( selectedTreeNode ) > 0 ) );
    m_timeLabel->setText( WString::fromUTF8( time_txt ) );
    
    if( m_editWindow )
    {
      if( m_editWindow )
        AuxWindow::deleteAuxWindow( m_editWindow.get() );
      m_editWindow = nullptr;
      //else //is edit dialog, in which case just delete the dialog
    }
    
    
  }else if( dbfile ) //UserFileDB clicked
  {
    const Wt::WDateTime serializeTime = dbfile->serializeTime.addSecs(secondsOffset);
    
    m_buttonbox->show();
    m_buttonbox->enable();
    m_loadSpectraButton->enable();
    m_loadSnapshotButton->disable();
    m_descriptionLabel->setText( "<i>" + Wt::Utils::htmlEncode( dbfile->description ) + "</i>" );
    string time_txt = "<b>" + serializeTime.toString(DATE_TIME_FORMAT_STR).toUTF8() + "</b>";
    const map<long long,size_t>::const_iterator size_pos = m_fileBytes.find( dbfile.id() );
    if( m_manageMode && (size_pos != end(m_fileBytes)) )
      time_txt += " \xC2\xB7 " + UserStatePackage::bytesText( size_pos->second );
    m_timeLabel->setText( WString::fromUTF8( time_txt ) );
    
    if( m_editWindow )
    {
      AuxWindow::deleteAuxWindow( m_editWindow.get() );
      m_editWindow = nullptr;
    }
  }else //some node not found
  {
    m_buttonbox->hide();
    m_buttonbox->disable();
    m_loadSnapshotButton->disable();
    m_loadSpectraButton->disable();
    m_descriptionLabel->setText( ns_empty_descrip_label );
    m_timeLabel->setText( ns_empty_descrip_label );
  } //some node not found
  
  if( (m_header && !m_header->m_uuid.empty()) ||  !m_viewer->measurment( SpecUtils::SpectrumType::Foreground ) )
  {
    m_buttonbox->hide(); //make sure it is hidden if no uuid selected
  }//!m_uuid.empty()
}//void selectionChanged()


void SnapshotBrowser::startDeleteSelected()
{
  const set<WTreeNode *> &selection = m_snapshotTable->selectedNodes();
  if( selection.empty() )
  {
    if( m_editWindow )
      AuxWindow::deleteAuxWindow( m_editWindow.get() );
    m_editWindow = nullptr;
        
    return;
  }//if( selection.size() != 1 )
  
  WString title = WString::tr("sb-confirm-delete-title");
  
  WTreeNode *node = *begin(selection);
  WText *label = node->label();
  const string name = label ? label->text().toUTF8() : string("");
  
  WString msg = WString::tr("sb-confirm-delete-msg").arg( Wt::Utils::htmlEncode( name ) );
  
  // We will rely on the SimpleDialog covering everything else to know that the selection didnt change or anything...
  SimpleDialog *dialog = SimpleDialog::make( title, msg );
  
  dialog->addButton( WString::tr("No"), WidgetUtils::ButtonRole::Dismiss );
  WPushButton *yes = dialog->addButton( WString::tr("Yes"), WidgetUtils::ButtonRole::Affirm );
  yes->clicked().connect( this, &SnapshotBrowser::deleteSelected );
  
  //Need to update text when selection changes, currently relying on modal underlay to protect against this.
  //m_snapshotTable->itemSelectionChanged().connect(<#WObject *target#>, <#WObject::Method method#>)
}//void startDeleteSelected()


void SnapshotBrowser::startEditSelected()
{
  if( !m_session )
  {
    passMessage( WString::tr("sb-no-active-db-session"), WarningWidget::WarningMsgHigh );
    return;
  }
  
  const set<WTreeNode *> &selection = m_snapshotTable->selectedNodes();
  if( selection.empty() )
  {
    if( m_editWindow )
    {
      AuxWindow::deleteAuxWindow( m_editWindow.get() );
      m_editWindow = nullptr;
    }
    return;
  }//if( selection.size() != 1 )
  
  WTreeNode *node = *begin(selection);
  Wt::Dbo::ptr<UserState> state;
  const auto pos = m_UserStateLookup.find(node);
  if( pos != end(m_UserStateLookup) )
   state = pos->second;
  
  if( !state )  //shouldnt ever happend
  {
    passMessage( WString::tr("sb-invalid-state-selected"), WarningWidget::WarningMsgHigh );
    return;
  }
  
  const char *title = "Edit Title/Description";
  if( m_editWindow )
    AuxWindow::deleteAuxWindow( m_editWindow.get() );
  
  m_editWindow = AuxWindow::make( title,
                               (Wt::WFlags<AuxWindowProperties>(AuxWindowProperties::IsModal)
                                | AuxWindowProperties::DisableCollapse | AuxWindowProperties::PhoneNotFullScreen) );
  
  m_editWindow->setWidth( std::min(425, std::max(m_viewer->renderedWidth(), 250)) );
  m_editWindow->setHeight( std::min(250, std::max(m_viewer->renderedHeight(), 150)) );
  
  WGridLayout *layout = m_editWindow->stretcher();

  WLabel *label = nullptr;
  WLineEdit *nameEdit = nullptr;
  {
    auto labelOwner = std::make_unique<WLabel>( WString::tr("sb-edit-name-label") );
    auto nameEditOwner = std::make_unique<WLineEdit>();
    label = labelOwner.get();
    nameEdit = nameEditOwner.get();
    nameEdit->setPlaceholderText( WString::tr("sb-edit-name-placeholder") );
    nameEdit->setText( state->name );
    layout->addWidget( std::move(labelOwner), 0, 0 );
    layout->addWidget( std::move(nameEditOwner), 0, 1 );
  }

  WTextArea *description = nullptr;
  {
    auto labelOwner2 = std::make_unique<WLabel>( WString::tr("sb-edit-desc-label") );
    label = labelOwner2.get();
    auto descriptionOwner = std::make_unique<WTextArea>();
    description = descriptionOwner.get();
    description->setPlaceholderText( WString::tr("sb-edit-desc-placeholder") );
    description->setText( state->description );
    layout->addWidget( std::move(labelOwner2), 1, 0 );
    layout->addWidget( std::move(descriptionOwner), 1, 1 );
  }
  
  layout->setColumnStretch( 1, 1 );
  layout->setRowStretch( 1, 1 );
  
  WContainerWidget *foot = m_editWindow->footer();
  
  // The footer is a flex container that ignores floats; the roles decide the order.
  WPushButton *cancel = foot->addNew<WPushButton>( WString::tr("Cancel") );
  WidgetUtils::applyButtonRole( cancel, WidgetUtils::ButtonRole::Dismiss );

  WPushButton *yes = foot->addNew<WPushButton>( WString::tr("Accept") );
  WidgetUtils::applyButtonRole( yes, WidgetUtils::ButtonRole::Affirm );
  
  cancel->clicked().connect( m_editWindow.get(), &AuxWindow::hide );
  yes->clicked().connect( this, [this, nameEdit, state, description, node](){
    if( nameEdit->text().toUTF8().empty() ) //should happen
    {
      passMessage( WString::tr("sb-must-enter-name"), WarningWidget::WarningMsgHigh );
      return;
    }

    try
    {
      DataBaseUtils::DbTransaction transaction( *m_session );
      state.modify()->name = nameEdit->text();
      state.modify()->description = description->text();
      transaction.commit();
      if( node->label() )
        node->label()->setText( nameEdit->text() );
      m_descriptionLabel->setText( "<i>" + Wt::Utils::htmlEncode( description->text() ) + "</i>" );
    }catch( ... )
    {
      DataBaseUtils::forgetChanges( state );
      readFromDbAgain();
      passMessage( WString::tr("sb-err-modifying-state"), WarningWidget::WarningMsgHigh );
    }//try /catch

    m_editWindow->hide();
  } );
  
  //Need to update text when selection changes, currently relying on modal underlay to protect against this.
  //m_snapshotTable->itemSelectionChanged().connect(<#WObject *target#>, <#WObject::Method method#>)
  
  yes->setDisabled( true );
  auto haschanged = [=](){
    yes->setEnabled( !nameEdit->text().toUTF8().empty() && (nameEdit->text()!=state->name || description->text()!=state->description) );
  };
  
  nameEdit->textInput().connect( this, haschanged );
  description->textInput().connect( this, haschanged );
  
  auto deleter = [this](){ AuxWindow::deleteAuxWindow( m_editWindow.get() ); };
  m_editWindow->finished().connect( this, [deleter,this](){ deleter(); m_editWindow = nullptr; } );
  
  m_editWindow->show();
  m_editWindow->centerWindow();
}//void startEditSelected()



std::shared_ptr<SpecMeas> SnapshotBrowser::retrieveMeas( const int dbid )
  {
    std::shared_ptr<SpecMeas> snapshotmeas;
    if( dbid < 0 )
      return snapshotmeas;
    
    try
    {
      DataBaseUtils::DbTransaction transaction( *m_session );
      
      Dbo::ptr<UserFileInDb> dbsnapshot = m_session->session()->find<UserFileInDb>()
      .where( "id = ?" )
      .bind( dbid );
      
      Dbo::ptr<UserFileInDbData> data;
      if( dbsnapshot && dbsnapshot->filedata.size() )
        data = *(dbsnapshot->filedata.begin());
      transaction.commit();
      if( data )
        snapshotmeas = data->decodeSpectrum();
    }catch( std::exception &e )
    {
      cerr << "retrieveMeas() caught (while trying to load snaphot): "
      << e.what() << endl;
      passMessage( WString::tr("sb-couldnt-load-snapshot"), WarningWidget::WarningMsgHigh );
    }//try / catch
    
    return snapshotmeas;
  }//std::shared_ptr<SpecMeas> retrieveMeas( const int dbid )
  

void SnapshotBrowser::deleteSelected()
{
  const set<WTreeNode *> &selection = m_snapshotTable->selectedNodes();
  if( selection.empty() )
  {
    passMessage( WString::tr("sb-no-state-selected"), WarningWidget::WarningMsgMedium );
    return;
  }//if( !indices.size() )
  
  WTreeNode * const node = *begin(selection);
  
  Wt::Dbo::ptr<UserState> state;
  
  const auto statepos = m_UserStateLookup.find(node);
  if( statepos != end(m_UserStateLookup) )
    state = statepos->second;
  
  if( !state )
  {
    passMessage( WString::tr("sb-invalid-state-selected"), WarningWidget::WarningMsgMedium );
    return;
  }
  
  // The "HEAD" node stands for its top-level state, which is deleted with all its tags: remove its whole row.
  WTreeNode *row = node;
  if( node->parentNode() )
  {
    const auto parentpos = m_UserStateLookup.find( node->parentNode() );
    if( (parentpos != end(m_UserStateLookup)) && (parentpos->second == state) )
      row = node->parentNode();
  }

  try
  {
    const long long state_id = state.id();
    bool is_top_level = true;
    string name;
    {
      DataBaseUtils::DbTransaction transaction( *m_session );
      is_top_level = !state->snapshotTagParent;
      name = state->name.toUTF8();
      transaction.commit();
    }
    UserState::removeFromDatabase( state, *m_session );

    // Open files of the state (connected or not) shouldnt hold on to it anymore.
    m_viewer->disconnectFilesFromState( state_id );
    
    removeTreeNode( row );
    if( is_top_level )
    {
      m_stateBytes.erase( state_id );
      m_nrows -= 1;
    }else
    {
      // A tag: its parent state no longer carries its spectra.
      const long long user_id = m_viewer->user().id();
      DataBaseUtils::DbTransaction transaction( *m_session );
      m_fileBytes = UserStatePackage::spectrumFileBytes( *m_session->session(), user_id );
      m_stateBytes = UserStatePackage::stateBytes( *m_session->session(), user_id, m_fileBytes );
      transaction.commit();
    }
    updateCheckedSummary();
    
    passMessage( WString::tr("sb-snapshot-removed").arg( Wt::Utils::htmlEncode( name ) ), WarningWidget::WarningMsgInfo );
  }catch( ... )
  {
    readFromDbAgain();
    passMessage( WString::tr("sb-err-removing-snapshot"), WarningWidget::WarningMsgHigh );
  }
  
  if( m_editWindow )
  {
    AuxWindow::deleteAuxWindow( m_editWindow.get() );
    m_editWindow = nullptr;
  }//if( m_editWindow )
}//void deleteSelected()


void SnapshotBrowser::setSelectMode( const bool select )
{
  if( !m_manageMode )
    return;

  toggleStyleClass( "SelectMode", select );
  if( m_loadSpectraButton )
    m_loadSpectraButton->setHidden( select );
  if( m_loadSnapshotButton )
    m_loadSnapshotButton->setHidden( select );
  if( m_exportBtn )
    m_exportBtn->setHidden( !select );
  if( m_deleteBtn )
    m_deleteBtn->setHidden( !select );
  if( m_allNone )
    m_allNone->setHidden( !select );

  if( !select )
    setAllChecked( false );  //also updates the summary
  else
    updateCheckedSummary();
}//void setSelectMode( const bool select )


void SnapshotBrowser::setAllChecked( const bool checked )
{
  for( pair<WTreeNode * const,WCheckBox *> &cb : m_stateChecks )
    cb.second->setChecked( checked );
  for( pair<WTreeNode * const,WCheckBox *> &cb : m_fileChecks )
  {
    if( cb.second->isEnabled() )
      cb.second->setChecked( checked );
  }
  updateCheckedSummary();
}//void setAllChecked( const bool checked )


std::vector<Wt::WTreeNode *> SnapshotBrowser::checkedStateNodes() const
{
  // In the order shown, so an export lists them that way.
  vector<WTreeNode *> answer;
  for( WTreeNode * const node : m_snapshotTable->treeRoot()->childNodes() )
  {
    const map<WTreeNode *,WCheckBox *>::const_iterator pos = m_stateChecks.find( node );
    if( (pos != end(m_stateChecks)) && pos->second->isChecked() )
      answer.push_back( node );
  }
  return answer;
}//checkedStateNodes()


std::vector<Wt::WTreeNode *> SnapshotBrowser::checkedFileNodes() const
{
  vector<WTreeNode *> answer;
  if( !m_unsavedNode )
    return answer;

  for( WTreeNode * const node : m_unsavedNode->childNodes() )
  {
    const map<WTreeNode *,WCheckBox *>::const_iterator pos = m_fileChecks.find( node );
    if( (pos != end(m_fileChecks)) && pos->second->isChecked() && pos->second->isEnabled() )
      answer.push_back( node );
  }
  return answer;
}//checkedFileNodes()


size_t SnapshotBrowser::stateBytes( const Wt::Dbo::ptr<UserState> &state, const bool withChildren ) const
{
  if( !state )
    return 0;

  if( withChildren )
  {
    const map<long long,size_t>::const_iterator pos = m_stateBytes.find( state.id() );
    return (pos == end(m_stateBytes)) ? size_t(0) : pos->second;
  }

  size_t answer = 0;
  set<long long> ids{ state->foregroundId, state->backgroundId, state->secondForegroundId };
  const map<long long,vector<Dbo::ptr<UserFileInDb>>>::const_iterator other_pos = m_otherFiles.find( state.id() );
  if( other_pos != end(m_otherFiles) )
  {
    for( const Dbo::ptr<UserFileInDb> &file : other_pos->second )
      ids.insert( file.id() );
  }
  
  for( const long long id : ids )
  {
    const map<long long,size_t>::const_iterator pos = m_fileBytes.find( id );
    answer += (pos == end(m_fileBytes)) ? size_t(0) : pos->second;
  }
  return answer;
}//stateBytes(...)


size_t SnapshotBrowser::unsavedBytes() const
{
  size_t answer = 0;
  if( !m_unsavedNode )
    return answer;

  for( WTreeNode * const node : m_unsavedNode->childNodes() )
  {
    const map<WTreeNode *,Dbo::ptr<UserFileInDb>>::const_iterator file = m_UserFileInDbLookup.find( node );
    if( (file == end(m_UserFileInDbLookup)) || !file->second )
      continue;
    const map<long long,size_t>::const_iterator pos = m_fileBytes.find( file->second.id() );
    answer += (pos == end(m_fileBytes)) ? size_t(0) : pos->second;
  }
  return answer;
}//unsavedBytes()


void SnapshotBrowser::updateUnsavedNodeLabel()
{
  if( !m_unsavedNode || !m_unsavedNode->label() )
    return;

  // (The tree shows how many spectra there are.)
  m_unsavedNode->label()->setText( WString::tr("sb-unsaved-spectra-parent-node-label-size")
                                    .arg( WString::fromUTF8( UserStatePackage::bytesText( unsavedBytes() ) ) ) );
}//updateUnsavedNodeLabel()


void SnapshotBrowser::updateCheckedSummary()
{
  if( !m_manageMode || !m_summaryTxt )
    return;

  const bool select = m_selectModeCb && m_selectModeCb->isChecked();
  if( !select )
  {
    size_t total = 0;
    for( const pair<WTreeNode * const,WCheckBox *> &cb : m_stateChecks )
    {
      const map<WTreeNode *,Dbo::ptr<UserState>>::const_iterator pos = m_UserStateLookup.find( cb.first );
      if( pos != end(m_UserStateLookup) )
        total += stateBytes( pos->second, true );
    }

    m_summaryTxt->setText( WString::tr("sb-summary").arg( static_cast<int>( m_stateChecks.size() ) )
                             .arg( WString::fromUTF8( UserStatePackage::bytesText( total ) ) ) );
    return;
  }//if( !select )

  // This window does not block the rest of the app: a spectrum opened since it was made (or since the boxes
  //  last changed) can no longer be checked either - what would be exported is its copy in the database,
  //  not the work now on screen.
  const set<long long> open_now = openFileIds();
  for( const pair<WTreeNode * const,WCheckBox *> &cb : m_fileChecks )
  {
    const map<WTreeNode *,Dbo::ptr<UserFileInDb>>::const_iterator file = m_UserFileInDbLookup.find( cb.first );
    if( (file == end(m_UserFileInDbLookup)) || !file->second || !cb.second->isEnabled()
        || !open_now.count( file->second.id() ) )
      continue;

    m_openFileIds.insert( file->second.id() );
    cb.second->setChecked( false );
    cb.second->disable();
    cb.second->setToolTip( WString::tr("sb-tt-file-open") );
  }//for( loop over the unsaved spectra's checkboxes )

  const vector<WTreeNode *> state_nodes = checkedStateNodes();
  const vector<WTreeNode *> file_nodes = checkedFileNodes();

  vector<long long> state_ids, file_ids;
  vector<string> state_names, file_names;
  size_t state_bytes = 0, file_bytes = 0;
  for( WTreeNode * const node : state_nodes )
  {
    const map<WTreeNode *,Dbo::ptr<UserState>>::const_iterator pos = m_UserStateLookup.find( node );
    if( (pos == end(m_UserStateLookup)) || !pos->second )
      continue;
    state_ids.push_back( pos->second.id() );
    state_names.push_back( pos->second->name.toUTF8() );
    state_bytes += stateBytes( pos->second, true );
  }

  for( WTreeNode * const node : file_nodes )
  {
    const map<WTreeNode *,Dbo::ptr<UserFileInDb>>::const_iterator file = m_UserFileInDbLookup.find( node );
    if( (file == end(m_UserFileInDbLookup)) || !file->second )
      continue;
    file_ids.push_back( file->second.id() );
    file_names.push_back( file->second->filename );
    const map<long long,size_t>::const_iterator pos = m_fileBytes.find( file->second.id() );
    file_bytes += (pos == end(m_fileBytes)) ? size_t(0) : pos->second;
  }

  // Larger, or (each spectrum file is two files of a package, after the package's own) with more files, than
  //  InterSpec accepts as one package: export fewer at a time.
  const UserLibraryPackage::Limits limits;
  const size_t max_bytes = limits.maxTotalBytes;
  const size_t max_spectra = (limits.maxEntries - 1) / 2;
  const bool too_large = ((state_bytes + file_bytes) > max_bytes);
  const bool too_many = (file_ids.size() > max_spectra);

  WString summary = WString::tr("sb-summary-checked")
                      .arg( static_cast<int>( state_ids.size() ) )
                      .arg( static_cast<int>( file_nodes.size() ) )
                      .arg( WString::fromUTF8( UserStatePackage::bytesText( state_bytes + file_bytes ) ) );
  if( too_large )
    summary += WString::fromUTF8( " " ) + WString::tr("sb-export-too-large")
                                            .arg( WString::fromUTF8( UserStatePackage::bytesText( max_bytes ) ) );
  else if( too_many )
    summary += WString::fromUTF8( " " ) + WString::tr("sb-export-too-many").arg( static_cast<int>( max_spectra ) );
  m_summaryTxt->setText( summary );

  m_deleteBtn->setText( WString::tr("sb-delete-checked").arg( static_cast<int>( state_ids.size() + file_nodes.size() ) ) );
  m_deleteBtn->setEnabled( !state_ids.empty() || !file_nodes.empty() );

  const bool can_export = (!state_ids.empty() || !file_ids.empty()) && !too_large && !too_many;
  m_exportBtn->setText( WString::tr("sb-export-checked").arg( static_cast<int>( state_ids.size() + file_ids.size() ) ) );
  m_exportBtn->setEnabled( can_export );

  // The export button gets a new resource for each set of states and spectrum files, so a resource never
  //  changes while it may be serving a request.
  if( can_export && m_viewer->user() )
  {
    auto resource = std::make_shared<ExportResource>( m_exportSql, m_viewer->user().id(), state_ids, file_ids,
                                                      UserStatePackage::packageFileName( state_names, file_names ) );
    WLink link( resource );
    link.setTarget( LinkTarget::NewWindow );
    m_exportBtn->setLink( link );
  }else
  {
    m_exportBtn->setLink( WLink() );
  }

  // The "all unsaved spectra" box follows the boxes under it.
  if( m_unsavedAllCheck )
  {
    bool all = false;
    for( const pair<WTreeNode * const,WCheckBox *> &cb : m_fileChecks )
    {
      if( !cb.second->isEnabled() )
        continue;
      all = cb.second->isChecked();
      if( !all )
        break;
    }
    m_unsavedAllCheck->setChecked( all );
  }//if( m_unsavedAllCheck )
}//void updateCheckedSummary()


std::set<long long> SnapshotBrowser::openFileIds() const
{
  std::set<long long> answer;
  SpectraFileModel * const model = m_manager ? m_manager->model() : nullptr;
  for( int i = 0; model && (i < model->rowCount()); ++i )
  {
    const shared_ptr<SpectraFileHeader> header = model->fileHeader( i );
    const Dbo::ptr<UserFileInDb> entry = header ? header->dbEntry() : Dbo::ptr<UserFileInDb>();
    if( entry )
      answer.insert( entry.id() );
  }
  return answer;
}//openFileIds()


void SnapshotBrowser::removeTreeNode( Wt::WTreeNode *node )
{
  if( !node )
    return;

  std::function<void(WTreeNode *)> forget;
  forget = [this, &forget]( WTreeNode *n ){
    m_UserStateLookup.erase( n );
    m_UserFileInDbLookup.erase( n );
    m_stateChecks.erase( n );
    m_fileChecks.erase( n );
    for( WTreeNode * const kid : n->childNodes() )
      forget( kid );
  };
  forget( node );

  if( node == m_unsavedNode )
  {
    m_unsavedNode = nullptr;
    m_unsavedAllCheck = nullptr;
  }

  WTreeNode * const parent = node->parentNode();
  if( parent )
    parent->removeChildNode( node );  //the returned unique_ptr deletes the node
}//void removeTreeNode( Wt::WTreeNode *node )


void SnapshotBrowser::startDeleteChecked()
{
  const vector<WTreeNode *> state_nodes = checkedStateNodes();
  const vector<WTreeNode *> file_nodes = checkedFileNodes();
  if( state_nodes.empty() && file_nodes.empty() )
    return;

  size_t bytes = 0;
  for( WTreeNode * const node : state_nodes )
  {
    const map<WTreeNode *,Dbo::ptr<UserState>>::const_iterator pos = m_UserStateLookup.find( node );
    if( pos != end(m_UserStateLookup) )
      bytes += stateBytes( pos->second, true );
  }
  for( WTreeNode * const node : file_nodes )
  {
    const map<WTreeNode *,Dbo::ptr<UserFileInDb>>::const_iterator file = m_UserFileInDbLookup.find( node );
    const map<long long,size_t>::const_iterator pos = (file != end(m_UserFileInDbLookup)) && file->second
                                                       ? m_fileBytes.find( file->second.id() ) : end(m_fileBytes);
    bytes += (pos == end(m_fileBytes)) ? size_t(0) : pos->second;
  }

  // The dialog covers the browser, so what is checked can not change while it is up.
  SimpleDialog *dialog = SimpleDialog::make( WString::tr("sb-confirm-delete-checked-title"),
                                             WString::tr("sb-confirm-delete-checked-msg")
                                               .arg( static_cast<int>( state_nodes.size() ) )
                                               .arg( static_cast<int>( file_nodes.size() ) )
                                               .arg( WString::fromUTF8( UserStatePackage::bytesText( bytes ) ) ) );
  dialog->addButton( WString::tr("Cancel"), WidgetUtils::ButtonRole::Dismiss );
  WPushButton *yes = dialog->addButton( WString::tr("sb-delete"), WidgetUtils::ButtonRole::Destructive );
  yes->clicked().connect( this, &SnapshotBrowser::deleteChecked );
}//void startDeleteChecked()


void SnapshotBrowser::readFromDbAgain()
{
  try
  {
    DataBaseUtils::DbTransaction transaction( *m_session );
    for( const pair<WTreeNode * const,Dbo::ptr<UserState>> &node_state : m_UserStateLookup )
      node_state.second.get();
    for( const pair<WTreeNode * const,Dbo::ptr<UserFileInDb>> &node_file : m_UserFileInDbLookup )
      node_file.second.get();
    transaction.commit();
  }catch( std::exception &e )
  {
    cerr << "SnapshotBrowser::readFromDbAgain: " << e.what() << endl;
  }
}//void readFromDbAgain()


void SnapshotBrowser::deleteChecked()
{
  const vector<WTreeNode *> state_nodes = checkedStateNodes();
  const vector<WTreeNode *> file_nodes = checkedFileNodes();

  size_t num_states = 0, num_files = 0, num_in_use = 0;
  bool any_failed = false;

  for( WTreeNode * const node : state_nodes )
  {
    const map<WTreeNode *,Dbo::ptr<UserState>>::const_iterator pos = m_UserStateLookup.find( node );
    if( (pos == end(m_UserStateLookup)) || !pos->second )
      continue;

    const Dbo::ptr<UserState> state = pos->second;
    const long long state_id = state.id();
    try
    {
      UserState::removeFromDatabase( state, *m_session );
      m_viewer->disconnectFilesFromState( state_id );  //(open files of the state shouldnt hold on to it)
      removeTreeNode( node );
      m_stateBytes.erase( state_id );
      m_nrows -= 1;
      num_states += 1;
    }catch( std::exception &e )
    {
      any_failed = true;
      cerr << "SnapshotBrowser::deleteChecked: removing state " << state_id << ": " << e.what() << endl;
    }
  }//for( loop over checked states )

  // Files opened since this window was made (opening one may reconnect it to its row here) can not be deleted either.
  const set<long long> open_now = openFileIds();

  for( WTreeNode * const node : file_nodes )
  {
    const map<WTreeNode *,Dbo::ptr<UserFileInDb>>::const_iterator pos = m_UserFileInDbLookup.find( node );
    if( (pos == end(m_UserFileInDbLookup)) || !pos->second )
      continue;

    Dbo::ptr<UserFileInDb> file = pos->second;
    const long long file_id = file.id();
    if( m_openFileIds.count( file_id ) || open_now.count( file_id ) )
    {
      num_in_use += 1;
      continue;
    }

    try
    {
      DataBaseUtils::DbTransaction transaction( *m_session );

      // A row a saved state uses (or older rows hang off) is only ever removed with that state.
      if( UserFileInDb::isOwnedByState( file, *m_session->session() ) )
      {
        transaction.commit();
        num_in_use += 1;
        continue;
      }

      file.remove();  //its UserFileInDbData goes with it (OnDeleteCascade)
      transaction.commit();

      removeTreeNode( node );
      m_fileBytes.erase( file_id );
      num_files += 1;
    }catch( std::exception &e )
    {
      any_failed = true;
      DataBaseUtils::forgetChanges( file );
      cerr << "SnapshotBrowser::deleteChecked: removing spectrum file " << file_id << ": " << e.what() << endl;
    }
  }//for( loop over checked unsaved spectra )

  if( any_failed )
    readFromDbAgain();

  if( m_unsavedNode && m_unsavedNode->childNodes().empty() )
  {
    removeTreeNode( m_unsavedNode );
    m_nrows -= 1;
  }else
  {
    updateUnsavedNodeLabel();
  }

  if( num_states || num_files )
    passMessage( WString::tr("sb-deleted-checked").arg( static_cast<int>( num_states ) )
                   .arg( static_cast<int>( num_files ) ), WarningWidget::WarningMsgInfo );
  if( num_in_use )
    passMessage( WString::tr("sb-not-deleted-in-use").arg( static_cast<int>( num_in_use ) ), WarningWidget::WarningMsgMedium );
  if( any_failed )
    passMessage( WString::tr("sb-err-removing-snapshot"), WarningWidget::WarningMsgHigh );

  if( m_editWindow )
    AuxWindow::deleteAuxWindow( m_editWindow.get() );

  selectionChanged();
  updateCheckedSummary();
}//void deleteChecked()


void SnapshotBrowser::loadSnapshotSelected()
{
  std::set<Wt::WTreeNode *> sets = m_snapshotTable->selectedNodes();
  
  if( sets.empty() )
    return;
  
  //Only one row selected
  Wt::WTreeNode * selectedTreeNode = *sets.begin();
  
  Dbo::ptr<UserState> dbstate;
  const auto statepos = m_UserStateLookup.find(selectedTreeNode);
  if( statepos != end(m_UserStateLookup) )
    dbstate = statepos->second;
  
  if( !dbstate )
  {
    m_loadSnapshotButton->disable();
    return;
  }//if( !indices.size() )
  
  
  
  //Now we have to make 'dbfile' be associated with same session of
  //  m_viewer->m_user.session()  {I dont know what would happen otherwise)
  if( dbstate.id() >= 0 )
  {
    std::shared_ptr<DataBaseUtils::DbSession> sql = m_viewer->sql();
    DataBaseUtils::DbTransaction transaction( *sql );
    dbstate = sql->session()->find< UserState >()
    .where( "id = ?").bind( dbstate.id() );
    transaction.commit();
  }//if( dbfile.id() >= 0 )
  
  if( !dbstate || dbstate.id() < 0 )
  {
    passMessage( WString::tr("sb-err-loading-from-db"), WarningWidget::WarningMsgHigh );
    m_finished.emit();
    return;
  }//if( !selected )
  
  try
  {
    m_viewer->loadStateFromDb( dbstate );
    
    passMessage( WString::tr("sb-state-loaded").arg( Wt::Utils::htmlEncode( dbstate.get()->name ) ),
                 WarningWidget::WarningMsgInfo );
  }catch( std::exception &e )
  {
    passMessage( WString::tr("sb-failed-to-load-state"), WarningWidget::WarningMsgHigh );
    cerr << "SnapshotBrowser::loadSelected() caught: " << e.what() << endl;
  }//try / catch
  
  m_finished.emit();
}//void loadSnapshotSelected()


void SnapshotBrowser::loadSpectraSelected()
{
    std::set<Wt::WTreeNode *> sets = m_snapshotTable->selectedNodes();
    
    if( sets.empty() )
        return;
    
    //Only one row selected
    Wt::WTreeNode * selectedTreeNode = *sets.begin();
   
        
        if (!m_UserFileInDbLookup[selectedTreeNode])
        {
            m_loadSpectraButton->disable();
            return;
        }//if( !indices.size() )
        Dbo::ptr<UserFileInDb> dbfile = m_UserFileInDbLookup[selectedTreeNode];

    //Now we have to make 'dbfile' be associated with same session of
    //  m_viewer->m_user.session()
    if( dbfile.id() >= 0 )
    {
        std::shared_ptr<DataBaseUtils::DbSession> sql = m_viewer->sql();
        DataBaseUtils::DbTransaction transaction( *sql );
        dbfile = sql->session()->find< UserFileInDb >()
        .where( "id = ?").bind( dbfile.id() );
        transaction.commit();
    }//if( dbfile.id() >= 0 )
    
    if( !dbfile || dbfile.id() < 0 )
    {
        passMessage( WString::tr("sb-err-loading-from-db"), WarningWidget::WarningMsgHigh );
        m_finished.emit();
        return;
    }//if( !selected )

    if( !m_header || m_header->m_uuid.empty() )
    {
        
        int snapshot_id = -1;
        
        SpecUtils::SpectrumType type = SpecUtils::SpectrumType::Foreground;
        if( m_buttonbox->isVisible() )
            type = SpecUtils::SpectrumType( m_buttonGroup->checkedId() );
        
        int modelrow = -1;
        std::shared_ptr<SpecMeas> measurement;
        std::shared_ptr<SpectraFileHeader> header;
        
        //Now should check if already opened
        SpectraFileModel *specmodel = m_manager->model();
        for( int row = 0; row < specmodel->rowCount(); ++row )
        {
            std::shared_ptr<SpectraFileHeader> thisheader
            = specmodel->fileHeader( row );
            Wt::Dbo::ptr<UserFileInDb> dbentry = thisheader->dbEntry();
            if( dbentry.id() == dbfile.id() )
            {
                modelrow = row;
                dbfile = dbentry;
                header = thisheader;
                measurement = thisheader->parseFile();
                if( measurement == m_viewer->measurment(type) )
                {
                    if( snapshot_id >= 0 )
                    {
                        std::shared_ptr<SpecMeas> meas = retrieveMeas( snapshot_id );
                        if( meas )
                        {
                            thisheader->setMeasurmentInfo( meas );
                            m_manager->displayFile( row, meas, type, false, false, SpecMeasManager::VariantChecksToDo::None );
                        }//if( meas )
                    }//if( snapshot_id )
                    
                    passMessage(WString::tr("sb-already-opened"), WarningWidget::WarningMsgInfo);
                    m_finished.emit();
                    return;
                } //measurement == m_viewer->measurment(type)
                break;
            } //if( dbentry.id() == dbfile.id() )
        }//for( int row = 0; row < specmodel->rowCount(); ++row )
        
        if( modelrow < 0 )
            modelrow = m_manager->setDbEntry( dbfile, header, measurement, true );
        
        m_manager->displayFile( modelrow, measurement, type, false, false, SpecMeasManager::VariantChecksToDo::None );
    }
    else
    {
        //Copied from 
        //dorevert() is only called from within the application loop
        SpectraFileModel *m_model = m_manager->model();
        if( !dbfile || !m_header || !m_model || !wApp )
            throw runtime_error( "DbSpecFileItem: invalid input or no wApp" );
        
        if( dbfile->userHasModified )
        {
            m_header->setNotACandiateForSavingToDb();
            
            // Load the resumed copy as the spectrum type the just-opened copy is displayed as
            const shared_ptr<SpecMeas> justOpened = m_header->measurementIfInMemory();
            SpecUtils::SpectrumType type = SpecUtils::SpectrumType::Foreground;
            for( const SpecUtils::SpectrumType t : { SpecUtils::SpectrumType::Foreground,
                                                     SpecUtils::SpectrumType::Background,
                                                     SpecUtils::SpectrumType::SecondForeground } )
            {
                if( justOpened && (m_viewer->measurment(t) == justOpened) )
                {
                    type = t;
                    break;
                }
            }//for( loop over spectrum types )
            
            // After displaying the resumed copy, put it in place of the just-opened one anywhere
            //  else that is still displayed, then remove the just-opened one, so nothing displayed
            //  is left out of the file model.
            const auto removeJustOpened = [this, justOpened]( const shared_ptr<SpecMeas> &resumed ){
                m_manager->displayInPlaceOf( justOpened, resumed );
                m_manager->removeFile( m_header, true );
            };
            
            //go through and make sure file isnt already open
            for( int row = 0; row < m_model->rowCount(); ++row )
            {
                std::shared_ptr<SpectraFileHeader> header = m_model->fileHeader( row );
                Wt::Dbo::ptr<UserFileInDb> entry = header ? header->dbEntry() : Wt::Dbo::ptr<UserFileInDb>();
                if( (header != m_header) && entry && (entry.id() == dbfile.id()) )
                {
                    std::shared_ptr<SpecMeas> measurement = header->parseFile();
                    m_manager->displayFile( row, measurement, type, false, false, SpecMeasManager::VariantChecksToDo::None );
                    removeJustOpened( measurement );
                    m_finished.emit();
                    return;
                }//if( entry.id() == dbfile.id() )
            }//for( int row = 0; row < m_model->rowCount(); ++row )
            
            try
            {
                std::shared_ptr< SpectraFileHeader > header;
                std::shared_ptr< SpecMeas >  measurement;
                const int modelRow = m_manager->setDbEntry( dbfile, header,
                                                           measurement, true );
                m_manager->displayFile( modelRow, measurement, type, false, false, SpecMeasManager::VariantChecksToDo::None );
                removeJustOpened( measurement );
            }catch( exception &e )
            {
                cerr << "\n\nSnapshotModel\n\tCaught: " << e.what() << "\n\n";
                passMessage( WString::tr("sb-err-displaying-measurement"), WarningWidget::WarningMsgHigh );
            }//try / catch
        }else
        {
            m_header->setDbEntry( dbfile );
        }//if( dbfile->userHasModified )
    }
  
  m_finished.emit();
}//void loadSpectraSelected


int SnapshotBrowser::numSnaphots() const
{
  return m_nrows;
};


AutosavedSpectrumBrowser::AutosavedSpectrumBrowser(
                           const std::vector<Wt::Dbo::ptr<UserFileInDb>> &modifiedFiles,
                           SpecUtils::SpectrumType type,
                           SpectraFileModel *fileModel,
                           SpecMeasManager *manager,
                           std::shared_ptr<SpectraFileHeader> header )
: WContainerWidget(),
  m_loadedASpectrum()
{
  wApp->useStyleSheet( "InterSpec_resources/DbFileBrowser.css" );

  addStyleClass( "AutosavedSpectrumBrowser" );
  WGridLayout *layout = setLayout( std::make_unique<WGridLayout>() );
  layout->setContentsMargins( 0, 0, 0, 0 );
  layout->setVerticalSpacing( 0 );

  const char *msg = "";
  if( header )
    msg = "It looks like you have previously loaded and modified this spectrum file, would you like"
          " to resume your previous work?";
  else
    msg = "Select your previously used spectrum file to continue from.";

  {
    auto txtOwner = std::make_unique<WText>( msg, Wt::TextFormat::XHTML );
    txtOwner->addStyleClass( "ResumeWorkTxt" );
    txtOwner->setInline( false );
    layout->addWidget( std::move(txtOwner), 0, 0 );
  }

  auto containerOwner = std::make_unique<WContainerWidget>();
  WContainerWidget *container = containerOwner.get();
  container->addStyleClass( "AutosavedSpectra" );
  layout->addWidget( std::move(containerOwner), 1, 0 );
  layout->setRowStretch( 1, 1 );

  for( size_t i = 0; i < modifiedFiles.size(); ++i )
  {
    if( !!modifiedFiles[i] )
    {
      auto entry = container->addNew<DbSpecFileItem>( type, fileModel, manager, modifiedFiles[i], header );
      entry->m_loadedASelection.connect( this, &AutosavedSpectrumBrowser::entryWasLoaded );
    }
  }//for( size_t i = 0; i < unModifiedFiles.size(); ++i )
}//AutosavedSpectrumBrowser
 

void AutosavedSpectrumBrowser::entryWasLoaded()
{
  m_loadedASpectrum.emit();
}

Wt::Signal<> &AutosavedSpectrumBrowser::loadedASpectrum()
{
  return m_loadedASpectrum;
}
