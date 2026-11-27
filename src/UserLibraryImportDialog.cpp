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

// The user library exists only where there is a user data folder (not in web deployments).
#if( USE_USER_LIBRARY )

#include <set>
#include <string>
#include <vector>
#include <fstream>
#include <sstream>
#include <iostream>
#include <algorithm>
#include <filesystem>

#include <Wt/WText.h>
#include <Wt/WCheckBox.h>
#include <Wt/WDateTime.h>
#include <Wt/WPushButton.h>
#include <Wt/WApplication.h>
#include <Wt/WButtonGroup.h>
#include <Wt/WEnvironment.h>
#include <Wt/WRadioButton.h>
#include <Wt/WContainerWidget.h>

#include "SpecUtils/StringAlgo.h"
#include "SpecUtils/Filesystem.h"

#include "InterSpec/AppUtils.h"
#include "InterSpec/InterSpec.h"
#include "InterSpec/UserLibrary.h"
#include "InterSpec/WidgetUtils.h"
#include "InterSpec/UserLibraryWindow.h"
#include "InterSpec/UserLibraryPackage.h"
#include "InterSpec/UserLibraryImportDialog.h"

#if( USE_DB_TO_STORE_SPECTRA )
#include "InterSpec/DataBaseUtils.h"
#include "InterSpec/InterSpecUser.h"
#include "InterSpec/UserStatePackage.h"
#endif

using namespace std;
using namespace Wt;

namespace DataBaseUtils
{
  class DbSession;
}


namespace
{
  std::filesystem::path to_fs_path( const string &utf8 )
  {
#ifdef _WIN32
    return std::filesystem::path( SpecUtils::convert_from_utf8_to_utf16( utf8 ) );
#else
    return std::filesystem::path( utf8 );
#endif
  }


  WText *add_text( WContainerWidget *parent, const WString &txt, const char *style_class )
  {
    WText *t = parent->addNew<WText>( txt, TextFormat::Plain );
    t->setInline( false );
    if( style_class )
      t->addStyleClass( style_class );
    return t;
  }


#if( USE_DB_TO_STORE_SPECTRA )
  // DbItemInfo::changes holds a UserStatePackage::LocalCopy::Changes as an int (the header can not include
  //  UserStatePackage.h); copy_badge_key relies on these values.
  static_assert( static_cast<int>( UserStatePackage::LocalCopy::Changes::NoCopy ) == 0
                 && static_cast<int>( UserStatePackage::LocalCopy::Changes::Same ) == 1
                 && static_cast<int>( UserStatePackage::LocalCopy::Changes::Local ) == 2
                 && static_cast<int>( UserStatePackage::LocalCopy::Changes::Incoming ) == 3
                 && static_cast<int>( UserStatePackage::LocalCopy::Changes::Both ) == 4
                 && static_cast<int>( UserStatePackage::LocalCopy::Changes::Unknown ) == 5,
                 "copy_badge_key, and DbItemInfo::changes, use these values" );
#endif

  /** Whether a database-import type is spectrum files that are not part of a saved state (else saved states). */
  bool is_spectrum_type( const string &typeId )
  {
#if( USE_DB_TO_STORE_SPECTRA )
    return (typeId == UserStatePackage::SpectrumTypeId);
#else
    return false;
#endif
  }//is_spectrum_type(...)


  /** The badge for a saved state (or spectrum file) the user already has a copy of (see
   UserStatePackage::LocalCopy::Changes).
   */
  const char *copy_badge_key( const int changes, const bool localSavedLater, const bool isSpectrum )
  {
    switch( changes )
    {
      case 2:  return "ul-import-copy-local";     //Local
      case 3:  return "ul-import-copy-incoming";  //Incoming
      case 4:  return "ul-import-copy-both";      //Both
      case 5:  return localSavedLater ? "ul-import-copy-yours-later" : "ul-import-copy-this-later";  //Unknown
      default: return isSpectrum ? "ul-import-spectrum-have-db" : "ul-import-state-have-db";  //Same
    }
  }//copy_badge_key(...)


  /** "A, B, C and 4 more", or the file name when there are no names. */
  WString names_label( const vector<string> &names, const string &rel_path )
  {
    if( names.empty() )
      return WString::fromUTF8( SpecUtils::filename( rel_path ) );

    string joined;
    for( size_t i = 0; (i < names.size()) && (i < 3); ++i )
      joined += (i ? ", " : "") + names[i];
    WString answer = WString::fromUTF8( joined );
    if( names.size() > 3 )
    {
      answer += WString::fromUTF8( " " );
      answer += WString::tr( "ul-item-more-names" ).arg( static_cast<int>( names.size() - 3 ) );
    }
    return answer;
  }//names_label(...)


  const char *state_key( const UserLibraryPackage::ItemState state )
  {
    using UserLibraryPackage::ItemState;
    switch( state )
    {
      case ItemState::New:         return "ul-import-state-new";
      case ItemState::AlreadyHave: return "ul-import-state-have";
      case ItemState::Unchanged:   return "ul-import-state-unchanged";
      case ItemState::Update:      return "ul-import-state-update";
      case ItemState::Conflict:    return "ul-import-state-conflict";
      case ItemState::NeedsNewer:  return "ul-import-state-newer";
      case ItemState::Unreadable:  return "ul-import-state-unreadable";
    }
    return "ul-import-state-new";
  }//state_key(...)


  /** The text of a sensitive item: an LLM skill's markdown files (SKILL.md first), or the file itself. */
  string sensitive_text( const UserLibrary::FoundItem &item )
  {
    string answer;
    vector<string> files = item.isFolder ? SpecUtils::recursive_ls( item.path, ".md" )
                                         : vector<string>{ item.path };
    std::sort( begin(files), end(files), []( const string &lhs, const string &rhs ){
      const bool lhs_main = (SpecUtils::filename( lhs ) == "SKILL.md");
      const bool rhs_main = (SpecUtils::filename( rhs ) == "SKILL.md");
      return (lhs_main != rhs_main) ? lhs_main : (lhs < rhs);
    } );

    for( const string &f : files )
    {
      std::ifstream input( to_fs_path( f ), ios::in | ios::binary );
      std::ostringstream strm;
      strm << input.rdbuf();
      if( item.isFolder )
        answer += "=== " + UserLibrary::relativePath( item.path, f ) + " ===\n";
      answer += strm.str() + "\n\n";
      if( answer.size() > 200*1024 )
      {
        answer.resize( 200*1024 );
        answer += "\n…";
        break;
      }
    }//for( loop over markdown files )

    return answer;
  }//sensitive_text(...)
}//namespace


UserLibraryImportDialog *UserLibraryImportDialog::start( const std::string &archivePath,
                                                         const std::string &displayName )
{
  // The upload's spool file goes away when the request finishes, so work on a copy.
  string copy = SpecUtils::temp_file_name( "interspec_pkg_" + UserLibrary::newUuid().substr( 0, 8 ),
                                           SpecUtils::temp_dir() );
  std::error_code ec;
  std::filesystem::copy_file( to_fs_path( archivePath ), to_fs_path( copy ),
                              std::filesystem::copy_options::overwrite_existing, ec );
  if( ec )
  {
    cerr << "UserLibraryImportDialog: could not copy '" << archivePath << "': " << ec.message() << endl;
    copy.clear();
  }

  UserLibraryImportDialog *dialog = AuxWindow::make<UserLibraryImportDialog>( displayName, copy );
  dialog->finished().connect( [dialog](){ AuxWindow::deleteAuxWindow( dialog ); } );

  if( copy.empty() )
  {
    dialog->showError( WString::tr( "ul-import-error" ).arg( WString::fromUTF8( displayName ) )
                         .arg( WString::fromUTF8( ec.message() ) ) );
    return dialog;
  }

  const WidgetUtils::WidgetHandle self( dialog );
  const shared_ptr<shared_ptr<UserLibraryPackage::Inspection>> result
                                    = make_shared<shared_ptr<UserLibraryPackage::Inspection>>();
  AppUtils::run_on_ioservice( [copy, displayName, result](){
      *result = UserLibraryPackage::inspect( copy, displayName );
    },
    [self, result](){
      UserLibraryImportDialog * const dlg = self.resolve_as<UserLibraryImportDialog>();
      if( dlg )
        dlg->inspectionDone( *result );
      else if( *result )
        UserLibraryPackage::discard( **result );  // the dialog was closed while checking
      if( wApp )
        wApp->triggerUpdate();
    } );

  return dialog;
}//start(...)


UserLibraryImportDialog::UserLibraryImportDialog( const std::string &displayName, const std::string &archiveCopy )
  : AuxWindow( WString::tr("ul-import-title"),
               (AuxWindowProperties::TabletNotFullScreen | AuxWindowProperties::DisableCollapse
                | AuxWindowProperties::SetCloseable) ),
    m_displayName( displayName ),
    m_archiveCopy( archiveCopy ),
    m_inspection(),
    m_installing( false ),
    m_installed( false ),
    m_body( nullptr ),
    m_install( nullptr ),
    m_cancel( nullptr )
{
  InterSpec * const viewer = InterSpec::instance();
  if( viewer )
    viewer->useMessageResourceBundle( "UserLibrary" );
  wApp->useStyleSheet( "InterSpec_resources/UserLibrary.css" );

  addStyleClass( "UserLibImportDialog" );
  contents()->setOverflow( Overflow::Auto, Orientation::Vertical );
  m_body = contents()->addNew<WContainerWidget>();
  m_body->addStyleClass( "UserLibImport" );

  add_text( m_body, WString::tr( "ul-import-checking" ).arg( WString::fromUTF8( displayName ) ), "UserLibBusy" );

  m_install = footer()->addNew<WPushButton>( WString::tr( "ul-install" ) );
  WidgetUtils::applyButtonRole( m_install, WidgetUtils::ButtonRole::Affirm );
  m_install->disable();
  m_install->clicked().connect( this, &UserLibraryImportDialog::startInstall );

  m_cancel = addCloseButtonToFooter( WString::tr( "Cancel" ), WidgetUtils::ButtonRole::Dismiss );
  m_cancel->clicked().connect( this, &AuxWindow::hide );

  rejectWhenEscapePressed();

  if( viewer && !viewer->isPhone() )
  {
    const int w = viewer->renderedWidth(), h = viewer->renderedHeight();
    if( (w > 0) && (h > 0) )
      resizeWindow( std::min( 720, (9*w)/10 ), std::min( 760, (9*h)/10 ) );
  }
  show();
  centerWindow();
}//UserLibraryImportDialog constructor


UserLibraryImportDialog::~UserLibraryImportDialog()
{
  if( m_inspection && !m_installed && !m_installing )
    UserLibraryPackage::discard( *m_inspection );

  if( !m_archiveCopy.empty() )
    SpecUtils::remove_file( m_archiveCopy );
}//~UserLibraryImportDialog()


void UserLibraryImportDialog::showError( const Wt::WString &message )
{
  m_body->clear();
  add_text( m_body, message, "UserLibError" );
  m_install->hide();
  m_cancel->setText( WString::tr( "Close" ) );
}//showError(...)


void UserLibraryImportDialog::inspectionDone( std::shared_ptr<UserLibraryPackage::Inspection> inspection )
{
  m_inspection = inspection;
  if( !inspection )
  {
    showError( WString::tr( "ul-import-error" ).arg( WString::fromUTF8( m_displayName ) )
                 .arg( WString::tr( "ul-import-unknown-error" ) ) );
    return;
  }

  if( !inspection->error.empty() )
  {
    showError( WString::tr( "ul-import-error" ).arg( WString::fromUTF8( m_displayName ) )
                 .arg( WString::fromUTF8( inspection->error ) ) );
    return;
  }

  // Saved app states, and spectrum files that are not part of one: what they are, and whether the user already
  //  has them (a quick look, on this thread, at each "state.xml" / "spectrum.xml", and the database).
  m_dbItems.clear();
#if( USE_DB_TO_STORE_SPECTRA )
  InterSpec * const viewer = InterSpec::instance();
  const shared_ptr<DataBaseUtils::DbSession> sql = viewer ? viewer->sql() : nullptr;
  const Wt::Dbo::ptr<InterSpecUser> user = viewer ? viewer->user() : Wt::Dbo::ptr<InterSpecUser>();
  const int tz_offset_secs = wApp ? (wApp->environment().timeZoneOffset().count() * 60) : 0;

  // What the user's copy is, for display
  const auto set_local_copy = [tz_offset_secs]( DbItemInfo &info, const UserStatePackage::LocalCopy &copy ){
    info.alreadyHave = (copy.changes != UserStatePackage::LocalCopy::Changes::NoCopy);
    info.changes = static_cast<int>( copy.changes );
    info.localName = copy.localName;
    if( copy.localSaved.isValid() )
      info.localSaved = copy.localSaved.addSecs( tz_offset_secs ).toString( DATE_TIME_FORMAT_STR ).toUTF8();
    info.localSavedLater = copy.localSavedLater;
    info.tagsOnlyIncoming = copy.tagsOnlyIncoming;
    info.tagsOnlyLocal = copy.tagsOnlyLocal;
  };//set_local_copy lambda

  for( const UserLibraryPackage::IncomingItem &item : inspection->items )
  {
    const bool is_spectrum = (item.typeId == UserStatePackage::SpectrumTypeId);
    if( ((item.typeId != UserStatePackage::TypeId) && !is_spectrum)
        || (item.validation.status != UserLibrary::Status::Ok) )
      continue;

    DbItemInfo info;
    info.typeId = item.typeId;

    // A spectrum file that is not part of a state: its name, and whether the user has it too.
    if( is_spectrum )
    {
      try
      {
        const UserStatePackage::SpectrumFile file = UserStatePackage::readSpectrumFolder( item.found.path, false );
        info.name = file.info.filename;
        info.description = file.info.description;
        info.numBytes = SpecUtils::file_size( SpecUtils::append_path( item.found.path, file.path ) );

        const Wt::WDateTime saved = file.info.serializeTime;
        if( saved.isValid() )
          info.savedTime = saved.addSecs( tz_offset_secs ).toString( DATE_TIME_FORMAT_STR ).toUTF8();

        if( sql && user )
        {
          DataBaseUtils::DbTransaction transaction( *sql );
          set_local_copy( info, UserStatePackage::findLocalSpectrumCopy( file, *sql->session(), user.id() ) );
          transaction.commit();
        }
      }catch( std::exception &e )
      {
        cerr << "UserLibraryImportDialog: reading spectrum file '" << item.relPath << "': " << e.what() << endl;
      }

      m_dbItems[item.relPath] = info;
      continue;
    }//if( is_spectrum )

    try
    {
      const UserStatePackage::StateInfo state = UserStatePackage::readStateFolder( item.found.path, false );
      info.name = state.state.name.toUTF8();
      info.description = state.state.description.toUTF8();
      info.numTags = static_cast<size_t>( std::count_if( begin(state.children), end(state.children),
                     []( const UserStatePackage::StateInfo &c ){ return c.state.stateType == UserState::kUserSaved; } ) );  //not auto-saved work

      const Wt::WDateTime saved = state.state.serializeTime;
      if( saved.isValid() )
        info.savedTime = saved.addSecs( tz_offset_secs ).toString( DATE_TIME_FORMAT_STR ).toUTF8();

      std::function<void(const UserStatePackage::StateInfo &)> add_bytes;
      add_bytes = [&info, &add_bytes]( const UserStatePackage::StateInfo &s ){
        for( const UserStatePackage::SpectrumFile &f : s.files )
          info.numBytes += SpecUtils::file_size( SpecUtils::append_path( s.folder, f.path ) );
        for( const UserStatePackage::StateInfo &child : s.children )
          add_bytes( child );
      };
      add_bytes( state );

      if( sql && user )
      {
        DataBaseUtils::DbTransaction transaction( *sql );
        set_local_copy( info, UserStatePackage::findLocalCopy( state, *sql->session(), user.id() ) );
        transaction.commit();
      }
    }catch( std::exception &e )
    {
      cerr << "UserLibraryImportDialog: reading saved state '" << item.relPath << "': " << e.what() << endl;
    }

    m_dbItems[item.relPath] = info;
  }//for( loop over items )
#endif //USE_DB_TO_STORE_SPECTRA

  render();
}//inspectionDone(...)


bool UserLibraryImportDialog::onlyDatabaseItems() const
{
  if( !m_inspection || m_inspection->items.empty() )
    return false;

  for( const UserLibraryPackage::IncomingItem &item : m_inspection->items )
  {
    const UserLibrary::AssetType * const type = UserLibrary::assetType( item.typeId );
    if( !type || !type->databaseImport )
      return false;
  }
  return true;
}//onlyDatabaseItems()


void UserLibraryImportDialog::render()
{
  using UserLibraryPackage::ItemState;
  using UserLibraryPackage::Relation;

  m_body->clear();
  m_useIncoming.clear();
  m_keepExisting.clear();
  m_sensitiveConfirms.clear();
  m_dbImport.clear();
  m_skipCopies.clear();

  const UserLibraryPackage::Inspection &insp = *m_inspection;
  const UserLibrary::Manifest &m = insp.manifest;

  // --- The package ---
  WContainerWidget *head = m_body->addNew<WContainerWidget>();
  head->addStyleClass( "UserLibPkgHead" );
  WContainerWidget *title_line = head->addNew<WContainerWidget>();
  title_line->addStyleClass( "UserLibPkgTitleLine" );
  title_line->addNew<WText>( WString::fromUTF8( m.name ), TextFormat::Plain )->addStyleClass( "UserLibPkgName" );
  title_line->addNew<WText>( WString::tr( "ul-pkg-version" ).arg( WString::fromUTF8( m.version ) ), TextFormat::Plain )
    ->addStyleClass( "UserLibPkgVersion" );

  if( !m.handling.empty() )
    add_text( head, WString::tr( "ul-pkg-handling" ).arg( WString::fromUTF8( m.handling ) ), "UserLibHandling" );

  string by;
  for( const string &s : { m.author, m.organization } )
    if( !s.empty() )
      by += (by.empty() ? "" : " · ") + s;
  if( !by.empty() )
    add_text( head, WString::tr( "ul-pkg-by" ).arg( WString::fromUTF8( by ) ), "UserLibPkgMeta" );
  if( !m.contact.empty() )
    add_text( head, WString::tr( "ul-pkg-contact" ).arg( WString::fromUTF8( m.contact ) ), "UserLibPkgMeta" );
  if( !m.created.empty() )
    add_text( head, WString::tr( "ul-pkg-created" ).arg( WString::fromUTF8( m.created.substr( 0, 10 ) ) ), "UserLibPkgMeta" );
  if( !m.description.empty() )
    add_text( head, WString::fromUTF8( m.description ), "UserLibPkgDesc" );
  if( !m.notes.empty() )
    add_text( head, WString::fromUTF8( m.notes ), "UserLibPkgNotes" );
  if( !insp.hadManifest )
    add_text( head, WString::tr( "ul-import-no-manifest" ), "UserLibWarn" );

  // --- Compared with what is installed ---
  if( insp.installed )
  {
    const string old_version = insp.installed->manifest.version;
    switch( insp.relation )
    {
      case Relation::NewPackage:
        break;

      case Relation::Update:
        add_text( m_body, WString::tr( "ul-import-update" ).arg( WString::fromUTF8( old_version ) )
                            .arg( WString::fromUTF8( m.version ) ), "UserLibInfo" );
        break;

      case Relation::Reinstall:
        add_text( m_body, WString::tr( "ul-import-reinstall" ).arg( WString::fromUTF8( m.version ) ), "UserLibInfo" );
        break;

      case Relation::SameVersionDifferent:
        add_text( m_body, WString::tr( "ul-import-same-version" ).arg( WString::fromUTF8( m.version ) ), "UserLibWarn" );
        break;

      case Relation::Downgrade:
        add_text( m_body, WString::tr( "ul-import-downgrade" ).arg( WString::fromUTF8( m.version ) )
                            .arg( WString::fromUTF8( old_version ) ), "UserLibWarn" );
        break;
    }//switch( insp.relation )

    if( insp.relation != Relation::Reinstall )
      add_text( m_body, WString::tr( "ul-import-update-summary" ).arg( static_cast<int>( insp.added.size() ) )
                          .arg( static_cast<int>( insp.changed.size() ) ).arg( static_cast<int>( insp.removed.size() ) ),
                "UserLibPkgMeta" );

    if( !insp.locallyModified.empty() )
      add_text( m_body, WString::tr( "ul-import-modified" ).arg( static_cast<int>( insp.locallyModified.size() ) ), "UserLibWarn" );

    if( insp.authorChanged )
    {
      const UserLibrary::Manifest &old_m = insp.installed->manifest;
      const string was = old_m.author + (old_m.organization.empty() ? "" : (" · " + old_m.organization));
      const string now = m.author + (m.organization.empty() ? "" : (" · " + m.organization));
      add_text( m_body, WString::tr( "ul-import-author-changed" ).arg( WString::fromUTF8( was ) )
                          .arg( WString::fromUTF8( now ) ), "UserLibWarn" );
    }

    if( !insp.changesSince.empty() )
    {
      WContainerWidget *changes = m_body->addNew<WContainerWidget>();
      changes->addStyleClass( "UserLibChanges" );
      add_text( changes, WString::tr( "ul-import-changes-since" ), "UserLibSubhead" );
      for( const UserLibrary::ManifestPreviousVersion &v : insp.changesSince )
      {
        const string when = v.created.empty() ? string() : (" (" + v.created.substr( 0, 10 ) + ")");
        add_text( changes, WString::tr( "ul-pkg-history-entry" ).arg( WString::fromUTF8( v.version ) )
                             .arg( WString::fromUTF8( when ) ), "UserLibHistVersion" );
        if( !v.changes.empty() )
          add_text( changes, WString::fromUTF8( v.changes ), "UserLibHistText" );
      }
    }//if( !insp.changesSince.empty() )
  }//if( insp.installed )

  // --- Summary, and the conflict shortcuts ---
  size_t num_new = 0, num_have = 0, num_choice = 0;
  for( const UserLibraryPackage::IncomingItem &item : insp.items )
  {
    const map<string,DbItemInfo>::const_iterator db_pos = m_dbItems.find( item.relPath );
    if( db_pos != end(m_dbItems) )
    {
      num_have += db_pos->second.alreadyHave;
      num_new += !db_pos->second.alreadyHave;
      continue;
    }

    num_new += (item.state == ItemState::New) || (item.state == ItemState::Update);
    num_have += (item.state == ItemState::AlreadyHave) || (item.state == ItemState::Unchanged);
    num_choice += (item.state == ItemState::Conflict);
  }

  WContainerWidget *summary = m_body->addNew<WContainerWidget>();
  summary->addStyleClass( "UserLibSummary" );
  const WString summary_txt = onlyDatabaseItems()
       ? WString::tr( "ul-import-db-summary" ).arg( static_cast<int>( num_new ) ).arg( static_cast<int>( num_have ) )
       : WString::tr( "ul-import-summary" ).arg( static_cast<int>( num_new ) )
           .arg( static_cast<int>( num_have ) ).arg( static_cast<int>( num_choice ) );
  summary->addNew<WText>( summary_txt, TextFormat::Plain );
  if( num_choice )
  {
    WPushButton *keep_all = summary->addNew<WPushButton>( WString::tr( "ul-import-keep-all" ) );
    keep_all->addStyleClass( "LinkBtn" );
    keep_all->clicked().connect( [this](){ setAllConflicts( false ); } );
    WPushButton *use_all = summary->addNew<WPushButton>( WString::tr( "ul-import-use-all" ) );
    use_all->addStyleClass( "LinkBtn" );
    use_all->clicked().connect( [this](){ setAllConflicts( true ); } );
  }

  // --- The items, by type ---
  for( const UserLibrary::AssetType &type : UserLibrary::assetTypes() )
  {
    vector<const UserLibraryPackage::IncomingItem *> of_type;
    for( const UserLibraryPackage::IncomingItem &item : insp.items )
      if( item.typeId == type.id )
        of_type.push_back( &item );
    if( of_type.empty() )
      continue;

    WContainerWidget *group = m_body->addNew<WContainerWidget>();
    group->addStyleClass( "UserLibGroup" );
    add_text( group, WString::tr( type.titleKey ), "UserLibGroupTitle" );

    const bool spectra = is_spectrum_type( type.id );

    if( type.databaseImport )
    {
      add_text( group, WString::tr( spectra ? "ul-import-db-spectra" : "ul-import-db-items" ), "UserLibItemNotes" );

      // Those the user already has a copy of start unchecked; one box (re)checks, or unchecks, them all.
      size_t num_copies = 0;
      for( const UserLibraryPackage::IncomingItem *item_ptr : of_type )
      {
        const map<string,DbItemInfo>::const_iterator pos = m_dbItems.find( item_ptr->relPath );
        num_copies += ((pos != end(m_dbItems)) && pos->second.alreadyHave);
      }

      if( num_copies )
      {
        WCheckBox *skip_cb = group->addNew<WCheckBox>( WString::tr( spectra ? "ul-import-skip-spectra-copies"
                                                                           : "ul-import-skip-copies" )
                                                         .arg( static_cast<int>( num_copies ) ) );
        skip_cb->addStyleClass( "UserLibSkipCopies" );
        skip_cb->setInline( false );
        skip_cb->setChecked( true );
        m_skipCopies[type.id] = skip_cb;

        const string type_id = type.id;
        skip_cb->changed().connect( [this, type_id](){
          const map<string,WCheckBox *>::const_iterator skip_pos = m_skipCopies.find( type_id );
          const bool skip = (skip_pos != end(m_skipCopies)) && skip_pos->second->isChecked();
          for( const pair<const string,WCheckBox *> &path_cb : m_dbImport )
          {
            const map<string,DbItemInfo>::const_iterator pos = m_dbItems.find( path_cb.first );
            if( path_cb.second && (pos != end(m_dbItems)) && (pos->second.typeId == type_id) && pos->second.alreadyHave )
              path_cb.second->setChecked( !skip );
          }
          updateInstallButton();
        } );
        add_text( group, WString::tr( spectra ? "ul-import-spectrum-copy-note" : "ul-import-copy-note" ), "UserLibItemNotes" );
      }//if( num_copies )
    }//if( type.databaseImport )

    for( const UserLibraryPackage::IncomingItem *item_ptr : of_type )
    {
      const UserLibraryPackage::IncomingItem &item = *item_ptr;
      WContainerWidget *row = group->addNew<WContainerWidget>();
      row->addStyleClass( "UserLibItem" );

      // A saved app state, or a spectrum file that is not part of one: added to the database if its box is
      //  checked (unchecked if already there).
      const map<string,DbItemInfo>::const_iterator db_pos = m_dbItems.find( item.relPath );
      if( type.databaseImport && (db_pos != end(m_dbItems)) )
      {
        const DbItemInfo &info = db_pos->second;
        WContainerWidget *line = row->addNew<WContainerWidget>();
        line->addStyleClass( "UserLibItemLine" );
        // (A spectrum file's name can be any bytes: checked, so ones that are not UTF-8 show as '?'.)
        WCheckBox *cb = line->addNew<WCheckBox>( WString::fromUTF8( info.name, true ) );
        cb->addStyleClass( "UserLibItemName" );
        cb->setChecked( !info.alreadyHave );
        m_dbImport[item.relPath] = cb;
        const string type_id = type.id;
        cb->changed().connect( [this, type_id](){
          syncSkipCopies( type_id );
          updateInstallButton();
        } );

        if( info.alreadyHave )
        {
          WText *badge = line->addNew<WText>( WString::tr( copy_badge_key( info.changes, info.localSavedLater, spectra ) ),
                                              TextFormat::Plain );
          badge->addStyleClass( "UserLibBadge" );
          if( info.changes != 1 /*Same*/ )
            badge->addStyleClass( "Warn" );
        }

        WString meta = spectra ? WString::tr( "ul-import-spectrum-meta" ).arg( WString::fromUTF8( info.savedTime ) )
                               : WString::tr( "ul-import-db-meta" ).arg( WString::fromUTF8( info.savedTime ) )
                                                                   .arg( static_cast<int>( info.numTags ) );
#if( USE_DB_TO_STORE_SPECTRA )
        meta.arg( WString::fromUTF8( UserStatePackage::bytesText( info.numBytes ) ) );
#else
        meta.arg( WString::fromUTF8( std::to_string( info.numBytes ) ) );
#endif
        add_text( row, meta, "UserLibPkgMeta" );
        if( !info.description.empty() )
          add_text( row, WString::fromUTF8( info.description ), "UserLibItemNotes" );

        // The user's copy: when saved, if renamed, and tags only one copy has (unless just the same as this).
        if( info.alreadyHave
            && ((info.changes != 1 /*Same*/) || (info.localName != info.name)
                || info.tagsOnlyIncoming || info.tagsOnlyLocal) )
        {
          WString yours = (info.localName == info.name)
                            ? WString::tr( "ul-import-copy-yours" ).arg( WString::fromUTF8( info.localSaved ) )
                            : WString::tr( "ul-import-copy-yours-named" ).arg( WString::fromUTF8( info.localName, true ) )
                                                                       .arg( WString::fromUTF8( info.localSaved ) );
          if( info.tagsOnlyIncoming )
            yours = WString( "{1} {2}" ).arg( yours )
                      .arg( WString::tr( "ul-import-copy-tags-incoming" ).arg( static_cast<int>( info.tagsOnlyIncoming ) ) );
          if( info.tagsOnlyLocal )
            yours = WString( "{1} {2}" ).arg( yours )
                      .arg( WString::tr( "ul-import-copy-tags-local" ).arg( static_cast<int>( info.tagsOnlyLocal ) ) );
          add_text( row, yours, "UserLibItemNotes" );
        }//if( info.alreadyHave )

        if( item.hashMismatch )
          add_text( row, WString::tr( "ul-import-hash-mismatch" ), "UserLibWarn" );
        continue;
      }//if( a database item that can be added )

      WContainerWidget *line = row->addNew<WContainerWidget>();
      line->addStyleClass( "UserLibItemLine" );
      line->addNew<WText>( names_label( item.validation.names, item.relPath ), TextFormat::Plain )
        ->addStyleClass( "UserLibItemName" );
      WText *badge = line->addNew<WText>( WString::tr( state_key( item.state ) ), TextFormat::Plain );
      badge->addStyleClass( "UserLibBadge" );
      if( (item.state == ItemState::Conflict) || (item.state == ItemState::NeedsNewer) )
        badge->addStyleClass( "Warn" );
      else if( item.state == ItemState::Unreadable )
        badge->addStyleClass( "Error" );

      add_text( row, WString::fromUTF8( item.relPath ), "UserLibPath" );
      if( !item.notes.empty() )
        add_text( row, WString::fromUTF8( item.notes ), "UserLibItemNotes" );
      if( item.hashMismatch )
        add_text( row, WString::tr( "ul-import-hash-mismatch" ), "UserLibWarn" );
      if( ((item.state == ItemState::Unreadable) || (item.state == ItemState::NeedsNewer))
          && !item.validation.message.empty() )
        add_text( row, WString::fromUTF8( item.validation.message ), "UserLibItemNotes" );

      // Name conflicts the user decides.
      set<string> asked;
      for( const UserLibraryPackage::NameConflict &c : item.conflicts )
      {
        if( c.identical || c.alreadyChosen || !asked.insert( c.name ).second )
          continue;

        WContainerWidget *conflict = row->addNew<WContainerWidget>();
        conflict->addStyleClass( "UserLibConflict" );

        WString source;
        switch( c.existing.source.kind )
        {
          case UserLibrary::SourceKind::BuiltIn: source = WString::tr( "ul-source-builtin" ); break;
          case UserLibrary::SourceKind::User:    source = WString::tr( "ul-source-user" );    break;
          case UserLibrary::SourceKind::Package:
            source = WString::tr( "ul-source-package" ).arg( WString::fromUTF8( c.existing.source.label ) );
            break;
        }

        add_text( conflict, c.overridesBuiltIn
                              ? WString::tr( "ul-import-conflict-builtin" ).arg( WString::fromUTF8( c.name ) )
                              : WString::tr( "ul-import-conflict-with" ).arg( WString::fromUTF8( c.name ) ).arg( source ),
                  nullptr );

        // The radio buttons keep their group alive (each holds a shared_ptr to it).
        const shared_ptr<WButtonGroup> button_group = std::make_shared<WButtonGroup>();
        WRadioButton *keep = conflict->addNew<WRadioButton>( WString::tr( "ul-import-keep-existing" ) );
        keep->setInline( false );
        WRadioButton *use = conflict->addNew<WRadioButton>( WString::tr( "ul-import-use-incoming" ) );
        use->setInline( false );
        button_group->addButton( keep );
        button_group->addButton( use );
        (c.useIncomingByDefault ? use : keep)->setChecked( true );

        const pair<string,string> key( item.typeId, c.name );
        m_useIncoming[key] = use;
        m_keepExisting[key] = keep;

        if( type.kind == UserLibrary::Kind::List )
          add_text( conflict, WString::tr( "ul-import-both-listed" ), "UserLibItemNotes" );
      }//for( loop over conflicts )

      // Items that steer the AI assistant: shown, and confirmed one by one.
      if( type.sensitive && (item.state != ItemState::Unreadable) )
      {
        WContainerWidget *sensitive = row->addNew<WContainerWidget>();
        sensitive->addStyleClass( "UserLibSensitive" );
        add_text( sensitive, WString::tr( "ul-import-sensitive" ), "UserLibWarn" );

        WPushButton *show_text = sensitive->addNew<WPushButton>( WString::tr( "ul-import-sensitive-show" ) );
        show_text->addStyleClass( "LinkBtn" );
        WText *text = add_text( sensitive, WString::fromUTF8( sensitive_text( item.found ) ), "UserLibSkillText" );
        text->hide();
        show_text->clicked().connect( [text, show_text](){ text->show(); show_text->hide(); } );

        WCheckBox *confirm = sensitive->addNew<WCheckBox>( WString::tr( "ul-import-sensitive-confirm" ) );
        confirm->setInline( false );
        confirm->changed().connect( this, &UserLibraryImportDialog::updateInstallButton );
        m_sensitiveConfirms.push_back( confirm );
      }//if( sensitive )
    }//for( loop over items of this type )
  }//for( loop over types )

  // --- What is not installed ---
  for( const bool refused : { true, false } )
  {
    vector<string> files;
    for( const UserLibraryPackage::SkippedFile &s : insp.skipped )
      if( s.refused == refused )
        files.push_back( s.relPath );
    if( files.empty() )
      continue;

    WContainerWidget *skipped = m_body->addNew<WContainerWidget>();
    skipped->addStyleClass( "UserLibSkipped" );
    add_text( skipped, WString::tr( "ul-import-not-installed" )
                         .arg( WString::tr( refused ? "ul-import-refused" : "ul-import-ignored" ) ),
              refused ? "UserLibWarn" : "UserLibSubhead" );
    for( size_t i = 0; (i < files.size()) && (i < 50); ++i )
      add_text( skipped, WString::fromUTF8( files[i] ), "UserLibPath" );
    if( files.size() > 50 )
      add_text( skipped, WString::tr( "ul-item-more-names" ).arg( static_cast<int>( files.size() - 50 ) ), "UserLibPath" );
  }//for( refused, then ignored )

  // --- Fingerprint ---
  WContainerWidget *sha = m_body->addNew<WContainerWidget>();
  sha->addStyleClass( "UserLibSha" );
  add_text( sha, WString::tr( "ul-import-sha" ), "UserLibPkgMeta" );
  add_text( sha, WString::fromUTF8( insp.archiveSha256 ), "UserLibPath UserLibMono" );

  if( onlyDatabaseItems() )
  {
    bool any_states = false, any_spectra = false;
    for( const UserLibraryPackage::IncomingItem &item : insp.items )
      (is_spectrum_type( item.typeId ) ? any_spectra : any_states) = true;
    setWindowTitle( WString::tr( !any_spectra ? "ul-import-title-states"
                                              : (any_states ? "ul-import-title-db" : "ul-import-title-spectra") ) );
  }
  m_install->setText( WString::tr( onlyDatabaseItems() ? "ul-import-btn" : "ul-install" ) );
  m_install->show();
  updateInstallButton();
}//render()


void UserLibraryImportDialog::syncSkipCopies( const std::string &typeId )
{
  const map<string,WCheckBox *>::const_iterator skip_pos = m_skipCopies.find( typeId );
  if( skip_pos == end(m_skipCopies) )
    return;

  // It stays checked only while none of the type's items the user already has is checked.
  bool any_copy_checked = false;
  for( const pair<const string,WCheckBox *> &path_cb : m_dbImport )
  {
    const map<string,DbItemInfo>::const_iterator pos = m_dbItems.find( path_cb.first );
    any_copy_checked |= (path_cb.second && (pos != end(m_dbItems)) && (pos->second.typeId == typeId)
                         && pos->second.alreadyHave && path_cb.second->isChecked());
  }
  skip_pos->second->setChecked( !any_copy_checked );
}//syncSkipCopies(...)


void UserLibraryImportDialog::setAllConflicts( const bool useIncoming )
{
  for( pair<const pair<string,string>,WRadioButton *> &r : (useIncoming ? m_useIncoming : m_keepExisting) )
    r.second->setChecked( true );
  for( pair<const pair<string,string>,WRadioButton *> &r : (useIncoming ? m_keepExisting : m_useIncoming) )
    r.second->setChecked( false );
}//setAllConflicts(...)


void UserLibraryImportDialog::updateInstallButton()
{
  bool all_confirmed = true;
  for( const WCheckBox *cb : m_sensitiveConfirms )
    all_confirmed = all_confirmed && cb->isChecked();

  // Something to do: a file item to install, or a database item (saved state) checked to add.
  bool any_work = false;
  if( m_inspection )
  {
    for( const UserLibraryPackage::IncomingItem &item : m_inspection->items )
    {
      const UserLibrary::AssetType * const type = UserLibrary::assetType( item.typeId );
      if( !type || !type->databaseImport )
      {
        any_work = true;
        break;
      }
    }
  }//if( m_inspection )
  for( const pair<const string,WCheckBox *> &cb : m_dbImport )
    any_work = any_work || cb.second->isChecked();

  const bool can_install = m_inspection && m_inspection->error.empty() && !m_installing && !m_installed
                           && any_work && all_confirmed;
  m_install->setEnabled( can_install );
}//updateInstallButton()


void UserLibraryImportDialog::startInstall()
{
  if( !m_inspection || m_installing || m_installed )
    return;

  UserLibraryPackage::Decisions decisions;
  for( const pair<const pair<string,string>,WRadioButton *> &r : m_useIncoming )
    decisions[r.first] = r.second->isChecked();

  // The saved states, and spectrum files that are not part of one, to add to the database (the folders they
  //  were unpacked to).
  vector<string> state_folders, spectrum_folders;
  for( const UserLibraryPackage::IncomingItem &item : m_inspection->items )
  {
    const map<string,WCheckBox *>::const_iterator cb = m_dbImport.find( item.relPath );
    if( (cb != end(m_dbImport)) && cb->second->isChecked() )
      (is_spectrum_type( item.typeId ) ? spectrum_folders : state_folders).push_back( item.found.path );
  }

  // Only plain values cross to the worker thread; the database is used through a session of its own.
  shared_ptr<DataBaseUtils::DbSession> sql;
  long long user_id = -1;
  string session_id;
#if( USE_DB_TO_STORE_SPECTRA )
  InterSpec * const viewer = InterSpec::instance();
  if( !state_folders.empty() || !spectrum_folders.empty() )
  {
    try
    {
      if( !viewer || !viewer->sql() || !viewer->user() )
        throw runtime_error( "no database is available" );
      sql = make_shared<DataBaseUtils::DbSession>( *viewer->sql() );
      user_id = viewer->user().id();
      session_id = wApp ? wApp->sessionId() : string();
    }catch( std::exception &e )
    {
      showError( WString::tr( "ul-import-install-error" ).arg( WString::fromUTF8( e.what() ) ) );
      return;
    }
  }//if( !state_folders.empty() || !spectrum_folders.empty() )
#endif

  m_installing = true;
  m_install->disable();
  m_cancel->disable();
  m_body->clear();
  add_text( m_body, WString::tr( "ul-loading" ), "UserLibBusy" );

  struct Result
  {
    string error;
    size_t numStates = 0, numSpectra = 0;
    bool installedFiles = false;
  };
  const shared_ptr<Result> result = make_shared<Result>();

  const shared_ptr<UserLibraryPackage::Inspection> inspection = m_inspection;
  const WidgetUtils::WidgetHandle self( this );
  AppUtils::run_on_ioservice( [inspection, decisions, result, state_folders, spectrum_folders, sql, user_id, session_id](){
      try
      {
#if( USE_DB_TO_STORE_SPECTRA )
        if( !state_folders.empty() )
        {
          UserStatePackage::ImportSource source;
          source.packageFile = inspection->displayName;
          source.packageId = inspection->manifest.id;
          source.packageName = inspection->manifest.name;
          source.packageSha256 = inspection->archiveSha256;
          source.packageCreated = inspection->manifest.created;
          source.packageCreatedWith = inspection->manifest.createdWith;
          // One state at a time: read, then added in its own transaction (all are removed again if one fails).
          result->numStates = UserStatePackage::importStateFolders( state_folders, *sql, user_id, session_id, source ).size();
        }

        // Likewise for the spectrum files that are not part of a state.
        if( !spectrum_folders.empty() )
          result->numSpectra = UserStatePackage::importSpectrumFolders( spectrum_folders, *sql, user_id ).size();
#endif

        // Database items are done with (added, or left out); the rest installs as usual.
        if( UserLibraryPackage::removeDatabaseItems( *inspection ) )
        {
          UserLibraryPackage::install( *inspection, decisions );
          result->installedFiles = true;
        }else
        {
          UserLibraryPackage::discard( *inspection );
        }
      }catch( std::exception &e )
      {
        result->error = e.what();
        UserLibraryPackage::discard( *inspection );
      }
    },
    [self, result, inspection](){
      UserLibraryImportDialog * const dlg = self.resolve_as<UserLibraryImportDialog>();
      if( dlg )
        dlg->installDone( result->error, inspection->manifest.name, result->numStates, result->numSpectra,
                          result->installedFiles );
      InterSpec * const viewer = InterSpec::instance();
      if( viewer )
        viewer->userLibraryChanged().emit();
      if( wApp )
        wApp->triggerUpdate();
    } );
}//startInstall()


void UserLibraryImportDialog::installDone( const std::string &error, const std::string &packageName,
                                           const size_t numStatesAdded, const size_t numSpectraAdded,
                                           const bool installedFiles )
{
  m_installing = false;
  m_cancel->enable();

  // What was added to the database: saved app states, and spectrum files that are not part of one.
  vector<WString> added;
  if( numStatesAdded )
    added.push_back( WString::tr( "ul-import-db-added" ).arg( static_cast<int>( numStatesAdded ) ) );
  if( numSpectraAdded )
    added.push_back( WString::tr( "ul-import-spectra-added" ).arg( static_cast<int>( numSpectraAdded ) ) );

  if( !error.empty() )
  {
    WString msg = WString::tr( "ul-import-install-error" ).arg( WString::fromUTF8( error ) );
    for( size_t i = added.size(); i > 0; --i )
      msg = added[i - 1] + " " + msg;
    showError( msg );
    return;
  }

  m_installed = true;
  m_install->hide();
  m_cancel->setText( WString::tr( "Close" ) );

  m_body->clear();

  // What was added to the database, and where to find it.
  if( !added.empty() )
  {
    for( const WString &txt : added )
      add_text( m_body, txt, "UserLibOk" );
#if( USE_DB_TO_STORE_SPECTRA )
    WContainerWidget *links = m_body->addNew<WContainerWidget>();
    links->addStyleClass( "UserLibShowMe" );
    WPushButton *btn = links->addNew<WPushButton>( UserLibraryWindow::whereUsedLabel( UserStatePackage::TypeId ) );
    btn->addStyleClass( "LinkBtn" );
    btn->clicked().connect( [this](){
      hide();  //out of the way of the dialog it opens (closing deletes this dialog, later)
      UserLibraryWindow::showWhereUsed( UserStatePackage::TypeId );
    } );
#endif
  }//if( !added.empty() )

  if( !installedFiles )
    return;

  add_text( m_body, WString::tr( "ul-import-installed" ).arg( WString::fromUTF8( packageName ) ), "UserLibOk" );

  // Where each kind of item it added can be used.
  set<string> types;
  for( const UserLibraryPackage::IncomingItem &item : m_inspection->items )
    types.insert( item.typeId );

  // Some kinds are read when InterSpec starts (reference lines, materials).
  for( const string &type_id : types )
  {
    const UserLibrary::AssetType * const type = UserLibrary::assetType( type_id );
    if( type && (type->apply == UserLibrary::ApplyMode::Restart) )
    {
      add_text( m_body, WString::tr( "ul-import-restart" ), "UserLibWarn" );
      break;
    }
  }

  if( !types.empty() )
  {
    add_text( m_body, WString::tr( "ul-import-where" ), "UserLibSubhead" );
    WContainerWidget *links = m_body->addNew<WContainerWidget>();
    links->addStyleClass( "UserLibShowMe" );
    for( const UserLibrary::AssetType &type : UserLibrary::assetTypes() )
    {
      if( !types.count( type.id ) )
        continue;
      const WString label = UserLibraryWindow::whereUsedLabel( type.id );
      if( label.empty() )
        continue;
      WPushButton *btn = links->addNew<WPushButton>( label );
      btn->addStyleClass( "LinkBtn" );
      const string type_id = type.id;
      btn->clicked().connect( [this, type_id](){
        hide();  //out of the way of the tool it opens (closing deletes this dialog, later)
        UserLibraryWindow::showWhereUsed( type_id );
      } );
    }
  }//if( !types.empty() )

  WPushButton *open_lib = m_body->addNew<WPushButton>( WString::tr( "ul-open-library" ) );
  open_lib->addStyleClass( "LinkBtn" );
  open_lib->clicked().connect( [this](){
    InterSpec * const viewer = InterSpec::instance();
    if( viewer )
      viewer->showUserLibrary();
    hide();
  } );
}//installDone(...)

#endif //#if( USE_USER_LIBRARY )
