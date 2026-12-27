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

#include <fstream>

#include <Wt/Utils.h>
#include <Wt/WMenu.h>
#include <Wt/WText.h>
#include <Wt/WAnchor.h>
#include <Wt/WServer.h>
#include <Wt/WCheckBox.h>
#include <Wt/WResource.h>
#include <Wt/WMenuItem.h>
#include <Wt/WFileUpload.h>
#include <Wt/WGridLayout.h>
#include <Wt/WPushButton.h>
#include <Wt/Http/Request.h>
#include <Wt/Http/Response.h>
#include <Wt/WContainerWidget.h>

#include <Wt/Dbo/Exception.h>

#include "InterSpec/InterSpec.h"
#include "InterSpec/AuxWindow.h"
#include "SpecUtils/Filesystem.h"

#include "InterSpec/ColorTheme.h"
#include "InterSpec/ColorSelect.h"
#include "InterSpec/HelpSystem.h"
#include "InterSpec/SimpleDialog.h"
#include "InterSpec/DataBaseUtils.h"
#include "InterSpec/InterSpecUser.h"
#include "InterSpec/UserPreferences.h"
#include "InterSpec/ColorThemeWidget.h"
#include "InterSpec/UserLibrary.h"
#include "InterSpec/ColorThemeWindow.h"

using namespace std;
using namespace Wt;

namespace
{
  //Equiv to SideMenuItem in UseInfoWindow.h, but reimplemented here for potential styling
  class ThemeMenuItem : public Wt::WMenuItem
  {
  public:
    ThemeMenuItem( const Wt::WString &text,
                  std::unique_ptr<ColorTheme> theme,
                  const bool editable,
                  const std::string &filePath = "" )
    : WMenuItem(text, nullptr, Wt::ContentLoading::Lazy),
      m_editable(editable), m_isEditedSinceApply(false), m_theme( std::move(theme) ),
      m_filePath( filePath )
    {
    }
    
    const ColorTheme *theme() const { return m_theme.get(); }
    bool editable() const { return m_editable;  }

    /** For a theme from a file (a package's): its path relative to the user data folder; else empty. */
    const std::string &filePath() const { return m_filePath; }
    
    bool isEditedSinceApply() const { return m_isEditedSinceApply; }
    void setEditedSinceApply( const bool edited ) { m_isEditedSinceApply = edited; }
    
    void setTheme( std::unique_ptr<ColorTheme> theme )
    {
      m_theme = std::move( theme );
    }
  protected:
    
    const bool m_editable;
    bool m_isEditedSinceApply;
    std::unique_ptr<ColorTheme> m_theme;
    const std::string m_filePath;
  };//class ThemeMenuItem
  
  
  class JsonDownloadResource : public Wt::WResource
  {
    ColorThemeWindow *m_display;
    Wt::WApplication *m_app; //it looks like WApplication::instance() will be valid in handleRequest, but JIC
  public:
    JsonDownloadResource( ColorThemeWindow *parent )
    : WResource(), m_display( parent ), m_app( WApplication::instance() )
    {
      assert( m_app );

      // Have Wt hold the session lock across handleRequest instead of dropping it for us: by
      //  default `WResource::handle` unlocks before invoking us, so the session thread can be
      //  inside `~WResource`'s `beingDeleted()` - waiting on our use-count - while we block
      //  acquiring the lock it holds.  That is a deadlock.  Free: the `WApplication::UpdateLock`
      //  in handleRequest already spanned the whole body, so this only moves it earlier.
      setTakesUpdateLock( true );
    }
    
    virtual ~JsonDownloadResource()
    {
      beingDeleted();
    }
    
    virtual void handleRequest( const Wt::Http::Request &request,
                               Wt::Http::Response &response )
    {
      WApplication::UpdateLock lock( m_app );
      
      if( !lock )
      {
        log("error") << "Failed to WApplication::UpdateLock in JsonDownloadResource.";
        
        response.out() << "Error grabbing application lock to form JsonDownloadResource resource; please report to InterSpec@sandia.gov.";
        response.setStatus(500);
        assert( 0 );
        
        return;
      }//if( !lock )
      
      if( !m_display )
        return;
      string name = m_display->currentThemeTitle();
      if( name.empty() )
        name = "empty";
      
      //Remove bad filename characters
      const string notallowed = "\\/:?\"<>|*";
      for( auto it = begin(name) ; it < end(name) ; ++it )
      {
        if( notallowed.find(*it) != string::npos )
          *it = ' ';
      }
      
      suggestFileName( name + ".json", ContentDisposition::Attachment );
      response.setMimeType( "application/json" );
      response.out() << m_display->currentThemeJson();
    }
  };//class JsonDownloadResource : public Wt::WResource
  
  /** Raises `window` (and, unless on a phone, re-centers it) after a short delay.  A dialog opened by a
   click inside the (non-modal) Color Themes window, or right after InterSpec::showColorThemeWindow()
   re-shows it, ends up under that window, since its raise lands after ours - so, like SimpleDialog,
   raise again on a delay.  The re-center is for the upload dialog, which becomes much larger, once
   the theme preview is added, than when it was first positioned.
   */
  void raiseAndCenterAfterDelay( AuxWindow *window )
  {
    string js = "setTimeout(function(){";
    if( !window->isPhone() )
      js += "Wt.WT.AuxWindowCenter(" + window->jsRef() + ");";
    js += "Wt.WT.AuxWindowBringToFront('" + window->id() + "');},60);";
    window->doJavaScript( js );
  }//void raiseAndCenterAfterDelay( AuxWindow *window )
}//namespace



ColorThemeWindow::ColorThemeWindow( InterSpec *interspec )
: AuxWindow( WString::tr("ctw-window-title"), AuxWindowProperties::TabletNotFullScreen | AuxWindowProperties::SetCloseable ),
m_interspec(interspec),
m_menu( nullptr ),
m_edit( nullptr ),
m_shownItem( nullptr ),
m_removeIcn( nullptr ),
m_addIcn( nullptr ),
m_readOnlyNote( nullptr ),
m_readOnlyText( nullptr ),
m_fileThemesSeparator( nullptr ),
m_close( nullptr ),
m_save( nullptr ),
m_apply( nullptr )
{
  m_interspec->useMessageResourceBundle( "ColorThemeWindow" );
  wApp->useStyleSheet( "InterSpec_resources/ColorThemeWindow.css" );
  
  int w = m_interspec->renderedWidth();
  int h = m_interspec->renderedHeight();
  if( w > 0 && h > 0 )
  {
    const int ww = std::min( std::max( w/2, 750 ), (9*w)/10 );
    const int wh = std::min( std::min( std::max( (6*h)/7, 420), (9*h)/10 ), 1024);
    resizeWindow( ww, wh); //Should have no effect on phones
  }else
  {
    resizeScaledWindow(0.9, 0.95);
  }
  
  auto leftMenuDivOwner = std::make_unique<WContainerWidget>();
  WContainerWidget *leftMenuDiv = leftMenuDivOwner.get();
  leftMenuDiv->addStyleClass( "VerticalColorThemesMenu" );

  auto editDivOwner = std::make_unique<WContainerWidget>();
  WContainerWidget *editDiv = editDivOwner.get();
  editDiv->addStyleClass( "ColorThemeEditContainer" );

  // Built-in themes, and those from a package or file, show up in a disabled editor; without a note,
  //  users take that to mean colours cant be customized at all, rather than that they should clone
  //  the theme first.
  m_readOnlyNote = editDiv->addNew<WContainerWidget>();
  m_readOnlyNote->addStyleClass( "ColorThemeReadOnlyNote" );
  m_readOnlyText = m_readOnlyNote->addNew<WText>( WString::tr("ctw-builtin-readonly") );
  WPushButton *copyBtn = m_readOnlyNote->addNew<WPushButton>( WString::tr("ctw-make-copy-btn") );
  copyBtn->addStyleClass( "LinkBtn" );
  copyBtn->clicked().connect( this, &ColorThemeWindow::cloneThemeCallback );
  m_readOnlyNote->hide();

  m_edit = editDiv->addNew<ColorThemeWidget>();
  m_edit->edited().connect( this, [this](){ themEditedCallback(); } );

  m_edit->addStyleClass( "ColorThemeWindowContents" );

  WGridLayout *leftMenuDivLayout = leftMenuDiv->setLayout( std::make_unique<WGridLayout>() );
  leftMenuDivLayout->setVerticalSpacing( 0 );
  leftMenuDivLayout->setHorizontalSpacing( 0 );
  leftMenuDivLayout->setContentsMargins( 0, 0, 0, 0 );

  {
    auto menuDiv = std::make_unique<WContainerWidget>();
    menuDiv->setOverflow( Wt::Overflow::Auto, Wt::Orientation::Vertical );
    menuDiv->setOverflow( Wt::Overflow::Hidden, Wt::Orientation::Horizontal );
    m_menu = menuDiv->addNew<WMenu>();
    //m_menu->addStyleClass((m_interspec->isMobile() ? "SideMenuPhone" : "SideMenu")); //defined in InterSpec.css
    m_menu->addStyleClass( "SideMenu VerticalNavMenu HeavyNavMenu" );
    leftMenuDivLayout->addWidget( std::move(menuDiv), 0, 0 );
  }

  {
    auto adSubDiv = std::make_unique<WContainerWidget>();
    adSubDiv->addStyleClass( "AddRemoveThemeButtons" );
    // "+" first, and "-" keeps its space when hidden (built-in themes), so neither ever moves
    m_addIcn = adSubDiv->addNew<WContainerWidget>(); //needed or else button wont show up
    m_addIcn->setStyleClass( "AddColorTheme Wt-icon" );
    m_addIcn->clicked().connect( this, &ColorThemeWindow::cloneThemeCallback );
    m_addIcn->setInline( true );
    HelpSystem::attachToolTipOn( {m_addIcn}, WString::tr("ctw-clone-tooltip"), true );

    m_removeIcn = adSubDiv->addNew<WContainerWidget>(); //needed or else button wont show up
    m_removeIcn->setStyleClass( "DeleteColorTheme Wt-icon" );
    m_removeIcn->setInline( true );
    m_removeIcn->setHiddenKeepsGeometry( true );
    m_removeIcn->clicked().connect( this, &ColorThemeWindow::removeThemeCallback );
    HelpSystem::attachToolTipOn( {m_removeIcn}, WString::tr("ctw-remove-tooltip"), true );

    WPushButton *upload = adSubDiv->addNew<WPushButton>( "" );
    upload->setIcon( WLink("InterSpec_resources/images/upload_small.svg") );
    upload->addStyleClass( "LinkBtn UploadBtn UploadColorTheme" );
    HelpSystem::attachToolTipOn( {upload}, WString::tr("ctw-upload-tooltip"), true );
    upload->clicked().connect( this, &ColorThemeWindow::uploadThemeCallback );

    auto downloadResource = std::make_shared<JsonDownloadResource>( this );
    WLink downloadLink( downloadResource );
    downloadLink.setTarget( LinkTarget::NewWindow );

#if( BUILD_AS_OSX_APP || IOS )
    WAnchor *download = adSubDiv->addNew<WAnchor>( downloadLink );
    download->setStyleClass( "LinkBtn DownloadLink DownloadColorTheme" );
    download->setText( "&nbsp;" );
#else
    WPushButton *download = adSubDiv->addNew<WPushButton>();
    download->setIcon( "InterSpec_resources/images/download_small.svg" );
    download->setLink( downloadLink );
    download->setStyleClass( "LinkBtn DownloadBtn DownloadColorTheme" );
#endif

    HelpSystem::attachToolTipOn( {download}, WString::tr("ctw-download-tooltip"), true );

    leftMenuDivLayout->addWidget( std::move(adSubDiv), 1, 0 );
  }

  leftMenuDivLayout->setRowStretch( 0, 1 );

  WGridLayout *layout = stretcher();
  layout->addWidget( std::move(leftMenuDivOwner), 0, 0, AlignmentFlag::Left );
  layout->addWidget( std::move(editDivOwner), 0, 1 );
  layout->setRowStretch(0, 1);
  layout->setColumnStretch( 1, 1 );

  WContainerWidget *foot = footer();
  AuxWindow::addHelpInFooter( foot, "color-theme-dialog" );

  const bool phone = isPhone();
  auto autoDarkCbOwner = std::make_unique<WCheckBox>( WString::tr("ctw-auto-dark-cb") );
  WCheckBox *autoDarkCb = autoDarkCbOwner.get();
  autoDarkCb->setFloatSide( Wt::Side::Left );
  HelpSystem::attachToolTipOn( {autoDarkCb}, WString::tr("ctw-auto-dark-tooltip"), true );

  if( !phone )
    foot->addWidget( std::move(autoDarkCbOwner) );

  UserPreferences::associateWidget( "AutoDarkFromOs", autoDarkCb, m_interspec );

  m_save = foot->addNew<WPushButton>( WString::tr("Save") );
  WidgetUtils::applyButtonRole( m_save, WidgetUtils::ButtonRole::Affirm );
  m_apply = foot->addNew<WPushButton>( WString::tr("Apply") );
  WidgetUtils::applyButtonRole( m_apply, WidgetUtils::ButtonRole::Neutral );
  // "Save" and "Apply" come and go constantly - Save on any edit, Apply whenever the selected theme
  //  is not the active one - so they are disabled rather than hidden.  Hiding them either reflowed
  //  the footer on every toggle, or (with the geometry reserved to stop that) left an empty slot at
  //  the footer's trailing edge, since these are its right-most buttons.

  // Nothing has been edited yet.  themeSelected() disables Save on every selection, but it is wired
  //  up below - after the initial select() - so without this the window opens offering to save a
  //  theme the user has not touched.
  m_save->setDisabled( true );

  m_save->clicked().connect( this, [this](){ saveCallback(); } );
  m_apply->clicked().connect( this, [this](){ applyCallback(); } );
  
  m_close = AuxWindow::addCloseButtonToFooter( WString::tr("Close"), WidgetUtils::ButtonRole::Dismiss, foot );
  m_close->clicked().connect( this, [this](){ AuxWindow::hide(); } );

  if( phone ) //Keep "Close" the left most item
    foot->addWidget( std::move(autoDarkCbOwner) );
  
  //To the menu add
  vector<unique_ptr<ColorTheme>> defaultThemes = ColorTheme::predefinedThemes();
  
  //Now grab from the
  vector<unique_ptr<ColorTheme>> dbThemes = userDbThemes();
  
  ThemeMenuItem *currentItem = nullptr;
  const shared_ptr<const ColorTheme> currentColorTheme = m_interspec->getColorTheme();
  //long long colorThemeIndex = -1;
  //if( currentColorTheme )
  //  colorThemeIndex = currentColorTheme->dbIndex;
  //else
  //  colorThemeIndex = UserPreferences::preferenceValue<int>("ColorThemeIndex", m_interspec);
  
  for( unique_ptr<ColorTheme> &p : defaultThemes )
  {
    const WString name = p->theme_name;

    auto itemOwner = std::make_unique<ThemeMenuItem>( name, std::move(p), false );
    ThemeMenuItem *item = dynamic_cast<ThemeMenuItem *>( m_menu->addItem( std::move(itemOwner) ) );
    item->clicked().connect( this, [this, item](){ selectItem( item ); } );

    if( currentColorTheme && (currentColorTheme->theme_name == name) )
      currentItem = item;
  }//for( size_t i = 0; i < defaultThemes.size(); ++i )


  m_menu->addSeparator();


  for( unique_ptr<ColorTheme> &p : dbThemes )
  {
    //const auto dbindex = p->dbIndex;
    const WString name = p->theme_name;

    auto itemOwner = std::make_unique<ThemeMenuItem>( name, std::move(p), true );
    ThemeMenuItem *item = dynamic_cast<ThemeMenuItem *>( m_menu->addItem( std::move(itemOwner) ) );
    item->clicked().connect( this, [this, item](){ selectItem( item ); } );

    // Note: we cant just check the database for a matching index because app-states save the
    //   color theme JSON to a field in the database, not a link to the database entry.
    //   So we just have to match by name - not perfect, but close enough.
    if( !currentItem && currentColorTheme && (currentColorTheme->theme_name == name) )
      currentItem = item;
  }//for( unique_ptr<ColorTheme> &p : dbThemes )


#if( USE_USER_LIBRARY )
  // Themes from files - installed packages, or put in the user data folder's `color_themes/` - are
  //  used as they are (read-only; "make a copy" gives an editable one in the database).
  if( UserLibrary::available() )
  {
    string active_file;
    try
    {
      active_file = UserPreferences::preferenceValue<string>( "ColorThemeFile", m_interspec );
    }catch( std::exception & )
    {
    }

    const string user_dir = InterSpec::writableDataDirectory();
    for( const UserLibrary::Item &file_item : UserLibrary::items( "color_theme" ) )
    {
      const string rel_path = UserLibrary::relativePath( user_dir, file_item.found.path );
      const shared_ptr<ColorTheme> file_theme = rel_path.empty() ? nullptr : themeFromFile( rel_path );
      if( !file_theme )
        continue;

      if( !m_fileThemesSeparator )
        m_fileThemesSeparator = m_menu->addSeparator();

      const WString label = (file_item.source.kind == UserLibrary::SourceKind::Package)
                ? WString::tr("ctw-theme-from-package").arg( file_theme->theme_name ).arg( WString::fromUTF8( file_item.source.label ) )
                : WString::tr("ctw-theme-from-file").arg( file_theme->theme_name );
      auto itemOwner = std::make_unique<ThemeMenuItem>( label, std::make_unique<ColorTheme>( *file_theme ), false, rel_path );
      ThemeMenuItem *item = dynamic_cast<ThemeMenuItem *>( m_menu->addItem( std::move(itemOwner) ) );
      item->setToolTip( label );  //the package's name is usually cut off
      item->clicked().connect( this, [this, item](){ selectItem( item ); } );

      if( !active_file.empty() && (active_file == rel_path) )
        currentItem = item;
    }//for( loop over theme files )

    updateFileThemesSeparator();
  }//if( UserLibrary::available() )
#endif

  bool currentThemeSelected = true;
  if( !currentItem )
  {
    currentThemeSelected = false;
    currentItem = dynamic_cast<ThemeMenuItem *>( m_menu->itemAt(0) );
  }//if( !currentItem )

  if( currentItem )
  {
    m_menu->select( currentItem );
    m_edit->setTheme( currentItem->theme(), currentItem->editable() );
    m_shownItem = currentItem;
    m_removeIcn->setHidden( !currentItem->editable() );
    m_readOnlyNote->setHidden( currentItem->editable() );
    m_readOnlyText->setText( WString::tr( currentItem->filePath().empty() ? "ctw-builtin-readonly"
                                                                          : "ctw-file-readonly" ) );
    if( currentThemeSelected )
      m_apply->setDisabled( true );
  }//if( currentItem )

  m_menu->itemSelected().connect( this, [this]( Wt::WMenuItem *item ){ themeSelected( item ); } );

  finished().connect( this, [this](){ checkForSavesAndCleanUp(); } );
  
  setClosable( true );
  show();
  centerWindow();
}//ColorThemeWindow


#if( USE_USER_LIBRARY )
std::shared_ptr<ColorTheme> ColorThemeWindow::themeFromFile( const std::string &userRelativePath )
{
  if( userRelativePath.empty() || !UserLibrary::available() )
    return nullptr;

  try
  {
    const string path = SpecUtils::append_path( InterSpec::writableDataDirectory(), userRelativePath );
    if( !SpecUtils::is_file( path ) )
      return nullptr;
    if( UserLibrary::disabledPaths( "color_theme" ).count( SpecUtils::lexically_normalize_path( path ) ) )
      return nullptr;

    std::vector<char> data;
    SpecUtils::load_file_data( path.c_str(), data );
    if( data.empty() )
      return nullptr;
    if( data.back() == '\0' )
      data.pop_back();

    auto theme = make_shared<ColorTheme>();
    ColorTheme::fromJson( string( begin(data), end(data) ), *theme );
    theme->dbIndex = 0;  //neither built in (negative) nor in the database (positive)
    return theme;
  }catch( std::exception &e )
  {
    cerr << "ColorThemeWindow::themeFromFile('" << userRelativePath << "'): " << e.what() << endl;
  }
  return nullptr;
}//themeFromFile(...)
#endif


ColorThemeWindow::~ColorThemeWindow()
{
  // These are owned by wApp, so would otherwise outlive us, with buttons connected to this window.
  for( const Wt::Core::observing_ptr<AuxWindow> &dialog : m_childDialogs )
    AuxWindow::deleteAuxWindow( dialog.get() );
  SimpleDialog::deleteSimpleDialog( m_savePrompt.get() );
}//~ColorThemeWindow


void ColorThemeWindow::cloneThemeCallback()
{
  auto item = dynamic_cast<ThemeMenuItem *>(m_menu->currentItem());
  if( !item || !item->theme() ) //shouldnt ever happen
  {
    cerr << "ColorThemeWindow::cloneThemeCallback(): Error getting current theme item" << endl;
    return;
  }
  
  unique_ptr<ColorTheme> newtheme( new ColorTheme( *item->theme() ) );
  newtheme->dbIndex = -1;
  
  newtheme->theme_name = WString::tr("ctw-cloned-name").arg(newtheme->theme_name);
  newtheme->creation_time = WDateTime::currentDateTime();
  newtheme->modified_time = newtheme->creation_time;
  auto themename = newtheme->theme_name;
  auto newitemOwner = std::make_unique<ThemeMenuItem>( themename, std::move(newtheme), true );
  ThemeMenuItem *newitem = dynamic_cast<ThemeMenuItem *>( addEditableItem( std::move(newitemOwner) ) );
  m_menu->select( newitem );
  newitem->clicked().connect( this, [this, newitem](){ selectItem( newitem ); } );
  
  showOrHideApplyButton();
}//void cloneThemeCallback()


Wt::WMenuItem *ColorThemeWindow::addEditableItem( std::unique_ptr<Wt::WMenuItem> item )
{
  WMenuItem *answer = m_fileThemesSeparator
                        ? m_menu->insertItem( m_menu->indexOf( m_fileThemesSeparator ), std::move(item) )
                        : m_menu->addItem( std::move(item) );
  updateFileThemesSeparator();
  return answer;
}//addEditableItem(...)


void ColorThemeWindow::updateFileThemesSeparator()
{
  if( !m_fileThemesSeparator )
    return;

  const int index = m_menu->indexOf( m_fileThemesSeparator );
  const WMenuItem * const before = (index > 0) ? m_menu->itemAt( index - 1 ) : nullptr;
  m_fileThemesSeparator->setHidden( !before || before->isSeparator() );
}//updateFileThemesSeparator()


void ColorThemeWindow::removeThemeCallback()
{
  auto item = dynamic_cast<ThemeMenuItem *>(m_menu->currentItem());
  if( !item || !item->theme() ) //shouldnt ever happen
  {
    cerr << "ColorThemeWindow::removeThemeCallback(): Error getting current theme item" << endl;
    return;
  }
  
  if( !item->editable() )  //shouldnt ever happen
  {
    cerr << "ColorThemeWindow::removeThemeCallback(): Current theme is not editable" << endl;
    return;
  }
  
  const WString name = item->text();
  const long long dbIndex = item->theme()->dbIndex;
  
  AuxWindow *conf = AuxWindow::make( WString::tr("ctw-delete-confirm-title").arg(name),
                                  AuxWindowProperties::DisableCollapse
                                  | AuxWindowProperties::IsModal
                                  | AuxWindowProperties::TabletNotFullScreen );
  
  auto doDelete = [this,dbIndex,item,conf](){
    if( dbIndex >= 0 )
    {
      Dbo::ptr<ColorThemeInfo> dbentry;
      try
      {
        std::shared_ptr<DataBaseUtils::DbSession> sql = m_interspec->sql();
        
        DataBaseUtils::DbTransaction transaction( *sql );
        dbentry = m_interspec->user()->colorThemes().find().where( "id = ?" ).bind( dbIndex );
        dbentry.remove();
        transaction.commit();
      }catch( Wt::Dbo::Exception & )
      {
        // The theme is still there, so keep it in the list
        DataBaseUtils::forgetChanges( dbentry );
        m_interspec->logMessage( "Error removing theme from database.", 2 ); //2 = WarningWidget::WarningMsgLevel::WarningMsgMedium
        conf->hide();
        return;
      }
    }//if( in DB )
    
    m_edit->m_currentTheme.reset();  //edits to a theme being deleted do not matter
    
    std::unique_ptr<WMenuItem> removed = m_menu->removeItem( item );
    m_menu->select( 0 );
    removed.reset(); // destroy the removed item
    updateFileThemesSeparator();
    conf->hide();
    
    showOrHideApplyButton();
  };//doDelete
  
  conf->contents()->addNew<WText>( WString::tr("ctw-delete-confirm-text").arg( Wt::Utils::htmlEncode(name) ) );
  conf->contents()->setMargin( 15 );

  WContainerWidget *bottom = conf->footer();
  
  WPushButton *cancel = bottom->addNew<WPushButton>( WString::tr("No") );
  cancel->clicked().connect( conf, &AuxWindow::hide );
  cancel->setWidth( WLength(47.5,WLength::Unit::Percentage) );
  cancel->setFloatSide( Wt::Side::Left );

  WPushButton *erase = bottom->addNew<WPushButton>( WString::tr("Yes") );
  erase->clicked().connect( this, doDelete );
  erase->setWidth( WLength(47.5,WLength::Unit::Percentage) );
  erase->setFloatSide( Wt::Side::Right );

  conf->finished().connect( conf, [conf](){ AuxWindow::deleteAuxWindow( conf ); } );
  
  conf->show();
  conf->rejectWhenEscapePressed();
  conf->resizeToFitOnScreen();
  conf->centerWindow();
  raiseAndCenterAfterDelay( conf );
  m_childDialogs.emplace_back( conf );
  
  showOrHideApplyButton();
}//void removeThemeCallback()


void ColorThemeWindow::uploadThemeCallback()
{
  //ToDo 20181126: This function is currently only minimally implemented, should
  //  deal with errors better, and cleaup the code/logic to be a bit less
  //  spaghetti (e.g., get rid of nested lambdas, etc)

  //1) Make a dialog to allow user to select a file.
  AuxWindow *window = AuxWindow::make( WString::tr("ctw-upload-title"),
                                    (AuxWindowProperties::IsModal
                                     | AuxWindowProperties::TabletNotFullScreen
                                     | AuxWindowProperties::DisableCollapse
                                     | AuxWindowProperties::SetCloseable) );
  
  WContainerWidget *contents = window->contents();
  
  WPushButton *close = window->addCloseButtonToFooter( WString::tr("Cancel") );
  close->clicked().connect( window, [window](){ window->hide(); } );

  WFileUpload *upload = contents->addNew<WFileUpload>();
  upload->setInline( false );

  //2) Upload file and check size.  If to big, reject and display error message.
  upload->uploaded().connect( this, [this,window,upload](){
    const string filename = upload->spoolFileName();
    upload->hide();
    try
    {
      ifstream input( filename.c_str(), ios::in | ios::binary );
      if( !input )
        throw runtime_error( WString::tr("ctw-upload-error-open").toUTF8() );
      input.unsetf(ios::skipws);

      // Determine file size
      input.seekg(0, ios::end);
      const size_t filesize = input.tellg();
      input.seekg(0);
      if( !filesize )
        throw runtime_error( WString::tr("ctw-upload-error-empty").toUTF8() );

      if( filesize > 64*1024 )
        throw runtime_error( WString::tr("ctw-upload-error-large").toUTF8() );

      //Read file data
      string data;
      data.resize( filesize );
      if( !input.read( &data.front(), static_cast<streamsize>(filesize) ) )
        throw runtime_error( WString::tr("ctw-upload-error-read").toUTF8() );

      //3) parse file.  If not valid display error message.
      auto theme = make_shared<ColorTheme>();
      try
      {
        ColorTheme::fromJson(data, *theme);

        //4) Ask user if they want to save to database (show disabled version of edit widget)
        populateImportConfirm( window, theme );
      }catch( std::exception & )
      {
        throw;
      }catch(...)
      {
        throw runtime_error( WString::tr("ctw-upload-error-json").toUTF8() );
      }
    }catch( std::exception &e )
    {
      window->contents()->addNew<WText>( e.what() );
    }
  } );

  upload->fileTooLarge().connect( window, [window,upload](){
    upload->hide();
    window->contents()->addNew<WText>( WString::tr("ctw-upload-too-large") );
  } );
  upload->changed().connect( upload, &WFileUpload::upload );


  window->finished().connect( window, [window](){ AuxWindow::deleteAuxWindow( window ); } );
  window->show();
  window->resizeToFitOnScreen();
  window->centerWindow();
  raiseAndCenterAfterDelay( window );
  m_childDialogs.emplace_back( window );
}//void uploadThemeCallback()


void ColorThemeWindow::confirmThemeImport( std::shared_ptr<ColorTheme> theme )
{
  if( !theme )
    return;

  AuxWindow *window = AuxWindow::make( WString::tr("ctw-import-title"),
                                    (AuxWindowProperties::IsModal
                                     | AuxWindowProperties::TabletNotFullScreen
                                     | AuxWindowProperties::DisableCollapse
                                     | AuxWindowProperties::SetCloseable) );

  WPushButton *close = window->addCloseButtonToFooter( WString::tr("Cancel") );
  close->clicked().connect( window, [window](){ window->hide(); } );

  window->finished().connect( window, [window](){ AuxWindow::deleteAuxWindow( window ); } );
  window->rejectWhenEscapePressed();
  window->show();

  populateImportConfirm( window, theme );
  m_childDialogs.emplace_back( window );
}//void confirmThemeImport( std::shared_ptr<ColorTheme> theme )


void ColorThemeWindow::populateImportConfirm( AuxWindow *window, std::shared_ptr<ColorTheme> theme )
{
  assert( window && theme );

  // Importing a theme exported from this app (e.g., to get an editable "Dark") would otherwise give
  //  two identically named entries - and since the active theme is matched by name, reopening this
  //  window would then highlight the wrong one.
  const WString origName = theme->theme_name;
  theme->theme_name = uniqueThemeName( origName );

  const WString nameHtml = Wt::Utils::htmlEncode( theme->theme_name );
  window->contents()->addNew<WText>( WString::tr("ctw-import-confirm").arg(nameHtml) );
  // The preview is much taller than the screen, so it scrolls within at most 3/4 of the viewport
  //  (viewport units, as the app's rendered size is still zero if opened at start-up).
  WContainerWidget *editParent = window->contents()->addNew<WContainerWidget>();
  editParent->setMaximumSize( WLength(75, WLength::Unit::ViewportWidth),
                              WLength(75, WLength::Unit::ViewportHeight) );
  editParent->setOverflow( Wt::Overflow::Auto );

  ColorThemeWidget *edit = editParent->addNew<ColorThemeWidget>();
  edit->setTheme( theme.get(), false );
  WPushButton *yes = window->addFooterButton( WString::tr("Yes"), WidgetUtils::ButtonRole::Affirm );
  yes->clicked().connect( this, [this,window,theme,origName](){
    // Another import may have taken the name since the preview was shown (e.g., several themes
    //  dropped at once), so check again.
    theme->theme_name = uniqueThemeName( origName );

    // Add to database, and set as current theme to display
    std::unique_ptr<ColorTheme> newtheme = saveThemeToDb( theme.get() );
    if( newtheme )
    {
      auto newitemOwner = std::make_unique<ThemeMenuItem>( newtheme->theme_name, std::move( newtheme ), true );
      ThemeMenuItem *newitem = dynamic_cast<ThemeMenuItem *>( addEditableItem( std::move(newitemOwner) ) );
      m_menu->select( newitem );
      newitem->clicked().connect( this, [this, newitem](){ selectItem( newitem ); } );
      m_apply->setDisabled( false );
    }else
    {
      m_interspec->logMessage( "Error saving theme to database - sorry!.", 2 ); //2 = WarningWidget::WarningMsgLevel::WarningMsgInfo
    }
    window->hide();
  } );

  window->resizeToFitOnScreen();
  window->centerWindow();
  raiseAndCenterAfterDelay( window );
}//void populateImportConfirm(...)


WString ColorThemeWindow::uniqueThemeName( const WString &name ) const
{
  const vector<WMenuItem *> items = m_menu->items();
  const auto inUse = [&items]( const WString &candidate ) -> bool {
    for( const WMenuItem *item : items )
    {
      // Compare to the theme, not the menu label, which isnt updated when a theme is renamed
      const ThemeMenuItem * const themeItem = dynamic_cast<const ThemeMenuItem *>( item );
      const ColorTheme * const theme = themeItem ? themeItem->theme() : nullptr;
      if( theme && (theme->theme_name == candidate) )
        return true;
    }
    return false;
  };

  if( !inUse(name) )
    return name;

  WString candidate = WString::tr("ctw-imported-name").arg( name );
  for( int i = 2; inUse(candidate) && (i < 1000); ++i )
    candidate = WString::tr("ctw-imported-name-n").arg( name ).arg( i );

  return candidate;
}//WString uniqueThemeName( const WString &name ) const


void ColorThemeWindow::selectItem( WMenuItem *item )
{
  m_menu->select( item );
  item->triggered().emit( item ); //doenst look like this is emmitted either
                                  //when body of SideMenuItem is clicked
}//void select_item(  SideMenuItem *item )


void ColorThemeWindow::checkForSavesAndCleanUp()
{
  if( !m_edit->m_currentTheme )
  {
    AuxWindow::deleteAuxWindow( this );
    return;
  }
  
  askToSaveEdits( nullptr );
}//void checkForSavesAndCleanUp()


void ColorThemeWindow::askToSaveEdits( Wt::WMenuItem *next )
{
  if( m_savePrompt )
    return;
  
  WString content = WString::tr("ctw-save-changes-text").arg(m_edit->m_currentTheme->theme_name);
  SimpleDialog *dialog = SimpleDialog::make( WString::tr("ctw-save-changes-title"), content );
  m_savePrompt = dialog;
  
  // A clicked SimpleDialog deletes itself, so we let go of it before deleting ourselves - our
  //  destructor only cleans up a prompt that is still pending.
  WPushButton *discard = dialog->addButton( WString::tr("ctw-discard-btn"), WidgetUtils::ButtonRole::Destructive );
  discard->clicked().connect( this, [this, next](){
    m_savePrompt.reset();
    if( !next )
    {
      AuxWindow::deleteAuxWindow( this );
      return;
    }
    
    m_edit->m_currentTheme.reset();
    m_menu->select( next );
  } );

  WPushButton *save = dialog->addButton( WString::tr("Save"), WidgetUtils::ButtonRole::Affirm );
  save->clicked().connect( this, [this, next](){
    m_savePrompt.reset();
    if( !next )
    {
      saveAndDelete();
      return;
    }
    
    saveCallback();
    if( !m_edit->m_currentTheme )  //else they could not be saved, and the user has been told
      m_menu->select( next );
  } );
}//void askToSaveEdits(...)


void ColorThemeWindow::dismissSaveChangesPrompt()
{
  SimpleDialog::deleteSimpleDialog( m_savePrompt.get() );
}//void dismissSaveChangesPrompt()


void ColorThemeWindow::saveAndDelete()
{
  if( saveThemeToDb( m_edit->m_currentTheme.get() ) )
    AuxWindow::deleteAuxWindow( this );
  else
    show(); //`saveThemeToDb(...)` has told the user; keep their edits, so they can try again
}//void saveAndDelete()


unique_ptr<ColorTheme> ColorThemeWindow::saveThemeToDb( const ColorTheme *theme )
{
  if( !theme )
    return nullptr;
  
  unique_ptr<ColorTheme> newTheme;
  
  string errormsg;
  const Dbo::ptr<InterSpecUser> &user = m_interspec->user();
  std::shared_ptr<DataBaseUtils::DbSession> sql = m_interspec->sql();
  
  if( !theme || !user || !sql )
  {
    m_interspec->logMessage( "Programming Logic Error in ColorThemeWindow::saveCallback(): unable to get database resource", 2 ); //2 = WarningWidget::WarningMsgLevel::WarningMsgMedium
    return newTheme;
  }
  
  if( theme->dbIndex < 0 )
  {
    Wt::Dbo::ptr<ColorThemeInfo> dbtheme( std::make_unique<ColorThemeInfo>() );
    
    try
    {
      dbtheme.modify()->user = user;
      dbtheme.modify()->modified_time = dbtheme.modify()->creation_time = WDateTime::currentDateTime();
      
      theme->setToDataBase( *dbtheme.modify() );
      
      DataBaseUtils::DbTransaction transaction( *sql );
      
      dbtheme = sql->session()->add( dbtheme );
      
      transaction.commit();
      
      newTheme.reset( new ColorTheme() );
      newTheme->setFromDataBase( *dbtheme );
      
      newTheme->dbIndex = dbtheme.id();
    } catch( Wt::Dbo::Exception &e )
    {
      errormsg = "Error writing new color theme to database: " + string( e.what() );
      newTheme.reset();
    } catch( std::exception &e )
    {
      errormsg = "Error serializing new color theme: " + string( e.what() );
      newTheme.reset();
    }
  } else
  {
    Wt::Dbo::ptr<ColorThemeInfo> dbtheme;
    
    try
    {
      DataBaseUtils::DbTransaction transaction( *sql );
      
      const Wt::Dbo::collection< Wt::Dbo::ptr<ColorThemeInfo> > &userthemes = user->colorThemes();
      
      dbtheme = userthemes.find().where( "id = ?" ).bind( theme->dbIndex );
      
      if( !dbtheme )
        throw std::runtime_error( "Could not find wanted color theme in database." );
      
      theme->setToDataBase( *dbtheme.modify() );
      dbtheme.modify()->modified_time = WDateTime::currentDateTime();
      
      transaction.commit();
      
      newTheme.reset( new ColorTheme() );
      newTheme->setFromDataBase( *dbtheme );
      
      newTheme->dbIndex = dbtheme.id();
    } catch( Wt::Dbo::Exception &e )
    {
      errormsg = "Error writing existing color theme to database: " + string( e.what() );
      newTheme.reset();
    } catch( std::exception &e )
    {
      errormsg = "Error serializing existing color theme: " + string( e.what() );
      newTheme.reset();
    }
    
    if( !errormsg.empty() )
      DataBaseUtils::forgetChanges( dbtheme );  //or the changes would be stored with whatever is stored next
  }//if( in not in database ) / else ( already in DB )
  
  if( errormsg.empty() )
    m_interspec->logMessage( theme->theme_name + " color theme saved.", 0 ); //2 = WarningWidget::WarningMsgLevel::WarningMsgInfo
  else
    m_interspec->logMessage( errormsg, 2 ); //2 = WarningWidget::WarningMsgLevel::WarningMsgMedium
  
  return newTheme;
}//void saveThemeToDb( const ColorTheme *theme )


std::string ColorThemeWindow::currentThemeTitle()
{
  const ColorTheme *theme = nullptr;
  if( m_edit->m_currentTheme )
    theme = m_edit->m_currentTheme.get();
  else
    theme = m_edit->m_origTheme.get();
  
  if( !theme )
    return "";
  
  return theme->theme_name.toUTF8();
}//std::string currentThemeTitle()


std::string ColorThemeWindow::currentThemeJson()
{
  const ColorTheme *theme = nullptr;
  if( m_edit->m_currentTheme )
    theme = m_edit->m_currentTheme.get();
  else
    theme = m_edit->m_origTheme.get();
  
  if( !theme )
    return "";
  
  return theme->toJson(*theme);
}//std::string currentThemeJson()


void ColorThemeWindow::saveCallback()
{
  auto item = dynamic_cast<ThemeMenuItem *>( m_menu->currentItem() );
  if( !item ) //shouldnt ever happen
  {
    cerr << "ColorThemeWindow::saveCallback(): Error getting current theme item" << endl;
    return;
  }
  
  if( !item->editable() || !item->theme() )  //shouldnt ever happen
  {
    cerr << "ColorThemeWindow::saveCallback(): Current theme is not editable" << endl;
    return;
  }
  
  // A new copy of a theme is not in the database yet, so it is saved even if it has not been edited.
  const ColorTheme *toSave = m_edit->m_currentTheme.get();
  if( !toSave && (item->theme()->dbIndex < 0) )
    toSave = item->theme();
  
  if( !toSave )
    return;
  
  auto newTheme = saveThemeToDb( toSave );
  if( !newTheme )
    return; //`saveThemeToDb(...)` has told the user; keep their edits, so they can try again
  
  item->setTheme( std::move(newTheme) );
  
  m_edit->setTheme( item->theme(), true );
  
  m_save->setDisabled( true );
}//void saveCallback()


void ColorThemeWindow::applyCallback()
{
  auto item = dynamic_cast<ThemeMenuItem *>(m_menu->currentItem());
  if( !item ) //shouldnt ever happen
  {
    cerr << "ColorThemeWindow::applyCallback(): Error getting current theme item" << endl;
    return;
  }
  
  // Saving gives `item` a new theme object, so it has to be done before getting the theme.
  if( item->editable() )
    saveCallback();
  
  const ColorTheme *theme = item->theme();
  assert( theme ); //def shouldnt ever happen
  
  // If the theme couldnt be saved, there is no database entry to remember it by.
  if( item->editable() && (m_edit->m_currentTheme || (theme->dbIndex < 0)) )
    return;

#if( USE_USER_LIBRARY )
  // A theme from a file is used from that file (so a package update changes it).
  if( !item->filePath().empty() )
  {
    UserPreferences::setPreferenceValue<string>( "ColorThemeFile", item->filePath(), m_interspec );
    m_interspec->applyColorTheme( make_shared<ColorTheme>(*theme) );
    item->setEditedSinceApply( false );
    m_apply->setDisabled( true );
    return;
  }
  UserPreferences::setPreferenceValue<string>( "ColorThemeFile", "", m_interspec );
#endif

  UserPreferences::setPreferenceValue( "ColorThemeIndex", static_cast<int>(theme->dbIndex), m_interspec );
  
  m_interspec->applyColorTheme( make_shared<ColorTheme>(*theme) );
  
  item->setEditedSinceApply( false );
  m_apply->setDisabled( true );
}//void applyCallback()


void ColorThemeWindow::themEditedCallback()
{
  m_save->setDisabled( false );
  m_apply->setDisabled( false );
  
  ThemeMenuItem *themeItem = dynamic_cast<ThemeMenuItem *>(m_menu->currentItem());
  if( themeItem )
    themeItem->setEditedSinceApply( true );  //should always be called
}//void themEditedCallback()


std::vector<std::unique_ptr<ColorTheme>>  ColorThemeWindow::userDbThemes()
{
  std::vector<std::unique_ptr<ColorTheme>> dbthemes;
  
  try
  {
    const Dbo::ptr<InterSpecUser> &user = m_interspec->user();
    std::shared_ptr<DataBaseUtils::DbSession> sql = m_interspec->sql();
    
    if (!user || !sql)
      throw runtime_error("Invalid database ish");
    
    DataBaseUtils::DbTransaction transaction(*sql);
    m_interspec->reReadUserInfoFromDb();
    
    const Wt::Dbo::collection< Wt::Dbo::ptr<ColorThemeInfo> > &userthemes = user->colorThemes();
    
    for (auto i = userthemes.begin(); i != userthemes.end(); ++i)
    {
      unique_ptr<ColorTheme> t( new ColorTheme() );
      try
      {
        t->setFromDataBase(*(*i));
        t->dbIndex = (*i).id();
        dbthemes.push_back( std::move(t) );
      }catch( std::exception &e )
      {
        cerr << "Failed to se-serialize theme '" << (*i)->theme_name.toUTF8() << ": " << e.what() << endl;
      }
    }
    
    //ToDo: check for duplicate names, and if so, maybe add the date or something
    
    transaction.commit();
  }catch( Wt::Dbo::Exception &e )
  {
    cerr << "ColorThemeWindow::userDbThemes(): Caught exception searching database for users themes: " << e.what() << " code=" << e.code() << endl;
  }catch( std::exception &e )
  {
    cerr << "ColorThemeWindow::userDbThemes(): Caught error searching database for users themes: " << e.what() << endl;
  }
  
  return dbthemes;
}//userDbThemes()



void ColorThemeWindow::themeSelected( Wt::WMenuItem *item )
{
  auto themeItem = dynamic_cast<ThemeMenuItem *>(item);
  
  if( !themeItem )
  {
    cerr << "ColorThemeWindow::themeSelected(" << item << "): item passed in not a ThemeMenuItem" << endl;
    return;
  }
  
  if( m_edit->m_currentTheme && m_shownItem )
  {
    if( item == m_shownItem )
      return;  //the edits are being shown already
    
    // Go on showing the edits, until the user has decided about them.
    m_menu->select( m_shownItem );
    askToSaveEdits( item );
    return;
  }//if( there are unsaved edits )
  
  m_edit->setTheme( themeItem->theme(), themeItem->editable() );
  m_shownItem = item;
  m_removeIcn->setHidden( !themeItem->editable() );
  m_readOnlyNote->setHidden( themeItem->editable() );
  m_readOnlyText->setText( WString::tr( themeItem->filePath().empty() ? "ctw-builtin-readonly"
                                                                      : "ctw-file-readonly" ) );
  m_save->setDisabled( true );
  
  showOrHideApplyButton();
}//themeSelected(Wt::WMenuItem *item)


void ColorThemeWindow::showOrHideApplyButton()
{
  Wt::WMenuItem *item = m_menu->currentItem();
  auto themeItem = dynamic_cast<ThemeMenuItem *>(item);
  
  if( !themeItem )
  {
    cerr << "ColorThemeWindow::showOrHideApplyButton(" << item << "): is not a ThemeMenuItem" << endl;
    return;
  }
  
  std::shared_ptr<const ColorTheme> currentTheme = m_interspec->getColorTheme();

  string active_file;
#if( USE_USER_LIBRARY )
  try
  {
    active_file = UserPreferences::preferenceValue<string>( "ColorThemeFile", m_interspec );
  }catch( std::exception & )
  {
  }
#endif
  
  bool showApply = false;
  if( !themeItem->filePath().empty() || !active_file.empty() )
    showApply = (themeItem->filePath() != active_file);  //a file theme is the one in use only if it is the file in use
  else if( !currentTheme || !themeItem->theme() )
    showApply = true;
  else if( currentTheme->dbIndex < 0 || themeItem->theme()->dbIndex < 0 )
    showApply = true;
  else if( currentTheme->dbIndex != themeItem->theme()->dbIndex )
    showApply = true;
  else if( themeItem->editable() && themeItem->isEditedSinceApply() )
    showApply = true;
  
  m_apply->setDisabled( !showApply );
}//void showOrHideApplyButton()
