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

#include <mutex>
#include <future>
#include <memory>
#include <string>
#include <stdio.h>
#include <algorithm>

#if( !(defined(WIN32) || defined(UNDER_CE) || defined(_WIN32) || defined(WIN64)) )
#include <pwd.h>
#endif

#ifdef _WIN32
#define WIN32_LEAN_AND_MEAN 1
#include <windows.h>
#include <Lmcons.h>
#endif

#if( defined(WIN32) )
#undef min
#undef max
#endif 

#include <Wt/WText.h>
#include <Wt/Utils.h>
#include <Wt/WTimer.h>
#include <Wt/WServer.h>
#include <Wt/WGridLayout.h>
#include <Wt/WApplication.h>
#include <Wt/WEnvironment.h>
#include <Wt/WCssStyleSheet.h>
#include <Wt/WContainerWidget.h>

// Only used by the PROMPT_USER_BEFORE_LOADING_PREVIOUS_STATE dialog, but included unconditionally:
//  that flag is defined in InterSpec/InterSpecApp.h, which is included further down, so an `#if` on
//  it here always read 0 and the dialog could not compile once enabled.
#include <Wt/WLabel.h>
#include <Wt/WCheckBox.h>
#include <Wt/WPushButton.h>

#include "SpecUtils/DateTime.h"
#include "SpecUtils/SpecFile.h"
#include "SpecUtils/Filesystem.h"
#include "SpecUtils/StringAlgo.h"

#include "InterSpec/AuxWindow.h"
#include "InterSpec/InterSpec.h"
#include "InterSpec/InterSpecApp.h"
#include "InterSpec/InterSpecUser.h"
#include "InterSpec/DataBaseUtils.h"
#include "InterSpec/WarningWidget.h"
#include "InterSpec/SpecMeasManager.h"
#include "InterSpec/UndoRedoManager.h"
#include "InterSpec/UserPreferences.h"
#include "InterSpec/FileDragUploadResource.h"

#if( BUILD_AS_ELECTRON_APP )
#include "target/electron/ElectronUtils.h"
#endif

#if( BUILD_AS_OSX_APP )
#include "target/macos/macOsUtils.h"
#endif

#if( !BUILD_FOR_WEB_DEPLOYMENT )
#include "InterSpec/InterSpecServer.h"
#endif

#if( USE_REMOTE_RID )
#include "InterSpec/RemoteRid.h"
#endif

#if( USE_MCP_SERVER )
#include "InterSpec/LlmMcpDispatcher.h"
#endif

#if( BUILD_AS_MCP_HTTP_SERVER )
#include "target/mcp_http/McpSessionManager.h"
#endif


using namespace std;
using namespace Wt;

#define INLINE_JAVASCRIPT(...) #__VA_ARGS__

#if(IOS || ANDROID)
static_assert( !PERFORM_DEVELOPER_CHECKS, "PERFORM_DEVELOPER_CHECKS should not be on for iOS or Android builds" );
#endif//IOS || ANDROID

// InterSpec is developed and tested against Wt 4.15; it builds against Wt 4.12.2 or newer (e.g., a
//  distribution's Wt), with `#if( WT_VERSION ... )` fallbacks for the newer APIs it uses.  Older
//  Wt also lacks some fixes (e.g., 4.13.3's grid-layout resize-handle spacing - see
//  WidgetUtils::compensateRowHandleLeak()), so prefer 4.15 for releases.
static_assert( WT_VERSION >= 0x040C0200, "InterSpec requires Wt 4.12.2 or newer" );

// data/config/wt_config_*.xml turn <cache-form-data> off to work around a Wt race that can drop
//  edits (see the comment there); 4.13.3 (#14513) and 4.13.4 (#14630) narrowed it, and 4.15.0
//  (#14822) removed its usual trigger, but the race itself is still there in 4.15.0 - so re-check
//  on upgrade.
#if( WT_VERSION > 0x040F0000 )
#ifdef _MSC_VER
#pragma message( "Wt is newer than 4.15.0: check whether its form-data race is fixed (see <cache-form-data> in data/config/wt_config_*.xml); if so, set <cache-form-data> back to true there and update this check in InterSpecApp.cpp" )
#else
#warning "Wt is newer than 4.15.0: check whether its form-data race is fixed (see <cache-form-data> in data/config/wt_config_*.xml); if so, set <cache-form-data> back to true there and update this check in InterSpecApp.cpp"
#endif
#endif

#if( BUILD_AS_ELECTRON_APP )
WT_DECLARE_WT_MEMBER
(IsElectronInstance, Wt::JavaScriptFunction, "IsElectronInstance",
  function() {
   return (typeof window !== 'undefined' && typeof window.process === 'object' && window.process.type === 'renderer');
} );
#endif


namespace
{
#if( !BUILD_FOR_WEB_DEPLOYMENT )
  std::mutex AppInstancesMutex;
  std::map<const InterSpecApp *,InterSpecApp::RunningSession> AppInstances;  //the pointer is only used as a key
  //note: could potentially use Wt::WServer::instance()->sessions() to retrieve
  //      sessionIds.
#endif

#if(  BUILD_AS_WX_WIDGETS_APP )
  std::mutex ns_js_err_handler_mutex;
  std::function<void(std::string, std::string)> ns_js_err_handler;
#endif

#if( !BUILD_FOR_WEB_DEPLOYMENT )
  std::mutex ns_native_file_save_mutex;
  std::function<void(std::string, std::string)> ns_native_file_save_handler;
#endif
}//namespace


InterSpecApp::InterSpecApp( const WEnvironment &env )
  :  WApplication( env ),
    m_viewer( 0 ),
    m_layout( nullptr ),
    m_invalidate_undo_sentry( false ),
    m_startTime( std::chrono::steady_clock::now() ),
    m_lastAccessTime( m_startTime ),
    m_activeTimeInSession{ std::chrono::seconds(0) },
    m_activeTimeSinceDbUpdate{ std::chrono::seconds(0) },
    m_hotkeySignal( domRoot(), "hotkey", false )
#if( IOS )
    , m_orientation( InterSpecApp::DeviceOrientation::Unknown )
    , m_safeAreas{ 0.0f }
#endif
{
#if( BUILD_AS_MCP_HTTP_SERVER )
  // Only the server's own headless browser opens sessions, and anyone else knowing a session's
  //  handle (e.g., from its exchange directory name) must not be able to take it, or end it.
  const std::string client_address = environment().clientAddress();
  if( (client_address != "127.0.0.1") && (client_address != "::1")
      && (client_address != "::ffff:127.0.0.1") )
  {
    setTitle( "Error loading" );
    WApplication::quit( "Sessions of this server are not opened from a browser" );
    return;
  }
#endif

#if( !BUILD_FOR_WEB_DEPLOYMENT )
  if( !checkExternalTokenFromUrl() )
  {
    // The token may belong to a live session (this is then a duplicate), which the destructor
    //  must not mark as ended.
    m_externalToken.clear();
    setTitle( "Error loading" );
    root()->addNew<WText>( "Invalid 'apptoken' specified, not loading" );
    WApplication::quit( "InterSpec is configured to not allow arbitrary sessions" );
    return;
  }//if( !checkExternalTokenFromUrl() )

#endif
 
  setupDomEnvironment();
  setupWidgets( true );

#if( !BUILD_FOR_WEB_DEPLOYMENT )
  // Open what the user asked us to while we were starting.
  for( const vector<string> &files_and_urls : InterSpecServer::session_started( m_externalToken ) )
    userOpenAllAtOnce( files_and_urls );
#endif

  Wt::log("debug") << "Done in InterSpecApp constructor.";
}//InterSpecApp constructor


InterSpecApp::~InterSpecApp()
{
  Wt::log("debug") << "Entering ~InterSpecApp() destructor.";

  // ~WApplication would destroy these after the page is gone, which crashes, as Wt then has no application any more.
  while( !m_widgetsToDestroy.empty() )
  {
    const std::unique_ptr<Wt::WWidget> widget = std::move( m_widgetsToDestroy.back() );
    m_widgetsToDestroy.pop_back();
  }

#if( !BUILD_FOR_WEB_DEPLOYMENT )
  if( !m_externalToken.empty() )
    InterSpecServer::set_session_destructing( m_externalToken.c_str() );
#endif

#if( BUILD_AS_MCP_HTTP_SERVER )
  {
    const std::shared_ptr<McpSessionManager> manager = McpSessionManager::instance();
    if( manager && !m_externalToken.empty() )
      manager->appEnded( m_externalToken, sessionId() );
  }
#endif

#if( USE_MCP_SERVER )
  LlmMcpDispatcher::sessionEnded( sessionId() );
#endif

#if( !BUILD_FOR_WEB_DEPLOYMENT )
  {
    std::lock_guard<std::mutex> lock( AppInstancesMutex );
    AppInstances.erase( this );
  }
#endif
}//~InterSpecApp()


#if( !BUILD_FOR_WEB_DEPLOYMENT )
bool InterSpecApp::checkExternalTokenFromUrl()
{
  m_primaryApp = false;
  
  const bool allow_untokened = InterSpecServer::allow_untokened_sessions();
  const Http::ParameterMap &parmap = environment().getParameterMap();
  for( const Http::ParameterMap::value_type &p : parmap )
  {
    if( (SpecUtils::iequals_ascii(p.first, "externalid")
          || SpecUtils::iequals_ascii(p.first, "apptoken"))
       && !p.second.empty() )
    {
      m_externalToken = p.second.front();
      
      const int status = InterSpecServer::set_session_loaded( m_externalToken.c_str() );
      
      pair<bool,InterSpecServer::SessionType> session_type
                                         = InterSpecServer::session_type( m_externalToken.c_str() );
      
      m_primaryApp = false;
      if( session_type.first )
      {
        switch( session_type.second )
        {
          case InterSpecServer::SessionType::PrimaryAppInstance:
            m_primaryApp = true;
            break;
            
          case InterSpecServer::SessionType::ExternalBrowserInstance:
            m_primaryApp = false;
            break;
        }//switch( session_type.second )
      }//if( session_type.first )
      
      return (allow_untokened || ((status==0) && session_type.first));
    }
  }//for( const Http::ParameterMap::value_type &p : parmap )
  
  return allow_untokened;
}//bool checkExternalTokenFromUrl()
#endif  //#if( !BUILD_FOR_WEB_DEPLOYMENT )


void InterSpecApp::setupDomEnvironment()
{
#if( BUILD_AS_ELECTRON_APP )
  // Wt.WT.IsElectronInstance() is still used by AppHtmlMenu.js to tell the Electron build apart
  //  from the wxWidgets/browser ones.
  LOAD_JAVASCRIPT(wApp, "InterSpecApp.cpp", "InterSpecApp", wtjsIsElectronInstance);
#endif //BUILD_AS_ELECTRON_APP
  
  // Global state object for cross-file JS communication
  doJavaScript( "window._IS = window._IS || {};", false );
  
  enableUpdates( true );
  
  useMessageResourceBundle( "InterSpecApp" );
  
  setTitle( WString::tr("interspec") );
  
  //Call tempDirectory() to set global variable holding path to the temp file
  //  directory, to ensure this will be available at all points in the future;
  //  this is a workaround for FCGI deployment.
  tempDirectory();
  
#if( !BUILD_FOR_WEB_DEPLOYMENT )
  //Setting this threshold doesnt seem to make a huge difference, except
  //  for on Windows using websockets, it fixes an issue where pre-loaded
  //  tabs and menus wont otherwise work. (default is 5000 {see WebRenderer.C}
  //  despite what Wt documentation says)
  const int threshold_bytes = 20*1024*1024;
  setTwoPhaseRenderingThreshold( threshold_bytes );
#endif
  
  setCssTheme( "default" );  //"polished" is the other option
  
  // The colour tokens every other stylesheet consumes; must come first so the cascade in
  //  themes/default/default.css (base) -> themes/<name>/<name>.css -> user overrides holds.
  useStyleSheet( "InterSpec_resources/themes/default/default.css" );
  useStyleSheet( "InterSpec_resources/InterSpec.css" );
  useStyleSheet( "InterSpec_resources/InterSpecToast.css" );
  require( "InterSpec_resources/InterSpecToast.js" );
  doJavaScript( "if(typeof console==='undefined'){console={log:function(){}};}" );
  
  styleSheet().addRule( "input[type=\"text\"]", "font-size:0.95em;" );
  styleSheet().addRule( "button[type=\"button\"]", "font-size:0.9em;" );
  
  // Inject a phone-appropriate viewport meta tag (and iOS keyboard-hiding fix) for any
  // mobile session. isMobile() covers iOS/Android builds, mobile-UA hits to a desktop build,
  // and ?isphone=1 / ?istablet=1 URL overrides used for emulating phones from desktop browsers.
  // Without the viewport meta, mobile browsers render at the legacy 980 CSS px fallback width.
  if( isMobile() )
  {
    //TODO: this can be added to wt_config.xml instead
    const char *fix_mobile_js = INLINE_JAVASCRIPT(
      var t=document.createElement('meta');
      t.name = "viewport";
      t.content = "initial-scale=1.0, maximum-scale=1.0, user-scalable=no, height=device-height, width=device-width, viewport-fit=cover";
      document.getElementsByTagName('head')[0].appendChild(t);
      document.addEventListener('blur', function(ev) {
        if( ev.target && (ev.target.matches('input') || ev.target.matches('textarea')) )
          setTimeout(function(){ window.scrollTo(document.body.scrollLeft, document.body.scrollTop); }, 0);
      }, true);
    );

    doJavaScript( fix_mobile_js );
  }
  
#if( BUILD_AS_OSX_APP && !PERFORM_DEVELOPER_CHECKS )
  domRoot()->setAttributeValue( "oncontextmenu", "return false;" );
#endif
  
  // Define some javascript to artificially trigger a resize event; this is a hack used a few
  //  places to invoke the Wt layout stuff, when its needed, but not being triggered automatically.
  //  To call this code, use something like:
  //    wApp->doJavaScript(wApp->javaScriptClass() + ".TriggerResizeEvent();");
  declareJavaScriptFunction( "TriggerResizeEvent",
  "function(){"
    "const a = function(ms){"
      "setTimeout( function(){ "
        + wApp->javaScriptClass() + ".layouts2.scheduleAdjust();"
        "window.dispatchEvent(new Event('resize')); "
      "}, ms );"
    "};"
    // The number of calls, or when the calls are made to trigger resizes has not been investigated
    "a(0); a(50); a(500); a(2500);"
  "}"
  );
  

#if(  BUILD_AS_WX_WIDGETS_APP || BUILD_AS_ELECTRON_APP )
  // A workaround to allow moving the app window around by the titlebar area, when a 
  //  AuxWindow or SimpleDialog is showing
  if (isPrimaryWindowInstance())
  {
#if(  BUILD_AS_WX_WIDGETS_APP )
    // Called on a left-button mousedown in the title bar; asks the wx app to move the window.
#if( !defined(_WIN32) && !defined(__APPLE__) )
    // GTK: hands the move to the window manager, which then owns the pointer until the button is
    //  released; so, like a native GTK title bar, only ask once the pointer has moved a few pixels
    //  with the button down, leaving clicks and double-clicks (maximize) to the page.
    declareJavaScriptFunction("StartWindowDrag",
      "function(evt){"
        "if(!window.wx) return;"
        "const x0 = evt.screenX, y0 = evt.screenY;"
        "const done = function(){"
          "document.removeEventListener('mousemove', move, true);"
          "document.removeEventListener('mouseup', done, true);"
        "};"
        "const move = function(e){"
          "if( !(e.buttons & 1) ){ done(); return; }"
          "if( Math.abs(e.screenX - x0) + Math.abs(e.screenY - y0) > 3 ){"
            "done();"
            "window.wx.postMessage('MouseDownInTitleBar');"
          "}"
        "};"
        "document.addEventListener('mousemove', move, true);"
        "document.addEventListener('mouseup', done, true);"
      "}"
    );
#else
    declareJavaScriptFunction("StartWindowDrag",
      "function(evt){ if(window.wx) window.wx.postMessage('MouseDownInTitleBar'); }"
    );
#endif

    declareJavaScriptFunction("MouseDownOnDialogCover",
      "function(el, evt) {"
        "if( (evt.button!==0) || (el.id !== evt.target.id) || evt.pageY > 30) return;"
        + javaScriptClass() + ".StartWindowDrag(evt);"
        "evt.stopPropagation();"
        "evt.preventDefault();"
      "}"
    );
#endif

    // Setup a function to raise windows controls (minimize, maximize, close), 
    // to above the dialog-cover, so we dont block people from being able to 
    // close the app.  I dont think the setTimeout(...) is needed, but JIC
    //usage: wApp->doJavaScript(wApp->javaScriptClass() + ".RaiseWinCntrlsAboveCover();");
    declareJavaScriptFunction("RaiseWinCntrlsAboveCover",
      "function(){ "
        "setTimeout(function(){"
          "var dc = document.querySelector('.Wt-dialogcover');"
          "if( dc ){"
            "var z = parseInt(getComputedStyle(dc).zIndex) || 0;"
            "var wcc = document.querySelector('.window-controls-container');"
            "if( wcc ) wcc.style.zIndex = z + 1;"
          "}"
        "},250);"
      "}"
    );
  }//if (isPrimaryWindowInstance())
#endif
  

  //Now setup a listener for the user to press Control + another button
  //We are specifying for the javascript to not be collected since the response
  //  will change if the tools tabs is shown or not.
  
  //sender.id was undefined in the following js, so had to work around this a bit
  const char *hotkey_js = INLINE_JAVASCRIPT(
  function(id,e){
    
    // On macOS, the cloverleaf "command" key is e.metaKey - we will treat ctrl and meta
    //  as equivalent because of this.  We _could_ try to detect Apple and only allow meta.
    //    const isApple = (Wt.WT.isIOS || (navigator.appVersion.indexOf("Mac") != -1));
    //  Note, at least on mac: ctrl+shift+z gives e.key=='Z', where meta+shift+z gives e.key=='z'.
    if( !e || !e.key || e.altKey || (e.shiftKey && ((e.key != 'Z') && (e.key != 'z'))) || (typeof e.keyCode === 'undefined') )
      return;

    // Whether a modal dialog is showing; the cover is position:fixed, so its offsetParent is
    //  always null, and we must check its size instead.
    function dialogCoverShowing(){
      var dc = document.querySelector('.Wt-dialogcover');
      return !!dc && (dc.offsetWidth > 0);
    }

    // Activate menu bar for keyboard browsing (Ctrl/Cmd+I or F10)
    function activateMenuBar(){
      if( dialogCoverShowing() )
        return;
      var firstBtn = document.querySelector('.MenuLabel.PopupMenuParentButton');
      if( !firstBtn )
        return;
      var menuId = firstBtn.getAttribute('data-menu-id');
      if( !menuId )
        return;
      if( !Wt.WT || typeof Wt.WT.ParentClicked !== 'function' )
        return;
      e.preventDefault();
      e.stopPropagation();
      Wt.WT.ParentClicked( menuId, firstBtn.id, Wt.WT );
      setTimeout(function(){
        if( Wt.WT && typeof Wt.WT.MenuArrowNav === 'function' )
          Wt.WT.MenuArrowNav( 40, Wt.WT );
      }, 50);
    }

    let code = 0;
    if( e.ctrlKey || e.metaKey )
    {
      // A held key auto-repeating is not a shortcut (except undo/redo), so holding S and then pressing
      //  Ctrl, to Ctrl-drag a peak fit in the secondary spectrum, will not Store
      if( e.repeat && (e.key !== 'z') && (e.key !== 'Z') )
        return;

      switch( e.key ){
        case '1': case '2': case '3': case '4': case '5': case '6': case '7': //Shortcuts to switch to the various tabs
        case 'h': // Help dialog
        case 'k': // Clear showing reference photopeak lines
        case 's': // Store
        case 'l': // Log/Linear
        case 'e': case 'E': // Export file dialog
          if( dialogCoverShowing() ) // Dont do shortcut when there is a blocking-dialog showing
            return;
          code = e.key.charCodeAt(0);
          break;
        case 'i': case 'I': // Activate InterSpec menu bar for keyboard browsing
          activateMenuBar();
          return;
        case 'z': case 'Z': //undo/redo
          code = (e.shiftKey ? 'Z' : 'z').charCodeAt(0);
          break;

        default:  //Unused - nothing to see here - let the event propagate up
          return;
      }//switch( e.key )
    }else
    {
      if( e.key === 'F10' ){ // F10 also activates menu bar (standard desktop convention)
        activateMenuBar();
        return;
      }

      var arrowCode = 0;
      switch( e.key ){
        case "Left":  case "ArrowLeft":  arrowCode = 37; break;
        case "Up":    case "ArrowUp":    arrowCode = 38; break;
        case "Right": case "ArrowRight": arrowCode = 39; break;
        case "Down":  case "ArrowDown":  arrowCode = 40; break;
        case "Enter":                    arrowCode = 13; break;
        case " ":                        arrowCode = 32; break;
        default:  //Unused - nothing to see here - let the event propagate up
          return;
      }//switch( e.key )

      // No menus are active - dont handle
      if( !document.querySelector('.MenuLabel.PopupMenuParentButton.active') )
        return;

      // Handle menu keyboard navigation entirely in JS (no server round-trip)
      e.preventDefault();
      e.stopPropagation();
      if( Wt.WT && typeof Wt.WT.MenuArrowNav === 'function' )
        Wt.WT.MenuArrowNav( arrowCode, Wt.WT );
      return;
    }//if( e.ctrlKey ) / else

    e.preventDefault();
    e.stopPropagation();
    Wt.emit( id, {name:'hotkey'}, code );
  } );
  
  const string jsfcfn = string("function(e){var f=") + hotkey_js + ";f('" + domRoot()->id() + "',e);}";
  declareJavaScriptFunction( "appKeyDown", jsfcfn );
  
  // TODO: switch to using WT_DECLARE_WT_MEMBER to define above JS, and then use the below to get Wt root id
  //"const root = document.querySelector('.Wt-domRoot');"
  //"root.id"
  
  // Use capture phase so menu keyboard navigation (arrows, Enter, Space) takes priority
  //  over any focused input elements when a menu is open.
  const string jsfcn = "document.addEventListener('keydown'," + wApp->javaScriptClass() + ".appKeyDown,true);";
  doJavaScript( jsfcn );
  
  
  
  if( isMobile() )
  {
    // if isTablet(), then these css files may later get unloaded in setupWidgets().
    useStyleSheet( "InterSpec_resources/InterSpecSafeArea.css" );
    useStyleSheet( "InterSpec_resources/InterSpecMobileCommon.css" );
    
    if( isAndroid() )
      useStyleSheet( "InterSpec_resources/InterSpecMobileDroid.css" );
    else
      useStyleSheet( "InterSpec_resources/InterSpecMobileApple.css" );
    
    //Prevent mobile from showing spinner
    const char *prevent_spinner_js = INLINE_JAVASCRIPT(
      var s = document.createElement('style');
      s.textContent = '.Wt-spinbox {background-image: inherit !important; '
        + 'background-repeat: inherit !important; '
        + 'background-position: inherit !important; '
        + 'padding-right: inherit !important; }';
      document.head.appendChild(s);
    );

    doJavaScript( prevent_spinner_js );
  }//if( isMobile() )

  
  // Pre-load some CSS we will likely encounter anyway; avoids some glitching when loading new
  //  widgets, especially if they are in a AuxWindow.
  //  (The CSS wont be re-loaded later, so maybe we dont hurt anything doing it here too - maybe)
  WServer::instance()->schedule( std::chrono::milliseconds(500), sessionId(), [](){
    wApp->useStyleSheet( "InterSpec_resources/DrfSelect.css" );
    wApp->useStyleSheet( "InterSpec_resources/SimpleDialog.css" );
    wApp->useStyleSheet( "InterSpec_resources/DbFileBrowser.css" );
    wApp->useStyleSheet( "InterSpec_resources/BatchGuiWidget.css" );
    wApp->useStyleSheet( "InterSpec_resources/ExportSpecFile.css" );
    wApp->useStyleSheet( "InterSpec_resources/GammaCountDialog.css" );
    wApp->useStyleSheet( "InterSpec_resources/RefSpectraWidget.css" );
    wApp->useStyleSheet( "InterSpec_resources/BatchGuiAnaWidget.css" );
    wApp->useStyleSheet( "InterSpec_resources/BatchGuiInputFile.css" );
    wApp->useStyleSheet( "InterSpec_resources/GridLayoutHelpers.css" );
    wApp->useStyleSheet( "InterSpec_resources/MoreNuclideInfoDisplay.css" );
    wApp->useStyleSheet( "InterSpec_resources/OneOverR2Calc.css" );
    // anything else relevant?
    wApp->triggerUpdate();
  } );
  
  
#if( IOS )
  //Check if device orientation and SafeAreas are specified in the URL.
  const Http::ParameterMap &parmap = environment().getParameterMap();
  const Http::ParameterMap::const_iterator iter = parmap.find( "SafeAreas" );
  if( iter != parmap.end() && iter->second.size() )
  {
    //Try to parse out an integer followed by four floats
    int orientation;
    float top, right, bottom, left;
    const int nargscanned = sscanf( iter->second[0].c_str(), "%i,%f,%f,%f,%f",
                              &orientation, &top, &right, &bottom, &left );
    
    if( nargscanned == 5 )
    {
      const DeviceOrientation orient = DeviceOrientation(orientation);
      Wt::log("debug") << "Received initial orientation: " << orientation
           << " and SafeAreas={" << top << ", " << right << ", " << bottom << ", " << left << "}";
      if( ((orient != DeviceOrientation::LandscapeLeft)
           && (orient != DeviceOrientation::LandscapeRight))
         || (top < 0)    || (top > 50)
         || (right < 0)  || (right > 75)
         || (bottom < 0) || (bottom > 50)
         || (left < 0)   || (left > 75) )
      {
        Wt::log("error") << "Initial device orientations invalid!";
      }else
      {
        setSafeAreaInsets( orientation, top, right, bottom, left );
      }
    }else
    {
      Wt::log("error") << "Failed to parse SafeAreas='" << iter->second[0] << "'";
    }
  }
#endif

}//void setupDomEnvironment()


void InterSpecApp::setupWidgets( const bool attemptStateLoad  )
{
  if( m_viewer )
  {
    // In Wt4, m_viewer is owned by the layout; removing from layout destroys it.
    // clear() will delete all children including m_viewer via ownership.
    m_viewer = nullptr;

    // We are tearing down the current InterSpec (and with it the UndoRedoManager) part-way through
    //  a `notify(...)` event loop (e.g. "Clear Session...").  The in-scope `EventLoopSentry`
    //  incremented the manager we are about to destroy, so flag `notify(...)` to invalidate it and
    //  keep it from decrementing the freshly created manager.  \sa notify
    m_invalidate_undo_sentry = true;
  }

  if( m_layout )
  {
    m_layout = nullptr;
    root()->clear();
  }


#if( BUILD_AS_OSX_APP )
  // Inject JavaScript to catch errors, that the objective-c will then recieve.
  const string jsErrorCode = "window.onerror = function(message, source, lineno, colno, error) {\n"
  "if(message.includes('ResizeObserver') || message.includes('V(a).curve')) return true;\n" // Suppress these specific errors; returning true prevents the error from being logged
  "  console.error( 'JS Error:', message, ', from source:', source, ', lineno:', lineno, ', error:', error );\n"
  "  window.webkit.messageHandlers.jsErrorHandler.postMessage({\n"
  "    message: message, source: source, lineno: lineno, colno: colno, error: error ? error.toString() : null\n"
  "  });\n"
  "};";

  doJavaScript( jsErrorCode );
#endif // #if( BUILD_AS_OSX_APP )


  std::unique_ptr<InterSpec> viewerOwner;
  try
  {
    viewerOwner = std::make_unique<InterSpec>();
    m_viewer = viewerOwner.get();
  }catch( std::exception &e )
  {
#if( BUILD_AS_UNIT_TEST_SUITE )
    throw e;
#endif //#if( BUILD_AS_UNIT_TEST_SUITE )

    Wt::log("error") << "There was an exception initializing a InterSpec: " << e.what();

    string msg = "There was a problem initializing a necessary resource for InterSpec";
    WText *errorText = root()->addNew<WText>( msg );
    errorText->setInline( false );
    errorText->setAttributeValue( "style",
                                 "width:100%;"
                                 "text-align:center;"
                                 "font-size:150%;"
                                 "font-family:\"Courier New\", Courier, monospace;" );
    msg = "error:";
    errorText = root()->addNew<WText>( msg );
    errorText->setAttributeValue( "style", "font-family:\"Courier New\", Courier, monospace;" );

    WContainerWidget *errorDiv = root()->addNew<WContainerWidget>();
    errorText = errorDiv->addNew<WText>( e.what() );
    errorText->setAttributeValue( "style", "font-family:\"Times New Roman\", Times, serif;" );

    msg = "<br />Please contact wcjohns@sandia.gov and/or interspec@sandia.gov to fix this error.";
    errorText = root()->addNew<WText>( msg );
    errorText->addStyleClass( "InfoTxt" );
    errorText->setAttributeValue( "style", "font-family:Courier New;" );
    WApplication::quit();
    return;
  }//try / catch to create InterSpec object
  
  // Keep from adding any undo/redo while we finish initial rendering
  UndoRedoManager::BlockUndoRedoInserts undo_blocker;
  
  root()->addStyleClass( "specviewer" );
  
  // TODO: we could add an explicit CSS class 
  // @media screen and (max-device-width: 640px) { ... }
  if( isPhone() )
    domRoot()->addStyleClass( "IsPhone" );  //see also LandscapeRight, LandscapeLeft, and Portrait CSS classes
  else if( isTablet() )
    domRoot()->addStyleClass( "IsTablet" );
  if( isMobile() )
    domRoot()->addStyleClass( "IsMobile" );

  // Windows puts the affirming button first in a dialog footer; see the `.DialogFooter` rules.
  if( isWindows() )
    domRoot()->addStyleClass( "IsWindows" );

#if( WT_VERSION < 0x040D0300 )
  // Wt < 4.13.3 grid layouts leak 5px at resize handles; see WidgetUtils::compensateRowHandleLeak()
  //  and the `.WtGridHandleLeak` rule in LlmToolGui.css.
  domRoot()->addStyleClass( "WtGridHandleLeak" );
#endif
  
  if( !m_miscSignal )
  {
    m_miscSignal.reset( new JSignal<std::string>(root(), "miscSignal", false) );
    m_miscSignal->connect( this, &InterSpecApp::miscSignalHandler );
  }
  
  m_layout = root()->setLayout( std::make_unique<WGridLayout>() );
  m_layout->setContentsMargins( 0, 0, 0, 0 );
  m_layout->setHorizontalSpacing( 0 );
  m_layout->setVerticalSpacing( 0 );

  m_layout->addWidget( std::move(viewerOwner), 0, 0, 1, 1 );
  m_layout->setRowStretch( 0, 10 );
  
  // TODO: It seems sometimes when closing a AuxWindow that is modal, the grey background doesnt actually get hidden... not totally sure why, but we *could* maybe help this with the below - but I havent tested it doesnt have odd side-effects, so not currently enabling, but should consider
  //globalEscapePressed().connect( "function(){$('.Wt-dialogcover').hide();}" );
  
  
  bool loadedSpecFile = false;
  const Http::ParameterMap &parmap = environment().getParameterMap();
  
#if( !BUILD_FOR_WEB_DEPLOYMENT )
  // The check of `attemptStateLoad` isnt strickly needed, as #file_to_open_on_load contents
  //  will be cleared
  if( attemptStateLoad && !m_externalToken.empty() )
  {
    const string initial_file = InterSpecServer::file_to_open_on_load( m_externalToken );
    if( !initial_file.empty() )
    {
      if( SpecUtils::istarts_with(initial_file, "interspec://")
         || SpecUtils::istarts_with(initial_file, "RADDATA://G0/") )
      {
        try
        {
          loadedSpecFile = handleAppUrl( initial_file );
        }catch( std::exception &e )
        {
          passMessage( WString::tr("app-deep-link-error").arg( string("(1)+ ") + e.what()), 
                      WarningWidget::WarningMsgHigh );
          wApp->log( "error" ) << "InterSpecApp::setupWidgets: invalid URL: " << e.what();
        }
      }else
      {
        loadedSpecFile = m_viewer->userOpenFileFromFilesystem( initial_file );
      }//if( SpecUtils::istarts_with(foregroundPath, "interspec://") )
     
      InterSpecServer::clear_file_to_open_on_load( m_externalToken );
      
      if( loadedSpecFile )
      {
        Wt::log("debug") << "Opened file/url from initial request: '" << initial_file << "'";
      }else
      {
        //userOpenFileFromFilesystem will call SpecMeasManager::displayInvalidFileMsg for us
        Wt::log("error") << "Invalid file/url from initial request: '" << initial_file << "'";
      }
    }//if( !initial_file.empty() )
  }//if( !m_externalToken.empty() )
#endif
  
#if( USE_QR_CODES  && (BUILD_FOR_WEB_DEPLOYMENT || BUILD_AS_LOCAL_SERVER) )
  // Allow having an "internal" path where URI data is represented as part of the URL, for
  //   example https://interspec.example.com/?_=/G0/3000/eNrV...
  //  It probably doesnt make sense to support "drf", "specsum", "flux", "specexport", "detection-limit", and "simple-mda" here.
  //  (Not after "Clear Session", when `attemptStateLoad` is false, as the path is still the original one.)
  const string &internal_path = environment().internalPath();
  if( attemptStateLoad && !loadedSpecFile
     && (SpecUtils::istarts_with(internal_path, "/G0/")
         || SpecUtils::istarts_with(internal_path, "/decay/")
         || SpecUtils::istarts_with(internal_path, "/decaybatch/")
         || SpecUtils::istarts_with(internal_path, "/dose/")
         || SpecUtils::istarts_with(internal_path, "/gammaxs/")
         || SpecUtils::istarts_with(internal_path, "/1overr2/")
         || SpecUtils::istarts_with(internal_path, "/unit/")
         || SpecUtils::istarts_with(internal_path, "/welcome") ) )
  {
    try
    {
      m_viewer->handleAppUrl( "interspec:/" + internal_path );
      loadedSpecFile = true;
    }catch( std::exception & )
    {
    }
  }//
#endif // #if( USE_QR_CODES  && (BUILD_FOR_WEB_DEPLOYMENT || BUILD_AS_LOCAL_SERVER) )
  

#if( USE_DB_TO_STORE_SPECTRA )
  //Check to see if we should load the apps last saved state
  try
  {
    bool saveState = UserPreferences::preferenceValue<bool>( "AutoSaveSpectraToDb", m_viewer );
    saveState = (saveState && attemptStateLoad);
    
#if( PROMPT_USER_BEFORE_LOADING_PREVIOUS_STATE )
    //Make it so the app will prompt user to load the state
    //  - Experimental!
    //  - maybe should make it so it always does this, except on iOS and Android
    const bool loadPrev = UserPreferences::preferenceValue<bool>("LoadPrevStateOnStart", m_viewer );
    const bool promptLoad = UserPreferences::preferenceValue<bool>("PromptStateLoadOnStart", m_viewer );
    if( !loadPrev && !promptLoad )
      saveState = false;
#endif
    
    //if the URL contains something like "&restore=no", then we wont load in
    //  stored state
    if( saveState )
    {
      Http::ParameterMap::const_iterator iter = parmap.find( "restore" );
      saveState = !(iter != parmap.end() && iter->second.size()
                    && (iter->second[0] == "0" || iter->second[0] == "no"
                        || iter->second[0] == "false"));
    }//if( saveState )
    
    if( !loadedSpecFile && saveState )
    {
      std::shared_ptr<DataBaseUtils::DbSession> sql = m_viewer->sql();
      DataBaseUtils::DbTransaction transaction( *sql );
      
      Dbo::ptr<UserState> state = sql->session()->find<UserState>()
        .where( "InterSpecUser_id = ? AND StateType = ?" )
        .bind( m_viewer->user().id() )
        .bind( int(UserState::kEndOfSessionTemp) )
        .orderBy( "id desc" )
        .limit( 1 );
      
      //Since we only read from the database, its probably fine if the commit
      //  fails (with SQLite3 this will happen if the database is locked because
      //  of another write to it is happening), so we'll allow this.
      try
      {
        transaction.commit();
      }catch( std::exception &e )
      {
        Wt::log("error") << "Failed to commit transaction while loading state, caught: "
        << e.what();
      }//try / catch
      
      if( state )
      {
        loadedSpecFile = true;
#if( PROMPT_USER_BEFORE_LOADING_PREVIOUS_STATE )
        if( promptLoad )
        {
          //Create a dialog asking if the user wants to pick up
          AuxWindow *loadStateDialog = AuxWindow::make( "Load previous state?", (AuxWindowProperties::IsModal | AuxWindowProperties::TabletNotFullScreen) );
        
          WContainerWidget *dialogDiv = loadStateDialog->contents();
          
          WLabel *text = dialogDiv->addNew<WLabel>( "Would you like to pick up where you left off last time?" );
          text->setInline( false );
          text->setMargin( 15 );

          WCheckBox *cb = dialogDiv->addNew<WCheckBox>( "Dont ask again" );
          cb->setInline( false );
          cb->setMargin( 30, Wt::Side::Left );
          cb->setMargin( 10, Wt::Side::Bottom );
          auto changePromptPref = [this](bool dont_ask ){
            try {
              UserPreferences::setPreferenceValue<bool>( "PromptStateLoadOnStart", dont_ask, m_viewer );
            }catch( std::exception &e ) {
              Wt::log("error") << "Failed setting 'PromptStateLoadOnStart' user prefrence/";
            }
          };
        
          auto changeDoLoadPref = [this](bool load ){
            try {
              UserPreferences::setPreferenceValue<bool>( "LoadPrevStateOnStart", load, m_viewer );
            }catch( std::exception &e ) {
              Wt::log("error") << "Failed setting 'LoadPrevStateOnStart' user prefrence.";
            }
          };
        
          
          cb->unChecked().connect( cb, [changePromptPref](){ changePromptPref(false); } );
          cb->checked().connect( cb, [changePromptPref](){ changePromptPref(true); } );
          
          WPushButton *nobutton = loadStateDialog->addCloseButtonToFooter("No");
          
          nobutton->clicked().connect( this, [this,cb,loadStateDialog,changeDoLoadPref](){
            if( cb->isChecked() )
              changeDoLoadPref(false);
            AuxWindow::deleteAuxWindow(loadStateDialog);
          } );
           
        
          WPushButton *yesbutton = loadStateDialog->addCloseButtonToFooter("Yes", WidgetUtils::ButtonRole::Affirm );
          
          yesbutton->clicked().connect( this, [this,cb,state,loadStateDialog,changeDoLoadPref](){
            if( cb->isChecked() )
              changeDoLoadPref(true);
            m_viewer->loadStateFromDb( state );
            AuxWindow::deleteAuxWindow(loadStateDialog);
          } );
           
        
          // "No" is the default whatever the preference says: an accidental Enter should leave the
          //  user in a fresh session, not replace it with the previous one.
          nobutton->setFocus();
          
          loadStateDialog->centerWindow();
          loadStateDialog->disableCollapse();
          loadStateDialog->rejectWhenEscapePressed();
          loadStateDialog->finished().connect( loadStateDialog, [loadStateDialog](){ AuxWindow::deleteAuxWindow(loadStateDialog); } );
          loadStateDialog->show();
        }else
        {
#endif
        m_viewer->loadStateFromDb( state );
          
        WStringStream js;
        js << "Resuming where you left off on "
           << Wt::Utils::htmlEncode( state->name ).toUTF8()
           << "<div onclick="
        "\"Wt.emit( document.querySelector('.specviewer').id, {name:'miscSignal'}, 'clearSession');"
        "try{this.parentElement.parentElement.remove();}catch(e){}"
        "return false;\" "
        "class=\"clearsession\"><span class=\"clearsessiontxt\">Start Fresh Session</span></div>";
        
        m_viewer->warningWidget()->addMessageUnsafe( js.str(), WarningWidget::WarningMsgInfo, 5000 );
#if( PROMPT_USER_BEFORE_LOADING_PREVIOUS_STATE )
        }
#endif
      }else
      {
        Wt::log("info") << "No previous state to load.";
      }
    }//if(  saveState )
  }catch( std::exception &e )
  {
    Wt::log("error") << "Failed to load app state, caught: '" << e.what() << "'.";
  }//try / catch
#endif //#if( USE_DB_TO_STORE_SPECTRA )
  
  
#if( USE_DB_TO_STORE_SPECTRA && INCLUDE_ANALYSIS_TEST_SUITE )
  bool userstate = true;
  Http::ParameterMap::const_iterator stateiter = parmap.end();
  
#if( INCLUDE_ANALYSIS_TEST_SUITE )
  userstate = (stateiter != parmap.end());
  if( !userstate )
    stateiter = parmap.find( "teststate" );
#endif
  
  if( !loadedSpecFile && stateiter!=parmap.end() && stateiter->second.size() )
  {
    const int id = std::stoi( stateiter->second[0] );
    const int type = int(userstate ? UserState::kUserSaved : UserState::kForTest);
    char query[128];
    snprintf( query, sizeof(query), "StateType=%i AND id=%i", type, id );
    
    
    std::shared_ptr<DataBaseUtils::DbSession> sql = m_viewer->sql();
    DataBaseUtils::DbTransaction transaction( *sql );
    
    Dbo::ptr<UserState> state = sql->session()->find<UserState>().where( query );
    transaction.commit();
    Wt::log("info") << "SpecViewerApp: Will try to open test state ID="
    << id << " (" << id << ").";
    
    if( state )
    {
      m_viewer->loadStateFromDb( state );
      loadedSpecFile = true;
    }else
    {
      Wt::log("error") << "Could not load test state.";
    }//if( state ) / else
  }//if( (stateiter != parmap.end()) && stateiter->second.size() )
#endif  //#if( INCLUDE_ANALYSIS_TEST_SUITE )

  
  auto showWelcomeCallback = [this,loadedSpecFile](){
    //If we already loaded a spectrum, then dont show welcome dialog (or IE
    //  warning dialog)
    if( loadedSpecFile )
    {
      return;
    }

    //Using WTimer as a workaround for iOS so screen size and safe-area and
    //  such can all get setup before creating a AuxWindow; otherwise size of
    //  window will be all messed up.
    WTimer::singleShot( std::chrono::milliseconds(25), [this](){ m_viewer->showWelcomeDialog( false ); } );
    
#if( IOS || ANDROID )
    //For iPhoneX* devices we should trigger a resize once
    doJavaScript( javaScriptClass() + ".TriggerResizeEvent();" );
#endif
  };//auto showWelcomeCallback
  
#if( !NO_INTERACTIVE_GUI_USER )  // An MCP session has no one to welcome
  if( !loadedSpecFile )
  {
    showWelcomeCallback();
  }//if( specfile.empty() )
#endif
  
  //Only display warning message on navigation away from current session if in
  //  a browser environment, and not this isnt a developers build
#if( (BUILD_FOR_WEB_DEPLOYMENT || BUILD_AS_LOCAL_SERVER) && !PERFORM_DEVELOPER_CHECKS  )
  
#if( !OPTIMISTICALLY_SAVE_USER_STATE )
  setConfirmCloseMessage( "This action will terminate your current session." );
#else
  //The below solution of catching onbeforeunload catches navigating to a new
  //  url, or closing a tab - but for refreshes, the ThinkOfLeave signal is
  //  never transmitted back to the server - I think we need to force an immediate
  //  transmit back of the data to the server - rather than queueing things up as
  //  Wt.emit does.
  m_thinkingLeaveSignal.reset( new Wt::JSignal<>( this, "ThinkOfLeave" ) );
  m_thinkingLeaveSignal->connect( this, &InterSpecApp::prepareForEndOfSession );
  
  const char *closejs = INLINE_JAVASCRIPT
  (
   window.onbeforeunload = function(event) {
     var e = event || window.event;
     var txt = "This action will terminate your current session.";
     if(e)
       e.returnValue = txt;
     //    console.log( 'User tried navigating, refreshing, or closing' );
     //       window.onunload();
     Wt.emit( window._IS.AppId,{name:'ThinkOfLeave'} );
     console.log( "" );
     window.onunload();
     //       Wt._p_.update( window._IS.AppId, 'ThinkOfLeave', {name:'ThinkOfLeave'}, false ); //doesnt seem to help, but I really dont know how to call it
     return txt;
   }
   );
  doJavaScript( "window._IS.AppId = '" + id() + "';" );
  doJavaScript( closejs );
#endif
#endif
  
#if( BUILD_AS_OSX_APP || IOS || BUILD_AS_ELECTRON_APP  || BUILD_AS_WX_WIDGETS_APP  )
  auto themeiter = parmap.find( "colortheme" );
  if( themeiter != parmap.end() && themeiter->second.size() )
    m_viewer->osThemeChange( themeiter->second[0] );
#endif

#if( !BUILD_FOR_WEB_DEPLOYMENT )
  {
    std::lock_guard<std::mutex> lock( AppInstancesMutex );
    AppInstances[this] = RunningSession{ sessionId(), m_externalToken, m_startTime };
  }
#endif

#if( BUILD_AS_MCP_HTTP_SERVER )
  {
    // Charts the assistant's tools may show are otherwise loaded when first used - from an update
    //  the server pushes, where Wt can send a chart's JavaScript ahead of its script, and a
    //  JavaScript error ends the session; so load them with the page.
    require( "InterSpec_resources/d3.v3.min.js", "d3.v3.js" );
    for( const char * const script : { "RelEffPlot.js", "ShieldingSourceFitPlot.js", "Shielding2DView.js",
                                        "DetectorPeakResponseJS.js", "DrfChart.js", "DecayChainChart.js",
                                        "DetectionLimitTool.js" } )
      require( std::string("InterSpec_resources/") + script );

    // The assistant is what the session is for; with it created up front, a conversation saved in
    //  a file the client loads is restored into it (see InterSpec::setSpectrum).
    m_viewer->createLlmTool();

    const std::shared_ptr<McpSessionManager> manager = McpSessionManager::instance();
    if( manager )
      manager->appStarted( m_externalToken, sessionId() );
  }
#endif
  
  if( m_viewer->user() )
    Wt::log("debug") << "Have started session " << sessionId() << " for user "
    << m_viewer->user()->userName() << ".";
  
#if( BUILD_AS_ELECTRON_APP || BUILD_AS_OSX_APP || ANDROID || BUILD_AS_WX_WIDGETS_APP  )
  // Owned by the application, not a widget: Wt drops events from widgets outside a modal dialog
  //  ("decodeSignal(): signal ... not exposed"), and the Welcome dialog is often up by the time
  //  this fires - so the parent process was never told the session loaded.  The old signal goes
  //  first, since the new one has the same name and destroying the old would unregister it.
  m_sucessfullyLoadedSignal.reset();
  m_sucessfullyLoadedSignal.reset( new Wt::JSignal<>( this, "SucessfullyLoadedConf", false ) );
  m_sucessfullyLoadedSignal->connect( this, &InterSpecApp::loadSuccesfullCallback );
  doJavaScript( "setTimeout(function(){" + m_sucessfullyLoadedSignal->createCall({}) + "}, 250);" );
#endif
  
  // The user can override the mobile setting for tablets, so we'll fix-up what CSS we load here.
  //  I think we could delay loading the CSS for mobile from setupDomEnvironment() to here, without
  //  any effect, but I havent tested yet - and I dont feel totally great about how things are
  //  structured w.r.t. the "TabletUseDesktopMenus" user preference yet.
  if( isTablet() )
  {
    // The user could have changed the "TabletUseDesktopMenus" preference, and done a
    //  "Clear Session...".
    //  InterSpecApp::isTablet() does not account for the user preference, while
    //  InterSpec::isTablet() does.
    //  Note that we are not unloading InterSpecSafeArea.css, even if user has requested "Desktop"
    //   version of app
    if( m_viewer->isTablet() )
    {
      // WApplication::useStyleSheet will essentially be a no-op if the file has already been loaded
      useStyleSheet( "InterSpec_resources/InterSpecMobileCommon.css" );
      if( isAndroid() )
        useStyleSheet( "InterSpec_resources/InterSpecMobileDroid.css" );
      else
        useStyleSheet( "InterSpec_resources/InterSpecMobileApple.css" );
    }else
    {
      // WApplication::useStyleSheet will essentially be a no-op if the file has not been loaded
      removeStyleSheet( "InterSpec_resources/InterSpecMobileCommon.css" );
      if( isAndroid() )
        removeStyleSheet( "InterSpec_resources/InterSpecMobileDroid.css" );
      else
        removeStyleSheet( "InterSpec_resources/InterSpecMobileApple.css" );
    }//
  }//if( isTablet() )
}//void setupWidgets()



std::string InterSpecApp::getUserNameFromEnvironment() const
{
#if( BUILD_AS_MCP_HTTP_SERVER )
  // Each agent session gets its own user (preferences, DRF history, ...), so nothing one client
  //  does is seen by another; the handle itself is not put in the database.
  char buffer[32];
  snprintf( buffer, sizeof(buffer), "mcp-%016llx",
            static_cast<unsigned long long>( std::hash<std::string>()( m_externalToken ) ) );
  return buffer;
#else
  string remoteUser = environment().getCgiValue( "REMOTE_USER" );
  SpecUtils::ireplace_all( remoteUser, " ", "" );
  SpecUtils::to_lower_ascii( remoteUser );
  return remoteUser;
#endif
}//std::string getUserNameFromEnvironment() const


std::string InterSpecApp::tempDirectory()
{
  static std::mutex s_tempDirMutex;
  static std::string s_tempDir;
  
  std::lock_guard<std::mutex> lock( s_tempDirMutex );
  
  if( s_tempDir.size() )
    return s_tempDir;
  
  WApplication *app = WApplication::instance();
  
  if( app )
  {
    s_tempDir = app->environment().getCgiValue("TMPDIR");
    if( s_tempDir.empty() )
      s_tempDir = app->environment().getCgiValue("TMP");
    if( s_tempDir.empty() )
      s_tempDir = app->environment().getCgiValue("TEMP");
    if( s_tempDir.empty() )
      s_tempDir = app->environment().getCgiValue("TEMPDIR");
    
    //Must not be spcified as a CGI value, lets just go with what the operating
    //  system says
    if( s_tempDir.empty() || !SpecUtils::is_directory(s_tempDir) )
      s_tempDir = SpecUtils::temp_dir();
    
    return s_tempDir;
  }//if( app )
  
  return SpecUtils::temp_dir();
}//void tempDirectory()


#if(  BUILD_AS_WX_WIDGETS_APP )
void InterSpecApp::setJavascriptErrorHandler( std::function<void(std::string, std::string)> fctn )
{
  std::lock_guard<std::mutex> lock( ns_js_err_handler_mutex );
  ns_js_err_handler = fctn;
}
#endif //#if(  BUILD_AS_WX_WIDGETS_APP )


#if( !BUILD_FOR_WEB_DEPLOYMENT )
void InterSpecApp::setNativeFileSaveHandler( std::function<void(std::string, std::string)> handler )
{
  std::lock_guard<std::mutex> lock( ns_native_file_save_mutex );
  ns_native_file_save_handler = std::move( handler );
}

std::function<void(std::string, std::string)> InterSpecApp::nativeFileSaveHandler()
{
  std::lock_guard<std::mutex> lock( ns_native_file_save_mutex );
  return ns_native_file_save_handler;
}
#endif //#if( !BUILD_FOR_WEB_DEPLOYMENT )


std::string InterSpecApp::userNameFromOS()
{
  const char *sysusername = getenv( "USER" );  //*NIX
  if( sysusername )
    return sysusername;
  
  if( !sysusername )
    sysusername = getenv( "USERNAME" );        //Windows
  if( sysusername )
    return sysusername;
  
#if( !(defined(WIN32) || defined(UNDER_CE) || defined(_WIN32) || defined(WIN64)) )
  //I havent tested the following code
  const uid_t uid = geteuid();
  const struct passwd *pw = getpwuid( uid );
  if( pw )
    return pw->pw_name;
#else
  TCHAR username[UNLEN+1];
  DWORD size = UNLEN + 1;
  GetUserName( username, &size );
  return username;
#endif
  
  return "";
}//std::string userNameFromOS()


InterSpec *InterSpecApp::viewer()
{
  return m_viewer;
}//InterSpec* viewer()


std::chrono::steady_clock::time_point InterSpecApp::startTime() const
{
  return m_startTime;
}

std::chrono::steady_clock::time_point::duration InterSpecApp::activeTimeInCurrentSession() const
{
  return m_activeTimeInSession;
}

std::chrono::steady_clock::time_point::duration InterSpecApp::timeSinceTotalUseTimeUpdated() const
{
  return m_activeTimeSinceDbUpdate;
}

#if( !BUILD_FOR_WEB_DEPLOYMENT )
std::string InterSpecApp::externalToken()
{
  WApplication::UpdateLock lock( this );
  return m_externalToken;
}//const std::string &externalToken() const


bool InterSpecApp::isPrimaryWindowInstance()
{
  InterSpecApp *app = dynamic_cast<InterSpecApp *>( WApplication::instance() );
  if( !app )
    return false;
  
  WApplication::UpdateLock lock(app);
  if( !lock )
    return false;
  
  if( !app->m_primaryApp )
    return false;
  
  const string &externalid = app->m_externalToken;
  const int status = InterSpecServer::session_status( externalid.c_str() );
  
  const pair<bool,InterSpecServer::SessionType> session_type = InterSpecServer::session_type( externalid.c_str() );
  
  //app->m_primaryApp should only be true if its SessionType::PrimaryAppInstance, but we'll double
  //  check this, JIC
  assert( !session_type.first || (session_type.second == InterSpecServer::SessionType::PrimaryAppInstance) );
  
  return (((status == 1) || (status == 2))
           && (session_type.first && session_type.second == InterSpecServer::SessionType::PrimaryAppInstance));
}//bool isPrimaryWindowInstance()


bool InterSpecApp::clientWindowClosed() const
{
  if( m_externalToken.empty() )
    return false;

  // 3: NoLongerAuthorized, 4: Dead; 0 (an unknown token) and the "authorized" states are live.
  const int status = InterSpecServer::session_status( m_externalToken.c_str() );
  return (status == 3) || (status == 4);
}//bool clientWindowClosed() const


std::vector<InterSpecApp::RunningSession> InterSpecApp::runningSessions()
{
  std::vector<RunningSession> sessions;
  
  std::lock_guard<std::mutex> lock( AppInstancesMutex );
  for( const auto &app_session : AppInstances )
    sessions.push_back( app_session.second );
  
  return sessions;
}//std::vector<RunningSession> runningSessions()


std::string InterSpecApp::sessionIdFromExternalToken( const std::string &idstr )
{
  if( idstr.empty() )
    return "";
  
  for( const RunningSession &session : runningSessions() )
  {
    if( session.external_token == idstr )
      return session.session_id;
  }
  
  return "";
}//std::string sessionIdFromExternalToken( const std::string &idstr )


bool InterSpecApp::runInSession( const std::string &session_id, const std::function<void(InterSpecApp *)> &fcn )
{
  assert( !WApplication::instance() );
  
  WServer * const server = WServer::instance();
  if( !server || session_id.empty() )
    return false;
  
  // If the session ends before `fcn` gets run, the promise is destroyed without having been set
  auto done = std::make_shared<std::promise<void>>();
  std::future<void> result = done->get_future();
  
  // A delayed schedule() rather than post(), as Wt runs posts, of all sessions, one after the other, and `fcn` may
  //  take a while (e.g., to open a file).
  server->schedule( std::chrono::milliseconds(1), session_id, [fcn, done = std::move(done)](){
    try
    {
      InterSpecApp * const app = dynamic_cast<InterSpecApp *>( WApplication::instance() );
      if( !app )
        throw std::runtime_error( "Not an InterSpec session" );
      
      fcn( app );
      app->triggerUpdate();
      done->set_value();
    }catch( ... )
    {
      done->set_exception( std::current_exception() );
    }
  } );
  
  try
  {
    result.get();
  }catch( std::future_error & )
  {
    return false;
  }
  
  return true;
}//bool runInSession(...)


bool InterSpecApp::userOpenFromFileSystem( const std::string &path )
{
  if( !m_viewer )
    return false;
  return m_viewer->userOpenFileFromFilesystem( path );
}//bool userOpenFromFileSystem(...)


std::vector<std::string> InterSpecApp::filesForBatchTool( const std::vector<std::string> &files_and_urls )
{
  vector<string> spectra;
  
#if( USE_BATCH_GUI_TOOLS )
  // Names of other files InterSpec opens, or gets asked to, that `SpecUtils::likely_not_spec_file(...)` doesnt know
  const char * const other_endings[] = {
    ".ispkg", ".json", ".calp", ".act.shield.xml", "_releff.xml",
    "drf.xml", "drfinfo.csv", "efficiency.csv", ".tsv", ".ecc", ".gis", ".par", ".outx", ".savx", ".detx",
    ".svg", ".heic", ".7z", ".rar", ".tar"
  };
  
  for( const string &path : files_and_urls )
  {
    // ".lis" is taken to not be a spectrum file, but we do open ORTEC list mode files
    bool is_other = !SpecUtils::is_file( path )
                    || (SpecUtils::likely_not_spec_file( path ) && !SpecUtils::iends_with( path, ".lis" ));
    for( const char * const ending : other_endings )
      is_other = (is_other || SpecUtils::iends_with( path, ending ));
    
    if( !is_other )
      spectra.push_back( path );
  }//for( const string &path : files_and_urls )
  
  if( spectra.size() < 4 )
    spectra.clear();
#endif //USE_BATCH_GUI_TOOLS
  
  return spectra;
}//std::vector<std::string> filesForBatchTool(...)


int InterSpecApp::userOpenAllAtOnce( const std::vector<std::string> &files_and_urls )
{
  if( !m_viewer )
    return 0;
  
  const vector<string> batch_files = filesForBatchTool( files_and_urls );
  int num_opened = static_cast<int>( batch_files.size() );
  
  for( const string &to_open : files_and_urls )
  {
    if( std::find( begin(batch_files), end(batch_files), to_open ) != end(batch_files) )
      continue;
    
    const bool is_url = (SpecUtils::istarts_with( to_open, "interspec:" ) || SpecUtils::istarts_with( to_open, "raddata:" ));
    if( is_url ? handleAppUrl( to_open ) : userOpenFromFileSystem( to_open ) )
      num_opened += 1;
    else
      cerr << "InterSpec failed to open " << (is_url ? "app-url" : "file") << ": '" << to_open << "'" << endl;
  }//for( const string &to_open : files_and_urls )
  
#if( USE_BATCH_GUI_TOOLS )
  // Last, as the others may open modal windows (e.g., to select a file from a ZIP), and only the one opened last reacts
  m_viewer->fileManager()->batchDragNDrop()->addLocalFiles( batch_files );
#endif
  
  return num_opened;
}//int userOpenAllAtOnce(...)


void InterSpecApp::saveStateOfSession( const std::string &externalToken )
{
  WServer * const server = WServer::instance();
  if( !server || externalToken.empty() )
    return;
  
  server->postAll( [externalToken](){
    InterSpecApp * const app = dynamic_cast<InterSpecApp *>( WApplication::instance() );
    if( app && (app->m_externalToken == externalToken) )
      app->prepareForEndOfSession();
  } );
}//void saveStateOfSession( const std::string &externalToken )

#endif //#if( !BUILD_FOR_WEB_DEPLOYMENT )

#if( defined(WIN32) && BUILD_AS_ELECTRON_APP )
  //When users drag files from Outlook on windows into the app
  //  you can call the following functions
void InterSpecApp::dragEventWithFileContentsStarted()
{
  m_viewer->dragEventWithFileContentsStarted();
}

void InterSpecApp::dragEventWithFileContentsFinished()
{
  m_viewer->dragEventWithFileContentsFinished();
}
#endif



#if( BUILD_AS_OSX_APP || IOS || BUILD_AS_ELECTRON_APP || BUILD_AS_WX_WIDGETS_APP )
void InterSpecApp::osThemeChange( std::string name )
{
  auto server = WServer::instance();
  if( !server )
    return;
  
  server->postAll( [name](){
    auto app = dynamic_cast<InterSpecApp *>(wApp);
    if( !app )
      return;  //probably shouldnt ever happen
    app->m_viewer->osThemeChange(name);
    app->triggerUpdate();
  } );
}//osThemeChange(...)
#endif


Wt::JSignal<unsigned int> &InterSpecApp::hotkeySignal()
{
  return m_hotkeySignal;
}

#if( IOS )
void InterSpecApp::setSafeAreaInsets( const int orientation, const float top,
                       const float right, const float bottom,
                       const float left )
{
  m_orientation = static_cast<DeviceOrientation>( orientation );
  m_safeAreas[0] = top;
  m_safeAreas[1] = right;
  m_safeAreas[2] = bottom;
  m_safeAreas[3] = left;
  
  //ToDo: see if triggering a resize event is ever necessary
  //  doJavaScript( javaScriptClass() + ".TriggerResizeEvent();" );
  
  // Note that CSS takes care of insets, mostly by detecting the LandscapeLeft, LandscapeRight,
  //  and Portrait CSS classes, which are set by the `DoOrientationChange` javascript function
  
  Wt::log("debug") << "Set safe area insets: orientation=" << orientation
       << ", safeAreas={" << top << ", " << right << ", "
       << bottom << ", " << left << "}";
}//setSafeAreaInsets(...)

void InterSpecApp::getSafeAreaInsets( InterSpecApp::DeviceOrientation &orientation,
                                      float &top, float &right, float &bottom, float &left )
{
  orientation = m_orientation;
  top = m_safeAreas[0];
  right = m_safeAreas[1];
  bottom = m_safeAreas[2];
  left = m_safeAreas[3];
}//getSafeAreaInsets(...)
#endif

void InterSpecApp::notify( const Wt::WEvent& event )
{
  // Coalesce every undo/redo step generated during this event loop (event handling AND the
  //  subsequent render pass) into a single combined step.  Declared outside the unit-test guard so it
  //  applies in both build configurations; flushes on scope exit, even if an exception is caught below.
  UndoRedoManager::EventLoopSentry undo_event_sentry;

#if( !BUILD_AS_UNIT_TEST_SUITE )
  try
  {
#endif
    const bool userEvent = (event.eventType() == Wt::EventType::User);
    if( userEvent )
    {
      const auto thistime = std::chrono::steady_clock::now();
      const auto duration = thistime - m_lastAccessTime;
      if( duration < std::chrono::seconds(60) )
      {
        m_activeTimeInSession += duration;
        m_activeTimeSinceDbUpdate += duration;
      }
      m_lastAccessTime = thistime;
      
      // We will update the use-stats of the database occasionally, so we dont have to rely
      // on the destructor to do it, which may not get called if the OS or user kills the app
      // In debug-build, looks to only take 30 to 100 micro-seconds to make the post
      if( m_activeTimeSinceDbUpdate > std::chrono::seconds(30) )
      {
        WServer::instance()->schedule( std::chrono::milliseconds(100), sessionId(), [this](){
          WApplication::UpdateLock lock( this );
          if( lock )
            updateUsageTimeToDb();
        } );
      }//if( m_activeTimeSinceDbUpdate > std::chrono::seconds(60) )
    }//if( userEvent )

     WApplication::notify( event );
#if( !BUILD_AS_UNIT_TEST_SUITE )
  }catch( std::exception &e )
  {
    string msg = "There was an unexpected error, application state may be suspect: ";
    msg += e.what();
    svlog( msg, WarningWidget::WarningMsgHigh );

    char message[512];
    snprintf( message, sizeof(message), "Uncaught exception in event loop: '%s'.", e.what() );
    Wt::log("error") << message;

#if( PERFORM_DEVELOPER_CHECKS )
    log_developer_error( __func__, message );
#endif
  }//try/catch
#endif //#if( !BUILD_AS_UNIT_TEST_SUITE )

  // If this event tore down the InterSpec/UndoRedoManager (e.g. "Clear Session..." -> setupWidgets),
  //  the manager `undo_event_sentry` incremented no longer exists; invalidate the sentry so its
  //  destructor doesnt try to decrement the freshly created manager.  \sa setupWidgets
  if( m_invalidate_undo_sentry )
  {
    undo_event_sentry.invalidate();
    m_invalidate_undo_sentry = false;
  }
}//void notify( const Wt::WEvent& event )


void InterSpecApp::unload()
{
  Wt::log("info") << "Received unload from " << sessionId() << ".";
  WApplication::unload();
}//void unload()


void InterSpecApp::updateUsageTimeToDb()
{
  if( m_activeTimeSinceDbUpdate > std::chrono::seconds(0) )
  {
    try
    {
      std::shared_ptr<DataBaseUtils::DbSession> sql = m_viewer->sql();
      
      {//Begin db transaction
        DataBaseUtils::DbTransaction transaction( *sql );
        
        // Other sessions may have added to the session - we'll reread from the DB
        m_viewer->reReadUserInfoFromDb();
        m_viewer->user().modify()->addUsageTimeDuration( m_activeTimeSinceDbUpdate );
        
        transaction.commit();
      }//End db transaction
      
      m_activeTimeSinceDbUpdate = std::chrono::seconds(0);
    }catch( std::exception &e )
    {
      Wt::log("error") << "InterSpecApp::updateUsageTimeToDb() caught: " << e.what();
    }//try / catch
  }//if( m_activeTimeSinceDbUpdate > std::chrono::seconds(0) )
}//void updateUsageTimeToDb()


void InterSpecApp::prepareForEndOfSession()
{
  if( !m_viewer || !m_viewer->user() )
    return;

#if( BUILD_AS_UNIT_TEST_SUITE )
  return;
#endif
  
  updateUsageTimeToDb();
  
  const chrono::milliseconds nmilli = chrono::duration_cast<chrono::milliseconds>(m_activeTimeInSession);
  Wt::log("info") << "At session end, actively used for " << nmilli.count() << " ms for user "
  << m_viewer->user()->userName();
  
#if( USE_DB_TO_STORE_SPECTRA )
  static_assert( !BUILD_AS_MCP_HTTP_SERVER, "An MCP agent session's spectra belong to its client, and are not kept" );

  try
  {
    // Neither of these functions should throw, but jic
    m_viewer->saveStateAtForegroundChange( false );
    m_viewer->saveStateForEndOfSession();
  }catch( std::exception &e )
  {
    Wt::log("error") << "InterSpecApp::prepareForEndOfSession() caught: " << e.what();
  }//try / catch
#endif //#if( USE_DB_TO_STORE_SPECTRA )
  
  Wt::log("debug") << "Have prepared for end of session " << sessionId() << ".";
}//void InterSpecApp::prepareForEndOfSession()


#if( WT_VERSION>=0x3030400 )
void InterSpecApp::handleJavaScriptError( const std::string &errorText )
{
  const string js_err_msg = WString("There was a javascript error: {1}")
    .arg(errorText)
    .jsStringLiteral();
  doJavaScript( "console.error(" + js_err_msg + ");", false );

#if(  BUILD_AS_WX_WIDGETS_APP )
  // It doesnt look like we can call wxWidgets here via JS, so we will call into wxWidgets event loop
  if( isPrimaryWindowInstance() )
  {
    std::function<void(std::string, std::string)> handler;
    
    {//begin lock on ns_js_err_handler_mutex
      std::lock_guard<std::mutex> lock( ns_js_err_handler_mutex );
      handler = ns_js_err_handler;
    }//end lock on ns_js_err_handler_mutex

    if( handler )
      handler( errorText, m_externalToken );
  }
#else
  
#endif
  
  // Default WApplication implementation logs error, and then calls WApplication:quit()
  WApplication::handleJavaScriptError( errorText );
  
#if( !BUILD_FOR_WEB_DEPLOYMENT )
  // TODO: Allow re-loading of the window - would require implementing each target (exWindow, Electron, etc), and improving error messaging
  //if( !m_externalToken.empty() )
  //  InterSpecServer::set_session_reload_allow( m_externalToken.c_str() );
#endif //#if( !BUILD_FOR_WEB_DEPLOYMENT )
}//void handleJavaScriptError( const std::string &errorText )
#endif //#if( WT_VERSION>=0x3030400 )

void InterSpecApp::clearSession()
{
  // Just in case there are any modal dialogs showing - the cover thing can be a little sticky
  doJavaScript( "document.querySelectorAll('.Wt-dialogcover').forEach(function(e){e.style.display='none';});" );
  
#if( USE_DB_TO_STORE_SPECTRA )
  try
  {
    m_viewer->saveStateAtForegroundChange( false ); // shouldnt throw, but jic
  }catch( std::exception &e )
  {
    Wt::log("error") << "InterSpecApp::clearSession() caught: " << e.what();
  }//try / catch
#endif //#if( USE_DB_TO_STORE_SPECTRA )
  
#if( BUILD_AS_ELECTRON_APP )
  // As a workaround setup a function ElectronUtils::requestNewCleanSession() that
  //  sends websocket message to node land to clear menus, and load a new session
  //  but with argument "restore=no"
  if( InterSpecApp::isPrimaryWindowInstance() )
  {
    if( !ElectronUtils::requestNewCleanSession() )
    {
      passMessage( "There was an error requesting a new session - sorry.",
                   WarningWidget::WarningMsgHigh );
    }
  }else
  {
    setupWidgets( false );
  }
#else
  setupWidgets( false );
#endif
  
  // Set it so drag-n-drop of file will only allow loading foreground again,
  //  until you load a foreground (the previous set value wont have been updated
  //  when we do the reset).
  doJavaScript( "window._IS.HasForeground = 0;" );
}//void clearSession()


void InterSpecApp::miscSignalHandler( const std::string &signal )
{
  if( signal == "clearSession" )
  {
    clearSession();
    return;
  }//if( signal == "clearSession" )

  if( signal == "gainMatchAccept" )
  {
    if( m_viewer )
      m_viewer->acceptDetectorGainMatchSuggestion();
    return;
  }//if( signal == "gainMatchAccept" )

  if( signal == "gainMatchOpen" )
  {
    if( m_viewer )
      m_viewer->showDetectorGainMatchTool();
    return;
  }//if( signal == "gainMatchOpen" )

  if( SpecUtils::istarts_with( signal, "showRiidAna" ) )
  {
    SpecUtils::SpectrumType type = SpecUtils::SpectrumType::Foreground;
    if( SpecUtils::icontains(signal, "background") )  //SpecUtils::descriptionText(SpecUtils::SpectrumType::Background)
      type = SpecUtils::SpectrumType::Background;
    else if( SpecUtils::icontains(signal, "secondary") )  //SpecUtils::descriptionText(SpecUtils::SpectrumType::SecondForeground)
      type = SpecUtils::SpectrumType::SecondForeground;
    
    m_viewer->showRiidResults( type );
    return;
  }
  
#if( USE_GOOGLE_MAP || USE_LEAFLET_MAP )
  if( SpecUtils::istarts_with( signal, "showMap-" ) )
  {
    SpecUtils::SpectrumType type = SpecUtils::SpectrumType::Foreground;
    if( SpecUtils::icontains(signal, "background") )
      type = SpecUtils::SpectrumType::Background;
    else if( SpecUtils::icontains(signal, "secondary") )
      type = SpecUtils::SpectrumType::SecondForeground;
    
#if( USE_GOOGLE_MAP )
    m_viewer->createMapWindow( type );
#else
    m_viewer->createMapWindow( type, false );
#endif
    return;
  }//if( SpecUtils::istarts_with( signal, "showMap-" ) )
#endif //#if( USE_GOOGLE_MAP || USE_LEAFLET_MAP )
 
  if( SpecUtils::istarts_with( signal, "showMsg-" ) )
  {
    string msg = signal.substr(8);
    WarningWidget::WarningMsgLevel level = WarningWidget::WarningMsgLevel::WarningMsgInfo;
  
    if( SpecUtils::istarts_with( msg, "info-" ) )
    {
      msg = msg.substr(5);
      level = WarningWidget::WarningMsgLevel::WarningMsgInfo;
    }else if( SpecUtils::istarts_with( msg, "error-" ) )
    {
      msg = msg.substr(6);
      level = WarningWidget::WarningMsgLevel::WarningMsgHigh;
    }
    
    passMessage( msg, level );
    return;
  }//if( SpecUtils::istarts_with( signal, "showMsg-" ) )
  
#if( USE_REMOTE_RID )
  if( signal == "openRemoteRidTool" )
  {
    RemoteRid::handleOpeningRemoteRidTool(m_viewer);
    return;
  }//if( signal == "openRemoteRidTool" )
  
  if( signal == "disableRemoteRid" )
  {
    RemoteRid::disableAutoRemoteRid(m_viewer);
    return;
  }//if( signal == "disableRemoteRid" )
  
  
  if( SpecUtils::istarts_with( signal, "showRemoteRidRefLines-" ) )
  {
    RemoteRid::handleShowingRemoteRidRefLines(m_viewer,signal);
    return;
  }//if( signal == "showRemoteRidRefLines-" )
#endif
  
#if( USE_DB_TO_STORE_SPECTRA )
  if( SpecUtils::istarts_with( signal, "loadAutoSavedState-" ) )
  {
    // From the notification posted by `InterSpec::notifyOfAutoSavedWork(...)`
    try
    {
      const string prefix = "loadAutoSavedState-";
      const long long int stateId = std::stoll( signal.substr( prefix.size() ) );
      if( m_viewer )
        m_viewer->loadNewestAutoSavedWork( stateId );
    }catch( std::exception &e )
    {
      Wt::log("error") << "Invalid loadAutoSavedState signal '" << signal << "': " << e.what();
    }//try / catch
    
    return;
  }//if( SpecUtils::istarts_with( signal, "loadAutoSavedState-" ) )
#endif
  
  if( SpecUtils::istarts_with( signal, "showMultimedia-" ) )
  {
    SpecUtils::SpectrumType type = SpecUtils::SpectrumType::Foreground;
    if( SpecUtils::icontains(signal, "background") )  //SpecUtils::descriptionText(SpecUtils::SpectrumType::Background)
      type = SpecUtils::SpectrumType::Background;
    else if( SpecUtils::icontains(signal, "secondary") )  //SpecUtils::descriptionText(SpecUtils::SpectrumType::SecondForeground)
      type = SpecUtils::SpectrumType::SecondForeground;
    
    m_viewer->showMultimedia( type );
    
    return;
  }//if( SpecUtils::istarts_with( signal, "showMultimedia" ) )


  if( SpecUtils::istarts_with( signal, "peakCsvCopy-" ) )
  {
    string msg = signal.substr(12);
    WarningWidget::WarningMsgLevel level = WarningWidget::WarningMsgLevel::WarningMsgInfo;

    if( SpecUtils::istarts_with( msg, "success-" ) )
    {
      msg = msg.substr(8);
      level = WarningWidget::WarningMsgLevel::WarningMsgInfo;
    }else if( SpecUtils::istarts_with( msg, "error-" ) )
    {
      msg = msg.substr(6);
      level = WarningWidget::WarningMsgLevel::WarningMsgHigh;
    }

    passMessage( msg, level );
    return;
  }//if( SpecUtils::istarts_with( signal, "showMultimedia" ) )


  if( signal == "fitSrcUndo" )
  {
    UndoRedoManager *urm = UndoRedoManager::instance();
    if( urm && urm->canUndo() )
      urm->executeUndo();
    return;
  }//if( signal == "fitSrcUndo" )


  if( signal == "fitSrcNoAutoAccept" )
  {
    if( m_viewer )
    {
      m_viewer->useMessageResourceBundle( "FitPeaksForNuclidesGui" );
      try
      {
        UserPreferences::setPreferenceValue<bool>( "AutoAcceptFitSourcesPeaks", false, m_viewer );
        passMessage( Wt::WString::tr("fpn-noautoaccept-confirm"), WarningWidget::WarningMsgInfo );
      }catch( const std::exception & )
      {
      }
    }
    return;
  }//if( signal == "fitSrcNoAutoAccept" )


  // shouldnt ever make it here..
  const string errmsg = "InterSpecApp::miscSignalHandler: unhandled signal '" + signal + "'";
  passMessage( errmsg, WarningWidget::WarningMsgHigh );
#if( PERFORM_DEVELOPER_CHECKS )
  log_developer_error( __func__, errmsg.c_str() );
#endif
  Wt::log("error") << errmsg;
}//void miscSignalHandler( const std::string &signal )


bool InterSpecApp::handleAppUrl( const std::string &url )
{
  try
  {
    m_viewer->handleAppUrl( url );
  }catch( std::exception &e )
  {
    passMessage( WString::tr("app-deep-link-error").arg(e.what()), WarningWidget::WarningMsgHigh );
    cerr << "InterSpecApp::handleAppUrl: invalid URL: " << e.what() << endl;
    wApp->log( "error" ) << "InterSpecApp::handleAppUrl: invalid URL: " << e.what();
    
    return false;
  }// try / catch to process the URL
  
  return true;
}//bool handleAppUrl( std::string url )


void InterSpecApp::useMessageResourceBundle( const std::string &name )
{
  // Get filesystem path to the 'InterSpec_resources' directory.
  //  Properly, WApplication::docRoot() points to the directory that contains 'InterSpec_resources',
  //  but we currently have WServer::appRoot() to point to the same directory, so we will
  //  use appRoot(), so we can access it outside of a user session.
  const string root = WServer::instance()->appRoot();
  string resource_dir = SpecUtils::append_path( root, "InterSpec_resources" );
  resource_dir = SpecUtils::append_path( resource_dir, "app_text" );
  const string resource_base = SpecUtils::append_path( resource_dir, name );
  
  WMessageResourceBundle &bundle = WApplication::messageResourceBundle();
  
  // WMessageResourceBundle checks if this resource base path has been loaded, and
  //  if it has, it wont be loaded a second time
  const bool loadInMemory = true;
  bundle.use( resource_base, loadInMemory );
}//bool useMessageResourceBundle( const std::string &name )


const set<string> &InterSpecApp::languagesAvailable()
{
  WServer *server = WServer::instance();
  
  static bool s_have_inited = false;
  static set<string> s_languages;
  static std::mutex s_languages_mutex;
  
  std::lock_guard<std::mutex> lock( s_languages_mutex );
  
  if( s_have_inited )
    return s_languages;
  
  assert( server );
  if( !server )
    return s_languages;
  
  s_have_inited = true;
  
  // Get filesystem path to the 'InterSpec_resources' directory.
  //  Properly, WApplication::docRoot() points to the directory that contains 'InterSpec_resources',
  //  but we currently have WServer::appRoot() to point to the same directory, so we will
  //  use appRoot(), so we can access it outside of a user session.
  const string root = server->appRoot();
  string resource_dir = SpecUtils::append_path( root, "InterSpec_resources" );
  resource_dir = SpecUtils::append_path( resource_dir, "app_text" );
  
  //  We will look for the languages available, by using the group from:
  //      "InterSpec_resources/app_text/InterSpec_(.+).xml"
  
  auto matcher = []( const std::string &filename, void *userdata ) -> bool {
    const string name = SpecUtils::filename(filename);
    return SpecUtils::starts_with(name, "InterSpec_") && SpecUtils::iends_with(name, ".xml");
  };

  const vector<string> files = SpecUtils::ls_files_in_directory( resource_dir, matcher, nullptr );

  s_languages.insert( "en" );
  
  for( const string &filename : files )
  {
    string name = SpecUtils::filename(filename);
    
    assert( SpecUtils::starts_with(name, "InterSpec_") );
    assert( SpecUtils::iends_with(name, ".xml") );
    
    if( SpecUtils::starts_with(name, "InterSpec_")
       && SpecUtils::iends_with(name, ".xml") )
    {
      name = name.substr( 10 );
      assert( name.size() >= 4 );
      if( name.size() >= 4 )
        name = name.substr( 0, name.size() - 4 );
      if( !name.empty() )
        s_languages.insert( name );
    }//
  }//for( string name : files )
  
  return s_languages;
}//vector<string> languagesAvailable();


void InterSpecApp::setGlobalCssRule( const std::string &rulename,
                                     const std::string &selector,
                                     const std::string &declarations )
{
  WCssStyleSheet &style = styleSheet();

  // Remove old rule if it exists
  if( m_globalD3SpectrumCssRules.count(rulename) )
  {
    style.removeRule( m_globalD3SpectrumCssRules[rulename] );
    m_globalD3SpectrumCssRules.erase( rulename );
  }

  // Add new rule
  m_globalD3SpectrumCssRules[rulename] = style.addRule( selector, declarations, rulename );
}//void setGlobalCssRule(...)


bool InterSpecApp::removeGlobalCssRule( const std::string &rulename )
{
  if( !m_globalD3SpectrumCssRules.count(rulename) )
    return false;

  WCssStyleSheet &style = styleSheet();
  style.removeRule( m_globalD3SpectrumCssRules[rulename] );
  m_globalD3SpectrumCssRules.erase( rulename );

  return true;
}//bool removeGlobalCssRule(...)


std::vector<std::unique_ptr<Wt::WWidget>> &InterSpecApp::widgetsToDestroy()
{
  return m_widgetsToDestroy;
}//widgetsToDestroy()


#if( USING_ELECTRON_NATIVE_MENU )
void InterSpecApp::registerElectronMenuItem( const std::string &id, PopupDivMenuItem *item )
{
  assert( item && !id.empty() );
  if( item && !id.empty() )
    m_electronMenuItems[id] = item;
}//void registerElectronMenuItem(...)


void InterSpecApp::unregisterElectronMenuItem( const std::string &id )
{
  m_electronMenuItems.erase( id );
}//void unregisterElectronMenuItem(...)


PopupDivMenuItem *InterSpecApp::electronMenuItem( const std::string &id ) const
{
  const auto pos = m_electronMenuItems.find( id );
  return (pos == std::end(m_electronMenuItems)) ? nullptr : pos->second;
}//PopupDivMenuItem *electronMenuItem(...)
#endif //USING_ELECTRON_NATIVE_MENU


void InterSpecApp::finalize()
{
  prepareForEndOfSession();
  
#if( !BUILD_AS_UNIT_TEST_SUITE )
  if( m_viewer && m_viewer->user() )
    Wt::log("info") << "Have finalized session " << sessionId() << " for user "
         << m_viewer->user()->userName();
#endif
}//void InterSpecApp::finalize()


void InterSpecApp::svlog( const WString& message, int priority )
{
  if( m_viewer )
    m_viewer->logMessage( message, priority );
}//void svlog(WString&, int)


void InterSpecApp::svlog( const char *message, int priority )
{
  svlog( Wt::WString::fromUTF8(message), priority );
}

void InterSpecApp::svlog( const std::string& message, int priority )
{
  svlog( Wt::WString::fromUTF8(message), priority );
}


bool InterSpecApp::isMobile() const
{
#if( IOS || ANDROID )
  return true;
#endif

  // Honor URL-param overrides so forcing phone/tablet also implies mobile.
  {
    const Http::ParameterMap &parmap = environment().getParameterMap();
    Http::ParameterMap::const_iterator iter = parmap.find( "isphone" );
    if( (iter != parmap.end()) && iter->second.size() && (iter->second[0] == "1") )
      return true;
    iter = parmap.find( "istablet" );
    if( (iter != parmap.end()) && iter->second.size() && (iter->second[0] == "1") )
      return true;
  }

  const WEnvironment &env = environment();
  const bool isMob = (   env.agentIsMobileWebKit()
                      || env.agentIsIEMobile()
                      || env.agentIsMobileWebKit()
                      || env.agent()==Wt::UserAgent::MobileWebKitiPhone
                      || env.agent()==Wt::UserAgent::MobileWebKitAndroid
                      || env.agent()==Wt::UserAgent::MobileWebKit
                      || env.userAgent().find("Opera Mobi") != std::string::npos
                      || env.userAgent().find("Android") != std::string::npos
                      || env.userAgent().find("RIM ") != std::string::npos
                      || env.userAgent().find("iPad") != std::string::npos
                      || env.userAgent().find("iPhone") != std::string::npos
                      || env.userAgent().find("iPod") != std::string::npos
                      || env.userAgent().find("Mobile") != std::string::npos
                      );
  return isMob;
}//bool isMobile() const

bool InterSpecApp::isAndroid() const
{
#if( ANDROID )
  return true;
#elif( BUILD_AS_ELECTRON_APP || IOS || BUILD_AS_OSX_APP || BUILD_AS_WX_WIDGETS_APP )
  return false;
#endif
  
  const WEnvironment &env = environment();
  const bool isDroid = ( env.agent()==Wt::UserAgent::MobileWebKitAndroid
                      || env.userAgent().find("Android") != std::string::npos
                      || env.userAgent().find("RIM ") != std::string::npos
                      );
  return isDroid;
}


bool InterSpecApp::isWindows() const
{
#if( ANDROID || IOS || BUILD_AS_OSX_APP )
  return false;
#elif( defined(_WIN32) && (BUILD_AS_ELECTRON_APP || BUILD_AS_WX_WIDGETS_APP) )
  // A packaged Windows build only ever serves the machine it runs on.
  return true;
#else

  // For browser, local-server and web-deployment clients the compiling host is not the client, so
  //  sniff the user agent - the same approach GammaCountDialog uses to pick its modifier-key label.
  const string &agent = environment().userAgent();

  return ( SpecUtils::icontains( agent, "windows" )
          || SpecUtils::icontains( agent, "win64" )
          || SpecUtils::icontains( agent, "wow64" ) );
#endif
}//bool InterSpecApp::isWindows() const


bool InterSpecApp::isPhone() const
{
  const WEnvironment &env = environment();

  // Allow forcing phone mode via URL param on any build (useful for testing the mobile layout
  // from a desktop browser). Forcing tablet should also propagate through isMobile() below.
  const Http::ParameterMap &parmap = environment().getParameterMap();
  const Http::ParameterMap::const_iterator iter = parmap.find( "isphone" );
  if( (iter != parmap.end()) && iter->second.size() && (iter->second[0] == "1") )
    return true;

  return ( env.userAgent().find("iPhone") != std::string::npos
           || env.userAgent().find("iPod") != std::string::npos
           || (env.userAgent().find("Android") != std::string::npos
               && env.userAgent().find("Mobile") != std::string::npos)
           || env.userAgent().find("RIM ") != std::string::npos);
}//bool InterSpecApp::isPhone()


bool InterSpecApp::isTablet() const
{
  const WEnvironment &env = environment();

  const Http::ParameterMap &parmap = environment().getParameterMap();
  const Http::ParameterMap::const_iterator iter = parmap.find( "istablet" );
  if( (iter != parmap.end()) && iter->second.size() && (iter->second[0] == "1") )
    return true;
  
  const string &agent = env.userAgent();
    
  return (agent.find("iPad") != string::npos
            || (agent.find("Android") != string::npos
                && agent.find("Mobile") == string::npos)
            );
}//bool isTablet() const


#if( BUILD_AS_ELECTRON_APP || BUILD_AS_OSX_APP || ANDROID  || BUILD_AS_WX_WIDGETS_APP )
void InterSpecApp::loadSuccesfullCallback()
{
  Wt::log("debug") << "Succesfully loaded session.";

  m_sucessfullyLoadedSignal.reset();
  
  if( InterSpecApp::isPrimaryWindowInstance() )
  {
#if( BUILD_AS_ELECTRON_APP )
    // Sends "SessionFinishedLoading" to main.js; note this must only be sent once - a duplicate
    //  gets delivered while node is already tearing the session down, and main.js then has no
    //  window to match it to.
    ElectronUtils::notifyNodeJsOfNewSessionLoad();
#elif( BUILD_AS_OSX_APP )
    macOsUtils::sessionSuccessfullyLoaded();
#elif( ANDROID )
#warning "Need to implement notifying for parent process for Android"
#elif( BUILD_AS_WX_WIDGETS_APP )
    doJavaScript("window.wx.postMessage('SessionFinishedLoading');");
#else
    static_assert( 0, "Something messed up with pre-processor setup" );
#endif
  }//if( InterSpecApp::isPrimaryWindowInstance() )
}//void loadSuccesfullCallback()
#endif
