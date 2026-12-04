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
#include <random>
#include <numeric>

#include "wx/fileconf.h"
#include "wx/artprov.h"
#include "wx/cmdline.h"
#include "wx/snglinst.h"
#include "wx/notifmsg.h"
#include "wx/settings.h"
#include <wx/sizer.h>
#include "wx/webview.h"
#include <wx/utils.h>
#include <wx/msgdlg.h>

#include "wx/numdlg.h"
#include "wx/infobar.h"
#include "wx/fs_arc.h"
#include "wx/fs_mem.h"
#include "wx/stdpaths.h"
#include "wx/uri.h"
#include "wx/url.h"
#include "wx/filedlg.h"
#include "wx/wfstream.h"

#if( defined(__WXGTK__) )
#include <gtk/gtk.h>
#endif

#ifdef _WIN32
//#include <wx/mimetype.h>
#include "wx/msw/registry.h"

#if wxUSE_WEBVIEW_EDGE
#include "wx/msw/webview_edge.h"
//#include <WebView2.h> // causes some compilation errors (also copying this file into include path was a manual step in buildng wxWidgets)
#else
#error "Must use Edge web-view for compiling on windows"
#endif
#endif

#include "SpecUtils/StringAlgo.h"
#include "SpecUtils/Filesystem.h"

#include "InterSpec/InterSpecServer.h"

#include "InterSpecWxApp.h"
#include "InterSpecWebFrame.h"

 
namespace
{
#if( defined(__WXGTK__) )
  /** Whether the window is on an X11 display (else Wayland); avoids <gdk/gdkx.h>, whose X11 macros
   (None, Status, Bool, ...) clash with other code. */
  bool is_x11_window( GtkWidget *widget )
  {
    GdkDisplay * const display = widget ? gtk_widget_get_display( widget ) : gdk_display_get_default();
    return display && (g_strcmp0( G_OBJECT_TYPE_NAME( display ), "GdkX11Display" ) == 0);
  }


  /** Hands a move of the window, following the pointer, to the window manager - the only way to
   move a window on Wayland, and on X11 it gets the window manager's snapping/tiling too.

   Called when the HTML title bar is dragged; does nothing if the left button is no longer down (the
   message from the page is asynchronous, and X11 window managers would otherwise keep moving the
   window until the next click).
   */
  void begin_window_move( GtkWidget *widget )
  {
    GdkWindow * const gdk_win = widget ? gtk_widget_get_window( widget ) : nullptr;
    GdkSeat * const seat = gdk_win ? gdk_display_get_default_seat( gdk_window_get_display( gdk_win ) ) : nullptr;
    GdkDevice * const pointer = seat ? gdk_seat_get_pointer( seat ) : nullptr;
    if( !pointer )
      return;

    GdkModifierType mask = static_cast<GdkModifierType>( 0 );
    gdk_window_get_device_position( gdk_win, pointer, nullptr, nullptr, &mask );
    if( !(mask & GDK_BUTTON1_MASK) )
    {
      wxLogMessage( "Not starting window move: button no longer down" );
      return;
    }

    // Root coordinates are only used on X11; Wayland uses the serial of the button press.
    gint root_x = 0, root_y = 0;
    gdk_device_get_position( pointer, nullptr, &root_x, &root_y );

    gtk_window_begin_move_drag( GTK_WINDOW( widget ), 1, root_x, root_y, gtk_get_current_event_time() );
  }//void begin_window_move( GtkWidget *widget )


  void maximize_after_first_paint( GdkFrameClock *clock, GtkWidget *widget )
  {
    g_signal_handlers_disconnect_by_func( clock, reinterpret_cast<gpointer>( &maximize_after_first_paint ), widget );
    gtk_window_maximize( GTK_WINDOW( widget ) );
  }


  void maximize_on_first_map( GtkWidget *widget, gpointer )
  {
    g_signal_handlers_disconnect_by_func( widget, reinterpret_cast<gpointer>( &maximize_on_first_map ), nullptr );

    // GDK commits each frame in its own "after-paint" handler, connected at realization, so ours
    //  runs once the first frame (at the normal size) has gone to the compositor.
    GdkWindow * const gdk_win = gtk_widget_get_window( widget );
    GdkFrameClock * const clock = gdk_win ? gdk_window_get_frame_clock( gdk_win ) : nullptr;
    if( clock ) //(connect_object: disconnected if the window goes away before its first frame)
      g_signal_connect_object( clock, "after-paint", G_CALLBACK( &maximize_after_first_paint ), widget, GConnectFlags(0) );
    else
      gtk_window_maximize( GTK_WINDOW( widget ) );
  }


  /** Maximizes a not-yet-shown window, once it has been drawn at its normal size.

   A Wayland compositor only learns a window's normal size from a frame drawn at that size; for a
   window maximized before then, some (e.g., labwc) un-maximize it to full-screen size.  On X11 the
   window manager knows the size from the X window, so maximizing right away is fine there.
   */
  void maximize_when_shown( GtkWidget *widget )
  {
    if( is_x11_window( widget ) )
      gtk_window_maximize( GTK_WINDOW( widget ) );
    else
      g_signal_connect( widget, "map", G_CALLBACK( &maximize_on_first_map ), nullptr );
  }
#endif //#if( defined(__WXGTK__) )


#ifdef _WIN32
  void check_url_association()
  {
    // We want to associate "interspec://" and "raddata://" URLs with the application; we'll
    //  do this through editing the registry.
    
    // For files, we would use the wxFileType, and wxMimeTypesManager classes, similar to:
    //wxFileTypeInfo fti("", app_path, "", "Gamma Radiation Spectrum File", "n42", "pcf");
    //fti.SetShortDesc("Spectrum file"));
    //wxFileType* ft = wxTheMimeTypesManager->Associate(fti);
    //ft->SetDefaultIcon(app_path, 1);
    //delete ft;

    // Only do this function the first time an application loads
    static bool s_already_called = false;
    if (s_already_called)
      return;
    s_already_called = true;

    //wxFileName exe_filename(wxStandardPaths::Get().GetExecutablePath());
    //wxString app_path(exe_filename.GetFullPath());
    const wxString app_path = wxStandardPaths::Get().GetExecutablePath();
    
    const wxString open_command = wxString::Format("\"%s\" \"%%1\"", app_path);

    /*
    {// begin play around with file extensions
    // Right now this all kinda-sorta-seems to do something, about right, but
    //  I'm not sure of the correctness, or if it messes up other 
    //  programs/user-preferences, or whatever, so not bringing out to the
    //  user at the moment, pending further looking into other ways to do
    //  this, better (maybe the solution is to just use an installer, and
    //  have a seperate portable distribution that includes a script or 
    //  something)
      wxMimeTypesManager manager;
      wxFileType* ft = manager.GetFileTypeFromExtension("n42");
      if (!ft)
      {
        wxLogMessage("Failed to get file type information from extension.");
      }else
      {
        wxString mimeType;
        ft->GetMimeType(&mimeType);
        const wxString open_cmd = ft->GetOpenCommand("MyFile.n42");
        wxLogMessage("Command for openeing files was: '%s', mimetype -> '%s'", open_cmd, mimeType);
        if( manager.Unassociate(ft) )
          wxLogMessage("Unassociated previous file type association");
        else
          wxLogMessage("Failed to unassociate previous file type association");

        delete ft;
        ft = nullptr;
      }
      
      wxFileTypeInfo type_info("application/x.gamma-spectrum");
      type_info.SetOpenCommand(open_command);
      type_info.SetShortDesc("N42");
      type_info.SetDescription("Gamma energy spectrum files");
      type_info.AddExtension("n42");
      type_info.AddExtension("cnf"); //"pcf", ...
      
      ft = manager.Associate(type_info);
      if (ft)
        wxLogMessage("Added file type association; command for opening files: '%s'", ft->GetOpenCommand("myfile.n42"));
      else
        wxLogMessage("Failed to add ");

      delete ft;
      ft = nullptr;
    }// end play around with file extensions
    */

    auto set_reg_keys = [=]( const std::string urlscheme ) {

      wxRegKey interspec_key(wxRegKey::HKCU, "SOFTWARE\\Classes\\" + urlscheme);
      if (!interspec_key.Exists() && !interspec_key.Create(true))
      {
        wxLogError("Failed to create InterSpec key - aboring");
        return;
      }

      wxString def_value, proto_value, command_value;
      interspec_key.QueryValue("", def_value); //Its okay if this fails

      if( (def_value != ("URL:" + urlscheme)) && !interspec_key.SetValue("", ("URL:" + urlscheme)) )
      {
        wxLogError("Failed to set Reg key default value - aborting");
        return;
      }

      if (!interspec_key.QueryValue("URL Protocol", proto_value) 
          && !interspec_key.SetValue("URL Protocol", "") )
      {
        wxLogError("Failed to set Reg key 'URL Protocol' value");
        return;
      }      
    
      wxRegKey command_key(wxRegKey::HKCU, "SOFTWARE\\Classes\\" + urlscheme + "\\shell\\open\\command");
      if (!command_key.Exists() && !command_key.Create(true))
      {
        wxLogMessage("Failed to create 'command' Reg key");
        return;
      }

      command_key.QueryValue("", command_value); //Its okay if this fails
    
      if (command_value == open_command)
      {
        wxLogMessage("No need to update registry URL command value");
        return;
      }
    
      if( !command_key.SetValue("", open_command) )
        wxLogMessage("Failed to update URL command Reg key def value");
      else
        wxLogMessage("Updated URL 'command' Reg key def value to '%s'", open_command);
    };//auto set_reg_keys = []( const string urlscheme ) 

    set_reg_keys( "interspec" );
    set_reg_keys( "raddata" );
  }//void check_url_association()
#endif
}//namespace


#if( defined(__WXGTK__) )
// The box styles add no buttons (we hide the native title bar), but without them wxGTK tells X11
//  window managers (Motif hints) that the window can't be maximized, minimized, or closed, which
//  GNOME/mutter and others enforce.
static const long ns_frame_style = wxRESIZE_BORDER | wxSYSTEM_MENU | wxMINIMIZE_BOX | wxMAXIMIZE_BOX | wxCLOSE_BOX;
#else
static const long ns_frame_style = wxRESIZE_BORDER | wxSYSTEM_MENU;
#endif

InterSpecWebFrame::InterSpecWebFrame(const wxString& input_url, const bool no_restore, const wxString& file_to_open) :
  wxFrame(NULL, wxID_ANY, "InterSpec", wxDefaultPosition, wxDefaultSize, ns_frame_style),
  m_url( input_url ),
  m_token( "" ),
  m_dragging_window( false ),
  m_mouse_down_pos( 0, 0 ),
  m_currently_maximized( false )
{
  // set the frame icon
  //SetIcon(wxICON(sample));
  
#if( defined(__WXGTK__) )
  // Our frame has no native title bar (the HTML one replaces it).  On Wayland wx gives such a frame
  //  a hidden GTK header bar, so GTK draws the resize borders and shadow itself (client-side
  //  decorations); do the same on X11, where window managers otherwise variously add a full native
  //  title bar (GNOME), or no resize border at all.  Must be done before the window is realized.
  GtkWindow * const gtk_window = GTK_WINDOW( GetHandle() );
  if( is_x11_window( GetHandle() ) && !gtk_window_get_titlebar( gtk_window )
     && !gtk_widget_get_realized( GetHandle() ) )
  {
    gtk_window_set_titlebar( gtk_window, gtk_header_bar_new() );
  }

  // GTK takes the window title from the header bar, whose title is empty, so window lists and
  //  task bars would show the program name ("interspec"); setting the title sets both.
  gtk_window_set_title( gtk_window, GetTitle().utf8_str() );
#endif

  m_token = generate_token();
    
  const int add_token_status = InterSpecServer::add_allowed_session_token(m_token.c_str(), InterSpecServer::SessionType::PrimaryAppInstance);
  assert(add_token_status == 0);

  if (!file_to_open.empty())
    InterSpecServer::set_file_to_open_on_load(m_token.c_str(), file_to_open.utf8_string());

  
  //SetTitle("InterSpec");
  EnableFullScreenView(); // Enable native fullscreen API on macOS

  wxBoxSizer* topsizer = new wxBoxSizer(wxVERTICAL);

#if wxUSE_WEBVIEW_EDGE
  // Check if a fixed version of edge is present in
  // $executable_path/edge_fixed and use it
  wxFileName edgeFixedDir(wxStandardPaths::Get().GetExecutablePath());
  edgeFixedDir.SetFullName("");
  edgeFixedDir.AppendDir("edge_fixed");
  if (edgeFixedDir.DirExists())
  {
    wxWebViewEdge::MSWSetBrowserExecutableDir(edgeFixedDir.GetFullPath());
    wxLogMessage("Using fixed edge version");
  }

  //void* wxWebViewEdge::GetNativeBackend() const
#endif
  
  
  // Create the webview
  m_browser = wxWebView::New();
  
  wxLogMessage( "URL: " + m_url );

  wxString app_url = m_url + "?apptoken=" + m_token;

  // There is a bug if we dont use WebSockets, when we DONT restore state, the UI freezes about half the time; doesnt seem to ever happen when we restore a state... I have no idea
  //wxLogMessage("Not restoring state for debug purposes" );
  //app_url += "&restore=no";

  if( no_restore )
    app_url += "&restore=no";

  // The user agent isnt terrible important for us, so we'll just use a default Chrome one on windows
  //  TODO: customize for macOS
  wxString user_agent = "Mozilla / 5.0 (Windows NT 10.0; Win64; x64) AppleWebKit / 537.36 (KHTML, like Gecko) Chrome / 106.0.0.0 Safari / 537.36";

#ifdef __VISUALC__
  // If the users computer is configured to use a proxy, or auto-detect a proxy, the initial load may
  //  take quite a while, especially if they arent on a proxy (I'm guessing for things to time out).  
  // However, all content is local, (the exception to this is the maps feature is used) 
  // so we never need a proxy, so we'll just not use one, by default - but let the user specify one in the 
  // InterSpec_app_settings.json file.
  // To achieve this, we'll hijack the user agent string, becuase in the wxWidgets source file webview_edge.cpp,
  // the user agent is set via:
  //   options->put_AdditionalBrowserArguments( wxString::Format("--user-agent=\"%s\"", m_customUserAgent).wc_str());
  // So we'll just hijack the quotes, since I dont see another way to set browser arguments.
  user_agent += "\"";

  // See https://learn.microsoft.com/en-us/deployedge/edge-learnmore-cmdline-options-proxy-settings#command-line-options-for-proxy-settings
  //  for documentation on specifying proxies

  //m_url will look something like "http://127.0.0.1:55793"
  //  wxString has no implicit conversion to std::string on MSVC, so convert explicitly.
  const std::string url = m_url.ToStdString();
  std::string bypassurl = url;
  if( SpecUtils::istarts_with( bypassurl, "http://" ) )
    bypassurl = bypassurl.substr( 7 );

  bypassurl = " --proxy-bypass-list=\"" + bypassurl 
    // We dont any of the following URLs, but throwing them in for the moment just to be really sure.
    + ";" + url
    + ";127.0.0.1:" + std::to_string( InterSpecWxApp::server_port() )
    + ";http://127.0.0.1:" + std::to_string( InterSpecWxApp::server_port() )
    + ";localhost;localhost:*;local;127.0.0.1:*;127.0.0.1;http://127.0.0.1;http://127.0.0.1:*"
    + "\"";

  user_agent += bypassurl;

  const std::string &proxy_config = InterSpecWxApp::proxy_config();
 
  if( proxy_config.empty() || SpecUtils::iequals_ascii( proxy_config, "none") )
  {
    user_agent += " --no-proxy-server";
    wxLogMessage( "Setting option --no-proxy-server" );
  }else if( SpecUtils::iequals_ascii( proxy_config, "direct" ) )
  {
    user_agent += " --proxy-server=\"direct://\"";
    wxLogMessage( "Setting option --proxy-server=\"direct://\"" );
  }else if( SpecUtils::iequals_ascii( proxy_config, "auto_detect" ) )
  {
    user_agent += " --proxy-auto-detect";
    wxLogMessage( "Setting option --proxy-auto-detect" );
  }else if( SpecUtils::iequals_ascii( proxy_config, "system" ) )
  {
    // From URL above: "The Microsoft Edge network stack uses the system
    //   network settings by default."
    wxLogMessage( "Setting option to use system proxy" );
  }else 
  {
    std::string rule = proxy_config;
    SpecUtils::ireplace_all( rule, "\"", "" );
    SpecUtils::ireplace_all( rule, "'", "" );
    user_agent += " --proxy-server=\"" + rule + "\"";
    wxLogMessage( "Setting option --proxy-server=\"%s\"", rule.c_str() );
  }
#endif

#if( defined(__WXGTK__) )
  // Keep WebKitGTK's own (Linux) user agent: the page uses it to pick platform-specific styling
  //  and behaviour, e.g. dialog button order.
#else
  m_browser->SetUserAgent(user_agent);
#endif

  m_browser->Create(this, wxID_ANY, app_url, wxDefaultPosition, wxDefaultSize);
  topsizer->Add(m_browser, wxSizerFlags().Expand().Proportion(1));

  
  // Log backend information
  wxLogMessage("Backend: %s Version: %s", m_browser->GetClassInfo()->GetClassName(),
    wxWebView::GetBackendVersionInfo().ToString());
  wxLogMessage("User Agent: %s", m_browser->GetUserAgent());


  if (!m_browser->AddScriptMessageHandler("wx"))
    wxLogError("Could not add script message handler");

  SetSizer(topsizer);

  //We'll set the window size based on last-closed window, or some sensible defaults.
  //  TODO: check if any other window is open, and if so size and position relative to it.
  const long screen_x = wxSystemSettings::GetMetric(wxSYS_SCREEN_X);
  const long screen_y = wxSystemSettings::GetMetric(wxSYS_SCREEN_Y);
  wxLogMessage("Screen is: %ld x %ld", screen_x, screen_y);

  //wxFileName pref_file = wxFileConfig::GetLocalFile("InterSpec_app_state");
//wxFileConfig config("InterSpec", "Sandia", pref_file.GetFullPath(), "", wxCONFIG_USE_LOCAL_FILE);

  const wxSize min_win_size = FromDIP(wxSize(800, 600));
  const wxSize max_win_size = FromDIP(wxSize(1600, 1024));
  const long def_width = std::min(static_cast<long>(max_win_size.x), static_cast<long>(0.85 * screen_x));
  const long def_height = std::min(static_cast<long>(max_win_size.y), static_cast<long>(0.85 * screen_y));

  wxConfigBase* config = wxConfigBase::Get(true);
  long ww = config->ReadLong("/WindowWidth", def_width);
  long wh = config->ReadLong("/WindowHeight", def_height);
  long wx = config->ReadLong("/WindowX", static_cast<long>(0.025 * screen_x));
  long wy = config->ReadLong("/WindowY", static_cast<long>(0.025 * screen_y));
  
  wxLogMessage("Prev window: %ld x %ld at %ld,%ld", ww, wh, wx, wy);
  
  ww = std::min( std::max(ww, static_cast<long>(min_win_size.x)), static_cast<long>(screen_x) );
  wh = std::min( std::max(wh, static_cast<long>(min_win_size.y)), static_cast<long>(screen_y) );
  wx = std::max( 0l, std::min(wx, screen_x / 2) );
  wy = std::max( 0l, std::min(wy, screen_y / 2) );

  wxLogMessage("Will set window to: %ld x %ld at %ld,%ld", ww, wh, wx, wy);

  //I'm not sure how/if screen_x and screen_y take into account GetDPIScaleFactor()
  //SetSize(FromDIP(wxSize(0.85*screen_x, 0.85*screen_y)));
  SetSize( wxSize( static_cast<int>(ww), static_cast<int>(wh)) );
#if( defined(__WXGTK__) )
  // Wayland doesn't let applications position their windows (the compositor places them).
  if( is_x11_window( GetHandle() ) )
    SetPosition( wxPoint(static_cast<int>(wx), static_cast<int>(wy)) );

  if( config->ReadBool( "/WindowMaximized", false ) )
    maximize_when_shown( GetHandle() );
#else
  SetPosition( wxPoint(static_cast<int>(wx), static_cast<int>(wy)) );
#endif
    
  
#ifdef NDEBUG
  const bool allowDevTool = (false || InterSpecWxApp::open_dev_console());
#else
  const bool allowDevTool = true;
#endif


  // Allow the right-click context menu on web page contents
  m_browser->EnableContextMenu( allowDevTool );
  
  // Enable the "Inspect" option in the right-click context menu
  m_browser->EnableAccessToDevTools( allowDevTool );

#if wxUSE_WEBVIEW_EDGE
  //wxWebViewEdge* edgeWebView = dynamic_cast<wxWebViewEdge*>(m_browser);
  //if( edgeWebView )
  //{
  //  ICoreWebView2 *native_backend = (ICoreWebView2 *)m_browser->GetNativeBackend();
  //  if( InterSpecWxApp::open_dev_console() ) native_backend->OpenDevToolsWindow();
  //  auto newer_api_backend = dynamic_cast<ICoreWebView2_12 *>(native_backend);
  //  ...
  //}
#endif
    
  //wxString customUserAgent = "Mozilla/5.0 (iPhone; CPU iPhone OS 13_1_3 like Mac OS X) AppleWebKit/605.1.15 (KHTML, like Gecko) Version/13.0.1 Mobile/15E148 Safari/604.1";
  //if (!m_browser->SetUserAgent(customUserAgent))
  //  wxLogError("Could not set custom user agent");

  // Not sure what the zoom type actually means
  //m_browser->SetZoomType(wxWEBVIEW_ZOOM_TYPE_LAYOUT); //Scales entire page, including images
  //m_browser->SetZoomType(wxWEBVIEW_ZOOM_TYPE_TEXT);  // I think only scales the text

  // Coult set the zoom:
  //m_browser->SetZoom(wxWEBVIEW_ZOOM_TINY);
  //m_browser->SetZoom(wxWEBVIEW_ZOOM_SMALL);
  //m_browser->SetZoom(wxWEBVIEW_ZOOM_MEDIUM);
  //m_browser->SetZoom(wxWEBVIEW_ZOOM_LARGE);
  //m_browser->SetZoom(wxWEBVIEW_ZOOM_LARGEST);
  //m_browser->SetZoomFactor( (float)120/100);


  //m_browser->SetPage
  //(
  //  "<html><title>New Page</title>"
  //  "<body>Created using <tt>SetPage()</tt> method.</body></html>",
  //  wxString()
  //);


  //m_edit_cut->Enable();
  //m_edit_copy->Enable();
  //m_edit_paste->Enable();

  //m_edit_undo->Enable();
  //m_edit_redo->Enable();

  //m_browser->CanCut();
  //m_browser->Cut();
  //m_browser->CanCopy();
  //m_browser->Copy();
  //m_browser->CanPaste();
  //m_browser->Paste();
  //m_browser->CanUndo();
  //m_browser->Undo();
  //m_browser->CanRedo();
  //m_browser->Redo();

  //if( m_browser->HasSelection() )
  //{
  //  m_browser->ClearSelection();
  //  m_browser->DeleteSelection();
  //  m_browser->SelectAll();
  //}


  // To Enter the JavaScript code to run as the initialization script that runs before any script in the HTML document.
  //if (!m_browser->AddUserScript( "window.my_var = 5;" ) )
  //  wxLogError("Could not add user script");


  // To run JS, and get back a stringified answer asynchronously, we can do like:
  //RunScript("function f(a){return a;}f(2.34);");
  //RunScript("function f(a){return a;}f(false);");
  //RunScript("function f(){var person = new Object();person.name = 'Foo'; person.lastName = 'Bar';return person;}f();");
  // For dates, we neet to take into account tize zone; below will return "2017-10-08T21:30:40.000Z"
  //RunScript("function f(){var d = new Date('10/08/2017 21:30:40'); 
  //      var tzoffset = d.getTimezoneOffset() * 60000; 
  //      return new Date(d.getTime() - tzoffset);}f();");
  //
  // To run script asynchonously
  //   `m_browser->RunScriptAsync("function f(a){return a;}f('Hello World!');");`
  // Will then cause `InterSpecWebFrame::OnScriptResult` to recieve the result, when its done
  //
  // Note:
  // To call C++ from JS, `window.wx.postMessage('This is a message from JS to C++ land');` will then call &InterSpecWebFrame::OnScriptMessage(..)
  // 

  // Connect the webview events
  Bind(wxEVT_WEBVIEW_NAVIGATING, &InterSpecWebFrame::OnNavigationRequest, this, m_browser->GetId());
  Bind(wxEVT_WEBVIEW_NAVIGATED, &InterSpecWebFrame::OnNavigationComplete, this, m_browser->GetId());
  Bind(wxEVT_WEBVIEW_LOADED, &InterSpecWebFrame::OnDocumentLoaded, this, m_browser->GetId());
  Bind(wxEVT_WEBVIEW_ERROR, &InterSpecWebFrame::OnError, this, m_browser->GetId());
  Bind(wxEVT_WEBVIEW_NEWWINDOW, &InterSpecWebFrame::OnNewWindow, this, m_browser->GetId());
  Bind(wxEVT_WEBVIEW_TITLE_CHANGED, &InterSpecWebFrame::OnTitleChanged, this, m_browser->GetId());
  //Bind(wxEVT_WEBVIEW_FULLSCREEN_CHANGED, &InterSpecWebFrame::OnFullScreenChanged, this, m_browser->GetId()); // Doesnt seem to ever get called, instead wxEVT_MAXIMIZE cused
  // OnScriptMessage will recieve messages from JS from code like:
  //  window.wx.postMessage('This is a message from JS to C++ land');
  Bind(wxEVT_WEBVIEW_SCRIPT_MESSAGE_RECEIVED, &InterSpecWebFrame::OnScriptMessage, this, m_browser->GetId());
  Bind(wxEVT_WEBVIEW_SCRIPT_RESULT, &InterSpecWebFrame::OnScriptResult, this, m_browser->GetId());

  //Connect the idle events
  Bind(wxEVT_IDLE, &InterSpecWebFrame::OnIdle, this);

  Bind(wxEVT_CLOSE_WINDOW, &InterSpecWebFrame::handleOnClose, this);
  Bind(wxEVT_MAXIMIZE, &InterSpecWebFrame::handleWindowMaximizeChange, this); // Only sent when maximized, not when restored
  Bind(wxEVT_SIZE, &InterSpecWebFrame::handleWinowSizeChange, this); //Listen to this for restore


  // TODO: The set/kill focus events dont seem to trigger - we can probably remove these callbacks anyway, as the JS handles this anyway
  //Bind(wxEVT_SET_FOCUS, &InterSpecWebFrame::handleOnFocus, this);
  //Bind(wxEVT_KILL_FOCUS, &InterSpecWebFrame::handleFocusLost, this);t
  // 
  // The EVT_CHILD_FOCUS does seem to reliably trigger
  Bind(wxEVT_CHILD_FOCUS, &InterSpecWebFrame::handleChildFocus, this);

  //
  Bind(wxEVT_MOTION, &InterSpecWebFrame::handle_mouse_move, this);
  Bind(wxEVT_LEFT_UP, &InterSpecWebFrame::handle_mouse_up, this);
 }


InterSpecWebFrame::~InterSpecWebFrame()
{
}


#ifdef _WIN32
WXLRESULT InterSpecWebFrame::MSWWindowProc(WXUINT nMsg, WXWPARAM wParam, WXLPARAM lParam)
{
  //Adapted from https://stackoverflow.com/questions/41179437/wxwidgets-wxborder-none-and-wxresize-border-makes-white-area

  switch (nMsg)
  {
  case WM_NCACTIVATE:
  {
    lParam = -1;
    break;
  }
  case WM_SYSCOMMAND:
  {
    // Prevent the system menu from activating when the user presses the Alt key.
    // The Alt key is used as a modifier for spectrum interactions (e.g., Alt + double-click
    // to fit a peak in the background spectrum), and letting the system menu activate
    // would steal focus from the WebView.
    if( (wParam & 0xFFF0) == SC_KEYMENU )
      return 0;
    break;
  }
  case WM_NCCALCSIZE:
    if (wParam)
    {
      HWND hWnd = (HWND)this->GetHandle();
      WINDOWPLACEMENT wPos;
      wPos.length = sizeof(wPos);
      GetWindowPlacement(hWnd, &wPos);
      if (wPos.showCmd != SW_SHOWMAXIMIZED)
      {
        RECT borderThickness;
        SetRectEmpty(&borderThickness);
        AdjustWindowRectEx(&borderThickness,
          GetWindowLongPtr(hWnd, GWL_STYLE) & ~WS_CAPTION, FALSE, NULL);
        borderThickness.left *= -1;
        borderThickness.top *= -1;
        NCCALCSIZE_PARAMS* sz = reinterpret_cast<NCCALCSIZE_PARAMS*>(lParam);
        sz->rgrc[0].top += 1;
        sz->rgrc[0].left += borderThickness.left;
        sz->rgrc[0].right -= borderThickness.right;
        sz->rgrc[0].bottom -= borderThickness.bottom;
        return 0;
      }
    }
    break;
  }
  return wxFrame::MSWWindowProc(nMsg, wParam, lParam);
}
#endif //#ifdef _WIN32


wxString InterSpecWebFrame::generate_token()
{
  std::random_device dev;
  std::mt19937 rng(dev());
  std::uniform_int_distribution<unsigned int> dist;
  const unsigned int token = dist(rng);
  return std::to_string(token);
}//wxString InterSpecWebFrame::generate_token()


void InterSpecWebFrame::handleOnClose(wxCloseEvent& event)
{
  // We'll save the window position so the next time we open a window 
  //  it will be in same pos/size.
  const wxPoint win_pos = GetPosition();
#if( defined(__WXGTK__) )
  // GetSize() can include the border/shadow of the client-side decorations (always on X11, where wx
  //  doesn't know about the ones we enable - see constructor; on Wayland with wx 3.3), while the
  //  SetSize() in the constructor, before they are known, sets GTK's size without them - so the
  //  window would grow on every relaunch.  Save the size in GTK's own terms instead.
  wxSize win_size;
  gtk_window_get_size( GTK_WINDOW( GetHandle() ), &win_size.x, &win_size.y );
#else
  const wxSize win_size = GetSize();
#endif

  wxLogMessage("On window close: pos {%i,%i}, and size: {%i,%i}",
    win_pos.x, win_pos.y, win_size.x, win_size.y );

  wxConfigBase* config = wxConfigBase::Get(true);
#if( defined(__WXGTK__) )
  // Keep the un-maximized geometry, so restoring from maximized after a relaunch gives a normal
  //  window; on Wayland the position isn't known (or settable) by the application.
  const bool is_max = IsMaximized();
  config->Write( "/WindowMaximized", is_max );
  if( !is_max )
  {
    config->Write("/WindowWidth", static_cast<long>(win_size.x));
    config->Write("/WindowHeight", static_cast<long>(win_size.y));
    if( is_x11_window( GetHandle() ) )
    {
      config->Write("/WindowX", static_cast<long>(win_pos.x));
      config->Write("/WindowY", static_cast<long>(win_pos.y));
    }
  }//if( !is_max )
#else
  config->Write("/WindowWidth", static_cast<long>(win_size.x));
  config->Write("/WindowHeight", static_cast<long>(win_size.y));
  config->Write("/WindowX", static_cast<long>(win_pos.x));
  config->Write("/WindowY", static_cast<long>(win_pos.y));
#endif
  config->Flush();

  auto app = dynamic_cast<InterSpecWxApp*>(wxApp::GetInstance());
  if (app)
    app->handle_frame_closing(this);

  Destroy();

  // Destroy() only queues the deletion (and with it, exiting once the last window is gone) for the
  //  next idle processing - which wxGTK runs only after some GTK event arrives; when closed from
  //  the page (our title bar, or `--test-load`) none may, leaving a windowless process behind.
  wxWakeUpIdle();
}//OnClose


/*
void InterSpecWebFrame::handleOnFocus(wxFocusEvent& event)
{
  wxLogMessage("Got Focus");
  event.Skip();

  RunScript("var _tb=document.querySelector('.app-titlebar');if(_tb)_tb.classList.remove('inactive');");
}//void handleOnFocus(wxFocusEvent& event);

void InterSpecWebFrame::handleFocusLost(wxFocusEvent& event)
{
  // We dont seem to ever really get here, except when we programitacly call minimize,
  // or whatever - so detecting window losing/getting focus in the JS must work okay enough
  wxLogMessage("Lost Focus");
  event.Skip();

  RunScript("var _tb=document.querySelector('.app-titlebar');if(_tb)_tb.classList.add('inactive');");
}//void handleFocusLost(wxFocusEvent& event);
*/


void InterSpecWebFrame::handleChildFocus(wxChildFocusEvent& evt)
{
  wxLogMessage("handleChildFocus");

  // This next line doesnt appear to be necassary
  //RunScript("var _tb=document.querySelector('.app-titlebar');if(_tb)_tb.classList.remove('inactive');");

  const auto app = dynamic_cast<InterSpecWxApp*>(wxApp::GetInstance());
  assert(app);
  if (app)
    app->handle_frame_focus(this);
}//void handleChildFocus(wxChildFocusEvent& evt);


void InterSpecWebFrame::handleWindowMaximizeChange(wxMaximizeEvent& evt)
{
  evt.Skip();

  // wx only sends this when the window becomes maximized; restoring is caught in handleWinowSizeChange()
  const bool isMax = IsMaximized();

  m_currently_maximized = isMax;
  wxLogMessage("Screen maximized changed; max=%s", isMax ? "true" : "false");
  m_browser->RunScriptAsync("Wt.WT.TitleBarChangeMaximized(" + wxString(isMax ? "true" : "false") + ");");
}//handleWindowMaximizeChange(...)


void InterSpecWebFrame::handleWinowSizeChange(wxSizeEvent& evt)
{
  evt.Skip();

  const bool isMax = IsMaximized();
  if (isMax != m_currently_maximized)
  {
    m_currently_maximized = isMax;
    wxLogMessage("Screen sized changed; max=%s", isMax ? "true" : "false");
    m_browser->RunScriptAsync("Wt.WT.TitleBarChangeMaximized(" + wxString(isMax ? "true" : "false") + ");");
  }
}//handleWinowSizeChange(...)



void InterSpecWebFrame::UpdateState()
{
  if (m_browser->IsBusy())
  {
    // We're loading
  }


}

void InterSpecWebFrame::OnIdle(wxIdleEvent& WXUNUSED(evt))
{
  /*x
  if (m_browser->IsBusy())
  {
    wxSetCursor(wxCURSOR_ARROWWAIT);
  }
  else
  {
    wxSetCursor(wxNullCursor);
  }
  */
}





/**
  * Callback invoked when there is a request to load a new page (for instance
  * when the user clicks a link)
  */
void InterSpecWebFrame::OnNavigationRequest(wxWebViewEvent& evt)
{
   wxLogMessage("Navigation request to '%s' (target='%s'), CurrentUrl=%s",
    evt.GetURL(), evt.GetTarget(), m_browser->GetCurrentURL() );

   const wxString &new_url = evt.GetURL();

   // Intercept target="_blank" link clicks here.  On macOS WKWebView,
   // wxEVT_WEBVIEW_NEWWINDOW does not reliably fire for these (the click is
   // handed to a subframe and dropped, so the save-as never appears); we
   // must catch it at the NAVIGATING stage.  On Windows Edge, NEWWINDOW
   // also fires for the same click — handle_target_blank_url() dedupes.
   if( evt.GetTarget() == "_blank" )
   {
     handle_target_blank_url( new_url );
     evt.Veto();
     return;
   }

  //If we don't want to handle navigation then veto the event and navigation
  //will not take place, we also need to stop the loading animation
  const bool is_reload = (new_url == m_browser->GetCurrentURL());
  if( is_reload )
  {
    // We get here if the user presses ctrl-R; I havent investigated removing 
    //  that key binding in too much detail, but it doesnt look to be through 
    //  the wxWidgets window
    wxLogMessage( "Recieved reload request - rejecting" );
    evt.Veto();

    // Right now the ctrl-R is unexpected, so we'll just veto all reloads.
    //  However, it would be nice to create a new session if the JS dies for
    //  some reason, so if we wnat to enable this, uncomment out this next 
    //  bit of code.
    /*
    if( !m_token.empty() )
    {
      const int status = InterSpecServer::remove_allowed_session_token( m_token.c_str() );
      assert( status == 0 );
      if( (status != 0) && (status != 1) )
      {
        wxLogError( "Recieved reload request while token was not recognized - not honouring." );
        return;
      }
    }//if( !m_token.empty() )
    
    m_token = generate_token();

    const int status = InterSpecServer::add_allowed_session_token( m_token.c_str(), InterSpecServer::SessionType::PrimaryAppInstance );
    assert( status == 0 );

    wxLogMessage( "Creating new session for navigation request" );

    wxString app_url = m_url + "?apptoken=" + m_token + "&restore=no";
    m_browser->LoadURL( app_url );
    */

    return;
  }//if( is_reload )

  // If we are here, it is probably the initial load, but jic we'll check to make 
  //  sure its not some other URL (I dont think this can happen, but jic).
  //  (this check makes me a little uneasy, as it seems highly probable it will
  //  trip a false positive at some point, and make the app unusuable...)
  if( !SpecUtils::starts_with( new_url.utf8_string(), m_url.utf8_string().c_str() ) )
  {
    wxLogError( "Recieved navigation request to '%s', which doesnt begin with expected URL '%s'.", 
      new_url, m_url );
    evt.Veto();
  }
  
}//void OnNavigationRequest(wxWebViewEvent& evt)

/**
  * Callback invoked when a navigation request was accepted
  */
void InterSpecWebFrame::OnNavigationComplete(wxWebViewEvent& evt)
{
  wxLogMessage("%s", "Navigation complete; url='" + evt.GetURL() + "'");
  UpdateState();
}

/**
  * Callback invoked when a page is finished loading
  */
void InterSpecWebFrame::OnDocumentLoaded(wxWebViewEvent& evt)
{
  //Only notify if the document is the main frame, not a subframe
  if (evt.GetURL() == m_browser->GetCurrentURL())
  {
    wxLogMessage("%s", "Document loaded; url='" + evt.GetURL() + "'");

    // Route "open in new window" / download requests back over the wx
    // script-message bridge.  This is the only reliable path on macOS
    // WKWebView, where these requests bypass both wxEVT_WEBVIEW_NAVIGATING
    // and wxEVT_WEBVIEW_NEWWINDOW (WKWebView dispatches them through
    // WKUIDelegate.createWebViewWithConfiguration, which the wx macOS
    // backend does not surface).  On Windows Edge the existing C++ handlers
    // also fire — handle_target_blank_url() dedupes either way.
    //
    // We intercept two paths:
    //   - window.open(...) — Wt 3.7.1's WPushButton + setLinkTarget(
    //     TargetNewWindow) emits `function(){window.open("…");}` (see
    //     wt-3.7.1_src_code/src/Wt/WPushButton.C:298), which never produces
    //     an anchor element.
    //   - clicks on actual `<a target="_blank">` (defensive — used by
    //     WAnchor and a few other Wt widgets).
    //
    // IIFE-with-flag pattern guards against multiple installs across reloads.
    m_browser->RunScriptAsync(
      "(function(){"
      "if(window.__interspecWxLinkHook)return;"
      "window.__interspecWxLinkHook=true;"
      "function route(href){"
        "try{"
          "var u=new URL(href,document.baseURI);"
          "if(u.hostname==='127.0.0.1'||u.hostname==='localhost'){"
            "window.wx.postMessage('DownloadUrl:'+u.href);return true;"
          "}"
          "if(u.protocol==='mailto:'||u.protocol==='http:'||u.protocol==='https:'){"
            "window.wx.postMessage('OpenExternal:'+u.href);return true;"
          "}"
        "}catch(err){}"
        "return false;"
      "}"
      "var origOpen=window.open;"
      "window.open=function(url){"
        "if(url&&route(url))return null;"
        "return origOpen.apply(window,arguments);"
      "};"
      "document.addEventListener('click',function(e){"
        "var el=e.target;"
        "while(el&&el.tagName!=='A')el=el.parentElement;"
        "if(!el||el.target!=='_blank'||!el.href)return;"
        "if(route(el.href)){e.preventDefault();e.stopPropagation();}"
      "},true);"
      "})();" );
  }
  UpdateState();
}


/**
  * Most target="_blank" link clicks are intercepted in OnNavigationRequest
  * (which vetoes), but Windows Edge still fires NEWWINDOW for the same click
  * — handle_target_blank_url() dedupes via m_last_target_blank_url.
  */
void InterSpecWebFrame::OnNewWindow(wxWebViewEvent& evt)
{
  const wxString url_str = evt.GetURL();
  wxLogMessage("OnNewWindow type=%i, url=%s, target=%s",
               int(evt.GetNavigationAction()), url_str.c_str(), evt.GetTarget().c_str());

  if( evt.GetNavigationAction() == wxWEBVIEW_NAV_ACTION_USER )
    handle_target_blank_url( url_str );
  else
    wxLogMessage("Ignoring non-user OnNewWindow event");
  UpdateState();
}


void InterSpecWebFrame::handle_target_blank_url( const wxString &url_str )
{
  if( url_str == m_last_target_blank_url )
  {
    wxLogMessage("Skipping duplicate target='_blank' dispatch for '%s'", url_str.c_str());
    return;
  }
  m_last_target_blank_url = url_str;
  // Clear after the current event-loop drain so the same link can be re-clicked.
  CallAfter( [this, url_str]() {
    if( m_last_target_blank_url == url_str )
      m_last_target_blank_url.clear();
  } );

  const wxURI uri( url_str );
  const wxString &server = uri.GetServer();
  const wxString &path   = uri.GetPath();
  const wxString &scheme = uri.GetScheme();

  // Mirrors target/macos/AppDelegate.mm decidePolicyForNavigationAction.
  if( (path.find("request=redirect&url=http") != wxString::npos)
      || (scheme == "mailto")
      || (uri.HasServer() && (server != "127.0.0.1") && (server != "localhost")) )
  {
    const bool launched = wxLaunchDefaultBrowser( url_str );
    wxLogMessage( launched ? "Launched '%s' in other application."
                           : "Failed to launch '%s' in other application.",
                  url_str.utf8_string().c_str() );
  }
  else if( uri.HasServer() && (server == "127.0.0.1" || server == "localhost") )
  {
    // CSV, spectrum file, JSON file, etc.  The fetch and Wt-side response
    // handling lives in LibInterSpec; the bytes are routed back through the
    // registered native file-save handler (set in InterSpecWxApp::OnInit),
    // which hops to the wx GUI thread before showing wxFileDialog.  This
    // keeps Wt symbols out of the wx EXE.
    wxLogMessage( "File to save; url='%s'", url_str.c_str() );
    InterSpecServer::download_to_native_save( url_str.utf8_string() );
  }
  else if( !uri.HasServer()
           && (url_str.find("data:application/octet-stream") != wxString::npos
               || url_str.find("data:image/svg+xml") != wxString::npos) )
  {
    // Windows Edge auto-downloads these to ~/Downloads; macOS WKWebView does
    // not — but we don't have a clean intercept yet, so just log.
    wxLogMessage( "Unhandled data: URL: %s", url_str.utf8_string().c_str() );
  }
  else
  {
    wxLogMessage( "Unhandled target='_blank' URL: %s", url_str.utf8_string().c_str() );
  }
}


void InterSpecWebFrame::OnTitleChanged(wxWebViewEvent& evt)
{
  //SetTitle(evt.GetString());
  wxLogMessage("%s", "Title changed; title='" + evt.GetString() + "'");
}

/*
void InterSpecWebFrame::OnFullScreenChanged(wxWebViewEvent& evt)
{
  // Doesnt seem to get called for us
  wxLogMessage("Full screen changed; status = %d", evt.GetInt());
  ShowFullScreen(evt.GetInt() != 0);

  const bool isMax = IsMaximized();
  if (isMax)
  {
    RunScript("Wt.WT.TitleBarChangeMaximized(true);");
  }
  else
  {
    RunScript("Wt.WT.TitleBarChangeMaximized(false);");
  }
}
*/


void InterSpecWebFrame::OnScriptMessage(wxWebViewEvent& evt)
{
  wxLogMessage("Script message received; value = %s, handler = %s", evt.GetString(), evt.GetMessageHandler());
  wxString msg = evt.GetString();
  if (msg == "MinimizeWindow")
  {
    Iconize();
  }
  else if (msg == "ToggleMaximizeWindow")
  {
    const bool wasMax = IsMaximized();
    Maximize(!wasMax);
  }
  else if (msg == "CloseWindow")
  {
    wxLogMessage("Closing window");
    Close();
  } else if(msg == "SessionFinishedLoading")
  {
    wxConfigBase* config = wxConfigBase::Get(true);
    config->Write("/NumLoadAttempts", 0);
    config->Flush(); // (a wxFileConfig, on Linux, only writes on Flush) so a later crash isn't counted

    // A window maximized before its page loaded (restored from last time) shows the page's default
    //  "maximize" title-bar button; switch it to "restore".
    if( IsMaximized() )
      m_browser->RunScriptAsync( "if(Wt.WT.TitleBarChangeMaximized) Wt.WT.TitleBarChangeMaximized(true);" );

#ifdef _WIN32
    check_url_association();
#endif

    auto app = dynamic_cast<InterSpecWxApp *>(wxApp::GetInstance());
    if( app )
      app->session_loaded( this );
  }
  else if (msg == "OpenInExternalBrowser")
  {
    const wxString token = generate_token();

    const int add_token_status = InterSpecServer::add_allowed_session_token(token.c_str(), InterSpecServer::SessionType::ExternalBrowserInstance);
    assert(add_token_status == 0);

    const wxString url_str = m_url + "?apptoken=" + token + "&restore=no";

    const bool launched = wxLaunchDefaultBrowser(url_str);
    if (launched)
      wxLogMessage("Launched '%s' in default browser.", url_str.utf8_string().c_str());
    else
      wxLogMessage("Failed to launch '%s' in default browser.", url_str.utf8_string().c_str());
  }
  else if (msg == "NewAppWindow")
  {
    wxLogMessage("Opening a new app window");
    auto app = dynamic_cast<InterSpecWxApp*>(wxApp::GetInstance());
    assert(app);
    if (app)
      app->new_app_window();
  }
  else if (msg == "MouseDownInTitleBar")
  {
    wxLogMessage("MouseDownInTitleBar");
#if( defined(__WXGTK__) )
    // The page only sends this once the pointer has moved a few pixels with the button down
    //  (see InterSpecApp's StartWindowDrag JS), so clicks and double-clicks aren't affected.
    begin_window_move( GetHandle() );
#else
    CaptureMouse();
    m_dragging_window = true;
    const wxPoint pos = wxGetMousePosition();
    const wxPoint origin = GetPosition();
    const int dx = pos.x - origin.x;
    const int dy = pos.y - origin.y;
    m_mouse_down_pos = wxPoint(dx, dy);
#endif
  }
  else if (msg.StartsWith("DownloadUrl:") || msg.StartsWith("OpenExternal:"))
  {
    // From the JS click hook installed in OnDocumentLoaded.  The "DownloadUrl"
    // and "OpenExternal" tags are informational — handle_target_blank_url()
    // re-classifies based on URL host/scheme, matching the C++ fallback.
    const size_t colon = msg.find(':');
    handle_target_blank_url( msg.Mid(colon + 1) );
  }
  else
  {
    wxLogMessage("Unrecognized message from JS: '%s'.", msg.utf8_string().c_str());
  }
}//void InterSpecWebFrame::OnScriptMessage(wxWebViewEvent& evt)


void InterSpecWebFrame::handle_mouse_up(wxMouseEvent& evt)
{
  wxLogMessage("handle_mouse_up" );
 
  if (m_dragging_window && HasCapture() )
  {
    wxLogMessage("handle_mouse_up: Had Capture");
    ReleaseMouse();
  }
  else
  {
    evt.Skip();
  }

  m_dragging_window = false;
}//handle_mouse_up

void InterSpecWebFrame::handle_mouse_move(wxMouseEvent& evt)
{
  if (!m_dragging_window)
  {
    evt.Skip();
    return;
  }

  if (!evt.LeftIsDown())
  {
    m_dragging_window = false;
    evt.Skip();
    return;
  }

  wxPoint pt = evt.GetPosition();
  if (evt.Dragging())
  {
    wxPoint pos = ClientToScreen(pt);
    Move(wxPoint(pos.x - m_mouse_down_pos.x, pos.y - m_mouse_down_pos.y));
  }
}//void handle_mouse_move(wxMouseEvent& evt)


void InterSpecWebFrame::OnScriptResult(wxWebViewEvent& evt)
{
  if (evt.IsError())
    wxLogError("Async script execution failed: %s", evt.GetString());
  else
    wxLogMessage("Async script result received; value = %s", evt.GetString());
}



void InterSpecWebFrame::RunScript(const wxString& javascript)
{
  wxLogMessage("Running JavaScript:\n%s\n", javascript);

  wxString result;
  if (m_browser->RunScript(javascript, &result))
  {
    wxLogMessage("RunScript() returned \"%s\"", result);
  }
  else
  {
    wxLogWarning("RunScript() failed");
  }
}


/**
  * Callback invoked when a loading error occurs
  */
void InterSpecWebFrame::OnError(wxWebViewEvent& evt)
{
#define WX_ERROR_CASE(type) \
    case type: \
        category = #type; \
        break;

  wxString category;
  switch (evt.GetInt())
  {
    WX_ERROR_CASE(wxWEBVIEW_NAV_ERR_CONNECTION);
    WX_ERROR_CASE(wxWEBVIEW_NAV_ERR_CERTIFICATE);
    WX_ERROR_CASE(wxWEBVIEW_NAV_ERR_AUTH);
    WX_ERROR_CASE(wxWEBVIEW_NAV_ERR_SECURITY);
    WX_ERROR_CASE(wxWEBVIEW_NAV_ERR_NOT_FOUND);
    WX_ERROR_CASE(wxWEBVIEW_NAV_ERR_REQUEST);
    WX_ERROR_CASE(wxWEBVIEW_NAV_ERR_USER_CANCELLED);
    WX_ERROR_CASE(wxWEBVIEW_NAV_ERR_OTHER);
  }

  wxString message = "WebView Error; url='" + evt.GetURL() + "', error='" + category + " (" + evt.GetString() + ")'";
  wxLogMessage( "%s", message );

  auto app = dynamic_cast<InterSpecWxApp *>(wxApp::GetInstance());

#if( defined(__WXGTK__) )
  // WebKitGTK reports loads we vetoed in OnNavigationRequest (e.g. Ctrl-R) as cancelled.
  if( evt.GetInt() == wxWEBVIEW_NAV_ERR_USER_CANCELLED )
    return;
#endif

  // A modal dialog would hang a headless `--test-load` run; end it with a failure code instead.
  if( app && app->fail_test_load( message.utf8_string() ) )
    return;

  wxMessageDialog dialog( app->GetTopWindow(), "Error", "WebView Error", wxOK | wxICON_ERROR | wxSTAY_ON_TOP );
  dialog.SetExtendedMessage( message );
  dialog.ShowModal();


  //Show the info bar with an error
  //m_info->ShowMessage(_("An error occurred loading ") + evt.GetURL() + "\n" +
  //  "'" + category + "'", wxICON_ERROR);

  UpdateState();
}


const wxString& InterSpecWebFrame::app_token() const
{
  return m_token;
}
