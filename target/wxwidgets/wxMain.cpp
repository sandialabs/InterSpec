#include "InterSpec_config.h"

#ifdef WX_PRECOMP
  #include "wx/wxprec.h"
#else
  #include "wx/wx.h"
#endif

#if !wxUSE_WEBVIEW_WEBKIT && !wxUSE_WEBVIEW_WEBKIT2 && !wxUSE_WEBVIEW_EDGE
#error "A wxWebView backend is required"
#endif


#include "InterSpecWxApp.h"


#if( defined(__WXGTK__) )
#include <string>
#include <vector>

#include <glib.h>

#include "SpecUtils/StringAlgo.h"
#include "SpecUtils/Filesystem.h"

#include "InterSpec/AppUtils.h"

#include "InterSpecWxUtils.h"

#if( USE_BATCH_CLI_TOOLS )
#include "target/batch/BatchMain.h"
#endif


wxIMPLEMENT_APP_NO_MAIN( InterSpecWxApp );


int main( int argc, char *argv[] )
{
  // What the main() of wxIMPLEMENT_APP starts with: in release builds, no assert dialogs.
  wxDISABLE_DEBUG_SUPPORT();

#if( USE_BATCH_CLI_TOOLS )
  // `interspec --batch-peak-fit ...` runs the command-line batch analysis instead of the GUI, as
  //  the Electron build's `interspec` did (see target/electron/app/main.js); the resources and user
  //  data the GUI would use are filled in, if not given.
  bool is_batch = false, has_docroot = false, has_userdata = false;
  for( int i = 1; i < argc; ++i )
  {
    const std::string arg = argv[i];
    is_batch |= SpecUtils::starts_with( arg, "--batch" );  //not "/batch": that's a path here
    has_docroot |= SpecUtils::starts_with( arg, "--docroot" );
    has_userdata |= SpecUtils::starts_with( arg, "--userdatadir" );
  }

  if( is_batch )
  {
    std::vector<std::string> args( argv, argv + argc );
    if( !has_docroot )
      args.push_back( "--docroot=" + SpecUtils::parent_path( AppUtils::current_exe_path() ) );
    const std::string user_data_dir = InterSpecWxUtils::linux_user_data_dir();
    if( !has_userdata && SpecUtils::is_directory( user_data_dir ) )
      args.push_back( "--userdatadir=" + user_data_dir );

    std::vector<char *> arg_ptrs;
    for( std::string &a : args )
      arg_ptrs.push_back( &a[0] );
    arg_ptrs.push_back( nullptr );

    return interspec_batch_main( static_cast<int>( args.size() ), arg_ptrs.data() );
  }//if( is_batch )
#endif //USE_BATCH_CLI_TOOLS

  // GTK uses the program name as the Wayland app id, which is how the desktop matches our windows
  //  to interspec.desktop (dock icon, window grouping); it must be set before GTK initializes.
  g_set_prgname( "interspec" );

  return wxEntry( argc, argv );
}//int main( int argc, char *argv[] )

#else

wxIMPLEMENT_APP(InterSpecWxApp);

#endif //#if( defined(__WXGTK__) ) / else
