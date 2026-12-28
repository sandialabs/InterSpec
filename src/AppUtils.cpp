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

#include <regex>
#include <chrono>
#include <memory>
#include <string>
#include <vector>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <filesystem>

// Some includes to get terminal width (and UTF-8 cl arguments on Windows)
#if defined(__APPLE__) || defined(linux) || defined(unix) || defined(__unix) || defined(__unix__)
#include <sys/ioctl.h>
#include <unistd.h>
#elif defined(_WIN32)
// NOMINMAX is also set on the InterSpecLib compile command line; guard the local
//  define so we don't trigger a C4005 macro-redefinition warning.
#ifndef NOMINMAX
#define NOMINMAX
#endif
#define WIN32_LEAN_AND_MEAN 1
#include <Windows.h>
#include <stdio.h>
#include <direct.h>
#include <shellapi.h>
#endif

#if( !ANDROID && !IOS && !BUILD_FOR_WEB_DEPLOYMENT )
#ifdef __APPLE__
#include <mach-o/dyld.h>  //for _NSGetExecutablePath
#elif( defined(_WIN32) )
#include <libloaderapi.h> //for GetModuleFileNameW
#include <Shlobj.h>       //for CSIDL_APPDATA and SHGetKnownFolderPath
#else
#include <limits.h>  //for PATH_MAX
#endif
#endif //#if( !ANDROID && !IOS && !BUILD_FOR_WEB_DEPLOYMENT )

#include <boost/filesystem.hpp>  //for boost::filesystem::is_symlink and read_symlink

#if( !ANDROID && !IOS && !BUILD_FOR_WEB_DEPLOYMENT )
//for boost::process::child in showFileInOsFileBrowser
#include <boost/version.hpp>
#if( BOOST_VERSION >= 108800 )
// Boost 1.88 made Process v2 the default; this code uses the v1 API, which this define puts back
//  into the boost::process namespace.
#define BOOST_PROCESS_VERSION 1
#include <boost/process/v1.hpp>
#else
#include <boost/process.hpp>
#endif
#endif

#include <Wt/WLocale.h>
#include <Wt/WServer.h>
#include <Wt/WIOService.h>
#include <Wt/WApplication.h>

#include "SpecUtils/Filesystem.h"
#include "SpecUtils/StringAlgo.h"

#include "InterSpec/AppUtils.h"

#if( BUILD_AS_OSX_APP )
#include "target/macos/macOsUtils.h" // for macOsUtils::showFileInFinder(filepath)
#endif


#if( defined(WIN32) )
#include <shellapi.h>    //for ShellExecute
#include <shlobj_core.h> //for ILCreateFromPath and SHOpenFolderAndSelectItems
#endif


using namespace std;

namespace AppUtils
{
  void split_uri( string url, string &host, string &path, string &query, string &fragment )
  {
    // But also see rfc3986 for a regex that might work, or be the start of making one that
    //  will work, to parse the URL.
    
    host = path = query = fragment = "";
    
    //Get rid of (optional) leading "interspec://", so URL will look like: 'drf/specify?v=1&n=MyName&"My other Par"'
    const string interspec_scheme = "interspec://";
    const string spectrum_scheme = "RADDATA://";
    if( SpecUtils::istarts_with(url, interspec_scheme) )
      url = url.substr(interspec_scheme.size());
    else if( SpecUtils::istarts_with(url, spectrum_scheme) )
      url = url.substr(spectrum_scheme.size());
    
    
    const string::size_type q_pos = url.find( '?' );
    //string::size_type q_end_pos = q_pos + 1;
    
    const string::size_type hash_pos = url.find( '#' );
    const string::size_type path_end = std::min( hash_pos, q_pos );
    
    /*
    if( q_pos == string::npos )
    {
      // Since '?' isnt a QR alphanumeric code also allow the URL encoded value of it, "%3F"
     q_pos = url.find( "%3F" );
      if( q_pos == string::npos )
     q_pos = url.find( "%3f" );
      
      if( q_pos != string::npos )
        q_end_pos = q_pos + 3;
    }//
     */
      
    //if( q_pos == string::npos )
    //  throw runtime_error( "App URL did not contain the host/path component that specifies the intent"
    //                       " of the URL (e.g., what tool to use, or what info is contained in the URL)." );
    
    // the q_pos+1 should be safe, even if q_pos is last character in string.
    //if( url.find(q_end_pos, '?') != string::npos )
    //  throw runtime_error( "App URL contained more than one '?' character, which isnt allowed" );

    const string host_path = url.substr( 0, path_end );
    const string::size_type host_end = host_path.find( '/' );
    
    // If "host/path" is only one component (i.e., no slash), then populate host,
    //  and have path be empty
    host = (host_end == string::npos) ? host_path : host_path.substr(0,host_end);
    path = (host_end == string::npos) ? string("") : host_path.substr(host_end+1);
    
    if( (q_pos != string::npos) && (q_pos < hash_pos) )
      query = url.substr( q_pos+1, (hash_pos==string::npos) ? string::npos : (hash_pos - q_pos - 1) );
      
    if( hash_pos != string::npos )
      fragment = url.substr( hash_pos + 1 );
  }//void split_uri( string url, string &host, string &path, string &query )

  
  std::map<std::string,std::string> query_str_key_values( const std::string &query_str )
  {
    map<string,string> parts;
    vector<string> components;
    SpecUtils::split( components, query_str, "&" );
    
    for( string comp : components )
    {
      SpecUtils::trim( comp );
      if( comp.empty() )
        continue;
      
      auto pos = comp.find('=');
      if( pos == string::npos )
        pos = comp.find(':');
      
      if( pos == string::npos )
        continue;
      
      string key = comp.substr(0,pos);
      string value = comp.substr(pos+1);
      SpecUtils::trim(key);
      SpecUtils::to_upper_ascii(key);
      
      if( key.empty() )
        throw runtime_error( "fromAppUrl: query portion '" + comp + "' has empty name" );
      
      if( parts.count(key) )
        throw runtime_error( "fromAppUrl: query portion contains duplicate key '" + key + "'" );
      
      parts[key] = value;
    }//for( string comp : components )
    
    return parts;
  }//std::map<std::string,std::string> split_query_str( const std::string &query )
  
  
  namespace
  {
    const char * const sm_base32_chars = "ABCDEFGHIJKLMNOPQRSTUVWXYZ234567";
  }
  
  
  std::string base32_encode( const std::vector<uint8_t> &input )
  {
    std::string answer;
    answer.reserve( ((input.size() + 4) / 5) * 8 );
    
    // Standard 5-bits-in, 8-bits-out bit accumulator; the trailing partial group is left-aligned
    //  (zero-filled), which is what lets the decoder recover the original byte count without
    //  padding characters.
    uint32_t buffer = 0;
    int nbits = 0;
    
    for( const uint8_t byte : input )
    {
      buffer = (buffer << 8) | byte;
      nbits += 8;
      
      while( nbits >= 5 )
      {
        nbits -= 5;
        answer += sm_base32_chars[(buffer >> nbits) & 0x1F];
      }
    }//for( const uint8_t byte : input )
    
    if( nbits > 0 )
      answer += sm_base32_chars[(buffer << (5 - nbits)) & 0x1F];
    
    return answer;
  }//std::string base32_encode( const std::vector<uint8_t> &input )
  
  
  std::vector<uint8_t> base32_decode( const std::string &input )
  {
    // 8 base32 characters carry 5 bytes; the leftovers a partial group can legitimately produce
    //  are 2, 4, 5 and 7 characters (1, 2, 3 and 4 bytes).  Lengths of 1, 3 and 6 (mod 8) cannot
    //  come from any input.
    const size_t tail = input.size() % 8;
    if( (tail == 1) || (tail == 3) || (tail == 6) )
      throw std::runtime_error( "base32_decode: invalid input length ("
                                + std::to_string(input.size()) + ")" );
    
    std::vector<uint8_t> answer;
    answer.reserve( (input.size() * 5) / 8 );
    
    uint32_t buffer = 0;
    int nbits = 0;
    
    for( const char c : input )
    {
      const char upper = ((c >= 'a') && (c <= 'z')) ? static_cast<char>(c - 'a' + 'A') : c;
      
      const char * const pos = strchr( sm_base32_chars, upper );
      if( !pos || !upper )
        throw std::runtime_error( std::string("base32_decode: invalid character '") + c + "'" );
      
      buffer = (buffer << 5) | static_cast<uint32_t>( pos - sm_base32_chars );
      nbits += 5;
      
      if( nbits >= 8 )
      {
        nbits -= 8;
        answer.push_back( static_cast<uint8_t>( (buffer >> nbits) & 0xFF ) );
      }
    }//for( const char c : input )
    
    return answer;
  }//std::vector<uint8_t> base32_decode( const std::string &input )
  
  /*
  vector<pair<string,string>> query_key_values( const string &query_str )
  {
    vector<pair<string,string>> parts;
    vector<string> components;
    SpecUtils::split( components, query_str, "&" );
    
    for( string comp : components )
    {
      SpecUtils::trim( comp );
      if( comp.empty() )
        continue;
      
      auto pos = comp.find('=');
      if( pos == string::npos )
        pos = comp.find(':');
      
      string key = comp.substr(0,pos);
      string value = (pos == string::npos) ? string("") : comp.substr(pos+1);
      SpecUtils::trim(key);
      SpecUtils::to_upper_ascii(key);
      
      parts.emplace_back( key, value );
    }//for( string comp : components )
    
    return parts;
  }//vector<pair<string,string>> query_key_values( const string &query );
   */
  
  SpecUtils::time_point_t time_from_user_text( const string &text )
  {
    const SpecUtils::time_point_t answer = SpecUtils::time_from_string( text );
    if( SpecUtils::is_special( answer ) || ((answer.time_since_epoch() % chrono::hours(24)).count() != 0) )
      return answer;
    
    // The start of a day; see if that is what the text says, like with "00:00", "00:00:00.0Z", "T0000", or "12:00 AM".
    const std::regex midnight( R"((^|[\sT_])(0{1,2}([:.]?00){0,2}|12([:.]00){1,2}(\.0+)?\s*AM)(?![\d:]))",
                               std::regex::ECMAScript | std::regex::icase );
    if( std::regex_search( text, midnight ) )
      return answer;
    
    // If the start of the text is enough to give the date, then what comes after it could not be read, and was ignored.
    const char * const separators = " \tTt_";
    for( size_t pos = text.find_first_of( separators ); pos != string::npos; pos = text.find_first_of( separators, pos + 1 ) )
    {
      if( !SpecUtils::trim_copy( text.substr( pos + 1 ) ).empty()
          && (SpecUtils::time_from_string( text.substr( 0, pos ) ) == answer) )
        return SpecUtils::time_point_t{};
    }
    
    return answer;
  }//time_from_user_text(...)
  
  
  /** Sanatizes a string so it can be a CSS class name. */
  /*
  string sanitize_css_class_name( const string &src_name )
  {
    //We need to sanitize the name, so it will be a valid CSS class name
    auto valid_css_char = []( char c ) -> bool {
      return (c >= 'a' && c <= 'z') || (c >= 'A' && c <= 'Z')
      || (c >= '0' && c <= '9') || (c == '_') || (c == '-');
    };
    
    string sanitized_name;
    sanitized_name.reserve( src_name.length() );
    for( const char c : src_name )
    {
      if( valid_css_char(c) )
        sanitized_name.push_back(c);
    }
    
    if( sanitized_name.empty() )
      return sanitized_name;
    
    unsigned char first_char = static_cast<unsigned char>(sanitized_name.front());
    if( std::isdigit(first_char) || first_char == '-' )
      sanitized_name.insert(0, "nuc-"); // prepend
    
    return sanitized_name;
  }//string sanitize_css_class_name( const string &src_name )
   */
  
#if( USE_BATCH_CLI_TOOLS || BUILD_AS_LOCAL_SERVER || BUILD_FOR_WEB_DEPLOYMENT || BUILD_AS_UNIT_TEST_SUITE )
#if defined(__APPLE__) || defined(unix) || defined(__unix) || defined(__unix__)
unsigned terminal_width()
{
  winsize ws = {};
  if (ioctl(STDOUT_FILENO, TIOCGWINSZ, &ws) <= -1)
    return 80;
  unsigned w = (ws.ws_col);
  return std::max( 40u, w );
}
#elif defined(_WIN32)
unsigned terminal_width()
{
  HANDLE handle = GetStdHandle(STD_OUTPUT_HANDLE);
  if( handle == INVALID_HANDLE_VALUE )
    return 80;
  
  CONSOLE_SCREEN_BUFFER_INFO info;
  if( !GetConsoleScreenBufferInfo(handle, &info) )
    return 80;
  
  return unsigned(info.srWindow.Right - info.srWindow.Left);
}
#else
static_assert( 0, "Not unix and not win32?  Unsupported getting terminal width" );
#endif
#endif //#if( USE_BATCH_CLI_TOOLS || BUILD_AS_LOCAL_SERVER )
  
  
uint32_t compile_date_as_int()
{
  //The below YEAR MONTH DAY macros are taken from
  //http://bytes.com/topic/c/answers/215378-convert-__date__-unsigned-int
  //  and I believe to be public domain code
#define YEAR ((((__DATE__ [7] - '0') * 10 + (__DATE__ [8] - '0')) * 10 \
+ (__DATE__ [9] - '0')) * 10 + (__DATE__ [10] - '0'))
#define MONTH (__DATE__ [2] == 'n' && __DATE__ [1] == 'a' ? 0 \
: __DATE__ [2] == 'b' ? 1 \
: __DATE__ [2] == 'r' ? (__DATE__ [0] == 'M' ? 2 : 3) \
: __DATE__ [2] == 'y' ? 4 \
: __DATE__ [2] == 'n' ? 5 \
: __DATE__ [2] == 'l' ? 6 \
: __DATE__ [2] == 'g' ? 7 \
: __DATE__ [2] == 'p' ? 8 \
: __DATE__ [2] == 't' ? 9 \
: __DATE__ [2] == 'v' ? 10 : 11)
#define DAY ((__DATE__ [4] == ' ' ? 0 : __DATE__ [4] - '0') * 10 + (__DATE__ [5] - '0'))
  
  return YEAR*10000 + (MONTH+1)*100 + DAY;
}//uint32_t compile_date_as_int()
  
#if( !ANDROID && !IOS && !BUILD_FOR_WEB_DEPLOYMENT )
  
std::string current_exe_path()
{
#ifdef __APPLE__
    char path_buffer[PATH_MAX + 1] = { '\0' };
    uint32_t size = PATH_MAX + 1;
    
    if (_NSGetExecutablePath(path_buffer, &size) != 0)
      throw runtime_error( "_NSGetExecutablePath failed" );
    
    path_buffer[PATH_MAX] = '\0'; // JIC
    const string exe_path = path_buffer;
#elif( defined(_WIN32) )
    //static_assert( 0, "Need to test this EXE path stuff on Windows..." );
    wchar_t wbuffer[2*MAX_PATH];
    const DWORD len = GetModuleFileNameW( NULL, wbuffer, 2*MAX_PATH );
    if( len <= 0 )
      throw runtime_error( "Call to GetModuleFileName failed" );
    
    const string exe_path = SpecUtils::convert_from_utf16_to_utf8( wbuffer );
#else // if __APPLE__ / Win32 / else
    
    char path_buffer[PATH_MAX + 1] = { '\0' };
    const ssize_t ret = readlink("/proc/self/exe", path_buffer, PATH_MAX);
    
    if( (ret == -1) || (ret > PATH_MAX) )
      throw runtime_error( "Failed to read line" );
    
    assert( ret < PATH_MAX );
    path_buffer[ret] = '\0';
    path_buffer[PATH_MAX] = '\0'; // JIC
    const string exe_path = path_buffer;
#endif // else not __APPLE__
  
  return exe_path;
}//std::string current_exe_path()
  
  
bool locate_file( string &filename, const bool is_dir,
                 size_t max_levels_up, const bool include_path )
{
  auto check_exists = [is_dir]( const string &name ) -> bool {
    return is_dir ? SpecUtils::is_directory(name) : SpecUtils::is_file(name);
  };//auto check_exists
  
  if( SpecUtils::is_absolute_path(filename) )
    return check_exists(filename);
  
  // Check if path is there, relative to CWD
  if( check_exists(filename) )
    return true;
  
  if( SpecUtils::icontains(filename,"http://") || SpecUtils::icontains(filename,"https://") )
    return false;
  
  // We'll look relative to the executables path, but note that if we started from a symlink, I
  //  think it will resolve relative to actual executable
  try
  {
    const string exe_path = current_exe_path();
    
    string canonical_exe_path = exe_path;
    if( !SpecUtils::make_canonical_path(canonical_exe_path) )
      throw runtime_error( "Failed to make trial_parent_path canonical" );
    
    string trial_parent_path = canonical_exe_path;
    
    try
    {
      do
      {
        trial_parent_path = SpecUtils::parent_path( trial_parent_path );
        const string trialpath = SpecUtils::append_path( trial_parent_path, filename );
        
        if( check_exists(trialpath) )
        {
          filename = trialpath;
          return true;
        }
        
        if( boost::filesystem::is_symlink(trialpath) )
        {
          const string unsym_trialpath = boost::filesystem::read_symlink(trialpath).string<string>();
          if( check_exists(unsym_trialpath) )
          {
            filename = unsym_trialpath;
            return true;
          }
        }//if( is symlink )
        
        max_levels_up = (max_levels_up > 0) ? (max_levels_up - 1) : 0;
      }while( max_levels_up > 0 );
    }catch( std::exception & )
    {
      //cerr << "Caught exception searching exe's parent dirs: " << e.what() << endl;
    }//try / catch
  }catch( std::exception & )
  {
    //cerr << "Caught exception: " << e.what() << endl;
  }
  
  if( !include_path )
    return false;
  
  // Check relative to environments "PATH"
  const char *env_path = std::getenv("PATH");
  if( !env_path )
    return false;
  
  // grab the PATH system variable, and check if the input path is relative to any of those
  vector<string> paths;
#if( defined(_WIN32) )
  const char *delims = ";";
#else
  const char *delims = ":";
#endif
  SpecUtils::split( paths, env_path, delims );
  
  for( string base : paths )
  {
    const string trialpath = SpecUtils::append_path( base, filename );
    
    if( check_exists(trialpath) )
    {
      filename = trialpath;
      return true;
    }
  }//for( string base : paths )
  
  // Out of luck, we failed if we're here.
  
  return false;
}//bool locate_file( ... )
  
  
// Spawns `cmd` with the given arguments, without going through a shell.
// Returns the child's exit status, or -1 on spawn/wait failure.
// Avoids the shell-escaping pitfalls of system().
static int run_no_shell( const std::string &cmd, const std::vector<std::string> &args )
{
  try
  {
    namespace bp = boost::process;
    bp::child c( bp::search_path(cmd), bp::args(args) );
    c.wait();
    return c.exit_code();
  }catch( const std::exception &e )
  {
    std::cerr << "run_no_shell: failed to launch '" << cmd << "': " << e.what() << "\n";
    return -1;
  }
}


bool showFileInOsFileBrowser( const std::string &filepath )
{
  const bool isdir = SpecUtils::is_directory(filepath);

  const string parentdir = isdir ? filepath : SpecUtils::parent_path(filepath);
  if( !SpecUtils::is_directory(parentdir) )
    return false;

//#if( BUILD_AS_ELECTRON_APP )
  //  TODO: we could (should?) implement this as an electron specific function in InterSpecAddOn.cpp/.h or ElectronUtils.h/.cpp; either as dedicated function, or via InterSpecAddOn::send_nodejs_message - probably dedicated function would be best
  // In node.js, we can do this via:
  // const {shell} = require('electron'); shell.showItemInFolder('" + filename + "');" );
//#endif
  
#if( defined(WIN32) )
  int rval = 1;
  //For windows need to escape '\'.
  //SpecUtils::ireplace_all( filename, "\\", "\\\\" );
  
  if( isdir )
  {
    //Do we need to call: CoInitializeEx ?
    const wstring dirw = SpecUtils::convert_from_utf8_to_utf16(parentdir);
    ShellExecuteW(NULL, L"open", dirw.c_str(), NULL, NULL, SW_SHOW);
  }else
  {
    // For similar implementation, see: https://chromium.googlesource.com/chromium/src/+/refs/heads/main/chrome/browser/platform_util_win.cc
    const wstring filepathw = SpecUtils::convert_from_utf8_to_utf16(filepath);
    PIDLIST_ABSOLUTE item_list = ILCreateFromPathW(filepathw.c_str());
    if( item_list )
    {
      //Do we need to call: CoInitializeEx ?
      
      HRESULT hr = SHOpenFolderAndSelectItems( item_list,0 , 0, 0 );
      if( hr == ERROR_FILE_NOT_FOUND )
      {
        const wstring dirw = SpecUtils::convert_from_utf8_to_utf16(parentdir);
        ShellExecuteW(NULL, L"open", dirw.c_str(), NULL, NULL, SW_SHOW);
      }else
      {
        rval = 0;
      }
      
      ILFree( item_list );
    }//if( item_list )
  }
#elif( BUILD_AS_OSX_APP )
  bool success = false;
  if( isdir )
    success = macOsUtils::openFinderToPath( filepath );
  else
    success = macOsUtils::showFileInFinder( filepath );
  int rval = success ? 0 : 1;
  if( !success )
    rval = run_no_shell( "open", { "-R", filepath } );
#elif( __APPLE__ )
  //  See https://chromium.googlesource.com/chromium/src/+/refs/heads/main/chrome/browser/platform_util_mac.mm for how this could/should be implemented, at least for BUILD_AS_OSX_APP
  // But the gist of it is:
  // NSString *nsstr_filepath = @(filepath.c_str());
  // NSURL *nsurl_filepath = [NSURL fileURLWithPath:nsstr_filepath];
  // [[NSWorkspace sharedWorkspace] activateFileViewerSelectingURLs:@[ nsurl_filepath ]];
  // Should probably add to target/macos/macOsUtils.h/.mm
  const int rval = run_no_shell( "open", { "-R", filepath } );
#else
  // See https://chromium.googlesource.com/chromium/src/+/refs/heads/main/chrome/browser/platform_util_linux.cc
  // Selecting a specific file in the file manager is not standard across Linux DEs;
  //  open the containing directory instead.
  const int rval = run_no_shell( "xdg-open", { parentdir } );
#endif
  
  return (rval == 0);
}//bool showFileInOsFileBrowser( const std::string &filepath )


std::vector<std::string> candidate_user_data_dirs()
{
  std::vector<std::string> dirs;

#if( defined(_WIN32) )
  // Electron's app.getPath('userData'), and wxWidgets' GetUserDataDir().
  try
  {
    dirs.push_back( SpecUtils::append_path( user_data_dir(), "InterSpec" ) );
  }catch( std::exception & )
  {
  }
#else
  const char * const home = std::getenv( "HOME" );
  const std::string home_dir = (home && home[0]) ? std::string( home ) : std::string();

#if( defined(__APPLE__) )
  if( !home_dir.empty() )
  {
    const std::string app_support = SpecUtils::append_path( home_dir, "Library/Application Support" );
    dirs.push_back( SpecUtils::append_path( app_support, "InterSpec" ) );        // Electron
    dirs.push_back( SpecUtils::append_path( app_support, "sandia.InterSpec" ) ); // native app, unsandboxed
  }
#else
  const char * const xdg_data = std::getenv( "XDG_DATA_HOME" );
  const char * const xdg_config = std::getenv( "XDG_CONFIG_HOME" );

  const std::string data_base = (xdg_data && xdg_data[0])
    ? std::string( xdg_data )
    : (home_dir.empty() ? std::string() : SpecUtils::append_path( home_dir, ".local/share" ));
  const std::string config_base = (xdg_config && xdg_config[0])
    ? std::string( xdg_config )
    : (home_dir.empty() ? std::string() : SpecUtils::append_path( home_dir, ".config" ));

  // The wxWidgets app uses the directory the packaged Electron app did (InterSpecWxUtils::linux_user_data_dir).
  if( !config_base.empty() )
    dirs.push_back( SpecUtils::append_path( config_base, "InterSpec" ) );      // wxWidgets, Electron packaged
  if( !data_base.empty() )
    dirs.push_back( SpecUtils::append_path( data_base, "InterSpec" ) );        // plain XDG data dir
  if( !config_base.empty() )
    dirs.push_back( SpecUtils::append_path( config_base, "InterSpecAddOn" ) ); // Electron, development
  if( !data_base.empty() )
    dirs.push_back( SpecUtils::append_path( data_base, "sandia.InterSpec" ) );
#endif
#endif

  return dirs;
}//std::vector<std::string> candidate_user_data_dirs()
#endif //#if( !ANDROID && !IOS && !BUILD_FOR_WEB_DEPLOYMENT )
  
  
std::string file_contents( const std::string &filename )
{
  //Copied from SpecUtils::load_file_data( const char * const filename, std::vector<char> &data );
#ifdef _WIN32
  const std::wstring wfilename = SpecUtils::convert_from_utf8_to_utf16(filename);
  std::ifstream stream(wfilename.c_str(), ios::binary);
#else
  std::ifstream stream(filename.c_str(), ios::binary);
#endif

  if (!stream)
    throw runtime_error(string("cannot open file ") + filename);
  stream.unsetf(ios::skipws);

  // Determine stream size
  stream.seekg(0, ios::end);
  size_t size = static_cast<size_t>( stream.tellg() );
  stream.seekg(0);

  string data;
  data.resize( size );
  stream.read(&data.front(), static_cast<streamsize>(size));
  
  return data;
}//std::string file_contents( const std::string &filename )


std::string utf8_spool_path( const std::string &spool_file_name )
{
#ifdef _WIN32
  return SpecUtils::convert_from_utf16_to_utf8( std::filesystem::path( spool_file_name ).wstring() );
#else
  return spool_file_name;
#endif
}//std::string utf8_spool_path( const std::string &spool_file_name )
  
  
#ifdef _WIN32
/** Get command line arguments encoded as UTF-8.
    This function just leaks the memory
 
 Note that environment variables are not in UTF-8, we could account for this
 similar to:
 wchar_t *wenvstrings = GetEnvironmentStringsW();
 ...
 */
void getUtf8Args( int &argc, char ** &argv )
{
  // Nothing here may write to stdout: the stdio MCP server calls this before it takes stdout over for
  //  the protocol, and anything buffered then would reach the client.
  LPWSTR *argvw = CommandLineToArgvW( GetCommandLineW(), &argc );
  if( !argvw )
  {
    std::cerr << "CommandLineToArgvW failed - good luck" << std::endl;
    return ;
  }

  argv = (char **)malloc(sizeof(char *)*argc);

  for( int i = 0; i < argc; ++i)
  {
    const std::string asutf8 = SpecUtils::convert_from_utf16_to_utf8( argvw[i] );
    argv[i] = (char *)malloc( sizeof(char)*(asutf8.size()+1) );
    strcpy( argv[i], asutf8.c_str() );
  }//for( int i = 0; i < argc; ++i)

  // Free memory allocated for CommandLineToArgvW arguments.
  LocalFree(argvw);
}//void getUtf8Args()


void getUtf8Args( int &argc, wchar_t **argvw, char **&argv )
{
  argv = (char **)malloc( sizeof( char * ) * argc );

  for( int i = 0; i < argc; ++i )
  {
    //printf("Argument: %d: %ws\n", i, argvw[i]);
    const std::string asutf8 = SpecUtils::convert_from_utf16_to_utf8( argvw[i] );
    argv[i] = (char *)malloc( sizeof( char ) * (asutf8.size() + 1) );
    strcpy( argv[i], asutf8.c_str() );
  }//for( int i = 0; i < argc; ++i)
}//void processCustomArgs()


void cleanupUtf8Args( int &argc, char **&argv )
{
  for( int i = 0; i < argc; ++i )
    free( argv[i] );
  free( argv );
  argc = 0;
  argv = nullptr;
}//void cleanupUtf8Args( int &argc, char **&argv )


std::string user_data_dir()
{
  // The wide-character API, so user names outside the ANSI code page survive.  The returned path
  //  must be freed with CoTaskMemFree, whether or not the call succeeded.
  PWSTR path = nullptr;
  HRESULT hr = ::SHGetKnownFolderPath( FOLDERID_RoamingAppData, KF_FLAG_DEFAULT, nullptr, &path );
  if( FAILED(hr) ) // e.g., the folder does not exist; get where it should be.
  {
    ::CoTaskMemFree( path );
    path = nullptr;
    hr = ::SHGetKnownFolderPath( FOLDERID_RoamingAppData, KF_FLAG_DONT_VERIFY, nullptr, &path );
  }

  const std::string answer = (SUCCEEDED(hr) && path) ? SpecUtils::convert_from_utf16_to_utf8( path ) : std::string();
  ::CoTaskMemFree( path );

  if( answer.empty() )
    throw runtime_error( "Couldnt get APP data directory" );

  return answer;
}//std::string AppUtils::user_data_dir()
#endif

void run_on_ioservice( std::function<void()> work,
                       std::function<void()> on_session_complete )
{
  Wt::WApplication * const app = Wt::WApplication::instance();
  assert( app );
  if( !app )
    return;

  const std::string sessionId = app->sessionId();

  // Qualified call bypasses WIOService::post()'s internal strand (which would
  // otherwise serialize all background work).  See WIOService::schedule().
  boost::asio::post( Wt::WServer::instance()->ioService(),
    [work = std::move(work),
     done = std::move(on_session_complete),
     sessionId]() mutable
  {
    try
    {
      if( work )
        work();
    }catch( std::exception &e )
    {
      std::cerr << "AppUtils::run_on_ioservice worker threw: " << e.what() << std::endl;
    }catch( ... )
    {
      std::cerr << "AppUtils::run_on_ioservice worker threw unknown exception" << std::endl;
    }

    Wt::WServer::instance()->post( sessionId,
      [done = std::move(done)]()
    {
      // Guard the completion too, not just the worker.  Completions typically parse the work's
      //  results and render a report template, either of which can throw; letting that escape into
      //  Wt's event loop skips the triggerUpdate() below, so the client never learns the "please
      //  wait" dialog was dismissed and the session appears hung.
      try
      {
        if( done )
          done();
      }catch( std::exception &e )
      {
        std::cerr << "AppUtils::run_on_ioservice completion threw: " << e.what() << std::endl;
      }catch( ... )
      {
        std::cerr << "AppUtils::run_on_ioservice completion threw unknown exception" << std::endl;
      }

      Wt::WApplication *session_app = Wt::WApplication::instance();
      if( session_app )
        session_app->triggerUpdate();
    } );
  } );
}//run_on_ioservice(...)


void post_to_session( const std::string &session_id,
                      std::function<void()> fcn,
                      const std::chrono::milliseconds delay,
                      std::function<void()> fallback )
{
  Wt::WServer * const server = Wt::WServer::instance();
  assert( server );
  if( !server )
    return;

  // Wt copies the function it is given, and destroys the copies on whatever thread; they all share the one `fcn`.
  const auto shared_fcn = std::make_shared<std::function<void()>>( std::move(fcn) );
  server->schedule( delay, session_id, [shared_fcn](){
    std::function<void()> session_fcn;
    session_fcn.swap( *shared_fcn );
    if( session_fcn )
      session_fcn();
  }, fallback );
}//post_to_session(...)


std::string find_localized_xml_file( const std::string &resource_base )
{
  // The locale name comes from the HTTP Accept-Language header, which may be like
  //  fr-CH, fr, en-US, en, de-DE-1996, de-CH
  std::string locale = Wt::WLocale::currentLocale().name();
  std::string resource_file = resource_base + (locale.empty() ? "" : "_") + locale + ".xml";
  
  do
  {
    if( SpecUtils::is_file(resource_file) )
      break;
    
    const size_t pos = locale.rfind( '-' );
    locale.erase( (pos == string::npos) ? size_t(0) : pos );
    resource_file = resource_base + (locale.empty() ? "" : "_") + locale + ".xml";
  }while( !locale.empty() );
  
  return resource_file;
}//std::string find_localized_xml_file(...)

}//namespace AppUtils
