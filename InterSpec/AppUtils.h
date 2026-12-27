#ifndef AppUtils_h
#define AppUtils_h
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
#include <chrono>
#include <string>
#include <vector>
#include <cstdint>
#include <utility>
#include <functional>

#include "SpecUtils/DateTime.h"


namespace AppUtils
{
  /** Splits an app url URI up into components.
   
   This is intended for handling app-urls only, and is definetly not a general solution.
   
   if you pass in a URI of "interspec://decay/chain?nuclide=U238&activity=3uCi..."
   then host=="decay", path=="chain", and query=="nuclide=U238&activity=3uCi..."
   
   Please note, if you pass in a URI of "currie?ver=1&nuc=Ba133&...", then host=="currie",
   path=="", and query=="ver=1&nuc=Ba133&...".
   
   You should url-decode the uri, before passing it in, because, for example the '?' character
   is not in the allowed QR code ascii set
   */
  InterSpec_API void split_uri( std::string uri, std::string &host, std::string &path,
                 std::string &query, std::string &fragment );
  
  
  /** Splits the query string (i.e., everything that comes after the first '?' character), into key-value pairs.
   
   E.g., "p=1235&val=Agoo asd&dud=p&a:9"  will return { {"A","9"}, {"DUD","p"}, {"P","1235"}, {"VAL","Agoo asd"} }
   
   All keys will be uppercased; values will not be altered.
   The '&' character must be used to seperate key-value pairs, and either the '=' or ':' characters can be used
   to seperate key and value.  If a field (e.g., delimited by '&' characters), does not have a '=' or ':', then it will
   be skipped over.
   
   If a key value is empty (i.e., either '=' or ':' is first character in field), or the same key is specified multiple times
   an exception will be thrown (this isnt standard - but specific to how we use URIs in InterSpec).
   */
  InterSpec_API std::map<std::string,std::string> query_str_key_values( const std::string &query );
  
  /** Similar to #query_str_key_values, but keeps key-value pairs in original order, allows duplicates, and empty values. */
  // std::vector<std::pair<std::string,std::string>> query_key_values( const std::string &query );
  
  
  /** Encodes binary data as unpadded RFC 4648 base32 ("A"-"Z" and "2"-"7").
   
   Unlike base64url, and unlike SpecUtils' base45, every character of the result is both in the QR
   "Alphanumeric" set and safe in a URL query with no percent-escaping - base45 spends six of its
   45 characters (' ', '$', '%', '+', '/', ':') on ones a URL has to escape, which costs more than
   its higher density returns.  That makes this the encoding to use for a binary blob carried in an
   app-URL destined for a QR code.
   
   Padding is omitted because '=' is neither QR-alphanumeric nor safe in a query string.
   */
  InterSpec_API std::string base32_encode( const std::vector<uint8_t> &input );
  
  /** Reverses #base32_encode.
   
   Lower-case input is accepted.  Throws std::runtime_error if the input contains a character
   outside the base32 alphabet, or has a length that no input could have produced.
   */
  InterSpec_API std::vector<uint8_t> base32_decode( const std::string &input );
  
  /** Reads a date, or a date and time, that someone typed in (or an LLM gave).

   Like SpecUtils::time_from_string(...), which this uses, any time zone is ignored; but that function gives the start of the day
   if it can not read the time of day (e.g., "2024-01-15T24:00:00", or "2024-01-15 noon"), while this function then returns
   `time_point_t{}`, as for anything else that can not be read (see SpecUtils::is_special).
   */
  InterSpec_API SpecUtils::time_point_t time_from_user_text( const std::string &text );

  /** Sanatizes a string so it can be a CSS class name. */
  //std::string sanitize_css_class_name( const std::string &src_name );
  
#if( USE_BATCH_CLI_TOOLS || BUILD_AS_LOCAL_SERVER || BUILD_FOR_WEB_DEPLOYMENT || BUILD_AS_UNIT_TEST_SUITE )
  /** Returns the terminal character width */
  InterSpec_API unsigned terminal_width();
#endif
  
  /** Returns a int, representing compile date of AppUtils.cpp.
   
   For example, will return value 20120122 if you compile on Jan 22nd, 2012.
   
   Note that this may differ from actual compile time of executable, if AppUtils.cpp
   didnt need to get built for the current compile.
   */
  InterSpec_API uint32_t compile_date_as_int();
  
#if( !ANDROID && !IOS && !BUILD_FOR_WEB_DEPLOYMENT )
  /** Returns the path of the currently running executable.
   
   Will throw exception on failure
   */
  InterSpec_API std::string current_exe_path();
  
  /** Looks at the file path passed and searches around to try and find that file, if it is a relative path.
   
   If an absolute path is passed in, will return true only if it is a valid file.
   
   Otherwise, will first look relative to the current working directory, then the executables directory,
   then up to `max_levels_up` directories above executables directory, then will look relative to
   the "PATH" environment variable.
   
   @param filename  [in/out]The (likely relative) file path to search for.
   @param is_dir [in] Wether you are searching for a directory, or a file.
   @param max_levels_up [in] The maximum levels up from the executable directory to search for the specified file.
          A value of zero means to only search in the same directory as the executable.
   @param include_path [in] If the "PATH" environment variable should be searched.
   */
  InterSpec_API bool locate_file( std::string &filename,
                   const bool is_dir,
                   size_t max_levels_up,
                   const bool include_path );
  
  /** Shows a file in the Windows Explorer, macOS Finder, or Linux File.
   
   If passed in path is a file, will open a OS file window and select the file (for Windows and macOS - selecting
   file is not implemented for linux).
   
   If passed in path is a directory, will open OS file window for that directory.
   
   Returns if it looks like things where successful.
   */
  InterSpec_API bool showFileInOsFileBrowser( const std::string &filepath );

  /** The directories the desktop builds of InterSpec keep per-user data in (preferences, detectors,
   LLM configuration, ...), most common first; for programs that share them with an installed
   InterSpec (the batch tool, the stdio MCP server).  Whether they exist is not checked.
   */
  InterSpec_API std::vector<std::string> candidate_user_data_dirs();
#endif //#if( !ANDROID && !IOS && !BUILD_FOR_WEB_DEPLOYMENT )
  
  InterSpec_API std::string file_contents( const std::string &filename );
  
  /** Returns, as UTF-8, the path of the copy that Wt made of an uploaded file, from `Wt::WFileUpload::spoolFileName()` or
   `Wt::Http::UploadedFile::spoolFileName()`.
   
   On Windows, Wt gives it in the code page of the computer, while InterSpec and SpecUtils take all paths to be UTF-8; these
   differ if the user's temporary folder has non-English characters.  On other systems, it is returned as it is.
   */
  InterSpec_API std::string utf8_spool_path( const std::string &spool_file_name );
  
  /** Finds a localized XML file based on the current locale.
   
   Given a base resource path like "InterSpec_resources/help/some_help", this function
   will attempt to find the best matching localized XML file by:
   1. Getting the current locale from WLocale::currentLocale().name()
   2. Trying progressively more general locale codes:
      - base + "_" + full_locale + ".xml" (e.g., "help_fr-CH.xml")  
      - base + "_" + language_code + ".xml" (e.g., "help_fr.xml")
      - base + ".xml" (fallback to default)
   3. Returns the path to the first existing file found
   
   @param resource_base The base path without locale suffix or .xml extension
   @returns The full path to the localized XML file that exists, or the base + ".xml" as fallback
   */
  InterSpec_API std::string find_localized_xml_file( const std::string &resource_base );

  /** Posts `work` to the Wt IO service worker pool.  When it returns (or throws),
   posts `on_session_complete` back to the originating Wt session; the completion
   runs under the session's `WApplication::UpdateLock` (acquired automatically by
   `Wt::WServer::post`) and `WApplication::triggerUpdate()` is called after it.

   The session id is captured at call time from `Wt::WApplication::instance()`.
   If the session has gone away by the time work completes, Wt drops the
   completion silently.

   `work` should handle its own exceptions (typically by stashing a message in
   shared state the completion can inspect).  Anything that leaks is caught here
   so the IO thread is not poisoned; the completion still runs.

   Intended use is to decouple long-running background work from the
   "please wait" `SimpleDialog` shown during it: the dialog is owned by the
   call site, referenced from only the completion lambda, and the worker never
   touches it.

   IMPORTANT: neither `work` nor `on_session_complete` may capture a
   `Wt::Core::observing_ptr` (or an `observable::bindSafe` functor).  `WServer::post()`
   takes its task by const-ref and copy-constructs the `std::function` on the worker
   thread, and every copy/destroy of an `observing_ptr` mutates
   `Wt::Core::observable::observers_`, which has no mutex or atomic - so that copy races
   the session thread's `~observable`.  Capture a `WidgetUtils::WidgetHandle` (an inert
   id string) instead and `resolve()` it inside the completion.
   */
  InterSpec_API void run_on_ioservice( std::function<void()> work,
                                       std::function<void()> on_session_complete );

  /** Runs `fcn` in the session `session_id`, after `delay`, and destroys it there too, with the session's lock still held.

   `Wt::WServer::post(...)` and `schedule(...)` destroy the function on one of the server's threads, after the lock was let
   go; so use this instead if `fcn` captures something that is not safe to let go of while the session is running, such as a
   `Wt::Dbo::ptr` (its count is a plain number), or an object that has one, as `SpectraFileHeader`.

   If the session has ended, `fcn` is not run, but `fallback` is, if given, by one of the server's threads.
   */
  InterSpec_API void post_to_session( const std::string &session_id,
                                      std::function<void()> fcn,
                                      const std::chrono::milliseconds delay = std::chrono::milliseconds(0),
                                      std::function<void()> fallback = std::function<void()>() );
  
#ifdef _WIN32
/** Get command line arguments encoded as UTF-8.
    This function just leaks the memory, unless you call #cleanupUtf8Args.
 
 Note that environment variables are not in UTF-8, we could account for this
 similar to:
 wchar_t *wenvstrings = GetEnvironmentStringsW();
 ...
 */
InterSpec_API void getUtf8Args( int &argc, char **&argv );

InterSpec_API void getUtf8Args( int &argc, wchar_t **argvw, char **&argv );

/** Frees the memory allopcated by #getUtf8Args */
InterSpec_API void cleanupUtf8Args( int &argc, char **&argv );

/** Returns the user's roaming application-data directory (%APPDATA%), e.g.
 C:\Users\username\AppData\Roaming - InterSpec's own directory is the "InterSpec" directory in it
 (see `candidate_user_data_dirs()`).

 @throws std::runtime_error if it can not be determined.
*/
InterSpec_API std::string user_data_dir();
#endif
}//namespace AppUtils

#endif //AppUtils_h
