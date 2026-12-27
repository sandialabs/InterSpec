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
#include <random>
#include <string>
#include <sstream>
#include <iostream>

#if( !ANDROID && !IOS && !BUILD_FOR_WEB_DEPLOYMENT )
#include <cstdlib>
#include <future>

#ifdef __APPLE__
#include <mach-o/dyld.h>
#elif( defined(_WIN32) )
#define WIN32_LEAN_AND_MEAN
#include <stdio.h>
#include <windows.h>
#include <libloaderapi.h>
#endif

#include <boost/version.hpp>
#if( BOOST_VERSION >= 108800 )
// Boost 1.88 made Process v2 the default; this code uses the v1 API, which this define puts back
//  into the boost::process namespace.
#define BOOST_PROCESS_VERSION 1
#include <boost/process/v1.hpp>
#if( defined(_WIN32) )
#include <boost/process/v1/windows.hpp>
#endif
#else
#include <boost/process.hpp>
#if( defined(_WIN32) )
#include <boost/process/windows.hpp>
#endif
#endif
#include <boost/filesystem.hpp>
#endif //#if( !ANDROID && !IOS && !BUILD_FOR_WEB_DEPLOYMENT )


#include <Wt/Utils.h>
#include <Wt/WMenu.h>
#include <Wt/WLabel.h>
#include <Wt/WServer.h>
#include <Wt/WCheckBox.h>
#include <Wt/WComboBox.h>
#include <Wt/WLineEdit.h>
#include <Wt/WMenuItem.h>
#include <Wt/WResource.h>
#include <Wt/WIOService.h>
#include <Wt/WGridLayout.h>
#include <Wt/WJavaScript.h>
#include <Wt/WPushButton.h>
#include <Wt/WApplication.h>
#include <Wt/Http/Client.h>
#include <Wt/Http/Request.h>
#include <Wt/Http/Response.h>
#include <Wt/WStackedWidget.h>
#include <Wt/WContainerWidget.h>
#include <Wt/WRegExpValidator.h>

#include "SpecUtils/DateTime.h"
#include "SpecUtils/SpecFile.h"
#include "SpecUtils/Filesystem.h"
#include "SpecUtils/StringAlgo.h"

#include "InterSpec/AppUtils.h"
#include "InterSpec/SpecMeas.h"
#include "InterSpec/AuxWindow.h"
#include "InterSpec/InterSpec.h"
#include "InterSpec/RemoteRid.h"
#include "InterSpec/InterSpecApp.h"
#include "InterSpec/SimpleDialog.h"
#include "InterSpec/PhysicalUnits.h"
#include "InterSpec/WarningWidget.h"
#include "InterSpec/UndoRedoManager.h"
#include "InterSpec/UserPreferences.h"
#include "InterSpec/DecayDataBaseServer.h"
#include "InterSpec/ExternalRidResult.h"
#include "InterSpec/ReferencePhotopeakDisplay.h"

#if( USE_QR_CODES )
#include "InterSpec/QrCode.h"
#endif

using namespace std;
using namespace Wt;


namespace
{
#if( !ANDROID && !IOS && !BUILD_FOR_WEB_DEPLOYMENT )
/** A `std::wstring` on Windows, and a `std::string` otherwise. */
typedef boost::filesystem::path::string_type native_string;

/** On Windows, boost and `std::ofstream` would take a UTF-8 string to be in the code page of the computer. */
native_string to_native( const string &utf8 )
{
#ifdef _WIN32
  return SpecUtils::convert_from_utf8_to_utf16( utf8 );
#else
  return utf8;
#endif
}


/** Runs an executable from the filesystem with the specified arguments.
 
 TODO: currently doesnt handle error super well - mostly because I dont fully trust the return codes of `full-spec` yet, but we can probably improve things a bit as that project matures.
 */
std::string run_external_command( const string &exe, const vector<string> &args )
{
  namespace bp = boost::process;
  
  const native_string native_exe = to_native( exe );
  const auto pp = boost::filesystem::path(native_exe).parent_path();
  
  vector<native_string> native_args;
  for( const string &arg : args )
    native_args.push_back( to_native(arg) );
  
  bp::ipstream proc_stdout, proc_stderr; //reading pipe-stream
  
  
#ifdef _WIN32
  // Keep from poping up a terminal window (also maybe try `bp::windows::hide`)
  bp::child c( native_exe, bp::args(native_args), bp::start_dir(pp), bp::std_out > proc_stdout, bp::std_err > proc_stderr, bp::windows::create_no_window );
#else
  bp::child c( native_exe, bp::args(native_args), bp::start_dir(pp), bp::std_out > proc_stdout, bp::std_err > proc_stderr );
#endif
  
  // Both pipes must be read until the program closes them, as it can not finish while either one is full.
  std::future<string> error_reader = std::async( std::launch::async, [&proc_stderr](){
    return string( std::istreambuf_iterator<char>(proc_stderr), {} );
  } );
  const string output( std::istreambuf_iterator<char>(proc_stdout), {} );
  const string error = error_reader.get();

  c.wait();
  
  int result = c.exit_code();
  
  //cout << "Process output: " << output << endl;
  //cout << "Process stdout: " << error << endl;
  
  // Throw exception only if return code is not success, and either there is some error output,
  //  or no stdout
  if( (result != EXIT_SUCCESS) && (error.size() || output.empty()) )
    throw runtime_error( error );
  
  return output;
  
  /*
#ifdef _WIN32
#define popen _popen
#define pclose _pclose
#define WEXITSTATUS
#endif
  
  FILE *stream = popen( cmd.c_str(), "r" );
  //FILE *stream = popen( "echo 'Hello'", "r" );
  
  if( !stream )
    throw runtime_error( "Failed to start command '" + cmd + "'" );
  
  string result;
  try
  {
    char buf[128];
    std::size_t bytesread;
    
    while( (bytesread = fread( buf, sizeof(buf[0]), sizeof(buf), stream)) )
    {
      result += string(buf,bytesread);
    }
  }catch(...)
  {
    pclose( stream );
    throw;
  }
  
  const int plcose_val = pclose( stream );
  const int exitcode = WEXITSTATUS( plcose_val );
  
  cout << "exitcode=" << exitcode << endl;
  
  SpecUtils::trim(result);
  
  return result;
   */
  /*
  vector<char> buffer( 512, '\0' );
  
  std::string result;
  std::unique_ptr<FILE, decltype(&pclose)> pipe( popen(cmd.c_str(), "r"), pclose );
  if( !pipe )
    throw std::runtime_error("Failed to execute command '" + cmd + "'" );
  
  while( fgets(buffer.data(), buffer.size(), pipe.get() ) != nullptr )
    result += buffer.data();
  
  return result;
   */
}


/** Returns if _anyone_ can execute the file - we are not checking if _we_ can execute the file, which would require
 determining if _we_ or our group can execute.  On Windows this depends on the extension of the file (e.g., ".exe" or ".bat").
 */
bool is_executable_file( const std::string &path )
{
  namespace fs = boost::filesystem;
  const fs::file_status status = fs::status( to_native(path) );
  return fs::exists( status )
         && ((status.permissions() & (fs::perms::owner_exe | fs::perms::group_exe | fs::perms::others_exe)) != 0);
}

#endif //#if( !ANDROID && !IOS && !BUILD_FOR_WEB_DEPLOYMENT )
}//namespace


bool RemoteRid::isValidRestUrl( const std::string &url )
{
  if( url.empty() )
    return false;

  // Raw whitespace, controls, and JavaScript quoting characters do not belong
  // in an HTTP URL. Their percent-encoded forms remain supported.
  for( const unsigned char c : url )
  {
    if( (c <= 0x20) || (c == 0x7f) || (c == '\'') || (c == '"') || (c == '\\') )
      return false;
  }

  Wt::Http::Client::URL parsed;
  if( !Wt::Http::Client::parseUrl(url, parsed) )
    return false;

  return !parsed.host.empty()
         && (SpecUtils::iequals_ascii(parsed.protocol, "http")
             || SpecUtils::iequals_ascii(parsed.protocol, "https"));
}//bool RemoteRid::isValidRestUrl(...)


namespace RestRidImp
{
class ExternalRidWidget;


ExternalRidResults json_to_results( const string &input )
{
  /*
   // Input will look something like:
   {
     "alarmBasisDuration" : 5025.6,
     "analysisError" : 0,
     "analysisWarnings" : ["background synthesized ..."],
     "chi2" : 1.849143743515015,
     "code" : 0,
     "drf" : "Detective-EX200",
     "errorMessage" : null,
     "foregroundDescription" : "17-Apr-2010 17:33:19, 521.6 &gamma; cps, real time: 5119.3 s",
     "foregroundTitle" : "Foreground",
     "isotopeString" : "Ba133 (H)",
     "isotopes" : [{"confidence" : 9.4, "confidenceStr" : "H", "countRate" : 309.1, "name" : "Ba133", "type" : "Industrial"}],
     "stuffOfInterest" : 9.47948169708252
   }
   */
  
  Json::Object result;
  Json::parse( input, result );
  
  Json::Value code = result.contains("code") ? result["code"].toNumber() : Json::Value::Null;
  if( code.isNull() )
    throw runtime_error( "Analysis response JSON did not include a 'code' field." );
  
  ExternalRidResults answer;
  
  answer.algorithmName = "GADRAS";
  answer.code = code;
  answer.errorMessage = result["errorMessage"].orIfNull("");
  answer.analysisError = result["analysisError"].orIfNull(0);
  answer.drf = result["drf"].orIfNull("");
  answer.chi2 = result["chi2"].orIfNull( -1.0 );
  answer.estimatedDose = result["estimatedDose"].orIfNull( -1.0 ); //estimation from spectrum, in micro-rem/hour
  if( answer.estimatedDose > 0 )
    answer.estimatedDose *= 1.0E-6 * PhysicalUnits::rem / PhysicalUnits::hour;
  answer.stuffOfInterest = result["stuffOfInterest"].orIfNull( -1.0 );
  answer.alarmBasisDuration = result["alarmBasisDuration"].orIfNull( -1.0 );
  answer.foregroundDescription = result["foregroundDescription"].orIfNull("");
  answer.foregroundTitle = result["foregroundTitle"].orIfNull("");
  answer.isotopeString = result["isotopeString"].orIfNull("");
  answer.analysisType = result["analysisType"].orIfNull("AnalysisTypeNotSpecified");
  
  // The arrays are null, instead of empty, if there is nothing to go in them
  if( !result["analysisWarnings"].isNull() )
  {
    const Json::Array &warnings = result["analysisWarnings"];
    for( const Json::Value &warning : warnings )
      answer.analysisWarnings.push_back( warning.orIfNull( "invalid-warning" ) );
  }//if( we have warnings )
  
  if( !result["isotopes"].isNull() )
  {
    const Json::Array &isotopes = result["isotopes"];
    for( size_t i = 0; i < isotopes.size(); ++i )
    {
      const Json::Object &obj = isotopes[i];
      
      ExternalRidIsotope iso;
      
      iso.confidence = obj.get("confidence").orIfNull( -1.0 );
      iso.countRate = obj.get("countRate").orIfNull( -1.0 );
      iso.name = obj.get("name").orIfNull( "null" );
      iso.type = obj.get("type").orIfNull( "null" );
      iso.confidenceStr = obj.get("confidenceStr").orIfNull( "null" );
      iso.init();
      
      answer.isotopes.push_back( iso );
    }//for( size_t i = 0; i < isotopes.size(); ++i )
  }//if( we have isotopes )
  
  return answer;
}//ExternalRidResults json_to_results(string)


/** The spectrum an analysis was started for; the user may have gone on to another one by the time there is a result.
 
 Only to be made, and asked, by the session, but other threads may hold copies.
 */
class AnalyzedSpectrum
{
  std::weak_ptr<const SpecMeas> m_foreground;
  std::set<int> m_samples; //empty if the whole file was analyzed; see `RemoteRid::fileForAnalysis(...)`
  
public:
  AnalyzedSpectrum(){}
  
  AnalyzedSpectrum( InterSpec *interspec, const Wt::WFlags<RemoteRid::AnaFileOptions> flags )
  {
    const shared_ptr<const SpecMeas> foreground = interspec->measurment( SpecUtils::SpectrumType::Foreground );
    m_foreground = foreground;
    if( foreground && (!foreground->passthrough() || flags.test(RemoteRid::OnlyDisplayedSearchSamples)) )
      m_samples = interspec->displayedSamples( SpecUtils::SpectrumType::Foreground );
  }
  
  bool isDisplayed() const
  {
    InterSpec * const interspec = InterSpec::instance();
    const shared_ptr<const SpecMeas> foreground = m_foreground.lock();
    
    return interspec && foreground
           && (foreground == interspec->measurment(SpecUtils::SpectrumType::Foreground))
           && (m_samples.empty() || (m_samples == interspec->displayedSamples(SpecUtils::SpectrumType::Foreground)));
  }
};//class AnalyzedSpectrum


/** A class to stream the current spectrum data and analysis options to the JavaScript FormData
 format expected by the FullSpectrum service.
 
 Having the client-side javascript make a request to this resource, and then use form data from
 its response is a little round-about, but I dont want to require linking Wt against OpenSSL (or
 another TLS library), so we'll have the client-side browser do the requests, and then send the
 results to this server for display.  Also I chose to use this WResource based method, rather than
 just making hundred of kilobytes (or even megabytes) of JavaScript and then calling
 wApp->doJavaScript(...), because I assume performance will be better, and there is probably some
 practical size limit to what wApp->doJavaScript(...) can handle.
 
 We are declaring up here, and implementing below ExternalRidWidget so everything is defined when its
 used.
 */
class RestRidInputResource : public Wt::WResource
{
  Wt::WFlags<RemoteRid::AnaFileOptions> m_flags;
  std::string m_drf;
  std::shared_ptr<const SpecUtils::SpecFile> m_spec_file;
  std::mutex m_drf_file_mutex;  //protects `m_drf` and `m_spec_file`

  InterSpec *m_interspec;
  
public:
  RestRidInputResource( InterSpec *interspec );
  
  void setAnaFlags( Wt::WFlags<RemoteRid::AnaFileOptions> flags );
  void setDrf( const std::string &drf );
  
  /** Makes the file to send from what is currently displayed; to be called by the session, before the browser is told to
   request this resource.
   
   `handleRequest(...)` does not have the session lock, so writing a large file does not hold up the session, and must not
   take it: the destructor, which has the lock, waits for `handleRequest(...)`.
   
   Returns what the file was made from.
   */
  AnalyzedSpectrum prepareFile();
  
  virtual ~RestRidInputResource();
  virtual void handleRequest( const Wt::Http::Request &request,
                             Wt::Http::Response &response );
};//class RestRidInputResource : public Wt::WResource





/** This class handles REST communication/facilitation.
 It is inserted into the DOM so signals are exposed, but it does not display any content, and
 its size is set to zero.
 
 We could probably make this a "lighter" widget than a WContainerWidget, but effort to check
 this out probably wasnt worth it.
 */
class RestRidInterface : public Wt::WContainerWidget
{
public:
  /// The number is the one given to #requestRestServiceInfo.
  JSignal<std::string,int> m_info_response_signal;
  JSignal<std::string,int> m_info_error_signal;
  /// The number is the one of the analysis the result, or error, is of; see #isCurrent.
  JSignal<std::string,int> m_analysis_results_signal;
  JSignal<std::string,int> m_analysis_error_signal;
  
  RestRidInputResource *m_resource;
  
  /// Number of the last analysis started, and what it is of.
  int m_analysis_number;
  AnalyzedSpectrum m_analyzed;
  
  /// For an automatic analysis, which has a RestRidInterface of its own: InterSpec::newAutoRemoteRidNumber(); otherwise zero.
  int m_auto_number;
  
public:
  RestRidInterface( InterSpec *viewer );
  void setAnaFlags( Wt::WFlags<RemoteRid::AnaFileOptions> flags );
  void setDrf( const string &drf );
  void startRestAnalysis( const string ana_service_url );
  void requestRestServiceInfo( const string url, const int request_number );
  
  /** If the analysis is the last one started, and the spectrum it is of is still displayed; otherwise its result is of no use. */
  bool isCurrent( const int analysis_number ) const;
  void deleteSelfForToast();
  void handleAutoAnaResultSuccess( string response, int analysis_number );
  void handleAutoAnaResultFailure( string response, int analysis_number );
};//class RestRidInterface





class ExternalRidWidget : public Wt::WContainerWidget
{
public:
  enum class ServiceType
  {
    Rest, Exe
  };
  
protected:
  InterSpec *m_interspec;
  RemoteRid *m_remote_rid;
  ServiceType m_type;
  
  /// m_url is either the REST API URL (minus the "/analysis" or "/info" part), or path to
  /// executable, depending on ServiceType.
  WString m_prev_url;
  WLineEdit *m_url;
  WStackedWidget *m_drf_stack;
  WPushButton *m_retrieve_drfs_btn;
  int m_current_drf_index; // For undo/redo
  WComboBox *m_drf_select;
  WCheckBox *m_onlyDisplayedSamples;
  WPushButton *m_submit;
  WStackedWidget *m_status_stack;
  WText *m_error;
  WText *m_status;
  WText *m_result;
  
  WCheckBox *m_alwaysDoAnalysisCb;
  WCheckBox *m_autoAnaInDialog;

  RestRidInterface *m_rest_interface;
  
  /// Number of the last analysis started with an executable; #RestRidInterface has one of its own.
  int m_exe_analysis_number;
  
  /// Number of the last request for the detectors; also increased when the URL, or executable, is changed, as the answer to
  /// come, or error, is then of the previous one.
  int m_info_request_number;
  
  /** Returns the entries of the "ExternalRidUrl" or "ExternalRidExe" preference, most recent first.

   Entries are separated by a ';', so one that is part of an entry is saved as "\;" (see #escapeUrlForPref).
   */
  static vector<string> splitUrlsPref( const string &pref_value )
  {
    vector<string> answer( 1 );
    for( size_t i = 0; i < pref_value.size(); ++i )
    {
      if( (pref_value[i] == '\\') && ((i+1) < pref_value.size()) && (pref_value[i+1] == ';') )
        answer.back() += pref_value[++i];
      else if( pref_value[i] == ';' )
        answer.push_back( "" );
      else
        answer.back() += pref_value[i];
    }//for( size_t i = 0; i < pref_value.size(); ++i )

    answer.erase( std::remove( begin(answer), end(answer), string() ), end(answer) );
    return answer;
  }//vector<string> splitUrlsPref( const string &pref_value )
  
  
  void setMostRecentUrl( const string &url )
  {
    try
    {
      const char *prefname = "";
      switch( m_type )
      {
        case ServiceType::Rest:
          prefname = "ExternalRidUrl";
          break;
          
        case ServiceType::Exe:
          prefname = "ExternalRidExe";
          break;
      }//switch( m_type )
      
      const string prev_urls = UserPreferences::preferenceValue<string>( prefname, m_interspec );
      vector<string> prev = splitUrlsPref( prev_urls );
      
      if( !prev.empty() && (prev.front() == url) )
        return;
      
      prev.erase( std::remove_if(begin(prev), end(prev), [&url](const string & a){return a == url;}), end(prev) );
      prev.insert( begin(prev), url );
      
      string new_url;
      for( size_t i = 0; i < prev.size(); ++i )
      {
        const string entry = escapeUrlForPref( prev[i] );
        if( (new_url.size() + 1 + entry.size()) >= UserOption::sm_max_value_str_len )
          break;
        new_url += (i ? ";" : "") + entry;
      }
      
      UserPreferences::setPreferenceValue( prefname, new_url, m_interspec );
    }catch( std::exception &e )
    {
      cerr << "Error in setMostRecentUrl( '" << url << "' ): " << e.what() << endl;
      assert( 0 );
    }// try / catch
  }//void setMostRecentUrl( const string &url )
  
  
public:
  /** Returns the URL, or executable path, in the form it has in the user preferences; see #splitUrlsPref. */
  static std::string escapeUrlForPref( std::string url )
  {
    SpecUtils::ireplace_all( url, ";", "\\;" );
    return url;
  }//std::string escapeUrlForPref( std::string url )
  
  
  static std::string mostRecentUserUrl( const ServiceType type, InterSpec *interspec )
  {
    const char *prefname = "";
    switch( type )
    {
      case ServiceType::Rest:
        prefname = "ExternalRidUrl";
        break;
        
      case ServiceType::Exe:
        prefname = "ExternalRidExe";
        break;
    }//switch( m_type )

#if( !ANDROID && !IOS && !BUILD_FOR_WEB_DEPLOYMENT )
    // Make option to just copy FullSpectrum into InterSpecs directory for easy access
    auto check_for_default = [type]() -> string {
      if( type == ServiceType::Rest )
        return "";
      
#if( defined(_WIN32) )
      // Assumes Electron build
      string exe_name = "resources/app/FullSpectrum/full-spec.exe";
#elif( APPLE )
      // Assumes app build
      string exe_name = "../Resources/FullSpectrum/full-spec";
#else
      // Assumes Electron build
      string exe_name = "resources/app/FullSpectrum/full-spec";
#endif

      if( AppUtils::locate_file( exe_name, false, 0, true ) )
        return exe_name;
      
      return "";
    };//check_for_default() lamda
#endif // !ANDROID && !IOS && !BUILD_FOR_WEB_DEPLOYMENT
    
    try
    {
      const string prev_urls = UserPreferences::preferenceValue<string>( prefname, interspec );
      const vector<string> prev = splitUrlsPref( prev_urls );
#if( !ANDROID && !IOS && !BUILD_FOR_WEB_DEPLOYMENT )
      if( prev.empty() )
        return check_for_default();
#else
      if( prev.empty() )
        return "";
#endif
      
      return prev.front();
    }catch( std::exception &e )
    {
      cerr << "Error in mostRecentUserUrl(): " << e.what() << endl;
      assert( 0 );
    }//try / catch
    
    return "";
  }//std::string mostRecentUserUrl()
  
public:
  ExternalRidWidget( const ServiceType type, RemoteRid *remoterid, InterSpec *interspec )
  : WContainerWidget(),
   m_interspec( interspec ),
   m_remote_rid( remoterid ),
   m_type( type ),
   m_prev_url(),
   m_url( nullptr ),
   m_drf_stack( nullptr ),
   m_retrieve_drfs_btn( nullptr ),
   m_current_drf_index( -1 ),
   m_drf_select( nullptr ),
   m_onlyDisplayedSamples( nullptr ),
   m_submit( nullptr ),
   m_status_stack( nullptr ),
   m_error( nullptr ),
   m_status( nullptr ),
   m_result( nullptr ),
   m_alwaysDoAnalysisCb( nullptr ),
   m_autoAnaInDialog( nullptr ),
   m_rest_interface( nullptr ),
   m_exe_analysis_number( 0 ),
   m_info_request_number( 0 )
  {
    assert( m_remote_rid );
    assert( interspec );
    if( !m_remote_rid || !interspec )
      throw std::runtime_error( "ExternalRidWidget constructed with null RemoteRid or InterSpec" );

    addStyleClass( "ExternalRidWidget" );
    
    WGridLayout *layout = setLayout( std::make_unique<WGridLayout>() );
    layout->setContentsMargins( 0, 0, 0, 0 );
    layout->setVerticalSpacing( 0 );
    layout->setHorizontalSpacing( 0 );

    WString url_label;
    switch( m_type )
    {
      case ServiceType::Rest:
        url_label = WString::tr("rr-mi-url");
        break;

      case ServiceType::Exe:
        url_label = WString::tr("rr-mi-executable-path");
        break;
    }//switch( m_type )

    WLabel *label = layout->addWidget( std::make_unique<WLabel>( url_label ), 0, 0, Wt::AlignmentFlag::Middle );
    m_url = layout->addWidget( std::make_unique<WLineEdit>(), 0, 1, Wt::AlignmentFlag::Middle );
    label->setBuddy( m_url );
    m_url->changed().connect( this, &ExternalRidWidget::urlChanged );
    m_url->enterPressed().connect( this, &ExternalRidWidget::urlChanged );

    switch( m_type )
    {
      case ServiceType::Rest:
      {
        const char *url_regex = "^(http(s)?:\\/\\/)[\\w.-]+(?:\\.[\\w\\.-]+)*[\\w\\-\\._~:/?#[\\]@!\\$&\\(\\)\\*\\+,;=%]+$";
        m_url->setValidator( std::make_shared<WRegExpValidator>( url_regex ) );
        m_url->setPlaceholderText( WString::tr("rr-url-empty-text") );
        break;
      }//case ServiceType::Rest:

      case ServiceType::Exe:
      {
        // TODO: need to implement path validator, and actually for macOS and Electron builds implement allowing to select executable!
        m_url->setPlaceholderText( WString::tr("rr-exe-path-empty-text") );
        break;
      }//case ServiceType::Exe:
    }//switch( m_type )

    m_prev_url = WString::fromUTF8( mostRecentUserUrl(m_type,m_interspec) );
    m_url->setText( m_prev_url );

    layout->setColumnStretch( 1, 1 );


    m_drf_stack = layout->addWidget( std::make_unique<WStackedWidget>(), 1, 0, 1, 2 );
    m_drf_stack->addStyleClass( "DrfStack" );

    {
      auto container = std::make_unique<WContainerWidget>();
      WGridLayout *sub_layout = container->setLayout( std::make_unique<WGridLayout>() );
      m_retrieve_drfs_btn = sub_layout->addWidget( std::make_unique<WPushButton>( WString::tr("rr-get-detectors") ), 0, 0, Wt::AlignmentFlag::Center | Wt::AlignmentFlag::Middle );
      m_retrieve_drfs_btn->clicked().connect( this, &ExternalRidWidget::requestServiceInfo );
      m_drf_stack->addWidget( std::move(container) );
    }

    {
      auto container = std::make_unique<WContainerWidget>();
      WGridLayout *sub_layout = container->setLayout( std::make_unique<WGridLayout>() );
      WLabel *drfLabel = sub_layout->addWidget( std::make_unique<WLabel>( WString::tr("rr-detectors-label") ), 0, 0 );
      m_drf_select = sub_layout->addWidget( std::make_unique<WComboBox>(), 0, 1 );
      sub_layout->setColumnStretch( 1, 1 );
      m_current_drf_index = -1;
      m_drf_select->activated().connect( this, &ExternalRidWidget::handleUserChangedDrf );
      m_drf_stack->addWidget( std::move(container) );
    }
    m_drf_stack->setCurrentIndex( 0 );

    m_status_stack = layout->addWidget( std::make_unique<WStackedWidget>(), 2, 0, 1, 2 );
    m_status_stack->addStyleClass( "RestRidInfoStack" );
    m_status_stack->addStyleClass( "SelectableTxt" );

    // Wt4's WStackedWidget ctor sets an inline `overflow:hidden`, which beats the `overflow-y`
    //  our stylesheet sets on this stack (Wt3's ctor only added the style class, so the CSS
    //  worked).  Set it through the API so we win on specificity, else content taller than the
    //  container is clipped with no scrollbar.
    m_status_stack->setOverflow( Wt::Overflow::Auto, Wt::Orientation::Vertical );
    m_status_stack->setOverflow( Wt::Overflow::Hidden, Wt::Orientation::Horizontal );

    m_error = m_status_stack->addNew<WText>();
    m_error->addStyleClass( "RestRidError" );
    m_error->setInline( false );

    m_status = m_status_stack->addNew<WText>();
    m_status->addStyleClass( "RestRidStatus" );
    m_status->setInline( false );

    m_result = m_status_stack->addNew<WText>( WString::tr("rr-url-instructions") );
    m_result->addStyleClass( "RestRidResult" );
    m_result->setInline( false );

    m_status_stack->setCurrentIndex( m_status_stack->indexOf(m_result) );


    m_onlyDisplayedSamples = layout->addWidget( std::make_unique<WCheckBox>( WString::tr("rr-only-disp-samples-cb") ), 3, 0, 1, 2 );
    m_onlyDisplayedSamples->setToolTip( WString::tr("rr-tt-only-disp-samples") );
    m_onlyDisplayedSamples->addStyleClass( "AlwaysSubmitAna" );
    auto meas = m_interspec->measurment(SpecUtils::SpectrumType::Foreground);
    m_onlyDisplayedSamples->setHidden( !meas || !meas->passthrough() );


    m_submit = layout->addWidget( std::make_unique<WPushButton>( WString::tr("rr-submit-ana-btn") ), 4, 0, 1, 2, Wt::AlignmentFlag::Center );
    m_submit->clicked().connect( this, &ExternalRidWidget::submitForAnalysis );
    m_submit->disable();

    WContainerWidget *cb_row = layout->addWidget( std::make_unique<WContainerWidget>(), 5, 0, 1, 2 );
    cb_row->addStyleClass( "RidOptionCbRow" );

    m_alwaysDoAnalysisCb = cb_row->addNew<WCheckBox>( WString::tr("rr-always-call-cb") );
    m_alwaysDoAnalysisCb->addStyleClass( "AlwaysSubmitAna" );

    m_autoAnaInDialog = cb_row->addNew<WCheckBox>( WString::tr("rr-show-dialog-cb") );
    m_autoAnaInDialog->addStyleClass( "ShowDialogOpt" );
    m_autoAnaInDialog->setToolTip( WString::tr("rr-tt-show-dialog") );
    m_autoAnaInDialog->hide();
    
    const ExternalRidAuotCallPref pref = RemoteRid::external_rid_call_pref( m_interspec );
    
    switch( m_type )
    {
      case ServiceType::Rest:
      {
        switch( pref )
        {
          case ExternalRidAuotCallPref::DoNotCall:
          case ExternalRidAuotCallPref::AlwaysUseExeWithToast:
          case ExternalRidAuotCallPref::AlwaysUseExeWithDialog:
            break;
            
          case ExternalRidAuotCallPref::AlwaysUseRestWithDialog:
            m_autoAnaInDialog->setChecked( true );
          case ExternalRidAuotCallPref::AlwaysUseRestWithToast:
            m_alwaysDoAnalysisCb->setChecked( true );
            m_autoAnaInDialog->show();
            break;
        }//switch( pref )
        
        break;
      }//case ServiceType::Rest:
        
      case ServiceType::Exe:
      {
        switch( pref )
        {
          case ExternalRidAuotCallPref::DoNotCall:
          case ExternalRidAuotCallPref::AlwaysUseRestWithToast:
          case ExternalRidAuotCallPref::AlwaysUseRestWithDialog:
            break;
            
          case ExternalRidAuotCallPref::AlwaysUseExeWithDialog:
            m_autoAnaInDialog->setChecked( true );
          case ExternalRidAuotCallPref::AlwaysUseExeWithToast:
            m_alwaysDoAnalysisCb->setChecked( true );
            m_autoAnaInDialog->show();
            break;
        }//switch( pref )
        
        break;
      }//case ServiceType::Exe:
    }//switch( m_type )
    
    m_alwaysDoAnalysisCb->checked().connect( this, &ExternalRidWidget::handleAlwaysCallCheckChanged );
    m_alwaysDoAnalysisCb->unChecked().connect( this, &ExternalRidWidget::handleAlwaysCallCheckChanged );
    m_autoAnaInDialog->checked().connect( this, &ExternalRidWidget::handleAlwaysCallCheckChanged );
    m_autoAnaInDialog->unChecked().connect( this, &ExternalRidWidget::handleAlwaysCallCheckChanged );
    
    m_interspec->displayedSpectrumChanged().connect( this, &ExternalRidWidget::displayedSpectrumChanged );
    
    if( m_type == ServiceType::Rest )
    {
      m_rest_interface = layout->addWidget( std::make_unique<RestRidInterface>( m_interspec ), 6, 0, 1, 2 );
      
      m_rest_interface->m_info_response_signal.connect( this, [this]( const string &msg, const int request_number ){
        if( request_number == m_info_request_number )
          handleInfoResponse( msg );
      } );
      m_rest_interface->m_info_error_signal.connect( this, [this]( const string &msg, const int request_number ){
        if( request_number == m_info_request_number )
          handleInfoResponseError( msg );
      } );
      m_rest_interface->m_analysis_results_signal.connect( this, [this]( const string &msg, const int analysis_number ){
        if( m_rest_interface->isCurrent( analysis_number ) )
          handleResultResponse( msg );
      } );
      m_rest_interface->m_analysis_error_signal.connect( this, [this]( const string &msg, const int analysis_number ){
        if( m_rest_interface->isCurrent( analysis_number ) )
          handleResultResponseError( msg );
      } );
    }//if( m_type == ServiceType::Rest )
    
    urlChanged();
  }//ExternalRidWidget
  
  void uncheckAlwaysCallAnalysis()
  {
    m_alwaysDoAnalysisCb->setChecked( false );
    m_autoAnaInDialog->setHidden( true );
  }
  
  void handleAlwaysCallCheckChanged()
  {
    const auto prev_pref_value = RemoteRid::external_rid_call_pref( m_interspec );
    
    ExternalRidAuotCallPref pref_value = ExternalRidAuotCallPref::DoNotCall;
    
    m_autoAnaInDialog->setHidden( !m_alwaysDoAnalysisCb->isChecked() );
    
    if( m_alwaysDoAnalysisCb->isChecked() )
    {
      const bool dialog = m_autoAnaInDialog->isChecked();
      switch( m_type )
      {
        case ServiceType::Rest:
        {
          pref_value = dialog ? ExternalRidAuotCallPref::AlwaysUseRestWithDialog
                              : ExternalRidAuotCallPref::AlwaysUseRestWithToast;
          break;
        }//case ServiceType::Rest:
          
        case ServiceType::Exe:
        {
          pref_value = dialog ? ExternalRidAuotCallPref::AlwaysUseExeWithDialog
                              : ExternalRidAuotCallPref::AlwaysUseExeWithToast;
          break;
        }//case ServiceType::Exe:
      }//switch( m_type )
      
      
#if( ANDROID || IOS || BUILD_FOR_WEB_DEPLOYMENT )
      m_remote_rid->alwaysCallRestAnaChecked();
#else
      switch( m_type )
      {
        case ServiceType::Rest:
          m_remote_rid->alwaysCallRestAnaChecked();
          break;
        case ServiceType::Exe:
          m_remote_rid->alwaysCallExeAnaChecked();
          break;
      }//switch( m_type )
#endif
    }//if( m_alwaysDoAnalysisCb->isChecked() )
    
    try
    {
      UserPreferences::setPreferenceValue( "AlwaysCallExternalRid",
                                        static_cast<int>(pref_value), m_interspec );
    }catch( std::exception & )
    {
      assert(0);
    }
    
    UndoRedoManager *undoRedo = UndoRedoManager::instance();
    if( undoRedo && undoRedo->canAddUndoRedoNow() )
    {
      auto undo_redo = []( const ExternalRidAuotCallPref value ){
        InterSpec *viewer = InterSpec::instance();
        RemoteRid *rid = viewer ? viewer->remoteRid() : nullptr;
        if( !rid )
          return;
      
        RestRidImp::ExternalRidWidget *tool = rid->restRidTool();
        
#if( ANDROID || IOS || BUILD_FOR_WEB_DEPLOYMENT )
#else
        switch( value )
        {
          case ExternalRidAuotCallPref::DoNotCall:
            break;
            
          case ExternalRidAuotCallPref::AlwaysUseRestWithToast:
          case ExternalRidAuotCallPref::AlwaysUseRestWithDialog:
            break;
            
          case ExternalRidAuotCallPref::AlwaysUseExeWithToast:
          case ExternalRidAuotCallPref::AlwaysUseExeWithDialog:
            tool = rid->exeRidTool();
            break;
        }//switch( value )
        
        WCheckBox *always_cb = tool ? tool->m_alwaysDoAnalysisCb : nullptr;
        WCheckBox *dialog_cb = tool ? tool->m_autoAnaInDialog : nullptr;
        
        switch( value )
        {
          case ExternalRidAuotCallPref::DoNotCall:
            if( always_cb )
              always_cb->setChecked( false );
            if( dialog_cb )
              dialog_cb->setHidden( true );
            break;
            
          case ExternalRidAuotCallPref::AlwaysUseRestWithToast:
          case ExternalRidAuotCallPref::AlwaysUseExeWithToast:
            if( always_cb )
              always_cb->setChecked( true );
            if( dialog_cb )
            {
              dialog_cb->setHidden( false );
              dialog_cb->setChecked( false );
            }
            break;
            
          case ExternalRidAuotCallPref::AlwaysUseRestWithDialog:
          case ExternalRidAuotCallPref::AlwaysUseExeWithDialog:
            if( always_cb )
              always_cb->setChecked( true );
            if( dialog_cb )
            {
              dialog_cb->setHidden( false );
              dialog_cb->setChecked( true );
            }
            break;
        }//switch( value )
        
        if( tool )
          tool->handleAlwaysCallCheckChanged();
#endif //if ANDROID/IOS/WEB / else
      };//undo_redo
      
      undoRedo->addUndoRedoStep( [=](){ undo_redo(prev_pref_value); },
                                [=](){ undo_redo(pref_value); },
                                "Toggle always do External Rid on spectrum load" );
    }//if( undo )
  }//handleAlwaysCallCheckChanged()
  
  
  Wt::WFlags<RemoteRid::AnaFileOptions> anaFlags() const
  {
    Wt::WFlags<RemoteRid::AnaFileOptions> flags;
    if( !m_onlyDisplayedSamples->isHidden() && m_onlyDisplayedSamples->isChecked() )
      flags |= RemoteRid::AnaFileOptions::OnlyDisplayedSearchSamples;
    
    return flags;
  }//anaFlags()
  
protected:
  
  void startRestAnalysis()
  {
    assert( m_rest_interface );
    if( m_rest_interface )
    {
      m_rest_interface->setDrf( drf() );
      m_rest_interface->setAnaFlags( anaFlags() );
      m_rest_interface->startRestAnalysis( m_url->text().toUTF8() );
    }
  }//void startRestAnalysis()
  
  void requestRestServiceInfo()
  {
    assert( m_rest_interface );
    if( m_rest_interface )
      m_rest_interface->requestRestServiceInfo( m_url->text().toUTF8(), m_info_request_number );
  }//void requestRestServiceInfo()

#if( !ANDROID && !IOS && !BUILD_FOR_WEB_DEPLOYMENT )
  void receiveExeAnalysis( std::shared_ptr<int> rcode, std::shared_ptr<string> result, std::shared_ptr<std::mutex> m )
  {
    assert( rcode && result && m );
    if( !rcode || !result || !m )
      return;

    WApplication * const app = WApplication::instance();
    assert( app );
    if( !app )
      return;

    std::lock_guard<mutex> lock( *m );
    
    const int code = *rcode;
    const string &res = *result;
    if( code == 0 )
    {
      handleResultResponse( res );
    }else
    {
      handleResultResponseError( res );
    }

    app->triggerUpdate();
  }//void receiveExeAnalysis( std::shared_ptr<string> result )
#endif  //#if( !ANDROID && !IOS && !BUILD_FOR_WEB_DEPLOYMENT )

public:
  static void displayAutoRidAnaResult( std::shared_ptr<int> rcode,
                                                std::shared_ptr<string> result,
                                                std::shared_ptr<std::mutex> m )
  {
    assert( rcode && result && m );
    WApplication *app = WApplication::instance();
    InterSpec *interspec = InterSpec::instance();
    assert( app && interspec );
    if( !app || !interspec )
      return;
    
    interspec->useMessageResourceBundle( "RemoteRid" );
    
    const ExternalRidAuotCallPref pref = RemoteRid::external_rid_call_pref( InterSpec::instance() );
    
    bool make_dialog = false;
    
    switch( pref )
    {
      case ExternalRidAuotCallPref::DoNotCall:
        // Turned off since the analysis was started, or since what is being undone or redone
        return;
        
      case ExternalRidAuotCallPref::AlwaysUseRestWithToast:
      case ExternalRidAuotCallPref::AlwaysUseExeWithToast:
        make_dialog = false;
        break;
        
      case ExternalRidAuotCallPref::AlwaysUseRestWithDialog:
      case ExternalRidAuotCallPref::AlwaysUseExeWithDialog:
        make_dialog = true;
        break;
    }//switch( pref )
    
    std::lock_guard<mutex> lock( *m );
    
    WString message;
    const int code = *rcode;
    const string &res = *result;
        
    if( code == 0 )
    {
      // `code == 0` just means the http response was okay - there could still be GADRAS error
      vector<string> nuclides;
      auto results = std::make_shared<ExternalRidResults>();
      try
      {
        *results = json_to_results( res );
        
        string iso_str = results->isotopeString;
        SpecUtils::ireplace_all( iso_str, "+", ", " );
        
        if( iso_str.empty() )
        {
          if( results->errorMessage.size() )
          {
            message = WString::tr("rr-gadras-rid-error").arg( results->errorMessage );
            results.reset();
          }else if( results->code )
          {
            message = WString::tr("rr-gadras-rid-error-code").arg(results->code);
            results.reset();
          }else
          {
            message = WString::tr("rr-gadras-rid-no-id");
            results.reset();
          }
        }else
        {
          message = WString::tr("rr-gadras-result").arg(iso_str);
        }
        
        const SandiaDecay::SandiaDecayDataBase * const db = DecayDataBaseServer::database();
        assert( db );
        if( results && db )
        {
          for( auto &iso : results->isotopes )
          {
            const SandiaDecay::Nuclide *nuc = db->nuclide(iso.name);
            if( nuc )
            {
              nuclides.push_back( nuc->symbol );
              iso.source = nuc;
            }
          }
        }
        
        interspec->externalRidResultsRecieved().emit( results );
      }catch( std::exception &e )
      {
        message = WString::tr("rr-gadras-fail-parse");
        results.reset();
        
        cerr << "displayAutoRidAnaResult: Failed to parse results from GADRAS: "
        << e.what() << endl;
      }//try / catch
      
      
      if( make_dialog && results )
      {
        WStringStream msg_html_strm;
        generateResultHtml( msg_html_strm, *results );
        const string msg_html = msg_html_strm.str();
          
        wApp->useStyleSheet( "InterSpec_resources/RemoteRid.css" );
        SimpleDialog *dialog = SimpleDialog::make( WString::tr("rr-rid-results-window-title") );
        
        WText *contents = dialog->contents()->addNew<WText>( msg_html );
        contents->addStyleClass( "content RestRidResult" );
        contents->setInline( false );
        
        WPushButton *btn = dialog->addButton( WString::tr("Close"), WidgetUtils::ButtonRole::Dismiss );
        btn->clicked().connect( btn, [rcode,result,m](){
          UndoRedoManager *undoRedo = UndoRedoManager::instance();
          if( undoRedo && undoRedo->canAddUndoRedoNow() )
          {
            auto undo = [=](){ displayAutoRidAnaResult( rcode, result, m ); };
            auto redo = [=](){
              InterSpec *interspec = InterSpec::instance();
              if( interspec )
                interspec->programaticallyCloseAutoRemoteRidResultDialog();
            };
            undoRedo->addUndoRedoStep( std::move(undo), std::move(redo), "Close external RID dialog" );
          }
        } );//Close button clicked
          
        btn = dialog->addButton( WString::tr("rr-rid-tool-btn"), WidgetUtils::ButtonRole::Affirm );
        btn->clicked().connect( btn, [=](){
          InterSpec *interspec = InterSpec::instance();
          assert( interspec );
          if( !interspec )
            return;
          interspec->createRemoteRidWindow();

          UndoRedoManager *undoRedo = UndoRedoManager::instance();
          if( undoRedo && undoRedo->canAddUndoRedoNow() )
          {
            auto undo = [=](){
              InterSpec *interspec = InterSpec::instance();
              if( interspec )
                interspec->deleteRemoteRidWindow();
              displayAutoRidAnaResult( rcode, result, m );
            };
            auto redo = [=](){
              InterSpec *interspec = InterSpec::instance();
              if( interspec )
              {
                interspec->programaticallyCloseAutoRemoteRidResultDialog();
                interspec->createRemoteRidWindow();
              }
            };
            undoRedo->addUndoRedoStep( std::move(undo), std::move(redo), "Close external RID dialog" );
          }
        } );//RID Tool button clicked
        
        
        interspec->setAutoRemoteRidResultDialog( dialog );
        dialog->finished().connect( interspec, &InterSpec::handleAutoRemoteRidResultDialogClose );
        
        UndoRedoManager *undoRedo = UndoRedoManager::instance();
        if( undoRedo && undoRedo->canAddUndoRedoNow() )
        {
          auto undo = [](){
            InterSpec *interspec = InterSpec::instance();
            if( interspec )
              interspec->programaticallyCloseAutoRemoteRidResultDialog();
          };
          auto redo = [rcode,result,m](){
            displayAutoRidAnaResult( rcode, result, m );
          };
          undoRedo->addUndoRedoStep( std::move(undo), std::move(redo), "Show External RID dialog" );
        }//if( make undo/redo )
      }else
      {
        WStringStream js;
        js << Wt::Utils::htmlEncode( message, Wt::Utils::HtmlEncodingFlag::EncodeNewLines ).toUTF8();
        
        js << "<div class=\"RemoteRidToastButtons\">";
        if( !nuclides.empty() )
        {
          string nucstr;
          for( size_t i = 0; i < nuclides.size(); ++i )
            nucstr += (i ? "," : "") + nuclides[i];
          
          js <<
          "<div onclick=\"Wt.emit( document.querySelector('.specviewer').id, {name:'miscSignal'}, 'showRemoteRidRefLines-" << nucstr << "');"
          "try{this.parentElement.parentElement.parentElement.remove();}catch(e){}"
          "return false;\">Show Ref. Lines</div>";
        }//if( !nuclides.empty() )
        
        js <<
        "<div onclick=\"Wt.emit( document.querySelector('.specviewer').id, {name:'miscSignal'}, 'openRemoteRidTool');"
        "try{this.parentElement.parentElement.parentElement.remove();}catch(e){}"
        "return false;\">Open Remote RID</div>";
        
        js << "</div>";
        
        InterSpec *viewer = InterSpec::instance();
        if( viewer )
          viewer->warningWidget()->addMessageUnsafe( js.str(), WarningWidget::WarningMsgExternalRiid, 20000 );
      }//if( make_dialog ) / else
    }else // if( code != 0 )
    {
      // TODO: check for return code, etc., and customize message based on that
      
      string msg = res;
      if( SpecUtils::icontains(msg , "Failed to fetch") //chrome
         || SpecUtils::icontains(msg , "Load failed")   //Safari
         || SpecUtils::icontains(msg , "NetworkError when attempting") ) //Firefox
      {
        msg = WString::tr("rr-err-incorrect-url").toUTF8();
      }
      
      WStringStream js;
      js << Wt::Utils::htmlEncode( msg, Wt::Utils::HtmlEncodingFlag::EncodeNewLines )
         <<
      "<div class=\"RemoteRidToastButtons\">"
      "<div onclick=\"Wt.emit( document.querySelector('.specviewer').id,{name:'miscSignal'}, 'openRemoteRidTool');"
      "try{this.parentElement.parentElement.parentElement.remove();}catch(e){}"
      "return false;\">Open Remote RID</div>"
      "<div onclick=\"Wt.emit( document.querySelector('.specviewer').id,{name:'miscSignal'}, 'disableRemoteRid');"
      "try{this.parentElement.parentElement.parentElement.remove();}catch(e){}"
      "return false;\">Disable Remote RID</div>"
      "</div>";
      
      InterSpec *viewer = InterSpec::instance();
      if( viewer )
        viewer->warningWidget()->addMessageUnsafe( js.str(), WarningWidget::WarningMsgExternalRiid, 20000 );
    }//if( code == 0 ) / else
    
    wApp->triggerUpdate();
  }//void displayAutoRidAnaResult( std::shared_ptr<string> result, std::shared_ptr<std::mutex> m )

public:

#if( !ANDROID && !IOS && !BUILD_FOR_WEB_DEPLOYMENT )
  static void startExeAnalysis( string exe_path, ExternalRidWidget *parent, string drf, shared_ptr<SpecUtils::SpecFile> spec_file,
                                const AnalyzedSpectrum analyzed )
  {
    vector<string> arguments;
    arguments.push_back( "--mode=command-line" );
    arguments.push_back( "--out-format=json" );
    arguments.push_back( "--drf" );
    arguments.push_back( drf );
    
    if( spec_file->num_measurements() < 2 )
      arguments.push_back( "--synthesize-background=1" );
    
    if( !AppUtils::locate_file(exe_path, false, 0, true ) )
    {
      if( parent )
      {
        parent->m_status_stack->setCurrentIndex( parent->m_status_stack->indexOf(parent->m_error) );
        parent->m_error->setText( WString::tr("rr-err-locating-exe").arg( Wt::Utils::htmlEncode(exe_path) ) );
      }else
      {
        cerr << __func__ << ": Error locating executable: '" + exe_path + "'" << endl;
      }
      
      return;
    }//if( !AppUtils::locate_file(exe_path, false, 0, true ) )
    
    
    const string tmpfilename = SpecUtils::temp_file_name( "interspec_ana_" + wApp->sessionId(),
                                                          SpecUtils::temp_dir() );
    
    if( SpecUtils::is_file(tmpfilename) || SpecUtils::is_directory(tmpfilename) )
    {
      // Shouldnt ever happen
      if( parent )
      {
        parent->m_status_stack->setCurrentIndex( parent->m_status_stack->indexOf(parent->m_error) );
        parent->m_error->setText( WString::tr("rr-err-creating-tmp-file") );
      }else
      {
        cerr << __func__ << ": Error creating temp file name." << endl;
      }
      
      return;
    }//if( SpecUtils::is_file(tmpfilename) || SpecUtils::is_directory(tmpfilename) )
    
    {//begin writing temp file
      ofstream tmpfile( to_native(tmpfilename).c_str(), ios::out | ios::binary );
      if( !tmpfile.is_open() )
      {
        if( parent )
        {
          parent->m_status_stack->setCurrentIndex( parent->m_status_stack->indexOf(parent->m_error) );
          parent->m_error->setText( WString::tr("rr-err-opening-tmp-file") );
        }else
        {
          cerr << __func__ << ": Error opening temp file." << endl;
        }
        
        return;
      }//if( !tmpfile.is_open() )
      
      spec_file->write_2012_N42( tmpfile );
    }//end writing temp file
    
    arguments.push_back( tmpfilename );


    WApplication * const app = WApplication::instance();
    if( !app )
    {
      assert( 0 );
      SpecUtils::remove_file( tmpfilename );
      return;
    }
    const string appsession = app->sessionId();
    auto result = std::make_shared<string>();
    auto rcode = std::make_shared<int>(-1);
    auto m = make_shared<mutex>();
    std::function<void()> doUpdateFcn;
    
    if( parent )
    {
      // Wt4: the worker re-posts this to the session thread; `parent` may be destroyed (Remote RID
      //  window closed) by then.  Re-resolve via findById() instead of capturing a raw pointer -
      //  thread-safe (plain id string; the std::function is copied onto the worker thread).
      const string parentid = parent->id();
      parent->m_exe_analysis_number += 1;
      doUpdateFcn = [parentid, rcode, result, m, analyzed, number = parent->m_exe_analysis_number](){
        ExternalRidWidget *p = dynamic_cast<ExternalRidWidget *>( wApp->domRoot() ? wApp->domRoot()->findById(parentid) : nullptr );
        if( p && (p->m_exe_analysis_number == number) && analyzed.isDisplayed() )
          p->receiveExeAnalysis( rcode, result, m );
      };
    }else
    {
      InterSpec * const viewer = InterSpec::instance();
      const int number = viewer ? viewer->newAutoRemoteRidNumber() : 0;
      doUpdateFcn = [rcode, result, m, analyzed, number](){
        if( analyzed.isDisplayed() && (InterSpec::instance()->lastAutoRemoteRidNumber() == number) )
          ExternalRidWidget::displayAutoRidAnaResult( rcode, result, m );
      };
    }//if( parent ) / else
    
    auto commandRunner = [tmpfilename,exe_path,arguments,doUpdateFcn,rcode,result,m,appsession](){
      try
      {
        string results = run_external_command( exe_path, arguments );
        SpecUtils::trim( results );
        
        if( results.empty() )
          throw runtime_error( "No output from running executable." );
        
        std::lock_guard<mutex> lock( *m );
        *rcode = 0;
        *result = results;
      }catch( std::exception &e )
      {
        std::lock_guard<mutex> lock( *m );
        *rcode = -1;
        *result = e.what();
      }
      
      if( !SpecUtils::remove_file( tmpfilename ) )
      {
        cerr << "\n\nFailed to remove temporary file: '" << tmpfilename << "'\n\n";
        assert( 0 );
      }
      
      WServer *server = WServer::instance();
      if( server )
        server->post( appsession, doUpdateFcn );
    };//commandRunner lamda
    
    boost::asio::post( WServer::instance()->ioService(), commandRunner );
  }//void startExeAnalysis()
#endif
  
  void submitForAnalysis()
  {
    m_status_stack->setCurrentIndex( m_status_stack->indexOf(m_status) );
    m_status->setText( WString::tr("rr-requesting-ana") );

#if( ANDROID || IOS || BUILD_FOR_WEB_DEPLOYMENT )
    startRestAnalysis();
#else
    switch( m_type )
    {
      case ServiceType::Rest:
        startRestAnalysis();
        break;
        
      case ServiceType::Exe:
      {
        const string drf_name = drf();
        const string exe_path = m_url->text().toUTF8();
        shared_ptr<SpecUtils::SpecFile> spec_file = RemoteRid::fileForAnalysis(m_interspec, anaFlags());
        assert( spec_file );
        
        if( !spec_file )
        {
          m_status_stack->setCurrentIndex( m_status_stack->indexOf(m_error) );
          m_error->setText( WString::tr("rr-err-no-spec") );
          
          return;
        }//if( !spec_file )
        
        startExeAnalysis( exe_path, this, drf_name, spec_file, AnalyzedSpectrum(m_interspec, anaFlags()) );
        break;
      }//case ServiceType::Exe:
    }//switch( m_type )
#endif //#if( ANDROID || IOS || BUILD_FOR_WEB_DEPLOYMENT ) / else
  }//void submitForAnalysis()


#if( !ANDROID && !IOS && !BUILD_FOR_WEB_DEPLOYMENT )
  void receiveExeDrfInfo( std::shared_ptr<int> success, std::shared_ptr<string> result, std::shared_ptr<std::mutex> m )
  {
    assert( success && result && m );
    if( !success || !result || !m )
      return;

    WApplication * const app = WApplication::instance();
    assert( app );
    if( !app )
      return;

    std::lock_guard<mutex> lock( *m );
    
    const int successval = *success;
    const string &res = *result;
    if( successval == 0 )
    {
      string json = "{\"Options\":[{\"name\":\"drf\","
                        "\"possibleValues\":" + res + "}]}";
      handleInfoResponse( json );
    }else
    {
      handleInfoResponseError( res );
    }

    app->triggerUpdate();
  }//void receiveExeDrfInfo( std::shared_ptr<string> result )
  
  
  void requestExeInfo()
  {
    const string exe_path = m_url->text().toUTF8();

    WApplication * const app = WApplication::instance();
    if( !app )
    {
      assert( 0 );
      return;
    }
    const string appsession = app->sessionId();
    auto result = std::make_shared<string>();
    auto success = std::make_shared<int>(0);
    auto m = make_shared<mutex>();
    // Wt4: the worker re-posts this to the session thread; this widget may be destroyed (Remote RID
    //  window closed) by then.  Re-resolve via findById() instead of capturing a raw `this` (thread-safe).
    const string thisid = id();
    auto doUpdateFcn = std::function<void()>( [thisid, success, result, m, number = m_info_request_number](){
      ExternalRidWidget *self = dynamic_cast<ExternalRidWidget *>( wApp->domRoot() ? wApp->domRoot()->findById(thisid) : nullptr );
      if( self && (self->m_info_request_number == number) )
        self->receiveExeDrfInfo( success, result, m );
    } );
    
    auto commandRunner = [exe_path,doUpdateFcn,result,success,m,appsession](){
      try
      {
        vector<string> args{"--command-line", "--out-format", "json", "--drfs"};
        string drfs = run_external_command( exe_path, args );
        SpecUtils::trim( drfs );
        
        if( drfs.empty() )
          throw runtime_error( "No output from running executable." );
        
        std::lock_guard<mutex> lock( *m );
        *success = 0;
        *result = drfs;
      }catch( std::exception &e )
      {
        std::lock_guard<mutex> lock( *m );
        *success = -1;
        *result = e.what();
      }
      
      WServer *server = WServer::instance();
      if( server )
        server->post( appsession, doUpdateFcn );
    };//commandRunner lamda
    
    boost::asio::post( WServer::instance()->ioService(), commandRunner );
  }//void requestExeInfo()
#endif //#if( !ANDROID && !IOS && !BUILD_FOR_WEB_DEPLOYMENT )
  
  void requestServiceInfo()
  {
    m_info_request_number += 1;
    m_retrieve_drfs_btn->disable();
    m_status_stack->setCurrentIndex( m_status_stack->indexOf(m_status) );
    m_result->setText( "" );
    m_error->setText( "" );
    m_status->setText( WString::tr("rr-requesting-service-info") );
    m_current_drf_index = -1;
    m_drf_select->clear();

#if( !ANDROID && !IOS && !BUILD_FOR_WEB_DEPLOYMENT )
    switch( m_type )
    {
      case ServiceType::Rest:
        requestRestServiceInfo();
        break;
        
      case ServiceType::Exe:
        requestExeInfo();
        break;
    }//switch( m_type )
#else
    requestRestServiceInfo();
#endif
  }//void requestServiceInfo()
  
  
  void handleInfoResponse( const std::string &msg )
  {
    m_current_drf_index = -1;
    m_drf_select->clear();
    
    try
    {
      /*
       // The message returned will look like:
      {"Options":
       [{"comment":"Optional name of the Detector Response Function.",
         "name":"drf",
         "possibleValues":["auto","Detective-EX","Detective-EX100",...],
         "required":false,
         "type":"Enumerated"
        },{
         "comment": "Optional array of integer...",
         "name":"foregroundSampleNumbers",
         "required":false,
         "type":"Array of integers"
        },{
         "comment":"Optional array of integer...",
         "name":"backgroundSampleNumbers",
         "required":false,
         "type":"Array of integers"
       },{
         "comment":"Synthesize the background...",
         "name":"synthesizeBackground",
         "required":false,
         "type":"Boolean"
       }],
       "comment":"To make an analysis request, you must POST to /v1/Analysis Using multipart/form-data...",
       "versions":{"ApiInterface":"v1","analysis":"GADRAS 19.2.3","compileDate":"Jul  7 2022"}}
*/
      Json::Object result;
      Json::parse( msg, result );
      
      if( !result.contains("Options") )
        throw runtime_error( "No 'Options' component to service info." );
      
      const Json::Array &options = result["Options"];
      
      vector<string> drfs;
      
      for( Wt::Json::Array::const_iterator iter = options.begin();
          iter != options.end(); ++iter )
      {
        const Wt::Json::Object &option = *iter;
        if( !option.contains("name") || !option.contains("possibleValues") )
        {
          cerr << "JSON option does not contain 'name' or 'possibleValues' keys???" << endl;
          continue;
        }
        
        const Json::Value &name = option.get("name");
        const std::string &namestr = name;
        if( namestr != "drf" )
          continue;

        //const std::string &

        const Json::Array &possibleValues = option.get("possibleValues");
        for( size_t i = 0; i < possibleValues.size(); ++i )
        {
          const Json::Value &value = possibleValues[i];
          if( value.type() != Wt::Json::Type::String)
             continue;
             
          const WString val = value;
          const string val_utf8 = val.toUTF8();
          
          // We'll limit the DRF name to 64 characters (arbitrary length)
          if( val_utf8.size() < 64 )
            drfs.push_back( val_utf8 );
          else
            cerr << "A DRF was unexpectedly long: '" << val_utf8 << "' and wont be used." << endl;
        }//for( loop over DRF
        
        // We dont need any more values
        break;
      }//for( iterate over JSON entries );
      
      
      string infotxt;
      if( result.contains("versions") )
      {
        const Wt::Json::Object &versions = result.get("versions");
        for( const string &name : versions.names() )
        {
          const WString val = versions.get(name).toString();
          infotxt += Wt::Utils::htmlEncode( name ) + ": "
                   + Wt::Utils::htmlEncode( val.toUTF8() ) + "<br />";
        }
      }//if( result.contains("versions") )
      
      // We'll limit the number of DRFs, to 75 (arbitrary)
      if( drfs.size() > 75 )
      {
        cerr << "There were " << drfs.size() << " DRFs - only using the firs 75." << endl;
        drfs.resize( 75 );
      }
      
      for( const string &v : drfs )
      {
        //cout << "DRF: " << v << endl;
        m_drf_select->addItem( v );
      }
      
      m_status_stack->setCurrentIndex( m_status_stack->indexOf(m_status) );
      m_status->setText( infotxt );
      m_drf_stack->setCurrentIndex( 1 );
    }catch( std::exception &e )
    {
      m_current_drf_index = -1;
      m_drf_select->clear();
      m_retrieve_drfs_btn->enable();
      m_status_stack->setCurrentIndex( m_status_stack->indexOf(m_error) );
      m_result->setText( "" );
      m_status->setText( "" );
      m_error->setText( WString::tr("rr-error-parsing-service-info").arg( Wt::Utils::htmlEncode(std::string(e.what())) ) );
    }//try / catch
  }//void handleInfoResponse()
  
  
  void handleInfoResponseError( std::string msg )
  {
    WString errtxt = WString::fromUTF8( Wt::Utils::htmlEncode(msg) );
    m_current_drf_index = -1;
    m_drf_select->clear();
    m_drf_stack->setCurrentIndex( 0 );
    m_retrieve_drfs_btn->enable();
    m_result->setText( "" );
    m_status->setText( "" );

    if( SpecUtils::icontains( msg , "Failed to fetch") //chrome
       || SpecUtils::icontains( msg , "Load failed")   //Safari
       || SpecUtils::icontains( msg , "NetworkError when attempting") ) //Firefox
    {
      errtxt = WString::tr("rr-incorrect-url");
    }

    m_error->setText( WString::tr("rr-err-requesting-service-info").arg(errtxt) );
    m_status_stack->setCurrentIndex( m_status_stack->indexOf(m_error) );
  }//void handleInfoResponseError()

  
  static void generateResultHtml( WStringStream &rslttxt, const ExternalRidResults &results )
  {
    const bool useBq = UserPreferences::preferenceValue<bool>( "DisplayBecquerel", InterSpec::instance() );
    
    rslttxt << "<table class=\"ResultTable\"><tbody>\n"
    << "\t<tr>"
    << "\t\t<th>Nuclide</th>\n"
    << "\t\t<th>Confidence</th>\n"
    << "\t\t<th>Category</th>\n";
    
    if( SpecUtils::iequals_ascii(results.analysisType, "Simple")
       || SpecUtils::icontains(results.analysisType, "NotSpecified")
       || results.analysisType.empty() )
    {
      rslttxt << "\t\t<th>Count Rate</th>\n";
    }else
    {
      rslttxt << "\t\t<th>Max CPS</th>\n";
    }
    
    rslttxt << "\t</tr>";
    
    if( results.isotopes.empty() )
    {
      rslttxt << "\t<tr>"
      << "\t\t<td colspan=\"4\" style=\"text-align: center; vertical-align: middle;\">None Found</td>\n\t</tr>\n";
    }else
    {
      const size_t nres = results.isotopes.size();
      
      for( const ExternalRidIsotope &res_iso : results.isotopes )
      {
        const string &iso = res_iso.name;
        string type = res_iso.type;
        string conf = res_iso.confidenceStr;
        const float count_rate = res_iso.countRate;
        
        if( conf == "H" )
          conf = "High";
        else if( conf == "F" )
          conf = "Fair";
        else if( conf == "L" )
          conf = "Low";
        else
          cerr << "Unknown confidence '" << conf << "' for nuclide " << iso << endl;
        
        char buffer[64] = { '\0' };
        if( count_rate < 1.0E-7 )  //FLT_EPSILON is usually 1.19209e-07
          snprintf( buffer, sizeof(buffer), "--" );
        else
          snprintf( buffer, sizeof(buffer), "%.4g", count_rate );
        
        rslttxt << "\t<tr>\n"
        <<"\t\t<td>" << Wt::Utils::htmlEncode(iso) << "</td>\n"
        <<"\t\t<td>" << Wt::Utils::htmlEncode(conf) << "</td>\n"
        <<"\t\t<td>" << Wt::Utils::htmlEncode(type) << "</td>\n"
        <<"\t\t<td>" << std::string(buffer) << "</td>\n"
        <<"\t</tr>\n";
      }//for( size_t i = 0; i < nres; ++i )
    }//if( output.isotope_names.empty() ) / else
    
    rslttxt << "</tbody></table>";
    
    if( results.code != 0 )
      rslttxt << "<div class=\"ResultChi2\">Result Code: " << results.code << "</div>";
    
    string dose_str;
    if( results.estimatedDose > 0 )
    {
      dose_str = "&gamma; dose="
                 + PhysicalUnits::printToBestEquivalentDoseRateUnits( results.estimatedDose, 1, useBq )
                 + ", ";
    }
    
    if( (results.chi2 > 0.0001f) && (results.isotopes.size() > 0) )
    {
      char buffer[64] = { '\0' };
      snprintf( buffer, sizeof(buffer), "%.2f", results.chi2 );
      rslttxt << "<div class=\"ResultChi2\">"
              << dose_str
              << "&chi;<sup>2</sup>=" << std::string(buffer)
              << ", DRF:&nbsp;" << Wt::Utils::htmlEncode(results.drf)
              << "</div>";
    }else
    {
      rslttxt << "<div class=\"ResultChi2\">"
              << dose_str
              << "DRF:&nbsp;" << Wt::Utils::htmlEncode(results.drf)
              << "</div>";
    }//if( output.chi_sqr > 0.0f )
    
    if( !results.analysisWarnings.empty() )
    {
      rslttxt << "<div class=\"AnaWarnings\">\n";
      for( const string &warning : results.analysisWarnings )
        rslttxt << "<div>" << Wt::Utils::htmlEncode(warning) << "</div>\n";
      rslttxt << "</div>\n";
    }//if( result.contains("analysisWarnings") )
  }//void generateResultHtml( WStringStream &rslttxt, const FullSpecResults &results )
  
  
  void handleResultResponse( const std::string &msg )
  {
    m_submit->enable();
    
    shared_ptr<ExternalRidResults> results = make_shared<ExternalRidResults>();
    try
    {
      *results = json_to_results( msg );
    }catch( std::exception &e )
    {
      m_error->setText( "Error parsing analysis results: " + Wt::Utils::htmlEncode(std::string(e.what())) );
      m_status_stack->setCurrentIndex( m_status_stack->indexOf(m_error) );
      return;
    }

    try
    {
      if( !results->errorMessage.empty() )
        throw runtime_error( "Analysis service returned error message: " + results->errorMessage );

      WStringStream rslttxt;
      rslttxt << "<div class=\"ResultLabel\">Results:</div>";
      generateResultHtml( rslttxt, *results );

      m_result->setText( rslttxt.str() );
      m_status_stack->setCurrentIndex( m_status_stack->indexOf(m_result) );

      m_interspec->externalRidResultsRecieved().emit( results );
    }catch( std::exception &e )
    {
      m_error->setText( Wt::Utils::htmlEncode(std::string(e.what())) );
      m_status_stack->setCurrentIndex( m_status_stack->indexOf(m_error) );
    }
  }//void handleResultResponse()
  
  
  void handleResultResponseError( std::string msg )
  {
    m_submit->enable();
    m_result->setText( "" );
    m_status->setText( "" );

    if( SpecUtils::icontains( msg , "Failed to fetch") //chrome
       || SpecUtils::icontains( msg , "Load failed")   //Safari
       || SpecUtils::icontains( msg , "NetworkError when attempting") ) //Firefox
    {
      msg = "incorrect URL or no internet.";
    }

    m_error->setText( Wt::Utils::htmlEncode(msg) );
    m_status_stack->setCurrentIndex( m_status_stack->indexOf(m_error) );
  }//void handleResultResponseError()
  
  ServiceType serviceType() const
  {
    return m_type;
  }
  
  string url() const
  {
    return m_url->text().toUTF8();
  }
  
  bool alwaysAutoCallAnalysis() const
  {
    return m_alwaysDoAnalysisCb->isChecked();
  }
  
  bool showDialogForAutoCalledResults() const
  {
    if( !m_alwaysDoAnalysisCb->isChecked() )
      return false;
    return m_autoAnaInDialog->isChecked();
  }
  
  bool isValidUrl()
  {
#if( !ANDROID && !IOS && !BUILD_FOR_WEB_DEPLOYMENT )
    switch( m_type )
    {
      case ServiceType::Rest:
      {
        switch( m_url->validate() )
        {
          case Wt::ValidationState::Invalid:
          case Wt::ValidationState::InvalidEmpty:
            return false;

          case Wt::ValidationState::Valid:
            return RemoteRid::isValidRestUrl( m_url->text().toUTF8() );
        }//switch( m_url->validate() )
        
        break;
      }//case ServiceType::Rest:
        
        
      case ServiceType::Exe:
      {
        string url = m_url->text().toUTF8();
        try
        {
          return AppUtils::locate_file(url, false, 0, true) && is_executable_file(url);
        }catch( std::exception & )
        {
          return false;
        }

        assert( 0 );
        break;
      }//case ServiceType::Exe:
    }//switch( m_type )
#else
    switch( m_url->validate() )
    {
      case Wt::ValidationState::Invalid:
      case Wt::ValidationState::InvalidEmpty:
        return false;

      case Wt::ValidationState::Valid:
        return RemoteRid::isValidRestUrl( m_url->text().toUTF8() );
    }//switch( m_url->validate() )
#endif

    assert( 0 );
    return false;
  }//bool isValidUrl()
  
  
  void urlChanged()
  {
    m_status_stack->setCurrentIndex( m_status_stack->indexOf(m_status) );
    m_result->setText( "" );
    m_error->setText( "" );
    m_status->setText( "" );
    m_current_drf_index = -1;
    m_drf_select->clear();
    m_drf_stack->setCurrentIndex( 0 );
      
    const WString new_url = m_url->text();
    const WString old_url = m_prev_url;
    m_prev_url = new_url;
    if( new_url != old_url )
      m_info_request_number += 1;
    
    auto spec = m_interspec->displayedHistogram(SpecUtils::SpectrumType::Foreground);
    
    const bool validUrl = isValidUrl();
    WString errmsg;
    switch( m_type )
    {
      case ServiceType::Rest:
      {
        errmsg = WString::tr("rr-invalid-url");
        break;
      }//case ServiceType::Rest:
        
      case ServiceType::Exe:
      {
        errmsg = WString::tr("rr-invalid-exe-path");
        
        const char *invalid_style_class = "Wt-invalid";
        if( validUrl )
          m_url->removeStyleClass(invalid_style_class);
        else if( !m_url->hasStyleClass(invalid_style_class) )
          m_url->addStyleClass(invalid_style_class);
        break;
      }//case ServiceType::Exe:
    }//switch( m_type )
    
    
    if( validUrl )
    {
      const string url = m_url->text().toUTF8();
      
      m_submit->setHidden( !spec || url.empty() );
      m_retrieve_drfs_btn->setHidden( !spec || url.empty() );
      m_retrieve_drfs_btn->setEnabled( spec && !url.empty() );
      
      if( !url.empty() )
        setMostRecentUrl( url );
      
      m_submit->enable();
    }else
    {
      m_submit->hide();
      m_retrieve_drfs_btn->hide();
      m_retrieve_drfs_btn->disable();
      m_status->setText( errmsg );
      m_submit->disable();
    }//if( !validUrl ) / else
    
    if( m_rest_interface )
    {
      m_rest_interface->setAnaFlags( anaFlags() );
      m_rest_interface->setDrf( drf() );
    }
    
    UndoRedoManager *undoRedo = UndoRedoManager::instance();
    if( (new_url != old_url) && undoRedo && undoRedo->canAddUndoRedoNow() )
    {
      const bool isexe = (m_type == ServiceType::Exe);
      
      auto undo_redo = [new_url,old_url,isexe]( const bool is_undo ){
        InterSpec *viewer = InterSpec::instance();
        RemoteRid *rid = viewer ? viewer->remoteRid() : nullptr;
        
        RestRidImp::ExternalRidWidget *tool = rid->restRidTool();
#if( !ANDROID && !IOS && !BUILD_FOR_WEB_DEPLOYMENT )
        if( isexe )
          tool = rid->exeRidTool();
#endif
        if( !tool )
          return;
        
        const WString &url = is_undo ? old_url : new_url;
        tool->m_url->setText( url );
        tool->setMostRecentUrl( url.toUTF8() );
        tool->urlChanged();
      };//undo_redo
      
      auto undo = [undo_redo](){ undo_redo(true); };
      auto redo = [undo_redo](){ undo_redo(false); };
      undoRedo->addUndoRedoStep( std::move(undo), std::move(redo), "Update External RID URL" );
    }//if( undo )
  }//urlChanged()
  
  
  void handleUserChangedDrf()
  {
    if( m_rest_interface )
    {
      m_rest_interface->setAnaFlags( anaFlags() );
      m_rest_interface->setDrf( drf() );
    }//if( m_rest_interface )
    
    const int new_drf_index = m_drf_select->currentIndex();
    const int prev_drf_index = m_current_drf_index;
    m_current_drf_index = new_drf_index;
    
    UndoRedoManager *undoRedo = UndoRedoManager::instance();
    if( (new_drf_index != prev_drf_index) && undoRedo && undoRedo->canAddUndoRedoNow() )
    {
      const bool isexe = (m_type == ServiceType::Exe);
      
      auto undo_redo = [new_drf_index,prev_drf_index,isexe]( const bool is_undo ){
        InterSpec *viewer = InterSpec::instance();
        RemoteRid *rid = viewer ? viewer->remoteRid() : nullptr;
        
        RestRidImp::ExternalRidWidget *tool = rid->restRidTool();
#if( !ANDROID && !IOS && !BUILD_FOR_WEB_DEPLOYMENT )
        if( isexe )
          tool = rid->exeRidTool();
#endif
        if( !tool )
          return;
        
        const int nitems = tool->m_drf_select->count();
        const int index = is_undo ? prev_drf_index : new_drf_index;
        if( index < nitems )
          tool->m_drf_select->setCurrentIndex( index );
      };
      
      auto undo = [undo_redo](){ undo_redo(true); };
      auto redo = [undo_redo](){ undo_redo(false); };
      undoRedo->addUndoRedoStep( std::move(undo), std::move(redo), "Change External RID DRF" );
    }//if( undo )
  }//void handleUserChangedDrf()
  
  
  void displayedSpectrumChanged()
  {
    m_result->setText( "" );
    m_error->setText( "" );
    m_status->setText( "" );
    m_status_stack->setCurrentIndex( m_status_stack->indexOf(m_status) );
    
    string url = m_url->text().toUTF8();
    if( !isValidUrl() )
      url = "";
    
    auto spec = m_interspec->displayedHistogram(SpecUtils::SpectrumType::Foreground);
    if( !spec || url.empty() )
    {
      m_submit->setHidden( true );
      m_onlyDisplayedSamples->setHidden( true );
      
      if( !spec )
        m_status->setText( "No spectrum displayed to submit." );
      else if( url.empty() )
        m_status->setText( "Entered URL looks to be invalid." );
    }else
    {
      m_submit->setHidden( false );
      m_status->setText( "Click &quot;Submit Analysis&quot; to get RIID results." );
      
      auto m = m_interspec->measurment(SpecUtils::SpectrumType::Foreground);
      m_onlyDisplayedSamples->setHidden( !m || !m->passthrough() );
    }
    
    if( m_rest_interface )
    {
      m_rest_interface->setAnaFlags( anaFlags() );
      m_rest_interface->setDrf( drf() );
    }
  }//void displayedSpectrumChanged()
  
  
public:
  string drf() const
  {
    if( (m_drf_select->currentIndex() < 0) || !m_drf_select->count() )
      return "auto";
    
    return m_drf_select->currentText().toUTF8();
  }//string drf() const
  
};//ExternalRidWidget



RestRidInterface::RestRidInterface( InterSpec *viewer )
: Wt::WContainerWidget(),
m_info_response_signal( this, "info_response", false ),
m_info_error_signal( this, "info_error", false ),
m_analysis_results_signal( this, "analysis_results", false ),
m_analysis_error_signal( this, "analysis_error", false ),
m_resource( addChild( std::make_unique<RestRidInputResource>(viewer) ) ),
m_analysis_number( 0 ),
m_analyzed(),
m_auto_number( 0 )
{
  setPositionScheme( PositionScheme::Absolute ); //or Fixed
  setWidth( 0 );
  setHeight( 0 );
}


void RestRidInterface::setAnaFlags( Wt::WFlags<RemoteRid::AnaFileOptions> flags )
{
  m_resource->setAnaFlags( flags );
}

void RestRidInterface::setDrf( const string &drf )
{
  m_resource->setDrf( drf );
}

void RestRidInterface::startRestAnalysis( const string ana_service_url )
{
  m_analyzed = m_resource->prepareFile();
  m_analysis_number += 1;
  const string number_literal = std::to_string( m_analysis_number );
  
  const string &resource_url = m_resource->url();
  const string analysis_url = WString::fromUTF8( ana_service_url + "/analysis" ).jsStringLiteral('\'');
  const string resource_url_literal = WString::fromUTF8( resource_url ).jsStringLiteral('\'');
  
  // Note: the JS is defined in the C++ to avoid having a separate JS file that will end up being
  // packaged in builds that wont use it (i.e., most InterSpec builds); I dont like having various
  // `fetch` commands around that can call off of localhost; if nothing else this is a bad look.
  WStringStream js;
  js <<
  "\n(function(){"
  "let sendAnaRequest = function(formData){\n"
  "  fetch(" << analysis_url << ", {method: 'POST', body: formData})\n"
  "    .then(response => {\n"
  "       if( !response.ok ) {\n"
  "         throw new Error('Server returned status ' + response.status);\n"
  "       }\n"
  // We could require server to declare content JSON, but we wont for the moment
  //"       const contentType = response.headers.get('content-type');\n"
  //"       if( !contentType || !contentType.includes('application/json') ){\n"
  //"         throw new TypeError('Server did not return JSON');\n"
  //"       }\n"
  "       return response.json();\n"
  "   })\n"
  "    .then(json_results => {\n"
  //"      console.log( 'Got JSON analysis response:', json_results );\n"
  "      const result_str = JSON.stringify(json_results);\n"
  "      " << m_analysis_results_signal.createCall({"result_str", number_literal}) << "\n"
  "    })\n"
  "  .catch( error => {\n"
  "    console.error( 'Error retrieving results from server:', error);\n"
  "    const error_str = 'Error retrieving results from server: ' + error.toString();\n"
  "  " << m_analysis_error_signal.createCall({"error_str", number_literal}) << ";\n"
  "  });\n"
  "};\n";
  
  js <<
  "\n"
  "fetch(" << resource_url_literal << ", {method: 'POST'})\n"
  "  .then( response => response.formData() )\n"
  "  .then( data => {\n"
  //"  console.log( 'Got FormData wt app!' );\n"
  "    sendAnaRequest(data);\n"
  "  })\n"
  "  .catch( error => {\n"
  "    console.error( 'Error getting analysis input:', error);\n"
  "    const error_str = 'Error getting analysis input:' + error.toString();\n"
  "    " << m_analysis_error_signal.createCall({"error_str", number_literal}) << ";\n"
  "});\n})();";
  
  doJavaScript( js.str() );
}//void startRestAnalysis()

void RestRidInterface::requestRestServiceInfo( const string url, const int request_number )
{
  WStringStream js;
  const string number_literal = std::to_string( request_number );
  const string info_url = WString::fromUTF8( url + "/info" ).jsStringLiteral('\'');
  
  js <<
  "fetch(" << info_url << ", {method: 'POST'})\n"
  "  .then( response => response.json() )\n"
  "  .then( data => {\n"
//            << "console.log( 'Got service info data:', data );"
  "    const data_str = JSON.stringify(data);\n"
  "    " << m_info_response_signal.createCall({"data_str", number_literal}) << ";\n"
  "  })\n"
  "  .catch( error => {\n"
  "  console.error( 'Error retrieving info:', error);\n"
  "  const error_str = error.toString();\n"
  "  " << m_info_error_signal.createCall({"error_str", number_literal}) << ";\n"
  "});";
  
  doJavaScript( js.str() );
}//void requestRestServiceInfo()



bool RestRidInterface::isCurrent( const int analysis_number ) const
{
  return (analysis_number == m_analysis_number) && m_analyzed.isDisplayed()
         && (!m_auto_number || (m_auto_number == InterSpec::instance()->lastAutoRemoteRidNumber()));
}


void RestRidInterface::deleteSelfForToast()
{
  // Function called after a RestRidInterface object has served its purpose in getting a
  //  result back (or an error) for a "Toast" notification analysis (e.g., RID ana performed when
  //  spectrum is changed in InterSpec).
  //
  // We could leave the RestRidInterface in the DOM, and just update its ana flags and URL, but
  //  for the moment, we'll just delete the widget after its intended use... although I *think*
  //  we should always get a call-back for success or failure is the case, I'm not 100% certain
  //  ... need to do some more testing
  
  const string rest_id = id();
  RestRidInterface *instance = this;
  
  // I think its fine to just call `delete this`, but we'll do a little delay, "just because"
  WServer::instance()->schedule( std::chrono::milliseconds(1000), wApp->sessionId(), [rest_id, instance](){
    assert( wApp );
    WWidget *w = wApp->domRoot()->findById( rest_id );
    RestRidInterface *ww = dynamic_cast<RestRidInterface *>( w );
    
    // IF the user did a "Clear Session..." the widget could already be deleted
    if( ww && (ww == instance) )
    {
      // Wt4_TODO: In Wt 4, deleting a widget directly via 'delete' is not preferred;
      //           use removeWidget on the parent instead.  However, domRoot is the parent here,
      //           so we use removeWidget to let unique_ptr handle deletion.
      auto owner = static_cast<Wt::WContainerWidget *>(wApp->domRoot())->removeWidget( instance );
      (void)owner; // owner goes out of scope here, deleting the widget
    }
    else
      cerr << "When deleting RestRidInterface, got w = " << w << ", ww = " << ww << ", instance = " << instance << endl;
  } );
}//deleteSelfForToast()

void RestRidInterface::handleAutoAnaResultSuccess( string response, int analysis_number )
{
  auto result = std::make_shared<string>( response );
  auto rcode = std::make_shared<int>( 0 );
  auto m = make_shared<mutex>();
  
  if( isCurrent( analysis_number ) )
    RestRidImp::ExternalRidWidget::displayAutoRidAnaResult( rcode, result, m );
  
  deleteSelfForToast();
}//handleAutoAnaResultSuccess(...)

void RestRidInterface::handleAutoAnaResultFailure( string response, int analysis_number )
{
  auto result = std::make_shared<string>( response );
  auto rcode = std::make_shared<int>( -1 );
  auto m = make_shared<mutex>();
  
  if( isCurrent( analysis_number ) )
    RestRidImp::ExternalRidWidget::displayAutoRidAnaResult( rcode, result, m );
  
  deleteSelfForToast();
}//handleAutoAnaResultFailure(...)



RestRidInputResource::RestRidInputResource( InterSpec *interspec )
: WResource(),
m_flags(),
m_drf( "auto" ),
m_spec_file(),
m_drf_file_mutex{},
m_interspec( interspec )
{
  assert( m_interspec );
  if( !m_interspec )
    throw std::runtime_error( "RestRidInputResource constructed outside of a Wt session" );
}

RestRidInputResource::~RestRidInputResource()
{
  beingDeleted();
}


void RestRidInputResource::setAnaFlags( Wt::WFlags<RemoteRid::AnaFileOptions> flags )
{
  m_flags = flags;
}//void setAnaFlags( Wt::WFlags<RemoteRid::AnaFileOptions> flags )


void RestRidInputResource::setDrf( const std::string &drf )
{
  std::lock_guard<std::mutex> lock( m_drf_file_mutex );
  m_drf = drf;
}


AnalyzedSpectrum RestRidInputResource::prepareFile()
{
  const shared_ptr<const SpecUtils::SpecFile> spec_file = RemoteRid::fileForAnalysis( m_interspec, m_flags );
  assert( spec_file );
  
  std::lock_guard<std::mutex> lock( m_drf_file_mutex );
  m_spec_file = spec_file;
  
  return AnalyzedSpectrum( m_interspec, m_flags );
}//AnalyzedSpectrum prepareFile()


void RestRidInputResource::handleRequest( const Wt::Http::Request &request,
                                         Wt::Http::Response &response )
{

  std::string ana_drf;
  shared_ptr<const SpecUtils::SpecFile> spec_file;

  {// Begin lock on m_drf_file_mutex
    std::lock_guard<std::mutex> lock( m_drf_file_mutex );
    ana_drf = m_drf;
    spec_file = m_spec_file;
  }// End lock on m_drf_file_mutex

  if( !spec_file )
  {
    response.out() << "Error creating spectrum file to send.";
    response.setStatus(500);
    return;
  }//if( !spec_file )

  // Generate some JSON then

  Wt::Json::Object json;
  json["drf"] = WString::fromUTF8(ana_drf);
  if( spec_file && (spec_file->num_measurements() < 2) )
    json["synthesizeBackground"] = true;

  const string options = Wt::Json::serialize(json);
  const string boundary = "InterSpec_MultipartBoundary_InterSpec";
  
  string n42_content;
  if( spec_file )
  {
    stringstream n42strm;
    spec_file->write_2012_N42( n42strm );
    n42_content = n42strm.str();
  }else
  {
    cerr << "RestRidInputResource::handleRequest() logic error: invalid SpecUtils::SpecFile\n";
    n42_content = "No Spectrum";
  }
  
  string body =
  "--" + boundary
  + "\r\nContent-Disposition: form-data; name=\"options\""
  + "\r\nContent-type: application/octet-stream"
  + "\r\n\r\n" + options + "\r\n"
  + "--" + boundary
  
  + "\r\nContent-Disposition: form-data; name=\"foreground\"; filename=\"spectrum.n42\""
  + "\r\nContent-type: application/octet-stream"
  + "\r\n\r\n" + n42_content + "\r\n"
  += "--" + boundary + "--\r\n";
  
  response.setMimeType( "multipart/form-data; boundary=" + boundary );
  response.setContentLength( body.size() );
  
  //cout << "Body:\n\n" << body << "\n\n\n" << endl;
  
  response.out() << body;
}//handleRequest(...)

}//namespace



ExternalRidAuotCallPref RemoteRid::external_rid_call_pref( InterSpec *viewer )
{
  ExternalRidAuotCallPref answer = ExternalRidAuotCallPref::DoNotCall;
  try
  {
    if( !viewer )
      throw runtime_error( "Invalid InterSpec instance" );
    
    const int pref_value = UserPreferences::preferenceValue<int>( "AlwaysCallExternalRid", viewer );
    const auto pref = static_cast<ExternalRidAuotCallPref>( pref_value );
    
    bool valid = false;
    switch( pref )
    {
      case ExternalRidAuotCallPref::DoNotCall:
      case ExternalRidAuotCallPref::AlwaysUseRestWithToast:
      case ExternalRidAuotCallPref::AlwaysUseExeWithToast:
      case ExternalRidAuotCallPref::AlwaysUseRestWithDialog:
      case ExternalRidAuotCallPref::AlwaysUseExeWithDialog:
        answer = pref;
        valid = true;
        break;
      
      //Not using default: to preserve compiler warning if we add a new value and dont get it here
    }//switch( pref )
    
    if( !valid )
      throw runtime_error( "Invalid AlwaysCallExternalRid value (" + std::to_string(pref_value) + ")" );
  }catch( std::exception &e )
  {
    Wt::log("error") << "RemoteRid::external_rid_call_pref: error " << e.what();
  }//try / catch
  
  return answer;
}//ExternalRidAuotCallPref external_rid_call_pref( InterSpec *viewer )


SimpleDialog *RemoteRid::startRemoteRidDialog( InterSpec *viewer,
                                      function<void(AuxWindow *, RemoteRid *)> callback )
{
  assert( viewer );
  if( !viewer )
    return nullptr;
  
  const bool showWarning = UserPreferences::preferenceValue<bool>( "ExternalRidWarn", viewer );
  
  if( !showWarning )
  {
    auto res = RemoteRid::createDialog( viewer );
    if( callback )
      callback( res.first, res.second );
    
    return nullptr;
  }//if( !showWarning )
  
  wApp->useStyleSheet( "InterSpec_resources/RemoteRid.css" );
  
  SimpleDialog *dialog = SimpleDialog::make( "Warning" );
  dialog->addStyleClass( "ExternalRidWarningDialog" );
  dialog->setWidth( 300 );
  
  string warntxt = "<p>Using this feature will send your data to"
#if( !ANDROID && !IOS && !BUILD_FOR_WEB_DEPLOYMENT )
  " either another program on your computer that you will choose, or to"
#endif
  " a remote URL that you will enter.</p>"
  "<p>Are you sure you would like to continue?</p>"
  ;
  WText *txt = dialog->contents()->addNew<WText>( warntxt );
  txt->addStyleClass( "content" );
  txt->setInline( false );

  WCheckBox *cb = dialog->contents()->addNew<WCheckBox>( "Don't show again" );
  cb->addStyleClass( "NoShowAgain DialogOptions" );
  cb->setInline( false );
  
  Wt::WPushButton *btn = dialog->addButton( WString::tr("Cancel"), WidgetUtils::ButtonRole::Dismiss );
  btn->clicked().connect( btn, [callback](){
    if( callback )
      callback( nullptr, nullptr );
  } );
  
  btn = dialog->addButton( WString::tr("Continue"), WidgetUtils::ButtonRole::Affirm );
  btn->clicked().connect( btn, [viewer,callback,cb](){
    if( cb->isChecked() )
      UserPreferences::setPreferenceValue("ExternalRidWarn", false, viewer );
      
    auto res = RemoteRid::createDialog( viewer );
    if( callback )
      callback( res.first, res.second );
  } );
  
  return dialog;
}//void startRemoteRidDialog( viewer, callback )


pair<AuxWindow *, RemoteRid *> RemoteRid::createDialog( InterSpec *viewer )
{
  AuxWindow *window = AuxWindow::make( WString::tr("window-title-external-rid"),
                                    (AuxWindowProperties::DisableCollapse
                                     | AuxWindowProperties::SetCloseable
                                     | AuxWindowProperties::TabletNotFullScreen)
                                    );
  
  WPushButton *close = window->addCloseButtonToFooter();
  close->clicked().connect( window, &AuxWindow::hide );
  window->addHelpInFooter( window->footer(), "external-rid" );
  
  RemoteRid *w = window->contents()->addNew<RemoteRid>( viewer );
  
  window->resizeToFitOnScreen();
  window->centerWindowHeavyHanded();
  
  
#if( USE_QR_CODES )
  WPushButton *qr_btn = window->footer()->addNew<WPushButton>();
  qr_btn->setText( "QR Code" );
  qr_btn->setIcon( "InterSpec_resources/images/qr-code.svg" );
  qr_btn->setStyleClass( "LinkBtn DownloadBtn DialogFooterQrBtn" );
  qr_btn->clicked().preventPropagation();
  qr_btn->clicked().connect( qr_btn, [w](){
    try
    {
      const string url = "interspec://remoterid/?" + Wt::Utils::urlEncode(w->encodeStateToUrl());
      QrCode::displayTxtAsQrCode( url, "Remote-RID State", "Current Remote-RID state." );
    }catch( std::exception &e )
    {
      passMessage(WString::tr("app-qr-err").arg(e.what()), WarningWidget::WarningMsgHigh );
    }
  } );
#endif //USE_QR_CODES
  
  return { window, w };
}//RemoteRid::createDialog(...)


RemoteRid::RemoteRid( InterSpec *viewer )
: WContainerWidget(),
  m_interspec( viewer ),
  m_rest_rid( nullptr )
#if( !ANDROID && !IOS && !BUILD_FOR_WEB_DEPLOYMENT )
  , m_menu( nullptr )
  , m_exe_rid( nullptr )
#endif
{
  assert( viewer );
  if( !viewer )
    return;
 
  wApp->useStyleSheet( "InterSpec_resources/RemoteRid.css" );
  viewer->useMessageResourceBundle( "RemoteRid" );
  
  addStyleClass( "RemoteRid" );
  
  WGridLayout *layout = setLayout( std::make_unique<WGridLayout>() );
  layout->setVerticalSpacing( 0 );
  layout->setHorizontalSpacing( 0 );
  layout->setRowStretch( 0, 1 );


#if( !ANDROID && !IOS && !BUILD_FOR_WEB_DEPLOYMENT )
  auto stackOwner = std::make_unique<WStackedWidget>();
  WStackedWidget *stack = stackOwner.get();
  stack->addStyleClass( "UseInfoStack" );
  stack->setOverflow( Wt::Overflow::Auto );

  WAnimation animation( Wt::AnimationEffect::Fade, Wt::TimingFunction::Linear, 200 );
  stack->setTransitionAnimation( animation, true );

  m_menu = layout->addWidget( std::make_unique<WMenu>( stack ), 0, 0, Wt::AlignmentFlag::Left );
  //const bool is_phone = m_interspec->isPhone();
  //const char *style_class = is_phone ? "VerticalNavMenuPhone HeavyNavMenuPhone"
  //                                   : "VerticalNavMenu HeavyNavMenu SideMenu";
  const char * const style_class = "VerticalNavMenu HeavyNavMenu SideMenu";
  m_menu->addStyleClass( style_class );


  {
    auto restRidOwner = std::make_unique<RestRidImp::ExternalRidWidget>( RestRidImp::ExternalRidWidget::ServiceType::Rest, this, viewer );
    WMenuItem *item = m_menu->addItem( "Remote URL", std::move(restRidOwner), ContentLoading::Eager );
    m_rest_rid = dynamic_cast<RestRidImp::ExternalRidWidget *>( item->contents() );
    item->clicked().connect( this, [item,this](){
      m_menu->select( item );
      item->triggered().emit( item );
    } );
  }

  {
    auto exeRidOwner = std::make_unique<RestRidImp::ExternalRidWidget>( RestRidImp::ExternalRidWidget::ServiceType::Exe, this, viewer );
    WMenuItem *item = m_menu->addItem( "Executable", std::move(exeRidOwner), ContentLoading::Eager );
    m_exe_rid = dynamic_cast<RestRidImp::ExternalRidWidget *>( item->contents() );
    item->clicked().connect( this, [item,this](){
      m_menu->select( item );
      item->triggered().emit( item );
    } );
  }


  layout->setContentsMargins( 9, 0, 9, 0 );

  layout->addWidget( std::move(stackOwner), 0, 1 );
  layout->setColumnStretch( 1, 1 );
  
  // If we have it setup to always call the EXE, then show this tab, otherwise show REST tab.
  const auto pref_value = RemoteRid::external_rid_call_pref( m_interspec );
  
  switch( pref_value )
  {
    case ExternalRidAuotCallPref::DoNotCall:
      break;
      
    case ExternalRidAuotCallPref::AlwaysUseRestWithToast:
    case ExternalRidAuotCallPref::AlwaysUseRestWithDialog:
      m_menu->select( 0 );
      break;
      
    case ExternalRidAuotCallPref::AlwaysUseExeWithToast:
    case ExternalRidAuotCallPref::AlwaysUseExeWithDialog:
      m_menu->select( 1 );
      break;
  }//switch( prev_value )
  
  
  UndoRedoManager *undoRedo = UndoRedoManager::instance();
  if( undoRedo )
  {
    m_menu->itemSelected().connect( this, [](){
      UndoRedoManager *undoRedo = UndoRedoManager::instance();
      if( !undoRedo || !undoRedo->canAddUndoRedoNow() )
        return;
      auto undo_redo = [](){
        InterSpec *viewer = InterSpec::instance();
        RemoteRid *rid = viewer ? viewer->remoteRid() : nullptr;
        if( rid && rid->m_menu )
          rid->m_menu->select( rid->m_menu->currentIndex() ? 0 : 1 );
      };
      undoRedo->addUndoRedoStep( undo_redo, undo_redo, "Change RID location menu" );
    } );
  }//if( undoRedo )
  
#else
  layout->setContentsMargins( 0, 0, 0, 0 );
  layout->setColumnStretch( 0, 1 );
  {
    auto restRidOwner = std::make_unique<RestRidImp::ExternalRidWidget>( RestRidImp::ExternalRidWidget::ServiceType::Rest, this, viewer );
    m_rest_rid = layout->addWidget( std::move(restRidOwner), 0, 0 );
  }
#endif
}//RemoteRid constructor



std::shared_ptr<SpecUtils::SpecFile> RemoteRid::fileForAnalysis( InterSpec *interspec,
                                                              const WFlags<AnaFileOptions> flags )
{
  try
  {
    if( !interspec )
      return nullptr;
    
    shared_ptr<const SpecMeas> foreground_file = interspec->measurment(SpecUtils::SpectrumType::Foreground);
    if( !foreground_file )
      return nullptr;
    
    
    auto answer = make_shared<SpecUtils::SpecFile>( *foreground_file );
    
    
    // Get rid of some information the external service doesnt need
    auto clear_meta_info = []( shared_ptr<SpecUtils::SpecFile> &spec ){
    
      const int64_t us_in_yr = static_cast<int64_t>( PhysicalUnits::year * 1.0E6 );
      std::random_device generator;
      std::uniform_int_distribution<int64_t> distribution( -us_in_yr, us_in_yr );
      
      const int64_t random_offset_us = distribution( generator );
      const SpecUtils::time_point_t::duration random_offset = std::chrono::microseconds(random_offset_us);
      assert( chrono::duration_cast<chrono::microseconds>(random_offset).count() >= -us_in_yr );
      assert( chrono::duration_cast<chrono::microseconds>(random_offset).count() <= us_in_yr );
      
      spec->set_instrument_id( "" );
      spec->set_uuid( "" );
      spec->set_measurement_location_name( "" );
      spec->set_parse_warnings( {} );
      spec->set_filename( "" );
      spec->set_remarks( {} );
      spec->set_detectors_analysis( {} );
      spec->clear_multimedia_data();
      
      for( const auto &m : spec->measurements() )
      {
        spec->set_title( "", m );
        spec->set_remarks( {}, m );
        
        const SpecUtils::time_point_t start_time = m->start_time();
        if( !SpecUtils::is_special(start_time) )
          spec->set_start_time( start_time + random_offset, m );
        
        if( m->has_gps_info() )
          spec->set_position( -999.9, -999.9, SpecUtils::time_point_t{}, m );
      }//for( const auto &m : spec->measurements() )
    };//clear_meta_info lambda
    
    
    if( foreground_file->passthrough() && !flags.test(OnlyDisplayedSearchSamples) )
    {
      clear_meta_info( answer );
      return answer;
    }
    
    answer->remove_measurements( answer->measurements() );
    
    auto disp_fore = interspec->displayedHistogram(SpecUtils::SpectrumType::Foreground);
    if( !disp_fore )
      return nullptr;
    
    auto fore = make_shared<SpecUtils::Measurement>( *disp_fore );
    fore->set_source_type(SpecUtils::SourceType::Foreground);
    
    auto disp_back = interspec->displayedHistogram(SpecUtils::SpectrumType::Background);
    
    answer->add_measurement( fore, !disp_back );
    if( disp_back )
    {
      auto back = make_shared<SpecUtils::Measurement>( *disp_back );
      back->set_source_type( SpecUtils::SourceType::Background );
      
      answer->add_measurement( back, true );
    }//if( disp_back )
    
    clear_meta_info( answer );
    
    return answer;
  }catch( std::exception &e )
  {
    cerr << "Unexpected exception in RemoteRid::fileForAnalysis(): " << e.what() << endl;
    assert( 0 );
  }//try / catch
  
  return nullptr;
}//std::shared_ptr<SpecUtils::SpecFile> fileForAnalysis()


void RemoteRid::alwaysCallRestAnaChecked()
{
#if( !ANDROID && !IOS && !BUILD_FOR_WEB_DEPLOYMENT )
  m_exe_rid->uncheckAlwaysCallAnalysis();
#endif
}//void alwaysCallRestAnaChecked()

#if( !ANDROID && !IOS && !BUILD_FOR_WEB_DEPLOYMENT )
void RemoteRid::alwaysCallExeAnaChecked()
{
  m_rest_rid->uncheckAlwaysCallAnalysis();
}//void alwaysCallExeAnaChecked()
#endif


RestRidImp::ExternalRidWidget *RemoteRid::restRidTool()
{
  return m_rest_rid;
}

#if( !ANDROID && !IOS && !BUILD_FOR_WEB_DEPLOYMENT )
RestRidImp::ExternalRidWidget *RemoteRid::exeRidTool()
{
  return m_exe_rid;
}
#endif


void RemoteRid::startAutomatedOnLoadAnalysis( InterSpec *interspec,
                                              const Wt::WFlags<AnaFileOptions> flags )
{
  WApplication *app = WApplication::instance();
  if( !interspec || !app )
    return;
  
  const auto pref_value = RemoteRid::external_rid_call_pref( interspec );
  auto service_type = RestRidImp::ExternalRidWidget::ServiceType::Exe;
  switch( pref_value )
  {
    case ExternalRidAuotCallPref::DoNotCall:
      return;
      
    case ExternalRidAuotCallPref::AlwaysUseRestWithToast:
    case ExternalRidAuotCallPref::AlwaysUseRestWithDialog:
      service_type = RestRidImp::ExternalRidWidget::ServiceType::Rest;
      break;
    
    case ExternalRidAuotCallPref::AlwaysUseExeWithToast:
    case ExternalRidAuotCallPref::AlwaysUseExeWithDialog:
      service_type = RestRidImp::ExternalRidWidget::ServiceType::Exe;
      break;
  }//switch( pref_value )
  
  shared_ptr<SpecUtils::SpecFile> meas = fileForAnalysis( interspec, flags );
  if( !meas )
    return;
  
  const string uri = RestRidImp::ExternalRidWidget::mostRecentUserUrl( service_type, interspec );
  
  switch( service_type )
  {
    case RestRidImp::ExternalRidWidget::ServiceType::Rest:
    {
      RestRidImp::RestRidInterface *rest = static_cast<Wt::WContainerWidget *>(wApp->domRoot())->addNew<RestRidImp::RestRidInterface>( interspec );
      rest->m_resource->setAnaFlags( flags );
      rest->m_resource->setDrf( "auto" );
      rest->m_auto_number = interspec->newAutoRemoteRidNumber();
      rest->m_analysis_results_signal.connect( rest, &RestRidImp::RestRidInterface::handleAutoAnaResultSuccess );
      rest->m_analysis_error_signal.connect( rest, &RestRidImp::RestRidInterface::handleAutoAnaResultFailure );
      rest->startRestAnalysis( uri );
    
      break;
    }//case RestRidImp::ExternalRidWidget::ServiceType::Rest:
      
    case RestRidImp::ExternalRidWidget::ServiceType::Exe:
#if( !ANDROID && !IOS && !BUILD_FOR_WEB_DEPLOYMENT )
      RestRidImp::ExternalRidWidget::startExeAnalysis( uri, nullptr, "auto", meas,
                                                       RestRidImp::AnalyzedSpectrum(interspec, flags) );
#else
      assert( 0 );
      throw runtime_error( "Cannot execute EXE analysis." );
#endif
      break;
  }//switch( service_type )
}//void startAutomatedOnLoadAnalysis( InterSpec *interspec )


void RemoteRid::handleOpeningRemoteRidTool( InterSpec *interspec )
{
  if( !interspec )
    return;
  
  interspec->createRemoteRidWindow();
  WApplication *app = WApplication::instance();
  if( app )
    app->triggerUpdate();
}//void handleOpeningRemoteRidTool( InterSpec *interspec )


void RemoteRid::disableAutoRemoteRid( InterSpec *interspec )
{
  if( !interspec )
    return;
  
  try
  {
    UserPreferences::setPreferenceValue( "AlwaysCallExternalRid", 0, interspec);
  }catch(...)
  {
    assert( 0 );
  }
}//void disableAutoRemoteRid( InterSpec *interspec )


void RemoteRid::handleShowingRemoteRidRefLines( InterSpec *interspec, std::string signal )
{
  if( !interspec )
    return;
  
  SpecUtils::ireplace_all( signal, "showRemoteRidRefLines-", "" );
  vector<string> nuclides;
  SpecUtils::split( nuclides, signal, "," );
  
  ReferencePhotopeakDisplay *display = interspec->referenceLinesWidget();
  
  bool hadToCreateWindow = false;
  if( !display && !interspec->toolTabsVisible() )
  {
    hadToCreateWindow = true;
    interspec->showGammaLinesWindow();
    display = interspec->referenceLinesWidget();
  }
  
  if( !display )
  {
    cerr << "Failed to get referenceLinesWidget!" << endl;
    assert( 0 );
    return;
  }
  
  display->clearAllLines();
  display->setShieldingMaterialAndThickness( "", "0 cm" );
  
  size_t ndisp = 0;
  const SandiaDecay::SandiaDecayDataBase * const db = DecayDataBaseServer::database();
  
  for( string &nuc : nuclides )
  {
    if( ndisp )
      display->persistCurentLines();
  
    if( !db->nuclide(nuc) )
      continue;
    
    display->setNuclideAndAge( nuc, "" );
    ++ndisp;
  }//for( string &nuc : nuclides )
  
  if( hadToCreateWindow && interspec->isPhone() )
    interspec->closeGammaLinesWindow();
  
  WApplication *app = WApplication::instance();
  if( app )
    app->triggerUpdate();
}//void handleShowingRemoteRidRefLines( InterSpec *interspec, std::string signal)


void RemoteRid::handleAppUrl( std::string query_str )
{
  {// Begin remove leading protocal/path from query_str
    const string path = "remoterid?";
    const char * const str_start = query_str.c_str();
    const char * const str_end = str_start + query_str.size();
    const auto pos = std::search( str_start, str_end, begin(path), end(path),
                                 [](unsigned char a, unsigned char b) -> bool {
      return (std::tolower(a) == std::tolower(b));
    } );
    
    if( pos != str_end )
      query_str = query_str.substr( (pos - str_start) + path.size() );
  }// End remove leading protocal/path from query_str
  
  map<string,string> parts = AppUtils::query_str_key_values( query_str );
  
  if( !parts.count("VER") || (parts["VER"] != "1") )
    throw runtime_error( "RemoteRid::handleAppUrl: missing or invalid 'VER'" );
  
  // This is kinda arbitrary, but we wont support setting both a EXE and URL; doing both might be confusing to the
  //  user, and we dont want to take any chances, since this involves potentually sending data off the
  //  users device.
  if( parts.count("PATH") && parts.count("URL") )
    throw runtime_error( "interspec://remoterid?... URI can not contain both PATH and URL parameters." );
  
  if( !parts.count("NONE") && !parts.count("PATH") && !parts.count("URL") )
    throw runtime_error( "interspec://remoterid?... URI must contain either PATH or URL parameters." );
  
  const bool always_call = parts.count("ALWAYS")
              ? ((parts["ALWAYS"] == "1") || SpecUtils::iequals_ascii(parts["ALWAYS"], "true"))
              : false;
  const bool show_dialog = (always_call && parts.count("DIALOG"))
              ? ((parts["DIALOG"] == "1") || SpecUtils::iequals_ascii(parts["DIALOG"], "true"))
              : false;
  
  string exe_path = parts.count("PATH") ? Wt::Utils::urlDecode(parts["PATH"]) : string();
  const string url_path = parts.count("URL") ? Wt::Utils::urlDecode(parts["URL"]) : string();

  if( !url_path.empty() && !isValidRestUrl(url_path) )
    throw runtime_error( "RemoteRid::handleAppUrl: invalid HTTP(S) service URL." );
  
  // No matter what value is given for "&none=...", or what other parameters are specified, we will try to reset things
  if( parts.count("NONE") || (url_path.empty() && exe_path.empty()) )
  {
    SimpleDialog *dialog = SimpleDialog::make( "Stop using External-RID?",
                                            "This will reset you External-RID preferences.<br />"
                                            "Any URL"
#if( !ANDROID && !IOS && !BUILD_FOR_WEB_DEPLOYMENT )
                                            " or EXE's"
#endif
                                            " you have entered will be removed, and the External-RID"
                                            " service will no longer be used." );
    WPushButton *cont = dialog->addButton( "Continue", WidgetUtils::ButtonRole::Affirm );
    cont->clicked().connect( cont, [](){
      InterSpec *interspec = InterSpec::instance();
      assert( interspec );
      if( !interspec )
        return;
      UserPreferences::setPreferenceValue( "AlwaysCallExternalRid", static_cast<int>(0), interspec );
      UserPreferences::setPreferenceValue( "ExternalRidWarn", true, interspec );
      UserPreferences::setPreferenceValue( "ExternalRidUrl", string(), interspec );
      UserPreferences::setPreferenceValue( "ExternalRidExe", string(), interspec );
      passMessage( "External-RID preferences have been reset.", WarningWidget::WarningMsgInfo );
    } );
    dialog->addButton( "Cancel", WidgetUtils::ButtonRole::Dismiss );
    
    return;
  }//if( parts.count("NONE") )
  
#if( ANDROID || IOS || BUILD_FOR_WEB_DEPLOYMENT )
  if( !exe_path.empty() )
    throw runtime_error( "This build of InterSpec does not support PATH in a interspec://remoterid?... URI." );
#else
  if( !exe_path.empty() )
  {
    // We only refuse characters that wont be in the path of an actual executable; e.g., a '+', '&', '$', or '{' can be.
    if( exe_path.find_first_of("<>|*?\"`") != string::npos )
      throw runtime_error( "Filename contained invalid characters." );
    
    if( !AppUtils::locate_file(exe_path, false, 0, true) )
      throw runtime_error( "Could not find the '" + exe_path + "' executable asked for on your system." );
    
    if( !is_executable_file(exe_path) )
      throw runtime_error( "The file '" + exe_path + "' is not an executable." );
  }//if( !exe_path.empty() )
#endif
  
  const string title = "Use External-RID Service?";
  const string display_endpoint = Wt::Utils::htmlEncode( exe_path.empty() ? url_path : exe_path );
  const string desc = "Are you sure you would like to use the '"
  + display_endpoint + "' service to call"
  + (always_call ? " whenever spectrum files are loaded" : " when the External-RID tool is used")
  + "?<br />"
  + (show_dialog ? "A modal-dialog with results will be shown." : "")
  + "Your spectrum data will be sent to this "
  + (exe_path.empty() ? "service." : "executable.")
  + "<br /><em>InterSpec</em> does not check the validity, trustworthiness, or anything else about this "
  + (exe_path.empty() ? "service" : "executable") + " - it just blindly sends it your spectroscopy data."
  "<br />If you are unsure, select <b>No</b>.";
  
  SimpleDialog *dialog = SimpleDialog::make( title, desc );
  WPushButton *btn = dialog->addButton( "Yes", WidgetUtils::ButtonRole::Affirm );
  
  const auto set_to_new_prefs = [exe_path,url_path,always_call,show_dialog](){
    InterSpec *interspec = InterSpec::instance();
    assert( interspec );
    
    ExternalRidAuotCallPref pref_value = ExternalRidAuotCallPref::DoNotCall;
    if( always_call )
    {
      if( !url_path.empty() )
      {
        pref_value = show_dialog ? ExternalRidAuotCallPref::AlwaysUseRestWithDialog
                                 : ExternalRidAuotCallPref::AlwaysUseRestWithToast;
      }else
      {
#if( !ANDROID && !IOS && !BUILD_FOR_WEB_DEPLOYMENT )
        pref_value = show_dialog ? ExternalRidAuotCallPref::AlwaysUseExeWithDialog
                                 : ExternalRidAuotCallPref::AlwaysUseExeWithToast;
#else
        pref_value = ExternalRidAuotCallPref::DoNotCall;
        passMessage( "External-RID can-not call executable on this platform"
                     " - disabling auto-calling of external RID.", WarningWidget::WarningMsgHigh );
#endif
      }//if( !url_path.empty() ) / else
    }//if( always_call )
    
    UserPreferences::setPreferenceValue( "AlwaysCallExternalRid", static_cast<int>(pref_value), interspec );
    //UserPreferences::setPreferenceValue( "ExternalRidWarn", false, interspec );
    if( !url_path.empty() )
      UserPreferences::setPreferenceValue( "ExternalRidUrl",
                            RestRidImp::ExternalRidWidget::escapeUrlForPref(url_path), interspec );
    if( !exe_path.empty() )
      UserPreferences::setPreferenceValue( "ExternalRidExe",
                            RestRidImp::ExternalRidWidget::escapeUrlForPref(exe_path), interspec );
    passMessage( "External-RID preferences have been updated.", WarningWidget::WarningMsgInfo );
  };//set_to_new_prefs
  
  
  InterSpec *interspec = InterSpec::instance();
  assert( interspec );
  int prev_always_call = 0;
  string prev_url_path, prev_exe_path;
  
  try
  {
    prev_always_call = UserPreferences::preferenceValue<int>( "AlwaysCallExternalRid", interspec );
  }catch( std::exception & ){ cerr << "Exception getting AlwaysCallExternalRid." << endl; }
  
  try
  {
    prev_url_path = UserPreferences::preferenceValue<string>( "ExternalRidUrl", interspec );
  }catch( std::exception & ){ cerr << "Exception getting ExternalRidUrl" << endl; }
  
  try
  {
    prev_exe_path = UserPreferences::preferenceValue<string>( "ExternalRidExe", interspec );
  }catch( std::exception & ){ cerr << "Exception getting ExternalRidExe." << endl; }
  
  const auto set_to_old_prefs = [prev_always_call, prev_url_path, prev_exe_path](){
    InterSpec *interspec = InterSpec::instance();
    assert( interspec );
    
    UserPreferences::setPreferenceValue( "AlwaysCallExternalRid", prev_always_call, interspec );
    //UserPreferences::setPreferenceValue( "ExternalRidWarn", false, interspec );
    UserPreferences::setPreferenceValue( "ExternalRidUrl", prev_url_path, interspec );
    UserPreferences::setPreferenceValue( "ExternalRidExe", prev_exe_path, interspec );
    passMessage( "External-RID preferences have been reverted back to original.", WarningWidget::WarningMsgInfo );
  };//set_to_old_prefs
  
  
  btn->clicked().connect( btn, [set_to_old_prefs,set_to_new_prefs](){
    set_to_new_prefs();

    UndoRedoManager *undoRedo = UndoRedoManager::instance();
    if( !undoRedo || undoRedo->isInUndoOrRedo() )
      return;
    undoRedo->addUndoRedoStep( set_to_old_prefs, set_to_new_prefs, "Set Remote-RID from URI." );
  } );
  
  dialog->addButton( "No", WidgetUtils::ButtonRole::Dismiss );
}//void handleAppUrl( std::string query_str )


std::string RemoteRid::encodeStateToUrl() const
{
  string url = "ver=1";
  
  RestRidImp::ExternalRidWidget *w = nullptr;
#if( ANDROID || IOS || BUILD_FOR_WEB_DEPLOYMENT )
  w = m_rest_rid;
#else
  w = (m_menu->currentIndex() == 0) ? m_rest_rid : m_exe_rid;
#endif
  assert( w );
  if( !w || !w->isValidUrl() )
    return url + "&none=1";
  
  url += ((w->serviceType() == RestRidImp::ExternalRidWidget::ServiceType::Rest) ? "&url=" : "&path=");
  url += Wt::Utils::urlEncode(w->url());
  
  if( w->alwaysAutoCallAnalysis() )
    url += "&always=1";
  
  if( w->showDialogForAutoCalledResults() )
    url += "&dialog=1";
  
  return url;
}//std::string encodeStateToUrl() const
