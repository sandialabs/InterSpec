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
#include <mutex>
#include <string>
#include <vector>
#include <chrono>
#include <thread>
#include <fstream>
#include <cstdlib>
#include <stdlib.h>
#include <iostream>
#include <algorithm>


#if __APPLE__
#include "TargetConditionals.h"
#endif
#include <Wt/Utils.h>
#include <Wt/WServer.h>
#include <Wt/Dbo/Dbo.h>
#include <Wt/WResource.h>
#include <Wt/WIOService.h>
#include <Wt/WApplication.h>
#include <Wt/Json/Array.h>
#include <Wt/Json/Object.h>
#include <Wt/Json/Parser.h>
#include <Wt/Http/Client.h>
#include <Wt/Http/Message.h>
#include <Wt/Http/Response.h>
#include <Wt/AsioWrapper/system_error.hpp>
#include <Wt/Dbo/WtSqlTraits.h>
#include <Wt/Dbo/backend/Sqlite3.h>


#include <boost/bind/bind.hpp>
#include <boost/filesystem.hpp>

#include "SpecUtils/SpecFile.h"
#include "SpecUtils/StringAlgo.h"
#include "SpecUtils/Filesystem.h"
#include "SpecUtils/SpecUtilsAsync.h"
#include "SpecUtils/SerialToDetectorModel.h"

#include "InterSpec/InterSpec.h"
#include "InterSpec/MaterialDB.h"
#include "InterSpec/UserLibrary.h"
#include "InterSpec/InterSpecApp.h"
#include "InterSpec/DataBaseUtils.h"
#include "InterSpec/ReactionGamma.h"
#include "InterSpec/InterSpecServer.h"
#include "InterSpec/ReferenceLineInfo.h"
#include "InterSpec/SpectrumChartImage.h"
#include "InterSpec/DecayDataBaseServer.h"
#include "InterSpec/DataBaseVersionUpgrade.h"


#if( USE_LLM_INTERFACE )
#include "InterSpec/LlmConfig.h"
#endif

#if( USE_MCP_SERVER )
#include "InterSpec/LlmMcpResource.h"
#endif

#if( BUILD_AS_MCP_HTTP_SERVER )
#include "target/mcp_http/McpSessionManager.h"
#endif

#if( USE_NATIVE_HTTP_CLIENT )
#include "InterSpec/NativeHttpClient.h"
#endif

using namespace std;

// Namespace to track allowed sessions and not
namespace
{
struct SessionState
{
  enum class State
  {
    Invalid             = 0,
    AuthorizedNotLoaded = 1,
    AuthorizedLoaded    = 2,
    NoLongerAuthorized  = 3,
    Dead                = 4
  };//enum class State
  
  State current_state;
  
  InterSpecServer::SessionType session_type;
  
  /** Either a file-system path, or app-url to open when the session is first constructed. */
  std::string initial_file_to_open;
  
  /** File-system paths and app-urls given to us while the session was starting, for it to open once it has. */
  std::vector<std::string> open_once_started;
  
  /** If #InterSpecServer::session_started has been called for the session. */
  bool started;
  
  std::chrono::system_clock::time_point auth_time;
  std::chrono::system_clock::time_point load_time;
  std::chrono::system_clock::time_point deauth_time;
  std::chrono::system_clock::time_point destruct_time;
  
  //Initializer order must match the declaration order above, or -Wreorder fires.
  SessionState()
  : current_state( State::Invalid ),
    session_type( InterSpecServer::SessionType::ExternalBrowserInstance ),
    started( false ),
    auth_time(),
    load_time(),
    deauth_time(),
    destruct_time()
  {
  }
};//struct SessionState


std::mutex ns_sessions_mutex;
std::map<string,SessionState> ns_sessions;
bool ns_allow_untokened_sessions = true;
  
  std::unique_ptr<Wt::WApplication> create_application( const Wt::WEnvironment &env )
  {
    return std::make_unique<InterSpecApp>( env );
  }// unique_ptr<Wt::WApplication> create_application(const Wt::WEnvironment& env)
  
#if( !BUILD_FOR_WEB_DEPLOYMENT )
  /** Finds the session to open files and app-urls in.
   
   If the session is still starting, they are kept for it to open once it has started, and `kept` is set to true.
   
   @returns the id of the session, for #InterSpecApp::runInSession; empty if there is none, or it is still starting.
   */
  string session_to_open_in( const string &token, const vector<string> &files_and_urls, bool &kept )
  {
    kept = false;
    const string session_id = InterSpecApp::sessionIdFromExternalToken( token );
    if( !session_id.empty() )
      return session_id;
    
    {
      lock_guard<mutex> lock( ns_sessions_mutex );
      const auto pos = ns_sessions.find( token );
      if( (pos != end(ns_sessions)) && !pos->second.started
         && ((pos->second.current_state == SessionState::State::AuthorizedNotLoaded)
             || (pos->second.current_state == SessionState::State::AuthorizedLoaded)) )
      {
        vector<string> &waiting = pos->second.open_once_started;
        waiting.insert( end(waiting), begin(files_and_urls), end(files_and_urls) );
        kept = true;
        return "";
      }
    }
    
    // It may have finished starting since we looked for it
    return InterSpecApp::sessionIdFromExternalToken( token );
  }//session_to_open_in(...)
#endif
}

namespace InterSpecServer
{
  int sm_portServedOn = -1;
  std::string sm_urlServedOn = "";
  std::mutex sm_servedOnMutex;
  
#if( !NO_WT_HTTP_SERVER )
  Wt::WServer *ns_server = nullptr;
  std::mutex ns_servermutex;
#endif
  
#if( USE_LLM_INTERFACE )
  std::mutex ns_llm_config_mutex;
  std::shared_ptr<const LlmConfig> ns_llm_config;
#endif

#if( USE_MCP_SERVER )
  std::mutex ns_mcp_mutex;
  std::unique_ptr<LlmMcpResource> ns_mcp_resource;
#endif

#if( USE_MCP_SERVER && MCP_ENABLE_AUTH && !BUILD_AS_MCP_HTTP_SERVER )
  /** Bearer tokens are not printed in full; just enough to tell which one is in use. */
  std::string masked_token( const std::string &token )
  {
    return (token.size() <= 8) ? std::string( "****" ) : (token.substr(0,4) + "..." + token.substr(token.size()-2));
  }
#endif
  
  
  int portBeingServedOn()
  {
    std::lock_guard<std::mutex> lock( sm_servedOnMutex );
    return sm_portServedOn;
  }
  
  std::string urlBeingServedOn()
  {
    std::lock_guard<std::mutex> lock( sm_servedOnMutex );
    return sm_urlServedOn;
  }

  std::shared_ptr<std::atomic_bool> closingFlag()
  {
    static const std::shared_ptr<std::atomic_bool> s_closing = std::make_shared<std::atomic_bool>( false );
    return s_closing;
  }

#if( !NO_WT_HTTP_SERVER )
  Wt::WServer *get_wt_server()
  {
    std::lock_guard<std::mutex> serverlock( ns_servermutex );
    return ns_server;
  }
#endif
  
  
  std::string getWtConfigXml( int argc, char *argv[] )
  {
    for( int i = 0; i < (argc-1); ++i )
    {
      if( (strcmp(argv[i],"-c") == 0) || (strcmp(argv[i],"--config") == 0) )
        return argv[i+1];
    }//for( int i = 0; i < argc; ++i )
    
#if( BUILD_AS_OSX_APP )
    if( boost::filesystem::exists( "data/config/wt_config_desktop.xml" ) )
      return (boost::filesystem::current_path() / boost::filesystem::path("data/config/wt_config_desktop.xml")).string<std::string>();
#endif

#if( ANDROID || IOS )
    if( boost::filesystem::exists( "data/config/wt_config_mobile.xml" ) )
      return (boost::filesystem::current_path() / boost::filesystem::path("data/config/wt_config_mobile.xml")).string<std::string>();
#endif
    
    if( boost::filesystem::exists( "wt_config.xml" ) )
      return (boost::filesystem::current_path() / "wt_config.xml").string<std::string>();
    
    //should search the "PATH" here
    
    return WT_CONFIG_XML;
  }//std::string getWtConfigXml(int argc, char *argv[])


  /** Reads the max-memory-request-size value from the XML config file.
   The XML value is in KiB; returns it converted to bytes for the HTTP connector command-line arg.
   Returns empty string if not found or on error.
  */
  std::string getMaxMemoryRequestSizeBytes( const std::string &xml_config_path )
  {
    try
    {
#ifdef _WIN32
      std::ifstream file( SpecUtils::convert_from_utf8_to_utf16(xml_config_path).c_str() );
#else
      std::ifstream file( xml_config_path );
#endif
      if( !file )
        return "";

      const std::string content( (std::istreambuf_iterator<char>( file )),
                                  std::istreambuf_iterator<char>() );

      const std::string open_tag = "<max-memory-request-size>";
      const std::string close_tag = "</max-memory-request-size>";

      const size_t start = content.find( open_tag );
      if( start == std::string::npos )
        return "";

      const size_t val_start = start + open_tag.size();
      const size_t end = content.find( close_tag, val_start );
      if( end == std::string::npos )
        return "";

      const std::string kib_str = content.substr( val_start, end - val_start );
      const int64_t kib = std::stoll( kib_str );
      if( kib <= 0 )
        return "";

      return std::to_string( kib * 1024 );
    }catch( ... )
    {
      return "";
    }
  }//std::string getMaxMemoryRequestSizeBytes(...)


  bool changeToBaseDir( int argc, char *argv[] )
  {
    for( int i = 1; i < argc; ++i )
    {
      string arg = argv[i];
      
      if( SpecUtils::starts_with(arg, "--basedir=") )
      {
        std::string workdir = arg.substr( 10 );
        if( workdir.size() && (workdir[0]=='\"' || workdir[0]=='\'') )
          workdir = workdir.substr(1);
        if( workdir.size()
           && (workdir[workdir.size()-1]=='\"' || workdir[workdir.size()-1]=='\'') )
          workdir = workdir.substr(0, workdir.size()-1 );
        
        try
        {
          boost::filesystem::current_path( workdir );
          cout << "Changed to cwd: " << workdir << endl;
          return true;
        }catch(...)
        {
          cerr << "Unable to change to directory: '" << workdir << "'" << endl;
          return false;
        }
      }
    }//for( int i = 0; i < argc; ++i )
    
    return false;
  }//bool changeToBaseDir( argc, argv )
  
  
  std::unique_ptr<Wt::WApplication> createAppForServer( const Wt::WEnvironment &env,
                                       Wt::WApplication::ApplicationCreator appCreator )
  {
    return appCreator( env );
  }//unique_ptr<WApplication> createAppForServer(...)
  
#if( !NO_WT_HTTP_SERVER )
  void startServer( int argc, char *argv[],
                                Wt::WApplication::ApplicationCreator createApplication )
  {
    changeToBaseDir( argc, argv );
    const string xml_config_path = getWtConfigXml( argc, argv );
    
    std::lock_guard<std::mutex> serverlock( ns_servermutex );
    if( ns_server )
    {
      std::cerr << "experimental_startServer: already running" << std::endl;
      return;
    }

    // PNG/JPEG of server-drawn images, if this build can make them (else the browser rasterizes SVG).
    SpectrumChartImage::setDefaultRasterRenderer();

    // Wt 4: WString is always UTF-8, setDefaultEncoding removed   

    //If we are in an Apple Sandbox, we cant write to /tmp (especially done when
    //  spooling files), so we will check if we passed in an argument of a tmp
    //  directory we can write to.
    for( int i = 0; i < (argc-1); ++i )
    {
      if( strcmp(argv[i],"--tempdir") == 0 )
      {
#ifdef WIN32
		  _putenv_s("TMPDIR", argv[i + 1]);
		  _putenv_s("WT_TMP_DIR", argv[i + 1]);
#else
		  setenv("TMPDIR", argv[i + 1], 1);
		  setenv("WT_TMP_DIR", argv[i + 1], 1);
#endif // WIN32
        cerr << "Setting tmpdir=" << argv[i+1] << endl;
        break;
      }
    }//for( int i = 0; i < argc; ++i )
    
    
    ns_server = new Wt::WServer( argv[0], xml_config_path );
    char httpaddr_param_name[]  = "--http-addr";
    char httpaddr_param_value[] = "127.0.0.1";
    char httpport_param_name[]  = "--http-port";
    char httpport_param_value[] = "0";           //Assign port automatically
    char docroot_param_name[]   = "--docroot";   // docroot is the base-path to files that can be served over html; this is the directory containing "resources" (from Wt) and "InterSpec_resources"; e.g., CSS, JS, etc
    char docroot_param_value[]  = ".";
    char approot_param_name[]   = "--approot";   // approot is base-path to resources the application needs, like data, databases, etc.  Currently for InterSpec, this is same as docroot.
    char approot_param_value[]  = ".";
    char accesslog_param_value[]  = "--accesslog=-";  //quite down printing all the GET and POST and such

    // The Wt HTTP connector only reads max-memory-request-size from command-line args,
    //  not from the XML config, so we read it from the XML and pass it as an arg.
    //  This value limits WebSocket frame size, which must be large enough for chart SVG data
    //  sent via JSignal.
    string max_mem_req_bytes = getMaxMemoryRequestSizeBytes( xml_config_path );
    char max_mem_req_name[] = "--max-memory-request-size";

    std::vector<char *> wthttp_args = { argv[0],
      httpaddr_param_name, httpaddr_param_value,
      httpport_param_name, httpport_param_value,
      docroot_param_name, docroot_param_value,
      approot_param_name, approot_param_value,
      accesslog_param_value
    };

    if( !max_mem_req_bytes.empty() )
    {
      wthttp_args.push_back( max_mem_req_name );
      wthttp_args.push_back( &max_mem_req_bytes[0] );
    }

    ns_server->setServerConfiguration( static_cast<int>( wthttp_args.size() ),
                                       wthttp_args.data(), WTHTTP_CONFIGURATION );
    
    ns_server->addEntryPoint( Wt::EntryPointType::Application, [createApplication](const Wt::WEnvironment &env){ return createAppForServer(env, createApplication); } );
    
    if( ns_server->start() )
    {
      // Start initializing DecayDataBaseServer.
      //  Previous to 20230203, we did this in the beginning of InterSpecApp constructor.
      //  On a 2019 macBook pro, release build of the native app, it took about 485 ms from the
      //  start of starting the server, to when the decay database was done initializing.
      //  The first request for the database had to wait about 120 ms for it to be ready; I
      //  think this was another background thread (the InterSpec::fillMaterialDb() function),
      //  but the second request for the database was a GUI render thread, which had to wait
      //  40 to 80 ms.
      //  If we do it here, its 260 ms of the equivalent timespan, and the GUI thread never has
      //  to wait to access the database.
      //  Using the minimized coincidence version of sandia.decay.xml increases parse time
      //  by about 170 ms.
      boost::asio::post( ns_server->ioService(), [](){
        DecayDataBaseServer::initialize();
        MaterialDB::initialize();
      } );

      // Checking for available languages probably doesnt take too long, but lets do it now anyway.
      boost::asio::post( ns_server->ioService(), [](){
        InterSpecApp::languagesAvailable();
      } );
      
      const int port = ns_server->httpPort();
      std::string this_url = "http://127.0.0.1:" + std::to_string(port);

      {
        std::lock_guard<std::mutex> lock( sm_servedOnMutex );
        sm_portServedOn = port;
        sm_urlServedOn = this_url;
      }
    }else
    {
      throw std::runtime_error( "Failed to start Wt server" );
    }//if( server.start() )
  }//void startServer()
#endif //if( !NO_WT_HTTP_SERVER )

#if( !NO_WT_HTTP_SERVER )
void startWebServer( string name,
                     std::string basedir,
                     const std::string xml_config_path,
                     unsigned short int server_port_num
#if( BUILD_FOR_WEB_DEPLOYMENT || BUILD_AS_MCP_HTTP_SERVER )
                     , string http_address
#endif
                             )
{
  std::lock_guard<std::mutex> serverlock( ns_servermutex );
  if( ns_server )
  {
    std::cerr << "experimental_startServer: already running" << std::endl;
    return;
  }

  // PNG/JPEG of server-drawn images, if this build can make them (else the browser rasterizes SVG).
  SpectrumChartImage::setDefaultRasterRenderer();
    
  if( name.empty() )
    name = "\0";
  if( basedir.empty() )
    basedir = ".";
    
  // Wt 4: WString is always UTF-8, setDefaultEncoding removed
    
    
#if( BUILD_AS_MCP_HTTP_SERVER )
  // A multi-session agent server is useless, and potentially unsafe, without a valid MCP config;
  //  so check before the server starts accepting connections.
  {
    const shared_ptr<const LlmConfig> config = llm_config(); //throws if config is invalid
    if( !config || !config->mcpServer.enabled )
      throw runtime_error( "Running as an MCP agent server requires <McpServer><Enabled>true</Enabled> in llm_config.xml." );
#if( MCP_ENABLE_AUTH )
    const string &token = config->mcpServer.bearerToken;
    if( token.empty() || (token == LlmConfig::McpServer::sm_invalid_bearer_token) )
      throw runtime_error( "Running as an MCP agent server requires a <McpServer><BearerToken>." );
    if( token.size() < 16 )
      throw runtime_error( "The MCP <BearerToken> must be at least 16 characters when running as an agent server." );
#else
    throw runtime_error( "Running as an MCP agent server requires MCP_ENABLE_AUTH." );
#endif
    if( !config->mcpServer.agentServer.has_value() )
      cerr << "No <AgentServer> element in the <McpServer> config; using default agent-server settings." << endl;

    // Only sessions we open (with a token we issued) may load.
    set_require_tokened_sessions( true );
  }
#endif //BUILD_AS_MCP_HTTP_SERVER

  ns_server = new Wt::WServer( name, xml_config_path );
  char *exe_param_name  = &(name[0]);
  char httpaddr_param_name[]  = "--http-addr";
  
#if( BUILD_FOR_WEB_DEPLOYMENT || BUILD_AS_MCP_HTTP_SERVER )
  // An MCP agent server is reached by its clients over the network (it has bearer-token
  //  authentication, and serves only sessions it created).
  string http_addr_str = http_address;
#else
  // Single-user builds only ever serve localhost.
  string http_addr_str = "127.0.0.1";
#endif
  char *httpaddr_param_value = &(http_addr_str[0]);
    
    
  char httpport_param_name[]  = "--http-port";
  string port_str = std::to_string( static_cast<int>(server_port_num) );
  assert( !port_str.empty() );
  if( port_str.empty() )
    port_str = "0";
  char *httpport_param_value = &(port_str[0]);
  //char httpport_param_value[] = "0";         //Assign port automatically
  char docroot_param_name[]   = "--docroot";   // docroot is the base-path to files that can be served over html; e.g., CSS, JS, etc
  char *docroot_param_value  = &(basedir[0]);
  char approot_param_name[]   = "--approot";   // approot is base-path to resources the application needs, like data, databases, etc.  Currently for InterSpec, this is same as docroot.
  char *approot_param_value  = &(basedir[0]);
  char accesslog_param_value[]  = "--accesslog=-";  //quite down printing all the GET and POST and such

  // The Wt HTTP connector only reads max-memory-request-size from command-line args,
  //  not from the XML config, so we read it from the XML and pass it as an arg.
  //  This value limits WebSocket frame size, which must be large enough for chart SVG data
  //  sent via JSignal.
  string max_mem_req_bytes = getMaxMemoryRequestSizeBytes( xml_config_path );
  char max_mem_req_name[] = "--max-memory-request-size";

  std::vector<char *> wthttp_args = { exe_param_name,
    httpaddr_param_name, httpaddr_param_value,
    httpport_param_name, httpport_param_value,
    docroot_param_name, docroot_param_value,
    approot_param_name, approot_param_value,
    accesslog_param_value
  };

  if( !max_mem_req_bytes.empty() )
  {
    wthttp_args.push_back( max_mem_req_name );
    wthttp_args.push_back( &max_mem_req_bytes[0] );
  }

#if( !BUILD_FOR_WEB_DEPLOYMENT && !BUILD_AS_MCP_HTTP_SERVER && !defined(ThreadPool_USING_GCD) )
  // Override the XML's <num-threads> with max(4, hardware_concurrency()) so
  // single-user builds get enough Wt worker threads for parallel peak fits,
  // shielding/source fits, etc. on modern multi-core CPUs.
  //   - BUILD_FOR_WEB_DEPLOYMENT and BUILD_AS_MCP_HTTP_SERVER keep the XML value
  //     so deployers can over-provision threads for concurrent request load.
  //   - Builds where SpecUtilsAsync::ThreadPool is backed by GCD (Apple +
  //     clang, see SpecUtilsAsync.h) dispatch heavy work via Grand Central
  //     Dispatch, so extra Wt threads aren't useful. This currently covers
  //     macOS native, iOS, and the macOS wxWidgets variant.
  // The wthttp connector treats --threads as authoritative over the XML's
  // <num-threads> (see Wt http/WServer.C: setNumThreads is only re-applied
  // when threads() != -1).
  char threads_arg_name[] = "--threads";
  const unsigned int hw_threads = std::thread::hardware_concurrency();
  string threads_arg_value = std::to_string( std::max( 4u, hw_threads ) );
  wthttp_args.push_back( threads_arg_name );
  wthttp_args.push_back( &threads_arg_value[0] );
#endif

  ns_server->setServerConfiguration( static_cast<int>( wthttp_args.size() ),
                                     wthttp_args.data(), WTHTTP_CONFIGURATION );

  ns_server->addEntryPoint( Wt::EntryPointType::Application, [](const Wt::WEnvironment &env){ return createAppForServer(env, create_application); } );

  if( !ns_server->start() )
    throw std::runtime_error( "Failed to start Wt server" );
      
    
  // See remarks in startServer() on performance and reason for this next call
  boost::asio::post( ns_server->ioService(), [](){
    DecayDataBaseServer::initialize();
    MaterialDB::initialize();

    // Load the reaction gammas into memory
    //  When built for web deployment, using a ALpine container (musl libc), there
    //  is a segfault if we load the infor from XML during an initial request
    //  (I'm not totally sure what this is about, but I assume its related to musl
    //  having a much smaller default thread stack size)
    ReactionGammaServer::database();

    ReferenceLineInfo::load_nuclide_mixtures();
  } );

  // Checking for available languages probably doesnt take too long, but lets do it now anyway.
  boost::asio::post( ns_server->ioService(), [](){
    InterSpecApp::languagesAvailable();
  } );
      
  const int port = ns_server->httpPort();
  assert( !server_port_num || (server_port_num == port) );
  const bool is_ipv6 = (http_addr_str.find( ':' ) != string::npos);
  std::string this_url = "http://" + (is_ipv6 ? ("[" + http_addr_str + "]") : http_addr_str)
                         + ":" + std::to_string(port);
      
  {
    std::lock_guard<std::mutex> lock( sm_servedOnMutex );
    sm_portServedOn = port;
    sm_urlServedOn = this_url;
  }
      
  cout << "Started server at " << this_url << endl;
      
#if( USE_MCP_SERVER )
  static_assert( !BUILD_FOR_WEB_DEPLOYMENT, "MCP interface can not be enabled for web deployment." );
      
  try
  {
    shared_ptr<const LlmConfig> config = llm_config();
      
    if( config && config->mcpServer.enabled )
    {
      std::lock_guard<std::mutex> mcp_lock( ns_mcp_mutex );
        
      if( !ns_mcp_resource )
      {
#if( MCP_ENABLE_AUTH )
        assert( config->mcpServer.bearerToken != LlmConfig::McpServer::sm_invalid_bearer_token );
        if( config->mcpServer.bearerToken == LlmConfig::McpServer::sm_invalid_bearer_token )
          throw runtime_error( "MCP bearer token is invalid" );
        if( config->mcpServer.bearerToken.empty() )
          std::cerr << "WARNING: MCP bearer token not specified - not requiring authentication!" << std::endl;
#endif
        
#if( BUILD_AS_MCP_HTTP_SERVER )
        // The session manager must exist before the resource can be reached.
        {
          // LLM calls must be made from C++ (see LlmConfig::load), so refuse to run without a
          //  usable native HTTPS client, rather than fail every assistant turn later.
#if( USE_NATIVE_HTTP_CLIENT )
          if( config->llmApi.enabled && !NativeHttp::available() )
            throw runtime_error( string("Running as an MCP agent server needs a native HTTPS client"
                                        " for LLM calls, but none is usable (")
                                 + NativeHttp::backendName() + ")." );
#else
          if( config->llmApi.enabled )
            throw runtime_error( "Running as an MCP agent server needs a build with USE_NATIVE_HTTP_CLIENT." );
#endif

          // Sessions are opened by a browser on this machine; use loopback when bound to all
          //  interfaces, as the browser can reach nothing else (see CdpBrowser).
          McpSessionManager::start( config->mcpServer.agentServer.value_or( LlmConfig::McpServer::AgentServer{} ),
                                    McpSessionManager::browserHost( http_addr_str ), port ); //throws on error
        }
#endif //BUILD_AS_MCP_HTTP_SERVER

        ns_mcp_resource = std::make_unique<LlmMcpResource>( config ); //Throws exception if there is trouble setting up the tool calls
          
        // Add the resource to the existing server at /mcp-api
        ns_server->addResource( ns_mcp_resource.get(), "/mcp-api");
      }//if( !ns_mcp_resource )
        
      std::cout << "\n=== MCP Interface Enabled ===" << std::endl;
      std::cout << "MCP Server URL: " << InterSpecServer::urlBeingServedOn() << "/mcp-api" << std::endl;
#if( !BUILD_AS_MCP_HTTP_SERVER )
      std::cout << "In your tool, set MCP Host to: http://127.0.0.1:" << port << "/mcp-api" << std::endl;
#endif
#if( MCP_ENABLE_AUTH )
      if( !config->mcpServer.bearerToken.empty() )
        std::cout << "Bearer Token Required: "
#if( BUILD_AS_MCP_HTTP_SERVER )
                  << "(as configured)"
#else
                  << masked_token( config->mcpServer.bearerToken )
#endif
                  << std::endl;
      else
        std::cout << "Authentication: None required" << std::endl;
      
#else
      std::cout << "Authentication: Disabled" << std::endl;
#endif
      std::cout << "=============================" << std::endl << std::endl;
    }//if( config.mcpServer.enabled )
  }catch( std::exception &e )
  {
    std::cerr << "Exception setting up LLM/MCP interface: " << e.what() << std::endl;

#if( BUILD_AS_MCP_HTTP_SERVER )
    // An agent server has no purpose without its MCP interface.
    throw;
#endif
#if( BUILD_AS_LOCAL_SERVER )
    // TODO: maybe should shutdown server, etc?
#endif
  }//try / catch
#endif //USE_MCP_SERVER
}//startWebServer(...)


int start_server( const char *process_name,
                  const char *userdatadir,
                  const char *basedir,
                  const char *xml_config_path,
                  unsigned short int server_port
#if( BUILD_FOR_WEB_DEPLOYMENT || BUILD_AS_MCP_HTTP_SERVER )
                  , const char *http_address
#endif
                  )
{
  //Using a relative path should get us in less trouble than an absolute path
  //  on Windows.  Although havent yet tested (20190902) with network drives and such on Windows.
  //Should check if basedir is a relative or absolut path before this next step
//#warning "Need to check out how this setting basedir for Electron target works on Windows network drives and such"
  string cwd, relbasedir;

  try
  {
    cwd = SpecUtils::get_working_path();
    relbasedir = basedir; //SpecUtils::fs_relative( cwd, basedir );
    cerr << "cwd='" << cwd << "'" << endl;
    cerr << "relbasedir='" << relbasedir << "'" << endl;
    cerr << "userdatadir='" << userdatadir << "'" << endl;
    //if( relbasedir.size() >= strlen(basedir) )
    //  relbasedir = basedir;
    if( relbasedir.empty() )
      relbasedir = ".";
  }catch( std::exception &e )
  {
    cerr << "When setting directories to serve, caught: " << e.what() << endl;
    return -1;
  }
  
  try
  {
    //ToDo: refactor this userdatadir stuff into function inside InterSpecServer
    //      or InterSpecApp or something.
    if( !SpecUtils::create_directory(userdatadir) )
      throw std::runtime_error( "Failed to create directory '" + string(userdatadir) + "' for user data." );
  }catch( std::exception &e )
  {
    cerr << e.what() << endl;
    return -2;
  }
  
  try
  {
    const string preffile = SpecUtils::append_path( userdatadir, "InterSpecUserData.db" );
    
    cout << "Will set user preferences file to: '" << preffile << "'" << endl;
    DataBaseUtils::setPreferenceDatabaseFile( preffile );
  }catch( std::exception &e )
  {
    cerr << e.what() << endl;
    return -3;
  }
  
  try
  {
    const string directories_to_try[] = { userdatadir, 
      SpecUtils::append_path(relbasedir,"data")
    };

    for( const string &trial_dir : directories_to_try )
    {
      const auto serial_db = SpecUtils::ls_files_in_directory( trial_dir, "serial_to_model.csv" );
      if( !serial_db.empty() )
      {
        SerialToDetectorModel::set_detector_model_input_csv( serial_db[0] );
        cout << "Will use serial_to_model.csv from directory '" << trial_dir << "'" << endl;
        break;
      }
    }//
  }catch( std::exception &e )
  {
    cerr << e.what() << endl;
    return -4;
  }
  
#if( BUILD_AS_ELECTRON_APP || IOS || ANDROID || BUILD_AS_OSX_APP || BUILD_AS_LOCAL_SERVER || BUILD_AS_WX_WIDGETS_APP || BUILD_AS_UNIT_TEST_SUITE )
  try
  {
    InterSpec::setWritableDataDirectory( userdatadir );
  }catch( std::exception &e )
  {
    cerr << e.what() << endl;
    return -5;
  }

  // Unfinished user library package installs from an earlier run (e.g. the app was closed mid-install).
  UserLibrary::cleanupStaleFolders();
#endif
  
  try
  {
    cout << "Will make sure preferences database is up to date" << endl;
    DataBaseVersionUpgrade::checkAndUpgradeVersion();
  }catch( std::exception &e )
  {
    cerr << e.what() << endl;
    return -6;
  }
  
  
  try
  {
    if( !InterSpec::haveSetStaticDataDirectory() )
      InterSpec::setStaticDataDirectory( SpecUtils::append_path(relbasedir,"data") );
  }catch( std::exception &e )
  {
    cerr << e.what() << endl;
    return -8;
  }

  try
  {
    const string user_decay = SpecUtils::append_path(userdatadir, "sandia.decay.xml");
    if( SpecUtils::is_file(user_decay) )
      DecayDataBaseServer::setDecayXmlFile(user_decay);
  }catch (std::exception& e)
  {
    cerr << e.what() << endl;
    return -9;
  }


  try
  {
    const string user_reaction = SpecUtils::append_path(userdatadir, "sandia.reactiongamma.xml");
    if( SpecUtils::is_file(user_reaction) )
      ReactionGammaServer::set_xml_file_location(user_reaction);
  }catch (std::exception& e)
  {
    cerr << e.what() << endl;
    return -10;
  }
  
  // In case the Wt XML config file is relative to the base directory that contains "data"
  //  but that isnt our CWD.
  string wt_config_file = xml_config_path;
  if( !SpecUtils::is_file(wt_config_file) )
  {
    const string trial = SpecUtils::append_path( relbasedir, wt_config_file );
    if( SpecUtils::is_file(trial) )
      wt_config_file = trial;
  }

    //ToDo: should look into using '--approot' Wt Argument.
    
    //try
    //{
    //  boost::filesystem::current_path( basedir );
    //  cout << "Changed to cwd: " << basedir << endl;
    //}catch ( std::exception &e )
    //{
    //  cerr << "Unable to change to directory: '" << basedir << "' :" << e.what() << endl;
    //}

#if( BUILD_FOR_WEB_DEPLOYMENT || BUILD_AS_MCP_HTTP_SERVER )
  const string server_http_address = http_address ? http_address : "127.0.0.1";
#endif

  try
  {
    InterSpecServer::startWebServer( process_name, relbasedir, wt_config_file, server_port
#if( BUILD_FOR_WEB_DEPLOYMENT || BUILD_AS_MCP_HTTP_SERVER )
                             , server_http_address
#endif
                                    );
  }catch( std::exception &e )
  {
    std::cerr << "\n\nCaught exception trying to start InterSpec server:\n\t"
    << e.what() << std::endl << std::endl;
    return -11;
  }
  
  return InterSpecServer::portBeingServedOn();
}//int start_server( ... )


std::string start_server_error( const int error_code )
{
  switch( error_code )
  {
    case -2: return "The folder for your data could not be created.";
    case -3:
    case -6: return "The database with your preferences and saved work could not be opened or updated;"
                    " it may be in use by another program.";
    case -4: return "The file 'serial_to_model.csv' could not be used.";
    case -5: return "The folder for your data could not be used.";
    case -8: return "The folder with the data InterSpec comes with could not be used.";
    case -9: return "The file 'sandia.decay.xml' in the folder for your data could not be used.";
    case -10: return "The file 'sandia.reactiongamma.xml' in the folder for your data could not be used.";
    default: break;
  }//switch( error_code )

  return "The web-server that InterSpec uses could not be started.";
}//std::string start_server_error( const int error_code )
  
void killServer()
{
  closingFlag()->store( true );
  
#if( BUILD_AS_MCP_HTTP_SERVER )
  // Ends the agent sessions (and removes their directories), and stops the browser.
  McpSessionManager::stop();
#endif

#if( USE_MCP_SERVER )
  {
    // The clients still waiting on a call need to be answered while their connections are open.
    std::lock_guard<std::mutex> mcp_lock( ns_mcp_mutex );
    if( ns_mcp_resource )
      ns_mcp_resource->endWaiting();
  }
#endif

  std::lock_guard<std::mutex> serverlock( ns_servermutex );
    
  if( ns_server )
  {
    try
    {
      const auto stop_starting_time = std::chrono::system_clock::now();
      ns_server->stop();
      const auto stop_stop_time = std::chrono::system_clock::now();
      delete ns_server;
      ns_server = nullptr;
      std::cout << "Stopped and killed server" << std::endl;
    }catch( std::exception &e )
    {
      std::cerr << "Got exception stopping server: " << e.what() << std::endl;
    }
  }//if( ns_server )
  
  closingFlag()->store( false );
}//void killServer()
  

  int wait_for_shutdown()
  {
    {
      std::lock_guard<std::mutex> serverlock( ns_servermutex );
      
      if( !ns_server )
        return -1;
    }
    
    return Wt::WServer::waitForShutdown();
  }//int wait_for_shutdown()
#endif //if( !NO_WT_HTTP_SERVER )
  
  int add_allowed_session_token( const char *session_id, const SessionType session_type )
  {
    //Returns zero if hadnt been seen before, 1 if authorized but not seen yet, 2 if authorized and loaded, 3 if deauthorized session, 4 if dead session
    SessionState newsession;
    newsession.session_type = session_type;
    newsession.auth_time = std::chrono::system_clock::now();
    newsession.current_state = SessionState::State::AuthorizedNotLoaded;
    
    lock_guard<mutex> lock( ns_sessions_mutex );
    
    const auto pos = ns_sessions.find( session_id );
    if( pos != end(ns_sessions) )
    {
      switch( pos->second.current_state )
      {
        case SessionState::State::Invalid:             return -1;  //shouldnt happen
        case SessionState::State::AuthorizedNotLoaded: return 1;
        case SessionState::State::AuthorizedLoaded:    return 2;
        case SessionState::State::NoLongerAuthorized:  return 3;
        case SessionState::State::Dead:                return 4;
      }//
      assert( 0 );
    }//if( we already have this token )
    
    ns_sessions[session_id] = newsession;
    
    // Do some very niave cleanup for super long running sessions, will probably never actually hit
    if( ns_sessions.size() > 500 )
    {
      vector<string> to_remove;
      // (A token that is no longer authorized is refused whether or not it is still in the map; an
      //  ended app's token goes from Dead to NoLongerAuthorized, when its token is then removed.)
      for( auto &keyval : ns_sessions )
      {
        if( (keyval.second.current_state == SessionState::State::Dead)
           || (keyval.second.current_state == SessionState::State::NoLongerAuthorized) )
          to_remove.push_back( keyval.first );
      }
      
      for( const auto &key : to_remove )
        ns_sessions.erase( key );
    }//if( ns_sessions.size() > 500 )
    
    return 0;
  }//void add_allowed_session_token( const char *session_id )
  
  
  int remove_allowed_session_token( const char *session_token )
  {
    lock_guard<mutex> lock( ns_sessions_mutex );
    auto pos = ns_sessions.find( session_token );
    if( pos == end(ns_sessions) )
      return -1;
    
    switch( pos->second.current_state )
    {
      case SessionState::State::Invalid:
        return -2;
        
      case SessionState::State::AuthorizedNotLoaded:
        pos->second.current_state = SessionState::State::NoLongerAuthorized;
        pos->second.deauth_time = std::chrono::system_clock::now();
        return 1;
        
      case SessionState::State::AuthorizedLoaded:
      case SessionState::State::Dead:
        pos->second.current_state = SessionState::State::NoLongerAuthorized;
        pos->second.deauth_time = std::chrono::system_clock::now();
        return 0;
        
      case SessionState::State::NoLongerAuthorized:
        pos->second.current_state = SessionState::State::NoLongerAuthorized;
        pos->second.deauth_time = std::chrono::system_clock::now();
        return 2;
    }//switch( pos->current_state )
    
    assert( 0 );
    
    return -1;
  }//int interspec_remove_allowed_session_token( const char *session_token )
  

  bool allow_untokened_sessions()
  {
    lock_guard<mutex> lock( ns_sessions_mutex );
    return ns_allow_untokened_sessions;
  }//bool allow_untokened_sessions()


  void set_require_tokened_sessions( const bool require )
  {
    lock_guard<mutex> lock( ns_sessions_mutex );
    ns_allow_untokened_sessions = !require;
  }


  int set_session_loaded( const char *session_token )
  {
    //Returns 0 if had been authorized, 1 if had been seen, and 2 if not authorized, dead
    
    lock_guard<mutex> lock( ns_sessions_mutex );
    auto pos = ns_sessions.find( session_token );
    if( pos == end(ns_sessions) )
      return 2;
    
    switch( pos->second.current_state )
    {
      case SessionState::State::Invalid:
        return 3;
        
      case SessionState::State::AuthorizedNotLoaded:
        pos->second.current_state = SessionState::State::AuthorizedLoaded;
        pos->second.load_time = std::chrono::system_clock::now();
        return 0;
        
      case SessionState::State::AuthorizedLoaded:
        return 1;
        
      case SessionState::State::Dead:
      case SessionState::State::NoLongerAuthorized:
        return 2;
    }//switch( pos->current_state )
    
    assert( 0 );
    
    return -1;
  }//int set_session_loaded( const char *session_token )

  
  std::pair<bool,SessionType> session_type( const char *session_token )
  {
    lock_guard<mutex> lock( ns_sessions_mutex );
    auto pos = ns_sessions.find( session_token );
    if( pos == end(ns_sessions) )
      return std::pair<bool,SessionType>( false, SessionType::ExternalBrowserInstance );
    
    return std::pair<bool,SessionType>( true, pos->second.session_type );
  }

  
  void set_session_destructing( const char *session_token )
  {
    lock_guard<mutex> lock( ns_sessions_mutex );
    auto pos = ns_sessions.find( session_token );
    if( pos != end(ns_sessions) )
    {
      pos->second.current_state = SessionState::State::Dead;
      pos->second.destruct_time = std::chrono::system_clock::now();
    }
  }//void set_session_destructing( const char *session_token )

/*
  bool set_session_reload_allow( const char *session_token )
  {
    lock_guard<mutex> lock( ns_sessions_mutex );
    auto pos = ns_sessions.find( session_token );
    if( pos == end(ns_sessions) )
      return false;
    
    SessionState &session = pos->second;
    session.auth_time = std::chrono::system_clock::now();
    session.current_state = SessionState::State::AuthorizedNotLoaded;
      
    return true;
  }//bool set_session_reload_allow( const char *session_token )
*/
  
  int session_status( const char *session_token )
  {
    lock_guard<mutex> lock( ns_sessions_mutex );
    auto pos = ns_sessions.find( session_token );
    if( pos == end(ns_sessions) )
      return 0;
    
    static_assert( static_cast<int>(SessionState::State::AuthorizedNotLoaded) == 1, "" );
    static_assert( static_cast<int>(SessionState::State::AuthorizedLoaded) == 2, "" );
    static_assert( static_cast<int>(SessionState::State::NoLongerAuthorized) == 3, "" );
    static_assert( static_cast<int>(SessionState::State::Dead) == 4, "" );
    
    return static_cast<int>( pos->second.current_state );
  }//int session_status( const char *session_token )

  
#if( !BUILD_FOR_WEB_DEPLOYMENT )
  int open_file_in_session( const char *sessionToken, const char *files_json )
  {
    vector<string> files, appurls;
    
    try
    {
      Wt::Json::Value result;
      Wt::Json::parse( files_json, result, true );
      
      if( result.type() != Wt::Json::Type::Array )
        throw runtime_error( "Json passed in was not an array" );
      
      const Wt::Json::Array &jsonfiles = result;
      for( const auto &val : jsonfiles )
      {
        const string valstr = val.orIfNull("");
        if( SpecUtils::is_file( valstr ) )
        {
          files.push_back( valstr );
        }else if( SpecUtils::istarts_with( valstr, "interspec://" ) )
        {
          appurls.push_back( valstr );
        }else if( SpecUtils::istarts_with( valstr, "raddata://g" ) )
        {
          appurls.push_back( valstr );
        }else
        {
          cerr << "File '" << valstr << "' is not a file" << endl;
        }
      }//for( const auto &val : jsonfiles )
    }catch( std::exception &e )
    {
      cerr << "Failed to parse '" << files_json
      << "' as valid JSON. Issue: " << e.what() << endl;
      return -1;
    }//try / catch
    
    
    //Look for session with 'externalid' and open file...
    string externalid = sessionToken;
    
    vector<string> files_and_urls = files;
    files_and_urls.insert( end(files_and_urls), begin(appurls), end(appurls) );
    
    bool kept = false;
    const string session_id = session_to_open_in( externalid, files_and_urls, kept );
    if( kept )
      return static_cast<int>( files_and_urls.size() );
    
    int numopened = 0;
    const bool had_session = InterSpecApp::runInSession( session_id, [&]( InterSpecApp *app ){
      for( const string &filename : files )
      {
        if( app->userOpenFromFileSystem( filename ) )
          numopened += 1;
        else
          cerr << "InterSpec failed to open file: '" << filename << "'" << endl;
      }
      
      for( const string &url : appurls )
      {
        if( app->handleAppUrl( url ) )
          numopened += 1;
        else
          cerr << "InterSpec failed to open app-url: '" << url << "'"  << endl;
      }
    } );
    
    if( had_session )
    {
      return numopened;
    }else
    {
      //I dont know why we would get here... but lets deal with it JIC
      cerr << "There is no app with externalid=" << externalid << endl;
      
#if( IOS )
      return -2;
#endif
      
      Wt::WServer *server = Wt::WServer::instance();
      if( server )
      {
        cerr << "Will ask ALL current sesssions to open file." << endl;
        
        server->postAll( std::bind( [files,appurls](){
          Wt::WApplication *wtap = wApp;
          if( !wtap )
          {
            //Not sure why this happens some times.
            cerr << "No WApplication::instance() in postAll(...)" << endl;
            return;
          }
          
          InterSpecApp *app = dynamic_cast<InterSpecApp *>( wtap );
          assert( app );
          
          InterSpec *interspec = app->viewer();
          assert( interspec );
          
          for( auto filename : files )
          {
            if( !app->userOpenFromFileSystem( filename ) )
              cerr << "InterSpec failed to open file filename" << endl;
          }
          
          for( const string &url : appurls )
          {
            if( !app->handleAppUrl( url ) )
              cerr << "InterSpec failed to open app-url: '" << url << "'"  << endl;
          }
          
          app->triggerUpdate();
        }) );
      }else
      {
        cerr << "There is no server running, not opening file." << endl;
      }
    }//if( had_session ) / else
    
    return -2;
  }

  bool pass_app_url_to_session( const char *session_token, const std::string &url )
  {
    bool used = false;
    const string session_id = session_to_open_in( session_token, {url}, used );
    const bool had_session = InterSpecApp::runInSession( session_id, [&used,&url]( InterSpecApp *app ){
      // TODO: need to figure out which platforms go through here, and if they are encoded.
      used = app->handleAppUrl( url );
    } );
    
    if( !had_session && !used )
    {
      cerr << "Failed to find session with token '" << session_token << "'" << endl;
    }

    return used;
  }//pass_app_url_to_session(....)


void set_file_to_open_on_load( const char *session_token, const std::string file_path )
{
  lock_guard<mutex> lock( ns_sessions_mutex );
  auto pos = ns_sessions.find( session_token );
  if( pos == end(ns_sessions) )
    throw runtime_error( "set_file_to_open_on_load: specified token is not present." );
  
  if( pos->second.current_state != SessionState::State::AuthorizedNotLoaded )
  {
    assert( 0 );
    throw runtime_error( "set_file_to_open_on_load: specified session has already been loaded" );
  }
  
  pos->second.initial_file_to_open = file_path;
}//void set_file_to_open_on_load(...)


std::string file_to_open_on_load( const std::string &session_token )
{
  lock_guard<mutex> lock( ns_sessions_mutex );
  auto pos = ns_sessions.find( session_token );
  if( pos == end(ns_sessions) )
  {
    //assert( 0 );
    return "";
  }
  
  return pos->second.initial_file_to_open;
}//file_to_open_on_load(...)


void clear_file_to_open_on_load( const std::string &session_token )
{
  lock_guard<mutex> lock( ns_sessions_mutex );
  auto pos = ns_sessions.find( session_token );
  if( pos != end(ns_sessions) )
    pos->second.initial_file_to_open.clear();
}//void clear_file_to_open_on_load( const std::string &session_token )


std::vector<std::string> session_started( const std::string &session_token )
{
  vector<string> waiting;
  
  lock_guard<mutex> lock( ns_sessions_mutex );
  auto pos = ns_sessions.find( session_token );
  if( pos != end(ns_sessions) )
  {
    pos->second.started = true;
    waiting.swap( pos->second.open_once_started );
  }
  
  return waiting;
}//std::vector<std::string> session_started( const std::string &session_token )


#if( !NO_WT_HTTP_SERVER )
void download_to_native_save( const std::string &url )
{
  Wt::WServer * const server = get_wt_server();
  if( !server )
  {
    Wt::log("error") << "download_to_native_save: no Wt server running for url='" << url << "'";
    return;
  }

  std::function<void(std::string,std::string)> save_handler
                                       = InterSpecApp::nativeFileSaveHandler();
  if( !save_handler )
  {
    Wt::log("error") << "download_to_native_save: no native file-save handler registered for url='" << url << "'";
    return;
  }

  Wt::Http::Client * const client = new Wt::Http::Client( server->ioService() );
  client->setTimeout( std::chrono::seconds(10) );
  client->setMaximumResponseSize( 512 * 1024 * 1024 );

  client->done().connect(
    [client, save_handler]( Wt::AsioWrapper::error_code err,
                            Wt::Http::Message response )
  {
    const std::unique_ptr<Wt::Http::Client> client_owner( client );

    if( err )
    {
      Wt::log("error") << "download_to_native_save: " << err.message();
      return;
    }

    if( response.status() != 200 )
    {
      Wt::log("error") << "download_to_native_save: HTTP status " << response.status();
      return;
    }

    // Parse Content-Disposition for the suggested filename, e.g.
    //  attachment;filename="Ba133_gammas.csv";filename*=UTF-8''Ba133_gammas.csv
    std::string filename = "download";
    const std::string * const disp = response.getHeader( "Content-Disposition" );
    if( disp )
    {
      std::vector<std::string> fields;
      SpecUtils::split( fields, *disp, ";" );
      for( std::string val : fields )
      {
        SpecUtils::trim( val );
        if( SpecUtils::istarts_with( val, "filename=" ) )
        {
          filename = val.substr( 9 );
          SpecUtils::erase_any_character( filename, "'\\/:?\"<>|" );
        }
      }
    }//if( disp )

    save_handler( response.body(), filename );
  } );

  if( !client->get( url ) )
  {
    Wt::log("error") << "download_to_native_save: get() failed for url='" << url << "'";
    delete client;
  }
}//void download_to_native_save( const std::string &url )
#endif // !NO_WT_HTTP_SERVER
#endif //#if( !BUILD_FOR_WEB_DEPLOYMENT )
  
  
#if( BUILD_AS_ELECTRON_APP || BUILD_AS_OSX_APP || BUILD_AS_WX_WIDGETS_APP )

  

  DesktopAppConfig::DesktopAppConfig()
    :
#if( BUILD_AS_ELECTRON_APP || BUILD_AS_WX_WIDGETS_APP )
    m_proxy{},
#endif
    m_http_port( 0 ),
    m_require_token( true ),
    m_allow_restore( true ),
    m_open_dev_tools( false )
#if( USE_LEAFLET_MAP )
    , m_arcgis_key("")
#endif
    , m_max_undo_steps( 250 )
  {
  }

  DesktopAppConfig DesktopAppConfig::init( const string &app_data_dir, 
                                           const string &user_data_dir )
  {
    DesktopAppConfig config;

    const string file_name = "InterSpec_app_settings.json";

    // lamda function which will update `config` with just the properties
    //  a file has in it.  If file not present, just returns.  Throws
    //  exception if JSON invalid, or data type is incorrect.
    auto update_config_from_json_file = [&config]( const string &filename ){
#ifdef _WIN32
      std::ifstream infile( SpecUtils::convert_from_utf8_to_utf16(filename).c_str(), ios::in | ios::binary );
#else
      std::ifstream infile( filename.c_str(), ios::in | ios::binary );
#endif
      if( !infile )
        return;

      infile.seekg( 0, std::ios::end );
      const size_t len = infile.tellg();
      std::string json( len, ' ' );
      infile.seekg( 0 );
      infile.read( &json[0], len );

      Wt::Json::Value baseValue;
      try
      {
        Wt::Json::parse( json, baseValue );  //Throws ParseError on failure
      } catch( Wt::Json::ParseError &e )
      {
        throw runtime_error( "Invalid JSON: " + string( e.what() ) );
      }

      Wt::Json::Object &base = baseValue;

#if( BUILD_AS_ELECTRON_APP || BUILD_AS_WX_WIDGETS_APP )
      if( base.contains( "ProxySetting" ) )
      {
        const Wt::Json::Value &val = base.get( "ProxySetting" );
        if( val.type() != Wt::Json::Type::String )
          throw runtime_error( "ProxySetting must be a string value" );
        config.m_proxy = val.orIfNull("");
      }
#endif

      if( base.contains( "HttpPortToServeOn" ) )
      {
        const Wt::Json::Value &val = base.get( "HttpPortToServeOn" );
        if( val.type() != Wt::Json::Type::Number )
          throw runtime_error( "HttpPortToServeOn must be a non-negative integer" );
        const int port = val.toNumber().orIfNull( 0 );
        if( (port < 0) || (port > std::numeric_limits<unsigned short int>::max()) )
          throw runtime_error( "HttpPortToServeOn out of range" );

        config.m_http_port = static_cast<unsigned short int>(port);
      }

      if( base.contains( "AllowTokenFreeSessions" ) )
      {
        const Wt::Json::Value &val = base.get( "AllowTokenFreeSessions" );
        if( val.type() != Wt::Json::Type::Bool )
          throw runtime_error( "AllowTokenFreeSessions must be boolean" );
       
        config.m_require_token = !val.toBool();
      }

      if( base.contains( "RestorePreviousSession" ) )
      {
        const Wt::Json::Value &val = base.get( "RestorePreviousSession" );
        if( val.type() != Wt::Json::Type::Bool )
          throw runtime_error( "RestorePreviousSession must be boolean" );

        config.m_allow_restore = val.toBool();
      }

      if( base.contains( "OpenDevTools" ) )
      {
        const Wt::Json::Value &val = base.get( "OpenDevTools" );
        if( val.type() != Wt::Json::Type::Bool )
          throw runtime_error( "OpenDevTools must be boolean" );

        config.m_open_dev_tools = val.toBool();
      }
      
#if( USE_LEAFLET_MAP )
      if( base.contains( "ArcGisKey" ) )
      {
        const Wt::Json::Value &val = base.get( "ArcGisKey" );
        if( val.type() != Wt::Json::Type::String )
          throw runtime_error( "ArcGisKey must be string" );

        config.m_arcgis_key = val.orIfNull("");
      }
#endif //USE_LEAFLET_MAP
      
      if( base.contains( "MaxUndoSteps" ) )
      {
        const Wt::Json::Value &val = base.get( "MaxUndoSteps" );
        if( val.type() != Wt::Json::Type::Number )
          throw runtime_error( "MaxUndoSteps must be a number" );
       
        config.m_max_undo_steps = val.toNumber();
      }
    };// update_config_from_json_file lamda


    if( !app_data_dir.empty() )
    {
      const string app_file = SpecUtils::append_path( app_data_dir, file_name );
      update_config_from_json_file( app_file );
    }

    if( !app_data_dir.empty() )
    {
      const string app_file = SpecUtils::append_path( SpecUtils::append_path(app_data_dir, "config"), file_name );
      update_config_from_json_file( app_file );
    }

    if( !user_data_dir.empty() )
    {
      const string user_file = SpecUtils::append_path( user_data_dir, file_name );
      update_config_from_json_file( user_file );
    }
      
    return config;
  }//
#endif

#if( USE_LLM_INTERFACE )
std::shared_ptr<const LlmConfig> llm_config()
{
  std::lock_guard<std::mutex> llm_config_lock( ns_llm_config_mutex );
  if( !ns_llm_config.get() )
    ns_llm_config = LlmConfig::load(); //Throws exception if invalid config file, returns null if no config file
  return ns_llm_config;
}

#if( USE_MCP_SERVER && !NO_WT_HTTP_SERVER )
/** Bring the running MCP server resource into line with `config`.

 The MCP resource captures its enabled/token/registry state at construction, so a change is applied
 by tearing the resource down and (if still enabled) rebuilding it.  We only do so when something
 relevant actually changed, to avoid disrupting in-flight MCP requests on unrelated config edits.

 Caller must NOT hold ns_mcp_mutex.  `tokenChanged` is true when the bearer token differs from the
 currently-applied one (forces a restart even if it stays enabled).
 */
static void reconcile_mcp_resource( const std::shared_ptr<const LlmConfig> &config, const bool tokenChanged )
{
  std::lock_guard<std::mutex> mcp_lock( ns_mcp_mutex );

  const bool wantEnabled = config && config->mcpServer.enabled;
  const bool haveResource = (ns_mcp_resource != nullptr);

  // Rebuild only on a real change: start/stop, or a token change while it stays enabled.
  const bool needRebuild = (wantEnabled != haveResource) || (wantEnabled && tokenChanged);
  if( !needRebuild )
    return;

  // Tear down the current resource: remove the route first so no new request can be dispatched to
  // it, then delete it (WResource::beingDeleted() guards any in-flight handler).
  if( ns_mcp_resource )
  {
    if( ns_server )
      ns_server->removeEntryPoint( "/mcp-api" );
    ns_mcp_resource.reset();
  }

  if( !wantEnabled )
  {
    std::cout << "MCP server stopped (disabled in the updated LLM configuration)." << std::endl;
    return;
  }

#if( MCP_ENABLE_AUTH )
  if( config->mcpServer.bearerToken == LlmConfig::McpServer::sm_invalid_bearer_token )
  {
    std::cerr << "MCP server not (re)started: bearer token is still the placeholder"
                 " 'INVALID-BEARER-TOKEN'." << std::endl;
    return;
  }
#endif

  if( !ns_server )
    return;

  try
  {
    ns_mcp_resource = std::make_unique<LlmMcpResource>( config );
    ns_server->addResource( ns_mcp_resource.get(), "/mcp-api" );
    std::cout << "MCP server (re)started at " << InterSpecServer::urlBeingServedOn()
              << "/mcp-api" << std::endl;
  }catch( const std::exception &e )
  {
    std::cerr << "Failed to (re)start MCP server: " << e.what() << std::endl;
    ns_mcp_resource.reset();
  }
}//reconcile_mcp_resource(...)
#endif // USE_MCP_SERVER && !NO_WT_HTTP_SERVER


void set_llm_config( std::shared_ptr<const LlmConfig> config )
{
  std::shared_ptr<const LlmConfig> previous;
  {
    std::lock_guard<std::mutex> llm_config_lock( ns_llm_config_mutex );
    previous = ns_llm_config;
    ns_llm_config = config;
  }

#if( USE_MCP_SERVER && !NO_WT_HTTP_SERVER )
  // Apply MCP server changes live (the LLM assistant already reads the swapped pointer above).
  bool tokenChanged = false;
#if( MCP_ENABLE_AUTH )
  const std::string oldTok = previous ? previous->mcpServer.bearerToken : std::string();
  const std::string newTok = config ? config->mcpServer.bearerToken : std::string();
  tokenChanged = (oldTok != newTok);
#endif
  reconcile_mcp_resource( config, tokenChanged );
#else
  (void)previous;
#endif
}
#endif
}//namespace InterSpecServer

