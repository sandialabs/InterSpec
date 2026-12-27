#include "InterSpec_config.h"
#include "InterSpec/LlmConfig.h"

#include <cmath>
#include <limits>
#include <mutex>
#include <cctype>
#include <algorithm>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <stdexcept>

#include <rapidxml/rapidxml.hpp>
#include <rapidxml/rapidxml_print.hpp>

#include <nlohmann/json.hpp>

#include "SpecUtils/StringAlgo.h"
#include "SpecUtils/Filesystem.h"
#include "SpecUtils/RapidXmlUtils.hpp"

#include "InterSpec/InterSpec.h"
#include "InterSpec/XmlUtils.hpp"
#include "InterSpec/UserLibrary.h"
#include "InterSpec/PhysicalUnits.h"
#include "InterSpec/LlmModelPresets.h"



using namespace std;

static_assert( USE_LLM_INTERFACE, "You should not include this library unless USE_LLM_INTERFACE is enabled" );

std::string agentTypeToString( AgentType type )
{
  switch( type )
  {
    case AgentType::MainAgent:       return "MainAgent";
    case AgentType::NuclideId:       return "NuclideId";
    case AgentType::ActivityFit:     return "ActivityFit";
    case AgentType::Isotopics:       return "Isotopics";
    case AgentType::KnowledgeBase:   return "KnowledgeBase";
    case AgentType::EnergyCalibration: return "EnergyCalibration";
    case AgentType::SpectrumTimeHistory: return "SpectrumTimeHistory";
    case AgentType::InSitu:          return "InSitu";
    case AgentType::McpServer:       return "McpServer";
  }

  throw std::invalid_argument( "Unknown AgentType" );
}//agentTypeToString(...)


const std::vector<AgentType> &definedAgentTypes()
{
  static const std::vector<AgentType> types{
    AgentType::MainAgent,
    AgentType::NuclideId,
    AgentType::ActivityFit,
    AgentType::Isotopics,
    AgentType::KnowledgeBase,
    AgentType::EnergyCalibration,
    AgentType::SpectrumTimeHistory,
    AgentType::InSitu
  };
  return types;
}//definedAgentTypes()


AgentType stringToAgentType( const std::string &name )
{
  if( name == "MainAgent" )       return AgentType::MainAgent;
  if( name == "NuclideId" )       return AgentType::NuclideId;
  if( name == "ActivityFit" )     return AgentType::ActivityFit;
  if( name == "Isotopics" )       return AgentType::Isotopics;
  if( name == "KnowledgeBase" )   return AgentType::KnowledgeBase;
  if( name == "EnergyCalibration" ) return AgentType::EnergyCalibration;
  if( name == "SpectrumTimeHistory" ) return AgentType::SpectrumTimeHistory;
  if( name == "InSitu" )          return AgentType::InSitu;
  if( (name == "McpServer") || (name == "Mcp") ) return AgentType::McpServer;

  throw std::invalid_argument( "Unknown agent name: " + name );
}//stringToAgentType(...)

const std::string LlmConfig::McpServer::sm_invalid_bearer_token = "INVALID-BEARER-TOKEN";


namespace
{
  std::mutex ns_config_dir_mutex;
  std::string ns_config_dir;

  /** Replaces, in place, every attribute, element, and data value of `node` and its descendants
   that is entirely an `env(...)` reference.  Returns true if any value was replaced.
   */
  bool resolve_env_references( rapidxml::xml_node<char> *node, rapidxml::xml_document<char> &doc )
  {
    bool any = false;

    const auto resolve = [&doc,&any]( auto *item ){
      bool was_reference = false;
      const string resolved = LlmConfig::resolveEnvReference( string(item->value(), item->value_size()),
                                                              was_reference );
      if( was_reference )
      {
        item->value( doc.allocate_string( resolved.c_str(), resolved.size() + 1 ), resolved.size() );
        any = true;
      }
    };

    for( rapidxml::xml_attribute<char> *attrib = node->first_attribute(); attrib; attrib = attrib->next_attribute() )
      resolve( attrib );

    const rapidxml::node_type type = node->type();
    if( (type == rapidxml::node_element) || (type == rapidxml::node_data) || (type == rapidxml::node_cdata) )
      resolve( node );

    for( rapidxml::xml_node<char> *child = node->first_node(); child; child = child->next_sibling() )
    {
      if( resolve_env_references( child, doc ) )
        any = true;
    }

    return any;
  }//resolve_env_references(...)


  /** Gives each element with a CDATA section its text as its value, as rapidxml does for elements with only plain text. */
  void set_values_from_cdata( rapidxml::xml_node<char> *node, rapidxml::xml_document<char> &doc )
  {
    bool has_cdata = false;
    for( rapidxml::xml_node<char> *child = node->first_node(); child; child = child->next_sibling() )
    {
      has_cdata = (has_cdata || (child->type() == rapidxml::node_cdata));
      set_values_from_cdata( child, doc );
    }

    if( has_cdata )
    {
      const string text = XmlUtils::get_element_text( node );
      node->value( doc.allocate_string( text.c_str(), text.size() + 1 ), text.size() );
    }
  }//set_values_from_cdata(...)


  /** Reads a setting that is true or false (or, if it is empty, false), see #LlmConfig::boolFromText.
   @throws std::runtime_error if it is anything else.
   */
  bool parse_bool( const string &value, const char *name )
  {
    if( SpecUtils::trim_copy( value ).empty() )
      return false;

    const std::optional<bool> answer = LlmConfig::boolFromText( value );
    if( !answer )
      throw runtime_error( "Invalid '" + string(name) + "' value '" + value + "'; it must be true or false." );
    return *answer;
  }//parse_bool(...)


  /** Reads a setting that is an element of `parent`, and is true or false.
   @throws std::runtime_error if it is missing, empty, or anything else.
   */
  bool get_bool_element( const rapidxml::xml_node<char> *parent, const char *name )
  {
    const string value = SpecUtils::xml_value_str( parent->first_node( name ) );
    if( SpecUtils::trim_copy( value ).empty() )
      throw runtime_error( "'" + string(name) + "' is missing, or empty; it must be true or false." );
    return parse_bool( value, name );
  }//get_bool_element(...)


  /** Reads an optional token count of a model (e.g., "32000", "32,000", or "32k"); 0 if there is none.
   @throws std::runtime_error if it is anything else.
   */
  int parse_token_count( const rapidxml::xml_node<char> *model_node, const char *name )
  {
    const string value = SpecUtils::xml_value_str( model_node->first_node( name ) );
    if( SpecUtils::trim_copy( value ).empty() )
      return 0;

    const std::optional<int> answer = LlmConfig::tokenCountFromText( PhysicalUnits::removeThousandsCommas( value ) );
    if( !answer )
      throw runtime_error( "Invalid <" + string(name) + "> value '" + value + "'; it must be a number of tokens, like 32000, 128k, or 1M." );
    return *answer;
  }//parse_token_count(...)
}//namespace


void LlmConfig::setConfigDirectory( const std::string &dir )
{
  std::lock_guard<std::mutex> lock( ns_config_dir_mutex );
  ns_config_dir = dir;
}


std::string LlmConfig::configDirectory()
{
  std::lock_guard<std::mutex> lock( ns_config_dir_mutex );
  return ns_config_dir;
}


std::optional<int> LlmConfig::tokenCountFromText( const std::string &text )
{
  string number = SpecUtils::trim_copy( text );
  const char suffix = number.empty() ? '\0' : number.back();
  const double multiple = ((suffix == 'k') || (suffix == 'K')) ? 1.0E3 : (((suffix == 'm') || (suffix == 'M')) ? 1.0E6 : 1.0);

  if( multiple == 1.0 )
  {
    int count = 0;
    return XmlUtils::parse_number( number, count ) ? std::optional<int>( count ) : std::nullopt;
  }

  number.pop_back();
  SpecUtils::trim( number );
  double value = 0.0;
  if( (number.find_first_not_of( "0123456789." ) != string::npos) || !XmlUtils::parse_number( number, value ) )
    return std::nullopt;

  // The product may be off in its last digits, e.g., that of "1.001k"
  const double count = std::round( value * multiple );
  if( (std::fabs( value*multiple - count ) > 1.0E-3) || (count > std::numeric_limits<int>::max()) )
    return std::nullopt;

  return static_cast<int>( count );
}//std::optional<int> tokenCountFromText( const std::string &text )


std::optional<bool> LlmConfig::boolFromText( std::string text )
{
  SpecUtils::trim( text );
  if( (text.size() > 1) && ((text.front() == '"') || (text.front() == '\'')) && (text.back() == text.front()) )
    text = SpecUtils::trim_copy( text.substr( 1, text.size() - 2 ) );

  for( const char * const yes : { "true", "yes", "y", "t", "on", "1", "enabled" } )
  {
    if( SpecUtils::iequals_ascii( text, yes ) )
      return true;
  }

  for( const char * const no : { "false", "no", "n", "f", "off", "0", "disabled" } )
  {
    if( SpecUtils::iequals_ascii( text, no ) )
      return false;
  }

  return std::nullopt;
}//std::optional<bool> boolFromText( std::string text )


std::string LlmConfig::resolveEnvReference( const std::string &value, bool &wasReference )
{
  wasReference = false;

  string trimmed = value;
  SpecUtils::trim( trimmed );
  if( (trimmed.size() < 5) || !SpecUtils::starts_with( trimmed, "env(" ) || (trimmed.back() != ')') )
    return value;

  const string inner = trimmed.substr( 4, trimmed.size() - 5 );
  const size_t comma_pos = inner.find( ',' );

  string name = inner.substr( 0, comma_pos );
  SpecUtils::trim( name );

  std::optional<string> default_value;
  if( comma_pos != string::npos )
  {
    default_value = inner.substr( comma_pos + 1 );
    SpecUtils::trim( *default_value );
  }

  const bool valid_name = !name.empty()
                          && std::all_of( begin(name), end(name), []( const char c ){
                            return std::isalnum( static_cast<unsigned char>(c) ) || (c == '_');
                          } );
  if( !valid_name )
    throw runtime_error( "Invalid env() reference '" + trimmed + "'." );

  if( !SpecUtils::starts_with( name, "INTERSPEC_" ) )
    throw runtime_error( "env() reference to '" + name + "' is not allowed; only environment"
                         " variables whose names start with INTERSPEC_ may be used." );

  wasReference = true;

  const char * const env_value = std::getenv( name.c_str() );
  if( env_value )
    return SpecUtils::trim_copy( env_value );

  if( default_value.has_value() )
    return default_value.value();

  throw runtime_error( "Environment variable '" + name + "', referenced by the LLM config, is not set." );
}//LlmConfig::resolveEnvReference(...)


LlmConfig::LlmApi::ApiFormat LlmConfig::LlmApi::parseApiFormat( const std::string &str )
{
  if( SpecUtils::iequals_ascii( str, "openai_chat" )
     || SpecUtils::iequals_ascii( str, "openai_chat_completions" )
     || SpecUtils::iequals_ascii( str, "openai" )
     || SpecUtils::iequals_ascii( str, "chat" ) )
    return ApiFormat::OpenAiChat;

  if( SpecUtils::iequals_ascii( str, "openai_responses" )
     || SpecUtils::iequals_ascii( str, "responses" ) )
    return ApiFormat::OpenAiResponses;

  if( SpecUtils::iequals_ascii( str, "anthropic" )
     || SpecUtils::iequals_ascii( str, "claude" )
     || SpecUtils::iequals_ascii( str, "messages" ) )
    return ApiFormat::Anthropic;

  throw std::runtime_error( "Invalid apiFormat value: '" + str + "'."
    " Valid values are 'openai_chat', 'openai_responses', or 'anthropic'." );
}//LlmConfig::LlmApi::parseApiFormat(...)


const char *LlmConfig::LlmApi::apiFormatToString( ApiFormat fmt )
{
  switch( fmt )
  {
    case ApiFormat::OpenAiChat:      return "openai_chat";
    case ApiFormat::OpenAiResponses: return "openai_responses";
    case ApiFormat::Anthropic:       return "anthropic";
  }
  throw std::invalid_argument( "Unknown ApiFormat" );
}//LlmConfig::LlmApi::apiFormatToString(...)


LlmConfig::LlmApi::HttpBackend LlmConfig::LlmApi::parseHttpBackend( const std::string &str )
{
  if( SpecUtils::iequals_ascii( str, "auto" ) )
    return HttpBackend::Auto;

  if( SpecUtils::iequals_ascii( str, "browser" )
     || SpecUtils::iequals_ascii( str, "fetch" ) )
    return HttpBackend::Browser;

  if( SpecUtils::iequals_ascii( str, "native" )
     || SpecUtils::iequals_ascii( str, "cpp" ) )
    return HttpBackend::Native;

  throw std::runtime_error( "Invalid httpBackend value: '" + str + "'."
    " Valid values are 'auto', 'browser', or 'native'." );
}//LlmConfig::LlmApi::parseHttpBackend(...)


const char *LlmConfig::LlmApi::httpBackendToString( HttpBackend backend )
{
  switch( backend )
  {
    case HttpBackend::Auto:    return "auto";
    case HttpBackend::Browser: return "browser";
    case HttpBackend::Native:  return "native";
  }
  throw std::invalid_argument( "Unknown HttpBackend" );
}//LlmConfig::LlmApi::httpBackendToString(...)


LlmConfig::LlmApi::ApiFormat LlmConfig::LlmApi::detectApiFormat( const std::string &endpoint )
{
  // Strip any query string / fragment, then any trailing slash, to get a clean path for the
  // suffix tests below.
  std::string url = endpoint;
  const size_t q = url.find_first_of( "?#" );
  if( q != std::string::npos )
    url = url.substr( 0, q );
  while( !url.empty() && (url.back() == '/') )
    url.pop_back();

  if( SpecUtils::icontains( url, "api.anthropic.com" ) || SpecUtils::iends_with( url, "/messages" ) )
    return ApiFormat::Anthropic;

  if( SpecUtils::iends_with( url, "/responses" ) )
    return ApiFormat::OpenAiResponses;

  return ApiFormat::OpenAiChat;
}//LlmConfig::LlmApi::detectApiFormat(...)


size_t LlmConfig::LlmApi::selectModel( const std::string &name )
{
  if( name.empty() )
    throw runtime_error( "No model name given." );
  if( activeProviderIndex >= providers.size() )
    throw runtime_error( "There is no active LLM provider to select model '" + name + "' from." );

  ApiProvider &provider = providers[activeProviderIndex];
  for( size_t i = 0; i < provider.models.size(); ++i )
  {
    if( provider.models[i].name == name )
    {
      provider.activeModelIndex = i;
      return i;
    }
  }

  // Not listed: add it at the end (so `judgeModelIndex` stays valid), with what the presets know.
  ModelInfo model;
  model.name = name;
  const shared_ptr<const LlmModelPresets> presets = LlmModelPresets::load();
  const optional<LlmModelPresets::ModelDefaults> defaults
                            = presets ? presets->defaultsFor( name, provider.apiEndpoint ) : nullopt;
  if( defaults )
    defaults->applyTo( model );

  provider.models.push_back( std::move( model ) );
  provider.activeModelIndex = provider.models.size() - 1;
  return provider.activeModelIndex;
}//size_t LlmConfig::LlmApi::selectModel( const std::string &name )


std::optional<LlmConfig::LlmApi::ModelTier> LlmConfig::LlmApi::parseModelTier( std::string str )
{
  SpecUtils::trim( str );
  SpecUtils::to_lower_ascii( str );

  if( str.empty() || (str == "auto") )
    return ModelTier::Auto;
  if( str == "small" )
    return ModelTier::Small;
  if( str == "medium" )
    return ModelTier::Medium;
  if( str == "frontier" )
    return ModelTier::Frontier;

  return std::nullopt;
}//parseModelTier(...)


const char *LlmConfig::LlmApi::modelTierToString( const ModelTier tier )
{
  switch( tier )
  {
    case ModelTier::Auto:     return "auto";
    case ModelTier::Small:    return "small";
    case ModelTier::Medium:   return "medium";
    case ModelTier::Frontier: return "frontier";
  }
  assert( 0 );
  return "auto";
}//modelTierToString(...)


std::optional<std::variant<bool,LlmConfig::LlmApi::ReasoningEffort>> LlmConfig::LlmApi::parseReasoning( std::string str )
{
  SpecUtils::trim( str );
  SpecUtils::to_lower_ascii( str );

  if( const std::optional<bool> on = LlmConfig::boolFromText( str ) )
    return *on;
  if( str == "low" )
    return ReasoningEffort::low;
  if( str == "medium" )
    return ReasoningEffort::medium;
  if( str == "high" )
    return ReasoningEffort::high;

  return std::nullopt;
}//LlmApi::parseReasoning(...)


std::string LlmConfig::configFilePath( const std::string &filename )
{
  // A deployment's config directory (--llm-config-dir) comes first; then user files in
  //  writableDataDirectory() override default files in staticDataDirectory().
  const string config_dir = LlmConfig::configDirectory();
  if( !config_dir.empty() && SpecUtils::is_file( SpecUtils::append_path(config_dir, filename) ) )
    return SpecUtils::append_path( config_dir, filename );

#if( BUILD_AS_ELECTRON_APP || IOS || ANDROID || BUILD_AS_OSX_APP || BUILD_AS_LOCAL_SERVER || BUILD_AS_WX_WIDGETS_APP || BUILD_AS_UNIT_TEST_SUITE )
  const string user_data_dir = ([](){ try{ return InterSpec::writableDataDirectory(); }catch(...){ return ""s; } })();
  if( !user_data_dir.empty() && SpecUtils::is_file(SpecUtils::append_path(user_data_dir,filename)) )
    return SpecUtils::append_path(user_data_dir,filename);
#endif

  const string static_data_dir = InterSpec::staticDataDirectory();
  return SpecUtils::append_path(static_data_dir,filename);
}//std::string LlmConfig::configFilePath( const std::string &filename )


std::vector<std::string> LlmConfig::agentFiles( const AgentType type )
{
  const string filename = "llm_agent_" + agentTypeToString( type ) + ".xml";

  // A deployment's config directory always wins.
  const string config_dir = LlmConfig::configDirectory();
  if( !config_dir.empty() && SpecUtils::is_file( SpecUtils::append_path(config_dir, filename) ) )
    return { SpecUtils::append_path( config_dir, filename ) };

#if( USE_USER_LIBRARY )
  // The file the user library picks: the user's choice, else the user's own (`llm_agents/*.xml`, or
  //  this older single file in the user data folder) over a package's over InterSpec's own.  A
  //  package's file that can't be read falls back to InterSpec's, so a package can't disable the
  //  assistant; the user's own file is used as-is, so they see what is wrong with it.
  if( UserLibrary::available() )
  {
    // The user's own older-style file for this agent, if it can't be read: used anyway, so loading
    //  fails with its error (as before), rather than quietly using another agent definition.
    const string legacy = SpecUtils::append_path( InterSpec::writableDataDirectory(), filename );
    if( SpecUtils::is_file( legacy )
        && !UserLibrary::disabledPaths( "llm_agent" ).count( SpecUtils::lexically_normalize_path( legacy ) ) )
    {
      UserLibrary::FoundItem legacy_item;
      legacy_item.path = legacy;
      if( UserLibrary::validateItem( "llm_agent", legacy_item ).status == UserLibrary::Status::Unreadable )
        return { legacy };
    }

    const optional<UserLibrary::Item> chosen = UserLibrary::resolve( "llm_agent", agentTypeToString( type ) );
    if( chosen )
    {
      vector<string> answer{ chosen->found.path };
      if( chosen->source.kind == UserLibrary::SourceKind::Package )
        answer.push_back( SpecUtils::append_path( InterSpec::staticDataDirectory(), filename ) );
      return answer;
    }
  }//if( UserLibrary::available() )
#endif

  return { configFilePath( filename ) };
}//agentFiles(...)


std::shared_ptr<LlmConfig> LlmConfig::load()
{
#if( BUILD_AS_MCP_HTTP_SERVER )
  // A multi-session server must run with the configuration it was deployed with, never one found in
  //  a user or static data directory.
  const string config_dir = LlmConfig::configDirectory();
  if( config_dir.empty() )
    throw runtime_error( "An LLM config directory (--llm-config-dir) must be specified for the MCP"
                         " agent server." );

  if( !SpecUtils::is_file( SpecUtils::append_path(config_dir, "llm_config.xml") ) )
    throw runtime_error( "No 'llm_config.xml' in the LLM config directory '" + config_dir + "'." );
#endif

  const string configPath = configFilePath( "llm_config.xml" );
  const string toolsPath = configFilePath( "llm_tools_config.xml" );
  
  std::shared_ptr<LlmConfig> config = make_shared<LlmConfig>();
  
  // No `llm_config.xml` is distributed with InterSpec; it is created by the "LLM Provider Settings"
  //  window.  If there isnt one, leave the default config (LLM and MCP disabled, no providers), so the
  //  assistant prompts the user to configure a provider.
  if( SpecUtils::is_file( configPath ) )
  {
    try
    {
      std::pair<LlmApi, McpServer> apiAndMcp = loadApiAndMcpConfigs( configPath, &config->usesEnvReferences );
      config->llmApi = std::move(apiAndMcp.first);
      config->mcpServer = std::move(apiAndMcp.second);
    }catch( const std::exception &e )
    {
      cerr << "Failed to load LLM config from '" << configPath << "': " << e.what() << endl;
      throw; // rethrow
    }
  }//if( SpecUtils::is_file( configPath ) )

  // With a browser-side transport, API keys are handed to page JavaScript - which, in a server
  //  running LLM-written code for untrusted users, is not a place secrets may go; and the stdio
  //  server has no browser at all.
#if( BUILD_AS_MCP_HTTP_SERVER || BUILD_AS_MCP_STDIO_SERVER )
  config->llmApi.httpBackend = LlmApi::HttpBackend::Native;
  for( LlmApi::ApiProvider &provider : config->llmApi.providers )
    provider.httpBackend = LlmApi::HttpBackend::Native;
#endif

#if( BUILD_AS_MCP_STDIO_SERVER )
  // Launching the stdio server is the opt-in to MCP, so <McpServer><Enabled> is not needed - nor is
  //  a llm_config.xml at all; but without this, the early return below would skip loading the tools.
  config->mcpServer.enabled = true;
#endif

#if( BUILD_AS_UNIT_TEST_SUITE )
  // We dont have any unit-tests that call out to a LLM, but we do have some tests that require a valid LLM config,
  //  so we will stub a dummy one in here - this must come before the early return below.
  config->llmApi.enabled = true;
  config->llmApi.rag_url = "";
  {
    LlmApi::ModelInfo stubModel;
    stubModel.name = "AnInvalidMdoel";
    stubModel.maxTokens = 4000;
    stubModel.contextLengthLimit = 128000;

    LlmApi::ApiProvider stubProvider;
    stubProvider.apiEndpoint = "http://localhost:1234556787";
    stubProvider.bearerToken = "AnInvalidBearerToken...";
    stubProvider.models.push_back( std::move( stubModel ) );

    config->llmApi.providers.clear();
    config->llmApi.providers.push_back( std::move( stubProvider ) );
    config->llmApi.activeProviderIndex = 0;
  }
#endif

  if( !config->llmApi.enabled && !config->mcpServer.enabled )
  {
    cout << "Not enabling LLM assistant or MCP server." << endl;
    return config;
  }
  
  // Load each agent from its own file (e.g., "llm_agent_NuclideId.xml"); see `agentFiles()`.
  {
    for( const AgentType agentType : definedAgentTypes() )
    {
      const vector<string> agentPaths = agentFiles( agentType );
      for( size_t i = 0; i < agentPaths.size(); ++i )
      {
        const string &agentPath = agentPaths[i];
        try
        {
          for( AgentConfig agent : loadAgentsFromFile( agentPath ) )
          {
            if( agent.type == agentType )
              config->agents.push_back( std::move( agent ) );
          }
          break;
        }catch( const std::exception &e )
        {
          cerr << "Failed to load agent config from '" << agentPath << "': " << e.what() << endl;
          if( (i + 1) == agentPaths.size() )
            throw;
        }
      }//for( loop over files to try )
    }//for( const AgentType agentType : definedAgentTypes() )

    // Verify that all required agents have been loaded
    auto requireAgent = []( const AgentType type, const LlmConfig &config ) {
      for( const AgentConfig &agent : config.agents )
      {
        if( agent.type == type )
          return;
      }
      throw std::runtime_error( "Required agent '" + agentTypeToString(type) + "' not found in agent configuration" );
    };

    requireAgent( AgentType::MainAgent, *config );
    requireAgent( AgentType::NuclideId, *config );
    requireAgent( AgentType::ActivityFit, *config );
    requireAgent( AgentType::KnowledgeBase, *config );
  }
   
  try
  {
    config->tools = loadToolConfigsFromFile(toolsPath);
  }catch( const std::exception &e )
  {
    // If user provided any override file and it failed to parse, return nullptr
    cerr << "Failed to load LLM tool config from '" << toolsPath << "': " << e.what() << endl;
    throw; // rethrow
  }

  return config;
}//LlmConfig LlmConfig::load()


std::pair<LlmConfig::LlmApi, LlmConfig::McpServer> LlmConfig::loadApiAndMcpConfigs( const std::string &llmConfigPath,
                                                                                    bool *usesEnvReferences )
{
  try
  {
    std::vector<char> xmlContent;
    SpecUtils::load_file_data( llmConfigPath.c_str(), xmlContent );

    rapidxml::xml_document<char> doc;
    const int flags = rapidxml::parse_trim_whitespace; // parse_normalize_whitespace would collapse newlines in text content

    doc.parse<flags>( &xmlContent[0] );

    // Resolve env(...) references up front, so every value read below sees the final value.
    const bool used_env_refs = resolve_env_references( &doc, doc );
    if( usesEnvReferences )
      *usesEnvReferences = used_env_refs;
    set_values_from_cdata( &doc, doc );

    const rapidxml::xml_node<char> * const root = XML_FIRST_NODE(&doc, "LlmConfig");
    if( !root )
      throw std::runtime_error("Missing LlmConfig root node");


    // A reminder double check these logics when changing RoiRange::sm_xmlSerializationVersion
    static_assert( LlmConfig::sm_xmlSerializationVersion == 0,
                  "needs to be updated for new serialization version." );

    XmlUtils::check_xml_version( root, LlmConfig::sm_xmlSerializationVersion );

    LlmApi llmApi;
    McpServer mcpServer;

    {// Begin load LLM API settings
      const rapidxml::xml_node<char> * const llmApiNode = XML_FIRST_NODE(root, "LlmApi");
      if( !llmApiNode )
        throw runtime_error( "Missing 'LlmApi' node." );

      static_assert( LlmApi::sm_xmlSerializationVersion == 1,
                    "needs to be updated for new serialization version." );

      // check_xml_version throws only if version > required, so version 0 is accepted
      XmlUtils::check_xml_version( llmApiNode, LlmApi::sm_xmlSerializationVersion );

      const int apiVersion = XmlUtils::get_int_attribute( llmApiNode, "version" );

      llmApi.enabled = get_bool_element( llmApiNode, "Enabled" );
#if( BUILD_AS_UNIT_TEST_SUITE )
      // The default config is to disable the LLM stuff, but we need this enabled for unit tests
      //  (none of the unit-tests actually call out to the LLM - they just test the interfaces)
      if( !llmApi.enabled )
      {
        cerr << "Warning: everridding LLM config file - enabling LLM for unit-test functions" << endl;
        llmApi.enabled = true;
      }
#endif

      // Helper lambda to parse a "reasoning" attribute from a Model node into a variant
      auto parseReasoningAttr = []( const rapidxml::xml_node<char> *node ) -> std::variant<bool, LlmApi::ReasoningEffort>
      {
        const rapidxml::xml_attribute<char> * const reasoningAttr = XML_FIRST_ATTRIB( node, "reasoning" );
        if( !reasoningAttr )
          return false;

        const string reasoning_str = SpecUtils::xml_value_str( reasoningAttr );
        const std::optional<std::variant<bool, LlmApi::ReasoningEffort>> reasoning
                                                              = LlmApi::parseReasoning( reasoning_str );
        if( reasoning.has_value() )
          return reasoning.value();

        cerr << "Warning: Invalid reasoning value '" << reasoning_str << "', ignoring. "
             << "Valid values are: true, false, low, medium, high" << endl;
        return false;
      };//parseReasoningAttr lambda

      // Helper lambda to parse the optional "modelTier" attribute of a Model node.  The older
      //  "instructionVerbosity" attribute (never used by any template) is mapped onto a tier, so files
      //  written by earlier versions keep their intent; it is not written back out.
      auto parseModelTierAttr = []( const rapidxml::xml_node<char> *node ) -> LlmApi::ModelTier
      {
        const rapidxml::xml_attribute<char> * const tierAttr = XML_FIRST_ATTRIB( node, "modelTier" );
        if( tierAttr )
        {
          const string tier_str = SpecUtils::xml_value_str( tierAttr );
          const std::optional<LlmApi::ModelTier> tier = LlmApi::parseModelTier( tier_str );
          if( tier.has_value() )
            return tier.value();

          cerr << "Warning: Invalid modelTier value '" << tier_str << "', using auto. "
               << "Valid values are: auto, small, medium, frontier" << endl;
          return LlmApi::ModelTier::Auto;
        }//if( tierAttr )

        const rapidxml::xml_attribute<char> * const verbAttr = XML_FIRST_ATTRIB( node, "instructionVerbosity" );
        string verb_str = SpecUtils::xml_value_str( verbAttr );
        SpecUtils::trim( verb_str );
        SpecUtils::to_lower_ascii( verb_str );
        if( verb_str == "terse" )
          return LlmApi::ModelTier::Frontier;
        if( verb_str == "verbose" )
          return LlmApi::ModelTier::Small;

        return LlmApi::ModelTier::Auto;
      };//parseModelTierAttr lambda

      // Helper lambda to parse an optional ModelTemperature node
      auto parseTemperatureNode = []( const rapidxml::xml_node<char> *node ) -> std::optional<double>
      {
        string value_str = SpecUtils::xml_value_str( node );
        SpecUtils::trim( value_str );
        if( value_str.empty() )
          return std::nullopt;

        double temp;
        if( XmlUtils::parse_number( value_str, temp ) )
        {
          if( (temp >= 0.0) && (temp <= 2.0) )
            return temp;
          cerr << "Warning: ModelTemperature value " << temp << " outside valid range [0.0, 2.0], ignoring" << endl;
        }
        else
        {
          cerr << "Warning: Invalid ModelTemperature value ('" << value_str << "'), ignoring" << endl;
        }
        return std::nullopt;
      };//parseTemperatureNode lambda

      if( apiVersion == 0 )
      {
        // Version 0: flat structure - wrap into a single ApiProvider with a single ModelInfo
        LlmApi::ApiProvider provider;
        provider.apiEndpoint = XmlUtils::get_string_node_value( llmApiNode, "ApiEndpoint" );
        provider.bearerToken = XmlUtils::get_string_node_value( llmApiNode, "BearerToken" );

        LlmApi::ModelInfo modelInfo;
        const rapidxml::xml_node<char> * const modelNode = XML_FIRST_NODE( llmApiNode, "Model" );
        modelInfo.name = SpecUtils::xml_value_str( modelNode );
        if( modelNode )
          modelInfo.reasoning = parseReasoningAttr( modelNode );

        modelInfo.maxTokens = parse_token_count( llmApiNode, "MaxTokens" );
        modelInfo.contextLengthLimit = parse_token_count( llmApiNode, "ContextLengthLimit" );

        const rapidxml::xml_node<char> * const tempNode = XML_FIRST_NODE( llmApiNode, "ModelTemperature" );
        modelInfo.temperature = parseTemperatureNode( tempNode );

        // v0 had SupportsImages as a child element of LlmApi
        const rapidxml::xml_node<char> * const supportsImagesNode = XML_FIRST_NODE( llmApiNode, "SupportsImages" );
        string si_str = SpecUtils::xml_value_str( supportsImagesNode );
        SpecUtils::trim( si_str );
        if( !si_str.empty() )
          modelInfo.supportsImages = parse_bool( si_str, "SupportsImages" );

        provider.models.push_back( std::move( modelInfo ) );
        llmApi.providers.push_back( std::move( provider ) );
      }
      else
      {
        // Version 1+: ApiProvider/Model hierarchy
        bool foundActiveProvider = false;
        int numActiveProviders = 0;  // for a config-validation warning (only the first active is used)

        for( const rapidxml::xml_node<char> *provNode = XML_FIRST_NODE( llmApiNode, "ApiProvider" );
             provNode;
             provNode = XML_NEXT_TWIN( provNode ) )
        {
          LlmApi::ApiProvider provider;
          provider.apiEndpoint = XmlUtils::get_string_node_value( provNode, "ApiEndpoint" );
          provider.bearerToken = XmlUtils::get_string_node_value( provNode, "BearerToken" );

          // Optional banner text to show above the assistant's input field.
          provider.banner = SpecUtils::xml_value_str( XML_FIRST_NODE( provNode, "Banner" ) );
          SpecUtils::trim( provider.banner );

          // Check "active" attribute on provider
          const rapidxml::xml_attribute<char> * const activeProvAttr = XML_FIRST_ATTRIB( provNode, "active" );
          string active_str = SpecUtils::xml_value_str( activeProvAttr );
          SpecUtils::trim( active_str );
          const bool isActiveProvider = parse_bool( active_str, "active" );

          // Optional "apiFormat" attribute on provider.  When absent, the format is auto-detected
          // from the endpoint URL at use-time (see LlmApi::detectApiFormat).
          const rapidxml::xml_attribute<char> * const apiFmtAttr = XML_FIRST_ATTRIB( provNode, "apiFormat" );
          string api_fmt_str = SpecUtils::xml_value_str( apiFmtAttr );
          SpecUtils::trim( api_fmt_str );
          if( !api_fmt_str.empty() )
            provider.apiFormat = LlmApi::parseApiFormat( api_fmt_str );  // throws on invalid value

          // Optional "httpBackend" attribute: pins this provider to the browser or the native
          // C++ HTTP client.  Absent means inherit the <HttpBackend> element on <LlmApi>.
          const rapidxml::xml_attribute<char> * const backendAttr = XML_FIRST_ATTRIB( provNode, "httpBackend" );
          string backend_str = SpecUtils::xml_value_str( backendAttr );
          SpecUtils::trim( backend_str );
          if( !backend_str.empty() )
            provider.httpBackend = LlmApi::parseHttpBackend( backend_str );  // throws on invalid value

          bool foundActiveModel = false;
          int numJudgeModels = 0;

          for( const rapidxml::xml_node<char> *modelNode = XML_FIRST_NODE( provNode, "Model" );
               modelNode;
               modelNode = XML_NEXT_TWIN( modelNode ) )
          {
            LlmApi::ModelInfo modelInfo;

            modelInfo.name = XmlUtils::get_string_node_value( modelNode, "Name" );
            if( modelInfo.name.empty() )
              cerr << "Warning: LLM config has a <Model> with an empty <Name>; it will be unusable." << endl;
            modelInfo.reasoning = parseReasoningAttr( modelNode );

            // Parse supportsImages attribute (optional, defaults to false)
            const rapidxml::xml_attribute<char> * const imgAttr = XML_FIRST_ATTRIB( modelNode, "supportsImages" );
            if( imgAttr )
            {
              string img_str = SpecUtils::xml_value_str( imgAttr );
              SpecUtils::trim( img_str );
              modelInfo.supportsImages = parse_bool( img_str, "supportsImages" );
            }

            // Parse requireToolInStateMachine attribute (optional, defaults to false)
            const rapidxml::xml_attribute<char> * const reqToolAttr
              = XML_FIRST_ATTRIB( modelNode, "requireToolInStateMachine" );
            if( reqToolAttr )
            {
              string rt_str = SpecUtils::xml_value_str( reqToolAttr );
              SpecUtils::trim( rt_str );
              modelInfo.requireToolInStateMachine = parse_bool( rt_str, "requireToolInStateMachine" );
            }

            // Parse modelTier attribute (optional, defaults to Auto)
            modelInfo.modelTier = parseModelTierAttr( modelNode );

            // Parse optional child elements
            modelInfo.maxTokens = parse_token_count( modelNode, "MaxTokens" );
            modelInfo.contextLengthLimit = parse_token_count( modelNode, "ContextLengthLimit" );

            const rapidxml::xml_node<char> * const tempNode = XML_FIRST_NODE( modelNode, "ModelTemperature" );
            modelInfo.temperature = parseTemperatureNode( tempNode );

            // Check "active" attribute on model
            const rapidxml::xml_attribute<char> * const activeModelAttr = XML_FIRST_ATTRIB( modelNode, "active" );
            string model_active_str = SpecUtils::xml_value_str( activeModelAttr );
            SpecUtils::trim( model_active_str );
            const bool isActiveModel = parse_bool( model_active_str, "active" );

            if( isActiveModel && !foundActiveModel )
            {
              provider.activeModelIndex = provider.models.size();
              foundActiveModel = true;
            }

            // Check "judge" attribute on model (the model that grades benchmark answers)
            const rapidxml::xml_attribute<char> * const judgeModelAttr = XML_FIRST_ATTRIB( modelNode, "judge" );
            string model_judge_str = SpecUtils::xml_value_str( judgeModelAttr );
            SpecUtils::trim( model_judge_str );
            if( parse_bool( model_judge_str, "judge" ) )
            {
              numJudgeModels += 1;
              if( !provider.judgeModelIndex.has_value() )
                provider.judgeModelIndex = provider.models.size();
            }

            provider.models.push_back( std::move( modelInfo ) );
          }// for each Model node

          if( numJudgeModels > 1 )
            cerr << "Warning: " << numJudgeModels << " <Model> entries of an <ApiProvider> are judge=\"true\";"
                    " only the first is used." << endl;

          if( provider.models.empty() )
            throw runtime_error( "ApiProvider has no Model elements." );

          if( isActiveProvider )
          {
            numActiveProviders += 1;
            if( !foundActiveProvider )
            {
              llmApi.activeProviderIndex = llmApi.providers.size();
              foundActiveProvider = true;
            }
          }

          llmApi.providers.push_back( std::move( provider ) );
        }// for each ApiProvider node

        if( llmApi.providers.empty() )
          throw runtime_error( "LlmApi has no ApiProvider elements." );

        // Non-fatal validation warnings for the resolved active provider/model, to make
        // mis-configuration (which otherwise surfaces only as opaque API errors) easy to spot.
        if( numActiveProviders == 0 )
          cerr << "Warning: no <ApiProvider active=\"true\"> found; defaulting to the first provider." << endl;
        else if( numActiveProviders > 1 )
          cerr << "Warning: " << numActiveProviders << " <ApiProvider> entries are active=\"true\";"
                  " only the first is used." << endl;

        const LlmApi::ApiProvider &activeProv = llmApi.providers.at( llmApi.activeProviderIndex );
        if( (activeProv.activeModelIndex >= activeProv.models.size())
            || activeProv.models.at( activeProv.activeModelIndex ).name.empty() )
          cerr << "Warning: the active LLM provider has no usable active <Model> (empty/missing name)." << endl;

        const string &activeTok = activeProv.bearerToken;
        const bool placeholderTok = activeTok.empty()
            || (activeTok == "...") || (activeTok == "sk-...") || (activeTok == "INVALID-BEARER-TOKEN")
            || (activeTok.rfind("AnInvalidBearerToken",0) == 0)
            || (activeTok.find("PUT-YOUR") != string::npos)
            || (activeTok.find("PUT-") != string::npos);
        if( placeholderTok )
          cerr << "Warning: the active LLM provider's <BearerToken> looks like a placeholder;"
                  " API calls will fail until a real key is set." << endl;
      }// if version 0 / else version 1+

      // Load global optional fields
      string value_str;

      const rapidxml::xml_node<char> * const rag_url = XML_FIRST_NODE( llmApiNode, "KnowledgeBaseRagUrl" );
      value_str = SpecUtils::xml_value_str( rag_url );
      SpecUtils::trim( value_str );
      llmApi.rag_url = value_str;

      // Optional model and corpora for the RAG endpoint; absent means use the defaults
      //  in LlmKnowledgeBase.cpp, so configs predating these elements keep working.
      const rapidxml::xml_node<char> * const rag_model = XML_FIRST_NODE( llmApiNode, "KnowledgeBaseRagModel" );
      value_str = SpecUtils::xml_value_str( rag_model );
      SpecUtils::trim( value_str );
      llmApi.rag_model = value_str;

      llmApi.rag_corpora.clear();
      const rapidxml::xml_node<char> * const rag_corpora = XML_FIRST_NODE( llmApiNode, "KnowledgeBaseRagCorpora" );
      value_str = SpecUtils::xml_value_str( rag_corpora );
      vector<string> corpora;
      SpecUtils::split( corpora, value_str, "," );
      for( string &corpus : corpora )
      {
        SpecUtils::trim( corpus );
        if( !corpus.empty() )
          llmApi.rag_corpora.push_back( corpus );
      }

      // Load optional CompactionSystemPrompt (if not present, remains empty - default used at runtime)
      const rapidxml::xml_node<char> * const compactionPromptNode = XML_FIRST_NODE( llmApiNode, "CompactionSystemPrompt" );
      value_str = SpecUtils::xml_value_str( compactionPromptNode );
      SpecUtils::trim( value_str );
      llmApi.compactionSystemPrompt = value_str;

      // Load optional DebugFile (if not present, remains empty)
      const rapidxml::xml_node<char> * const debugFileNode = XML_FIRST_NODE( llmApiNode, "DebugFile" );
      value_str = SpecUtils::xml_value_str( debugFileNode );
      SpecUtils::trim( value_str );
      llmApi.debug_file = value_str;

      // Optional HTTP transport settings.  All absent-means-default, so older config files load
      //  unchanged and keep using the browser fetch() path.
      const rapidxml::xml_node<char> * const httpBackendNode = XML_FIRST_NODE( llmApiNode, "HttpBackend" );
      value_str = SpecUtils::xml_value_str( httpBackendNode );
      SpecUtils::trim( value_str );
      if( !value_str.empty() )
        llmApi.httpBackend = LlmApi::parseHttpBackend( value_str );  // throws on invalid value

      const rapidxml::xml_node<char> * const httpProxyNode = XML_FIRST_NODE( llmApiNode, "HttpProxy" );
      value_str = SpecUtils::xml_value_str( httpProxyNode );
      SpecUtils::trim( value_str );
      llmApi.httpProxyUrl = value_str;

      const rapidxml::xml_node<char> * const httpCaNode = XML_FIRST_NODE( llmApiNode, "HttpCaBundle" );
      value_str = SpecUtils::xml_value_str( httpCaNode );
      SpecUtils::trim( value_str );
      llmApi.httpCaBundlePath = value_str;

      const rapidxml::xml_node<char> * const httpNoVerifyNode = XML_FIRST_NODE( llmApiNode, "HttpDisableCertCheck" );
      value_str = SpecUtils::xml_value_str( httpNoVerifyNode );
      SpecUtils::trim( value_str );
      llmApi.httpDisableCertCheck = parse_bool( value_str, "HttpDisableCertCheck" );
      if( llmApi.httpDisableCertCheck )
        cerr << "Warning: LLM config has HttpDisableCertCheck set - TLS certificates will NOT be"
                " validated on native HTTP requests." << endl;

      const rapidxml::xml_node<char> * const logConvosNode = XML_FIRST_NODE( llmApiNode, "LogConversations" );
      value_str = SpecUtils::xml_value_str( logConvosNode );
      SpecUtils::trim( value_str );
      llmApi.logConversations = parse_bool( value_str, "LogConversations" );
    }// End load LLM API settings

    {// Begin load MCP server settings
      const rapidxml::xml_node<char> * const mcpServerNode = XML_FIRST_NODE(root, "McpServer");
      if( !mcpServerNode )
        throw runtime_error( "Missing 'McpServer' node." );

      static_assert( McpServer::sm_xmlSerializationVersion == 1,
                    "needs to be updated for new serialization version." );
      XmlUtils::check_xml_version( mcpServerNode, McpServer::sm_xmlSerializationVersion );

      mcpServer.enabled = get_bool_element( mcpServerNode, "Enabled" );
#if( MCP_ENABLE_AUTH )
      mcpServer.bearerToken = XmlUtils::get_string_node_value( mcpServerNode, "BearerToken" );
#endif

      // Version 1 fields - gracefully default to false if missing (backwards compat with version 0)
      const rapidxml::xml_node<char> *allowPromptNode = XML_FIRST_NODE( mcpServerNode, "AllowAssistantPrompt" );
      if( allowPromptNode )
        mcpServer.allowAssistantPrompt = get_bool_element( mcpServerNode, "AllowAssistantPrompt" );

      const rapidxml::xml_node<char> *allowAgentNode = XML_FIRST_NODE( mcpServerNode, "AllowAgentInvocation" );
      if( allowAgentNode )
        mcpServer.allowAgentInvocation = get_bool_element( mcpServerNode, "AllowAgentInvocation" );

      // Optional multi-session server settings; each absent element keeps its default.
      const rapidxml::xml_node<char> * const agentNode = XML_FIRST_NODE( mcpServerNode, "AgentServer" );
      if( agentNode )
      {
        McpServer::AgentServer agent;

        const auto text_of = [agentNode]( const char *name ) -> std::optional<string> {
          const rapidxml::xml_node<char> * const node = agentNode->first_node( name );
          if( !node )
            return std::nullopt;
          string value = SpecUtils::xml_value_str( node );
          SpecUtils::trim( value );
          return value;
        };

        const auto read_number = [&text_of]( const char *name, auto &value ){
          const std::optional<string> txt = text_of( name );
          if( !txt.has_value() || txt->empty() )
            return;
          long long parsed = 0;
          size_t num_used = 0;
          try
          {
            parsed = std::stoll( *txt, &num_used );
          }catch( std::exception & )
          {
            num_used = 0;
          }
          if( (num_used != txt->size()) || (parsed < 0) )
            throw runtime_error( "Invalid <" + string(name) + "> value '" + *txt + "'." );
          value = static_cast<std::remove_reference_t<decltype(value)>>( parsed );
        };

        read_number( "MaxSessions", agent.maxSessions );
        read_number( "SessionIdleTimeoutSeconds", agent.sessionIdleTimeoutSeconds );
        read_number( "SessionMaxLifetimeSeconds", agent.sessionMaxLifetimeSeconds );
        read_number( "MaxUploadBytes", agent.maxUploadBytes );
        read_number( "MaxSessionBytes", agent.maxSessionBytes );
        read_number( "MaxImageBytes", agent.maxImageBytes );

        const std::optional<string> exchange_dir = text_of( "ExchangeDirectory" );
        if( exchange_dir.has_value() && !exchange_dir->empty() )
          agent.exchangeDirectory = *exchange_dir;

        const std::optional<string> keep_files = text_of( "KeepSessionFiles" );
        if( keep_files.has_value() && !keep_files->empty() )
          agent.keepSessionFiles = parse_bool( *keep_files, "KeepSessionFiles" );

        agent.publicBaseUrl = text_of( "PublicBaseUrl" ).value_or( "" );
        agent.browserPath = text_of( "BrowserPath" ).value_or( "" );

        mcpServer.agentServer = agent;
      }//if( agentNode )
    }// End load MCP server settings

    return std::make_pair( llmApi, mcpServer );
  }catch( const std::exception &e )
  {
    throw std::runtime_error("Failed to parse config XML: " + string(e.what()));
  }//try / catch
}//LlmConfig::loadApiAndMcpConfigs( const std::string &llmConfigPath )


std::string LlmConfig::toXmlString( const LlmConfig &config )
{
  rapidxml::xml_document<char> doc;

  // Helper to append a documentation comment node to `parent`.  rapidxml stores the value pointer
  // (it does not copy), so allocate the text in the document pool to guarantee its lifetime.
  auto append_comment = [&doc]( rapidxml::xml_node<char> *parent, const char *text ){
    parent->append_node( doc.allocate_node( rapidxml::node_comment, nullptr, doc.allocate_string(text) ) );
  };

  // XML declaration: <?xml version="1.0" encoding="UTF-8"?>
  rapidxml::xml_node<char> *decl = doc.allocate_node( rapidxml::node_declaration );
  decl->append_attribute( doc.allocate_attribute( "version", "1.0" ) );
  decl->append_attribute( doc.allocate_attribute( "encoding", "UTF-8" ) );
  doc.append_node( decl );

  // Document-scope header explaining the file is GUI-managed.
  append_comment( &doc,
    " InterSpec LLM configuration.\n\n"
    "     This file lives in InterSpec's writable user-data directory (see \"Help\" > \"About InterSpec\"\n"
    "     > \"Data\" for its location); InterSpec does not ship one.  It is written by the \"LLM Provider\n"
    "     Settings\" window (opened from the LLM Assistant), and is documented in the \"Configuring an LLM\n"
    "     Provider\" help topic.  You can also drag a llm_config.xml onto InterSpec to import it.\n"
    "     Any hand-written comments or unrecognized elements you add will NOT be preserved the next time\n"
    "     the GUI saves it.\n\n" );

  // Create root node
  rapidxml::xml_node<char>* root = doc.allocate_node(rapidxml::node_element, "LlmConfig");
  doc.append_node(root);

  XmlUtils::append_version_attrib( root, LlmConfig::sm_xmlSerializationVersion );

  // LLM API settings
  rapidxml::xml_node<char> *llmApi = doc.allocate_node( rapidxml::node_element, "LlmApi" );
  root->append_node( llmApi );
  XmlUtils::append_version_attrib( llmApi, LlmApi::sm_xmlSerializationVersion );
  XmlUtils::append_bool_node( llmApi, "Enabled", config.llmApi.enabled );

  // Documentation for the provider/model structure that follows.
  append_comment( llmApi,
    " Each <ApiProvider> groups an API endpoint, a bearer token, and one or more <Model> entries.\n"
    "       Mark the provider and model to use with active=\"true\".  If several are active=\"true\", the\n"
    "       first is used; if none are, the first is used.\n\n"
    "       The optional apiFormat attribute on <ApiProvider> selects the wire protocol:\n"
    "         openai_chat      - OpenAI Chat Completions (/v1/chat/completions) and OpenAI-compatible\n"
    "                            servers (OpenRouter, Google OpenAI-compat, Ask Sage, local servers).  Default.\n"
    "         openai_responses - the newer OpenAI Responses API (/v1/responses).\n"
    "         anthropic        - the native Anthropic Messages API (/v1/messages); auth via x-api-key.\n"
    "       If apiFormat is omitted it is auto-detected from the endpoint URL (api.anthropic.com or a\n"
    "       path ending in /messages -> anthropic; ending in /responses -> openai_responses; else openai_chat).\n\n"
    "       The optional <Banner> child element of <ApiProvider> is short, plain text shown above the\n"
    "       assistant's input field while that provider is active (e.g. a usage notice). " );

  append_comment( llmApi,
    " <Model> attributes (all optional unless noted):\n"
    "         active                    - \"true\" for the model to use within its provider.\n"
    "         supportsImages            - \"true\" if the model accepts image input (enables get_spectrum_image).\n"
    "         reasoning                 - \"false\" (default), \"true\", or an effort level \"low\"/\"medium\"/\"high\".\n"
    "                                     openai_chat sends `reasoning_effort` for an effort level, or the\n"
    "                                     OpenRouter-style `reasoning: {enabled: true}` for \"true\";\n"
    "                                     openai_responses sends `reasoning.effort` (\"true\" = medium);\n"
    "                                     anthropic turns on thinking for any non-false value: Claude 4.6+\n"
    "                                     get adaptive thinking, with an effort level sent as\n"
    "                                     `output_config.effort`; for Haiku 4.5 and older models, the effort\n"
    "                                     level sets the thinking budget.\n"
    "         requireToolInStateMachine - \"true\" forces tool_choice=\"required\" in non-final state-machine states.\n"
    "         modelTier                 - \"auto\" (default), \"small\", \"medium\", or \"frontier\": the capability tier the\n"
    "                                     agent instructions are tailored to; auto uses llm_model_presets.xml.\n"
    "                                     Small models, other than Claude, are also reminded of the workflow state.\n"
    "         judge                     - \"true\" for the model that grades LLM benchmark answers (only the\n"
    "                                     active provider's is used); without one, the active model grades\n"
    "                                     its own answers.\n"
    "       <Model> child elements:\n"
    "         <Name>               - required model identifier (e.g. gpt-5-mini).\n"
    "         <MaxTokens>          - max output tokens (omit/0 = API default; REQUIRED by Anthropic).\n"
    "         <ContextLengthLimit> - context window size (omit/0 = API default).\n"
    "                                Both can be like 128000, 128k, or 1M.\n"
    "         <ModelTemperature>   - 0.0-2.0 (omit = API default); not supported by all models.\n"
    "                                0.0 = deterministic, 0.2-0.5 = balanced (recommended), 0.7+ = creative but riskier.\n"
    "                                Not sent to Anthropic models while thinking is enabled, nor to\n"
    "                                Claude models that reject it (Opus 4.7+, Sonnet/Haiku 5+, Fable). " );

  // Write ApiProvider elements
  for( size_t pi = 0; pi < config.llmApi.providers.size(); ++pi )
  {
    const LlmApi::ApiProvider &prov = config.llmApi.providers[pi];
    rapidxml::xml_node<char> *provNode = doc.allocate_node( rapidxml::node_element, "ApiProvider" );

    if( pi == config.llmApi.activeProviderIndex )
      provNode->append_attribute( doc.allocate_attribute( "active", "true" ) );

    // Only emit apiFormat when explicitly set, so providers left on auto-detect round-trip as such.
    if( prov.apiFormat.has_value() )
      provNode->append_attribute( doc.allocate_attribute( "apiFormat",
                                    LlmApi::apiFormatToString( prov.apiFormat.value() ) ) );

    // Likewise httpBackend: absent means "inherit the <HttpBackend> element".
    if( prov.httpBackend.has_value() )
      provNode->append_attribute( doc.allocate_attribute( "httpBackend",
                                    LlmApi::httpBackendToString( prov.httpBackend.value() ) ) );

    // Attach to the tree before appending child element nodes - XmlUtils::append_*_node() requires
    // base_node->document() to be resolvable, which is only true once the node has a parent chain.
    llmApi->append_node( provNode );

    XmlUtils::append_string_node( provNode, "ApiEndpoint", prov.apiEndpoint );
    XmlUtils::append_string_node( provNode, "BearerToken", prov.bearerToken );

    if( !prov.banner.empty() )
      XmlUtils::append_string_node( provNode, "Banner", prov.banner );

    for( size_t mi = 0; mi < prov.models.size(); ++mi )
    {
      const LlmApi::ModelInfo &m = prov.models[mi];
      rapidxml::xml_node<char> *modelNode = doc.allocate_node( rapidxml::node_element, "Model" );

      if( mi == prov.activeModelIndex )
        modelNode->append_attribute( doc.allocate_attribute( "active", "true" ) );

      if( prov.judgeModelIndex.has_value() && (mi == prov.judgeModelIndex.value()) )
        modelNode->append_attribute( doc.allocate_attribute( "judge", "true" ) );

      if( m.supportsImages )
        modelNode->append_attribute( doc.allocate_attribute( "supportsImages", "true" ) );

      if( m.requireToolInStateMachine )
        modelNode->append_attribute( doc.allocate_attribute( "requireToolInStateMachine", "true" ) );

      // Write reasoning attribute
      if( std::holds_alternative<bool>( m.reasoning ) )
      {
        if( std::get<bool>( m.reasoning ) )
          modelNode->append_attribute( doc.allocate_attribute( "reasoning", "true" ) );
      }
      else if( std::holds_alternative<LlmApi::ReasoningEffort>( m.reasoning ) )
      {
        const LlmApi::ReasoningEffort effort = std::get<LlmApi::ReasoningEffort>( m.reasoning );
        const char *effort_str = nullptr;
        switch( effort )
        {
          case LlmApi::ReasoningEffort::low:    effort_str = "low";    break;
          case LlmApi::ReasoningEffort::medium: effort_str = "medium"; break;
          case LlmApi::ReasoningEffort::high:   effort_str = "high";   break;
        }
        if( effort_str )
          modelNode->append_attribute( doc.allocate_attribute( "reasoning", effort_str ) );
      }

      // Write modelTier attribute (only when not auto, so files round-trip clean)
      if( m.modelTier != LlmApi::ModelTier::Auto )
        modelNode->append_attribute( doc.allocate_attribute( "modelTier", LlmApi::modelTierToString( m.modelTier ) ) );

      // Attach to the tree before appending child element nodes (see note above).
      provNode->append_node( modelNode );

      XmlUtils::append_string_node( modelNode, "Name", m.name );

      if( m.maxTokens > 0 )
        XmlUtils::append_int_node( modelNode, "MaxTokens", m.maxTokens );

      if( m.contextLengthLimit > 0 )
        XmlUtils::append_int_node( modelNode, "ContextLengthLimit", m.contextLengthLimit );

      if( m.temperature.has_value() )
        XmlUtils::append_float_node( modelNode, "ModelTemperature", m.temperature.value() );
    }// for each model
  }// for each provider

  // Optional <LlmApi> elements.  The GUI does not expose these, but they are preserved here so
  // round-tripping the config through "LLM Provider Settings" never drops them.
  append_comment( llmApi,
    " Optional <LlmApi> elements:\n"
    "         <KnowledgeBaseRagUrl>     - an optional HTTP retrieval-augmented-generation (RAG) endpoint (e.g.\n"
    "                                     \"http://localhost:8000/query\") that the KnowledgeBase sub-agent can\n"
    "                                     search (via its `query_rag_endpoint` tool) in addition to its curated\n"
    "                                     `llm_knowledge` skills; empty disables the tool.  This is a separate,\n"
    "                                     non-distributed service, so it is very recommended you leave this empty.\n"
    "                                     The tool POSTs JSON like {\"query\": \"...\", \"model\": \"...\",\n"
    "                                     \"corpora\": [\"...\"]} - all three fields are required, and the service\n"
    "                                     answers HTTP 422 if they do not match what it knows - and reads the\n"
    "                                     answer from the `response` field of the returned JSON.\n"
    "         <KnowledgeBaseRagModel>   - the `model` the RAG service should answer with (a model the remote\n"
    "                                     service knows, unrelated to the providers above); empty sends\n"
    "                                     \"openai/gpt-oss-120b\".\n"
    "         <KnowledgeBaseRagCorpora> - comma-separated `corpora` for the RAG service to search; empty sends\n"
    "                                     \"ldrd_llm_gamma_spec_labeled\".\n"
    "         <CompactionSystemPrompt>  - overrides the default prompt used when summarizing old conversation\n"
    "                                     history (done when a conversation reaches ~85% of <ContextLengthLimit>).\n"
    "         <DebugFile>               - \"stdout\", \"stderr\", or a file path (created/overwritten) for verbose\n"
    "                                     debug logging of LLM interactions, state transitions and tool calls;\n"
    "                                     empty disables it.\n"
    "         <LogConversations>        - \"true\" saves each conversation as XML to the \"llm_logs\" folder of\n"
    "                                     the user data directory (rewritten at the end of every turn). " );

  if( !config.llmApi.rag_url.empty() )
    XmlUtils::append_string_node( llmApi, "KnowledgeBaseRagUrl", config.llmApi.rag_url );

  if( !config.llmApi.rag_model.empty() )
    XmlUtils::append_string_node( llmApi, "KnowledgeBaseRagModel", config.llmApi.rag_model );

  if( !config.llmApi.rag_corpora.empty() )
  {
    string corpora;
    for( const string &corpus : config.llmApi.rag_corpora )
      corpora += (corpora.empty() ? "" : ",") + corpus;
    XmlUtils::append_string_node( llmApi, "KnowledgeBaseRagCorpora", corpora );
  }

  if( !config.llmApi.compactionSystemPrompt.empty() )
    XmlUtils::append_string_node( llmApi, "CompactionSystemPrompt", config.llmApi.compactionSystemPrompt );

  if( !config.llmApi.debug_file.empty() )
    XmlUtils::append_string_node( llmApi, "DebugFile", config.llmApi.debug_file );

  // HTTP transport settings.  Only written when set to something other than the default, so a
  //  config that never touched them round-trips byte-identical.
  append_comment( llmApi,
    " HTTP transport.  Requests normally go out through the browser's fetch(), which brings the\n"
    "         system trust store, proxy settings and PAC/WPAD with it.  A provider whose CORS policy\n"
    "         blocks the browser can be pinned to the native client with httpBackend=\"native\" on its\n"
    "         <ApiProvider> element.\n"
    "         <HttpBackend>          - \"auto\" (default; per-provider, else browser), \"browser\", or \"native\".\n"
    "         <HttpProxy>            - explicit proxy URL; empty uses the system proxy configuration.\n"
    "         <HttpCaBundle>         - extra PEM bundle/directory to trust, for a TLS-inspecting proxy.\n"
    "         <HttpDisableCertCheck> - \"true\" disables certificate validation entirely.  Last resort. " );

  if( config.llmApi.httpBackend.has_value() )
    XmlUtils::append_string_node( llmApi, "HttpBackend",
                                  LlmApi::httpBackendToString( config.llmApi.httpBackend.value() ) );

  if( !config.llmApi.httpProxyUrl.empty() )
    XmlUtils::append_string_node( llmApi, "HttpProxy", config.llmApi.httpProxyUrl );

  if( !config.llmApi.httpCaBundlePath.empty() )
    XmlUtils::append_string_node( llmApi, "HttpCaBundle", config.llmApi.httpCaBundlePath );

  if( config.llmApi.httpDisableCertCheck )
    XmlUtils::append_bool_node( llmApi, "HttpDisableCertCheck", true );

  // Only written when enabled (documented with the other optional elements, above).
  if( config.llmApi.logConversations )
    XmlUtils::append_bool_node( llmApi, "LogConversations", true );

  // NOTE: Agents and tools are saved separately in their own files, not in llm_config.xml.

  // MCP server settings
  append_comment( root,
    " MCP server settings: when enabled, InterSpec exposes itself as an MCP server at\n"
    "       http://127.0.0.1:<port>/mcp-api (port = the InterSpec server port), so other applications\n"
    "       can use InterSpec's tools.\n"
    "         <Enabled>     - \"true\" to start the MCP server.\n"
    "         <BearerToken> - token clients must supply; if empty, no auth is required.  You MUST change\n"
    "                         it from \"INVALID-BEARER-TOKEN\" before enabling.\n"
    "         <AllowAssistantPrompt> - \"true\" lets MCP clients submit prompts to the LLM assistant (requires a\n"
    "                                  configured LLM provider); intermediate results (tool calls, sub-agent\n"
    "                                  responses) are streamed as SSE progress events.\n"
    "         <AllowAgentInvocation> - \"true\" lets MCP clients directly invoke the specialized agents\n"
    "                                  (NuclideId, ActivityFit, etc.); requires a configured LLM provider. " );

  rapidxml::xml_node<char> *mcpServer = doc.allocate_node(rapidxml::node_element, "McpServer");
  root->append_node(mcpServer);
  XmlUtils::append_version_attrib( mcpServer, McpServer::sm_xmlSerializationVersion );
  XmlUtils::append_bool_node(   mcpServer, "Enabled",     config.mcpServer.enabled );
#if( MCP_ENABLE_AUTH )
  XmlUtils::append_string_node( mcpServer, "BearerToken", config.mcpServer.bearerToken );
#endif
  XmlUtils::append_bool_node( mcpServer, "AllowAssistantPrompt", config.mcpServer.allowAssistantPrompt );
  XmlUtils::append_bool_node( mcpServer, "AllowAgentInvocation", config.mcpServer.allowAgentInvocation );

  if( config.mcpServer.agentServer.has_value() )
  {
    const McpServer::AgentServer &agent = config.mcpServer.agentServer.value();

    append_comment( mcpServer,
      " Settings used only by the multi-session MCP HTTP server (target/mcp_http). " );
    rapidxml::xml_node<char> *agentNode = doc.allocate_node( rapidxml::node_element, "AgentServer" );
    mcpServer->append_node( agentNode );
    XmlUtils::append_int_node( agentNode, "MaxSessions", agent.maxSessions );
    XmlUtils::append_int_node( agentNode, "SessionIdleTimeoutSeconds", agent.sessionIdleTimeoutSeconds );
    XmlUtils::append_int_node( agentNode, "SessionMaxLifetimeSeconds", agent.sessionMaxLifetimeSeconds );
    XmlUtils::append_string_node( agentNode, "ExchangeDirectory", agent.exchangeDirectory );
    XmlUtils::append_bool_node( agentNode, "KeepSessionFiles", agent.keepSessionFiles );
    XmlUtils::append_int_node( agentNode, "MaxUploadBytes", agent.maxUploadBytes );
    XmlUtils::append_int_node( agentNode, "MaxSessionBytes", agent.maxSessionBytes );
    XmlUtils::append_int_node( agentNode, "MaxImageBytes", agent.maxImageBytes );
    XmlUtils::append_string_node( agentNode, "PublicBaseUrl", agent.publicBaseUrl );
    XmlUtils::append_string_node( agentNode, "BrowserPath", agent.browserPath );
  }//if( config.mcpServer.agentServer.has_value() )

  std::string out;
  rapidxml::print( std::back_inserter(out), doc, 0 );
  return out;
}//std::string LlmConfig::toXmlString( const LlmConfig &config )


bool LlmConfig::saveToFile( const LlmConfig &config, const std::string &filename )
{
  try
  {
    const std::string xml = toXmlString( config );

#ifdef _WIN32
    const std::wstring woutcsv = SpecUtils::convert_from_utf8_to_utf16(filename);
    std::ofstream file( woutcsv.c_str(), ios::binary | ios::out );
#else
    std::ofstream file( filename.c_str(), ios::binary | ios::out);
#endif

    if( !file.is_open() )
      return false;

    file.write( xml.data(), static_cast<std::streamsize>(xml.size()) );

    return file.good();
  }catch( const std::exception &e )
  {
    cout << "Failed to save config: " << e.what() << endl;
    return false;
  }//try / catch
}//bool LlmConfig::saveToFile( const LlmConfig &config, const std::string &filename )


std::vector<LlmConfig::ToolConfig> LlmConfig::loadToolConfigsFromFile( const std::string &toolsConfigPath )
{
  if( !SpecUtils::is_file(toolsConfigPath) )
  {
    throw std::runtime_error("Tool configuration file not found: " + toolsConfigPath);
  }

  try
  {
    std::vector<char> xmlContent;
    SpecUtils::load_file_data( toolsConfigPath.c_str(), xmlContent );

    rapidxml::xml_document<char> doc;
    const int flags = rapidxml::parse_trim_whitespace; // parse_normalize_whitespace would collapse newlines in text content

    doc.parse<flags>( &xmlContent[0] );
    set_values_from_cdata( &doc, doc );

    // First check for LlmConfig wrapper (for future compatibility)
    const rapidxml::xml_node<char> * llmConfigNode = XML_FIRST_NODE(&doc, "LlmConfig");
    if( llmConfigNode )
    {
      static_assert( LlmConfig::sm_xmlSerializationVersion == 0,
                    "needs to be updated for new serialization version." );
      XmlUtils::check_xml_version( llmConfigNode, LlmConfig::sm_xmlSerializationVersion );
    }

    // Find ToolDefinitions node (either at root or inside LlmConfig)
    const rapidxml::xml_node<char> * const root = llmConfigNode
      ? XML_FIRST_NODE(llmConfigNode, "ToolDefinitions")
      : XML_FIRST_NODE(&doc, "ToolDefinitions");

    if( !root )
      throw std::runtime_error("Missing ToolDefinitions node in " + toolsConfigPath);

    static_assert( ToolConfig::sm_xmlSerializationVersion == 0,
                  "needs to be updated for new serialization version." );
    XmlUtils::check_xml_version( root, ToolConfig::sm_xmlSerializationVersion );

    std::vector<LlmConfig::ToolConfig> tools;

    // Parse each Tool node
    XML_FOREACH_CHILD(toolNode, root, "Tool")
    {
      LlmConfig::ToolConfig tool;

      const rapidxml::xml_attribute<char> * const nameAttr = toolNode->first_attribute("name");
      if( !nameAttr || !nameAttr->value() || (nameAttr->value_size() == 0) )
        throw runtime_error( "Tool node missing 'name' attribute in " + toolsConfigPath );

      tool.name = SpecUtils::xml_value_str( nameAttr );
      
      // Tool names should never contain angle brackets
      assert( tool.name.find('<') == string::npos );
      if( tool.name.find('<') != string::npos )
        throw runtime_error( "Tool name '" + tool.name + "' contains invalid character '<' in " + toolsConfigPath );

      // Load descriptions
      XML_FOREACH_CHILD(descNode, toolNode, "Description")
      {
        const rapidxml::xml_attribute<char> * const roleAttr = descNode->first_attribute("role");
        const string roleName = SpecUtils::xml_value_str( roleAttr );

        const string descText = SpecUtils::xml_value_str( descNode );

        if( roleName.empty() )
        {
          // No role attribute - this is the default description
          tool.defaultDescription = descText;
        }else
        {
          try
          {
            const AgentType agentType = stringToAgentType( roleName );
            tool.roleDescriptions[agentType] = descText;
          }catch( const std::exception &e )
          {
            cerr << "Warning: Unknown agent type '" << roleName << "' in tool description for '" << tool.name << "', skipping" << endl;
          }
        }
      }//for( loop over Description nodes )

      // Load AvailableFor
      const rapidxml::xml_node<char> * const availableForNode = XML_FIRST_NODE(toolNode, "AvailableFor");
      if( availableForNode )
      {
        for( const rapidxml::xml_node<char> *agentNode = availableForNode->first_node("Agent");
            agentNode; agentNode = agentNode->next_sibling("Agent") )
        {
          if( agentNode->value() && (agentNode->value_size() > 0) )
          {
            const string agentName = agentNode->value();
            try
            {
              const AgentType agentType = stringToAgentType( agentName );
              tool.availableForAgents.push_back( agentType );
            }catch( const std::exception &e )
            {
              cerr << "Warning: Unknown agent type '" << agentName << "' in tool availableFor for '" << tool.name << "', skipping" << endl;
            }
          }
        }//for( loop over Agent nodes in AvailableFor )
      }//if( availableForNode )

      // Load ParametersSchema
      const rapidxml::xml_node<char> * const schemaNode = XML_FIRST_NODE(toolNode, "ParametersSchema");
      if( schemaNode && schemaNode->value() && (schemaNode->value_size() > 0) )
      {
        const string schemaStr = SpecUtils::xml_value_str( schemaNode );
        try
        {
          tool.parametersSchema = nlohmann::json::parse( schemaStr );
        }catch( const std::exception &e )
        {
          throw std::runtime_error( "Failed to parse JSON schema for tool '" + tool.name + "': " + string(e.what()) );
        }
      }else
      {
        // No schema provided - set to empty object
        tool.parametersSchema = nlohmann::json::object();
      }

      tools.push_back(tool);
    }//for( loop over Tool nodes )

    //cout << "Loaded " << tools.size() << " tool configurations from " + toolsConfigPath << endl;
    return tools;
  }catch( const std::exception &e )
  {
    throw std::runtime_error("Failed to parse tool config XML from " + toolsConfigPath + ": " + string(e.what()));
  }//try / catch
}//loadToolConfigsFromFile(...)


// ============================================================================
// AgentStateMachine implementation
// ============================================================================

AgentStateMachine::AgentStateMachine()
{
}//AgentStateMachine constructor


std::shared_ptr<AgentStateMachine> AgentStateMachine::copy() const
{
  auto newMachine = std::make_shared<AgentStateMachine>();
  newMachine->m_initial_state = m_initial_state;
  newMachine->m_current_state = m_initial_state;  // Reset to initial state
  newMachine->m_states = m_states;  // Share state definitions
  return newMachine;
}//copy()


void AgentStateMachine::fromXml( const rapidxml::xml_node<char> *state_machine_node )
{
  using rapidxml::internal::compare;
  using namespace SpecUtils;

  if( !state_machine_node )
    throw std::runtime_error( "AgentStateMachine::fromXml: null state_machine_node" );

  // Get initial state
  const rapidxml::xml_node<char> *initial_state_node = XML_FIRST_NODE( state_machine_node, "InitialState" );
  if( !initial_state_node )
    throw std::runtime_error( "AgentStateMachine: <InitialState> node required" );

  m_initial_state = xml_value_str( initial_state_node );
  SpecUtils::trim( m_initial_state );

  if( m_initial_state.empty() )
    throw std::runtime_error( "AgentStateMachine: InitialState cannot be empty" );

  m_current_state = m_initial_state;

  // Parse all states
  int state_declaration_index = 0;
  for( const rapidxml::xml_node<char> *state_node = XML_FIRST_NODE( state_machine_node, "State" );
       state_node;
       state_node = XML_NEXT_TWIN( state_node ) )
  {
    StateDefinition state_def;
    state_def.declaration_order = state_declaration_index++;

    // Get state name
    const rapidxml::xml_attribute<char> *name_attr = XML_FIRST_ATTRIB( state_node, "name" );
    if( !name_attr )
      throw std::runtime_error( "AgentStateMachine: State node missing 'name' attribute" );

    state_def.name = xml_value_str( name_attr );
    SpecUtils::trim( state_def.name );

    if( state_def.name.empty() )
      throw std::runtime_error( "AgentStateMachine: State name cannot be empty" );

    // Get description
    const rapidxml::xml_node<char> *desc_node = XML_FIRST_NODE( state_node, "Description" );
    if( desc_node )
    {
      state_def.description = xml_value_str( desc_node );
      SpecUtils::trim( state_def.description );
    }

    // Get prompt guidance
    const rapidxml::xml_node<char> *guidance_node = XML_FIRST_NODE( state_node, "PromptGuidance" );
    if( guidance_node )
    {
      state_def.prompt_guidance = xml_value_str( guidance_node );
      SpecUtils::trim( state_def.prompt_guidance );
    }

    // Get optional ephemeral message text
    const rapidxml::xml_node<char> *ephemeral_node = XML_FIRST_NODE( state_node, "EphemeralMessageTxt" );
    if( ephemeral_node )
    {
      state_def.ephemeral_message_txt = xml_value_str( ephemeral_node );
      SpecUtils::trim( state_def.ephemeral_message_txt );
    }

    // Check if final state (can be specified as attribute or child node)
    const rapidxml::xml_attribute<char> *final_attr = XML_FIRST_ATTRIB( state_node, "final" );
    if( final_attr )
    {
      const string final_str = xml_value_str( final_attr );
      state_def.is_final = parse_bool( final_str, "final" );
    }

    // Also check for IsFinal child node
    const rapidxml::xml_node<char> *is_final_node = XML_FIRST_NODE( state_node, "IsFinal" );
    if( is_final_node )
    {
      const string final_str = xml_value_str( is_final_node );
      state_def.is_final = parse_bool( final_str, "IsFinal" );
    }

    // Get allowed transitions
    const rapidxml::xml_node<char> *transitions_node = XML_FIRST_NODE( state_node, "AllowedTransitions" );
    if( transitions_node )
    {
      for( const rapidxml::xml_node<char> *transition_node = XML_FIRST_NODE( transitions_node, "Transition" );
           transition_node;
           transition_node = XML_NEXT_TWIN( transition_node ) )
      {
        string to_state = xml_value_str( transition_node );
        SpecUtils::trim( to_state );
        if( !to_state.empty() )
          state_def.allowed_transitions.push_back( to_state );
      }
    }

    // Get required tools
    const rapidxml::xml_node<char> *tools_node = XML_FIRST_NODE( state_node, "SuggestedTools" );
    if( tools_node )
    {
      for( const rapidxml::xml_node<char> *tool_node = XML_FIRST_NODE( tools_node, "Tool" );
           tool_node;
           tool_node = XML_NEXT_TWIN( tool_node ) )
      {
        string tool_name = xml_value_str( tool_node );
        SpecUtils::trim( tool_name );
        if( !tool_name.empty() )
          state_def.suggested_tools.push_back( tool_name );
      }
    }

    // Store state definition
    if( m_states.count(state_def.name) )
      throw std::runtime_error( "AgentStateMachine: Duplicate state name: " + state_def.name );

    m_states[state_def.name] = state_def;
  }//for( loop over State nodes )

  // Validate initial state exists
  if( !hasState(m_initial_state) )
    throw std::runtime_error( "AgentStateMachine: InitialState '" + m_initial_state + "' not defined" );

  // Validate all transition targets exist
  for( const auto &state_pair : m_states )
  {
    const StateDefinition &state = state_pair.second;
    for( const string &target : state.allowed_transitions )
    {
      if( !hasState(target) )
        throw std::runtime_error( "AgentStateMachine: State '" + state.name + "' references undefined target state '" + target + "'" );
    }
  }
}//AgentStateMachine::fromXml(...)


const AgentStateMachine::StateDefinition& AgentStateMachine::getStateDefinition( const std::string &state_name ) const
{
  const auto iter = m_states.find( state_name );
  if( iter == m_states.end() )
    throw std::runtime_error( "AgentStateMachine: Unknown state: " + state_name );

  return iter->second;
}//getStateDefinition(...)


bool AgentStateMachine::hasState( const std::string &state_name ) const
{
  return m_states.count( state_name ) > 0;
}//hasState(...)


bool AgentStateMachine::isFinalState( const std::string &state_name ) const
{
  if( !hasState(state_name) )
    return false;

  return getStateDefinition(state_name).is_final;
}//isFinalState(...)


bool AgentStateMachine::canTransitionTo( const std::string &new_state ) const
{
  if( !hasState(new_state) )
    return false;

  const StateDefinition &current = getStateDefinition( m_current_state );

  // Check if new_state is in allowed transitions
  return std::find( current.allowed_transitions.begin(),
                    current.allowed_transitions.end(),
                    new_state ) != current.allowed_transitions.end();
}//canTransitionTo(...)


void AgentStateMachine::transitionTo( const std::string &new_state )
{
  if( !hasState(new_state) )
    throw std::runtime_error( "AgentStateMachine: Cannot transition to unknown state: " + new_state );

  m_current_state = new_state;

  // A transition happened; clear any pending rejected-transition tracking.
  m_last_rejected_target.clear();
  m_rejected_attempts = 0;
}//transitionTo(...)


void AgentStateMachine::reset()
{
  m_current_state = m_initial_state;
  m_last_rejected_target.clear();
  m_rejected_attempts = 0;
}//reset()


int AgentStateMachine::noteRejectedTransitionAttempt( const std::string &target )
{
  if( target == m_last_rejected_target )
  {
    m_rejected_attempts += 1;
  }else
  {
    m_last_rejected_target = target;
    m_rejected_attempts = 1;
  }

  return m_rejected_attempts;
}//noteRejectedTransitionAttempt(...)


std::string AgentStateMachine::getPromptGuidanceForCurrentState() const
{
  if( !hasState(m_current_state) )
    return "";

  return getStateDefinition(m_current_state).prompt_guidance;
}//getPromptGuidanceForCurrentState()


std::vector<std::string> AgentStateMachine::getAllowedTransitions() const
{
  if( !hasState(m_current_state) )
    return {};

  return getStateDefinition(m_current_state).allowed_transitions;
}//getAllowedTransitions()


std::string AgentStateMachine::getEphemeralMessageTxtForCurrentState() const
{
  if( !hasState(m_current_state) )
    return "";

  return getStateDefinition(m_current_state).ephemeral_message_txt;
}//getEphemeralMessageTxtForCurrentState()


std::string AgentStateMachine::getFullStateMapSummary() const
{
  std::string summary;

  // List states in their declared (workflow) order, not the alphabetical std::map order, so the
  // summary reads as the actual sequence the agent should follow (and the final state comes last).
  std::vector<std::string> ordered_states;
  for( const auto &state_pair : m_states )
    ordered_states.push_back( state_pair.first );

  std::sort( ordered_states.begin(), ordered_states.end(),
    [this]( const std::string &a, const std::string &b ) -> bool {
      return getStateDefinition(a).declaration_order < getStateDefinition(b).declaration_order;
    } );

  for( const std::string &state_name : ordered_states )
  {
    if( !hasState( state_name ) )
      continue;

    const StateDefinition &state = getStateDefinition( state_name );
    summary += "- **" + state_name + "**: " + state.description;

    if( !state.allowed_transitions.empty() )
    {
      summary += " -> ";
      for( size_t i = 0; i < state.allowed_transitions.size(); ++i )
      {
        if( i > 0 )
          summary += ", ";
        summary += state.allowed_transitions[i];
      }
    }

    if( state.is_final )
      summary += " (FINAL)";

    summary += "\n";
  }

  return summary;
}//getFullStateMapSummary()


// ============================================================================
// End AgentStateMachine implementation
// ============================================================================


std::vector<LlmConfig::AgentConfig> LlmConfig::loadAgentsFromFile( const std::string &agentsConfigPath )
{
  if( !SpecUtils::is_file(agentsConfigPath) )
    throw std::runtime_error("Agent configuration file not found: " + agentsConfigPath);

  try
  {
    std::vector<char> xmlContent;
    SpecUtils::load_file_data( agentsConfigPath.c_str(), xmlContent );

    rapidxml::xml_document<char> doc;
    const int flags = rapidxml::parse_trim_whitespace; // parse_normalize_whitespace would collapse newlines in text content

    doc.parse<flags>( &xmlContent[0] );
    set_values_from_cdata( &doc, doc );

    // First check for LlmConfig wrapper (for future compatibility)
    const rapidxml::xml_node<char> * llmConfigNode = XML_FIRST_NODE(&doc, "LlmConfig");
    if( llmConfigNode )
    {
      static_assert( LlmConfig::sm_xmlSerializationVersion == 0,
                    "needs to be updated for new serialization version." );
      XmlUtils::check_xml_version( llmConfigNode, LlmConfig::sm_xmlSerializationVersion );
    }

    // Find AgentDefinitions node (either at root or inside LlmConfig)
    const rapidxml::xml_node<char> * const root = llmConfigNode
      ? XML_FIRST_NODE(llmConfigNode, "AgentDefinitions")
      : XML_FIRST_NODE(&doc, "AgentDefinitions");

    if( !root )
      throw std::runtime_error("Missing AgentDefinitions node in " + agentsConfigPath);

    static_assert( AgentConfig::sm_xmlSerializationVersion == 0,
                  "needs to be updated for new serialization version." );
    XmlUtils::check_xml_version( root, AgentConfig::sm_xmlSerializationVersion );

    std::vector<LlmConfig::AgentConfig> agents;

    // Parse each Agent node
    XML_FOREACH_CHILD( agentNode, root, "Agent" )
    {
      LlmConfig::AgentConfig agent;

      const rapidxml::xml_attribute<char> * const nameAttr = agentNode->first_attribute("name");
      if( !nameAttr || !nameAttr->value() || (nameAttr->value_size() == 0) )
        throw runtime_error( "Agent node missing 'name' attribute in " + agentsConfigPath );

      agent.name = SpecUtils::xml_value_str( nameAttr );

      try
      {
        agent.type = stringToAgentType( agent.name );
      }catch( const std::exception &e )
      {
        throw std::runtime_error( "Unknown agent type '" + agent.name + "' in agent config" );
      }

      // Optional; agents (e.g., user-customized files) without it never require a foreground
      const rapidxml::xml_attribute<char> * const fgAttr = XML_FIRST_ATTRIB( agentNode, "RequiresForeground" );
      if( fgAttr )
      {
        string fg_str = SpecUtils::xml_value_str( fgAttr );
        SpecUtils::trim( fg_str );
        agent.requiresForeground = parse_bool( fg_str, "RequiresForeground" );
      }

      // Load Description
      const rapidxml::xml_node<char> * const descNode = XmlUtils::get_required_node( agentNode, "Description" );
      agent.description = SpecUtils::xml_value_str( descNode );

      // Load SystemPrompt - normally in a CDATA section, but it can be in more than one, or have other text next to it; the
      //  spaces and new lines at the ends of a section are kept (i.e., this is not the value of `promptNode`).
      const rapidxml::xml_node<char> * const promptNode = XmlUtils::get_required_node( agentNode, "SystemPrompt" );
      for( const rapidxml::xml_node<char> *child = promptNode->first_node(); child; child = child->next_sibling() )
      {
        if( (child->type() == rapidxml::node_cdata) || (child->type() == rapidxml::node_data) )
          agent.systemPrompt += SpecUtils::xml_value_str( child );
      }

      // Load AvailableFor (optional - if not specified, agent is available to all other agents)
      const rapidxml::xml_node<char> * const availableForNode = XML_FIRST_NODE(agentNode, "AvailableFor");
      if( availableForNode )
      {
        for( const rapidxml::xml_node<char> *invokingAgentNode = availableForNode->first_node("Agent");
            invokingAgentNode; invokingAgentNode = invokingAgentNode->next_sibling("Agent") )
        {
          if( invokingAgentNode->value() && (invokingAgentNode->value_size() > 0) )
          {
            const string invokingAgentName = invokingAgentNode->value();
            try
            {
              const AgentType invokingAgentType = stringToAgentType( invokingAgentName );
              agent.availableForAgents.push_back( invokingAgentType );
            }catch( const std::exception &e )
            {
              cerr << "Warning: Unknown agent type '" << invokingAgentName << "' in agent availableFor for '" << agent.name << "', skipping" << endl;
            }
          }
        }//for( loop over Agent nodes in AvailableFor )
      }//if( availableForNode )

      // Load StateMachine (optional - if not specified, agent has no state machine)
      const rapidxml::xml_node<char> * const stateMachineNode = XML_FIRST_NODE(agentNode, "StateMachine");
      if( stateMachineNode )
      {
        try
        {
          auto stateMachine = std::make_shared<AgentStateMachine>();
          stateMachine->fromXml( stateMachineNode );
          agent.state_machine = stateMachine;
        }catch( const std::exception &e )
        {
          throw std::runtime_error( "Failed to parse state machine for agent '" + agent.name + "': " + string(e.what()) );
        }
      }

      agents.push_back(agent);
    }//for( loop over Agent nodes )

    //cout << "Loaded " << agents.size() << " agent configurations from " + agentsConfigPath << endl;
    return agents;
  }catch( const XmlUtils::FormatTooNew & )
  {
    throw;  //so it can be told apart, e.g. for a package made by a newer InterSpec
  }catch( const std::exception &e )
  {
    throw std::runtime_error("Failed to parse agent config XML from " + agentsConfigPath + ": " + string(e.what()));
  }//try / catch
}//loadAgentsFromFile(...)
