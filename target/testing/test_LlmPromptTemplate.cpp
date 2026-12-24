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
#include <string>
#include <vector>
#include <iostream>
#include <algorithm>

#define BOOST_TEST_MODULE LlmPromptTemplate_suite
#include <boost/test/included/unit_test.hpp>

#include "external_libs/SpecUtils/3rdparty/nlohmann/json.hpp"

#include "SpecUtils/Filesystem.h"
#include "SpecUtils/StringAlgo.h"

#include "InterSpec/LlmConfig.h"
#include "InterSpec/LlmPromptTemplate.h"

using namespace std;
using json = nlohmann::json;

using Tier = LlmConfig::LlmApi::ModelTier;
using Surface = LlmPromptTemplate::Surface;

namespace
{
  // Build a minimal, valid in-memory LlmConfig with a single active provider + model.
  LlmConfig make_config( const bool supportsImages,
                         const Tier tier,
                         const string &endpoint = "https://api.anthropic.com/v1/messages" )
  {
    LlmConfig cfg;
    cfg.llmApi.enabled = true;

    LlmConfig::LlmApi::ModelInfo m;
    m.name = "test-model";
    m.supportsImages = supportsImages;
    m.reasoning = LlmConfig::LlmApi::ReasoningEffort::high;
    m.maxTokens = 1234;
    m.contextLengthLimit = 5678;
    m.modelTier = tier;

    LlmConfig::LlmApi::ApiProvider prov;
    prov.apiEndpoint = endpoint;
    prov.models.push_back( m );
    prov.activeModelIndex = 0;

    cfg.llmApi.providers.push_back( prov );
    cfg.llmApi.activeProviderIndex = 0;
    cfg.mcpServer.enabled = false;
    return cfg;
  }//make_config(...)


  /** Locate the shipped `data` directory, from `--datadir=` or by searching upward. */
  string data_dir()
  {
    const int argc = boost::unit_test::framework::master_test_suite().argc;
    char ** const argv = boost::unit_test::framework::master_test_suite().argv;

    string datadir;
    for( int i = 1; i < argc; ++i )
    {
      const string arg = argv[i];
      if( SpecUtils::istarts_with( arg, "--datadir=" ) )
        datadir = arg.substr( 10 );
    }
    SpecUtils::ireplace_all( datadir, "%20", " " );

    if( datadir.empty() )
    {
      for( const char * const d : { "data", "../data", "../../data", "../../../data" } )
      {
        if( SpecUtils::is_file( SpecUtils::append_path( d, "llm_agent_NuclideId.xml" ) ) )
        {
          datadir = d;
          break;
        }
      }
    }//if( datadir.empty() )

    return datadir;
  }//data_dir()
}//namespace


// Marker-free text (prose, markdown, single-brace JSON) must pass through byte-for-byte, so that
// existing (non-templated) instruction text is unchanged.
BOOST_AUTO_TEST_CASE( FastPathLeavesMarkerFreeTextUnchanged )
{
  const json ctx = LlmPromptTemplate::buildContext(
      make_config( true, Tier::Medium ), Surface::Agent, AgentType::MainAgent );

  const vector<string> unchanged = {
    "",
    "Identify peaks, then assign nuclides.",
    "## Heading\n\n1. Do X\n2. Do Y\n- bullet with { brace } and $var",
    "Example schema: { \"type\": \"object\", \"properties\": { \"AD\": 20.25 } }",
    "Use `set_workflow_state` to transition."
  };

  for( const string &s : unchanged )
    BOOST_CHECK_EQUAL( LlmPromptTemplate::render( s, ctx ), s );
}


BOOST_AUTO_TEST_CASE( RendersModelVariableAndConditionals )
{
  const json imgCtx = LlmPromptTemplate::buildContext(
      make_config( true, Tier::Medium ), Surface::Agent, AgentType::MainAgent );
  const json noImgCtx = LlmPromptTemplate::buildContext(
      make_config( false, Tier::Medium ), Surface::Agent, AgentType::MainAgent );

  BOOST_CHECK_EQUAL( LlmPromptTemplate::render( "{{ model.supports_images }}", imgCtx ), "true" );
  BOOST_CHECK_EQUAL( LlmPromptTemplate::render( "{{ model.supports_images }}", noImgCtx ), "false" );

  // Conditional inclusion (no whitespace adjacent to the tags, so it is unambiguous).
  const string tmplt = "X{% if model.supports_images %}IMG{% endif %}Y";
  BOOST_CHECK_EQUAL( LlmPromptTemplate::render( tmplt, imgCtx ), "XIMGY" );
  BOOST_CHECK_EQUAL( LlmPromptTemplate::render( tmplt, noImgCtx ), "XY" );

  // A realistic instruction appears only when the model supports images.
  const string real = "{% if model.supports_images %}You can view the spectrum image.{% endif %}";
  BOOST_CHECK( LlmPromptTemplate::render( real, imgCtx ).find( "spectrum image" ) != string::npos );
  BOOST_CHECK( LlmPromptTemplate::render( real, noImgCtx ).find( "spectrum image" ) == string::npos );
}


// The shipped NuclideId guidance suggests `get_spectrum_image` only to models that can view images.
// Render every state of the real file, for each model tier, so an unbalanced {% if %} or a stray
// raw '<' is caught here.
BOOST_AUTO_TEST_CASE( NuclideIdImageGuidanceIsVisionGated )
{
  const string datadir = data_dir();
  const string agent_file = SpecUtils::append_path( datadir, "llm_agent_NuclideId.xml" );
  BOOST_REQUIRE_MESSAGE( SpecUtils::is_file( agent_file ),
                         "llm_agent_NuclideId.xml not at '" << agent_file << "'" );

  vector<LlmConfig::AgentConfig> agents;
  BOOST_REQUIRE_NO_THROW( agents = LlmConfig::loadAgentsFromFile( agent_file ) );
  BOOST_REQUIRE( !agents.empty() );
  BOOST_REQUIRE( agents[0].state_machine );
  BOOST_REQUIRE( !agents[0].state_machine->allStates().empty() );

  size_t num_gated_states = 0;
  for( const Tier tier : { Tier::Small, Tier::Medium, Tier::Frontier } )
  {
    const json imgCtx = LlmPromptTemplate::buildContext(
        make_config( true, tier ), Surface::Agent, AgentType::NuclideId );
    const json noImgCtx = LlmPromptTemplate::buildContext(
        make_config( false, tier ), Surface::Agent, AgentType::NuclideId );

    string allWithImages = LlmPromptTemplate::render( agents[0].systemPrompt, imgCtx );
    string allWithoutImages = LlmPromptTemplate::render( agents[0].systemPrompt, noImgCtx );
    BOOST_CHECK( allWithoutImages.find( "get_spectrum_image" ) == string::npos );

    for( const pair<const string, AgentStateMachine::StateDefinition> &name_state
           : agents[0].state_machine->allStates() )
    {
      const string &guidance = name_state.second.prompt_guidance;
      const bool gated = (guidance.find( "{% if model.supports_images %}" ) != string::npos);
      num_gated_states += (gated && (tier == Tier::Medium));

      const string withImages = LlmPromptTemplate::render( guidance, imgCtx );
      const string withoutImages = LlmPromptTemplate::render( guidance, noImgCtx );

      // Neither rendering may leave template markers behind.
      BOOST_CHECK_MESSAGE( withImages.find( "{%" ) == string::npos, "state " << name_state.first );
      BOOST_CHECK_MESSAGE( withoutImages.find( "{%" ) == string::npos, "state " << name_state.first );
      BOOST_CHECK_MESSAGE( withoutImages.find( "get_spectrum_image" ) == string::npos,
                           "state " << name_state.first << " suggests images to a model without vision" );
      if( gated )
        BOOST_CHECK( withImages.find( "get_spectrum_image" ) != string::npos );

      allWithImages += withImages;
      allWithoutImages += withoutImages;
    }

    // Guidance that is not gated must survive in both renderings.
    BOOST_CHECK( allWithImages.find( "One source explaining many peaks" ) != string::npos );
    BOOST_CHECK( allWithoutImages.find( "One source explaining many peaks" ) != string::npos );
  }//for( loop over tiers )

  BOOST_CHECK( num_gated_states > 0 );
}


BOOST_AUTO_TEST_CASE( ModelTierGating )
{
  const json small = LlmPromptTemplate::buildContext(
      make_config( true, Tier::Small ), Surface::Agent, AgentType::NuclideId );
  const json medium = LlmPromptTemplate::buildContext(
      make_config( true, Tier::Medium ), Surface::Agent, AgentType::NuclideId );
  const json frontier = LlmPromptTemplate::buildContext(
      make_config( true, Tier::Frontier ), Surface::Agent, AgentType::NuclideId );

  const string tmplt = "{% if model.tier == \"small\" %}LONG{% else %}SHORT{% endif %}";
  BOOST_CHECK_EQUAL( LlmPromptTemplate::render( tmplt, small ), "LONG" );
  BOOST_CHECK_EQUAL( LlmPromptTemplate::render( tmplt, medium ), "SHORT" );
  BOOST_CHECK_EQUAL( LlmPromptTemplate::render( tmplt, frontier ), "SHORT" );
  BOOST_CHECK_EQUAL( frontier["model"]["tier"].get<string>(), "frontier" );

  // "auto" is never exposed to templates: an unknown model resolves to the middle tier.
  LlmConfig autoCfg = make_config( true, Tier::Auto );
  autoCfg.llmApi.providers[0].models[0].name = "totally-unknown-model";
  const json autoCtx = LlmPromptTemplate::buildContext( autoCfg, Surface::Agent, AgentType::NuclideId );
  BOOST_CHECK_EQUAL( autoCtx["model"]["tier"].get<string>(), "medium" );
}


// A malformed template must not throw or abort; it degrades to the raw (unrendered) text.
BOOST_AUTO_TEST_CASE( MalformedTemplateReturnsRawAndDoesNotThrow )
{
  const json ctx = LlmPromptTemplate::buildContext(
      make_config( true, Tier::Medium ), Surface::Agent, AgentType::MainAgent );

  const string bad = "{{ unclosed";
  string out;
  BOOST_CHECK_NO_THROW( out = LlmPromptTemplate::render( bad, ctx ) );
  BOOST_CHECK_EQUAL( out, bad );
}


BOOST_AUTO_TEST_CASE( BuildContextFieldValues )
{
  const LlmConfig cfg = make_config( true, Tier::Small );
  const json ctx = LlmPromptTemplate::buildContext( cfg, Surface::Agent, AgentType::NuclideId );

  BOOST_CHECK_EQUAL( ctx["model"]["name"].get<string>(), "test-model" );
  BOOST_CHECK_EQUAL( ctx["model"]["supports_images"].get<bool>(), true );
  BOOST_CHECK_EQUAL( ctx["model"]["reasoning_enabled"].get<bool>(), true );
  BOOST_CHECK_EQUAL( ctx["model"]["reasoning_effort"].get<string>(), "high" );
  BOOST_CHECK_EQUAL( ctx["model"]["api_format"].get<string>(), "anthropic" );
  BOOST_CHECK_EQUAL( ctx["model"]["max_tokens"].get<int>(), 1234 );
  BOOST_CHECK_EQUAL( ctx["model"]["context_length_limit"].get<int>(), 5678 );
  BOOST_CHECK_EQUAL( ctx["model"]["tier"].get<string>(), "small" );
  BOOST_CHECK( !ctx.contains( "verbosity" ) );
  BOOST_CHECK_EQUAL( ctx["surface"].get<string>(), "agent" );
  BOOST_CHECK_EQUAL( ctx["agent"]["name"].get<string>(), "NuclideId" );
}


// The MCP surface is model-agnostic: even with a text-only, terse local model it exposes neutral
// capabilities and surface=="mcp", so authors branch on `surface` rather than local model caps.
BOOST_AUTO_TEST_CASE( McpSurfaceIsModelAgnostic )
{
  const LlmConfig cfg = make_config( false, Tier::Frontier );
  const json ctx = LlmPromptTemplate::buildContext( cfg, Surface::Mcp, AgentType::MainAgent );

  BOOST_CHECK_EQUAL( ctx["surface"].get<string>(), "mcp" );
  BOOST_CHECK_EQUAL( ctx["model"]["supports_images"].get<bool>(), true );   // neutral default
  BOOST_CHECK_EQUAL( ctx["model"]["tier"].get<string>(), "medium" );       // neutral default
  BOOST_CHECK( !ctx.contains( "agent" ) );                                  // agent omitted for MCP

  const string tmplt = "{% if surface == \"mcp\" %}MCP{% else %}AGENT{% endif %}";
  BOOST_CHECK_EQUAL( LlmPromptTemplate::render( tmplt, ctx ), "MCP" );
}


// With no llm_config.xml (none is shipped) there is no provider, yet the stdio MCP server still
//  renders the tool descriptions; the context must then use default model values, not throw.
BOOST_AUTO_TEST_CASE( BuildContextWithoutProvider )
{
  LlmConfig cfg;
  cfg.mcpServer.enabled = true;
  BOOST_REQUIRE( cfg.llmApi.providers.empty() );

  json mcpCtx, agentCtx;
  BOOST_REQUIRE_NO_THROW( mcpCtx = LlmPromptTemplate::buildContext( cfg, Surface::Mcp, AgentType::MainAgent ) );
  BOOST_REQUIRE_NO_THROW( agentCtx = LlmPromptTemplate::buildContext( cfg, Surface::Agent, AgentType::NuclideId ) );

  BOOST_CHECK_EQUAL( mcpCtx["model"]["supports_images"].get<bool>(), true );
  BOOST_CHECK_EQUAL( agentCtx["model"]["supports_images"].get<bool>(), false );
  BOOST_CHECK_EQUAL( agentCtx["model"]["name"].get<string>(), "" );
  BOOST_CHECK_EQUAL( agentCtx["model"]["api_format"].get<string>(), "openai_chat" );
  BOOST_CHECK_EQUAL( agentCtx["model"]["tier"].get<string>(), "medium" );
  BOOST_CHECK_EQUAL( agentCtx["mcp_enabled"].get<bool>(), true );

  // A provider without any model also falls back.
  cfg.llmApi.providers.push_back( LlmConfig::LlmApi::ApiProvider() );
  BOOST_CHECK_NO_THROW( LlmPromptTemplate::buildContext( cfg, Surface::Agent, AgentType::MainAgent ) );
}


// Regression: Inja's default line-statement token is "##", which collides with the Markdown
// "##"/"###" headers used throughout the agent prompts.  We disable line statements, so headers must
// render as literal text even when the prompt also contains a real {% %} tag.
BOOST_AUTO_TEST_CASE( MarkdownHeadersAreNotLineStatements )
{
  const json imgCtx = LlmPromptTemplate::buildContext(
      make_config( true, Tier::Medium ), Surface::Agent, AgentType::MainAgent );
  const json noImgCtx = LlmPromptTemplate::buildContext(
      make_config( false, Tier::Medium ), Surface::Agent, AgentType::MainAgent );

  const string tmplt =
      "## Role and Goal\n\nYou are an expert.\n### Steps\n1. Do X{% if model.supports_images %} (and view the image){% endif %}.\n";

  BOOST_CHECK_EQUAL( LlmPromptTemplate::render( tmplt, imgCtx ),
      "## Role and Goal\n\nYou are an expert.\n### Steps\n1. Do X (and view the image).\n" );
  BOOST_CHECK_EQUAL( LlmPromptTemplate::render( tmplt, noImgCtx ),
      "## Role and Goal\n\nYou are an expert.\n### Steps\n1. Do X.\n" );
}


// Every shipped tool description, and every parameter description in its schema, must render
//  without leaving template markers, on both surfaces and for each MCP server; and the
//  load_spectrum_file path wording must suit each server.
BOOST_AUTO_TEST_CASE( ShippedToolDescriptionsRenderForEachServer )
{
  const string tools_file = SpecUtils::append_path( data_dir(), "llm_tools_config.xml" );
  BOOST_REQUIRE_MESSAGE( SpecUtils::is_file( tools_file ), "llm_tools_config.xml not at '" << tools_file << "'" );

  vector<LlmConfig::ToolConfig> tools;
  BOOST_REQUIRE_NO_THROW( tools = LlmConfig::loadToolConfigsFromFile( tools_file ) );
  BOOST_REQUIRE( !tools.empty() );

  const LlmConfig cfg = make_config( true, Tier::Medium );
  const json agentCtx = LlmPromptTemplate::buildContext( cfg, Surface::Agent, AgentType::MainAgent );
  BOOST_CHECK_EQUAL( agentCtx["mcp_server"].get<string>(), "" );

  map<string, json> contexts{ { "agent", agentCtx } };
  for( const char * const server : { "stdio", "multi_session", "desktop" } )
  {
    json ctx = LlmPromptTemplate::buildContext( cfg, Surface::Mcp, AgentType::MainAgent );
    ctx["mcp_server"] = server;  // The value is fixed at compile time; try each.
    contexts[server] = ctx;
  }

  const auto has_markers = []( const string &s ){
    return (s.find( "{%" ) != string::npos) || (s.find( "{{" ) != string::npos) || (s.find( "{#" ) != string::npos);
  };

  for( const auto &[name, ctx] : contexts )
  {
    for( const LlmConfig::ToolConfig &tool : tools )
    {
      BOOST_CHECK_MESSAGE( !has_markers( LlmPromptTemplate::render( tool.defaultDescription, ctx ) ),
                           tool.name << " description, for " << name );
      const string schema = LlmPromptTemplate::renderSchemaDescriptions( tool.parametersSchema, ctx ).dump();
      BOOST_CHECK_MESSAGE( !has_markers( schema ), tool.name << " parameters, for " << name );
    }
  }//for( const auto &[name, ctx] : contexts )

  const auto load_tool = std::find_if( begin(tools), end(tools), []( const LlmConfig::ToolConfig &t ){
    return t.name == "load_spectrum_file";
  } );
  BOOST_REQUIRE( load_tool != end(tools) );

  const auto path_description = [&]( const string &server ) -> string {
    const json schema = LlmPromptTemplate::renderSchemaDescriptions( load_tool->parametersSchema, contexts[server] );
    return schema["properties"]["path"]["description"].get<string>();
  };

  BOOST_CHECK( path_description( "multi_session" ).find( "create_session" ) != string::npos );
  BOOST_CHECK( path_description( "stdio" ).find( "create_session" ) == string::npos );
  BOOST_CHECK( path_description( "stdio" ).find( "absolute path" ) != string::npos );
  BOOST_CHECK( path_description( "agent" ).find( "create_session" ) == string::npos );
  BOOST_CHECK( path_description( "agent" ).find( "absolute path" ) == string::npos );

  // A parameter named "description" is a property, not text: it must be left alone.
  const json odd = json::parse( R"({"properties":{"description":{"type":"string","description":"x{% if true %}y{% endif %}"}}})" );
  const json rendered = LlmPromptTemplate::renderSchemaDescriptions( odd, agentCtx );
  BOOST_CHECK_EQUAL( rendered["properties"]["description"]["type"].get<string>(), "string" );
  BOOST_CHECK_EQUAL( rendered["properties"]["description"]["description"].get<string>(), "xy" );
}


// The MainAgent prompt mentions invoke_KnowledgeBase only when the agent has that tool (it is only
//  offered with llm_knowledge skills or a RAG endpoint); `tools` comes from LlmInterface, and is
//  empty from buildContext() alone.
BOOST_AUTO_TEST_CASE( MainAgentKnowledgeBaseIsToolGated )
{
  const string agent_file = SpecUtils::append_path( data_dir(), "llm_agent_MainAgent.xml" );
  BOOST_REQUIRE_MESSAGE( SpecUtils::is_file( agent_file ), "llm_agent_MainAgent.xml not at '" << agent_file << "'" );

  vector<LlmConfig::AgentConfig> agents;
  BOOST_REQUIRE_NO_THROW( agents = LlmConfig::loadAgentsFromFile( agent_file ) );
  BOOST_REQUIRE( !agents.empty() );
  const string &prompt = agents[0].systemPrompt;
  BOOST_REQUIRE( prompt.find( "\"invoke_KnowledgeBase\" in tools" ) != string::npos );

  json ctx = LlmPromptTemplate::buildContext( make_config( true, Tier::Medium ), Surface::Agent, AgentType::MainAgent );
  BOOST_REQUIRE( ctx.contains( "tools" ) && ctx["tools"].is_array() && ctx["tools"].empty() );

  const string without_kb = LlmPromptTemplate::render( prompt, ctx );
  ctx["tools"] = json::array( { "invoke_NuclideId", "invoke_KnowledgeBase" } );
  const string with_kb = LlmPromptTemplate::render( prompt, ctx );

  BOOST_CHECK( with_kb.find( "invoke_KnowledgeBase" ) != string::npos );
  BOOST_CHECK( without_kb.find( "invoke_KnowledgeBase" ) == string::npos );
  for( const string *s : { &with_kb, &without_kb } )
  {
    BOOST_CHECK( s->find( "{%" ) == string::npos );
    BOOST_CHECK( s->find( "invoke_InSitu" ) != string::npos );  // the text around it is kept
  }
}
