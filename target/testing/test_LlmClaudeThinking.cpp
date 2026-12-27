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

#include <memory>
#include <set>
#include <string>
#include <vector>
#include <fstream>
#include <iostream>
#include <algorithm>

#include <Wt/WApplication.h>
#include <Wt/Test/WTestEnvironment.h>

#define BOOST_TEST_MODULE LlmClaudeThinking_suite
#include <boost/test/included/unit_test.hpp>

#include <rapidxml/rapidxml.hpp>
#include <rapidxml/rapidxml_print.hpp>

#include "SpecUtils/Filesystem.h"
#include "SpecUtils/StringAlgo.h"

#include "InterSpec/InterSpec.h"
#include "InterSpec/LlmConfig.h"
#include "InterSpec/LlmToolGui.h"
#include "InterSpec/InterSpecApp.h"
#include "InterSpec/LlmInterface.h"
#include "InterSpec/LlmConversationHistory.h"

#include "external_libs/SpecUtils/3rdparty/nlohmann/json.hpp"

using namespace std;
using json = nlohmann::json;

/* Tests that Claude gets its thinking back, in a way that it accepts.

 The newer models check that everything ahead of a thinking block - system prompt, tools, and messages - is as it was when they
 gave it, and reject the request if not; so we may only add to a conversation.  No LLM is called: requests go to the browser
 transport (a no-op here), and responses are fed in through LlmInterface::handleJavaScriptResponse(), as the browser would.
 */
namespace
{
  typedef LlmConfig::LlmApi::ApiFormat ApiFormat;

  const string sm_anthropic_url = "https://api.anthropic.com/v1/messages";
  const string sm_openrouter_url = "https://openrouter.ai/api/v1/chat/completions";


  void set_data_dir()
  {
    static bool s_have_set = false;
    if( s_have_set )
      return;
    s_have_set = true;

    string datadir;
    const auto &suite = boost::unit_test::framework::master_test_suite();
    for( int i = 1; i < suite.argc; ++i )
    {
      const string arg = suite.argv[i];
      if( SpecUtils::istarts_with( arg, "--datadir=" ) )
        datadir = arg.substr( 10 );
    }

    BOOST_REQUIRE_MESSAGE( SpecUtils::is_file( SpecUtils::append_path( datadir, "sandia.decay.xml" ) ),
                           "Could not find data directory; pass --datadir=" );
    InterSpec::setStaticDataDirectory( datadir );
    InterSpec::setWritableDataDirectory( datadir );

    // The agent and tool definitions come from the data directory; each test sets the provider it needs.
    const string config_dir = SpecUtils::temp_file_name( "llm_thinking_cfg", SpecUtils::temp_dir() );
    BOOST_REQUIRE( SpecUtils::create_directory( config_dir ) == 1 );
    ofstream( SpecUtils::append_path( config_dir, "llm_config.xml" ).c_str(), ios::binary | ios::out )
      << "<LlmConfig version=\"0\"><LlmApi version=\"1\"><Enabled>true</Enabled>"
         "<ApiProvider active=\"true\"><ApiEndpoint>http://localhost:1/v1/chat/completions</ApiEndpoint>"
         "<BearerToken>x</BearerToken><Model active=\"true\"><Name>test-model</Name></Model></ApiProvider></LlmApi>"
         "<McpServer version=\"1\"><Enabled>false</Enabled><BearerToken>x</BearerToken></McpServer></LlmConfig>";
    LlmConfig::setConfigDirectory( config_dir );
  }//void set_data_dir()


  class Fixture
  {
    unique_ptr<Wt::Test::WTestEnvironment> m_env;
    InterSpecApp *m_app;
    unique_ptr<Wt::WApplication::UpdateLock> m_update_lock;

  public:
    Fixture( const string &model, const string &url, const ApiFormat format )
    {
      set_data_dir();
      m_env = make_unique<Wt::Test::WTestEnvironment>( "", "", Wt::EntryPointType::Application );
      m_env->setAppRoot( SpecUtils::lexically_normalize_path( SpecUtils::append_path( InterSpec::staticDataDirectory(), ".." ) ) );
      m_app = new InterSpecApp( *m_env );
      m_update_lock = make_unique<Wt::WApplication::UpdateLock>( m_app );
      BOOST_REQUIRE( m_app->viewer() );
      m_app->viewer()->createLlmTool();
      BOOST_REQUIRE( m_app->viewer()->currentLlmTool() && m_app->viewer()->currentLlmTool()->llmInterface() );
      llm().resetWithConfig( config( model, url, format ) );
    }

    ~Fixture()
    {
      m_update_lock.reset();
      m_env.reset();   // deletes m_app
    }

    LlmInterface &llm() const { return *m_app->viewer()->currentLlmTool()->llmInterface(); }

    shared_ptr<LlmConfig> config( const string &model, const string &url, const ApiFormat format, const int contextLimit = 0 ) const
    {
      LlmConfig::LlmApi::ModelInfo info;
      info.name = model;
      info.maxTokens = 16000;
      info.contextLengthLimit = contextLimit;
      info.reasoning = LlmConfig::LlmApi::ReasoningEffort::low;

      LlmConfig::LlmApi::ApiProvider provider;
      provider.apiEndpoint = url;
      provider.apiFormat = format;
      provider.models.push_back( info );

      shared_ptr<LlmConfig> answer = make_shared<LlmConfig>( *llm().config() );
      answer->llmApi.providers = { provider };
      answer->llmApi.activeProviderIndex = 0;
      return answer;
    }

    /** The request in flight for `convo`. */
    json request( const shared_ptr<LlmInteraction> &convo ) const
    {
      BOOST_REQUIRE( llm().isConversationActive( convo ) );
      return llm().buildMessagesArray( convo );
    }

    /** Answers the single request in flight. */
    void respond( const json &response ) const
    {
      vector<int> ids;
      for( int id = 1; id < 1000; ++id )
      {
        if( llm().isRequestPending( id ) )
          ids.push_back( id );
      }
      BOOST_REQUIRE_EQUAL( ids.size(), 1 );
      llm().handleJavaScriptResponse( response.dump(), ids.front() );
    }

    shared_ptr<LlmInteraction> startAgent( const AgentType type ) const
    {
      const shared_ptr<LlmInteraction> convo = LlmInteraction::createAgent( LlmInteraction::Type::User, "Do the thing.",
                                                                            type, llm().config().get() );
      convo->conversationId = "agent_1";
      llm().getHistory()->addTopLevelConversation( convo );
      llm().makeTrackedApiCall( llm().buildMessagesArray( convo ), convo );
      return convo;
    }
  };//class Fixture


  json block( const string &type, const string &value, const string &signature = "" )
  {
    if( type == "redacted_thinking" )
      return { {"type", type}, {"data", value} };
    json answer = { {"type", type}, {type, value} };
    if( type == "thinking" )
      answer["signature"] = signature;
    return answer;
  }

  json tool_use( const string &id, const string &name, const json &input )
  {
    return { {"type", "tool_use"}, {"id", id}, {"name", name}, {"input", input}, {"caller", { {"type", "direct"} }} };
  }

  const json sm_lookup = { {"source", "Cs137"} };

  /** A reply of the Anthropic API. */
  json reply( const json &content, const size_t inputTokens = 100 )
  {
    const bool calls = !content.empty() && (content.back()["type"] == "tool_use");
    return { {"type", "message"}, {"role", "assistant"}, {"content", content}, {"stop_reason", calls ? "tool_use" : "end_turn"},
             {"usage", { {"input_tokens", inputTokens}, {"output_tokens", 5} }} };
  }

  json mismatch_error( const bool openRouter = false )
  {
    const string text = "messages.1.content.0: Invalid `signature` in `thinking` block. The block is bound to a different"
                        " conversation. Remove the block, or set `thinking.block_binding.prefix_mismatch_behavior` to \"drop_block\".";
    const json error = { {"type", "error"}, {"error", { {"type", "invalid_request_error"}, {"message", text} }} };
    if( !openRouter )
      return error;
    return { {"error", { {"code", 400}, {"message", "Provider returned error"}, {"metadata", { {"raw", error.dump()} }} }} };
  }


  /** The messages of a request, one entry for each block, without the marks of what to cache - as Anthropic compares them. */
  vector<string> blocks_of( const json &request )
  {
    vector<string> answer;
    for( const json &message : request.contains("messages") ? request["messages"] : request["input"] )
    {
      json content = message.contains("content") ? message["content"] : json();
      if( content.is_string() )
        content = json::array( { block( "text", content.get<string>() ) } );
      for( json b : content )
      {
        b.erase( "cache_control" );
        answer.push_back( message.value( "role", "" ) + ": " + b.dump() );
      }

      json rest = message;
      rest.erase( "content" );
      answer.push_back( rest.dump() );
    }
    return answer;
  }

  /** Checks that `next` only adds to what was sent in `previous`. */
  void check_only_adds( const json &previous, const json &next )
  {
    for( const char *key : { "system", "instructions", "tools", "model" } )
      BOOST_CHECK_MESSAGE( previous.value( key, json() ) == next.value( key, json() ), string(key) + " changed" );

    const vector<string> before = blocks_of( previous ), after = blocks_of( next );
    BOOST_REQUIRE_LT( before.size(), after.size() );
    for( size_t i = 0; i < before.size(); ++i )
      BOOST_CHECK_EQUAL( before[i], after[i] );
  }

  /** The conversations, as if they were saved and read back. */
  vector<shared_ptr<LlmInteraction>> save_and_read( const vector<shared_ptr<LlmInteraction>> &convos )
  {
    string xml;
    {
      rapidxml::xml_document<char> doc;
      rapidxml::xml_node<char> * const root = doc.allocate_node( rapidxml::node_element, "Root" );
      doc.append_node( root );
      LlmConversationHistory::toXml( convos, root, &doc, false );
      rapidxml::print( std::back_inserter(xml), doc, 0 );
    }

    vector<shared_ptr<LlmInteraction>> answer;
    rapidxml::xml_document<char> doc;
    doc.parse<rapidxml::parse_trim_whitespace>( &(xml[0]) );
    LlmConversationHistory::fromXml( doc.first_node(), answer );
    BOOST_REQUIRE_EQUAL( answer.size(), convos.size() );
    return answer;
  }

  bool has( const json &request, const string &text )
  {
    return SpecUtils::contains( request.dump(), text.c_str() );
  }

  const vector<string> sm_models{ "claude-haiku-4-5-20251001", "claude-opus-4-6", "claude-opus-5", "claude-haiku-5-5", "claude-opus-5-6",
                                  "claude-fable-5-2" };
}//namespace


// Each reply goes back exactly as it came, also after the conversation was saved, and nothing that was sent changes.
BOOST_AUTO_TEST_CASE( RepliesSentBackUnchanged )
{
  const vector<json> replies{
    json::array( { block( "thinking", "", "SIG1" ), block( "redacted_thinking", "abc" ), block( "text", "I will look  up\n\n\nboth. " ),
                   block( "thinking", "Hmm.", "SIG2" ), tool_use( "a", "source_info", sm_lookup ),
                   block( "text", "\n\n" ), tool_use( "b", "source_info", { {"source", "Co60"} } ) } ),
    json::array( { block( "thinking", "", "SIG3" ), tool_use( "c", "source_info", sm_lookup ) } ),
    json::array( { tool_use( "d", "not_a_tool", { {"x", 1.0}, {"y", 0.1} } ) } ),
    json::array( { block( "text", "One more." ), tool_use( "e", "source_info", sm_lookup ) } ),
    json::array( { block( "thinking", "Aha.", "SIG4" ), block( "thinking", "", "SIG5" ), block( "text", "It is Cs137." ) } )
  };

  for( const string &model : sm_models )
  {
    BOOST_TEST_CONTEXT( model )
    {
      Fixture fixture( model, sm_anthropic_url, ApiFormat::Anthropic );
      shared_ptr<LlmInteraction> convo = fixture.llm().sendUserMessage( "What is it?" );
      json previous = fixture.request( convo );

      for( size_t i = 0; i < replies.size(); ++i )
      {
        fixture.respond( reply( replies[i] ) );
        if( (i + 1) == replies.size() )
          convo = fixture.llm().sendUserMessage( "Are you sure?" );
        const json request = fixture.request( convo );
        check_only_adds( previous, request );
        BOOST_CHECK_EQUAL( request["messages"][2*i + 1], (json{ {"role", "assistant"}, {"content", replies[i]} }) );
        BOOST_CHECK( !request["thinking"].contains( "block_binding" ) );
        previous = request;
      }

      const shared_ptr<LlmConversationHistory> history = fixture.llm().getHistory();
      history->getConversations() = save_and_read( history->getConversations() );
      BOOST_CHECK_EQUAL( fixture.llm().buildMessagesArray( history->getConversations().back() ), previous );

      // The request before is read from the cache up to its last message, and this one is written up to its last.
      const json &messages = previous["messages"];
      BOOST_CHECK( messages.back()["content"].back().contains( "cache_control" ) );
      BOOST_CHECK( messages[messages.size() - 3]["content"].back().contains( "cache_control" ) );
    }
  }//for( const string &model : sm_models )
}//RepliesSentBackUnchanged


// Some local servers with this API use the ids of calls again; each call that is sent back must have its own, and its result.
BOOST_AUTO_TEST_CASE( ReusedToolCallIds )
{
  Fixture fixture( "local-model", "http://localhost:1/v1/messages", ApiFormat::Anthropic );
  const shared_ptr<LlmInteraction> convo = fixture.llm().sendUserMessage( "What is it?" );
  const json co60 = { {"source", "Co60"} };
  fixture.respond( reply( json::array( { block( "text", "Both." ), tool_use( "call_0", "source_info", sm_lookup ),
                                         tool_use( "call_0", "source_info", co60 ) } ) ) );
  fixture.respond( reply( json::array( { tool_use( "call_0", "source_info", co60 ) } ) ) );

  vector<string> called, answered;
  vector<json> inputs;
  const json request = fixture.request( convo );
  for( const json &message : request["messages"] )
  {
    if( !message["content"].is_array() )
      continue;
    for( const json &b : message["content"] )
    {
      if( b["type"] == "tool_use" )
      {
        called.push_back( b["id"].get<string>() );
        inputs.push_back( b["input"] );
      }else if( b["type"] == "tool_result" )
      {
        answered.push_back( b["tool_use_id"].get<string>() );
      }
    }//for( const json &b : message["content"] )
  }//for( loop over messages )

  BOOST_CHECK_EQUAL( called.size(), 3 );
  BOOST_CHECK_EQUAL_COLLECTIONS( begin(called), end(called), begin(answered), end(answered) );
  BOOST_CHECK( inputs == (vector<json>{ sm_lookup, co60, co60 }) );
  BOOST_CHECK_EQUAL( std::set<string>( begin(called), end(called) ).size(), called.size() );
}//ReusedToolCallIds


// The reasoning is often all there is of its thinking that Claude gives no text of; its turn is not over then.
BOOST_AUTO_TEST_CASE( OnlyThinkingDoesNotEndTurn )
{
  for( const string &model : sm_models )
  {
    BOOST_TEST_CONTEXT( model )
    {
      Fixture fixture( model, sm_anthropic_url, ApiFormat::Anthropic );
      const shared_ptr<LlmInteraction> convo = fixture.llm().sendUserMessage( "What is it?" );
      const json previous = fixture.request( convo );
      const json content = json::array( { block( "thinking", "", "SIG1" ) } );
      fixture.respond( reply( content ) );

      BOOST_REQUIRE( convo->responses.back()->type() == LlmInteractionTurn::Type::AutoReply );
      BOOST_CHECK( !convo->finishTime.has_value() );
      const json request = fixture.request( convo );
      check_only_adds( previous, request );
      BOOST_CHECK_EQUAL( request["messages"][1]["content"], content );

      // Nor is a model asked to go on if it refuses to
      json refusal = reply( content );
      refusal["stop_reason"] = "refusal";
      fixture.respond( refusal );
      BOOST_CHECK( convo->finishTime.has_value() );
    }
  }//for( const string &model : sm_models )
}//OnlyThinkingDoesNotEndTurn


// The reminder of the state is not kept in the conversation, so Claude would reject its thinking; and only small models may need it.
BOOST_AUTO_TEST_CASE( ReminderOnlyForSmallModels )
{
  struct Example{ string model, url; ApiFormat format; bool reminded; };
  vector<Example> examples{
    { "anthropic/claude-haiku-4.5", sm_openrouter_url, ApiFormat::OpenAiChat, false },
    { "aws-bedrock-claude-45-sonnet-gov", "https://api.example.com/v1/chat/completions", ApiFormat::OpenAiChat, false },
    { "gpt-5.5", "https://api.openai.com/v1/responses", ApiFormat::OpenAiResponses, false },
    { "gpt-5.5", "https://api.openai.com/v1/chat/completions", ApiFormat::OpenAiChat, false }
  };
  for( const string &model : sm_models )
    examples.push_back( { model, sm_anthropic_url, ApiFormat::Anthropic, false } );

  for( const Example &example : examples )
  {
    BOOST_TEST_CONTEXT( example.model )
    {
      Fixture fixture( example.model, example.url, example.format );
      const shared_ptr<LlmInteraction> convo = fixture.startAgent( AgentType::NuclideId );
      BOOST_REQUIRE( convo->state_machine );
      LlmConversationHistory &history = *fixture.llm().getHistory();
      history.addToolCalls( { LlmToolCall( "source_info", "a", sm_lookup ) }, "", convo );
      history.addToolResults( { LlmToolCall( "source_info", "a", sm_lookup ) }, "", convo );
      BOOST_CHECK( !has( fixture.request( convo ), "[System: Current workflow state is" ) );

      // The same model, if it is told to be a small one; Claude still gets none
      const shared_ptr<LlmConfig> config = fixture.config( example.model, example.url, example.format );
      config->llmApi.providers.front().models.front().modelTier = LlmConfig::LlmApi::ModelTier::Small;
      fixture.llm().applyConfigPreservingHistory( config, false );
      const bool isClaude = SpecUtils::contains( example.model, "claude" );
      BOOST_CHECK_EQUAL( has( fixture.llm().buildMessagesArray( convo ), "[System: Current workflow state is" ), !isClaude );
    }
  }//for( const Example &example : examples )
}//ReminderOnlyForSmallModels


// What the reminder repeats: the system prompt has each state and where it can go, and the reply to going to it has the rest.
BOOST_AUTO_TEST_CASE( WorkflowStatesExplained )
{
  Fixture fixture( "claude-haiku-5-5", sm_anthropic_url, ApiFormat::Anthropic );
  size_t num_agents = 0;
  for( const LlmConfig::AgentConfig &agent : fixture.llm().config()->agents )
  {
    if( !agent.state_machine )
      continue;
    ++num_agents;

    const shared_ptr<LlmInteraction> convo = fixture.startAgent( agent.type );
    json previous = fixture.request( convo );
    const string first = previous["messages"][0]["content"][0]["text"].get<string>();
    const string system = previous["system"][0]["text"].get<string>();
    const map<string,AgentStateMachine::StateDefinition> &states = agent.state_machine->allStates();
    for( const auto &[name, state] : states )
    {
      BOOST_TEST_CONTEXT( agent.name << " " << name )
      {
        string transitions;
        for( const string &next : state.allowed_transitions )
          transitions += (transitions.empty() ? " -> " : ", ") + next;
        BOOST_CHECK( SpecUtils::contains( system, ("- **" + name + "**: " + state.description + transitions).c_str() ) );
        BOOST_CHECK( !state.prompt_guidance.empty() );

        if( name == agent.state_machine->getInitialState() )
          BOOST_CHECK( SpecUtils::contains( first, ("workflow state '" + name + "'").c_str() ) );

        // From another state that allows it
        const auto from = std::find_if( begin(states), end(states), [&name=name]( const auto &other ){
          const vector<string> &next = other.second.allowed_transitions;
          return std::count( begin(next), end(next), name ) != 0;
        } );
        if( from == end(states) )
        {
          BOOST_CHECK_EQUAL( name, agent.state_machine->getInitialState() );
          continue;
        }
        convo->state_machine->transitionTo( from->first );

        fixture.respond( reply( json::array( { block( "thinking", "", "SIG" + name ),
                                               tool_use( "id_" + name, "set_workflow_state", { {"state", name} } ) } ) ) );
        const json request = fixture.request( convo );
        check_only_adds( previous, request );
        previous = request;

        const json result = json::parse( request["messages"].back()["content"][0]["content"].get<string>() );
        BOOST_CHECK_EQUAL( result["new_state"], name );
        BOOST_CHECK_EQUAL( result["description"], state.description );
        BOOST_CHECK_EQUAL( result["allowed_next_states"], json( state.allowed_transitions ) );
        BOOST_CHECK( SpecUtils::contains( result["guidance"].get<string>(), state.prompt_guidance.c_str() ) );
      }
    }//for( loop over states )

    fixture.llm().cancelAll();
  }//for( loop over agents )
  BOOST_CHECK_GE( num_agents, 4 );
}//WorkflowStatesExplained


// Thinking is not sent to another kind of API, if a saved conversation is continued there.
BOOST_AUTO_TEST_CASE( ThinkingStaysWithItsApi )
{
  Fixture fixture( "claude-opus-5-6", sm_anthropic_url, ApiFormat::Anthropic );
  shared_ptr<LlmInteraction> convo = fixture.llm().sendUserMessage( "What is it?" );
  fixture.respond( reply( json::array( { block( "thinking", "Hmm.", "SIG1" ), block( "text", "Let me look." ),
                                         tool_use( "a", "source_info", sm_lookup ) } ) ) );
  const vector<shared_ptr<LlmInteraction>> saved = save_and_read( fixture.llm().getHistory()->getConversations() );

  // As saved by versions of InterSpec that only kept a thinking block that has text
  LlmConversationHistory old;
  const shared_ptr<LlmInteraction> old_convo = old.addUserMessageToMainConversation( "What is it?" );
  const shared_ptr<LlmToolRequest> old_call = old.addToolCalls( { LlmToolCall( "source_info", "a", sm_lookup ) }, "", old_convo );
  old_call->setThinkingContent( "Hmm." );
  old_call->setThinkingSignature( "SIG1" );
  old.addToolResults( { LlmToolCall( "source_info", "a", sm_lookup ) }, "", old_convo );

  for( const shared_ptr<LlmInteraction> &c : { saved.front(), old_convo } )
  {
    fixture.llm().resetWithConfig( fixture.config( "gpt-5.5", "https://api.openai.com/v1/chat/completions", ApiFormat::OpenAiChat ) );
    fixture.llm().getHistory()->getConversations() = { c };
    json request = fixture.llm().buildMessagesArray( c );
    BOOST_CHECK( !has( request, "SIG1" ) && !has( request, "Hmm." ) );
    BOOST_CHECK_EQUAL( request["messages"][2]["tool_calls"][0]["id"], "a" );
    BOOST_CHECK_EQUAL( request["messages"][2]["content"], (c == old_convo) ? json() : json( "Let me look." ) );

    fixture.llm().resetWithConfig( fixture.config( "gpt-5.5", "https://api.openai.com/v1/responses", ApiFormat::OpenAiResponses ) );
    fixture.llm().getHistory()->getConversations() = { c };
    request = fixture.llm().buildMessagesArray( c );
    BOOST_CHECK( !has( request, "SIG1" ) && !has( request, "Hmm." ) );
    if( c != old_convo )
      BOOST_CHECK_EQUAL( request["input"][1]["content"], "Let me look." );
    BOOST_CHECK_EQUAL( request["input"][(c == old_convo) ? 1 : 2]["call_id"], "a" );

    fixture.llm().resetWithConfig( fixture.config( "claude-haiku-4-5", sm_anthropic_url, ApiFormat::Anthropic ) );
    fixture.llm().getHistory()->getConversations() = { c };
    request = fixture.llm().buildMessagesArray( c );
    BOOST_CHECK_EQUAL( request["messages"][1]["content"][0], block( "thinking", "Hmm.", "SIG1" ) );
  }//for( loop over conversations )
}//ThinkingStaysWithItsApi


// If Claude rejects its thinking all the same, the request is sent again, once, to have the thinking left out from then on.
BOOST_AUTO_TEST_CASE( MismatchedThinkingDropped )
{
  const json call = json::array( { block( "thinking", "", "SIG1" ), tool_use( "a", "source_info", sm_lookup ) } );

  Fixture fixture( "claude-haiku-5-5", sm_anthropic_url, ApiFormat::Anthropic );
  const shared_ptr<LlmConversationHistory> history = fixture.llm().getHistory();
  shared_ptr<LlmInteraction> convo = fixture.llm().sendUserMessage( "What is it?" );
  fixture.respond( reply( call ) );
  const json rejected = fixture.request( convo );
  BOOST_CHECK( !rejected["thinking"].contains( "block_binding" ) );

  const size_t num_turns = convo->responses.size();
  fixture.respond( mismatch_error() );
  BOOST_CHECK_EQUAL( convo->responses.size(), num_turns );
  json request = fixture.request( convo );
  BOOST_CHECK_EQUAL( request["thinking"], (json{ {"type", "adaptive"}, {"block_binding", { {"prefix_mismatch_behavior", "drop_block"} }} }) );
  BOOST_CHECK_EQUAL( request["messages"], rejected["messages"] );

  // It stays so, also for the next question, and if the conversation is saved.
  fixture.respond( reply( json::array( { block( "thinking", "", "SIG2" ), block( "text", "Cs137" ) } ) ) );
  convo = fixture.llm().sendUserMessage( "Are you sure?" );
  BOOST_CHECK( fixture.request( convo )["thinking"].contains( "block_binding" ) );
  BOOST_CHECK( has( fixture.request( convo ), "SIG1" ) && has( fixture.request( convo ), "SIG2" ) );
  const vector<shared_ptr<LlmInteraction>> original = history->getConversations();
  history->getConversations() = save_and_read( original );
  BOOST_CHECK( fixture.llm().buildMessagesArray( history->getConversations().back() )["thinking"].contains( "block_binding" ) );
  history->getConversations() = original;

  // An older model does not know the setting, and would have thinking turned on by it.
  const shared_ptr<LlmConfig> older = fixture.config( "claude-haiku-4-5-20251001", sm_anthropic_url, ApiFormat::Anthropic );
  older->llmApi.providers.front().models.front().reasoning = false;
  const shared_ptr<const LlmConfig> newer = fixture.llm().config();
  fixture.llm().cancelAll();
  fixture.llm().applyConfigPreservingHistory( older, true );
  convo = fixture.llm().sendUserMessage( "And now?" );
  BOOST_CHECK( !fixture.request( convo ).contains( "thinking" ) );
  fixture.llm().cancelAll();
  fixture.llm().applyConfigPreservingHistory( newer, true );
  convo = fixture.llm().sendUserMessage( "And back again?" );
  BOOST_CHECK( fixture.request( convo )["thinking"].contains( "block_binding" ) );

  // If that does not help, it is sent without the thinking, and then there is nothing left to try.
  fixture.respond( mismatch_error() );
  request = fixture.request( convo );
  BOOST_CHECK( !has( request, "SIG1" ) && !has( request, "SIG2" ) && has( request, "tool_use" ) && has( request, "Cs137" ) );
  fixture.respond( mismatch_error() );
  BOOST_CHECK( !fixture.llm().hasActiveRequests() );
  BOOST_REQUIRE( convo->responses.back()->type() == LlmInteractionTurn::Type::Error );

  // Other errors are not tried again.
  convo = fixture.llm().sendUserMessage( "Hello?" );
  fixture.respond( { {"type", "error"}, {"error", { {"type", "invalid_request_error"}, {"message", "Invalid `signature` in `thinking` block"} }} } );
  BOOST_CHECK( !fixture.llm().hasActiveRequests() );
  BOOST_CHECK( convo->responses.back()->type() == LlmInteractionTurn::Type::Error );

  // Through another server the setting may not get to Claude, so there the thinking is removed right away.
  for( const bool chat : { false, true } )
  {
    fixture.llm().resetWithConfig( chat ? fixture.config( "anthropic/claude-haiku-5.5", sm_openrouter_url, ApiFormat::OpenAiChat )
                              : fixture.config( "anthropic/claude-haiku-5.5", "https://openrouter.ai/api/v1/messages", ApiFormat::Anthropic ) );
    convo = fixture.llm().sendUserMessage( "What is it?" );
    if( chat )
      fixture.respond( json::parse( R"({"choices":[{"finish_reason":"tool_calls","message":{"role":"assistant","content":null,
        "reasoning_details":[{"type":"reasoning.text","text":"","signature":"SIG1","format":"anthropic-claude-v1","index":0}],
        "tool_calls":[{"id":"a","type":"function","function":{"name":"source_info","arguments":"{\"source\":\"Cs137\"}"}}]}}]})" ) );
    else
      fixture.respond( reply( call ) );
    BOOST_CHECK( has( fixture.request( convo ), "SIG1" ) );
    fixture.respond( mismatch_error( true ) );
    request = fixture.request( convo );
    BOOST_CHECK( !has( request, "SIG1" ) && !has( request, "block_binding" ) && has( request, "source_info" ) );
  }//for( const bool chat : { false, true } )
}//MismatchedThinkingDropped


// The messages that the thinking in the exchanges that are kept came after are gone, once the ones before are summarized.
BOOST_AUTO_TEST_CASE( SummaryRemovesOlderThinking )
{
  Fixture fixture( "claude-opus-5-6", sm_anthropic_url, ApiFormat::Anthropic );
  fixture.llm().applyConfigPreservingHistory( fixture.config( "claude-opus-5-6", sm_anthropic_url, ApiFormat::Anthropic, 1000 ), false );
  const shared_ptr<LlmConversationHistory> history = fixture.llm().getHistory();

  const auto answer = [&fixture]( const string &id, const size_t tokens ){
    fixture.respond( reply( json::array( { block( "thinking", "", "SIG" + id ), block( "text", "Answer " + id ) } ), tokens ) );
  };

  const size_t num = 9;
  for( size_t i = 0; i < num; ++i )
  {
    fixture.llm().sendUserMessage( "Question " + to_string(i) );
    answer( to_string(i), ((i + 1) == num) ? 900 : 100 );
  }
  history->getConversations()[2]->dropMismatchedThinking = true;

  // An agent that was called by itself, and that was stopped part way through its workflow
  const shared_ptr<LlmInteraction> agent = LlmInteraction::createAgent( LlmInteraction::Type::User, "Do the thing.",
                                                                  AgentType::NuclideId, fixture.llm().config().get() );
  history->getConversations().insert( begin(history->getConversations()), agent );

  shared_ptr<LlmInteraction> convo = fixture.llm().sendUserMessage( "The last question" );
  const string asked = history->buildSummarizationPrompt( 6 );  // One was added to the history since
  fixture.respond( reply( json::array( { block( "thinking", "", "SIGsum" ), block( "text", "A summary.\n" ) } ) ) );

  const json request = fixture.request( convo );
  const string summary = request["messages"][0]["content"][0]["text"].get<string>();
  BOOST_CHECK( SpecUtils::contains( summary, "A summary." ) );
  BOOST_CHECK( !has( request, "SIG" ) );
  BOOST_CHECK( !request["thinking"].contains( "block_binding" ) );

  const string state = agent->state_machine->getCurrentState();
  BOOST_CHECK( SpecUtils::contains( summary, ("NuclideId agent: " + state + "; allowed next states: "
                                              + agent->state_machine->getAllowedTransitions().front()).c_str() ) );

  // Each question is either still there, or in what was summarized.
  for( size_t i = 0; i < num; ++i )
  {
    const string question = "Question " + to_string(i);
    BOOST_CHECK_MESSAGE( SpecUtils::contains( asked, question.c_str() ) != has( request, question ), question );
  }

  // From here on, thinking is kept again.
  answer( "new", 100 );
  convo = fixture.llm().sendUserMessage( "And?" );
  check_only_adds( request, fixture.request( convo ) );
  BOOST_CHECK( has( fixture.request( convo ), "SIGnew" ) );
}//SummaryRemovesOlderThinking


// Another Claude model leaves out thinking that it can not read by itself, and reads it again if the user switches back.
BOOST_AUTO_TEST_CASE( ThinkingKeptOnSwitchOfClaudeModel )
{
  Fixture fixture( "claude-haiku-5-5", sm_anthropic_url, ApiFormat::Anthropic );
  fixture.llm().sendUserMessage( "What is it?" );
  fixture.respond( reply( json::array( { block( "thinking", "", "SIG1" ), block( "text", "Cs137" ) } ) ) );
  const shared_ptr<LlmInteraction> convo = fixture.llm().getHistory()->getConversations().front();

  fixture.llm().applyConfigPreservingHistory( fixture.config( "claude-opus-5-6", sm_anthropic_url, ApiFormat::Anthropic ), true );
  BOOST_CHECK( has( fixture.llm().buildMessagesArray( convo ), "SIG1" ) );

  // But not by another server, or by another model
  const vector<shared_ptr<LlmInteraction>> copy = save_and_read( { convo } );
  fixture.llm().applyConfigPreservingHistory( fixture.config( "anthropic/claude-opus-5.6", "https://openrouter.ai/api/v1/messages",
                                                              ApiFormat::Anthropic ), true );
  BOOST_CHECK( !has( fixture.llm().buildMessagesArray( convo ), "SIG1" ) );

  fixture.llm().applyConfigPreservingHistory( fixture.config( "claude-opus-5-6", sm_anthropic_url, ApiFormat::Anthropic ), true );
  fixture.llm().getHistory()->getConversations() = copy;
  BOOST_CHECK( has( fixture.llm().buildMessagesArray( copy.front() ), "SIG1" ) );
  fixture.llm().applyConfigPreservingHistory( fixture.config( "some-other-model", sm_anthropic_url, ApiFormat::Anthropic ), true );
  const json request = fixture.llm().buildMessagesArray( copy.front() );
  BOOST_CHECK( !has( request, "SIG1" ) );
  BOOST_CHECK_EQUAL( request["messages"][1]["content"], "Cs137" );
}//ThinkingKeptOnSwitchOfClaudeModel


// Through a server with an API of the OpenAI chat format Claude also needs all of its thinking; others get it until they answered.
BOOST_AUTO_TEST_CASE( ChatReasoningSentBack )
{
  for( const bool isClaude : { true, false } )
  {
    BOOST_TEST_CONTEXT( (isClaude ? "Claude" : "Another model") )
    {
      Fixture fixture( isClaude ? "anthropic/claude-haiku-5.5" : "openai/gpt-5.5", sm_openrouter_url, ApiFormat::OpenAiChat );
      const auto details = [isClaude]( const string &id ) -> json {
        return json::array( { { {"type", "reasoning.text"}, {"text", (id == "4") ? "Hmm." : ""}, {"signature", "SIG" + id}, {"index", 0},
                                {"format", isClaude ? "anthropic-claude-v1" : "openai-responses-v1"} } } );
      };
      const auto respond = [&]( const string &id, const string &text, const bool call ){
        json message = { {"role", "assistant"}, {"content", text}, {"reasoning_details", details( id )} };
        if( call )
          message["tool_calls"] = json::array( { { {"id", id}, {"type", "function"},
                                    {"function", { {"name", "source_info"}, {"arguments", (id == "1") ? sm_lookup.dump() : string("{}")} }} } } );
        fixture.respond( { {"choices", json::array( { { {"finish_reason", call ? "tool_calls" : "stop"}, {"message", message} } } )} } );
      };

      shared_ptr<LlmInteraction> convo = fixture.llm().sendUserMessage( "What is it?" );
      respond( "1", "Let me look.", true );
      json previous = fixture.request( convo );
      BOOST_CHECK_EQUAL( previous["messages"][2]["reasoning_details"], details( "1" ) );
      BOOST_CHECK_EQUAL( previous["messages"][2]["content"], "Let me look." );
      respond( "2", "", true );
      json request = fixture.request( convo );
      BOOST_CHECK( has( request, "SIG1" ) && has( request, "SIG2" ) );
      check_only_adds( previous, request );
      previous = request;

      respond( "3", "", false );  // Only reasoning
      request = fixture.request( convo );
      BOOST_CHECK( convo->responses.back()->type() == LlmInteractionTurn::Type::AutoReply );
      BOOST_CHECK_EQUAL( has( request, "SIG3" ), isClaude );
      if( isClaude )
        check_only_adds( previous, request );
      previous = request;

      respond( "4", "\nCs137 ", false );
      convo = fixture.llm().sendUserMessage( "Are you sure?" );
      request = fixture.request( convo );
      for( const char *id : { "SIG1", "SIG2", "SIG3", "SIG4" } )
        BOOST_CHECK_EQUAL( has( request, id ), isClaude );
      if( isClaude )
        check_only_adds( previous, request );

      // Also after the conversation was saved, unless it is then continued with another model.
      vector<shared_ptr<LlmInteraction>> &convos = fixture.llm().getHistory()->getConversations();
      convos = save_and_read( convos );
      BOOST_CHECK_EQUAL( fixture.llm().buildMessagesArray( convos.back() ), request );
      fixture.llm().applyConfigPreservingHistory( fixture.config( "google/gemma-4-31b-it", sm_openrouter_url, ApiFormat::OpenAiChat ), false );
      BOOST_CHECK( !has( fixture.llm().buildMessagesArray( convos.back() ), "SIG" ) );
      fixture.llm().applyConfigPreservingHistory( fixture.config( request["model"].get<string>(), sm_openrouter_url, ApiFormat::OpenAiChat ), false );
      BOOST_CHECK_EQUAL( fixture.llm().buildMessagesArray( convos.back() ), request );
    }
  }//for( const bool isClaude : { true, false } )

  // A server that gives thinking as blocks in the content of its messages
  Fixture fixture( "claude-opus-5", "https://api.example.com/v1/chat/completions", ApiFormat::OpenAiChat );
  const shared_ptr<LlmInteraction> convo = fixture.llm().sendUserMessage( "What is it?" );
  const json content = json::array( { block( "thinking", "", "SIG1" ), block( "thinking", "Hmm.", "SIG2" ), block( "text", "Let me look." ) } );
  const json calls = json::parse( R"([{"id":"a","type":"function","function":{"name":"source_info","arguments":"{\"source\":\"Cs137\"}"}}])" );
  fixture.respond( { {"choices", json::array( { { {"message", { {"role", "assistant"}, {"content", content}, {"tool_calls", calls} }} } } )} } );
  const json request = fixture.request( convo );
  BOOST_CHECK_EQUAL( request["messages"][2]["content"], content );
  BOOST_CHECK_EQUAL( request["messages"][2]["tool_calls"], calls );
}//ChatReasoningSentBack
