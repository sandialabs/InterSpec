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

#include <cmath>
#include <ctime>
#include <memory>
#include <string>
#include <vector>
#include <fstream>
#include <iostream>
#include <algorithm>
#include <functional>

#include <Wt/WText.h>
#include <Wt/WLocale.h>
#include <Wt/WLineEdit.h>
#include <Wt/WApplication.h>
#include <Wt/WContainerWidget.h>
#include <Wt/Test/WTestEnvironment.h>

#define BOOST_TEST_MODULE LlmResume_suite
#include <boost/test/included/unit_test.hpp>

#include "SpecUtils/SpecFile.h"
#include "SpecUtils/Filesystem.h"
#include "SpecUtils/StringAlgo.h"
#include "SpecUtils/EnergyCalibration.h"

#include "InterSpec/SpecMeas.h"
#include "InterSpec/InterSpec.h"
#include "InterSpec/LlmConfig.h"
#include "InterSpec/LlmToolGui.h"
#include "InterSpec/InterSpecApp.h"
#include "InterSpec/LlmInterface.h"
#include "InterSpec/SimpleDialog.h"
#include "InterSpec/InterSpecServer.h"
#include "InterSpec/LlmConfigWindow.h"
#include "InterSpec/LlmToolRegistry.h"
#include "InterSpec/SpecMeasManager.h"
#include "InterSpec/LlmInteractionDisplay.h"
#include "InterSpec/LlmConversationHistory.h"

#include "external_libs/SpecUtils/3rdparty/nlohmann/json.hpp"

using namespace std;
using json = nlohmann::json;

/* Tests that a conversation cut off mid-work - the LLM Assistant closed, or the session ended, while
 the LLM or its tools were still working - can be picked back up.  No LLM is called: requests go to
 the browser transport (a no-op here), and responses are fed in through
 LlmInterface::handleJavaScriptResponse(), as the browser bridge would.
 */

namespace
{
  // An enabled config with an OpenAI-compatible endpoint, so responses are in the chat-completions format.
  const char * const sm_llm_config =
    "<?xml version=\"1.0\" encoding=\"UTF-8\"?>\n"
    "<LlmConfig version=\"0\">\n"
    "  <LlmApi version=\"1\">\n"
    "    <Enabled>true</Enabled>\n"
    "    <ApiProvider active=\"true\">\n"
    "      <ApiEndpoint>http://localhost:1/v1/chat/completions</ApiEndpoint>\n"
    "      <BearerToken>x</BearerToken>\n"
    "      <Model active=\"true\"><Name>test-model</Name></Model>\n"
    "    </ApiProvider>\n"
    "  </LlmApi>\n"
    "  <McpServer version=\"1\"><Enabled>false</Enabled><BearerToken>x</BearerToken></McpServer>\n"
    "</LlmConfig>\n";


  void set_data_dir()
  {
    static bool s_have_set = false;
    if( s_have_set )
      return;
    s_have_set = true;

    const int argc = boost::unit_test::framework::master_test_suite().argc;
    char ** const argv = boost::unit_test::framework::master_test_suite().argv;

    string datadir;
    for( int i = 1; i < argc; ++i )
    {
      const string arg = argv[i];
      if( SpecUtils::istarts_with( arg, "--datadir=" ) )
        datadir = arg.substr( 10 );
    }

    if( datadir.empty() )
    {
      for( const char *d : { "data", "../data", "../../data", "../../../data" } )
      {
        if( SpecUtils::is_file( SpecUtils::append_path( d, "sandia.decay.xml" ) ) )
        {
          datadir = d;
          break;
        }
      }
    }//if( datadir.empty() )

    BOOST_REQUIRE_MESSAGE( SpecUtils::is_file( SpecUtils::append_path( datadir, "sandia.decay.xml" ) ),
                           "Could not find data directory; pass --datadir=" );
    InterSpec::setStaticDataDirectory( datadir );
    InterSpec::setWritableDataDirectory( datadir );

    // The agent and tool definitions come from the data directory; the provider settings from here.
    const string config_dir = SpecUtils::temp_file_name( "llm_resume_cfg", SpecUtils::temp_dir() );
    BOOST_REQUIRE( SpecUtils::create_directory( config_dir ) == 1 );
    {
      ofstream out( SpecUtils::append_path( config_dir, "llm_config.xml" ).c_str(), ios::binary | ios::out );
      out << sm_llm_config;
    }
    LlmConfig::setConfigDirectory( config_dir );
  }//void set_data_dir()


  class ResumeFixture
  {
  public:
    unique_ptr<Wt::Test::WTestEnvironment> m_env;
    InterSpecApp *m_app;
    unique_ptr<Wt::WApplication::UpdateLock> m_update_lock;
    InterSpec *m_interspec;

    /** @param create_tool Open the assistant; without it, as the stdio MCP server before its first
               prompt, or the desktop app with the assistant closed. */
    ResumeFixture( const bool create_tool = true )
      : m_env( nullptr ), m_app( nullptr ), m_interspec( nullptr )
    {
      set_data_dir();

      const string app_root = SpecUtils::lexically_normalize_path(
                                    SpecUtils::append_path( InterSpec::staticDataDirectory(), ".." ) );
      m_env.reset( new Wt::Test::WTestEnvironment( "", "", Wt::EntryPointType::Application ) );
      m_env->setAppRoot( app_root );

      m_app = new InterSpecApp( *m_env );
      m_update_lock.reset( new Wt::WApplication::UpdateLock( m_app ) );
      m_interspec = m_app->viewer();
      BOOST_REQUIRE( m_interspec );

      BOOST_REQUIRE( LlmToolGui::llmToolIsConfigured() );
      if( !create_tool )
        return;

      m_interspec->createLlmTool();
      BOOST_REQUIRE( tool() );
      BOOST_REQUIRE( tool()->llmInterface() );
    }

    ~ResumeFixture()
    {
      m_update_lock.reset();
      m_env.reset();   // deletes m_app
    }

    LlmToolGui *tool() const { return m_interspec->currentLlmTool(); }

    LlmInterface &llm() const
    {
      BOOST_REQUIRE( tool() && tool()->llmInterface() );
      return *tool()->llmInterface();
    }

    /** Shows `convos` in the tool, as when they are loaded from a file. */
    void setHistory( const vector<shared_ptr<LlmInteraction>> &convos ) const
    {
      tool()->setConversationHistory( make_shared<vector<shared_ptr<LlmInteraction>>>( convos ) );
    }
  };//class ResumeFixture


  /** The ids of the requests in flight; ids are handed out sequentially from 1. */
  vector<int> pending_request_ids( const LlmInterface &llm )
  {
    vector<int> ids;
    for( int id = 1; id < 10000; ++id )
    {
      if( llm.isRequestPending( id ) )
        ids.push_back( id );
    }
    return ids;
  }


  /** The single request in flight. */
  int pending_request_id( const LlmInterface &llm )
  {
    const vector<int> ids = pending_request_ids( llm );
    BOOST_REQUIRE_EQUAL( ids.size(), 1 );
    return ids.front();
  }


  /** A chat-completions response with the final answer `text`. */
  string final_response( const string &text )
  {
    json message;
    message["role"] = "assistant";
    message["content"] = text;

    json choice;
    choice["index"] = 0;
    choice["message"] = message;
    choice["finish_reason"] = "stop";

    json response;
    response["id"] = "test-response";
    response["choices"] = json::array( { choice } );
    response["usage"] = { {"prompt_tokens", 10}, {"completion_tokens", 5}, {"total_tokens", 15} };
    return response.dump();
  }


  LlmToolCall tool_call( const string &name, const string &id, const LlmToolCall::CallStatus status,
                         const string &content, const shared_ptr<LlmInteraction> &subAgent = nullptr )
  {
    LlmToolCall call( name, id, json::object() );
    call.status = status;
    call.content = content;
    call.sub_agent_conversation = subAgent;
    return call;
  }


  /** Adds a tool round of `call` to `convo`: its ToolCall turn, and `call` as its result. */
  void add_tool_round( LlmConversationHistory &history, const shared_ptr<LlmInteraction> &convo,
                       const LlmToolCall &call )
  {
    vector<LlmToolCall> requests{ LlmToolCall( call.toolName, call.invocationId, json::object() ) };
    history.addToolCalls( std::move( requests ), "", convo );

    vector<LlmToolCall> results{ call };
    history.addToolResults( std::move( results ), "", convo );
  }


  const LlmToolCall &last_result( const shared_ptr<LlmInteraction> &convo, const size_t index = 0 )
  {
    BOOST_REQUIRE( convo && !convo->responses.empty() );
    const LlmToolResults * const results = dynamic_cast<const LlmToolResults *>( convo->responses.back().get() );
    BOOST_REQUIRE( results && (results->toolCalls().size() > index) );
    return results->toolCalls()[index];
  }


  LlmInteraction::Interruption interruption( const chrono::system_clock::duration ago, const bool byUser )
  {
    LlmInteraction::Interruption answer;
    answer.time = chrono::system_clock::now() - ago;
    answer.cause = byUser ? LlmInteraction::Interruption::Cause::AssistantClosed
                          : LlmInteraction::Interruption::Cause::SessionEnded;
    return answer;
  }


  shared_ptr<LlmInteraction> sub_agent( const LlmInterface &llm, const AgentType type, const string &id )
  {
    shared_ptr<LlmInteraction> agent = LlmInteraction::createAgent( LlmInteraction::Type::User,
                                         "Context:\nA test.\n\nTask:\nDo the thing.", type, llm.config().get() );
    agent->conversationId = id;
    return agent;
  }

  const string sm_sub_agent_placeholder
    = "{\"status\":\"pending\",\"message\":\"Sub-agent is processing (will update when complete)\"}";


  /** A chat-completions response asking for one call of tool `name`. */
  string tool_call_response( const string &name, const string &id, const json &arguments )
  {
    json call;
    call["id"] = id;
    call["type"] = "function";
    call["function"] = { {"name", name}, {"arguments", arguments.dump()} };

    json message;
    message["role"] = "assistant";
    message["content"] = "";
    message["tool_calls"] = json::array( { call } );

    json choice;
    choice["index"] = 0;
    choice["message"] = message;
    choice["finish_reason"] = "tool_calls";

    json response;
    response["id"] = "test-tool-response";
    response["choices"] = json::array( { choice } );
    response["usage"] = { {"prompt_tokens", 10}, {"completion_tokens", 5}, {"total_tokens", 15} };
    return response.dump();
  }


  /** A one-spectrum file: a flat continuum with a peak at `peak_energy`. */
  shared_ptr<SpecMeas> make_spectrum_file( const string &filename, const double peak_energy )
  {
    auto cal = make_shared<SpecUtils::EnergyCalibration>();
    cal->set_polynomial( 1024, {0.0f, 3.0f}, {} );

    auto counts = make_shared<vector<float>>( 1024, 10.0f );
    const double peak_chan = cal->channel_for_energy( peak_energy );
    for( int ch = 0; ch < 1024; ++ch )
    {
      const double x = (ch + 0.5) - peak_chan;
      if( fabs(x) < 20 )
        (*counts)[ch] += static_cast<float>( 1000.0*exp( -0.5*x*x/4.0 ) );
    }

    auto m = make_shared<SpecUtils::Measurement>();
    m->set_gamma_counts( counts, 300.0f, 315.0f );
    m->set_energy_calibration( cal );
    m->set_sample_number( 1 );
    m->set_detector_name( "Ge" );
    m->set_source_type( SpecUtils::SourceType::Foreground );

    auto meas = make_shared<SpecMeas>();
    meas->add_measurement( m, false );
    meas->cleanup_after_load( SpecUtils::SpecFile::DontChangeOrReorderSamples );
    meas->set_filename( filename );
    return meas;
  }//make_spectrum_file(...)


  bool history_shown( const LlmToolGui &tool, const shared_ptr<LlmInteraction> &convo )
  {
    const shared_ptr<vector<shared_ptr<LlmInteraction>>> shown = tool.getConversationHistory();
    return shown && (std::find( begin(*shown), end(*shown), convo ) != end(*shown));
  }
}//namespace


BOOST_AUTO_TEST_CASE( InterruptThenResumeRequest )
{
  ResumeFixture fixture;
  LlmInterface &llm = fixture.llm();

  const shared_ptr<LlmInteraction> convo = llm.sendUserMessage( "What is in my spectrum?" );
  BOOST_REQUIRE( convo );
  BOOST_CHECK( llm.isConversationActive( convo ) );

  // As when the user closes the assistant: marked to be resumed, not finished.
  llm.interruptInFlight( LlmInteraction::Interruption::Cause::AssistantClosed, false );
  BOOST_CHECK( !llm.hasActiveRequests() );
  BOOST_REQUIRE( convo->interruption.has_value() );
  BOOST_CHECK( convo->interruption->cause == LlmInteraction::Interruption::Cause::AssistantClosed );
  BOOST_CHECK( !convo->finishTime.has_value() );
  BOOST_CHECK( llm.canResumeInterrupted( convo ) );

  BOOST_CHECK( llm.resumeInterrupted( convo ) );
  BOOST_CHECK( !convo->interruption.has_value() );
  BOOST_CHECK( llm.isConversationActive( convo ) );

  llm.handleJavaScriptResponse( final_response( "Cs-137." ), pending_request_id( llm ) );
  BOOST_CHECK( !llm.hasActiveRequests() );
  BOOST_CHECK( convo->finishTime.has_value() );
  BOOST_REQUIRE( !convo->responses.empty() );
  BOOST_CHECK( convo->responses.back()->type() == LlmInteractionTurn::Type::FinalLlmResponse );
}//InterruptThenResumeRequest


BOOST_AUTO_TEST_CASE( AutoResumeOnlyWhenRecentAndNotClosedByUser )
{
  ResumeFixture fixture;
  LlmInterface &llm = fixture.llm();

  const auto make_interrupted = []( const LlmInteraction::Interruption &when ) -> shared_ptr<LlmInteraction> {
    LlmConversationHistory scratch;
    const shared_ptr<LlmInteraction> convo = scratch.addUserMessageToMainConversation( "Identify it" );
    convo->interruption = when;
    return convo;
  };

  // The session ended a moment ago (e.g., the phone app was briefly in the background): resumed.
  const shared_ptr<LlmInteraction> recent = make_interrupted( interruption( chrono::seconds( 10 ), false ) );
  fixture.setHistory( { recent } );
  fixture.tool()->resumeInterruptedConversation();
  BOOST_CHECK( !recent->interruption.has_value() );
  BOOST_CHECK( llm.isConversationActive( recent ) );
  llm.handleJavaScriptResponse( final_response( "Done." ), pending_request_id( llm ) );
  BOOST_CHECK( recent->finishTime.has_value() );

  // The user closed the assistant, just now: left for them to Resume or Dismiss.
  const shared_ptr<LlmInteraction> closed = make_interrupted( interruption( chrono::seconds( 10 ), true ) );
  fixture.setHistory( { closed } );
  fixture.tool()->resumeInterruptedConversation();
  BOOST_CHECK( closed->interruption.has_value() );
  BOOST_CHECK( !llm.hasActiveRequests() );

  // The session ended a while ago: also left for the user.
  const shared_ptr<LlmInteraction> old = make_interrupted( interruption( chrono::minutes( 10 ), false ) );
  fixture.setHistory( { old } );
  fixture.tool()->resumeInterruptedConversation();
  BOOST_CHECK( old->interruption.has_value() );
  BOOST_CHECK( !llm.hasActiveRequests() );

  // Only the newest conversation can be resumed; an older interrupted one is ended when shown.
  const shared_ptr<LlmInteraction> older = make_interrupted( interruption( chrono::seconds( 20 ), false ) );
  const shared_ptr<LlmInteraction> newer = make_interrupted( interruption( chrono::seconds( 10 ), false ) );
  newer->conversationId = older->conversationId + "_newer";
  fixture.setHistory( { older, newer } );
  BOOST_CHECK( !older->interruption.has_value() );
  BOOST_CHECK( older->finishTime.has_value() );
  BOOST_CHECK( newer->interruption.has_value() );
}//AutoResumeOnlyWhenRecentAndNotClosedByUser


BOOST_AUTO_TEST_CASE( ResumeToolRoundWithUnfinishedAsyncTool )
{
  ResumeFixture fixture;
  LlmInterface &llm = fixture.llm();

  LlmConversationHistory scratch;
  const shared_ptr<LlmInteraction> convo = scratch.addUserMessageToMainConversation( "Fit the peaks" );
  add_tool_round( scratch, convo, tool_call( "add_analysis_peak", "call_1", LlmToolCall::CallStatus::Pending,
                                             "{\"status\": \"pending\"}" ) );
  convo->interruption = interruption( chrono::seconds( 5 ), false );
  fixture.setHistory( { convo } );

  BOOST_CHECK( llm.resumeInterrupted( convo ) );

  // The tool's run was lost, so the LLM is told it was interrupted, and can call it again.
  const LlmToolCall &call = last_result( convo );
  BOOST_CHECK( call.status == LlmToolCall::CallStatus::Error );
  BOOST_CHECK( call.content.find( "interrupted" ) != string::npos );

  llm.handleJavaScriptResponse( final_response( "The fit was interrupted." ), pending_request_id( llm ) );
  BOOST_CHECK( convo->finishTime.has_value() );
  BOOST_CHECK( !llm.hasActiveRequests() );
}//ResumeToolRoundWithUnfinishedAsyncTool


BOOST_AUTO_TEST_CASE( ResumeWaitsOnAsyncToolStillRunning )
{
  ResumeFixture fixture;
  LlmInterface &llm = fixture.llm();

  // Interrupted within this session (another spectrum was shown), while the tool was still running.
  LlmConversationHistory scratch;
  const shared_ptr<LlmInteraction> convo = scratch.addUserMessageToMainConversation( "Fit the peaks" );
  LlmToolCall running = tool_call( "add_analysis_peak", "call_1", LlmToolCall::CallStatus::Pending,
                                   "{\"status\": \"pending\"}" );
  running.asyncRunning = true;
  add_tool_round( scratch, convo, running );
  convo->interruption = interruption( chrono::seconds( 5 ), true );
  convo->interruption->cause = LlmInteraction::Interruption::Cause::SpectrumChanged;
  fixture.setHistory( { convo } );

  // Resuming waits for the tool, rather than telling the LLM it was lost - so it would run it again.
  BOOST_CHECK( llm.resumeInterrupted( convo ) );
  BOOST_CHECK( last_result( convo ).status == LlmToolCall::CallStatus::Pending );
  BOOST_CHECK( llm.isConversationActive( convo ) );
  BOOST_CHECK( pending_request_ids( llm ).empty() );

  // As the tool's callback does: fill in the result, then hand it to the resumed round, which sends it.
  LlmToolResults * const results = dynamic_cast<LlmToolResults *>( convo->responses.back().get() );
  BOOST_REQUIRE( results );
  results->toolCalls()[0].status = LlmToolCall::CallStatus::Success;
  results->toolCalls()[0].content = "{\"success\": true}";
  results->toolCalls()[0].asyncRunning = false;
  llm.resolveResumedAsyncCall( convo, "call_1" );
  llm.resolveResumedAsyncCall( convo, "call_1" );  // A repeat does nothing

  llm.handleJavaScriptResponse( final_response( "The peak is fit." ), pending_request_id( llm ) );
  BOOST_CHECK( convo->finishTime.has_value() );
  BOOST_CHECK( !llm.hasActiveRequests() );
}//ResumeWaitsOnAsyncToolStillRunning


BOOST_AUTO_TEST_CASE( ResumeSubAgent )
{
  ResumeFixture fixture;
  LlmInterface &llm = fixture.llm();

  // The main agent's tool round waits on a sub-agent, which was waiting on the LLM.
  LlmConversationHistory scratch;
  const shared_ptr<LlmInteraction> convo = scratch.addUserMessageToMainConversation( "What activity?" );
  const shared_ptr<LlmInteraction> agent = sub_agent( llm, AgentType::ActivityFit, "subagent_ActivityFit_1" );
  add_tool_round( scratch, convo, tool_call( "invoke_ActivityFit", "call_1", LlmToolCall::CallStatus::Pending,
                                             sm_sub_agent_placeholder, agent ) );
  convo->interruption = interruption( chrono::seconds( 5 ), false );
  agent->interruption = convo->interruption;
  fixture.setHistory( { convo } );

  BOOST_CHECK( llm.resumeInterrupted( convo ) );
  BOOST_CHECK( !agent->interruption.has_value() );
  BOOST_CHECK( llm.isConversationActive( agent ) );
  BOOST_CHECK( llm.isConversationActive( convo ) );  // its round waits on the sub-agent

  // The sub-agent's answer is handed back to the main agent, whose results then go to the LLM.
  llm.handleJavaScriptResponse( final_response( "About 5 uCi." ), pending_request_id( llm ) );
  BOOST_CHECK( agent->finishTime.has_value() );
  const LlmToolCall &call = last_result( convo );
  BOOST_CHECK( call.status == LlmToolCall::CallStatus::Success );
  BOOST_CHECK( call.content.find( "About 5 uCi." ) != string::npos );
  BOOST_CHECK( !convo->finishTime.has_value() );

  llm.handleJavaScriptResponse( final_response( "It is about 5 uCi." ), pending_request_id( llm ) );
  BOOST_CHECK( convo->finishTime.has_value() );
  BOOST_CHECK( !llm.hasActiveRequests() );
}//ResumeSubAgent


// An answer of a sub-agent that has JSON in it is given to the agent that invoked it as it was written.
BOOST_AUTO_TEST_CASE( SubAgentAnswerWithJson )
{
  for( const string answer : { "The activities are:\n```json\n{\"Cs137\": \"5 uCi\"}\n```\nbut K40 is only background.",
                               "{\"Cs137\": \"5 uCi\"}" } )
  {
    BOOST_TEST_CONTEXT( answer )
    {
      ResumeFixture fixture;
      LlmInterface &llm = fixture.llm();
      LlmConversationHistory scratch;
      const shared_ptr<LlmInteraction> convo = scratch.addUserMessageToMainConversation( "What activity?" );
      const shared_ptr<LlmInteraction> agent = sub_agent( llm, AgentType::ActivityFit, "subagent_ActivityFit_1" );
      add_tool_round( scratch, convo, tool_call( "invoke_ActivityFit", "call_1", LlmToolCall::CallStatus::Pending,
                                                 sm_sub_agent_placeholder, agent ) );
      convo->interruption = interruption( chrono::seconds( 5 ), false );
      agent->interruption = convo->interruption;
      fixture.setHistory( { convo } );
      BOOST_REQUIRE( llm.resumeInterrupted( convo ) );

      // The agent that invoked it is also told if the answer was cut off
      const bool cut_off = (answer.back() != '}');
      json reply = json::parse( final_response( answer ) );
      reply["choices"][0]["finish_reason"] = cut_off ? "length" : "stop";
      llm.handleJavaScriptResponse( reply.dump(), pending_request_id( llm ) );
      BOOST_REQUIRE( agent->finishTime.has_value() );
      const json result = json::parse( last_result( convo ).content );
      BOOST_CHECK_EQUAL( result.value( "status", "" ), "completed" );
      BOOST_CHECK_EQUAL( result.value( "summary", "" ), answer );
      BOOST_CHECK_EQUAL( result.contains( "note" ), cut_off );
      llm.cancelAll();
    }
  }//for( const string answer : ... )
}//SubAgentAnswerWithJson


BOOST_AUTO_TEST_CASE( ResumeWithPausedSubAgentStopsRound )
{
  ResumeFixture fixture;
  LlmInterface &llm = fixture.llm();

  // A sub-agent paused on an error, which the user had not yet chosen to Retry or Cancel.
  LlmConversationHistory scratch;
  const shared_ptr<LlmInteraction> convo = scratch.addUserMessageToMainConversation( "What activity?" );
  const shared_ptr<LlmInteraction> agent = sub_agent( llm, AgentType::ActivityFit, "subagent_ActivityFit_2" );
  scratch.addErrorMessage( "Rate limited", "", agent );
  add_tool_round( scratch, convo, tool_call( "invoke_ActivityFit", "call_1", LlmToolCall::CallStatus::Pending,
                                             sm_sub_agent_placeholder, agent ) );
  convo->interruption = interruption( chrono::seconds( 5 ), false );
  fixture.setHistory( { convo } );

  BOOST_CHECK( llm.resumeInterrupted( convo ) );

  // Back to waiting on the user, as before it was cut off.
  BOOST_CHECK( llm.isConversationStopped( convo ) );
  BOOST_CHECK( !llm.hasActiveRequests() );
  BOOST_CHECK( !convo->finishTime.has_value() );
  BOOST_CHECK( !agent->finishTime.has_value() );
}//ResumeWithPausedSubAgentStopsRound


BOOST_AUTO_TEST_CASE( ContinuingPausedSubAgentResumesItsConversation )
{
  ResumeFixture fixture;
  LlmInterface &llm = fixture.llm();

  // As above, but the user goes to the paused agent's Retry (or Cancel Agent), not the conversation's
  //  Resume - which, done after, would send the agent's request a second time.
  LlmConversationHistory scratch;
  const shared_ptr<LlmInteraction> convo = scratch.addUserMessageToMainConversation( "What activity?" );
  const shared_ptr<LlmInteraction> agent = sub_agent( llm, AgentType::ActivityFit, "subagent_ActivityFit_5" );
  scratch.addErrorMessage( "Rate limited", "", agent );
  add_tool_round( scratch, convo, tool_call( "invoke_ActivityFit", "call_1", LlmToolCall::CallStatus::Pending,
                                             sm_sub_agent_placeholder, agent ) );
  convo->interruption = interruption( chrono::seconds( 5 ), true );
  fixture.setHistory( { convo } );

  BOOST_CHECK( llm.resumeInterruptedFor( agent ) );
  BOOST_CHECK( !convo->interruption.has_value() );
  BOOST_CHECK( !llm.canResumeInterrupted( convo ) );
  BOOST_CHECK( llm.isConversationStopped( convo ) );
  BOOST_CHECK( !llm.hasActiveRequests() );
  BOOST_CHECK( llm.resumeInterruptedFor( agent ) );  // Already waited on

  // One no conversation is waiting on can not be continued.
  const shared_ptr<LlmInteraction> stray = sub_agent( llm, AgentType::ActivityFit, "subagent_ActivityFit_6" );
  BOOST_CHECK( !llm.resumeInterruptedFor( stray ) );
}//ContinuingPausedSubAgentResumesItsConversation


BOOST_AUTO_TEST_CASE( ResumeRestoresSubAgentStateMachine )
{
  ResumeFixture fixture;
  LlmInterface &llm = fixture.llm();

  const shared_ptr<LlmInteraction> agent = sub_agent( llm, AgentType::NuclideId, "subagent_NuclideId_1" );
  BOOST_REQUIRE_MESSAGE( agent->state_machine, "The NuclideId agent is expected to have a state machine" );

  // A state other than the one it starts in.
  string newState;
  for( const auto &state : agent->state_machine->allStates() )
  {
    if( state.first != agent->state_machine->getInitialState() )
    {
      newState = state.first;
      break;
    }
  }
  BOOST_REQUIRE( !newState.empty() );

  // Read back from a file, it has no state machine; it had moved to `newState`.
  agent->state_machine.reset();

  LlmConversationHistory scratch;
  json transition;
  transition["success"] = true;
  transition["new_state"] = newState;
  add_tool_round( scratch, agent, tool_call( "set_workflow_state", "call_s", LlmToolCall::CallStatus::Success,
                                             transition.dump() ) );

  const shared_ptr<LlmInteraction> convo = scratch.addUserMessageToMainConversation( "What is it?" );
  add_tool_round( scratch, convo, tool_call( "invoke_NuclideId", "call_1", LlmToolCall::CallStatus::Pending,
                                             sm_sub_agent_placeholder, agent ) );
  convo->interruption = interruption( chrono::seconds( 5 ), false );
  agent->interruption = convo->interruption;
  fixture.setHistory( { convo } );

  BOOST_CHECK( llm.resumeInterrupted( convo ) );
  BOOST_REQUIRE( agent->state_machine );
  BOOST_CHECK_EQUAL( agent->state_machine->getCurrentState(), newState );
  BOOST_CHECK( llm.isConversationActive( agent ) );
}//ResumeRestoresSubAgentStateMachine


BOOST_AUTO_TEST_CASE( AbandonInterrupted )
{
  ResumeFixture fixture;
  LlmInterface &llm = fixture.llm();

  LlmConversationHistory scratch;
  const shared_ptr<LlmInteraction> convo = scratch.addUserMessageToMainConversation( "What activity?" );
  const shared_ptr<LlmInteraction> agent = sub_agent( llm, AgentType::ActivityFit, "subagent_ActivityFit_3" );
  {
    vector<LlmToolCall> requests{ LlmToolCall( "invoke_ActivityFit", "call_1", json::object() ),
                                  LlmToolCall( "add_analysis_peak", "call_2", json::object() ) };
    scratch.addToolCalls( std::move( requests ), "", convo );
    vector<LlmToolCall> results{
      tool_call( "invoke_ActivityFit", "call_1", LlmToolCall::CallStatus::Pending, sm_sub_agent_placeholder, agent ),
      tool_call( "add_analysis_peak", "call_2", LlmToolCall::CallStatus::Pending, "{\"status\": \"pending\"}" )
    };
    scratch.addToolResults( std::move( results ), "", convo );
  }
  convo->interruption = interruption( chrono::seconds( 5 ), true );
  agent->interruption = convo->interruption;
  fixture.setHistory( { convo } );

  // Dismissed: no placeholder is left to be sent to the LLM with a later question.
  llm.abandonInterrupted( convo );
  BOOST_CHECK( !convo->interruption.has_value() );
  BOOST_CHECK( !agent->interruption.has_value() );
  BOOST_CHECK( convo->finishTime.has_value() );
  BOOST_CHECK( agent->finishTime.has_value() );
  BOOST_CHECK( last_result( convo, 0 ).status == LlmToolCall::CallStatus::Error );
  BOOST_CHECK( last_result( convo, 1 ).status == LlmToolCall::CallStatus::Error );
  BOOST_CHECK( !llm.canResumeInterrupted( convo ) );

  // Asking a new question also ends an interrupted conversation.
  LlmConversationHistory scratch2;
  const shared_ptr<LlmInteraction> left = scratch2.addUserMessageToMainConversation( "Left hanging" );
  left->interruption = interruption( chrono::seconds( 5 ), true );
  fixture.setHistory( { left } );

  const shared_ptr<LlmInteraction> next = llm.sendUserMessage( "Something else" );
  BOOST_CHECK( !left->interruption.has_value() );
  BOOST_CHECK( left->finishTime.has_value() );
  BOOST_CHECK( llm.isConversationActive( next ) );
}//AbandonInterrupted


BOOST_AUTO_TEST_CASE( CompactionIsNotResumed )
{
  ResumeFixture fixture;
  LlmInterface &llm = fixture.llm();

  // Its summarization prompt is not kept, so the request can not be sent again.
  LlmConversationHistory scratch;
  const shared_ptr<LlmInteraction> compaction
    = scratch.addSystemMessageToMainConversation( "[Context Compaction] Summarizing conversation history..." );
  compaction->interruption = interruption( chrono::seconds( 5 ), false );

  BOOST_CHECK( !llm.canResumeInterrupted( compaction ) );
  BOOST_CHECK( !llm.resumeInterrupted( compaction ) );
  BOOST_CHECK( !compaction->interruption.has_value() );
  BOOST_CHECK( compaction->finishTime.has_value() );
  BOOST_CHECK( !llm.hasActiveRequests() );
}//CompactionIsNotResumed


BOOST_AUTO_TEST_CASE( ClosingToolOrSessionInterrupts )
{
  shared_ptr<LlmInteraction> closedOn, sessionEnded;

  {// Begin the user closing the tool
    ResumeFixture fixture;
    closedOn = fixture.llm().sendUserMessage( "Closed on" );
    fixture.m_interspec->handleLlmToolClose();
    BOOST_CHECK( !fixture.tool() );
  }// End the user closing the tool

  BOOST_REQUIRE( closedOn->interruption.has_value() );
  BOOST_CHECK( closedOn->interruption->cause == LlmInteraction::Interruption::Cause::AssistantClosed );
  BOOST_CHECK( !closedOn->finishTime.has_value() );

  {// Begin the session ending with the tool open
    ResumeFixture fixture;
    sessionEnded = fixture.llm().sendUserMessage( "Session ended" );
  }// End the session ending with the tool open

  BOOST_REQUIRE( sessionEnded->interruption.has_value() );
  BOOST_CHECK( sessionEnded->interruption->cause == LlmInteraction::Interruption::Cause::SessionEnded );
  BOOST_CHECK( !sessionEnded->finishTime.has_value() );
}//ClosingToolOrSessionInterrupts


BOOST_AUTO_TEST_CASE( SpectrumSwitchInterruptsWork )
{
  ResumeFixture fixture;
  LlmInterface &llm = fixture.llm();
  LlmToolGui &tool = *fixture.tool();

  const shared_ptr<SpecMeas> first = make_spectrum_file( "first.n42", 661.7 );
  const shared_ptr<SpecMeas> second = make_spectrum_file( "second.n42", 1460.8 );
  fixture.m_interspec->setSpectrum( first, {}, SpecUtils::SpectrumType::Foreground, {} );

  // The main agent hands the work to a sub-agent, which is waiting on the LLM.
  const shared_ptr<LlmInteraction> convo = llm.sendUserMessage( "What is in my spectrum?" );
  BOOST_REQUIRE( convo );
  const json args = { {"context", "A test spectrum."}, {"task", "Fit the activity."} };
  llm.handleJavaScriptResponse( tool_call_response( "invoke_ActivityFit", "call_1", args ), pending_request_id( llm ) );
  BOOST_REQUIRE( llm.hasActiveRequests() );
  const shared_ptr<LlmInteraction> agent = last_result( convo ).sub_agent_conversation;
  BOOST_REQUIRE( agent );
  BOOST_CHECK( llm.isConversationActive( agent ) );

  // Showing the same conversations again (e.g., a time-range change) leaves the work alone.
  tool.setConversationHistory( tool.getConversationHistory() );
  BOOST_CHECK( llm.isConversationActive( agent ) );
  BOOST_CHECK( !convo->interruption.has_value() );

  // Showing another file interrupts it, rather than ending it.
  fixture.m_interspec->setSpectrum( second, {}, SpecUtils::SpectrumType::Foreground, {} );
  BOOST_CHECK( !llm.hasActiveRequests() );
  BOOST_CHECK( !history_shown( tool, convo ) );
  BOOST_REQUIRE( convo->interruption.has_value() );
  BOOST_CHECK( convo->interruption->cause == LlmInteraction::Interruption::Cause::SpectrumChanged );
  BOOST_CHECK( agent->interruption.has_value() );
  BOOST_CHECK( !convo->finishTime.has_value() );
  BOOST_CHECK( !agent->finishTime.has_value() );
  BOOST_CHECK( last_result( convo ).status == LlmToolCall::CallStatus::Pending );

  // Back on the first file, it is offered for resuming - not resumed on its own, as the user moved away.
  fixture.m_interspec->setSpectrum( first, {}, SpecUtils::SpectrumType::Foreground, {} );
  BOOST_REQUIRE( history_shown( tool, convo ) );
  BOOST_CHECK( convo->interruption.has_value() );
  BOOST_CHECK( llm.canResumeInterrupted( convo ) );
  tool.resumeInterruptedConversation();
  BOOST_CHECK( !llm.hasActiveRequests() );

  // Resumed, the sub-agent picks back up, and hands its answer to the main agent.
  BOOST_CHECK( llm.resumeInterrupted( convo ) );
  BOOST_CHECK( llm.isConversationActive( agent ) );
  llm.handleJavaScriptResponse( final_response( "Cs-137." ), pending_request_id( llm ) );
  BOOST_CHECK( agent->finishTime.has_value() );
  BOOST_CHECK( last_result( convo ).status == LlmToolCall::CallStatus::Success );

  llm.handleJavaScriptResponse( final_response( "It is Cs-137." ), pending_request_id( llm ) );
  BOOST_CHECK( convo->finishTime.has_value() );
  BOOST_CHECK( !llm.hasActiveRequests() );
}//SpectrumSwitchInterruptsWork


BOOST_AUTO_TEST_CASE( SpectrumSwitchInterruptsStoppedRound )
{
  ResumeFixture fixture;
  LlmInterface &llm = fixture.llm();
  LlmToolGui &tool = *fixture.tool();

  const shared_ptr<SpecMeas> first = make_spectrum_file( "first.n42", 661.7 );
  const shared_ptr<SpecMeas> second = make_spectrum_file( "second.n42", 1460.8 );
  fixture.m_interspec->setSpectrum( first, {}, SpecUtils::SpectrumType::Foreground, {} );

  const shared_ptr<LlmInteraction> convo = llm.sendUserMessage( "What is in my spectrum?" );
  BOOST_REQUIRE( convo );
  const json args = { {"context", "A test spectrum."}, {"task", "Fit the activity."} };
  llm.handleJavaScriptResponse( tool_call_response( "invoke_ActivityFit", "call_1", args ), pending_request_id( llm ) );
  const shared_ptr<LlmInteraction> agent = last_result( convo ).sub_agent_conversation;
  BOOST_REQUIRE( agent );

  // The user pressed Stop: the sub-agent is paused, waiting on them to Retry or Cancel Agent.
  llm.cancelAll();
  BOOST_REQUIRE( llm.isConversationStopped( convo ) );

  // Showing another file, then this one again, keeps that choice open (it used to end the agent).
  fixture.m_interspec->setSpectrum( second, {}, SpecUtils::SpectrumType::Foreground, {} );
  BOOST_CHECK( !agent->finishTime.has_value() );
  BOOST_CHECK( !convo->finishTime.has_value() );
  fixture.m_interspec->setSpectrum( first, {}, SpecUtils::SpectrumType::Foreground, {} );
  BOOST_REQUIRE( history_shown( tool, convo ) );
  BOOST_CHECK( llm.canResumeInterrupted( convo ) );

  BOOST_CHECK( llm.resumeInterrupted( convo ) );
  BOOST_CHECK( llm.isConversationStopped( convo ) );
}//SpectrumSwitchInterruptsStoppedRound


// An MCP client starts a new conversation with load_spectrum_file's conversation "new" and no path,
//  whether or not a foreground is loaded; without "new", unloading leaves the conversation alone.
BOOST_AUTO_TEST_CASE( McpUnloadWithNewConversationClearsIt )
{
  ResumeFixture fixture;
  LlmInterface &llm = fixture.llm();
  LlmToolGui &tool = *fixture.tool();
  InterSpec * const viewer = fixture.m_interspec;
  const shared_ptr<const LlmTools::ToolRegistry> registry = llm.toolRegistry();
  BOOST_REQUIRE( registry );

  const auto ask = [&llm]( const string &prompt ) -> shared_ptr<LlmInteraction> {
    const shared_ptr<LlmInteraction> convo = llm.sendUserMessage( prompt );
    BOOST_REQUIRE( convo );
    llm.handleJavaScriptResponse( final_response( "Cs-137." ), pending_request_id( llm ) );
    BOOST_REQUIRE( convo->finishTime.has_value() );
    return convo;
  };

  const json unload_new = { {"specType", "Foreground"}, {"conversation", "new"} };

  // No foreground: just the conversation is cleared.
  BOOST_REQUIRE( !viewer->measurment( SpecUtils::SpectrumType::Foreground ) );
  const shared_ptr<LlmInteraction> unattached = ask( "What is in my spectrum?" );
  BOOST_REQUIRE( history_shown( tool, unattached ) );
  json result;
  BOOST_REQUIRE_NO_THROW( result = registry->executeTool( "load_spectrum_file", unload_new, viewer ) );
  BOOST_CHECK_EQUAL( result.value( "conversation", string() ), "new" );
  BOOST_CHECK( !history_shown( tool, unattached ) );
  BOOST_CHECK( !tool.getConversationHistory() );

  // With a foreground: unloaded, the conversation is cleared, and the file keeps its conversation.
  const shared_ptr<SpecMeas> first = make_spectrum_file( "first.n42", 661.7 );
  viewer->setSpectrum( first, {}, SpecUtils::SpectrumType::Foreground, {} );
  const shared_ptr<LlmInteraction> attached = ask( "And now?" );
  BOOST_REQUIRE_NO_THROW( result = registry->executeTool( "load_spectrum_file", unload_new, viewer ) );
  BOOST_CHECK( !viewer->measurment( SpecUtils::SpectrumType::Foreground ) );
  BOOST_CHECK( !tool.getConversationHistory() );
  const shared_ptr<vector<shared_ptr<LlmInteraction>>> saved = first->llmConversationHistory( {1} );
  BOOST_CHECK( saved && (std::find( begin(*saved), end(*saved), attached ) != end(*saved)) );

  // Without "new", unloading the foreground keeps the conversation.
  viewer->setSpectrum( first, {}, SpecUtils::SpectrumType::Foreground, {} );
  BOOST_REQUIRE( history_shown( tool, attached ) );
  BOOST_REQUIRE_NO_THROW( registry->executeTool( "load_spectrum_file", json{ {"specType", "Foreground"} }, viewer ) );
  BOOST_CHECK( !viewer->measurment( SpecUtils::SpectrumType::Foreground ) );
  BOOST_CHECK( history_shown( tool, attached ) );

  // "resume" needs a file, and is refused before anything is unloaded.
  viewer->setSpectrum( first, {}, SpecUtils::SpectrumType::Foreground, {} );
  BOOST_CHECK_THROW( registry->executeTool( "load_spectrum_file",
                       json{ {"specType", "Foreground"}, {"conversation", "resume"} }, viewer ), std::exception );
  BOOST_CHECK( viewer->measurment( SpecUtils::SpectrumType::Foreground ) == first );

  // Loading the displayed foreground's path again with "new" keeps that copy of the file (and its
  //  work); as for any foreground load, its unfinished work is set aside with the file (interrupted).
  const string n42_path = SpecUtils::temp_file_name( "mcp_new_convo", SpecUtils::temp_dir() ) + ".n42";
  {
    ofstream out( n42_path.c_str(), ios::binary | ios::out );
    BOOST_REQUIRE( first->write_2012_N42( out ) );
  }
  const json load_new = { {"path", n42_path}, {"specType", "Foreground"}, {"conversation", "new"} };
  BOOST_REQUIRE_NO_THROW( registry->executeTool( "load_spectrum_file", load_new, viewer ) );
  const shared_ptr<SpecMeas> loaded = viewer->measurment( SpecUtils::SpectrumType::Foreground );
  BOOST_REQUIRE( loaded && (loaded != first) );

  const shared_ptr<LlmInteraction> again = ask( "What about now?" );
  BOOST_REQUIRE_NO_THROW( registry->executeTool( "load_spectrum_file", load_new, viewer ) );
  BOOST_CHECK( viewer->measurment( SpecUtils::SpectrumType::Foreground ) == loaded );
  BOOST_CHECK( !history_shown( tool, again ) );
  BOOST_CHECK( !tool.getConversationHistory() );
  SpecUtils::remove_file( n42_path );
}//McpUnloadWithNewConversationClearsIt


// Clearing the conversation (as "new" does) ends a turn stopped on a paused sub-agent, rather than
//  leaving it pointing at a removed conversation.
BOOST_AUTO_TEST_CASE( ClearConversationEndsStoppedRound )
{
  ResumeFixture fixture;
  LlmInterface &llm = fixture.llm();
  LlmToolGui &tool = *fixture.tool();

  const shared_ptr<SpecMeas> first = make_spectrum_file( "first.n42", 661.7 );
  fixture.m_interspec->setSpectrum( first, {}, SpecUtils::SpectrumType::Foreground, {} );

  const shared_ptr<LlmInteraction> convo = llm.sendUserMessage( "What is in my spectrum?" );
  BOOST_REQUIRE( convo );
  const json args = { {"context", "A test spectrum."}, {"task", "Fit the activity."} };
  llm.handleJavaScriptResponse( tool_call_response( "invoke_ActivityFit", "call_1", args ), pending_request_id( llm ) );
  llm.cancelAll();
  BOOST_REQUIRE( llm.isConversationStopped( convo ) );

  tool.clearConversationHistory();
  BOOST_CHECK( !llm.isConversationStopped( convo ) );
  BOOST_CHECK( convo->finishTime.has_value() );
  BOOST_CHECK( !tool.getConversationHistory() );
}//ClearConversationEndsStoppedRound


namespace
{
  /** Writes a file carrying a conversation, as an N42 saved by InterSpec (or made up by someone
   else), to a new temporary file; returns its path. */
  string write_n42_with_conversation( const string &question )
  {
    const shared_ptr<LlmInteraction> saved = LlmInteraction::createUserInteractionForMainConvo( question );
    const shared_ptr<SpecMeas> source = make_spectrum_file( "saved.n42", 661.7 );
    source->setLlmConversationHistory( {1}, make_shared<vector<shared_ptr<LlmInteraction>>>( 1, saved ) );
    const string n42_path = SpecUtils::temp_file_name( "mcp_saved_convo", SpecUtils::temp_dir() ) + ".n42";
    ofstream out( n42_path.c_str(), ios::binary | ios::out );
    BOOST_REQUIRE( source->write_2012_N42( out ) );
    return n42_path;
  }//write_n42_with_conversation(...)


  /** In a session with no assistant open, loads an N42 that carries a conversation with
   load_spectrum_file's conversation `mode`, then opens the assistant; returns how many conversations
   it shows (and checks the load's result reported the same).
   */
  size_t turns_opened_after_loading( const string &mode )
  {
    ResumeFixture fixture( false );
    InterSpec * const viewer = fixture.m_interspec;
    BOOST_REQUIRE( !fixture.tool() );

    const shared_ptr<const LlmConfig> config = LlmConfig::load();
    BOOST_REQUIRE( config );
    const LlmTools::ToolRegistry registry( *config );

    const string n42_path = write_n42_with_conversation( "Saved question" );
    const json load = { {"path", n42_path}, {"specType", "Foreground"}, {"conversation", mode} };
    json result;
    BOOST_REQUIRE_NO_THROW( result = registry.executeTool( "load_spectrum_file", load, viewer ) );
    SpecUtils::remove_file( n42_path );
    BOOST_REQUIRE( result.contains( "restored" ) );
    const size_t reported = result["restored"].value( "conversation_turns", size_t(999) );

    viewer->createLlmTool();
    BOOST_REQUIRE( fixture.tool() );
    const shared_ptr<vector<shared_ptr<LlmInteraction>>> shown = fixture.tool()->getConversationHistory();
    const size_t turns = shown ? shown->size() : size_t(0);
    BOOST_CHECK_MESSAGE( reported == turns, mode << ": the load reported " << reported
                         << " conversations, the assistant shows " << turns );
    return turns;
  }//turns_opened_after_loading(...)
}//namespace


// Without an assistant open yet (the stdio MCP server before its first prompt, or the desktop app
//  with the assistant closed), "keep" and "new" decide the conversation it opens with, as they do
//  for an open one: a loaded file's saved conversation is only taken up with "resume".
BOOST_AUTO_TEST_CASE( ConversationModeWithoutAssistantOpen )
{
  BOOST_CHECK_EQUAL( turns_opened_after_loading( "resume" ), 1 );
  BOOST_CHECK_EQUAL( turns_opened_after_loading( "new" ), 0 );
  BOOST_CHECK_EQUAL( turns_opened_after_loading( "keep" ), 0 );
}//ConversationModeWithoutAssistantOpen


// With the assistant closed (as in the desktop app), "keep" carries the shown foreground's
//  conversation over to the new one, as it does with the assistant open.
BOOST_AUTO_TEST_CASE( KeepWithoutAssistantOpenCarriesConversation )
{
  ResumeFixture fixture( false );
  InterSpec * const viewer = fixture.m_interspec;
  const shared_ptr<const LlmConfig> config = LlmConfig::load();
  BOOST_REQUIRE( config );
  const LlmTools::ToolRegistry registry( *config );

  const shared_ptr<LlmInteraction> current = LlmInteraction::createUserInteractionForMainConvo( "Current question" );
  const shared_ptr<SpecMeas> first = make_spectrum_file( "first.n42", 1460.8 );
  first->setLlmConversationHistory( {1}, make_shared<vector<shared_ptr<LlmInteraction>>>( 1, current ) );
  viewer->setSpectrum( first, {}, SpecUtils::SpectrumType::Foreground, {} );

  const string n42_path = write_n42_with_conversation( "Saved question" );
  const json load = { {"path", n42_path}, {"specType", "Foreground"}, {"conversation", "keep"} };
  BOOST_REQUIRE_NO_THROW( registry.executeTool( "load_spectrum_file", load, viewer ) );
  SpecUtils::remove_file( n42_path );
  BOOST_REQUIRE( viewer->measurment( SpecUtils::SpectrumType::Foreground ) != first );

  viewer->createLlmTool();
  BOOST_REQUIRE( fixture.tool() );
  const shared_ptr<vector<shared_ptr<LlmInteraction>>> shown = fixture.tool()->getConversationHistory();
  BOOST_REQUIRE( shown && (shown->size() == 1) );
  BOOST_CHECK( shown->front() == current );
}//KeepWithoutAssistantOpenCarriesConversation


// The error of a tool can have text from a file, that is not valid UTF-8 (which JSON has to be); the LLM still has to be
//  told of the error, and its turn go on.
BOOST_AUTO_TEST_CASE( ToolErrorThatIsNotUtf8 )
{
  ResumeFixture fixture;
  LlmInterface &llm = fixture.llm();

  // "\xE9" is an accented "e" in Windows-1252; "\xE0\x80\x80" looks like UTF-8, but is not allowed
  const string error = "No detector 'D\xE9tecteur' or '\xE0\x80\x80'.";
  LlmTools::SharedTool throws, async_throws;
  throws.name = "test_throws";
  throws.executor = [error]( const json &, InterSpec *, shared_ptr<LlmInteraction>, LlmConversationHistory * ) -> json {
    throw runtime_error( error );
  };
  async_throws.name = "test_async_throws";
  async_throws.asyncExecutor = [error]( const json &, InterSpec *, shared_ptr<LlmInteraction>, LlmConversationHistory *,
                                        LlmTools::SharedTool::AsyncCallback, LlmTools::SharedTool::CancelFlag ){
    throw runtime_error( error );
  };
  const shared_ptr<LlmTools::ToolRegistry> registry = const_pointer_cast<LlmTools::ToolRegistry>( llm.toolRegistry() );
  registry->registerTool( throws );
  registry->registerTool( async_throws );

  const shared_ptr<LlmInteraction> convo = llm.sendUserMessage( "Load my detector" );
  BOOST_REQUIRE( convo );
  for( const string &name : { throws.name, async_throws.name } )
  {
    BOOST_TEST_CONTEXT( name )
    {
      llm.handleJavaScriptResponse( tool_call_response( name, "call_" + name, json::object() ), pending_request_id( llm ) );
      BOOST_REQUIRE( llm.isConversationActive( convo ) );
      const LlmToolCall &result = last_result( convo );
      BOOST_CHECK( result.status == LlmToolCall::CallStatus::Error );
      BOOST_CHECK_MESSAGE( SpecUtils::contains( result.content, "No detector 'D" ), result.content );
      BOOST_CHECK_NO_THROW( json::parse( result.content ) );
      BOOST_CHECK_NO_THROW( result.toolParameters.dump() );  //as when the conversation is saved
    }
  }

  llm.handleJavaScriptResponse( final_response( "There is no such detector." ), pending_request_id( llm ) );
  BOOST_CHECK( convo->finishTime.has_value() );
}//ToolErrorThatIsNotUtf8


/* The rest of the tests are of how replies from the LLM are read. */
namespace
{
  /** A chat-completions response with the assistant message `message`. */
  string message_response( const json &message, const string &finish_reason, const int prompt_tokens = 10 )
  {
    json choice;
    choice["index"] = 0;
    choice["message"] = message;
    choice["finish_reason"] = finish_reason;

    json response;
    response["id"] = "test-response";
    response["choices"] = json::array( { choice } );
    response["usage"] = { {"prompt_tokens", prompt_tokens}, {"completion_tokens", 5}, {"total_tokens", prompt_tokens + 5} };
    return response.dump();
  }


  /** One call of a "tool_calls" array; `arguments` is the text the LLM wrote. */
  json native_call( const string &name, const string &id, const string &arguments )
  {
    json call;
    call["id"] = id;
    call["type"] = "function";
    call["function"] = { {"name", name}, {"arguments", arguments} };
    return call;
  }


  /** A response with `calls` in its "tool_calls". */
  string calls_response( const vector<json> &calls, const string &finish_reason, const string &text = "" )
  {
    const json message = { {"role", "assistant"}, {"content", text}, {"tool_calls", calls} };
    return message_response( message, finish_reason );
  }


  /** Registers a tool that only notes the arguments it is called with, in `calls`. */
  void register_recording_tool( LlmInterface &llm, const string &name, const shared_ptr<vector<json>> &calls )
  {
    LlmTools::SharedTool tool;
    tool.name = name;
    tool.executor = [calls]( const json &args, InterSpec *, shared_ptr<LlmInteraction>, LlmConversationHistory * ) -> json {
      calls->push_back( args );
      return json{ {"noted", true} };
    };
    const_pointer_cast<LlmTools::ToolRegistry>( llm.toolRegistry() )->registerTool( tool );
  }


  /** The final answer shown to the user, or an empty string if there is none. */
  string final_answer( const shared_ptr<LlmInteraction> &convo )
  {
    const LlmInteractionFinalResponse * const answer
                      = dynamic_cast<const LlmInteractionFinalResponse *>( convo->responses.back().get() );
    return answer ? answer->content() : string();
  }


  const LlmInteractionError *last_error( const shared_ptr<LlmInteraction> &convo )
  {
    return dynamic_cast<const LlmInteractionError *>( convo->responses.back().get() );
  }


  /** Leaves the interface with a history that is over its context limit, so the next message is only sent after the
   history has been summarized. */
  void fill_context( LlmInterface &llm )
  {
    const int limit = llm.config()->llmApi.contextLengthLimit();
    BOOST_REQUIRE( limit > 0 );
    for( int i = 0; i < 8; ++i )
    {
      llm.sendUserMessage( "Question " + to_string(i) );
      const json message = { {"role", "assistant"}, {"content", "Answer"} };
      llm.handleJavaScriptResponse( message_response( message, "stop", (i == 7) ? limit : 10 ), pending_request_id( llm ) );
    }
    BOOST_REQUIRE( !llm.hasActiveRequests() );
  }


  /** How many texts from the LLM are shown within `parent`. */
  size_t num_texts_shown( const Wt::WWidget * const parent )
  {
    size_t num = 0;
    for( const Wt::WWidget * const child : parent->children() )
      num += (child->hasStyleClass( "LlmResponseContent" ) ? 1 : 0) + num_texts_shown( child );
    return num;
  }


  double cpu_seconds_since( const clock_t start )
  {
    return static_cast<double>( clock() - start ) / CLOCKS_PER_SEC;
  }
}//namespace


// Arguments cut off by the output-token limit must not be completed, and the tool run with the number or name that was
//  half written; the LLM is told instead.
BOOST_AUTO_TEST_CASE( CutOffToolCallIsNotRun )
{
  ResumeFixture fixture;
  LlmInterface &llm = fixture.llm();
  const auto calls = make_shared<vector<json>>();
  register_recording_tool( llm, "test_record", calls );
  const shared_ptr<LlmInteraction> convo = llm.sendUserMessage( "Add the peaks" );

  for( const string cut : { R"({"energy": 14)", R"({"energy": 1460.8, "source": "K4)", R"({"energies": [661.7, 1460.8])", "" } )
  {
    BOOST_TEST_CONTEXT( "Arguments '" << cut << "'" )
    {
      calls->clear();
      llm.handleJavaScriptResponse( calls_response( { native_call( "test_record", "call_a", R"({"energy": 661.7})" ),
                                                      native_call( "test_record", "call_b", cut ) }, "length" ),
                                    pending_request_id( llm ) );
      BOOST_CHECK_EQUAL( calls->size(), 1 );  //the first call was complete
      BOOST_CHECK( last_result( convo, 0 ).status == LlmToolCall::CallStatus::Success );
      const LlmToolCall &result = last_result( convo, 1 );
      BOOST_CHECK( result.status == LlmToolCall::CallStatus::Error );
      BOOST_CHECK_MESSAGE( SpecUtils::contains( result.content, "cut off" ), result.content );
    }
  }//for( const string cut : ... )

  // A sub-agent is not started with half of its task either.
  llm.handleJavaScriptResponse( calls_response( { native_call( "invoke_ActivityFit", "call_c",
                                    R"({"context": "A Cs137 source.", "task": "Fit the act)" ) }, "length" ),
                                pending_request_id( llm ) );
  BOOST_CHECK( last_result( convo ).status == LlmToolCall::CallStatus::Error );
  BOOST_CHECK( !last_result( convo ).sub_agent_conversation );

  // Some providers do not report the limit; a number the text ends in could be missing digits.
  calls->clear();
  llm.handleJavaScriptResponse( calls_response( { native_call( "test_record", "call_d", R"({"energy": 661.66, "upperEnergy": 12)" ) },
                                                "tool_calls" ), pending_request_id( llm ) );
  BOOST_CHECK( calls->empty() );
  BOOST_CHECK( last_result( convo ).status == LlmToolCall::CallStatus::Error );

  // A model that writes its calls in its text can be cut off too.
  const json in_text = { {"role", "assistant"},
                         {"content", R"(Tool: test_record Arguments: {"roi": {"lower": 650}, "source": "Cs1)"} };
  llm.handleJavaScriptResponse( message_response( in_text, "length" ), pending_request_id( llm ) );
  BOOST_CHECK( calls->empty() );
  BOOST_CHECK( last_result( convo ).status == LlmToolCall::CallStatus::Error );

  // But some models leave off the closing quote or brace, which is still repaired.
  llm.handleJavaScriptResponse( calls_response( { native_call( "test_record", "call_e", R"({"energy": 45.58, "source": "Eu152)" ) },
                                                "tool_calls" ), pending_request_id( llm ) );
  BOOST_REQUIRE_EQUAL( calls->size(), 1 );
  BOOST_CHECK_EQUAL( calls->back().value( "source", "" ), "Eu152" );
}//CutOffToolCallIsNotRun


// Some models give nothing, or null, as the arguments of a tool that has none; the tool, and later requests, get an object.
BOOST_AUTO_TEST_CASE( ToolCallWithoutArguments )
{
  ResumeFixture fixture;
  LlmInterface &llm = fixture.llm();
  const auto calls = make_shared<vector<json>>();
  register_recording_tool( llm, "test_record", calls );
  const shared_ptr<LlmInteraction> convo = llm.sendUserMessage( "What is loaded?" );

  for( const string arguments : { "{}", "", "null" } )
  {
    BOOST_TEST_CONTEXT( "Arguments '" << arguments << "'" )
    {
      calls->clear();
      llm.handleJavaScriptResponse( calls_response( { native_call( "test_record", "call_a", arguments ) }, "tool_calls" ),
                                    pending_request_id( llm ) );
      BOOST_REQUIRE_EQUAL( calls->size(), 1 );
      BOOST_CHECK_EQUAL( calls->back(), json::object() );

      const json request = json::parse( convo->responses.back()->rawContent() );
      for( const json &message : request["messages"] )
      {
        if( message.contains( "tool_calls" ) )
          BOOST_CHECK_EQUAL( message["tool_calls"][0]["function"]["arguments"], "{}" );
      }
    }
  }//for( const string arguments : ... )
}//ToolCallWithoutArguments


// What the LLM says along with its tool calls is part of the conversation it is sent afterwards.
BOOST_AUTO_TEST_CASE( TextAlongWithToolCallIsKept )
{
  ResumeFixture fixture;
  LlmInterface &llm = fixture.llm();
  register_recording_tool( llm, "test_record", make_shared<vector<json>>() );
  const shared_ptr<LlmInteraction> convo = llm.sendUserMessage( "Identify it" );
  const LlmInteractionDisplay * const display
            = fixture.m_app->root()->addNew<LlmInteractionDisplay>( convo, llm.weak_from_this() );

  const auto sent_text = [&]() -> json {
    // The request that was sent with the results of the tools
    const json request = json::parse( convo->responses.back()->rawContent() );
    for( const json &message : request["messages"] )
    {
      if( message.contains( "tool_calls" ) && (message["tool_calls"][0]["id"] == last_result( convo ).invocationId) )
        return message["content"];
    }
    return "tool call not found";
  };

  llm.handleJavaScriptResponse( calls_response( { native_call( "test_record", "call_a", "{}" ) }, "tool_calls",
                                                "Cs137 is confirmed; checking K40.\n" ), pending_request_id( llm ) );
  BOOST_CHECK_EQUAL( sent_text(), json( "Cs137 is confirmed; checking K40." ) );
  BOOST_CHECK_EQUAL( num_texts_shown( display ), 1 );

  // Also of a model that writes its calls in its text; the call itself is not repeated.
  const json in_text = { {"role", "assistant"},
                         {"content", "K40 is there too.\n<tool_call>{\"name\": \"test_record\", \"arguments\": {}}</tool_call>"} };
  llm.handleJavaScriptResponse( message_response( in_text, "stop" ), pending_request_id( llm ) );
  BOOST_CHECK_EQUAL( sent_text(), json( "K40 is there too." ) );

  // With no text, it is null, as some providers need.
  llm.handleJavaScriptResponse( calls_response( { native_call( "test_record", "call_c", "{}" ) }, "tool_calls", "\n" ),
                                pending_request_id( llm ) );
  BOOST_CHECK( sent_text().is_null() );
  BOOST_CHECK_EQUAL( num_texts_shown( display ), 2 );
}//TextAlongWithToolCallIsKept


// An answer that has JSON in it is only taken for a tool call if it names a tool.
BOOST_AUTO_TEST_CASE( JsonInAnswerIsNotAToolCall )
{
  ResumeFixture fixture;
  LlmInterface &llm = fixture.llm();
  const auto calls = make_shared<vector<json>>();
  register_recording_tool( llm, "test_record", calls );

  for( const string answer : {
    "Here you go:\n```json\n[{\"name\":\"Cs137\",\"energy\":661.7},{\"name\":\"K40\",\"energy\":1460.8}]\n```",
    "Here you go:\n```json\n{\"tool\":\"Detective-X\",\"parameters\":{\"efficiency\":0.5}}\n```",
    "My tools:\n```json\n[{\"name\":\"test_record\",\"description\":\"Notes things.\",\"parameters\":{\"type\":\"object\"}}]\n```",
    "```json\n{\"type\":\"function\",\"function\":{\"name\":\"test_record\",\"description\":\"Notes things.\"}}\n```" } )
  {
    BOOST_TEST_CONTEXT( answer )
    {
      const shared_ptr<LlmInteraction> convo = llm.sendUserMessage( "Give it to me as JSON" );
      llm.handleJavaScriptResponse( final_response( answer ), pending_request_id( llm ) );
      BOOST_CHECK_EQUAL( final_answer( convo ), answer );
      BOOST_CHECK( convo->finishTime.has_value() );
      BOOST_CHECK( calls->empty() );
      llm.cancelAll();
    }
  }//for( const string answer : ... )

  // Calls in blocks of their own are all made, also when there is other JSON.
  const shared_ptr<LlmInteraction> convo = llm.sendUserMessage( "Note the energies" );
  llm.handleJavaScriptResponse( final_response(
    "The lines:\n```json\n[{\"name\":\"Cs137\",\"energy\":661.7}]\n```\nNoting them:\n"
    "```json\n{\"name\":\"test_record\",\"arguments\":{\"energy\":661.7}}\n```\nand\n"
    "```\n{\"tool\":\"TEST_RECORD\",\"params\":{\"energy\":1460.8}}\n```\n" ), pending_request_id( llm ) );
  BOOST_REQUIRE_EQUAL( calls->size(), 2 );
  BOOST_CHECK_EQUAL( (*calls)[0].value( "energy", 0.0 ), 661.7 );
  BOOST_CHECK_EQUAL( (*calls)[1].value( "energy", 0.0 ), 1460.8 );
}//JsonInAnswerIsNotAToolCall


// Calls in a code block that are not quite as they should be, but for which it is clear what is meant.
BOOST_AUTO_TEST_CASE( ToolCallsInCodeBlocks )
{
  ResumeFixture fixture;
  LlmInterface &llm = fixture.llm();
  const auto calls = make_shared<vector<json>>();
  register_recording_tool( llm, "test_record", calls );

  const string args = "\"arguments\": {\"energy\": 661.7}}";
  const string call = "{\"name\": \"test_record\", " + args;
  for( const string &text : vector<string>{
    // Something added to the name, as GPT-OSS does
    "```json\n{\"name\": \"test_record<|channel|>commentary\", " + args + "\n```",
    "```json\n{\"name\": \" test_record \", " + args + "\n```",
    // A description of the call, and not of the tool
    "```json\n{\"name\": \"test_record\", \"description\": \"Note it\", " + args + "\n```",
    "```json\n{\"tool\": \"test_record\", \"description\": \"Note it\", \"params\": {\"energy\": 661.7}}\n```",
    "```json\n{\"type\": \"function\", \"function\": {\"name\": \"test_record\", \"description\": \"Note it\", " + args + "}\n```",
    // A ``` without a partner
    "Use ``` for code.\n```json\n" + call + "\n```",
    "```json\n[{\"name\": \"Cs137\"}]\n```\nUse ``` for code.\n```json\n" + call + "\n```\nDone." } )
  {
    BOOST_TEST_CONTEXT( text )
    {
      calls->clear();
      llm.sendUserMessage( "Note the energy" );
      llm.handleJavaScriptResponse( final_response( text ), pending_request_id( llm ) );
      BOOST_CHECK_EQUAL( calls->size(), 1 );
      BOOST_CHECK_EQUAL( calls->empty() ? 0.0 : calls->front().value( "energy", 0.0 ), 661.7 );
      llm.cancelAll();
    }
  }//for( const string &text : ... )

  // Each call is made once, also when one of the blocks was not closed, or one of the names has something added.
  for( const string &text : vector<string>{
    "```json\n" + call + "\n```\nand\n```json\n{\"name\": \"test_record<|channel|>commentary\", " + args + "\n```",
    "```json\n" + call + "\n```json\n" + call + "\n```" } )
  {
    BOOST_TEST_CONTEXT( text )
    {
      calls->clear();
      llm.sendUserMessage( "Note the energies" );
      llm.handleJavaScriptResponse( final_response( text ), pending_request_id( llm ) );
      BOOST_CHECK_EQUAL( calls->size(), 2 );
      llm.cancelAll();
    }
  }//for( const string &text : ... )
}//ToolCallsInCodeBlocks


// The end of a code block is not a ``` that is within the text of an argument; half of the call must not be made.
BOOST_AUTO_TEST_CASE( ToolCallWithFenceInArgument )
{
  ResumeFixture fixture;
  LlmInterface &llm = fixture.llm();
  const auto calls = make_shared<vector<json>>();
  register_recording_tool( llm, "test_record", calls );

  const json args{ {"note", "put it in ``` marks"}, {"zenergy", 661.7} };  //the keys are written in alphabetical order
  const json two_fences{ {"note", "```\nx = 5\n```"}, {"zenergy", 661.7} };
  for( const json &arguments : { args, two_fences } )
  {
    const string call = "{\"name\": \"test_record\", \"arguments\": " + arguments.dump() + "}";
    const string unclosed = call.substr( 0, call.size() - 1 ), unclosed_args = arguments.dump().substr( 0, arguments.dump().size() - 1 );
    for( const string &text : { "```json " + call + " ```", "Noting it:\n```json\n" + call + "\n```\nDone.",
                                "```json\n" + unclosed + "\n```", "Noting it:\n```json\n" + unclosed + "\n```\nDone." } )
    {
      BOOST_TEST_CONTEXT( text )
      {
        calls->clear();
        llm.sendUserMessage( "Note the energy" );
        llm.handleJavaScriptResponse( final_response( text ), pending_request_id( llm ) );
        BOOST_CHECK_EQUAL( calls->size(), 1 );
        BOOST_CHECK_EQUAL( calls->empty() ? json() : calls->front(), arguments );
        llm.cancelAll();
      }
    }//for( const string &text : ... )

    // The same if the model puts the arguments of a tool call of its own in a code block.
    for( const string &text : { arguments.dump(), unclosed_args } )
    {
      BOOST_TEST_CONTEXT( text )
      {
        calls->clear();
        llm.sendUserMessage( "Note the energy" );
        llm.handleJavaScriptResponse( calls_response( { native_call( "test_record", "call_a", "```json\n" + text + "\n```" ) },
                                                      "tool_calls" ), pending_request_id( llm ) );
        BOOST_CHECK_EQUAL( calls->size(), 1 );
        BOOST_CHECK_EQUAL( calls->empty() ? json() : calls->front(), arguments );
        llm.cancelAll();
      }
    }//for( const string &text : ... )
  }//for( const json &arguments : { args, two_fences } )

  // If the reply is cut off after the ``` in the text, the call is not made with the part ahead of it.
  calls->clear();
  const shared_ptr<LlmInteraction> convo = llm.sendUserMessage( "Note the energy" );
  const json cut_off{ {"role", "assistant"},
                      {"content", "```json\n{\"name\": \"test_record\", \"arguments\": {\"note\": \"put it in ``` marks, and"} };
  llm.handleJavaScriptResponse( message_response( cut_off, "length" ), pending_request_id( llm ) );
  BOOST_CHECK( calls->empty() );
  BOOST_CHECK_MESSAGE( SpecUtils::contains( last_result( convo ).content, "cut off" ), last_result( convo ).content );
}//ToolCallWithFenceInArgument


// If the JSON of a call in a code block is not complete, a ``` in one of its texts can be taken for the end of the block.  The call must
//  not be run with only the start of that text: either with all of it, or not at all, as if the block has no end.
BOOST_AUTO_TEST_CASE( FencedToolCallWithTextLeftOpen )
{
  ResumeFixture fixture;
  LlmInterface &llm = fixture.llm();
  const auto calls = make_shared<vector<json>>();
  register_recording_tool( llm, "test_record", calls );

  vector<string> replies;
  for( const string note : { "put it in ``` marks", "see {a} ``` marks", "range [1] ``` marks" } )
  {
    const string start = "```json\n{\"name\": \"test_record\", \"arguments\": {\"note\": \"" + note;
    replies.push_back( start + "\", \"zenergy\": 661.7}" );        // last bracket, and end of the block, left off
    replies.push_back( start + "\", \"zenergy\": 661.7}\n" );
    replies.push_back( start + ", \"zenergy\": 661.7}}\n```" );    // closing quote left off
    replies.push_back( start + "}}\n```\nDone." );
  }
  replies.push_back( "```json {\"name\": \"test_record\", \"arguments\": {\"note\": \"put it in ``` marks\", \"zenergy\": 661.7}" );
  replies.push_back( "```json\n{\"name\": \"test_record\", \"arguments\": {\"note\": \"{a}\n```\nmarks\", \"zenergy\": 661.7}" );

  for( const string &text : replies )
  {
    BOOST_TEST_CONTEXT( text )
    {
      calls->clear();
      const shared_ptr<LlmInteraction> convo = llm.sendUserMessage( "Note the energy" );
      llm.handleJavaScriptResponse( final_response( text ), pending_request_id( llm ) );
      const string note = calls->empty() ? string() : calls->front().value( "note", string() );
      BOOST_CHECK_MESSAGE( calls->empty() || SpecUtils::contains( note, "marks" ), "The tool was run with " << json( *calls ).dump() );
      if( calls->empty() && llm.isConversationActive( convo ) )  //the model was told that the call was not made
        BOOST_CHECK( last_result( convo ).status == LlmToolCall::CallStatus::Error );
      llm.cancelAll();
    }
  }//for( const string &text : replies )

  // The same if the model puts the arguments of a tool call of its own in a code block.
  for( const string note : { "put it in ``` marks", "see {a} ``` marks" } )
  {
    calls->clear();
    const shared_ptr<LlmInteraction> convo = llm.sendUserMessage( "Note the energy" );
    llm.handleJavaScriptResponse( calls_response( { native_call( "test_record", "call_a",
                                    "```json\n{\"note\": \"" + note + ", \"zenergy\": 661.7}\n```" ) }, "tool_calls" ), pending_request_id( llm ) );
    BOOST_CHECK_MESSAGE( calls->empty(), "The tool was run with " << json( *calls ).dump() );
    BOOST_CHECK( last_result( convo ).status == LlmToolCall::CallStatus::Error );
    llm.cancelAll();
  }//for( const string note : ... )

  // If the closing quote was left off, but there is no ``` in the text, the call is run, also if there is something after it.
  const string quote_off = "```json\n{\"name\": \"test_record\", \"arguments\": {\"note\": \"put it in marks}}\n```";
  for( const string &text : { quote_off, quote_off + "\nDone.", quote_off + "\nand\n```json\n{\"name\": \"test_record\", \"arguments\": {}}\n```" } )
  {
    BOOST_TEST_CONTEXT( text )
    {
      calls->clear();
      llm.sendUserMessage( "Note the energy" );
      llm.handleJavaScriptResponse( final_response( text ), pending_request_id( llm ) );
      BOOST_REQUIRE( !calls->empty() );
      BOOST_CHECK( SpecUtils::contains( calls->front().value( "note", string() ), "marks" ) );
      llm.cancelAll();
    }
  }//for( const string &text : ... )
}//FencedToolCallWithTextLeftOpen


// A closing tag that is in the text of an argument does not end the call.
BOOST_AUTO_TEST_CASE( ToolCallWithClosingTagInArgument )
{
  ResumeFixture fixture;
  LlmInterface &llm = fixture.llm();
  const auto calls = make_shared<vector<json>>();
  register_recording_tool( llm, "test_record", calls );

  const vector<pair<string,string>> tags{ { "<tool_call>", "</tool_call>" }, { "[TOOL_REQUEST]", "[END_TOOL_REQUEST]" },
                                          { "[TOOL_REQUEST]", "[/TOOL_REQUEST]" } };
  for( const pair<string,string> &tag : tags )
  {
    const json arguments{ {"note", "end with " + tag.second + " please"}, {"zenergy", 661.7} };
    const string call = tag.first + "{\"name\": \"test_record\", \"arguments\": " + arguments.dump() + "}" + tag.second;
    const string named = tag.first + "test_record " + arguments.dump() + tag.second;
    for( const string &text : { call, named, call + "\n" + named + " Done." } )
    {
      BOOST_TEST_CONTEXT( text )
      {
        calls->clear();
        llm.sendUserMessage( "Note the energy" );
        llm.handleJavaScriptResponse( final_response( text ), pending_request_id( llm ) );
        BOOST_CHECK_EQUAL( calls->size(), (text.size() > call.size()) ? 2 : 1 );
        for( const json &made : *calls )
          BOOST_CHECK_EQUAL( made, arguments );
        llm.cancelAll();
      }
    }//for( const string &text : ... )
  }//for( const pair<string,string> &tag : tags )
}//ToolCallWithClosingTagInArgument


// The result of a call that runs in the background is put in the conversation by the id of the call, so each call has to
//  have its own.
BOOST_AUTO_TEST_CASE( ToolCallsHaveTheirOwnIds )
{
  ResumeFixture fixture;
  LlmInterface &llm = fixture.llm();
  const auto calls = make_shared<vector<json>>();
  register_recording_tool( llm, "test_record", calls );
  const shared_ptr<LlmInteraction> convo = llm.sendUserMessage( "Add the peaks" );

  const string one = "{\"name\":\"test_record\",\"arguments\":{\"energy\":661.7}}";
  llm.handleJavaScriptResponse( final_response( "```json\n[" + one + "," + one + "]\n```" ), pending_request_id( llm ) );
  for( const string id : { "", "", "call_0", "call_0" } )  //as from some local servers
  {
    llm.handleJavaScriptResponse( calls_response( { native_call( "test_record", id, "{}" ),
                                                    native_call( "test_record", id, "{}" ) }, "tool_calls" ),
                                  pending_request_id( llm ) );
  }
  BOOST_CHECK_EQUAL( calls->size(), 10 );

  vector<string> requested, answered;
  for( const shared_ptr<LlmInteractionTurn> &turn : convo->responses )
  {
    if( const LlmToolRequest * const request = dynamic_cast<const LlmToolRequest *>( turn.get() ) )
    {
      for( const LlmToolCall &call : request->toolCalls() )
        requested.push_back( call.invocationId );
    }else if( const LlmToolResults * const results = dynamic_cast<const LlmToolResults *>( turn.get() ) )
    {
      for( const LlmToolCall &call : results->toolCalls() )
        answered.push_back( call.invocationId );
    }
  }//for( loop over turns )

  BOOST_CHECK_EQUAL( requested.size(), 10 );
  BOOST_CHECK( requested == answered );
  BOOST_CHECK( std::count( begin(requested), end(requested), string() ) == 0 );
  BOOST_CHECK( std::count( begin(requested), end(requested), string("call_0") ) == 1 );  //an id that is fine is kept
  std::sort( begin(requested), end(requested) );
  BOOST_CHECK( std::unique( begin(requested), end(requested) ) == end(requested) );
}//ToolCallsHaveTheirOwnIds


// The ways that models without tool calls of their own write them in their text.
BOOST_AUTO_TEST_CASE( ToolCallsInText )
{
  ResumeFixture fixture;
  LlmInterface &llm = fixture.llm();
  const auto calls = make_shared<vector<json>>();
  register_recording_tool( llm, "test_record", calls );
  shared_ptr<LlmInteraction> convo = llm.sendUserMessage( "Set the ROIs" );

  const json flat = json::parse( R"({"energy": 661.7, "source": "Cs137"})" );
  const json nested = json::parse( R"({"action": "add", "rois": [{"lower": 180, "upper": 190}, {"lower": 200, "upper": 210}],
                                       "note": "a } or ) or < in \"text\"", "replace": true})" );
  for( const json &args : { flat, nested } )
  {
    const string a = args.dump();
    const string named = "{\"name\": \"test_record\", \"arguments\": " + a + "}";
    const string as_text = "{\"name\": \"test_record\", \"arguments\": " + json( a ).dump() + "}";
    for( const string &text : { "[TOOL_REQUEST] " + named + " [END_TOOL_REQUEST]",
                                "[TOOL_REQUEST]\ntest_record " + a + "\n[/TOOL_REQUEST]",
                                "<tool_call name=\"test_record\">" + a + "</tool_call>",
                                "<tool_call>\n" + named + "\n</tool_call>",
                                "<tool_call>" + as_text + "</tool_call>",
                                "<tool_call>{\"type\": \"function\", \"function\": " + named + "}</tool_call>",
                                "<tool_call>test_record(" + a + ")</tool_call>",
                                "<tool_call>" + named.substr( 0, named.size() - 1 ) + "</tool_call>",  //brace left off
                                "Tool: test_record Arguments: " + a,
                                "I will do that.\nTool: test_record\nArguments: " + a + "\nDone.",
                                "I will call test_record(" + a + ") to do that.",
                                "TEST_RECORD ( " + a + " )",
                                "test_record" + a,
                                "  test_record " + a + "\n" } )
    {
      BOOST_TEST_CONTEXT( text )
      {
        calls->clear();
        llm.handleJavaScriptResponse( final_response( text ), pending_request_id( llm ) );
        BOOST_CHECK_EQUAL( calls->size(), 1 );
        BOOST_CHECK_EQUAL( calls->empty() ? json() : calls->front(), args );
        const LlmToolResults * const results = dynamic_cast<const LlmToolResults *>( convo->responses.back().get() );
        BOOST_CHECK( results && (results->toolCalls().size() == 1) );
        if( !results )  // it was taken for the final answer
          convo = llm.sendUserMessage( "Set the ROIs" );
      }
    }//for( const string &text : ... )
  }//for( const json &args : { flat, nested } )

  // If the arguments are JavaScript, and not JSON, the model is told so, and can make the call again.
  for( const string &text : { "test_record({\"code\": `const x = 1;`})", "test_record({'note': 'use `x` here'})" } )
  {
    BOOST_TEST_CONTEXT( text )
    {
      calls->clear();
      llm.handleJavaScriptResponse( final_response( text ), pending_request_id( llm ) );
      BOOST_CHECK( calls->empty() );
      BOOST_REQUIRE( llm.isConversationActive( convo ) );
      BOOST_CHECK_EQUAL( last_result( convo ).toolName, "test_record" );
      BOOST_CHECK( last_result( convo ).status == LlmToolCall::CallStatus::Error );
    }
  }//for( const string &text : ... )
}//ToolCallsInText


// Neither the length of a word, nor the amount of thinking, may make a reply slow to read - or, on Linux, crash.
BOOST_AUTO_TEST_CASE( LongRepliesAreReadQuickly )
{
  ResumeFixture fixture;
  LlmInterface &llm = fixture.llm();

  // The time is for a slow computer; before, the first of these took over 5 seconds on a fast one.
  const string word( 10000, '0' ), spaces = "a" + string( 10000, ' ' ) + "b";
  for( const string &answer : { word, spaces, "test_record{" + word } )
  {
    const shared_ptr<LlmInteraction> convo = llm.sendUserMessage( "Question" );
    const clock_t start = clock();
    llm.handleJavaScriptResponse( final_response( answer ), pending_request_id( llm ) );
    BOOST_CHECK_LT( cpu_seconds_since( start ), 1.5 );
    BOOST_CHECK( final_answer( convo ) == answer );
  }

  string thinking;
  while( thinking.size() < 300*1024 )
    thinking += "The 661.7 keV peak could be Cs137 <or not>.\n";
  const shared_ptr<LlmInteraction> convo = llm.sendUserMessage( "Question" );
  const clock_t start = clock();
  llm.handleJavaScriptResponse( final_response( "<think>" + thinking + "</think>\n\nCs137." ), pending_request_id( llm ) );
  BOOST_CHECK_LT( cpu_seconds_since( start ), 1.5 );
  BOOST_CHECK_EQUAL( final_answer( convo ), "Cs137." );
  BOOST_CHECK( convo->responses.back()->thinkingContent() == thinking );
}//LongRepliesAreReadQuickly


BOOST_AUTO_TEST_CASE( ThinkingInText )
{
  ResumeFixture fixture;
  LlmInterface &llm = fixture.llm();

  struct Example{ string reply, answer, thinking; };
  const vector<Example> examples{
    { "Cs137.", "Cs137.", "" },
    { "<think>Hmm.</think>Cs137.", "Cs137.", "Hmm." },
    { "<THINK type=\"a\">Hmm.</Think>\n\n Cs137.\n", "Cs137.", "Hmm." },
    { "<think>A</think>It is\n\n<think>B</think>\n\nCs137.", "It is\n\nCs137.", "A\nB" },
    { "Hmm.</think>\nCs137.", "Cs137.", "Hmm." },
    { "<think>A</think>B</think>Cs137.", "Cs137.", "A\nB" },
    { "<think>A<think>B</think>C</think>Cs137.", "Cs137.", "A<think>B\nC" },
    { "Energies < 100 and > 50, <think", "Energies < 100 and > 50, <think", "" },
    { "<think>not closed", "<think>not closed", "" }
  };
  for( const Example &example : examples )
  {
    BOOST_TEST_CONTEXT( example.reply )
    {
      const shared_ptr<LlmInteraction> convo = llm.sendUserMessage( "Question" );
      llm.handleJavaScriptResponse( final_response( example.reply ), pending_request_id( llm ) );
      BOOST_CHECK_EQUAL( final_answer( convo ), example.answer );
      BOOST_CHECK_EQUAL( convo->responses.back()->thinkingContent(), example.thinking );
    }
  }//for( const Example &example : examples )
}//ThinkingInText


/* Replies that ended early, or have no text. */
namespace
{
  /** All the text shown within `parent`, without digits (e.g., of times and token counts). */
  string text_shown( const Wt::WWidget * const parent )
  {
    string text;
    for( const Wt::WWidget * const child : parent->children() )
    {
      if( const Wt::WText * const widget = dynamic_cast<const Wt::WText *>( child ) )
        text += widget->isHidden() ? string() : (widget->text().toUTF8() + "\n");
      text += text_shown( child );
    }
    text.erase( std::remove_if( begin(text), end(text), []( const char c ){ return (c >= '0') && (c <= '9'); } ), end(text) );
    return text;
  }


  /** Uses `endpoint` (whose path gives the format of the messages) for the assistant, until this goes away. */
  struct EndpointConfig
  {
    explicit EndpointConfig( const string &endpoint )
    {
      set_data_dir();
      LlmConfig config = *InterSpecServer::llm_config();
      BOOST_REQUIRE( !config.llmApi.providers.empty() );
      for( LlmConfig::LlmApi::ApiProvider &provider : config.llmApi.providers )
        provider.apiEndpoint = endpoint;
      InterSpecServer::set_llm_config( make_shared<const LlmConfig>( std::move(config) ) );
    }

    ~EndpointConfig()
    {
      InterSpecServer::set_llm_config( nullptr );  // so it is read again
    }
  };//struct EndpointConfig
}//namespace


// If the provider ended the answer at its length limit, the user is told that it is not all of it.
BOOST_AUTO_TEST_CASE( CutOffAnswerIsNoted )
{
  ResumeFixture fixture;
  LlmInterface &llm = fixture.llm();

  const auto shown_for = [&]( const string &finish_reason ) -> string {
    const shared_ptr<LlmInteraction> convo = llm.sendUserMessage( "Which sources are there?" );
    const LlmInteractionDisplay * const display
            = fixture.m_app->root()->addNew<LlmInteractionDisplay>( convo, llm.weak_from_this() );
    const json message = { {"role", "assistant"}, {"content", "The sources are Cs137, and"} };
    llm.handleJavaScriptResponse( message_response( message, finish_reason ), pending_request_id( llm ) );
    BOOST_CHECK( !llm.hasActiveRequests() );
    return text_shown( display );
  };

  const string complete = shown_for( "stop" ), cut_off = shown_for( "length" );
  BOOST_CHECK_MESSAGE( SpecUtils::contains( complete, "The sources are Cs, and" ), complete );
  BOOST_CHECK_EQUAL( complete, shown_for( "stop" ) );  // otherwise the next check means nothing
  BOOST_CHECK_MESSAGE( cut_off != complete, "Nothing tells that the answer was cut off: " + cut_off );
}//CutOffAnswerIsNoted


// A reply that only has thinking is not an answer, whether or not the provider gives the text of the thinking.
BOOST_AUTO_TEST_CASE( OnlyThinkingIsNotAnAnswer )
{
  const auto check = []( const string &endpoint, const json &reply ){
    BOOST_TEST_CONTEXT( reply )
    {
      const EndpointConfig config( endpoint );
      ResumeFixture fixture;
      LlmInterface &llm = fixture.llm();
      BOOST_REQUIRE_EQUAL( llm.config()->llmApi.apiEndpoint(), endpoint );
      const shared_ptr<LlmInteraction> convo = llm.sendUserMessage( "Which sources are there?" );
      llm.handleJavaScriptResponse( reply.dump(), pending_request_id( llm ) );
      BOOST_CHECK_MESSAGE( llm.isConversationActive( convo ) || last_error( convo ), "The turn ended with an empty answer" );
      llm.cancelAll();
    }
  };

  for( const string text : { "Hmm.", "" } )
  {
    for( const string stop : { "end_turn", "max_tokens" } )
    {
      const json thinking{ {"type", "thinking"}, {"thinking", text}, {"signature", "x"} };
      check( "http://localhost:1/v1/messages",
             json{ {"model", "claude-opus-5"}, {"stop_reason", stop}, {"content", json::array( { thinking } )} } );
    }

    // By default (as we do not ask for one) there is no summary of the reasoning.
    const json summary = text.empty() ? json::array() : json::array( { json{ {"type", "summary_text"}, {"text", text} } } );
    check( "http://localhost:1/v1/responses",
           json{ {"status", "incomplete"}, {"output", json::array( { json{ {"type", "reasoning"}, {"id", "rs_1"}, {"summary", summary} } } )} } );

    // Reasoning that is only given encrypted, as through OpenRouter
    json message{ {"role", "assistant"}, {"content", nullptr} };
    if( text.empty() )
      message["reasoning_details"] = json::array( { json{ {"type", "reasoning.encrypted"}, {"data", "abc"} } } );
    else
      message["reasoning"] = text;
    check( "http://localhost:1/v1/chat/completions", json::parse( message_response( message, "stop" ) ) );
  }//for( const string text : { "Hmm.", "" } )

  // If the model still gives no answer after it was asked to a few times, the user is told; and can then have it try again.
  ResumeFixture fixture;
  LlmInterface &llm = fixture.llm();
  const shared_ptr<LlmInteraction> convo = llm.sendUserMessage( "Which sources are there?" );
  const json message{ {"role", "assistant"}, {"content", ""}, {"reasoning_details", json::array( { json{ {"type", "reasoning.encrypted"} } } )} };
  size_t num_replies = 0;
  for( ; llm.isConversationActive( convo ) && (num_replies < 20); ++num_replies )
    llm.handleJavaScriptResponse( message_response( message, "length" ), pending_request_id( llm ) );
  BOOST_CHECK_EQUAL( num_replies, 5 );
  const LlmInteractionError * const error = last_error( convo );
  BOOST_REQUIRE( error );
  BOOST_CHECK_MESSAGE( SpecUtils::contains( error->errorMessage(), "Max tokens" ), error->errorMessage() );
  BOOST_CHECK( convo->finishTime.has_value() );
  BOOST_CHECK_EQUAL( llm.buildMessagesArray( convo )["messages"].back()["role"], "user" );
}//OnlyThinkingIsNotAnAnswer


// A reply that is not a JSON object, or that ended at the length limit before there was any text, is not shown as an empty answer.
BOOST_AUTO_TEST_CASE( ReplyWithoutAnswerIsAnError )
{
  for( const string endpoint : { "http://localhost:1/v1/chat/completions", "http://localhost:1/v1/messages", "http://localhost:1/v1/responses" } )
  {
    for( const string &reply : { string( "\"hi\"" ), string( "[1, 2]" ) } )
    {
      BOOST_TEST_CONTEXT( endpoint << ": " << reply )
      {
        const EndpointConfig config( endpoint );
        ResumeFixture fixture;
        LlmInterface &llm = fixture.llm();
        const shared_ptr<LlmInteraction> convo = llm.sendUserMessage( "Which sources are there?" );
        llm.handleJavaScriptResponse( reply, pending_request_id( llm ) );
        BOOST_CHECK( !llm.hasActiveRequests() );
        BOOST_CHECK( last_error( convo ) );
        llm.cancelAll();
      }
    }//for( loop over replies )
  }//for( loop over endpoints )

  // At the limit on the length of a reply the model is first asked a few times to go on; the messages all need content for this.
  // At the limit of the context, or for a reason not known, there is no use in that.
  struct Example{ string endpoint; json reply; size_t num_replies; };
  const auto incomplete = []( const string &reason ) -> json {
    return json{ {"status", "incomplete"}, {"incomplete_details", { {"reason", reason} }}, {"output", json::array()} };
  };
  const json no_text{ {"role", "assistant"}, {"content", ""} };
  const vector<Example> examples{
    { "http://localhost:1/v1/chat/completions", json::parse( message_response( no_text, "length" ) ), 5 },
    { "http://localhost:1/v1/chat/completions", json::parse( message_response( no_text, "model_length" ) ), 1 },
    { "http://localhost:1/v1/messages", json{ {"stop_reason", "max_tokens"}, {"content", json::array()} }, 5 },
    { "http://localhost:1/v1/responses", incomplete( "max_output_tokens" ), 5 },
    { "http://localhost:1/v1/responses", incomplete( "something_new" ), 1 }
  };
  for( const Example &example : examples )
  {
    BOOST_TEST_CONTEXT( example.endpoint << ": " << example.reply )
    {
      const EndpointConfig config( example.endpoint );
      ResumeFixture fixture;
      LlmInterface &llm = fixture.llm();
      const shared_ptr<LlmInteraction> convo = llm.sendUserMessage( "Which sources are there?" );
      size_t num_replies = 0;
      for( ; llm.isConversationActive( convo ) && (num_replies < 20); ++num_replies )
      {
        if( SpecUtils::contains( example.endpoint, "chat" ) )
        {
          for( const json &message : llm.buildMessagesArray( convo )["messages"] )
            BOOST_CHECK_MESSAGE( !message["content"].empty() && (message["content"] != ""), message.dump() );
        }
        llm.handleJavaScriptResponse( example.reply.dump(), pending_request_id( llm ) );
      }
      BOOST_CHECK_EQUAL( num_replies, example.num_replies );
      const LlmInteractionError * const error = last_error( convo );
      BOOST_REQUIRE( error );
      BOOST_CHECK_MESSAGE( SpecUtils::contains( error->errorMessage(), "ended before there was any answer" ), error->errorMessage() );
    }
  }//for( const Example &example : examples )
}//ReplyWithoutAnswerIsAnError


// If the model or its provider refuses to answer, the user is not just shown an empty answer.
BOOST_AUTO_TEST_CASE( RefusalIsNoted )
{
  const auto check = []( const string &endpoint, const json &reply, const string &shown_text ){
    BOOST_TEST_CONTEXT( reply )
    {
      const EndpointConfig config( endpoint );
      ResumeFixture fixture;
      LlmInterface &llm = fixture.llm();
      const shared_ptr<LlmInteraction> convo = llm.sendUserMessage( "Question" );
      const LlmInteractionDisplay * const display
              = fixture.m_app->root()->addNew<LlmInteractionDisplay>( convo, llm.weak_from_this() );
      llm.handleJavaScriptResponse( reply.dump(), pending_request_id( llm ) );
      const string shown = text_shown( display );
      BOOST_CHECK_MESSAGE( last_error( convo ) || !final_answer( convo ).empty(), "Only an empty answer: " + shown );
      BOOST_CHECK_MESSAGE( SpecUtils::icontains( shown, shown_text ), shown );
      llm.cancelAll();
    }
  };

  const json message{ {"role", "assistant"}, {"content", nullptr}, {"refusal", "I can not help with that."} };
  check( "http://localhost:1/v1/chat/completions", json::parse( message_response( message, "stop" ) ), "I can not help with that." );
  check( "http://localhost:1/v1/responses",
         json::parse( R"({"status":"completed","output":[{"type":"message","content":[{"type":"refusal","refusal":"I can not help with that."}]}]})" ),
         "I can not help with that." );
  check( "http://localhost:1/v1/messages", json::parse( R"({"stop_reason":"refusal","content":[]})" ), "refus" );
}//RefusalIsNoted


// The user is told the reason the provider gave for an error.
BOOST_AUTO_TEST_CASE( ProviderErrorsAreShown )
{
  ResumeFixture fixture;
  LlmInterface &llm = fixture.llm();

  struct Example{ string reply; vector<string> shown; };
  const vector<Example> examples{
    { R"({"error": {"code": 401, "message": "User not found."}})", { "401 (Unauthorized)", "User not found." } },
    { R"([{"error": {"code": "401", "message": "Bad token."}}])", { "401 (Unauthorized)", "Bad token." } },
    { R"({"error": {"code": 401, "status": "UNAUTHENTICATED"}})", { "401 (Unauthorized)", "UNAUTHENTICATED" } },
    { R"({"error": {"code": 500, "type": "http_error", "message": "Overloaded"}})", { "Overloaded" } },
    { R"({"error": "No such model"})", { "No such model" } },
    { R"({"choices": [{"error": {"code": 502, "type": "upstream", "message": "Provider returned error"}}]})", { "Provider returned error" } },
    { R"({"error": null, "choices": [{"error": {"code": 401, "message": "Bad key"}}]})", { "401 (Unauthorized)", "Bad key" } }
  };
  for( const Example &example : examples )
  {
    BOOST_TEST_CONTEXT( example.reply )
    {
      const shared_ptr<LlmInteraction> convo = llm.sendUserMessage( "Question" );
      llm.handleJavaScriptResponse( example.reply, pending_request_id( llm ) );
      BOOST_CHECK( !llm.hasActiveRequests() );
      const LlmInteractionError * const error = last_error( convo );
      BOOST_REQUIRE( error );
      for( const string &text : example.shown )
        BOOST_CHECK_MESSAGE( SpecUtils::contains( error->errorMessage(), text.c_str() ), error->errorMessage() );
      BOOST_CHECK( !SpecUtils::contains( error->errorMessage(), "json.exception" ) );
      const bool has_type = SpecUtils::contains( example.reply, "\"type\"" ) || SpecUtils::contains( example.reply, "401" );
      BOOST_CHECK( error->errorType() == (has_type ? LlmInteractionError::ErrorType::LlmApi
                                                   : LlmInteractionError::ErrorType::Unknown) );
    }
  }//for( const Example &example : examples )
}//ProviderErrorsAreShown


// When summarizing the history fails, the message that was waiting on it is sent anyway.
BOOST_AUTO_TEST_CASE( FailedCompactionSendsTheWaitingMessage )
{
  for( const string reply : { R"({"error": {"code": 401, "message": "Expired token"}})",
                              "<html><body>The gateway says hello</body></html>",
                              R"({"error": {"code": 500, "message": "Overloaded"}})" } )
  {
    BOOST_TEST_CONTEXT( reply )
    {
      ResumeFixture fixture;
      LlmInterface &llm = fixture.llm();
      fill_context( llm );

      const shared_ptr<LlmInteraction> convo = llm.sendUserMessage( "The real question" );
      BOOST_REQUIRE( convo );
      const int compaction = pending_request_id( llm );
      BOOST_REQUIRE( convo->responses.front()->rawContent().empty() );  //not sent yet
      llm.handleJavaScriptResponse( reply, compaction );

      const int request = pending_request_id( llm );
      BOOST_CHECK_NE( request, compaction );
      llm.handleJavaScriptResponse( final_response( "The answer" ), request );
      BOOST_CHECK_EQUAL( final_answer( convo ), "The answer" );
    }
  }//for( const string reply : ... )
}//FailedCompactionSendsTheWaitingMessage


// The thinking of a model that writes it in its text is not part of the summary of the history.
BOOST_AUTO_TEST_CASE( CompactionSummaryHasNoThinking )
{
  for( const bool only_thinking : { false, true } )
  {
    ResumeFixture fixture;
    LlmInterface &llm = fixture.llm();
    fill_context( llm );

    const shared_ptr<LlmInteraction> convo = llm.sendUserMessage( "The real question" );
    llm.handleJavaScriptResponse( final_response( string("<think>What was asked?</think>") + (only_thinking ? "" : "\nThey asked 8 questions.") ),
                                  pending_request_id( llm ) );
    BOOST_CHECK_EQUAL( llm.getHistory()->hasSummary(), !only_thinking );
    const string sent = convo->responses.front()->rawContent();  //the message that was waiting on the summary
    BOOST_CHECK( SpecUtils::contains( sent, "The real question" ) );
    BOOST_CHECK_EQUAL( SpecUtils::contains( sent, "They asked 8 questions." ), !only_thinking );
    BOOST_CHECK( !SpecUtils::contains( sent, "What was asked?" ) );
  }//for( const bool only_thinking : { false, true } )
}//CompactionSummaryHasNoThinking


/* The rest of the tests are of the settings of the assistant. */
namespace
{
  /** All the widgets within `parent` that are a `T`, and have the style class. */
  template<class T>
  void find_widgets( const Wt::WWidget * const parent, const char *style_class, vector<T *> &found )
  {
    for( Wt::WWidget * const child : parent->children() )
    {
      T * const widget = dynamic_cast<T *>( child );
      if( widget && widget->hasStyleClass( style_class ) )
        found.push_back( widget );
      find_widgets( child, style_class, found );
    }
  }//find_widgets(...)
}//namespace


// A token count may be entered in thousands or millions, and is then shown as the full number.  A comma may separate thousands, unless the
//  user may mean a decimal one by it.
BOOST_AUTO_TEST_CASE( TokenCountsInSettingsWindow )
{
  for( const char * const locale : { "en-US", "de-DE", "fr" } )
  {
    BOOST_TEST_CONTEXT( "The language is " << locale )
    {
      const bool decimal_comma = !SpecUtils::istarts_with( locale, "en" );
      ResumeFixture fixture;
      fixture.m_app->setLocale( Wt::WLocale( locale ) );
      LlmConfigWindow * const window = AuxWindow::make<LlmConfigWindow>( fixture.m_interspec, function<void()>(), function<bool()>() );
      vector<Wt::WContainerWidget *> headers;
      find_widgets( window->contents(), "LcwProviderHeader", headers );
      BOOST_REQUIRE_EQUAL( headers.size(), 1 );
      headers[0]->clicked().emit( Wt::WMouseEvent() );
      vector<Wt::WLineEdit *> fields;
      find_widgets( window->contents(), "LcwNumInput", fields );
      BOOST_REQUIRE_EQUAL( fields.size(), 3 );

      for( Wt::WLineEdit * const field : { fields[0], fields[1] } )
      {
        const auto enter = [field]( const string &text ) -> string {
          field->setText( text );
          field->changed().emit();
          return field->text().toUTF8();
        };

        for( const pair<const char *,const char *> &count : { make_pair("128k", "128000"), make_pair("200K", "200000"), make_pair("128 k", "128000"),
                                       make_pair("1M", "1000000"), make_pair("2m", "2000000"), make_pair("1.5M", "1500000"), make_pair(" 64k ", "64000"), make_pair("0.5k", "500") } )
        {
          BOOST_CHECK_EQUAL( enter( "7" ), "7" );
          BOOST_CHECK_MESSAGE( enter( count.first ) == count.second, "'" << count.first << "' gives '" << field->text().toUTF8() << "'" );
        }

        BOOST_CHECK_EQUAL( enter( "7" ), "7" );
        BOOST_CHECK_EQUAL( enter( "128,000" ), (decimal_comma ? "7" : "128000") );
        BOOST_CHECK_EQUAL( enter( "7" ), "7" );
        BOOST_CHECK_EQUAL( enter( "1,000,000" ), (decimal_comma ? "7" : "1000000") );
        BOOST_CHECK_EQUAL( enter( "7" ), "7" );

        for( const char * const bad : { "128,5k", "1,5M", "0,500", "1,5000", "1.2345k", "1.5", "128kb", "128 k tokens", "k", "-5k", "3000M", "128kk", "lots" } )
          BOOST_CHECK_MESSAGE( enter( bad ) == "7", "'" << bad << "' gives '" << field->text().toUTF8() << "'" );
      }//for( loop over fields )
    }
  }//for( loop over locales )
}//TokenCountsInSettingsWindow


// "128,00" used to be taken as 128 tokens, with the field still showing what was entered.
BOOST_AUTO_TEST_CASE( NumbersInSettingsWindow )
{
  ResumeFixture fixture;
  LlmConfigWindow * const window = AuxWindow::make<LlmConfigWindow>( fixture.m_interspec, function<void()>(), function<bool()>() );
  vector<Wt::WContainerWidget *> headers;
  find_widgets( window->contents(), "LcwProviderHeader", headers );
  BOOST_REQUIRE_EQUAL( headers.size(), 1 );
  headers[0]->clicked().emit( Wt::WMouseEvent() );  // shows the provider's settings
  vector<Wt::WLineEdit *> fields;
  find_widgets( window->contents(), "LcwNumInput", fields );
  BOOST_REQUIRE_EQUAL( fields.size(), 3 );  // max tokens, context limit, and temperature

  const auto enter = []( Wt::WLineEdit * const field, const string &text ) -> string {
    field->setText( text );
    field->changed().emit();
    return field->text().toUTF8();
  };

  for( Wt::WLineEdit * const field : { fields[0], fields[1] } )
  {
    const string initial = field->text().toUTF8();
    BOOST_CHECK_EQUAL( enter( field, "128,00" ), initial );
    BOOST_CHECK_EQUAL( enter( field, " 32000 " ), "32000" );
    for( const string bad : { "128,00", "200x", "-5", "lots" } )
      BOOST_CHECK_EQUAL( enter( field, bad ), "32000" );
    BOOST_CHECK_EQUAL( enter( field, "" ), "" );
  }

  BOOST_CHECK_EQUAL( enter( fields[2], "0.5" ), "0.5" );
  BOOST_CHECK_EQUAL( enter( fields[2], "0,7" ), "0.5" );
  BOOST_CHECK_EQUAL( enter( fields[2], "3" ), "2" );
  BOOST_CHECK_EQUAL( enter( fields[2], "" ), "" );

  AuxWindow::deleteAuxWindow( window );
}//NumbersInSettingsWindow


// If the settings can not be read, the user is told why, and not only that there are none.
BOOST_AUTO_TEST_CASE( UnreadableSettingsAreExplained )
{
  ResumeFixture fixture( false );

  const string good_dir = LlmConfig::configDirectory();
  const string bad_dir = SpecUtils::temp_file_name( "llm_resume_bad_cfg", SpecUtils::temp_dir() );
  BOOST_REQUIRE( SpecUtils::create_directory( bad_dir ) == 1 );
  {
    string config = sm_llm_config;
    SpecUtils::ireplace_all( config, "</Model>", "<MaxTokens>32,00</MaxTokens></Model>" );
    ofstream out( SpecUtils::append_path( bad_dir, "llm_config.xml" ).c_str(), ios::binary | ios::out );
    out << config;
  }

  LlmConfig::setConfigDirectory( bad_dir );
  InterSpecServer::set_llm_config( nullptr );  // so it is read again
  vector<Wt::WText *> messages;
  {
    const unique_ptr<LlmToolGui> tool = make_unique<LlmToolGui>( fixture.m_interspec );
    find_widgets( tool.get(), "LlmNotConfiguredMsg", messages );
    BOOST_CHECK_EQUAL( messages.size(), 1 );
    const string text = messages.empty() ? string() : messages[0]->text().toUTF8();
    BOOST_CHECK_MESSAGE( SpecUtils::contains( text, "&lt;MaxTokens&gt;" ) && SpecUtils::contains( text, "32,00" ), text );
  }
  LlmConfig::setConfigDirectory( good_dir );
  InterSpecServer::set_llm_config( nullptr );
}//UnreadableSettingsAreExplained


// The same for a settings file that is dropped onto InterSpec.
BOOST_AUTO_TEST_CASE( UnreadableDroppedSettingsAreExplained )
{
  ResumeFixture fixture( false );
  string config = sm_llm_config;
  SpecUtils::ireplace_all( config, "</Model>", "<MaxTokens>32,00</MaxTokens></Model>" );
  const string path = SpecUtils::temp_file_name( "llm_resume_dropped", SpecUtils::temp_dir() );
  {
    ofstream out( path.c_str(), ios::binary | ios::out );
    out << config;
  }
  BOOST_CHECK( fixture.m_interspec->fileManager()->handleNonSpectrumFile( "llm_config.xml", path, SpecUtils::SpectrumType::Foreground ) );
  SpecUtils::remove_file( path );

  string text;
  for( Wt::WWidget * const widget : fixture.m_app->domRoot()->children() )
  {
    SimpleDialog * const dialog = dynamic_cast<SimpleDialog *>( widget );
    for( Wt::WWidget * const child : dialog ? dialog->contents()->children() : vector<Wt::WWidget *>() )
    {
      if( const Wt::WText * const message = dynamic_cast<const Wt::WText *>( child ) )
        text += message->text().toUTF8();
    }
  }
  BOOST_CHECK_MESSAGE( SpecUtils::contains( text, "&lt;MaxTokens&gt;" ) && SpecUtils::contains( text, "32,00" ), text );
}//UnreadableDroppedSettingsAreExplained
