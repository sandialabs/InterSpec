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
#include <stack>
#include <tuple>
#include <atomic>
#include <chrono>
#include <memory>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <algorithm>
#include <stdexcept>
#include <functional>

#if( PERFORM_DEVELOPER_CHECKS )
#include <mutex>
#endif

#include <Wt/WServer.h>
#include <Wt/WApplication.h>
#include <Wt/WResource.h>
#include <Wt/WWebWidget.h>
#include <Wt/Http/Request.h>
#include <Wt/Http/Response.h>
#include <Wt/WJavaScriptSlot.h>

#include <rapidxml/rapidxml.hpp>
#include <rapidxml/rapidxml_print.hpp>

#include "InterSpec/InterSpec.h"

#include "SpecUtils/SpecFile.h"
#include "InterSpec/LlmConfig.h"
#include "InterSpec/LlmPromptTemplate.h"
#include "InterSpec/LlmToolGui.h"
#include "InterSpec/LlmInterface.h"
#include "InterSpec/SessionTimer.h"
#include "InterSpec/LlmApiProtocol.h"
#include "InterSpec/LlmModelPresets.h"
#include "InterSpec/LlmToolRegistry.h"
#include "InterSpec/LlmConversationHistory.h"


#if( PERFORM_DEVELOPER_CHECKS && BUILD_AS_LOCAL_SERVER )
#include <fstream>

#include "SpecUtils/DateTime.h"
#endif
#include "SpecUtils/StringAlgo.h"

static_assert( USE_LLM_INTERFACE, "This file shouldnt be compiled unless USE_LLM_INTERFACE is true" );

using namespace std;
using json = nlohmann::json;

// Max consecutive auto-replies when sub-agent is not in a final state (resets on tool use)
static constexpr size_t sm_max_consecutive_nonfinal_autoreplies = 4;

// Max total non-final-state auto-replies per sub-agent invocation.
//  The open-source models can need significant nudging during nulcide ID of complex spectra
static constexpr size_t sm_max_total_nonfinal_autoreplies = 100;

// Forward declarations
static std::string sanitizeUtf8( const std::string &str );
static std::string sanitizeToolName( const std::string &toolName );


/** Generate a tool call ID compatible with OpenAI's format: "call_" + 24 alphanumeric chars.
 
 This is used when parsing text-based tool calls from models that don't natively support
 the OpenAI tool call format, to create IDs that match the expected format.
 */
static std::string generateToolCallId()
{
  static const char alphanum[] = "0123456789ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz";

  // A process-wide monotonic counter guarantees distinct seeds across calls (even within the same
  // microsecond / across threads); the microsecond clock adds cross-process entropy.  The counter is
  // mixed into the seed multiplicatively (an odd constant => bijective over 64 bits) so it perturbs
  // ALL bits, not just the high ones, and each character is drawn from a SplitMix64 step for a
  // well-distributed stream.  Together this makes a 24-char collision astronomically unlikely.
  static std::atomic<uint64_t> counter{ 0 };
  const uint64_t epoch_ticks = static_cast<uint64_t>( std::chrono::duration_cast<std::chrono::microseconds>(
      std::chrono::system_clock::now().time_since_epoch() ).count() );
  const uint64_t n = counter.fetch_add( 1, std::memory_order_relaxed );

  std::string id = "call_";
  uint64_t s = epoch_ticks ^ (n * 0x9E3779B97F4A7C15ULL);
  for( int i = 0; i < 24; ++i )
  {
    s += 0x9E3779B97F4A7C15ULL;                  // SplitMix64
    uint64_t z = s;
    z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
    z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
    z = z ^ (z >> 31);
    id += alphanum[z % 62];
  }

  return id;
}//std::string generateToolCallId()


#if( PERFORM_DEVELOPER_CHECKS && BUILD_AS_LOCAL_SERVER )
/** Write cache debug information to files for inspection when cache hit rate is low.
 * Creates timestamped files with current and previous request JSONs.
 */

/*
static void writeCacheDebugFiles( const std::string &currentRequest,
                                   const std::string &previousRequest,
                                   const double matchPercent )
{
  try
  {
    const std::string timestamp = SpecUtils::to_common_string( std::chrono::system_clock::now(), true );
    // Convert timestamp to safe filename format (replace colons and spaces)
    std::string safeTimestamp = timestamp;
    std::replace( safeTimestamp.begin(), safeTimestamp.end(), ':', '-' );
    std::replace( safeTimestamp.begin(), safeTimestamp.end(), ' ', '_' );
    
    const std::string basePath = "/tmp/llm_cache_debug_" + safeTimestamp;
    const std::string currentPath = basePath + "_current.json";
    const std::string previousPath = basePath + "_previous.json";
    const std::string summaryPath = basePath + "_summary.txt";
    
    // Write current request
    std::ofstream currentFile( currentPath );
    if( currentFile.is_open() )
    {
      currentFile << currentRequest;
      currentFile.close();
    }
    
    // Write previous request
    std::ofstream previousFile( previousPath );
    if( previousFile.is_open() )
    {
      previousFile << previousRequest;
      previousFile.close();
    }
    
    // Write summary
    std::ofstream summaryFile( summaryPath );
    if( summaryFile.is_open() )
    {
      summaryFile << "Cache hit prediction: " << std::fixed << std::setprecision(1) 
                  << matchPercent << "%" << std::endl;
      summaryFile << "Current request length: " << currentRequest.length() << " chars" << std::endl;
      summaryFile << "Previous request length: " << previousRequest.length() << " chars" << std::endl;
      summaryFile << std::endl;
      summaryFile << "Files written:" << std::endl;
      summaryFile << "  Current:  " << currentPath << std::endl;
      summaryFile << "  Previous: " << previousPath << std::endl;
      summaryFile << std::endl;
      summaryFile << "To diff these files, run:" << std::endl;
      summaryFile << "  diff -u \"" << previousPath << "\" \"" << currentPath << "\"" << std::endl;
      summaryFile << "Or for a side-by-side view:" << std::endl;
      summaryFile << "  sdiff -w 200 \"" << previousPath << "\" \"" << currentPath << "\" | less" << std::endl;
      summaryFile.close();
      
      cout << "Cache debug files written to: " << basePath << "_*.{json,txt}" << endl;
      cout << "Summary: " << summaryPath << endl;
    }
  }
  catch( const std::exception &e )
  {
    cerr << "Error writing cache debug files: " << e.what() << endl;
  }
}
 */
#endif // PERFORM_DEVELOPER_CHECKS && BUILD_AS_LOCAL_SERVER

LlmInterface::LlmInterface( InterSpec* interspec, const std::shared_ptr<const LlmConfig> &config )
  : Wt::Core::observable(),
    m_interspec(interspec),
    m_block_tool_calls(false),
    m_config( config ),
    m_tool_registry( config ? make_shared<LlmTools::ToolRegistry>(*config) : shared_ptr<LlmTools::ToolRegistry>() ),
    m_history(std::make_shared<LlmConversationHistory>()),
    m_debug_stream( nullptr ),
    m_debug_file( nullptr ),
    m_lastActivityState( ActivityState::Idle ),
    m_activityBatchDepth( 0 ),
    m_unattended( false ),
    m_terminalSignalCount( 0 ),
    m_instanceId( std::to_string( []{ static std::atomic<int> s_instance_count{0}; return s_instance_count.fetch_add(1); }() ) ),
    m_responseSignal(std::make_unique<Wt::JSignal<std::string, int>>(interspec, "llmResponse_" + m_instanceId)),
    m_nextRequestId(1)
{
  if( !m_interspec )
    throw std::runtime_error("InterSpec instance cannot be null");
  
  if( !m_config || !m_config->llmApi.enabled )
    throw std::logic_error( "LlmInterface: not configured" );
  
  if( !m_tool_registry )
    throw std::logic_error( "LlmInterface: couldnt create tool registry from config" );

  // Select the wire-format translator for the active provider's API format.
  m_protocol = LlmApiProtocol::create( m_config->llmApi.apiFormat() );

  // Render the model-dependent instruction text once for the active model.
  prepareModelInstructions();

  // Initialize debug logging if configured
  if( !m_config->llmApi.debug_file.empty() )
  {
    const string debug_dest = m_config->llmApi.debug_file;
    if( debug_dest == "stdout" )
    {
      m_debug_stream = &std::cout;
    }else if( debug_dest == "stderr" )
    {
      m_debug_stream = &std::cerr;
    }else
    {
      // Open file for writing
      m_debug_file = std::make_unique<std::ofstream>( debug_dest, std::ios::out | std::ios::app );
      if( m_debug_file->is_open() )
      {
        m_debug_stream = m_debug_file.get();
      }else
      {
        std::cerr << "Warning: Failed to open debug log file: " << debug_dest << std::endl;
      }
    }
  }
  
  // Get session ID through WApplication
  string sessionId = "unknown";
  if (Wt::WApplication* app = Wt::WApplication::instance()) {
    sessionId = app->sessionId();
  }
  //cout << "LlmInterface created for session: " << sessionId << endl;
  
  // Connect the JavaScript response signal
  m_responseSignal->connect(this, &LlmInterface::handleJavaScriptResponse);

  setupJavaScriptBridge();

  // Watchdog backstop against a hung conversation (see m_watchdogTimer / onWatchdogTimeout).  The
  //  timers run on the server, so also work with no browser attached.  Left stopped until work is
  //  outstanding.
  m_watchdogTimer = std::make_unique<SessionTimer>( std::bind( &LlmInterface::onWatchdogTimeout, this ) );
  m_watchdogTimer->setSingleShot( true );
  m_watchdogTimer->setInterval( std::chrono::milliseconds(sm_watchdog_timeout_ms) );

  // Repeating sweep that force-fails async tool calls past their deadline; only runs while a tool round
  // is outstanding (see updateDeferredSweepTimer()).
  m_deferredSweepTimer = std::make_unique<SessionTimer>( std::bind( &LlmInterface::onDeferredSweep, this ) );
  m_deferredSweepTimer->setInterval( std::chrono::milliseconds(sm_deferred_sweep_interval_ms) );
}

LlmInterface::~LlmInterface()
{
  // Finalize any still-pending conversations so they are not persisted as perpetually in-progress.
  // Pass recordErrorTurn=false: do not emit responseAdded to GUI widgets while we are being torn down.
  failInFlightConversations( "Conversation ended: the LLM interface was closed before a response arrived.", false );

  // Unregister this instance's callback from the JavaScript registry
  if( Wt::WApplication *app = Wt::WApplication::instance() )
    app->doJavaScript( "if(window.llmResponseCallbacks) delete window.llmResponseCallbacks['" + m_instanceId + "'];" );

  cout << "LlmInterface destroyed (instanceId=" << m_instanceId << ")" << endl;
}


namespace
{
  /** Recursively finalize a conversation and every nested sub-agent conversation reachable through its
   tool calls (sub-agent conversations are not in the top-level history list, so they are otherwise
   missed).  Sets finishTime so an abandoned conversation does not display "Pending LLM response..."
   forever; only the directly-cancelled top conversation gets a visible error turn (when requested),
   nested sub-agents are just marked finished.  The finishTime guard also de-duplicates and leaves
   already-completed conversations untouched.  `notify` emits each finalized conversation's
   conversationFinished signal (not its completion handler), so its display stops showing it as
   running; pass false when the GUI is being torn down or replaced. */
  void finalize_convo_tree( const shared_ptr<LlmInteraction> &convo, const std::string &reason,
                            const bool recordErrorTurn, const bool notify,
                            LlmConversationHistory * const history )
  {
    if( !convo || convo->finishTime.has_value() )
      return;

    convo->finishTime = std::chrono::system_clock::now();
    if( recordErrorTurn && history )
      history->addErrorMessage( reason, "", convo, LlmInteractionError::ErrorType::Unknown );

    for( const shared_ptr<LlmInteractionTurn> &turn : convo->responses )
    {
      const LlmToolRequest * const req = dynamic_cast<const LlmToolRequest*>( turn.get() );
      const LlmToolResults * const res = dynamic_cast<const LlmToolResults*>( turn.get() );
      const std::vector<LlmToolCall> * const calls = req ? &req->toolCalls()
                                                         : (res ? &res->toolCalls() : nullptr);
      if( !calls )
        continue;
      for( const LlmToolCall &tc : *calls )
        finalize_convo_tree( tc.sub_agent_conversation, reason, /*recordErrorTurn=*/false, notify, history );
    }

    if( notify )
      convo->conversationFinished.emit();
  }//finalize_convo_tree(...)


  /** Marks `convo` finished, runs its completion handler, and emits its conversationFinished.  The
   handler is cleared before it runs, so it runs at most once: a sub-agent's resolves its parent's
   tool round, which must not happen twice.
   */
  void finish_conversation( const shared_ptr<LlmInteraction> &convo )
  {
    convo->finishTime = std::chrono::system_clock::now();

    std::function<void(void)> handler;
    handler.swap( convo->conversation_completion_handler );
    if( handler )
      handler();

    convo->conversationFinished.emit();
  }//finish_conversation(...)


  /** If the active model is a Claude one, from whichever provider. */
  bool is_claude( const LlmConfig::LlmApi &api )
  {
    return SpecUtils::icontains( api.model(), "claude" );
  }


  /** The start of the question shown for a context compaction's conversation (see
   sendCompactionRequest()); how one is recognized once read back from a file.
   */
  const char * const sm_compaction_display_prefix = "[Context Compaction]";


  /** If `convo` is a context compaction's conversation, whose request (the summarization prompt) is not
   kept, so can not be sent again.
   */
  bool is_compaction_conversation( const LlmInteraction &convo )
  {
    if( (convo.type != LlmInteraction::Type::System) || convo.responses.empty() )
      return false;

    const LlmInteractionInitialRequest * const request
                   = dynamic_cast<const LlmInteractionInitialRequest *>( convo.responses.front().get() );
    return request && SpecUtils::starts_with( request->content(), sm_compaction_display_prefix );
  }//is_compaction_conversation(...)


  /** Marks `convo`, and each sub-agent its tool rounds still wait on, as interrupted - but not
   finished, so it can be continued.  One not waiting on anything (e.g., a sub-agent paused on an error,
   which keeps its Retry) is left as is.  Those marked are added to `marked`.
   */
  void mark_interrupted_tree( const shared_ptr<LlmInteraction> &convo,
                              const LlmInteraction::Interruption &interruption,
                              vector<shared_ptr<LlmInteraction>> &marked )
  {
    if( !convo || convo->finishTime.has_value() )
      return;

    if( convo->isAwaitingWork() )
    {
      convo->interruption = interruption;
      marked.push_back( convo );
    }

    for( const shared_ptr<LlmInteractionTurn> &turn : convo->responses )
    {
      const LlmToolResults * const results = dynamic_cast<const LlmToolResults *>( turn.get() );
      for( size_t i = 0; results && (i < results->toolCalls().size()); ++i )
      {
        const LlmToolCall &call = results->toolCalls()[i];
        if( call.sub_agent_conversation && (call.status == LlmToolCall::CallStatus::Pending) )
          mark_interrupted_tree( call.sub_agent_conversation, interruption, marked );
      }
    }//for( loop over turns )
  }//mark_interrupted_tree(...)


  /** Whether `convo` is waiting on `subAgent`, as a sub-agent of its own or of one it is waiting on. */
  bool awaits_sub_agent( const LlmInteraction &convo, const shared_ptr<const LlmInteraction> &subAgent )
  {
    for( const shared_ptr<LlmInteractionTurn> &turn : convo.responses )
    {
      const LlmToolResults * const results = dynamic_cast<const LlmToolResults *>( turn.get() );
      for( size_t i = 0; results && (i < results->toolCalls().size()); ++i )
      {
        const LlmToolCall &call = results->toolCalls()[i];
        if( call.sub_agent_conversation && (call.status == LlmToolCall::CallStatus::Pending)
            && ((call.sub_agent_conversation == subAgent) || awaits_sub_agent( *call.sub_agent_conversation, subAgent )) )
          return true;
      }
    }//for( loop over turns )

    return false;
  }//awaits_sub_agent(...)


  /** Clears the interruption of `convo` and of each sub-agent its tool rounds still wait on, and sets
   the result of each of their outstanding calls to `content` (an error), so their placeholders are
   never sent to the LLM.  Emits the interruptionChanged of each conversation that was interrupted, and
   the asyncToolCompleted of each async call, if `notify`.
   */
  void cancel_interrupted_tree( const shared_ptr<LlmInteraction> &convo, const std::string &content,
                                const bool notify )
  {
    if( !convo )
      return;

    const bool wasInterrupted = convo->interruption.has_value();
    convo->interruption.reset();

    for( const shared_ptr<LlmInteractionTurn> &turn : convo->responses )
    {
      LlmToolResults * const results = dynamic_cast<LlmToolResults *>( turn.get() );
      if( !results )
        continue;

      for( LlmToolCall &call : results->toolCalls() )
      {
        if( call.status != LlmToolCall::CallStatus::Pending )
          continue;

        if( call.sub_agent_conversation )
          cancel_interrupted_tree( call.sub_agent_conversation, content, notify );

        call.cancelAsync();  // an async tool may still be running, for a resume that will not come
        call.status = LlmToolCall::CallStatus::Error;
        call.content = content;
        if( notify && !call.sub_agent_conversation )
          results->asyncToolCompleted().emit( call.invocationId );
      }//for( loop over tool calls )
    }//for( loop over turns )

    if( notify && wasInterrupted )
      convo->interruptionChanged.emit();
  }//cancel_interrupted_tree(...)


  /** Accumulates a parsed API response's token usage and cost (whichever the provider reported)
   onto `convo`. */
  void add_parsed_usage( LlmConversationHistory &history, const shared_ptr<LlmInteraction> &convo,
                         const ParsedLlmResponse &parsed )
  {
    const auto to_int = []( const std::optional<size_t> &v ) -> std::optional<int> {
      return v.has_value() ? std::optional<int>( static_cast<int>( v.value() ) ) : std::nullopt;
    };

    if( parsed.promptTokens.has_value() || parsed.completionTokens.has_value()
       || parsed.totalTokens.has_value() || parsed.cachedTokens.has_value()
       || parsed.cacheCreationTokens.has_value() || parsed.cost.has_value() )
      history.addTokenUsage( convo, to_int( parsed.promptTokens ), to_int( parsed.completionTokens ),
                             to_int( parsed.totalTokens ), to_int( parsed.cachedTokens ),
                             to_int( parsed.cacheCreationTokens ), parsed.cost );
  }//add_parsed_usage(...)

  /** The first message a sub-agent gets: the invoking agent's context and task, plus what to report. */
  std::string sub_agent_request_message( const std::string &context, const std::string &task )
  {
    return "Context:\n" + context + "\n\nTask:\n" + task
           + "\n\nWhen you are done, provide a summary of your reasoning, as well as how sure you are,"
             " or alternate possibilities to investigate.";
  }//sub_agent_request_message(...)

}//namespace


void LlmInterface::failInFlightConversations( const std::string &reason, const bool recordErrorTurn )
{
#if( USE_NATIVE_HTTP_CLIENT )
  // Every teardown path comes through here (cancel, watchdog, destructor, resetWithConfig), so
  //  this is the one place that reliably stops native traffic.  Without it a config change would
  //  leave an in-flight request carrying the previous bearer token to the previous endpoint.
  cancelNativeRequests();
#endif

  // Finalize a conversation (and its nested sub-agents) exactly once.  The finishTime check both
  // skips already-finished conversations and de-duplicates a conversation that appears in more than
  // one of the maps below.  The callers that dont want an error turn are those tearing down or
  // replacing the GUI's history, so they dont want the finished signals either.
  const auto finalize = [this, &reason, recordErrorTurn]( const shared_ptr<LlmInteraction> &convo ){
    finalize_convo_tree( convo, reason, recordErrorTurn, /*notify=*/recordErrorTurn, m_history.get() );
  };

  for( const std::pair<const int, PendingRequest> &pr : m_pendingRequests )
    finalize( pr.second.conversation.lock() );

  // A conversation paused awaiting an async tool result (e.g. a long peak fit) has no entry in
  // m_pendingRequests - the HTTP request already completed and returned the tool call.  Finalize
  // these too, otherwise cancelling/resetting during async tool execution re-enables input but leaves
  // the conversation stuck displaying "Pending LLM response..." forever (the dropped deferred result
  // never resumes it).
  if( m_history )
  {
    for( const std::pair<const int, DeferredToolResult> &dr : m_deferredToolResults )
    {
      // So a Retry of the conversation never sends their placeholder results to the LLM.
      markOutstandingCallsCancelled( dr.second, reason, true );
      finalize( conversationForRound( dr.second ) );
    }
  }

  // User messages queued behind an in-flight summarization were never sent - finalize them as well.
  for( const std::weak_ptr<LlmInteraction> &wk : m_summarizationPendingConvos )
    finalize( wk.lock() );

  m_pendingRequests.clear();
  m_deferredToolResults.clear();
  m_summarizationPendingConvos.clear();

  // Every non-emit teardown path (destructor, resetWithConfig, config change, and the watchdog
  // itself) funnels through here after clearing the bookkeeping, so disarm here too - nothing is
  // outstanding to rescue.  Keeps "exactly one disarm per terminal transition" true and stops a
  // stale timer from surviving a reset.  (The normal success path emits and does not call this.)
  disarmWatchdog();
  updateDeferredSweepTimer();
}//failInFlightConversations(...)


bool LlmInterface::hasActiveRequests() const
{
  return !m_pendingRequests.empty() || !m_deferredToolResults.empty()
         || !m_summarizationPendingConvos.empty();
}//hasActiveRequests()


bool LlmInterface::isConversationActive( const std::shared_ptr<const LlmInteraction> &convo ) const
{
  if( !convo )
    return false;

  for( const std::pair<const int, PendingRequest> &pr : m_pendingRequests )
  {
    if( pr.second.conversation.lock() == convo )
      return true;
  }

  for( const std::pair<const int, DeferredToolResult> &dr : m_deferredToolResults )
  {
    if( conversationForRound( dr.second ) == convo )
      return true;
  }

  for( const std::weak_ptr<LlmInteraction> &wk : m_summarizationPendingConvos )
  {
    if( wk.lock() == convo )
      return true;
  }

  // Its tools are running right now - between the response that asked for them and the request
  //  sending their results, when neither map has it (e.g., a tool restoring this history, which
  //  rebuilds its display).
  return (m_currentConversation.lock() == convo);
}//isConversationActive(...)


void LlmInterface::cancelAll()
{
  if( !hasActiveRequests() )
    return;

  if( m_debug_stream )
    (*m_debug_stream) << "cancelAll(): aborting " << m_pendingRequests.size()
      << " pending request(s) and clearing deferred/queued state" << endl;

  // Abort the in-flight browser fetch(es) for this instance so they stop consuming time/tokens.
  if( Wt::WApplication *app = Wt::WApplication::instance() )
    app->doJavaScript( "if(window.llmAbortAllRequests) window.llmAbortAllRequests('" + m_instanceId + "');" );

#if( USE_NATIVE_HTTP_CLIENT )
  cancelNativeRequests();
#endif

  const std::string reason = "Request cancelled by user.";

  // With a user there to answer it, a stopped sub-agent is paused rather than ended: it gets the one
  //  "cancelled" error turn, and the rounds waiting on it are stopped, not failed - so the user can
  //  Retry it, or Cancel Agent to have the agent that invoked it carry on without it.
  if( !m_unattended && m_history )
  {
    std::vector<std::shared_ptr<LlmInteraction>> paused;

    // Sub-agents waiting on the LLM.
    for( std::map<int, PendingRequest>::iterator it = begin(m_pendingRequests); it != end(m_pendingRequests); )
    {
      const std::shared_ptr<LlmInteraction> convo = it->second.conversation.lock();
      if( convo && (convo->agent_type != AgentType::MainAgent) && !it->second.isSummarizationRequest
          && !convo->finishTime.has_value() )
      {
        paused.push_back( convo );
        it = m_pendingRequests.erase( it );
      }else
      {
        ++it;
      }
    }//for( loop over pending requests )

    // Agents running async tools: those can't be paused, so are reported as cancelled; a round left
    //  waiting on nothing is dropped, and its agent paused like those above (the main agent too).
    for( std::map<int, DeferredToolResult>::iterator it = begin(m_deferredToolResults); it != end(m_deferredToolResults); )
    {
      const std::shared_ptr<LlmInteraction> convo = conversationForRound( it->second );
      if( !convo || convo->finishTime.has_value() || it->second.pendingAsyncCalls.empty() )
      {
        ++it;
        continue;
      }

      markOutstandingCallsCancelled( it->second, reason, false );
      it->second.pendingAsyncCalls.clear();

      if( it->second.subAgentToolCallIds.empty() )
      {
        paused.push_back( convo );
        it = m_deferredToolResults.erase( it );
      }else
      {
        ++it;
      }
    }//for( loop over deferred tool rounds )

    for( const std::shared_ptr<LlmInteraction> &convo : paused )
      m_history->addErrorMessage( reason, "", convo, LlmInteractionError::ErrorType::Unknown );

    stopIdleRounds();
  }//if( a user is there to answer the errors )

  // Finalize the rest (adds a display-only "cancelled" error turn, clears the pending/deferred/
  // summarization-queue maps); e.g., the main agent waiting on the LLM.  Any late abort response or
  // async tool completion is ignored since the request id / deferred entry is no longer present.
  failInFlightConversations( reason );

  // Re-enable GUI input.
  emitConversationFinished();
}//cancelAll()


std::vector<std::shared_ptr<LlmInteraction>>
LlmInterface::outstandingSubAgents( const DeferredToolResult &round ) const
{
  std::vector<std::shared_ptr<LlmInteraction>> answer;
  const std::shared_ptr<LlmInteraction> convo = conversationForRound( round );
  if( !convo )
    return answer;

  for( const std::shared_ptr<LlmInteractionTurn> &turn : convo->responses )
  {
    const LlmToolResults * const results = dynamic_cast<const LlmToolResults *>( turn.get() );
    for( size_t i = 0; results && (i < results->toolCalls().size()); ++i )
    {
      const LlmToolCall &call = results->toolCalls()[i];
      if( call.sub_agent_conversation && (call.status == LlmToolCall::CallStatus::Pending)
          && !call.sub_agent_conversation->finishTime.has_value() )
        answer.push_back( call.sub_agent_conversation );
    }
  }//for( loop over turns )

  return answer;
}//outstandingSubAgents(...)


void LlmInterface::markOutstandingCallsCancelled( const DeferredToolResult &round,
                                                  const std::string &reason,
                                                  const bool includeSubAgents )
{
  const std::shared_ptr<LlmInteraction> convo = conversationForRound( round );
  if( !convo )
    return;

  nlohmann::json result;
  result["status"] = "cancelled";
  result["error"] = reason;
  result["success"] = false;
  const std::string content = result.dump();

  for( const std::shared_ptr<LlmInteractionTurn> &turn : convo->responses )
  {
    LlmToolResults * const results = dynamic_cast<LlmToolResults *>( turn.get() );
    if( !results )
      continue;

    for( LlmToolCall &call : results->toolCalls() )
    {
      if( call.status != LlmToolCall::CallStatus::Pending )
        continue;

      const bool async = (round.pendingAsyncCalls.count( call.invocationId ) > 0);
      const bool subAgent = includeSubAgents && call.sub_agent_conversation
                            && !call.sub_agent_conversation->finishTime.has_value();
      if( !async && !subAgent )
        continue;

      call.status = LlmToolCall::CallStatus::Error;
      call.content = content;
      if( async )
      {
        call.cancelAsync();
        results->asyncToolCompleted().emit( call.invocationId );
      }
    }//for( loop over tool calls )
  }//for( loop over turns )
}//markOutstandingCallsCancelled(...)


bool LlmInterface::stopIdleRounds( const bool endTurnIfIdle )
{
  // Only when a user is there to Retry, or Cancel Agent on, the paused sub-agent.
  if( m_unattended )
    return false;

  const auto is_paused = [this]( const std::shared_ptr<LlmInteraction> &agent ) -> bool {
    return agent && (agent->agent_type != AgentType::MainAgent) && !agent->finishTime.has_value()
           && !isConversationActive( agent );
  };

  // Stopping a round can pause the agent it belongs to, and so stop the round waiting on that agent,
  //  so repeat until nothing changes.
  std::vector<std::shared_ptr<LlmInteraction>> stopped;
  for( bool changed = true; changed; )
  {
    changed = false;
    for( std::map<int, DeferredToolResult>::iterator it = begin(m_deferredToolResults);
         it != end(m_deferredToolResults); ++it )
    {
      if( !it->second.pendingAsyncCalls.empty() || it->second.subAgentToolCallIds.empty() )
        continue;

      const std::vector<std::shared_ptr<LlmInteraction>> agents = outstandingSubAgents( it->second );
      if( agents.empty() || !std::all_of( begin(agents), end(agents), is_paused ) )
        continue;

      it->second.stoppedAt = std::chrono::steady_clock::now();
      if( const std::shared_ptr<LlmInteraction> convo = conversationForRound( it->second ) )
        stopped.push_back( convo );
      m_stoppedToolRounds[it->first] = it->second;
      m_deferredToolResults.erase( it );
      changed = true;
      break;  // `it` is invalid; start over
    }//for( loop over deferred tool rounds )
  }//for( until no more rounds are stopped )

  if( stopped.empty() )
    return false;

  if( m_debug_stream )
    (*m_debug_stream) << "Stopped " << stopped.size() << " tool round(s) waiting on paused sub-agent(s)" << endl;

  updateDeferredSweepTimer();
  assertDeferredInvariants();
  updateActivityState();

  for( const std::shared_ptr<LlmInteraction> &convo : stopped )
    convo->stoppedChanged.emit( true );

  if( endTurnIfIdle )
    maybeEmitTerminalSignal();

  return true;
}//stopIdleRounds(...)


bool LlmInterface::resumeStoppedRounds( const std::shared_ptr<LlmInteraction> &subAgent )
{
  // The round waiting on `subAgent`, then the round waiting on the agent that round belongs to, ...
  std::vector<std::shared_ptr<LlmInteraction>> resumed;
  for( std::shared_ptr<LlmInteraction> waitingOn = subAgent; waitingOn; )
  {
    std::map<int, DeferredToolResult>::iterator pos = begin(m_stoppedToolRounds);
    for( ; pos != end(m_stoppedToolRounds); ++pos )
    {
      const std::vector<std::shared_ptr<LlmInteraction>> agents = outstandingSubAgents( pos->second );
      if( std::find( begin(agents), end(agents), waitingOn ) != end(agents) )
        break;
    }

    if( pos == end(m_stoppedToolRounds) )
      break;

    DeferredToolResult round = pos->second;
    round.roundStart += (std::chrono::steady_clock::now() - round.stoppedAt);
    const int key = pos->first;
    m_stoppedToolRounds.erase( pos );
    m_deferredToolResults[key] = round;

    const std::shared_ptr<LlmInteraction> convo = conversationForRound( round );
    if( convo )
      resumed.push_back( convo );
    waitingOn = (convo && (convo->agent_type != AgentType::MainAgent)) ? convo : nullptr;
  }//for( walk up the agents waiting on `subAgent` )

  if( resumed.empty() )
    return false;

  if( m_debug_stream )
    (*m_debug_stream) << "Resumed " << resumed.size() << " stopped tool round(s)" << endl;

  armWatchdog();
  updateDeferredSweepTimer();
  assertDeferredInvariants();
  updateActivityState();

  for( const std::shared_ptr<LlmInteraction> &convo : resumed )
    convo->stoppedChanged.emit( false );

  return true;
}//resumeStoppedRounds(...)


bool LlmInterface::isConversationStopped( const std::shared_ptr<const LlmInteraction> &convo ) const
{
  for( const std::pair<const int, DeferredToolResult> &round : m_stoppedToolRounds )
  {
    if( convo && (conversationForRound( round.second ) == convo) )
      return true;
  }
  return false;
}//isConversationStopped(...)


void LlmInterface::abandonStoppedRounds( const bool notify )
{
  if( m_stoppedToolRounds.empty() )
    return;

  // Take them first, as finalizing the conversations emits signals.
  std::map<int, DeferredToolResult> rounds;
  rounds.swap( m_stoppedToolRounds );

  const std::string reason = "Cancelled: the user moved on before this agent finished, so no summary "
                             "of its work is available.";
  for( const std::pair<const int, DeferredToolResult> &round : rounds )
  {
    markOutstandingCallsCancelled( round.second, reason, true );
    finalize_convo_tree( conversationForRound( round.second ), reason, /*recordErrorTurn=*/false,
                         notify, m_history.get() );
  }
}//abandonStoppedRounds(...)


void LlmInterface::interruptInFlight( const LlmInteraction::Interruption::Cause cause, const bool notify )
{
  if( m_pendingRequests.empty() && m_deferredToolResults.empty() && m_stoppedToolRounds.empty()
      && m_summarizationPendingConvos.empty() )
    return;

  // Stop the requests in flight; resuming sends them again.
  if( Wt::WApplication *app = Wt::WApplication::instance() )
    app->doJavaScript( "if(window.llmAbortAllRequests) window.llmAbortAllRequests('" + m_instanceId + "');" );

#if( USE_NATIVE_HTTP_CLIENT )
  cancelNativeRequests();
#endif

  LlmInteraction::Interruption interruption;
  interruption.time = std::chrono::system_clock::now();
  interruption.cause = cause;

  // A conversation can be in more than one of these; marking it again is harmless.
  vector<shared_ptr<LlmInteraction>> marked;
  for( const std::pair<const int, PendingRequest> &pr : m_pendingRequests )
  {
    const shared_ptr<LlmInteraction> convo = pr.second.conversation.lock();
    if( pr.second.isSummarizationRequest )
      finalize_convo_tree( convo, "", /*recordErrorTurn=*/false, notify, m_history.get() );
    else
      mark_interrupted_tree( convo, interruption, marked );
  }

  for( const std::pair<const int, DeferredToolResult> &dr : m_deferredToolResults )
    mark_interrupted_tree( conversationForRound( dr.second ), interruption, marked );

  for( const std::pair<const int, DeferredToolResult> &sr : m_stoppedToolRounds )
    mark_interrupted_tree( conversationForRound( sr.second ), interruption, marked );

  for( const std::weak_ptr<LlmInteraction> &wk : m_summarizationPendingConvos )
    mark_interrupted_tree( wk.lock(), interruption, marked );

  if( m_debug_stream )
    (*m_debug_stream) << "Interrupted " << m_pendingRequests.size() << " request(s), "
      << m_deferredToolResults.size() << " tool round(s), and " << m_stoppedToolRounds.size()
      << " stopped round(s); cause=" << static_cast<int>(cause) << endl;

  // As failInFlightConversations(), which then has nothing left to do.
  m_pendingRequests.clear();
  m_deferredToolResults.clear();
  m_stoppedToolRounds.clear();
  m_summarizationPendingConvos.clear();

  disarmWatchdog();
  updateDeferredSweepTimer();

  if( !notify )
    return;

  std::sort( begin(marked), end(marked) );
  marked.erase( std::unique( begin(marked), end(marked) ), end(marked) );
  for( const shared_ptr<LlmInteraction> &convo : marked )
    convo->interruptionChanged.emit();

  updateActivityState();
}//interruptInFlight(...)


bool LlmInterface::isRunningToolCalls() const
{
  // Set by executeToolCallsAndSendResults() while it runs them.
  return !m_currentConversation.expired();
}//isRunningToolCalls()


bool LlmInterface::canResumeInterrupted( const std::shared_ptr<const LlmInteraction> &convo ) const
{
  // A ToolCall last means its tools never ran, so there are no results to send.
  return convo && convo->interruption.has_value() && !convo->finishTime.has_value()
         && convo->isAwaitingWork()
         && (convo->responses.back()->type() != LlmInteractionTurn::Type::ToolCall)
         && !is_compaction_conversation( *convo )
         && isConfigured()
         && !isConversationActive( convo ) && !isConversationStopped( convo );
}//canResumeInterrupted(...)


bool LlmInterface::resumeInterrupted( const std::shared_ptr<LlmInteraction> &convo )
{
  if( !canResumeInterrupted( convo ) )
  {
    abandonInterrupted( convo );
    return false;
  }

  if( m_debug_stream )
    (*m_debug_stream) << "Resuming interrupted conversation " << convo->conversationId << endl;

  const ActivityBatch batch( *this );

  // Whoever was waiting on it when it was cut off (e.g., an MCP client's prompt) has gone.
  convo->conversation_completion_handler = nullptr;

  try
  {
    resumeConversationWork( convo );
  }catch( const std::exception &e )
  {
    cerr << "Failed to resume interrupted conversation: " << e.what() << endl;
    if( m_debug_stream )
      (*m_debug_stream) << "Failed to resume interrupted conversation: " << e.what() << endl;

    // As for any request that could not be sent: the user can Retry it.
    const size_t terminalSignals = m_terminalSignalCount;
    if( m_history )
      m_history->addErrorMessage( string("Failed to resume the request: ") + e.what(), "", convo,
                                  LlmInteractionError::ErrorType::Unknown );
    emitResponseErrorIfDone( terminalSignals );
  }//try / catch

  return true;
}//resumeInterrupted(...)


bool LlmInterface::isAwaitingSubAgent( const std::shared_ptr<const LlmInteraction> &subAgent ) const
{
  for( const std::map<int, DeferredToolResult> *rounds : { &m_deferredToolResults, &m_stoppedToolRounds } )
  {
    for( const std::pair<const int, DeferredToolResult> &round : *rounds )
    {
      const std::vector<std::shared_ptr<LlmInteraction>> agents = outstandingSubAgents( round.second );
      if( std::find( begin(agents), end(agents), subAgent ) != end(agents) )
        return true;
    }
  }//for( deferred, then stopped, rounds )

  return false;
}//isAwaitingSubAgent(...)


bool LlmInterface::resumeInterruptedFor( const std::shared_ptr<LlmInteraction> &subAgent )
{
  if( !subAgent || !m_history )
    return false;

  if( isAwaitingSubAgent( subAgent ) )
    return true;

  for( const shared_ptr<LlmInteraction> &convo : m_history->getConversations() )
  {
    if( convo && convo->interruption.has_value() && awaits_sub_agent( *convo, subAgent ) )
    {
      resumeInterrupted( convo );
      break;
    }
  }//for( loop over top-level conversations )

  return isAwaitingSubAgent( subAgent );
}//resumeInterruptedFor(...)


void LlmInterface::resumeConversationWork( const std::shared_ptr<LlmInteraction> &convo )
{
  assert( convo && !convo->responses.empty() );

  const bool wasInterrupted = convo->interruption.has_value();
  convo->interruption.reset();

  try
  {
    // Its state machine is runtime-only, so is lost when the history is read back from a file.
    if( (convo->agent_type != AgentType::MainAgent) && !convo->state_machine )
      restoreStateMachine( convo );

    const shared_ptr<LlmInteractionTurn> last = convo->responses.back();
    switch( last->type() )
    {
      case LlmInteractionTurn::Type::InitialRequest:
      case LlmInteractionTurn::Type::AutoReply:
      {
        convo->finishTime.reset();
        std::pair<int,std::string> request_id_content = makeTrackedApiCall( buildMessagesArray( convo ), convo );

        // As sendUserMessage() and invokeSubAgent() do, keep what was sent with the question.
        if( convo->responses.size() == 1 )
          last->setRawContent( std::move( request_id_content.second ) );
        break;
      }//case InitialRequest / AutoReply

      case LlmInteractionTurn::Type::ToolResult:
      {
        LlmToolResults * const results = dynamic_cast<LlmToolResults *>( last.get() );
        if( !results )
          throw std::logic_error( "ToolResult turn is not an LlmToolResults" );

        convo->finishTime.reset();
        resumeToolRound( convo, *results );
        break;
      }//case ToolResult

      case LlmInteractionTurn::Type::FinalLlmResponse:
        // A sub-agent that finished, but whose summary never reached the agent that invoked it.
        if( convo->agent_type != AgentType::MainAgent )
          finish_conversation( convo );
        break;

      case LlmInteractionTurn::Type::Error:
        // A sub-agent paused on its error stays paused - the round waiting on it is then stopped, for
        //  the user to Retry or Cancel Agent - but one that was ended reports its failure.
        if( (convo->agent_type != AgentType::MainAgent) && convo->finishTime.has_value() )
          finish_conversation( convo );
        break;

      case LlmInteractionTurn::Type::ToolCall:
      case LlmInteractionTurn::Type::ConversationSummary:
        throw std::runtime_error( "the conversation can not be continued from its last step" );
    }//switch( last->type() )
  }catch( ... )
  {
    if( wasInterrupted )
      convo->interruptionChanged.emit();
    throw;
  }//try / catch

  if( wasInterrupted )
    convo->interruptionChanged.emit();
}//resumeConversationWork(...)


void LlmInterface::resumeToolRound( const std::shared_ptr<LlmInteraction> &convo, LlmToolResults &results )
{
  // An async tool's result was lost along with the session that ran it; the LLM is told, so it can call
  //  it again.  The tool may have taken effect just before (e.g., added its peaks), so it checks first.
  json interrupted;
  interrupted["status"] = "interrupted";
  interrupted["error"] = "InterSpec was closed before this tool's result was received, so it may or may"
                         " not have taken effect; check the current state (e.g., the peaks) before calling"
                         " it again.";
  interrupted["success"] = false;
  const string interruptedContent = interrupted.dump();

  std::vector<std::pair<std::string,shared_ptr<LlmInteraction>>> subAgents;  // (tool-call id, sub-agent)
  std::map<std::string,DeferredToolResult::PendingAsyncCall> runningCalls;   // Started in this session
  for( LlmToolCall &call : results.toolCalls() )
  {
    if( call.status != LlmToolCall::CallStatus::Pending )
      continue;

    if( call.sub_agent_conversation )
    {
      subAgents.emplace_back( call.invocationId, call.sub_agent_conversation );
      continue;
    }

    // Still running (e.g., the user showed another spectrum and then came back): wait for its result,
    //  which its callback hands to this round (see resolveResumedAsyncCall()).
    if( call.asyncRunning )
    {
      const LlmTools::SharedTool * const tool = m_tool_registry ? m_tool_registry->getTool( call.toolName ) : nullptr;
      DeferredToolResult::PendingAsyncCall pending;
      pending.toolName = call.toolName;
      pending.timeoutMs = tool ? LlmTools::effective_async_timeout_ms( *tool ) : LlmTools::sm_default_async_timeout_ms;
      pending.deadline = std::chrono::steady_clock::now() + std::chrono::milliseconds( pending.timeoutMs );
      runningCalls[call.invocationId] = pending;
      continue;
    }//if( call.asyncRunning )

    call.status = LlmToolCall::CallStatus::Error;
    call.content = interruptedContent;
    results.asyncToolCompleted().emit( call.invocationId );
  }//for( loop over the round's calls )

  if( subAgents.empty() && runningCalls.empty() )
  {
    sendToolResultsToLLM( convo );
    return;
  }

  // Those that send a request go first, so they are in flight before any that already finished hands
  //  back its summary - which would otherwise see the rest as paused, and stop the round.
  std::stable_partition( begin(subAgents), end(subAgents),
    []( const std::pair<std::string,shared_ptr<LlmInteraction>> &agent ){
      return agent.second->isAwaitingWork();
  } );

  // Wait on the sub-agents and tools again, as executeToolCallsAndSendResults() does when it starts them;
  //  the round, and each sub-agent in it, just need ids no other round or request uses.
  const int roundKey = m_nextRequestId++;
  assert( m_deferredToolResults.find( roundKey ) == end(m_deferredToolResults) );

  DeferredToolResult round;
  round.conversationId = convo->conversationId;
  round.conversation = convo;
  round.roundStart = std::chrono::steady_clock::now();
  round.pendingAsyncCalls = std::move( runningCalls );
  for( size_t i = convo->responses.size(); i > 0; --i )
  {
    const shared_ptr<LlmToolRequest> request = std::dynamic_pointer_cast<LlmToolRequest>( convo->responses[i-1] );
    if( request )
    {
      round.toolRequest = request;
      break;
    }
  }//for( find the round's tool-call turn )

  for( size_t i = 0; i < subAgents.size(); ++i )
    round.subAgentToolCallIds.push_back( m_nextRequestId++ );

  m_deferredToolResults[roundKey] = round;
  updateDeferredSweepTimer();
  updateActivityState();

  for( size_t i = 0; i < subAgents.size(); ++i )
    attachSubAgentCompletion( convo, roundKey, round.subAgentToolCallIds[i], subAgents[i].second,
                              subAgents[i].first );

  std::vector<shared_ptr<LlmInteraction>> failed;
  for( const std::pair<std::string,shared_ptr<LlmInteraction>> &agent : subAgents )
  {
    try
    {
      resumeConversationWork( agent.second );
    }catch( const std::exception &e )
    {
      cerr << "Failed to resume sub-agent " << agent.second->conversationId << ": " << e.what() << endl;
      if( m_history )
        m_history->addErrorMessage( string("Failed to resume this agent: ") + e.what(), "", agent.second,
                                    LlmInteractionError::ErrorType::Unknown );
      failed.push_back( agent.second );
    }//try / catch
  }//for( loop over sub-agents )

  // Now that all are back at work, those that failed are paused on their error, as for a failed request;
  //  and a round left waiting only on paused sub-agents is stopped, for the user to Retry or Cancel Agent.
  for( const shared_ptr<LlmInteraction> &agent : failed )
    handleSubAgentError( agent );
  stopIdleRounds();
  assertDeferredInvariants();
}//resumeToolRound(...)


void LlmInterface::restoreStateMachine( const std::shared_ptr<LlmInteraction> &convo ) const
{
  if( !m_config )
    return;

  const std::vector<LlmConfig::AgentConfig>::const_iterator agent
    = std::find_if( begin(m_config->agents), end(m_config->agents),
                    [&convo]( const LlmConfig::AgentConfig &a ){ return a.type == convo->agent_type; } );
  if( (agent == end(m_config->agents)) || !agent->state_machine )
    return;

  const shared_ptr<AgentStateMachine> machine = agent->state_machine->copy();

  // Replay the workflow transitions it made.
  for( const shared_ptr<LlmInteractionTurn> &turn : convo->responses )
  {
    const LlmToolResults * const results = dynamic_cast<const LlmToolResults *>( turn.get() );
    for( size_t i = 0; results && (i < results->toolCalls().size()); ++i )
    {
      const LlmToolCall &call = results->toolCalls()[i];
      if( (call.toolName != "set_workflow_state") || (call.status != LlmToolCall::CallStatus::Success) )
        continue;

      try
      {
        const json result = json::parse( call.content );
        if( result.value( "success", false ) && result.contains( "new_state" ) && result["new_state"].is_string() )
        {
          const string state = result["new_state"].get<string>();
          if( machine->hasState( state ) )
            machine->transitionTo( state );
        }
      }catch( std::exception & )
      {
        // Not a result we can read; it made no transition we know of.
      }
    }//for( loop over tool calls )
  }//for( loop over turns )

  convo->state_machine = machine;
}//restoreStateMachine(...)


void LlmInterface::abandonInterrupted( const std::shared_ptr<LlmInteraction> &convo, const bool notify )
{
  if( !convo || !convo->interruption.has_value() )
    return;

  if( m_debug_stream )
    (*m_debug_stream) << "Abandoning interrupted conversation " << convo->conversationId << endl;

  json result;
  result["status"] = "cancelled";
  result["error"] = "Interrupted before it finished (InterSpec or the LLM Assistant was closed), and not resumed.";
  result["success"] = false;

  cancel_interrupted_tree( convo, result.dump(), notify );
  finalize_convo_tree( convo, "", /*recordErrorTurn=*/false, notify, m_history.get() );
}//abandonInterrupted(...)


void LlmInterface::abandonInterruptedConversations()
{
  if( !m_history )
    return;

  // A copy, as abandoning emits signals.
  const std::vector<shared_ptr<LlmInteraction>> convos = m_history->getConversations();
  for( const shared_ptr<LlmInteraction> &convo : convos )
    abandonInterrupted( convo );
}//abandonInterruptedConversations()


void LlmInterface::armWatchdog()
{
  // Single-shot restart: stop() then start() so the generous inactivity window begins anew on every
  // outbound request / inbound response / async-tool step.
  if( m_watchdogTimer )
  {
    m_watchdogTimer->stop();
    m_watchdogTimer->start();
  }
}//armWatchdog()


void LlmInterface::disarmWatchdog()
{
  if( m_watchdogTimer )
    m_watchdogTimer->stop();
}//disarmWatchdog()


void LlmInterface::onWatchdogTimeout()
{
  // Only fires if no terminal signal disarmed us within the window.  If nothing is outstanding this
  // is spurious (a race with a just-completed turn) - ignore it.
  if( !hasActiveRequests() )
    return;

  // An async tool call is not a hang until its own deadline, which can be longer than this window
  //  (add_analysis_peaks_for_source allows 15 minutes): at the deadline onDeferredSweep() reports the
  //  call to the model as a tool error, and the turn goes on.  So first report any call already past
  //  its deadline (the sweep only runs every few seconds) - resolving one re-arms this watchdog - and
  //  while a call is still inside its deadline, wait for it rather than fail the whole turn.
  onDeferredSweep();
  if( !hasActiveRequests() || (m_watchdogTimer && m_watchdogTimer->isActive()) )
    return;

  const std::chrono::steady_clock::time_point now = std::chrono::steady_clock::now();
  for( const std::pair<const int, DeferredToolResult> &dr : m_deferredToolResults )
  {
    for( const std::pair<const std::string,DeferredToolResult::PendingAsyncCall> &pa : dr.second.pendingAsyncCalls )
    {
      if( (pa.second.deadline > now) || (pa.second.answered && pa.second.answered->load()) )
      {
        armWatchdog();
        return;
      }
    }//for( each outstanding async call of the round )
  }//for( each outstanding round )

  cerr << "LLM watchdog fired after " << (sm_watchdog_timeout_ms/1000)
       << "s with no terminal signal; forcing conversation failure." << endl;
  if( m_debug_stream )
    (*m_debug_stream) << "LLM watchdog fired after " << (sm_watchdog_timeout_ms/1000)
       << "s with no terminal signal; forcing conversation failure." << endl;

  // Reaching here means something outside the sweep's reach pinned a round (most likely a sub-agent
  // leg, which has no deadline) - so record exactly what was outstanding.  This is the diagnostic's
  // most valuable call site: the other one only runs when an API response arrives, which is precisely
  // what does not happen in that case.
  logOutstandingDeferred( "watchdog" );

  // Abort any in-flight browser fetch(es) so they stop consuming time/tokens (mirrors cancelAll()).
  if( Wt::WApplication *app = Wt::WApplication::instance() )
    app->doJavaScript( "if(window.llmAbortAllRequests) window.llmAbortAllRequests('" + m_instanceId + "');" );

#if( USE_NATIVE_HTTP_CLIENT )
  cancelNativeRequests();
#endif

  // Reuse the orphan-cleanup path: finalizes every in-flight conversation (and nested sub-agents)
  // with an error turn and clears the pending/deferred/summarization bookkeeping.  Defensive
  // try/catch so the terminal emit below always happens even if finalization throws.
  try
  {
    failInFlightConversations(
      "Conversation timed out: no response was produced within the watchdog interval.", true );
  }catch( const std::exception &e )
  {
    cerr << "LLM watchdog cleanup threw: " << e.what() << endl;
    m_pendingRequests.clear();
    m_deferredToolResults.clear();
    m_summarizationPendingConvos.clear();
  }

  emitResponseError();
}//onWatchdogTimeout()


#if( PERFORM_DEVELOPER_CHECKS )
void LlmInterface::assertDeferredInvariants() const
{
  for( const std::pair<const int, DeferredToolResult> &dr : m_deferredToolResults )
  {
    // An entry with nothing outstanding must have been erased and its results sent; leaving one behind
    // is exactly the orphan that blocks the terminal signal forever.
    assert( !dr.second.pendingAsyncCalls.empty() || !dr.second.subAgentToolCallIds.empty() );
    assert( !dr.second.conversationId.empty() );
    // NOTE: deliberately no assert that the invocation ids are non-empty.  They come from the
    // provider's response, and a provider that omits tool-call ids is bad input, not a programming
    // error.  Such a round collapses to a single map entry and can finalize early - the same input
    // already breaks matching results to calls elsewhere, so it is not made worse here.
  }
}//assertDeferredInvariants()
#endif //PERFORM_DEVELOPER_CHECKS


void LlmInterface::logOutstandingDeferred( const char * const context ) const
{
  if( !m_debug_stream || m_deferredToolResults.empty() )
    return;

  const std::chrono::steady_clock::time_point now = std::chrono::steady_clock::now();

  for( const std::pair<const int, DeferredToolResult> &dr : m_deferredToolResults )
  {
    (*m_debug_stream) << "  " << context << ": deferred round requestId=" << dr.first
      << " convo=" << dr.second.conversationId
      << ", " << dr.second.subAgentToolCallIds.size() << " sub-agent(s), "
      << dr.second.pendingAsyncCalls.size() << " async call(s)";

    for( const std::pair<const std::string,DeferredToolResult::PendingAsyncCall> &pa : dr.second.pendingAsyncCalls )
    {
      // Negative once the call is overdue, i.e. waiting to be reaped by the next sweep.
      const long long to_deadline_s = std::chrono::duration_cast<std::chrono::seconds>(
                                        pa.second.deadline - now ).count();
      (*m_debug_stream) << "; [" << pa.second.toolName << " callId=" << pa.first
        << " deadline in " << to_deadline_s << "s]";
    }

    (*m_debug_stream) << endl;
  }//for( each outstanding round )
}//logOutstandingDeferred(...)


void LlmInterface::updateDeferredSweepTimer()
{
  if( !m_deferredSweepTimer )
    return;

  // Only async calls have deadlines, so a round waiting solely on a sub-agent gives the timer nothing
  // to do - and a sub-agent turn can run for minutes.  Do not poll the client for it.
  bool want_running = false;
  for( const std::pair<const int, DeferredToolResult> &dr : m_deferredToolResults )
    want_running = (want_running || !dr.second.pendingAsyncCalls.empty());

  if( want_running == m_deferredSweepTimer->isActive() )
    return;

  if( want_running )
    m_deferredSweepTimer->start();
  else
    m_deferredSweepTimer->stop();
}//updateDeferredSweepTimer()


bool LlmInterface::isAsyncCallOutstanding( const int parentRequestId, const std::string &callId ) const
{
  const std::map<int, DeferredToolResult>::const_iterator pos = m_deferredToolResults.find( parentRequestId );
  if( pos == end(m_deferredToolResults) )
    return false;

  return (pos->second.pendingAsyncCalls.count( callId ) > 0);
}//isAsyncCallOutstanding(...)


void LlmInterface::resolveResumedAsyncCall( const std::shared_ptr<LlmInteraction> &convo, const std::string &callId )
{
  for( const std::pair<const int, DeferredToolResult> &dr : m_deferredToolResults )
  {
    if( (dr.second.pendingAsyncCalls.count( callId ) > 0) && (conversationForRound( dr.second ) == convo) )
    {
      resolveAsyncToolCall( dr.first, callId );  // Can erase the round
      return;
    }
  }//for( loop over deferred rounds )
}//resolveResumedAsyncCall(...)


std::shared_ptr<LlmInteraction> LlmInterface::conversationForRound( const DeferredToolResult &round ) const
{
  // Prefer the held weak_ptr: a sub-agent conversation is only reachable through the parent's tool
  // calls, so the history lookup below cannot find it.  Fall back to the id for a conversation that
  // outlived the weak_ptr (e.g. one rebuilt/reloaded into history).
  const std::shared_ptr<LlmInteraction> convo = round.conversation.lock();
  if( convo )
    return convo;

  return m_history ? m_history->findConversationByConversationId( round.conversationId ) : nullptr;
}//conversationForRound(...)


void LlmInterface::maybeEmitTerminalSignal()
{
  if( m_pendingRequests.empty() && m_deferredToolResults.empty() )
  {
    if( m_debug_stream )
      (*m_debug_stream) << "No pending requests or deferred tools, emitting response received signal" << endl;
    emitConversationFinished();
  }
}//maybeEmitTerminalSignal()


void LlmInterface::finalizeDeferredIfReady( std::map<int, DeferredToolResult>::iterator pos )
{
  const ActivityBatch batch( *this );  // Ending the round and sending its results is one change

  assert( pos != end(m_deferredToolResults) );
  if( pos == end(m_deferredToolResults) )
    return;

  if( !pos->second.pendingAsyncCalls.empty() || !pos->second.subAgentToolCallIds.empty() )
  {
    assertDeferredInvariants();

    // Still waiting on something from this round - if only on sub-agents paused on an error (e.g.,
    //  another of its sub-agents was resumed, and has finished), it is stopped.
    stopIdleRounds( true );
    return;
  }

  // Take what we need before erasing, so a resolution arriving from any driver (async callback,
  // sub-agent completion, sweep) works the same.
  const std::string conversationId = pos->second.conversationId;
  const std::shared_ptr<LlmInteraction> convo = conversationForRound( pos->second );

  // The round's tools are all done; record how long they took before the display sees the next request.
  if( const std::shared_ptr<LlmToolRequest> toolRequest = pos->second.toolRequest.lock() )
    toolRequest->setCallDuration( std::chrono::duration_cast<std::chrono::milliseconds>(
                                    std::chrono::steady_clock::now() - pos->second.roundStart ) );

  m_deferredToolResults.erase( pos );
  updateDeferredSweepTimer();
  assertDeferredInvariants();
  updateActivityState();

  if( !convo )
  {
    // The conversation is gone (cleared/reset/cancelled), so there is nothing to send it back to - but
    // the turn must still terminate rather than sit "Working..." forever.
    if( m_debug_stream )
      (*m_debug_stream) << "Deferred tool round complete, but conversation " << conversationId
        << " no longer exists - not sending results" << endl;

    maybeEmitTerminalSignal();
    return;
  }//if( !convo )

  if( m_debug_stream )
    (*m_debug_stream) << "All async/sub-agent tools complete - sending results to LLM" << endl;

  // The round has already been erased, so a throw here (e.g. buildMessagesArray on a history that
  // will not serialize) would leave nothing outstanding and no signal emitted - and the watchdog
  // deliberately ignores that state (hasActiveRequests() is false), so the turn would never end.
  try
  {
    sendToolResultsToLLM( convo );
  }catch( const std::exception &e )
  {
    cerr << "Failed to send deferred tool results: " << e.what() << endl;
    if( m_debug_stream )
      (*m_debug_stream) << "Failed to send deferred tool results: " << e.what() << endl;

    if( m_history )
      m_history->addErrorMessage( string("Failed to send tool results: ") + e.what(), "", convo,
                                  LlmInteractionError::ErrorType::Unknown );

    // As for a failed request: a sub-agent's parent round waits on it, unless unattended.
    const size_t terminalSignals = m_terminalSignalCount;
    handleSubAgentError( convo );
    emitResponseErrorIfDone( terminalSignals );
  }//try / catch
}//finalizeDeferredIfReady(...)


void LlmInterface::handleSubAgentError( const std::shared_ptr<LlmInteraction> &convo )
{
  if( !convo || (convo->agent_type == AgentType::MainAgent) || convo->finishTime.has_value() )
    return;

  // With a user to pick Retry or Cancel Agent on its error, the sub-agent is paused, and the rounds
  //  waiting on it stopped, so the turn is no longer in flight.
  if( !m_unattended )
  {
    stopIdleRounds();
    return;
  }

  if( m_debug_stream )
    (*m_debug_stream) << "Unattended: ending failed sub-agent " << convo->conversationId
                      << ", and reporting the failure to the agent that invoked it" << endl;

  // Its completion handler reports the Error turn to the parent as a failed tool call, which can
  //  then finalize the parent's round and send its results.
  finish_conversation( convo );
}//handleSubAgentError(...)


void LlmInterface::resolveAsyncToolCall( const int parentRequestId, const std::string &callId )
{
  const ActivityBatch batch( *this );

  const std::map<int, DeferredToolResult>::iterator pos = m_deferredToolResults.find( parentRequestId );
  if( pos == end(m_deferredToolResults) )
  {
    // Legitimate: the round was already finalized, or cleared by an error/reset/cancel.
    if( m_debug_stream )
      (*m_debug_stream) << "Async resolve: no deferred round for parentRequestId=" << parentRequestId
        << " (callId=" << callId << ") - already resolved or cleared" << endl;
    return;
  }//if( no such round )

  const std::map<std::string,DeferredToolResult::PendingAsyncCall>::iterator call_pos
                                                     = pos->second.pendingAsyncCalls.find( callId );
  if( call_pos == end(pos->second.pendingAsyncCalls) )
  {
    // Exactly-once guard: a duplicate callback, or one arriving after the deadline sweep already
    // force-failed this call.  Resolving again would double-send the round's results.
    if( m_debug_stream )
      (*m_debug_stream) << "Async resolve: callId=" << callId << " is not outstanding on round "
        << parentRequestId << " - ignoring duplicate/late resolution" << endl;
    return;
  }//if( call id not outstanding )

  const std::string toolName = call_pos->second.toolName;
  pos->second.pendingAsyncCalls.erase( call_pos );

  // An async tool just made progress; restart the watchdog so a single long-running async tool/sub-agent
  // step cannot trip the inactivity window on its own.
  armWatchdog();

  if( m_debug_stream )
    (*m_debug_stream) << "Async tool complete: " << toolName
      << ", remaining async=" << pos->second.pendingAsyncCalls.size()
      << ", remaining sub-agents=" << pos->second.subAgentToolCallIds.size() << endl;

  finalizeDeferredIfReady( pos );
}//resolveAsyncToolCall(...)


void LlmInterface::onDeferredSweep()
{
  const std::chrono::steady_clock::time_point now = std::chrono::steady_clock::now();

  // Collect first, then resolve: resolveAsyncToolCall() can erase entries from m_deferredToolResults
  // (and re-enter through sendToolResultsToLLM), so we must not hold iterators across it.
  std::vector<std::pair<int,std::string>> overdue;
  for( const std::pair<const int, DeferredToolResult> &dr : m_deferredToolResults )
  {
    for( const std::pair<const std::string,DeferredToolResult::PendingAsyncCall> &pa : dr.second.pendingAsyncCalls )
    {
      // A call that has answered is resolved by its own callback, just after.
      const bool answered = pa.second.answered && pa.second.answered->load();
      if( (pa.second.deadline <= now) && !answered )
        overdue.emplace_back( dr.first, pa.first );
    }
  }//for( each outstanding round )

  for( const std::pair<int,std::string> &call : overdue )
  {
    const std::map<int, DeferredToolResult>::const_iterator pos = m_deferredToolResults.find( call.first );
    if( pos == end(m_deferredToolResults) )
      continue;  // round finalized by an earlier iteration of this loop

    const std::map<std::string,DeferredToolResult::PendingAsyncCall>::const_iterator call_pos
                                                       = pos->second.pendingAsyncCalls.find( call.second );
    if( call_pos == end(pos->second.pendingAsyncCalls) )
      continue;

    const std::string toolName = call_pos->second.toolName;
    const int timeout_s = (call_pos->second.timeoutMs / 1000);
    const std::shared_ptr<LlmInteraction> convo = conversationForRound( pos->second );

    cerr << "LLM async tool '" << toolName << "' (callId=" << call.second << ") did not return within "
         << timeout_s << "s; reporting it to the model as a tool error." << endl;
    if( m_debug_stream )
      (*m_debug_stream) << "Async tool deadline exceeded: " << toolName << " (callId=" << call.second
        << ", round=" << call.first << ") - force-failing so the turn can continue" << endl;

    // Turn the still-Pending placeholder into an error result, exactly as a real error callback would,
    // so the model gets a normal tool error instead of the conversation stalling.
    if( convo )
    {
      LlmToolResults *owningToolResults = nullptr;
      LlmToolCall * const pendingResult = findPendingToolResult( convo, call.second, &owningToolResults );
      if( pendingResult )
      {
        // Stop the tool: set on this thread, so a tool that checks it here before changing the session
        //  makes no change after the model is told the call failed.
        pendingResult->cancelAsync();
        const LlmTools::SharedTool * const tool = m_tool_registry ? m_tool_registry->getTool( toolName ) : nullptr;
        const bool stopped = pendingResult->asyncCancel && tool && tool->stopsWhenCancelled;

        // Shared with the MCP resource so a stuck tool reads the same however it was called; see
        // LlmTools::async_timeout_error_message() for why the wording steers rather than just states.
        nlohmann::json errJson;
        errJson["error"] = LlmTools::async_timeout_error_message( toolName, call_pos->second.timeoutMs, stopped );
        errJson["success"] = false;
        pendingResult->status = LlmToolCall::CallStatus::Error;
        pendingResult->content = errJson.dump();

        if( owningToolResults )
          owningToolResults->asyncToolCompleted().emit( call.second );
      }//if( pendingResult )
    }//if( convo )

    // Finalizes the round if this was its last outstanding call, and (when there is no conversation
    // left to send results to) emits the terminal signal itself - so no extra emit is done here.  A
    // second maybeEmitTerminalSignal() would double-fire conversationFinished, which consumers treat
    // as two completed turns (the MCP prompt queue would resolve the next prompt with this turn's
    // answer, and the benchmark runner would skip a sequence step).
    resolveAsyncToolCall( call.first, call.second );
  }//for( each overdue call )

  updateDeferredSweepTimer();
}//onDeferredSweep()


LlmToolCall *LlmInterface::findPendingToolResult( const std::shared_ptr<LlmInteraction> &convo,
                                                  const std::string &callId,
                                                  LlmToolResults **owner )
{
  if( owner )
    *owner = nullptr;

  if( !convo )
    return nullptr;

  for( const shared_ptr<LlmInteractionTurn> &resp : convo->responses )
  {
    if( resp->type() != LlmInteractionTurn::Type::ToolResult )
      continue;

    LlmToolResults * const toolResResp = dynamic_cast<LlmToolResults *>( resp.get() );
    if( !toolResResp )
      continue;

    for( LlmToolCall &tc : toolResResp->toolCalls() )
    {
      if( tc.invocationId == callId )
      {
        if( owner )
          *owner = toolResResp;
        return &tc;
      }
    }//for( each tool call in this result turn )
  }//for( each response )

  return nullptr;
}//findPendingToolResult(...)


void LlmInterface::emitConversationFinished()
{
  disarmWatchdog();
  updateActivityState();  // e.g., after cancelAll() or a teardown cleared the maps
  m_terminalSignalCount += 1;
  m_conversationFinished.emit();
}//emitConversationFinished()


void LlmInterface::emitResponseError()
{
  disarmWatchdog();
  updateActivityState();
  m_terminalSignalCount += 1;
  m_responseError.emit();
}//emitResponseError()


void LlmInterface::emitResponseErrorIfDone( const size_t terminalSignalsBefore )
{
  if( m_terminalSignalCount != terminalSignalsBefore )
    return;  // The turn already ended

  if( m_pendingRequests.empty() && m_deferredToolResults.empty() )
  {
    if( m_debug_stream )
      (*m_debug_stream) << "Error - nothing pending, emitting error signal" << endl;
    emitResponseError();
  }else if( m_debug_stream )
  {
    // e.g., the tool round of a sub-agent's parent, which waits on the sub-agent being retried
    (*m_debug_stream) << "Error - still have " << m_pendingRequests.size() << " pending requests and "
      << m_deferredToolResults.size() << " deferred tool rounds, not emitting signal yet" << endl;
  }
}//emitResponseErrorIfDone(...)


bool LlmInterface::flushSummarizationQueue()
{
  // Swap out first so makeTrackedApiCall (which does not touch the queue) cannot re-enter into a
  // half-drained queue.
  std::vector<std::weak_ptr<LlmInteraction>> queued;
  queued.swap( m_summarizationPendingConvos );

  bool allSent = true;
  for( const std::weak_ptr<LlmInteraction> &wk : queued )
  {
    shared_ptr<LlmInteraction> pendingUserConvo = wk.lock();
    if( !pendingUserConvo )
      continue;

    if( m_debug_stream )
      (*m_debug_stream) << "=== Sending queued user message after summarization ===" << endl;

    try
    {
      json requestJson = buildMessagesArray( pendingUserConvo );
      std::pair<int,string> request_id_content = makeTrackedApiCall( requestJson, pendingUserConvo );

      if( !pendingUserConvo->responses.empty() )
      {
        std::shared_ptr<LlmInteractionTurn> firstTurn = pendingUserConvo->responses.front();
        if( firstTurn && (firstTurn->type() == LlmInteractionTurn::Type::InitialRequest) )
          firstTurn->setRawContent( std::move(request_id_content.second) );
      }
    }catch( const std::exception &e )
    {
      // Give it an error turn (which can be retried), rather than leave it waiting on a request that
      //  was never sent - and still send the rest.
      cerr << "Failed to send queued message after summarization: " << e.what() << endl;
      if( m_history )
        m_history->addErrorMessage( string("Failed to send the message: ") + e.what(), "", pendingUserConvo,
                                    LlmInteractionError::ErrorType::Unknown );
      allSent = false;
    }//try / catch
  }//for( queued conversations )

  return allSent;
}//flushSummarizationQueue()


void LlmInterface::setBlockToolCalls( bool block )
{
  m_block_tool_calls = block;
}


void LlmInterface::setUnattended( bool unattended )
{
  m_unattended = unattended;
}


void LlmInterface::setPlainCompletion( std::optional<std::string> system_prompt )
{
  m_plainSystemPrompt = std::move( system_prompt );
}


shared_ptr<LlmInteraction> LlmInterface::triggerManualCompaction()
{
  if( !m_history )
    return nullptr;

  // Need at least a few conversations to compact
  const vector<shared_ptr<LlmInteraction>> &convos = m_history->getConversations();
  const size_t numNonSummary = m_history->hasSummary() ? (convos.size() - 1) : convos.size();
  if( numNonSummary < 2 )
    return nullptr;

  // A stopped or interrupted turn can't be resumed once the history it is part of has been summarized.
  abandonStoppedRounds();
  abandonInterruptedConversations();

  const string summarizationPrompt = m_history->buildSummarizationPrompt();
  if( summarizationPrompt.empty() )
    return nullptr;

  if( m_debug_stream )
    (*m_debug_stream) << "=== Manual context compaction triggered ===" << endl;

  return sendCompactionRequest( summarizationPrompt,
    string(sm_compaction_display_prefix) + " Summarizing conversation history..." );
}


shared_ptr<LlmInteraction> LlmInterface::sendCompactionRequest( const string &summarizationPrompt,
                                                                  const string &displayMessage )
{
  assert( m_history && m_config );

  // Create a visible system conversation so the user sees the compaction in the widget
  shared_ptr<LlmInteraction> summarizationConvo
    = m_history->addSystemMessageToMainConversation( displayMessage );

  static const char * const sm_defaultCompactionPrompt =
    "You are a specialized assistant that summarizes conversation history for a nuclear"
    " spectroscopy application (InterSpec). Produce a concise summary that preserves:"
    "\n- Key user questions and the conclusions reached"
    "\n- Important analysis results (nuclide identifications, activity values, shielding estimates)"
    "\n- Tool calls that modified application state (peaks added/removed, sources assigned,"
    " calibration changes) and their outcomes"
    "\n- Any unresolved issues or follow-up items"
    "\nOmit tool call details, intermediate reasoning, and error retries."
    " Focus on what was asked, what was found, and what changed.";

  // m_renderedCompaction holds the config's compaction prompt rendered for the active model, or is
  // empty when none was configured - in which case fall back to the built-in default.
  const string &compactionPrompt = m_renderedCompaction.empty()
    ? string( sm_defaultCompactionPrompt )
    : m_renderedCompaction;

  // Build the request body THROUGH the protocol abstraction so it is valid for the active provider:
  // Anthropic needs a top-level `system` (no system role in messages), OpenAI-Responses needs
  // `input`/`instructions`, and OpenAI-Chat needs a leading system message.  (This was previously
  // hand-built in OpenAI-Chat shape and 400'd on Anthropic and OpenAI-Responses.)  A single plain
  // user message with string content is accepted by all three wire formats.
  json sumMessages = json::array();
  json userMsg;
  userMsg["role"] = "user";
  userMsg["content"] = summarizationPrompt;
  sumMessages.push_back( userMsg );

  const std::vector<NormalizedTool> noTools;
  json sumRequest = m_protocol->buildRequestBody( m_config->llmApi, compactionPrompt,
                                                  sumMessages, noTools, ToolChoice::Auto );

  // Send the summarization request and mark it
  std::pair<int,string> sumReqResult = makeTrackedApiCall( sumRequest, summarizationConvo );

  {
    std::map<int, PendingRequest>::iterator it = m_pendingRequests.find( sumReqResult.first );
    if( it != m_pendingRequests.end() )
      it->second.isSummarizationRequest = true;
  }

  if( m_debug_stream )
    (*m_debug_stream) << "Compaction request sent with ID: " << sumReqResult.first << endl;

  return summarizationConvo;
}


void LlmInterface::setDebugFile( const std::string &filePath )
{
  m_debug_stream = nullptr;
  m_debug_file.reset();

  if( filePath.empty() )
    return;

  m_debug_file = std::make_unique<std::ofstream>( filePath, std::ios::out | std::ios::app );
  if( m_debug_file->is_open() )
  {
    m_debug_stream = m_debug_file.get();
  }else
  {
    std::cerr << "LlmInterface::setDebugFile: failed to open '" << filePath << "'" << std::endl;
    m_debug_file.reset();
  }
}


void LlmInterface::resetWithConfig( const std::shared_ptr<const LlmConfig> &config )
{
  if( !config || !config->llmApi.enabled )
    throw std::logic_error( "LlmInterface::resetWithConfig: config is null or LLM API not enabled" );

  // Create the tool registry first - if this throws, we haven't modified any state yet
  std::shared_ptr<const LlmTools::ToolRegistry> tool_registry
    = make_shared<LlmTools::ToolRegistry>( *config );

  // Finalize any in-flight conversations on the OLD history before swapping it out, so they are not
  // left perpetually in-progress.  (This also clears m_pendingRequests / m_deferredToolResults.)
  // recordErrorTurn=false: the history is about to be replaced, so don't bother emitting turns.
  failInFlightConversations( "Conversation ended: the LLM configuration was reset.", false );
  abandonStoppedRounds( false );

  m_config = config;
  m_tool_registry = tool_registry;
  m_protocol = LlmApiProtocol::create( m_config->llmApi.apiFormat() );

  // Re-render model-dependent instruction text for the newly-adopted model.
  prepareModelInstructions();

  m_history = make_shared<LlmConversationHistory>();
  m_currentConversation.reset();
  m_summarizationPendingConvos.clear();
  m_block_tool_calls = false;  // "clears all conversation state" per the contract
  m_plainSystemPrompt.reset();
  // Deliberately do NOT reset m_nextRequestId: keeping it monotonic across resets prevents a
  // late/stale in-flight response from colliding with a brand-new request's id and being routed
  // into the wrong conversation.

  initDebugLoggingFromConfig();

  updateActivityState();  // failInFlightConversations() cleared the in-flight maps
}


LlmInterface::ConfigChange LlmInterface::classifyConfigChange( const LlmConfig &oldCfg,
                                                               const LlmConfig &newCfg )
{
  try
  {
    if( oldCfg.llmApi.apiFormat() != newCfg.llmApi.apiFormat() )
      return ConfigChange::FormatChanged;

    if( oldCfg.llmApi.model() != newCfg.llmApi.model() )
      return ConfigChange::ModelChanged;

    return ConfigChange::SameModel;
  }catch( const std::exception & )
  {
    // No usable active provider/model on one side - treat as a full reset (the safe choice).
    return ConfigChange::FormatChanged;
  }
}//classifyConfigChange(...)


void LlmInterface::applyConfigPreservingHistory( const std::shared_ptr<const LlmConfig> &config,
                                                 const bool stripReasoning )
{
  if( !config || !config->llmApi.enabled )
    throw std::logic_error( "LlmInterface::applyConfigPreservingHistory: config is null or LLM API not enabled" );

  // Build the tool registry first - if this throws, we haven't modified any state yet.
  std::shared_ptr<const LlmTools::ToolRegistry> tool_registry
    = make_shared<LlmTools::ToolRegistry>( *config );

  // Finalize any in-flight request (it was built with the old config), but KEEP the completed
  // conversation history.  recordErrorTurn=true so a half-finished turn is visibly closed out.
  failInFlightConversations( "Request ended: the LLM settings were updated.", true );

  const bool bothClaude = (is_claude( m_config->llmApi ) && is_claude( config->llmApi )
                           && (m_config->llmApi.apiEndpoint() == config->llmApi.apiEndpoint()));
  m_config = config;
  m_tool_registry = tool_registry;
  m_protocol = LlmApiProtocol::create( m_config->llmApi.apiFormat() );

  // Re-render model-dependent instruction text for the newly-adopted model.
  prepareModelInstructions();

  // Deliberately KEEP m_history and m_currentConversation so the user can continue the conversation.
  m_summarizationPendingConvos.clear();  // any pending summarization used the old config
  m_block_tool_calls = false;
  m_plainSystemPrompt.reset();

  if( stripReasoning && !bothClaude )
    stripReasoningFromHistory();

  initDebugLoggingFromConfig();

  updateActivityState();  // failInFlightConversations() cleared the in-flight maps
}//applyConfigPreservingHistory(...)


void LlmInterface::stripReasoningFromHistory()
{
  if( !m_history )
    return;

  // Clear only the fields that get replayed to the model on the next request (signatures and the
  // OpenRouter/OpenAI reasoning blobs).  Keep thinkingContent so the prior thinking still displays.
  for( const std::shared_ptr<LlmInteraction> &convo : m_history->getConversations() )
  {
    if( !convo )
      continue;
    for( const std::shared_ptr<LlmInteractionTurn> &turn : convo->responses )
    {
      if( !turn )
        continue;
      turn->setThinkingSignature( "" );
      turn->setReasoningContent( "" );
      turn->setReasoningDetails( "" );
    }
  }
}//stripReasoningFromHistory()


void LlmInterface::initDebugLoggingFromConfig()
{
  m_debug_stream = nullptr;
  m_debug_file.reset();

  if( !m_config || m_config->llmApi.debug_file.empty() )
    return;

  const string debug_dest = m_config->llmApi.debug_file;
  if( debug_dest == "stdout" )
  {
    m_debug_stream = &std::cout;
  }else if( debug_dest == "stderr" )
  {
    m_debug_stream = &std::cerr;
  }else
  {
    // Open file for writing
    m_debug_file = std::make_unique<std::ofstream>( debug_dest, std::ios::out | std::ios::app );
    if( m_debug_file->is_open() )
    {
      m_debug_stream = m_debug_file.get();
    }else
    {
      std::cerr << "Warning: Failed to open debug log file: " << debug_dest << std::endl;
    }
  }
}//initDebugLoggingFromConfig()


std::shared_ptr<const LlmTools::ToolRegistry> LlmInterface::toolRegistry()
{
  return m_tool_registry;
}


shared_ptr<LlmInteraction> LlmInterface::sendUserMessage( const std::string &message,
                                                          vector<LlmToolCall::ImageContent> images )
{
  if( !isConfigured() )
    throw std::logic_error( "LLM interface is not properly configured" );

  if( m_debug_stream )
  {
    (*m_debug_stream) << "User message: " << message << endl;
    if( !images.empty() )
      (*m_debug_stream) << "  (with " << images.size() << " attached image(s))" << endl;
  }

  // Moving on to a new question ends any turn stopped on a paused sub-agent, or interrupted.
  abandonStoppedRounds();
  abandonInterruptedConversations();

  // Add to history FIRST to ensure it's there before any async responses
  shared_ptr<LlmInteraction> convo = images.empty()
    ? m_history->addUserMessageToMainConversation( message )
    : m_history->addUserMessageToMainConversation( message, std::move( images ) );
  assert( convo );
  if( m_debug_stream )
    (*m_debug_stream) << "Starting new conversation with ID: " << convo->conversationId << endl;

  // Initialize state machine if the agent has one
  //initializeStateMachineForConversation( convo );

  // Debug: Show what's actually in history
  if( m_debug_stream )
  {
    (*m_debug_stream) << "Added user message to history. History now has " << m_history->getConversations().size() << " conversations" << endl;
    (*m_debug_stream) << "Current history contents:" << endl;
    
    for (size_t i = 0; i < m_history->getConversations().size(); ++i) {
      const auto& conv = m_history->getConversations()[i];
      string typeStr;
      switch (conv->type) {
        case LlmInteraction::Type::User: typeStr = "user"; break;
        case LlmInteraction::Type::System: typeStr = "system"; break;
      }
      
      // Get content from InitialRequest
      string contentPreview;
      if( !conv->responses.empty() && conv->responses.front()->type() == LlmInteractionTurn::Type::InitialRequest )
      {
        const LlmInteractionInitialRequest *initialReq = dynamic_cast<const LlmInteractionInitialRequest*>(conv->responses.front().get());
        if( initialReq )
          contentPreview = initialReq->content();
      }
      
      const string preview = contentPreview.length() > 50 ? contentPreview.substr(0, 50) + "..." : contentPreview;
      (*m_debug_stream) << "  " << i << ". " << typeStr << ": " << preview << " (responses: " << conv->responses.size() << ")" << endl;
    }
  }//if( m_debug_stream )
  
  // Check if context summarization is needed before building the request
  const int contextLimit = m_config ? m_config->llmApi.contextLengthLimit() : 0;
  if( (contextLimit > 0) && m_history->shouldSummarize( static_cast<size_t>( contextLimit ) ) )
  {
    if( m_debug_stream )
      (*m_debug_stream) << "=== Context summarization triggered ===" << endl;

    const string summarizationPrompt = m_history->buildSummarizationPrompt();

    if( !summarizationPrompt.empty() )
    {
      // Queue the user's real conversation; it is sent after summarization completes.  If a
      // compaction is already in flight (queue non-empty), just queue behind it rather than starting
      // (and racing) a second compaction - this also avoids dropping the previously queued message.
      const bool alreadyCompacting = !m_summarizationPendingConvos.empty();
      m_summarizationPendingConvos.push_back( convo );

      if( !alreadyCompacting )
      {
        try
        {
          sendCompactionRequest( summarizationPrompt, string(sm_compaction_display_prefix)
                                 + " Summarizing older conversation history to manage context length..." );
        }catch( ... )
        {
          // Nothing is in flight to send it after, so dont leave it queued; see activityState().
          m_summarizationPendingConvos.pop_back();
          throw;
        }
      }//if( !alreadyCompacting )

      return convo;
    }
  }//if( context summarization needed )

  // Build API request (buildMessagesArray will include the message from history + current message)
  json requestJson = buildMessagesArray( convo );

  // Make tracked API call
  std::pair<int,std::string> request_id_content = makeTrackedApiCall( requestJson, convo );

  if( m_debug_stream )
    (*m_debug_stream) << "Sent user message with request ID: " << request_id_content.first << endl;

  // Store raw JSON request in the InitialRequest turn's rawContent field
  if( !convo->responses.empty() )
  {
    std::shared_ptr<LlmInteractionTurn> firstTurn = convo->responses.front();
    if( firstTurn && firstTurn->type() == LlmInteractionTurn::Type::InitialRequest )
      firstTurn->setRawContent( std::move(request_id_content.second) );
  }

  return convo;
}

void LlmInterface::sendSystemMessage( const std::string &message )
{
  if( !isConfigured() )
    throw std::runtime_error("LLM interface is not properly configured");
  
  if( m_debug_stream )
    (*m_debug_stream) << "System message: " << message << endl;

  abandonStoppedRounds();  // As for sendUserMessage()
  abandonInterruptedConversations();

  std::shared_ptr<LlmInteraction> convo = m_history->addSystemMessageToMainConversation( message );

  // Initialize state machine if the agent has one
  //initializeStateMachineForConversation( convo );

  // Build API request (marked as system-generated)
  json requestJson = buildMessagesArray( convo );
  
  // Make tracked API call
  std::pair<int,std::string> request_id_content = makeTrackedApiCall( requestJson, convo );
  if( m_debug_stream )
    (*m_debug_stream) << "Sent system message with request ID: " << request_id_content.first << endl;

  // Store raw JSON request in the InitialRequest turn's rawContent field
  if( !convo->responses.empty() )
  {
    std::shared_ptr<LlmInteractionTurn> firstTurn = convo->responses.front();
    if( firstTurn && firstTurn->type() == LlmInteractionTurn::Type::InitialRequest )
      firstTurn->setRawContent( std::move(request_id_content.second) );
  }
}


std::shared_ptr<LlmConversationHistory> LlmInterface::getHistory() const {
  return m_history;
}

void LlmInterface::setHistory(std::shared_ptr<LlmConversationHistory> history) {
  m_history = history ? history : std::make_shared<LlmConversationHistory>();
}

std::shared_ptr<const LlmConfig> LlmInterface::config() const
{
  return m_config;
}


bool LlmInterface::isConfigured() const {
  return (m_config && m_config->llmApi.isConfigured());
}


Wt::Signal<>& LlmInterface::conversationFinished() {
  return m_conversationFinished;
}

Wt::Signal<>& LlmInterface::responseError() {
  return m_responseError;
}


LlmInterface::ActivityState LlmInterface::activityState() const
{
  if( !m_pendingRequests.empty() )
    return ActivityState::AwaitingLlm;
  if( !m_deferredToolResults.empty() )
    return ActivityState::RunningTools;
  return ActivityState::Idle;
}//activityState()


Wt::Signal<LlmInterface::ActivityState> &LlmInterface::activityChanged()
{
  return m_activityChanged;
}


void LlmInterface::updateActivityState()
{
  if( m_activityBatchDepth > 0 )
    return;  // The outermost ActivityBatch calls us again when it ends

  const ActivityState state = activityState();
  if( state == m_lastActivityState )
    return;

  m_lastActivityState = state;
  m_activityChanged.emit( state );
}//updateActivityState()


LlmInterface::ActivityBatch::ActivityBatch( LlmInterface &llm )
  : m_llm( llm )
{
  m_llm.m_activityBatchDepth += 1;
}


LlmInterface::ActivityBatch::~ActivityBatch()
{
  m_llm.m_activityBatchDepth -= 1;
  assert( m_llm.m_activityBatchDepth >= 0 );
  if( m_llm.m_activityBatchDepth > 0 )
    return;

  // In a destructor, so dont let a listener's exception escape.
  try
  {
    m_llm.updateActivityState();
  }catch( const std::exception &e )
  {
    cerr << "LlmInterface::ActivityBatch: activityChanged listener threw: " << e.what() << endl;
  }catch( ... )
  {
    cerr << "LlmInterface::ActivityBatch: activityChanged listener threw" << endl;
  }
}//~ActivityBatch()


std::optional<LlmInterface::InFlightWait>
LlmInterface::inFlightWait( const std::shared_ptr<const LlmInteraction> &convo ) const
{
  if( !convo )
    return std::nullopt;

  for( const std::pair<const int, PendingRequest> &pr : m_pendingRequests )
  {
    if( pr.second.conversation.lock() == convo )
    {
      InFlightWait wait;
      wait.turn = pr.second.requestTurn.lock();
      wait.since = pr.second.sendTime;
      return wait;
    }
  }//for( pending requests )

  for( const std::pair<const int, DeferredToolResult> &dr : m_deferredToolResults )
  {
    if( conversationForRound( dr.second ) == convo )
    {
      InFlightWait wait;
      wait.runningTools = true;
      wait.turn = dr.second.toolRequest.lock();
      wait.since = dr.second.roundStart;
      return wait;
    }
  }//for( deferred tool rounds )

  return std::nullopt;
}//inFlightWait(...)

bool LlmInterface::isRequestPending(int requestId) const {
  return m_pendingRequests.find(requestId) != m_pendingRequests.end();
}


/** Sanitize a tool name by removing angle brackets and any characters after them.
 
 Some LLM models return tool names with extra characters in angle brackets, like
 "get_identified_sources<|channel|>" when it should be "get_identified_sources".
 This function removes the angle bracket and everything after it, then trims whitespace.
 
 @param toolName The potentially malformed tool name
 @return Sanitized tool name
 */
static std::string sanitizeToolName( const std::string &toolName )
{
  std::string result = toolName;
  
  // Find the first '<' character
  const size_t pos = result.find( '<' );
  if( pos != std::string::npos )
  {
    // Remove '<' and everything after it
    result = result.substr( 0, pos );
  }
  
  // Trim whitespace
  SpecUtils::trim( result );
  
  return result;
}


/** Resolve a tool name case-insensitively against the tool registry.

 Some LLMs return tool names in uppercase (e.g., GET_UNIDENTIFIED_PEAKS) when the actual
 registered tool name is lowercase (get_unidentified_peaks).  This function tries to find
 the correct registered name.

 @param candidateName The tool name to resolve (may be any case)
 @param registry The tool registry to look up against
 @return The matching registered tool name if found, or the original candidateName unchanged
 */
static std::string resolveToolNameCaseInsensitive( const std::string &candidateName,
                                                    const LlmTools::ToolRegistry &registry )
{
  // Fast path: exact match
  if( registry.getTool( candidateName ) )
    return candidateName;

  // Try simple lowercase (covers the common UPPERCASE -> lowercase case)
  const std::string lowered = SpecUtils::to_lower_ascii_copy( candidateName );
  if( registry.getTool( lowered ) )
    return lowered;

  // Full case-insensitive search as fallback
  for( const auto &entry : registry.getTools() )
  {
    if( SpecUtils::iequals_ascii( entry.first, candidateName ) )
      return entry.first;
  }

  return candidateName;
}//resolveToolNameCaseInsensitive


static size_t find_closing_fence( const std::string &text, const size_t start );
static bool fence_is_in_string( const std::string &text, const std::string &json, const size_t fence );


/** Extract JSON from a markdown code fence if one is present.

 LLMs frequently wrap their JSON output in triple-backtick blocks, e.g.:
   ```json
   { ... }
   ```
 This function strips the fence and returns the inner content.  If no
 recognisable fence is found, the original string is returned unchanged.
 **/
static std::string extractFromMarkdown( const std::string &s )
{
  // Look for ```json or ``` followed by content and a closing ```.
  // We try the labelled variant first, then unlabelled.
  static const std::string patterns[] = { "```json", "```JSON", "```" };
  for( const std::string &fence : patterns )
  {
    const size_t start = s.find( fence );
    if( start == std::string::npos )
      continue;

    const size_t contentStart = start + fence.size();
    // Skip the newline immediately after the opening fence
    size_t bodyStart = contentStart;
    while( bodyStart < s.size() && (s[bodyStart] == '\r' || s[bodyStart] == '\n') )
      ++bodyStart;

    const size_t closePos = find_closing_fence( s, contentStart );
    if( closePos == std::string::npos )
      continue;

    // For the unlabelled fence we need the body to look like JSON
    std::string body = s.substr( bodyStart, closePos - bodyStart );
    // Trim trailing whitespace from body
    const size_t lastNonSpace = body.find_last_not_of( " \t\r\n" );
    if( lastNonSpace != std::string::npos )
      body = body.substr( 0, lastNonSpace + 1 );

    if( body.empty() )
      continue;

    // For the unlabelled fence, require the body to start with { or [
    if( fence == "```" && body[0] != '{' && body[0] != '[' )
      continue;

    if( fence_is_in_string( s, body, closePos ) )
      continue;

    return body;
  }

  return s;
}//extractFromMarkdown(...)


/** Insert missing commas between object fields and array elements.

 Some LLMs omit the comma separator between fields, e.g.:
   { "a": 1
     "b": 2 }
 This function does a line-by-line pass and inserts a trailing comma on lines
 that end with a complete JSON value when the next non-empty line is neither
 a closing delimiter nor already preceded by one.

 Only operates on multi-line input; single-line JSON is returned unchanged
 because the regex approach needed there risks corrupting string values.
 **/
static std::string fixMissingCommas( const std::string &s )
{
  // Only attempt for multi-line strings
  if( s.find('\n') == std::string::npos )
    return s;

  // Split into lines
  std::vector<std::string> lines;
  {
    std::istringstream stream( s );
    std::string line;
    while( std::getline( stream, line ) )
      lines.push_back( line );
  }

  int depth = 0;
  std::vector<std::string> result;
  result.reserve( lines.size() );

  for( size_t li = 0; li < lines.size(); ++li )
  {
    const std::string &line = lines[li];

    // Process the line to track depth and find where it ends structurally
    std::string processed;
    bool inStr = false;
    bool esc = false;
    for( const char c : line )
    {
      if( esc ) { esc = false; processed += c; continue; }
      if( c == '\\' && inStr ) { esc = true; processed += c; continue; }
      if( c == '"' ) { inStr = !inStr; processed += c; continue; }
      if( !inStr )
      {
        if( c == '{' || c == '[' ) ++depth;
        else if( c == '}' || c == ']' ) --depth;
      }
      processed += c;
    }

    // Determine trimmed content
    const size_t trimStart = processed.find_first_not_of( " \t\r\n" );
    const size_t trimEnd   = processed.find_last_not_of( " \t\r\n" );
    const std::string trimmed = (trimStart == std::string::npos)
                                ? "" : processed.substr( trimStart, trimEnd - trimStart + 1 );

    // Lines that already have a comma, colon, or open-delimiter don't need one
    if( trimmed.empty()
        || trimmed.back() == ','
        || trimmed.back() == ':'
        || trimmed.back() == '{'
        || trimmed.back() == '[' )
    {
      result.push_back( processed );
      continue;
    }

    bool needsComma = false;
    if( depth > 0 && li + 1 < lines.size() )
    {
      // Find next non-empty line
      size_t nextLi = li + 1;
      while( nextLi < lines.size() )
      {
        const size_t ns = lines[nextLi].find_first_not_of( " \t\r\n" );
        if( ns != std::string::npos )
          break;
        ++nextLi;
      }

      if( nextLi < lines.size() )
      {
        const size_t ns = lines[nextLi].find_first_not_of( " \t\r\n" );
        const char nextFirst = (ns != std::string::npos) ? lines[nextLi][ns] : '\0';
        if( nextFirst != '\0' && nextFirst != '}' && nextFirst != ']' )
        {
          // Current line ends with a complete value?
          const char last = trimmed.back();
          const bool endsWithValue = (last == '"' || last == '}' || last == ']'
                                      || (last >= '0' && last <= '9'));
          // Also check for boolean/null endings
          const bool endsWithKeyword = (trimmed.size() >= 4
                                        && (trimmed.substr( trimmed.size() - 4 ) == "true"
                                            || trimmed.substr( trimmed.size() - 4 ) == "null"))
                                       || (trimmed.size() >= 5
                                           && trimmed.substr( trimmed.size() - 5 ) == "false");
          if( endsWithValue || endsWithKeyword )
            needsComma = true;
        }
      }
    }

    if( needsComma )
      result.push_back( processed + "," );
    else
      result.push_back( processed );
  }//for( lines )

  std::string out;
  out.reserve( s.size() + lines.size() );
  for( size_t i = 0; i < result.size(); ++i )
  {
    if( i > 0 )
      out += '\n';
    out += result[i];
  }
  return out;
}//fixMissingCommas(...)


/** Sanitize a JSON string to make it more likely to parse successfully.

 This function attempts to fix common JSON formatting issues:
 - Trims leading and trailing whitespace
 - Removes BOM (Byte Order Mark) if present
 - Replaces invalid UTF-8 sequences
 - Strips null bytes

 @param jsonStr The potentially malformed JSON string
 @return Sanitized JSON string
 */
static std::string sanitizeJsonString( const std::string &jsonStr )
{
  std::string result = jsonStr;

  // Trim leading and trailing whitespace
  SpecUtils::trim( result );

  // Remove UTF-8 BOM if present
  if( result.size() >= 3 &&
      static_cast<unsigned char>(result[0]) == 0xEF &&
      static_cast<unsigned char>(result[1]) == 0xBB &&
      static_cast<unsigned char>(result[2]) == 0xBF )
  {
    result = result.substr(3);
  }

  // Remove null bytes which can cause parse failures
  result.erase( std::remove(result.begin(), result.end(), '\0'), result.end() );

  // Extract JSON from markdown code fences (e.g. ```json ... ```) that LLMs emit.
  // Only do this if the input doesn't already look like valid JSON - otherwise we might
  // incorrectly match backticks that appear inside JSON string values.
  if( !result.empty() && result[0] != '{' && result[0] != '[' )
  {
    result = extractFromMarkdown( result );
    SpecUtils::trim( result );  // re-trim after extraction
  }

  // If the string doesn't start with a valid JSON value character, strip leading garbage
  // until we reach one.  This handles LLM artefacts like "<tool_call>{...}" or other
  // non-JSON prefixes that some models emit before the actual payload.
  // Valid JSON root characters: '{', '[', '"', digit, '-', 't'(rue), 'f'(alse), 'n'(ull).
  // For the search we only anchor on '{', '[', '"' since digits/letters are too likely
  // to appear inside the garbage prefix itself (e.g. "<foo1>{...}").
  if( !result.empty() )
  {
    const char first = result[0];
    const bool isValidJsonStart = (first == '{' || first == '[' || first == '"'
                                   || first == '-' || (first >= '0' && first <= '9')
                                   || first == 't' || first == 'f' || first == 'n');
    if( !isValidJsonStart )
    {
      const size_t jsonStart = result.find_first_of( "{[\"" );
      if( jsonStart != std::string::npos )
        result = result.substr( jsonStart );
      // If no recognisable JSON start is found, leave result as-is and let parsing fail.
    }
  }

  // Replace any invalid UTF-8 sequences
  // This is a simple implementation that handles common cases
  std::string cleaned;
  cleaned.reserve( result.size() );

  for( size_t i = 0; i < result.size(); ++i )
  {
    unsigned char c = static_cast<unsigned char>(result[i]);

    // Valid single-byte UTF-8 (ASCII)
    if( c < 0x80 )
    {
      cleaned += c;
      continue;
    }

    // Check for valid multi-byte UTF-8 sequences
    size_t seqLen = 0;
    if( (c & 0xE0) == 0xC0 ) seqLen = 2;      // 110xxxxx
    else if( (c & 0xF0) == 0xE0 ) seqLen = 3; // 1110xxxx
    else if( (c & 0xF8) == 0xF0 ) seqLen = 4; // 11110xxx

    if( seqLen > 0 && i + seqLen <= result.size() )
    {
      // Verify continuation bytes (10xxxxxx)
      bool validSeq = true;
      for( size_t j = 1; j < seqLen; ++j )
      {
        unsigned char cont = static_cast<unsigned char>(result[i + j]);
        if( (cont & 0xC0) != 0x80 )
        {
          validSeq = false;
          break;
        }
      }

      if( validSeq )
      {
        // Copy the valid UTF-8 sequence
        for( size_t j = 0; j < seqLen; ++j )
          cleaned += result[i + j];
        i += seqLen - 1;
        continue;
      }
    }

    // Invalid UTF-8 sequence - skip this byte and continue
    // (nlohmann::json will handle it or we'll get a parse error)
  }

  return cleaned;
}//sanitizeJsonString(...)


/** Attempt to repair structurally incomplete JSON.

 This function tries to make incomplete JSON parseable by:
 - Inserting missing commas between object fields / array elements
 - Closing unclosed string literals
 - Adding missing closing braces/brackets

 The function performs a single-pass scan to track JSON structure state and
 appends missing closing delimiters at the end. It handles:
 - Escape sequences (backslash handling)
 - Nested braces and brackets
 - String delimiters

 @param jsonStr The potentially incomplete JSON string (already sanitized)
 @param repairLog Optional output parameter describing repairs made
 @return Repaired JSON string (may still be unparseable if issues are complex)
 */
static std::string repairIncompleteJson( const std::string &jsonStr,
                                         std::string *repairLog )
{
  if( jsonStr.empty() )
    return jsonStr;

  std::string result = jsonStr;

  // Fix missing commas between object fields / array elements before the
  // closing-delimiter pass, since the latter doesn't care about commas.
  result = fixMissingCommas( result );

  // Track JSON structure state
  bool inString = false;
  bool escaped = false;
  std::stack<char> structureStack;  // Track { and [ characters

  // Scan through the string to track state
  for( size_t i = 0; i < jsonStr.length(); ++i )
  {
    const char c = jsonStr[i];

    if( escaped )
    {
      // Previous character was backslash, so this character is escaped
      escaped = false;
      continue;
    }

    if( c == '\\' )
    {
      // Mark next character as escaped
      escaped = true;
      continue;
    }

    if( c == '"' )
    {
      // Toggle string state (only if not escaped)
      inString = !inString;
      continue;
    }

    // Only track structure characters when not inside a string
    if( !inString )
    {
      if( c == '{' || c == '[' )
      {
        structureStack.push( c );
      }
      else if( c == '}' )
      {
        // Pop matching opening brace if present
        if( !structureStack.empty() && structureStack.top() == '{' )
          structureStack.pop();
      }
      else if( c == ']' )
      {
        // Pop matching opening bracket if present
        if( !structureStack.empty() && structureStack.top() == '[' )
          structureStack.pop();
      }
    }
  }

  // Now append missing closing delimiters
  std::vector<std::string> repairs;

  // Close unclosed string first
  if( inString )
  {
    result += '"';
    repairs.push_back( "Added missing closing quote" );
  }

  // Close unclosed structures (in reverse order - LIFO)
  int braceCount = 0;
  int bracketCount = 0;

  while( !structureStack.empty() )
  {
    const char opener = structureStack.top();
    structureStack.pop();

    if( opener == '{' )
    {
      result += '}';
      braceCount++;
    }
    else if( opener == '[' )
    {
      result += ']';
      bracketCount++;
    }
  }

  if( braceCount > 0 )
  {
    repairs.push_back( std::to_string(braceCount) + " closing brace(s)" );
  }

  if( bracketCount > 0 )
  {
    repairs.push_back( std::to_string(bracketCount) + " closing bracket(s)" );
  }

  // Build repair log if requested
  if( repairLog && !repairs.empty() )
  {
    *repairLog = "Added: ";
    for( size_t i = 0; i < repairs.size(); ++i )
    {
      if( i > 0 )
        *repairLog += ", ";
      *repairLog += repairs[i];
    }
  }

  return result;
}//repairIncompleteJson(...)


/** Parse JSON string with lenient preprocessing.

 This function sanitizes the input string to handle common formatting issues
 (whitespace, BOM, invalid UTF-8, null bytes) before parsing. This makes parsing
 more robust when dealing with potentially malformed JSON from external sources.

 @param jsonStr The JSON string to parse
 @return Parsed JSON object
 @throws nlohmann::json::parse_error if parsing fails after sanitization
 */
static nlohmann::json parseLenientJson( const std::string &jsonStr )
{
  const std::string sanitized = sanitizeJsonString( jsonStr );
  return LlmTools::parse_json( sanitized );
}//parseLenientJson(...)


/** How far a JSON object or array, that is within some other text, goes; see json_extent(...). */
struct JsonExtent
{
  size_t end = 0;         // One past its closing bracket; or if not closed, where it was found not to be
  bool closed = false;
  bool in_string = false; // If not closed, if the text ended within a string
};//struct JsonExtent


/** Finds the end of the object or array whose opening bracket is at `start` of `text`.

 If it is never closed, it ends at the first `terminator` that is not in a string (by default a closing parenthesis, which
 JSON can not have, but the call of a function does), or else at the end of the text.
 */
static JsonExtent json_extent( const std::string &text, const size_t start, const std::string &terminator = ")" )
{
  assert( (start < text.size()) && ((text[start] == '{') || (text[start] == '[')) );
  assert( !terminator.empty() );

  const char openChar  = text[start];
  const char closeChar = (openChar == '{') ? '}' : ']';
  size_t depth = 0;
  bool escaped = false;

  JsonExtent answer;
  for( answer.end = start; answer.end < text.size(); ++answer.end )
  {
    const char c = text[answer.end];
    if( escaped )
    {
      escaped = false;
    }else if( answer.in_string )
    {
      if( c == '\\' )
        escaped = true;
      else if( c == '"' )
        answer.in_string = false;
    }else if( c == '"' )
    {
      answer.in_string = true;
    }else if( c == openChar )
    {
      ++depth;
    }else if( c == closeChar )
    {
      --depth;
      if( depth == 0 )
      {
        ++answer.end;
        answer.closed = true;
        break;
      }
    }else if( (c == terminator[0]) && (text.compare( answer.end, terminator.size(), terminator ) == 0) )
    {
      break;
    }
  }//for( loop over characters )

  return answer;
}//json_extent(...)


/** Finds the ``` that ends the code block whose contents (which may still have a "json" label) start at `start` of `text`;
 returns npos if there is none.  If the block has JSON, a ``` within one of its strings is not the end of it, also if the
 JSON lacks its closing bracket.
 */
static size_t find_closing_fence( const std::string &text, const size_t start )
{
  const bool labelled = SpecUtils::istarts_with( text.substr( start, 4 ), "json" );
  const size_t body = text.find_first_not_of( " \t\r\n", start + (labelled ? 4 : 0) );
  if( (body != std::string::npos) && ((text[body] == '{') || (text[body] == '[')) )
  {
    const JsonExtent extent = json_extent( text, body, "```" );
    if( extent.closed || (extent.end < text.size()) )
      return text.find( "```", extent.end );
  }

  return text.find( "```", start );
}//find_closing_fence(...)


/** If the ``` at `fence` of `text`, which find_closing_fence(...) gave as the end of a block with `json`, may be part of a string, as
 the JSON ends within one there, although the text goes on.
 */
static bool fence_is_in_string( const std::string &text, const std::string &json, const size_t fence )
{
  const char * const space = " \t\r\n";
  const size_t start = json.find_first_of( "{[" );
  const size_t next = text.find_first_not_of( space, fence + 3 );
  if( (start == std::string::npos) || (next == std::string::npos) || !json_extent( json, start ).in_string )
    return false;

  // If the string is closed further on, then the ``` is within it.
  if( !json_extent( json + text.substr( fence ), start, "```" ).in_string )
    return true;

  // Or else a closing quote was left off; then the block ends here if the ``` comes after a bracket, and is the last thing on its line.
  const char last = json[json.find_last_not_of( space )];
  return ((last != '}') && (last != ']')) || (text.find( '\n', fence ) > next);
}//fence_is_in_string(...)


/** If `json` stops part way through an object or array, right after a digit of a number - which then may be missing its
 other digits.
 */
static bool stops_in_number( const std::string &json )
{
  const size_t start = json.find_first_of( "{[" );
  const size_t last = json.find_last_not_of( " \t\r\n" );
  if( (start == std::string::npos) || (json[last] < '0') || (json[last] > '9') )
    return false;

  const JsonExtent extent = json_extent( json, start );
  return !extent.closed && !extent.in_string && (extent.end == json.size());
}//stops_in_number(...)


static nlohmann::json lenientlyParseJson( const std::string &jsonStr )
{
  // Phase 0: try as original string - this will catch most input
  try
  {
    return LlmTools::parse_json( jsonStr );
  }catch( std::exception & )
  {
    
  }
  
  // Phase 1: Sanitize the string
  const std::string sanitized = sanitizeJsonString( jsonStr );

  // Phase 2: Try parsing sanitized JSON (fast path)
  try
  {
    return LlmTools::parse_json( sanitized );
  }catch( const nlohmann::json::parse_error &e )
  {
    // Phase 3: If the trimmed string starts with '{' or '[', strip any trailing
    // junk after the matching closing bracket (e.g. " <|call|>" appended by some LLMs).
    // Only attempt this when the top-level structure is an object or array so we
    // don't accidentally truncate a plain-string value.
    const size_t firstNonSpace = sanitized.find_first_not_of( " \t\r\n" );
    if( (firstNonSpace != std::string::npos)
        && ((sanitized[firstNonSpace] == '{') || (sanitized[firstNonSpace] == '[')) )
    {
      const JsonExtent extent = json_extent( sanitized, firstNonSpace );
      if( extent.closed && (extent.end < sanitized.size()) )
      {
        // There is trailing content after the closing bracket - try truncating it.
        const std::string truncated = sanitized.substr( firstNonSpace, extent.end - firstNonSpace );
        try
        {
          return LlmTools::parse_json( truncated );
        }
        catch( ... )
        {
          // Truncation didn't help; fall through to repair logic.
        }
      }
    } //if top-level object or array

    // Phase 5: Attempt structural repair
    std::string repairLog;
    const std::string repaired = repairIncompleteJson( sanitized, &repairLog );

#if( PERFORM_DEVELOPER_CHECKS )
    if( !repairLog.empty() )
    {
      const string msg = "=== JSON Repair Attempted ===\n"
      "Original: " + sanitized.substr( 0, 200 )
      + string(sanitized.length() > 200 ? "...\n" : "\n")
      + "Repairs: " + repairLog + "\n"
      "Repaired: " + repaired.substr( 0, 200 )
      + string(repaired.length() > 200 ? "...\n" : "\n")
      + "=============================";
      
      cout << msg << endl;
      //if( m_debug_stream )
      //  (*m_debug_stream) << msg << endl;
    }
#endif

    // Phase 6: Try parsing repaired JSON
    try
    {
      return LlmTools::parse_json( repaired );
    }
    catch( const nlohmann::json::parse_error &e2 )
    {
      // Repair didn't help - throw original error for better diagnostics
      throw e;
    }
  }
}



/** A tool call written in the text of a reply, by a model that does not make tool calls of its own. */
struct TextToolCall
{
  std::string name;
  std::string arguments;      // JSON as the model wrote it, so it may need to be repaired
  size_t begin = 0, end = 0;  // Where in the text it is
  bool closed = true;         // False if the text ends before the arguments do
  bool incomplete = false;    // If the arguments stop part way through a string, although the text goes on
};//struct TextToolCall


/** Gets the tool and its arguments from the JSON of a call, like `{"name": "get_peaks", "arguments": {...}}`.
 Returns false if it does not name a tool.
 */
static bool tool_call_from_json( const nlohmann::json &item, TextToolCall &call )
{
  const bool nested = item.is_object() && item.contains("function") && item["function"].is_object();
  const nlohmann::json &def = nested ? item["function"] : item;
  if( !def.is_object() )
    return false;

  // Of these keys, the last one there is gets used
  for( const char * const key : { "tool", "name" } )
  {
    if( def.contains(key) && def[key].is_string() )
      call.name = def[key].get<std::string>();
  }

  call.arguments = "{}";
  for( const char * const key : { "parameters", "params", "arguments" } )
  {
    if( def.contains(key) )
      call.arguments = def[key].is_string() ? def[key].get<std::string>() : def[key].dump();
  }

  return !call.name.empty();
}//tool_call_from_json(...)


/** If `item` is what a tool is, as opposed to a call of it, like `{"name": "get_peaks", "description": "...", "parameters": {...}}`.
 A call can have a description too, but then next to its arguments.
 */
static bool is_tool_definition( const nlohmann::json &item )
{
  const auto has = [&item]( const char * const key ) -> bool {
    return item.contains(key) || (item.contains("function") && item["function"].contains(key));
  };

  return has("description") && !has("arguments") && !has("params");
}//is_tool_definition(...)


/** Finds the calls of known tools in the ```json ... ``` blocks of `text`; some models (e.g., GPT-OSS) write them there. */
static std::vector<TextToolCall> find_fenced_tool_calls( const std::string &text, const LlmTools::ToolRegistry &registry )
{
  std::vector<TextToolCall> calls;

  size_t open = text.find( "```" );
  while( open != std::string::npos )
  {
    const size_t close = find_closing_fence( text, open + 3 );
    if( close == std::string::npos )
      break;

    const size_t end = close + 3;
    const std::string block = text.substr( open, end - open );
    const std::string body = extractFromMarkdown( block );
    nlohmann::json items = nlohmann::json::array();
    try
    {
      if( body != block )
        items = lenientlyParseJson( body );
    }catch( const std::exception & )
    {
      // Not JSON, so not a tool call
    }

    if( !items.is_array() )
      items = nlohmann::json::array( { items } );

    // If the reply ends within the text of an argument, then a ``` in that text is taken to end the block.
    const size_t json_start = body.find_first_of( "{[" );
    const bool ends_in_string = (json_start != std::string::npos) && json_extent( body, json_start ).in_string;
    const bool incomplete = fence_is_in_string( text, body, close );

    for( const nlohmann::json &item : items )
    {
      // An answer can have JSON of things with a name in it too, including of what the tools are.
      TextToolCall call;
      if( tool_call_from_json( item, call ) && !is_tool_definition( item )
          && registry.getTool( resolveToolNameCaseInsensitive( sanitizeToolName( call.name ), registry ) ) )
      {
        call.begin = open;
        call.end = end;
        call.closed = !ends_in_string;
        call.incomplete = incomplete;
        calls.push_back( std::move(call) );
      }
    }//for( const nlohmann::json &item : items )

    // Not from `end`, as if there is a ``` without a partner, then `close` is what opens the next block.
    open = close;
  }//while( open != std::string::npos )

  return calls;
}//find_fenced_tool_calls(...)


/** Finds the tool calls written in `text` in one of the other ways models do; see the comments within.

 Not done with regular expressions, as they can not match nested brackets, and take a time that goes as the square of the
 length of a word (and the ones of libstdc++ overflow the stack on a long match).
 */
static std::vector<TextToolCall> find_text_tool_calls( const std::string &text, const LlmTools::ToolRegistry &registry )
{
  const size_t npos = std::string::npos;
  const char * const space = " \t\r\n";

  const auto is_word_char = []( const char c ) -> bool {
    return ((c >= 'a') && (c <= 'z')) || ((c >= 'A') && (c <= 'Z')) || ((c >= '0') && (c <= '9')) || (c == '_');
  };

  // If `str` has a tools name at `pos`, followed by `label` and then an opening brace, sets the name and arguments of `call`.
  const auto named_call_at = [&]( const std::string &str, const size_t pos, const std::string &label, TextToolCall &call ) -> bool {
    const size_t name = str.find_first_not_of( space, pos );
    size_t name_end = name;
    while( (name_end < str.size()) && is_word_char( str[name_end] ) )
      ++name_end;

    size_t args = str.find_first_not_of( space, name_end );
    if( (name_end == name) || (args == npos) || (str.compare( args, label.size(), label ) != 0) )
      return false;

    args = str.find_first_not_of( space, args + label.size() );
    if( (args == npos) || (str[args] != '{') )
      return false;

    const JsonExtent extent = json_extent( str, args );
    call.name = str.substr( name, name_end - name );
    call.arguments = str.substr( args, extent.end - args );
    call.closed = extent.closed;
    call.end = extent.end;
    return true;
  };//named_call_at(...)

  // Sets the name and arguments of `call` from what is between its opening and closing tags.
  const auto set_from_tagged = [&]( const std::string &body, TextToolCall &call ){
    // tool_name {"param": "value"}   or   tool_name({"param": "value"})
    if( named_call_at( body, 0, "", call ) || named_call_at( body, 0, "(", call ) )
    {
      call.closed = true;  // by the tag
      return;
    }

    // {"name": "tool_name", "arguments": {...}}
    try
    {
      if( tool_call_from_json( lenientlyParseJson( body ), call ) )
        return;
    }catch( const std::exception & )
    {
      const std::regex namePattern( R"(["']?name["']?\s*:\s*["']([^"']{1,64})["'])" );
      std::smatch match;
      if( std::regex_search( body, match, namePattern ) )
        call.name = match[1].str();
    }//try / catch

    // The call can not be made, but trying to will let the model know
    call.arguments = body;
    if( call.name.empty() )
      call.name = "unknown_tool_parse_error";
  };//set_from_tagged(...)

  // Finds the closing `tag` of a call; one that is in a string of the arguments does not end it.
  const auto find_closing_tag = [&]( const std::string &tag, const size_t start ) -> size_t {
    const size_t close = text.find( tag, start );
    if( close == npos )
      return npos;

    const size_t json = std::find( text.begin() + start, text.begin() + close, '{' ) - text.begin();
    if( json == close )
      return close;

    const JsonExtent extent = json_extent( text, json );
    const bool in_json = extent.closed && (extent.end > close)
                         && nlohmann::json::accept( text.begin() + json, text.begin() + extent.end );
    return in_json ? text.find( tag, extent.end ) : close;
  };//find_closing_tag(...)

  std::vector<TextToolCall> calls;
  size_t pos = 0;
  while( pos < text.size() )
  {
    TextToolCall call;
    call.begin = pos;
    bool found = false;

    if( text.compare( pos, 14, "[TOOL_REQUEST]" ) == 0 )
    {
      // [TOOL_REQUEST] ... [END_TOOL_REQUEST]   or   [TOOL_REQUEST] ... [/TOOL_REQUEST]
      const size_t body = pos + 14;
      const size_t close = std::min( find_closing_tag( "[END_TOOL_REQUEST]", body ), find_closing_tag( "[/TOOL_REQUEST]", body ) );
      if( close != npos )
      {
        found = true;
        set_from_tagged( text.substr( body, close - body ), call );
        call.end = text.find( ']', close ) + 1;
      }
    }else if( text.compare( pos, 10, "<tool_call" ) == 0 )
    {
      // <tool_call> ... </tool_call>   or   <tool_call name="tool_name">{"param": "value"}</tool_call>
      const size_t tag_end = text.find( '>', pos );
      const size_t close = (tag_end == npos) ? npos : find_closing_tag( "</tool_call>", tag_end );
      if( close != npos )
      {
        std::string attribute = text.substr( pos + 10, tag_end - pos - 10 );
        SpecUtils::trim( attribute );
        std::string body = text.substr( tag_end + 1, close - tag_end - 1 );
        SpecUtils::trim( body );

        if( attribute.empty() )
        {
          found = true;
          set_from_tagged( body, call );
        }else if( SpecUtils::starts_with( attribute, "name=\"" ) && (attribute.size() > 7) && (attribute.back() == '"') )
        {
          found = true;
          call.name = attribute.substr( 6, attribute.size() - 7 );
          call.arguments = body.empty() ? std::string( "{}" ) : body;
        }
        call.end = close + 12;
      }//if( close != npos )
    }else if( text.compare( pos, 5, "Tool:" ) == 0 )
    {
      // Tool: tool_name Arguments: {"param": "value"}
      found = named_call_at( text, pos + 5, "Arguments:", call );
    }else if( text[pos] == '(' )
    {
      // tool_name({"param": "value"}), if it is a tool, as an answer could have this too
      const size_t name_end = pos ? (text.find_last_not_of( space, pos - 1 ) + 1) : size_t(0);  // npos + 1 is 0
      size_t name = name_end;
      while( (name > 0) && is_word_char( text[name-1] ) )
        --name;

      if( (name != name_end) && registry.getTool( resolveToolNameCaseInsensitive( text.substr( name, name_end - name ), registry ) )
          && named_call_at( text, name, "(", call ) )
      {
        const size_t close = text.find_first_not_of( space, call.end );
        found = (close != npos) && (text[close] == ')');
        call.closed = true;  // by the parenthesis
        call.begin = name;
        call.end = close + 1;
      }
    }//if( the different ways to write a call )

    if( found )
    {
      pos = call.end;
      calls.push_back( std::move(call) );
    }else
    {
      ++pos;
    }
  }//while( pos < text.size() )

  // The whole reply is `tool_name{"param": "value"}` (e.g., from Devstral)
  TextToolCall call;
  if( calls.empty() && named_call_at( text, 0, "", call )
      && (text[text.find_last_not_of( space )] == '}')
      && registry.getTool( resolveToolNameCaseInsensitive( call.name, registry ) ) )
  {
    call.arguments = text.substr( call.end - call.arguments.size() );
    call.end = text.size();
    calls.push_back( std::move(call) );
  }

  return calls;
}//find_text_tool_calls(...)


/** Manually serialize JSON request with specific field ordering for LLM provider caching.

 Some LLM providers cache parts of requests between calls to reduce costs, but only if
 the beginning of the request string exactly matches previous requests. This function
 ensures that cacheable fields (tools, tool_choice, model, max_completion_tokens, max_tokens)
 appear first and in a reliable order.

 @param requestJson The JSON object to serialize
 @return JSON string with fields in cache-friendly order
 */
/** Helper function to recursively sanitize UTF-8 in JSON values */
static nlohmann::json sanitizeJsonUtf8( const nlohmann::json &value )
{
  if( value.is_string() )
  {
    // Sanitize string values to ensure valid UTF-8
    return sanitizeUtf8( value.get<std::string>() );
  }
  else if( value.is_array() )
  {
    nlohmann::json sanitizedArray = nlohmann::json::array();
    for( const auto &item : value )
      sanitizedArray.push_back( sanitizeJsonUtf8(item) );
    return sanitizedArray;
  }
  else if( value.is_object() )
  {
    nlohmann::json sanitizedObj = nlohmann::json::object();
    for( auto it = value.begin(); it != value.end(); ++it )
      sanitizedObj[it.key()] = sanitizeJsonUtf8( it.value() );
    return sanitizedObj;
  }
  else
  {
    // For numbers, booleans, null - return as-is
    return value;
  }
}

static std::string serializeRequestForCaching( const nlohmann::json &requestJson,
                                               const std::vector<std::string> &priorityFields )
{
  try
  {
    std::string result = "{";
    bool first = true;

    // Helper lambda to add a field if it exists
    auto addField = [&]( const std::string &key )
    {
      if( !requestJson.contains(key) )
        return;

      if( !first )
        result += ",";
      first = false;

      result += "\"" + key + "\":";

      // Sanitize UTF-8 in the value before dumping to prevent JSON encoding errors
      nlohmann::json sanitizedValue = sanitizeJsonUtf8( requestJson[key] );
      result += sanitizedValue.dump();
    };

    auto isPriority = [&priorityFields]( const std::string &key ) -> bool
    {
      for( const std::string &p : priorityFields )
        if( p == key )
          return true;
      return false;
    };

    // Emit the stable/priority fields first (these should stay constant across requests so the
    // growing message/input array stays at the end - this helps providers cache the prefix).
    for( const std::string &key : priorityFields )
      addField( key );

    // Add any remaining fields (the bulk messages/input array, and anything else).
    for( auto it = requestJson.begin(); it != requestJson.end(); ++it )
    {
      const std::string &key = it.key();
      if( isPriority( key ) )
        continue;

      if( !first )
        result += ",";
      first = false;

      result += "\"" + key + "\":";

      // Sanitize UTF-8 in the value before dumping to prevent JSON encoding errors
      nlohmann::json sanitizedValue = sanitizeJsonUtf8( it.value() );
      result += sanitizedValue.dump();
    }

    result += "}";
    return result;
  }
  catch( const std::exception &e )
  {
    std::cerr << "ERROR in serializeRequestForCaching: " << e.what() << std::endl;
    std::cerr << "  Attempting to return fallback serialization" << std::endl;

    // Fallback: try to return a basic error structure that can be serialized
    nlohmann::json errorJson;
    errorJson["error"] = "Failed to serialize request";
    errorJson["details"] = e.what();
    return errorJson.dump();
  }
}//serializeRequestForCaching(...)


std::string LlmInterface::makeApiCallWithId(const nlohmann::json& requestJson, int requestId)
{
  if( !m_config || !m_config->llmApi.enabled )
    throw std::logic_error( "LlmInterface: not configured" );

#if( PERFORM_DEVELOPER_CHECKS )
  // Track request string prefix matching for cache verification
  static std::mutex s_cache_check_mutex;
  static std::string s_previous_request_str;
  static nlohmann::json s_previous_request_json;
#endif

  if( m_debug_stream )
  {
    (*m_debug_stream) << "=== Making LLM API Call with ID " << requestId << " ===" << endl;
    (*m_debug_stream) << "Endpoint: " << m_config->llmApi.apiEndpoint() << endl;
    (*m_debug_stream) << "Request JSON:" << endl;
    
    // Wrap debug output in try-catch to prevent debug code from breaking actual functionality
    try
    {
      nlohmann::json debugJson = requestJson;
      
      // Truncate system prompt to first 100 characters, then sanitize UTF-8
      if( debugJson.contains("messages") && debugJson["messages"].is_array() && debugJson["messages"].size() && debugJson["messages"][0].is_object() )
      {
        if( debugJson["messages"][0].contains("content") && debugJson["messages"][0]["content"].is_string() )
        {
          std::string systemPrompt = debugJson["messages"][0]["content"].get<std::string>();
          if( systemPrompt.length() > 100 )
            systemPrompt = systemPrompt.substr(0, 100) + "...";
          systemPrompt = sanitizeUtf8( systemPrompt ); // Sanitize after substring to fix any broken UTF-8
          debugJson["messages"][0]["content"] = systemPrompt;
        }
      }
      
      // Truncate all message contents to 100 characters, then sanitize UTF-8
      if( debugJson.contains("messages") && debugJson["messages"].is_array() )
      {
        for( auto &msg : debugJson["messages"] )
        {
          if( msg.is_object() && msg.contains("content") && msg["content"].is_string() )
          {
            std::string content = msg["content"].get<std::string>();
            if( content.length() > 100 )
              content = content.substr(0, 100) + "...";
            content = sanitizeUtf8( content ); // Sanitize after substring to fix any broken UTF-8
            msg["content"] = content;
          }
        }
      }
      
      if( debugJson.contains("tools") )
      {
        const size_t ntools = debugJson["tools"].size();
        debugJson.erase("tools");
        debugJson["tools"] = std::to_string(ntools) + " tools ommited";
      }
      if( debugJson.contains("tool_choice") )
      {
        const size_t ntools = debugJson["tool_choice"].size();
        debugJson.erase("tool_choice");
        debugJson["tool_choice"] = std::to_string(ntools) + " tool_choice ommited";
      }
      
      (*m_debug_stream) << debugJson.dump(2) << endl;
    }catch( const std::exception &e )
    {
      (*m_debug_stream) << "Error generating debug output (this is non-fatal): " << e.what() << endl;
      (*m_debug_stream) << "  Request will still be sent to LLM API" << endl;
    }
    
    (*m_debug_stream) << "=========================" << endl;
  }//if( m_debug_stream )

  // Serialize the request with the stable field ordering the active protocol prefers, so the
  // large/stable fields come before the growing message array (helps provider prompt caching).
  const std::string requestStr = serializeRequestForCaching( requestJson, m_protocol->cachePriorityFields() );

#if( PERFORM_DEVELOPER_CHECKS )
  // Developer check: Compare this request with the previous one to predict cache hit rate
  //    Good to check occasionally, but we dont need to clutter up the debug output all the time with it.
  /*
  {
    std::lock_guard<std::mutex> lock( s_cache_check_mutex );

    if( !s_previous_request_str.empty() )
    {
      // String-level prefix comparison
      const size_t min_len = std::min( requestStr.length(), s_previous_request_str.length() );
      size_t matching_chars = 0;
      for( size_t i = 0; i < min_len; ++i )
      {
        if( requestStr[i] != s_previous_request_str[i] )
          break;
        ++matching_chars;
      }

      const double match_percent = (matching_chars * 100.0)
                                 / std::max( requestStr.length(), s_previous_request_str.length() );

      cout << "=== LLM Request Cache Prediction ===" << endl;
      cout << "Current request: " << requestStr.length() << " chars, "
           << "Previous: " << s_previous_request_str.length() << " chars" << endl;
      cout << "Matching prefix: " << matching_chars << " chars ("
           << std::fixed << std::setprecision(1) << match_percent << "%)" << endl;

      // Show where the string-level difference starts
      if( matching_chars < min_len )
      {
        const size_t ctx = std::min( size_t(200), min_len - matching_chars );
        cout << "First difference at char " << matching_chars << ":" << endl;
        cout << "  Current:  \"" << sanitizeUtf8( requestStr.substr( matching_chars, ctx ) ) << "\"" << endl;
        cout << "  Previous: \"" << sanitizeUtf8( s_previous_request_str.substr( matching_chars, ctx ) ) << "\"" << endl;
      }

      // Message-level comparison to identify which message diverges
      if( requestJson.contains("messages") && s_previous_request_json.contains("messages") )
      {
        const auto &curMsgs = requestJson["messages"];
        const auto &prevMsgs = s_previous_request_json["messages"];
        const size_t minMsgs = std::min( curMsgs.size(), prevMsgs.size() );

        for( size_t i = 0; i < minMsgs; ++i )
        {
          if( curMsgs[i].dump() != prevMsgs[i].dump() )
          {
            const string curRole = curMsgs[i].value( "role", "?" );
            const string prevRole = prevMsgs[i].value( "role", "?" );
            cout << "First message diff at index " << i << " of " << minMsgs
                 << " (cur role=\"" << curRole << "\", prev role=\"" << prevRole << "\"):" << endl;

            // Show truncated content of diverging messages
            string curContent = curMsgs[i].dump();
            string prevContent = prevMsgs[i].dump();
            if( curContent.length() > 300 )
              curContent = curContent.substr( 0, 300 ) + "...";
            if( prevContent.length() > 300 )
              prevContent = prevContent.substr( 0, 300 ) + "...";
            cout << "  Current:  " << sanitizeUtf8( curContent ) << endl;
            cout << "  Previous: " << sanitizeUtf8( prevContent ) << endl;
            break;
          }
        }

        if( curMsgs.size() != prevMsgs.size() )
        {
          cout << "Message count: current=" << curMsgs.size()
               << ", previous=" << prevMsgs.size() << endl;
        }
      }
      
#if( BUILD_AS_LOCAL_SERVER )
      // Write debug files if cache hit rate is below threshold
      const double debug_threshold = 40.0; // Write files if cache hit < 40%
      if( match_percent < debug_threshold )
      {
        cout << "Cache hit rate below " << debug_threshold << "% - writing debug files..." << endl;
        writeCacheDebugFiles( requestStr, s_previous_request_str, match_percent );
      }
#endif

      cout << "====================================" << endl;
    }else
    {
      cout << "=== First LLM request (no cache comparison) ===" << endl;
    }

    s_previous_request_str = requestStr;
    s_previous_request_json = requestJson;
  }
   */
#endif // PERFORM_DEVELOPER_CHECKS

  // Build the per-format HTTP headers object (auth scheme, version header, etc.) for this provider.
  const std::string endpoint = m_config->llmApi.apiEndpoint();
  const std::vector<std::pair<std::string,std::string>> headerList
                              = m_protocol->headers( endpoint, m_config->llmApi.bearerToken(), requestJson );
  nlohmann::json headersJson = nlohmann::json::object();
  for( const std::pair<std::string,std::string> &kv : headerList )
    headersJson[kv.first] = kv.second;

#if( USE_NATIVE_HTTP_CLIENT )
  // A provider whose CORS policy blocks the browser goes out through the platform HTTP stack
  //  instead.  Everything downstream of the response is identical either way - the native path
  //  accumulates the body and hands it to handleJavaScriptResponse() just as the browser does.
  if( useNativeHttpBackend() )
  {
    startNativeRequest( endpoint, headerList, requestStr, requestId, 0, 0 );

    if( m_debug_stream )
      (*m_debug_stream) << "Native HTTP request with ID " << requestId << " initiated ("
                        << NativeHttp::backendName() << ")..." << endl;

    return requestStr;
  }//if( using the native transport )
#endif //USE_NATIVE_HTTP_CLIENT

  // Use Wt::WWebWidget::jsStringLiteral to properly escape the strings for JavaScript.  The endpoint
  // comes from user config and must be escaped too (a stray quote/backslash would otherwise break
  // the generated JS or allow injection); m_instanceId is internally generated and safe.
  const std::string jsLiteralRequestStr = Wt::WWebWidget::jsStringLiteral( requestStr );
  const std::string jsLiteralHeaders = Wt::WWebWidget::jsStringLiteral( headersJson.dump() );
  const std::string jsLiteralEndpoint = Wt::WWebWidget::jsStringLiteral( endpoint );

  string jsCall =
    "var llmRequestData = " + jsLiteralRequestStr + ";\n"
    "window.llmHttpRequest(" + jsLiteralEndpoint + ", llmRequestData, " +
    jsLiteralHeaders + ", " + std::to_string(requestId) + ", '" + m_instanceId + "');";

  // Execute JavaScript to make the HTTP request
  auto app = Wt::WApplication::instance();
  if( !app )
    throw runtime_error( "Error: No WApplication instance available for JavaScript bridge" );

  app->doJavaScript(jsCall);
  
  if( m_debug_stream )
    (*m_debug_stream) << "JavaScript HTTP request with ID " << requestId << " initiated..." << endl;

  return requestStr;
}

void LlmInterface::handleApiResponse( const std::string &response,
                                     const std::shared_ptr<LlmInteraction> &conversation,
                                     const int requestId )
{
  assert( conversation );
  if( !conversation )
  {
    cerr << "LlmInterface::handleApiResponse: received null conversation for response: " << response << endl << endl;
    return;
  }
  
  size_t number_tool_calls = 0;
  bool failed = false;  // true if the response could not be parsed/recognized (M5), or has no answer and will not get one
  shared_ptr<LlmInteractionTurn> request_interaction, response_interaction;
  try
  {
    json responseJson = parseLenientJson( response );
    if( !responseJson.is_object() )
      throw runtime_error( "it is not a JSON object." );

    assert( m_protocol );
    const ParsedLlmResponse parsed = m_protocol->parseResponse( responseJson );

    // Accumulate token usage and cost (and log them when debugging).
    std::optional<size_t> promptTokens = parsed.promptTokens;
    std::optional<size_t> completionTokens = parsed.completionTokens;
    {
      add_parsed_usage( *m_history, conversation, parsed );

      if( m_debug_stream )
      {
        const bool has_completion = completionTokens.has_value();
        const bool has_cache = parsed.cachedTokens.has_value();
        const bool has_cost = parsed.cost.has_value();

        if( has_completion || has_cache || has_cost )
          (*m_debug_stream) << "=== Token Usage This Call ===" << endl;

        if( has_completion )
        {
          (*m_debug_stream) << "Prompt tokens: " << (promptTokens.has_value() ? std::to_string(promptTokens.value()) : "N/A") << endl;
          (*m_debug_stream) << "Completion tokens: " << completionTokens.value() << endl;
          (*m_debug_stream) << "Total tokens: " << (parsed.totalTokens.has_value() ? std::to_string(parsed.totalTokens.value()) : "N/A") << endl;
        }

        if( has_cache )
        {
          (*m_debug_stream) << "Cached tokens: " << parsed.cachedTokens.value();
          if( promptTokens.has_value() && (promptTokens.value() > 0) )
          {
            const double pct = 100.0 * parsed.cachedTokens.value() / static_cast<double>( promptTokens.value() );
            (*m_debug_stream) << " (" << static_cast<int>( pct ) << "% of prompt)";
          }
          (*m_debug_stream) << endl;
        }

        if( has_cost )
          (*m_debug_stream) << "Cost: $" << parsed.cost.value() << endl;

        if( has_completion || has_cache || has_cost )
          (*m_debug_stream) << "=============================" << endl;
      }//if( m_debug_stream )
    }

    // Map the normalized response into the locals the rest of this method drives.  Any LLM reply is
    // an assistant turn.
    string content = parsed.content;
    string thinkingContent = parsed.thinkingContent;
    const string reasoningContent = parsed.reasoningContent;
    const string reasoningDetails = parsed.reasoningDetails;

    // If we didn't already get thinking content from the structured response, pull any
    // <think>...</think> out of the visible text.
    if( thinkingContent.empty() && !content.empty() )
    {
      auto [cleanContent, extractedThinking] = extractThinkingAndContent( content );
      content = cleanContent;
      thinkingContent = extractedThinking;
    }
    SpecUtils::trim( content );  // As it will be when a saved conversation is read back

    pair<shared_ptr<LlmToolRequest>,shared_ptr<LlmToolResults>> call_interactions;
    if( !parsed.toolCalls.empty() )
    {
      // Re-shape the normalized tool calls into the OpenAI-style array that
      // executeToolCallsAndSendResults() consumes (id, function.name, function.arguments string).
      json toolCallsJson = json::array();
      for( const ParsedLlmResponse::ToolCall &tc : parsed.toolCalls )
      {
        json j;
        j["id"] = tc.id;
        j["type"] = "function";
        j["function"]["name"] = tc.name;
        j["function"]["arguments"] = tc.argsRaw;
        if( !tc.extra.is_null() )
          j["extra_content"] = tc.extra;
        if( tc.cutOff )
          j["cut_off"] = true;
        toolCallsJson.push_back( std::move(j) );
      }

      call_interactions = executeToolCallsAndSendResults( toolCallsJson, conversation, requestId, response,
        content, thinkingContent, reasoningContent, reasoningDetails, promptTokens, completionTokens );
    }else
    {
      // Parse the text content for tool requests (for models that don't emit structured tool calls).
      call_interactions = parseContentForToolCallsAndSendResults( content, parsed.cutOff, conversation, requestId, response,
        thinkingContent, reasoningContent, reasoningDetails );
    }

    request_interaction = call_interactions.first;
    response_interaction = call_interactions.second;

    if( call_interactions.first )
    {
      number_tool_calls += call_interactions.first->toolCalls().size();
      conversation->consecutiveNonFinalAutoReplies = 0;
    }

    // If there is no answer, and the model will not be asked (again) to continue, the user is told so, and why.
    const bool cutOff = (parsed.cutOff && !parsed.refused);
    const bool noAnswer = (number_tool_calls == 0) && SpecUtils::trim_copy( content ).empty();
    const bool onlyThinking = noAnswer && (parsed.hasThinking || !thinkingContent.empty() || !reasoningContent.empty());
    const bool emptyAtOutputLimit = noAnswer && !parsed.refused && parsed.hitOutputLimit();
    const bool canContinue = (onlyThinking || emptyAtOutputLimit);
    string failure;
    if( (number_tool_calls == 0) && parsed.refused )
      failure = "The model, or its provider, refused to answer (the reply ended with '" + parsed.stopReason + "').";
    else if( canContinue && (conversation->consecutiveNonFinalAutoReplies >= sm_max_consecutive_nonfinal_autoreplies) )
      failure = onlyThinking ? "The model only gave its reasoning, and no answer, also after being asked to continue."
                             : "The reply of the model ended before there was any answer, also after it was asked to continue.";
    else if( noAnswer && !canContinue && cutOff )
      failure = "The reply of the model ended before there was any answer.";
    if( !failure.empty() && cutOff )
      failure += "  It reached the limit on the length of a reply, which includes the reasoning; the limit is 'Max tokens'"
                 " of the model, in the settings of the LLM assistant.";

    // Add assistant message to history with thinking content - only if there were no tool calls.
    if( (number_tool_calls == 0) && (failure.empty() || !noAnswer || !thinkingContent.empty()) )
    {
      request_interaction = m_history->addAssistantMessageWithThinking( content, thinkingContent, response, conversation, cutOff );
      if( request_interaction )
      {
        request_interaction->setReasoningContent( reasoningContent );
        request_interaction->setReasoningDetails( reasoningDetails );
        request_interaction->setExcludeFromHistory( !failure.empty() );  // A retry asks again, as if there was no reply
      }
    }

    if( !failure.empty() )
    {
      failed = true;
      if( m_debug_stream )
        (*m_debug_stream) << "No answer: " << failure << endl;
      m_history->addErrorMessage( failure, response, conversation, LlmInteractionError::ErrorType::LlmApi );
    }

    // Sometimes a model might need a little prompting to continue: it gave reasoning (the text of which
    //  is often not given) but no answer or tool call, or its reply was cut off at the output-token limit
    //  before it got to either (its reasoning may not be returned, so the reply can be entirely empty).
    if( canContinue && failure.empty() )
    {
      // Add an auto-reply message to prompt the LLM to continue.  `failure` being set above bounds this, as otherwise a
      // model that keeps returning thinking but no content/tool-calls would be re-prompted forever.
      const string autoReplyContent = emptyAtOutputLimit
      ? string( "Your previous reply reached the output-token limit before it gave any text or tool call."
                " Keep your reasoning brief: make the next tool call now or, if the work is done, give your answer." )
      : string( "Please continue the analysis - and retry any failed tool calls (please re-try liberally) and make any additional tool calls that would be helpful."
      "Then applying careful reasoning at each step, and continuing to to working on the problem until you have"
      " arrived at an answer, so you can provide a summary." );
      cout << (emptyAtOutputLimit ? "LLM reply reached the output-token limit with no content/tool calls."
                                  : "LLM provided reasoning but no content/tool calls.")
           << " Sending auto-reply prompt." << endl;

      conversation->consecutiveNonFinalAutoReplies++;
      conversation->totalNonFinalAutoReplies++;

      shared_ptr<LlmInteractionAutoReply> autoReply = m_history->addAutoReplyMessage( autoReplyContent, conversation );

      // Build API request with the auto-reply included
      const json requestJson = buildMessagesArray( conversation );

      // Make tracked API call to continue the conversation
      std::pair<int,std::string> request_id_content = makeTrackedApiCall( requestJson, conversation );

      if( m_debug_stream )
        (*m_debug_stream) << "Sent auto-reply prompt with request ID: " << request_id_content.first << endl;

      // Don't finish the conversation yet - we're waiting for the LLM to respond to our prompt
      return;
    }//if( canContinue && failure.empty() )

    // For sub-agents with state machines: if the LLM responded with text but no tool calls,
    // and the current state is NOT a final state, auto-reply to prompt it to continue.
    if( (number_tool_calls == 0)
       && !content.empty()
       && failure.empty()
       && (conversation->agent_type != AgentType::MainAgent)
       && conversation->state_machine
       && !conversation->state_machine->isFinalState( conversation->state_machine->getCurrentState() )
       && !conversation->requestedNonFinalSummary )
    {
      const bool consecutiveLimitReached
        = (conversation->consecutiveNonFinalAutoReplies >= sm_max_consecutive_nonfinal_autoreplies);
      const bool totalLimitReached
        = (conversation->totalNonFinalAutoReplies >= sm_max_total_nonfinal_autoreplies);

      if( consecutiveLimitReached || totalLimitReached )
      {
        // Limits exhausted - ask for a summary of progress before finishing
        if( m_debug_stream )
          (*m_debug_stream) << "Sub-agent " << agentTypeToString( conversation->agent_type )
             << " in non-final state '" << conversation->state_machine->getCurrentState()
             << "' but auto-reply limit reached (consecutive="
             << conversation->consecutiveNonFinalAutoReplies
             << ", total=" << conversation->totalNonFinalAutoReplies
             << "). Requesting summary before ending." << endl;

        conversation->requestedNonFinalSummary = true;

        const string summaryRequest =
          "You have not completed the full workflow, but no further retries are available."
          " Please provide a concise summary of: (1) what work was completed and any changes made,"
          " (2) the current state of the analysis, and (3) any remaining steps that were not completed."
          " This summary will be provided to the coordinating agent.";

        shared_ptr<LlmInteractionAutoReply> autoReply
          = m_history->addAutoReplyMessage( summaryRequest, conversation );

        const json requestJson = buildMessagesArray( conversation );
        std::pair<int,std::string> request_id_content
          = makeTrackedApiCall( requestJson, conversation );

        if( m_debug_stream )
          (*m_debug_stream) << "Sent non-final summary request with request ID: "
             << request_id_content.first << endl;

        return;
      }else
      {
        // Send a re-prompt to nudge the LLM to continue
        const string &currentState = conversation->state_machine->getCurrentState();
        const vector<string> allowedTransitions = conversation->state_machine->getAllowedTransitions();
        // Use the guidance pre-rendered for the active model (falls back to raw if not pre-rendered).
        const string rawGuidance = conversation->state_machine->getPromptGuidanceForCurrentState();
        const auto guidancePos = m_renderedStateGuidance.find( { conversation->agent_type, currentState } );
        const string guidance = (guidancePos != end(m_renderedStateGuidance)) ? guidancePos->second : rawGuidance;

        string transitionList;
        for( size_t i = 0; i < allowedTransitions.size(); ++i )
        {
          if( i > 0 )
            transitionList += ", ";
          transitionList += allowedTransitions[i];
        }

        // Scan response content and thinking/reasoning text for tool names
        // the model may have intended to call
        const map<string, const LlmTools::SharedTool*> agentTools
          = m_tool_registry->getToolsForAgent( conversation->agent_type );
        vector<string> mentionedTools;
        for( const auto &[name, tool] : agentTools )
        {
          if( (content.find( name ) != string::npos)
             || (!thinkingContent.empty() && (thinkingContent.find( name ) != string::npos))
             || (!reasoningContent.empty() && (reasoningContent.find( name ) != string::npos)) )
          {
            mentionedTools.push_back( name );
          }
        }

        string autoReplyContent;
        if( !mentionedTools.empty() )
        {
          autoReplyContent = "A tool call is expected, but your previous response contained"
            " only text. It looks like you were considering calling: ";
          for( size_t i = 0; i < mentionedTools.size(); ++i )
          {
            if( i > 0 )
              autoReplyContent += ", ";
            autoReplyContent += "`" + mentionedTools[i] + "`";
          }
          autoReplyContent += ". Please make that tool call now if it is what you intended.";
        }else
        {
          autoReplyContent = "You are currently in workflow state '" + currentState
            + "', which is NOT a final state. You must continue working - please make"
            " the necessary tool calls to complete the current phase, then call"
            " `set_workflow_state` to transition to the next state.";
        }

        if( !transitionList.empty() )
          autoReplyContent += " Allowed transitions from this state: " + transitionList + ".";

        if( !guidance.empty() )
          autoReplyContent += " Guidance for current state: " + guidance;

        autoReplyContent += " Do not provide a final summary until you have reached a"
          " final state in the workflow.";

        autoReplyContent += "\n\nPlease continue making tool calls and reasoning for this current state, or explicitly call the `set_workflow_state` tool-call, with an allowed transition state, to transition to the next state.";

        if( m_debug_stream )
          (*m_debug_stream) << "Sub-agent " << agentTypeToString( conversation->agent_type )
             << " in non-final state '" << currentState
             << "'. Sending non-final-state auto-reply (consecutive="
             << (conversation->consecutiveNonFinalAutoReplies + 1)
             << ", total=" << (conversation->totalNonFinalAutoReplies + 1)
             << ")." << endl;

        conversation->consecutiveNonFinalAutoReplies++;
        conversation->totalNonFinalAutoReplies++;

        shared_ptr<LlmInteractionAutoReply> autoReply
          = m_history->addAutoReplyMessage( autoReplyContent, conversation );

        const json requestJson = buildMessagesArray( conversation );
        std::pair<int,std::string> request_id_content
          = makeTrackedApiCall( requestJson, conversation );

        if( m_debug_stream )
          (*m_debug_stream) << "Sent non-final-state auto-reply with request ID: "
             << request_id_content.first << endl;

        return;
      }
    }//if( sub-agent, no tool calls, non-final state )
  }catch( const std::exception &e )
  {
    // A response we could not parse/recognize is a failure, NOT a successful empty turn.  Record an
    // error turn so the user sees it and the conversation can be retried/continued.
    failed = true;
    cerr << "Error parsing LLM response: " << e.what() << "\n\tresponse=" << response << endl << endl;
    if( m_debug_stream )
      (*m_debug_stream) << "Error parsing LLM response: " << e.what() << "\n\tresponse=" << response << endl << endl;
    if( m_history )
      m_history->addErrorMessage( string("Could not parse the LLM response: ") + e.what(),
                                  response, conversation, LlmInteractionError::ErrorType::JsonParse );
  }

  // A sub-agent's completion handler may end the turn itself (e.g., if sending its parent's results
  //  fails), and then it must not be ended again below.
  const size_t terminalSignals = m_terminalSignalCount;
  if( !number_tool_calls )
    finish_conversation( conversation );

  // Only emit an interface-level signal once there are no pending requests AND no deferred async
  // tools still running.  A failure emits m_responseError (the error path); otherwise this is
  // the success path and emits m_conversationFinished.
  if( m_terminalSignalCount != terminalSignals )
  {
    if( m_debug_stream )
      (*m_debug_stream) << "The turn already ended (sub-agent completion), not emitting signal" << endl;
  }else if( m_pendingRequests.empty() && m_deferredToolResults.empty() )
  {
    if( m_debug_stream )
      (*m_debug_stream) << (failed ? "Unparseable response, or no answer - emitting error signal"
                                   : "No pending requests or deferred tools, emitting response received signal") << endl;
    if( failed )
      emitResponseError();
    else
      emitConversationFinished();
  }else
  {
    if( m_debug_stream )
    {
      (*m_debug_stream) << "Still have " << m_pendingRequests.size() << " pending requests"
        << " and " << m_deferredToolResults.size() << " deferred tool results, not emitting signal yet" << endl;
      logOutstandingDeferred( "waiting" );
    }
  }
}//void handleApiResponse(...)


namespace
{
  // Cap on a single tool-result's text returned to the LLM, so one (or many) very large results
  // cannot blow the context window.  Generous, so normal results pass through untouched.
  constexpr size_t sm_max_tool_result_chars = 200000;

  /** Truncate `content` to at most sm_max_tool_result_chars, backing off to a UTF-8 boundary (so it
   remains valid UTF-8 for JSON serialization - nlohmann::json::dump() throws on invalid UTF-8) and
   appending a marker telling the model the result was truncated.
   */
  std::string truncate_tool_result( std::string content )
  {
    if( content.size() <= sm_max_tool_result_chars )
      return content;

    const size_t original = content.size();
    content.resize( sm_max_tool_result_chars );

    // Back off any trailing incomplete UTF-8 sequence (drop continuation bytes, then a dangling lead byte).
    while( !content.empty() && ((static_cast<unsigned char>(content.back()) & 0xC0) == 0x80) )
      content.pop_back();
    if( !content.empty() && (static_cast<unsigned char>(content.back()) & 0x80) )
      content.pop_back();

    content += "\n\n...[tool result truncated to fit the context window: "
             + std::to_string( original - content.size() ) + " characters omitted]";
    return content;
  }//truncate_tool_result(...)
}//namespace


void LlmInterface::attachSubAgentCompletion( const std::shared_ptr<LlmInteraction> &parent, const int roundKey,
                                             const int token, const std::shared_ptr<LlmInteraction> &subAgent,
                                             const std::string &callId )
{
  // Capture a weak_ptr to this interface so the handler safely bails if the interface (and thus its
  //  owning GUI/session) has been destroyed before the sub-agent finished - see use-after-free notes.
  //  The weak_ptr lock replaces the previous fragile "walk the GUI to re-find the interface" liveness
  //  check, and (because all LlmInterface instances are now shared-owned) also works for the private
  //  interfaces used by LlmSubAgentFollowup / LlmBenchmarkRunner.
  const std::weak_ptr<LlmInterface> weakSelf = weak_from_this();
  const std::weak_ptr<LlmInteraction> parent_wk = parent;
  const std::weak_ptr<LlmInteraction> subAgent_wk = subAgent;

  subAgent->conversation_completion_handler = [weakSelf, parent_wk, subAgent_wk, roundKey, token, callId](){
    const shared_ptr<LlmInterface> self = weakSelf.lock();
    if( !self )
    {
      cerr << "Sub-agent completed but its LlmInterface is no longer alive - ignoring results." << endl;
      return;
    }

    self->handleSubAgentCompleted( parent_wk.lock(), roundKey, token, subAgent_wk.lock(), callId );
  };
}//attachSubAgentCompletion(...)


void LlmInterface::handleSubAgentCompleted( const std::shared_ptr<LlmInteraction> &parent, const int roundKey,
                                            const int token, const std::shared_ptr<LlmInteraction> &subAgent,
                                            const std::string &callId )
{
  assert( parent );
  if( !parent )
  {
    cerr << "Sub-agent completed with parent conversation no longer alive - ignoring results." << endl;
    return;
  }

  assert( subAgent );
  if( !subAgent )
  {
    cerr << "Sub-agent cconversation no longer alive - ignoring results." << endl;
    return;
  }

  // Here is where we fill in `parent` with the result, and send back to the LLM
  if( m_debug_stream )
    (*m_debug_stream) << "Sub-agent complete (no tool calls left) - will extracting summary and continue main conversation." << endl;

  assert( !parent->responses.empty() );
  std::shared_ptr<LlmInteractionTurn> response = nullptr;
  LlmToolCall *toolResult = nullptr;

  // Find the ToolResult response containing this tool call
  for( size_t rspns_index = 0; !toolResult && (rspns_index < parent->responses.size()); ++rspns_index )
  {
    if( parent->responses[rspns_index]->type() == LlmInteractionTurn::Type::ToolResult )
    {
      response = parent->responses[rspns_index];
      // Search within the toolCalls vector for the matching invocationId - need to cast to access toolCalls
      LlmToolResults *toolResResp = dynamic_cast<LlmToolResults*>(response.get());
      if( toolResResp )
      {
        for( LlmToolCall &tc : toolResResp->toolCalls() )
        {
          if( tc.invocationId == callId )
          {
            toolResult = &tc;
            assert( tc.content.find( "(will update when complete)" ) != string::npos );
            break;
          }
        }
      }
    }
  }//for( loop over responses )

  assert( toolResult );

  if( toolResult )
  {
    assert( !subAgent->responses.empty() );
    
    json updatedResult;
    
    string subAgentSummary, subAgentThinkingContent;
    const LlmInteractionError * const subAgentError = subAgent->responses.empty()
        ? nullptr
        : dynamic_cast<const LlmInteractionError *>( subAgent->responses.back().get() );
    const bool failed = (subAgent->responses.empty() || subAgentError);

    if( subAgent->responses.empty() )
    {
      updatedResult["status"] = "failed";
      updatedResult["summary"] = "Failed to get agent summary - because of internal logic error.";
      updatedResult["agentName"] = agentTypeToString( subAgent->agent_type );
    }else if( subAgentError && subAgentError->skippedByUser() )
    {
      // The user chose Cancel Agent on its error (e.g., after stopping it).
      updatedResult["status"] = "cancelled";
      updatedResult["summary"] = "The user cancelled this agent before it finished.  It may "
        "have made changes (for example, to the fitted peaks), but no summary of its work is "
        "available; please continue without it.";
      updatedResult["agentName"] = agentTypeToString( subAgent->agent_type );
    }else if( subAgentError )
    {
      // Its request failed, and no one was there to retry it; tell the invoking agent, so it
      //  can try again or carry on without it.
      updatedResult["status"] = "failed";
      updatedResult["error"] = sanitizeUtf8( subAgentError->errorMessage() );
      updatedResult["agentName"] = agentTypeToString( subAgent->agent_type );
    }else
    {
      // Extract content from the last response (should be an Assistant response)
      const LlmInteractionFinalResponse *llmResp = dynamic_cast<const LlmInteractionFinalResponse*>(subAgent->responses.back().get());
      if( llmResp )
        std::tie( subAgentSummary, subAgentThinkingContent ) = extractThinkingAndContent( llmResp->content() );

      if( llmResp && llmResp->cutOff() )
        updatedResult["note"] = LlmInteractionFinalResponse::sm_cut_off_note;

      // Sanitize UTF-8 before adding to JSON (nlohmann::json requires valid UTF-8)
      subAgentSummary = sanitizeUtf8( subAgentSummary );
      subAgentThinkingContent = sanitizeUtf8( subAgentThinkingContent );

      if( subAgent->agent_type == AgentType::KnowledgeBase )
      {
        std::string trimmed_summary = subAgentSummary;
        SpecUtils::trim( trimmed_summary );
        if( trimmed_summary.empty() )
          subAgentSummary = "no further information found";
      }

      if( m_debug_stream )
      {
        (*m_debug_stream) << "Sub-agent summary: " << subAgentSummary.substr(0, 100) << (subAgentSummary.length() > 100 ? "..." : "") << endl;
        (*m_debug_stream) << "subAgentThinkingContent='" << subAgentThinkingContent << "'" << endl;
      }
      
      updatedResult["status"] = "completed";
      updatedResult["summary"] = subAgentSummary;
      updatedResult["agentName"] = agentTypeToString( subAgent->agent_type );
    }//if( subAgent->responses.empty() )

    toolResult->status = failed ? LlmToolCall::CallStatus::Error : LlmToolCall::CallStatus::Success;
    
    // Update the tool result content
    toolResult->content = updatedResult.dump();

    // Store sub-agent conversation reference in the tool call request
    toolResult->sub_agent_conversation = subAgent;

    // Store thinking content in the parent response
    if( response )
      response->setThinkingContent( subAgentThinkingContent );

    // Aggregate sub-agent token usage to parent conversation
    if( subAgent->promptTokens.has_value() ||
        subAgent->completionTokens.has_value() ||
        subAgent->totalTokens.has_value() ||
        subAgent->cachedTokens.has_value() ||
        subAgent->cacheCreationTokens.has_value() ||
        subAgent->cost.has_value() )
    {
      if( m_debug_stream )
      {
        (*m_debug_stream) << "=== Aggregating sub-agent token usage to parent ===" << endl;
        (*m_debug_stream) << "Sub-agent prompt tokens: " << (subAgent->promptTokens.has_value() ? std::to_string(subAgent->promptTokens.value()) : "N/A") << endl;
        (*m_debug_stream) << "Sub-agent completion tokens: " << (subAgent->completionTokens.has_value() ? std::to_string(subAgent->completionTokens.value()) : "N/A") << endl;
        (*m_debug_stream) << "Sub-agent total tokens: " << (subAgent->totalTokens.has_value() ? std::to_string(subAgent->totalTokens.value()) : "N/A") << endl;
      }

      // Add sub-agent's tokens to parent conversation
      if( subAgent->promptTokens.has_value() )
      {
        if( parent->promptTokens.has_value() )
          parent->promptTokens = parent->promptTokens.value() + subAgent->promptTokens.value();
        else
          parent->promptTokens = subAgent->promptTokens.value();
      }

      if( subAgent->completionTokens.has_value() )
      {
        if( parent->completionTokens.has_value() )
          parent->completionTokens = parent->completionTokens.value() + subAgent->completionTokens.value();
        else
          parent->completionTokens = subAgent->completionTokens.value();
      }

      if( subAgent->totalTokens.has_value() )
      {
        if( parent->totalTokens.has_value() )
          parent->totalTokens = parent->totalTokens.value() + subAgent->totalTokens.value();
        else
          parent->totalTokens = subAgent->totalTokens.value();
      }

      // The cache counters must ride along with promptTokens: the displayed cache rate is
      // cachedTokens/promptTokens, so folding in a sub-agent's input without its cache reads
      // would inflate the denominator only, and understate the true rate for every
      // conversation that invoked a sub-agent.
      if( subAgent->cachedTokens.has_value() )
        parent->cachedTokens = parent->cachedTokens.value_or(0)
                                    + subAgent->cachedTokens.value();

      if( subAgent->cacheCreationTokens.has_value() )
        parent->cacheCreationTokens = parent->cacheCreationTokens.value_or(0)
                                    + subAgent->cacheCreationTokens.value();

      if( subAgent->cost.has_value() )
        parent->cost = parent->cost.value_or(0.0) + subAgent->cost.value();

      if( m_debug_stream )
      {
        (*m_debug_stream) << "Parent conversation now has:" << endl;
        (*m_debug_stream) << "  Prompt tokens: " << (parent->promptTokens.has_value() ? std::to_string(parent->promptTokens.value()) : "N/A") << endl;
        (*m_debug_stream) << "  Completion tokens: " << (parent->completionTokens.has_value() ? std::to_string(parent->completionTokens.value()) : "N/A") << endl;
        (*m_debug_stream) << "  Total tokens: " << (parent->totalTokens.has_value() ? std::to_string(parent->totalTokens.value()) : "N/A") << endl;
        (*m_debug_stream) << "  Cache read tokens: " << (parent->cachedTokens.has_value() ? std::to_string(parent->cachedTokens.value()) : "N/A") << endl;
        (*m_debug_stream) << "  Cache write tokens: " << (parent->cacheCreationTokens.has_value() ? std::to_string(parent->cacheCreationTokens.value()) : "N/A") << endl;
        if( parent->cost.has_value() )
          (*m_debug_stream) << "  Cost: $" << parent->cost.value() << endl;
        (*m_debug_stream) << "===================================================" << endl;
      }
    }

    // Emit signal that this sub-agent has finished
    parent->subAgentFinished.emit( response, subAgent );
  }else
  {
    cerr << "Failed to find tool-call result - shouldnt happen!!!" << endl;
    if( m_debug_stream )
      (*m_debug_stream) << "Failed to find tool-call result - shouldnt happen!!!" << endl;
  }//if( toolResult )


  // No assert here: the deferred entry can legitimately be gone (e.g. an unrelated error
  // response or resetWithConfig() cleared the map) by the time a sub-agent finishes.
  const std::map<int, DeferredToolResult>::iterator defered_pos
                               = m_deferredToolResults.find( roundKey );
  if( defered_pos == end(m_deferredToolResults) )
  {
    if( m_debug_stream )
      (*m_debug_stream) << "Sub-agent completed with no defered request being found..." << endl;
    return;
  }
  
  
  DeferredToolResult &deffered_result = defered_pos->second;
  vector<int> &subAgentToolCallIds = deffered_result.subAgentToolCallIds;
  const std::vector<int>::iterator pos
    = std::find( begin(subAgentToolCallIds), end(subAgentToolCallIds), token );
  assert( pos != end(subAgentToolCallIds) );
  if( pos == end(subAgentToolCallIds) )
    return;  // already resolved; resolving again would double-send the round's results

  subAgentToolCallIds.erase( pos );

  // Shared with the async-tool and deadline-sweep drivers, so whichever of them finishes last
  // finalizes the round.
  finalizeDeferredIfReady( defered_pos );
}//handleSubAgentCompleted(...)


std::pair<std::shared_ptr<LlmToolRequest>, std::shared_ptr<LlmToolResults>>
LlmInterface::executeToolCallsAndSendResults( const nlohmann::json &toolCalls,
                                    const std::shared_ptr<LlmInteraction> &convo,
                                    const int parentRequestId,
                                    const std::string &rawResponseContent,
                                    const std::string &content,
                                    const std::string &thinkingContent,
                                    const std::string &reasoningContent,
                                    const std::string &reasoningDetails,
                                    std::optional<size_t> promptTokens,
                                    std::optional<size_t> completionTokens )
{
  assert( wApp ); //Consistency requires we have the WApplication::UpdateLock
  
  assert( convo );
  if( !convo )
  {
    cerr << "LlmInterface::executeToolCallsAndSendResults: recieved null conversation for tool calls: " << toolCalls.dump(2) << endl << endl;
    return {nullptr, nullptr};
  }

  // Set current conversation for tool execution context, until this returns or throws - then restore the
  //  one before, should a tool have run another round (as can happen when tools run synchronously).
  struct RestoreCurrentConversation
  {
    std::weak_ptr<LlmInteraction> &current;
    const std::weak_ptr<LlmInteraction> previous;
    ~RestoreCurrentConversation(){ current = previous; }
  } restoreCurrentConversation{ m_currentConversation, m_currentConversation };
  m_currentConversation = convo;

  // For the tool-call turn's callDuration: the time to run all of this round's tools.
  const std::chrono::steady_clock::time_point roundStart = std::chrono::steady_clock::now();

  if( m_debug_stream )
    (*m_debug_stream) << "Executing " << toolCalls.size() << " tool calls" << endl;

  // Track executed tool calls for follow-up
  std::vector<std::string> executedToolCallIds;
  vector<int> subAgentRequestIds;
  // Async tool calls dispatched to background threads, keyed by invocation id (see DeferredToolResult).
  std::map<std::string,DeferredToolResult::PendingAsyncCall> asyncCalls;

  // Collect all tool call requests for batching
  std::vector<LlmToolCall> toolCallRequests;
  std::vector<LlmToolCall> toolCallResults;

  // Results are matched to their calls by id, but some providers leave the id empty, or use the same one again.
  const auto id_is_used = [&toolCallResults, &convo]( const string &id ) -> bool {
    const auto has_id = [&id]( const LlmToolCall &call ) -> bool { return (call.invocationId == id); };
    if( std::any_of( begin(toolCallResults), end(toolCallResults), has_id ) )
      return true;
    for( const shared_ptr<LlmInteractionTurn> &turn : convo->responses )
    {
      const LlmToolResults * const results = dynamic_cast<const LlmToolResults *>( turn.get() );
      if( results && std::any_of( begin(results->toolCalls()), end(results->toolCalls()), has_id ) )
        return true;
    }
    return false;
  };//id_is_used(...)

  for( const nlohmann::json &toolCall : toolCalls )
  {
    string callId = toolCall.value("id", "");
    if( callId.empty() || id_is_used( callId ) )
      callId = generateToolCallId();

    string toolName;
    string rawArguments;  // Keep raw string before parsing

    try
    {
      if( !toolCall.contains("function") )
        throw runtime_error( "No 'function' definition in the JSON" );

      const nlohmann::json &function_def = toolCall["function"];

      if( !function_def.contains("name") )
        throw runtime_error( "No tool 'name' given definition in the JSON" );
      toolName = function_def["name"];
      
      // Sanitize tool name to remove any spurious characters like angle brackets
      // (some LLM models return things like "tool_name<|channel|>")
      toolName = sanitizeToolName( toolName );

      // Get raw arguments string (don't parse yet - we'll parse based on tool type)
      if( function_def.contains("arguments") )
        rawArguments = function_def["arguments"].get<string>();

      if( m_debug_stream )
        (*m_debug_stream) << "Calling tool: " << toolName << " with ID: " << callId << endl;

      // The JSON could be completed, but with only part of a value; e.g., an energy of 14 keV instead of 1460.8 keV.
      if( toolCall.value("cut_off", false) || stops_in_number( rawArguments ) )
      {
        toolCallRequests.emplace_back( toolName, callId, json::object() );
        if( toolCall.contains("extra_content") )
          toolCallRequests.back().extra_content = toolCall["extra_content"];

        throw runtime_error( "The arguments were cut off before they were complete (possibly by the limit on the length of"
                             " a reply), so the tool was not run.  Please make the call again; if its arguments are long,"
                             " or there were many calls, split them up over several replies." );
      }//if( the arguments are not complete )

      // Check if this is an invoke_* tool (sub-agent invocation) - handle specially
      if( SpecUtils::istarts_with(toolName, "invoke_") && (toolName.length() > 7) )
      {
        // ===== SUB-AGENT INVOCATION BRANCH =====
        // For sub-agents: Extract context/task robustly, don't require perfect JSON

        string context, task;
        json arguments;  // Will be constructed after extraction

        // Try to parse as JSON and extract context/task
        try
        {
          if( m_debug_stream )
            (*m_debug_stream) << "--- about to parse sub-agent arguments (lenient)" << endl;
          
          try
          {
            arguments = lenientlyParseJson( rawArguments );
          }catch( ...)
          {
            if( m_debug_stream )
              (*m_debug_stream) << "--- Failed to parse sub-agent arguments (lenient) of:\n```" << rawArguments << "\n```" << endl;
            throw;
          }

          if( m_debug_stream )
            (*m_debug_stream) << "--- done parsing sub-agent arguments" << endl;
          
          // Try to extract context and task fields
          if( arguments.contains("context") && arguments["context"].is_string() )
            context = arguments["context"].get<string>();

          if( arguments.contains("task") && arguments["task"].is_string() )
            task = arguments["task"].get<string>();

          // If we didn't get both fields, try to extract any string values from malformed JSON
          if( context.empty() && task.empty() && arguments.is_object() )
          {
            cerr << "Warning: Sub-agent arguments missing context/task fields, extracting string values" << endl;
            vector<string> stringValues;
            for( auto it = arguments.begin(); it != arguments.end(); ++it )
            {
              if( it.value().is_string() )
                stringValues.push_back( it.value().get<string>() );
            }

            // Assume first string is context, second is task
            if( stringValues.size() >= 1 )
              context = stringValues[0];
            if( stringValues.size() >= 2 )
              task = stringValues[1];
            else if( stringValues.size() == 1 )
              task = stringValues[0];  // Use single string as task
          }
        }
        catch( const std::exception &e )
        {
          // Complete JSON parsing failure - use raw string as task
          cerr << "Failed to parse sub-agent arguments as JSON: " << e.what() << endl;
          cerr << "Using raw arguments string as task" << endl;
          task = rawArguments;
        }

        // If we still don't have any content, use raw string as task
        if( context.empty() && task.empty() )
        {
          cerr << "Warning: Sub-agent invocation with empty context and task, using raw arguments" << endl;
          task = rawArguments;
        }

        // Reconstruct arguments JSON for consistency
        arguments = json::object();
        arguments["context"] = context;
        arguments["task"] = task;

        // Add to requests BEFORE creating sub-agent (so it's always in sync with results)
        toolCallRequests.emplace_back( toolName, callId, arguments );

        // Some LLM providers require the "extra_content" that accompanied the tool-call
        // request to be echoed back with the tool result.  Sub-agent invocations are just
        // tool calls from the LLMs perspective, so preserve it here exactly like the normal
        // tool branch does, so it gets serialized back when sending results to the LLM.
        if( toolCall.contains("extra_content") )
          toolCallRequests.back().extra_content = toolCall["extra_content"];

        // Extract agent name from tool name (e.g., "invoke_NuclideId" -> "NuclideId")
        const string agentName = toolName.substr(7);
        const AgentType agent_type = stringToAgentType(agentName);
        assert( agent_type != AgentType::MainAgent );
        if( agent_type == AgentType::MainAgent )
          throw runtime_error( "Can not invoke a agent of type AgentType::MainAgent" );

        // Refuse up front (no sub-agent conversation, no LLM call) when the agent's prerequisites
        //  aren't met; the error result goes back to the calling agent with the rest of this round.
        const std::optional<std::string> prereq_error = subAgentPrerequisiteError( agent_type );
        if( prereq_error )
        {
          if( m_debug_stream )
            (*m_debug_stream) << "Refusing sub-agent invocation of " << agentName << ": " << *prereq_error << endl;

          json result;
          result["error"] = *prereq_error;
          result["success"] = false;

          // The request was already pushed above, so requests/results stay in sync
          LlmToolCall toolResult( toolName, callId, arguments );
          toolResult.status = LlmToolCall::CallStatus::Error;
          toolResult.content = result.dump();
          toolCallResults.push_back( std::move(toolResult) );

          executedToolCallIds.push_back( callId );  // As at the bottom of this loop, which `continue` skips
          continue;
        }//if( prereq_error )

        if( m_debug_stream )
        {
          (*m_debug_stream) << "Detected sub-agent invocation: " << agentName << " (context: " << context.substr(0,50)
                            << (context.length() > 50 ? "..." : "")
                            << ", task: " << task.substr(0,50) << (task.length() > 50 ? "..." : "") << ")" << endl;
        }

        // Invoke sub-agent (returns request ID)
        const string combinedMessage = sub_agent_request_message( context, task );
        shared_ptr<LlmInteraction> sub_agent_convo = LlmInteraction::createAgent( convo->type, combinedMessage, agent_type, m_config.get() );
        // finishTime will be set when the conversation completes
        
        // TODO: make sure we dont have two sub-agent calls for the same type of agent - among other problems, this would make `sub_agent_convo->conversationId` non-unique
        const auto current_ticks = chrono::duration_cast<chrono::milliseconds>(chrono::system_clock::now().time_since_epoch()).count();
        sub_agent_convo->conversationId = "subagent_" + agentName + "_" + std::to_string( current_ticks );
        
        
        const int subAgentRequestId = invokeSubAgent( sub_agent_convo );
        subAgentRequestIds.push_back( subAgentRequestId );

        {// Begin placeholder result that will be updated when sub-agent completes
          json result;
          result["status"] = "pending";
          result["message"] = "Sub-agent " + agentName + " is processing (will update when complete)";
          result["requestId"] = subAgentRequestId;

          // Create tool result entry with placeholder
          LlmToolCall toolResult( toolName, callId, arguments );
          toolResult.status = LlmToolCall::CallStatus::Pending;
          toolResult.content = result.dump();
          toolResult.sub_agent_conversation = sub_agent_convo;

          toolCallResults.push_back( std::move(toolResult) );
        }// End placeholder result that will be updated when sub-agent completes
        
        // Its summary is handed back, and this round finalized once nothing else is outstanding, by
        //  its completion handler.
        attachSubAgentCompletion( convo, parentRequestId, subAgentRequestId, sub_agent_convo, callId );

        if( m_debug_stream )
          (*m_debug_stream) << "Sub-agent invocation deferred - will resume main agent when complete" << endl;
      }else
      {
        // ===== NORMAL TOOL EXECUTION BRANCH =====
        // For normal tools: Parse arguments as JSON (strict)

        // Add to requests BEFORE parsing arguments, so the request entry always
        // exists even if lenientlyParseJson throws (keeping requests/results in sync)
        toolCallRequests.emplace_back( toolName, callId, json::object() );

        if( m_debug_stream )
          (*m_debug_stream) << "--- about to parse normal tool arguments for toolName=" << toolName << endl;
        
        // Some models give nothing, or null, for a tool without arguments
        json arguments;
        if( !rawArguments.empty() )
          arguments = lenientlyParseJson( rawArguments );
        if( arguments.is_null() )
          arguments = json::object();
        
        if( m_debug_stream )
          (*m_debug_stream) << "--- done parsing normal tool arguments for toolName=" << toolName << endl;

        // Update the stored request with the parsed arguments
        toolCallRequests.back().toolParameters = arguments;

        if( toolCall.contains("extra_content") )
          toolCallRequests.back().extra_content = toolCall["extra_content"];

        // Create tool result entry
        LlmToolCall toolResult( toolName, callId, arguments );

        if( m_block_tool_calls )
        {
          // Tool calls are blocked; return an error result without executing the tool
          toolResult.status = LlmToolCall::CallStatus::Error;
          toolResult.content = R"({"status": false, "error": "Tool calls are disabled now, and for the future for this conversation - please answer using only the tool calls that were previously made."})";
          toolCallResults.push_back( std::move(toolResult) );
        }else
        {
          const LlmTools::SharedTool *tool = m_tool_registry->getTool( toolName );

          if( tool && tool->isAsync() )
          {
            // === ASYNC TOOL PATH ===
            // Tool runs expensive computation in background; callback fires on GUI thread.
            toolResult.status = LlmToolCall::CallStatus::Pending;
            toolResult.content = R"({"status": "pending"})";
            toolResult.asyncRunning = true;
            toolResult.asyncCancel = std::make_shared<std::atomic_bool>( false );
            const LlmTools::SharedTool::CancelFlag cancelFlag = toolResult.asyncCancel;
            toolCallResults.push_back( std::move(toolResult) );

            // Remember this call by id so the round can be resolved exactly-once, and give it a deadline
            // so a tool that never calls back cannot pin the round (see onDeferredSweep()).
            static_assert( LlmTools::sm_default_async_timeout_ms < sm_watchdog_timeout_ms,
              "The async-tool deadline must fire before the watchdog, so a stuck tool is reported as"
              " a tool error rather than failing the whole turn." );

            DeferredToolResult::PendingAsyncCall pendingCall;
            pendingCall.toolName = toolName;
            pendingCall.timeoutMs = LlmTools::effective_async_timeout_ms( *tool );
            pendingCall.deadline = std::chrono::steady_clock::now()
                                   + std::chrono::milliseconds( pendingCall.timeoutMs );
            pendingCall.answered = std::make_shared<std::atomic_bool>( false );
            const std::shared_ptr<std::atomic_bool> answered = pendingCall.answered;
            asyncCalls[callId] = pendingCall;

            const string capturedCallId = callId;
            const string capturedToolName = toolName;
            const int capturedParentRequestId = parentRequestId;
            weak_ptr<LlmInteraction> weakConvo = convo;
            // Capture a weak_ptr to this interface (not a raw `this`).  A background tool may keep the
            // conversation alive (it is shared into SpecMeas) after the LlmInterface/session is torn
            // down, so we must verify the interface itself is still alive before dereferencing it.
            const weak_ptr<LlmInterface> weakSelf = weak_from_this();

            const auto exec_start = std::chrono::steady_clock::now();

            if( m_debug_stream )
              (*m_debug_stream) << "Dispatching async tool: " << toolName << " (callId=" << callId << ")" << endl;

            try
            {
            // Build the completion body separately, then dispatch a thin wrapper (safeCallback below)
            // that guarantees this body runs on a LATER GUI event-loop tick.
            LlmTools::SharedTool::AsyncCallback rawCallback =
              [weakSelf, weakConvo, capturedCallId, capturedToolName, capturedParentRequestId, exec_start]
              ( std::variant<nlohmann::json, std::string> result_or_error )
              {
                // Runs on the GUI thread, on a later event-loop iteration than dispatch, so the
                // deferred-result entry and placeholder tool-result are guaranteed to be in place.
                //  With this interface gone (the LLM Assistant was closed) the result is still recorded,
                //  as the tool may have changed things (e.g., added peaks): if the conversation is
                //  resumed, the LLM is sent the result, rather than told to call the tool again.
                const shared_ptr<LlmInterface> self = weakSelf.lock();

                const auto exec_end = std::chrono::steady_clock::now();
                const auto exec_duration = std::chrono::duration_cast<std::chrono::milliseconds>( exec_end - exec_start );

                if( self && self->m_debug_stream )
                  (*self->m_debug_stream) << "Async tool callback for: " << capturedToolName
                    << " (callId=" << capturedCallId << ", duration=" << exec_duration.count() << "ms)" << endl;

                // Whether this call still counts towards its round.  If not, the round was either
                // already finalized, force-failed by the deadline sweep, or cleared by the error path.
                const bool outstanding = self && self->isAsyncCallOutstanding( capturedParentRequestId,
                                                                               capturedCallId );

                // Apply the result to the placeholder if we still can.  Everything from here to the
                // resolveAsyncToolCall() below is best-effort: the bookkeeping MUST be resolved even
                // when the conversation/session is gone, or the round is orphaned and the turn hangs.
                const shared_ptr<LlmInteraction> convo = weakConvo.lock();
                LlmToolResults *owningToolResults = nullptr;
                LlmToolCall * const pendingResult = (convo && wApp && InterSpec::instance())
                            ? findPendingToolResult( convo, capturedCallId, &owningToolResults )
                            : nullptr;
                if( pendingResult )
                  pendingResult->asyncRunning = false;

                // A placeholder that is no longer Pending has already had its outcome decided AND sent
                // to the model - normally, or as an error by the deadline sweep.  Rewriting it would
                // leave stored history disagreeing with what was transmitted (and invalidate the
                // provider's cached prefix), so a late result is dropped and the earlier outcome
                // stands.  A still-Pending placeholder was never reported, so filling it in is both
                // safe and necessary: otherwise a tool that actually succeeded is stranded reading
                // "pending" forever in the UI, and is sent to the model as such on a Continue-anyway.
                const bool applyResult = pendingResult
                                  && (pendingResult->status == LlmToolCall::CallStatus::Pending);

                if( !applyResult )
                {
                  if( self && self->m_debug_stream )
                    (*self->m_debug_stream) << "Async callback: not applying result for callId="
                      << capturedCallId << " (" << (pendingResult ? "outcome already reported"
                                                                  : "no placeholder found") << ")" << endl;

                  if( outstanding )
                    self->resolveAsyncToolCall( capturedParentRequestId, capturedCallId );
                  return;
                }//if( !applyResult )

                if( const string *error = std::get_if<string>( &result_or_error ) )
                {
                  json errJson;
                  errJson["error"] = "Tool call failed: " + sanitizeUtf8( *error );
                  errJson["success"] = false;
                  pendingResult->status = LlmToolCall::CallStatus::Error;
                  pendingResult->content = errJson.dump();
                }else
                {
                  json &result = std::get<json>( result_or_error );

                  // Normalize result to JSON object
                  if( result.type() != nlohmann::detail::value_t::object )
                  {
                    json result_copy = result;
                    result = json::object();
                    result["value"] = std::move( result_copy );
                  }

                  if( !result.contains("success") && !result.contains("Success") )
                    result["success"] = true;

                  pendingResult->status = LlmToolCall::CallStatus::Success;

                  // Extract image content if present
                  if( result.contains( "_image" ) )
                  {
                    const json &img = result["_image"];
                    LlmToolCall::ImageContent ic;
                    ic.base64Data = img.value( "base64Data", "" );
                    ic.mimeType = img.value( "mimeType", "" );
                    ic.widthPx = img.value( "widthPx", 0 );
                    ic.heightPx = img.value( "heightPx", 0 );
                    if( !ic.base64Data.empty() )
                      pendingResult->imageContent = std::move( ic );
                    result.erase( "_image" );
                  }

                  // Extract visual content if present (display-only, not sent to LLM)
                  if( result.contains( "_visuals" ) )
                  {
                    const json &visuals = result["_visuals"];
                    if( visuals.is_array() )
                    {
                      for( const json &vis : visuals )
                      {
                        LlmToolCall::VisualContent vc;
                        const std::string typeStr = vis.value( "type", "" );
                        if( typeStr == "chi_squared_plot" )
                          vc.type = LlmToolCall::VisualContent::VisualType::ChiSquaredPlot;
                        else if( typeStr == "shielding_diagram_2d" )
                          vc.type = LlmToolCall::VisualContent::VisualType::ShieldingDiagram2D;
                        else if( typeStr == "spectrum_chart" )
                          vc.type = LlmToolCall::VisualContent::VisualType::SpectrumChart;
                        else if( typeStr == "svg" )
                          vc.type = LlmToolCall::VisualContent::VisualType::Svg;
                        else if( typeStr == "html" )
                          vc.type = LlmToolCall::VisualContent::VisualType::Html;
                        else
                          continue;

                        // For string types (HTML, SVG), get as string; for JSON objects, dump to string
                        if( vis.contains( "data" ) )
                        {
                          if( vis["data"].is_string() )
                            vc.data = vis["data"].get<std::string>();
                          else
                            vc.data = vis["data"].dump();
                        }
                        vc.title = vis.value( "title", "" );
                        vc.description = vis.value( "description", "" );
                        vc.suggestedWidthPx = vis.value( "widthPx", 0 );
                        vc.suggestedHeightPx = vis.value( "heightPx", 0 );

                        // For SpectrumChart: extract measurement pointer, peak JSON, and energy range
                        if( vc.type == LlmToolCall::VisualContent::VisualType::SpectrumChart )
                        {
                          vc.peakJson = vis.value( "peakJson", "" );
                          vc.xRangeMin = vis.value( "xRangeMin", 0.0 );
                          vc.xRangeMax = vis.value( "xRangeMax", 0.0 );
                          InterSpec *viewer = InterSpec::instance();
                          if( viewer )
                          {
                            std::shared_ptr<const SpecUtils::Measurement> dispMeas
                              = viewer->displayedHistogram( SpecUtils::SpectrumType::Foreground );
                            if( dispMeas )
                              vc.spectrumMeasurement = std::make_shared<SpecUtils::Measurement>( *dispMeas );
                          }
                        }

                        pendingResult->visualContent.push_back( std::move( vc ) );
                      }//for( const json &vis : visuals )
                    }//if( visuals.is_array() )

                    result.erase( "_visuals" );
                  }//if( result.contains( "_visuals" ) )

                  pendingResult->content = truncate_tool_result( result.dump() );
                }

                pendingResult->executionDuration = exec_duration;

                // Notify the display widget that this tool result has been updated
                if( owningToolResults )
                  owningToolResults->asyncToolCompleted().emit( capturedCallId );

                // Resolve the round's bookkeeping (exactly-once) and send the results if this was the
                // last outstanding sub-agent/async call.  Skipped when the call no longer counts
                // towards a round (its round was cleared), where the result above was still worth
                // recording but there is nothing left to finalize - unless the conversation was
                // interrupted and then resumed while the tool ran (see resumeToolRound()), here or in
                // the interface made when the LLM Assistant was re-opened.
                if( outstanding )
                {
                  self->resolveAsyncToolCall( capturedParentRequestId, capturedCallId );
                }else
                {
                  LlmToolGui * const llmTool = self ? nullptr : InterSpec::instance()->currentLlmTool();
                  LlmInterface * const resumer = self ? self.get() : (llmTool ? llmTool->llmInterface() : nullptr);
                  if( resumer )
                    resumer->resolveResumedAsyncCall( convo, capturedCallId );
                }//if( outstanding ) / else
              };//rawCallback

            // Marshal the completion body onto a later iteration of THIS session's GUI event loop,
            // no matter how the executor delivers its callback (synchronously inline, or from a
            // background thread).  This is what makes the consumer robust to executors that violate
            // the "async, GUI-thread, exactly-once" contract (e.g. run_javascript with no bridge, or
            // fit_* early-error paths) - the previous code hung the conversation forever in those cases.
            const std::string sessionId = wApp ? wApp->sessionId() : std::string();
            tool->asyncExecutor( arguments, m_interspec, convo, m_history.get(),
              [rawCallback, sessionId, answered]( std::variant<nlohmann::json, std::string> result_or_error )
              {
                answered->store( true );
                Wt::WServer * const server = Wt::WServer::instance();
                if( !server )
                  return;
                // A delayed schedule() rather than post(): post() goes through one strand shared by
                //  the whole server, where the conversation's next tool calls (run from this
                //  callback) would hold up posted work in every other session.
                server->schedule( std::chrono::milliseconds(1), sessionId,
                  [rawCallback, result_or_error]()
                  {
                    rawCallback( result_or_error );
                    if( wApp )
                      wApp->triggerUpdate();
                  } );
              }, cancelFlag );//asyncExecutor dispatch (always-post wrapper)
            }catch( const std::exception &e )
            {
              // The asyncExecutor threw synchronously (e.g., during argument parsing)
              // before establishing the async callback.  The call was already registered
              // and a Pending result was pushed, but the callback will never fire, so we
              // must drop the registration and handle the error here.
              asyncCalls.erase( callId );

              if( m_debug_stream )
                (*m_debug_stream) << "Async tool threw synchronously: " << e.what() << endl;

              // Update the already-pushed Pending result to Error
              LlmToolCall &pendingEntry = toolCallResults.back();
              assert( pendingEntry.invocationId == callId );
              nlohmann::json errJson;
              errJson["error"] = "Tool call failed: " + sanitizeUtf8( e.what() );
              errJson["success"] = false;
              pendingEntry.status = LlmToolCall::CallStatus::Error;
              pendingEntry.content = errJson.dump();
            }//try / catch for asyncExecutor
          }else
          {
            // === SYNCHRONOUS TOOL PATH ===
            const auto exec_start = std::chrono::steady_clock::now();
            json result = m_tool_registry->executeTool(toolName, arguments, m_interspec, convo, m_history.get());
            const auto exec_end = std::chrono::steady_clock::now();
            const auto exec_duration = std::chrono::duration_cast<std::chrono::milliseconds>(exec_end - exec_start);

            switch( result.type() )
            {
              case nlohmann::detail::value_t::object:
                // We're good, nothing to do here
                break;


              case nlohmann::detail::value_t::null:
              case nlohmann::detail::value_t::discarded:
                result = nlohmann::json::object();
                assert( 0 ); //for development to help ID tool calls where this is the case
                break;

              case nlohmann::detail::value_t::boolean:
              case nlohmann::detail::value_t::array:
              case nlohmann::detail::value_t::string:
              case nlohmann::detail::value_t::number_integer:
              case nlohmann::detail::value_t::number_unsigned:
              case nlohmann::detail::value_t::number_float:
              case nlohmann::detail::value_t::binary:
              {
                auto result_copy = result;
                result = nlohmann::json::object();
                result["value"] = std::move(result_copy);
                assert( 0 ); //for development to help ID tool calls where this is the case
                break;
              }
            }//switch( result.type() )

            assert( result.type() == nlohmann::detail::value_t::object );

            // Add in an indicator, if it isnt already present, that the tool call was succesful - some LLMs or providers
            //  relly on at least `result["status"] = true;`, or they will keep doing the tool calls multiple times
            if( !result.contains("success") && !result.contains("Success") )
              result["success"] = true;

            if( result.contains("status") || result.contains("Status") )
            {
              if( m_debug_stream )
                (*m_debug_stream) << "Tool call result contains 'status'" << endl;
            }

            toolResult.status = LlmToolCall::CallStatus::Success;

            // Extract image content if present (convention: tools put image data in "_image" key)
            if( result.contains( "_image" ) )
            {
              const json &img = result["_image"];
              LlmToolCall::ImageContent ic;
              ic.base64Data = img.value( "base64Data", "" );
              ic.mimeType = img.value( "mimeType", "" );
              ic.widthPx = img.value( "widthPx", 0 );
              ic.heightPx = img.value( "heightPx", 0 );
              if( !ic.base64Data.empty() )
                toolResult.imageContent = std::move( ic );
              result.erase( "_image" );
            }

            // Extract visual content if present (display-only, not sent to LLM)
            if( result.contains( "_visuals" ) )
            {
              const json &visuals = result["_visuals"];
              if( visuals.is_array() )
              {
                for( const json &vis : visuals )
                {
                  LlmToolCall::VisualContent vc;
                  const std::string typeStr = vis.value( "type", "" );
                  if( typeStr == "chi_squared_plot" )
                    vc.type = LlmToolCall::VisualContent::VisualType::ChiSquaredPlot;
                  else if( typeStr == "shielding_diagram_2d" )
                    vc.type = LlmToolCall::VisualContent::VisualType::ShieldingDiagram2D;
                  else if( typeStr == "spectrum_chart" )
                    vc.type = LlmToolCall::VisualContent::VisualType::SpectrumChart;
                  else if( typeStr == "svg" )
                    vc.type = LlmToolCall::VisualContent::VisualType::Svg;
                  else if( typeStr == "html" )
                    vc.type = LlmToolCall::VisualContent::VisualType::Html;
                  else
                    continue;

                  // For string types (HTML, SVG), get as string; for JSON objects, dump to string
                        if( vis.contains( "data" ) )
                        {
                          if( vis["data"].is_string() )
                            vc.data = vis["data"].get<std::string>();
                          else
                            vc.data = vis["data"].dump();
                        }
                  vc.title = vis.value( "title", "" );
                  vc.description = vis.value( "description", "" );
                  vc.suggestedWidthPx = vis.value( "widthPx", 0 );
                  vc.suggestedHeightPx = vis.value( "heightPx", 0 );

                  // For SpectrumChart: extract measurement pointer, peak JSON, and energy range
                  if( vc.type == LlmToolCall::VisualContent::VisualType::SpectrumChart )
                  {
                    vc.peakJson = vis.value( "peakJson", "" );
                    vc.xRangeMin = vis.value( "xRangeMin", 0.0 );
                    vc.xRangeMax = vis.value( "xRangeMax", 0.0 );
                    InterSpec *viewer = InterSpec::instance();
                    if( viewer )
                    {
                      std::shared_ptr<const SpecUtils::Measurement> dispMeas
                        = viewer->displayedHistogram( SpecUtils::SpectrumType::Foreground );
                      if( dispMeas )
                        vc.spectrumMeasurement = std::make_shared<SpecUtils::Measurement>( *dispMeas );
                    }
                  }

                  toolResult.visualContent.push_back( std::move( vc ) );
                }//for( const json &vis : visuals )
              }//if( visuals.is_array() )

              result.erase( "_visuals" );
            }//if( result.contains( "_visuals" ) )

            toolResult.content = truncate_tool_result( result.dump() );
            toolResult.executionDuration = exec_duration;
            toolCallResults.push_back( std::move(toolResult) );
          }//if( async tool ) / else ( synchronous tool )
        }//if( m_block_tool_calls ) / else
      }
    }catch( const json::parse_error &e )
    {
      if( m_debug_stream )
        (*m_debug_stream) << "Tool execution JSON parse error: " << e.what() << endl;
      cerr << "Tool execution JSON parse error: " << e.what() << endl;
      

#if( PERFORM_DEVELOPER_CHECKS && BUILD_AS_LOCAL_SERVER )
      {
        const auto now = chrono::time_point_cast<chrono::microseconds>( chrono::system_clock::now() );
        const string now_str = SpecUtils::to_iso_string( now );
        const string debug_name = "llm_toolcall_json_error_" + now_str + ".json";
#ifdef _WIN32
        const std::wstring wdebug_name = SpecUtils::convert_from_utf8_to_utf16(debug_name);
        std::ofstream output_request_json( wdebug_name.c_str(), ios::binary | ios::out );
#else
        std::ofstream output_request_json( debug_name.c_str(), ios::binary | ios::out);
#endif
        output_request_json << rawResponseContent;

        cerr << "Wrote message content to '" << debug_name << "'" << endl;
      }
#endif

      // Create placeholder arguments with error info for tracking
      const string msg = sanitizeUtf8( e.what() );
      json arguments = json::object();
      arguments["_raw"] = rawArguments;
      arguments["_parse_error"] = msg;

      // Note: toolCallRequests was already populated before the parse attempt for normal tools,
      // or before the sub-agent branch for invoke_* tools - so no need to add it here.

      json result;
      result["error"] = "Tool call failed due to JSON parsing: " + msg;

      result["success"] = false;
      
      // Create error tool result entry
      LlmToolCall toolResult( toolName, callId, arguments );
      toolResult.status = LlmToolCall::CallStatus::Error;
      toolResult.content = result.dump();
      toolCallResults.push_back( std::move(toolResult) );
    }catch( const json::exception &e )
    {
      //Will catch: json::exception, json::invalid_iterator, json::type_error, json::out_of_range, and json::other_error here
      cerr << "Tool execution JSON error: " << e.what() << endl;
      if( m_debug_stream )
        (*m_debug_stream) << "Tool execution JSON error: " << e.what() << endl;
      
#if( PERFORM_DEVELOPER_CHECKS && BUILD_AS_LOCAL_SERVER )
      {
        const auto now = chrono::time_point_cast<chrono::microseconds>( chrono::system_clock::now() );
        const string now_str = SpecUtils::to_iso_string( now );
        const string debug_name = "llm_toolcall_json_error_" + now_str + ".json";
#ifdef _WIN32
        const std::wstring wdebug_name = SpecUtils::convert_from_utf8_to_utf16(debug_name);
        std::ofstream output_request_json( wdebug_name.c_str(), ios::binary | ios::out );
#else
        std::ofstream output_request_json( debug_name.c_str(), ios::binary | ios::out);
#endif
        output_request_json << rawResponseContent;
        
        cerr << "Wrote message content to '" << debug_name << "'" << endl;
      }
#endif
      
      // Create placeholder arguments with error info for tracking
      const string msg = sanitizeUtf8( e.what() );
      json arguments = json::object();
      arguments["_raw"] = rawArguments;
      arguments["_json_error"] = msg;
      
      // Note: Do NOT add to toolCallRequests here - it was already added before execution
      // (line 1104 for sub-agents, line 1384 for normal tools)
      
      json result;
      result["error"] = "Tool call failed due to JSON parsing: " + msg;
      
      result["success"] = false;
      
      // Create error tool result entry
      LlmToolCall toolResult( toolName, callId, arguments );
      toolResult.status = LlmToolCall::CallStatus::Error;
      toolResult.content = result.dump();
      toolCallResults.push_back( std::move(toolResult) );
    }catch( const std::exception &e )
    {
      // The error can have text from a file, that is not valid UTF-8, which would make `result.dump()` throw
      const string msg = sanitizeUtf8( e.what() );
      if( m_debug_stream )
        (*m_debug_stream) << "Tool execution error: " << msg << endl;

#if( PERFORM_DEVELOPER_CHECKS && BUILD_AS_LOCAL_SERVER )
      {
        const auto now = chrono::time_point_cast<chrono::microseconds>( chrono::system_clock::now() );
        const string now_str = SpecUtils::to_iso_string( now );
        const string debug_name = "llm_toolcall_error_" + now_str + ".json";
#ifdef _WIN32
        const std::wstring wdebug_name = SpecUtils::convert_from_utf8_to_utf16(debug_name);
        std::ofstream output_request_json( wdebug_name.c_str(), ios::binary | ios::out );
#else
        std::ofstream output_request_json( debug_name.c_str(), ios::binary | ios::out);
#endif
        output_request_json << rawResponseContent;

        cerr << "Wrote message content to '" << debug_name << "'" << endl;
      }
#endif

      // Create placeholder arguments with error info for tracking
      json arguments = json::object();
      arguments["_raw"] = rawArguments;
      arguments["_execution_error"] = msg;

      // Note: Do NOT add to toolCallRequests here - it was already added before execution
      // (line 1104 for sub-agents, line 1384 for normal tools)

      json result;
      result["error"] = "Tool call failed: " + msg;

      result["success"] = false;
      
      // Create error tool result entry
      LlmToolCall toolResult( toolName, callId, arguments );
      toolResult.status = LlmToolCall::CallStatus::Error;
      toolResult.content = result.dump();
      toolCallResults.push_back( std::move(toolResult) );
    }//try / catch

    // Track this tool call for follow-up
    executedToolCallIds.push_back(callId);
  }

  // A round with nothing left running (no sub-agents or async tools) is done, so its duration is
  //  known now - before its turns are added and their panels built, which is not tool time.
  const bool roundDeferred = (!subAgentRequestIds.empty() || !asyncCalls.empty());
  std::optional<std::chrono::milliseconds> roundDuration;
  if( !roundDeferred )
    roundDuration = std::chrono::duration_cast<std::chrono::milliseconds>(
                                                    std::chrono::steady_clock::now() - roundStart );

  // Add all tool calls to history as a single batched entry
  shared_ptr<LlmToolRequest> tool_request;
  if( !toolCallRequests.empty() )
  {
    string trimmed_content = content;
    SpecUtils::trim( trimmed_content );
    tool_request = m_history->addToolCalls( std::move(toolCallRequests), rawResponseContent, convo,
                                            roundDuration, trimmed_content );

    // Set reasoning details on the tool request BEFORE sendToolResultsToLLM is called
    // These must be set now so they can be included when building the messages array
    if( tool_request )
    {
      tool_request->setThinkingContent( thinkingContent );
      tool_request->setReasoningContent( reasoningContent );
      tool_request->setReasoningDetails( reasoningDetails );
    }
  }

  // Add all tool results to history as a single batched entry (if we have any)
  // For sub-agents, results will be added now as placeholders and updated later
  std::shared_ptr<LlmToolResults> tool_result;
  if( !toolCallResults.empty() )
  {
    // We'll populate jsonSentToLlm when we actually send the results
    // Note: sub_agent_conversation is already stored in each ToolCallRequest for sub-agent invocations
    tool_result = m_history->addToolResults( std::move(toolCallResults), "", convo );
  }

  // If we have sub-agent invocations or async tool calls, defer sending results
  if( roundDeferred )
  {
    if( m_debug_stream )
    {
      (*m_debug_stream) << "Deferring tool results - "
        << subAgentRequestIds.size() << " sub-agent(s), "
        << asyncCalls.size() << " async tool(s) pending" << endl;
    }

    // A round id is used once, so an existing entry here would mean we are about to drop an
    // outstanding round on the floor - which would hang the conversation.
    assert( m_deferredToolResults.find( parentRequestId ) == end(m_deferredToolResults) );

    DeferredToolResult deferred;
    deferred.conversationId = convo->conversationId;
    deferred.conversation = convo;
    deferred.subAgentToolCallIds = subAgentRequestIds;
    deferred.pendingAsyncCalls = std::move( asyncCalls );
    deferred.toolRequest = tool_request;
    deferred.roundStart = roundStart;

    // Re-stamp the deadlines now, at registration.  They were set when each tool was dispatched, but
    // nothing can observe a call until this entry exists and the sweep starts - and the rest of this
    // batch runs on the GUI thread, so a slow synchronous tool alongside an async one would silently
    // eat the async call's window.  A deadline should measure the time we were actually able to watch.
    const std::chrono::steady_clock::time_point now = std::chrono::steady_clock::now();
    for( std::pair<const std::string,DeferredToolResult::PendingAsyncCall> &pa : deferred.pendingAsyncCalls )
      pa.second.deadline = now + std::chrono::milliseconds( pa.second.timeoutMs );

    m_deferredToolResults[parentRequestId] = std::move( deferred );
    updateDeferredSweepTimer();
    assertDeferredInvariants();
    updateActivityState();

    // Don't send results yet - wait for sub-agent and/or async tools
  }else
  {
    // No sub-agent and no async tools - send results immediately
    if (!executedToolCallIds.empty()) {
      if( m_debug_stream )
        (*m_debug_stream) << "Sending tool results back to LLM for " << executedToolCallIds.size() << " executed tools" << endl;
      sendToolResultsToLLM( convo );
    }
  }

  return { tool_request, tool_result };
}

std::pair<std::shared_ptr<LlmToolRequest>, std::shared_ptr<LlmToolResults>>
LlmInterface::parseContentForToolCallsAndSendResults( const std::string &content,
                                                            const bool cutOff,
                                                            const std::shared_ptr<LlmInteraction> &convo,
                                                            const int requestId,
                                                            const std::string &rawResponseContent,
                                                            const std::string &thinkingContent,
                                                            const std::string &reasoningContent,
                                                            const std::string &reasoningDetails )
{
  assert( m_tool_registry );
  std::vector<TextToolCall> textCalls = find_fenced_tool_calls( content, *m_tool_registry );
  if( textCalls.empty() )
    textCalls = find_text_tool_calls( content, *m_tool_registry );

  if( m_debug_stream )
    (*m_debug_stream) << "=== Found " << textCalls.size() << " text-based tool calls ===" << endl;

  // Entries of this array look like:
  // { "id": "call_abc123", "type": "function", "function": { "name": "get_gamma_spectrum", "arguments": "{\"energy_range\": [0, 3000], \"detector\": \"HPGe\"}" }
  nlohmann::json tool_calls = nlohmann::json::array();
  std::string otherContent;  // `content`, without the calls
  size_t contentPos = 0;
  for( const TextToolCall &call : textCalls )
  {
    if( call.begin > contentPos )
      otherContent += content.substr( contentPos, call.begin - contentPos );
    contentPos = call.end;

    // The arguments are passed on as they were written, for `executeToolCallsAndSendResults(...)` to repair, or to let the
    //  model know what is wrong with them.
    nlohmann::json call_def = nlohmann::json::object();
    call_def["id"] = generateToolCallId();
    call_def["type"] = "function";
    call_def["function"]["name"] = resolveToolNameCaseInsensitive( sanitizeToolName( call.name ), *m_tool_registry );
    call_def["function"]["arguments"] = call.arguments;
    if( (cutOff && !call.closed) || call.incomplete )
      call_def["cut_off"] = true;
    tool_calls.push_back( std::move(call_def) );
  }//for( const TextToolCall &call : textCalls )
  otherContent += content.substr( contentPos );

  return executeToolCallsAndSendResults( tool_calls, convo, requestId, rawResponseContent, otherContent,
            thinkingContent, reasoningContent, reasoningDetails );
}//parseContentForToolCallsAndSendResults



/** Sanitize a string to ensure it is valid UTF-8.

 Invalid UTF-8 sequences are replaced with the Unicode replacement character (U+FFFD).
 This is necessary because nlohmann::json requires valid UTF-8 strings.

 @param str The string to sanitize
 @return A valid UTF-8 string
 */
static std::string sanitizeUtf8( const std::string &str )
{
  std::string result;
  result.reserve( str.size() );

  size_t invalidCount = 0;

  for( size_t i = 0; i < str.size(); )
  {
    const unsigned char byte = static_cast<unsigned char>(str[i]);

    // Single-byte character (0xxxxxxx)
    if( byte < 0x80 )
    {
      result += str[i];
      ++i;
      continue;
    }

    // Determine the number of bytes in this UTF-8 sequence
    size_t seqLen = 0;
    unsigned char mask = 0;

    if( (byte & 0xE0) == 0xC0 )      // 2-byte sequence (110xxxxx)
    {
      seqLen = 2;
      mask = 0x1F;
    }
    else if( (byte & 0xF0) == 0xE0 ) // 3-byte sequence (1110xxxx)
    {
      seqLen = 3;
      mask = 0x0F;
    }
    else if( (byte & 0xF8) == 0xF0 ) // 4-byte sequence (11110xxx)
    {
      seqLen = 4;
      mask = 0x07;
    }
    else
    {
      // Invalid start byte - replace with replacement character
      result += "\xEF\xBF\xBD"; // U+FFFD in UTF-8
      ++invalidCount;
      ++i;
      continue;
    }

    // Check if we have enough bytes
    if( i + seqLen > str.size() )
    {
      // Truncated sequence - replace with replacement character
      result += "\xEF\xBF\xBD"; // U+FFFD in UTF-8
      ++invalidCount;
      break;
    }

    // Also rejects what `nlohmann::json` does not take, such as overlong encodings
    if( SpecUtils::valid_utf8( str.data() + i, seqLen ) )
    {
      // Copy the valid UTF-8 sequence
      for( size_t j = 0; j < seqLen; ++j )
        result += str[i + j];
      i += seqLen;
    }
    else
    {
      // Invalid sequence - replace with replacement character
      result += "\xEF\xBF\xBD"; // U+FFFD in UTF-8
      ++invalidCount;
      ++i;
    }
  }

#if( PERFORM_DEVELOPER_CHECKS )
  if( invalidCount > 0 )
  {
    std::cerr << "sanitizeUtf8: Replaced " << invalidCount << " invalid UTF-8 sequence(s)" << std::endl;
    std::cerr << "  Original length: " << str.size() << " bytes" << std::endl;
    std::cerr << "  Sanitized length: " << result.size() << " bytes" << std::endl;

    // Show a snippet of the original string with hex values for debugging
    std::cerr << "  First 200 bytes (hex): ";
    for( size_t i = 0; i < std::min(size_t(200), str.size()); ++i )
    {
      std::cerr << std::hex << std::setw(2) << std::setfill('0')
                << static_cast<int>(static_cast<unsigned char>(str[i])) << " ";
    }
    std::cerr << std::dec << std::endl;
  }
#endif

  return result;
}

std::pair<std::string, std::string> LlmInterface::extractThinkingAndContent(const std::string& content) {
  // Note: this is not done with std::regex, as the one of libstdc++ (i.e., on Linux) uses some stack for each character it
  //  matches, so crashes on a few tens of kB of thinking.
  std::string thinkingContent, cleanContent;
  const auto addThinking = [&thinkingContent]( const std::string &thinking ){
    if( !thinkingContent.empty() )
      thinkingContent += "\n";
    thinkingContent += thinking;
  };

  // 1) Separate the text of every well-formed <think>...</think> block (case-insensitive) from the visible content.
  const std::string lowered = SpecUtils::to_lower_ascii_copy( content );
  size_t pos = 0;
  while( true )
  {
    const size_t open = lowered.find( "<think", pos );
    const size_t openEnd = (open == std::string::npos) ? open : lowered.find( '>', open );
    const size_t close = (openEnd == std::string::npos) ? openEnd : lowered.find( "</think>", openEnd );
    if( close == std::string::npos )
      break;

    cleanContent += content.substr( pos, open - pos );
    addThinking( content.substr( openEnd + 1, close - openEnd - 1 ) );
    pos = close + 8;
  }//while( true )
  cleanContent += content.substr( pos );

  // 2) Clean up extra whitespace that may be left: at most two newlines in a row, and none at the ends.
  std::string untrimmed;
  untrimmed.swap( cleanContent );
  for( const char c : untrimmed )
  {
    const size_t len = cleanContent.size();
    if( (c != '\n') || (len < 2) || (cleanContent[len-1] != '\n') || (cleanContent[len-2] != '\n') )
      cleanContent += c;
  }
  SpecUtils::trim( cleanContent );

  // 3) Handle a genuine leading orphaned </think>: some reasoning models emit their reasoning
  //    followed by a bare </think> with no opening <think>.  After step 1 removed every well-formed
  //    block, any remaining </think> is truly orphaned, so the text before it is reasoning.
  const size_t closePos = SpecUtils::to_lower_ascii_copy( cleanContent ).find( "</think>" );
  if( closePos != std::string::npos )
  {
    const std::string orphanedThinking = cleanContent.substr( 0, closePos );
    if( orphanedThinking.find_first_not_of(" \t\n\r") != std::string::npos )
      addThinking( orphanedThinking );

    // Drop everything up to and including this </think> (8 chars) from the visible content.
    cleanContent = cleanContent.substr( closePos + 8 );

    // Trim leading whitespace left behind after removing the orphaned prefix.
    const size_t firstNonWs = cleanContent.find_first_not_of(" \t\n\r");
    cleanContent = (firstNonWs == std::string::npos) ? std::string() : cleanContent.substr( firstNonWs );
  }

  return {cleanContent, thinkingContent};
}

void LlmInterface::prepareModelInstructions()
{
  m_renderedSystemPrompt.clear();
  m_renderedStateGuidance.clear();
  m_renderedStateEphemeral.clear();
  m_renderedCompaction.clear();

  if( !m_config || !m_config->llmApi.enabled )
    return;

  // The compaction prompt is a single top-level instruction; render it with the MainAgent context.
  if( !m_config->llmApi.compactionSystemPrompt.empty() )
    m_renderedCompaction = LlmPromptTemplate::render( m_config->llmApi.compactionSystemPrompt,
                                                      agentTemplateContext( AgentType::MainAgent ) );

  // Per-agent: the base system prompt plus any per-state PromptGuidance / ephemeral text.  agentTemplateContext()
  // is cheap and this runs only on model change, so we simply (re)render everything here.
  for( const LlmConfig::AgentConfig &agent : m_config->agents )
  {
    const nlohmann::json ctx = agentTemplateContext( agent.type );

    m_renderedSystemPrompt[agent.type] = LlmPromptTemplate::render( agent.systemPrompt, ctx );

    if( !agent.state_machine )
      continue;

    for( const auto &[stateName, stateDef] : agent.state_machine->allStates() )
    {
      if( !stateDef.prompt_guidance.empty() )
        m_renderedStateGuidance[{ agent.type, stateName }] = LlmPromptTemplate::render( stateDef.prompt_guidance, ctx );
      if( !stateDef.ephemeral_message_txt.empty() )
        m_renderedStateEphemeral[{ agent.type, stateName }] = LlmPromptTemplate::render( stateDef.ephemeral_message_txt, ctx );
    }
  }//for( const LlmConfig::AgentConfig &agent : m_config->agents )
}//prepareModelInstructions()


nlohmann::json LlmInterface::agentTemplateContext( const AgentType agentType ) const
{
  assert( m_config );
  nlohmann::json ctx = LlmPromptTemplate::buildContext( *m_config, LlmPromptTemplate::Surface::Agent, agentType );

  nlohmann::json tools = nlohmann::json::array();
  if( m_tool_registry )
  {
    for( const auto &name_tool : m_tool_registry->getToolsForAgent( agentType ) )
      tools.push_back( name_tool.first );
  }
  ctx["tools"] = std::move( tools );

  return ctx;
}//agentTemplateContext(...)


std::string LlmInterface::getSystemPromptForAgent( const AgentType agentType ) const
{
  if( !m_config || !m_config->llmApi.enabled )
    return "";

  // Return the base prompt pre-rendered for the active model (see prepareModelInstructions).
  const auto pos = m_renderedSystemPrompt.find( agentType );
  if( pos != end(m_renderedSystemPrompt) )
    return pos->second;

  // Fallback (should have been pre-rendered): find the agent and render on demand.
  for( const LlmConfig::AgentConfig &agent : m_config->agents )
  {
    if( agent.type == agentType )
      return LlmPromptTemplate::render( agent.systemPrompt, agentTemplateContext( agentType ) );
  }

  assert( 0 );
  throw std::runtime_error( "Failed to find agent config for agent " + agentTypeToString(agentType) );

  return "";
}//getSystemPromptForAgent(...)


/*
void LlmInterface::initializeStateMachineForConversation( std::shared_ptr<LlmInteraction> convo ) const
{
  if( !convo || !m_config )
    return;

  // Find the agent config for this conversation
  for( const LlmConfig::AgentConfig &agent : m_config->agents )
  {
    if( agent.type == convo->agent_type )
    {
      // If this agent has a state machine defined, create a fresh copy for this conversation
      if( agent.state_machine )
      {
        // Create an independent copy of the state machine for this conversation
        convo->state_machine = agent.state_machine->copy();

        if( m_debug_stream )
          (*m_debug_stream) << "Initialized state machine for " << agentTypeToString(agent.type)
             << " conversation, starting in state: " << convo->state_machine->getCurrentState() << endl;
      }
      return;
    }
  }

  // If we get here, we didn't find the agent config (shouldn't happen)
  cerr << "Warning: Could not find agent config for " << agentTypeToString(convo->agent_type) << endl;
}//initializeStateMachineForConversation(...)
*/


std::shared_ptr<LlmInteraction> LlmInterface::getCurrentConversation() const
{
  return m_currentConversation.lock();
}//getCurrentConversation()


int LlmInterface::invokeSubAgent( std::shared_ptr<LlmInteraction> sub_agent_convo )
{
  assert( sub_agent_convo );
  if( !sub_agent_convo )
    throw std::logic_error( "LlmInterface::invokeSubAgent called with null conversation" );

  assert( sub_agent_convo->agent_type != AgentType::MainAgent );

  // Callers must check (and report) prerequisites before creating the sub-agent conversation
  assert( !subAgentPrerequisiteError( sub_agent_convo->agent_type ) );

  // Initialize state machine if the agent has one
  //initializeStateMachineForConversation( sub_agent_convo );

  // The initial request should be in the responses array as an InitialRequest turn
  assert( !sub_agent_convo->responses.empty() );
  assert( sub_agent_convo->responses.front()->type() == LlmInteractionTurn::Type::InitialRequest );

  // Get content from InitialRequest for debug output
  string contextTask;
  const LlmInteractionInitialRequest *initialReq = dynamic_cast<const LlmInteractionInitialRequest*>(sub_agent_convo->responses.front().get());
  if( initialReq )
    contextTask = initialReq->content();

  if( m_debug_stream )
  {
    (*m_debug_stream) << "=== Invoking sub-agent: " << agentTypeToString(sub_agent_convo->agent_type) << " (async with pause) ===" << endl;
    (*m_debug_stream) << "Context/Task: " << contextTask.substr(0, 100) << (contextTask.length() > 100 ? "..." : "") << endl;
    (*m_debug_stream) << "Invoke tool call ID: " << sub_agent_convo->conversationId << endl;
  }

  // Build API request for this specific agent - since the combined message is already in the
  const json requestJson = buildMessagesArray( sub_agent_convo );

  if( m_debug_stream )
  {
    (*m_debug_stream) << "Main agent will pause until sub-agent completes" << endl;
  }

  // Make tracked API call (registered as a sub-agent request, since this is not the MainAgent)
  std::pair<int,std::string> request_id_content = makeTrackedApiCall( requestJson, sub_agent_convo );
  const int requestId = request_id_content.first;
  std::string &msg_content = request_id_content.second;

  // Store raw JSON request in the InitialRequest turn's rawContent field
  if( !sub_agent_convo->responses.empty() )
  {
    std::shared_ptr<LlmInteractionTurn> firstTurn = sub_agent_convo->responses.front();
    if( firstTurn && firstTurn->type() == LlmInteractionTurn::Type::InitialRequest )
      firstTurn->setRawContent( std::move( msg_content ) );
  }

  return requestId;
}//invokeSubAgent(...)


std::shared_ptr<LlmInteraction> LlmInterface::invokeAgentDirectly( const AgentType agentType,
                                                                    const std::string &context,
                                                                    const std::string &task )
{
  if( !isConfigured() )
    throw std::logic_error( "LLM interface is not properly configured" );

  if( (agentType == AgentType::MainAgent) || (agentType == AgentType::McpServer) )
    throw std::runtime_error( "Cannot directly invoke MainAgent or McpServer agent types." );

  const std::optional<std::string> prereq_error = subAgentPrerequisiteError( agentType );
  if( prereq_error )
    throw std::runtime_error( *prereq_error );

  // As sendUserMessage() does: a new request ends any stopped or interrupted turn.
  abandonStoppedRounds();
  abandonInterruptedConversations();

  const string agentName = agentTypeToString( agentType );
  shared_ptr<LlmInteraction> convo = LlmInteraction::createAgent( LlmInteraction::Type::User,
                                     sub_agent_request_message( context, task ), agentType, m_config.get() );
  const auto ticks = chrono::duration_cast<chrono::milliseconds>( chrono::system_clock::now().time_since_epoch() ).count();
  convo->conversationId = "agent_" + agentName + "_" + std::to_string( ticks );
  m_history->addTopLevelConversation( convo );

  if( m_debug_stream )
    (*m_debug_stream) << "Directly invoking agent " << agentName << " (conversation " << convo->conversationId << ")" << endl;

  invokeSubAgent( convo );

  return convo;
}//invokeAgentDirectly(...)


std::optional<std::string> LlmInterface::subAgentPrerequisiteError( const AgentType agentType ) const
{
  assert( m_interspec ); // Constructor throws if null
  if( !m_config || !m_interspec )
    return std::nullopt;

  for( const LlmConfig::AgentConfig &agent : m_config->agents )
  {
    if( agent.type != agentType )
      continue;

    if( agent.requiresForeground && !m_interspec->measurment( SpecUtils::SpectrumType::Foreground ) )
      return "No foreground spectrum is loaded; the " + agent.name
             + " agent requires one. The user is likely asking a general question, not about a specific spectrum.";

    return std::nullopt;
  }//for( const LlmConfig::AgentConfig &agent : m_config->agents )

  return std::nullopt;
}//subAgentPrerequisiteError(...)


std::vector<std::shared_ptr<LlmInteraction>> LlmInterface::conversationsToSend( const std::shared_ptr<LlmInteraction> &convo ) const
{
  if( convo->agent_type != AgentType::MainAgent )
    return { convo };

  std::vector<std::shared_ptr<LlmInteraction>> convos;
  for( const std::shared_ptr<LlmInteraction> &c : m_history->getConversations() )
  {
    // Agents invoked directly (see invokeAgentDirectly) ran without the MainAgent, and with tools it
    //  does not have, so they are not part of its conversation.
    if( c && (c != convo) && (c->agent_type != AgentType::MainAgent) )
      continue;

    convos.push_back( c );
    if( c == convo )
      break;
  }

  return convos;
}//conversationsToSend(...)


bool LlmInterface::resendWithoutMismatchedThinking( const std::shared_ptr<LlmInteraction> &convo, const std::string &response )
{
  // There is no code for this error; Anthropic says to look for this text.
  if( !SpecUtils::icontains( response, "The block is bound to a different conversation" ) )
    return false;

  const std::vector<std::shared_ptr<LlmInteraction>> convos = conversationsToSend( convo );
  const bool alreadyDropped = std::any_of( begin(convos), end(convos), []( const std::shared_ptr<LlmInteraction> &c ){
    return c && c->dropMismatchedThinking;
  } );

  json unused = { {"model", m_config->llmApi.model()} };
  const bool drop = !alreadyDropped && m_protocol->dropMismatchedThinking( m_config->llmApi.apiEndpoint(), unused );
  if( drop )
    convo->dropMismatchedThinking = true;
  else if( !LlmConversationHistory::removeClaudeThinking( convos ) )
    return false;

  cerr << "Claude's earlier thinking does not fit the conversation any more; sending the request again without it." << endl;
  if( m_debug_stream )
    (*m_debug_stream) << "Thinking is bound to a different conversation - sending the request again "
                      << (drop ? "with drop_block" : "without thinking") << endl;

  makeTrackedApiCall( buildMessagesArray( convo ), convo );
  return true;
}//resendWithoutMismatchedThinking(...)


bool LlmInterface::sendsWorkflowReminders() const
{
  const LlmConfig::LlmApi &api = m_config->llmApi;
  if( is_claude( api ) || (api.apiFormat() == LlmConfig::LlmApi::ApiFormat::Anthropic) )
    return false;

  const LlmConfig::LlmApi::ModelTier tier = LlmModelPresets::loadCached()->tierFor( api.activeModel(), api.apiEndpoint() );
  return (tier == LlmConfig::LlmApi::ModelTier::Small);
}//sendsWorkflowReminders()


nlohmann::json LlmInterface::buildMessagesArray( const std::shared_ptr<LlmInteraction> &convo )
{
  if( !m_config || !m_config->llmApi.enabled )
    throw std::logic_error( "LlmInterface: not configured" );

  assert( convo );
  if( !convo )
    throw std::logic_error( "LlmInterface::buildMessagesArray: null conversation history passed in." );

  assert( m_protocol );

  // Build system prompt with optional state machine overview
  string systemPrompt = m_plainSystemPrompt.has_value() ? m_plainSystemPrompt.value()
                                                        : getSystemPromptForAgent( convo->agent_type );

  if( convo->state_machine && !m_plainSystemPrompt.has_value() )
  {
    systemPrompt += "\n\n## Workflow State Machine\n\n";
    systemPrompt += "You will follow a structured workflow through these states:\n\n";
    systemPrompt += convo->state_machine->getFullStateMapSummary();
    systemPrompt += "\n\nState transitions are managed via the `set_workflow_state` tool. ";
    systemPrompt += "After each transition, you'll receive guidance for the new state.";
  }

  // Gather the conversation turns to serialize.  For the MainAgent this is the prior history up to
  // and including the current conversation; for sub-agents it is just the current conversation.
  // The protocol places the system prompt itself (top-level for Anthropic/Responses, or as the
  // leading message for OpenAI Chat).
  const std::vector<std::shared_ptr<LlmInteraction>> convos = conversationsToSend( convo );
  if( convo->agent_type == AgentType::MainAgent )
  {
    if( m_debug_stream )
    {
      const size_t nConvos = m_history->getConversations().size();
      if( nConvos > 0 )
        (*m_debug_stream) << "=== Including " << nConvos << " history messages in request ===" << endl;
      else
        (*m_debug_stream) << "=== No history to include ===" << endl;
    }
  }

  json messages = m_protocol->serializeConversations( convos, is_claude( m_config->llmApi ) );

  // Place the provider's conversation prompt-cache breakpoints now, while `messages` still holds
  // only content that is persisted in history - i.e. content the *next* request will reproduce
  // byte-for-byte.  This must happen before the ephemeral reminder is appended below: Anthropic's
  // cache is an exact prefix match, so a breakpoint on the not-persisted reminder would cache a
  // prefix the next request cannot match, paying the cache-write premium and never reading back.
  m_protocol->placeConversationCacheBreakpoints( messages );

  // For small models, add ephemeral state machine reminder as the last message (not persisted in history).
  // Only inject after the first call (when there are already responses), to avoid consecutive
  // user messages on the initial request where the system prompt already has the state info.
  // Skip if the most recent interaction was a set_workflow_state call, since that tool's response
  // already contains all the state information.
  if( convo->state_machine && (convo->responses.size() > 1) && sendsWorkflowReminders() )
  {
    bool skipEphemeral = false;
    if( !convo->responses.empty() )
    {
      const std::shared_ptr<LlmInteractionTurn> &lastResponse = convo->responses.back();
      if( lastResponse && lastResponse->type() == LlmInteractionTurn::Type::ToolResult )
      {
        const LlmToolResults *toolResults = dynamic_cast<const LlmToolResults *>( lastResponse.get() );
        if( toolResults )
        {
          for( const LlmToolCall &call : toolResults->toolCalls() )
          {
            if( call.toolName == "set_workflow_state" )
            {
              skipEphemeral = true;
              break;
            }
          }
        }
      }
    }

    if( !skipEphemeral )
    {
      const string &curState = convo->state_machine->getCurrentState();
      const vector<string> nextStates = convo->state_machine->getAllowedTransitions();

      if( !curState.empty() )
      {
        string ephemeralContent = "[System: Current workflow state is " + curState;

        if( !nextStates.empty() )
        {
          ephemeralContent += ". Allowed transitions: ";
          for( size_t i = 0; i < nextStates.size(); ++i )
          {
            if( i > 0 )
              ephemeralContent += ", ";
            ephemeralContent += nextStates[i];
          }
          ephemeralContent += ". Call set_workflow_state when ready to transition";
        }
        ephemeralContent += ".]";

        // Use the ephemeral text pre-rendered for the active model (falls back to raw if not pre-rendered).
        const string rawEphemeralTxt = convo->state_machine->getEphemeralMessageTxtForCurrentState();
        const auto ephemPos = m_renderedStateEphemeral.find( { convo->agent_type, curState } );
        const string stateEphemeralTxt = (ephemPos != end(m_renderedStateEphemeral)) ? ephemPos->second : rawEphemeralTxt;
        if( !stateEphemeralTxt.empty() )
          ephemeralContent += "\n\n" + stateEphemeralTxt;

        // Placement of the (not-persisted) reminder differs per wire format.
        m_protocol->appendEphemeralUserNote( messages, ephemeralContent );
      }
    }
  }//if( state machine ephemeral reminder )

  // Build the normalized tool list for the active agent (none for a plain completion).
  std::vector<NormalizedTool> tools;
  const map<string, const LlmTools::SharedTool*> agentTools = m_plainSystemPrompt.has_value()
                                    ? map<string, const LlmTools::SharedTool*>{}
                                    : m_tool_registry->getToolsForAgent( convo->agent_type );
  for( const auto &[name, tool] : agentTools )
  {
    // Functions used to include a "userSession" argument for the MCP server (now added by the MCP
    // server itself) - strip it here for the moment until we verify it has been totally removed.
    nlohmann::json par_schema = tool->parameters_schema;
    assert( !par_schema.contains("properties") || !par_schema["properties"].contains("userSession") );
    if( par_schema.contains("properties") && par_schema["properties"].contains("userSession") )
      par_schema["properties"].erase( "userSession" );

    NormalizedTool nt;
    nt.name = tool->name;
    nt.description = m_tool_registry->getDescriptionForAgent( tool->name, convo->agent_type );
    nt.parameters = std::move( par_schema );
    tools.push_back( std::move(nt) );
  }//for( const auto &[name, tool] : agentTools )

  assert( m_plainSystemPrompt.has_value() || !tools.empty() );

  // Use "required" tool choice when configured and in a non-final state machine state, to force the
  // model to make a tool call rather than just producing text.
  ToolChoice toolChoice = ToolChoice::Auto;
  if( m_config->llmApi.requireToolInStateMachine()
     && convo->state_machine
     && !convo->state_machine->isFinalState( convo->state_machine->getCurrentState() ) )
  {
    toolChoice = ToolChoice::Required;
  }

  json request = m_protocol->buildRequestBody( m_config->llmApi, systemPrompt, messages, tools, toolChoice );
  for( const std::shared_ptr<LlmInteraction> &c : convos )
  {
    if( c && c->dropMismatchedThinking )
      m_protocol->dropMismatchedThinking( m_config->llmApi.apiEndpoint(), request );
  }

  return request;
}//nlohmann::json LlmInterface::buildMessagesArray( convo )


void LlmInterface::storeRawContentForToolResults( const std::shared_ptr<LlmInteraction> &convo,
                                                   const nlohmann::json &followupRequest )
{
  if( convo->responses.empty() )
    return;

  // Find the most recent ToolResult, then find the ToolRequest immediately preceding it
  for( auto it = convo->responses.rbegin(); it != convo->responses.rend(); ++it )
  {
    if( (*it)->type() == LlmInteractionTurn::Type::ToolResult )
    {
      std::shared_ptr<LlmToolResults> toolResults = std::dynamic_pointer_cast<LlmToolResults>( *it );

      // Find the ToolRequest that immediately precedes this ToolResult
      std::shared_ptr<LlmToolRequest> mostRecentToolRequest = nullptr;
      for( auto jt = std::next(it); jt != convo->responses.rend(); ++jt )
      {
        if( (*jt)->type() == LlmInteractionTurn::Type::ToolCall )
        {
          mostRecentToolRequest = std::dynamic_pointer_cast<LlmToolRequest>( *jt );
          break;
        }
      }

      // Verify invocationIds match between tool results and requests
      if( mostRecentToolRequest && toolResults )
      {
        const std::vector<LlmToolCall> &requestCalls = mostRecentToolRequest->toolCalls();
        const std::vector<LlmToolCall> &resultCalls = toolResults->toolCalls();

        if( requestCalls.size() == resultCalls.size() )
        {
          bool allMatch = true;
          for( const LlmToolCall &resultCall : resultCalls )
          {
            bool foundMatch = false;
            for( const LlmToolCall &requestCall : requestCalls )
            {
              if( resultCall.invocationId == requestCall.invocationId )
              {
                foundMatch = true;
                break;
              }
            }
            if( !foundMatch )
            {
              allMatch = false;
              cerr << "Warning: Tool result invocationId '" << resultCall.invocationId
                   << "' does not match any tool request invocationId" << endl;
              assert( foundMatch && "Tool result invocationId should match a tool request" );
              break;
            }
          }//for( result calls )

          if( allMatch || (requestCalls.size() == 1) )
            (*it)->setRawContent( followupRequest.dump() );
        }else
        {
          cerr << "Warning: Tool request count (" << requestCalls.size()
               << ") != tool result count (" << resultCalls.size() << ")" << endl;
          assert( requestCalls.size() == resultCalls.size() );
        }
      }else
      {
        // No tool request found or cast failed - store raw content anyway
        (*it)->setRawContent( followupRequest.dump() );
      }

      break; // Only update the most recent tool result
    }
  }//for( walk backwards through responses )
}//void storeRawContentForToolResults(...)


void LlmInterface::setupJavaScriptBridge() {
  auto app = Wt::WApplication::instance();
  if (!app) {
    cout << "Warning: No WApplication instance for JavaScript bridge setup" << endl;
    return;
  }
  
  //cout << "Setting up JavaScript bridge for HTTP requests..." << endl;
  
  // Set up shared JavaScript functions (only injected once per page)
  // The makeRequest/llmHttpRequest functions are shared across all LlmInterface instances;
  // each instance registers its own callback in window.llmResponseCallbacks[instanceId].
  string sharedJsCode = R"(
    if ( !window.llmHttpRequest ) {
      window.requestRetryState = {};
      window.llmResponseCallbacks = {};
      window.llmAbortControllers = {};

      // Abort a single in-flight request (marks it cancelled so the catch handler won't auto-retry).
      window.llmAbortRequest = function(requestId) {
        var e = window.llmAbortControllers[requestId];
        if (e) { e.cancelled = true; try { e.controller.abort(); } catch(ex){} }
      };
      // Abort all in-flight requests (optionally limited to one instance).
      window.llmAbortAllRequests = function(instanceId) {
        for (var rid in window.llmAbortControllers) {
          var e = window.llmAbortControllers[rid];
          if (e && (!instanceId || e.instanceId === instanceId)) {
            e.cancelled = true; try { e.controller.abort(); } catch(ex){}
          }
        }
      };

      // Internal function to make a request (supports retry)
      function makeRequest(endpoint, requestJsonString, headersJsonString, requestId, instanceId, isRetry, rateLimitRetryCount) {
        var MAX_RATE_LIMIT_RETRIES = 6;
        var MAX_TRANSIENT_ERROR_RETRIES = 3;
        var DEFAULT_RATE_LIMIT_WAIT_MS = 5000;
        var MAX_RATE_LIMIT_WAIT_MS = 120000;
        var currentRateLimitRetry = rateLimitRetryCount || 0;

        var startTime = Date.now();
        var requestObj = null;

        try {
          requestObj = JSON.parse(requestJsonString);
        } catch(e) {
          console.error('Failed to parse request JSON:', e);
        }

        // Log request diagnostics
        if (!isRetry) {
          console.log('=== LLM Request ID', requestId, 'instance', instanceId, '===');
          console.log('Endpoint:', endpoint);
          console.log('Submit time:', new Date().toISOString());
          console.log('Request size:', requestJsonString.length, 'bytes');

          if (requestObj) {
            console.log('Model:', requestObj.model || 'not specified');
            console.log('Messages count:', requestObj.messages ? requestObj.messages.length : 0);
            console.log('Tools count:', requestObj.tools ? requestObj.tools.length : 0);

            // Calculate total conversation tokens (rough estimate)
            var totalChars = 0;
            if (requestObj.messages) {
              requestObj.messages.forEach(function(msg) {
                if (msg.content && typeof msg.content === 'string') {
                  totalChars += msg.content.length;
                }
              });
            }
            console.log('Estimated input chars:', totalChars);

            // Log truncated request JSON
            var jsonStr = JSON.stringify(requestObj);
            if (jsonStr.length > 80) {
              var truncated = jsonStr.substring(0, 70) + '...' + jsonStr.substring(jsonStr.length - 10);
              console.log('Request JSON (truncated):', truncated);
            } else {
              console.log('Request JSON:', jsonStr);
            }
          } else {
            var truncated = requestJsonString.length > 80
              ? requestJsonString.substring(0, 70) + '...' + requestJsonString.substring(requestJsonString.length - 10)
              : requestJsonString;
            console.log('Request JSON (raw, truncated):', truncated);
          }
        }

        // The C++ side builds the per-format headers (auth scheme, version, browser-access, etc.);
        // merge them over the default Content-Type.
        var headers = {
          'Content-Type': 'application/json'
        };
        try {
          var extraHeaders = JSON.parse(headersJsonString);
          for (var hk in extraHeaders) {
            if (Object.prototype.hasOwnProperty.call(extraHeaders, hk)) {
              headers[hk] = extraHeaders[hk];
            }
          }
        } catch(e) {
          console.error('Failed to parse request headers JSON:', e);
        }

        // Create AbortController for timeout handling (also registered so it can be cancelled externally)
        var controller = new AbortController();
        window.llmAbortControllers[requestId] = { controller: controller, instanceId: instanceId, cancelled: false };
        var timeoutMs = 300000; // 5 minutes
        var timeoutId = setTimeout(function() {
          var elapsed = ((Date.now() - startTime) / 1000).toFixed(1);
          console.error('=== LLM Request TIMEOUT (ID ' + requestId + ', instance ' + instanceId + (isRetry ? ', RETRY' : '') + ') ===');
          console.error('Elapsed time: ' + elapsed + 's');
          console.error('Timeout limit: ' + (timeoutMs / 1000) + 's');
          console.error('Endpoint: ' + endpoint);
          controller.abort();
        }, timeoutMs);

        if (!isRetry) {
          console.log('Timeout set for:', (timeoutMs / 1000) + 's');
          console.log('Initiating fetch...');
          //console.log('Sending request:', requestJsonString);
        }

        var httpStatus = 0;
        var retryAfterHeader = null;

        fetch(endpoint, {
          method: 'POST',
          headers: headers,
          body: requestJsonString,
          signal: controller.signal
        })
        .then(function(response) {
          var elapsed = ((Date.now() - startTime) / 1000).toFixed(1);
          console.log('=== LLM Response received (ID ' + requestId + ', instance ' + instanceId + (isRetry ? ', RETRY' : '') + ') ===');
          console.log('Status:', response.status, response.statusText);
          console.log('Elapsed time:', elapsed + 's');
          httpStatus = response.status;
          retryAfterHeader = response.headers.get('Retry-After');
          return response.text();
        })
        .then(function(responseText) {
          var elapsed = ((Date.now() - startTime) / 1000).toFixed(1);
          console.log('Response parsed, size:', responseText.length, 'bytes');
          console.log('Total round-trip time:', elapsed + 's');
          //console.log('Response content', responseText );

          // Clear the timeout since we got a response
          clearTimeout(timeoutId);

          // Check for rate limit (HTTP 429 or error code) and auto-retry
          console.log('Rate limit check: httpStatus=' + httpStatus + ', rateLimitRetry=' + currentRateLimitRetry);
          var isRateLimited = (httpStatus === 429);
          var rateLimitBodyObj = null;
          if (!isRateLimited && currentRateLimitRetry < MAX_RATE_LIMIT_RETRIES) {
            try {
              rateLimitBodyObj = JSON.parse(responseText);
              if (rateLimitBodyObj && rateLimitBodyObj.error
                  && rateLimitBodyObj.error.code === 'rate_limit_exceeded') {
                isRateLimited = true;
              }
            } catch (e) { /* not JSON, not a rate limit error */ }
          }

          // A transient server failure (gateway or upstream timeout, overloaded service) is retried
          //  the same way, but fewer times, so a persistent error is still reported promptly.
          if (!isRateLimited && currentRateLimitRetry < MAX_TRANSIENT_ERROR_RETRIES) {
            var isTransient = [408, 500, 502, 503, 504, 529].indexOf(httpStatus) >= 0;
            if (!isTransient) {
              try {
                var transientObj = rateLimitBodyObj || JSON.parse(responseText);
                isTransient = !!(transientObj && transientObj.error && transientObj.error.type === 'overloaded_error');
              } catch (e) { /* not JSON */ }
            }
            isRateLimited = isTransient;
          }

          if (isRateLimited && currentRateLimitRetry < MAX_RATE_LIMIT_RETRIES) {
            var waitMs = DEFAULT_RATE_LIMIT_WAIT_MS;

            // Try Retry-After header
            if (retryAfterHeader) {
              var headerSeconds = parseFloat(retryAfterHeader);
              if (!isNaN(headerSeconds) && headerSeconds > 0) {
                waitMs = Math.ceil(headerSeconds * 1000);
              }
            }

            // Try extracting wait time from response body message (overrides header if found)
            // Handles both "in 3.363s" and "in 242ms" formats
            try {
              if (!rateLimitBodyObj) {
                rateLimitBodyObj = JSON.parse(responseText);
              }
              var errMsg = '';
              if (rateLimitBodyObj && rateLimitBodyObj.error && rateLimitBodyObj.error.message) {
                errMsg = rateLimitBodyObj.error.message;
              }
              var msMatch = errMsg.match(/try again in (\d+\.?\d*)\s*ms/i);
              var secMatch = errMsg.match(/try again in (\d+\.?\d*)\s*s(?!.*ms)/i);
              if (msMatch) {
                var parsedMs = Math.ceil(parseFloat(msMatch[1]));
                if (parsedMs > 0) {
                  waitMs = parsedMs;
                }
              } else if (secMatch) {
                var parsedMs = Math.ceil(parseFloat(secMatch[1]) * 1000);
                if (parsedMs > 0) {
                  waitMs = parsedMs;
                }
              }
            } catch (e) {
              // JSON parse failed, use header value or default
            }

            // Clamp to max wait time and add buffer (API-reported times are minimums)
            if (waitMs > MAX_RATE_LIMIT_WAIT_MS) {
              waitMs = MAX_RATE_LIMIT_WAIT_MS;
            }
            waitMs += 1500;

            var nextRetry = currentRateLimitRetry + 1;
            console.log('=== Rate limit hit (ID ' + requestId + ', instance ' + instanceId
              + ') - auto-retry ' + nextRetry + '/' + MAX_RATE_LIMIT_RETRIES
              + ' after ' + (waitMs / 1000).toFixed(1) + 's ===');

            setTimeout(function() {
              console.log('=== Launching rate-limit retry ' + nextRetry + ' for request ID ' + requestId + ' ===');
              makeRequest(endpoint, requestJsonString, headersJsonString, requestId, instanceId, isRetry, nextRetry);
            }, waitMs);

            return;
          }

          // Check if we're a retry and original already completed
          if (isRetry && window.requestRetryState[requestId] && window.requestRetryState[requestId].originalCompleted) {
            console.log('Retry completed but original already succeeded - ignoring retry response');
            return;
          }

          // Mark as completed
          if (window.requestRetryState[requestId]) {
            window.requestRetryState[requestId].originalCompleted = true;
          }

          // If the HTTP status indicates failure (and this was not handled as a rate-limit retry
          // above), make sure C++ sees it as an error even when the provider returned a non-standard
          // error body (e.g. {"detail":...}, {"errors":[...]}, {"status":"error"}).  Without this,
          // such bodies fall through to the success parser and are shown as an empty "successful" turn.
          var deliverText = responseText;
          if (httpStatus >= 400) {
            var hasStdError = false;
            try {
              var bodyObj = JSON.parse(responseText);
              hasStdError = !!(bodyObj && (bodyObj.error
                || (bodyObj.choices && bodyObj.choices[0] && bodyObj.choices[0].error)));
            } catch (e) { /* non-JSON body */ }
            if (!hasStdError) {
              deliverText = JSON.stringify({
                error: {
                  type: 'http_error',
                  code: httpStatus,
                  message: 'HTTP ' + httpStatus + ' error from LLM endpoint',
                  body: responseText
                }
              });
            }
          }

          // Request is complete - drop its abort controller registration.
          delete window.llmAbortControllers[requestId];

          // Route response to the correct LlmInterface instance's callback
          var cb = window.llmResponseCallbacks[instanceId];
          if (cb) {
            console.log( 'Sent back for requestId:', requestId);
            cb(deliverText, requestId);
          } else {
            console.error('No llmResponseCallback registered for instance', instanceId);
          }
        })
        .catch(function(error) {
          var elapsed = ((Date.now() - startTime) / 1000).toFixed(1);

          // Clear the timeout since we got an error
          clearTimeout(timeoutId);

          // If this request was explicitly cancelled, do not retry or deliver an error - the C++
          // side has already finalized the conversation.
          var ctrlEntry = window.llmAbortControllers[requestId];
          if (ctrlEntry && ctrlEntry.cancelled) {
            console.log('Request ' + requestId + ' was cancelled by user - not retrying');
            delete window.llmAbortControllers[requestId];
            delete window.requestRetryState[requestId];
            return;
          }

          var errorType = error.name === 'AbortError' ? 'timeout_error' : 'network_error';

          // If this is the original request (not a retry) and it's a retryable error, attempt retry
          if (!isRetry && (errorType === 'timeout_error' || errorType === 'network_error')) {
            console.error('=== LLM Request ERROR (ID ' + requestId + ', instance ' + instanceId + ') - attempting retry ===');
            console.error('Error type:', errorType);

            // Initialize retry state
            if (!window.requestRetryState[requestId]) {
              window.requestRetryState[requestId] = { isRetrying: true, originalCompleted: false };
            }

            // Launch retry after small delay (100ms)
            setTimeout(function() {
              console.log('=== Launching retry for request ID ' + requestId + ' ===');
              makeRequest(endpoint, requestJsonString, headersJsonString, requestId, instanceId, true);
            }, 100);

            // Don't send error to C++ yet - wait for retry
            return;
          }

          // This is a retry that also failed, OR original completed during retry
          if (window.requestRetryState[requestId] && window.requestRetryState[requestId].originalCompleted) {
            console.log('Retry failed but original already succeeded - ignoring');
            delete window.requestRetryState[requestId];
            return;
          }

          console.error('=== LLM Request ERROR (ID ' + requestId + ', instance ' + instanceId + (isRetry ? ', after retry' : '') + ') ===');
          console.error('Error type:', errorType);
          console.error('Error message:', error.message);
          console.error('Elapsed time:', elapsed + 's');

          // Clean up retry state and abort registration
          delete window.requestRetryState[requestId];
          delete window.llmAbortControllers[requestId];

          // Send error response to C++
          var errorResponse = JSON.stringify({
            error: {
              message: 'HTTP request failed: ' + error.message,
              type: errorType,
              elapsed_seconds: parseFloat(elapsed),
              request_id: requestId,
              retry_attempted: isRetry
            }
          });

          var cb = window.llmResponseCallbacks[instanceId];
          if (cb) {
            cb(errorResponse, requestId);
          } else {
            console.error('No llmResponseCallback registered for instance', instanceId);
          }
        });
      }

      // Public entry point - always starts as non-retry
      window.llmHttpRequest = function(endpoint, requestJsonString, headersJsonString, requestId, instanceId) {
        makeRequest(endpoint, requestJsonString, headersJsonString, requestId, instanceId, false);
      };

      console.log('LLM JavaScript bridge initialized with automatic retry support');
    }
  )";

  app->doJavaScript( sharedJsCode );

  // Register this instance's callback in the JavaScript registry
  const string callbackJs =
    "if (!window.llmResponseCallbacks) { window.llmResponseCallbacks = {}; }\n"
    "window.llmResponseCallbacks['" + m_instanceId + "'] = function(response, requestId) { "
    "" + m_responseSignal->createCall({"response", "requestId"}) + ";"
    "};";

  app->doJavaScript( callbackJs );

  //cout << "JavaScript bridge setup complete" << endl;
}


#if( USE_NATIVE_HTTP_CLIENT )
namespace
{
// These mirror the constants in the browser bridge above, so that a provider behaves the same
//  whichever transport carried the request.  Kept deliberately in step with the JS values at
//  LlmInterface.cpp ~5807: MAX_RATE_LIMIT_RETRIES / MAX_TRANSIENT_ERROR_RETRIES /
//  DEFAULT_RATE_LIMIT_WAIT_MS / MAX_RATE_LIMIT_WAIT_MS, and the single 100 ms network retry.
const int sm_max_rate_limit_retries = 6;
const int sm_max_transient_error_retries = 3;
const int sm_default_rate_limit_wait_ms = 5000;
const int sm_max_rate_limit_wait_ms = 120000;
const int sm_network_retry_delay_ms = 100;


/** Case-insensitive header lookup. */
std::string find_header( const std::vector<std::pair<std::string,std::string>> &headers,
                        const std::string &name )
{
  for( const std::pair<std::string,std::string> &kv : headers )
  {
    if( SpecUtils::iequals_ascii( kv.first, name ) )
      return kv.second;
  }
  return std::string();
}//find_header(...)


/** Whether a response should be retried as a rate-limit, mirroring the browser path: an HTTP 429,
 or a body carrying error.code == "rate_limit_exceeded". */
bool is_rate_limited( int status, const std::string &body )
{
  if( status == 429 )
    return true;

  try
  {
    const nlohmann::json parsed = nlohmann::json::parse( body );
    if( parsed.contains("error") && parsed["error"].is_object() )
      return (parsed["error"].value("code", std::string()) == "rate_limit_exceeded");
  }catch( const std::exception & )
  {
    // Not JSON, so not a structured rate-limit error.
  }

  return false;
}//is_rate_limited(...)


/** Whether a response is a server-side failure that is usually transient (a gateway or upstream
 timeout, or an overloaded service), so worth a few retries, mirroring the browser path: HTTP 408,
 500, 502, 503, 504 or 529, or a body carrying error.type == "overloaded_error". */
bool is_transient_server_error( const int status, const std::string &body )
{
  if( (status == 408) || (status == 500) || (status == 502) || (status == 503)
      || (status == 504) || (status == 529) )
    return true;

  try
  {
    const nlohmann::json parsed = nlohmann::json::parse( body );
    if( parsed.contains("error") && parsed["error"].is_object() )
      return (parsed["error"].value("type", std::string()) == "overloaded_error");
  }catch( const std::exception & )
  {
    // Not JSON (or an unexpected shape), so not a structured overload error.
  }

  return false;
}//is_transient_server_error(...)


/** How long to wait before a rate-limit retry.

 Prefers the Retry-After header, then a "try again in 3.363s" / "in 242ms" phrase in the error
 message (several providers only report the delay there), then a default.  Clamped, then padded,
 because the API-reported figure is a minimum.
 */
int rate_limit_wait_ms( const std::string &retryAfterHeader, const std::string &body )
{
  int waitMs = sm_default_rate_limit_wait_ms;

  // Limited before it is made an int, as it could be anything (e.g., a time since 1970, instead of how long to wait).
  const auto to_wait_ms = []( const double ms ) -> int {
    return static_cast<int>( std::ceil( std::min( ms, static_cast<double>(sm_max_rate_limit_wait_ms) ) ) );
  };

  if( !retryAfterHeader.empty() )
  {
    try
    {
      const double seconds = std::stod( retryAfterHeader );
      if( seconds > 0.0 )
        waitMs = to_wait_ms( seconds * 1000.0 );
    }catch( const std::exception & )
    {
      // Retry-After may be an HTTP-date rather than a delta; fall through to the default.
    }
  }//if( a Retry-After header was sent )

  try
  {
    const nlohmann::json parsed = nlohmann::json::parse( body );
    std::string msg;
    if( parsed.contains("error") && parsed["error"].is_object() )
      msg = parsed["error"].value( "message", std::string() );

    if( !msg.empty() )
    {
      std::smatch m;
      const std::regex msRe( R"(try again in (\d+\.?\d*)\s*ms)", std::regex::icase );
      const std::regex secRe( R"(try again in (\d+\.?\d*)\s*s)", std::regex::icase );

      if( std::regex_search( msg, m, msRe ) )
      {
        const int parsedMs = to_wait_ms( std::stod(m[1].str()) );
        if( parsedMs > 0 )
          waitMs = parsedMs;
      }else if( std::regex_search( msg, m, secRe ) )
      {
        const int parsedMs = to_wait_ms( std::stod(m[1].str()) * 1000.0 );
        if( parsedMs > 0 )
          waitMs = parsedMs;
      }
    }//if( there was an error message to scan )
  }catch( const std::exception & )
  {
    // Non-JSON body, or an unparsable number; keep whatever we have.
  }

  return waitMs + 1500;
}//rate_limit_wait_ms(...)


/** Wrap a non-2xx response that carries no recognizable error object.

 Without this, a provider returning something like {"detail":...} or an HTML error page for a
 500 would fall through to the success parser and be shown as an empty but successful turn.
 Mirrors the browser path at LlmInterface.cpp ~4715.
 */
std::string normalize_http_error( int status, const std::string &body )
{
  if( status < 400 )
    return body;

  bool hasStdError = false;
  try
  {
    const nlohmann::json parsed = nlohmann::json::parse( body );
    hasStdError = (parsed.contains("error")
                   || (parsed.contains("choices") && parsed["choices"].is_array()
                       && !parsed["choices"].empty() && parsed["choices"][0].contains("error")));
  }catch( const std::exception & )
  {
    // Non-JSON body - definitely not a standard error object.
  }

  if( hasStdError )
    return body;

  nlohmann::json wrapped;
  wrapped["error"]["type"] = "http_error";
  wrapped["error"]["code"] = status;
  wrapped["error"]["message"] = "HTTP " + std::to_string(status) + " error from LLM endpoint";
  wrapped["error"]["body"] = body;
  return wrapped.dump();
}//normalize_http_error(...)


/** Turn a transport failure into the same {error:{...}} envelope the response parser expects.

 The `type` and `retry_attempted` fields are not cosmetic: LlmInterface maps them onto
 ErrorType::Timeout vs ::Network and onto setRetryAttempted(), which the interaction display
 renders differently.  Reporting everything as an un-retried network error would make the native
 path describe failures differently from the browser path.
 */
std::string transport_error_body( const NativeHttp::Completion &result, const bool retried )
{
  const bool timedOut = (result.ec == NativeHttp::Error::Timeout)
                        || (result.ec == NativeHttp::Error::IdleTimeout);

  nlohmann::json wrapped;
  wrapped["error"]["type"] = timedOut ? "timeout_error" : "network_error";
  wrapped["error"]["retry_attempted"] = retried;
  wrapped["error"]["code"] = result.ec.value();
  wrapped["error"]["message"] = result.ec.message()
                                + (result.detail.empty() ? std::string() : ("  " + result.detail));
  wrapped["error"]["backend"] = NativeHttp::backendName();
  return wrapped.dump();
}//transport_error_body(...)

}//namespace


bool LlmInterface::useNativeHttpBackend() const
{
  if( !m_config )
    return false;

  const LlmConfig::LlmApi::HttpBackend configured = m_config->llmApi.httpTransport();
  if( configured != LlmConfig::LlmApi::HttpBackend::Native )
    return false;

  if( NativeHttp::available() )
    return true;

#if( BUILD_AS_MCP_HTTP_SERVER || BUILD_AS_MCP_STDIO_SERVER )
  // An MCP agent server must never hand API keys to the browser, and the stdio server has none; the
  //  request then fails with the native backend's error, instead of falling back (both servers also
  //  check at startup).
  return true;
#endif

  // Asked for, but not built in (or built without TLS support).  Falling back to the browser is
  //  better than failing outright - it is what the user had before - but say so, because for a
  //  provider that blocks CORS the browser attempt will fail in a much less obvious way.
  static bool warned = false;
  if( !warned )
  {
    warned = true;
    cerr << "LLM config asks for the native HTTP transport, but this build has none usable ("
         << NativeHttp::backendName() << "); falling back to the browser." << endl;
  }

  return false;
}//LlmInterface::useNativeHttpBackend()


void LlmInterface::startNativeRequest( const std::string &endpoint,
                                      const std::vector<std::pair<std::string,std::string>> &headers,
                                      const std::string &requestStr,
                                      const int requestId,
                                      const int attempt,
                                      const int rateLimitRetry )
{
  Wt::WApplication * const app = Wt::WApplication::instance();
  const std::string sessionId = app ? app->sessionId() : std::string();

  NativeHttp::Request req;
  req.url = endpoint;
  req.method = "POST";
  req.body = requestStr;
  // Content-Type first, so a provider that sets its own overrides it - the browser path builds the
  //  header object the same way round (default, then merge the C++-supplied headers over it).
  req.headers.emplace_back( "Content-Type", "application/json" );
  for( const std::pair<std::string,std::string> &kv : headers )
  {
    const std::vector<std::pair<std::string,std::string>>::iterator pos
        = std::find_if( begin(req.headers), end(req.headers),
                        [&kv]( const std::pair<std::string,std::string> &existing ){
                          return SpecUtils::iequals_ascii( existing.first, kv.first );
                        } );
    if( pos == end(req.headers) )
      req.headers.push_back( kv );
    else
      pos->second = kv.second;
  }

  // The default timeouts are kept: 300 s, as the browser path has, which is under the 600 s
  //  conversation watchdog, so a transport failure is reported as one.  Requests are not streamed, so
  //  no byte arrives until the whole completion is ready, and the idle timeout has to be as long too.

  const LlmConfig::LlmApi &api = m_config->llmApi;
  req.proxyUrl = api.httpProxyUrl;
  req.caBundlePath = api.httpCaBundlePath;
  req.disableCertVerification = api.httpDisableCertCheck;

  // Accumulated on the session thread (callbacks are marshalled there), so no locking needed.
  const std::shared_ptr<std::string> body = std::make_shared<std::string>();
  const std::shared_ptr<std::vector<std::pair<std::string,std::string>>> respHeaders
      = std::make_shared<std::vector<std::pair<std::string,std::string>>>();

  NativeHttp::StreamHandler handler;
  handler.onHeaders = [respHeaders]( int, const NativeHttp::HeaderList &hdrs ){
    *respHeaders = hdrs;   // kept for Retry-After on a rate-limit retry
  };

  handler.onChunk = [body]( std::string_view chunk ){
    body->append( chunk.data(), chunk.size() );
    return true;
  };

  handler.onComplete = [this, body, respHeaders, endpoint, headers, requestStr, requestId, attempt,
                        rateLimitRetry]( const NativeHttp::Completion &result ){
    // Safe to destroy the Call from inside its own completion handler: the executing
    //  std::function is a copy owned by the posted event, and the shared request state is kept
    //  alive by that same event, so neither is freed out from under us here.  Any retry timer
    //  left over from a previous attempt goes at the same time - by now it has finished firing.
    m_nativeCalls.erase( requestId );
    m_nativeRetryTimers.erase( requestId );

    // A request that is no longer pending was cancelled or cleared; nothing to deliver.
    if( m_pendingRequests.find(requestId) == m_pendingRequests.end() )
      return;

    const bool transportFailed = static_cast<bool>( result.ec );

    // A cancellation is the one outcome we deliberately do not report, because whoever asked for
    //  it has already finalized the conversation.  But only trust that when the request is also
    //  gone from m_pendingRequests, which is what every cancellation path clears - a backend that
    //  merely *reports* Cancelled must still be surfaced, or the conversation would sit
    //  "pending" until the 600 s watchdog with nothing shown to the user.
    const bool reportsCancelled = (result.ec == NativeHttp::Error::Cancelled)
                                  || (result.ec == NativeHttp::Error::AbortedByHandler);
    if( reportsCancelled )
    {
      cerr << "LLM native request " << requestId << " reported cancelled without having been"
              " cancelled here (" << result.detail << ") - treating as a transport failure"
           << endl;
    }

    // A rate limit, or a transient server failure (retried fewer times, so a persistent error is
    //  still reported promptly).
    const bool rateLimited = !transportFailed && is_rate_limited( result.status, *body );
    const bool transientError = !transportFailed && !rateLimited
                                && is_transient_server_error( result.status, *body );
    if( (rateLimited && (rateLimitRetry < sm_max_rate_limit_retries))
        || (transientError && (rateLimitRetry < sm_max_transient_error_retries)) )
    {
      const std::string retryAfter = find_header( *respHeaders, "Retry-After" );
      const int waitMs = rate_limit_wait_ms( retryAfter, *body );

      cerr << "LLM " << (rateLimited ? "rate limited" : ("server error HTTP " + std::to_string(result.status)))
           << " (id " << requestId << "); retry " << (rateLimitRetry + 1) << "/"
           << (rateLimited ? sm_max_rate_limit_retries : sm_max_transient_error_retries)
           << " in " << (waitMs / 1000.0) << "s" << endl;

      scheduleNativeRetry( endpoint, headers, requestStr, requestId, attempt,
                          rateLimitRetry + 1, waitMs );
      return;
    }//if( rate limited and retries remain )

    // One automatic retry on a transport failure, matching the browser path.  Deliberately not
    //  retried for a certificate or proxy-auth problem: those are configuration, not transience,
    //  and retrying only delays a message the user needs to see.
    bool worthRetrying = transportFailed
        && (result.ec != NativeHttp::Error::TlsCertificateUntrusted)
        && (result.ec != NativeHttp::Error::ProxyAuthRequired)
        && (result.ec != NativeHttp::Error::OptionUnsupported)
        && (result.ec != NativeHttp::Error::BackendUnavailable)
        && (result.ec != NativeHttp::Error::ResponseTooLarge);

    // Not every backend can tell that a chunked response is missing its end, so a successful one
    //  that is not JSON is taken to be cut off by the connection dropping, and is also retried.
    if( !transportFailed && (result.status >= 200) && (result.status < 300) && (attempt == 0) )
    {
      try
      {
        parseLenientJson( *body );
      }catch( const std::exception & )
      {
        worthRetrying = true;
      }
    }//if( a successful first attempt )

    if( worthRetrying && (attempt == 0) )
    {
      cerr << "LLM native request " << requestId << " failed ("
           << (transportFailed ? result.ec.message() : std::string("the response is not complete JSON"))
           << "); retrying once" << endl;
      scheduleNativeRetry( endpoint, headers, requestStr, requestId, attempt + 1,
                          rateLimitRetry, sm_network_retry_delay_ms );
      return;
    }//if( worth one more try )

    const std::string deliver = transportFailed ? transport_error_body( result, (attempt > 0) )
                                                : normalize_http_error( result.status, *body );

    handleJavaScriptResponse( deliver, requestId );
  };

  m_nativeCalls[requestId] = NativeHttp::start( req, handler, sessionId );
}//LlmInterface::startNativeRequest(...)


void LlmInterface::scheduleNativeRetry( const std::string &endpoint,
                                       const std::vector<std::pair<std::string,std::string>> &headers,
                                       const std::string &requestStr,
                                       const int requestId,
                                       const int attempt,
                                       const int rateLimitRetry,
                                       const int delayMs )
{
  std::unique_ptr<SessionTimer> timer = std::make_unique<SessionTimer>( [this, endpoint, headers, requestStr,
                                                                        requestId, attempt, rateLimitRetry](){
    // The entry is reaped by the next onComplete for this request id, or by cancelNativeRequests().

    // The request may have been cancelled or cleared while the retry was pending.
    if( m_pendingRequests.find(requestId) == m_pendingRequests.end() )
      return;

    armWatchdog();  // as for any request sent; two that time out do not fit in one watchdog interval
    startNativeRequest( endpoint, headers, requestStr, requestId, attempt, rateLimitRetry );
  } );
  timer->setSingleShot( true );
  timer->setInterval( std::chrono::milliseconds(delayMs) );
  timer->start();
  m_nativeRetryTimers[requestId] = std::move( timer );
}//LlmInterface::scheduleNativeRetry(...)


void LlmInterface::cancelNativeRequests()
{
  // Destroying a Call cancels it silently, which is what teardown wants - the conversation has
  //  already been finalized by whoever asked for the cancel.
  m_nativeCalls.clear();
  m_nativeRetryTimers.clear();
}//LlmInterface::cancelNativeRequests()
#endif //USE_NATIVE_HTTP_CLIENT


void LlmInterface::handleJavaScriptResponse(std::string response, int requestId)
{
  if( m_debug_stream )
  {
    (*m_debug_stream) << "\n\n=== Recieved requestId=" << requestId << " ===" << endl;
    SpecUtils::trim( response );
    
    std::string responsePreview = response;
    SpecUtils::ireplace_all( responsePreview, "\n", " ");
    SpecUtils::ireplace_all( responsePreview, "\r", "");
    if( responsePreview.length() > 300 )
      responsePreview = responsePreview.substr(0, 300) + "...";
    (*m_debug_stream) << "Response: " << response << endl;
  }

  // Ending this request and sending whatever it leads to (tool results, a sub-agent, a follow-up) is
  //  one activity change, not a pass through Idle.
  const ActivityBatch batch( *this );

  std::shared_ptr<LlmInteraction> convo;
  PendingRequest pendingRequest;

  try
  {
    // Find and remove the pending request
    if( m_pendingRequests.find(requestId) != m_pendingRequests.end() )
    {
      pendingRequest = std::move(m_pendingRequests[requestId]);
      m_pendingRequests.erase(requestId);

      // Set before any response turn is added, so the display can show the round-trip time.
      if( const shared_ptr<LlmInteractionTurn> requestTurn = pendingRequest.requestTurn.lock() )
        requestTurn->setCallDuration( chrono::duration_cast<chrono::milliseconds>(
                                        chrono::steady_clock::now() - pendingRequest.sendTime ) );
      updateActivityState();
    }else
    {
      // A response for an unknown request id is a legitimate race (a late/timed-out browser fetch
      // arriving after the request was cleared by resetWithConfig()/teardown/cancel), so ignore it
      // rather than asserting.  Monotonic request ids ensure it cannot be confused with a new request.
      cerr << "Ignoring response for unknown/cleared request id=" << requestId << endl;
      if( m_debug_stream )
        (*m_debug_stream) << "Ignoring response for unknown/cleared request id=" << requestId << endl;
      return;
    }
    
    convo = pendingRequest.conversation.lock();
    if( !convo )
    {
      cerr << "For JavaScript response, found original request, but conversation is nullptr, so ending this conversation." << endl;
      assert( convo );

      return;
    }//if( !convo )

    // A valid response for a live conversation arrived, so it is still making progress: restart the
    // watchdog so its window covers the synchronous render below and the subsequent Wt flush.  In a
    // genuine render/flush hang no terminal signal fires, so the timer stays armed and backstops the
    // stall.  (Done only after the request/convo are confirmed valid so an orphan response - unknown
    // request id or dead convo, handled above - does not needlessly re-arm.)
    armWatchdog();

    // Check for errors first
    if( m_debug_stream )
      (*m_debug_stream) << "--- about to parse response to json --- " << endl;
    
    json responseJson = parseLenientJson( response );
    
    if( m_debug_stream )
      (*m_debug_stream) << "--- done parsing response to json --- " << endl;


    // In addition to checking for error, check status == 400...
    // We get here
    // "[{\n  \"error\": {\n    \"code\": 401,\n    \"message\": \"Request had invalid authentication credentials. Expected OAuth 2 access token, login cookie or other valid authentication credential. See https://developers.google.com/identity/sign-in/web/devconsole-project.\",\n    \"status\": \"UNAUTHENTICATED\",\n    \"details\": [\n      {\n        \"@type\": \"type.googleapis.com/google.rpc.ErrorInfo\",\n        \"reason\": \"ACCESS_TOKEN_TYPE_UNSUPPORTED\",\n        \"metadata\": {\n          \"method\": \"google.cloud.aiplatform.v1beta1.PredictionService.ChatCompletions\",\n          \"service\": \"aiplatform.googleapis.com\"\n        }\n      }\n    ]\n  }\n}\n]
    if( responseJson.is_array() && (responseJson.size() == 1) && responseJson[0].is_object() )
    {
      responseJson = responseJson[0];
    }//if( responseJson.is_array() && responseJson.size() > 0 )

    // TODO: we need to make sure `handleApiResponse` gives an error if it doesnt recognize the format of the result - it currently doesnt


    // Note: `choices` is an array, so `choices.contains("error")` is always false (it checks for an
    // array *element*-key, not an object key) - look inside the first choice instead.
    const bool choiceHasError = responseJson.contains("choices")
                                && responseJson["choices"].is_array()
                                && !responseJson["choices"].empty()
                                && responseJson["choices"][0].is_object()
                                && responseJson["choices"][0].contains("error")
                                && !responseJson["choices"][0]["error"].is_null();
    const bool hasError = (responseJson.contains("error") && !responseJson["error"].is_null());
    if( hasError || choiceHasError )
    {
      if( resendWithoutMismatchedThinking( convo, response ) )
        return;

#if( PERFORM_DEVELOPER_CHECKS && BUILD_AS_LOCAL_SERVER )
      const auto now = chrono::time_point_cast<chrono::microseconds>( chrono::system_clock::now() );
      string now_str = SpecUtils::to_iso_string( now );
      const string::size_type period_pos = now_str.find('.');
      if( period_pos != string::npos )
        now_str = now_str.substr(0,period_pos);
        
      string debug_name = "llm_request_with_error_id" + std::to_string(requestId) + "_" + now_str + ".json";
      string debug_result = "llm_result_with_error_id" + std::to_string(requestId) + "_" + now_str + ".json";
#ifdef _WIN32
      const std::wstring wdebug_name = SpecUtils::convert_from_utf8_to_utf16(debug_name);
      std::ofstream output_request_json( wdebug_name.c_str(), ios::binary | ios::out );
      const std::wstring wdebug_result = SpecUtils::convert_from_utf8_to_utf16(debug_result);
      std::ofstream output_result_json( wdebug_result.c_str(), ios::binary | ios::out );
#else
      std::ofstream output_request_json( debug_name.c_str(), ios::binary | ios::out);
      std::ofstream output_result_json( debug_result.c_str(), ios::binary | ios::out );
#endif
      if( output_request_json )
        output_request_json << pendingRequest.requestJson.dump(2);
      if( output_result_json )
        output_result_json << response;
      cout << "\nLLM request error: wrote request input and output to '"
      << debug_name << "', and '" << debug_result << "', respectively."
      << endl << endl;
      if( m_debug_stream )
        (*m_debug_stream) << "\nLLM request error: wrote request input and output to '"
        << debug_name << "', and '" << debug_result << "', respectively."
        << endl << endl;
#endif //#if( PERFORM_DEVELOPER_CHECKS && BUILD_AS_LOCAL_SERVER )
      
      // Determine error type from JavaScript response
      LlmInteractionError::ErrorType errorType = LlmInteractionError::ErrorType::Unknown;
      bool retryAttempted = false;

      const json &errorObj = hasError ? responseJson["error"] : responseJson["choices"][0]["error"];
      string errorMsg = "LLM API Error: " + errorObj.dump(2);

      if( errorObj.is_object() )
      {
        /* Example `errorObj`:
         {
           "code": 401,
           "message": "Request had invalid authentication ...",
           "status": "UNAUTHENTICATED",
           "details": [{"@type": "type.googleapis.com/google.rpc.ErrorInfo", "reason": "ACCESS_TOKEN_TYPE_UNSUPPORTED", "metadata": {...}
         }
        */

        if( errorObj.contains("code")
           && ((errorObj["code"].is_number() && errorObj["code"] == 401)
               || (errorObj["code"].is_string() && errorObj["code"] == "401")) )
        {
          string msg = "Response code 401 (Unauthorized).";
          if( errorObj.contains("message") && errorObj["message"].is_string() )
            msg += " Message: " + errorObj["message"].get<string>();
          errorMsg = msg + "\n" + errorMsg;
          errorType = LlmInteractionError::ErrorType::LlmApi;
        }

        // Check for error type field from JavaScript
        if( errorObj.contains("type") && errorObj["type"].is_string() )
        {
          const std::string typeStr = errorObj["type"].get<std::string>();
          if( typeStr == "timeout_error" )
            errorType = LlmInteractionError::ErrorType::Timeout;
          else if( typeStr == "network_error" )
            errorType = LlmInteractionError::ErrorType::Network;
          else
            errorType = LlmInteractionError::ErrorType::LlmApi;
        }

        // Check if automatic retry was attempted
        if( errorObj.contains("retry_attempted") && errorObj["retry_attempted"].is_boolean() )
          retryAttempted = errorObj["retry_attempted"].get<bool>();
      }

      cerr << errorMsg << endl;
      if( m_debug_stream )
        (*m_debug_stream) << errorMsg << endl;

      // Add error to conversation history with type
      std::shared_ptr<LlmInteractionError> errorResponse = nullptr;
      if( m_history )
      {
        errorResponse = m_history->addErrorMessage( errorMsg, response, convo, errorType );
        if( errorResponse )
          errorResponse->setRetryAttempted( retryAttempted );
      }

      // IMPORTANT: Do NOT set finishTime for any errors - all errors pause the conversation
      // The user can either retry or continue anyway via UI buttons.  That includes a sub-agent: its
      // parent's tool round stays in flight until the user picks one (or presses Stop), unless no one
      // is there to - see setUnattended() and the handleSubAgentError() call below.
      cerr << "Conversation PAUSED due to error (type: "
           << static_cast<int>(errorType) << ")" << endl;
      if( m_debug_stream )
        (*m_debug_stream) << "Conversation PAUSED due to error (type: " << static_cast<int>(errorType) << ")" << endl;

      // On error, clean up deferred tool results for THIS conversation only (the response that would
      // have resolved them never arrived).  Previously this cleared the ENTIRE map, orphaning
      // unrelated in-flight conversations' tool rounds (they would then never finalize).
      if( convo && !m_deferredToolResults.empty() )
      {
        size_t cleared = 0;
        for( auto it = m_deferredToolResults.begin(); it != m_deferredToolResults.end(); )
        {
          if( it->second.conversationId == convo->conversationId )
          {
            it = m_deferredToolResults.erase( it );
            ++cleared;
          }else
          {
            ++it;
          }
        }
        if( cleared )
        {
          updateDeferredSweepTimer();
          assertDeferredInvariants();
          updateActivityState();
          if( m_debug_stream )
            (*m_debug_stream) << "Error response - cleared " << cleared
              << " orphaned deferred tool result(s) for this conversation" << endl;
        }
      }

      // If the FAILED request was the compaction/summarization request, don't strand the user's
      // queued message - clear the slot and re-send it as a normal request so the conversation
      // continues (just without a fresh summary).  Done before the error-signal check below so the
      // re-sent request is counted in m_pendingRequests and we don't spuriously signal failure.
      if( pendingRequest.isSummarizationRequest )
      {
        if( m_debug_stream )
          (*m_debug_stream) << "Summarization request failed - sending queued user message(s) without summary" << endl;
        flushSummarizationQueue();
      }//if( pendingRequest.isSummarizationRequest )

      const size_t terminalSignals = m_terminalSignalCount;
      handleSubAgentError( convo );

      // Signal that an error response was received - unless something is still in flight, such as
      //  the tool round of a sub-agent's parent, which waits on this sub-agent being retried.
      emitResponseErrorIfDone( terminalSignals );
      return;
    }
    
    // Handle summarization responses specially - apply summary, then send queued user message
    if( pendingRequest.isSummarizationRequest )
    {
      if( m_debug_stream )
        (*m_debug_stream) << "=== Processing summarization response ===" << endl;

      // Extract the summary text from the LLM response (format-agnostic, via the active protocol).
      ParsedLlmResponse parsed;
      try
      {
        assert( m_protocol );
        parsed = m_protocol->parseResponse( responseJson );
      }catch( const std::exception &e )
      {
        cerr << "Error extracting summary from LLM response: " << e.what() << endl;
      }
      const auto [summaryText, summaryThinking] = extractThinkingAndContent( parsed.content );

      // Count the compaction call's tokens/cost on its own (visible) conversation - before any turn
      //  is added, so the display picks them up.  But its prompt carried the whole pre-compaction
      //  history, and this is the newest conversation, so leave lastCallPromptTokens unset or
      //  shouldSummarize() would read it as the context still being nearly full.
      add_parsed_usage( *m_history, convo, parsed );
      convo->lastCallPromptTokens.reset();

      if( summaryText.empty() )
      {
        cerr << "Summarization response was empty, skipping summary application" << endl;
        if( m_debug_stream )
          (*m_debug_stream) << "Warning: Summarization response was empty" << endl;
      }else
      {
        if( m_debug_stream )
          (*m_debug_stream) << "Applying summary (" << summaryText.size() << " chars)" << endl;

        // Add the summary response to the summarization conversation (visible in the widget)
        m_history->addAssistantMessageWithThinking( summaryText, summaryThinking, response, convo, parsed.cutOff );

        // Apply the summary to replace older conversations; it does not cover what was added since it was
        //  asked for (`convo`, and any newer), so that is kept in addition.
        const vector<shared_ptr<LlmInteraction>> &convos = m_history->getConversations();
        const size_t numAdded = static_cast<size_t>( end(convos) - std::find( begin(convos), end(convos), convo ) );
        m_history->applySummary( SpecUtils::trim_copy( summaryText ), LlmConversationHistory::sm_keepRecentCount + numAdded );
      }

      // The compaction conversation is done - mark it so, as with an empty summary it got no final
      //  turn, and its display would otherwise keep counting.
      if( convo && !convo->finishTime.has_value() )
      {
        convo->finishTime = std::chrono::system_clock::now();
        convo->conversationFinished.emit();
      }

      // Now send any queued user message(s)
      const bool hadQueued = !m_summarizationPendingConvos.empty();
      const size_t terminalSignals = m_terminalSignalCount;
      const bool allSent = flushSummarizationQueue();

      if( !hadQueued )
      {
        // No queued user conversation - this is expected for manual compaction.
        // Emit conversationFinished so the UI re-enables input.
        if( m_debug_stream )
          (*m_debug_stream) << "Summarization completed (no queued user message - manual compaction)" << endl;

        if( m_pendingRequests.empty() && m_deferredToolResults.empty() )
          emitConversationFinished();
      }else if( !allSent )
      {
        // A queued message could not be sent (it has an error turn); end the turn if nothing else is.
        emitResponseErrorIfDone( terminalSignals );
      }

      return;
    }//if( summarization request )

    if( pendingRequest.isSubAgentRequest && m_debug_stream )
      (*m_debug_stream) << "=== Processing sub-agent response for: " << agentTypeToString(convo->agent_type) << " ===" << endl;

    handleApiResponse( response, convo, requestId );
  }catch( const json::parse_error &e )
  {
    string errorMsg = "Failed to parse LLM response as JSON: " + string(e.what());

    cerr << errorMsg << endl << "Raw response: " << response << endl;
    if( m_debug_stream )
      (*m_debug_stream) << errorMsg << endl << "Raw response: " << response << endl;

    if( m_history && convo )
      m_history->addErrorMessage( errorMsg, response, convo, LlmInteractionError::ErrorType::JsonParse );

    if( pendingRequest.isSummarizationRequest )
      flushSummarizationQueue();  // As for the errors above: send what was waiting on the summary

    const size_t terminalSignals = m_terminalSignalCount;
    handleSubAgentError( convo );
    emitResponseErrorIfDone( terminalSignals );
  }catch( const std::exception &e )
  {
    string errorMsg = "Error processing LLM response: " + string(e.what());

    cout << errorMsg << endl;
    if( m_debug_stream )
      (*m_debug_stream) << errorMsg << endl;

    if( m_history && convo )
      m_history->addErrorMessage( errorMsg, response, convo, LlmInteractionError::ErrorType::Unknown );

    if( pendingRequest.isSummarizationRequest )
      flushSummarizationQueue();  // As for the errors above: send what was waiting on the summary

    const size_t terminalSignals = m_terminalSignalCount;
    handleSubAgentError( convo );
    emitResponseErrorIfDone( terminalSignals );
  }
}

std::pair<int,std::string> LlmInterface::makeTrackedApiCall( const nlohmann::json& requestJson,
                                      std::shared_ptr<LlmInteraction> convo )
{
  assert( convo );
  
  const int requestId = m_nextRequestId++;  

  // The turn the LLM will be responding to - the last turn, if it is one we send (not, e.g., the
  //  ToolCall a retry after a failed tool round leaves last, whose callDuration is the tools' time);
  //  its callDuration is set when the response arrives.
  std::shared_ptr<LlmInteractionTurn> requestTurn;
  if( !convo->responses.empty() )
  {
    const std::shared_ptr<LlmInteractionTurn> &lastTurn = convo->responses.back();
    const LlmInteractionTurn::Type lastType = lastTurn->type();
    if( (lastType == LlmInteractionTurn::Type::InitialRequest)
        || (lastType == LlmInteractionTurn::Type::ToolResult)
        || (lastType == LlmInteractionTurn::Type::AutoReply) )
      requestTurn = lastTurn;
  }//if( !convo->responses.empty() )

  // Store the pending request
  PendingRequest pending;
  pending.requestId = requestId;
  pending.conversation = convo;
  pending.isSubAgentRequest = (convo->agent_type != AgentType::MainAgent);
  pending.sendTime = std::chrono::steady_clock::now();
  pending.requestTurn = requestTurn;
#if( PERFORM_DEVELOPER_CHECKS && BUILD_AS_LOCAL_SERVER )
  pending.requestJson = requestJson;
#endif

  m_pendingRequests[requestId] = pending;
  armWatchdog();  // a request is now in flight

  // Make the call with request ID tracking
  std::string request_content;
  try
  {
    request_content = makeApiCallWithId( requestJson, requestId );
  }catch( ... )
  {
    // Nothing went out, so dont leave a request behind that no response will ever end; the caller
    //  reports the failure.
    m_pendingRequests.erase( requestId );
    if( m_pendingRequests.empty() && m_deferredToolResults.empty() )
      disarmWatchdog();
    updateActivityState();
    throw;
  }//try / catch

  updateActivityState();
  convo->llmRequestSent.emit( requestTurn );

  return make_pair(requestId,std::move(request_content));
}

int LlmInterface::sendToolResultsToLLM( std::shared_ptr<LlmInteraction> convo )
{
  // Build request with current conversation state (tool calls + results already in history)
  json followupRequest = buildMessagesArray( convo );

  // Make tracked API call to get LLM's response to the tool results
  std::pair<int,string> request_id_content = makeTrackedApiCall( followupRequest, convo );

  // Store the raw JSON being sent on the most recent ToolResult turn
  storeRawContentForToolResults( convo, followupRequest );

  return request_id_content.first;
}//int sendToolResultsToLLM( std::shared_ptr<LlmInteraction> convo )


#if( PERFORM_DEVELOPER_CHECKS )
// Test namespace to expose static functions for unit testing
namespace LlmInterfaceTests
{
  nlohmann::json lenientlyParseJson( const std::string &jsonStr )
  {
    return ::lenientlyParseJson( jsonStr );
  }

  std::string sanitizeJsonString( const std::string &jsonStr )
  {
    return ::sanitizeJsonString( jsonStr );
  }

  std::string repairIncompleteJson( const std::string &jsonStr,
                                    std::string *repairLog )
  {
    return ::repairIncompleteJson( jsonStr, repairLog );
  }
}//namespace LlmInterfaceTests
#endif


