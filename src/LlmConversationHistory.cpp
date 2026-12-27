#include "InterSpec_config.h"

#include <ctime>
#include <atomic>
#include <fstream>
#include <iomanip>
#include <sstream>
#include <iostream>
#include <iterator>

#include <rapidxml/rapidxml.hpp>
#include <rapidxml/rapidxml_print.hpp>

#include <Wt/Utils.h>

#include "SpecUtils/Filesystem.h"
#include "SpecUtils/StringAlgo.h"
#include "SpecUtils/RapidXmlUtils.hpp"

#include "InterSpec/LlmConfig.h"
#include "InterSpec/XmlUtils.hpp"
#include "InterSpec/LlmToolRegistry.h"
#include "InterSpec/LlmConversationHistory.h"


static_assert( USE_LLM_INTERFACE, "You should not be compiling this file without USE_LLM_INTERFACE enabled" );

using namespace std;
using json = nlohmann::json;

namespace
{
  /** Parse a signed integer from XML text, returning `fallback` (with a warning) on malformed input.
   fromXml() clears the conversation vector up front and the caller only commits on success, so an
   unguarded throw here would silently discard an entire sample-set's conversation history.
   */
  long long parse_ll_or( const std::string &str, const long long fallback )
  {
    if( str.empty() )
      return fallback;
    try
    {
      return std::stoll( str );
    }catch( const std::exception & )
    {
      std::cerr << "LlmConversationHistory: could not parse integer from '" << str
                << "' - using fallback " << fallback << std::endl;
      return fallback;
    }
  }//parse_ll_or(...)

  unsigned long long parse_ull_or( const std::string &str, const unsigned long long fallback )
  {
    if( str.empty() )
      return fallback;
    try
    {
      return std::stoull( str );
    }catch( const std::exception & )
    {
      std::cerr << "LlmConversationHistory: could not parse unsigned integer from '" << str
                << "' - using fallback " << fallback << std::endl;
      return fallback;
    }
  }//parse_ull_or(...)
}//namespace


namespace
{
  std::atomic<bool> ns_save_user_images( BUILD_AS_MCP_HTTP_SERVER );
}


bool LlmToolCall::ImageContent::setTypeFromContent( const std::string_view bytes )
{
  if( bytes.size() < 12 )
    return false;

  const auto u8 = [&bytes]( const size_t i ) -> unsigned int {
    return (i < bytes.size()) ? static_cast<unsigned char>( bytes[i] ) : 0u;
  };

  widthPx = heightPx = 0;
  if( (u8(0) == 0x89) && (bytes.compare( 1, 3, "PNG" ) == 0) )
  {
    mimeType = "image/png";
    widthPx = static_cast<int>( (u8(16) << 24) | (u8(17) << 16) | (u8(18) << 8) | u8(19) );
    heightPx = static_cast<int>( (u8(20) << 24) | (u8(21) << 16) | (u8(22) << 8) | u8(23) );
  }else if( (u8(0) == 0xFF) && (u8(1) == 0xD8) && (u8(2) == 0xFF) )
  {
    mimeType = "image/jpeg";
    // Dimensions are in the first start-of-frame segment.
    for( size_t pos = 2; (pos + 9) < bytes.size(); )
    {
      if( u8(pos) != 0xFF )
        break;
      const unsigned int marker = u8(pos + 1);
      const size_t length = (u8(pos + 2) << 8) | u8(pos + 3);
      if( (marker >= 0xC0) && (marker <= 0xCF) && (marker != 0xC4) && (marker != 0xC8) && (marker != 0xCC) )
      {
        heightPx = static_cast<int>( (u8(pos + 5) << 8) | u8(pos + 6) );
        widthPx = static_cast<int>( (u8(pos + 7) << 8) | u8(pos + 8) );
        break;
      }
      pos += 2 + length;
    }//for( loop over JPEG segments )
  }else if( bytes.compare( 0, 4, "GIF8" ) == 0 )
  {
    mimeType = "image/gif";
    widthPx = static_cast<int>( u8(6) | (u8(7) << 8) );
    heightPx = static_cast<int>( u8(8) | (u8(9) << 8) );
  }else if( (bytes.compare( 0, 4, "RIFF" ) == 0) && (bytes.compare( 8, 4, "WEBP" ) == 0) )
  {
    mimeType = "image/webp";
  }else
  {
    return false;
  }

  if( (widthPx <= 0) || (heightPx <= 0) || (widthPx > 100000) || (heightPx > 100000) )
    widthPx = heightPx = 0;

  return true;
}//bool LlmToolCall::ImageContent::setTypeFromContent(...)


void LlmConversationHistory::setSaveUserImages( const bool save )
{
  ns_save_user_images.store( save );
}


bool LlmConversationHistory::saveUserImages()
{
  return ns_save_user_images.load();
}


LlmConversationHistory::LlmConversationHistory()
  : m_conversations()
{
}

std::shared_ptr<LlmInteraction> LlmInteraction::createAgent( const Type t, std::string initialMessage, const AgentType a, const LlmConfig * const config )
{
  // Create the interaction with empty content field (legacy field for backward compatibility)
  std::shared_ptr<LlmInteraction> conv = std::shared_ptr<LlmInteraction>( new LlmInteraction(t, a) );

  if( config )
  {
    for( const LlmConfig::AgentConfig &agent : config->agents )
    {
      if( agent.type == a )
      {
        if( agent.state_machine )
          conv->state_machine = agent.state_machine->copy();
        break;
      }
    }
  }//if( config )

  if( conv->state_machine )
  {
    const string &currentState = conv->state_machine->getCurrentState();
    const vector<string> allowedTransitions = conv->state_machine->getAllowedTransitions();
    const string guidance = conv->state_machine->getPromptGuidanceForCurrentState();

    string stateContent = "You are currently in workflow state '" + currentState
      + "'.\n\n";

    string transitionList;
    for( size_t i = 0; i < allowedTransitions.size(); ++i )
      transitionList += string((i > 0) ? ", " : "") + allowedTransitions[i];

    if( !transitionList.empty() )
      stateContent += "Allowed transitions from this state: " + transitionList + ".\n\n";

    if( !guidance.empty() )
      stateContent += "Guidance for current state: " + guidance;

    stateContent += "\n\nPlease continue making tool calls and reasoning for this current state, and then explicitly call the `set_workflow_state` tool-call, with an allowed transition state, to transition to the next state.";

    if( !initialMessage.empty() )
      initialMessage += "\n\n";

    initialMessage += stateContent;
  }

  // Add InitialRequest as the first response if message is not empty
  if( !initialMessage.empty() )
  {
    const LlmInteractionInitialRequest::RequestType reqType = (t == Type::System)
                                                                ? LlmInteractionInitialRequest::RequestType::System
                                                                : LlmInteractionInitialRequest::RequestType::User;
    auto initialReq = std::make_shared<LlmInteractionInitialRequest>( reqType, initialMessage, conv );
    conv->responses.push_back( initialReq );
  }

  return conv;
}


shared_ptr<LlmInteraction> LlmInteraction::createUserInteractionForMainConvo( const std::string &initialMessage )
{
  return createAgent( LlmInteraction::Type::User, initialMessage, AgentType::MainAgent, nullptr );
}


shared_ptr<LlmInteraction> LlmInteraction::createSystemInteractionForMainConvo( const std::string &initialMessage )
{
  return createAgent( LlmInteraction::Type::System, initialMessage, AgentType::MainAgent, nullptr );
}


std::shared_ptr<LlmInteraction> LlmInteraction::createEmpty()
{
  return std::shared_ptr<LlmInteraction>( new LlmInteraction(Type::User, AgentType::MainAgent) );
}


bool LlmInteraction::isAwaitingWork() const
{
  if( responses.empty() || !responses.back() )
    return false;

  switch( responses.back()->type() )
  {
    case LlmInteractionTurn::Type::InitialRequest:
    case LlmInteractionTurn::Type::ToolCall:
    case LlmInteractionTurn::Type::ToolResult:
    case LlmInteractionTurn::Type::AutoReply:
      return true;

    case LlmInteractionTurn::Type::FinalLlmResponse:
    case LlmInteractionTurn::Type::Error:
    case LlmInteractionTurn::Type::ConversationSummary:
      break;
  }//switch( responses.back()->type() )

  return false;
}//bool isAwaitingWork() const


std::shared_ptr<LlmInteraction> LlmInteraction::shallowClone() const
{
  // Create a new interaction with the same type/agent, then copy scalar fields.
  // The responses vector is copied so the clone has an independent container -
  // new turns appended by LlmInterface will not appear in the original, and vice versa.
  // Turn objects themselves are shared (their content is immutable after creation).
  // Signals, handlers, and runtime-only tracking fields are intentionally not copied.
  std::shared_ptr<LlmInteraction> clone(
    new LlmInteraction( type, agent_type ) );

  clone->conversationId   = conversationId;
  clone->timestamp        = timestamp;
  clone->finishTime       = finishTime;
  clone->promptTokens     = promptTokens;
  clone->completionTokens = completionTokens;
  clone->totalTokens      = totalTokens;
  clone->cachedTokens     = cachedTokens;
  clone->cacheCreationTokens = cacheCreationTokens;
  clone->cost             = cost;
  clone->dropMismatchedThinking = dropMismatchedThinking;
  clone->responses        = responses; // shared_ptr copies; turns are immutable read-only objects
  if( state_machine )
    clone->state_machine = state_machine->copy();

  return clone;
}

std::shared_ptr<LlmInteraction> LlmConversationHistory::addUserMessageToMainConversation( const string &message )
{
  auto conv = LlmInteraction::createUserInteractionForMainConvo( message );
  conv->conversationId = "conv_" + std::to_string(chrono::duration_cast<chrono::milliseconds>( chrono::system_clock::now().time_since_epoch()).count());

  m_conversations.push_back(conv);

  return conv;
}


void LlmConversationHistory::addTopLevelConversation( std::shared_ptr<LlmInteraction> convo )
{
  assert( convo );
  if( convo )
    m_conversations.push_back( std::move( convo ) );
}//addTopLevelConversation(...)


std::shared_ptr<LlmInteraction> LlmConversationHistory::addUserMessageToMainConversation( const string &message,
                                                                                           vector<LlmToolCall::ImageContent> images )
{
  shared_ptr<LlmInteraction> conv = addUserMessageToMainConversation( message );

  if( !images.empty() && conv && !conv->responses.empty() )
  {
    LlmInteractionInitialRequest *initialReq
      = dynamic_cast<LlmInteractionInitialRequest *>( conv->responses.front().get() );
    assert( initialReq );
    if( initialReq )
      initialReq->setImageContent( std::move( images ) );
  }

  return conv;
}


std::shared_ptr<LlmInteraction> LlmConversationHistory::addSystemMessageToMainConversation( const std::string &message )
{
  auto conv = LlmInteraction::createSystemInteractionForMainConvo( message );
  conv->conversationId = "conv_" + std::to_string(chrono::duration_cast<chrono::milliseconds>( chrono::system_clock::now().time_since_epoch()).count());

  m_conversations.push_back(conv);

  return conv;
}

std::shared_ptr<LlmInteractionFinalResponse> LlmConversationHistory::addAssistantMessageWithThinking(const std::string& message,
                                                             const std::string& thinkingContent,
                                                             const std::string &rawContent,
                                                             std::shared_ptr<LlmInteraction> conversation,
                                                             const bool cutOff )
{
  assert( conversation );
  if( !conversation )
  {
    cerr << "LlmConversationHistory::addAssistantMessageWithThinking: null conversation - not adding LLM response" << endl;
    return nullptr;
  }
  
  // Add message as a follow-up to an existing conversation
  auto response = std::make_shared<LlmInteractionFinalResponse>( message, conversation );
  response->setCutOff( cutOff );
  response->setThinkingContent( thinkingContent );
  response->setRawContent( rawContent );
  conversation->responses.push_back(response);
  conversation->responseAdded.emit( response );
  
  return response;
}//void addAssistantMessageWithThinking(...)


shared_ptr<LlmToolRequest> LlmConversationHistory::addToolCalls( std::vector<LlmToolCall> &&toolCalls,
                                                                const std::string &rawResponseContent,
                                           const std::shared_ptr<LlmInteraction> &convo,
                                           const std::optional<std::chrono::milliseconds> &callDuration,
                                           const std::string &content )
{
  assert( convo );
  if( !convo )
  {
    cerr << "LlmConversationHistory::addToolCalls: invalid LlmInteraction passed in." << endl;
    throw runtime_error( "LlmConversationHistory::addToolCalls: invalid LlmInteraction passed in." );
  }

  if( toolCalls.empty() )
  {
    cerr << "LlmConversationHistory::addToolCalls: called with empty toolCalls vector." << endl;
    return nullptr;
  }

  auto response = std::make_shared<LlmToolRequest>( convo );
  response->setToolCalls( std::move(toolCalls) );
  response->setContent( content );
  response->setRawContent( rawResponseContent );
  if( callDuration.has_value() )
    response->setCallDuration( callDuration.value() );
  convo->responses.push_back(response);
  convo->responseAdded.emit( response );
  
  return response;
}//void addToolCalls(...)

std::shared_ptr<LlmToolResults> LlmConversationHistory::addToolResults( std::vector<LlmToolCall> &&toolResults,
                                             const std::string &jsonSentToLlm,
                                             const std::shared_ptr<LlmInteraction> &convo )
{
  assert( convo );
  if( !convo )
  {
    cerr << "LlmConversationHistory::addToolResults - got null conversation pointer" << endl;
    return nullptr;
  }

  if( toolResults.empty() )
  {
    cerr << "LlmConversationHistory::addToolResults - called with empty toolResults vector." << endl;
    return nullptr;
  }

  // Add this as a follow-up to an existing conversation
  auto response = std::make_shared<LlmToolResults>( convo );
  response->setToolCalls( std::move(toolResults) );
  response->setRawContent( jsonSentToLlm );
  convo->responses.push_back(response);
  convo->responseAdded.emit( response );
  
  return response;
}//void addToolResults(...)

std::shared_ptr<LlmInteractionError> LlmConversationHistory::addErrorMessage( const std::string &errorMessage,
                                             const std::string &rawResponseContent,
                                             const std::shared_ptr<LlmInteraction> &convo,
                                             LlmInteractionError::ErrorType errorType )
{
  assert( convo );
  if( !convo )
  {
    cerr << "LlmConversationHistory::addErrorMessage - got null conversation pointer: errorMessage='" << errorMessage << "'" << endl;
    return nullptr;
  }

  // Add this as a follow-up to an existing conversation.  Error turns are excluded from the history
  // sent to the LLM: they are display-only.  Previously the serializers fabricated them as assistant
  // "Error: ..." messages, which produces invalid request shapes (e.g. an assistant turn after an
  // unanswered tool_use, or consecutive assistant turns).
  auto response = std::make_shared<LlmInteractionError>( errorMessage, convo, errorType );
  response->setRawContent( rawResponseContent );
  response->setExcludeFromHistory( true );
  convo->responses.push_back( response );
  convo->responseAdded.emit( response );

  return response;
}

std::shared_ptr<LlmInteractionAutoReply> LlmConversationHistory::addAutoReplyMessage( const std::string &promptMessage,
                                             const std::shared_ptr<LlmInteraction> &convo )
{
  assert( convo );
  if( !convo )
  {
    cerr << "LlmConversationHistory::addAutoReplyMessage - got null conversation pointer" << endl;
    return nullptr;
  }

  // Add this as a follow-up to an existing conversation
  auto response = std::make_shared<LlmInteractionAutoReply>( promptMessage, convo );
  convo->responses.push_back( response );
  convo->responseAdded.emit( response );

  return response;
}


void LlmConversationHistory::addTokenUsage( std::shared_ptr<LlmInteraction> conversation,
                                           std::optional<int> promptTokens,
                                           std::optional<int> completionTokens,
                                           std::optional<int> totalTokens,
                                           std::optional<int> cachedTokens,
                                           std::optional<int> cacheCreationTokens,
                                           std::optional<double> cost )
{
  assert( conversation );
  if( !conversation )
    return;
  
  // Accumulate token usage across API calls within this conversation
  if (promptTokens.has_value() && (promptTokens.value() > 0) )
  {
    if( conversation->promptTokens.has_value() )
      conversation->promptTokens = conversation->promptTokens.value() + promptTokens.value();
    else
      conversation->promptTokens = static_cast<size_t>( promptTokens.value() );

    // Record this single call's prompt size (SET, not accumulated): with full history resent each
    // turn it is the true context-window occupancy used by shouldSummarize().
    conversation->lastCallPromptTokens = static_cast<size_t>( promptTokens.value() );
  }
  
  if( completionTokens.has_value() && (completionTokens.value() > 0) )
  {
    if (conversation->completionTokens.has_value())
      conversation->completionTokens = conversation->completionTokens.value() + completionTokens.value();
    else
      conversation->completionTokens = static_cast<size_t>( completionTokens.value() );
  }
  
  if( totalTokens.has_value() && (totalTokens.value() > 0) )
  {
    if (conversation->totalTokens.has_value())
      conversation->totalTokens = conversation->totalTokens.value() + totalTokens.value();
    else
      conversation->totalTokens = static_cast<size_t>( totalTokens.value() );
  }

  // Cache usage: accumulate even a reported 0 (so "0 cached" can be distinguished from "not
  // reported"); these are a subset of promptTokens.
  if( cachedTokens.has_value() && (cachedTokens.value() >= 0) )
    conversation->cachedTokens = conversation->cachedTokens.value_or(0) + static_cast<size_t>( cachedTokens.value() );

  if( cacheCreationTokens.has_value() && (cacheCreationTokens.value() >= 0) )
    conversation->cacheCreationTokens = conversation->cacheCreationTokens.value_or(0) + static_cast<size_t>( cacheCreationTokens.value() );

  // Cost: like the cache counters, a reported 0 (e.g. a free model) is kept, so it still displays.
  if( cost.has_value() && (cost.value() >= 0.0) )
    conversation->cost = conversation->cost.value_or(0.0) + cost.value();
}//void addTokenUsage(...)


std::shared_ptr<LlmInteraction> LlmConversationHistory::findConversationByConversationId(const std::string& conversationId)
{
  for( shared_ptr<LlmInteraction> &conv : m_conversations)
  {
    if (conv->conversationId == conversationId)
      return conv;
  }
  return nullptr;
}

const std::vector<std::shared_ptr<LlmInteraction>>& LlmConversationHistory::getConversations() const {
  return m_conversations;
}

std::vector<std::shared_ptr<LlmInteraction>>& LlmConversationHistory::getConversations() {
  return m_conversations;
}

void LlmConversationHistory::clear() {
  m_conversations.clear();
}

bool LlmConversationHistory::isEmpty() const {
  return m_conversations.empty();
}

size_t LlmConversationHistory::size() const {
  return m_conversations.size();
}


/** The string member `key` of `obj`, or an empty string if there is none. */
static string string_member( const json &obj, const char *key )
{
  const json value = obj.is_object() ? obj.value( key, json() ) : json();
  return value.is_string() ? value.get<string>() : string();
}//string_member(...)


bool LlmConversationHistory::isAnthropicContent( const nlohmann::json &details )
{
  return details.is_array() && std::all_of( begin(details), end(details), []( const json &block ) -> bool {
    const string type = string_member( block, "type" );
    return (type == "thinking") || (type == "redacted_thinking") || (type == "text") || (type == "tool_use");
  } );
}//isAnthropicContent(...)


/** If the server gives `details` as reasoning that is from Claude, in an API of the OpenAI chat format. */
static bool is_claude_chat_reasoning( const json &details )
{
  // OpenRouter gives where the reasoning is from as, e.g., "anthropic-claude-v1"
  return details.is_array() && std::any_of( begin(details), end(details), []( const json &detail ) -> bool {
    return (string_member( detail, "type" ) == "chat_thinking")
           || SpecUtils::icontains( string_member( detail, "format" ), "anthropic" );
  } );
}//is_claude_chat_reasoning(...)


bool LlmConversationHistory::removeClaudeThinking( const std::vector<std::shared_ptr<LlmInteraction>> &conversations )
{
  bool removed = false;
  for( const std::shared_ptr<LlmInteraction> &convo : conversations )
  {
    for( size_t i = 0; convo && (i < convo->responses.size()); ++i )
    {
      const std::shared_ptr<LlmInteractionTurn> &turn = convo->responses[i];
      const json details = turn ? LlmTools::parse_json( turn->reasoningDetails(), false ) : json();
      if( turn && (!turn->thinkingSignature().empty() || isAnthropicContent( details ) || is_claude_chat_reasoning( details )) )
      {
        turn->setThinkingSignature( "" );
        turn->setReasoningDetails( "" );  // The turn itself has the text and tool calls
        removed = true;
      }
    }//for( loop over turns )
  }//for( loop over conversations )

  return removed;
}//removeClaudeThinking(...)


/** Adds the reasoning that a server with an API of the OpenAI chat format gave for `turn` to the assistant message `msg` for
 that turn, if it is from Claude: that has to get all of its thinking back, as it rejects thinking that other thinking is
 missing ahead of.
 It is not added if `msg` is not `forClaude`.
 @returns if there was any.
 */
static bool add_claude_chat_reasoning( const LlmInteractionTurn &turn, const bool forClaude, json &msg )
{
  const json details = LlmTools::parse_json( turn.reasoningDetails(), false );
  if( !is_claude_chat_reasoning( details ) )
    return false;

  if( !forClaude )
    return true;

  if( !details.front().contains( "blocks" ) )
  {
    msg["reasoning_details"] = details;
    return true;
  }

  // The server gives thinking as blocks in the content of its messages
  json content = details.front()["blocks"];
  if( !content.is_array() )
    return false;  // From a damaged file
  if( msg["content"].is_string() && !msg["content"].get<string>().empty() )
    content.push_back( { {"type", "text"}, {"text", msg["content"]} } );
  msg["content"] = std::move( content );
  return true;
}//add_claude_chat_reasoning(...)


void LlmConversationHistory::addConversationToLlmApiHistory( const LlmInteraction &conv, nlohmann::json &messages,
                                                             const bool forClaude )
{
  assert( messages.is_array() );
  if( !messages.is_array() )
    throw logic_error( "addConversationToLlmApiHistory: messages must be an array." );

  // Add all responses in chronological order (including the initial request which is now part of responses)
  for( const std::shared_ptr<LlmInteractionTurn> &response : conv.responses )
  {
    // Skip responses marked to exclude from history
    if( response->excludeFromHistory() )
    {
      cout << "Skipping response excluded from history (type: " << static_cast<int>(response->type()) << ")" << endl;
      continue;
    }

    json responseMsg;

    switch( response->type() )
    {
      case LlmInteractionTurn::Type::InitialRequest:
      {
        const LlmInteractionInitialRequest *initialReq = dynamic_cast<const LlmInteractionInitialRequest*>(response.get());
        assert( initialReq );
        if( !initialReq )
        {
          cerr << "addConversationToLlmApiHistory: InitialRequest cast failed" << endl;
          break;
        }
        responseMsg["role"] = (initialReq->requestType() == LlmInteractionInitialRequest::RequestType::System) ? "system" : "user";

        if( !initialReq->imageContent().empty()
            && (initialReq->requestType() == LlmInteractionInitialRequest::RequestType::User) )
        {
          // Multi-part content array: text + image(s)
          json contentArray = json::array();

          json textBlock;
          textBlock["type"] = "text";
          textBlock["text"] = initialReq->content();
          contentArray.push_back( textBlock );

          for( const LlmToolCall::ImageContent &img : initialReq->imageContent() )
          {
            // Only benchmark questions set a caption, so pasted/uploaded images produce the
            //  exact same payload as before.
            if( !img.caption.empty() )
            {
              json captionBlock;
              captionBlock["type"] = "text";
              captionBlock["text"] = img.caption;
              contentArray.push_back( captionBlock );
            }

            json imageBlock;
            imageBlock["type"] = "image_url";
            imageBlock["image_url"] = {
              {"url", "data:" + img.mimeType + ";base64," + img.base64Data}
            };
            contentArray.push_back( imageBlock );
          }

          responseMsg["content"] = contentArray;
        }
        else
        {
          responseMsg["content"] = initialReq->content();
        }
        break;
      }

      case LlmInteractionTurn::Type::FinalLlmResponse:
      {
        const LlmInteractionFinalResponse *llmResp = dynamic_cast<const LlmInteractionFinalResponse*>(response.get());
        assert( llmResp );
        if( !llmResp )
        {
          cerr << "addConversationToLlmApiHistory: Assistant response cast failed" << endl;
          break;
        }
        responseMsg["role"] = "assistant";

        // Note: other than for Claude, reasoning_details is NOT included for FinalLlmResponse - it's
        // only needed during tool call sequences, not for final responses
        responseMsg["content"] = llmResp->content();
        add_claude_chat_reasoning( *llmResp, forClaude, responseMsg );

        // Some servers refuse a message without content, and others two messages in a row from the user
        if( responseMsg["content"].is_string() && responseMsg["content"].get<string>().empty() )
          responseMsg["content"] = "(This reply had no text.)";
        break;
      }

      case LlmInteractionTurn::Type::ToolCall:
      {
        const LlmToolRequest *toolReq = dynamic_cast<const LlmToolRequest*>(response.get());
        assert( toolReq );
        if( !toolReq )
        {
          cerr << "addConversationToLlmApiHistory: ToolCall response cast failed" << endl;
          break;
        }
        responseMsg["role"] = "assistant";

        // With no text, some LLM providers need this to be null, notably asksage.
        responseMsg["content"] = toolReq->content().empty() ? json() : json( toolReq->content() );
        const bool hasClaudeReasoning = add_claude_chat_reasoning( *toolReq, forClaude, responseMsg );

        const std::string &reasoningText = toolReq->reasoningContent();
        if( !reasoningText.empty() )
        {
          // Some models MUST include reasoning_content during tool calls
          // Check if this tool call is followed by a tool result (same turn)
          // If not, we shouldn't include reasoning_content (it's a new turn)
          // (this logic has not actually been tested using one of these models)
          bool isFollowedByToolResult = false;
          auto it = std::find( conv.responses.begin(), conv.responses.end(), response );
          if( it != conv.responses.end() )
          {
            ++it;
            if( it != conv.responses.end() )
              isFollowedByToolResult = ((*it)->type() == LlmInteractionTurn::Type::ToolResult);
          }

          if( isFollowedByToolResult )
            responseMsg["reasoning_content"] = reasoningText;

          responseMsg["tool_calls"] = json::array();
          for( const LlmToolCall &toolCall : toolReq->toolCalls() )
          {
            json toolCallJson;
            toolCallJson["id"] = toolCall.invocationId;
            toolCallJson["type"] = "function";
            toolCallJson["function"]["name"] = toolCall.toolName;
            toolCallJson["function"]["arguments"] = toolCall.toolParameters.is_null() ? string("{}") : toolCall.toolParameters.dump();
            if( !toolCall.extra_content.is_null() )
              toolCallJson["extra_content"] = toolCall.extra_content;
            responseMsg["tool_calls"].push_back( toolCallJson );
          }
        }else
        {
          // Standard OpenAI format with tool_calls array
          responseMsg["tool_calls"] = json::array();

          // Iterate through all tool calls in this response (batched tool calls)
          for( const LlmToolCall &toolCall : toolReq->toolCalls() )
          {
            json toolCallJson;
            // Use just the invocationId to keep within OpenAI's 40-character limit
            toolCallJson["id"] = toolCall.invocationId;
            toolCallJson["type"] = "function";
            toolCallJson["function"]["name"] = toolCall.toolName;
            toolCallJson["function"]["arguments"] = toolCall.toolParameters.is_null() ? string("{}") : toolCall.toolParameters.dump();
            if( !toolCall.extra_content.is_null() )
              toolCallJson["extra_content"] = toolCall.extra_content;
            responseMsg["tool_calls"].push_back( toolCallJson );
          }

          // OpenRouter: Add reasoning_details if present, but ONLY when the conversation
          // ends with a ToolResult (i.e., we're sending tool results back to the LLM).
          // It should only be included on the most recent tool request, not on past ones.
          // (Claude needs it for all of its replies, which was done above.)
          const std::string &reasoningDetailsJson = toolReq->reasoningDetails();
          if( !hasClaudeReasoning && !reasoningDetailsJson.empty() && !conv.responses.empty()
            && (conv.responses.back()->type() == LlmInteractionTurn::Type::ToolResult) )
          {
            // Check if this ToolCall immediately precedes the final ToolResult(s)
            auto it = std::find( conv.responses.begin(), conv.responses.end(), response );
            if( (it != conv.responses.end()) && (++it != conv.responses.end())
              && ((*it)->type() == LlmInteractionTurn::Type::ToolResult) )
            {
              try
              {
                // A conversation started with Anthropic's own API has the content of its replies here instead
                const json details = LlmTools::parse_json( reasoningDetailsJson );
                if( !isAnthropicContent( details ) )
                  responseMsg["reasoning_details"] = details;
              }catch( const std::exception &e )
              {
                // If parsing fails, skip reasoning_details
                cerr << "\n\nFailed to parse 'reasoning_details' - so not including in response - this shouldnt happen." << endl;
              }
            }
          }
        }
        break;
      }//case LlmInteractionTurn::Type::ToolCall:

      case LlmInteractionTurn::Type::ToolResult:
      {
        const LlmToolResults *toolResult = dynamic_cast<const LlmToolResults*>(response.get());
        assert( toolResult );
        if( !toolResult )
        {
          cerr << "addConversationToLlmApiHistory: ToolResult response cast failed" << endl;
          break;
        }
        // Each tool result needs its own message with role="tool"
        // We need to add multiple messages for batched tool results
        for( const LlmToolCall &toolRes : toolResult->toolCalls() )
        {
          json toolResultMsg;
          toolResultMsg["role"] = "tool";
          toolResultMsg["tool_call_id"] = toolRes.invocationId;

          // OpenAI only accepts a plain (string) content in a role:"tool" message - images are not
          // allowed there.  Put the text in the tool result, then carry the image in a following
          // role:"user" message.
          if( toolRes.imageContent.has_value() )
            toolResultMsg["content"] = toolRes.content.empty() ? string("(see attached image)") : toolRes.content;
          else
            toolResultMsg["content"] = toolRes.content;

          messages.push_back( toolResultMsg );

          if( toolRes.imageContent.has_value() )
          {
            json imageBlock;
            imageBlock["type"] = "image_url";
            imageBlock["image_url"] = {
              {"url", "data:" + toolRes.imageContent->mimeType + ";base64," + toolRes.imageContent->base64Data}
            };

            json imageMsg;
            imageMsg["role"] = "user";
            imageMsg["content"] = json::array({ imageBlock });
            messages.push_back( imageMsg );
          }//if( toolRes.imageContent.has_value() )
        }
        // Skip the normal push_back at the end since we've already added the messages
        continue;
      }

      case LlmInteractionTurn::Type::Error:
      {
        const LlmInteractionError *errorResp = dynamic_cast<const LlmInteractionError*>(response.get());
        assert( errorResp );
        if( !errorResp )
        {
          cerr << "addConversationToLlmApiHistory: Error response cast failed" << endl;
          break;
        }

        responseMsg["role"] = "assistant";
        responseMsg["content"] = "Error: " + errorResp->errorMessage();
        break;
      }

      case LlmInteractionTurn::Type::AutoReply:
      {
        const LlmInteractionAutoReply *autoReply = dynamic_cast<const LlmInteractionAutoReply*>(response.get());
        assert( autoReply );
        if( !autoReply )
        {
          cerr << "addConversationToLlmApiHistory: AutoReply response cast failed" << endl;
          break;
        }
        responseMsg["role"] = "user";
        responseMsg["content"] = autoReply->content();
        break;
      }

      case LlmInteractionTurn::Type::ConversationSummary:
      {
        const LlmConversationSummary *summary = dynamic_cast<const LlmConversationSummary *>( response.get() );
        assert( summary );
        if( !summary )
        {
          cerr << "addConversationToLlmApiHistory: ConversationSummary cast failed" << endl;
          break;
        }
        responseMsg["role"] = "user";
        responseMsg["content"] = "[System: Summary of previous conversation history]\n\n"
          + summary->summary();
        break;
      }
    }//switch( response->type() )

    messages.push_back(responseMsg);
  }//for( const std::shared_ptr<LlmInteractionTurn> &response : conv.responses )
}//nlohmann::json addConversationToLlmApiHistory(...)


nlohmann::json LlmConversationHistory::toApiFormat() const {
  json messages = json::array();

  for (const shared_ptr<LlmInteraction> &conv : m_conversations)
  {
    assert( conv );
    addConversationToLlmApiHistory( *conv, messages );
  }
  
  return messages;
}

void LlmConversationHistory::toXml(rapidxml::xml_node<char>* parent, rapidxml::xml_document<char>* doc) const {
  toXml(m_conversations, parent, doc);
}

void LlmConversationHistory::toXml( const vector<shared_ptr<LlmInteraction>> &conversations,
                                   rapidxml::xml_node<char>* parent, rapidxml::xml_document<char>* doc,
                                   const bool include_raw_content, const bool include_user_images )
{
  rapidxml::xml_node<char>* historyNode = doc->allocate_node(rapidxml::node_element, "LlmHistory");
  parent->append_node(historyNode);

  //cout << "Serializing " << conversations.size() << " conversations to XML" << endl;

  for( const shared_ptr<LlmInteraction> &conv : conversations )
  {
    rapidxml::xml_node<char>* convNode = doc->allocate_node(rapidxml::node_element, "Conversation");
    historyNode->append_node(convNode);

    // Add type attribute
    const string convoType = conversationTypeToString(conv->type);
    XmlUtils::append_attrib(convNode, "type", convoType );
    
    // Add agent type
    XmlUtils::append_attrib( convNode, "agentType", agentTypeToString(conv->agent_type) );
    
    // Add timestamp attribute
    auto timeT = chrono::system_clock::to_time_t(conv->timestamp);
    string timeStr = std::to_string(timeT);
    XmlUtils::append_attrib(convNode, "timestamp", timeStr );
    

    // Add conversation ID
    if( !conv->conversationId.empty() )
      XmlUtils::append_attrib(convNode, "conversationId", conv->conversationId );

    // Add finish time
    if( conv->finishTime.has_value() )
    {
      const auto finishTimeT = chrono::system_clock::to_time_t( conv->finishTime.value() );
      const string finishTimeStr = std::to_string( finishTimeT );
      XmlUtils::append_attrib(convNode, "finishTime", finishTimeStr );
    }

    // Record an interruption, so the conversation can be resumed when read back.  One still running as
    //  it is written is recorded as interrupted now: if it is read back unfinished, that is the latest it
    //  is known to have been running (e.g., the end-of-session state is saved before the LLM interface
    //  is torn down).
    if( conv->interruption.has_value() || (!conv->finishTime.has_value() && conv->isAwaitingWork()) )
    {
      const chrono::system_clock::time_point when = conv->interruption.has_value()
                                                     ? conv->interruption->time
                                                     : chrono::system_clock::now();
      XmlUtils::append_attrib( convNode, "interruptedTime",
                               std::to_string( chrono::system_clock::to_time_t( when ) ) );
      if( conv->interruption.has_value() && conv->interruption->byUser() )
      {
        const bool closed = (conv->interruption->cause == LlmInteraction::Interruption::Cause::AssistantClosed);
        XmlUtils::append_attrib( convNode, "interruptedBy", closed ? "AssistantClosed" : "SpectrumChanged" );
      }
    }//if( interrupted, or still running )

    if( conv->dropMismatchedThinking )
      XmlUtils::append_attrib( convNode, "dropMismatchedThinking", "true" );

    // Add token usage, where known
    const auto append_tokens = [convNode]( const char *name, const std::optional<size_t> &value ){
      if( value.has_value() )
        XmlUtils::append_attrib( convNode, name, std::to_string( value.value() ) );
    };
    append_tokens( "promptTokens", conv->promptTokens );
    append_tokens( "completionTokens", conv->completionTokens );
    append_tokens( "totalTokens", conv->totalTokens );
    append_tokens( "lastCallPromptTokens", conv->lastCallPromptTokens );
    append_tokens( "cachedTokens", conv->cachedTokens );
    append_tokens( "cacheCreationTokens", conv->cacheCreationTokens );

    if( conv->cost.has_value() )
    {
      // Enough significant figures that small per-request costs (e.g. $0.0000123) survive a round trip.
      std::ostringstream costStrm;
      costStrm << std::setprecision( 10 ) << conv->cost.value();
      XmlUtils::append_attrib( convNode, "cost", costStrm.str() );
    }

    // Add responses
    rapidxml::xml_node<char> *responsesNode = nullptr; //Will create at first message
    for( const std::shared_ptr<LlmInteractionTurn> &response : conv->responses )
    {
      if( !responsesNode ) // create "Responses" at the first message, so we dont create it if responses is empty
      {
        responsesNode = doc->allocate_node(rapidxml::node_element, "Responses");
        convNode->append_node(responsesNode);
      }

      rapidxml::xml_node<char>* responseNode = doc->allocate_node(rapidxml::node_element, "Response");
      responsesNode->append_node(responseNode);

      // Add type attribute
      XmlUtils::append_attrib(responseNode, "type", responseTypeToString(response->type()) );

      // Add timestamp attribute
      const auto responseTimeT = chrono::system_clock::to_time_t(response->timestamp());
      const string responseTimeStr = std::to_string(responseTimeT);
      XmlUtils::append_attrib(responseNode, "timestamp", responseTimeStr );

      // Add excludeFromHistory flag if true
      if( response->excludeFromHistory() )
        XmlUtils::append_attrib(responseNode, "excludeFromHistory", "true" );

      // Add thinking content (common to all types)
      if( !response->thinkingContent().empty() )
        XmlUtils::append_string_node( responseNode, "ThinkingContent", response->thinkingContent() );

      // Add thinking signature (Claude extended thinking - must be passed back unmodified)
      if( !response->thinkingSignature().empty() )
        XmlUtils::append_string_node( responseNode, "ThinkingSignature", response->thinkingSignature() );

      // Add reasoning content for models that require it MUST be passed back
      if( !response->reasoningContent().empty() )
        XmlUtils::append_string_node( responseNode, "ReasoningContent", response->reasoningContent() );

      // Add reasoning details JSON array (must be passed back unmodified)
      if( !response->reasoningDetails().empty() )
        XmlUtils::append_string_node( responseNode, "ReasoningDetails", response->reasoningDetails() );

      // Add raw content (JSON sent to LLM or received from LLM)
      if( include_raw_content && !response->rawContent().empty() )
        XmlUtils::append_string_node( responseNode, "RawContent", response->rawContent() );

      // Add call duration if available
      if( response->callDuration().has_value() )
        XmlUtils::append_attrib( responseNode, "callDurationMs", std::to_string(response->callDuration().value().count()) );

      // Handle type-specific fields using dynamic_cast
      switch( response->type() )
      {
        case LlmInteractionTurn::Type::InitialRequest:
        {
          const LlmInteractionInitialRequest *initialReq = dynamic_cast<const LlmInteractionInitialRequest*>(response.get());
          if( initialReq )
          {
            if( !initialReq->content().empty() )
              XmlUtils::append_string_node( responseNode, "Content", initialReq->content() );
            // Add request type attribute (system or user)
            const string reqTypeStr = (initialReq->requestType() == LlmInteractionInitialRequest::RequestType::System) ? "system" : "user";
            XmlUtils::append_attrib( responseNode, "requestType", reqTypeStr );

            // Images the user sent along with the message; see `setSaveUserImages(...)`.
            if( include_user_images && !initialReq->imageContent().empty() )
            {
              rapidxml::xml_node<char> *imagesNode = doc->allocate_node( rapidxml::node_element, "Images" );
              responseNode->append_node( imagesNode );
              for( const LlmToolCall::ImageContent &img : initialReq->imageContent() )
              {
                rapidxml::xml_node<char> *imageNode = XmlUtils::append_string_node( imagesNode, "Image", img.base64Data );
                XmlUtils::append_attrib( imageNode, "mimeType", img.mimeType );
                if( !img.caption.empty() )
                  XmlUtils::append_attrib( imageNode, "caption", img.caption );
                if( (img.widthPx > 0) && (img.heightPx > 0) )
                {
                  XmlUtils::append_attrib( imageNode, "width", std::to_string(img.widthPx) );
                  XmlUtils::append_attrib( imageNode, "height", std::to_string(img.heightPx) );
                }
              }//for( const LlmToolCall::ImageContent &img : initialReq->imageContent() )
            }//if( write images )
          }
          break;
        }

        case LlmInteractionTurn::Type::FinalLlmResponse:
        {
          const LlmInteractionFinalResponse *llmResp = dynamic_cast<const LlmInteractionFinalResponse*>(response.get());
          if( llmResp && !llmResp->content().empty() )
            XmlUtils::append_string_node( responseNode, "Content", llmResp->content() );
          if( llmResp && llmResp->cutOff() )
            XmlUtils::append_attrib( responseNode, "cutOff", "true" );
          break;
        }

        case LlmInteractionTurn::Type::ToolCall:
        case LlmInteractionTurn::Type::ToolResult:
        {
          const LlmToolCall *toolCalls = nullptr;
          size_t numToolCalls = 0;

          if( response->type() == LlmInteractionTurn::Type::ToolCall )
          {
            const LlmToolRequest *toolReq = dynamic_cast<const LlmToolRequest*>(response.get());
            if( toolReq && !toolReq->content().empty() )
              XmlUtils::append_string_node( responseNode, "Content", toolReq->content() );
            if( toolReq && !toolReq->toolCalls().empty() )
            {
              toolCalls = toolReq->toolCalls().data();
              numToolCalls = toolReq->toolCalls().size();
            }
          }else
          {
            const LlmToolResults *toolRes = dynamic_cast<const LlmToolResults*>(response.get());
            if( toolRes && !toolRes->toolCalls().empty() )
            {
              toolCalls = toolRes->toolCalls().data();
              numToolCalls = toolRes->toolCalls().size();
            }
          }

          if( toolCalls && numToolCalls > 0 )
          {
            rapidxml::xml_node<char> *toolCallsNode = doc->allocate_node(rapidxml::node_element, "ToolCalls");
            responseNode->append_node(toolCallsNode);

            for( size_t i = 0; i < numToolCalls; ++i )
            {
              const LlmToolCall &toolCall = toolCalls[i];
              rapidxml::xml_node<char> *toolCallNode = doc->allocate_node(rapidxml::node_element, "ToolCall");
              toolCallsNode->append_node(toolCallNode);

              // Add status attribute
              XmlUtils::append_attrib( toolCallNode, "status", callStatusToString(toolCall.status) );

              if( !toolCall.toolName.empty() )
                XmlUtils::append_string_node( toolCallNode, "ToolName", toolCall.toolName );

              if( !toolCall.invocationId.empty() )
                XmlUtils::append_string_node( toolCallNode, "InvocationId", toolCall.invocationId );

              if( !toolCall.toolParameters.empty() )
                XmlUtils::append_string_node( toolCallNode, "ToolParameters", toolCall.toolParameters.dump() );

              if( !toolCall.content.empty() )
                XmlUtils::append_string_node( toolCallNode, "ToolContent", toolCall.content );

              // Guard on extra_content (not toolParameters): the previous condition wrote a spurious
              // "null" ExtraContent for every parameterized call and dropped real extra_content when
              // toolParameters was empty.
              if( !toolCall.extra_content.is_null() )
                XmlUtils::append_string_node( toolCallNode, "ExtraContent", toolCall.extra_content.dump() );

              if( toolCall.executionDuration.has_value() )
                XmlUtils::append_attrib( toolCallNode, "executionDurationMs", std::to_string(toolCall.executionDuration.value().count()) );

              // Recursively serialize the sub-agent conversation (for invoke_* tool calls) so it
              // survives a save/reload round-trip, mirroring ConversationSummary::originalConversations.
              if( toolCall.sub_agent_conversation )
                toXml( { toolCall.sub_agent_conversation }, toolCallNode, doc, include_raw_content, include_user_images );
            }//for( loop over toolCalls )
          }//if( toolCalls && numToolCalls > 0 )
          break;
        }

        case LlmInteractionTurn::Type::Error:
        {
          const LlmInteractionError *errorResp = dynamic_cast<const LlmInteractionError*>(response.get());
          if( errorResp && !errorResp->errorMessage().empty() )
            XmlUtils::append_string_node( responseNode, "ErrorMessage", errorResp->errorMessage() );
          break;
        }

        case LlmInteractionTurn::Type::AutoReply:
        {
          const LlmInteractionAutoReply *autoReply = dynamic_cast<const LlmInteractionAutoReply*>(response.get());
          if( autoReply && !autoReply->content().empty() )
            XmlUtils::append_string_node( responseNode, "Content", autoReply->content() );
          break;
        }

        case LlmInteractionTurn::Type::ConversationSummary:
        {
          const LlmConversationSummary *summary = dynamic_cast<const LlmConversationSummary *>( response.get() );
          if( summary )
          {
            if( !summary->summary().empty() )
              XmlUtils::append_string_node( responseNode, "Content", summary->summary() );
            XmlUtils::append_attrib( responseNode, "summarizedCount", std::to_string( summary->summarizedCount() ) );

            const auto earliestT = chrono::system_clock::to_time_t( summary->earliestTimestamp() );
            XmlUtils::append_attrib( responseNode, "earliestTimestamp", std::to_string( earliestT ) );

            const auto latestT = chrono::system_clock::to_time_t( summary->latestTimestamp() );
            XmlUtils::append_attrib( responseNode, "latestTimestamp", std::to_string( latestT ) );

            // Recursively serialize the archived original conversations
            if( !summary->originalConversations().empty() )
              toXml( summary->originalConversations(), responseNode, doc, include_raw_content, include_user_images );
          }
          break;
        }
      }//switch( response->type() )
    }//for( const std::shared_ptr<LlmInteractionTurn> &response : conv->responses )
  }//for( const shared_ptr<LlmInteraction> &conv : conversations )
}//void toXml( const vector<shared_ptr<LlmInteraction>> &conversations ... )

std::string LlmConversationHistory::formatLocalTime( const std::chrono::system_clock::time_point &t,
                                                     const char *format )
{
  const time_t time_val = chrono::system_clock::to_time_t( t );
  struct tm local_tm{};
#if( defined(WIN32) )
  localtime_s( &local_tm, &time_val );
#else
  localtime_r( &time_val, &local_tm );
#endif

  char buffer[64] = { '\0' };
  strftime( buffer, sizeof(buffer), format, &local_tm );
  return buffer;
}//formatLocalTime(...)


std::string LlmConversationHistory::logFileName( const std::chrono::system_clock::time_point &start,
                                                 const std::string &uniqueId )
{
  return formatLocalTime( start, "%Y%m%dT%H%M" ) + "_" + uniqueId + "_llm_log.xml";
}//logFileName(...)


void LlmConversationHistory::writeLogFile( const std::string &path,
                                  const std::vector<std::pair<std::string,std::string>> &rootAttribs,
                                  const bool include_raw_content ) const
{
  rapidxml::xml_document<char> doc;

  rapidxml::xml_node<char> * const decl = doc.allocate_node( rapidxml::node_declaration );
  decl->append_attribute( doc.allocate_attribute( "version", "1.0" ) );
  decl->append_attribute( doc.allocate_attribute( "encoding", "UTF-8" ) );
  doc.append_node( decl );

  rapidxml::xml_node<char> * const root = doc.allocate_node( rapidxml::node_element, "LlmConversationLog" );
  doc.append_node( root );
  XmlUtils::append_version_attrib( root, 0 );
  for( const pair<string,string> &attrib : rootAttribs )
    XmlUtils::append_attrib( root, attrib.first, attrib.second );

  toXml( m_conversations, root, &doc, include_raw_content );

  string xml;
  rapidxml::print( std::back_inserter(xml), doc );

  // Write to a temporary file, then move it into place, so a crash mid-write cant truncate the log.
  const string tmp_path = path + ".tmp";
  {
#ifdef _WIN32
    const std::wstring wtmp_path = SpecUtils::convert_from_utf8_to_utf16( tmp_path );
    std::ofstream file( wtmp_path.c_str(), ios::binary | ios::out | ios::trunc );
#else
    std::ofstream file( tmp_path.c_str(), ios::binary | ios::out | ios::trunc );
#endif
    if( !file.is_open() )
      throw runtime_error( "Could not open '" + tmp_path + "' for writing." );

    file.write( xml.data(), static_cast<std::streamsize>( xml.size() ) );
    if( !file.good() )
      throw runtime_error( "Error writing '" + tmp_path + "'." );
  }

  if( SpecUtils::is_file( path ) && !SpecUtils::remove_file( path ) )
    throw runtime_error( "Could not replace existing '" + path + "'." );

  if( !SpecUtils::rename_file( tmp_path, path ) )
    throw runtime_error( "Could not rename '" + tmp_path + "' to '" + path + "'." );
}//writeLogFile(...)


void LlmConversationHistory::fromXml( const rapidxml::xml_node<char> *node )
{
  fromXml(node, m_conversations);
}

void LlmConversationHistory::fromXml( const rapidxml::xml_node<char> *node, std::vector<std::shared_ptr<LlmInteraction>> &conversations )
{
  // TODO: this function needs a bit of refactoring (LlmInteraction should get its own fromXml function) and we should be more exacting in requing the various fields and throw exceptions if they are not there, or invalid
  conversations.clear();

  if( !node )
  {
    cout << "fromXml: No node provided" << endl;
    return;
  }

  cout << "fromXml: Looking for conversations in node: " << node->name() << endl;

  // The XML structure is: <LlmConversationHistory> -> <LlmHistory> -> <Conversation>...
  // So we need to navigate to the LlmHistory child first, if present.
  const rapidxml::xml_node<char> *historyNode = XML_FIRST_NODE( node, "LlmHistory" );
  if( !historyNode )
  {
    // Fall back to looking for Conversation directly under node, for backwards compatibility
    historyNode = node;
  }

  int convCount = 0;
  XML_FOREACH_CHILD(convNode, historyNode, "Conversation")
  {
    convCount++;

    auto conv = LlmInteraction::createEmpty(); // Create empty conversation for deserialization

    // Read type
    if( rapidxml::xml_attribute<char>* typeAttr = XML_FIRST_ATTRIB(convNode, "type") )
      conv->type = stringToConversationType( SpecUtils::xml_value_str(typeAttr) );

    // Read agent type
    if( rapidxml::xml_attribute<char> *agentTypeAttrib = XML_FIRST_ATTRIB(convNode,"agentType") )
    {
      string agent_type = SpecUtils::xml_value_str(agentTypeAttrib);
      if( agent_type == "DeepResearch" )  // What the KnowledgeBase agent was called before 20261014
        agent_type = agentTypeToString( AgentType::KnowledgeBase );

      try
      {
        conv->agent_type = stringToAgentType(agent_type);
      }catch( const std::exception & )
      {
        // Probably an agent of a newer InterSpec.  Throwing would lose all the conversations, so use the type that is not of an
        //  actual agent; not MainAgent, since only the conversations of sub-agents have other names.
        cerr << "LlmConversationHistory: unknown agent type '" << agent_type << "'" << endl;
        conv->agent_type = AgentType::McpServer;
      }
    }
    
    // Read timestamp
    if( rapidxml::xml_attribute<char> *timeAttr = XML_FIRST_ATTRIB(convNode, "timestamp") )
    {
      const string time_str = SpecUtils::xml_value_str(timeAttr);
      auto timeT = static_cast<time_t>( parse_ll_or( time_str, 0 ) );
      conv->timestamp = chrono::system_clock::from_time_t(timeT);
    }

    // Read conversation ID
    if( rapidxml::xml_attribute<char>* convIdAttr = XML_FIRST_ATTRIB(convNode, "conversationId") )
      conv->conversationId = SpecUtils::xml_value_str(convIdAttr);

    // Read finish time
    if( rapidxml::xml_attribute<char>* finishTimeAttr = XML_FIRST_ATTRIB(convNode, "finishTime") )
    {
      const string finishTime_str = SpecUtils::xml_value_str(finishTimeAttr);
      const auto finishTimeT = static_cast<time_t>( parse_ll_or( finishTime_str, 0 ) );
      conv->finishTime = chrono::system_clock::from_time_t(finishTimeT);
    }else
    {
      // If loaded from XML without finishTime, mark as completed with current time for backward compatibility
      conv->finishTime = std::nullopt;
    }

    // Read token usage (optional; older files dont have it)
    const auto read_tokens = [convNode]( const char *name, std::optional<size_t> &value ){
      if( const rapidxml::xml_attribute<char> *attr = convNode->first_attribute( name ) )
        value = static_cast<size_t>( parse_ull_or( SpecUtils::xml_value_str( attr ), 0 ) );
    };
    read_tokens( "promptTokens", conv->promptTokens );
    read_tokens( "completionTokens", conv->completionTokens );
    read_tokens( "totalTokens", conv->totalTokens );
    read_tokens( "lastCallPromptTokens", conv->lastCallPromptTokens );
    read_tokens( "cachedTokens", conv->cachedTokens );
    read_tokens( "cacheCreationTokens", conv->cacheCreationTokens );

    if( const rapidxml::xml_attribute<char> *costAttr = convNode->first_attribute( "cost" ) )
    {
      double costVal = 0.0;
      if( SpecUtils::parse_double( costAttr->value(), costAttr->value_size(), costVal ) && (costVal >= 0.0) )
        conv->cost = costVal;
      else
        cerr << "LlmConversationHistory: could not parse cost from '"
             << SpecUtils::xml_value_str( costAttr ) << "' - ignoring" << endl;
    }

    // Read responses
    if( rapidxml::xml_node<char> *responsesNode = XML_FIRST_NODE(convNode, "Responses") )
    {
      XML_FOREACH_CHILD( responseNode, responsesNode, "Response" )
      {
        // Read response type first to determine which derived class to create
        LlmInteractionTurn::Type responseType = LlmInteractionTurn::Type::FinalLlmResponse; // Default
        if( rapidxml::xml_attribute<char>* responseTypeAttr = XML_FIRST_ATTRIB(responseNode,"type") )
          responseType = stringToResponseType( SpecUtils::xml_value_str(responseTypeAttr) );

        // Create the appropriate derived class based on type
        std::shared_ptr<LlmInteractionTurn> response;

        switch( responseType )
        {
          case LlmInteractionTurn::Type::InitialRequest:
          {
            // Read request type attribute (system or user)
            LlmInteractionInitialRequest::RequestType reqType = LlmInteractionInitialRequest::RequestType::User;
            if( rapidxml::xml_attribute<char>* reqTypeAttr = XML_FIRST_ATTRIB(responseNode, "requestType") )
            {
              const string reqTypeStr = SpecUtils::xml_value_str(reqTypeAttr);
              reqType = (reqTypeStr == "system") ? LlmInteractionInitialRequest::RequestType::System
                                                 : LlmInteractionInitialRequest::RequestType::User;
            }
            response = std::make_shared<LlmInteractionInitialRequest>( reqType, "", conv );
            break;
          }
          case LlmInteractionTurn::Type::FinalLlmResponse:
            response = std::make_shared<LlmInteractionFinalResponse>( "", conv );
            break;
          case LlmInteractionTurn::Type::ToolCall:
            response = std::make_shared<LlmToolRequest>( conv );
            break;
          case LlmInteractionTurn::Type::ToolResult:
            response = std::make_shared<LlmToolResults>( conv );
            break;
          case LlmInteractionTurn::Type::Error:
            response = std::make_shared<LlmInteractionError>( "", conv );
            break;
          case LlmInteractionTurn::Type::AutoReply:
            response = std::make_shared<LlmInteractionAutoReply>( "", conv );
            break;
          case LlmInteractionTurn::Type::ConversationSummary:
          {
            size_t summarizedCount = 0;
            std::chrono::system_clock::time_point earliest = std::chrono::system_clock::now();
            std::chrono::system_clock::time_point latest = earliest;

            if( rapidxml::xml_attribute<char> *countAttr = XML_FIRST_ATTRIB(responseNode, "summarizedCount") )
              summarizedCount = static_cast<size_t>( parse_ull_or( SpecUtils::xml_value_str(countAttr), 0 ) );
            if( rapidxml::xml_attribute<char> *earlyAttr = XML_FIRST_ATTRIB(responseNode, "earliestTimestamp") )
              earliest = chrono::system_clock::from_time_t( static_cast<time_t>( parse_ll_or( SpecUtils::xml_value_str(earlyAttr), 0 ) ) );
            if( rapidxml::xml_attribute<char> *lateAttr = XML_FIRST_ATTRIB(responseNode, "latestTimestamp") )
              latest = chrono::system_clock::from_time_t( static_cast<time_t>( parse_ll_or( SpecUtils::xml_value_str(lateAttr), 0 ) ) );

            response = std::make_shared<LlmConversationSummary>( "", summarizedCount, earliest, latest, conv );
            break;
          }
        }

        // Read response timestamp (common to all types)
        const string response_time = SpecUtils::xml_value_str( XML_FIRST_ATTRIB(responseNode, "timestamp") );
        const long long convo_time = chrono::system_clock::to_time_t( conv->timestamp );
        response->setTimestamp( chrono::system_clock::from_time_t( static_cast<time_t>( parse_ll_or(response_time, convo_time) ) ) );

        // Read thinking content (common to all types)
        if( rapidxml::xml_node<char>* thinkingContentNode = XML_FIRST_NODE(responseNode,"ThinkingContent") )
          response->setThinkingContent( SpecUtils::xml_value_str(thinkingContentNode) );

        // Read thinking signature (Claude extended thinking - must be passed back unmodified)
        if( rapidxml::xml_node<char>* thinkingSigNode = XML_FIRST_NODE(responseNode, "ThinkingSignature") )
          response->setThinkingSignature( SpecUtils::xml_value_str(thinkingSigNode) );

        // Read reasoning content for models that require it must be passed back
        if( rapidxml::xml_node<char>* reasoningNode = XML_FIRST_NODE(responseNode, "ReasoningContent") )
          response->setReasoningContent( SpecUtils::xml_value_str(reasoningNode) );

        // Read reasoning details JSON array (OpenRouter format - must be passed back unmodified)
        if( rapidxml::xml_node<char>* reasoningDetailsNode = XML_FIRST_NODE(responseNode, "ReasoningDetails") )
          response->setReasoningDetails( SpecUtils::xml_value_str(reasoningDetailsNode) );

        // Read raw content (JSON sent to LLM or received from LLM) - also check for old "JsonSentToLlm" name for backward compatibility
        if( rapidxml::xml_node<char> *rawContentNode = XML_FIRST_NODE(responseNode, "RawContent") )
          response->setRawContent( SpecUtils::xml_value_str(rawContentNode) );
        else if( rapidxml::xml_node<char> *jsonSentNode = XML_FIRST_NODE(responseNode, "JsonSentToLlm") )
          response->setRawContent( SpecUtils::xml_value_str(jsonSentNode) );

        // Read call duration - also check for old "apiCallDurationMs" name for backward compatibility
        if( rapidxml::xml_attribute<char> *durationAttr = XML_FIRST_ATTRIB(responseNode, "callDurationMs") )
        {
          const string duration_str = SpecUtils::xml_value_str(durationAttr);
          response->setCallDuration( std::chrono::milliseconds( parse_ll_or(duration_str, 0) ) );
        }
        else if( rapidxml::xml_attribute<char> *durationAttr = XML_FIRST_ATTRIB(responseNode, "apiCallDurationMs") )
        {
          const string duration_str = SpecUtils::xml_value_str(durationAttr);
          response->setCallDuration( std::chrono::milliseconds( parse_ll_or(duration_str, 0) ) );
        }

        // Read excludeFromHistory flag
        if( rapidxml::xml_attribute<char> *excludeAttr = XML_FIRST_ATTRIB(responseNode, "excludeFromHistory") )
        {
          const string exclude_str = SpecUtils::xml_value_str(excludeAttr);
          response->setExcludeFromHistory( exclude_str == "true" || exclude_str == "1" );
        }

        // Read type-specific fields
        switch( responseType )
        {
          case LlmInteractionTurn::Type::InitialRequest:
          {
            LlmInteractionInitialRequest *initialReq = dynamic_cast<LlmInteractionInitialRequest*>(response.get());
            if( initialReq )
            {
              if( rapidxml::xml_node<char>* contentNode = XML_FIRST_NODE(responseNode,"Content") )
                initialReq->setContent( SpecUtils::xml_value_str(contentNode) );

              vector<LlmToolCall::ImageContent> images;
              const rapidxml::xml_node<char> * const imagesNode = XML_FIRST_NODE( responseNode, "Images" );
              for( const rapidxml::xml_node<char> *imageNode = imagesNode ? XML_FIRST_NODE(imagesNode, "Image") : nullptr;
                   imageNode; imageNode = XML_NEXT_TWIN(imageNode) )
              {
                // The file may not be one InterSpec wrote, so the type (which the GUI serves the
                //  image as) and size come from the content, and the data is re-encoded.
                const string bytes = Wt::Utils::base64Decode( SpecUtils::xml_value_str( imageNode ) );
                LlmToolCall::ImageContent img;
                if( !img.setTypeFromContent( bytes ) )
                  continue;
                img.base64Data = Wt::Utils::base64Encode( bytes, false );
                img.caption = SpecUtils::xml_value_str( XML_FIRST_ATTRIB(imageNode, "caption") );
                images.push_back( std::move(img) );
              }//for( loop over <Image> nodes )

              if( !images.empty() )
                initialReq->setImageContent( std::move(images) );
            }
            break;
          }

          case LlmInteractionTurn::Type::FinalLlmResponse:
          {
            LlmInteractionFinalResponse *llmResp = dynamic_cast<LlmInteractionFinalResponse*>(response.get());
            if( llmResp )
            {
              if( rapidxml::xml_node<char>* responseContentNode = XML_FIRST_NODE(responseNode,"Content") )
                llmResp->setContent( SpecUtils::xml_value_str(responseContentNode) );
              llmResp->setCutOff( SpecUtils::xml_value_str( XML_FIRST_ATTRIB(responseNode, "cutOff") ) == "true" );
            }
            break;
          }

          case LlmInteractionTurn::Type::ToolCall:
          case LlmInteractionTurn::Type::ToolResult:
          {
            // Read tool calls (for both ToolCall and ToolResult types)
            if( rapidxml::xml_node<char> *toolCallsNode = XML_FIRST_NODE(responseNode, "ToolCalls") )
            {
              std::vector<LlmToolCall> toolCalls;

              XML_FOREACH_CHILD( toolCallNode, toolCallsNode, "ToolCall" )
              {
                string toolName, invocationId, toolContent;
                nlohmann::json toolParameters = json::object(); // It is not written, if there are no parameters
                nlohmann::json extraContent;
                std::optional<std::chrono::milliseconds> executionDuration;
                LlmToolCall::CallStatus status = LlmToolCall::CallStatus::Success; // Default for backward compatibility

                // Read status attribute
                if( rapidxml::xml_attribute<char> *statusAttr = XML_FIRST_ATTRIB(toolCallNode, "status") )
                {
                  const string status_str = SpecUtils::xml_value_str(statusAttr);
                  status = stringToCallStatus(status_str);
                }

                if( rapidxml::xml_node<char> *toolNameNode = XML_FIRST_NODE(toolCallNode, "ToolName") )
                  toolName = SpecUtils::xml_value_str(toolNameNode);

                if( rapidxml::xml_node<char> *extraContentNode = XML_FIRST_NODE(toolCallNode, "ExtraContent") )
                {
                  try
                  {
                    extraContent = LlmTools::parse_json( SpecUtils::xml_value_str(extraContentNode) );
                  }catch( const std::exception &e )
                  {
                    cout << "Failed to parse extra_content: " << e.what() << endl;
                  }
                }

                if( rapidxml::xml_node<char> *invocationIdNode = XML_FIRST_NODE(toolCallNode, "InvocationId") )
                  invocationId = SpecUtils::xml_value_str(invocationIdNode);

                if( rapidxml::xml_node<char> *paramsNode = XML_FIRST_NODE(toolCallNode, "ToolParameters") )
                {
                  try
                  {
                    toolParameters = LlmTools::parse_json( SpecUtils::xml_value_str(paramsNode) );
                  }catch( const std::exception &e )
                  {
                    cout << "Failed to parse tool parameters: " << e.what() << endl;
                  }
                }

                if( rapidxml::xml_node<char> *contentNode = XML_FIRST_NODE(toolCallNode, "ToolContent") )
                  toolContent = SpecUtils::xml_value_str(contentNode);

                if( rapidxml::xml_attribute<char> *execDurationAttr = XML_FIRST_ATTRIB(toolCallNode, "executionDurationMs") )
                {
                  const string duration_str = SpecUtils::xml_value_str(execDurationAttr);
                  executionDuration = std::chrono::milliseconds( parse_ll_or(duration_str, 0) );
                }

                // Restore a recursively-serialized sub-agent conversation, if present.
                shared_ptr<LlmInteraction> subAgentConvo;
                if( rapidxml::xml_node<char> *subHistNode = XML_FIRST_NODE(toolCallNode, "LlmHistory") )
                {
                  vector<shared_ptr<LlmInteraction>> subConvos;
                  fromXml( subHistNode, subConvos );
                  if( !subConvos.empty() )
                    subAgentConvo = subConvos.front();
                }

                LlmToolCall toolCall( toolName, invocationId, toolParameters );
                toolCall.status = status;
                toolCall.content = toolContent;
                toolCall.executionDuration = executionDuration;
                toolCall.extra_content = extraContent;
                toolCall.sub_agent_conversation = subAgentConvo;
                toolCalls.push_back(toolCall);
              }//XML_FOREACH_CHILD( toolCallNode, toolCallsNode, "ToolCall" )

              if( responseType == LlmInteractionTurn::Type::ToolCall )
              {
                LlmToolRequest *toolReq = dynamic_cast<LlmToolRequest*>(response.get());
                if( toolReq )
                {
                  toolReq->setToolCalls( std::move(toolCalls) );
                  if( const rapidxml::xml_node<char> *contentNode = XML_FIRST_NODE(responseNode, "Content") )
                    toolReq->setContent( SpecUtils::xml_value_str(contentNode) );
                }
              }else
              {
                LlmToolResults *toolRes = dynamic_cast<LlmToolResults*>(response.get());
                if( toolRes )
                  toolRes->setToolCalls( std::move(toolCalls) );
              }
            }//if( rapidxml::xml_node<char> *toolCallsNode ... )
            break;
          }

          case LlmInteractionTurn::Type::Error:
          {
            LlmInteractionError *errorResp = dynamic_cast<LlmInteractionError*>(response.get());
            if( errorResp )
            {
              // Check for new "ErrorMessage" node or old "Content" node for backward compatibility
              if( rapidxml::xml_node<char>* errorMsgNode = XML_FIRST_NODE(responseNode,"ErrorMessage") )
                errorResp->setErrorMessage( SpecUtils::xml_value_str(errorMsgNode) );
              else if( rapidxml::xml_node<char>* responseContentNode = XML_FIRST_NODE(responseNode,"Content") )
                errorResp->setErrorMessage( SpecUtils::xml_value_str(responseContentNode) );
            }
            break;
          }

          case LlmInteractionTurn::Type::AutoReply:
          {
            LlmInteractionAutoReply *autoReply = dynamic_cast<LlmInteractionAutoReply*>(response.get());
            if( autoReply )
            {
              if( rapidxml::xml_node<char>* responseContentNode = XML_FIRST_NODE(responseNode,"Content") )
                autoReply->setContent( SpecUtils::xml_value_str(responseContentNode) );
            }
            break;
          }

          case LlmInteractionTurn::Type::ConversationSummary:
          {
            LlmConversationSummary *summary = dynamic_cast<LlmConversationSummary *>( response.get() );
            if( summary )
            {
              if( rapidxml::xml_node<char> *contentNode = XML_FIRST_NODE(responseNode, "Content") )
                summary->setSummary( SpecUtils::xml_value_str(contentNode) );

              // Restore archived original conversations if present
              if( rapidxml::xml_node<char> *archivedNode = XML_FIRST_NODE(responseNode, "LlmHistory") )
              {
                vector<shared_ptr<LlmInteraction>> originals;
                fromXml( archivedNode, originals );
                summary->setOriginalConversations( std::move( originals ) );
              }
            }
            break;
          }
        }//switch( responseType )

        conv->responses.push_back(response);
      }//XML_FOREACH_CHILD( responseNode, responsesNode, "Response" )
    }//if( rapidxml::xml_node<char> *responsesNode = XML_FIRST_NODE(convNode, "Responses") )

    if( const rapidxml::xml_attribute<char> *attr = XML_FIRST_ATTRIB(convNode, "dropMismatchedThinking") )
      conv->dropMismatchedThinking = (SpecUtils::xml_value_str(attr) == "true");

    // Read the interruption.  An unfinished conversation written before these were recorded was cut off
    //  at an unknown time - use its start, so it is offered for resuming rather than resumed on its own.
    if( const rapidxml::xml_attribute<char> *attr = XML_FIRST_ATTRIB(convNode, "interruptedTime") )
    {
      LlmInteraction::Interruption interruption;
      const time_t when = static_cast<time_t>( parse_ll_or( SpecUtils::xml_value_str(attr), 0 ) );
      interruption.time = chrono::system_clock::from_time_t( when );
      if( const rapidxml::xml_attribute<char> *byAttr = XML_FIRST_ATTRIB(convNode, "interruptedBy") )
      {
        const string by = SpecUtils::xml_value_str( byAttr );
        if( by == "AssistantClosed" )
          interruption.cause = LlmInteraction::Interruption::Cause::AssistantClosed;
        else if( by == "SpectrumChanged" )
          interruption.cause = LlmInteraction::Interruption::Cause::SpectrumChanged;
      }
      conv->interruption = interruption;
    }else if( !conv->finishTime.has_value() && conv->isAwaitingWork() )
    {
      LlmInteraction::Interruption interruption;
      interruption.time = conv->timestamp;
      conv->interruption = interruption;
    }

    // A conversation that was finished is not waiting to be resumed, whatever the file says.
    if( conv->finishTime.has_value() || !conv->isAwaitingWork() )
      conv->interruption.reset();

    conversations.push_back(conv);
  }//XML_FOREACH_CHILD(convNode, node, "Conversation")
}

std::string LlmConversationHistory::conversationTypeToString(LlmInteraction::Type type) {
  switch (type) {
    case LlmInteraction::Type::System: return "system";
    case LlmInteraction::Type::User: return "user";
    default: return "unknown";
  }
}

LlmInteraction::Type LlmConversationHistory::stringToConversationType(const std::string& str) {
  if (str == "system") return LlmInteraction::Type::System;
  if (str == "user") return LlmInteraction::Type::User;
  return LlmInteraction::Type::User; // Default fallback
}

std::string LlmConversationHistory::responseTypeToString(LlmInteractionTurn::Type type) {
  switch (type) {
    case LlmInteractionTurn::Type::InitialRequest: return "initial_request";
    case LlmInteractionTurn::Type::FinalLlmResponse: return "final_response";
    case LlmInteractionTurn::Type::ToolCall: return "tool_call";
    case LlmInteractionTurn::Type::ToolResult: return "tool_result";
    case LlmInteractionTurn::Type::Error: return "error";
    case LlmInteractionTurn::Type::AutoReply: return "auto_reply";
    case LlmInteractionTurn::Type::ConversationSummary: return "conversation_summary";
    default: return "unknown";
  }
}

LlmInteractionTurn::Type LlmConversationHistory::stringToResponseType(const std::string& str) {
  if (str == "initial_request") return LlmInteractionTurn::Type::InitialRequest;
  if (str == "final_response") return LlmInteractionTurn::Type::FinalLlmResponse;
  if (str == "tool_call") return LlmInteractionTurn::Type::ToolCall;
  if (str == "tool_result") return LlmInteractionTurn::Type::ToolResult;
  if (str == "error") return LlmInteractionTurn::Type::Error;
  if (str == "auto_reply") return LlmInteractionTurn::Type::AutoReply;
  if (str == "conversation_summary") return LlmInteractionTurn::Type::ConversationSummary;
  return LlmInteractionTurn::Type::FinalLlmResponse; // Default fallback
}

std::string LlmConversationHistory::callStatusToString(LlmToolCall::CallStatus status) {
  switch (status) {
    case LlmToolCall::CallStatus::Pending: return "pending";
    case LlmToolCall::CallStatus::Success: return "success";
    case LlmToolCall::CallStatus::Error: return "error";
    default: return "unknown";
  }
}

LlmToolCall::CallStatus LlmConversationHistory::stringToCallStatus(const std::string& str) {
  if (str == "pending") return LlmToolCall::CallStatus::Pending;
  if (str == "success") return LlmToolCall::CallStatus::Success;
  if (str == "error") return LlmToolCall::CallStatus::Error;
  return LlmToolCall::CallStatus::Success; // Default fallback
}


nlohmann::json LlmConversationHistory::buildMessagesForMainAgent(
  const std::shared_ptr<LlmInteraction> &convo,
  const std::string &systemPrompt ) const
{
  assert( convo );
  if( !convo )
    throw logic_error( "buildMessagesForMainAgent: null conversation passed in." );

  json messages = json::array();

  if( !systemPrompt.empty() )
  {
    json systemMsg;
    systemMsg["role"] = "system";
    systemMsg["content"] = systemPrompt;
    messages.push_back( systemMsg );
  }

  for( const shared_ptr<LlmInteraction> &previous_conversation : m_conversations )
  {
    assert( previous_conversation );
    addConversationToLlmApiHistory( *previous_conversation, messages );

    if( convo == previous_conversation )
      break;
  }

  return messages;
}//json buildMessagesForMainAgent(...)


bool LlmConversationHistory::hasSummary() const
{
  if( m_conversations.empty() )
    return false;

  const shared_ptr<LlmInteraction> &first = m_conversations.front();
  if( !first || first->responses.empty() )
    return false;

  return (first->responses.front()->type() == LlmInteractionTurn::Type::ConversationSummary);
}//bool hasSummary()


size_t LlmConversationHistory::estimateTokenCount() const
{
  // Rough heuristic: ~4 characters per token for English text
  static const double chars_per_token = 4.0;

  size_t total_chars = 0;

  for( const shared_ptr<LlmInteraction> &conv : m_conversations )
  {
    if( !conv )
      continue;

    for( const shared_ptr<LlmInteractionTurn> &turn : conv->responses )
    {
      if( !turn || turn->excludeFromHistory() )
        continue;

      switch( turn->type() )
      {
        case LlmInteractionTurn::Type::InitialRequest:
        {
          const LlmInteractionInitialRequest *req = dynamic_cast<const LlmInteractionInitialRequest *>( turn.get() );
          if( req )
            total_chars += req->content().size();
          break;
        }

        case LlmInteractionTurn::Type::FinalLlmResponse:
        {
          const LlmInteractionFinalResponse *resp = dynamic_cast<const LlmInteractionFinalResponse *>( turn.get() );
          if( resp )
            total_chars += resp->content().size();
          break;
        }

        case LlmInteractionTurn::Type::ToolCall:
        {
          const LlmToolRequest *toolReq = dynamic_cast<const LlmToolRequest *>( turn.get() );
          if( toolReq )
          {
            total_chars += toolReq->content().size();
            for( const LlmToolCall &tc : toolReq->toolCalls() )
              total_chars += tc.toolName.size() + tc.toolParameters.dump().size();
          }
          break;
        }

        case LlmInteractionTurn::Type::ToolResult:
        {
          const LlmToolResults *toolRes = dynamic_cast<const LlmToolResults *>( turn.get() );
          if( toolRes )
          {
            for( const LlmToolCall &tc : toolRes->toolCalls() )
              total_chars += tc.content.size();
          }
          break;
        }

        case LlmInteractionTurn::Type::Error:
        {
          const LlmInteractionError *err = dynamic_cast<const LlmInteractionError *>( turn.get() );
          if( err )
            total_chars += err->errorMessage().size();
          break;
        }

        case LlmInteractionTurn::Type::AutoReply:
        {
          const LlmInteractionAutoReply *reply = dynamic_cast<const LlmInteractionAutoReply *>( turn.get() );
          if( reply )
            total_chars += reply->content().size();
          break;
        }

        case LlmInteractionTurn::Type::ConversationSummary:
        {
          const LlmConversationSummary *summary = dynamic_cast<const LlmConversationSummary *>( turn.get() );
          if( summary )
            total_chars += summary->summary().size();
          break;
        }
      }//switch( turn->type() )

      // Include thinking content in the estimate
      total_chars += turn->thinkingContent().size();
    }//for( turns )
  }//for( conversations )

  return static_cast<size_t>( total_chars / chars_per_token );
}//size_t estimateTokenCount()


bool LlmConversationHistory::shouldSummarize( const size_t contextLengthLimit ) const
{
  if( contextLengthLimit == 0 )
    return false;

  // Need at least a few non-summary conversations before summarizing
  const size_t startIdx = hasSummary() ? 1 : 0;
  const size_t nonSummaryCount = m_conversations.size() - startIdx;
  if( nonSummaryCount <= 6 )
    return false;

  // Use the most recent SINGLE API call's prompt-token count as the context-window occupancy.
  // (Previously this used the accumulated `promptTokens`, which sums every round-trip in the
  // conversation plus folded-in sub-agent usage - roughly N x the real occupancy - causing
  // summarization to fire far too early.)  Walk backwards to the most recent conversation that
  // recorded a per-call value.
  for( auto it = m_conversations.rbegin(); it != m_conversations.rend(); ++it )
  {
    const shared_ptr<LlmInteraction> &conv = *it;
    // (A directly-invoked agent's conversation is not in the MainAgent's context; see LlmInterface::invokeAgentDirectly.)
    if( conv && (conv->agent_type == AgentType::MainAgent) && conv->lastCallPromptTokens.has_value() )
    {
      const size_t promptTokens = conv->lastCallPromptTokens.value();
      const size_t threshold = static_cast<size_t>( contextLengthLimit * 0.85 );
      return (promptTokens >= threshold);
    }
  }//for( walk backwards )

  // Fallback: estimate from character counts
  const size_t estimatedTokens = estimateTokenCount();
  const size_t threshold = static_cast<size_t>( contextLengthLimit * 0.85 );
  return (estimatedTokens >= threshold);
}//bool shouldSummarize(...)


std::string LlmConversationHistory::buildSummarizationPrompt( const size_t keepRecentCount ) const
{
  const size_t startIdx = hasSummary() ? 1 : 0;
  const size_t nonSummaryCount = m_conversations.size() - startIdx;

  if( nonSummaryCount <= keepRecentCount )
    return "";

  const size_t endIdx = m_conversations.size() - keepRecentCount;

  string prompt = "Please provide a concise summary of the following conversation history. "
    "Capture: (1) what the user asked, (2) key tools used and their outcomes, "
    "(3) conclusions reached, (4) any important state changes (peaks added/removed, "
    "calibrations changed, nuclides identified). "
    "The summary should be self-contained so you can understand the full context "
    "without the original messages.\n\n";

  // Include any existing summary as context
  if( hasSummary() && !m_conversations.empty() )
  {
    const shared_ptr<LlmInteraction> &summaryConvo = m_conversations.front();
    if( summaryConvo && !summaryConvo->responses.empty() )
    {
      const LlmConversationSummary *prevSummary =
        dynamic_cast<const LlmConversationSummary *>( summaryConvo->responses.front().get() );
      if( prevSummary && !prevSummary->summary().empty() )
      {
        prompt += "Previous summary of even earlier conversations:\n"
          + prevSummary->summary() + "\n\n";
      }
    }
  }//if( hasSummary() )

  prompt += "Conversations to summarize:\n\n";

  for( size_t i = startIdx; i < endIdx; ++i )
  {
    const shared_ptr<LlmInteraction> &conv = m_conversations[i];
    if( !conv )
      continue;

    prompt += "--- Exchange " + to_string( i - startIdx + 1 ) + " ---\n";

    for( const shared_ptr<LlmInteractionTurn> &turn : conv->responses )
    {
      if( !turn )
        continue;

      switch( turn->type() )
      {
        case LlmInteractionTurn::Type::InitialRequest:
        {
          const LlmInteractionInitialRequest *req =
            dynamic_cast<const LlmInteractionInitialRequest *>( turn.get() );
          if( req )
          {
            const string &content = req->content();
            const string typeStr = (req->requestType() == LlmInteractionInitialRequest::RequestType::System)
              ? "System" : "User";
            // Truncate long messages to keep the summarization prompt manageable
            if( content.size() > 500 )
              prompt += typeStr + ": " + content.substr( 0, 500 ) + "...\n";
            else
              prompt += typeStr + ": " + content + "\n";
          }
          break;
        }

        case LlmInteractionTurn::Type::ToolCall:
        {
          const LlmToolRequest *toolReq = dynamic_cast<const LlmToolRequest *>( turn.get() );
          if( toolReq )
          {
            const string &content = toolReq->content();
            if( content.size() > 500 )
              prompt += "Assistant: " + content.substr( 0, 500 ) + "...\n";
            else if( !content.empty() )
              prompt += "Assistant: " + content + "\n";

            prompt += "Tools called: ";
            for( size_t j = 0; j < toolReq->toolCalls().size(); ++j )
            {
              if( j > 0 )
                prompt += ", ";
              prompt += toolReq->toolCalls()[j].toolName;
            }
            prompt += "\n";
          }
          break;
        }

        case LlmInteractionTurn::Type::ToolResult:
        {
          const LlmToolResults *toolRes = dynamic_cast<const LlmToolResults *>( turn.get() );
          if( toolRes )
          {
            for( const LlmToolCall &tc : toolRes->toolCalls() )
            {
              const string statusStr = (tc.status == LlmToolCall::CallStatus::Success) ? "Success" : "Error";
              const string &content = tc.content;
              if( content.size() > 300 )
                prompt += "  " + tc.toolName + " (" + statusStr + "): " + content.substr( 0, 300 ) + "...\n";
              else
                prompt += "  " + tc.toolName + " (" + statusStr + "): " + content + "\n";
            }
          }
          break;
        }

        case LlmInteractionTurn::Type::FinalLlmResponse:
        {
          const LlmInteractionFinalResponse *resp =
            dynamic_cast<const LlmInteractionFinalResponse *>( turn.get() );
          if( resp )
          {
            const string &content = resp->content();
            if( content.size() > 500 )
              prompt += "Assistant: " + content.substr( 0, 500 ) + "...\n";
            else
              prompt += "Assistant: " + content + "\n";
          }
          break;
        }

        case LlmInteractionTurn::Type::Error:
        {
          const LlmInteractionError *err = dynamic_cast<const LlmInteractionError *>( turn.get() );
          if( err )
            prompt += "Error: " + err->errorMessage() + "\n";
          break;
        }

        case LlmInteractionTurn::Type::AutoReply:
        case LlmInteractionTurn::Type::ConversationSummary:
          break;
      }//switch( turn->type() )
    }//for( turns )

    prompt += "\n";
  }//for( conversations to summarize )

  return prompt;
}//string buildSummarizationPrompt(...)


void LlmConversationHistory::applySummary( const std::string &summaryText, const size_t keepRecentCount )
{
  const size_t startIdx = hasSummary() ? 1 : 0;
  const size_t nonSummaryCount = m_conversations.size() - startIdx;

  if( nonSummaryCount <= keepRecentCount )
    return;

  const size_t endIdx = m_conversations.size() - keepRecentCount;

  // Compute timestamp range of summarized conversations
  const auto earliest = m_conversations[startIdx]->timestamp;
  const auto latest = m_conversations[endIdx - 1]->timestamp;

  // Count total summarized, including any previously summarized count
  size_t totalSummarizedCount = endIdx - startIdx;
  if( hasSummary() )
  {
    const LlmConversationSummary *prevSummary =
      dynamic_cast<const LlmConversationSummary *>( m_conversations.front()->responses.front().get() );
    if( prevSummary )
      totalSummarizedCount += prevSummary->summarizedCount();
  }

  // Create summary LlmInteraction
  shared_ptr<LlmInteraction> summaryConvo = LlmInteraction::createEmpty();
  summaryConvo->type = LlmInteraction::Type::System;
  summaryConvo->agent_type = AgentType::MainAgent;
  summaryConvo->conversationId = "summary_" + to_string(
    chrono::duration_cast<chrono::milliseconds>(
      chrono::system_clock::now().time_since_epoch() ).count() );
  summaryConvo->timestamp = earliest;
  summaryConvo->finishTime = chrono::system_clock::now();

  // Collect the original conversations being summarized (excluding any previous summary placeholder)
  vector<shared_ptr<LlmInteraction>> originals;
  originals.reserve( endIdx - startIdx );

  // If there was a previous summary, pull its archived originals forward
  if( hasSummary() )
  {
    LlmConversationSummary *prevSummary =
      dynamic_cast<LlmConversationSummary *>( m_conversations.front()->responses.front().get() );
    if( prevSummary )
    {
      vector<shared_ptr<LlmInteraction>> prevOriginals = prevSummary->takeOriginalConversations();
      originals.insert( originals.end(),
        std::make_move_iterator( prevOriginals.begin() ),
        std::make_move_iterator( prevOriginals.end() ) );
    }
  }

  for( size_t i = startIdx; i < endIdx; ++i )
    originals.push_back( m_conversations[i] );

  // The reply of set_workflow_state that says these is gone, so do not rely on the LLM to have included them.
  string summary = summaryText;
  for( const shared_ptr<LlmInteraction> &convo : originals )
  {
    const shared_ptr<AgentStateMachine> machine = convo ? convo->state_machine : nullptr;
    if( !machine || machine->isFinalState( machine->getCurrentState() ) )
      continue;

    summary += "\n\nWorkflow state of the " + agentTypeToString( convo->agent_type ) + " agent: "
               + machine->getCurrentState() + "; allowed next states: ";
    const vector<string> next_states = machine->getAllowedTransitions();
    for( size_t i = 0; i < next_states.size(); ++i )
      summary += (i ? ", " : "") + next_states[i];
    summary += ".";
  }//for( loop over summarized conversations )

  shared_ptr<LlmConversationSummary> summaryTurn = make_shared<LlmConversationSummary>(
    summary, totalSummarizedCount, earliest, latest, summaryConvo );
  summaryTurn->setOriginalConversations( std::move( originals ) );
  summaryConvo->responses.push_back( summaryTurn );

  // Erase conversations [0..endIdx) and insert summary at position 0
  m_conversations.erase( m_conversations.begin(), m_conversations.begin() + static_cast<ptrdiff_t>( endIdx ) );
  m_conversations.insert( m_conversations.begin(), summaryConvo );

  // Without thinking there is also none to drop.
  removeClaudeThinking( m_conversations );
  for( const shared_ptr<LlmInteraction> &convo : m_conversations )
    convo->dropMismatchedThinking = false;
}//void applySummary(...)
