#ifndef LLM_CONVERSATION_HISTORY_H
#define LLM_CONVERSATION_HISTORY_H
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

#include <deque>
#include <atomic>
#include <memory>
#include <vector>
#include <string>
#include <chrono>
#include <optional>
#include <string_view>

#include <Wt/WSignal.h>

#include "external_libs/SpecUtils/3rdparty/nlohmann/json.hpp"

static_assert( USE_LLM_INTERFACE, "You should not include this library unless USE_LLM_INTERFACE is enabled" );

class PeakDef;
class LlmConfig;
struct LlmInteraction;
class AgentStateMachine;
enum class AgentType : int;

namespace SpecUtils { struct EnergyCalibration; class Measurement; }

// Forward declarations
namespace rapidxml {
  template<class Ch> class xml_node;
  template<class Ch> class xml_document;
}

/** Represents a single tool call request and its result.

 When the LLM requests multiple tool calls in a single response, each tool
 call is stored as an LlmToolCall within the toolCalls vector.
 */
struct LlmToolCall
{
  enum class CallStatus {
    Pending, Success, Error
  };
  
  CallStatus status;
  std::string toolName;        // Name of the tool to call
  std::string invocationId;    // Unique ID for this tool invocation
  nlohmann::json toolParameters; // Parameters to pass to the tool
  std::string content;         // Result content from executing the tool
  nlohmann::json extra_content; //For like https://aiplatform.googleapis.com/v1beta1/projects/interspec-llm/locations/global/endpoints/openapi/chat/completions
  std::optional<std::chrono::milliseconds> executionDuration; // How long the tool took to execute

  /** Optional image content from a tool result (e.g., spectrum screenshot).
   Runtime-only; not serialized to XML to avoid bloating saved files.
   */
  struct ImageContent
  {
    std::string base64Data;   // Base64-encoded image data (no data-URL prefix)
    std::string mimeType;     // e.g., "image/png", "image/jpeg", "image/svg+xml"

    /** Optional label sent to the LLM as a text block immediately before the image, so a prompt
     can refer to several images unambiguously (e.g. "Item A", "Item B").  Left empty for images
     the user pastes or uploads, and for tool-result images, in which case no extra text block is
     emitted and the wire format is unchanged.
     */
    std::string caption;

    int widthPx = 0;
    int heightPx = 0;

    /** Sets `mimeType`, and the size when it can be found, from the image's content `bytes` (never
     from what a client or file says it is).
     @returns false if `bytes` is not a PNG, JPEG, GIF, or WebP image.
     */
    bool setTypeFromContent( std::string_view bytes );
  };//struct ImageContent

  std::optional<ImageContent> imageContent;

  /** Visual content attached to a tool result for display in the UI.
   These are NOT sent to the LLM - they are display-only visualizations
   shown to the user in the LlmInteractionDisplay below the text result.
   A single tool call may produce multiple visuals.
   Runtime-only; not serialized to XML to avoid bloating saved files.
   */
  struct VisualContent
  {
    enum class VisualType {
      ChiSquaredPlot,      // ShieldingSourceFitPlot - chi2/mult vs energy
      ShieldingDiagram2D,  // Shielding geometry cross-section
      SpectrumChart,       // Mini spectrum chart with peaks
      Svg,                 // Raw SVG markup
      Html                 // HTML content (rendered in sandboxed iframe)
    };

    VisualType type;
    std::string data;            // JSON data, SVG markup, or HTML content (type-dependent)
    std::string title;           // Optional display title
    std::string description;     // Optional text description shown below the title
    int suggestedWidthPx = 0;    // 0 = use type-specific default
    int suggestedHeightPx = 0;   // 0 = use type-specific default

    /** For SpectrumChart type: spectrum measurement and peak JSON to avoid
     serializing the entire spectrum data to a string.  The measurement
     shared_ptr shares channel/calibration data with what the app displays,
     so memory overhead is minimal.
     */
    std::shared_ptr<const SpecUtils::Measurement> spectrumMeasurement;
    std::string peakJson;        // Peak JSON for D3 chart (from PeakDef::peak_json)
    double xRangeMin = 0.0;      // Energy range for the chart display
    double xRangeMax = 0.0;
  };//struct VisualContent

  std::vector<VisualContent> visualContent;

  // For sub-agent tool calls (invoke_*), this holds the sub-agent's conversation
  std::shared_ptr<LlmInteraction> sub_agent_conversation;

  /** An async tool was started for this call in this session, and has not called back yet - so a
   conversation interrupted and then resumed within the session waits for its result.  Runtime-only.
   */
  bool asyncRunning = false;

  /** The async tool's cancel flag (see LlmTools::SharedTool::CancelFlag), set when the call is given up on
   without its result - its deadline passed, or the turn was cancelled - so the tool stops, and leaves the
   session unchanged.  Runtime-only; null when no async tool was started for this call in this session.
   */
  std::shared_ptr<std::atomic_bool> asyncCancel;

  /** Sets `asyncCancel`, if there is one. */
  void cancelAsync() const
  {
    if( asyncCancel )
      asyncCancel->store( true );
  }

  LlmToolCall( const std::string &name, const std::string &id, const nlohmann::json &params )
    : status(CallStatus::Pending), toolName(name), invocationId(id), toolParameters(params)
  {
  }
};//struct LlmToolCall


/** Base class representing a turn in an LLM interaction.

 This is a linguistics "turn" - a single exchange unit in the interaction.
 Derived classes represent specific types of turns: final assistant (LLM) responses, tool requests, tool results, and errors.
 */
class LlmInteractionTurn
{
public:
  /** Type enum kept for backward compatibility and type identification */
  enum class Type
  {
    InitialRequest,   // Initial user or system message that starts a conversation
    FinalLlmResponse, // LLM response
    ToolCall,         // LLM requesting to call a tool
    ToolResult,       // Result from tool execution
    Error,            // Error message
    AutoReply,            // Automatic prompt to continue when LLM has reasoning but no content/tool calls
    ConversationSummary   // LLM-generated summary of older conversation exchanges for context management
  };

protected:
  Type m_type;
  std::chrono::system_clock::time_point m_timestamp;
  std::weak_ptr<LlmInteraction> m_conversation;
  std::string m_thinkingContent;  // Raw thinking content from LLM (e.g., <think>...</think>)
  std::string m_thinkingSignature;  // Signature of the Claude thinking block, in conversations saved before m_reasoningDetails had it
  std::string m_reasoningContent;   // reasoning_content field (must be passed back during tool calls) - untested with models that require it
  std::string m_reasoningDetails;   // JSON array that must be passed back unmodified; see ParsedLlmResponse::reasoningDetails
  /** For a turn sent to the LLM (InitialRequest, ToolResult, AutoReply): the round-trip time of the
   API request that carried it.  For a ToolCall turn: the wall-clock time to run its tools.  Unset
   for other turns, or until the request/tools have finished.
   */
  std::optional<std::chrono::milliseconds> m_callDuration;
  std::string m_rawContent;  // Raw content: JSON sent to LLM for tool results, or JSON received from LLM
  bool m_exclude_from_history;  // If true, exclude this turn from conversation history sent to LLM

  LlmInteractionTurn( Type t, const std::shared_ptr<LlmInteraction> &convo )
    : m_type(t), m_timestamp(std::chrono::system_clock::now()), m_conversation(convo), m_exclude_from_history(false)
  {
  }

public:
  virtual ~LlmInteractionTurn() = default;

  Type type() const { return m_type; }
  const std::chrono::system_clock::time_point& timestamp() const { return m_timestamp; }
  void setTimestamp( const std::chrono::system_clock::time_point &time ) { m_timestamp = time; }
  std::weak_ptr<LlmInteraction> conversation() const { return m_conversation; }
  const std::string& thinkingContent() const { return m_thinkingContent; }
  void setThinkingContent( const std::string &thinking ) { m_thinkingContent = thinking; }
  const std::string& thinkingSignature() const { return m_thinkingSignature; }
  void setThinkingSignature( const std::string &sig ) { m_thinkingSignature = sig; }
  const std::string& reasoningContent() const { return m_reasoningContent; }
  void setReasoningContent( const std::string &reasoning ) { m_reasoningContent = reasoning; }
  const std::string& reasoningDetails() const { return m_reasoningDetails; }
  void setReasoningDetails( const std::string &details ) { m_reasoningDetails = details; }
  const std::optional<std::chrono::milliseconds>& callDuration() const { return m_callDuration; }
  void setCallDuration( std::chrono::milliseconds duration ) { m_callDuration = duration; }
  const std::string& rawContent() const { return m_rawContent; }
  void setRawContent( const std::string &raw ) { m_rawContent = raw; }
  bool excludeFromHistory() const { return m_exclude_from_history; }
  void setExcludeFromHistory( bool exclude ) { m_exclude_from_history = exclude; }
};//class LlmInteractionTurn


/** Represents a final response from the LLM (assistant message) - there will be no further messages/exchanges/tool-calls for thei `LlmInteraction`. */
class LlmInteractionFinalResponse : public LlmInteractionTurn
{
protected:
  std::string m_content;
  bool m_cutOff = false;

public:
  LlmInteractionFinalResponse( const std::string &content, const std::shared_ptr<LlmInteraction> &convo )
    : LlmInteractionTurn(Type::FinalLlmResponse, convo), m_content(content)
  {
  }

  const std::string& content() const { return m_content; }
  void setContent( const std::string &content ) { m_content = content; }

  /** If the response was ended by a limit on its length, so #content may stop part way through. */
  bool cutOff() const { return m_cutOff; }
  void setCutOff( const bool cutOff ) { m_cutOff = cutOff; }

  /** What to tell an LLM that is given #content, if it was #cutOff. */
  static constexpr const char *sm_cut_off_note = "The text was cut off at the limit on the length of a reply, so it is not complete.";
};//class LlmInteractionFinalResponse


/** Represents a request from the LLM to call one or more tools. */
class LlmToolRequest : public LlmInteractionTurn
{
protected:
  std::vector<LlmToolCall> m_toolCalls;
  std::string m_content;

public:
  LlmToolRequest( const std::shared_ptr<LlmInteraction> &convo )
    : LlmInteractionTurn(Type::ToolCall, convo)
  {
  }

  const std::vector<LlmToolCall>& toolCalls() const { return m_toolCalls; }
  std::vector<LlmToolCall>& toolCalls() { return m_toolCalls; }
  void setToolCalls( std::vector<LlmToolCall> &&calls ) { m_toolCalls = std::move(calls); }

  /** What the LLM wrote along with the calls (e.g., what it found so far); usually empty. */
  const std::string& content() const { return m_content; }
  void setContent( const std::string &content ) { m_content = content; }
};//class LlmToolRequest


/** Represents the results of tool execution(s). */
class LlmToolResults : public LlmInteractionTurn
{
protected:
  std::vector<LlmToolCall> m_toolCalls;

public:
  LlmToolResults( const std::shared_ptr<LlmInteraction> &convo )
    : LlmInteractionTurn(Type::ToolResult, convo)
  {
  }

  const std::vector<LlmToolCall>& toolCalls() const { return m_toolCalls; }
  std::vector<LlmToolCall>& toolCalls() { return m_toolCalls; }
  void setToolCalls( std::vector<LlmToolCall> &&calls ) { m_toolCalls = std::move(calls); }

  /** Signal emitted (on the GUI thread) when a pending async tool call completes.
   The string parameter is the invocationId of the completed tool call.
   */
  Wt::Signal<std::string> &asyncToolCompleted() { return m_asyncToolCompleted; }

protected:
  Wt::Signal<std::string> m_asyncToolCompleted;
};//class LlmToolResults


/** Represents an error that occurred during conversation processing. */
class LlmInteractionError : public LlmInteractionTurn
{
public:
  enum class ErrorType
  {
    Unknown,           // Parsing errors, unexpected errors
    Timeout,          // timeout_error from JavaScript
    Network,          // network_error from JavaScript
    LlmApi,           // LLM API errors (rate limit, invalid request, etc)
    JsonParse         // JSON parsing failures
  };

protected:
  std::string m_errorMessage;
  ErrorType m_errorType;
  bool m_retryAttempted;  // True if JavaScript automatic retry was attempted
  bool m_skippedByUser;   // True if the user chose Skip (or Cancel Agent) on it; runtime only

public:
  LlmInteractionError( const std::string &errorMsg,
                       const std::shared_ptr<LlmInteraction> &convo,
                       ErrorType type = ErrorType::Unknown )
    : LlmInteractionTurn(Type::Error, convo),
      m_errorMessage(errorMsg),
      m_errorType(type),
      m_retryAttempted(false),
      m_skippedByUser(false)
  {
  }

  const std::string& errorMessage() const { return m_errorMessage; }
  void setErrorMessage( const std::string &msg ) { m_errorMessage = msg; }

  ErrorType errorType() const { return m_errorType; }
  void setErrorType( ErrorType type ) { m_errorType = type; }

  bool retryAttempted() const { return m_retryAttempted; }
  void setRetryAttempted( bool attempted ) { m_retryAttempted = attempted; }

  /** If the user chose to move on from this error - Skip for the main agent, or Cancel Agent for a
   sub-agent (whose invoking agent is then told the user cancelled it) - rather than Retry. */
  bool skippedByUser() const { return m_skippedByUser; }
  void setSkippedByUser( bool skipped ) { m_skippedByUser = skipped; }

  /** Returns true if this error supports automatic retry (timeout/network errors) */
  bool supportsAutomaticRetry() const
  {
    return (m_errorType == ErrorType::Timeout || m_errorType == ErrorType::Network);
  }
};//class LlmInteractionError


/** Represents an automatic prompt sent to the LLM to continue when it has reasoning but no content or tool calls.

 This is used when the LLM returns only reasoning/thinking content but no actual response or tool calls,
 suggesting it needs prompting to continue with its planned actions.
 */
class LlmInteractionAutoReply : public LlmInteractionTurn
{
protected:
  std::string m_content;

public:
  LlmInteractionAutoReply( const std::string &content, const std::shared_ptr<LlmInteraction> &convo )
    : LlmInteractionTurn(Type::AutoReply, convo), m_content(content)
  {
  }

  const std::string& content() const { return m_content; }
  void setContent( const std::string &content ) { m_content = content; }
};//class LlmInteractionAutoReply


/** Represents an LLM-generated summary of older conversation history.

 Used for context length management. When the conversation history grows too long,
 older LlmInteraction objects are summarized into a single summary turn. When building
 messages to send to the LLM, the summary replaces the detailed history of the
 summarized conversations.

 Stored as a dedicated LlmInteraction at position 0 of m_conversations, containing
 a single ConversationSummary turn.
 */
class LlmConversationSummary : public LlmInteractionTurn
{
protected:
  std::string m_summary;

  /** Number of LlmInteraction objects that were summarized. */
  size_t m_summarized_count;

  /** Timestamp range of the summarized conversations. */
  std::chrono::system_clock::time_point m_earliest_timestamp;
  std::chrono::system_clock::time_point m_latest_timestamp;

  /** The original conversations that were replaced by this summary.
   Preserved for export/viewing but not sent to the LLM.
   */
  std::vector<std::shared_ptr<LlmInteraction>> m_original_conversations;

public:
  LlmConversationSummary( const std::string &summary,
                           const size_t summarizedCount,
                           const std::chrono::system_clock::time_point earliest,
                           const std::chrono::system_clock::time_point latest,
                           const std::shared_ptr<LlmInteraction> &convo )
    : LlmInteractionTurn( Type::ConversationSummary, convo )
    , m_summary( summary )
    , m_summarized_count( summarizedCount )
    , m_earliest_timestamp( earliest )
    , m_latest_timestamp( latest )
  {
  }

  const std::string &summary() const { return m_summary; }
  void setSummary( const std::string &summary ) { m_summary = summary; }
  size_t summarizedCount() const { return m_summarized_count; }
  const std::chrono::system_clock::time_point &earliestTimestamp() const { return m_earliest_timestamp; }
  const std::chrono::system_clock::time_point &latestTimestamp() const { return m_latest_timestamp; }

  const std::vector<std::shared_ptr<LlmInteraction>> &originalConversations() const { return m_original_conversations; }
  void setOriginalConversations( std::vector<std::shared_ptr<LlmInteraction>> &&convos ) { m_original_conversations = std::move( convos ); }
  std::vector<std::shared_ptr<LlmInteraction>> takeOriginalConversations() { return std::move( m_original_conversations ); }
};//class LlmConversationSummary


/** Represents the initial request that starts a conversation (user or system message).

 This replaces the old approach of storing the initial request in LlmInteraction::content.
 Now the initial request is stored as the first turn in the responses array.
 */
class LlmInteractionInitialRequest : public LlmInteractionTurn
{
public:
  enum class RequestType
  {
    System,  // System prompt or system-generated message
    User     // User question or request
  };

protected:
  RequestType m_requestType;
  std::string m_content;

  /** Optional image content attached to a user message (e.g., from drag-and-drop).
   Runtime-only; not serialized to XML to avoid bloating saved files.
   */
  std::vector<LlmToolCall::ImageContent> m_imageContent;

public:
  LlmInteractionInitialRequest( RequestType reqType, const std::string &content,
                                const std::shared_ptr<LlmInteraction> &convo )
    : LlmInteractionTurn(Type::InitialRequest, convo), m_requestType(reqType), m_content(content)
  {
  }

  RequestType requestType() const { return m_requestType; }
  void setRequestType( RequestType type ) { m_requestType = type; }

  const std::string& content() const { return m_content; }
  void setContent( const std::string &content ) { m_content = content; }

  const std::vector<LlmToolCall::ImageContent> &imageContent() const { return m_imageContent; }
  void setImageContent( std::vector<LlmToolCall::ImageContent> images ) { m_imageContent = std::move( images ); }
};//class LlmInteractionInitialRequest


/** A snapshot of the analysis peaks at a point in time, for a specific conversation.

 This allows an LLM agent to checkpoint the current peak state before making speculative
 changes, and restore to that state if the changes turn out to be incorrect.
 */
struct PeakCheckpoint
{
  std::string m_checkpoint_name;
  std::chrono::system_clock::time_point m_creation_time;
  std::shared_ptr<std::deque<std::shared_ptr<const PeakDef>>> m_foreground_peaks;
  std::shared_ptr<const SpecUtils::EnergyCalibration> m_foreground_cal;
  std::shared_ptr<std::deque<std::shared_ptr<const PeakDef>>> m_background_peaks;
  std::shared_ptr<const SpecUtils::EnergyCalibration> m_background_cal;
  std::shared_ptr<std::deque<std::shared_ptr<const PeakDef>>> m_secondary_peaks;
  std::shared_ptr<const SpecUtils::EnergyCalibration> m_secondary_cal;
};//struct PeakCheckpoint


/** A snapshot of the energy calibration state at a point in time, for a specific conversation.

 This allows an LLM agent to checkpoint the energy calibration before making changes,
 and restore to that state if the calibration adjustment makes things worse.

 Only stores calibrations for displayed samples/detectors (matching the scope of changes
 the agent will make).
 */
struct EnergyCalCheckpoint
{
  std::string m_checkpoint_name;
  std::chrono::system_clock::time_point m_creation_time;

  /** Per-measurement calibration snapshot. */
  struct PerMeasCal
  {
    int sample_number;
    std::string detector_name;
    std::shared_ptr<const SpecUtils::EnergyCalibration> calibration;
  };//struct PerMeasCal

  /** State for a single spectrum type (Foreground/Background/Secondary). */
  struct SpectrumState
  {
    /** The display calibration at checkpoint time, used for translating peaks on restore. */
    std::shared_ptr<const SpecUtils::EnergyCalibration> m_display_cal;

    /** Per-measurement calibrations for the displayed samples/detectors. */
    std::vector<PerMeasCal> m_per_meas_cals;
  };//struct SpectrumState

  /** Only populated for spectrum types that were loaded at checkpoint time. */
  SpectrumState m_foreground_state;
  SpectrumState m_background_state;
  SpectrumState m_secondary_state;
};//struct EnergyCalCheckpoint


/** Represents a user asking the LLM a question or to perform a task.

 This is typically a user message or system message that initiates a conversation.
 */
struct LlmInteraction
{
  /** Marks this conversation as either the user asking the question, or as InterSpec doing its own thing - which isnt implemented yet. */
  enum class Type {
    System,      // System prompt or system-generated message
    User         // User question or request
  };
  
  Type type;
  AgentType agent_type;

  /** The time this conversation was started. */
  std::chrono::system_clock::time_point timestamp;
  
  /** ID for the entire conversation thread */
  std::string conversationId;

  /** Time when this conversation finished (completed or errored). Empty if still in progress. */
  std::optional<std::chrono::system_clock::time_point> finishTime;

  /** Why, and when, a conversation was cut off while the LLM or its tools still owed it something; see
   #interruption.
   */
  struct Interruption
  {
    enum class Cause : int
    {
      /** InterSpec was closed, or the app ended (e.g., iOS stopping it while in the background). */
      SessionEnded,

      /** The user closed the LLM Assistant. */
      AssistantClosed,

      /** The user showed a different spectrum, so a different conversation history. */
      SpectrumChanged
    };//enum class Cause

    /** When it was cut off; for one read back from a file, the latest it is known to have been running. */
    std::chrono::system_clock::time_point time;

    Cause cause = Cause::SessionEnded;

    /** If the user cut it off, so it is only resumed when they ask. */
    bool byUser() const { return (cause != Cause::SessionEnded); }
  };//struct Interruption

  /** Set when this conversation was cut off mid-work - the LLM Assistant was closed, another spectrum
   shown, or the session ended - so it can be picked back up when it is next shown (see
   LlmInterface::resumeInterrupted()).  Cleared when it is resumed or abandoned.  Its #finishTime stays
   unset meanwhile.
   */
  std::optional<Interruption> interruption;

  /** If the last turn still waits on the LLM or on tools (an InitialRequest, ToolCall, ToolResult, or
   AutoReply), rather than having ended the conversation (a final response, error, or summary).
   */
  bool isAwaitingWork() const;

  // Token usage tracking from LLM API responses
  // Using optional<size_t> because some models/APIs don't provide token usage information,
  // making it clear when this data is unavailable rather than defaulting to 0
  std::optional<size_t> promptTokens;      // Tokens used in the input/prompt (accumulated across this
                                           // conversation's API calls + folded-in sub-agent usage; for
                                           // cost/UI only - do NOT use as a context-window occupancy signal)
  std::optional<size_t> completionTokens;  // Tokens generated in the response (accumulated)
  std::optional<size_t> totalTokens;       // Total tokens used (prompt + completion, accumulated)
  // Prompt tokens of the most recent SINGLE API call (set, not accumulated, and never folded with
  // sub-agent usage).  Because the API resends the full prior history each turn, this is the true
  // current context-window occupancy and is what shouldSummarize() must compare against the limit.
  std::optional<size_t> lastCallPromptTokens;
  // Prompt-cache usage, accumulated across the conversation's API calls (subset of promptTokens).
  // nullopt means the provider did not report cache info; a value of 0 means caching was reported
  // but nothing was served from cache.
  std::optional<size_t> cachedTokens;        // Prompt tokens served from cache (cache reads; all providers)
  std::optional<size_t> cacheCreationTokens; // Prompt tokens written to cache (Anthropic cache writes)
  // Provider-reported cost in USD (e.g. OpenRouter), accumulated like promptTokens (API calls +
  // sub-agents); nullopt means the provider did not report cost.
  std::optional<double> cost;

  /** The conversation turns sent to, or recieved from the LLM.

   The first entry is the initial prompt sent to the LLM to start the conversation, with following entries being
   assistant responses, tool calls, and tool results.
   */
  std::vector<std::shared_ptr<LlmInteractionTurn>> responses;

  /** Optional state machine for this conversation (nullptr if agent doesn't use one).

   Each conversation gets its own copy of the state machine, initialized to the agent's
   initial state. This allows the conversation to track its workflow state independently.
   */
  std::shared_ptr<AgentStateMachine> state_machine;

  /** Tracking for non-final-state auto-replies (sub-agents with state machines only).
   Runtime-only; not serialized to XML.
   */
  size_t consecutiveNonFinalAutoReplies = 0;
  size_t totalNonFinalAutoReplies = 0;
  bool requestedNonFinalSummary = false;

  /** Claude's thinking is only valid after exactly what it was given after, and a request with thinking that is not gets
   rejected.  Set once that happened - e.g., the conversation was continued with other settings - to have the provider leave
   out such thinking from then on; see LlmInterface::resendWithoutMismatchedThinking().
   */
  bool dropMismatchedThinking = false;

  /** Function called when the conversation with the LLM has ended.
   For the main agent, this will be to update the GUI.
   For sub-agents, this will be to fill-in the agent summary and send the chat history back to the LLM
   */
  std::function<void(void)> conversation_completion_handler;

  /** Signal emitted when a new response is added to this conversation.
   Emits the newly added response.
   */
  Wt::Signal<std::shared_ptr<LlmInteractionTurn>> responseAdded;

  /** Signal emitted when a sub-agent conversation completes.
   Emits the parent response (containing the sub-agent) and the sub-agent conversation.
   This is emitted on the parent conversation, not the sub-agent conversation.
   */
  Wt::Signal<std::shared_ptr<LlmInteractionTurn>, std::shared_ptr<LlmInteraction>> subAgentFinished;

  /** Signal emitted when this conversation finishes (no more tool calls to process), or is ended
   early by a cancel, timeout, or settings change (after finishTime is set; a compaction conversation
   also emits it when its response arrives, even if the summary was empty).  Can be used by the GUI
   to re-enable input.
   */
  Wt::Signal<> conversationFinished;

  /** Signal emitted when this conversation's tool round is stopped (true) - it waits only on
   sub-agents paused on an error (their request failed, or the user pressed Stop), until the user
   picks Retry or Cancel Agent on one - or put back in flight (false).  See
   LlmInterface::stopIdleRounds().
   */
  Wt::Signal<bool> stoppedChanged;

  /** Signal emitted when #interruption is set while the conversation is shown (see
   LlmInterface::interruptInFlight()), and when it is cleared by the conversation being resumed or
   abandoned (LlmInterface::resumeInterrupted(), LlmInterface::abandonInterrupted()).
   */
  Wt::Signal<> interruptionChanged;

  /** Signal emitted when an API request is sent to the LLM for this conversation.
   Emits the turn the LLM is now responding to (the last InitialRequest, ToolResult, or AutoReply
   turn), or nullptr if the last turn is not one of those (e.g., a retry after a failed tool round).
   */
  Wt::Signal<std::shared_ptr<LlmInteractionTurn>> llmRequestSent;

  /** Factory method to create a new LlmInteraction with an initial message.

   This ensures the InitialRequest turn is properly added to the responses array.

   @param t The conversation type (User or System)
   @param initialMessage The initial message content
   @param a The agent type
   @return A shared_ptr to the newly created LlmInteraction
   */
  static std::shared_ptr<LlmInteraction> createAgent( const Type t, std::string initialMessage, const AgentType a, const LlmConfig * const config );

  static std::shared_ptr<LlmInteraction> createUserInteractionForMainConvo( const std::string &initialMessage );
  static std::shared_ptr<LlmInteraction> createSystemInteractionForMainConvo( const std::string &initialMessage );

  /** Factory method for creating an empty LlmInteraction for deserialization.

   This is used when loading conversations from XML where fields will be populated separately.
   Should only be used by LlmConversationHistory deserialization code.

   @return A shared_ptr to an empty LlmInteraction with default values
   */
  static std::shared_ptr<LlmInteraction> createEmpty();

  /** Create an independent copy of this interaction for read-only use as history context.

   The returned interaction shares the same turn objects (responses) as the original —
   turn content is immutable after creation so this is safe. Signals, handlers, and
   runtime-only tracking fields are not copied; the clone has a fresh conversationId.
   This prevents any new responses appended by LlmInterface from affecting the original.

   @return A shared_ptr to an independent copy suitable for seeding LlmConversationHistory
   */
  std::shared_ptr<LlmInteraction> shallowClone() const;

private:
  LlmInteraction(Type t, AgentType a )
  : type(t), agent_type(a), timestamp(std::chrono::system_clock::now()), conversationId{}
  {
  }

  friend class LlmConversationHistory; // Allow LlmConversationHistory to call createEmpty()
};



/** Manages conversation history for LLM interactions.
 
 This class handles:
 - Storing messages in chronological order
 - Serializing to/from XML for persistence with SpecMeas
 - Context length management (future)
 - Conversation summarization (future)
 */
class LlmConversationHistory {
public:
  /** Construct empty conversation history */
  LlmConversationHistory();

  /** Whether the XML written for a history includes the images a user sent with their messages
   (they are always read, if present).  On by default only for the MCP agent server, so an exported
   analysis resumes with its photos; other builds' files are unchanged.
   */
  static void setSaveUserImages( const bool save );
  static bool saveUserImages();
  
  /** Add a user message - this is a message that the user typed in, and will cause a new `LlmInteraction` to be created, with all the
   LLM responses, and tool-call results being stored in that newly created object.  The newly created object will be added to `m_conversations` and returned.
   
   This function does not send anything to the LLM - it should be called when you send this new message to the LLM.
   
   Note: the returned `LlmInteraction::conversationId` will be a newly generated conversation identifier
   */
  std::shared_ptr<LlmInteraction> addUserMessageToMainConversation( const std::string &message );

  /** Add a user message with optional image content (e.g., from drag-and-drop).
   Same as `addUserMessageToMainConversation(message)`, but also attaches images to the initial request.
   */
  std::shared_ptr<LlmInteraction> addUserMessageToMainConversation( const std::string &message,
                                                                     std::vector<LlmToolCall::ImageContent> images );

  /** Adds an already-created conversation (e.g., of an agent invoked directly, rather than by the
   MainAgent - see `LlmInterface::invokeAgentDirectly`) to the end of the top-level conversations.
   */
  void addTopLevelConversation( std::shared_ptr<LlmInteraction> convo );

  /** Add an assistant response with thinking content as a follow-up to the last message.
   `cutOff` is if a length limit ended the response; see LlmInteractionFinalResponse::cutOff().
   */
  std::shared_ptr<LlmInteractionFinalResponse> addAssistantMessageWithThinking(const std::string &message,
                                       const std::string &thinkingContent,
                                       const std::string &rawContent,
                                       std::shared_ptr<LlmInteraction> conversation,
                                       const bool cutOff = false );
  
  /** Add a system message */
  std::shared_ptr<LlmInteraction> addSystemMessageToMainConversation( const std::string &message );
  
  /** Add tool call requests (potentially multiple) as a follow-up to the last message.

   This creates a single LlmToolRequest containing all the tool calls.
   `callDuration`, if given (the tools have all run already), is set before the turn is announced.
   `content` is what the LLM wrote along with the calls.
   */
  std::shared_ptr<LlmToolRequest> addToolCalls( std::vector<LlmToolCall> &&toolCalls,
                                               const std::string &rawResponseContent,
                     const std::shared_ptr<LlmInteraction> &convo,
                     const std::optional<std::chrono::milliseconds> &callDuration = std::nullopt,
                     const std::string &content = "" );

  /** Add tool call results (potentially multiple) as a follow-up to the last message.

   This creates a single LlmToolResults containing all the results.
   The jsonSentToLlm parameter contains the JSON that was sent back to the LLM.
   */
  std::shared_ptr<LlmToolResults> addToolResults( std::vector<LlmToolCall> &&toolResults,
                       const std::string &jsonSentToLlm,
                       const std::shared_ptr<LlmInteraction> &convo );
  
  /** Add an error message as a follow-up to the last message */
  std::shared_ptr<LlmInteractionError> addErrorMessage( const std::string &errorMessage,
                       const std::string &rawResponseContent,
                       const std::shared_ptr<LlmInteraction> &convo,
                       LlmInteractionError::ErrorType errorType = LlmInteractionError::ErrorType::Unknown );

  /** Add an automatic prompt message to continue the conversation */
  std::shared_ptr<LlmInteractionAutoReply> addAutoReplyMessage( const std::string &promptMessage,
                       const std::shared_ptr<LlmInteraction> &convo );


  /** Add token usage (and provider-reported cost, in USD) to a conversation; accumulates across API calls */
  static void addTokenUsage( std::shared_ptr<LlmInteraction> conversation,
                     std::optional<int> promptTokens,
                     std::optional<int> completionTokens,
                     std::optional<int> totalTokens,
                     std::optional<int> cachedTokens = std::nullopt,
                     std::optional<int> cacheCreationTokens = std::nullopt,
                     std::optional<double> cost = std::nullopt );
  
  /** Find a conversation start by conversation ID */
  std::shared_ptr<LlmInteraction> findConversationByConversationId(const std::string& conversationId);

  /** Get all conversation starts (const) */
  const std::vector<std::shared_ptr<LlmInteraction>>& getConversations() const;

  /** Get all conversation starts (mutable) */
  std::vector<std::shared_ptr<LlmInteraction>>& getConversations();
  
  /** Clear all messages */
  void clear();
  
  /** Check if there are any messages */
  bool isEmpty() const;
  
  /** Get number of messages */
  size_t size() const;
  
  /** Convert messages to OpenAI API format for sending to LLM */
  nlohmann::json toApiFormat() const;
  
  /** Adds the given conversation to the messages array - to send to the LLM.
   @param conv The conversation you want to add to the messages
   @param messages The "messages" array that you will sent to the LLM.  Just be a `json::array()`, or exception will be thrown..
   @param forClaude Whether to include the reasoning of Claude, which only Claude has a use for.
   */
  static void addConversationToLlmApiHistory( const LlmInteraction &conv, nlohmann::json &messages, const bool forClaude = true );
  
  /** If `details` (see ParsedLlmResponse::reasoningDetails) is the content of a reply of the Anthropic API. */
  static bool isAnthropicContent( const nlohmann::json &details );

  /** Removes the thinking of Claude that is sent back to it, from whichever API; its text, if any, is still displayed.
   @returns if there was any.
   */
  static bool removeClaudeThinking( const std::vector<std::shared_ptr<LlmInteraction>> &conversations );

  /** Serialize to XML for saving with SpecMeas */
  void toXml(rapidxml::xml_node<char>* parent, rapidxml::xml_document<char>* doc) const;
  
  /** Load from XML when loading SpecMeas */
  void fromXml(const rapidxml::xml_node<char>* node);
  
  /** Static function to serialize conversations to XML.

   @param include_raw_content Whether to include each turn's raw JSON (the requests sent to, and
          responses from, the LLM API - each request repeating the system prompt and conversation so
          far); used only by the assistant's raw-JSON view, not to continue a conversation.
   @param include_user_images Whether to include the images the user sent; see `setSaveUserImages(...)`.
   */
  static void toXml(const std::vector<std::shared_ptr<LlmInteraction>>& conversations,
                    rapidxml::xml_node<char>* parent, rapidxml::xml_document<char>* doc,
                    const bool include_raw_content = true,
                    const bool include_user_images = saveUserImages());

  /** Static function to deserialize conversations from XML */
  static void fromXml(const rapidxml::xml_node<char>* node,
                      std::vector<std::shared_ptr<LlmInteraction>>& conversations);

  /** Formats `t` in local time using `strftime` format codes, ex. "%Y-%m-%dT%H:%M:%S%z". */
  static std::string formatLocalTime( const std::chrono::system_clock::time_point &t, const char *format );

  /** Returns the file name used for a conversation log, ex. "20261008T1232_a1B2c3_llm_log.xml".

   @param start Time the conversation started; formatted in local time to minute precision.
   @param uniqueId Short string to distinguish conversations started in the same minute.
   */
  static std::string logFileName( const std::chrono::system_clock::time_point &start,
                                  const std::string &uniqueId );

  /** Writes the full history as a stand-alone XML file, replacing any existing file at `path`.

   The root element is `<LlmConversationLog version="0">`, with `rootAttribs` added as attributes,
   containing the same `<LlmHistory>` element that toXml() produces (so fromXml() can read it).
   The file is written to a temporary file first and then renamed into place, so a failure mid-write
   does not leave a truncated log.

   @param include_raw_content Whether to include each turn's raw request/response JSON; see toXml().
          Each request repeats the whole conversation so far, so leaving it out keeps logs of long
          conversations from growing quadratically.

   Throws std::exception on failure.
   */
  void writeLogFile( const std::string &path,
                     const std::vector<std::pair<std::string,std::string>> &rootAttribs,
                     const bool include_raw_content = true ) const;

  /** Build the messages array for a MainAgent conversation, including all prior
   history and the system prompt.

   @param convo The current conversation being sent to the LLM
   @param systemPrompt The system prompt to prepend
   @return JSON array of messages ready for the API request
   */
  nlohmann::json buildMessagesForMainAgent(
    const std::shared_ptr<LlmInteraction> &convo,
    const std::string &systemPrompt ) const;

  /** Check if summarization should be triggered based on token counts.

   Uses actual promptTokens from the most recent completed conversation as
   the primary signal. Falls back to character-count estimation (~4 chars/token)
   if token data is unavailable.

   @param contextLengthLimit The model's context window size in tokens.
          If zero, summarization is disabled.
   @return true if context usage exceeds 85% of the limit
   */
  bool shouldSummarize( const size_t contextLengthLimit ) const;

  /** The number of most recent exchanges that are, by default, not summarized. */
  static constexpr size_t sm_keepRecentCount = 5;

  /** Build a prompt asking the LLM to summarize older conversation exchanges.

   @param keepRecentCount Number of recent exchanges to keep fully intact
   @return The summarization prompt text, or empty string if nothing to summarize
   */
  std::string buildSummarizationPrompt( const size_t keepRecentCount = sm_keepRecentCount ) const;

  /** Apply an LLM-generated summary, replacing older conversations.

   Replaces conversations [0..N-keepRecentCount) with a single summary
   LlmInteraction containing a ConversationSummary turn. If a previous
   summary exists at index 0, it is incorporated into the new summary.

   Also removes Claude's thinking from the exchanges that are kept, as it is
   not valid after the summary, and adds to the summary the workflow state of
   summarized conversations that did not get to a final state.

   @param summaryText The LLM-generated summary text
   @param keepRecentCount Number of recent exchanges that were kept intact
   */
  void applySummary( const std::string &summaryText, const size_t keepRecentCount = sm_keepRecentCount );

  /** Check if the first conversation is a summary placeholder. */
  bool hasSummary() const;

  /** Estimate total token count from all conversations using character lengths.
   Uses ~4 chars per token heuristic as a fallback when actual token counts
   are unavailable.
   */
  size_t estimateTokenCount() const;

  /** Peak checkpoints across all conversations.
   Allows LLM agents to snapshot and restore peak state across multiple conversation turns.
   Runtime-only; not serialized to XML.
   */
  std::vector<PeakCheckpoint> m_peak_checkpoints;

  /** Energy calibration checkpoints across all conversations.
   Allows LLM agents to snapshot and restore energy calibration state.
   Runtime-only; not serialized to XML.
   */
  std::vector<EnergyCalCheckpoint> m_energy_cal_checkpoints;

private:
  std::vector<std::shared_ptr<LlmInteraction>> m_conversations;
  
  /** Convert conversation start type to string for XML */
  static std::string conversationTypeToString(LlmInteraction::Type type);
  
  /** Convert string to conversation start type from XML */
  static LlmInteraction::Type stringToConversationType(const std::string& str);
  
  /** Convert response type to string for XML */
  static std::string responseTypeToString(LlmInteractionTurn::Type type);

  /** Convert string to response type from XML */
  static LlmInteractionTurn::Type stringToResponseType(const std::string& str);

  /** Convert tool call status to string for XML */
  static std::string callStatusToString(LlmToolCall::CallStatus status);

  /** Convert string to tool call status from XML */
  static LlmToolCall::CallStatus stringToCallStatus(const std::string& str);
};

#endif // LLM_CONVERSATION_HISTORY_H
