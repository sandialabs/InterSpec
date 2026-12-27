#ifndef LLM_CONFIG_H
#define LLM_CONFIG_H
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
#include <memory>
#include <vector>
#include <variant>
#include <optional>

#include <nlohmann/json.hpp>

// Forward declarations
namespace rapidxml
{
  template<class Ch> class xml_node;
}//namespace rapidxml

static_assert( USE_LLM_INTERFACE, "You should not include this library unless USE_LLM_INTERFACE is enabled" );

/** Agent types for LLM sub-agents */
enum class AgentType : int
{
  MainAgent,
  NuclideId,
  ActivityFit,
  Isotopics,
  KnowledgeBase,   // Answers domain-knowledge questions from curated `llm_knowledge` skills
  EnergyCalibration,
  SpectrumTimeHistory,
  InSitu,          // Specialized agent for in-situ gamma spectrometry surface/soil contamination analysis
  McpServer  // Pseudo-agent for MCP-only tool filtering; not a real agent
};//enum class AgentType

/** Convert AgentType to string name */
std::string agentTypeToString( AgentType type );

/** Convert string name to AgentType (throws if invalid) */
AgentType stringToAgentType( const std::string &name );

/** The real agents (not the McpServer pseudo-agent), each defined in a "llm_agent_<name>.xml" file. */
const std::vector<AgentType> &definedAgentTypes();

/** Configuration settings for LLM interface and MCP server.

 This class handles loading and saving LLM configuration from XML files.
 It follows the InterSpec pattern of looking first in writableDataDirectory()
 then falling back to staticDataDirectory().
 */
/** Optional state machine for guiding agent workflows.

 State machines are completely optional - agents without one continue to work normally.
 For agents with state machines, they provide:
 - Structured workflow guidance
 - Validation of state transitions (soft enforcement - warns but doesn't block)
 - Dynamic prompt injection with state-specific guidance
 */
class AgentStateMachine
{
public:
  /** Definition of a single state in the workflow */
  struct StateDefinition
  {
    std::string name;                           // State name (e.g., "ANALYZE_REQUEST")
    std::string description;                    // Human-readable description
    std::vector<std::string> allowed_transitions; // States this can transition to
    std::vector<std::string> suggested_tools;    // Tools typically used in this state
    std::string prompt_guidance;                // Guidance text for the agent
    std::string ephemeral_message_txt;          // Optional per-state ephemeral message text
    bool is_final = false;                      // True if this is a terminal state
    int declaration_order = 0;                  // Order the state was declared in XML (for display in workflow order)
  };//struct StateDefinition

private:
  std::string m_initial_state;                      // Starting state name
  std::string m_current_state;                      // Current state in this conversation
  std::map<std::string, StateDefinition> m_states;  // All state definitions
  std::string m_last_rejected_target;               // Last disallowed transition target attempted
  int m_rejected_attempts = 0;                      // Consecutive attempts at m_last_rejected_target

public:
  AgentStateMachine();

  /** Create a copy of this state machine with its own independent state.

   The copy shares the same state definitions but has its own current state tracker.
   */
  std::shared_ptr<AgentStateMachine> copy() const;

  // Load from XML <StateMachine> node
  void fromXml( const rapidxml::xml_node<char> *state_machine_node );

  // State queries
  const std::string& getCurrentState() const { return m_current_state; }
  const std::string& getInitialState() const { return m_initial_state; }
  const StateDefinition& getStateDefinition( const std::string &state_name ) const;
  bool hasState( const std::string &state_name ) const;
  bool isFinalState( const std::string &state_name ) const;

  /** Access all state definitions (state name -> definition); used for config validation. */
  const std::map<std::string, StateDefinition>& allStates() const { return m_states; }

  // Transition validation
  bool canTransitionTo( const std::string &new_state ) const;

  // State updates
  void transitionTo( const std::string &new_state );
  void reset();

  /** Record an attempt to make a disallowed transition to `target`, and return how many times in a
   row this same disallowed `target` has now been attempted (starting at 1).  Used to firmly enforce
   the state machine while still letting the model through after a few repeated attempts.  Reset by a
   successful transitionTo(). */
  int noteRejectedTransitionAttempt( const std::string &target );

  // Guidance
  std::string getPromptGuidanceForCurrentState() const;
  std::vector<std::string> getAllowedTransitions() const;
  std::string getEphemeralMessageTxtForCurrentState() const;

  /** Generate a compact summary of all states and transitions for LLM context.

   Produces a markdown-formatted overview of the full state machine graph,
   auto-generated from the XML definitions so it stays in sync automatically.
   */
  std::string getFullStateMapSummary() const;
};//class AgentStateMachine


class LlmConfig
{
  static const int sm_xmlSerializationVersion = 0;

public:
  /** Reads text that is true or false, however it is written: true/false, yes/no, y/n, t/f, on/off, 1/0, or enabled/disabled, in any
   case, and with spaces or quotes around it.  Returns empty if it is anything else.  For settings, and the arguments LLMs give tools.
   */
  static std::optional<bool> boolFromText( std::string text );


  /** Configuration for a specific agent (MainAgent, NuclideId, ActivityFit, etc.) */
  struct AgentConfig
  {
    static const int sm_xmlSerializationVersion = 0;

    AgentType type;           // Agent type enum
    std::string name;         // Agent name string (e.g., "MainAgent", "NuclideId")
    std::string description;  // Description of what this agent does (used for tool invocation description)
    std::string systemPrompt; // System prompt for this agent
    std::vector<AgentType> availableForAgents; // List of agent types that can invoke this agent (empty = all agents can invoke)
    std::shared_ptr<AgentStateMachine> state_machine; // Optional state machine for workflow guidance (nullptr if not used)
    bool requiresForeground = false; // If true, invoking this agent is refused (no LLM call) when no foreground is loaded
  };//struct AgentConfig

  /** Configuration for a tool with role-specific descriptions */
  struct ToolConfig
  {
    static const int sm_xmlSerializationVersion = 0;

    std::string name;                              // Tool name
    std::string defaultDescription;                 // Default description for all agents
    std::map<AgentType, std::string> roleDescriptions; // Role-specific descriptions (AgentType -> description)
    std::vector<AgentType> availableForAgents;     // List of agent types that can use this tool (empty = all)
    nlohmann::json parametersSchema;               // JSON schema for tool parameters (validated at parse time)
  };//struct ToolConfig

  /** LLM API settings - this is for the "LLM Assistant" tool. */
  struct LlmApi
  {
    static const int sm_xmlSerializationVersion = 1;

    /** Reasoning effort level for OpenAI-style reasoning models */
    enum class ReasoningEffort
    {
      low,
      medium,
      high
    };//enum class ReasoningEffort

    /** The capability tier of a model, which the instruction text (system prompts, tool descriptions,
     state-machine guidance) can be tailored to: smaller models generally do better with explicit,
     step-by-step instructions, while more capable models do better with goals and decision rules.

     Purely an input to the Inja instruction-template rendering (see LlmPromptTemplate); it is never
     sent on the wire.  Exposed to templates as `model.tier` ("small"/"medium"/"frontier").  `Auto`
     uses the tier llm_model_presets.xml gives the model (see `LlmModelPresets::tierFor`), else Medium.
     */
    enum class ModelTier
    {
      Auto,
      Small,
      Medium,
      Frontier
    };//enum class ModelTier

    /** Map a `modelTier` attribute string ("auto", "small", "medium", "frontier"; case-insensitive) to a
     ModelTier; returns an empty optional if not recognized. */
    static std::optional<ModelTier> parseModelTier( std::string str );

    /** The canonical attribute string for a ModelTier (returns a static literal). */
    static const char *modelTierToString( ModelTier tier );

    /** The wire-format / protocol an API provider speaks.

     - OpenAiChat: the legacy OpenAI Chat Completions API (`/v1/chat/completions`), and the many
       OpenAI-compatible providers (OpenRouter, Google OpenAI-compat, Ask Sage, local servers, ...).
     - OpenAiResponses: the newer OpenAI Responses API (`/v1/responses`).
     - Anthropic: the native Anthropic Messages API (`/v1/messages`).
     */
    enum class ApiFormat
    {
      OpenAiChat,
      OpenAiResponses,
      Anthropic
    };//enum class ApiFormat

    /** Map an `apiFormat` attribute string to an ApiFormat; throws std::runtime_error if unknown. */
    static ApiFormat parseApiFormat( const std::string &str );

    /** The canonical attribute string for an ApiFormat (returns a static literal). */
    static const char *apiFormatToString( ApiFormat fmt );

    /** Best-effort detection of the wire format from an endpoint URL, used when a provider does
     not explicitly specify `apiFormat`.  Contains "api.anthropic.com" or path ends with
     "/messages" -> Anthropic; ends with "/responses" -> OpenAiResponses; otherwise OpenAiChat.
     */
    static ApiFormat detectApiFormat( const std::string &endpoint );


    /** Which HTTP transport carries a provider's API calls.

     Requests normally go out through the browser's `fetch()`, which gives us the system trust
     store, proxy configuration, PAC/WPAD and often SSO for free.  That only works for providers
     returning permissive CORS headers though - Ask Sage, for one, does not - so a provider can
     be pinned to the native C++ client instead.

     Which providers need it is expressed here as data rather than as a hostname list compiled
     into C++, exactly as `apiFormat` is.
     */
    enum class HttpBackend
    {
      Auto,     ///< Defer: use the per-provider setting, else Browser.
      Browser,  ///< The browser's fetch(); the default, and the better client where it works.
      Native    ///< The platform HTTP stack; requires a USE_NATIVE_HTTP_CLIENT build.
    };//enum class HttpBackend

    /** Map a `httpBackend` attribute string to a HttpBackend; throws std::runtime_error if
     unknown.  Accepts "auto", "browser" and "native". */
    static HttpBackend parseHttpBackend( const std::string &str );

    /** The canonical attribute string for a HttpBackend (returns a static literal). */
    static const char *httpBackendToString( HttpBackend backend );

    /** Parse a `reasoning` attribute value: true or false (see #boolFromText), or an effort level
     "low"/"medium"/"high" (case-insensitive).  Returns an empty optional if not recognized.
     */
    static std::optional<std::variant<bool,ReasoningEffort>> parseReasoning( std::string str );

    /** Per-model configuration within an ApiProvider. */
    struct ModelInfo
    {
      std::string name;           // e.g., "gpt-5-mini"

      /** Whether this model supports image/vision input.
       When true, the `get_spectrum_image` tool will be available to LLM agents, and image content
       will be included in tool results sent to the LLM API.
       When false, the tool is hidden from agents (but still available via MCP for external clients).
       */
      bool supportsImages = false;

      /** Reasoning configuration for LLM requests.
       Can be either:
       - bool: If true, adds `reasoning: {enabled: true}` to requests (OpenRouter style)
       - ReasoningEffort: Adds `reasoning_effort: "low"|"medium"|"high"` to requests (OpenAI o1/o3 style)
       Default is false (no reasoning).
       */
      std::variant<bool, ReasoningEffort> reasoning = false;

      /** The number of reasoning tokens to use.
       For OpenAI models, it corresponds to the `"max_completion_tokens"` field; for other models
       its the `"max_tokens"` in the JSON sent to the LLM.
       A value of 0 means use the API default.
       */
      int maxTokens = 0;

      /** Maximum context window size for this model.  A value of 0 means use the API default. */
      int contextLengthLimit = 0;

      /** Optional model temperature; valid range 0.0-2.0.  Unset means use the API default. */
      std::optional<double> temperature;

      /** When true and a state machine is active in a non-final state, sets
       `tool_choice: "required"` in the API request to force the model to make
       a tool call.  Default is false (uses `tool_choice: "auto"`).
       */
      bool requireToolInStateMachine = false;

      /** The capability tier the instruction text is tailored to; Auto (the default) uses the tier from
       llm_model_presets.xml.  Only affects instruction-template rendering (LlmPromptTemplate).
       */
      ModelTier modelTier = ModelTier::Auto;
    };//struct ModelInfo

    /** A single API provider (endpoint + token) with one or more models. */
    struct ApiProvider
    {
      std::string apiEndpoint;  // e.g., "https://api.openai.com/v1/chat/completions"
      std::string bearerToken;

      /** The wire-format this provider speaks.  An empty optional means "auto-detect from the
       endpoint URL" (see `detectApiFormat`), which keeps existing configs (that predate this
       attribute) working as OpenAiChat.  Parsed from the optional `apiFormat` attribute on the
       `<ApiProvider>` XML element.  (Added as a purely additive, default-preserving field, so the
       `LlmApi` serialization version was intentionally NOT bumped.)
       */
      std::optional<ApiFormat> apiFormat;

      /** Which transport this provider's calls go out on.  Empty means "inherit the
       `<HttpBackend>` setting on `LlmApi`".  Parsed from an optional `httpBackend` attribute on
       the `<ApiProvider>` element; purely additive, so the `LlmApi` version was not bumped. */
      std::optional<HttpBackend> httpBackend;

      /** Optional short text shown above the assistant's input field while this provider is active
       (e.g., an organization's usage notice); empty means no banner.  Read from an optional
       `<Banner>` child element of `<ApiProvider>`; purely additive, so the `LlmApi` version was
       not bumped. */
      std::string banner;

      std::vector<ModelInfo> models;
      size_t activeModelIndex = 0;  // Index of the active model; resolved at parse time

      /** Index of the model that grades LLM benchmark answers (`judge="true"` on a `<Model>`); when
       unset, the model under test grades its own answers.  Only meaningful for the active provider,
       since the judge uses the same endpoint and token as the model it grades.
       */
      std::optional<size_t> judgeModelIndex;
    };//struct ApiProvider

    bool enabled = false;

    /** A HTTP enpoint to post questions to, to do deeper research.
     At the moment, this is a seperate service that is not distributed, so it likely will not be of use to anyone besides the primary InterSpec developer.

     This field will be a value like: "http://localhost:8000/query", which if you fill it out, will cause the
     KnowledgeBase sub-agent to have access to the `query_rag_endpoint` tool-call, and post a message
     formatted like:
     ```
     {"query": "what is the primary use of Ba133?", "model": "openai/gpt-oss-120b", "corpora": ["example_corpra"]}
     ```

     If you leave this field blank, the KnowledgeBase sub-agent is still available if any skills are found, but without
     the remote endpoint query tool-call.
     */
    std::string rag_url;

    /** Model identifier sent as the `model` field of the RAG endpoint POST body.

     This names a model the *remote* research service understands (e.g., "openai/gpt-oss-120b"); it is
     unrelated to the provider/model InterSpec itself talks to.  Empty means use the built-in default.
     Only used when `rag_url` is non-empty.
     */
    std::string rag_model;

    /** Corpora for the RAG service to search, sent as the `corpora` array.

     The remote service validates these against a fixed list of corpus names, and has renamed its corpus
     before, so this is configurable to survive a rename without needing a rebuild.  Empty means use the
     built-in default.  Only used when `rag_url` is non-empty.
     */
    std::vector<std::string> rag_corpora;

    /** System prompt used for context compaction (summarization of older conversation history).

     If empty, a default prompt is used.  This prompt is sent as the system message when the LLM
     is asked to summarize older conversation history to manage context length.
     */
    std::string compactionSystemPrompt;

    /** Optional debug logging file path or stream name.

     If empty, no debug logging will be done.
     If "stdout" or "stderr", debug messages will be logged to standard streams.
     Otherwise, treated as a file path where debug logs will be written.

     Debug logging includes detailed information about LLM interactions, state transitions,
     tool calls, and internal processing steps useful for development and troubleshooting.
     */
    std::string debug_file;

    /** Default transport for providers that do not set their own `httpBackend`.

     Empty (or `Auto`) means browser `fetch()`, which is the proven path and stays the default.
     Setting this to `Native` or `Browser` forces every provider one way, which is what the
     "force" options in the settings UI are for when diagnosing a network problem.
     */
    std::optional<HttpBackend> httpBackend;

    /** Explicit proxy for native-transport requests, e.g. "http://proxy.corp:8080".

     Empty means use the system proxy configuration, which is nearly always right - the system
     settings are what a managed machine configures, including PAC/WPAD.  This exists for the
     cases where that discovery does not work.
     */
    std::string httpProxyUrl;

    /** A PEM bundle (file or directory) to trust in addition to the system certificate store.

     For a TLS-inspecting proxy whose root certificate has not been installed machine-wide.
     Ignored by backends that validate against the OS store (Windows).
     */
    std::string httpCaBundlePath;

    /** Accept any server certificate on native-transport requests.

     A last-resort escape hatch that disables the protection TLS exists to provide; the settings
     UI warns prominently before it can be turned on.
     */
    bool httpDisableCertCheck = false;

    /** Write each assistant conversation to `<writable data dir>/llm_logs/` as XML.

     The file is rewritten at the end of every turn; a new file is started whenever the
     conversation is cleared.  Absent from the config file means false.
     */
    bool logConversations = false;

    std::vector<ApiProvider> providers;
    size_t activeProviderIndex = 0;  // Index of the active provider; resolved at parse time

    /** True if the assistant is enabled, and the active provider has an endpoint set.
     Safe to call when there are no providers (e.g., when the user has not yet created a config).
     */
    bool isConfigured() const
    {
      return enabled && (activeProviderIndex < providers.size()) && !apiEndpoint().empty();
    }

    // Convenience accessors for the active provider and model
    const ApiProvider &activeProvider() const { return providers.at( activeProviderIndex ); }
    const ModelInfo &activeModel() const { return activeProvider().models.at( activeProvider().activeModelIndex ); }

    const std::string &apiEndpoint() const { return activeProvider().apiEndpoint; }
    const std::string &bearerToken() const { return activeProvider().bearerToken; }
    const std::string &model() const { return activeModel().name; }

    /** Makes the model named `name` the active provider's active model, adding it to the provider
     (with settings from the `LlmModelPresets`, where it has a preset for it) if it is not listed.
     Used to grade with a different model, or to try a model for a single run, without needing it
     in llm_config.xml.
     @returns The index of the model in the active provider's `models`.
     @throws std::runtime_error if `name` is empty, or there is no active provider.
     */
    size_t selectModel( const std::string &name );
    bool supportsImages() const { return activeModel().supportsImages; }
    const std::variant<bool, ReasoningEffort> &reasoning() const { return activeModel().reasoning; }
    int maxTokens() const { return activeModel().maxTokens; }
    int contextLengthLimit() const { return activeModel().contextLengthLimit; }
    std::optional<double> temperature() const { return activeModel().temperature; }
    bool requireToolInStateMachine() const { return activeModel().requireToolInStateMachine; }

    /** The resolved wire-format for the active provider: the explicitly-configured `apiFormat`,
     or, if unset, auto-detected from the active provider's endpoint URL.
     */
    ApiFormat apiFormat() const
    {
      const ApiProvider &p = activeProvider();
      return p.apiFormat.value_or( detectApiFormat( p.apiEndpoint ) );
    }

    /** The resolved transport for the active provider: its own `httpBackend` if set, else the
     `LlmApi`-level default, else `Browser`.

     Never returns `Auto` - it resolves it.  Note this is the *configured* answer; whether a
     native backend is actually compiled in and usable is a separate question the caller still
     has to ask (see `NativeHttp::available()`).
     */
    HttpBackend httpTransport() const
    {
      const ApiProvider &p = activeProvider();
      if( p.httpBackend.has_value() && (p.httpBackend.value() != HttpBackend::Auto) )
        return p.httpBackend.value();

      if( httpBackend.has_value() && (httpBackend.value() != HttpBackend::Auto) )
        return httpBackend.value();

      return HttpBackend::Browser;
    }
  };//struct LlmApi


  /** MCP server settings */
  struct McpServer
  {
    static const int sm_xmlSerializationVersion = 1;
    static const std::string sm_invalid_bearer_token;

    bool enabled = false;

#if( MCP_ENABLE_AUTH )
    /** The bearer token that requestors must supply.

     `sm_invalid_bearer_token` is a canary, in principle it should never be set to this value if `enabled` is true,
     but just to be sure,  then you should refuse to create a server if set to this value.
     */
    std::string bearerToken = McpServer::sm_invalid_bearer_token;
#endif

    /** When true (and an LLM provider is configured), expose the `assistant_submit_prompt` MCP tool
     that lets an MCP client submit text into the assistant GUI as if the user typed it.
     Intermediate results (tool calls, sub-agent responses) are streamed as SSE progress events.
     */
    bool allowAssistantPrompt = false;

    /** When true (and an LLM provider is configured), expose the `invoke_agent` MCP tool that lets
     an MCP client directly invoke a specialized agent (NuclideId, ActivityFit, etc.) with a prompt.
     */
    bool allowAgentInvocation = false;

    /** Settings used only by the multi-session MCP HTTP server (target/mcp_http; see
     `McpSessionManager`).  Read from the optional
     `<AgentServer>` child of `<McpServer>`; absent elements keep these defaults.
     */
    struct AgentServer
    {
      size_t maxSessions = 8;
      int sessionIdleTimeoutSeconds = 1800;   ///< Zero for no limit.
      int sessionMaxLifetimeSeconds = 14400;  ///< Zero for no limit.

      /** Root that holds one `<YYYY-MM-DD>_<session>/{input,output,logs}` directory per session. */
      std::string exchangeDirectory = "/exchange";

      /** If false, a session's directory is deleted when the session ends. */
      bool keepSessionFiles = false;

      uint64_t maxUploadBytes = 256ull * 1024 * 1024;
      uint64_t maxSessionBytes = 1024ull * 1024 * 1024;
      uint64_t maxImageBytes = 5ull * 1024 * 1024;

      /** Base of the upload/download URLs handed to clients (e.g., "https://host/interspec");
       if empty, they are built from the request's Host header.
       */
      std::string publicBaseUrl;

      /** Chromium/Chrome executable that hosts the sessions; if empty, a list of usual locations
       is searched.
       */
      std::string browserPath;
    };//struct AgentServer

    /** Present only if the config file has an `<AgentServer>` element (so saving a desktop config
     never adds one).
     */
    std::optional<AgentServer> agentServer;
  };//struct McpServer

public:
  LlmApi llmApi;
  McpServer mcpServer;

  std::vector<AgentConfig> agents;  // Agent-specific configurations
  std::vector<ToolConfig> tools;    // Tool configurations with role-specific descriptions

  /** True if any value in the loaded `llm_config.xml` came from an `env(...)` reference; such a
   config must not be saved back, as that would write the (secret) values into the file.
   */
  bool usesEnvReferences = false;

  /** Set the directory that is searched before the writable and static data directories for the
   LLM config files (see `configFilePath()`), and the `llm_knowledge/` directory.
   Intended for deployments that mount their configuration (`--llm-config-dir`).  Empty to unset.
   */
  static void setConfigDirectory( const std::string &dir );

  /** The directory set by `setConfigDirectory()`, or empty if none. */
  static std::string configDirectory();

  /** Resolves an `env(NAME)` or `env(NAME,default)` reference.

   Only a value that is entirely such a reference (ignoring surrounding whitespace) is resolved; any
   other value is returned unchanged, with `wasReference` set false.  NAME must start with
   "INTERSPEC_" (so a shared config file can not read unrelated secrets from the environment).
   Whitespace around the value of the variable (e.g., a newline at its end) is not part of the result.

   @throws std::runtime_error if the reference names a disallowed variable, or the variable is unset
           and no default is given.
   */
  static std::string resolveEnvReference( const std::string &value, bool &wasReference );

  /** Reads a number of tokens: an integer, or a number of thousands ("128k") or millions ("1M", or "1.5 M"), in either case.

   Commas that separate thousands have to be removed first, as whether they may be there depends on where the text is from.

   @returns std::nullopt if the text is anything else, is not a whole number of tokens (e.g., "1.2345k"), or does not fit in an int.
   */
  static std::optional<int> tokenCountFromText( const std::string &text );

  /** Returns the path to use for an LLM-related config/data file: the copy in `configDirectory()`
   if one is set and has the file, else the copy in InterSpec::writableDataDirectory() if one
   exists there (for builds that have one), otherwise the path in InterSpec::staticDataDirectory()
   (which may or may not exist).
   */
  static std::string configFilePath( const std::string &filename );

  /** Load configuration from XML files with fallback logic.

   Tries to load from:
   0. LlmConfig::configDirectory() + "/" + {filename}, if a config directory is set
   1. InterSpec::writableDataDirectory() + "/" + {filename}
   2. InterSpec::staticDataDirectory() + "/" + {filename}

   When InterSpec runs as an MCP agent server, `llm_config.xml` must be in the config directory (no
   fallback), and the native HTTP backend is forced, so API keys never reach a browser.  The stdio
   MCP server also forces the native backend, and always has the MCP server enabled.

   Config files loaded:
   - "llm_config.xml" - API and MCP server settings.  This file is not distributed with InterSpec; it
     is written to the writable data directory by the "LLM Provider Settings" window.  If it does not
     exist, a default config is returned, with the LLM assistant and MCP server both disabled (and no
     providers), so the assistant will prompt the user to configure a provider.
   - "llm_tools_config.xml" - Tool definitions
   - "llm_agent_{AgentName}.xml" - Per-agent configuration files (e.g., llm_agent_NuclideId.xml)

   Each agent is loaded from its own file, allowing users to override individual agents
   by placing a modified copy in the writable data directory.

   If a config file exists, but is invalid, throws exception.

   @return LlmConfig instance with loaded settings.
   */
  static std::shared_ptr<LlmConfig> load();
  
  /** Load LLM API and MCP server configuration from XML file.

   Values that are entirely an `env(...)` reference are resolved first (see `resolveEnvReference`).

   @param llmConfigPath Path to the llm_config.xml file
   @param usesEnvReferences If non-null, set to whether any `env(...)` reference was resolved.
   @return pair of LlmApi and McpServer settings loaded from XML
   @throws std::runtime_error if file cannot be parsed
   */
  static std::pair<LlmApi, McpServer> loadApiAndMcpConfigs( const std::string &llmConfigPath,
                                                            bool *usesEnvReferences = nullptr );
  
  /** Serialize a configuration to an XML string.

   Produces exactly the bytes `saveToFile` writes, including documentation comments describing each
   field (so a GUI "preview" matches the saved file).  Only `llmApi` and `mcpServer` are serialized;
   `agents` and `tools` live in their own files and are not written here.

   @param config The configuration to serialize.
   @return The XML document as a UTF-8 string.
   */
  static std::string toXmlString( const LlmConfig &config );

  /** Save configuration to a specific XML file.

   @param config The configuration to save
   @param filename Path where to save the XML configuration file
   @return true if save was successful, false otherwise

   Suggest saving to InterSpec::writableDataDirectory() + "/llm_config.xml".
   */
  static bool saveToFile( const LlmConfig &config, const std::string &filename );

  /** Load agent configurations from a specific XML file.

   @param agentsConfigPath Path to the llm_agents.xml file
   @return vector of AgentConfig instances loaded from XML
   @throws std::runtime_error if file cannot be parsed or doesn't exist
   */
  static std::vector<AgentConfig> loadAgentsFromFile( const std::string &agentsConfigPath );

  /** The files to read an agent's definition from, most preferred first (later ones are fallbacks):
   the copy in `configDirectory()`, else the file the user library picks (the user's choice, else the
   user's own over a package's over InterSpec's), else as `configFilePath()` finds it.
   Only the agent of this type is taken from the file.
   */
  static std::vector<std::string> agentFiles( const AgentType type );

  /** Load tool configurations from a specific XML file.

   @param toolsConfigPath Path to the llm_tools_config.xml file
   @return vector of ToolConfig instances loaded from XML
   @throws std::runtime_error if file cannot be parsed or doesn't exist
   */
  static std::vector<ToolConfig> loadToolConfigsFromFile( const std::string &toolsConfigPath );
};

#endif // LLM_CONFIG_H
