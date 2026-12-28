#ifndef LLM_TOOL_REGISTRY_H
#define LLM_TOOL_REGISTRY_H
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
#include <atomic>
#include <string>
#include <memory>
#include <vector>
#include <cstdint>
#include <variant>
#include <optional>

// Forward declarations
class InterSpec;
class DetectorPeakResponse;
class LlmConfig;
struct LlmInteraction;
class LlmConversationHistory;

#include "InterSpec/LlmConfig.h"  // For AgentType enum
#include "InterSpec/LlmConversationHistory.h"  // For LlmToolCall::ImageContent
#include "external_libs/SpecUtils/3rdparty/nlohmann/json.hpp"

static_assert( USE_LLM_INTERFACE, "You should not include this library unless USE_LLM_INTERFACE is enabled" );

namespace LlmTools {

/** Shared tool definition for the LLM tool registry.

 This is separate from the MCP Tool struct to allow for InterSpec* parameter.
 */
struct SharedTool {
    std::string name;
    std::string description;  // Default description (agent surface), rendered for the active model
    std::string mcpDescription;  // Default description rendered for the MCP surface (see LlmPromptTemplate)
    nlohmann::json parameters_schema;  // Its "description"s rendered for the agent surface
    nlohmann::json mcpParametersSchema;  // ... and for the MCP surface; null if not built (then use parameters_schema)
    // The executor takes parameters, InterSpec instance, optionally the current LlmInteraction conversation,
    // and optionally the LlmConversationHistory (for data that persists across conversations, like peak checkpoints)
    std::function<nlohmann::json(const nlohmann::json&, InterSpec*, std::shared_ptr<LlmInteraction>, LlmConversationHistory*)> executor;

    // Callback for async tool results: JSON for success, string for error message.
    using AsyncCallback = std::function<void( std::variant<nlohmann::json, std::string> )>;

    // Callback for streaming progress updates (called 0+ times before the completion callback).
    using AsyncProgressFn = std::function<void( const nlohmann::json& )>;

    /** Set by the consumer of an async call when it gives up on the call - its deadline passed, or the
     turn was cancelled - after which no result it gives is used; never null.  A tool should then stop
     its work, and must not change the session: the consumer sets the flag on the session's thread, so
     a tool that checks it on that thread, just before making its changes, can not change the session
     after the model was told the call failed.  It still calls its AsyncCallback, as always.  See
     `stopsWhenCancelled`.
     */
    using CancelFlag = std::shared_ptr<std::atomic_bool>;

    // Optional async executor for tools that are too slow for the GUI thread.
    // When set, the tool runs its expensive work in a background thread and calls
    // the AsyncCallback exactly once on the GUI thread with either a result JSON or error string.
    // (A tool whose pending call outlives the session's state may answer it, with an error, from a
    //  server thread as that state is destroyed - `drf_generate_mc_response` does - so a callback
    //  must be safe to call from one.)
    // When asyncExecutor is set, `executor` is ignored.
    std::function<void(const nlohmann::json&, InterSpec*,
        std::shared_ptr<LlmInteraction>, LlmConversationHistory*,
        AsyncCallback, CancelFlag)> asyncExecutor;

    // Optional streaming async executor: like asyncExecutor but also receives a progress callback
    // that can be called multiple times with intermediate results before the final completion.
    // When set, preferred over asyncExecutor for SSE-capable clients.
    std::function<void(const nlohmann::json&, InterSpec*,
        std::shared_ptr<LlmInteraction>, LlmConversationHistory*,
        AsyncCallback, AsyncProgressFn, CancelFlag)> asyncStreamingExecutor;

    /** How long the consumer should wait for asyncExecutor's callback before giving up and reporting a
     tool error, in milliseconds; 0 means use `sm_default_async_timeout_ms`.  Set a short value for
     tools whose work is a browser round-trip rather than computation, so a lost round-trip is
     recovered from quickly.  Resolve via `effective_async_timeout_ms()` rather than reading directly.
     */
    int asyncTimeoutMs = 0;

    /** True if, once its CancelFlag is set, the tool stops its work and leaves the session unchanged; the
     error reported at the deadline then says so, rather than warning the call may still take effect.
     */
    bool stopsWhenCancelled = false;

    /** True if the tool only works with a browser attached to the session (e.g., it captures a chart
     drawn by the browser); such tools are not offered by a server with no browser (stdio MCP).
     */
    bool requiresBrowser = false;

    /** True if the tool's result is an image (see the `_image` result convention); such tools are
     not offered to an agent whose model can not take images.
     */
    bool returnsImage = false;

    bool isAsync() const { return static_cast<bool>( asyncExecutor ) || static_cast<bool>( asyncStreamingExecutor ); }
    bool isStreaming() const { return static_cast<bool>( asyncStreamingExecutor ); }

    // Agent-specific configurations
    std::vector<AgentType> availableForAgents;  // List of agent types that can use this tool (empty = all agents)
    std::map<AgentType, std::string> roleDescriptions;  // Role-specific descriptions (AgentType -> description)
};


/** A count rate (or its uncertainty) for tool-result JSON: at least two significant figures, plus any
 further digits that take no extra characters - e.g., 0.0027, 3.1, 909, 1234, 1.2e-05.  Rates of 10 or
 more are given as integers; non-finite values become null.
 */
InterSpec_API nlohmann::json compact_rate( const double value );


/** Throws if `obj` has a field that is not one of `allowed` - so a misspelled name is said to be,
 rather than its value quietly not used.  `what` says what `obj` is ("drf_fit", "a source", ...).
 Names starting with an underscore are a client's own, and are let be, as are fields that are null. */
void check_fields( const nlohmann::json &obj, const std::vector<const char *> &allowed, const std::string &what );


/** Parses JSON written by an LLM, an MCP client, or in a file, like `nlohmann::json::parse(...)` does, but also refuses any with
 arrays or objects nested more than 100 deep: a `json` is copied, and written, by recursion, so a few kB of "[[[[..." would
 otherwise overflow the stack.

 If not valid, throws a `nlohmann::json::parse_error`, or if `allow_exceptions` is false, returns a discarded value.
 */
nlohmann::json parse_json( const std::string &text, const bool allow_exceptions = true );


/** If a field has a value: LLMs sometimes give null, or an empty string, for fields they do not use. */
bool is_given( const nlohmann::json &parent, const std::string &name );

/** Returns a field that is an array of objects; empty if not given.
 Some LLMs give a single object, or a string holding the JSON, instead of an array.
 */
nlohmann::json get_object_array( const nlohmann::json &parent, const std::string &name );

/** Returns the value of a (trimmed) string that is entirely a number, like "5", "1.2E3", or "1,460"; empty if it is anything else.
 A comma may only separate thousands (see PhysicalUnits::removeThousandsCommas), whatever the language of the user. */
std::optional<double> plain_number( const std::string &str );

/** Returns the value of a number that some LLMs give as text; empty if the text has anything else in it, so that "661,7" is not
 quietly taken as 661.  Only the units that numbers for the tools are in (keV, g/cm2, and seconds) may follow it, or MeV, which is
 converted to keV.
 */
std::optional<double> number_from_text( const std::string &text );

/** Returns the value, in PhysicalUnits, of a distance, thickness, or other length, that is text with units (e.g., "100 cm", "3 ft").
 Zero is the same in all units, so needs none.  Throws, with `name` being what it is the value of, if it is a number without units, which
 could be in cm as well as in mm, or if it is anything else, or negative.
 */
double parse_length( const nlohmann::json &value, const std::string &name );

/** Returns a length field, see #parse_length; empty if not given. */
std::optional<double> get_length( const nlohmann::json &parent, const std::string &name );

/** Returns a value that is true or false, which some LLMs give as text, or as 1 or 0, see #LlmConfig::boolFromText.
 Throws, with `name` being what it is the value of, if it is anything else.
 */
bool parse_boolean( const nlohmann::json &value, const std::string &name );

/** Returns a field that is true or false, see #parse_boolean, or `default_value` if it is not given. */
bool get_bool( const nlohmann::json &parent, const std::string &name, const bool default_value );

/** Changes text in `value` that can only mean one of the values its schema lists (as "enum", or as "const" in a "oneOf") to that value, as
 LLMs may give it in another case, with spaces around it, or with "_", "-", and spaces in place of each other.  Anything else is left as it
 is, as a tool may know more values than the ones listed, and has its own error for those it does not.
 */
void use_listed_values( nlohmann::json &value, const nlohmann::json &schema );


/** `val` rounded to `n` significant figures, as a double that serializes to JSON without spurious
 trailing digits (e.g., "1.66", not "1.6600000000000001"); zero stays zero.
 */
InterSpec_API double round_to_sig_figs( const double val, const int n );

/** `val` rounded to `n` decimal places; serializes cleanly, like `round_to_sig_figs(...)`. */
InterSpec_API double round_to_decimal_places( const double val, const int n );


/** Runs a `run_javascript` call where there is no browser sandbox; the stdio MCP server sets one,
 using QuickJS.  Called in the session, and must call `callback` exactly once, in the session.
 */
using JavaScriptRunner = std::function<void( const nlohmann::json &params, SharedTool::AsyncCallback callback )>;

InterSpec_API void setJavaScriptRunner( JavaScriptRunner runner );


/** Deadline applied to an async tool call whose `SharedTool::asyncTimeoutMs` is 0.

 Generous enough for a slow peak fit, but well under LlmInterface::sm_watchdog_timeout_ms.  A stuck
 async tool is reported as a tool error at its deadline - and the conversation continues - whatever
 the deadline: LlmInterface's watchdog does not fail the turn while an async call is inside its
 deadline.
 */
constexpr int sm_default_async_timeout_ms = 300000;  // 5 minutes

/** The deadline a consumer should apply when waiting on `tool`s async callback: the tools own
 `asyncTimeoutMs`, or `sm_default_async_timeout_ms` when it does not set one.

 Every consumer of `asyncExecutor` (LlmInterface's deferred-round sweep, the MCP resource) resolves
 its deadline through here, so there is one timeout policy rather than one per transport.
 */
int effective_async_timeout_ms( const SharedTool &tool );

/** The error message reported when an async tool blew its deadline.

 Steers the model rather than just stating the failure: a bare "abandoned" reads as transient and
 invites an immediate retry of a tool that is not responding.  Unless the tool was `stopped` (its
 CancelFlag was set, and it is `SharedTool::stopsWhenCancelled`), also warns about the divergence this
 creates - we stopped waiting, but a mutating tool may still land and leave the model believing state
 it can see.
 */
std::string async_timeout_error_message( const std::string &toolName, const int timeoutMs, const bool stopped );

/** Resolves a file path given by a client (an MCP client, or the LLM) for a tool to read.

 When InterSpec runs as an MCP agent server, the path must be relative to the calling session's
 directory (e.g., "input/spectrum.n42"), and is resolved inside it (see
 `McpSessionManager::resolveSessionPath`); otherwise the path is returned unchanged.
 Must be called from the session's thread.

 @throws std::runtime_error, with a generic message, if the path is not allowed.
 */
std::string resolve_client_file_path( const std::string &path );

/** Decodes the `base64Data` parameter of an MCP tool.

 Accepts the standard and the URL-safe alphabet, with or without the `=` padding, line breaks and
 spaces, and a "data:<type>;base64," prefix.

 @throws std::runtime_error if `text` is not base64, or has no data.  (Wt::Utils::base64Decode()
         instead skips what it does not know, which corrupts everything after it.)
 */
std::string decode_base64_param( const std::string &text );

/** Reads the `images` parameter of an MCP prompt: an array of `{path | base64Data, mimeType,
 caption}`, where `path` is resolved with `resolve_client_file_path`.  Images must be PNG, JPEG, GIF,
 or WebP (checked from their content), and at most `max_bytes` each.

 @throws std::runtime_error describing the first problem found.
 */
std::vector<LlmToolCall::ImageContent> images_from_mcp_param( const nlohmann::json &images,
                                                             const uint64_t max_bytes );


/** Central registry for LLM tools that can be shared between LlmInterface and LlmMcpResource.
 
 We could implement a singleton pattern to manage tool registration and lookup, but currently arent to
 avoid any potential threading issues, or constraints as we implement further.
 */
class ToolRegistry {
public:
  ToolRegistry( const LlmConfig &config );
  ~ToolRegistry() = default;
  
  /** Register a new tool with the registry.
   @param tool The tool to register. If a tool with the same name exists, it will be replaced.
   */
  void registerTool(const SharedTool& tool);
  
  /** Register all default tools provided by InterSpec. */
  void registerDefaultTools( const LlmConfig &config );
  
  /** Get all registered tools.
   @return A map of tool name to SharedTool struct.
   */
  const std::map<std::string, SharedTool>& getTools() const;

  /** Get tools available for a specific agent.
   @param agentType The type of the agent
   @return Map of tool name to (non-owning) pointer into the registry's tools, filtered for the agent.
           The pointers stay valid for the lifetime of this ToolRegistry (tools are not mutated after
           construction).  Returns pointers rather than copies to avoid duplicating the heavy SharedTool
           structs (schema + executors) on this per-request path.
   */
  std::map<std::string, const SharedTool*> getToolsForAgent( AgentType agentType ) const;

  /** Get tools suitable for the MCP server.
   Excludes agent invocation tools (invoke_*), KnowledgeBase tools,
   and agent-only tools (those with non-empty availableForAgents).
   @return Map of tool name to (non-owning) pointer into the registry's tools, filtered for MCP.
   */
  std::map<std::string, const SharedTool*> getToolsForMcp() const;

  /** Get the description for a tool for a specific agent role.
   @param toolName The name of the tool
   @param agentType The type of the agent/role
   @return The role-specific description if available, otherwise the default description
   */
  std::string getDescriptionForAgent( const std::string &toolName, AgentType agentType ) const;
  
  /** Get a specific tool by name.
   @param name The name of the tool to look up.
   @return Pointer to the tool if found, nullptr otherwise.
   */
  const SharedTool* getTool(const std::string& name) const;
  
  /** For an error message, when an LLM calls a tool that does not exist: "  Did you mean 'x', or 'y'?".
   @param conversation If not null, only the tools of its agent are suggested.
   */
  std::string similarToolNames( const std::string &toolName,
                                const std::shared_ptr<LlmInteraction> &conversation ) const;

  /** Execute a tool by name with the given parameters and InterSpec context.
   @param toolName The name of the tool to execute.
   @param parameters JSON parameters for the tool.
   @param interspec The InterSpec instance to execute the tool against.
   @return JSON result from the tool execution.
   @throws std::runtime_error if tool not found or execution fails.
   */
  nlohmann::json executeTool(const std::string& toolName,
                           const nlohmann::json& parameters,
                           InterSpec* interspec,
                           std::shared_ptr<LlmInteraction> conversation = nullptr,
                           LlmConversationHistory* history = nullptr) const;
  
  /** Clear all registered tools (mainly for testing). */
  void clearTools();
  
private:
  ToolRegistry() = delete;
  
  // Prevent copying
  ToolRegistry(const ToolRegistry&) = delete;
  ToolRegistry& operator=(const ToolRegistry&) = delete;
  
  std::map<std::string, SharedTool> m_tools;

  /** Whether the LLM supports images. When false, image-producing tools (e.g., get_spectrum_image)
   are excluded from agent tool lists, but remain available for MCP clients. */
  bool m_supportsImages;

  /** Factory function to create a SharedTool with executor based on tool name.
   *  Returns a tool with only the name and executor set - description and schema
   *  will be populated from the ToolConfig.
   */
  static SharedTool createToolWithExecutor( const std::string &toolName );

  // Helper functions for default tools
  //  The conventions that seem useful are:
  //  - If there is an error, throw an exception and the LLM executor will take care of catching and sending a response
  //  - Use "source", and not "nuclide" everywhere - to be consistent and inclusive of flourescent x-rays and reactions,
  //    unless it really is a nuclide-only thing, like decay chain.
  static nlohmann::json executePeakDetection(const nlohmann::json& params, InterSpec* interspec);
  static nlohmann::json executeGetPeaks(const nlohmann::json& params, InterSpec* interspec);
  static nlohmann::json executeGetSpectrumInfo(const nlohmann::json& params, InterSpec* interspec);
  static nlohmann::json executePeakFit(const nlohmann::json& params, InterSpec* interspec);
  static nlohmann::json executeGetUserPeaks(const nlohmann::json& params, InterSpec* interspec);
  static nlohmann::json executeGetIdentifiedSources(const nlohmann::json& params, InterSpec* interspec);
  static nlohmann::json executeGetUnidentifiedDetectedPeaks(const nlohmann::json& params, InterSpec* interspec);
  static nlohmann::json executeGetCharacteristicGammasForSource( const nlohmann::json& params );
  static nlohmann::json executeGetNuclidesWithCharacteristicsInEnergyRange( const nlohmann::json& params, InterSpec* interspec );
  static nlohmann::json executeGetSourcesWithGammasNearEnergy( const nlohmann::json& params, InterSpec* interspec );
  static nlohmann::json executeGetLoadedSpectra(const nlohmann::json& params, InterSpec* interspec);
// To keep the tool-calling surface small (which helps smaller LLMs pick correctly), the
// "primary_gammas_for_source" tool is merged into "source_photons" (as its prominent_energies_keV
// field), and the "sources_with_primary_gammas_in_energy_range"/"sources_with_primary_gammas_near_energy"
// pair is merged into the single "sources_with_gammas_near_energy" tool.  Set this to 0 (and swap the
// commented-out tool definitions in llm_tools_config.xml) to restore the original separate tools.
#define CONSOLIDATED_GAMMA_LINE_TOOLS 1

// Similarly, the "get_detected_peaks", "get_analysis_peaks", and "get_unidentified_peaks" tools are
// merged into the single "get_peaks" tool (with a 'filter' parameter).  Set this to 0 (and swap the
// commented-out tool definitions in llm_tools_config.xml) to restore the original separate tools.
#define CONSOLIDATED_PEAK_READOUT_TOOLS 1
// I read that you should minimize the number of tool calls - so this next define makes it so the
// "analyst_notes_for_source" and "sources_associated_with_source" tool calls will not be defined, but rather this info
// is included with the "source_info" tool call
#define INCLUDE_NOTES_AND_ASSOCIATED_SRCS_WITH_SRC_INFO 1
  static nlohmann::json executeGetAssociatedSources(const nlohmann::json& params );
  static nlohmann::json executeGetSourceAnalystNotes(const nlohmann::json& params );
  static nlohmann::json executeGetSourceInfo(const nlohmann::json& params, InterSpec* interspec );
  static nlohmann::json executeGetNuclideDecayChain(const nlohmann::json& params );
  static nlohmann::json executeGetAutomatedRiidId(const nlohmann::json& params, InterSpec* interspec);
  static nlohmann::json executeFitPeaksForNuclide(const nlohmann::json& params, InterSpec* interspec);
  static nlohmann::json executeGetCountsInEnergyRange(const nlohmann::json& params, InterSpec* interspec);
  static nlohmann::json executeGetExpectedFwhm(const nlohmann::json& params, InterSpec* interspec);
  static nlohmann::json executeCurrieMdaCalc(const nlohmann::json& params, InterSpec* interspec);
  static nlohmann::json executeCalculateDose(const nlohmann::json& params, InterSpec* interspec);
  static nlohmann::json executeGetMaterials(InterSpec* interspec);
  static nlohmann::json executeGetMaterialInfo(const nlohmann::json& params, InterSpec* interspec);
  static nlohmann::json executeGetAttenuationOfShielding(nlohmann::json params, InterSpec* interspec);
  static nlohmann::json executeGetSourcePhotons(const nlohmann::json& params);

  static nlohmann::json executeAvailableDetectors(const nlohmann::json& params, InterSpec* interspec);
  static nlohmann::json executeLoadDetectorEfficiency(const nlohmann::json& params, InterSpec* interspec);
  static nlohmann::json executeGetDetectorInfo(const nlohmann::json& params, InterSpec* interspec);
  static nlohmann::json executePhotopeakDetectionCalc(nlohmann::json params, InterSpec* interspec);
  static nlohmann::json executeSearchSourcesByEnergy(nlohmann::json params, InterSpec* interspec);
  static nlohmann::json executeEditAnalysisPeak(const nlohmann::json& params, InterSpec* interspec);
  static nlohmann::json executeComptonPeakCheck(const nlohmann::json& params, InterSpec* interspec);
  static nlohmann::json executeEscapePeakCheck(const nlohmann::json& params, InterSpec* interspec);
  static nlohmann::json executeSumPeakCheck(const nlohmann::json& params, InterSpec* interspec);
  static nlohmann::json executeBetaContinuumCheck(const nlohmann::json& params, InterSpec* interspec);

  // Workflow State Tool (for agents with state machines)
  static nlohmann::json executeSetWorkflowState(const nlohmann::json& params, InterSpec* interspec);

  // Peak checkpoint tools
  static nlohmann::json executeCreatePeakCheckpoint(const nlohmann::json& params, InterSpec* interspec, LlmConversationHistory* history);
  static nlohmann::json executeRestorePeaksToCheckpoint(const nlohmann::json& params, InterSpec* interspec, LlmConversationHistory* history);

  // Energy calibration tools
  static nlohmann::json executeFitEnergyCalibration(const nlohmann::json& params, InterSpec* interspec);
  static nlohmann::json executeSaveEnergyCalCheckpoint(const nlohmann::json& params, InterSpec* interspec, LlmConversationHistory* history);
  static nlohmann::json executeRestoreEnergyCalCheckpoint(const nlohmann::json& params, InterSpec* interspec, LlmConversationHistory* history);

  // Decay calculator tool
  static nlohmann::json executeDecayCalculator(const nlohmann::json& params);

  // Spectrum file loading (MCP-only)
  static nlohmann::json executeLoadSpectrumFile(const nlohmann::json& params, InterSpec* interspec);

  // Spectrum image capture
  static void executeGetSpectrumImageAsync(const nlohmann::json& params, InterSpec* interspec,
      std::shared_ptr<LlmInteraction>, LlmConversationHistory*,
      SharedTool::AsyncCallback callback);

  // Time-history tools
  static nlohmann::json executeGetTimeHistoryCountRates(const nlohmann::json& params, InterSpec* interspec);
  static nlohmann::json executeSetDisplayedTimeRanges(const nlohmann::json& params, InterSpec* interspec);
  static nlohmann::json executeGetDisplayedTimeRanges(const nlohmann::json& params, InterSpec* interspec);
  static void executeGetTimeChartImageAsync(const nlohmann::json& params, InterSpec* interspec,
      std::shared_ptr<LlmInteraction>, LlmConversationHistory*,
      SharedTool::AsyncCallback callback);

public:
  /** Builds a JSON summary of a loaded DetectorPeakResponse, shared by load and info tools. */
  static nlohmann::json buildDrfInfoJson( const std::shared_ptr<DetectorPeakResponse> &drf );

  /** Helper function to find and load a detector by identifier.
   @param identifier The detector identifier (name, path, or URI)
   @param detectorName Optional specific detector name for multi-detector files
   @param sourceHint Source hint for where to search
   @param interspec InterSpec instance (may be null for some sources)
   @param loadedFrom Output parameter indicating where detector was loaded from
   @param notes If not null, messages about the parts of a file, or URI, that could not be used are added to this
   @returns Shared pointer to loaded detector, or nullptr if not found.  Throws if the identifier is a file
            with several detectors, and detectorName is not one of them; the message has their names.
   */
  static std::shared_ptr<DetectorPeakResponse> findDetectorByIdentifier(
    const std::string& identifier,
    const std::string& detectorName,
    const std::string& sourceHint,
    InterSpec* interspec,
    std::string& loadedFrom,
    std::vector<std::string> *notes = nullptr
  );

};

} // namespace LlmTools

#endif // LLM_TOOL_REGISTRY_H
