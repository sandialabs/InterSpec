#ifndef LlmToolGui_h
#define LlmToolGui_h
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

#if( USE_LLM_INTERFACE )

#include <set>
#include <map>
#include <deque>
#include <chrono>
#include <string>
#include <vector>
#include <memory>
#include <variant>
#include <functional>

#include <Wt/WSignal.h>
#include <Wt/WJavaScript.h>
#include <Wt/WContainerWidget.h>
#include <Wt/Core/observing_ptr.hpp>

#include "SpecUtils/SpecFile.h"

#include "external_libs/SpecUtils/3rdparty/nlohmann/json.hpp"

#include "InterSpec/LlmConfig.h"
#include "InterSpec/LlmConversationHistory.h"

//Forward declarations
class SpecMeas;
class InterSpec;
class LlmInterface;
class LlmConfigWindow;
class LlmBenchmarkRunner;
class LlmJsSandboxBridge;
struct BenchmarkRunOptions;
class LlmInteractionDisplay;
class LlmConversationHistory;
struct LlmInteraction;
class LlmInteractionTurn;

namespace Wt
{
  class WText;
  class WMenuItem;
  class WTextArea;
  class WPushButton;
  class WVBoxLayout;
}

/** Widget for interacting with Large Language Models.
 * 
 * This widget provides a chat-like interface for users to interact with LLMs.
 * It displays conversation history in a scrollable text area and provides
 * an input field for new messages.
 */
class LlmToolGui : public Wt::WContainerWidget
{
public:
  /** Constructor.
   * @param viewer The InterSpec instance this tool belongs to
   * @param parent The parent widget (optional)
   */
  LlmToolGui(InterSpec *viewer);
  ~LlmToolGui();
  
  /** Returns if the currently loaded LLM config (from the user's `llm_config.xml`, which is written by the
   "LLM Provider Settings" window) has the `LlmApi` enabled, with an endpoint set for the active provider.
   */
  static bool llmToolIsConfigured();
  
  LlmInterface *llmInterface();

  /** Notes that the user is closing this tool - as opposed to it going away with the session - so a
   conversation it cuts off mid-work is offered for resuming when the tool is next shown, rather than
   resumed on its own; see resumeInterruptedConversation().  Call just before the tool is deleted.
   */
  void noteClosedByUser();

  /** If the newest conversation was cut off mid-work (see LlmInteraction::interruption) less than
   #sm_autoResumeWindow ago, and not by the user (closing the tool, or showing another spectrum), continues
   it; otherwise it is left for the user to Resume, or Dismiss, from its display.  For when the tool is
   (re)created.
   */
  void resumeInterruptedConversation();

  /** How recently a conversation must have been cut off, other than by the user, for
   resumeInterruptedConversation() to continue it without asking.
   */
  static constexpr std::chrono::seconds sm_autoResumeWindow{ 120 };

  /** Open the LLM provider settings window seeded from an on-disk `llm_config.xml` the user opened
   or dragged onto the app (import mode).  On Accept the file is written to the writable data
   directory (warning first if one already exists), then applied to the session like a normal save.
   If a settings window is already open, it is replaced. */
  void openConfigWindowToImport( const std::string &configFilePath );

  /** Focus the input text field */
  void focusInput();

  /** Re-fits any full-screen phone window this tool has open (i.e., the provider settings window)
   to the screen; called when a phone is rotated.  See AuxWindow::refitPhoneFullScreen().
   */
  void refitPhoneWindows();

  /** Phones only: tells the tool where it is being shown.

   When in a full-screen window, `header` is that windows header bar (otherwise empty on the right),
   and the tool puts its "dock" button (see InterSpec::setLlmToolDocked) and its conversation menu
   icon there, rather than having the menu icon at the left of the input bar.  When docked - in the tools tab strip in portrait, or the side panel in
   landscape - `header` is null, and the tool instead shows an "expand to full-screen" button.
   */
  void setPhoneWindowHeader( Wt::WContainerWidget *header );

  /** Desktop: where to put the conversation menu icon other than its usual spot at the left of the
   input bar - i.e., the header of the side panel (see LlmSidePanel::menuIconSlot()); null to bring
   it back.  `host` must outlive our use of it, or be reset (to null) before it goes away.
   */
  void setMenuIconHost( Wt::WContainerWidget *host );

  /** Clear the conversation history display */
  void clearHistory();

  /** Handle successful response received from LLM interface */
  void handleConversationFinished();

  /** Handle error response received from LLM interface */
  void handleResponseError();
  
  /** Get the current conversation history for saving to SpecMeas */
  std::shared_ptr<std::vector<std::shared_ptr<LlmInteraction>>> getConversationHistory() const;

  /** Set the conversation history from SpecMeas */
  void setConversationHistory(const std::shared_ptr<std::vector<std::shared_ptr<LlmInteraction>>>& history);
  
  /** Clear the current conversation history */
  void clearConversationHistory();

  /** Submit a message as if the user typed it - as when the user presses Enter.
   Used by LlmBenchmarkRunner to drive automated evaluation, and to submit the MCP tools' prompts.
   @returns false if the message could not be sent (e.g., the assistant is not configured, a request
            is already pending, or the request could not be built), in which case no response signal
            will follow; during a benchmark, no error dialog is shown either.
   */
  bool submitMessageAsUser( const std::string &message );

  /** Callback used by the MCP `assistant_submit_prompt` tool: invoked exactly once, on the session
   event loop, with either a result JSON (final assistant text + compact tool-call trace) or an
   error string. */
  using McpPromptCallback = std::function<void( std::variant<nlohmann::json, std::string> )>;

  /** Progress callback for streaming intermediate results to the MCP client.
   Called 0 or more times before the completion callback fires. */
  using McpProgressCallback = std::function<void( const nlohmann::json& )>;

  /** Queue a prompt to be submitted into the conversation as if the user typed it, then invoke
   `callback` once the resulting turn (including all tool calls / sub-agents) finishes.
   Prompts are drained FIFO; only one runs at a time and never while a turn is already in progress.
   Resolves `callback` immediately with an error while a benchmark is running or the assistant is
   not configured.  Safe to call from the session event loop (e.g. an MCP async tool's Stage A,
   under the session UpdateLock).
   If `progressCallback` is provided, it will be called with intermediate results as the assistant
   works (tool calls, tool results, sub-agent responses).
   `images` are sent with the prompt (refused if the model does not accept images); `id`, if not
   empty, identifies the prompt to `cancelMcpPrompt`.
   */
  void queuePromptForMcp( const std::string &prompt, McpPromptCallback callback,
                          McpProgressCallback progressCallback = {},
                          std::vector<LlmToolCall::ImageContent> images = {},
                          const std::string &id = {} );

  /** Cancels the MCP prompt queued with `id`: dropped if it has not started, or its turn cancelled
   if it is running; its callback then reports the cancellation.  Returns false if no such prompt
   is queued or running.
   */
  bool cancelMcpPrompt( const std::string &id );

  /** True if an assistant turn is running, or MCP prompts are queued. */
  bool isTurnInProgress() const;

  /** Directly invoke a specialized agent (e.g. NuclideId, ActivityFit) with a task (and optional
   context), without the MainAgent (see `LlmInterface::invokeAgentDirectly`); queued like
   `queuePromptForMcp` prompts.  Streams intermediate results via `progressCallback`, and resolves
   `callback` with the agent's own final response when it finishes.
   */
  void invokeAgentForMcp( AgentType agentType, const std::string &prompt, const std::string &context,
                          McpPromptCallback callback, McpProgressCallback progressCallback,
                          const std::string &id = {} );

  /** Disconnect the spectrum-changed handler (used by LlmBenchmarkRunner during SpectrumSequence). */
  void disconnectSpectrumChangedForBenchmark();

  /** Reconnect the spectrum-changed handler after a benchmark SpectrumSequence. */
  void reconnectSpectrumChangedForBenchmark();

  /** Stage an image to be sent with the next user message.
   Called from UploadedImgDisplay when user clicks "Send to LLM assistant".
   Shows a thumbnail preview near the input area.

   `displayName` labels the thumbnail in the GUI only.  `caption`, if non-empty, is additionally
   sent to the LLM as a text block immediately before the image, so a prompt can refer to
   several images unambiguously - used by LlmBenchmarkRunner for image questions.
   */
  void stageImage( const std::string &base64Data, const std::string &mimeType,
                   const std::string &displayName, int widthPx, int heightPx,
                   const std::string &caption = {} );

  /** Returns true if the LLM model supports images and the GUI is available. */
  bool canAcceptImages() const;

  /** Remove all staged images and hide the preview strip.
   Public so LlmBenchmarkRunner can guarantee a question's message carries exactly its own
   images, even if a previous attempt errored out before sendMessage() drained them.
   */
  void clearStagedImages();

  /** Start running the benchmark in `xmlPath`, without any dialogs of our own (the runner may still
   show some, unless `options.interactive` is false).
   @param finished Called (in this session) when the run ends - finished, cancelled, or could not
          start - with the runner, from which the results can be read.
   @returns false, without calling `finished`, if a benchmark is already running, or the assistant
            is not configured.
   */
  bool startBenchmark( const std::string &xmlPath, const BenchmarkRunOptions &options,
                       std::function<void(const LlmBenchmarkRunner &)> finished = nullptr );

  /** Cancel the running benchmark (if any), and its in-flight LLM request. */
  void cancelBenchmark();

  /** Returns true if a benchmark is currently running. */
  bool isBenchmarkRunning() const;

  /** Returns true if the LLM conversation should be preserved during a foreground spectrum change.
   Only true during benchmark SpectrumSequence steps where the conversation must survive mid-sequence
   spectrum loads.  For normal problem transitions, this returns false so the conversation is cleared.
   */
  bool shouldPreserveConversation() const;

  /** Returns the sandboxed-JavaScript bridge used by the `run_javascript` tool, or
   nullptr if it could not be constructed.  Owned by this widget. */
  LlmJsSandboxBridge *jsSandboxBridge();

protected:
  /** Handle user pressing Enter in the input field */
  void handleInputSubmit();

  /** Handle user clicking the send button */
  void handleSendButton();

  /** Process the user's input message; returns false if it could not be sent. */
  bool sendMessage(const std::string& message);

  /** Handle retry request from error display */
  //void handleRetry( std::shared_ptr<LlmInteraction> interaction );

  /** Export entire conversation as JSON */
  void exportConversationJson();

  /** Show confirmation dialog and clear conversation */
  void handleClearConversation();

  /** Re-read LLM config from disk, clear GUI, and create a new LlmInterface */
  void handleResetLlmConfig();

  /** Manually trigger context compaction (summarization of older conversation history) */
  void handleCompactConversation();

  /** If conversation logging is enabled in the LLM config, (re)writes the whole current conversation
   to `<writable data dir>/llm_logs/`.  Called at the end of each turn; never throws or shows a dialog.
   */
  void writeConversationLog();

  /** Shows or hides the details only of use when developing the assistant: the "LlmDebugOnly"
   elements of the conversation (via the "LlmHideDebug" class on us), and the developer items of the
   conversation menu.  Called when the "LlmShowDebugOptions" preference changes; phones never show
   them.
   */
  void setShowDebugOptions( const bool show );

  /** The "LlmShowDebugOptions" preference; false if it can't be read, or on phones. */
  bool showDebugOptionsPref() const;
  


private:
  InterSpec *m_viewer;              ///< The InterSpec instance
  std::shared_ptr<LlmInterface> m_llmInterface;  ///< The LLM interface for sending messages

  /** The single swappable content container (child of this widget's outer layout).
   Holds either the configured chat UI or the "not configured" panel; recreated when the
   configured/unconfigured state changes. */
  Wt::WContainerWidget *m_root;

  /** The open provider-settings window (nullptr if none), so it can be cleaned up. */
  /** At most one of these exists at a time: created with AuxWindow::make() (owned by wApp) and
   torn down with AuxWindow::deleteAuxWindow(); the observing_ptr auto-clears when it goes. */
  Wt::Core::observing_ptr<LlmConfigWindow> m_configWindow;

  Wt::WContainerWidget *m_conversationContainer;  ///< Container holding LlmInteractionDisplay widgets

  /** Getting-started panel shown inside m_conversationContainer when the conversation is empty;
   nullptr when hidden.  Managed only via showWelcomeMessage()/updateWelcomeMessage()/
   clearConversationDisplays() so the pointer can never dangle after a container ->clear(). */
  Wt::WContainerWidget *m_welcomeMessage = nullptr;

  Wt::WTextArea *m_inputEdit;             ///< Auto-growing input field for user messages
  Wt::WPushButton *m_sendButton;          ///< Icon button to submit (arrow) / cancel (stop) messages
  /** Menu icon for conversation-level actions; owns the menu.  An observing_ptr, as it may live in
   a header we don't own (see m_menuIconHost and m_phoneHeaderTools).
   */
  Wt::Core::observing_ptr<Wt::WPushButton> m_menuIcon;

  /** Where m_menuIcon normally lives: the input bar (at its left). */
  Wt::WContainerWidget *m_menuIconHome;

  /** Desktop: the side panel header slot m_menuIcon is in instead; see setMenuIconHost(). */
  Wt::Core::observing_ptr<Wt::WContainerWidget> m_menuIconHost;

  /** The "Show to Right of Spectrum" menu item; hidden while we are in the side panel. */
  Wt::Core::observing_ptr<Wt::WMenuItem> m_sideDockItem;

  /** Menu items only shown with debug options on; see setShowDebugOptions(). */
  std::vector<Wt::Core::observing_ptr<Wt::WMenuItem>> m_debugMenuItems;

  /** Phones only: the dock button and conversation menu icon, placed in the header bar of the
   full-screen window holding us (so owned by that header); see setPhoneWindowHeader().
   */
  Wt::Core::observing_ptr<Wt::WContainerWidget> m_phoneHeaderTools;

  /** Creates m_menuIcon, at the left of `inputRow` (its home), and its menu. */
  void createMenuIcon( Wt::WContainerWidget *inputRow );

  /** Moves m_menuIcon to where it should be: m_phoneHeaderTools, if we have it, else m_menuIconHost,
   if we have it, else m_menuIconHome.
   */
  void placeMenuIcon();

  /** Deletes m_menuIcon if it lives in m_phoneHeaderTools or m_menuIconHost (i.e., not under m_root). */
  void removeForeignMenuIcon();

  /** Adds a phone "expand to full-screen" button to `parent`; only visible while docked (CSS). */
  void addPhoneExpandButton( Wt::WContainerWidget *parent );
  Wt::WVBoxLayout *m_layout;              ///< Main layout manager

  bool m_isRequestPending;                 ///< Whether a request is currently pending

  /** Set by noteClosedByUser(); see LlmInteraction::Interruption::Cause::AssistantClosed. */
  bool m_closedByUser;

  /** Full path of the log file for the current conversation; empty until first written, and reset
   whenever the conversation is cleared or replaced, so the next write starts a new file. */
  std::string m_logFilePath;

  /** Set after the first log-write failure, so we dont spam stderr every turn. */
  bool m_logWriteFailed;

  /** Stored connection for spectrum change signal, so it can be disconnected/reconnected. */
  Wt::Signals::connection m_spectrumChangedConnection;

  /** Benchmark runner (created on demand, nullable). */
  /** Owns the benchmark runner so it is destroyed with this tool.

   It holds a raw back-pointer to us and stays connected to InterSpec::displayedSpectrumChanged()
   (a signal that outlives this tool), so leaking it would leave those slots firing into freed
   memory once the "LLM Assistant" tab is closed.
   */
  std::unique_ptr<LlmBenchmarkRunner> m_benchmarkRunner;

  /** Hidden child container that bridges to the sandboxed JS iframe used
   by the `run_javascript` LLM tool.  May be null if construction failed. */
  LlmJsSandboxBridge *m_jsSandboxBridge;

  /** A staged image waiting to be sent with the next user message. */
  struct StagedImage
  {
    std::string base64Data;
    std::string mimeType;
    std::string displayName;  ///< GUI thumbnail label only; never sent to the LLM
    std::string caption;      ///< Sent to the LLM before the image, when non-empty
    int widthPx = 0;
    int heightPx = 0;
  };//struct StagedImage

  std::vector<StagedImage> m_stagedImages;

  /** Container for thumbnail previews of staged images, shown above the input field. */
  Wt::WContainerWidget *m_imagePreviewContainer;

  /** The active provider's optional banner text (llm_config.xml `<Banner>`), shown above the input
   field; hidden when the provider has none. */
  Wt::WText *m_inputBanner;

  /** Emitted from client-side JS when the user pastes an image into the focused input.
   Carries (base64Data, mimeType, widthPx, heightPx); connected to stage the pasted image. */
  Wt::JSignal<std::string, std::string, int, int> m_pasteImageSignal;

  /** Remove a staged image by index and update the preview strip. */
  void removeStagedImage( size_t index );

  /** Stage an image pasted from the clipboard (connected to m_pasteImageSignal). */
  void handlePastedImage( const std::string &base64Data, const std::string &mimeType,
                          int widthPx, int heightPx );

  /** Wire the client-side behavior on the input text area: auto-grow, Enter-to-submit,
   submit-button enable/disable, and clipboard-image paste. */
  void setupInputJavaScript();

  /** Enable the submit button iff there is input text or a staged image (client-side + server-side).
   No-op while a request is pending (the button then acts as an always-enabled Stop). */
  void updateSendButtonEnabled();

  /** Reset the input text area back to its minimal one-row height (called after submit). */
  void resetInputHeight();

  /** Initialize the configured chat UI (conversation, input, menu) into m_root. */
  void initializeUI();

  /** Build the full chat UI (creates the LlmInterface, hooks signals, calls initializeUI). */
  void buildConfiguredUi( const std::shared_ptr<const LlmConfig> &config );

  /** Build the "not configured" panel (message + a button to open the settings window).  If the
   configuration could not be read, `config_error` is why, and is shown instead of the usual message.
   */
  void buildUnconfiguredUi( const std::string &config_error = std::string() );

  /** Build the getting-started panel into m_conversationContainer and store m_welcomeMessage.
   No-op if it already exists or the container is gone. */
  void showWelcomeMessage();

  /** Reconcile welcome visibility: shown iff there are zero interaction displays.  Inert when
   unconfigured (m_conversationContainer == nullptr). Call after any change to the displays. */
  void updateWelcomeMessage();

  /** The single choke point for emptying m_conversationContainer: clears it and nulls
   m_welcomeMessage (which ->clear() just freed) so it can't dangle. */
  void clearConversationDisplays();

  /** Create a new outer layout, with an empty m_root in it (deleting any previous ones). */
  void createRoot();

  /** Replace m_root with a new empty one (see createRoot()), so a different UI can be built in it;
   nulls child pointers. */
  void resetRoot();

  /** Open (or focus) the LLM provider settings window. */
  void openConfigWindow();

  /** Whether there is any (non-empty) conversation history right now.  Used by the settings window
   to decide whether to warn before applying a config change. */
  bool hasConversationHistory() const;

  /** Re-read config after the settings window saved, swap cache, and refresh this widget.
   Preserves the conversation when the change is compatible (same wire format); only does a full
   reset when the wire format changed (see LlmInterface::classifyConfigChange). */
  void handleConfigSaved();

  /** Enable or disable the input field and send button */
  void setInputEnabled(bool enabled);

  /** Show the active provider's banner text above the input field, or hide it if there is none. */
  void updateInputBanner();
  
  /** Handle spectrum changes: the user showing another foreground interrupts the work in flight (see
   interruptForSpectrumChange()); other changes cancel it.  For passthrough/search-mode data, foreground
   sample changes are expected (the LLM is changing them) so we do not cancel the pending request.
   */
  void handleSpectrumChanged( SpecUtils::SpectrumType specType,
                              std::shared_ptr<SpecMeas> meas,
                              std::set<int> samples,
                              std::vector<std::string> detectors );
  
  /** Interrupts the work in flight, or stopped on a paused sub-agent, as the user has shown another
   spectrum, so it can be resumed when its conversation is next shown (see LlmInteraction::interruption).
   Returns false, doing nothing, if the change is not the user's to interrupt for: the LLM's own tools are
   running (e.g., load_spectrum, which decides what becomes of the conversation), or an MCP client or a
   benchmark is driving the conversation.
   */
  bool interruptForSpectrumChange();

  /** Cancel the current pending request */
  void cancelCurrentRequest();

  /** Start running a benchmark from the given XML file path. */
  void handleStartBenchmark( const std::string &xmlPath );

  /** A prompt queued by the MCP tools, with its completion callback. */
  struct PendingMcpPrompt
  {
    std::string prompt;
    McpPromptCallback callback;
    McpProgressCallback progressCallback;
    std::vector<LlmToolCall::ImageContent> images;
    std::string id;
    /** The agent to give `prompt` to directly (as its task, with `context`); MainAgent for a normal
     user prompt. */
    AgentType agent = AgentType::MainAgent;
    std::string context;
  };//struct PendingMcpPrompt

  /** FIFO of MCP-submitted prompts awaiting their turn (front = next to run). */
  std::deque<PendingMcpPrompt> m_mcpPromptQueue;

  /** Completion callback for the MCP prompt whose turn is currently in flight; empty when the
   active turn was not MCP-initiated, or when idle. */
  McpPromptCallback m_activeMcpCallback;

  /** Progress callback for the in-flight MCP prompt (streams intermediate results). */
  McpProgressCallback m_activeProgressCallback;

  /** The `id` of the in-flight MCP prompt, and whether `cancelMcpPrompt` cancelled it. */
  std::string m_activeMcpId;
  bool m_activeMcpCancelled = false;

  /** Connection to the current conversation's `responseAdded` signal for streaming MCP progress. */
  Wt::Signals::connection m_mcpResponseAddedConn;

  /** If idle and no MCP request is in flight, submit the next queued prompt. */
  void drainMcpPromptQueue();

  /** Starts a directly-invoked agent's turn (see `invokeAgentForMcp`), as `sendMessage` does a user
   prompt's.  Returns false (with the reason in `error`) if it could not be started. */
  bool sendAgentInvocation( AgentType agent, const std::string &context, const std::string &task,
                            std::string &error );

  /** Resolve the in-flight MCP prompt's callback (success → result JSON; else error string), then
   drain the next queued prompt. */
  void resolveActiveMcpPrompt( bool success );

  /** Build the JSON result (final assistant text + compact tool-call trace) for an MCP prompt. */
  nlohmann::json buildMcpPromptResult() const;

  /** Build a JSON progress event from a single conversation turn (for streaming to MCP clients). */
  nlohmann::json buildProgressFromTurn( const std::shared_ptr<LlmInteractionTurn> &turn ) const;

  /** Connect to a conversation's responseAdded signal for MCP progress streaming. */
  void connectMcpProgressToConversation( const std::shared_ptr<LlmInteraction> &convo );

  /** Disconnect the MCP progress signal and clear the active progress callback. */
  void disconnectMcpProgress();
};



/** Holds the LLM assistant (an #LlmToolGui) when it is shown to the right of the charts, as the
 second column of InterSpec's layout (see InterSpec::showLlmToolInSidePanel): a slim header bar
 (title, a button to move the assistant out of the panel, and a close button), with the assistant
 filling the rest.  Tells InterSpec whenever its width changes, and when the user has dragged the
 splitter beside it, so the width can be kept, and remembered.
 */
class LlmSidePanel : public Wt::WContainerWidget
{
public:
  LlmSidePanel( InterSpec *interspec, std::unique_ptr<Wt::WWidget> tool );

  /** The spot in the header, between the move-out and close buttons, for the assistants conversation
   menu icon; see LlmToolGui::setMenuIconHost().
   */
  Wt::WContainerWidget *menuIconSlot();

  /** On phones the move-out button goes to full-screen; otherwise to the tool tabs, if they are
   showing, or else to a window.  Call when the tool tabs are shown or hidden.
   */
  void updateMoveOutButton();

  /** Wt has no signal for the user dragging a splitter, so this watches the layout we have just been
   put in (once per layout) for drags of its column splitter - i.e., the one beside us - and once Wt
   has re-laid things out, sends our width to InterSpec::llmSidePanelDragged().  Call each time we
   are added to a layout.
   */
  void watchSplitter();

protected:
  virtual void layoutSizeChanged( int width, int height ) override;

private:
  void moveOut();

  InterSpec *m_interspec;

  /** The width last passed to InterSpec::llmSidePanelResized(). */
  int m_width;

  Wt::WPushButton *m_moveOutButton;
  Wt::WContainerWidget *m_menuIconSlot;
  Wt::JSignal<int> m_dragged;
};//class LlmSidePanel

#endif // USE_LLM_INTERFACE
#endif // LlmToolGui_h
