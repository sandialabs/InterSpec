#ifndef LlmConfigWindow_h
#define LlmConfigWindow_h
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

#include <map>
#include <set>
#include <string>
#include <memory>
#include <vector>
#include <utility>
#include <functional>

#include <Wt/WString.h>

#include "InterSpec/AuxWindow.h"
#include "InterSpec/LlmConfig.h"
#include "InterSpec/LlmModelPresets.h"

class InterSpec;

#if( USE_NATIVE_HTTP_CLIENT )
namespace NativeHttp
{
  class Call;
}

#endif

namespace Wt
{
  class WText;
  class WCheckBox;
  class WLineEdit;
  class WComboBox;
  class WPushButton;
  class WPasswordEdit;
  class WContainerWidget;
  // Wt::JSignal (a 6-arg template with defaults) is pulled in via AuxWindow.h.
}//namespace Wt

/** A popup window to graphically configure the LLM provider/model settings and the MCP server.

 The window edits a working copy of the full `LlmConfig` (seeded from the currently-loaded config, or
 the on-disk file, or a default template) and on "Accept" writes a documented `llm_config.xml` into
 `InterSpec::writableDataDirectory()`.  Only the GUI-exposed fields are edited; everything else in the
 working copy (e.g. KnowledgeBaseRagUrl, CompactionSystemPrompt, DebugFile) is preserved so the config
 round-trips without data loss.

 After a successful save the supplied `onSaved` callback is invoked so the caller can re-read the
 config and refresh the LLM assistant.
 */
class LlmConfigWindow : public AuxWindow
{
public:
  /** @param viewer The InterSpec instance (used for i18n bundle + writable data dir).
      @param onApply Invoked when the user chooses to apply the saved config to the running session
                     (re-reads the config and refreshes the assistant).  May be empty.
      @param hasConversation Returns whether there is a non-empty conversation right now; used to
                     decide whether to warn before applying.  May be empty (treated as "no").
      @param importConfigPath If non-empty, the working copy is seeded from this on-disk
                     `llm_config.xml` (e.g. a file the user dragged onto / opened in the app) rather
                     than from the currently-loaded config.  In this "import" mode, Accept warns the
                     user before overwriting any existing config in the writable data directory.
   */
  LlmConfigWindow( InterSpec *viewer,
                   std::function<void()> onApply,
                   std::function<bool()> hasConversation,
                   const std::string &importConfigPath = std::string() );
  virtual ~LlmConfigWindow();

private:
  /** Transient per-provider UI state that is not part of the LlmConfig data model. */
  struct ProviderUiState
  {
    std::vector<std::string> discoveredModelIds; // model ids returned by the last "Fetch models"
    /** Whatever capability info the last "Fetch models" listing gave, keyed by model id. */
    std::map<std::string,LlmModelPresets::ModelDefaults> discoveredCaps;
    /** Indices of models whose settings were just filled in from known defaults (shows a hint). */
    std::set<size_t> defaultsAppliedFor;
    bool expanded = false;
    bool tokenRevealed = false;
    bool fetchInProgress = false;
    bool fetchOk = false;
    int fetchReqId = 0;          // id of the in-flight fetch request (matched in onFetchModelsResult)
    Wt::WString fetchStatusMsg;
  };//struct ProviderUiState

  void seedWorkingCopy();
  void buildUi();

  // Provider/model section (recreated wholesale on structural changes)
  void rebuildProviders();
  void buildProviderCard( size_t providerIndex );
  void buildModelEditor( Wt::WContainerWidget *parent, size_t providerIndex, size_t modelIndex );

  // Structural mutators (trigger a rebuild)
  void addProvider();
  void removeProvider( size_t providerIndex );
  void setActiveProvider( size_t providerIndex );
  void addModel( size_t providerIndex );
  void removeModel( size_t providerIndex, size_t modelIndex );
  void setActiveModel( size_t providerIndex, size_t modelIndex );

  /** Apply the selected provider preset (endpoint, wire format, transport, and possibly a model). */
  void applyProviderPreset( size_t providerIndex, size_t presetIndex );

  /** Bookkeeping after a provider's endpoint changes: drops the fetched model list, and refreshes
   the endpoint-dependent defaults of models whose settings came from defaults.
   */
  void endpointChanged( size_t providerIndex );

  /** Fill in a model's capability fields from what "Fetch models" reported for it, and/or the
   defaults in llm_model_presets.xml.  Returns true if anything was known about the model name.
   If nothing is known, and the fields had been filled in from defaults for a previous name, they
   are reset to blank values.
   */
  bool applyModelDefaults( size_t providerIndex, size_t modelIndex );

  /** Settings of a model that are known not to work with it, as messages for the user: e.g.,
   reasoning on for a model without reasoning, or a max tokens above what the provider reported.
   Only definite problems are reported - not settings that merely differ from the defaults.
   */
  std::vector<Wt::WString> modelCompatibilityIssues( size_t providerIndex, size_t modelIndex ) const;

  /** Fills a model card's warnings area with the model's compatibility issues. */
  void fillModelWarnings( Wt::WContainerWidget *area, size_t providerIndex, size_t modelIndex ) const;

  // Lightweight refreshes (no rebuild -> no focus loss while typing)
  void updateSummary();
  void updateValidation();
  void refreshPreview();

  /** Resolved wire format for a provider: explicit apiFormat, else auto-detected from the endpoint. */
  LlmConfig::LlmApi::ApiFormat resolvedFormat( size_t providerIndex ) const;

#if( USE_NATIVE_HTTP_CLIENT )
  /** Resolved HTTP transport for a provider: its own setting, else the `LlmApi`-level default,
   else Browser.  Mirrors `LlmApi::httpTransport()`, which only answers for the active provider. */
  LlmConfig::LlmApi::HttpBackend resolvedTransport( size_t providerIndex ) const;
#endif

  // "Fetch models": a browser fetch + JSignal round-trip, or for a "CORS fix" provider, a native
  //  request; both end in handleFetchModelsResult().
  void installFetchJs();
  void requestFetchModels( size_t providerIndex );
  void onFetchModelsResult( std::string payload );
  /** Shared handling of a models-listing response; `errorMsg`, if non-empty, replaces the generic
   network-error message for a failed request. */
  void handleFetchModelsResult( int reqId, bool ok, int status, const std::string &body,
                                const Wt::WString &errorMsg );
  /** Derive the provider's models-listing URL (".../models") from its chat endpoint. */
  static std::string deriveModelsUrl( const std::string &chatEndpoint );

  // Preview + save
  void togglePreviewXml();
  bool saveConfig();
  void handleAccept();
  /** Save the file, optionally apply to the running session (m_onApply), then close the window. */
  void doAccept( bool applyToSession );

  static bool isPlaceholderToken( const std::string &token );

  InterSpec *m_interspec;
  std::function<void()> m_onApply;
  std::function<bool()> m_hasConversation;
  std::string m_writableDir; // empty => saving unavailable on this platform

  /** Non-empty if saving is not allowed: the config uses env(...) references (saving would write
   their secret values into the file), or InterSpec runs as an MCP agent server.
   */
  Wt::WString m_saveBlockedReason;

  /** Whether the config `seedWorkingCopy()` loaded used env(...) references. */
  bool m_seededFromEnvReferences = false;

  /** Whether there is a saved config that could not be read, so its settings are not shown; the user is
   warned before it is overwritten. */
  bool m_savedConfigUnreadable = false;
  std::string m_importConfigPath; // non-empty => seed from this file and warn before overwriting

  LlmConfig m_working;                       // authoritative working state (llmApi + mcpServer used)
  std::shared_ptr<const LlmModelPresets> m_presets; // provider presets + model defaults; never null
  std::vector<ProviderUiState> m_uiState;    // parallel to m_working.llmApi.providers
  /** Each model card's area for compatibility warnings, keyed by {provider, model} index; refilled
   by updateValidation(), and cleared when the cards are rebuilt. */
  std::map<std::pair<size_t,size_t>,Wt::WContainerWidget *> m_modelWarnAreas;

  // Top row
  Wt::WCheckBox *m_enableLlm;
  Wt::WText *m_activeSummary;
  Wt::WContainerWidget *m_providersArea;

  // MCP card
  Wt::WCheckBox *m_mcpEnable;
  Wt::WContainerWidget *m_mcpDetail;
#if( MCP_ENABLE_AUTH )
  Wt::WPasswordEdit *m_mcpToken;
  Wt::WPushButton *m_mcpTokenShow;
  Wt::WText *m_mcpTokenWarn;
#endif
  Wt::WCheckBox *m_mcpAllowPrompt;
  Wt::WCheckBox *m_mcpAllowAgent;

#if( USE_NATIVE_HTTP_CLIENT )
  // Network card - escape hatches for the native ("CORS fix") transport only.  Hidden behind a
  //  checkbox; unchecking it clears them, so a stale override cannot lurk out of sight.
  //  Declared here, after the MCP members, to match the constructor's initializer order.
  Wt::WCheckBox *m_netOverride;
  Wt::WContainerWidget *m_netDetail;
  Wt::WLineEdit *m_netProxy;
  Wt::WLineEdit *m_netCaBundle;
  Wt::WCheckBox *m_netNoVerify;
  Wt::WText *m_netNoVerifyWarn;
#endif

  // Conversation-log card; only created when there is a writable data directory.
  Wt::WCheckBox *m_logEnable;
  Wt::WContainerWidget *m_logDetail;

  // Footer + XML preview
  Wt::WText *m_validationSummary;
  Wt::WPushButton *m_acceptBtn;
  Wt::WPushButton *m_previewToggle;
  Wt::WContainerWidget *m_previewContainer;
  Wt::WText *m_previewPre;
  bool m_showXml;

  // Fetch-models bridge: one JSON string payload {reqId, ok, status, body, error} from the browser.
  std::unique_ptr< Wt::JSignal<std::string> > m_fetchModelsResult;
  bool m_fetchJsInstalled;
  int m_nextFetchReqId;

#if( USE_NATIVE_HTTP_CLIENT )
  /** In-flight native "Fetch models" requests, by request id; destroying one (e.g., with this
   window) cancels it without a callback. */
  std::map<int,std::unique_ptr<NativeHttp::Call>> m_nativeFetchCalls;
#endif
};//class LlmConfigWindow

#endif // USE_LLM_INTERFACE
#endif // LlmConfigWindow_h
