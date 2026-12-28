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
#include <memory>
#include <chrono>
#include <string>
#include <vector>
#include <cassert>
#include <cstring>
#include <algorithm>
#include <functional>
#include <string_view>

#include <Wt/Utils.h>
#include <Wt/WText.h>
#include <Wt/WLabel.h>
#include <Wt/WString.h>
#include <Wt/WCheckBox.h>
#include <Wt/WComboBox.h>
#include <Wt/WLineEdit.h>
#include <Wt/WWebWidget.h>
#include <Wt/WJavaScript.h>
#include <Wt/WPushButton.h>
#include <Wt/WApplication.h>
#include <Wt/WPasswordEdit.h>
#include <Wt/WContainerWidget.h>

#include <nlohmann/json.hpp>

#include "SpecUtils/StringAlgo.h"
#include "SpecUtils/Filesystem.h"

#include "InterSpec/AppUtils.h"
#include "InterSpec/XmlUtils.hpp"
#include "InterSpec/AuxWindow.h"
#include "InterSpec/InterSpec.h"
#include "InterSpec/HelpSystem.h"
#include "InterSpec/UserPreferences.h"
#include "InterSpec/LlmConfig.h"
#include "InterSpec/SimpleDialog.h"
#include "InterSpec/WarningWidget.h"
#include "InterSpec/InterSpecApp.h"
#include "InterSpec/LlmInterface.h"
#include "InterSpec/LlmApiProtocol.h"
#include "InterSpec/InterSpecServer.h"
#include "InterSpec/PhysicalUnitsLocalized.h"
#include "InterSpec/LlmConfigWindow.h"

#if( USE_NATIVE_HTTP_CLIENT )
#include "InterSpec/NativeHttpClient.h"
#endif

using namespace std;
using namespace Wt;

using ApiFormat = LlmConfig::LlmApi::ApiFormat;
using ReasoningEffort = LlmConfig::LlmApi::ReasoningEffort;
using ModelTier = LlmConfig::LlmApi::ModelTier;
using ApiProvider = LlmConfig::LlmApi::ApiProvider;
using ModelInfo = LlmConfig::LlmApi::ModelInfo;

namespace
{
  /** Shows the text of a password edit in the clear, or masks it again.  WPasswordEdit only got
   setTextVisible() in Wt 4.15; before that it always renders type="password" (its echo mode is
   ignored), so we switch the input's type in the browser, and track the state with a style class. */
  void setPasswordTextVisible( WPasswordEdit *edit, const bool visible )
  {
#if( WT_VERSION >= 0x040F0000 )
    edit->setTextVisible( visible );
#else
    edit->toggleStyleClass( "LcwTextVisible", visible );
    edit->doJavaScript( edit->jsRef() + ".type=\"" + std::string(visible ? "text" : "password") + "\";" );
#endif
  }

  bool passwordTextVisible( const WPasswordEdit *edit )
  {
#if( WT_VERSION >= 0x040F0000 )
    return edit->isTextVisible();
#else
    return edit->hasStyleClass( "LcwTextVisible" );
#endif
  }


  /** Extract the host portion of a URL for display (best-effort, no exceptions). */
  string host_from_url( const string &url )
  {
    string u = url;
    SpecUtils::trim( u );
    if( u.empty() )
      return "";
    const size_t scheme = u.find( "://" );
    if( scheme != string::npos )
      u = u.substr( scheme + 3 );
    const size_t slash = u.find( '/' );
    if( slash != string::npos )
      u = u.substr( 0, slash );
    return u;
  }//host_from_url

  WString format_label( ApiFormat fmt )
  {
    switch( fmt )
    {
      case ApiFormat::OpenAiChat:      return WString::tr("lcw-fmt-openai-chat");
      case ApiFormat::OpenAiResponses: return WString::tr("lcw-fmt-openai-responses");
      case ApiFormat::Anthropic:       return WString::tr("lcw-fmt-anthropic");
    }
    return WString::tr("lcw-fmt-openai-chat");
  }//format_label

  /** Reasoning variant -> combo index: 0=off, 1=on(bool), 2=low, 3=medium, 4=high. */
  int reasoning_to_index( const std::variant<bool,ReasoningEffort> &r )
  {
    if( std::holds_alternative<bool>(r) )
      return std::get<bool>(r) ? 1 : 0;
    switch( std::get<ReasoningEffort>(r) )
    {
      case ReasoningEffort::low:    return 2;
      case ReasoningEffort::medium: return 3;
      case ReasoningEffort::high:   return 4;
    }
    return 0;
  }//reasoning_to_index

  std::variant<bool,ReasoningEffort> index_to_reasoning( int idx )
  {
    switch( idx )
    {
      case 0: return false;
      case 1: return true;
      case 2: return ReasoningEffort::low;
      case 3: return ReasoningEffort::medium;
      case 4: return ReasoningEffort::high;
    }
    return false;
  }//index_to_reasoning

  /** ModelTier -> combo index: 0=auto, 1=small, 2=medium, 3=frontier. */
  int tier_to_index( const ModelTier t )
  {
    switch( t )
    {
      case ModelTier::Auto:     return 0;
      case ModelTier::Small:    return 1;
      case ModelTier::Medium:   return 2;
      case ModelTier::Frontier: return 3;
    }
    return 0;
  }//tier_to_index

  ModelTier index_to_tier( int idx )
  {
    switch( idx )
    {
      case 0: return ModelTier::Auto;
      case 1: return ModelTier::Small;
      case 2: return ModelTier::Medium;
      case 3: return ModelTier::Frontier;
    }
    return ModelTier::Auto;
  }//index_to_tier

  /** The (translated) display name of a tier other than Auto. */
  WString tier_label( const ModelTier t )
  {
    switch( t )
    {
      case ModelTier::Auto:     break;
      case ModelTier::Small:    return WString::tr("lcw-tier-small");
      case ModelTier::Medium:   return WString::tr("lcw-tier-medium");
      case ModelTier::Frontier: return WString::tr("lcw-tier-frontier");
    }
    return WString::tr("lcw-tier-medium");
  }//tier_label
}//namespace


LlmConfigWindow::LlmConfigWindow( InterSpec *viewer,
                                  std::function<void()> onApply,
                                  std::function<bool()> hasConversation,
                                  const std::string &importConfigPath )
  : AuxWindow( WString::tr("lcw-window-title"),
               (Wt::WFlags<AuxWindowProperties>(AuxWindowProperties::TabletNotFullScreen)
                | AuxWindowProperties::SetCloseable
                | AuxWindowProperties::DisableCollapse) ),
    m_interspec( viewer ),
    m_onApply( std::move(onApply) ),
    m_hasConversation( std::move(hasConversation) ),
    m_importConfigPath( importConfigPath ),
    m_enableLlm( nullptr ),
    m_activeSummary( nullptr ),
    m_providersArea( nullptr ),
    m_mcpEnable( nullptr ),
    m_mcpDetail( nullptr ),
#if( MCP_ENABLE_AUTH )
    m_mcpToken( nullptr ),
    m_mcpTokenShow( nullptr ),
    m_mcpTokenWarn( nullptr ),
#endif
    m_mcpAllowPrompt( nullptr ),
    m_mcpAllowAgent( nullptr ),
#if( USE_NATIVE_HTTP_CLIENT )
    m_netOverride( nullptr ),
    m_netDetail( nullptr ),
    m_netProxy( nullptr ),
    m_netCaBundle( nullptr ),
    m_netNoVerify( nullptr ),
    m_netNoVerifyWarn( nullptr ),
#endif
    m_logEnable( nullptr ),
    m_logDetail( nullptr ),
    m_validationSummary( nullptr ),
    m_acceptBtn( nullptr ),
    m_previewToggle( nullptr ),
    m_previewContainer( nullptr ),
    m_previewPre( nullptr ),
    m_showXml( false ),
    m_fetchJsInstalled( false ),
    m_nextFetchReqId( 1 )
{
  if( !m_interspec )
    throw runtime_error( "LlmConfigWindow: null InterSpec" );

  m_interspec->useMessageResourceBundle( "LlmConfigWindow" );
  wApp->useStyleSheet( "InterSpec_resources/LlmConfigWindow.css" );

  try
  {
    m_writableDir = InterSpec::writableDataDirectory();
  }catch( std::exception & )
  {
    m_writableDir.clear();
  }

  m_fetchModelsResult.reset( new JSignal<std::string>( this, "llmFetchModelsResult" ) );
  m_fetchModelsResult->connect( this, &LlmConfigWindow::onFetchModelsResult );

  m_presets = LlmModelPresets::load();
  assert( m_presets );

  seedWorkingCopy();

#if( BUILD_AS_MCP_HTTP_SERVER )
  m_saveBlockedReason = WString::tr("lcw-save-agent-mode");
#else
  const std::string config_dir = LlmConfig::configDirectory();
  if( m_seededFromEnvReferences )
    m_saveBlockedReason = WString::tr("lcw-save-env-refs");
  else if( !config_dir.empty() && SpecUtils::is_file( SpecUtils::append_path( config_dir, "llm_config.xml" ) ) )
    m_saveBlockedReason = WString::tr("lcw-save-config-dir").arg( config_dir );  // it takes precedence over a saved file
#endif

  buildUi();
  rebuildProviders();
  updateSummary();
  updateValidation();

  // NOTE: deliberately no finished() -> deleteAuxWindow() here.  The owner (LlmToolGui, which holds
  //  us in an observing_ptr) connects its own teardown handler; two handlers on one signal is a
  //  double-teardown waiting to happen the moment either side changes.

  const int w = m_interspec->renderedWidth();
  const int h = m_interspec->renderedHeight();
  if( (w > 100) && (h > 100) )
  {
    const int ww = std::min( 900, (95*w)/100 );
    const int wh = std::min( std::max( 480, (85*h)/100 ), 820 );
    resizeWindow( ww, wh );
  }else
  {
    resizeScaledWindow( 0.85, 0.9 );
  }

  rejectWhenEscapePressed();
  centerWindow();
  show();
}//LlmConfigWindow constructor


LlmConfigWindow::~LlmConfigWindow()
{
}


void LlmConfigWindow::seedWorkingCopy()
{
  // 0) Import mode: seed from the file the user opened/dropped, so the GUI shows that config.
  if( !m_importConfigPath.empty() )
  {
    try
    {
      std::pair<LlmConfig::LlmApi,LlmConfig::McpServer> parsed
                                    = LlmConfig::loadApiAndMcpConfigs( m_importConfigPath, &m_seededFromEnvReferences );
      m_working.llmApi = std::move( parsed.first );
      m_working.mcpServer = std::move( parsed.second );
      m_uiState.assign( m_working.llmApi.providers.size(), ProviderUiState() );
      return;
    }catch( std::exception & )
    {
      // The caller validates the file parses before opening this window, so this should not happen;
      // fall through to the normal seeding tiers rather than showing an empty window.
    }
  }//if( import mode )

  // 1) The in-memory (cached) config is the truth that the assistant uses; prefer it - unless it is
  //    the default (no providers) config used when the user has not created a llm_config.xml yet.
  try
  {
    shared_ptr<const LlmConfig> cached = InterSpecServer::llm_config();
    if( cached && !cached->llmApi.providers.empty() )
    {
      m_working.llmApi = cached->llmApi;
      m_working.mcpServer = cached->mcpServer;
      m_seededFromEnvReferences = cached->usesEnvReferences;
      m_uiState.assign( m_working.llmApi.providers.size(), ProviderUiState() );
      return;
    }
  }catch( std::exception & )
  {
    // Fall through: no usable cached config (file missing/invalid).
  }

  // 2) Parse the on-disk file directly (writable dir first, then static).
  const char * const fname = "llm_config.xml";
  vector<string> candidates;
  if( !m_writableDir.empty() )
    candidates.push_back( SpecUtils::append_path( m_writableDir, fname ) );
  try
  {
    candidates.push_back( SpecUtils::append_path( InterSpec::staticDataDirectory(), fname ) );
  }catch( std::exception & ){ }

  for( const string &path : candidates )
  {
    if( !SpecUtils::is_file(path) )
      continue;
    try
    {
      std::pair<LlmConfig::LlmApi,LlmConfig::McpServer> parsed
                                    = LlmConfig::loadApiAndMcpConfigs( path, &m_seededFromEnvReferences );
      m_working.llmApi = std::move( parsed.first );
      m_working.mcpServer = std::move( parsed.second );
      m_uiState.assign( m_working.llmApi.providers.size(), ProviderUiState() );
      return;
    }catch( std::exception & )
    {
      // try next candidate
      m_savedConfigUnreadable = true;
    }
  }//for( candidates )

  // 3) Nothing usable on disk: seed a minimal, enabled, single-provider template.
  m_working.llmApi = LlmConfig::LlmApi();
  m_working.llmApi.enabled = true;
  ApiProvider prov;
  prov.models.push_back( ModelInfo() );
  m_working.llmApi.providers.push_back( std::move(prov) );
  m_working.llmApi.activeProviderIndex = 0;
  m_working.mcpServer = LlmConfig::McpServer();
  m_uiState.assign( 1, ProviderUiState() );
  m_uiState[0].expanded = true;  // a new user should see the fields to fill in right away
}//seedWorkingCopy()


void LlmConfigWindow::buildUi()
{
  const bool showToolTips = m_interspec
         ? UserPreferences::preferenceValue<bool>( "ShowTooltips", m_interspec ) : true;
  WContainerWidget *body = contents();
  body->addStyleClass( "LlmConfigBody" );
  body->setOverflow( Overflow::Auto, Wt::Orientation::Vertical );

  // Phones get a narrow layout (see LlmConfigWindow.css), and leave out the developer-oriented
  //  parts (MCP server, conversation logs, XML preview).  Those parts are hidden rather than not
  //  created, as their settings live in m_working regardless, and so are saved unchanged.
  const bool phone = m_interspec->isPhone();
  if( phone )
    addStyleClass( "LcwPhone" );

  // --- Enable LLM row ---
  WContainerWidget *enableRow = body->addNew<WContainerWidget>();
  enableRow->addStyleClass( "LcwCard LcwEnableRow" );

  m_enableLlm = enableRow->addNew<WCheckBox>( WString() );
  m_enableLlm->addStyleClass( "LcwCheck" );
  m_enableLlm->setChecked( m_working.llmApi.enabled );
  m_enableLlm->changed().connect( std::bind( [this](){
    m_working.llmApi.enabled = m_enableLlm->isChecked();
    updateValidation();
    refreshPreview();
  } ) );

  WContainerWidget *enableText = enableRow->addNew<WContainerWidget>();
  enableText->addStyleClass( "LcwLabelStack" );
  WText *enTitle = enableText->addNew<WText>( WString::tr("lcw-enable-llm") );
  enTitle->addStyleClass( "LcwTitle" );
  WText *enSub = enableText->addNew<WText>( WString::tr("lcw-enable-llm-sub") );
  enSub->addStyleClass( "LcwSubtle" );

  m_activeSummary = enableRow->addNew<WText>();
  m_activeSummary->addStyleClass( "LcwActiveSummary" );

  // --- Providers header ---
  WContainerWidget *provHeader = body->addNew<WContainerWidget>();
  provHeader->addStyleClass( "LcwSectionHeader" );
  WText *provLbl = provHeader->addNew<WText>( WString::tr("lcw-providers") );
  provLbl->addStyleClass( "LcwSectionLabel" );
  WPushButton *addProv = provHeader->addNew<WPushButton>( WString::tr("lcw-add-provider") );
  addProv->addStyleClass( "LinkBtn" );  // app-standard link-style button (flat, no hover chrome)
  addProv->clicked().connect( this, &LlmConfigWindow::addProvider );

  // --- Providers list (recreated by rebuildProviders) ---
  m_providersArea = body->addNew<WContainerWidget>();
  m_providersArea->addStyleClass( "LcwProviders" );

  // --- MCP card ---
  WContainerWidget *mcpCard = body->addNew<WContainerWidget>();
  mcpCard->addStyleClass( "LcwCard LcwMcpCard" );
  mcpCard->setHidden( phone || !USE_MCP_SERVER );  // There is no MCP server in mobile builds

  WContainerWidget *mcpTop = mcpCard->addNew<WContainerWidget>();
  mcpTop->addStyleClass( "LcwEnableRow" );
  m_mcpEnable = mcpTop->addNew<WCheckBox>( WString() );
  m_mcpEnable->addStyleClass( "LcwCheck" );
  m_mcpEnable->setChecked( m_working.mcpServer.enabled );
  WContainerWidget *mcpText = mcpTop->addNew<WContainerWidget>();
  mcpText->addStyleClass( "LcwLabelStack" );
  WText *mcpTitle = mcpText->addNew<WText>( WString::tr("lcw-mcp-server") );
  mcpTitle->addStyleClass( "LcwTitle" );
  WText *mcpSub = mcpText->addNew<WText>( WString::tr("lcw-mcp-sub") );
  mcpSub->addStyleClass( "LcwSubtle" );

  m_mcpDetail = mcpCard->addNew<WContainerWidget>();
  m_mcpDetail->addStyleClass( "LcwMcpDetail" );

#if( MCP_ENABLE_AUTH )
  WLabel *mcpTokLbl = m_mcpDetail->addNew<WLabel>( WString::tr("lcw-mcp-token") );
  mcpTokLbl->addStyleClass( "LcwFieldLabel" );
  WContainerWidget *mcpTokRow = m_mcpDetail->addNew<WContainerWidget>();
  mcpTokRow->addStyleClass( "LcwTokenRow" );
  m_mcpToken = mcpTokRow->addNew<WPasswordEdit>();
  m_mcpToken->setNativeControl( true );  // a plain password input, without WPasswordEdit's validator
  m_mcpToken->addStyleClass( "LcwInput LcwMono" );
  m_mcpToken->setText( WString::fromUTF8( m_working.mcpServer.bearerToken ) );
  m_mcpToken->changed().connect( std::bind( [this](){
    m_working.mcpServer.bearerToken = m_mcpToken->text().toUTF8();
    updateValidation();
    refreshPreview();
  } ) );
  m_mcpTokenShow = mcpTokRow->addNew<WPushButton>( WString::tr("lcw-show") );
  m_mcpTokenShow->clicked().connect( std::bind( [this](){
    const bool reveal = !passwordTextVisible( m_mcpToken );
    setPasswordTextVisible( m_mcpToken, reveal );
    m_mcpTokenShow->setText( reveal ? WString::tr("lcw-hide") : WString::tr("lcw-show") );
  } ) );
  m_mcpTokenWarn = m_mcpDetail->addNew<WText>( WString::tr("lcw-mcp-token-invalid") );
  m_mcpTokenWarn->addStyleClass( "LcwError" );
#endif

  m_mcpAllowPrompt = m_mcpDetail->addNew<WCheckBox>( WString::tr("lcw-mcp-allow-prompt") );
  m_mcpAllowPrompt->addStyleClass( "LcwCheck LcwMcpOption" );
  m_mcpAllowPrompt->setChecked( m_working.mcpServer.allowAssistantPrompt );
  m_mcpAllowPrompt->changed().connect( std::bind( [this](){
    m_working.mcpServer.allowAssistantPrompt = m_mcpAllowPrompt->isChecked();
    updateValidation();
    refreshPreview();
  } ) );

  m_mcpAllowAgent = m_mcpDetail->addNew<WCheckBox>( WString::tr("lcw-mcp-allow-agent") );
  m_mcpAllowAgent->addStyleClass( "LcwCheck LcwMcpOption" );
  m_mcpAllowAgent->setChecked( m_working.mcpServer.allowAgentInvocation );
  m_mcpAllowAgent->changed().connect( std::bind( [this](){
    m_working.mcpServer.allowAgentInvocation = m_mcpAllowAgent->isChecked();
    updateValidation();
    refreshPreview();
  } ) );

  m_mcpEnable->changed().connect( std::bind( [this](){
    m_working.mcpServer.enabled = m_mcpEnable->isChecked();
    m_mcpDetail->setHidden( !m_working.mcpServer.enabled );
    updateValidation();
    refreshPreview();
  } ) );
  m_mcpDetail->setHidden( !m_working.mcpServer.enabled );

#if( USE_NATIVE_HTTP_CLIENT )
  // --- Network card ---
  // Only meaningful for CORS-fix (native) requests: anything going out through the browser already
  //  uses the system proxy and trust store, and we could not override those if we wanted to.
  //  Collapsed behind a checkbox because the overwhelming majority of users must never touch it -
  //  the defaults are "whatever this machine is configured to do", which is nearly always right.
  WContainerWidget *netCard = body->addNew<WContainerWidget>();
  netCard->addStyleClass( "LcwCard LcwMcpCard" );

  WContainerWidget *netTop = netCard->addNew<WContainerWidget>();
  netTop->addStyleClass( "LcwEnableRow" );
  m_netOverride = netTop->addNew<WCheckBox>( WString() );
  m_netOverride->addStyleClass( "LcwCheck" );
  WContainerWidget *netText = netTop->addNew<WContainerWidget>();
  netText->addStyleClass( "LcwLabelStack" );
  WText *netTitle = netText->addNew<WText>( WString::tr("lcw-net-title") );
  netTitle->addStyleClass( "LcwTitle" );
  WText *netSub = netText->addNew<WText>( WString::tr("lcw-net-sub") );
  netSub->addStyleClass( "LcwSubtle" );

  m_netDetail = netCard->addNew<WContainerWidget>();
  m_netDetail->addStyleClass( "LcwMcpDetail" );

  WLabel *proxyLbl = m_netDetail->addNew<WLabel>( WString::tr("lcw-net-proxy") );
  proxyLbl->addStyleClass( "LcwFieldLabel" );
  m_netProxy = m_netDetail->addNew<WLineEdit>();
  m_netProxy->addStyleClass( "LcwInput LcwMono" );
  m_netProxy->setPlaceholderText( WString::tr("lcw-net-proxy-ph") );
  m_netProxy->setText( WString::fromUTF8( m_working.llmApi.httpProxyUrl ) );

  // Not every backend can honour an explicit proxy - Wt::Http::Client has no proxy support at
  //  all, and NativeHttp::start() rejects the request outright rather than ignoring the setting.
  //  Offering an editable field there would let a user break every CORS-fix provider in one
  //  keystroke, so disable it and say why.
  if( NativeHttp::supportsProxyOverride() )
  {
    HelpSystem::attachToolTipOn( m_netProxy, WString::tr("lcw-net-proxy-tip"), showToolTips );
  }else
  {
    m_netProxy->setEnabled( false );
    m_netProxy->setPlaceholderText( WString::tr("lcw-net-proxy-unsupported-ph") );
    HelpSystem::attachToolTipOn( m_netProxy, WString::tr("lcw-net-proxy-unsupported")
                              .arg( WString::fromUTF8(NativeHttp::backendName()) ), showToolTips );
  }

  m_netProxy->changed().connect( std::bind( [this](){
    m_working.llmApi.httpProxyUrl = m_netProxy->text().toUTF8();
    updateValidation();
    refreshPreview();
  } ) );

  WLabel *caLbl = m_netDetail->addNew<WLabel>( WString::tr("lcw-net-ca") );
  caLbl->addStyleClass( "LcwFieldLabel" );
  m_netCaBundle = m_netDetail->addNew<WLineEdit>();
  m_netCaBundle->addStyleClass( "LcwInput LcwMono" );
  m_netCaBundle->setPlaceholderText( WString::tr("lcw-net-ca-ph") );
  m_netCaBundle->setText( WString::fromUTF8( m_working.llmApi.httpCaBundlePath ) );
  HelpSystem::attachToolTipOn( m_netCaBundle, WString::tr("lcw-net-ca-tip"), showToolTips );
  m_netCaBundle->changed().connect( std::bind( [this](){
    m_working.llmApi.httpCaBundlePath = m_netCaBundle->text().toUTF8();
    updateValidation();
    refreshPreview();
  } ) );

  m_netNoVerify = m_netDetail->addNew<WCheckBox>( WString::tr("lcw-net-noverify") );
  m_netNoVerify->addStyleClass( "LcwCheck" );
  m_netNoVerify->setChecked( m_working.llmApi.httpDisableCertCheck );
  HelpSystem::attachToolTipOn( m_netNoVerify, WString::tr("lcw-net-noverify-tip"), showToolTips );
  m_netNoVerifyWarn = m_netDetail->addNew<WText>( WString::tr("lcw-net-noverify-warn") );
  m_netNoVerifyWarn->addStyleClass( "LcwError" );
  m_netNoVerifyWarn->setHidden( !m_working.llmApi.httpDisableCertCheck );

  m_netNoVerify->changed().connect( std::bind( [this](){
    m_working.llmApi.httpDisableCertCheck = m_netNoVerify->isChecked();
    // Only warn when the protection is actually off - a red banner sitting there permanently is
    //  one people stop reading.
    m_netNoVerifyWarn->setHidden( !m_netNoVerify->isChecked() );
    updateValidation();
    refreshPreview();
  } ) );

  m_netOverride->changed().connect( std::bind( [this](){
    m_netDetail->setHidden( !m_netOverride->isChecked() );
    if( !m_netOverride->isChecked() )
    {
      // Collapsing means "go back to the system defaults" - leaving a stale proxy or a disabled
      //  certificate check hidden behind a closed panel would be a nasty surprise.
      m_working.llmApi.httpProxyUrl.clear();
      m_working.llmApi.httpCaBundlePath.clear();
      m_working.llmApi.httpDisableCertCheck = false;
      m_netProxy->setText( "" );
      m_netCaBundle->setText( "" );
      m_netNoVerify->setChecked( false );
      m_netNoVerifyWarn->setHidden( true );
    }
    updateValidation();
    refreshPreview();
  } ) );

  const bool anyNetOverride = !m_working.llmApi.httpProxyUrl.empty()
                              || !m_working.llmApi.httpCaBundlePath.empty()
                              || m_working.llmApi.httpDisableCertCheck;
  m_netOverride->setChecked( anyNetOverride );
  m_netDetail->setHidden( !anyNetOverride );
#endif //USE_NATIVE_HTTP_CLIENT

  // --- Conversation-log card ---
  //  Only offered where there is a writable data directory to put the logs in.
  if( !m_writableDir.empty() )
  {
    const string logDir = SpecUtils::append_path( m_writableDir, "llm_logs" );

    WContainerWidget *logCard = body->addNew<WContainerWidget>();
    logCard->addStyleClass( "LcwCard LcwMcpCard" );
    logCard->setHidden( phone );

    WContainerWidget *logTop = logCard->addNew<WContainerWidget>();
    logTop->addStyleClass( "LcwEnableRow" );
    m_logEnable = logTop->addNew<WCheckBox>( WString() );
    m_logEnable->addStyleClass( "LcwCheck" );
    m_logEnable->setChecked( m_working.llmApi.logConversations );
    HelpSystem::attachToolTipOn( m_logEnable, WString::tr("lcw-log-tip"), showToolTips );
    WContainerWidget *logText = logTop->addNew<WContainerWidget>();
    logText->addStyleClass( "LcwLabelStack" );
    WText *logTitle = logText->addNew<WText>( WString::tr("lcw-log-title") );
    logTitle->addStyleClass( "LcwTitle" );
    WText *logSub = logText->addNew<WText>( WString::tr("lcw-log-sub") );
    logSub->addStyleClass( "LcwSubtle" );

    m_logDetail = logCard->addNew<WContainerWidget>();
    m_logDetail->addStyleClass( "LcwMcpDetail" );
    m_logDetail->setHidden( !m_working.llmApi.logConversations );

    WText *logLocation = m_logDetail->addNew<WText>( WString::tr("lcw-log-location").arg( WString::fromUTF8(logDir) ),
                                                      Wt::TextFormat::Plain );
    logLocation->addStyleClass( "LcwSubtle LcwMono" );

#if( !ANDROID && !IOS && !BUILD_FOR_WEB_DEPLOYMENT )
#ifdef _WIN32
    const char * const showKey = "lcw-log-show-win";
#elif defined( __APPLE__ )
    const char * const showKey = "lcw-log-show-mac";
#else
    const char * const showKey = "lcw-log-show-linux";
#endif
    WPushButton *showBtn = m_logDetail->addNew<WPushButton>( WString::tr(showKey) );
    showBtn->addStyleClass( "LinkBtn LcwShowLogsBtn" );
    showBtn->clicked().connect( std::bind( [logDir](){
      // The folder is normally only created at the first logged turn; create it now so there is
      //  something to show.
      if( SpecUtils::create_directory( logDir ) != 0 )
        AppUtils::showFileInOsFileBrowser( logDir );
    } ) );
#endif

    m_logEnable->changed().connect( std::bind( [this](){
      m_working.llmApi.logConversations = m_logEnable->isChecked();
      m_logDetail->setHidden( !m_logEnable->isChecked() );
      refreshPreview();
    } ) );
  }//if( !m_writableDir.empty() )

  // --- XML preview (hidden until toggled) ---
  m_previewContainer = body->addNew<WContainerWidget>();
  m_previewContainer->addStyleClass( "LcwXmlPreview" );
  m_previewPre = m_previewContainer->addNew<WText>();
  m_previewPre->setTextFormat( Wt::TextFormat::Plain );
  m_previewPre->addStyleClass( "LcwXmlPre" );
  m_previewPre->addStyleClass( "SelectableTxt" );
  m_previewContainer->setHidden( true );

  // --- Footer ---
  WContainerWidget *foot = footer();
  AuxWindow::addHelpInFooter( foot, "llm-provider-config" );

  // On phones the footer is squeezed into the (35px) title bar, so the validation summary goes at
  //  the bottom of the body instead, and Cancel becomes the floated-left "back" button.
  WContainerWidget *footLeft = (phone ? body : foot)->addNew<WContainerWidget>();
  footLeft->addStyleClass( "LcwFooterLeft" );
  m_validationSummary = footLeft->addNew<WText>();
  m_validationSummary->addStyleClass( "LcwValidation" );
  m_previewToggle = footLeft->addNew<WPushButton>( WString::tr("lcw-preview-xml") );
  m_previewToggle->addStyleClass( "LinkBtn" );
  m_previewToggle->clicked().connect( this, &LlmConfigWindow::togglePreviewXml );
  m_previewToggle->setHidden( phone );

  // Phone footers float the close button left, so it must be added before Accept.
  WPushButton *cancelBtn = nullptr;
  if( phone )
    cancelBtn = addCloseButtonToFooter( WString::tr("lcw-cancel"), WidgetUtils::ButtonRole::Dismiss );

  m_acceptBtn = foot->addNew<WPushButton>( WString::tr("lcw-accept") );
  WidgetUtils::applyButtonRole( m_acceptBtn, WidgetUtils::ButtonRole::Affirm );
  m_acceptBtn->clicked().connect( this, &LlmConfigWindow::handleAccept );

  if( !phone )
  {
    cancelBtn = foot->addNew<WPushButton>( WString::tr("lcw-cancel") );
    WidgetUtils::applyButtonRole( cancelBtn, WidgetUtils::ButtonRole::Dismiss );
  }
  cancelBtn->clicked().connect( this, &AuxWindow::hide );

  if( m_writableDir.empty() || !m_saveBlockedReason.empty() )
  {
    m_acceptBtn->disable();
    // Deliberately NOT HelpSystem::attachToolTipOn: this is dynamic status ("why is Save
    //  disabled"), re-set and cleared as validation changes, and must not be suppressible by the
    //  user's ShowTooltips preference.
    m_acceptBtn->setToolTip( m_saveBlockedReason.empty() ? WString::tr("lcw-save-unavailable") : m_saveBlockedReason );
  }
}//buildUi()


void LlmConfigWindow::rebuildProviders()
{
  if( !m_providersArea )
    return;

  m_modelWarnAreas.clear();  // the cards they are in are about to be deleted
  m_providersArea->clear();

  // Keep the UI-state vector in lock-step with the providers.
  if( m_uiState.size() != m_working.llmApi.providers.size() )
    m_uiState.resize( m_working.llmApi.providers.size() );

  for( size_t pi = 0; pi < m_working.llmApi.providers.size(); ++pi )
    buildProviderCard( pi );
}//rebuildProviders()


void LlmConfigWindow::buildProviderCard( const size_t pi )
{
  const bool showToolTips = m_interspec
         ? UserPreferences::preferenceValue<bool>( "ShowTooltips", m_interspec ) : true;
  const ApiProvider &prov = m_working.llmApi.providers[pi];
  ProviderUiState &ui = m_uiState[pi];
  const ApiFormat fmt = resolvedFormat( pi );
  const bool isActive = (pi == m_working.llmApi.activeProviderIndex);

  WContainerWidget *card = m_providersArea->addNew<WContainerWidget>();
  card->addStyleClass( "LcwProviderCard" );
  if( isActive )
    card->addStyleClass( "LcwActive" );

  // ---- Header (click to expand) ----
  WContainerWidget *header = card->addNew<WContainerWidget>();
  header->addStyleClass( "LcwProviderHeader" );
  header->clicked().connect( std::bind( [this,pi](){
    if( pi < m_uiState.size() )
      m_uiState[pi].expanded = !m_uiState[pi].expanded;
    rebuildProviders();
  } ) );

  WText *chev = header->addNew<WText>( ui.expanded ? "\xE2\x96\xBC" : "\xE2\x96\xB6" ); // ▼ / ▶
  chev->addStyleClass( "LcwChevron" );

  WContainerWidget *titleStack = header->addNew<WContainerWidget>();
  titleStack->addStyleClass( "LcwProviderTitleStack" );
  const string host = host_from_url( prov.apiEndpoint );
  WText *hostLbl = titleStack->addNew<WText>( host.empty() ? WString::tr("lcw-new-provider")
                                           : WString::fromUTF8(host) );
  hostLbl->addStyleClass( "LcwProviderHost" );

  const string activeModelName = (prov.activeModelIndex < prov.models.size())
                                   ? prov.models[prov.activeModelIndex].name : string();
  WString sub = WString::tr("lcw-provider-subtitle")
                  .arg( format_label(fmt) )
                  .arg( static_cast<int>(prov.models.size()) )
                  .arg( activeModelName.empty() ? WString::tr("lcw-active-none")
                                                : WString::fromUTF8(activeModelName) );
  WText *subLbl = titleStack->addNew<WText>( sub );
  subLbl->addStyleClass( "LcwProviderSub" );

  // Active checkbox (exclusive across providers).  Stop the header's expand-click from also firing.
  WContainerWidget *activeWrap = header->addNew<WContainerWidget>();
  activeWrap->addStyleClass( "LcwHeaderActive" );
  activeWrap->clicked().preventPropagation();
  WCheckBox *activeCb = activeWrap->addNew<WCheckBox>( WString::tr("lcw-active-label") );
  activeCb->setChecked( isActive );
  activeCb->changed().connect( std::bind( [this,pi](){ setActiveProvider(pi); } ) );

  WPushButton *removeBtn = header->addNew<WPushButton>();
  removeBtn->setStyleClass( "LcwRemoveIcon Wt-icon" );
  removeBtn->setIcon( "InterSpec_resources/images/minus_min_black.svg" );
  HelpSystem::attachToolTipOn( removeBtn, WString::tr("lcw-remove-provider"), showToolTips );
  removeBtn->clicked().preventPropagation();
  removeBtn->clicked().connect( std::bind( [this,pi](){ removeProvider(pi); } ) );

  if( !ui.expanded )
    return;

  // ---- Body ----
  WContainerWidget *bodyc = card->addNew<WContainerWidget>();
  bodyc->addStyleClass( "LcwProviderBody" );

  // Endpoint
  WLabel *epLbl = bodyc->addNew<WLabel>( WString::tr("lcw-api-endpoint") );
  epLbl->addStyleClass( "LcwFieldLabel" );
  WContainerWidget *epRow = bodyc->addNew<WContainerWidget>();
  epRow->addStyleClass( "LcwEndpointRow" );
  WLineEdit *epEdit = epRow->addNew<WLineEdit>();
  epEdit->addStyleClass( "LcwInput" );
  epEdit->setText( WString::fromUTF8(prov.apiEndpoint) );
  epEdit->setPlaceholderText( WString::tr("lcw-endpoint-ph") );
  epLbl->setBuddy( epEdit );

  // Drop-down of well-known providers (from llm_model_presets.xml) to fill in the endpoint.
  if( !m_presets->providerPresets.empty() )
  {
    WComboBox *presetSelect = epRow->addNew<WComboBox>();
    presetSelect->addStyleClass( "LcwSelect LcwPresetSelect" );
    presetSelect->addItem( WString::tr("lcw-preset-ph") );
    for( const LlmModelPresets::ProviderPreset &preset : m_presets->providerPresets )
      presetSelect->addItem( WString::fromUTF8(preset.label) );
    presetSelect->setCurrentIndex( 0 );
    HelpSystem::attachToolTipOn( presetSelect, WString::tr("lcw-preset-tip"), showToolTips );
    presetSelect->activated().connect( std::bind( [this,pi,presetSelect](){
      const int idx = presetSelect->currentIndex();
      if( idx > 0 )
        applyProviderPreset( pi, static_cast<size_t>(idx - 1) );
    } ) );
  }//if( !m_presets->providerPresets.empty() )
  epEdit->changed().connect( std::bind( [this,pi,epEdit](){
    if( pi >= m_working.llmApi.providers.size() )
      return;
    ApiProvider &p = m_working.llmApi.providers[pi];
    const string newEndpoint = epEdit->text().toUTF8();
    if( newEndpoint != p.apiEndpoint )
    {
      p.apiEndpoint = newEndpoint;
      endpointChanged( pi );
    }
    rebuildProviders();  // refresh format badge / host / anthropic warnings
    updateSummary();
    updateValidation();
    refreshPreview();
  } ) );

  // Wire format row
  WContainerWidget *fmtRow = bodyc->addNew<WContainerWidget>();
  fmtRow->addStyleClass( "LcwFormatRow" );
  WText *fmtLblTxt = fmtRow->addNew<WText>( WString::tr("lcw-wire-format") );
  fmtLblTxt->addStyleClass( "LcwFieldLabelInline" );
  WText *fmtBadge = fmtRow->addNew<WText>( format_label(fmt) );
  fmtBadge->addStyleClass( "LcwBadge" );
  WText *fmtSrc = fmtRow->addNew<WText>( prov.apiFormat.has_value() ? WString::tr("lcw-fmt-source-manual")
                                                        : WString::tr("lcw-fmt-source-auto") );
  fmtSrc->addStyleClass( "LcwSubtle" );

  WContainerWidget *ovrWrap = fmtRow->addNew<WContainerWidget>();
  ovrWrap->addStyleClass( "LcwOverrideWrap" );
  ovrWrap->addNew<WText>( WString::tr("lcw-override") );
  WComboBox *ovr = ovrWrap->addNew<WComboBox>();
  ovr->addStyleClass( "LcwSelect" );
  ovr->addItem( WString::tr("lcw-fmt-auto") );             // 0 -> nullopt
  ovr->addItem( WString::tr("lcw-fmt-openai-chat") );      // 1 -> OpenAiChat
  ovr->addItem( WString::tr("lcw-fmt-openai-responses") ); // 2 -> OpenAiResponses
  ovr->addItem( WString::tr("lcw-fmt-anthropic") );        // 3 -> Anthropic
  int ovrIdx = 0;
  if( prov.apiFormat.has_value() )
  {
    switch( prov.apiFormat.value() )
    {
      case ApiFormat::OpenAiChat:      ovrIdx = 1; break;
      case ApiFormat::OpenAiResponses: ovrIdx = 2; break;
      case ApiFormat::Anthropic:       ovrIdx = 3; break;
    }
  }
  ovr->setCurrentIndex( ovrIdx );
  ovr->activated().connect( std::bind( [this,pi,ovr](){
    if( pi >= m_working.llmApi.providers.size() )
      return;
    ApiProvider &p = m_working.llmApi.providers[pi];
    switch( ovr->currentIndex() )
    {
      case 1:  p.apiFormat = ApiFormat::OpenAiChat;      break;
      case 2:  p.apiFormat = ApiFormat::OpenAiResponses; break;
      case 3:  p.apiFormat = ApiFormat::Anthropic;       break;
      default: p.apiFormat.reset();                      break;
    }
    rebuildProviders();
    updateSummary();
    updateValidation();
    refreshPreview();
  } ) );

#if( USE_NATIVE_HTTP_CLIENT )
  // "CORS fix" - one checkbox rather than a transport picker.  Which HTTP stack carries the
  //  request is an implementation detail; what the user has to decide is whether this provider is
  //  one the browser refuses to talk to.  The tooltip carries the explanation, including which
  //  backend would actually be used, so the row stays quiet until someone needs it.
  const bool nativeUsable = NativeHttp::available();

  WContainerWidget *corsRow = bodyc->addNew<WContainerWidget>();
  corsRow->addStyleClass( "LcwFormatRow" );

  WCheckBox *corsCb = corsRow->addNew<WCheckBox>( WString::tr("lcw-cors-fix") );
  corsCb->addStyleClass( "LcwCheck" );
  corsCb->setChecked( resolvedTransport(pi) == LlmConfig::LlmApi::HttpBackend::Native );

  if( nativeUsable )
  {
    HelpSystem::attachToolTipOn( corsCb, WString::tr("lcw-cors-fix-tip")
                          .arg( WString::fromUTF8(NativeHttp::backendName()) ), showToolTips );
  }else
  {
    // Compiled in, but not usable - a Wt built without SSL cannot do https at all.  Leave the
    //  box visible so the reason is discoverable, but only lock it when it is not already ticked:
    //  a config carrying httpBackend="native" must stay correctable from here.
    //  (When the option is compiled out entirely this whole row is absent, not disabled.)
    corsCb->setEnabled( corsCb->isChecked() );
    HelpSystem::attachToolTipOn( corsCb, WString::tr("lcw-cors-fix-unavail")
                          .arg( WString::fromUTF8(NativeHttp::backendName()) ), showToolTips );
  }

  corsCb->changed().connect( std::bind( [this,pi,corsCb](){
    if( pi >= m_working.llmApi.providers.size() )
      return;
    ApiProvider &p = m_working.llmApi.providers[pi];

    if( corsCb->isChecked() )
    {
      p.httpBackend = LlmConfig::LlmApi::HttpBackend::Native;
    }else if( m_working.llmApi.httpBackend.value_or(LlmConfig::LlmApi::HttpBackend::Browser)
              == LlmConfig::LlmApi::HttpBackend::Native )
    {
      // An <HttpBackend>native</HttpBackend> default would otherwise re-enable it behind the
      //  user's back, leaving the box unchecked but the behaviour on.  Pin it off explicitly.
      p.httpBackend = LlmConfig::LlmApi::HttpBackend::Browser;
    }else
    {
      p.httpBackend.reset();   // inherit; keeps the file free of redundant attributes
    }

    updateValidation();
    refreshPreview();
  } ) );
#endif //USE_NATIVE_HTTP_CLIENT

  // Bearer token row
  WLabel *tokLbl = bodyc->addNew<WLabel>( WString::tr("lcw-bearer-token") );
  tokLbl->addStyleClass( "LcwFieldLabel" );
  WContainerWidget *tokRow = bodyc->addNew<WContainerWidget>();
  tokRow->addStyleClass( "LcwTokenRow" );
  // Our own Show/Hide button, rather than WPasswordEdit's reveal button, as that can't be used from
  //  the keyboard, and its icon doesn't follow the color theme.
  WPasswordEdit *tokEdit = tokRow->addNew<WPasswordEdit>();
  tokEdit->setNativeControl( true );  // a plain password input, without WPasswordEdit's validator
  tokEdit->addStyleClass( "LcwInput LcwMono" );
  setPasswordTextVisible( tokEdit, ui.tokenRevealed );
  tokEdit->setText( WString::fromUTF8(prov.bearerToken) );
  tokEdit->setPlaceholderText( WString::tr("lcw-token-ph") );
  tokEdit->changed().connect( std::bind( [this,pi,tokEdit](){
    if( pi >= m_working.llmApi.providers.size() )
      return;
    m_working.llmApi.providers[pi].bearerToken = tokEdit->text().toUTF8();
    updateValidation();
    refreshPreview();
  } ) );
  WPushButton *revealBtn = tokRow->addNew<WPushButton>( ui.tokenRevealed ? WString::tr("lcw-hide")
                                                             : WString::tr("lcw-show") );
  revealBtn->clicked().connect( std::bind( [this,pi,tokEdit,revealBtn](){
    if( pi >= m_uiState.size() )
      return;
    m_uiState[pi].tokenRevealed = !m_uiState[pi].tokenRevealed;
    setPasswordTextVisible( tokEdit, m_uiState[pi].tokenRevealed );
    revealBtn->setText( m_uiState[pi].tokenRevealed ? WString::tr("lcw-hide") : WString::tr("lcw-show") );
  } ) );
  WPushButton *fetchBtn = tokRow->addNew<WPushButton>( ui.fetchInProgress ? WString::tr("lcw-fetching")
                                                              : WString::tr("lcw-fetch-models") );
  if( ui.fetchInProgress )
    fetchBtn->disable();
  fetchBtn->clicked().connect( std::bind( [this,pi](){ requestFetchModels(pi); } ) );

  if( isPlaceholderToken( prov.bearerToken ) )
  {
    WText *tokWarn = bodyc->addNew<WText>( WString::tr("lcw-token-warn") );
    tokWarn->addStyleClass( "LcwWarn" );
  }
  if( !ui.fetchStatusMsg.empty() )
  {
    WText *fetchMsg = bodyc->addNew<WText>( ui.fetchStatusMsg );
    fetchMsg->addStyleClass( ui.fetchOk ? "LcwFetchOk" : "LcwFetchErr" );
  }

  // Optional banner shown above the assistant's input field while this provider is active
  WLabel *bannerLbl = bodyc->addNew<WLabel>( WString::tr("lcw-banner") );
  bannerLbl->addStyleClass( "LcwFieldLabel" );
  WLineEdit *bannerEdit = bodyc->addNew<WLineEdit>();
  bannerEdit->addStyleClass( "LcwInput" );
  bannerEdit->setText( WString::fromUTF8(prov.banner) );
  bannerEdit->setPlaceholderText( WString::tr("lcw-banner-ph") );
  bannerLbl->setBuddy( bannerEdit );
  HelpSystem::attachToolTipOn( bannerEdit, WString::tr("lcw-banner-tip"), showToolTips );
  bannerEdit->changed().connect( std::bind( [this,pi,bannerEdit](){
    if( pi >= m_working.llmApi.providers.size() )
      return;
    string banner = bannerEdit->text().toUTF8();
    SpecUtils::trim( banner );
    m_working.llmApi.providers[pi].banner = banner;
    refreshPreview();
  } ) );

  // Models subsection
  WContainerWidget *modelsHeader = bodyc->addNew<WContainerWidget>();
  modelsHeader->addStyleClass( "LcwSectionHeader LcwModelsHeader" );
  WText *modelsLbl = modelsHeader->addNew<WText>( WString::tr("lcw-models")
                                  .arg( static_cast<int>(prov.models.size()) ) );
  modelsLbl->addStyleClass( "LcwSectionLabel" );
  WPushButton *addModelBtn = modelsHeader->addNew<WPushButton>( WString::tr("lcw-add-model") );
  addModelBtn->addStyleClass( "LinkBtn" );
  addModelBtn->clicked().connect( std::bind( [this,pi](){ addModel(pi); } ) );

  if( prov.models.empty() )
  {
    WText *noModels = bodyc->addNew<WText>( WString::tr("lcw-no-models") );
    noModels->addStyleClass( "LcwNoModels" );
  }else
  {
    WContainerWidget *modelsList = bodyc->addNew<WContainerWidget>();
    modelsList->addStyleClass( "LcwModelsList" );
    for( size_t mi = 0; mi < prov.models.size(); ++mi )
      buildModelEditor( modelsList, pi, mi );
  }
}//buildProviderCard()


void LlmConfigWindow::buildModelEditor( WContainerWidget *parent, const size_t pi, const size_t mi )
{
  const bool showToolTips = m_interspec
         ? UserPreferences::preferenceValue<bool>( "ShowTooltips", m_interspec ) : true;
  const ApiProvider &prov = m_working.llmApi.providers[pi];
  const ModelInfo &m = prov.models[mi];
  const ProviderUiState &ui = m_uiState[pi];
  const ApiFormat fmt = resolvedFormat( pi );
  const bool isActive = (mi == prov.activeModelIndex);

  WContainerWidget *card = parent->addNew<WContainerWidget>();
  card->addStyleClass( "LcwModelCard" );
  if( isActive )
    card->addStyleClass( "LcwActive" );

  // Row 1: active + name + remove
  WContainerWidget *row1 = card->addNew<WContainerWidget>();
  row1->addStyleClass( "LcwModelRow1" );

  WCheckBox *activeCb = row1->addNew<WCheckBox>( WString::tr("lcw-active-label") );
  activeCb->setChecked( isActive );
  activeCb->changed().connect( std::bind( [this,pi,mi](){ setActiveModel(pi,mi); } ) );

  WContainerWidget *nameWrap = row1->addNew<WContainerWidget>();
  nameWrap->addStyleClass( "LcwModelNameWrap" );

  // Quick-pick of fetched model ids (optional convenience), then the free-text name field.
  if( !ui.discoveredModelIds.empty() )
  {
    WComboBox *pick = nameWrap->addNew<WComboBox>();
    pick->addStyleClass( "LcwSelect" );
    pick->addItem( WString::tr("lcw-select-model") );
    for( const string &id : ui.discoveredModelIds )
      pick->addItem( WString::fromUTF8(id) );
    pick->setCurrentIndex( 0 );
    pick->activated().connect( std::bind( [this,pi,mi,pick](){
      const int idx = pick->currentIndex();
      if( idx <= 0 || pi >= m_working.llmApi.providers.size() )
        return;
      ApiProvider &p = m_working.llmApi.providers[pi];
      if( mi >= p.models.size() || (idx-1) >= static_cast<int>(m_uiState[pi].discoveredModelIds.size()) )
        return;
      p.models[mi].name = m_uiState[pi].discoveredModelIds[idx-1];
      applyModelDefaults( pi, mi );
      rebuildProviders();
      updateSummary();
      updateValidation();
      refreshPreview();
    } ) );
  }

  WLineEdit *nameEdit = nameWrap->addNew<WLineEdit>();
  nameEdit->addStyleClass( "LcwInput LcwMono" );
  nameEdit->setText( WString::fromUTF8(m.name) );
  nameEdit->setPlaceholderText( WString::tr("lcw-model-name-ph") );
  nameEdit->changed().connect( std::bind( [this,pi,mi,nameEdit](){
    if( pi >= m_working.llmApi.providers.size() || mi >= m_working.llmApi.providers[pi].models.size() )
      return;
    ModelInfo &model = m_working.llmApi.providers[pi].models[mi];
    string newName = nameEdit->text().toUTF8();
    SpecUtils::trim( newName );
    const bool nameChanged = (newName != model.name);
    model.name = newName;
    if( nameChanged )
      applyModelDefaults( pi, mi );
    rebuildProviders();  // refresh subtitle / summary, and any filled-in defaults
    updateSummary();
    updateValidation();
    refreshPreview();
  } ) );

  WPushButton *removeBtn = row1->addNew<WPushButton>();
  removeBtn->setStyleClass( "LcwRemoveIcon Wt-icon" );
  removeBtn->setIcon( "InterSpec_resources/images/minus_min_black.svg" );
  HelpSystem::attachToolTipOn( removeBtn, WString::tr("lcw-remove-model"), showToolTips );
  removeBtn->clicked().connect( std::bind( [this,pi,mi](){ removeModel(pi,mi); } ) );

  // A note that the capability fields were just filled in from known defaults; removed once the
  //  user edits one of those fields.
  WText *defaultsHint = nullptr;
  if( ui.defaultsAppliedFor.count( mi ) )
  {
    defaultsHint = card->addNew<WText>( WString::tr("lcw-defaults-applied").arg( WString::fromUTF8(m.name) ) );
    defaultsHint->addStyleClass( "LcwHint LcwDefaultsHint" );
  }else if( !m.name.empty() && !ui.discoveredCaps.count( m.name )
            && !m_presets->defaultsFor( m.name, prov.apiEndpoint ).has_value() )
  {
    WText *unknownHint = card->addNew<WText>( WString::tr("lcw-model-unknown") );
    unknownHint->addStyleClass( "LcwHint LcwDefaultsHint" );
  }

  const auto clearDefaultsHint = [this,pi,mi,defaultsHint](){
    if( pi < m_uiState.size() )
      m_uiState[pi].defaultsAppliedFor.erase( mi );
    if( defaultsHint )
      defaultsHint->setHidden( true );
  };

  // Row 2: max tokens / context limit / temperature
  WContainerWidget *grid = card->addNew<WContainerWidget>();
  grid->addStyleClass( "LcwNumGrid" );

  auto makeNumField = [this,grid]( const WString &label, const WString &ph, const string &val,
                                   std::function<void(WLineEdit *)> onChange ) -> WLineEdit *
  {
    WContainerWidget *cell = grid->addNew<WContainerWidget>();
    cell->addStyleClass( "LcwNumCell" );
    cell->addNew<WText>( label );
    WLineEdit *edit = cell->addNew<WLineEdit>();
    edit->addStyleClass( "LcwNumInput" );
    edit->setPlaceholderText( ph );
    edit->setText( WString::fromUTF8(val) );
    edit->changed().connect( std::bind( [edit,onChange](){ onChange(edit); } ) );
    return edit;
  };

  // The full number is shown after entering, e.g., "128k".  If it is not a number of tokens, the user is told, and `value` is kept.
  const auto readTokenCount = []( WLineEdit *e, int &value ){
    const string text = SpecUtils::trim_copy( e->text().toUTF8() );
    const std::optional<int> entered = text.empty() ? std::optional<int>( 0 )
                                         : LlmConfig::tokenCountFromText( PhysicalUnitsLocalized::removeTypedThousandsCommas( text ) );
    if( entered && (*entered >= 0) )
      value = *entered;
    else
      passMessage( WString::tr("lcw-bad-token-count").arg( Wt::Utils::htmlEncode(text) ), WarningWidget::WarningMsgHigh );
    e->setText( WString::fromUTF8( value > 0 ? std::to_string(value) : string() ) );
  };//readTokenCount

  makeNumField( WString::tr("lcw-max-tokens"), WString::tr("lcw-api-default"),
    (m.maxTokens > 0 ? std::to_string(m.maxTokens) : string()),
    [this,pi,mi,clearDefaultsHint,readTokenCount]( WLineEdit *e ){
      if( pi >= m_working.llmApi.providers.size() || mi >= m_working.llmApi.providers[pi].models.size() )
        return;
      clearDefaultsHint();
      ModelInfo &mm = m_working.llmApi.providers[pi].models[mi];
      const bool wasAnthroErr = (resolvedFormat(pi) == ApiFormat::Anthropic) && (mm.maxTokens <= 0);
      readTokenCount( e, mm.maxTokens );
      const bool nowAnthroErr = (resolvedFormat(pi) == ApiFormat::Anthropic) && (mm.maxTokens <= 0);
      updateValidation();
      refreshPreview();
      // The per-model "Anthropic requires Max tokens" inline warning is only (re)drawn on a rebuild;
      // rebuild only when that state actually flips so typing in other fields isn't disrupted.
      if( wasAnthroErr != nowAnthroErr )
        rebuildProviders();
    } );

  makeNumField( WString::tr("lcw-context-limit"), WString::tr("lcw-api-default"),
    (m.contextLengthLimit > 0 ? std::to_string(m.contextLengthLimit) : string()),
    [this,pi,mi,clearDefaultsHint,readTokenCount]( WLineEdit *e ){
      if( pi >= m_working.llmApi.providers.size() || mi >= m_working.llmApi.providers[pi].models.size() )
        return;
      clearDefaultsHint();
      readTokenCount( e, m_working.llmApi.providers[pi].models[mi].contextLengthLimit );
      updateValidation();
      refreshPreview();
    } );

  makeNumField( WString::tr("lcw-temperature"), WString::tr("lcw-default"),
    (m.temperature.has_value() ? SpecUtils::printCompact(m.temperature.value(), 6) : string()),
    [this,pi,mi]( WLineEdit *e ){
      if( pi >= m_working.llmApi.providers.size() || mi >= m_working.llmApi.providers[pi].models.size() )
        return;
      std::optional<double> &temperature = m_working.llmApi.providers[pi].models[mi].temperature;
      const string text = SpecUtils::trim_copy( e->text().toUTF8() );
      double v = 0.0;
      if( text.empty() )
        temperature.reset();
      else if( XmlUtils::parse_number( text, v ) )
        temperature = std::min( 2.0, std::max(0.0, v) );
      else
        passMessage( WString::tr("lcw-bad-temperature").arg( Wt::Utils::htmlEncode(text) ), WarningWidget::WarningMsgHigh );
      e->setText( WString::fromUTF8( temperature.has_value() ? SpecUtils::printCompact(*temperature, 6) : string() ) );
      refreshPreview();
    } );

  // Row 3: supports images / force tool / reasoning / model tier
  WContainerWidget *row3 = card->addNew<WContainerWidget>();
  row3->addStyleClass( "LcwModelRow3" );

  WCheckBox *imgCb = row3->addNew<WCheckBox>( WString::tr("lcw-supports-images") );
  imgCb->setChecked( m.supportsImages );
  imgCb->changed().connect( std::bind( [this,pi,mi,imgCb,clearDefaultsHint](){
    if( pi < m_working.llmApi.providers.size() && mi < m_working.llmApi.providers[pi].models.size() )
    {
      clearDefaultsHint();
      m_working.llmApi.providers[pi].models[mi].supportsImages = imgCb->isChecked();
      updateValidation();
      refreshPreview();
    }
  } ) );

  WCheckBox *toolCb = row3->addNew<WCheckBox>( WString::tr("lcw-force-tool") );
  toolCb->setChecked( m.requireToolInStateMachine );
  HelpSystem::attachToolTipOn( toolCb, WString::tr("lcw-force-tool-tip"), showToolTips );
  toolCb->changed().connect( std::bind( [this,pi,mi,toolCb,clearDefaultsHint](){
    if( pi < m_working.llmApi.providers.size() && mi < m_working.llmApi.providers[pi].models.size() )
    {
      clearDefaultsHint();
      m_working.llmApi.providers[pi].models[mi].requireToolInStateMachine = toolCb->isChecked();
      refreshPreview();
    }
  } ) );

  WContainerWidget *reasonWrap = row3->addNew<WContainerWidget>();
  reasonWrap->addStyleClass( "LcwReasonWrap" );
  reasonWrap->addNew<WText>( WString::tr("lcw-reasoning") );
  WComboBox *reason = reasonWrap->addNew<WComboBox>();
  reason->addStyleClass( "LcwSelect" );
  reason->addItem( WString::tr("lcw-reasoning-off") );
  reason->addItem( WString::tr("lcw-reasoning-on") );
  reason->addItem( WString::tr("lcw-reasoning-low") );
  reason->addItem( WString::tr("lcw-reasoning-medium") );
  reason->addItem( WString::tr("lcw-reasoning-high") );
  reason->setCurrentIndex( reasoning_to_index( m.reasoning ) );
  reason->activated().connect( std::bind( [this,pi,mi,reason,clearDefaultsHint](){
    if( pi < m_working.llmApi.providers.size() && mi < m_working.llmApi.providers[pi].models.size() )
    {
      clearDefaultsHint();
      m_working.llmApi.providers[pi].models[mi].reasoning = index_to_reasoning( reason->currentIndex() );
      updateValidation();
      refreshPreview();
    }
  } ) );

  WContainerWidget *tierWrap = row3->addNew<WContainerWidget>();
  tierWrap->addStyleClass( "LcwReasonWrap" );
  tierWrap->addNew<WText>( WString::tr("lcw-tier") );
  WComboBox *tierCombo = tierWrap->addNew<WComboBox>();
  tierCombo->addStyleClass( "LcwSelect" );
  {// Begin show what "Auto" resolves to for this model
    ModelInfo autoModel = m;
    autoModel.modelTier = ModelTier::Auto;
    const ModelTier autoTier = m_presets->tierFor( autoModel, prov.apiEndpoint );
    tierCombo->addItem( WString::tr("lcw-tier-auto").arg( tier_label( autoTier ) ) );
  }// End show what "Auto" resolves to for this model
  tierCombo->addItem( tier_label( ModelTier::Small ) );
  tierCombo->addItem( tier_label( ModelTier::Medium ) );
  tierCombo->addItem( tier_label( ModelTier::Frontier ) );
  tierCombo->setCurrentIndex( tier_to_index( m.modelTier ) );
  HelpSystem::attachToolTipOn( tierCombo, WString::tr("lcw-tier-tip"), showToolTips );
  tierCombo->activated().connect( std::bind( [this,pi,mi,tierCombo](){
    if( pi < m_working.llmApi.providers.size() && mi < m_working.llmApi.providers[pi].models.size() )
    {
      m_working.llmApi.providers[pi].models[mi].modelTier = index_to_tier( tierCombo->currentIndex() );
      refreshPreview();
    }
  } ) );

  // Anthropic requires MaxTokens
  if( (fmt == ApiFormat::Anthropic) && (m.maxTokens <= 0) )
  {
    WText *needMax = card->addNew<WText>( WString::tr("lcw-anthropic-needs-max") );
    needMax->addStyleClass( "LcwError LcwModelError" );
  }

  // Settings known not to work with this model; kept current by updateValidation().
  WContainerWidget *warnArea = card->addNew<WContainerWidget>();
  warnArea->addStyleClass( "LcwModelWarnings" );
  m_modelWarnAreas[{pi, mi}] = warnArea;
  fillModelWarnings( warnArea, pi, mi );
}//buildModelEditor()


std::vector<WString> LlmConfigWindow::modelCompatibilityIssues( const size_t pi, const size_t mi ) const
{
  vector<WString> issues;
  if( (pi >= m_working.llmApi.providers.size()) || (mi >= m_working.llmApi.providers[pi].models.size()) )
    return issues;

  const ApiProvider &p = m_working.llmApi.providers[pi];
  const ModelInfo &m = p.models[mi];
  if( m.name.empty() )
    return issues;

  const std::optional<LlmModelPresets::ModelDefaults> table = m_presets->defaultsFor( m.name, p.apiEndpoint );
  const LlmModelPresets::ModelDefaults *fetched = nullptr;
  if( pi < m_uiState.size() )
  {
    const auto iter = m_uiState[pi].discoveredCaps.find( m.name );
    if( iter != end(m_uiState[pi].discoveredCaps) )
      fetched = &iter->second;
  }

  const LlmModelPresets::ModelDefaults known
                 = LlmModelPresets::ModelDefaults::combine( table ? &table.value() : nullptr, fetched );

  const std::variant<bool,LlmConfig::LlmApi::ReasoningEffort> noReasoning = false;
  if( (known.reasoning == noReasoning) && (m.reasoning != noReasoning) )
    issues.push_back( WString::tr("lcw-compat-reasoning") );

  if( (known.supportsImages == false) && m.supportsImages )
    issues.push_back( WString::tr("lcw-compat-images") );

  // The table's token counts are only suggestions, so only the provider's reported limits count.
  if( fetched && fetched->maxTokens.has_value() && (m.maxTokens > fetched->maxTokens.value()) )
    issues.push_back( WString::tr("lcw-compat-max-tokens").arg( fetched->maxTokens.value() ) );

  if( fetched && fetched->contextLengthLimit.has_value() && (m.contextLengthLimit > fetched->contextLengthLimit.value()) )
    issues.push_back( WString::tr("lcw-compat-context").arg( fetched->contextLengthLimit.value() ) );

  if( known.requiredFormat.has_value() && (known.requiredFormat.value() != resolvedFormat( pi )) )
    issues.push_back( WString::tr("lcw-compat-format").arg( format_label( known.requiredFormat.value() ) ) );

  return issues;
}//modelCompatibilityIssues(...)


void LlmConfigWindow::fillModelWarnings( WContainerWidget *area, const size_t pi, const size_t mi ) const
{
  if( !area )
    return;

  area->clear();
  for( const WString &issue : modelCompatibilityIssues( pi, mi ) )
  {
    WText *txt = area->addNew<WText>( issue );
    txt->addStyleClass( "LcwWarn LcwModelWarn" );
  }
  area->setHidden( !area->count() );
}//fillModelWarnings(...)


LlmConfig::LlmApi::ApiFormat LlmConfigWindow::resolvedFormat( const size_t pi ) const
{
  const ApiProvider &p = m_working.llmApi.providers[pi];
  return p.apiFormat.value_or( LlmConfig::LlmApi::detectApiFormat( p.apiEndpoint ) );
}//resolvedFormat()


#if( USE_NATIVE_HTTP_CLIENT )
LlmConfig::LlmApi::HttpBackend LlmConfigWindow::resolvedTransport( const size_t pi ) const
{
  // Same precedence as LlmApi::httpTransport(), but for an arbitrary provider rather than the
  //  active one - the settings dialog shows every provider's state at once.
  const ApiProvider &p = m_working.llmApi.providers[pi];
  if( p.httpBackend.has_value()
     && (p.httpBackend.value() != LlmConfig::LlmApi::HttpBackend::Auto) )
    return p.httpBackend.value();

  if( m_working.llmApi.httpBackend.has_value()
     && (m_working.llmApi.httpBackend.value() != LlmConfig::LlmApi::HttpBackend::Auto) )
    return m_working.llmApi.httpBackend.value();

  return LlmConfig::LlmApi::HttpBackend::Browser;
}//resolvedTransport()
#endif //USE_NATIVE_HTTP_CLIENT


void LlmConfigWindow::addProvider()
{
  ApiProvider prov;
  prov.models.push_back( ModelInfo() );
  m_working.llmApi.providers.push_back( std::move(prov) );
  m_uiState.push_back( ProviderUiState() );
  m_uiState.back().expanded = true;
  rebuildProviders();
  updateSummary();
  updateValidation();
  refreshPreview();
}//addProvider()


void LlmConfigWindow::removeProvider( const size_t pi )
{
  if( pi >= m_working.llmApi.providers.size() )
    return;
  m_working.llmApi.providers.erase( m_working.llmApi.providers.begin() + pi );
  if( pi < m_uiState.size() )
    m_uiState.erase( m_uiState.begin() + pi );

  // Keep activeProviderIndex valid.
  if( m_working.llmApi.providers.empty() )
    m_working.llmApi.activeProviderIndex = 0;
  else if( m_working.llmApi.activeProviderIndex >= m_working.llmApi.providers.size() )
    m_working.llmApi.activeProviderIndex = m_working.llmApi.providers.size() - 1;
  else if( m_working.llmApi.activeProviderIndex > pi )
    m_working.llmApi.activeProviderIndex -= 1;

  rebuildProviders();
  updateSummary();
  updateValidation();
  refreshPreview();
}//removeProvider()


void LlmConfigWindow::setActiveProvider( const size_t pi )
{
  if( pi < m_working.llmApi.providers.size() )
    m_working.llmApi.activeProviderIndex = pi;
  rebuildProviders();   // re-checks exactly one box, restyles cards
  updateSummary();
  updateValidation();
  refreshPreview();
}//setActiveProvider()


void LlmConfigWindow::addModel( const size_t pi )
{
  if( pi >= m_working.llmApi.providers.size() )
    return;
  m_working.llmApi.providers[pi].models.push_back( ModelInfo() );
  rebuildProviders();
  updateValidation();
  refreshPreview();
}//addModel()


void LlmConfigWindow::removeModel( const size_t pi, const size_t mi )
{
  if( pi >= m_working.llmApi.providers.size() )
    return;
  ApiProvider &p = m_working.llmApi.providers[pi];
  if( mi >= p.models.size() )
    return;
  p.models.erase( p.models.begin() + mi );
  if( pi < m_uiState.size() )
    m_uiState[pi].defaultsAppliedFor.clear();  // indices have shifted; just drop the hints
  if( p.models.empty() )
    p.activeModelIndex = 0;
  else if( p.activeModelIndex >= p.models.size() )
    p.activeModelIndex = p.models.size() - 1;
  else if( p.activeModelIndex > mi )
    p.activeModelIndex -= 1;

  // The judge model (judge="true", for benchmarks) has no UI, but must keep pointing at the same model.
  if( p.judgeModelIndex.has_value() )
  {
    if( p.judgeModelIndex.value() == mi )
      p.judgeModelIndex.reset();
    else if( p.judgeModelIndex.value() > mi )
      p.judgeModelIndex = p.judgeModelIndex.value() - 1;
  }

  rebuildProviders();
  updateSummary();
  updateValidation();
  refreshPreview();
}//removeModel()


void LlmConfigWindow::applyProviderPreset( const size_t pi, const size_t presetIndex )
{
  if( (pi >= m_working.llmApi.providers.size()) || (presetIndex >= m_presets->providerPresets.size()) )
    return;

  const LlmModelPresets::ProviderPreset &preset = m_presets->providerPresets[presetIndex];
  ApiProvider &p = m_working.llmApi.providers[pi];

  // The preset fully describes the endpoint, so also reset any wire-format/transport override left
  //  from a previous endpoint.
  p.apiEndpoint = preset.endpoint;
  p.apiFormat = preset.apiFormat;
#if( USE_NATIVE_HTTP_CLIENT )
  p.httpBackend = preset.httpBackend;
#endif

  endpointChanged( pi );

  // Fill in the suggested model only if the user has not named any model yet.
  const bool noModelNames = std::all_of( begin(p.models), end(p.models),
                                         []( const ModelInfo &m ){ return m.name.empty(); } );
  if( noModelNames && !preset.suggestedModel.empty() )
  {
    if( p.models.empty() )
      p.models.push_back( ModelInfo() );
    p.models[0].name = preset.suggestedModel;
    applyModelDefaults( pi, 0 );
  }

  rebuildProviders();
  updateSummary();
  updateValidation();
  refreshPreview();
}//applyProviderPreset(...)


void LlmConfigWindow::endpointChanged( const size_t pi )
{
  if( (pi >= m_working.llmApi.providers.size()) || (pi >= m_uiState.size()) )
    return;

  // Models fetched from the previous endpoint no longer apply.
  ProviderUiState &ui = m_uiState[pi];
  ui.discoveredModelIds.clear();
  ui.discoveredCaps.clear();
  ui.fetchStatusMsg = WString();

  // Defaults can depend on the endpoint (e.g., Ask Sage's lower output limits), so refresh them for
  //  models whose settings came from defaults - but not ones the user has since edited.
  const std::set<size_t> fromDefaults = ui.defaultsAppliedFor;
  for( const size_t mi : fromDefaults )
    applyModelDefaults( pi, mi );
}//endpointChanged(...)


bool LlmConfigWindow::applyModelDefaults( const size_t pi, const size_t mi )
{
  if( (pi >= m_working.llmApi.providers.size()) || (pi >= m_uiState.size())
      || (mi >= m_working.llmApi.providers[pi].models.size()) )
    return false;

  ProviderUiState &ui = m_uiState[pi];
  ModelInfo &model = m_working.llmApi.providers[pi].models[mi];

  const string &endpoint = m_working.llmApi.providers[pi].apiEndpoint;
  const std::optional<LlmModelPresets::ModelDefaults> table = m_presets->defaultsFor( model.name, endpoint );
  const auto fetchedIter = ui.discoveredCaps.find( model.name );
  const LlmModelPresets::ModelDefaults *fetched
                           = (fetchedIter == end(ui.discoveredCaps)) ? nullptr : &fetchedIter->second;

  const LlmModelPresets::ModelDefaults defaults
                 = LlmModelPresets::ModelDefaults::combine( table ? &table.value() : nullptr, fetched );
  if( defaults.empty() )
  {
    // Settings filled in for the previous name do not apply to an unknown model; go back to the
    //  plain defaults, rather than, e.g., sending reasoning settings the model may reject.
    if( ui.defaultsAppliedFor.erase( mi ) )
    {
      const ModelInfo blank;
      model.supportsImages = blank.supportsImages;
      model.reasoning = blank.reasoning;
      model.maxTokens = blank.maxTokens;
      model.contextLengthLimit = blank.contextLengthLimit;
      model.requireToolInStateMachine = blank.requireToolInStateMachine;
    }
    return false;
  }

  defaults.applyTo( model );
  ui.defaultsAppliedFor.insert( mi );
  return true;
}//applyModelDefaults(...)


void LlmConfigWindow::setActiveModel( const size_t pi, const size_t mi )
{
  if( pi >= m_working.llmApi.providers.size() )
    return;
  ApiProvider &p = m_working.llmApi.providers[pi];
  if( mi < p.models.size() )
    p.activeModelIndex = mi;
  rebuildProviders();
  updateSummary();
  updateValidation();
  refreshPreview();
}//setActiveModel()


void LlmConfigWindow::updateSummary()
{
  if( !m_activeSummary )
    return;

  WString summary = WString::tr("lcw-active-none");
  if( m_working.llmApi.activeProviderIndex < m_working.llmApi.providers.size() )
  {
    const ApiProvider &p = m_working.llmApi.providers[m_working.llmApi.activeProviderIndex];
    const string host = host_from_url( p.apiEndpoint );
    string model;
    if( p.activeModelIndex < p.models.size() )
      model = p.models[p.activeModelIndex].name;
    if( !host.empty() || !model.empty() )
      summary = WString::tr("lcw-active-fmt")
                  .arg( host.empty() ? WString::tr("lcw-new-provider") : WString::fromUTF8(host) )
                  .arg( model.empty() ? WString::tr("lcw-active-none") : WString::fromUTF8(model) );
  }

  m_activeSummary->setText( WString::tr("lcw-active-prefix").arg( summary ) );
}//updateSummary()


void LlmConfigWindow::updateValidation()
{
  if( !m_validationSummary )
    return;

  // Hard errors make the file un-loadable; disable Accept.
  bool blocking = m_working.llmApi.providers.empty();
  for( const ApiProvider &p : m_working.llmApi.providers )
    blocking = blocking || p.models.empty();

  // Soft warnings (non-blocking; mirror the loader's warnings).
  vector<WString> warnings;
  if( m_working.llmApi.activeProviderIndex < m_working.llmApi.providers.size() )
  {
    const size_t pi = m_working.llmApi.activeProviderIndex;
    const ApiProvider &p = m_working.llmApi.providers[pi];
    if( p.apiEndpoint.empty() )
      warnings.push_back( WString::tr("lcw-warn-endpoint-empty") );
    if( isPlaceholderToken(p.bearerToken) )
      warnings.push_back( WString::tr("lcw-warn-token-placeholder") );
    if( p.activeModelIndex < p.models.size() )
    {
      const ModelInfo &am = p.models[p.activeModelIndex];
      if( am.name.empty() )
        warnings.push_back( WString::tr("lcw-warn-model-empty") );
      if( (resolvedFormat(pi) == ApiFormat::Anthropic) && (am.maxTokens <= 0) )
        warnings.push_back( WString::tr("lcw-warn-anthropic-max") );
    }
  }
#if( MCP_ENABLE_AUTH )
  if( m_working.mcpServer.enabled
     && (m_working.mcpServer.bearerToken == LlmConfig::McpServer::sm_invalid_bearer_token) )
  {
    warnings.push_back( WString::tr("lcw-warn-mcp-token") );
  }
  if( m_mcpTokenWarn )
    m_mcpTokenWarn->setHidden( m_working.mcpServer.bearerToken != LlmConfig::McpServer::sm_invalid_bearer_token );
#endif

#if( USE_NATIVE_HTTP_CLIENT )
  // A bad path here otherwise surfaces only as a TLS failure at request time, with nothing
  //  pointing back at the setting that caused it.
  if( !m_working.llmApi.httpCaBundlePath.empty()
     && !SpecUtils::is_file( m_working.llmApi.httpCaBundlePath )
     && !SpecUtils::is_directory( m_working.llmApi.httpCaBundlePath ) )
    warnings.push_back( WString::tr("lcw-warn-ca-missing") );

  if( !m_working.llmApi.httpProxyUrl.empty() && !NativeHttp::supportsProxyOverride() )
    warnings.push_back( WString::tr("lcw-warn-proxy-unsupported") );
#endif

  // Settings known not to work with a model, for every model (switching models is a click away).
  for( size_t pi = 0; pi < m_working.llmApi.providers.size(); ++pi )
  {
    const ApiProvider &p = m_working.llmApi.providers[pi];
    for( size_t mi = 0; mi < p.models.size(); ++mi )
    {
      for( const WString &issue : modelCompatibilityIssues( pi, mi ) )
        warnings.push_back( WString::tr("lcw-warn-model-compat").arg( WString::fromUTF8(p.models[mi].name) ).arg( issue ) );

      const auto areaIter = m_modelWarnAreas.find( {pi, mi} );
      if( areaIter != end(m_modelWarnAreas) )
        fillModelWarnings( areaIter->second, pi, mi );
    }
  }//for( loop over providers )

  m_validationSummary->removeStyleClass( "LcwValidOk" );
  m_validationSummary->removeStyleClass( "LcwValidWarn" );
  if( warnings.empty() )
  {
    m_validationSummary->setText( WString::tr("lcw-config-valid") );
    m_validationSummary->addStyleClass( "LcwValidOk" );
    m_validationSummary->setToolTip( WString() );
  }else
  {
    m_validationSummary->setText( WString::tr("lcw-to-review").arg(static_cast<int>(warnings.size())) );
    m_validationSummary->addStyleClass( "LcwValidWarn" );
    WString tip;
    for( size_t i = 0; i < warnings.size(); ++i )
      tip += (i ? WString::fromUTF8("\n") : WString()) + warnings[i];
    m_validationSummary->setToolTip( tip );
  }

  if( m_acceptBtn )
  {
    const bool enable = !blocking && !m_writableDir.empty() && m_saveBlockedReason.empty();
    m_acceptBtn->setEnabled( enable );
    if( !m_saveBlockedReason.empty() )
      m_acceptBtn->setToolTip( m_saveBlockedReason );
    else if( blocking )
      m_acceptBtn->setToolTip( WString::tr("lcw-blocking-tip") );
    else if( m_writableDir.empty() )
      m_acceptBtn->setToolTip( WString::tr("lcw-save-unavailable") );
    else
      m_acceptBtn->setToolTip( WString() );
  }
}//updateValidation()


void LlmConfigWindow::refreshPreview()
{
  if( m_showXml && m_previewPre )
    m_previewPre->setText( WString::fromUTF8( LlmConfig::toXmlString( m_working ) ) );
}//refreshPreview()


void LlmConfigWindow::togglePreviewXml()
{
  m_showXml = !m_showXml;
  if( m_previewContainer )
    m_previewContainer->setHidden( !m_showXml );
  if( m_previewToggle )
    m_previewToggle->setText( m_showXml ? WString::tr("lcw-hide-xml") : WString::tr("lcw-preview-xml") );
  refreshPreview();
}//togglePreviewXml()


// ---------------- Fetch models ----------------

void LlmConfigWindow::installFetchJs()
{
  if( m_fetchJsInstalled )
    return;
  m_fetchJsInstalled = true;

  const string emit = m_fetchModelsResult->createCall( {"payload"} );

  // `deliver` is guarded so the timeout and the (aborted) fetch can't both report a result.
  const string js =
    "window.llmFetchModels = function(reqId, url, headersJson){"
      "var headers={};try{headers=JSON.parse(headersJson);}catch(e){}"
      "var done=false;"
      "var deliver=function(obj){if(done)return;done=true;var payload=JSON.stringify(obj);" + emit + ";};"
      "var ctrl=(typeof AbortController!=='undefined')?new AbortController():null;"
      "var to=setTimeout(function(){if(ctrl)ctrl.abort();"
        "deliver({reqId:reqId,ok:false,status:0,body:'',error:'request timed out'});},20000);"
      "try{"
        "fetch(url,{method:'GET',headers:headers,signal:ctrl?ctrl.signal:undefined})"
          ".then(function(r){var s=r.status;return r.text().then(function(b){clearTimeout(to);"
            "deliver({reqId:reqId,ok:(s>=200&&s<300),status:s,body:b,error:''});});})"
          ".catch(function(e){clearTimeout(to);deliver({reqId:reqId,ok:false,status:0,body:'',"
            "error:String((e&&e.message)?e.message:e)});});"
      "}catch(e){clearTimeout(to);deliver({reqId:reqId,ok:false,status:0,body:'',error:String(e)});}"
    "};";

  wApp->doJavaScript( js );
}//installFetchJs()


void LlmConfigWindow::requestFetchModels( const size_t pi )
{
  if( pi >= m_working.llmApi.providers.size() || pi >= m_uiState.size() )
    return;

  const ApiProvider &prov = m_working.llmApi.providers[pi];
  if( prov.apiEndpoint.empty() )
  {
    m_uiState[pi].fetchOk = false;
    m_uiState[pi].fetchStatusMsg = WString::tr("lcw-fetch-need-endpoint");
    rebuildProviders();
    return;
  }

  installFetchJs();

  const int reqId = m_nextFetchReqId++;
  m_uiState[pi].fetchReqId = reqId;
  m_uiState[pi].fetchInProgress = true;
  m_uiState[pi].fetchStatusMsg = WString();

  const string modelsUrl = deriveModelsUrl( prov.apiEndpoint );

  // Same auth/CORS headers the chat path uses for this wire format.
  nlohmann::json headersJson = nlohmann::json::object();
  try
  {
    std::unique_ptr<const LlmApiProtocol> proto = LlmApiProtocol::create( resolvedFormat(pi) );
    if( proto )
    {
      const vector<pair<string,string>> hdrs = proto->headers( modelsUrl, prov.bearerToken, nlohmann::json::object() );
      for( const pair<string,string> &kv : hdrs )
        headersJson[kv.first] = kv.second;
    }
  }catch( std::exception & )
  {
    // proceed with no extra headers
  }

  rebuildProviders();  // reflect the "Fetching…" state

#if( USE_NATIVE_HTTP_CLIENT )
  // A "CORS fix" provider gets the same native HTTP stack (and Network-card overrides) for its
  //  model listing as for chat, since the browser fetch would be blocked the same way.
  if( (resolvedTransport(pi) == LlmConfig::LlmApi::HttpBackend::Native) && NativeHttp::available() )
  {
    NativeHttp::Request req;
    req.url = modelsUrl;
    req.method = "GET";
    for( const auto &kv : headersJson.items() )
      req.headers.emplace_back( kv.key(), kv.value().get<string>() );
    req.idleTimeout = std::chrono::seconds( 20 );   // same ceiling as the browser fetch
    req.totalTimeout = std::chrono::seconds( 20 );
    req.maxResponseSize = 16 * 1024 * 1024;
    req.proxyUrl = m_working.llmApi.httpProxyUrl;
    req.caBundlePath = m_working.llmApi.httpCaBundlePath;
    req.disableCertVerification = m_working.llmApi.httpDisableCertCheck;

    // Callbacks are delivered on this session's thread, and destroying the Call (with this
    //  window) guarantees none run afterwards, so capturing `this` is safe.
    const std::shared_ptr<string> body = std::make_shared<string>();
    NativeHttp::StreamHandler handler;
    handler.onChunk = [body]( std::string_view chunk ){
      body->append( chunk.data(), chunk.size() );
      return true;
    };
    handler.onComplete = [this, body, reqId]( const NativeHttp::Completion &result ){
      const bool transportFailed = static_cast<bool>( result.ec );
      const bool ok = !transportFailed && (result.status >= 200) && (result.status < 300);
      const WString errorMsg = transportFailed
          ? WString::tr("lcw-fetch-native-error").arg( WString::fromUTF8(result.detail.empty()
                                                                         ? result.ec.message()
                                                                         : result.detail) )
          : WString();
      // Safe to destroy the Call from its own completion; `body` is kept alive by this handler.
      m_nativeFetchCalls.erase( reqId );
      handleFetchModelsResult( reqId, ok, result.status, *body, errorMsg );
    };

    m_nativeFetchCalls[reqId] = NativeHttp::start( req, handler, wApp->sessionId() );
    return;
  }//if( "CORS fix" provider )
#endif //USE_NATIVE_HTTP_CLIENT

  const string call = "if(window.llmFetchModels){window.llmFetchModels("
    + std::to_string(reqId) + ","
    + WWebWidget::jsStringLiteral( modelsUrl ) + ","
    + WWebWidget::jsStringLiteral( headersJson.dump() ) + ");}";
  wApp->doJavaScript( call );
}//requestFetchModels()


void LlmConfigWindow::onFetchModelsResult( std::string payload )
{
  int reqId = 0;
  bool ok = false;
  int status = 0;
  string body, error;
  try
  {
    const nlohmann::json j = nlohmann::json::parse( payload );
    reqId  = j.value( "reqId", 0 );
    ok     = j.value( "ok", false );
    status = j.value( "status", 0 );
    body   = j.value( "body", string() );
    error  = j.value( "error", string() );
  }catch( std::exception & )
  {
    return;
  }

  handleFetchModelsResult( reqId, ok, status, body, WString() );
}//onFetchModelsResult()


void LlmConfigWindow::handleFetchModelsResult( const int reqId, const bool ok, const int status,
                                               const std::string &body, const WString &errorMsg )
{
  // Find the provider awaiting this request (it may have been removed/reordered).
  size_t pi = m_uiState.size();
  for( size_t i = 0; i < m_uiState.size(); ++i )
  {
    if( m_uiState[i].fetchInProgress && (m_uiState[i].fetchReqId == reqId) )
    {
      pi = i;
      break;
    }
  }
  if( pi >= m_uiState.size() )
    return;

  m_uiState[pi].fetchInProgress = false;

  if( !ok )
  {
    m_uiState[pi].fetchOk = false;
    m_uiState[pi].fetchStatusMsg = (status >= 400)
        ? WString::tr("lcw-fetch-http-error").arg(status)
        : (errorMsg.empty() ? WString::tr("lcw-fetch-network-error") : errorMsg);
    rebuildProviders();
    return;
  }

  // Collect model ids from a few common shapes: {data:[{id|name}]}, [..], {models:[{id|name}]},
  //  along with any capability info the provider gives for each (context length, image input, ...).
  vector<string> ids;
  std::map<string,LlmModelPresets::ModelDefaults> caps;
  auto add_id = [&ids,&caps]( const nlohmann::json &el ){
    string id;
    if( el.is_string() )
      id = el.get<string>();
    else if( el.is_object() )
    {
      if( el.contains("id") && el["id"].is_string() )       id = el["id"].get<string>();
      else if( el.contains("name") && el["name"].is_string() ) id = el["name"].get<string>();
    }
    SpecUtils::trim( id );
    // Google's native listing gives names like "models/gemini-2.5-flash"; the API wants the bare name.
    if( SpecUtils::istarts_with( id, "models/" ) )
      id = id.substr( 7 );
    if( !id.empty() && (std::find(ids.begin(), ids.end(), id) == ids.end()) )
    {
      ids.push_back( id );
      const LlmModelPresets::ModelDefaults modelCaps = LlmModelPresets::defaultsFromModelsListEntry( el );
      if( !modelCaps.empty() )
        caps[id] = modelCaps;
    }
  };

  try
  {
    const nlohmann::json j = nlohmann::json::parse( body );
    if( j.is_object() && j.contains("data") && j["data"].is_array() )
    {
      for( const nlohmann::json &el : j["data"] ) add_id( el );
    }else if( j.is_array() )
    {
      for( const nlohmann::json &el : j ) add_id( el );
    }else if( j.is_object() && j.contains("models") && j["models"].is_array() )
    {
      for( const nlohmann::json &el : j["models"] ) add_id( el );
    }
  }catch( std::exception & )
  {
    m_uiState[pi].fetchOk = false;
    m_uiState[pi].fetchStatusMsg = WString::tr("lcw-fetch-parse-error");
    rebuildProviders();
    return;
  }

  std::sort( ids.begin(), ids.end() );
  m_uiState[pi].discoveredModelIds = ids;
  m_uiState[pi].discoveredCaps = std::move( caps );
  m_uiState[pi].fetchOk = !ids.empty();
  m_uiState[pi].fetchStatusMsg = ids.empty() ? WString::tr("lcw-fetch-none")
                                             : WString::tr("lcw-fetch-found").arg(static_cast<int>(ids.size()));
  rebuildProviders();
}//handleFetchModelsResult()


std::string LlmConfigWindow::deriveModelsUrl( const std::string &chatEndpoint )
{
  string u = chatEndpoint;
  SpecUtils::trim( u );

  const size_t q = u.find_first_of( "?#" );
  if( q != string::npos )
    u = u.substr( 0, q );
  while( !u.empty() && (u.back() == '/') )
    u.pop_back();
  if( u.empty() )
    return u;

  // A chat/responses/messages endpoint has its models list as a sibling: replace the trailing verb.
  const char * const suffixes[] = { "/chat/completions", "/responses", "/messages" };
  for( const char * const suf : suffixes )
  {
    if( SpecUtils::iends_with( u, suf ) )
      return u.substr( 0, u.size() - strlen(suf) ) + "/models";
  }

  // No recognized suffix: treat the endpoint as a base and append "/models"
  // (e.g. ".../v1" -> ".../v1/models").
  return u + "/models";
}//deriveModelsUrl()


// ---------------- Save ----------------

bool LlmConfigWindow::saveConfig()
{
  if( m_writableDir.empty() || !m_saveBlockedReason.empty() )
    return false;
  const string path = SpecUtils::append_path( m_writableDir, "llm_config.xml" );
  return LlmConfig::saveToFile( m_working, path );
}//saveConfig()


void LlmConfigWindow::handleAccept()
{
  if( m_writableDir.empty() || !m_saveBlockedReason.empty() )
    return;  // Accept is disabled when there is nowhere to save, or saving is not allowed.

  // Import mode (the user opened a config file to install it), or the existing config could not be read.
  //  Warn before clobbering any existing config; there is nothing to preserve on the session side, so
  //  just save+apply on confirmation.
  if( !m_importConfigPath.empty() || m_savedConfigUnreadable )
  {
    const string existing = SpecUtils::append_path( m_writableDir, "llm_config.xml" );
    if( SpecUtils::is_file(existing) )
    {
      SimpleDialog *dialog = SimpleDialog::make<SimpleDialog>( WString::tr("lcw-overwrite-title") );
      WText *txt = dialog->contents()->addNew<WText>( WString::tr(
                                      m_savedConfigUnreadable ? "lcw-overwrite-unreadable-msg" : "lcw-overwrite-msg" ) );
      txt->setTextFormat( Wt::TextFormat::XHTML );

      WPushButton *ok = dialog->addButton( WString::tr("lcw-overwrite-confirm"), WidgetUtils::ButtonRole::Affirm );
      dialog->addButton( WString::tr("lcw-cancel"), WidgetUtils::ButtonRole::Dismiss );  // just dismisses; settings window stays open
      ok->clicked().connect( std::bind( [this](){ doAccept( true ); } ) );
      return;
    }//if( an existing config would be overwritten )

    doAccept( true );
    return;
  }//if( import mode, or the existing config could not be read )

  const bool hasConversation = m_hasConversation && m_hasConversation();
  if( !hasConversation )
  {
    // Nothing to protect - save and apply right away.
    doAccept( true );
    return;
  }

  // There is a conversation; figure out whether applying these settings would disrupt it by
  // comparing against the currently-active config.
  LlmInterface::ConfigChange change = LlmInterface::ConfigChange::FormatChanged;
  try
  {
    const std::shared_ptr<const LlmConfig> current = InterSpecServer::llm_config();
    if( current )
      change = LlmInterface::classifyConfigChange( *current, m_working );
  }catch( const std::exception & )
  {
    change = LlmInterface::ConfigChange::FormatChanged;
  }

  if( change == LlmInterface::ConfigChange::SameModel )
  {
    // Fully compatible - the conversation is preserved untouched, so no warning needed.
    doAccept( true );
    return;
  }

  // Warn the user, offering: apply now, save the file without touching the running session, or cancel.
  SimpleDialog *dialog = SimpleDialog::make<SimpleDialog>( WString::tr("lcw-apply-title") );
  const WString msg = (change == LlmInterface::ConfigChange::FormatChanged)
                        ? WString::tr("lcw-apply-reset-msg")
                        : WString::tr("lcw-apply-keep-msg");
  WText *txt = dialog->contents()->addNew<WText>( msg );
  txt->setTextFormat( Wt::TextFormat::XHTML );

  WPushButton *cont = dialog->addButton( WString::tr("lcw-apply-continue"), WidgetUtils::ButtonRole::Affirm );
  WPushButton *fileOnly = dialog->addButton( WString::tr("lcw-apply-file-only"), WidgetUtils::ButtonRole::Neutral );
  dialog->addButton( WString::tr("lcw-cancel"), WidgetUtils::ButtonRole::Dismiss );  // just dismisses the dialog; settings window stays open

  cont->clicked().connect( std::bind( [this](){ doAccept( true ); } ) );
  fileOnly->clicked().connect( std::bind( [this](){ doAccept( false ); } ) );
}//handleAccept()


void LlmConfigWindow::doAccept( const bool applyToSession )
{
  if( !saveConfig() )
  {
    SimpleDialog *dialog = SimpleDialog::make<SimpleDialog>( WString::tr("lcw-save-failed-title") );
    dialog->contents()->addNew<WText>( WString::tr("lcw-save-failed") );
    dialog->addButton( WString::tr("lcw-ok"), WidgetUtils::ButtonRole::Affirm );
    return;  // keep the settings window open so the user can retry
  }

  if( applyToSession && m_onApply )
    m_onApply();

  // hide() emits finished() -> deleteAuxWindow(this); must be the last use of *this.
  // (Use hide() rather than accept() so we don't go through WDialog::done(), which would
  //  emit finished() twice for an AuxWindow.)
  hide();
}//doAccept()


bool LlmConfigWindow::isPlaceholderToken( const std::string &token )
{
  string t = token;
  SpecUtils::trim( t );
  if( t.empty() )
    return true;
  SpecUtils::to_lower_ascii( t );
  return (t == "...") || (t == "sk-...") || (t == "sk-ant-...") || (t == "invalid-bearer-token")
         || (t.find("put-your") != string::npos) || (t.find("put-") != string::npos);
}//isPlaceholderToken()

#endif // USE_LLM_INTERFACE
