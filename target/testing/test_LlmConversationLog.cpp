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
#include <chrono>
#include <memory>
#include <string>
#include <vector>
#include <fstream>
#include <iostream>

#define BOOST_TEST_MODULE LlmConversationLog_suite
#include <boost/test/included/unit_test.hpp>

#include <rapidxml/rapidxml.hpp>

#include "SpecUtils/Filesystem.h"
#include "SpecUtils/RapidXmlUtils.hpp"

#include "SpecUtils/StringAlgo.h"

#include "InterSpec/LlmConfig.h"
#include "InterSpec/LlmConversationHistory.h"

using namespace std;


namespace
{
  string write_temp_file( const string &contents )
  {
    const string path = SpecUtils::temp_file_name( "llm_log_test", SpecUtils::temp_dir() );
    ofstream out( path.c_str(), ios::binary | ios::out );
    out << contents;
    return path;
  }

  string read_file( const string &path )
  {
    ifstream in( path.c_str(), ios::binary | ios::in );
    return string( (istreambuf_iterator<char>(in)), istreambuf_iterator<char>() );
  }

  const char * const sm_minimal_config =
    "<?xml version=\"1.0\" encoding=\"UTF-8\"?>\n"
    "<LlmConfig version=\"0\">\n"
    "  <LlmApi version=\"1\">\n"
    "    <Enabled>true</Enabled>\n"
    "    <ApiProvider active=\"true\">\n"
    "      <ApiEndpoint>https://api.example.com/v1/chat/completions</ApiEndpoint>\n"
    "      <BearerToken>x</BearerToken>\n"
    "      <Model active=\"true\"><Name>test-model</Name></Model>\n"
    "    </ApiProvider>\n"
    "  </LlmApi>\n"
    "  <McpServer version=\"1\"><Enabled>false</Enabled><BearerToken>x</BearerToken></McpServer>\n"
    "</LlmConfig>\n";
}//namespace


BOOST_AUTO_TEST_CASE( LogConversationsConfigRoundTrip )
{
  // A config without <LogConversations> must load with logging off.
  const string orig_path = write_temp_file( sm_minimal_config );
  LlmConfig config;
  std::tie( config.llmApi, config.mcpServer ) = LlmConfig::loadApiAndMcpConfigs( orig_path );
  SpecUtils::remove_file( orig_path );
  BOOST_CHECK( !config.llmApi.logConversations );

  // When off, the element is not written at all (it is only mentioned in the documentation comment).
  const string off_xml = LlmConfig::toXmlString( config );
  BOOST_CHECK( off_xml.find( "<LogConversations>true" ) == string::npos );
  BOOST_CHECK( off_xml.find( "<LogConversations>false" ) == string::npos );

  // When on, it is written and read back.
  config.llmApi.logConversations = true;
  const string on_xml = LlmConfig::toXmlString( config );
  BOOST_CHECK( on_xml.find( "<LogConversations>true</LogConversations>" ) != string::npos );

  const string on_path = write_temp_file( on_xml );
  const pair<LlmConfig::LlmApi, LlmConfig::McpServer> reloaded = LlmConfig::loadApiAndMcpConfigs( on_path );
  SpecUtils::remove_file( on_path );
  BOOST_CHECK( reloaded.first.logConversations );
}//LogConversationsConfigRoundTrip


BOOST_AUTO_TEST_CASE( WrittenConfigIsDocumented )
{
  // InterSpec does not ship a llm_config.xml, so the file the settings window writes carries the
  //  format documentation; make sure it is there, and that the documented file still loads.
  const string orig_path = write_temp_file( sm_minimal_config );
  LlmConfig config;
  std::tie( config.llmApi, config.mcpServer ) = LlmConfig::loadApiAndMcpConfigs( orig_path );
  SpecUtils::remove_file( orig_path );

  const string xml = LlmConfig::toXmlString( config );
  for( const char *phrase : { "apiFormat", "supportsImages", "reasoning", "<ContextLengthLimit>",
                              "<ModelTemperature>", "<KnowledgeBaseRagUrl>", "<DebugFile>",
                              "<LogConversations>", "<HttpProxy>", "<AllowAssistantPrompt>",
                              "<AllowAgentInvocation>", "INVALID-BEARER-TOKEN" } )
  {
    BOOST_CHECK_MESSAGE( xml.find( phrase ) != string::npos, "Written config does not document '" << phrase << "'" );
  }

  const string path = write_temp_file( xml );
  const pair<LlmConfig::LlmApi, LlmConfig::McpServer> reloaded = LlmConfig::loadApiAndMcpConfigs( path );
  SpecUtils::remove_file( path );
  BOOST_REQUIRE_EQUAL( reloaded.first.providers.size(), 1 );
  BOOST_CHECK_EQUAL( reloaded.first.model(), "test-model" );
}//WrittenConfigIsDocumented


BOOST_AUTO_TEST_CASE( LogFileNameFormat )
{
  const string name = LlmConversationHistory::logFileName( chrono::system_clock::now(), "aB3dE6" );
  BOOST_CHECK_MESSAGE( std::regex_match( name, std::regex( R"(\d{8}T\d{4}_aB3dE6_llm_log\.xml)" ) ),
                       "Unexpected log file name: '" << name << "'" );
}//LogFileNameFormat


BOOST_AUTO_TEST_CASE( WriteLogFileRoundTrip )
{
  LlmConversationHistory history;
  const shared_ptr<LlmInteraction> first = history.addUserMessageToMainConversation( "What is in my spectrum?" );
  history.addAssistantMessageWithThinking( "Looks like Cs-137 & <Co-60>.", "thinking...", "", first );
  LlmConversationHistory::addTokenUsage( first, 1200, 34, 1234, 1000, 5, 0.0012345 );
  LlmConversationHistory::addTokenUsage( first, 100, 10, 110, 0, 0, 0.0000067 );  // costs accumulate
  BOOST_REQUIRE( first->cost.has_value() );
  BOOST_CHECK_CLOSE( first->cost.value(), 0.0012412, 1.0E-6 );

  const shared_ptr<LlmInteraction> second = history.addUserMessageToMainConversation( "Thanks" );
  history.addToolCalls( { LlmToolCall( "get_peaks", "call_1", nlohmann::json::object() ) }, "", second, nullopt,
                        "Let me check <all> of the peaks." );
  history.addAssistantMessageWithThinking( "You're welcome.", "", "", second, true );

  const string path = SpecUtils::temp_file_name( "llm_log_test", SpecUtils::temp_dir() ) + ".xml";
  history.writeLogFile( path, { {"model", "test-model"}, {"started", "2026-10-08T12:32:00-0700"} } );
  // Writing again must replace the file (not fail because it exists), and leave no temp file behind.
  history.writeLogFile( path, { {"model", "test-model"} } );
  BOOST_REQUIRE( SpecUtils::is_file( path ) );
  BOOST_CHECK( !SpecUtils::is_file( path + ".tmp" ) );

  string contents = read_file( path );
  SpecUtils::remove_file( path );

  rapidxml::xml_document<char> doc;
  BOOST_REQUIRE_NO_THROW( doc.parse<rapidxml::parse_trim_whitespace>( &contents[0] ) );

  const rapidxml::xml_node<char> * const root = XML_FIRST_NODE( (&doc), "LlmConversationLog" );
  BOOST_REQUIRE( root );
  BOOST_CHECK_EQUAL( SpecUtils::xml_value_str( XML_FIRST_ATTRIB( root, "version" ) ), "0" );
  BOOST_CHECK_EQUAL( SpecUtils::xml_value_str( XML_FIRST_ATTRIB( root, "model" ) ), "test-model" );

  vector<shared_ptr<LlmInteraction>> loaded;
  LlmConversationHistory::fromXml( root, loaded );
  BOOST_REQUIRE_EQUAL( loaded.size(), 2 );
  BOOST_CHECK_EQUAL( loaded[0]->conversationId, first->conversationId );
  BOOST_CHECK_EQUAL( loaded[1]->conversationId, second->conversationId );
  BOOST_REQUIRE_EQUAL( loaded[0]->responses.size(), 2 );

  for( const shared_ptr<LlmInteraction> &convo : loaded )
  {
    const shared_ptr<const LlmInteractionFinalResponse> answer
                    = dynamic_pointer_cast<const LlmInteractionFinalResponse>( convo->responses.back() );
    BOOST_REQUIRE( answer );
    BOOST_CHECK_EQUAL( answer->cutOff(), (convo == loaded[1]) );
  }

  const shared_ptr<const LlmInteractionFinalResponse> reply
                = dynamic_pointer_cast<const LlmInteractionFinalResponse>( loaded[0]->responses[1] );
  BOOST_REQUIRE( reply );
  BOOST_CHECK_EQUAL( reply->content(), "Looks like Cs-137 & <Co-60>." );

  // What the LLM wrote along with a tool call
  BOOST_REQUIRE_EQUAL( loaded[1]->responses.size(), 3 );
  const shared_ptr<const LlmToolRequest> request = dynamic_pointer_cast<const LlmToolRequest>( loaded[1]->responses[1] );
  BOOST_REQUIRE( request );
  BOOST_CHECK_EQUAL( request->content(), "Let me check <all> of the peaks." );
  BOOST_CHECK_EQUAL( request->toolCalls().size(), 1 );

  // Token counts are now serialized too.
  BOOST_CHECK( loaded[0]->promptTokens == first->promptTokens );
  BOOST_CHECK( loaded[0]->completionTokens == first->completionTokens );
  BOOST_CHECK( loaded[0]->totalTokens == first->totalTokens );
  BOOST_CHECK( loaded[0]->cachedTokens == first->cachedTokens );
  BOOST_CHECK( loaded[0]->cacheCreationTokens == first->cacheCreationTokens );
  BOOST_CHECK( first->totalTokens.has_value() );
  BOOST_CHECK( !loaded[1]->totalTokens.has_value() );

  // As is the provider-reported cost, when there is one.
  BOOST_REQUIRE( loaded[0]->cost.has_value() );
  BOOST_CHECK_CLOSE( loaded[0]->cost.value(), first->cost.value(), 1.0E-6 );
  BOOST_CHECK( !loaded[1]->cost.has_value() );
}//WriteLogFileRoundTrip


BOOST_AUTO_TEST_CASE( WriteLogFileWithoutRawContent )
{
  // The benchmark runner writes logs without the raw request/response JSON (each request repeats the
  //  whole conversation); the conversation itself must still be there.
  LlmConversationHistory history;
  const shared_ptr<LlmInteraction> convo = history.addUserMessageToMainConversation( "What is in my spectrum?" );
  history.addAssistantMessageWithThinking( "Cs-137.", "", "{\"raw\":\"RAW-MARKER\"}", convo );

  const string path = SpecUtils::temp_file_name( "llm_log_test", SpecUtils::temp_dir() ) + ".xml";

  history.writeLogFile( path, {} );
  const string with_raw = read_file( path );
  BOOST_CHECK( with_raw.find( "RAW-MARKER" ) != string::npos );

  history.writeLogFile( path, {}, false );
  string without_raw = read_file( path );
  SpecUtils::remove_file( path );
  BOOST_CHECK( without_raw.find( "RAW-MARKER" ) == string::npos );
  BOOST_CHECK( without_raw.find( "Cs-137." ) != string::npos );

  rapidxml::xml_document<char> doc;
  BOOST_REQUIRE_NO_THROW( doc.parse<rapidxml::parse_trim_whitespace>( &without_raw[0] ) );
  const rapidxml::xml_node<char> * const root = XML_FIRST_NODE( (&doc), "LlmConversationLog" );
  BOOST_REQUIRE( root );
  vector<shared_ptr<LlmInteraction>> loaded;
  LlmConversationHistory::fromXml( root, loaded );
  BOOST_CHECK_EQUAL( loaded.size(), 1 );
}//WriteLogFileWithoutRawContent


BOOST_AUTO_TEST_CASE( InterruptionRoundTrip )
{
  // A conversation cut off mid-work keeps when and why through a save, so it can be resumed after.
  LlmConversationHistory history;

  const shared_ptr<LlmInteraction> answered = history.addUserMessageToMainConversation( "Answered" );
  history.addAssistantMessageWithThinking( "Cs-137.", "", "", answered );

  // Explicitly interrupted, by the user closing the assistant.
  const shared_ptr<LlmInteraction> closed = history.addUserMessageToMainConversation( "Closed on" );
  LlmInteraction::Interruption byUser;
  byUser.time = chrono::system_clock::now() - chrono::hours( 3 );
  byUser.cause = LlmInteraction::Interruption::Cause::AssistantClosed;
  closed->interruption = byUser;

  // Explicitly interrupted, by the user showing another spectrum.
  const shared_ptr<LlmInteraction> switched = history.addUserMessageToMainConversation( "Switched away" );
  LlmInteraction::Interruption bySwitch;
  bySwitch.time = chrono::system_clock::now() - chrono::hours( 2 );
  bySwitch.cause = LlmInteraction::Interruption::Cause::SpectrumChanged;
  switched->interruption = bySwitch;

  // Still running as it is written - e.g., the end-of-session save, which is before teardown.
  const shared_ptr<LlmInteraction> running = history.addUserMessageToMainConversation( "Running" );
  running->timestamp = chrono::system_clock::now() - chrono::hours( 1 );

  // Waiting on nothing, as it was ended.
  const shared_ptr<LlmInteraction> ended = history.addUserMessageToMainConversation( "Ended" );
  ended->finishTime = chrono::system_clock::now();

  // A tool round waiting on a sub-agent, which is itself waiting on the LLM.
  const shared_ptr<LlmInteraction> parent = history.addUserMessageToMainConversation( "Parent" );
  const shared_ptr<LlmInteraction> subAgent
            = LlmInteraction::createAgent( LlmInteraction::Type::User, "Sub-task", AgentType::NuclideId, nullptr );
  subAgent->conversationId = "subagent_NuclideId_1";
  {
    vector<LlmToolCall> requests{ LlmToolCall( "invoke_NuclideId", "call_1", nlohmann::json::object() ) };
    history.addToolCalls( std::move( requests ), "", parent );

    LlmToolCall result( "invoke_NuclideId", "call_1", nlohmann::json::object() );
    result.status = LlmToolCall::CallStatus::Pending;
    result.content = "{\"status\":\"pending\",\"message\":\"(will update when complete)\"}";
    result.sub_agent_conversation = subAgent;
    vector<LlmToolCall> results{ result };
    history.addToolResults( std::move( results ), "", parent );
  }

  const chrono::system_clock::time_point written = chrono::system_clock::now();
  const string path = SpecUtils::temp_file_name( "llm_log_test", SpecUtils::temp_dir() ) + ".xml";
  history.writeLogFile( path, {} );
  string contents = read_file( path );
  SpecUtils::remove_file( path );

  const auto load = []( string xml ) -> vector<shared_ptr<LlmInteraction>> {
    rapidxml::xml_document<char> doc;
    doc.parse<rapidxml::parse_trim_whitespace>( &xml[0] );
    const rapidxml::xml_node<char> * const root = XML_FIRST_NODE( (&doc), "LlmConversationLog" );
    BOOST_REQUIRE( root );
    vector<shared_ptr<LlmInteraction>> loaded;
    LlmConversationHistory::fromXml( root, loaded );
    return loaded;
  };

  const auto seconds = []( const chrono::system_clock::time_point &tp ) -> time_t {
    return chrono::system_clock::to_time_t( tp );
  };

  {// Begin check what was written
    const vector<shared_ptr<LlmInteraction>> loaded = load( contents );
    BOOST_REQUIRE_EQUAL( loaded.size(), 6 );

    BOOST_CHECK( !loaded[0]->interruption.has_value() );

    BOOST_REQUIRE( loaded[1]->interruption.has_value() );
    BOOST_CHECK_EQUAL( seconds( loaded[1]->interruption->time ), seconds( byUser.time ) );
    BOOST_CHECK( loaded[1]->interruption->cause == LlmInteraction::Interruption::Cause::AssistantClosed );
    BOOST_CHECK( !loaded[1]->finishTime.has_value() );

    BOOST_REQUIRE( loaded[2]->interruption.has_value() );
    BOOST_CHECK_EQUAL( seconds( loaded[2]->interruption->time ), seconds( bySwitch.time ) );
    BOOST_CHECK( loaded[2]->interruption->cause == LlmInteraction::Interruption::Cause::SpectrumChanged );

    // Recorded as interrupted when it was written.
    BOOST_REQUIRE( loaded[3]->interruption.has_value() );
    BOOST_CHECK( loaded[3]->interruption->cause == LlmInteraction::Interruption::Cause::SessionEnded );
    BOOST_CHECK( std::abs( seconds( loaded[3]->interruption->time ) - seconds( written ) ) <= 2 );

    BOOST_CHECK( !loaded[4]->interruption.has_value() );

    BOOST_REQUIRE( loaded[5]->interruption.has_value() );
    BOOST_REQUIRE_EQUAL( loaded[5]->responses.size(), 3 );
    const shared_ptr<const LlmToolResults> results = dynamic_pointer_cast<const LlmToolResults>( loaded[5]->responses[2] );
    BOOST_REQUIRE( results && (results->toolCalls().size() == 1) );
    BOOST_CHECK( results->toolCalls()[0].status == LlmToolCall::CallStatus::Pending );
    const shared_ptr<LlmInteraction> loadedSub = results->toolCalls()[0].sub_agent_conversation;
    BOOST_REQUIRE( loadedSub );
    BOOST_CHECK( loadedSub->interruption.has_value() );
  }// End check what was written

  {// Begin a file from before interruptions were recorded
    const string legacy = std::regex_replace( contents,
                            std::regex( R"( interrupted(Time|By)="[^"]*")" ), "" );
    BOOST_REQUIRE( legacy.find( "interruptedTime" ) == string::npos );

    const vector<shared_ptr<LlmInteraction>> loaded = load( legacy );
    BOOST_REQUIRE_EQUAL( loaded.size(), 6 );
    BOOST_CHECK( !loaded[0]->interruption.has_value() );
    BOOST_CHECK( !loaded[4]->interruption.has_value() );

    // Unfinished ones count as interrupted when they started, so are not resumed without asking.
    BOOST_REQUIRE( loaded[3]->interruption.has_value() );
    BOOST_CHECK_EQUAL( seconds( loaded[3]->interruption->time ), seconds( running->timestamp ) );
    BOOST_CHECK( loaded[3]->interruption->cause == LlmInteraction::Interruption::Cause::SessionEnded );
  }// End a file from before interruptions were recorded
}//InterruptionRoundTrip


BOOST_AUTO_TEST_CASE( JudgeModelConfig )
{
  const string config_xml =
    "<?xml version=\"1.0\" encoding=\"UTF-8\"?>\n"
    "<LlmConfig version=\"0\">\n"
    "  <LlmApi version=\"1\">\n"
    "    <Enabled>true</Enabled>\n"
    "    <ApiProvider active=\"true\">\n"
    "      <ApiEndpoint>https://api.example.com/v1/chat/completions</ApiEndpoint>\n"
    "      <BearerToken>x</BearerToken>\n"
    "      <Model active=\"true\"><Name>test-model</Name></Model>\n"
    "      <Model judge=\"true\"><Name>judge-model</Name></Model>\n"
    "    </ApiProvider>\n"
    "  </LlmApi>\n"
    "  <McpServer version=\"1\"><Enabled>false</Enabled><BearerToken>x</BearerToken></McpServer>\n"
    "</LlmConfig>\n";

  const string path = write_temp_file( config_xml );
  LlmConfig config;
  std::tie( config.llmApi, config.mcpServer ) = LlmConfig::loadApiAndMcpConfigs( path );
  SpecUtils::remove_file( path );

  const LlmConfig::LlmApi::ApiProvider &prov = config.llmApi.activeProvider();
  BOOST_REQUIRE( prov.judgeModelIndex.has_value() );
  BOOST_CHECK_EQUAL( prov.judgeModelIndex.value(), 1 );
  BOOST_CHECK_EQUAL( config.llmApi.model(), "test-model" );

  // Written back (so saving from the settings window keeps it), documented, and read back.
  const string xml = LlmConfig::toXmlString( config );
  BOOST_CHECK( xml.find( "judge=\"true\"" ) != string::npos );
  BOOST_CHECK( xml.find( "judge  " ) != string::npos );  // The <Model> attribute documentation
  const string path2 = write_temp_file( xml );
  const pair<LlmConfig::LlmApi, LlmConfig::McpServer> reloaded = LlmConfig::loadApiAndMcpConfigs( path2 );
  SpecUtils::remove_file( path2 );
  BOOST_REQUIRE( reloaded.first.activeProvider().judgeModelIndex.has_value() );
  BOOST_CHECK_EQUAL( reloaded.first.activeProvider().judgeModelIndex.value(), 1 );

  // Without the attribute, there is no judge model.
  const string plain_path = write_temp_file( sm_minimal_config );
  const pair<LlmConfig::LlmApi, LlmConfig::McpServer> plain = LlmConfig::loadApiAndMcpConfigs( plain_path );
  SpecUtils::remove_file( plain_path );
  BOOST_CHECK( !plain.first.activeProvider().judgeModelIndex.has_value() );
  BOOST_CHECK( LlmConfig::toXmlString( LlmConfig() ).find( "judge=\"true\"" ) == string::npos );

  // selectModel(): selects a listed model, or adds one; the judge index stays on the same model.
  LlmConfig copy( config );
  BOOST_CHECK_EQUAL( copy.llmApi.selectModel( "judge-model" ), 1 );
  BOOST_CHECK_EQUAL( copy.llmApi.model(), "judge-model" );
  BOOST_CHECK_EQUAL( copy.llmApi.selectModel( "brand-new-model" ), 2 );
  BOOST_CHECK_EQUAL( copy.llmApi.model(), "brand-new-model" );
  BOOST_CHECK_EQUAL( copy.llmApi.activeProvider().models.size(), 3 );
  BOOST_CHECK_EQUAL( copy.llmApi.activeProvider().judgeModelIndex.value(), 1 );
  BOOST_CHECK_THROW( copy.llmApi.selectModel( "" ), std::exception );

  // ... without changing the config it was copied from.
  BOOST_CHECK_EQUAL( config.llmApi.model(), "test-model" );
  BOOST_CHECK_EQUAL( config.llmApi.activeProvider().models.size(), 2 );

  LlmConfig::LlmApi no_provider;
  BOOST_CHECK_THROW( no_provider.selectModel( "x" ), std::exception );
}//JudgeModelConfig


BOOST_AUTO_TEST_CASE( ProviderBannerConfig )
{
  const string config_xml =
    "<?xml version=\"1.0\" encoding=\"UTF-8\"?>\n"
    "<LlmConfig version=\"0\">\n"
    "  <LlmApi version=\"1\">\n"
    "    <Enabled>true</Enabled>\n"
    "    <ApiProvider active=\"true\">\n"
    "      <ApiEndpoint>https://api.example.com/v1/chat/completions</ApiEndpoint>\n"
    "      <BearerToken>x</BearerToken>\n"
    "      <Banner>  Lab server &amp; test &lt;internal&gt;  </Banner>\n"
    "      <Model active=\"true\"><Name>test-model</Name></Model>\n"
    "    </ApiProvider>\n"
    "  </LlmApi>\n"
    "  <McpServer version=\"1\"><Enabled>false</Enabled><BearerToken>x</BearerToken></McpServer>\n"
    "</LlmConfig>\n";

  const string path = write_temp_file( config_xml );
  LlmConfig config;
  std::tie( config.llmApi, config.mcpServer ) = LlmConfig::loadApiAndMcpConfigs( path );
  SpecUtils::remove_file( path );

  // Trimmed, with XML entities decoded.
  const string expected = "Lab server & test <internal>";
  BOOST_CHECK_EQUAL( config.llmApi.activeProvider().banner, expected );

  // Written back escaped, and read back the same.
  const string xml = LlmConfig::toXmlString( config );
  BOOST_CHECK( xml.find( "<Banner>Lab server &amp; test &lt;internal&gt;</Banner>" ) != string::npos );
  const string path2 = write_temp_file( xml );
  const pair<LlmConfig::LlmApi, LlmConfig::McpServer> reloaded = LlmConfig::loadApiAndMcpConfigs( path2 );
  SpecUtils::remove_file( path2 );
  BOOST_CHECK_EQUAL( reloaded.first.activeProvider().banner, expected );

  // Without the element there is no banner, and none is written.
  const string plain_path = write_temp_file( sm_minimal_config );
  LlmConfig plain;
  std::tie( plain.llmApi, plain.mcpServer ) = LlmConfig::loadApiAndMcpConfigs( plain_path );
  SpecUtils::remove_file( plain_path );
  BOOST_CHECK( plain.llmApi.activeProvider().banner.empty() );
  BOOST_CHECK( LlmConfig::toXmlString( plain ).find( "</Banner>" ) == string::npos );  // "<Banner>" is in the docs comment
}//ProviderBannerConfig


namespace
{
  /** A config with `attribs` and `children` in its <Model>, and `api_children` in its <LlmApi>. */
  LlmConfig::LlmApi load_api_config( const string &attribs, const string &children, const string &api_children = "" )
  {
    string xml = sm_minimal_config;
    SpecUtils::ireplace_all( xml, "<Model active=\"true\">", ("<Model " + attribs + ">" + children).c_str() );
    SpecUtils::ireplace_all( xml, "</LlmApi>", (api_children + "</LlmApi>").c_str() );
    const string path = write_temp_file( xml );
    try
    {
      const LlmConfig::LlmApi answer = LlmConfig::loadApiAndMcpConfigs( path ).first;
      SpecUtils::remove_file( path );
      return answer;
    }catch( std::exception & )
    {
      SpecUtils::remove_file( path );
      throw;
    }
  }//load_api_config(...)


  /** The conversations of the XML that is within a <LlmHistory>. */
  vector<shared_ptr<LlmInteraction>> conversations_from_xml( const string &conversations )
  {
    string xml = "<Parent><LlmHistory>" + conversations + "</LlmHistory></Parent>";
    rapidxml::xml_document<char> doc;
    doc.parse<rapidxml::parse_trim_whitespace>( &xml[0] );
    vector<shared_ptr<LlmInteraction>> answer;
    LlmConversationHistory::fromXml( doc.first_node(), answer );
    return answer;
  }//conversations_from_xml(...)
}//namespace


// In a config file written by hand, true and false may be written in other ways; anything else is an error.
BOOST_AUTO_TEST_CASE( ConfigBooleans )
{
  for( const string yes : { "true", "True", "TRUE", "1", "yes", " Yes " } )
  {
    BOOST_TEST_CONTEXT( "Value '" << yes << "'" )
    {
      const string value = "=\"" + yes + "\"";
      const LlmConfig::LlmApi api = load_api_config( "supportsImages" + value + " requireToolInStateMachine" + value + " judge" + value,
                                                     "", "<LogConversations>" + yes + "</LogConversations>" );
      BOOST_CHECK( api.supportsImages() );
      BOOST_CHECK( api.activeModel().requireToolInStateMachine );
      BOOST_CHECK( api.providers.at(0).judgeModelIndex.has_value() );
      BOOST_CHECK( api.logConversations );
    }
  }//for( const string yes : ... )

  for( const string no : { "false", "False", "0", "no", "" } )
  {
    const LlmConfig::LlmApi api = load_api_config( "supportsImages=\"" + no + "\"", "", "<LogConversations>" + no + "</LogConversations>" );
    BOOST_CHECK( !api.supportsImages() );
    BOOST_CHECK( !api.logConversations );
  }

  BOOST_CHECK_THROW( load_api_config( "supportsImages=\"ture\"", "" ), std::exception );
  BOOST_CHECK_THROW( load_api_config( "", "", "<LogConversations>on?</LogConversations>" ), std::exception );

  // The model that is used
  string xml = sm_minimal_config;
  SpecUtils::ireplace_all( xml, "<Model active=\"true\">", "<Model active=\"false\"><Name>first</Name></Model><Model active=\"True\">" );
  const string path = write_temp_file( xml );
  const LlmConfig::LlmApi api = LlmConfig::loadApiAndMcpConfigs( path ).first;
  SpecUtils::remove_file( path );
  BOOST_CHECK_EQUAL( api.model(), "test-model" );
}//ConfigBooleans


// The settings take true and false in the same ways as the arguments of the tools.
BOOST_AUTO_TEST_CASE( ConfigBooleanSpellings )
{
  const auto load = []( const string &value ) -> LlmConfig::LlmApi {
    const string attrib = "=\"" + value + "\"";
    return load_api_config( "supportsImages" + attrib + " requireToolInStateMachine" + attrib + " reasoning" + attrib, "",
                            "<LogConversations>" + value + "</LogConversations>" );
  };
  const auto reasons = []( const LlmConfig::LlmApi &api ) -> bool {
    const auto reasoning = api.activeModel().reasoning;
    return !std::holds_alternative<bool>( reasoning ) || std::get<bool>( reasoning );
  };

  for( const string yes : { "true", "Yes", "1", "on", "ON", "y", "T", "Enabled", " on ", "'true'" } )
  {
    BOOST_TEST_CONTEXT( "Value '" << yes << "'" )
    {
      LlmConfig::LlmApi api;
      BOOST_CHECK_NO_THROW( api = load( yes ) );
      if( api.providers.empty() )
        continue;  // It could not be read
      BOOST_CHECK( api.supportsImages() );
      BOOST_CHECK( api.activeModel().requireToolInStateMachine );
      BOOST_CHECK( api.logConversations );
      BOOST_CHECK( reasons( api ) );
    }
  }//for( const string yes : ... )

  for( const string no : { "false", "No", "0", "off", "OFF", "n", "F", "disabled", " off ", "'false'" } )
  {
    BOOST_TEST_CONTEXT( "Value '" << no << "'" )
    {
      LlmConfig::LlmApi api;
      BOOST_CHECK_NO_THROW( api = load( no ) );
      if( api.providers.empty() )
        continue;
      BOOST_CHECK( !api.supportsImages() );
      BOOST_CHECK( !api.logConversations );
      BOOST_CHECK( !reasons( api ) );
    }
  }//for( const string no : ... )

  // This is not refused when it can not be read, but was then taken as false
  BOOST_CHECK( reasons( load_api_config( "reasoning=\"on\"", "" ) ) );
  BOOST_CHECK( reasons( load_api_config( "reasoning=\" High \"", "" ) ) );
  BOOST_CHECK( !reasons( load_api_config( "reasoning=\"off\"", "" ) ) );

  for( const string bad : { "2", "maybe", "truee", "-1", "onn" } )
    BOOST_CHECK_THROW( load_api_config( "supportsImages=\"" + bad + "\"", "" ), std::exception );

  // The switches of the assistant and the MCP server, that are elements
  for( const string value : { "on", "Enabled", " true " } )
  {
    string xml = sm_minimal_config;
    SpecUtils::ireplace_all( xml, "<Enabled>true</Enabled>", ("<Enabled>" + value + "</Enabled>").c_str() );
    SpecUtils::ireplace_all( xml, "<Enabled>false</Enabled>", ("<Enabled>" + value + "</Enabled>").c_str() );
    const string path = write_temp_file( xml );
    pair<LlmConfig::LlmApi, LlmConfig::McpServer> configs;
    BOOST_CHECK_NO_THROW( configs = LlmConfig::loadApiAndMcpConfigs( path ) );
    SpecUtils::remove_file( path );
    BOOST_CHECK_MESSAGE( configs.first.enabled && configs.second.enabled, value );
  }
}//ConfigBooleanSpellings


// "32,00" used to be read as 32 tokens, and "200x" as 200.
BOOST_AUTO_TEST_CASE( ConfigNumbers )
{
  const LlmConfig::LlmApi api = load_api_config( "", "<MaxTokens> 32000 </MaxTokens><ContextLengthLimit>200000</ContextLengthLimit>"
                                                     "<ModelTemperature>0.5</ModelTemperature>" );
  BOOST_CHECK_EQUAL( api.maxTokens(), 32000 );
  BOOST_CHECK_EQUAL( api.contextLengthLimit(), 200000 );
  BOOST_REQUIRE( api.temperature().has_value() );
  BOOST_CHECK_EQUAL( api.temperature().value(), 0.5 );

  const LlmConfig::LlmApi blank = load_api_config( "", "<MaxTokens></MaxTokens>" );
  BOOST_CHECK_EQUAL( blank.maxTokens(), 0 );
  BOOST_CHECK_EQUAL( blank.contextLengthLimit(), 0 );

  for( const string bad : { "32,00", "200x", "32 000", "1e5", "lots", "99999999999" } )
  {
    BOOST_CHECK_THROW( load_api_config( "", "<MaxTokens>" + bad + "</MaxTokens>" ), std::exception );
    BOOST_CHECK_THROW( load_api_config( "", "<ContextLengthLimit>" + bad + "</ContextLengthLimit>" ), std::exception );
  }

  // An invalid temperature is ignored, with a warning; "0,5" used to be a temperature of 0.
  BOOST_CHECK( !load_api_config( "", "<ModelTemperature>0,5</ModelTemperature>" ).temperature().has_value() );
}//ConfigNumbers


// Token counts can be written in thousands or millions, and with commas that separate thousands, but are saved as plain digits
BOOST_AUTO_TEST_CASE( ConfigTokenCounts )
{
  const pair<const char *,int> counts[] = { {"128k", 128000}, {"128K", 128000}, {"128 k", 128000}, {" 1M ", 1000000}, {"1m", 1000000}, {"1.5M", 1500000}, {"0.5k", 500},
    {"32,000", 32000}, {"1,000,000", 1000000}, {"1,000k", 1000000} };
  for( const pair<const char *,int> &count : counts )
  {
    BOOST_TEST_CONTEXT( "'" << count.first << "'" )
    {
      int max_tokens = -1, context_limit = -1;
      BOOST_CHECK_NO_THROW( max_tokens = load_api_config( "", string("<MaxTokens>") + count.first + "</MaxTokens>" ).maxTokens() );
      BOOST_CHECK_NO_THROW( context_limit = load_api_config( "", string("<ContextLengthLimit>") + count.first + "</ContextLengthLimit>" ).contextLengthLimit() );
      BOOST_CHECK_EQUAL( max_tokens, count.second );
      BOOST_CHECK_EQUAL( context_limit, count.second );
    }
  }//for( loop over counts )
}//ConfigTokenCounts


// What is not clear, not a whole number of tokens, or too many of them, is still an error
BOOST_AUTO_TEST_CASE( ConfigTokenCountsNotValid )
{
  for( const string bad : { "2,5", "128,5k", "1,5M", "0,500", "1,5000", "1,500,5", "1.2345k", "1.5", "128kb", "128 k tokens", "k", "M", "-5k", "3000M", "1e3k", "128kk", "128G", "." } )
  {
    BOOST_CHECK_THROW( load_api_config( "", "<MaxTokens>" + bad + "</MaxTokens>" ), std::exception );
    BOOST_CHECK_THROW( load_api_config( "", "<ContextLengthLimit>" + bad + "</ContextLengthLimit>" ), std::exception );
  }
}//ConfigTokenCountsNotValid


// CDATA is an easy way to write text with "&" and "<" in it, and the agent files InterSpec comes with use it.
BOOST_AUTO_TEST_CASE( ConfigTextInCData )
{
  const LlmConfig::LlmApi api = load_api_config( "active=\"true\"", "",
                            "<CompactionSystemPrompt>\n<![CDATA[Keep <all> of the peaks & sources]]>\n</CompactionSystemPrompt>" );
  BOOST_CHECK_EQUAL( api.compactionSystemPrompt, "Keep <all> of the peaks & sources" );

  const string tools_path = write_temp_file(
    "<ToolDefinitions version=\"0\">"
    "<Tool name=\"plain\"><Description>A &lt;plain&gt; tool</Description></Tool>"
    "<Tool name=\"cdata\"><Description><![CDATA[A <CDATA> tool]]></Description>"
    "<Description role=\"NuclideId\"><![CDATA[For ids]]></Description>"
    "<ParametersSchema><![CDATA[{\"type\": \"object\", \"required\": [\"a\"]}]]></ParametersSchema></Tool>"
    "</ToolDefinitions>" );
  const vector<LlmConfig::ToolConfig> tools = LlmConfig::loadToolConfigsFromFile( tools_path );
  SpecUtils::remove_file( tools_path );
  BOOST_REQUIRE_EQUAL( tools.size(), 2 );
  BOOST_CHECK_EQUAL( tools[0].defaultDescription, "A <plain> tool" );
  BOOST_CHECK_EQUAL( tools[1].defaultDescription, "A <CDATA> tool" );
  BOOST_REQUIRE_EQUAL( tools[1].roleDescriptions.count( AgentType::NuclideId ), 1 );
  BOOST_CHECK_EQUAL( tools[1].roleDescriptions.at( AgentType::NuclideId ), "For ids" );
  BOOST_CHECK_EQUAL( tools[1].parametersSchema.value( "type", "" ), "object" );

  const string agent_path = write_temp_file(
    "<AgentDefinitions version=\"0\"><Agent name=\"NuclideId\" RequiresForeground=\"Yes\">"
    "<Description><![CDATA[Finds <nuclides>]]></Description><SystemPrompt><![CDATA[Find them]]></SystemPrompt>"
    "<StateMachine><InitialState>LOOK</InitialState><State name=\"LOOK\" final=\"True\"><Description><![CDATA[Look & see]]></Description>"
    "<PromptGuidance><![CDATA[Look at energies < 3 MeV]]></PromptGuidance>"
    "<EphemeralMessageTxt><![CDATA[Keep <looking>]]></EphemeralMessageTxt></State></StateMachine>"
    "</Agent></AgentDefinitions>" );
  const vector<LlmConfig::AgentConfig> agents = LlmConfig::loadAgentsFromFile( agent_path );
  SpecUtils::remove_file( agent_path );
  BOOST_REQUIRE_EQUAL( agents.size(), 1 );
  BOOST_CHECK( agents[0].requiresForeground );
  BOOST_CHECK_EQUAL( agents[0].description, "Finds <nuclides>" );
  BOOST_CHECK_EQUAL( agents[0].systemPrompt, "Find them" );
  BOOST_REQUIRE( agents[0].state_machine );
  const AgentStateMachine::StateDefinition &state = agents[0].state_machine->getStateDefinition( "LOOK" );
  BOOST_CHECK( state.is_final );
  BOOST_CHECK_EQUAL( state.description, "Look & see" );
  BOOST_CHECK_EQUAL( state.prompt_guidance, "Look at energies < 3 MeV" );
  BOOST_CHECK_EQUAL( state.ephemeral_message_txt, "Keep <looking>" );
}//ConfigTextInCData


// Text with "]]>" in it can only be written as two CDATA sections, or with text next to one.
BOOST_AUTO_TEST_CASE( AgentPromptInTwoCData )
{
  for( const pair<string,string> &prompt : vector<pair<string,string>>{
         { "<![CDATA[Use a[b[0]]]]><![CDATA[> 5 as the cut.]]>", "Use a[b[0]]> 5 as the cut." },
         { "<![CDATA[Find them]]>, then report them", "Find them, then report them" } } )
  {
    BOOST_TEST_CONTEXT( prompt.first )
    {
      const string path = write_temp_file( "<AgentDefinitions version=\"0\"><Agent name=\"NuclideId\"><Description>Ids</Description>"
                                           "<SystemPrompt>" + prompt.first + "</SystemPrompt></Agent></AgentDefinitions>" );
      const vector<LlmConfig::AgentConfig> agents = LlmConfig::loadAgentsFromFile( path );
      SpecUtils::remove_file( path );
      BOOST_REQUIRE_EQUAL( agents.size(), 1 );
      BOOST_CHECK_EQUAL( agents[0].systemPrompt, prompt.second );
    }
  }//for( loop over prompts )
}//AgentPromptInTwoCData


// One agent whose name is not known must not lose all of the conversations.
BOOST_AUTO_TEST_CASE( AgentsOfOtherVersions )
{
  const auto with_sub_agent = []( const string &agent ) -> string {
    return "<Conversation type=\"user\" agentType=\"MainAgent\" timestamp=\"1790000000\"><Responses>"
           "<Response type=\"initial_request\"><Content>What is normal?</Content></Response>"
           "<Response type=\"tool_result\"><ToolCalls><ToolCall status=\"success\"><ToolName>invoke_" + agent + "</ToolName><LlmHistory>"
           "<Conversation type=\"user\" agentType=\"" + agent + "\" timestamp=\"1790000001\"><Responses>"
           "<Response type=\"final_response\"><Content>Potassium</Content></Response>"
           "</Responses></Conversation></LlmHistory></ToolCall></ToolCalls></Response></Responses></Conversation>"
           "<Conversation type=\"user\" agentType=\"MainAgent\" timestamp=\"1790000002\"/>";
  };

  // The KnowledgeBase agent was called DeepResearch for some time.
  for( const pair<string,AgentType> &name_type : vector<pair<string,AgentType>>{ {"KnowledgeBase", AgentType::KnowledgeBase},
                                        {"DeepResearch", AgentType::KnowledgeBase}, {"FutureAgent", AgentType::McpServer} } )
  {
    BOOST_TEST_CONTEXT( name_type.first )
    {
      vector<shared_ptr<LlmInteraction>> loaded;
      BOOST_REQUIRE_NO_THROW( loaded = conversations_from_xml( with_sub_agent( name_type.first ) ) );
      BOOST_REQUIRE_EQUAL( loaded.size(), 2 );
      BOOST_REQUIRE_EQUAL( loaded[0]->responses.size(), 2 );
      const shared_ptr<const LlmToolResults> results = dynamic_pointer_cast<const LlmToolResults>( loaded[0]->responses[1] );
      BOOST_REQUIRE( results && (results->toolCalls().size() == 1) );
      const shared_ptr<const LlmInteraction> sub_agent = results->toolCalls()[0].sub_agent_conversation;
      BOOST_REQUIRE( sub_agent );
      BOOST_CHECK( sub_agent->agent_type == name_type.second );
      BOOST_CHECK_EQUAL( sub_agent->responses.size(), 1 );
    }
  }//for( loop over agent names )
}//AgentsOfOtherVersions


// Each turn keeps its time when saved and read back.
BOOST_AUTO_TEST_CASE( TurnTimes )
{
  const vector<shared_ptr<LlmInteraction>> first = conversations_from_xml(
    "<Conversation type=\"user\" agentType=\"MainAgent\" timestamp=\"1735000000\"><Responses>"
    "<Response type=\"initial_request\" timestamp=\"1735000001\"><Content>Hi</Content></Response>"
    "<Response type=\"final_response\" timestamp=\"1735000300\"><Content>Hi</Content></Response>"
    "<Response type=\"final_response\"><Content>No time</Content></Response>"
    "</Responses></Conversation>" );

  rapidxml::xml_document<char> doc;
  rapidxml::xml_node<char> * const root = doc.allocate_node( rapidxml::node_element, "Parent" );
  doc.append_node( root );
  LlmConversationHistory::toXml( first, root, &doc );
  vector<shared_ptr<LlmInteraction>> second;
  LlmConversationHistory::fromXml( root, second );

  for( const vector<shared_ptr<LlmInteraction>> &convos : { first, second } )
  {
    BOOST_REQUIRE_EQUAL( convos.size(), 1 );
    BOOST_REQUIRE_EQUAL( convos[0]->responses.size(), 3 );
    const auto turn_time = [&convos]( const size_t i ) -> long long {
      return chrono::system_clock::to_time_t( convos[0]->responses[i]->timestamp() );
    };
    BOOST_CHECK_EQUAL( turn_time(0), 1735000001 );
    BOOST_CHECK_EQUAL( turn_time(1), 1735000300 );
    BOOST_CHECK_EQUAL( turn_time(2), 1735000000 );  // that of the conversation
  }
}//TurnTimes


// The arguments of a tool call are always a JSON object, which is what LLM providers expect to be sent.
BOOST_AUTO_TEST_CASE( ToolCallArgumentsRoundTrip )
{
  LlmConversationHistory history;
  const shared_ptr<LlmInteraction> convo = history.addUserMessageToMainConversation( "What is loaded?" );
  history.addToolCalls( { LlmToolCall( "get_loaded_spectra", "call_1", nlohmann::json::object() ),
                          LlmToolCall( "get_peaks", "call_2", { {"specType", "Background"} } ) }, "", convo );

  rapidxml::xml_document<char> doc;
  rapidxml::xml_node<char> * const root = doc.allocate_node( rapidxml::node_element, "Parent" );
  doc.append_node( root );
  history.toXml( root, &doc );
  LlmConversationHistory loaded;
  loaded.fromXml( root );

  const nlohmann::json messages = loaded.toApiFormat();
  BOOST_REQUIRE_EQUAL( messages.size(), 2 );
  BOOST_REQUIRE_EQUAL( messages[1]["tool_calls"].size(), 2 );
  BOOST_CHECK_EQUAL( messages[1]["tool_calls"][0]["function"]["arguments"], "{}" );
  BOOST_CHECK_EQUAL( messages[1]["tool_calls"][1]["function"]["arguments"], "{\"specType\":\"Background\"}" );

  // Arguments nested so deep that copying them could overflow the stack are not used.
  const string deep = "{\"a\":" + string( 200000, '[' ) + string( 200000, ']' ) + "}";
  const vector<shared_ptr<LlmInteraction>> nested = conversations_from_xml(
    "<Conversation type=\"user\" agentType=\"MainAgent\"><Responses><Response type=\"tool_call\"><ToolCalls>"
    "<ToolCall><ToolName>get_peaks</ToolName><ToolParameters>" + deep + "</ToolParameters></ToolCall>"
    "</ToolCalls></Response></Responses></Conversation>" );
  BOOST_REQUIRE_EQUAL( nested.size(), 1 );
  const shared_ptr<const LlmToolRequest> request = dynamic_pointer_cast<const LlmToolRequest>( nested[0]->responses.at(0) );
  BOOST_REQUIRE( request && (request->toolCalls().size() == 1) );
  BOOST_CHECK( request->toolCalls()[0].toolParameters == nlohmann::json::object() );
}//ToolCallArgumentsRoundTrip
