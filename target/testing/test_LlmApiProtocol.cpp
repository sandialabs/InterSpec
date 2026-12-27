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

#include <string>
#include <vector>
#include <memory>
#include <variant>
#include <iostream>
#include <algorithm>

#define BOOST_TEST_MODULE LlmApiProtocol_suite
#include <boost/test/included/unit_test.hpp>

#include "external_libs/SpecUtils/3rdparty/nlohmann/json.hpp"

#include "SpecUtils/StringAlgo.h"

#include "InterSpec/LlmConfig.h"
#include "InterSpec/LlmApiProtocol.h"
#include "InterSpec/LlmConversationHistory.h"

using namespace std;
using json = nlohmann::json;

using ApiFormat = LlmConfig::LlmApi::ApiFormat;

/* These tests pin the Anthropic prompt-cache breakpoint placement.

 Anthropic caching is an exact prefix match terminating at an explicitly marked content block, so a
 marker placed on a block that the *next* request will not reproduce can never be read back - it
 only ever pays the cache-write premium.  The state-machine reminder appended by
 appendEphemeralUserNote() is exactly such a block: it is deliberately not persisted into history.
 */
namespace
{
  /** A minimal Anthropic-format LlmApi with one provider and one active model. */
  LlmConfig::LlmApi make_anthropic_api()
  {
    LlmConfig::LlmApi api;
    api.enabled = true;

    LlmConfig::LlmApi::ModelInfo m;
    m.name = "claude-opus-4-8";
    m.maxTokens = 32000;
    m.reasoning = false;  // keep thinking off so tool_choice/temperature stay deterministic

    LlmConfig::LlmApi::ApiProvider p;
    p.apiEndpoint = "https://api.anthropic.com/v1/messages";
    p.apiFormat = ApiFormat::Anthropic;
    p.models.push_back( m );

    api.providers.push_back( p );
    return api;
  }//make_anthropic_api()


  std::vector<NormalizedTool> make_tools()
  {
    NormalizedTool t;
    t.name = "get_peaks";
    t.description = "Return the currently fit peaks.";
    t.parameters = json::parse( R"({"type":"object","properties":{}})" );
    return { t };
  }//make_tools()


  /** The text of the not-persisted state-machine reminder, as LlmInterface builds it. */
  string state_note( const string &state )
  {
    return "[System: Current workflow state is " + state
           + ". Allowed transitions: done. Call set_workflow_state when ready to transition.]";
  }


  /** Flatten `messages` into one entry per content block, as "role|<block json>", with any
   `cache_control` marker stripped.  Markers legitimately move between requests, so they must not
   participate in the prefix comparison - only the block *content* is part of the cache key.
   */
  vector<string> flatten_blocks( const json &messages )
  {
    vector<string> out;
    if( !messages.is_array() )
      return out;

    for( const json &msg : messages )
    {
      const string role = msg.value( "role", "" );
      if( !msg.contains("content") )
        continue;

      const json &content = msg["content"];
      if( content.is_string() )
      {
        json b;
        b["type"] = "text";
        b["text"] = content.get<string>();
        out.push_back( role + "|" + b.dump() );
      }else if( content.is_array() )
      {
        for( json block : content )   // by value: we strip the marker below
        {
          if( block.is_object() )
            block.erase( "cache_control" );
          out.push_back( role + "|" + block.dump() );
        }
      }
    }//for( msg : messages )

    return out;
  }//flatten_blocks(...)


  /** Index (into flatten_blocks()) one past the last `cache_control` marker, i.e. the number of
   leading blocks that the provider will store as the cached prefix.  Zero if unmarked.
   */
  size_t cached_prefix_len( const json &messages )
  {
    size_t idx = 0, lastMarked = 0;
    if( !messages.is_array() )
      return 0;

    for( const json &msg : messages )
    {
      if( !msg.contains("content") )
        continue;

      const json &content = msg["content"];
      if( content.is_string() )
      {
        idx += 1;
      }else if( content.is_array() )
      {
        for( const json &block : content )
        {
          idx += 1;
          if( block.is_object() && block.contains("cache_control") )
            lastMarked = idx;
        }
      }
    }//for( msg : messages )

    return lastMarked;
  }//cached_prefix_len(...)


  size_t count_markers( const json &messages )
  {
    size_t n = 0;
    if( !messages.is_array() )
      return n;

    for( const json &msg : messages )
    {
      if( !msg.contains("content") || !msg["content"].is_array() )
        continue;
      for( const json &block : msg["content"] )
        n += (block.is_object() && block.contains("cache_control")) ? 1 : 0;
    }

    return n;
  }//count_markers(...)


  /** Whether any marked block's text is the state-machine reminder. */
  bool marker_on_state_note( const json &messages )
  {
    if( !messages.is_array() )
      return false;

    for( const json &msg : messages )
    {
      if( !msg.contains("content") || !msg["content"].is_array() )
        continue;

      for( const json &block : msg["content"] )
      {
        if( !block.is_object() || !block.contains("cache_control") )
          continue;

        const string txt = block.value( "text", "" );
        if( txt.rfind( "[System: Current workflow state is", 0 ) == 0 )
          return true;
      }
    }//for( msg : messages )

    return false;
  }//marker_on_state_note(...)
}//namespace


BOOST_AUTO_TEST_CASE( AnthropicCacheBreakpointNotOnEphemeralNote )
{
  const unique_ptr<const LlmApiProtocol> proto = LlmApiProtocol::create( ApiFormat::Anthropic );
  BOOST_REQUIRE( !!proto );

  json messages = json::array();
  messages.push_back( json{ {"role","user"}, {"content","Context:\nTh232 spectrum\n\nTask:\nCalibrate energy."} } );

  proto->placeConversationCacheBreakpoints( messages );
  proto->appendEphemeralUserNote( messages, state_note("gather_peaks") );

  const json req = proto->buildRequestBody( make_anthropic_api(), "You are the energy calibration agent.",
                                            messages, make_tools(), ToolChoice::Auto );

  BOOST_REQUIRE( req.contains("messages") );

  // The reminder is rebuilt (or gone) next round, so a marker on it can never be read back.
  BOOST_CHECK_MESSAGE( !marker_on_state_note( req["messages"] ),
                       "cache_control must not land on the ephemeral state-machine reminder" );

  // Something must still be marked, or the conversation is not cached at all.
  BOOST_CHECK_GT( count_markers( req["messages"] ), 0u );
}


BOOST_AUTO_TEST_CASE( AnthropicCachedPrefixSurvivesToNextRequest )
{
  const unique_ptr<const LlmApiProtocol> proto = LlmApiProtocol::create( ApiFormat::Anthropic );
  BOOST_REQUIRE( !!proto );

  const LlmConfig::LlmApi api = make_anthropic_api();
  const vector<NormalizedTool> tools = make_tools();
  const string sysPrompt = "You are the energy calibration agent.";
  const string initialTurn = "Context:\nTh232 spectrum\n\nTask:\nCalibrate energy.";

  // --- Round 1: the sub-agent's opening turn. -------------------------------------------------
  json msgs1 = json::array();
  msgs1.push_back( json{ {"role","user"}, {"content",initialTurn} } );
  proto->placeConversationCacheBreakpoints( msgs1 );
  proto->appendEphemeralUserNote( msgs1, state_note("gather_peaks") );
  const json req1 = proto->buildRequestBody( api, sysPrompt, msgs1, tools, ToolChoice::Auto );

  // --- Round 2: the model called a tool, we fed the result back, state advanced. ---------------
  json msgs2 = json::array();
  msgs2.push_back( json{ {"role","user"}, {"content",initialTurn} } );
  msgs2.push_back( json{ {"role","assistant"}, {"content", json::array({
      json{ {"type","tool_use"}, {"id","toolu_1"}, {"name","get_peaks"}, {"input",json::object()} } }) } } );
  msgs2.push_back( json{ {"role","user"}, {"content", json::array({
      json{ {"type","tool_result"}, {"tool_use_id","toolu_1"}, {"content","1460.8 keV, 2614.5 keV"} } }) } } );
  proto->placeConversationCacheBreakpoints( msgs2 );
  proto->appendEphemeralUserNote( msgs2, state_note("fit_calibration") );  // different state text
  const json req2 = proto->buildRequestBody( api, sysPrompt, msgs2, tools, ToolChoice::Auto );

  const size_t prefixLen = cached_prefix_len( req1["messages"] );
  BOOST_REQUIRE_MESSAGE( prefixLen > 0, "round 1 wrote no cache breakpoint" );

  const vector<string> blocks1 = flatten_blocks( req1["messages"] );
  const vector<string> blocks2 = flatten_blocks( req2["messages"] );

  BOOST_REQUIRE_GE( blocks1.size(), prefixLen );
  BOOST_REQUIRE_MESSAGE( blocks2.size() >= prefixLen,
                         "round 2 is shorter than round 1's cached prefix" );

  // THE invariant: everything round 1 asked the provider to cache must reappear, byte-identical
  // and in the same position, in round 2 - otherwise the entry is unreadable and we paid the
  // cache-write premium for nothing.
  for( size_t i = 0; i < prefixLen; ++i )
  {
    BOOST_CHECK_MESSAGE( blocks1[i] == blocks2[i],
        "cached prefix diverges at block " + std::to_string(i)
        + "\n  round 1: " + blocks1[i] + "\n  round 2: " + blocks2[i] );
  }

  BOOST_CHECK( !marker_on_state_note( req2["messages"] ) );
}


BOOST_AUTO_TEST_CASE( AnthropicCacheBreakpointCountWithinApiLimit )
{
  const unique_ptr<const LlmApiProtocol> proto = LlmApiProtocol::create( ApiFormat::Anthropic );
  BOOST_REQUIRE( !!proto );

  json messages = json::array();
  for( int i = 0; i < 6; ++i )
  {
    messages.push_back( json{ {"role","user"}, {"content", json::array({
        json{ {"type","tool_result"}, {"tool_use_id","toolu_" + std::to_string(i)}, {"content","ok"} } }) } } );
    messages.push_back( json{ {"role","assistant"}, {"content", json::array({
        json{ {"type","tool_use"}, {"id","toolu_" + std::to_string(i+1)}, {"name","get_peaks"}, {"input",json::object()} } }) } } );
  }
  messages.push_back( json{ {"role","user"}, {"content","and now summarize"} } );

  proto->placeConversationCacheBreakpoints( messages );
  proto->appendEphemeralUserNote( messages, state_note("summarize") );

  const json req = proto->buildRequestBody( make_anthropic_api(), "sys", messages, make_tools(), ToolChoice::Auto );

  // Anthropic allows at most 4 breakpoints per request; the `system` block already uses one.
  BOOST_CHECK_LE( count_markers( req["messages"] ), 3u );
  BOOST_CHECK_GT( count_markers( req["messages"] ), 0u );
  BOOST_CHECK( !marker_on_state_note( req["messages"] ) );
}


BOOST_AUTO_TEST_CASE( AnthropicCacheBreakpointWithoutEphemeralNote )
{
  // The MainAgent has no state machine, so appendEphemeralUserNote() is never called for it.
  // buildRequestBody() must still place the conversation breakpoints itself.
  const unique_ptr<const LlmApiProtocol> proto = LlmApiProtocol::create( ApiFormat::Anthropic );
  BOOST_REQUIRE( !!proto );

  json messages = json::array();
  messages.push_back( json{ {"role","user"}, {"content","Fit the 1460 keV peak"} } );
  messages.push_back( json{ {"role","assistant"}, {"content", json::array({
      json{ {"type","tool_use"}, {"id","toolu_1"}, {"name","get_peaks"}, {"input",json::object()} } }) } } );
  messages.push_back( json{ {"role","user"}, {"content", json::array({
      json{ {"type","tool_result"}, {"tool_use_id","toolu_1"}, {"content","fit ok"} } }) } } );

  proto->placeConversationCacheBreakpoints( messages );
  const json req = proto->buildRequestBody( make_anthropic_api(), "sys", messages, make_tools(), ToolChoice::Auto );

  BOOST_CHECK_GT( count_markers( req["messages"] ), 0u );
  BOOST_CHECK_LE( count_markers( req["messages"] ), 3u );

  // The newest user turn must carry a marker - that is the entry the next round reads back.
  const json &lastMsg = req["messages"].back();
  BOOST_REQUIRE( lastMsg["content"].is_array() );
  BOOST_CHECK( lastMsg["content"].back().contains("cache_control") );
}


BOOST_AUTO_TEST_CASE( AnthropicSystemBlockCarriesBreakpoint )
{
  const unique_ptr<const LlmApiProtocol> proto = LlmApiProtocol::create( ApiFormat::Anthropic );
  BOOST_REQUIRE( !!proto );

  json messages = json::array();
  messages.push_back( json{ {"role","user"}, {"content","hello"} } );

  const json req = proto->buildRequestBody( make_anthropic_api(), "a stable system prompt",
                                            messages, make_tools(), ToolChoice::Auto );

  // Tools render before system, so this one marker caches the whole tools+system prefix.
  BOOST_REQUIRE( req.contains("system") );
  BOOST_REQUIRE( req["system"].is_array() );
  BOOST_REQUIRE( !req["system"].empty() );
  BOOST_CHECK( req["system"].back().contains("cache_control") );
  BOOST_CHECK_EQUAL( req["system"].back()["cache_control"].value("type",""), string("ephemeral") );
}


BOOST_AUTO_TEST_CASE( AnthropicUserTurnWireShapeStableAcrossRounds )
{
  // Marking is what promotes a user turn's string content to a block array.  If only the marked
  // turns were promoted, a message's wire shape would oscillate between rounds (array while it is
  // the head/anchor, bare string once it is neither), and whether the provider treats the two
  // shapes as the same cached content would become a silent, cost-only assumption.
  const unique_ptr<const LlmApiProtocol> proto = LlmApiProtocol::create( ApiFormat::Anthropic );
  BOOST_REQUIRE( !!proto );

  const string opening = "Context:\nTh232 spectrum\n\nTask:\nCalibrate energy.";

  json round1 = json::array();
  round1.push_back( json{ {"role","user"}, {"content",opening} } );
  proto->placeConversationCacheBreakpoints( round1 );

  // Three user turns later the opening turn is neither head nor anchor.
  json round3 = json::array();
  round3.push_back( json{ {"role","user"}, {"content",opening} } );
  for( int i = 1; i <= 2; ++i )
  {
    round3.push_back( json{ {"role","assistant"}, {"content", json::array({
        json{ {"type","tool_use"}, {"id","toolu_" + std::to_string(i)}, {"name","get_peaks"}, {"input",json::object()} } }) } } );
    round3.push_back( json{ {"role","user"}, {"content", json::array({
        json{ {"type","tool_result"}, {"tool_use_id","toolu_" + std::to_string(i)}, {"content","ok"} } }) } } );
  }
  proto->placeConversationCacheBreakpoints( round3 );

  json shape1 = round1[0]["content"];
  json shape3 = round3[0]["content"];
  for( json &b : shape1 ) if( b.is_object() ) b.erase( "cache_control" );
  for( json &b : shape3 ) if( b.is_object() ) b.erase( "cache_control" );

  BOOST_CHECK_MESSAGE( shape1 == shape3,
      "opening user turn changed wire shape between rounds\n  round 1: " + shape1.dump()
      + "\n  round 3: " + shape3.dump() );
}


BOOST_AUTO_TEST_CASE( AnthropicNoBreakpointOnNoteWhenNothingElseIsMarkable )
{
  // A ToolResult turn carrying zero tool calls serializes to an EMPTY content array, which is not
  // markable.  Placement must then mark nothing at all rather than falling through and marking the
  // ephemeral note - the note is the one block guaranteed not to reappear next round.
  const unique_ptr<const LlmApiProtocol> proto = LlmApiProtocol::create( ApiFormat::Anthropic );
  BOOST_REQUIRE( !!proto );

  json messages = json::array();
  messages.push_back( json{ {"role","user"}, {"content", json::array()} } );  // empty tool-result turn

  proto->placeConversationCacheBreakpoints( messages );
  proto->appendEphemeralUserNote( messages, state_note("gather_peaks") );

  const json req = proto->buildRequestBody( make_anthropic_api(), "sys", messages, make_tools(), ToolChoice::Auto );

  BOOST_CHECK_MESSAGE( !marker_on_state_note( req["messages"] ),
                       "cache_control fell through onto the ephemeral reminder" );
  BOOST_CHECK_EQUAL( count_markers( req["messages"] ), 0u );
}


BOOST_AUTO_TEST_CASE( AnthropicOneShotRequestGetsNoMessageBreakpoint )
{
  // The compaction request is one-shot: its prompt differs every time, so a message-level marker
  // could never be read back and would be a pure cache-write surcharge.  buildRequestBody() must
  // not place one on its own - only the caller knows a conversation will be continued.
  const unique_ptr<const LlmApiProtocol> proto = LlmApiProtocol::create( ApiFormat::Anthropic );
  BOOST_REQUIRE( !!proto );

  json messages = json::array();
  messages.push_back( json{ {"role","user"}, {"content","Summarize the following conversation: ..."} } );

  const std::vector<NormalizedTool> noTools;
  const json req = proto->buildRequestBody( make_anthropic_api(), "compaction system prompt",
                                            messages, noTools, ToolChoice::Auto );

  BOOST_CHECK_EQUAL( count_markers( req["messages"] ), 0u );

  // ...but the system prompt is reused across compactions, so it keeps its breakpoint.
  BOOST_REQUIRE( req["system"].is_array() && !req["system"].empty() );
  BOOST_CHECK( req["system"].back().contains("cache_control") );
}


/* Claude thinking / sampling parameters depend on the model generation; sending the wrong form is
 a 400 from the API, so pin which models get which. */
BOOST_AUTO_TEST_CASE( AnthropicThinkingFormPerModel )
{
  const unique_ptr<const LlmApiProtocol> proto = LlmApiProtocol::create( ApiFormat::Anthropic );
  BOOST_REQUIRE( !!proto );

  json messages = json::array();
  messages.push_back( json{ {"role","user"}, {"content","Identify the nuclides."} } );

  const auto request_for = [&]( const string &model, const std::variant<bool,LlmConfig::LlmApi::ReasoningEffort> &reasoning,
                                const ToolChoice choice ) -> json {
    LlmConfig::LlmApi api = make_anthropic_api();
    api.providers[0].models[0].name = model;
    api.providers[0].models[0].reasoning = reasoning;
    api.providers[0].models[0].temperature = 0.3;
    return proto->buildRequestBody( api, "sys", messages, make_tools(), choice );
  };

  const LlmConfig::LlmApi::ReasoningEffort high = LlmConfig::LlmApi::ReasoningEffort::high;

  // Claude 4.6+ get adaptive thinking, with the effort level in output_config.
  for( const char *model : { "claude-opus-4-6", "claude-sonnet-4-6", "claude-opus-5-5", "claude-sonnet-5-5",
                             "claude-haiku-5-5", "claude-fable-5-1", "anthropic/claude-opus-4.8", "claude-opus-6" } )
  {
    const json req = request_for( model, high, ToolChoice::Auto );
    BOOST_CHECK_MESSAGE( req["thinking"].value("type","") == "adaptive", model << ": " << req["thinking"].dump() );
    BOOST_CHECK_MESSAGE( req.contains("output_config") && (req["output_config"].value("effort","") == "high"),
                         model << ": effort not sent" );
  }

  // Plain "on" leaves the model's default effort.
  BOOST_CHECK( !request_for( "claude-opus-5-5", true, ToolChoice::Auto ).contains("output_config") );

  // Earlier models (and Haiku 4.5) need an explicit thinking budget, and must not get an effort.
  for( const char *model : { "claude-sonnet-4-5", "claude-sonnet-4-5-20250929", "claude-opus-4-5", "claude-opus-4-1",
                             "claude-sonnet-4-20250514", "claude-opus-4-0", "claude-haiku-4-5",
                             "anthropic/claude-sonnet-4.5", "anthropic.claude-haiku-4-5-20251001-v1:0",
                             "claude-opus-4-5@20251101", "claude-3-7-sonnet-latest", "claude-3.5-haiku" } )
  {
    const json req = request_for( model, high, ToolChoice::Auto );
    BOOST_CHECK_MESSAGE( req["thinking"].value("type","") == "enabled", model << ": " << req["thinking"].dump() );
    BOOST_CHECK_MESSAGE( req["thinking"].contains("budget_tokens"), model << ": no budget" );
    BOOST_CHECK_MESSAGE( !req.contains("output_config"), model << ": effort sent" );
  }

  // Temperature: never with thinking on; with thinking off, only to models that accept it.
  BOOST_CHECK( !request_for( "claude-sonnet-4-5", high, ToolChoice::Auto ).contains("temperature") );
  BOOST_CHECK( request_for( "claude-sonnet-4-5", false, ToolChoice::Auto ).contains("temperature") );
  BOOST_CHECK( request_for( "claude-opus-4-6", false, ToolChoice::Auto ).contains("temperature") );
  for( const char *model : { "claude-opus-4-7", "claude-opus-5-5", "claude-sonnet-5", "claude-haiku-5-5", "claude-fable-5" } )
    BOOST_CHECK_MESSAGE( !request_for( model, false, ToolChoice::Auto ).contains("temperature"), model << ": temperature sent" );

  // Forced tool use: only with thinking off, and not to models that reject it.
  BOOST_CHECK_EQUAL( request_for( "claude-opus-4-8", false, ToolChoice::Required )["tool_choice"].value("type",""), "any" );
  BOOST_CHECK_EQUAL( request_for( "claude-opus-4-8", high, ToolChoice::Required )["tool_choice"].value("type",""), "auto" );
  for( const char *model : { "claude-opus-5-5", "claude-sonnet-5-5", "claude-fable-5-1" } )
    BOOST_CHECK_MESSAGE( request_for( model, false, ToolChoice::Required )["tool_choice"].value("type","") == "auto",
                         model << ": forced tool_choice" );
}//AnthropicThinkingFormPerModel


// Anthropic rejects oneOf/anyOf/allOf at the top level of a tool's input_schema, so those must be
//  stripped for that format only - nested combinators, and every other format, keep the full schema.
BOOST_AUTO_TEST_CASE( AnthropicStripsTopLevelSchemaCombinators )
{
  NormalizedTool tool;
  tool.name = "modify_config";
  tool.description = "Modify the config.";
  tool.parameters = json::parse( R"({
    "type": "object",
    "properties": {
      "operation": { "type": "string", "enum": ["add", "remove"] },
      "value": { "oneOf": [ {"type": "string"}, {"type": "number"} ] }
    },
    "required": ["operation"],
    "allOf": [ { "if": {"properties": {"operation": {"const": "add"}}}, "then": {"required": ["value"]} } ],
    "anyOf": [ {"required": ["operation"]} ]
  })" );
  const vector<NormalizedTool> tools{ tool };
  const json messages = json::array( { json{ {"role","user"}, {"content","hi"} } } );
  const LlmConfig::LlmApi api = make_anthropic_api();

  const json anthropicReq = LlmApiProtocol::create( ApiFormat::Anthropic )
                                ->buildRequestBody( api, "sys", messages, tools, ToolChoice::Auto );
  BOOST_REQUIRE( anthropicReq.contains("tools") && (anthropicReq["tools"].size() == 1) );
  const json &schema = anthropicReq["tools"][0]["input_schema"];
  BOOST_CHECK( !schema.contains("allOf") );
  BOOST_CHECK( !schema.contains("anyOf") );
  BOOST_CHECK_EQUAL( schema.value("type", ""), "object" );
  BOOST_CHECK( schema["required"] == tool.parameters["required"] );
  BOOST_CHECK( schema["properties"] == tool.parameters["properties"] );  // nested oneOf kept

  const json chatReq = LlmApiProtocol::create( ApiFormat::OpenAiChat )
                           ->buildRequestBody( api, "sys", messages, tools, ToolChoice::Auto );
  BOOST_CHECK( chatReq["tools"][0]["function"]["parameters"] == tool.parameters );

  const json responsesReq = LlmApiProtocol::create( ApiFormat::OpenAiResponses )
                                ->buildRequestBody( api, "sys", messages, tools, ToolChoice::Auto );
  BOOST_CHECK( responsesReq["tools"][0]["parameters"] == tool.parameters );
  // Responses defaults `strict` to true (forcing every property to be required); we opt out.
  BOOST_CHECK( responsesReq["tools"][0].value( "strict", true ) == false );
}//AnthropicStripsTopLevelSchemaCombinators


// Provider-reported cost (OpenRouter `usage.cost`) is read by every wire format, is absent when the
//  provider does not report it, and for BYOK requests includes the upstream provider's charge.
BOOST_AUTO_TEST_CASE( ParseResponseCost )
{
  const unique_ptr<const LlmApiProtocol> chat = LlmApiProtocol::create( ApiFormat::OpenAiChat );
  const json chatChoices = json::parse( R"([{"message":{"role":"assistant","content":"hi"},"finish_reason":"stop"}])" );

  const auto chat_response = [&chatChoices]( const json &usage ) -> json {
    json resp;
    resp["choices"] = chatChoices;
    resp["usage"] = usage;
    return resp;
  };

  // OpenRouter chat completion with a cost
  {
    const ParsedLlmResponse parsed = chat->parseResponse( chat_response( json::parse(
      R"({"prompt_tokens":100,"completion_tokens":20,"total_tokens":120,"cost":0.00123})" ) ) );
    BOOST_REQUIRE( parsed.cost.has_value() );
    BOOST_CHECK_CLOSE( parsed.cost.value(), 0.00123, 1.0E-9 );
    BOOST_CHECK( parsed.totalTokens == size_t(120) );
  }

  // A provider that reports no cost - e.g., OpenAI itself
  {
    const ParsedLlmResponse parsed = chat->parseResponse( chat_response( json::parse(
      R"({"prompt_tokens":100,"completion_tokens":20,"total_tokens":120})" ) ) );
    BOOST_CHECK( !parsed.cost.has_value() );
  }

  // A free model reports a cost of zero, which must be kept (displayed as $0.00)
  {
    const ParsedLlmResponse parsed = chat->parseResponse( chat_response( json::parse(
      R"({"prompt_tokens":100,"completion_tokens":20,"cost":0})" ) ) );
    BOOST_REQUIRE( parsed.cost.has_value() );
    BOOST_CHECK_EQUAL( parsed.cost.value(), 0.0 );
  }

  // BYOK: usage.cost is only OpenRouter's fee; the upstream provider's charge is added to it
  {
    const ParsedLlmResponse parsed = chat->parseResponse( chat_response( json::parse(
      R"({"prompt_tokens":100,"completion_tokens":20,"is_byok":true,"cost":0.001,
          "cost_details":{"upstream_inference_cost":0.02}})" ) ) );
    BOOST_REQUIRE( parsed.cost.has_value() );
    BOOST_CHECK_CLOSE( parsed.cost.value(), 0.021, 1.0E-9 );
  }

  // Not BYOK: an upstream cost is already included in usage.cost, so must not be added again
  {
    const ParsedLlmResponse parsed = chat->parseResponse( chat_response( json::parse(
      R"({"prompt_tokens":100,"completion_tokens":20,"is_byok":false,"cost":0.02,
          "cost_details":{"upstream_inference_cost":0.02}})" ) ) );
    BOOST_REQUIRE( parsed.cost.has_value() );
    BOOST_CHECK_CLOSE( parsed.cost.value(), 0.02, 1.0E-9 );
  }

  // Malformed costs are ignored rather than shown
  {
    const ParsedLlmResponse strCost = chat->parseResponse( chat_response( json::parse(
      R"({"prompt_tokens":100,"completion_tokens":20,"cost":"0.01"})" ) ) );
    BOOST_CHECK( !strCost.cost.has_value() );

    const ParsedLlmResponse negCost = chat->parseResponse( chat_response( json::parse(
      R"({"prompt_tokens":100,"completion_tokens":20,"cost":-1.0})" ) ) );
    BOOST_CHECK( !negCost.cost.has_value() );
  }

  // Anthropic Messages format (e.g., OpenRouter's /v1/messages)
  {
    const ParsedLlmResponse parsed = LlmApiProtocol::create( ApiFormat::Anthropic )->parseResponse( json::parse(
      R"({"content":[{"type":"text","text":"hi"}],"stop_reason":"end_turn",
          "usage":{"input_tokens":10,"output_tokens":5,"cost":0.0042}})" ) );
    BOOST_REQUIRE( parsed.cost.has_value() );
    BOOST_CHECK_CLOSE( parsed.cost.value(), 0.0042, 1.0E-9 );

    const ParsedLlmResponse noCost = LlmApiProtocol::create( ApiFormat::Anthropic )->parseResponse( json::parse(
      R"({"content":[{"type":"text","text":"hi"}],"stop_reason":"end_turn",
          "usage":{"input_tokens":10,"output_tokens":5}})" ) );
    BOOST_CHECK( !noCost.cost.has_value() );
  }

  // OpenAI Responses format
  {
    const ParsedLlmResponse parsed = LlmApiProtocol::create( ApiFormat::OpenAiResponses )->parseResponse( json::parse(
      R"({"status":"completed","output":[{"type":"message","content":[{"type":"output_text","text":"hi"}]}],
          "usage":{"input_tokens":10,"output_tokens":5,"total_tokens":15,"cost":0.5}})" ) );
    BOOST_REQUIRE( parsed.cost.has_value() );
    BOOST_CHECK_CLOSE( parsed.cost.value(), 0.5, 1.0E-9 );
  }
}//ParseResponseCost


// If a reply was ended by a length limit, its last tool call may be missing part of its arguments.
BOOST_AUTO_TEST_CASE( CutOffReplies )
{
  struct Example{ ApiFormat format; bool cutOff; vector<bool> callsCutOff; const char *response; };
  const vector<Example> examples{
    { ApiFormat::OpenAiChat, false, {false, false},
      R"({"choices":[{"finish_reason":"tool_calls","message":{"tool_calls":[
           {"id":"a","function":{"name":"x","arguments":"{\"energy\": 14"}},{"id":"b","function":{"name":"x","arguments":""}}]}}]})" },
    { ApiFormat::OpenAiChat, true, {false, true},
      R"({"choices":[{"finish_reason":"length","message":{"tool_calls":[
           {"id":"a","function":{"name":"x","arguments":""}},{"id":"b","function":{"name":"x","arguments":"{\"energy\": 14"}}]}}]})" },
    { ApiFormat::OpenAiChat, true, {false},
      R"({"choices":[{"finish_reason":"length","message":{"tool_calls":[{"id":"a","function":{"name":"x","arguments":"{\"energy\": 14}"}}]}}]})" },
    { ApiFormat::OpenAiChat, true, {}, R"({"choices":[{"finish_reason":"length","message":{"content":"The peaks are"}}]})" },
    { ApiFormat::OpenAiChat, false, {}, R"({"choices":[{"finish_reason":null,"message":{"content":"The peaks are"}}]})" },
    { ApiFormat::Anthropic, false, {false},
      R"({"stop_reason":"tool_use","content":[{"type":"tool_use","id":"a","name":"x","input":{"energy":14}}]})" },
    { ApiFormat::Anthropic, true, {false, true},
      R"({"stop_reason":"max_tokens","content":[{"type":"tool_use","id":"a","name":"x","input":{}},{"type":"tool_use","id":"b","name":"x","input":{"energy":14}}]})" },
    { ApiFormat::Anthropic, true, {false},
      R"({"stop_reason":"max_tokens","content":[{"type":"tool_use","id":"a","name":"x","input":{"energy":14}},{"type":"text","text":"Now"}]})" },
    { ApiFormat::OpenAiResponses, false, {false},
      R"({"status":"completed","output":[{"type":"function_call","call_id":"a","name":"x","arguments":"{\"energy\": 14}"}]})" },
    { ApiFormat::OpenAiResponses, true, {true},
      R"({"status":"incomplete","output":[{"type":"function_call","call_id":"a","name":"x","arguments":"{\"energy\": 14"}]})" }
  };
  for( const Example &example : examples )
  {
    BOOST_TEST_CONTEXT( example.response )
    {
      const ParsedLlmResponse parsed = LlmApiProtocol::create( example.format )->parseResponse( json::parse( example.response ) );
      BOOST_CHECK_EQUAL( parsed.cutOff, example.cutOff );
      BOOST_REQUIRE_EQUAL( parsed.toolCalls.size(), example.callsCutOff.size() );
      for( size_t i = 0; i < parsed.toolCalls.size(); ++i )
        BOOST_CHECK_EQUAL( parsed.toolCalls[i].cutOff, example.callsCutOff[i] );
    }
  }//for( const Example &example : examples )
}//CutOffReplies


// What the LLM wrote along with a tool call goes back to it ahead of the call, in each format.
BOOST_AUTO_TEST_CASE( TextAlongWithToolCall )
{
  for( const bool with_thinking : { false, true } )
  {
    for( const string text : { "Cs137 is confirmed; checking K40.", "" } )
    {
      LlmConversationHistory history;
      const shared_ptr<LlmInteraction> convo = history.addUserMessageToMainConversation( "Identify it" );
      const shared_ptr<LlmToolRequest> request = history.addToolCalls( { LlmToolCall( "get_peaks", "call_1", json::object() ) },
                                                                       "", convo, nullopt, text );
      BOOST_REQUIRE( request );
      if( with_thinking )
      {
        request->setThinkingContent( "Hmm." );
        request->setThinkingSignature( "sig" );
      }
      history.addToolResults( { LlmToolCall( "get_peaks", "call_1", json::object() ) }, "", convo );

      const auto serialized = [&convo]( const ApiFormat format ) -> json {
        return LlmApiProtocol::create( format )->serializeConversations( { convo } );
      };
      const json text_block = { {"type", "text"}, {"text", text} };
      const auto check_blocks = [&]( const json &blocks ){
        vector<string> types, expected;
        for( const json &block : blocks )
          types.push_back( block.value( "type", "" ) );
        if( with_thinking )
          expected.push_back( "thinking" );
        if( !text.empty() )
          expected.push_back( "text" );
        expected.push_back( "tool_use" );
        BOOST_CHECK( types == expected );
        BOOST_CHECK_EQUAL( std::count( begin(blocks), end(blocks), text_block ), text.empty() ? 0 : 1 );
      };

      // The signature is from Anthropic's API, so the thinking is not sent to the others.
      const json chat = serialized( ApiFormat::OpenAiChat );
      BOOST_REQUIRE_EQUAL( chat.size(), 3 );
      BOOST_CHECK_EQUAL( chat[1]["content"], text.empty() ? json() : json( text ) );
      BOOST_CHECK_EQUAL( chat[1]["tool_calls"].size(), 1 );

      const json anthropic = serialized( ApiFormat::Anthropic );
      BOOST_REQUIRE_EQUAL( anthropic.size(), 3 );
      check_blocks( anthropic[1]["content"] );

      const json responses = serialized( ApiFormat::OpenAiResponses );
      BOOST_REQUIRE_EQUAL( responses.size(), text.empty() ? 3 : 4 );
      if( !text.empty() )
        BOOST_CHECK_EQUAL( responses[1], json({ {"role", "assistant"}, {"content", text} }) );
      BOOST_CHECK_EQUAL( responses[responses.size() - 2].value( "type", "" ), "function_call" );
    }//for( const string text : ... )
  }//for( const bool with_thinking : { false, true } )
}//TextAlongWithToolCall


// A null, or anything else that is not a string, where there should be a string must not lose the rest of the reply.
BOOST_AUTO_TEST_CASE( NullsInResponse )
{
  const pair<ApiFormat,const char *> examples[] = {
    { ApiFormat::OpenAiChat,
      R"({"choices":[{"message":{"content":"hi","tool_calls":[{"id":null,"type":null,"function":{"name":"get_peaks","arguments":"{}"}}]}}]})" },
    { ApiFormat::OpenAiChat,
      R"({"choices":[{"message":{"content":[{"type":"thinking","thinking":[{"type":"text","text":"Hmm"}]},{"type":"text","text":"hi"},
          {"type":"text","text":null}],"reasoning_details":[{"type":null}],"tool_calls":[{"function":{"name":"get_peaks","arguments":"{}"}}]}}]})" },
    { ApiFormat::Anthropic,
      R"({"model":null,"stop_reason":null,"content":[{"type":"thinking","thinking":null,"signature":null},{"type":"text","text":"hi"},{"type":"text","text":null},
          {"type":"tool_use","id":null,"name":"get_peaks","input":{}}]})" },
    { ApiFormat::OpenAiResponses,
      R"({"status":null,"output":[{"type":null},{"type":"message","content":[{"type":"output_text","text":"hi"},{"type":"output_text","text":null}]},
          {"type":"function_call","call_id":null,"name":"get_peaks","arguments":"{}"}]})" }
  };
  for( const auto &[format, response] : examples )
  {
    BOOST_TEST_CONTEXT( response )
    {
      ParsedLlmResponse parsed;
      BOOST_REQUIRE_NO_THROW( parsed = LlmApiProtocol::create( format )->parseResponse( json::parse( response ) ) );
      BOOST_CHECK_EQUAL( parsed.content, "hi" );
      BOOST_CHECK_EQUAL( parsed.stopReason, "" );
      BOOST_REQUIRE_EQUAL( parsed.toolCalls.size(), 1 );
      BOOST_CHECK_EQUAL( parsed.toolCalls[0].id, "" );
      BOOST_CHECK_EQUAL( parsed.toolCalls[0].name, "get_peaks" );
      BOOST_CHECK_EQUAL( parsed.toolCalls[0].argsRaw, "{}" );
    }
  }//for( loop over examples )
}//NullsInResponse


// The arguments of a tool call should be a string of JSON, but some servers give the JSON itself.
BOOST_AUTO_TEST_CASE( ToolArgumentsNotString )
{
  const json args = { {"specType", "Background"} };
  for( const bool as_string : { true, false } )
  {
    for( const ApiFormat format : { ApiFormat::OpenAiChat, ApiFormat::OpenAiResponses } )
    {
      json call = { {"name", "get_peaks"} };
      call["arguments"] = as_string ? json( args.dump() ) : args;

      json response;
      if( format == ApiFormat::OpenAiChat )
      {
        response["choices"][0]["message"]["tool_calls"][0] = { {"id", "a"}, {"function", call} };
      }else
      {
        call["type"] = "function_call";
        response["output"][0] = call;
      }

      const ParsedLlmResponse parsed = LlmApiProtocol::create( format )->parseResponse( response );
      BOOST_REQUIRE_EQUAL( parsed.toolCalls.size(), 1 );
      BOOST_CHECK_EQUAL( parsed.toolCalls[0].argsRaw, args.dump() );
    }//for( loop over formats )
  }//for( const bool as_string : { true, false } )

  // Null is the same as no arguments
  const ParsedLlmResponse parsed = LlmApiProtocol::create( ApiFormat::OpenAiChat )->parseResponse( json::parse(
    R"({"choices":[{"message":{"tool_calls":[{"id":"a","function":{"name":"get_peaks","arguments":null}}]}}]})" ) );
  BOOST_REQUIRE_EQUAL( parsed.toolCalls.size(), 1 );
  BOOST_CHECK_EQUAL( parsed.toolCalls[0].argsRaw, "" );
}//ToolArgumentsNotString


BOOST_AUTO_TEST_CASE( TokenCountRange )
{
  const vector<pair<string,optional<size_t>>> examples{ {"0", 0}, {"1234", 1234}, {"1234.0", 1234}, {"1e30", nullopt},
                    {"-1e30", nullopt}, {"-5", nullopt}, {"18446744073709551615", nullopt}, {"null", nullopt}, {"\"12\"", nullopt} };
  for( const auto &[text, expected] : examples )
  {
    const ParsedLlmResponse parsed = LlmApiProtocol::create( ApiFormat::OpenAiChat )->parseResponse(
                                                  json::parse( "{\"usage\":{\"prompt_tokens\":" + text + "}}" ) );
    BOOST_CHECK_MESSAGE( parsed.promptTokens == expected, text );
  }
}//TokenCountRange


// All the thinking of a turn has to be sent back to Claude with the results of its tool calls, unchanged.
BOOST_AUTO_TEST_CASE( AnthropicThinkingSentBack )
{
  const unique_ptr<const LlmApiProtocol> anthropic = LlmApiProtocol::create( ApiFormat::Anthropic );

  const json text = json::parse( R"({"type":"thinking","thinking":"Hmm.","signature":"SIG1"})" );
  const json text2 = json::parse( R"({"type":"thinking","thinking":"Aha.","signature":"SIG2"})" );
  const json no_text = json::parse( R"({"type":"thinking","thinking":"","signature":"SIG3"})" );
  const json redacted = json::parse( R"({"type":"redacted_thinking","data":"abc"})" );
  const json cut_off = json::parse( R"({"type":"thinking","thinking":"Hm","signature":""})" );

  struct Example{ string model; json thinking, sent; string shown; };
  const vector<Example> examples{
    { "claude-opus-4-6",            json::array({ text }),                    json::array({ text }),                    "Hmm." },
    { "claude-opus-4-8",            json::array({ no_text }),                 json::array({ no_text }),                 "" },
    { "claude-sonnet-4-6",          json::array({ redacted }),                json::array({ redacted }),                "" },
    { "claude-haiku-4-5-20251001",  json::array({ text, text2 }),             json::array({ text, text2 }),             "Hmm.\n\nAha." },
    { "claude-opus-5",              json::array({ text, redacted, no_text }), json::array({ text, redacted, no_text }), "Hmm." },
    { "claude-opus-4-6",            json::array({ text, cut_off }),           json::array({ text }),                    "Hmm.\n\nHm" },
    { "claude-opus-4-6",            json::array({ cut_off }),                 json::array(),                            "Hm" },
    { "",                           json::array({ no_text }),                 json::array({ no_text }),                 "" },

    // These check that everything before their thinking is as it was
    { "claude-opus-5-5",            json::array({ no_text }),                 json::array({ no_text }),                 "" },
    { "anthropic/claude-opus-5.6",  json::array({ no_text, text }),           json::array({ no_text, text }),           "Hmm." },
    { "claude-haiku-5-5",           json::array({ text }),                    json::array({ text }),                    "Hmm." },
    { "claude-fable-5-1",           json::array({ no_text }),                 json::array({ no_text }),                 "" },
    { "claude-fable-5",             json::array({ no_text }),                 json::array({ no_text }),                 "" }
  };

  for( const Example &example : examples )
  {
    BOOST_TEST_CONTEXT( example.model << ": " << example.thinking )
    {
      json response = { {"model", example.model}, {"stop_reason", "tool_use"}, {"content", example.thinking} };
      response["content"].push_back( { {"type", "tool_use"}, {"id", "a"}, {"name", "get_peaks"}, {"input", json::object()} } );
      const ParsedLlmResponse parsed = anthropic->parseResponse( response );
      BOOST_CHECK_EQUAL( parsed.thinkingContent, example.shown );

      const auto set_thinking = []( LlmInteractionTurn &turn, const ParsedLlmResponse &reply ){
        turn.setThinkingContent( reply.thinkingContent );
        turn.setReasoningDetails( reply.reasoningDetails );
      };

      LlmConversationHistory history;
      const shared_ptr<LlmInteraction> convo = history.addUserMessageToMainConversation( "Identify it" );
      const LlmToolCall call( "get_peaks", "a", json::object() );
      const shared_ptr<LlmToolRequest> request = history.addToolCalls( { call }, "", convo );
      BOOST_REQUIRE( request );
      set_thinking( *request, parsed );
      history.addToolResults( { call }, "", convo );

      const json messages = anthropic->serializeConversations( { convo } );
      BOOST_REQUIRE_EQUAL( messages.size(), 3 );
      json sent = messages[1]["content"];
      BOOST_REQUIRE( sent.is_array() && !sent.empty() );
      BOOST_CHECK_EQUAL( sent.back()["type"], "tool_use" );
      sent.erase( sent.size() - 1 );
      BOOST_CHECK_EQUAL( sent, example.sent );

      // And the same for an answer
      response["content"].back() = { {"type", "text"}, {"text", "Cs137"} };
      const ParsedLlmResponse parsed_answer = anthropic->parseResponse( response );
      const shared_ptr<LlmInteractionTurn> answer = history.addAssistantMessageWithThinking( "Cs137", parsed_answer.thinkingContent, "", convo );
      BOOST_REQUIRE( answer );
      set_thinking( *answer, parsed_answer );
      json expected = example.sent;
      expected.push_back( { {"type", "text"}, {"text", "Cs137"} } );
      const json answer_sent = anthropic->serializeConversations( { convo } ).back()["content"];
      BOOST_CHECK_EQUAL( answer_sent, (example.sent.empty() ? json( "Cs137" ) : expected) );
    }
  }//for( const Example &example : examples )
}//AnthropicThinkingSentBack


// A saved conversation can be continued with another API, which would reject the reasoning of the first one.
BOOST_AUTO_TEST_CASE( ReasoningOfOtherApiNotSent )
{
  const string thinking = R"([{"type":"thinking","thinking":"","signature":"SIG"}])";
  const string details = R"([{"type":"reasoning.text","text":"Hmm."}])";
  const string items = R"([{"type":"reasoning","id":"rs_1","encrypted_content":"abc"}])";

  const auto sent = []( const ApiFormat format, const string &reasoning ) -> string {
    LlmConversationHistory history;
    const shared_ptr<LlmInteraction> convo = history.addUserMessageToMainConversation( "Identify it" );
    const LlmToolCall call( "get_peaks", "a", json::object() );
    history.addToolCalls( { call }, "", convo )->setReasoningDetails( reasoning );
    history.addToolResults( { call }, "", convo );
    return LlmApiProtocol::create( format )->serializeConversations( { convo } ).dump();
  };

  for( const ApiFormat format : { ApiFormat::OpenAiChat, ApiFormat::OpenAiResponses, ApiFormat::Anthropic } )
  {
    const string none = sent( format, "" );
    BOOST_CHECK_EQUAL( sent( format, thinking ) != none, format == ApiFormat::Anthropic );
    BOOST_CHECK_EQUAL( sent( format, items ) != none, format != ApiFormat::Anthropic );
    BOOST_CHECK_EQUAL( sent( format, details ) != none, format == ApiFormat::OpenAiChat );
  }
}//ReasoningOfOtherApiNotSent


// Mistral gives the thinking of its reasoning models as a list of texts.
BOOST_AUTO_TEST_CASE( ThinkingGivenAsList )
{
  const ParsedLlmResponse parsed = LlmApiProtocol::create( ApiFormat::OpenAiChat )->parseResponse( json::parse(
    R"({"choices":[{"finish_reason":"stop","message":{"role":"assistant","content":[
         {"type":"thinking","thinking":[{"type":"text","text":"661.7 keV is "},{"type":"text","text":"a Cs137 line."}]},
         {"type":"text","text":"It is Cs137."}]}}]})" ) );
  BOOST_CHECK_EQUAL( parsed.content, "It is Cs137." );
  BOOST_CHECK_EQUAL( parsed.thinkingContent, "661.7 keV is a Cs137 line." );
}//ThinkingGivenAsList


// Thinking that an API of the OpenAI chat format gives with a signature goes back to it, unchanged, and not to another API.
BOOST_AUTO_TEST_CASE( ChatThinkingSentBack )
{
  const json hmm = json::parse( R"({"type":"thinking","thinking":"Hmm.","signature":"SIG1"})" );
  const json aha = json::parse( R"({"type":"thinking","thinking":"Aha.","signature":"SIG2"})" );
  const json unsigned_block = json::parse( R"({"type":"thinking","thinking":"Hmm."})" );
  const json text = { {"type", "text"}, {"text", "Let me look."} };
  const json call = json::parse( R"({"id":"a","type":"function","function":{"name":"get_peaks","arguments":"{}"}})" );

  struct Example{ json thinking, sent; string shown; };
  const vector<Example> examples{
    { json::array( { hmm } ),            json::array( { hmm, text } ),      "Hmm." },
    { json::array( { hmm, aha } ),       json::array( { hmm, aha, text } ), "Hmm.\n\nAha." },
    { json::array( { unsigned_block } ), json( "Let me look." ),            "Hmm." }
  };
  for( const Example &example : examples )
  {
    BOOST_TEST_CONTEXT( example.thinking )
    {
      json message = { {"content", example.thinking}, {"tool_calls", json::array( { call } )} };
      message["content"].push_back( text );
      const ParsedLlmResponse parsed = LlmApiProtocol::create( ApiFormat::OpenAiChat )->parseResponse(
                                                json{ {"choices", json::array( { json{ {"message", message} } } )} } );
      BOOST_CHECK_EQUAL( parsed.thinkingContent, example.shown );

      LlmConversationHistory history;
      const shared_ptr<LlmInteraction> convo = history.addUserMessageToMainConversation( "Identify it" );
      const LlmToolCall tool_call( "get_peaks", "a", json::object() );
      const shared_ptr<LlmToolRequest> request = history.addToolCalls( { tool_call }, "", convo, nullopt, parsed.content );
      BOOST_REQUIRE( request );
      request->setReasoningDetails( parsed.reasoningDetails );
      history.addToolResults( { tool_call }, "", convo );

      const auto sent = [&convo]( const ApiFormat format ) -> json {
        return LlmApiProtocol::create( format )->serializeConversations( { convo } );
      };
      const json messages = sent( ApiFormat::OpenAiChat );
      BOOST_REQUIRE_EQUAL( messages.size(), 3 );
      BOOST_CHECK_EQUAL( messages[1]["content"], example.sent );
      BOOST_CHECK_EQUAL( messages[1]["tool_calls"], json::array( { call } ) );
      BOOST_CHECK( !messages[1].contains( "reasoning_details" ) );
      BOOST_CHECK( !SpecUtils::contains( sent( ApiFormat::Anthropic ).dump(), "thinking" ) );
      BOOST_CHECK( !SpecUtils::contains( sent( ApiFormat::OpenAiResponses ).dump(), "thinking" ) );
    }
  }//for( const Example &example : examples )
}//ChatThinkingSentBack


// An entry of a list that is not an object must not lose the rest of the reply.
BOOST_AUTO_TEST_CASE( ListEntriesNotObjects )
{
  const pair<ApiFormat,const char *> examples[] = {
    { ApiFormat::OpenAiChat, R"({"choices":[{"message":{"content":"hi","tool_calls":[null]}}]})" },
    { ApiFormat::OpenAiChat, R"({"choices":[{"message":{"content":[null,{"type":"text","text":"hi"}]}}]})" },
    { ApiFormat::OpenAiChat, R"({"choices":[{"message":{"content":["hi"]}}]})" },
    { ApiFormat::OpenAiChat, R"({"message":"hi","tool_calls":[null]})" },
    { ApiFormat::Anthropic, R"({"content":[null,{"type":"text","text":"hi"}]})" },
    { ApiFormat::Anthropic, R"({"content":["hi"]})" },
    { ApiFormat::Anthropic, R"({"stop_reason":"max_tokens","content":[{"type":"text","text":"hi"},null]})" },
    { ApiFormat::OpenAiResponses, R"({"output":[null,{"type":"message","content":[null,{"type":"output_text","text":"hi"}]}]})" }
  };
  for( const auto &[format, response] : examples )
  {
    BOOST_TEST_CONTEXT( response )
    {
      ParsedLlmResponse parsed;
      BOOST_CHECK_NO_THROW( parsed = LlmApiProtocol::create( format )->parseResponse( json::parse( response ) ) );
      BOOST_CHECK_EQUAL( parsed.content, "hi" );
      BOOST_CHECK( parsed.toolCalls.empty() );
    }
  }//for( loop over examples )
}//ListEntriesNotObjects


// A conversation that Claude thought in, saved, and continued with an OpenAI-compatible API: a result of a tool (role
//  "tool") has to follow an assistant message with that call in its "tool_calls", and content can only be of known types.
BOOST_AUTO_TEST_CASE( ClaudeConversationSentToOpenAiChat )
{
  const ParsedLlmResponse parsed = LlmApiProtocol::create( ApiFormat::Anthropic )->parseResponse( json::parse(
    R"({"model":"claude-opus-4-6","stop_reason":"tool_use","content":[{"type":"thinking","thinking":"Hmm.","signature":"SIG"},
         {"type":"text","text":"Let me look."},{"type":"tool_use","id":"toolu_1","name":"get_peaks","input":{"specType":"Foreground"}}]})" ) );
  BOOST_REQUIRE_EQUAL( parsed.toolCalls.size(), 1 );

  LlmConversationHistory history;
  const shared_ptr<LlmInteraction> convo = history.addUserMessageToMainConversation( "Identify it" );
  const LlmToolCall call( parsed.toolCalls[0].name, parsed.toolCalls[0].id, json::parse( parsed.toolCalls[0].argsRaw ) );
  const shared_ptr<LlmToolRequest> request = history.addToolCalls( { call }, "", convo, nullopt, parsed.content );
  BOOST_REQUIRE( request );
  request->setThinkingContent( parsed.thinkingContent );
  request->setReasoningDetails( parsed.reasoningDetails );
  history.addToolResults( { call }, "", convo );
  const shared_ptr<LlmInteractionTurn> answer = history.addAssistantMessageWithThinking( "Cs137", "Aha.", "", convo );
  BOOST_REQUIRE( answer );
  answer->setThinkingSignature( "SIG2" );

  const json messages = LlmApiProtocol::create( ApiFormat::OpenAiChat )->serializeConversations( { convo } );
  BOOST_TEST_MESSAGE( messages.dump( 2 ) );
  BOOST_REQUIRE_EQUAL( messages.size(), 4 );
  BOOST_CHECK( messages[1].contains( "tool_calls" ) && (messages[1]["tool_calls"].size() == 1)
               && (messages[1]["tool_calls"][0]["id"] == messages[2]["tool_call_id"]) );
  for( const json &message : messages )
  {
    if( !message["content"].is_array() )
      continue;
    for( const json &block : message["content"] )
      BOOST_CHECK_MESSAGE( block["type"] == "text", block.dump() );
  }
}//ClaudeConversationSentToOpenAiChat


// Each wire format reports when a reply was cut off at the output-token limit, which the interface uses
//  to prompt the model to continue rather than ending the turn with an empty reply.
BOOST_AUTO_TEST_CASE( ParseResponseStopReason )
{
  const unique_ptr<const LlmApiProtocol> chat = LlmApiProtocol::create( ApiFormat::OpenAiChat );
  const unique_ptr<const LlmApiProtocol> anthropic = LlmApiProtocol::create( ApiFormat::Anthropic );
  const unique_ptr<const LlmApiProtocol> responses = LlmApiProtocol::create( ApiFormat::OpenAiResponses );

  // OpenAI chat: an empty reply cut off at the limit (e.g., all the tokens went to hidden reasoning)
  {
    const ParsedLlmResponse parsed = chat->parseResponse( json::parse(
      R"({"choices":[{"message":{"role":"assistant","content":null,"tool_calls":null},"finish_reason":"length"}],
          "usage":{"prompt_tokens":100,"completion_tokens":16000}})" ) );
    BOOST_CHECK_EQUAL( parsed.stopReason, "length" );
    BOOST_CHECK( parsed.hitOutputLimit() );
    BOOST_CHECK( parsed.content.empty() );
    BOOST_CHECK( parsed.toolCalls.empty() );
  }

  // OpenAI chat: normal ends, and a null finish_reason (some providers) is not an error
  {
    const ParsedLlmResponse stop = chat->parseResponse( json::parse(
      R"({"choices":[{"message":{"role":"assistant","content":"hi"},"finish_reason":"stop"}]})" ) );
    BOOST_CHECK_EQUAL( stop.stopReason, "stop" );
    BOOST_CHECK( !stop.hitOutputLimit() );

    const ParsedLlmResponse nullReason = chat->parseResponse( json::parse(
      R"({"choices":[{"message":{"role":"assistant","content":"hi"},"finish_reason":null}]})" ) );
    BOOST_CHECK( nullReason.stopReason.empty() );
    BOOST_CHECK( !nullReason.hitOutputLimit() );
  }

  // Anthropic
  {
    const ParsedLlmResponse cut = anthropic->parseResponse( json::parse(
      R"({"content":[],"stop_reason":"max_tokens","usage":{"input_tokens":10,"output_tokens":4096}})" ) );
    BOOST_CHECK( cut.hitOutputLimit() );

    const ParsedLlmResponse done = anthropic->parseResponse( json::parse(
      R"({"content":[{"type":"text","text":"hi"}],"stop_reason":"end_turn","usage":{"input_tokens":10,"output_tokens":5}})" ) );
    BOOST_CHECK( !done.hitOutputLimit() );
  }

  // OpenAI Responses: an incomplete reply gives its reason; only the token limit counts
  {
    const ParsedLlmResponse cut = responses->parseResponse( json::parse(
      R"({"status":"incomplete","incomplete_details":{"reason":"max_output_tokens"},"output":[],
          "usage":{"input_tokens":10,"output_tokens":32000}})" ) );
    BOOST_CHECK_EQUAL( cut.stopReason, "max_output_tokens" );
    BOOST_CHECK( cut.hitOutputLimit() );

    const ParsedLlmResponse filtered = responses->parseResponse( json::parse(
      R"({"status":"incomplete","incomplete_details":{"reason":"content_filter"},"output":[]})" ) );
    BOOST_CHECK( !filtered.hitOutputLimit() );

    const ParsedLlmResponse done = responses->parseResponse( json::parse(
      R"({"status":"completed","output":[{"type":"message","content":[{"type":"output_text","text":"hi"}]}]})" ) );
    BOOST_CHECK( !done.hitOutputLimit() );
  }
}//ParseResponseStopReason
