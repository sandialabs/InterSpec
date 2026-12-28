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


/* Tests for how InterSpec's MCP server reads the messages of its clients.  No InterSpec session is needed, as the
   tools used here are handled by a `ToolInterceptor`.
 */

#include "InterSpec_config.h"

#include <map>
#include <mutex>
#include <chrono>
#include <memory>
#include <string>
#include <vector>
#include <optional>
#include <stdexcept>
#include <functional>
#include <condition_variable>

#define BOOST_TEST_MODULE LlmMcpDispatcher_suite
#include <boost/test/included/unit_test.hpp>

#include <Wt/WServer.h>
#include <Wt/WIOService.h>

#include "external_libs/SpecUtils/3rdparty/nlohmann/json.hpp"

#include "SpecUtils/Filesystem.h"
#include "SpecUtils/StringAlgo.h"

#include "InterSpec/InterSpec.h"
#include "InterSpec/LlmConfig.h"
#include "InterSpec/LlmMcpDispatcher.h"

using namespace std;
using json = nlohmann::json;


namespace
{
  /** The configuration InterSpec comes with. */
  shared_ptr<const LlmConfig> test_config()
  {
    static const shared_ptr<const LlmConfig> config = [](){
      const int argc = boost::unit_test::framework::master_test_suite().argc;
      char ** const argv = boost::unit_test::framework::master_test_suite().argv;

      string datadir;
      for( int i = 1; i < argc; ++i )
      {
        const string arg = argv[i];
        if( SpecUtils::istarts_with( arg, "--datadir=" ) )
          datadir = arg.substr( 10 );
      }
      SpecUtils::ireplace_all( datadir, "%20", " " );

      for( const char * const d : { "data", "../data", "../../data", "../../../data" } )
      {
        if( datadir.empty() && SpecUtils::is_file( SpecUtils::append_path( d, "sandia.decay.xml" ) ) )
          datadir = d;
      }
      BOOST_REQUIRE_MESSAGE( !datadir.empty(), "Could not find the data directory; pass --datadir=..." );

      InterSpec::setStaticDataDirectory( datadir );
      return LlmConfig::load();
    }();
    return config;
  }//test_config()


  /** A dispatcher with a "note" tool, that notes the arguments and session it is called with, and a "wait" tool,
   whose reply is only ready once `finish_waiting()` has been called, or its deadline (in "seconds") has
   passed.  The "start" tool is like "create_session" of the multi-session server: its version never changes, and once
   `finish_starting()` has been called, its reply is ready, and its `listen` calls the function it is given right away.
   */
  struct TestDispatcher
  {
    struct Call
    {
      string session;
      json arguments;
    };

    vector<Call> m_calls;
    LlmMcpDispatcher m_dispatcher;

    mutex m_mutex;
    uint64_t m_version = 0;
    vector<function<void()>> m_wake;

    bool m_started = false;
    vector<function<void()>> m_wake_start;

    TestDispatcher()
      : m_dispatcher( test_config(), LlmMcpDispatcher::Options{}, []( const string & ) -> string {
          throw runtime_error( "There are no sessions." );
        } )
    {
      const LlmMcpDispatcher::ToolInfo note{ "note", "", json::object() }, wait{ "wait", "", json::object() },
                                       start{ "start", "", json::object() };
      m_dispatcher.addTools( { note, wait, start }, [this]( const json &id, const string &tool, const string &session,
                             json &arguments, const LlmMcpDispatcher::RequestContext & ){
        return intercept( id, tool, session, arguments );
      } );
    }//TestDispatcher()

    optional<LlmMcpDispatcher::Outcome> intercept( const json &id, const string &tool, const string &session, const json &arguments )
    {
      LlmMcpDispatcher::Outcome outcome;
      if( tool == "note" )
      {
        m_calls.push_back( { session, arguments } );
        outcome.reply = LlmMcpDispatcher::rpcResult( id, json{ {"noted", true} } );
        return outcome;
      }

      if( (tool != "wait") && (tool != "start") )
        return nullopt;

      outcome.pending = make_shared<LlmMcpDispatcher::PendingReply>();
      outcome.pending->request_id = id;
      outcome.pending->deadline = chrono::steady_clock::now() + chrono::seconds( arguments.value( "seconds", 60 ) );
      if( tool == "start" )
      {
        outcome.pending->version = [](){ return uint64_t(0); };
        outcome.pending->listen = [this]( const void *, uint64_t, function<void()> fcn ){
          {
            lock_guard<mutex> lock( m_mutex );
            if( !m_started )
            {
              m_wake_start.push_back( fcn );
              return;
            }
          }
          fcn();
        };
        outcome.pending->poll = [this, id]( const bool ) -> optional<json> {
          lock_guard<mutex> lock( m_mutex );
          return m_started ? optional<json>( LlmMcpDispatcher::rpcResult( id, json{ {"started", true} } ) ) : nullopt;
        };
        return outcome;
      }//if( tool == "start" )

      outcome.pending->version = [this](){
        lock_guard<mutex> lock( m_mutex );
        return m_version;
      };
      outcome.pending->listen = [this]( const void *, const uint64_t seen, function<void()> fcn ){
        {
          lock_guard<mutex> lock( m_mutex );
          if( m_version == seen )
          {
            m_wake.push_back( fcn );
            return;
          }
        }
        fcn();
      };
      outcome.pending->poll = [this, id]( const bool deadline_passed ) -> optional<json> {
        lock_guard<mutex> lock( m_mutex );
        if( m_version )
          return LlmMcpDispatcher::rpcResult( id, json{ {"waited", true} } );
        return deadline_passed ? optional<json>( LlmMcpDispatcher::toolErrorResult( id, "Timed out" ) ) : nullopt;
      };
      return outcome;
    }//intercept(...)

    void finish_waiting()
    {
      vector<function<void()>> wake;
      {
        lock_guard<mutex> lock( m_mutex );
        m_version += 1;
        wake.swap( m_wake );
      }
      for( const function<void()> &fcn : wake )
        fcn();
    }//finish_waiting()

    void finish_starting()
    {
      vector<function<void()>> wake;
      {
        lock_guard<mutex> lock( m_mutex );
        m_started = true;
        wake.swap( m_wake_start );
      }
      for( const function<void()> &fcn : wake )
        fcn();
    }//finish_starting()

    LlmMcpDispatcher::Outcome handle( const json &message )
    {
      return m_dispatcher.handle( message, LlmMcpDispatcher::RequestContext{} );
    }
  };//struct TestDispatcher


  json tool_call( const int id, const string &tool, const json &arguments )
  {
    return { {"jsonrpc", "2.0"}, {"id", id}, {"method", "tools/call"},
             {"params", { {"name", tool}, {"arguments", arguments} }} };
  }

  const json ns_ping{ {"jsonrpc", "2.0"}, {"id", 1}, {"method", "ping"} };


  /** The replies of a batch, by id; checks each has its own. */
  map<int,json> replies_by_id( const json &replies )
  {
    map<int,json> answer;
    BOOST_REQUIRE_MESSAGE( replies.is_array(), replies.dump() );
    for( const json &reply : replies )
      answer[reply.at("id").get<int>()] = reply;
    BOOST_CHECK_EQUAL( answer.size(), replies.size() );
    return answer;
  }
}//namespace


// Protocol version 2025-03-26, which we say we support, requires that batches are accepted.
BOOST_AUTO_TEST_CASE( BatchOfMessages )
{
  TestDispatcher mcp;
  const json notification{ {"jsonrpc", "2.0"}, {"method", "notifications/initialized"} };

  LlmMcpDispatcher::Outcome outcome = mcp.handle( json::array( { ns_ping, notification, tool_call( 2, "note", json{ {"a", 5} } ),
                                                                 json{ {"id", 3}, {"method", "no_such_method"} } } ) );
  BOOST_CHECK( !outcome.pending );
  BOOST_REQUIRE( outcome.reply );
  map<int,json> replies = replies_by_id( *outcome.reply );
  BOOST_REQUIRE_EQUAL( replies.size(), 3 );
  BOOST_CHECK_EQUAL( replies[1]["result"], json::object() );
  BOOST_CHECK( replies[2].contains( "result" ) );
  BOOST_CHECK_EQUAL( replies[3]["error"]["code"], json( -32601 ) );
  BOOST_REQUIRE_EQUAL( mcp.m_calls.size(), 1 );
  BOOST_CHECK_EQUAL( mcp.m_calls[0].arguments, (json{ {"a", 5} }) );

  // Notifications are not answered.
  outcome = mcp.handle( json::array( { notification, notification } ) );
  BOOST_CHECK( !outcome.pending && !outcome.reply );

  // An empty batch gets a single error, and each thing that is not a message gets one.
  outcome = mcp.handle( json::array() );
  BOOST_REQUIRE( outcome.reply && outcome.reply->is_object() );
  BOOST_CHECK_EQUAL( (*outcome.reply)["error"]["code"], json( -32600 ) );
  outcome = mcp.handle( json::array( { json( 5 ), json::array( { ns_ping } ) } ) );
  BOOST_REQUIRE( outcome.reply && outcome.reply->is_array() );
  BOOST_REQUIRE_EQUAL( outcome.reply->size(), 2 );
  for( const json &reply : *outcome.reply )
    BOOST_CHECK_EQUAL( reply["error"]["code"], json( -32600 ) );
}//BatchOfMessages


// The replies to a batch are sent together, once the last of its calls is done.
BOOST_AUTO_TEST_CASE( BatchWithSlowCalls )
{
  // What waits for the calls uses the threads of the server, which does not need to be listening.
  Wt::WServer server( "test_LlmMcpDispatcher" );
  server.ioService().start();

  TestDispatcher mcp;
  const LlmMcpDispatcher::Outcome outcome = mcp.handle( json::array( { tool_call( 1, "wait", json::object() ),
                                              tool_call( 2, "note", json::object() ), tool_call( 3, "wait", json::object() ) } ) );
  BOOST_CHECK( !outcome.reply );
  BOOST_REQUIRE( outcome.pending );
  BOOST_CHECK( !outcome.pending->poll( false ) );
  BOOST_CHECK( outcome.pending->deadline > (chrono::steady_clock::now() + chrono::seconds(59)) );

  mutex result_mutex;
  condition_variable cv;
  vector<json> sent;
  LlmMcpDispatcher::deliverWhenReady( outcome.pending, [&]( const json &message ){
    lock_guard<mutex> lock( result_mutex );
    sent.push_back( message );
    cv.notify_all();
  } );

  {
    unique_lock<mutex> lock( result_mutex );
    BOOST_CHECK( !cv.wait_for( lock, chrono::milliseconds(100), [&](){ return !sent.empty(); } ) );
  }

  mcp.finish_waiting();

  unique_lock<mutex> lock( result_mutex );
  BOOST_REQUIRE( cv.wait_for( lock, chrono::seconds(30), [&](){ return !sent.empty(); } ) );
  map<int,json> replies = replies_by_id( sent[0] );
  BOOST_REQUIRE_EQUAL( replies.size(), 3 );
  for( const int id : { 1, 2, 3 } )
    BOOST_CHECK( replies[id].contains( "result" ) );
  lock.unlock();

  LlmMcpDispatcher::cancelDeliveries();
  server.ioService().stop();
}//BatchWithSlowCalls


// Calls that never finish must not keep the server from stopping (so InterSpec from closing), and get an error in the end.
BOOST_AUTO_TEST_CASE( BatchWithCallsNeverDone )
{
  Wt::WServer server( "test_LlmMcpDispatcher" );
  server.ioService().start();

  TestDispatcher mcp;
  const LlmMcpDispatcher::Outcome outcome = mcp.handle( json::array( { tool_call( 1, "wait", json::object() ),
                                              tool_call( 2, "note", json::object() ), tool_call( 3, "wait", json::object() ) } ) );
  BOOST_REQUIRE( outcome.pending );

  // Wait for it, as the HTTP server does; the calls have a deadline of a minute.
  const uint64_t version = outcome.pending->version();
  BOOST_CHECK( !outcome.pending->poll( false ) );
  int num_woken = 0;
  outcome.pending->listen( outcome.pending.get(), version, [&num_woken](){ num_woken += 1; } );

  const chrono::steady_clock::time_point start = chrono::steady_clock::now();
  server.ioService().stop();
  BOOST_CHECK( (chrono::steady_clock::now() - start) < chrono::seconds(20) );
  BOOST_CHECK_EQUAL( num_woken, 0 );

  const optional<json> message = outcome.pending->poll( true );
  BOOST_REQUIRE( message );
  map<int,json> replies = replies_by_id( *message );
  BOOST_REQUIRE_EQUAL( replies.size(), 3 );
  BOOST_CHECK( !replies[2]["result"].value( "isError", false ) );
  for( const int id : { 1, 3 } )
    BOOST_CHECK( replies[id]["result"].value( "isError", false ) );

  // A change is not missed if it was before `listen` was called.
  mcp.finish_waiting();
  BOOST_CHECK( outcome.pending->version() != version );
  num_woken = 0;
  outcome.pending->listen( outcome.pending.get(), version, [&num_woken](){ num_woken += 1; } );
  BOOST_CHECK_EQUAL( num_woken, 1 );
}//BatchWithCallsNeverDone


// Once one call of a batch is done, waiting for the others must not be woken by it again and again.
BOOST_AUTO_TEST_CASE( BatchWithOneCallDone )
{
  TestDispatcher mcp;
  const LlmMcpDispatcher::Outcome outcome = mcp.handle( json::array( { tool_call( 1, "start", json::object() ),
                                                                       tool_call( 2, "wait", json{ {"seconds", 20} } ) } ) );
  BOOST_REQUIRE( outcome.pending );
  LlmMcpDispatcher::PendingReply &reply = *outcome.pending;

  int num_woken = 0;
  const function<void()> wake = [&num_woken](){ num_woken += 1; };

  // Poll and wait, as the HTTP server does.
  uint64_t version = reply.version();
  BOOST_CHECK( !reply.poll( false ) );
  reply.listen( &reply, version, wake );
  BOOST_CHECK_EQUAL( num_woken, 0 );
  BOOST_CHECK( reply.deadline > (chrono::steady_clock::now() + chrono::seconds(30)) );

  // A call that gets done after the poll, but before `listen` is called, is not missed.
  mcp.finish_starting();
  BOOST_CHECK_EQUAL( num_woken, 1 );
  reply.listen( &reply, version, wake );
  BOOST_CHECK_EQUAL( num_woken, 2 );

  // Now the first call is done, and only the second is waited for.
  num_woken = 0;
  version = reply.version();
  BOOST_CHECK( !reply.poll( false ) );
  reply.listen( &reply, version, wake );
  BOOST_CHECK_EQUAL( num_woken, 0 );
  BOOST_CHECK( reply.deadline <= (chrono::steady_clock::now() + chrono::seconds(20)) );

  mcp.finish_waiting();
  BOOST_CHECK( num_woken > 0 );
  const optional<json> message = reply.poll( false );
  BOOST_REQUIRE( message );
  map<int,json> replies = replies_by_id( *message );
  BOOST_REQUIRE_EQUAL( replies.size(), 2 );
  for( const int id : { 1, 2 } )
    BOOST_CHECK( replies[id].contains( "result" ) );
}//BatchWithOneCallDone


// If a session ends, the calls it was working on are answered then, and not once a fit they started is done.
BOOST_AUTO_TEST_CASE( SessionEndsDuringCall )
{
  // It is not started, so the calls are never run, which to the client is like a fit that takes long.
  Wt::WServer server( "test_LlmMcpDispatcher" );

  LlmMcpDispatcher dispatcher( test_config(), LlmMcpDispatcher::Options{}, []( const string &session ){ return session; } );
  const auto start_call = [&dispatcher]( const int id, const string &tool, const string &session ){
    const json arguments{ {"source", "Ba133"}, {"options", json::array( { "FitNormPeaks" } )}, {"userSession", session} };
    const LlmMcpDispatcher::Outcome outcome = dispatcher.handle( tool_call( id, tool, arguments ), LlmMcpDispatcher::RequestContext{} );
    BOOST_REQUIRE_MESSAGE( outcome.pending, (outcome.reply ? outcome.reply->dump() : string()) );
    BOOST_CHECK( !outcome.pending->poll( false ) );
    return outcome.pending;
  };

  const auto ended_fit = start_call( 1, "add_analysis_peaks_for_source", "ending" );
  const auto ended_peaks = start_call( 2, "get_peaks", "ending" );
  const auto other_fit = start_call( 3, "add_analysis_peaks_for_source", "other" );

  int num_woken = 0;
  for( const auto &reply : { ended_fit, ended_peaks, other_fit } )
    reply->listen( reply.get(), reply->version(), [&num_woken](){ num_woken += 1; } );

  LlmMcpDispatcher::sessionEnded( "ending" );
  BOOST_CHECK_EQUAL( num_woken, 2 );
  for( const auto &reply : { ended_fit, ended_peaks } )
  {
    const optional<json> message = reply->poll( false );
    BOOST_REQUIRE( message );
    BOOST_CHECK( message->at( "result" ).value( "isError", false ) );
    BOOST_CHECK_MESSAGE( SpecUtils::contains( message->dump(), "The session ended" ), message->dump() );
  }
  BOOST_CHECK( !other_fit->poll( false ) );

  LlmMcpDispatcher::sessionEnded( "ending" );
  LlmMcpDispatcher::sessionEnded( "unknown" );
  BOOST_CHECK_EQUAL( num_woken, 2 );
}//SessionEndsDuringCall


// Arguments that can not be used are an error; the tool is not run without them.
BOOST_AUTO_TEST_CASE( ArgumentsNotAnObject )
{
  TestDispatcher mcp;
  const json expected{ {"specType", "Background"} };
  for( const json &arguments : { expected, json( expected.dump() ), json( " " + expected.dump() + "\n" ) } )
  {
    mcp.m_calls.clear();
    const LlmMcpDispatcher::Outcome outcome = mcp.handle( tool_call( 1, "note", arguments ) );
    BOOST_REQUIRE_EQUAL( mcp.m_calls.size(), 1 );
    BOOST_CHECK_EQUAL( mcp.m_calls[0].arguments, expected );
  }

  // Some clients write no arguments in other ways
  for( const json &arguments : { json(), json( "" ), json( "{}" ), json( "null" ), json::array() } )
  {
    mcp.m_calls.clear();
    mcp.handle( tool_call( 1, "note", arguments ) );
    BOOST_REQUIRE_EQUAL( mcp.m_calls.size(), 1 );
    BOOST_CHECK_EQUAL( mcp.m_calls[0].arguments, json::object() );
  }

  mcp.m_calls.clear();
  const string deep = "{\"a\": " + string( 3000, '[' ) + string( 3000, ']' ) + "}";
  for( const json &arguments : { json( "Background" ), json( "[1, 2]" ), json( 5 ), json::array( { 1 } ), json( true ), json( deep ) } )
  {
    const LlmMcpDispatcher::Outcome outcome = mcp.handle( tool_call( 1, "note", arguments ) );
    BOOST_CHECK( mcp.m_calls.empty() );
    BOOST_REQUIRE( outcome.reply );
    BOOST_CHECK_EQUAL( outcome.reply->at("id"), json( 1 ) );
    BOOST_REQUIRE( outcome.reply->contains( "error" ) );
    BOOST_CHECK_EQUAL( (*outcome.reply)["error"]["code"], json( -32602 ) );
  }
}//ArgumentsNotAnObject


// A session that can not be read must not become the default, which is the most recent session.
BOOST_AUTO_TEST_CASE( UserSessionNotAString )
{
  TestDispatcher mcp;
  mcp.handle( tool_call( 1, "note", json{ {"a", 1}, {"userSession", "12345"} } ) );
  mcp.handle( tool_call( 2, "note", json{ {"a", 1}, {"userSession", nullptr} } ) );
  BOOST_REQUIRE_EQUAL( mcp.m_calls.size(), 2 );
  BOOST_CHECK_EQUAL( mcp.m_calls[0].session, "12345" );
  BOOST_CHECK_EQUAL( mcp.m_calls[1].session, "" );
  BOOST_CHECK_EQUAL( mcp.m_calls[1].arguments, (json{ {"a", 1} }) );

  for( const json &session : { json( 12345 ), json::array( { "12345" } ), json( false ) } )
  {
    const LlmMcpDispatcher::Outcome outcome = mcp.handle( tool_call( 3, "note", json{ {"userSession", session} } ) );
    BOOST_CHECK_EQUAL( mcp.m_calls.size(), 2 );
    BOOST_REQUIRE( outcome.reply );
    BOOST_CHECK( (*outcome.reply)["result"].value( "isError", false ) );
    BOOST_CHECK( SpecUtils::contains( outcome.reply->dump(), "userSession" ) );
  }
}//UserSessionNotAString
