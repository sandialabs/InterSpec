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
#include <fstream>
#include <stdexcept>

#define BOOST_TEST_MODULE LlmBenchmarkJudge_suite
#include <boost/test/included/unit_test.hpp>

#include "SpecUtils/StringAlgo.h"
#include "SpecUtils/Filesystem.h"

#include "InterSpec/LlmBenchmarkRunner.h"

using namespace std;

// Parsing of the judge LLM's verdict (LlmBenchmarkRunner::parseJudgeResponse); the judge's reply
//  format varies by model, so these are replies actually seen in benchmark runs.

typedef LlmBenchmarkRunner::JudgeVerdict JudgeVerdict;


BOOST_AUTO_TEST_CASE( PlainJson )
{
  const JudgeVerdict v = LlmBenchmarkRunner::parseJudgeResponse(
    "{\"correct\": true, \"score\": 3, \"maxScore\": 4, \"reason\": \"Most points met.\"}", 4 );
  BOOST_CHECK( v.correct );
  BOOST_CHECK_EQUAL( v.score, 3 );
  BOOST_CHECK_EQUAL( v.maxScore, 4 );
  BOOST_CHECK_EQUAL( v.reason, "Most points met." );
}


BOOST_AUTO_TEST_CASE( MissingMaxScoreUsesRubric )
{
  // Seen from Sonnet 5.5 as judge: no "maxScore"; it used to default to 1, giving "4/1"
  const JudgeVerdict v = LlmBenchmarkRunner::parseJudgeResponse(
    "{\"correct\": true, \"score\": 4, \"reason\": \"All criteria met.\"}", 4 );
  BOOST_CHECK_EQUAL( v.score, 4 );
  BOOST_CHECK_EQUAL( v.maxScore, 4 );
}


BOOST_AUTO_TEST_CASE( RubricOverridesJudgeMax )
{
  const JudgeVerdict v = LlmBenchmarkRunner::parseJudgeResponse(
    "{\"correct\": true, \"score\": 5, \"maxScore\": 6, \"reason\": \"x\"}", 4 );
  BOOST_CHECK_EQUAL( v.maxScore, 4 );
  BOOST_CHECK_EQUAL( v.score, 4 );   // clamped to the rubric total
}


BOOST_AUTO_TEST_CASE( NoRubricUsesJudgeMax )
{
  const JudgeVerdict v = LlmBenchmarkRunner::parseJudgeResponse(
    "{\"correct\": false, \"score\": 0, \"maxScore\": 1, \"reason\": \"Wrong nuclide.\"}", 0 );
  BOOST_CHECK( !v.correct );
  BOOST_CHECK_EQUAL( v.score, 0 );
  BOOST_CHECK_EQUAL( v.maxScore, 1 );

  const JudgeVerdict w = LlmBenchmarkRunner::parseJudgeResponse( "{\"correct\": true, \"reason\": \"ok\"}", 0 );
  BOOST_CHECK_EQUAL( w.maxScore, 1 );
  BOOST_CHECK_EQUAL( w.score, 1 );   // no score given: correct means full marks
}


BOOST_AUTO_TEST_CASE( ReasoningBeforeJson )
{
  // Seen from Sonnet 5.5 as judge: criterion-by-criterion reasoning, then the JSON
  const string reply = "Criterion 1 (2 points): The answer names Be. Met.\n"
    "Criterion 2 (2 points): Gives 4438 keV {from 12C*}. Met.\n\n"
    "{\"correct\": true, \"score\": 4, \"maxScore\": 4, \"reason\": \"Identifies Be and the 4438 keV line.\"}";
  const JudgeVerdict v = LlmBenchmarkRunner::parseJudgeResponse( reply, 4 );
  BOOST_CHECK_EQUAL( v.score, 4 );
  BOOST_CHECK_EQUAL( v.reason, "Identifies Be and the 4438 keV line." );
}


BOOST_AUTO_TEST_CASE( MarkdownFenceAndTrailingText )
{
  const string reply = "```json\n{\"correct\": false, \"score\": 1, \"maxScore\": 4, \"reason\": \"Partial.\"}\n```\nDone.";
  const JudgeVerdict v = LlmBenchmarkRunner::parseJudgeResponse( reply, 4 );
  BOOST_CHECK( !v.correct );
  BOOST_CHECK_EQUAL( v.score, 1 );
}


BOOST_AUTO_TEST_CASE( LenientNumbers )
{
  BOOST_CHECK_EQUAL( LlmBenchmarkRunner::parseJudgeResponse( "{\"score\": 2.6, \"reason\": \"\"}", 4 ).score, 3 );
  BOOST_CHECK_EQUAL( LlmBenchmarkRunner::parseJudgeResponse( "{\"score\": \"3\", \"reason\": \"\"}", 4 ).score, 3 );
  BOOST_CHECK_EQUAL( LlmBenchmarkRunner::parseJudgeResponse( "{\"score\": -1, \"reason\": \"\"}", 4 ).score, 0 );
  BOOST_CHECK_EQUAL( LlmBenchmarkRunner::parseJudgeResponse( "{\"score\": \"2.5\", \"reason\": \"\"}", 4 ).score, 3 );
}


BOOST_AUTO_TEST_CASE( LenientCorrectAndReason )
{
  struct Example{ string correct; int score; bool expected; };
  const vector<Example> examples{ {"true", 2, true}, {"\"true\"", 2, true}, {"\"True\"", 2, true}, {"false", 4, false}, {"\"false\"", 4, false},
                                  {"\" Yes\"", 2, true}, {"1", 2, true}, {"\"No\"", 4, false}, {"0", 4, false}, {"\"mostly\"", 3, false},
                                  {"null", 3, false}, {"null", 4, true} };
  for( const Example &example : examples )
  {
    BOOST_TEST_CONTEXT( example.correct << ", " << example.score )
    {
      JudgeVerdict v;
      BOOST_REQUIRE_NO_THROW( v = LlmBenchmarkRunner::parseJudgeResponse( "{\"correct\": " + example.correct + ", \"score\": "
                                                           + to_string( example.score ) + ", \"reason\": null}", 4 ) );
      BOOST_CHECK_EQUAL( v.correct, example.expected );
      BOOST_CHECK_EQUAL( v.score, example.score );
      BOOST_CHECK_EQUAL( v.reason, "" );
    }
  }//for( const Example &example : examples )
}


BOOST_AUTO_TEST_CASE( NestedObjectInVerdict )
{
  const string reply = "{\"correct\": true, \"score\": 2, \"maxScore\": 2, \"detail\": {\"c1\": 1, \"c2\": 1}, \"reason\": \"ok\"}";
  const JudgeVerdict v = LlmBenchmarkRunner::parseJudgeResponse( reply, 2 );
  BOOST_CHECK_EQUAL( v.score, 2 );
}


BOOST_AUTO_TEST_CASE( NoVerdictThrows )
{
  BOOST_CHECK_THROW( LlmBenchmarkRunner::parseJudgeResponse( "I could not grade this.", 4 ), std::runtime_error );
  BOOST_CHECK_THROW( LlmBenchmarkRunner::parseJudgeResponse( "{\"note\": \"no verdict\"}", 4 ), std::runtime_error );
  BOOST_CHECK_THROW( LlmBenchmarkRunner::parseJudgeResponse( "{\"score\": 3, \"reason\": ", 4 ), std::runtime_error );
}


// Writes `contents` (what is within <LlmBenchmark>) to a temporary file, and parses it.
static vector<BenchmarkProblem> parse_benchmark( const string &contents, const string &attributes = "" )
{
  const string path = SpecUtils::temp_file_name( "test_llm_benchmark", SpecUtils::temp_dir() );
  {
    ofstream out( path.c_str(), ios::binary | ios::out );
    BOOST_REQUIRE( out.is_open() );
    out << "<?xml version=\"1.0\"?>\n<LlmBenchmark" << attributes << ">\n" << contents << "\n</LlmBenchmark>\n";
  }

  try
  {
    const vector<BenchmarkProblem> problems = LlmBenchmarkRunner::parseXml( path );
    SpecUtils::remove_file( path );
    return problems;
  }catch( ... )
  {
    SpecUtils::remove_file( path );
    throw;
  }
}//parse_benchmark(...)


BOOST_AUTO_TEST_CASE( BenchmarkXmlText )
{
  const vector<BenchmarkProblem> problems = parse_benchmark( R"(
    <Problem id="a">
      <Context> Some
        context </Context>
      <SpectrumFile> a.n42 </SpectrumFile>
      <Question part="1">
        <Prompt><![CDATA[Is E<100 keV?]]></Prompt>
        <Judgement type="ContainsString"><ExpectedAnswer>
          <![CDATA[<100]]>
        </ExpectedAnswer></Judgement>
      </Question>
      <Question part=" 2 ">
        <Prompt>
          Is <![CDATA[E<100]]> keV &amp; why? <!-- A comment --> Explain.
        </Prompt>
        <Judgement><ExpectedAnswer>Yes</ExpectedAnswer>
          <Rubric><Criterion points="2"> Says yes </Criterion><Criterion points="-1"><![CDATA[Says >100]]></Criterion></Rubric>
        </Judgement>
      </Question>
    </Problem>)" );

  BOOST_REQUIRE_EQUAL( problems.size(), 1 );
  BOOST_CHECK_EQUAL( problems[0].context, "Some\n        context" );
  BOOST_REQUIRE_EQUAL( problems[0].spectrumFiles.size(), 1 );
  BOOST_CHECK_EQUAL( problems[0].spectrumFiles[0].filePath, "a.n42" );

  BOOST_REQUIRE_EQUAL( problems[0].questions.size(), 2 );
  const BenchmarkQuestion &first = problems[0].questions[0];
  const BenchmarkQuestion &second = problems[0].questions[1];
  BOOST_CHECK_EQUAL( first.prompt, "Is E<100 keV?" );
  BOOST_REQUIRE( first.judgement );
  BOOST_CHECK_EQUAL( first.judgement->expectedAnswer, "<100" );

  BOOST_CHECK_EQUAL( second.part, 2 );
  BOOST_CHECK_EQUAL( second.prompt, "Is E<100 keV & why?  Explain." );
  BOOST_REQUIRE( second.judgement );
  BOOST_REQUIRE_EQUAL( second.judgement->rubric.size(), 2 );
  BOOST_CHECK_EQUAL( second.judgement->rubric[0].points, 2 );
  BOOST_CHECK_EQUAL( second.judgement->rubric[0].description, "Says yes" );
  BOOST_CHECK_EQUAL( second.judgement->rubric[1].points, -1 );
  BOOST_CHECK_EQUAL( second.judgement->rubric[1].description, "Says >100" );
}//BenchmarkXmlText


BOOST_AUTO_TEST_CASE( BenchmarkXmlInvalid )
{
  const string contains = "<Judgement type=\"ContainsString\"><ExpectedAnswer> </ExpectedAnswer></Judgement>";
  const auto question = []( const string &attributes, const string &contents ) -> string {
    return "<Problem id=\"a\"><Question" + attributes + ">" + contents + "</Question></Problem>";
  };
  const auto criterion = [&question]( const string &points ) -> string {
    return question( "", "<Prompt>Hi</Prompt><Judgement><Rubric><Criterion points=\"" + points + "\">x</Criterion></Rubric></Judgement>" );
  };

  // Every answer contains an empty string
  BOOST_CHECK_THROW( parse_benchmark( question( "", "<Prompt>Hi</Prompt>" + contains ) ), std::runtime_error );
  BOOST_CHECK_NO_THROW( parse_benchmark( question( "", "<Prompt>Hi</Prompt>" + contains ), " grade=\"false\"" ) );
  BOOST_CHECK_NO_THROW( parse_benchmark( question( " skipQuestion=\"true\"", contains ) ) );

  // Nothing to ask
  BOOST_CHECK_THROW( parse_benchmark( question( "", "<Prompt> </Prompt>" ) ), std::runtime_error );
  BOOST_CHECK_NO_THROW( parse_benchmark( question( "", "<Image src=\"a.png\"/>" ) ) );
  BOOST_CHECK_NO_THROW( parse_benchmark( "<Problem><Context>What is it?</Context><Question/></Problem>" ) );
  BOOST_CHECK_THROW( parse_benchmark( "<Problem><Context>What is it?</Context><Question/><Question/></Problem>" ), std::runtime_error );

  // Points are integers
  BOOST_CHECK_NO_THROW( parse_benchmark( criterion( "3" ) ) );
  BOOST_CHECK_THROW( parse_benchmark( criterion( "0.5" ) ), std::runtime_error );
  BOOST_CHECK_THROW( parse_benchmark( criterion( "2 points" ) ), std::runtime_error );
  BOOST_CHECK_THROW( parse_benchmark( question( " part=\"1.5\"", "<Prompt>Hi</Prompt>" ) ), std::runtime_error );
}//BenchmarkXmlInvalid
