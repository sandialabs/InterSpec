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

/** Tests of the template language of the reports (our copy of the inja library), for templates users write. */

#ifdef _WIN32
  #define WIN32_LEAN_AND_MEAN
  #define NOMINMAX
  #include <windows.h>
  #undef min
  #undef max
#endif

#define BOOST_TEST_MODULE test_InjaTemplates_suite
#include <boost/test/included/unit_test.hpp>

#include <utility>
#include <string>
#include <vector>
#include <fstream>

#include "SpecUtils/Filesystem.h"

#include "external_libs/SpecUtils/3rdparty/inja/inja.hpp"

using namespace std;

namespace
{
/** Renders the template; if this fails, returns the error message. */
string render( const string &tmplt, const nlohmann::json &data )
{
  try
  {
    inja::Environment env;
    return env.render( tmplt, data );
  }catch( std::exception &e )
  {
    return e.what();
  }
}//render(...)


bool contains( const string &text, const string &part )
{
  return text.find( part ) != string::npos;
}


/** A folder of template files, that is removed afterwards. */
struct TemplateFolder
{
  const string m_dir;
  vector<string> m_files;

  TemplateFolder()
    : m_dir( SpecUtils::temp_file_name( "inja_templates", SpecUtils::temp_dir() ) )
  {
    BOOST_REQUIRE( SpecUtils::create_directory( m_dir ) == 1 );
  }

  ~TemplateFolder()
  {
    for( const string &file : m_files )
      SpecUtils::remove_file( file );
    SpecUtils::remove_file( m_dir );
  }

  void write( const string &name, const string &contents )
  {
    m_files.push_back( SpecUtils::append_path( m_dir, name ) );
    ofstream output( m_files.back().c_str(), ios::out | ios::binary );
    output << contents;
    BOOST_REQUIRE( output.good() );
  }
};//struct TemplateFolder
}//namespace


BOOST_AUTO_TEST_CASE( OperatorPrecedence )
{
  const nlohmann::json data = nlohmann::json::parse( R"({"n": 5, "Nuclide": "U235", "T": true, "F": false, "arr": [1, 2]})" );

  const vector<pair<string,string>> cases = {
    // "not" applies to the whole comparison
    {"not Nuclide == \"Cs137\"", "true"}, {"not Nuclide == \"U235\"", "false"}, {"not n == 6", "true"}, {"not n > 6", "true"},
    {"not n < 6", "false"}, {"not 7 in arr", "true"}, {"not 2 in arr", "false"}, {"not n + 1 == 6", "false"},
    // "and" comes before "or"
    {"T or F and F", "true"}, {"n == 5 or n == 6 and n == 7", "true"}, {"F and F or T", "true"}, {"F and T or F and T", "false"},
    {"T or T and F or F", "true"},
    // "not" comes before "and" and "or"
    {"not F and F", "false"}, {"not T or T", "true"}, {"T and not F", "true"}, {"T and not n == 6", "true"},
    {"F or not n == 5 and T", "false"}, {"not T and not F", "false"},
    // "not" may be to the right of any operator
    {"T == not F", "true"}, {"T == not F and F", "false"}, {"not not T", "true"},
    // Parentheses, and arithmetic, are as always
    {"(T or F) and F", "false"}, {"not (n == 5)", "false"}, {"(not F) == T", "true"}, {"not F", "true"}, {"not exists(\"n\")", "false"},
    {"2 + 3 * 4", "14"}, {"n - 1 - 1", "3"}, {"2 ^ 3 ^ 2", "512"}, {"2 * 3 ^ 2", "18"}, {"n + 1 == 6 and n * 2 > 9", "true"},
    {"7 % 4 + 1", "4"}, {"n in arr or 1 in arr", "true"}
  };

  for( const pair<string,string> &c : cases )
    BOOST_CHECK_MESSAGE( render( "{{ " + c.first + " }}", data ) == c.second,
                        c.first << " gave '" << render( "{{ " + c.first + " }}", data ) << "', not " << c.second );

  BOOST_CHECK_EQUAL( render( "{% if not Nuclide == \"Cs137\" %}other{% else %}Cs137{% endif %}", data ), "other" );

  for( const string bad : { "not", "T and", "and T", "T not F", "T == not" } )
    BOOST_CHECK_MESSAGE( contains( render( "{{ " + bad + " }}", data ), "parser_error" ), bad );
}//OperatorPrecedence


// The batch tools use one environment for all files, so an error of an included file must be given each time
BOOST_AUTO_TEST_CASE( BrokenInclude )
{
  const string main_tmplt = "START {% include \"outer.txt\" %} END";

  TemplateFolder folder;
  folder.write( "outer.txt", "outer {% include \"inner.txt\" %}" );
  folder.write( "inner.txt", "part-a {% if true %}b{% endfi %} part-c" );

  inja::Environment env( folder.m_dir + "/" );
  for( int file = 0; file < 3; ++file )
  {
    BOOST_CHECK_EXCEPTION( env.render( main_tmplt, {} ), inja::ParserError,
                          []( const inja::ParserError &e ){ return contains( e.what(), "endfi" ); } );
  }

  folder.write( "inner.txt", "part-a {% if true %}b{% endif %} part-c" );
  BOOST_CHECK_EQUAL( env.render( main_tmplt, {} ), "START outer part-a b part-c END" );
}//BrokenInclude


BOOST_AUTO_TEST_CASE( RecursiveIncludes )
{
  TemplateFolder folder;
  folder.write( "self.txt", "x{% include \"self.txt\" %}" );
  folder.write( "a.txt", "a{% include \"b.txt\" %}" );
  folder.write( "b.txt", "b{% include \"a.txt\" %}" );
  folder.write( "extends_self.txt", "{% extends \"extends_self.txt\" %}" );
  folder.write( "c.txt", "{% extends \"d.txt\" %}" );
  folder.write( "d.txt", "{% include \"c.txt\" %}" );
  folder.write( "tree.txt", "({{ node.name }}{% for node in node.children %}{% include \"tree.txt\" %}{% endfor %})" );
  folder.write( "page.txt", "[{% block body %}none{% endblock %}]" );
  folder.write( "report.txt", "{% extends \"page.txt\" %}{% block body %}{% include \"part.txt\" %}{% endblock %}" );
  folder.write( "part.txt", "p" );
  // Each of these has the block of the other within its own
  folder.write( "blocks_1.txt", "{% extends \"blocks_2.txt\" %}{% block y %}{% block x %}{{ super() }}{% endblock %}{% endblock %}" );
  folder.write( "blocks_2.txt", "{% block x %}{% block y %}{% endblock %}{% endblock %}" );

  inja::Environment env( folder.m_dir + "/" );
  for( const string name : { "self.txt", "a.txt", "extends_self.txt", "c.txt", "blocks_1.txt" } )
  {
    BOOST_CHECK_EXCEPTION( env.render_file( name, {} ), inja::RenderError,
                          []( const inja::RenderError &e ){ return contains( e.what(), "deep" ); } );
  }

  // An include in a loop doesnt add up
  nlohmann::json items = nlohmann::json::array();
  for( int i = 0; i < 1000; ++i )
    items.push_back( i );
  const string all = env.render( "{% for i in items %}{% include \"part.txt\" %}{% endfor %}", { {"items", items} } );
  BOOST_CHECK_EQUAL( all, string( 1000, 'p' ) );

  // A file may include itself, as long as this ends
  nlohmann::json tree = nlohmann::json::parse( R"({"name": "n", "children": []})" );
  string expected = "(n)";
  for( int i = 0; i < 10; ++i )
  {
    nlohmann::json parent = nlohmann::json::parse( R"({"name": "n", "children": []})" );
    parent["children"].push_back( tree );
    tree = parent;
    expected = "(n" + expected + ")";
  }
  BOOST_CHECK_EQUAL( env.render( "{% include \"tree.txt\" %}", { {"node", tree} } ), expected );
  BOOST_CHECK_EQUAL( env.render_file( "report.txt", {} ), "[p]" );

  // Parentheses, and function calls, within each other
  const auto nested = []( const size_t n, const string &open ) -> string {
    string answer = "{{ ";
    for( size_t i = 0; i < n; ++i )
      answer += open;
    return answer + "1" + string( n, ')' ) + " }}";
  };
  BOOST_CHECK_EQUAL( render( nested( 40, "(" ), {} ), "1" );
  BOOST_CHECK_EQUAL( render( nested( 40, "max(" ), {} ), render( nested( 1, "max(" ), {} ) );
  for( const string open : { "(", "max(", "1 | max(" } )
    BOOST_CHECK_MESSAGE( contains( render( nested( 60000, open ), {} ), "parser_error" ), open );
}//RecursiveIncludes


// Operators, pipes, and statements also make a tree with as many levels, without anything looking nested
BOOST_AUTO_TEST_CASE( LongExpressionsAndStatements )
{
  const nlohmann::json data = nlohmann::json::parse( R"({"T": true, "F": false, "s": "a"})" );

  const auto repeated = []( const size_t n, const string &text ) -> string {
    string answer;
    for( size_t i = 0; i < n; ++i )
      answer += text;
    return answer;
  };

  // What comes before, the repeated part, what comes after, the closing repeated part, and the result of 100 repeats
  const vector<vector<string>> cases = {
    {"{{ 1", " + 1", " }}", "", "101"}, {"{{ T", " and T", " }}", "", "true"}, {"{{ F", " or F", " }}", "", "false"},
    {"{{ 1", " ^ 1", " }}", "", "1"}, {"{{ ", "not ", "T }}", "", "true"}, {"{{ s", " | upper", " }}", "", "A"},
    {"{{ s", " | default(s)", " }}", "", "a"}, {"{% set v = ", "[", "1", "]", ""}, {"{% set v", ".v", " = 1 %}{{ length(v) }}", "", "1"},
    {"", "{% if T %}", "x", "{% endif %}", "x"}, {"", "{% for a in [1] %}", "x", "{% endfor %}", "x"},
    {"{% if F %}a", "{% else if F %}b", "{% else %}c{% endif %}", "", "c"}
  };

  for( const vector<string> &c : cases )
  {
    const auto tmplt = [&]( const size_t n ) -> string {
      const string end = c[0].find("{% set v = ") == 0 ? " %}" : "";
      return c[0] + repeated( n, c[1] ) + c[2] + repeated( n, c[3] ) + end;
    };
    BOOST_CHECK_MESSAGE( render( tmplt(100), data ) == c[4], c[1] << " gave '" << render( tmplt(100), data ) << "'" );
    BOOST_CHECK_MESSAGE( contains( render( tmplt(60000), data ), "parser_error" ), c[1] );
  }

  // Many operators that are each within some of the parentheses
  string mixed = "1";
  for( size_t i = 0; i < 90; ++i )
    mixed = "(" + mixed + repeated( 20, " + 1" ) + ")";
  BOOST_CHECK( contains( render( "{{ " + mixed + " }}", data ), "parser_error" ) );

  // Statements, and expressions, after each other dont add up
  BOOST_CHECK_EQUAL( render( repeated( 3000, "{% if T %}{{ (1 + 1) }}{% else if F %}b{% endif %}" ), data ), string( 3000, '2' ) );
  BOOST_CHECK_EQUAL( render( "{% if F %}" + repeated( 500, "{% else if F %}b" ) + "{% else %}c{% endif %}", data ), "c" );
}//LongExpressionsAndStatements


BOOST_AUTO_TEST_CASE( PipeWithoutValue )
{
  BOOST_CHECK( contains( render( "{{ | upper }}", {} ), "parser_error" ) );
  BOOST_CHECK( contains( render( "{% if | upper %}{% endif %}", {} ), "parser_error" ) );
  BOOST_CHECK_EQUAL( render( "{{ \"a\" | upper }}", {} ), "A" );
}


BOOST_AUTO_TEST_CASE( ModuloByZero )
{
  const nlohmann::json data = nlohmann::json::parse( R"({"zero": 0, "n": 7})" );
  for( const string expr : { "5 % 0", "n % zero", "n % 0.5" } )
    BOOST_CHECK_MESSAGE( contains( render( "{{ " + expr + " }}", data ), "division by zero" ), expr );
  BOOST_CHECK_EQUAL( render( "{{ n % 4 }}", data ), "3" );
}


BOOST_AUTO_TEST_CASE( MemberAccess )
{
  const nlohmann::json data = nlohmann::json::parse( R"({
    "Files": [ {"name": "f", "Warnings": ["w"], "acts": [ {"nucs": [ {"name": "U235"} ]} ]} ],
    "peak": {"Mean": 5}, "name": "top", "Warnings": ["top"]
  })" );

  // A missing object
  for( const string expr : { "(peak.Mda).Description", "(missing).foo" } )
    BOOST_CHECK_MESSAGE( contains( render( "{{ " + expr + " }}", data ), "not found" ), expr );
  BOOST_CHECK( contains( render( "{{ (peak.Mda).Description }}", data ), "'peak.Mda' not found" ) );

  // The example of the documentation of the isotopics reports
  BOOST_CHECK_EQUAL( render( "{% for f in Files %}{{ at(Files, loop.index).acts.0.nucs.0.name }}{% endfor %}", data ), "U235" );

  // Names that are also at the top level of the data
  BOOST_CHECK_EQUAL( render( "{{ at(Files, 0).name }}", data ), "f" );
  BOOST_CHECK_EQUAL( render( "{{ at(Files, 0).Warnings }}", data ), "[\"w\"]" );
  BOOST_CHECK_EQUAL( render( "{{ (peak).Mean + 1 }}", data ), "6" );
  BOOST_CHECK_EQUAL( render( "{{ at(Files, 0).name | upper }} {{ 1 + at(Files, 0).acts | length }}", data ), "F 2" );

  // Members that arent there
  for( const string expr : { "at(Files, 0).peak", "at(Files, 0).acts.1.nucs", "at(Files, 0).name.first", "(peak).upper(\"a\")" } )
    BOOST_CHECK_MESSAGE( contains( render( "{{ " + expr + " }}", data ), "exception" ), expr );
  BOOST_CHECK( contains( render( "{{ at(Files, 0). | upper }}", data ), "parser_error" ) );
}//MemberAccess


BOOST_AUTO_TEST_CASE( EmptyValues )
{
  const nlohmann::json data = nlohmann::json::parse( R"({"SourceName": "", "Warnings": [], "nums": [3, 1, 2]})" );

  BOOST_CHECK_EQUAL( render( "[{{ capitalize(SourceName) }}]", data ), "[]" );
  BOOST_CHECK_EQUAL( render( "{{ capitalize(\"cS137\") }}", data ), "Cs137" );
  BOOST_CHECK_EQUAL( render( "{{ capitalize(\"c\") }}", data ), "C" );

  for( const string fcn : { "first", "last", "min", "max" } )
  {
    BOOST_CHECK_MESSAGE( contains( render( "{{ " + fcn + "(Warnings) }}", data ), "empty" ), fcn );
    BOOST_CHECK_MESSAGE( contains( render( "{{ " + fcn + "([]) }}", data ), "empty" ), fcn );
  }
  BOOST_CHECK_EQUAL( render( "{{ first(nums) }}{{ last(nums) }}{{ min(nums) }}{{ max(nums) }}", data ), "3213" );
}//EmptyValues


BOOST_AUTO_TEST_CASE( LargeWholeNumbers )
{
  const nlohmann::json data = nlohmann::json::parse( R"({"act": 3.7e10, "neg": -3.7e10, "huge": 1.0e20, "small": 2.5, "ten": 10})" );

  BOOST_CHECK_EQUAL( render( "{{ round(3000000000.0, 0) }}", data ), "3000000000" );
  BOOST_CHECK_EQUAL( render( "{{ round(act, 0) }} {{ round(neg, 0) }}", data ), "37000000000 -37000000000" );
  BOOST_CHECK_EQUAL( render( "{{ round(huge, 0) }}", data ), render( "{{ huge }}", data ) );
  BOOST_CHECK_EQUAL( render( "{{ round(small, 0) }} {{ round(-0.4, 0) }} {{ round(2.345, 2) }}", data ), "3 0 2.35" );
  BOOST_CHECK_EQUAL( render( "{{ ten ^ 3 }} {{ ten ^ 18 }}", data ), "1000 1000000000000000000" );
  BOOST_CHECK_EQUAL( render( "{{ ten ^ 20 }}", data ), render( "{{ huge }}", data ) );
}//LargeWholeNumbers


// A "-" that is at the start of an expression, or after an operator, is the sign of the number after it
BOOST_AUTO_TEST_CASE( NegativeNumbers )
{
  const nlohmann::json data = nlohmann::json::parse( R"({"n": 5, "arr": [-1, 2], "T": true, "s": "a"})" );

  const vector<pair<string,string>> cases = {
    {"{{ -7 }}", "-7"}, {"{{ n }} {{ -7 }}", "5 -7"}, {"{{ 1 }}{{- -7 }}", "1-7"}, {"{% if T %}{{ -7 }}{% endif %}", "-7"},
    {"{% for a in arr %}{{ a }} {% endfor %}{{ -7 }}", "-1 2 -7"}, {"{% if -1 < n %}y{% endif %}", "y"},
    {"{% if not T %}{% else if -1 < n %}y{% endif %}", "y"}, {"## if -1 < n\ny\n## endif", "y\n"},
    {"{% if n > 0 and -1 < n %}y{% endif %}", "y"}, {"{% if n < 0 or -1 < n %}y{% endif %}", "y"},
    {"{% if not -1 > n %}y{% endif %}", "y"}, {"{% if n in arr or -1 in arr %}y{% endif %}", "y"},
    // These have always worked
    {"{% if n > -1 %}y{% endif %}", "y"}, {"{% set v = -5 %}{{ v }}", "-5"}, {"{{ s }}{{ round(-7.5, 1) }}", "a-7.5"}, {"{{ (-7) }}", "-7"},
    // A "-" after a value is still a subtraction
    {"{{ n -1 }}", "4"}, {"{{ n - 1 }}", "4"}, {"{{ (n)-1 }}", "4"}, {"{{ 3-1 }}", "2"}, {"{{ n - -1 }}", "6"}, {"{{ length(arr) -1 }}", "1"},
    {"{{ s }}{{ n -1 }}", "a4"},
    // Also after a negative number
    {"{{ -7 - 1 }}", "-8"}, {"{{ n > -7 -1 }}", "true"}, {"{{ -7 + n }}", "-2"}
  };

  for( const pair<string,string> &c : cases )
    BOOST_CHECK_MESSAGE( render( c.first, data ) == c.second, c.first << " gave '" << render( c.first, data ) << "'" );

  // A "-" before a name isnt possible, but the message says where it is
  for( const string bad : { "{{ -n }}", "{{ n }}{{ -n }}", "{% if n > 0 and -n < 3 %}y{% endif %}" } )
    BOOST_CHECK_MESSAGE( contains( render( bad, data ), "parser_error] (at 1:" ), bad << " gave '" << render( bad, data ) << "'" );
}//NegativeNumbers


// On x86-64 processors, dividing the smallest 64-bit integer by -1 ends the program (so this can only fail there, not on arm64); numbers
//  beyond the range become this integer there
BOOST_AUTO_TEST_CASE( ModuloByMinusOne )
{
  const nlohmann::json data = nlohmann::json::parse( R"({"n": 7, "large": 1.0e30, "neg": -1.0e30, "smallest": -9223372036854775808})" );
  for( const string value : { "n", "smallest", "large", "neg" } )
  {
    BOOST_CHECK_MESSAGE( render( "{{ " + value + " % -1 }}", data ) == "0", value );
    BOOST_CHECK_MESSAGE( render( "{{ divisibleBy(" + value + ", -1) }}", data ) == "true", value );
  }

  // The remainder of numbers beyond the range is the same on all processors
  BOOST_CHECK_EQUAL( render( "{{ large % 7 }} {{ neg % 7 }} {{ divisibleBy(large, 7) }} {{ divisibleBy(large, 2) }}", data ), "5 -5 false true" );
  BOOST_CHECK_EQUAL( render( "{{ even(large) }} {{ odd(large) }}", data ), "true false" );
  BOOST_CHECK_EQUAL( render( "{{ n % 4 }} {{ (-7) % 4 }} {{ 7.9 % 4 }} {{ even(n) }} {{ odd(n) }}", data ), "3 -3 3 false true" );
}//ModuloByMinusOne


// What a statement ends must be the last one started, as in Jinja
BOOST_AUTO_TEST_CASE( StatementsEndedInWrongOrder )
{
  const nlohmann::json data = nlohmann::json::parse( R"({"T": true, "F": false})" );

  for( const string bad : { "{% if F %}A{% for a in [1, 2] %}x{% endif %}y{% endfor %}z", "{% for a in [1, 2] %}x{% if T %}y{% endfor %}w{% endif %}z",
                            "{% block b %}{% if T %}x{% endblock %}y{% endif %}", "{% for a in [1] %}{% block b %}q{% endfor %}r{% endblock %}",
                            "{% if T %}{% for a in [1] %}x{% else %}y{% endfor %}{% endif %}", "a{% block b %}b",
                            "{% if F %}a{% else %}b{% else %}c{% endif %}", "{% if F %}a{% else %}b{% else if T %}c{% endif %}" } )
    BOOST_CHECK_MESSAGE( contains( render( bad, data ), "parser_error" ), bad << " gave '" << render( bad, data ) << "'" );

  for( const string good : { "{% if T %}{% for a in [1] %}{% block b %}x{% endblock %}{% endfor %}{% endif %}",
                             "{% for a in [1] %}{% if F %}y{% else if T %}x{% else %}z{% endif %}{% endfor %}" } )
    BOOST_CHECK_MESSAGE( render( good, data ) == "x", good << " gave '" << render( good, data ) << "'" );

  // Each of these pairs puts what follows one level deeper, so the limit on nested statements must also hold here
  string deep;
  for( size_t i = 0; i < 100000; ++i )
    deep += "{% if T %}{% for a in [1] %}x{% endif %}{% endfor %}";
  BOOST_CHECK( contains( render( deep, data ), "parser_error" ) );
}//StatementsEndedInWrongOrder


BOOST_AUTO_TEST_CASE( SuperLevels )
{
  TemplateFolder folder;
  folder.write( "base.txt", "[{% block x %}base{% endblock %}]" );
  folder.write( "middle.txt", "{% extends \"base.txt\" %}{% block x %}M({{ super() }}){% endblock %}" );
  folder.write( "one.txt", "{% extends \"middle.txt\" %}{% block x %}{{ super(1) }}{% endblock %}" );
  folder.write( "two.txt", "{% extends \"middle.txt\" %}{% block x %}{{ super(2) }}{% endblock %}" );
  folder.write( "three.txt", "{% extends \"middle.txt\" %}{% block x %}{{ super(3) }}{% endblock %}" );
  // Blocks that would be within themselves
  folder.write( "zero_parent.txt", "[{% block x %}{{ super(0) }}{% endblock %}]" );
  folder.write( "zero.txt", "{% extends \"zero_parent.txt\" %}{% block x %}{{ super() }}{% endblock %}" );
  folder.write( "back_base.txt", "[{% block x %}{{ super(-1) }}{% endblock %}]" );
  folder.write( "back_parent.txt", "{% extends \"back_base.txt\" %}{% block x %}{{ super() }}{% endblock %}" );
  folder.write( "back.txt", "{% extends \"back_parent.txt\" %}{% block x %}{{ super() }}{% endblock %}" );

  inja::Environment env( folder.m_dir + "/" );
  BOOST_CHECK_EQUAL( env.render_file( "one.txt", {} ), "[M(base)]" );
  BOOST_CHECK_EQUAL( env.render_file( "two.txt", {} ), "[base]" );
  for( const string name : { "three.txt", "zero.txt", "back.txt" } )
    BOOST_CHECK_THROW( env.render_file( name, {} ), inja::RenderError );
}//SuperLevels
