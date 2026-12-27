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

/** MathFormula, and the detector efficiency formulas that use it.  The Terminal, its other user, is tested by
 test_Terminal.cpp.

 Everything the help documents for detector efficiency formulas (detector_edit_help.xml, DrfSelect.xml,
 DrfModifyWidget.xml, and llm_tools_config.xml) should be here.
 */

#include "InterSpec_config.h"

#include <cmath>
#include <atomic>
#include <limits>
#include <memory>
#include <string>
#include <thread>
#include <vector>
#include <functional>

#define BOOST_TEST_MODULE MathFormula_suite
#include <boost/test/included/unit_test.hpp>

#include "rapidxml/rapidxml.hpp"

#include "SpecUtils/StringAlgo.h"

#include "InterSpec/MathFormula.h"
#include "InterSpec/PhysicalUnits.h"
#include "InterSpec/DetectorEfficiency.h"
#include "InterSpec/DetectorPeakResponse.h"

using namespace std;

namespace
{
  const double ns_pi = 3.14159265358979323846;
  const double ns_e = 2.71828182845904523536;

  string repeated( const string &s, const size_t n )
  {
    string answer;
    for( size_t i = 0; i < n; ++i )
      answer += s;
    return answer;
  }//string repeated(...)


  void check_value( const string &formula, const double value, const double expected )
  {
    const bool same = std::isnan(expected) ? std::isnan(value)
                             : ((value == expected) || (fabs(value - expected) <= 1.0E-12*fabs(expected)));
    BOOST_CHECK_MESSAGE( same, "'" << formula << "' gave " << value << ", not " << expected );
  }//void check_value(...)


  /** Checks the value of a formula of the variables x=3.7 and y=-2, that has all the syntax the Terminal allows. */
  void check( const string &formula, const double expected )
  {
    MathFormula::Syntax syntax;
    syntax.variables = { "x", "y" };
    syntax.integer_operators = true;
    const double values[2] = { 3.7, -2.0 };
    double value = -999.0;
    BOOST_CHECK_NO_THROW( value = MathFormula( formula, syntax ).eval( values ) );
    check_value( formula, value, expected );
  }//void check(...)


  /** Checks a formula is refused, where the problem is said to be, and (part of) what is said about it. */
  void check_error( const string &formula, const size_t position, const string &message,
                    const MathFormula::Syntax &syntax = MathFormula::Syntax() )
  {
    try
    {
      const MathFormula parsed( formula, syntax );
      BOOST_ERROR( "'" << formula.substr(0,100) << "' was accepted" );
    }catch( const MathFormula::Error &e )
    {
      BOOST_CHECK_MESSAGE( e.position == position, "'" << formula.substr(0,100) << "': error is at "
                           << e.position << ", not " << position << " (" << e.what() << ")" );
      BOOST_CHECK_MESSAGE( SpecUtils::contains( e.what(), message.c_str() ), "'" << formula.substr(0,100)
                           << "': error is '" << e.what() << "', which doesnt have '" << message << "'" );
    }//try / catch
  }//void check_error(...)
}//namespace


BOOST_AUTO_TEST_SUITE( Library )

BOOST_AUTO_TEST_CASE( Functions )
{
  const double x = 3.7;

  check( "abs(-2.5)", 2.5 );
  check( "sqrt(x)", sqrt(x) );
  check( "sin(x)", sin(x) );
  check( "cos(x)", cos(x) );
  check( "tan(x)", tan(x) );
  check( "asin(0.3)", asin(0.3) );
  check( "acos(0.3)", acos(0.3) );
  check( "atan(x)", atan(x) );
  check( "atan2(x,y)", atan2(x,-2.0) );
  check( "sinh(x)", sinh(x) );
  check( "cosh(x)", cosh(x) );
  check( "tanh(x)", tanh(x) );
  check( "asinh(x)", asinh(x) );
  check( "acosh(x)", acosh(x) );
  check( "atanh(0.3)", atanh(0.3) );
  check( "exp(x)", exp(x) );
  check( "log(x)", log(x) );      //natural log; saved detector formulas rely on it
  check( "ln(x)", log(x) );
  check( "log(100)", 4.60517018598809137 );
  check( "ln(100)", 4.60517018598809137 );
  check( "log10(100)", 2.0 );
  check( "log10(x)", log10(x) );
  check( "log2(x)", log2(x) );
  check( "cbrt(-8)", -2.0 );
  check( "pow(x,y)", 1.0/(x*x) );
  check( "hypot(3,4)", 5.0 );
  check( "fmod(7,4)", 3.0 );
  check( "remainder(7,4)", -1.0 );

  // Any number of arguments
  check( "min(x)", x );
  check( "min(x,1)", 1.0 );
  check( "min(5,x,1,y,4)", -2.0 );
  check( "max(x)", x );
  check( "max(1,x)", x );
  check( "max(5,x,1,y,4)", 5.0 );
  check( "sum(x)", x );
  check( "sum(1,2,3,4,x)", 10.0 + x );
  check( "max( min(1,2), min(3,4), sum(1,1) )", 3.0 );

  // Constants
  check( "pi", ns_pi );
  check( "e", ns_e );
  check( "true + true + false", 2.0 );
}//BOOST_AUTO_TEST_CASE( Functions )


BOOST_AUTO_TEST_CASE( Numbers )
{
  check( "12", 12.0 );
  check( "12.", 12.0 );
  check( ".5", 0.5 );
  check( "0.25", 0.25 );
  check( "1e3", 1000.0 );
  check( "1E3", 1000.0 );
  check( "2.5e-1", 0.25 );
  check( "2.5E+1", 25.0 );
  check( "-1.9432E-02", -1.9432E-02 );
  check( "1e-400", 0.0 );
  check( "343.6330974237", 343.6330974237 );   //the nearest double, not just something close to it
  BOOST_CHECK_EQUAL( MathFormula( "0.1", {} ).eval( nullptr ), 0.1 );
  BOOST_CHECK_EQUAL( MathFormula( "-1.0068649823", {} ).eval( nullptr ), -1.0068649823 );
  BOOST_CHECK_EQUAL( MathFormula( "123456789.123456789", {} ).eval( nullptr ), 123456789.123456789 );

  check_error( "1e400", 0, "out of range" );
  check_error( "1.2.3", 3, "Unexpected '.3'" );
  check_error( "1,320", 1, "Unexpected ','" );
  check_error( "2e", 1, "Unexpected 'e'" );
}//BOOST_AUTO_TEST_CASE( Numbers )


BOOST_AUTO_TEST_CASE( ArithmeticAndPrecedence )
{
  const double x = 3.7;

  check( "1 + 2*3", 7.0 );
  check( "(1 + 2)*3", 9.0 );
  check( "1 - 2 - 3", -4.0 );
  check( "16/4/2", 2.0 );
  check( "1/x*2", 2.0/x );

  // Powers are right associative, and bind tighter than a sign, or anything else but a factorial
  for( const string op : { "^", "**" } )
  {
    check( "2" + op + "3", 8.0 );
    check( "2" + op + "3" + op + "2", 512.0 );
    check( "(2" + op + "3)" + op + "2", 64.0 );
    check( "2" + op + "-1", 0.5 );
    check( "-x" + op + "2", -x*x );
    check( "(-x)" + op + "2", x*x );
    check( "2*x" + op + "2", 2.0*x*x );
    check( "2" + op + "-x" + op + "2", pow(2.0,-x*x) );
    check( "3*x" + op + "-1*2", 6.0/x );
  }//for( both ways to write a power )
  check( "2 ^ 3 ** 2", 512.0 );

  // Signs
  check( "+x", x );
  check( "4 - -2", 6.0 );
  check( "4--2", 6.0 );
  check( "4 + -2", 2.0 );
  check( "--x", x );
  check( "---x", -x );
  check( "--2^2", 4.0 );
  check( "4*-2", -8.0 );
  check( "+ -83.8*x", -83.8*x );

  // Factorial
  check( "5!", 120.0 );
  check( "0!", 1.0 );
  check( "3!^2", 36.0 );
  check( "2^3!", 64.0 );
  check( "-3!", -6.0 );
  check( "3!!", 720.0 );
  check( "10!/(3!*7!)", 120.0 );
  check( "171!", numeric_limits<double>::infinity() );

  // White space
  check( " \t1\n+\r2  ", 3.0 );
  check( "sqrt ( 4 )", 2.0 );

  // Integer division and modulus
  check( "17 // 5", 3.0 );
  check( "17 div 5", 3.0 );
  check( "-17 // 5", -3.0 );
  check( "17 % 5", 2.0 );
  check( "17 mod 5", 2.0 );
  check( "-17 % 5", 3.0 );
  check( "17 % -5", 2.0 );
  check( "20 // 3*2", 12.0 );
  check( "100 // 7 // 2", 7.0 );
  check( "2 + 17 % 5", 4.0 );
  check( "7/2 + 7//2", 6.5 );
}//BOOST_AUTO_TEST_CASE( ArithmeticAndPrecedence )


BOOST_AUTO_TEST_CASE( ComparisonsLogicAndIf )
{
  const double x = 3.7;

  // 0 if false, 1 if true
  check( "x > 3", 1.0 );    check( "x > 4", 0.0 );
  check( "x < 4", 1.0 );    check( "x < 3", 0.0 );
  check( "x >= 3.7", 1.0 ); check( "x >= 3.8", 0.0 );
  check( "x <= 3.7", 1.0 ); check( "x <= 3.6", 0.0 );
  check( "x == 3.7", 1.0 ); check( "x == 3", 0.0 );
  check( "x != 3", 1.0 );   check( "x != 3.7", 0.0 );

  check( "x>3 && x<4", 1.0 );
  check( "x>3 && x<2", 0.0 );
  check( "x>3 || x<2", 1.0 );
  check( "x>5 || x<2", 0.0 );
  check( "x>3 and x<4", 1.0 );
  check( "x>5 or x<4", 1.0 );

  // Any value but zero is true, and the result is 0 or 1
  check( "5 && 0.1", 1.0 );
  check( "5 && 0", 0.0 );
  check( "0 || 7", 1.0 );
  check( "3 || 0", 1.0 );

  // Precedence: || then && then == then < then +
  check( "1 || 0 && 0", 1.0 );
  check( "(1 || 0) && 0", 0.0 );
  check( "1 < 2 == 3 < 4", 1.0 );
  check( "1 + 1 < 3", 1.0 );
  check( "x < 3 || x > 3 && x < 4", 1.0 );

  // Can be used as numbers
  check( "(x>3) + (x>2) + (x>5)", 2.0 );
  check( "2*(x>3)", 2.0 );
  check( "(x>3)*2", 2.0 );
  check( "-(x>3)", -1.0 );

  // A term multiplied by a comparison that is false is off, even where it is undefined
  check( "(x<5)*2 + (x>=5)*log(x - 5)", 2.0 );
  check( "(x<5)*2 + log(x - 5)*(x>=5)", 2.0 );
  check( "(x<5)*2 + (x>5)/(1 - 1)", numeric_limits<double>::quiet_NaN() );

  // x ? y : z
  check( "x < 4 ? 1 : 2", 1.0 );
  check( "x > 4 ? 1 : 2", 2.0 );
  check( "x ? 1 : 2", 1.0 );
  check( "0 ? 1 : 2", 2.0 );
  check( "x < 1 ? 1 : x < 4 ? 2 : 3", 2.0 );
  check( "x < 1 ? 1 : x < 2 ? 2 : 3", 3.0 );
  check( "x > 1 ? x > 2 ? 10 : 20 : 30", 10.0 );
  check( "x > 4 ? x > 2 ? 10 : 20 : 30", 30.0 );
  check( "1 + (x < 4 ? 1 : 2)*10", 11.0 );
  check( "max( x<4 ? 1 : 2, x>4 ? 3 : 4 )", 4.0 );
  check( "x > 5 ? log(x - 5) : 7", 7.0 );
}//BOOST_AUTO_TEST_CASE( ComparisonsLogicAndIf )


BOOST_AUTO_TEST_CASE( UndefinedValues )
{
  const double nan = numeric_limits<double>::quiet_NaN();
  const double inf = numeric_limits<double>::infinity();

  check( "log(-1)", nan );
  check( "sqrt(-1)", nan );
  check( "(-8)^(1/3)", nan );
  check( "0/0", nan );
  check( "2.5!", nan );
  check( "(-1)!", nan );
  check( "1/0", inf );
  check( "log(0)", -inf );

  // min and max dont hide it, wherever in the arguments it is
  for( const string fcn : { "min", "max", "sum" } )
  {
    check( fcn + "(log(-1),1,2)", nan );
    check( fcn + "(1,log(-1),2)", nan );
    check( fcn + "(1,2,log(-1))", nan );
  }

  check( "log(-1) == log(-1)", 0.0 );
  check( "log(-1) > 0 ? 1 : 2", 2.0 );
}//BOOST_AUTO_TEST_CASE( UndefinedValues )


BOOST_AUTO_TEST_CASE( Errors )
{
  check_error( "", 0, "empty" );
  check_error( "   ", 3, "empty" );
  check_error( "1 +", 3, "ends too early" );
  check_error( "1 + * 2", 4, "Expected a value before '*'" );
  check_error( "* 2", 0, "Expected a value before '*'" );
  check_error( "(1 + 2", 6, "Expected ')'" );
  check_error( "1 + 2)", 5, "Unexpected ')'" );
  check_error( "1 2", 2, "Unexpected '2'" );
  check_error( "2(3)", 1, "Unexpected '('" );
  check_error( "2 + foo", 4, "Unknown name 'foo'" );
  check_error( "2 + foo(3)", 4, "Unknown function 'foo'" );
  check_error( "2 + sin", 4, "needs its arguments in parentheses" );
  check_error( "2 + sin()", 4, "sin() takes 1 argument" );
  check_error( "sin(1,2)", 0, "sin() takes 1 argument" );
  check_error( "pow(1)", 0, "pow() takes 2 arguments" );
  check_error( "min()", 0, "min() needs at least one argument" );
  check_error( "min(1,)", 6, "Expected a value before ')'" );
  check_error( "1 ? 2", 5, "Expected ':'" );
  check_error( "1 ? 2 ; 3", 6, "Expected ':' before ';'" );
  check_error( "1 = 2", 2, "Unexpected '='" );
  check_error( "2 * \"text\"", 4, "is text, but a number is needed" );
  check_error( "\"text", 0, "Missing closing quote" );
  check_error( "4 \xE2\x88\x92 2", 2, "Unexpected '\xE2\x88\x92'" );  //a non-ASCII character is kept whole
  check_error( string("1 + \0 2",7), 4, "Expected a value" );

  // Only if asked for
  check_error( "5 % 2", 2, "Unexpected '%'" );
  check_error( "5 // 2", 2, "Unexpected '//'" );
  check_error( "5 mod 2", 2, "Unexpected 'mod'" );

  // Case matters, but not for formulas of one variable; see below
  check_error( "SIN(1)", 0, "Unknown function 'SIN'" );
  check_error( "PI", 0, "Unknown name 'PI'" );

  // Integer operators
  MathFormula::Syntax syntax;
  syntax.integer_operators = true;
  for( const string formula : { "7 // 0", "7 div 0", "7 % 0", "7 mod 0", "7 % (1 - 1)", "7.5 // 2", "7 % 2.5",
                                "1e300 // 2", "log(-1) // 2", "2 % log(-1)" } )
  {
    const MathFormula parsed( formula, syntax );
    BOOST_CHECK_THROW( parsed.eval( nullptr ), std::runtime_error );
  }
}//BOOST_AUTO_TEST_CASE( Errors )


BOOST_AUTO_TEST_CASE( HostileFormulas )
{
  // These corrupted memory in the library used before: a matrix whose number of elements overflows, and an
  //  element of an array used in the same formula that assigns to the array.
  check_error( "eye(65536,65537)", 0, "Unknown function 'eye'" );
  check_error( "ones(65536,65537)", 0, "Unknown function 'ones'" );
  check_error( "zeros(65536,65537)", 0, "Unknown function 'zeros'" );
  MathFormula::Syntax syntax;
  syntax.variables = { "x" };
  for( const string formula : { "x[0]+(x=1)", "(x=1)+x[0]", "x[0]=x", "x[0]", "{1,2}[0]", "{1,2}", "x=1", "x+=1" } )
    BOOST_CHECK_THROW( MathFormula( formula, syntax ), MathFormula::Error );
  for( const string formula : { "eye(65536,65537)", "x[0]+(x=1)", "x[0]", "x=1" } )
    BOOST_CHECK_THROW( MathFormula::of_one_variable( formula ), MathFormula::Error );

  // Nesting that is reasonable is fine, but it is limited, as is the length
  const size_t deep = 60000;
  BOOST_CHECK_EQUAL( MathFormula( repeated("(",45) + "7" + repeated(")",45), {} ).eval( nullptr ), 7.0 );
  check_error( repeated("(",deep) + "7" + repeated(")",deep), 64*1024, "too long" );
  check_error( repeated("(",deep), 50, "nested too deeply" );
  check_error( repeated("sin(",10000), 200, "nested too deeply" );
  check_error( repeated("2^",10000) + "2", 99, "nested too deeply" );
  check_error( repeated("1?",10000), 100, "nested too deeply" );
  check_error( string(64*1024 + 1,'1'), 64*1024, "too long" );

  // What isnt nested, can be as long as is allowed
  check( repeated("-",deep) + "1", 1.0 );
  check( "0" + repeated("+1",20000), 20000.0 );
  check( "sum(0" + repeated(",1",20000) + ")", 20000.0 );
  check( repeated("x<0?1:",10000) + "2", 2.0 );
  check( "1" + repeated("&&1",20000), 1.0 );
  check( "3" + repeated("!",100), numeric_limits<double>::infinity() );
}//BOOST_AUTO_TEST_CASE( HostileFormulas )


BOOST_AUTO_TEST_CASE( SuppliedNames )
{
  typedef MathFormula::ArgType ArgType;
  typedef vector<MathFormula::Argument> Arguments;

  MathFormula::Syntax syntax;
  syntax.variables = { "rate", "Rate" };
  syntax.constants["_sqrt2"] = 1.5;
  syntax.string_constants["bg"] = "background";
  int num_calls = 0;
  syntax.functions["none"] = { {}, [&num_calls]( const Arguments & ) -> double { return ++num_calls; } };
  syntax.functions["length"] = { {ArgType::Text}, []( const Arguments &args ) -> double {
    return static_cast<double>( std::get<string>(args.at(0)).size() );
  } };
  syntax.functions["mixed"] = { {ArgType::Number, ArgType::Text, ArgType::Number}, []( const Arguments &args ) -> double {
    return 100.0*std::get<double>(args.at(0)) + 10.0*std::get<string>(args.at(1)).size() + std::get<double>(args.at(2));
  } };
  syntax.functions["fails"] = { {ArgType::Number}, []( const Arguments & ) -> double {
    throw runtime_error( "no spectrum" );
  } };

  const double values[2] = { 5.0, 7.0 };
  const auto value = [&]( const string &formula ) -> double { return MathFormula( formula, syntax ).eval( values ); };

  BOOST_CHECK_EQUAL( value( "rate + 10*Rate" ), 75.0 );
  BOOST_CHECK_EQUAL( value( "2*_sqrt2" ), 3.0 );
  BOOST_CHECK_EQUAL( value( "length(\"a b, (c)\")" ), 8.0 );
  BOOST_CHECK_EQUAL( value( "length( bg )*2" ), 20.0 );
  BOOST_CHECK_EQUAL( value( "length(\"\")" ), 0.0 );
  BOOST_CHECK_EQUAL( value( "mixed( 1 + 1, \"abc\", rate )" ), 235.0 );
  BOOST_CHECK_EQUAL( value( "mixed( mixed(0,bg,0), bg, min(3,rate) ) - 1" ), 10102.0 );

  // Called once each time it is evaluated, and only if needed
  BOOST_CHECK_EQUAL( value( "none()" ), 1.0 );
  const MathFormula twice( "none() + none()", syntax );
  BOOST_CHECK_EQUAL( num_calls, 1 );
  BOOST_CHECK_EQUAL( twice.eval( values ), 5.0 );
  BOOST_CHECK_EQUAL( twice.eval( values ), 9.0 );
  BOOST_CHECK_EQUAL( value( "rate > 1 ? 3 : none()" ), 3.0 );
  BOOST_CHECK_EQUAL( value( "rate > 9 && none()" ), 0.0 );
  BOOST_CHECK_EQUAL( value( "rate > 1 || none()" ), 1.0 );
  BOOST_CHECK_EQUAL( num_calls, 5 );
  BOOST_CHECK_THROW( value( "1 + fails(2)" ), std::runtime_error );
  BOOST_CHECK_EQUAL( value( "rate > 1 ? 3 : fails(2)" ), 3.0 );

  check_error( "length()", 0, "length() takes 1 argument", syntax );
  check_error( "length(bg,bg)", 0, "length() takes 1 argument", syntax );
  check_error( "none(3)", 0, "none() takes no arguments", syntax );
  check_error( "1 + mixed(1,bg)", 4, "mixed() takes 3 arguments", syntax );
  check_error( "length(3)", 7, "Argument 1 of length() must be text", syntax );
  check_error( "mixed(1,2,3)", 8, "Argument 2 of mixed() must be text", syntax );
  check_error( "mixed(1,bg + 1,3)", 11, "Expected ',' before '+'", syntax );
  check_error( "mixed(\"1\",bg,3)", 6, "is text, but a number is needed", syntax );
  check_error( "1 + bg", 4, "'bg' is text, but a number is needed", syntax );
  check_error( "length(bg", 9, "Expected ')'", syntax );
  check_error( "length", 0, "needs its arguments in parentheses", syntax );

  for( const char * const name : { "pi", "e", "true", "sin", "max", "and", "or", "_sqrt2", "bg", "length" } )
    BOOST_CHECK_MESSAGE( syntax.is_reserved( name ), name );
  for( const char * const name : { "E", "x", "k", "i", "rate", "Sin", "mod", "div" } )
    BOOST_CHECK_MESSAGE( !syntax.is_reserved( name ), name );
  syntax.integer_operators = true;
  BOOST_CHECK( syntax.is_reserved("mod") && syntax.is_reserved("div") );
}//BOOST_AUTO_TEST_CASE( SuppliedNames )


BOOST_AUTO_TEST_CASE( OneVariable )
{
  const double x = 661.7;
  const auto check_variable = [x]( const string &formula, const string &expected_name, const double expected ){
    string name;
    double value = -999.0;
    BOOST_CHECK_NO_THROW( value = MathFormula::of_one_variable( formula, &name )( x ) );
    BOOST_CHECK_MESSAGE( name == expected_name, "Variable of '" << formula << "' is " << name );
    check_value( formula, value, expected );
  };//check_variable

  check_variable( "x", "x", x );
  check_variable( "2*X", "x", 2*x );
  check_variable( "energy/2", "energy", 0.5*x );
  check_variable( "Energy + energy + ENERGY", "Energy", 3*x );
  check_variable( "1e-3 + 1e-4*Energy", "Energy", 1e-3 + 1e-4*x );
  check_variable( "0.2*EXP(-keV/500)", "keV", 0.2*exp(-x/500) );
  check_variable( "PI*Log10(en_1)", "en_1", ns_pi*log10(x) );
  check_variable( "x > 100 AND x < 1000 Or false", "x", 1.0 );
  check_variable( "k + 1", "k", x + 1 );
  check_variable( "0.25", "x", 0.25 );
  check_variable( "pi", "x", ns_pi );

  // `E` or `e`, when there is no other variable, is the variable...
  check_variable( "exp(-1 - 0.1*log(E))", "E", exp(-1 - 0.1*log(x)) );
  check_variable( "exp(-1 - 0.1*log(e))", "e", exp(-1 - 0.1*log(x)) );
  check_variable( "1E-3*E + 1e-3", "E", 1e-3*x + 1e-3 );

  // ...but otherwise both are Eulers number
  check_variable( "e^(-x/1000)", "x", exp(-x/1000) );
  check_variable( "E^(-x/1000)", "x", exp(-x/1000) );
  check_variable( "e^(-energy/1000)", "energy", exp(-x/1000) );
  check_variable( "e^(-E/1000)", "E", exp(-x/1000) );

  // Two variables; `x` is what is most likely to be the energy
  const auto check_unknown = []( const string &formula, const size_t position ){
    try
    {
      MathFormula::of_one_variable( formula );
      BOOST_ERROR( "'" << formula << "' was accepted" );
    }catch( const MathFormula::Error &e )
    {
      BOOST_CHECK( SpecUtils::contains( e.what(), "Unknown name" ) );
      BOOST_CHECK_EQUAL( e.position, position );
    }
  };//check_unknown
  check_unknown( "x + y", 4 );
  check_unknown( "y + x", 0 );
  check_unknown( "a + b", 4 );
}//BOOST_AUTO_TEST_CASE( OneVariable )


BOOST_AUTO_TEST_CASE( Threads )
{
  const MathFormula shared = MathFormula::of_one_variable( "exp(-0.5 - 0.1*log(x) - 0.05*log(x)^2) + (x > 100 ? 0.1 : 0.2)" );
  atomic<int> num_wrong{ 0 };

  vector<thread> threads;
  for( int t = 0; t < 4; ++t )
  {
    threads.emplace_back( [&shared,&num_wrong,t](){
      for( int i = 1; i < 20000; ++i )
      {
        const double x = i + 0.1*t, l = log(x);
        const double expected = exp( -0.5 - 0.1*l - 0.05*l*l ) + ((x > 100) ? 0.1 : 0.2);
        if( fabs(shared(x) - expected) > 1.0E-14 )
          ++num_wrong;
        if( (i % 100) == 0 )  //and make them at the same time
        {
          const string offset = to_string( i );
          if( MathFormula::of_one_variable( "x + " + offset )( x ) != (x + i) )
            ++num_wrong;
        }
      }//for( int i = 1; i < 20000; ++i )
    } );
  }//for( int t = 0; t < 4; ++t )

  for( thread &t : threads )
    t.join();

  BOOST_CHECK_EQUAL( num_wrong.load(), 0 );
}//BOOST_AUTO_TEST_CASE( Threads )

BOOST_AUTO_TEST_SUITE_END() //Library


BOOST_AUTO_TEST_SUITE( DetectorFormulas )

namespace
{
  shared_ptr<DetectorPeakResponse> make_drf( const string &formula, const float energy_units = PhysicalUnits::keV )
  {
    auto drf = make_shared<DetectorPeakResponse>( "Test", "From a formula" );
    drf->setIntrinsicEfficiencyFormula( formula, 5.0f*PhysicalUnits::cm, energy_units, 0.0f, 0.0f,
                                        DetectorPeakResponse::EffGeometryType::FarFieldIntrinsic );
    return drf;
  }//make_drf(...)


  shared_ptr<DetectorPeakResponse> xml_round_trip( const DetectorPeakResponse &drf )
  {
    rapidxml::xml_document<char> doc;
    rapidxml::xml_node<char> * const root = doc.allocate_node( rapidxml::node_element, "root" );
    doc.append_node( root );
    drf.toXml( root, &doc );
    auto answer = make_shared<DetectorPeakResponse>();
    answer->fromXml( root->first_node( "DetectorPeakResponse" ) );
    return answer;
  }//xml_round_trip(...)


  shared_ptr<DetectorPeakResponse> url_round_trip( const DetectorPeakResponse &drf )
  {
    auto answer = make_shared<DetectorPeakResponse>();
    answer->fromAppUrl( drf.toAppUrl() );
    return answer;
  }//url_round_trip(...)


  string error_message( const string &formula )
  {
    try
    {
      make_drf( formula );
    }catch( const std::exception &e )
    {
      return e.what();
    }
    BOOST_ERROR( "'" << formula << "' was accepted" );
    return "";
  }//error_message(...)
}//namespace


/** The formulas in the help, hints, and tool descriptions, and others, set, evaluated, saved, and restored. */
BOOST_AUTO_TEST_CASE( SetEvaluateAndRoundTrip )
{
  struct TestCase{ string formula; function<double(double)> expected; };
  const TestCase test_cases[] = {
    // detector_edit_help.xml
    { "0.5*(x<50||x>100) + 0.75*(x>=50&&x<=100)", []( double x ){ return ((x >= 50) && (x <= 100)) ? 0.75 : 0.5; } },
    { "exp(-343.63 + 269.10*log(x) -83.80*ln(x)^2 + 13.00*pow(log(x),3) -1.01*log(x)^4)", []( double x ){
      const double l = log(x);
      return exp( -343.63 + 269.10*l - 83.80*l*l + 13.00*l*l*l - 1.01*l*l*l*l ); } },
    { "exp( -9.811E+00 + -7.99E-01*log(x) + 4.618E-02*log(x)^2 + 2.81E-03*log(x)^3 + -1.9432E-02*log(x)^4 )", []( double x ){
      const double l = log(x);
      return exp( -9.811 - 0.799*l + 0.04618*l*l + 0.00281*l*l*l - 0.019432*l*l*l*l ); } },
    // DrfSelect.xml and DrfModifyWidget.xml
    { "exp(-9.8 - 8.1*log(x) + 0.0462*log(x)^2)", []( double x ){ return exp( -9.8 - 8.1*log(x) + 0.0462*pow(log(x),2) ); } },
    { "exp(-9.8 - 8.1*log(x) + 4.62E-02*log(x)^2)", []( double x ){ return exp( -9.8 - 8.1*log(x) + 0.0462*pow(log(x),2) ); } },
    // llm_tools_config.xml
    { "exp(-343.6 + 269.1*log(x) + -83.8*log(x)^2 + 13.0*log(x)^3 + -1.007*log(x)^4 + 0.0312*log(x)^5)", []( double x ){
      const double l = log(x);
      return exp( -343.6 + 269.1*l - 83.8*l*l + 13.0*pow(l,3) - 1.007*pow(l,4) + 0.0312*pow(l,5) ); } },

    { "0.3*exp(-0.001*Energy)", []( double x ){ return 0.3*exp(-0.001*x); } },
    { "0.3*EXP(-0.001*KEV)", []( double x ){ return 0.3*exp(-0.001*x); } },
    { "exp(-1 - 0.1*log(E))", []( double x ){ return exp(-1 - 0.1*log(x)); } },
    { "0.5*exp(-E/1000)", []( double x ){ return 0.5*exp(-x/1000); } },
    { "exp(-1 - 0.1*log(e))", []( double x ){ return exp(-1 - 0.1*log(x)); } },
    { "0.5*e^(-x/1000)", []( double x ){ return 0.5*exp(-x/1000); } },
    { "0.5*x**-0.5", []( double x ){ return 0.5/sqrt(x); } },
    { "x < 100 ? 0.001*x : x < 500 ? 0.1 : 50/x", []( double x ){ return (x < 100) ? 0.001*x : ((x < 500) ? 0.1 : 50/x); } },
    { "exp(-0.5\n\t- 0.1*log(x))", []( double x ){ return exp(-0.5 - 0.1*log(x)); } },
    { "0.25", []( double ){ return 0.25; } },
    { "0.1*log(100)*x^0", []( double ){ return 0.460517018598809; } },
    { "0.1*ln(100)*x^0", []( double ){ return 0.460517018598809; } },
    { "0.1*log10(100)*x^0", []( double ){ return 0.2; } },
    { "0.1*abs(sin(x)) + 0.1*sqrt(cos(x)^2) + 0.01*(tan(x) > 0) + 0.01*asin(1/x) + 0.01*acos(1/x) + 0.01*atan(x)"
      " + 0.01*atan2(x,2) + 0.1/cosh(x/500) + 0.1*tanh(x/500) + 0.001*sinh(x/3000) + 0.01*log10(x)"
      " + 0.01*min(x,300)/300 + 0.01*max(x,300)/3000", []( double x ){
      return 0.1*fabs(sin(x)) + 0.1*fabs(cos(x)) + ((tan(x) > 0) ? 0.01 : 0.0) + 0.01*asin(1/x) + 0.01*acos(1/x)
             + 0.01*atan(x) + 0.01*atan2(x,2) + 0.1/cosh(x/500) + 0.1*tanh(x/500) + 0.001*sinh(x/3000)
             + 0.01*log10(x) + 0.01*std::min(x,300.0)/300 + 0.01*std::max(x,300.0)/3000; } },
  };//test_cases

  for( const TestCase &test : test_cases )
  {
    BOOST_TEST_CONTEXT( test.formula )
    {
      for( const float units : { static_cast<float>(PhysicalUnits::keV), static_cast<float>(PhysicalUnits::MeV) } )
      {
        shared_ptr<DetectorPeakResponse> drf, from_xml, from_url;
        BOOST_REQUIRE_NO_THROW( drf = make_drf( test.formula, units ) );
        BOOST_REQUIRE_NO_THROW( from_xml = xml_round_trip( *drf ) );
        BOOST_REQUIRE_NO_THROW( from_url = url_round_trip( *drf ) );
        BOOST_REQUIRE( from_xml->efficiencyCurve() && from_url->efficiencyCurve() );
        BOOST_CHECK_EQUAL( drf->efficiencyCurve()->formula(), test.formula );
        BOOST_CHECK_EQUAL( from_xml->efficiencyCurve()->formula(), test.formula );
        BOOST_CHECK_EQUAL( from_url->efficiencyCurve()->formula(), test.formula );

        for( const float energy : { 20.0f, 50.0f, 59.54f, 99.9f, 122.06f, 661.657f, 2614.5f } )
        {
          const float x = energy / units;
          const double exact = test.expected( x );
          const double expected = std::isnan(exact) ? 0.0 : exact;  //e.g., asin(1/x), for an energy below 1
          const float value = drf->farFieldIntrinsicEfficiency( energy );
          BOOST_CHECK_MESSAGE( fabs(value - expected) <= (1.0E-5*fabs(expected) + 1.0E-37),  //1E-37: for a float
                               "Efficiency at " << energy << " keV is " << value << ", not " << expected );
          BOOST_CHECK_EQUAL( from_xml->farFieldIntrinsicEfficiency( energy ), value );
          BOOST_CHECK_EQUAL( from_url->farFieldIntrinsicEfficiency( energy ), value );
        }//for( loop over energies )
      }//for( keV and MeV )
    }//BOOST_TEST_CONTEXT
  }//for( const TestCase &test : test_cases )

  // The values in the comments of DetectorPeakResponse.h
  const shared_ptr<DetectorPeakResponse> drf = make_drf( "exp(-343.6330974237 + 269.1023287277*log(x)"
    "+ -83.8077567526*log(x)^2  + 12.9980559362*log(x)^3+ -1.0068649823*log(x)^4 + 0.0311640084*log(x)^5)" );
  BOOST_CHECK_CLOSE_FRACTION( drf->farFieldIntrinsicEfficiency(121.78f), 0.625191, 2.0E-5 );
  BOOST_CHECK_CLOSE_FRACTION( drf->farFieldIntrinsicEfficiency(411.02f), 0.333307, 2.0E-5 );
  BOOST_CHECK_CLOSE_FRACTION( drf->farFieldIntrinsicEfficiency(500.0f), 0.285503, 2.0E-5 );
  BOOST_CHECK_CLOSE_FRACTION( drf->farFieldIntrinsicEfficiency(700.0f), 0.219004, 2.0E-5 );
  BOOST_CHECK_CLOSE_FRACTION( drf->farFieldIntrinsicEfficiency(800.0f), 0.197117, 2.0E-5 );

  // An empty formula is an efficiency of one
  BOOST_CHECK_EQUAL( DetectorPeakResponse::makeEfficiencyFunctionFromFormula( "" )( 661.7f ), 1.0f );
}//BOOST_AUTO_TEST_CASE( SetEvaluateAndRoundTrip )


/** Where a formula has no real value, the efficiency is zero, rather than a NaN that would spread. */
BOOST_AUTO_TEST_CASE( UndefinedEfficiencyIsZero )
{
  for( const string formula : { "0.1*log(x - 100)", "0.01*sqrt(x - 100)", "0.01*(x - 100)^0.3", "min(1, 0.1*log(x - 100))" } )
  {
    BOOST_TEST_CONTEXT( formula )
    {
      const shared_ptr<DetectorPeakResponse> drf = make_drf( formula );
      BOOST_CHECK_EQUAL( drf->farFieldIntrinsicEfficiency( 60.0f ), 0.0f );
      BOOST_CHECK_EQUAL( drf->efficiency( 60.0f, 1.0*PhysicalUnits::m ), 0.0 );
      BOOST_CHECK_EQUAL( drf->intrinsicEfficiencyEval( 60.0f ).value, 0.0 );
      BOOST_CHECK_EQUAL( drf->farFieldIntrinsicEfficiencyFcn()( 60.0f ), 0.0f );
      BOOST_CHECK_GT( drf->farFieldIntrinsicEfficiency( 661.7f ), 0.0f );
    }//BOOST_TEST_CONTEXT
  }//for( loop over formulas )
}//BOOST_AUTO_TEST_CASE( UndefinedEfficiencyIsZero )


/** The error message is HTML, with the character the problem is at marked, and the users text escaped. */
BOOST_AUTO_TEST_CASE( ErrorMessages )
{
  const string msg = error_message( "exp(-1 + * x)" );
  BOOST_CHECK_MESSAGE( SpecUtils::contains( msg, "<span style=\"font-weight:bold;\">Expected a value before '*': </span>" ), msg );
  BOOST_CHECK_MESSAGE( SpecUtils::contains( msg, ">exp(-1 + <span class=\"ErrorTxt\" style=\"text-decoration:underline\">*</span>"
                                                 "<span class=\"SecondaryTxt\"> x)</span></span>" ), msg );

  // What the user typed can not add markup
  const string script = error_message( "x + <img src=1 onerror=\"alert(1)\">" );
  BOOST_CHECK_MESSAGE( !SpecUtils::contains( script, "<img" ), script );
  BOOST_CHECK_MESSAGE( SpecUtils::contains( script, "&lt;" ), script );
  const string ampersand = error_message( "x &amp; <b>2</b>" );
  BOOST_CHECK_MESSAGE( !SpecUtils::contains( ampersand, "<b>" ), ampersand );
  BOOST_CHECK_MESSAGE( SpecUtils::contains( ampersand, "&amp;" ), ampersand );

  // Only what is around the problem is shown, and characters of more than a byte are kept whole
  const string long_msg = error_message( "exp(-1 - 0.1*log(x)) + 12345*foo*x + exp(-1 - 0.1*log(x)) + 1" );
  BOOST_CHECK_MESSAGE( !SpecUtils::contains( long_msg, "exp(-1" ), long_msg );
  BOOST_CHECK_MESSAGE( SpecUtils::contains( long_msg, "+ 12345*<span class=\"ErrorTxt\"" ), long_msg );
  const string minus = "\xE2\x88\x92";
  const string unicode_msg = error_message( "0.1*log(x) " + minus + " " + repeated(minus,20) );
  BOOST_CHECK_MESSAGE( SpecUtils::contains( unicode_msg, ("underline\">" + minus + "</span>").c_str() ), unicode_msg );
  size_t num_bytes = 0;
  for( const char c : unicode_msg )
    num_bytes += (static_cast<unsigned char>(c) >= 0x80) ? 1 : 0;
  BOOST_CHECK_EQUAL( num_bytes % 3, 0 );

  // At the end
  BOOST_CHECK( SpecUtils::contains( error_message( "exp(x" ), "Expected ')'" ) );

  for( const string formula : { "not a (valid formula", "x y", "log(x) + y", "eye(65536,65537)", "x[0]+(x=1)", "x = 1", "x % 2",
                                "2.5M*x", "2.5k*x", "{0.5*exp(-x/500)}", "0.5 x \xC3\x97(x)" } )
    BOOST_CHECK( !error_message( formula ).empty() );

  // A bad formula in a URL or XML is refused, rather than used
  const string url = make_drf( "0.3*exp(-0.001*x)" )->toAppUrl();
  string bad_url = url;
  SpecUtils::ireplace_all( bad_url, "exp", "eye" );
  BOOST_REQUIRE( bad_url != url );
  DetectorPeakResponse from_url;
  BOOST_CHECK_THROW( from_url.fromAppUrl( bad_url ), std::exception );
}//BOOST_AUTO_TEST_CASE( ErrorMessages )

BOOST_AUTO_TEST_SUITE_END() //DetectorFormulas
