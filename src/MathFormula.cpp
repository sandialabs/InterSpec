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

#include <array>
#include <cmath>
#include <limits>
#include <locale>
#include <string>
#include <vector>
#include <cassert>
#include <cstdint>
#include <cstdlib>
#include <sstream>
#include <utility>
#include <algorithm>

#include "InterSpec/MathFormula.h"

using namespace std;

namespace
{
  // Limits that no sensible formula reaches; they bound memory, time, and recursion for hostile ones.  At this
  //  nesting the parser uses less than 80 kB of stack; some threads (e.g., with musl) have only 128 kB.
  const size_t ns_max_length = 64*1024;
  const size_t ns_max_nesting = 50;

  double factorial( const double x )
  {
    if( !(x >= 0.0) || (x != std::floor(x)) )
      return std::numeric_limits<double>::quiet_NaN();

    double answer = 1.0;
    for( double i = 2.0; (i <= x) && std::isfinite(answer); i += 1.0 )
      answer *= i;
    return answer;
  }//double factorial( const double x )


  struct Builtin1{ const char *name; double (*fcn)(double); };
  const Builtin1 ns_builtin1[] = {
    {"exp",[](double x){ return std::exp(x); }}, {"log",[](double x){ return std::log(x); }},
    {"ln",[](double x){ return std::log(x); }}, {"log10",[](double x){ return std::log10(x); }},
    {"log2",[](double x){ return std::log2(x); }}, {"sqrt",[](double x){ return std::sqrt(x); }},
    {"cbrt",[](double x){ return std::cbrt(x); }}, {"abs",[](double x){ return std::fabs(x); }},
    {"sin",[](double x){ return std::sin(x); }}, {"cos",[](double x){ return std::cos(x); }},
    {"tan",[](double x){ return std::tan(x); }}, {"asin",[](double x){ return std::asin(x); }},
    {"acos",[](double x){ return std::acos(x); }}, {"atan",[](double x){ return std::atan(x); }},
    {"sinh",[](double x){ return std::sinh(x); }}, {"cosh",[](double x){ return std::cosh(x); }},
    {"tanh",[](double x){ return std::tanh(x); }}, {"asinh",[](double x){ return std::asinh(x); }},
    {"acosh",[](double x){ return std::acosh(x); }}, {"atanh",[](double x){ return std::atanh(x); }}
  };//ns_builtin1

  struct Builtin2{ const char *name; double (*fcn)(double,double); };
  const Builtin2 ns_builtin2[] = {
    {"pow",[](double x, double y){ return std::pow(x,y); }},
    {"atan2",[](double x, double y){ return std::atan2(x,y); }},
    {"hypot",[](double x, double y){ return std::hypot(x,y); }},
    {"fmod",[](double x, double y){ return std::fmod(x,y); }},
    {"remainder",[](double x, double y){ return std::remainder(x,y); }}
  };//ns_builtin2

  struct BuiltinConstant{ const char *name; double value; };
  const BuiltinConstant ns_builtin_constants[] = {
    {"pi",3.141592653589793238462643}, {"e",2.718281828459045235360287}, {"true",1.0}, {"false",0.0}
  };//ns_builtin_constants


  bool is_builtin_function( const string &name )
  {
    for( const Builtin1 &b : ns_builtin1 )
    {
      if( name == b.name )
        return true;
    }

    for( const Builtin2 &b : ns_builtin2 )
    {
      if( name == b.name )
        return true;
    }

    return (name == "min") || (name == "max") || (name == "sum");
  }//bool is_builtin_function( const string &name )


  const BuiltinConstant *builtin_constant( const string &name )
  {
    for( const BuiltinConstant &c : ns_builtin_constants )
    {
      if( name == c.name )
        return &c;
    }

    return nullptr;
  }//const BuiltinConstant *builtin_constant( const string &name )


  // Not the <cctype> versions, which depend on the locale, and are undefined for negative chars.
  bool is_digit( const char c ){ return (c >= '0') && (c <= '9'); }
  bool is_name_start( const char c ){ return ((c >= 'a') && (c <= 'z')) || ((c >= 'A') && (c <= 'Z')) || (c == '_'); }
  bool is_space( const char c ){ return (c == ' ') || (c == '\t') || (c == '\n') || (c == '\r'); }

  string lower( string s )
  {
    for( char &c : s )
      c = ((c >= 'A') && (c <= 'Z')) ? static_cast<char>(c - 'A' + 'a') : c;
    return s;
  }//string lower( string s )


  int64_t to_integer( const double v )
  {
    if( !(std::fabs(v) < 9.0E15) || (v != std::floor(v)) )
      throw runtime_error( "Integer division and modulus need whole numbers" );
    return static_cast<int64_t>( v );
  }//int64_t to_integer( const double v )


  int64_t integer_divisor( const double v )
  {
    const int64_t answer = to_integer( v );
    if( answer == 0 )
      throw runtime_error( "Integer division by zero" );
    return answer;
  }//int64_t integer_divisor( const double v )


  enum class Token{ End, Number, Name, Text, Symbol };
}//namespace


/** Recursive descent, with one function for each level of precedence that needs its own; writes the steps in the
 order they are to be evaluated.
 */
class MathFormula::Parser
{
public:
  Parser( const string &text, const Syntax &syntax, const bool ignore_case, MathFormula &result )
    : m_text( text ), m_syntax( syntax ), m_ignore_case( ignore_case ), m_result( result )
  {
    if( text.size() > ns_max_length )
      throw Error( "Formula is too long", ns_max_length );
  }


  void parse()
  {
    advance();
    parse_expression();
    if( m_token != Token::End )
      fail( "Unexpected '" + m_token_text + "'" );
    assert( m_depth == 1 );
  }//void parse()


  /** The names that are not followed by a parenthesis, in order. */
  vector<string> value_names()
  {
    vector<string> answer;
    for( advance(); m_token != Token::End; )
    {
      const bool is_name = (m_token == Token::Name);
      const string name = m_token_text;
      advance();
      if( is_name && !is_symbol("(") )
        answer.push_back( name );
    }
    return answer;
  }//vector<string> value_names()


  struct BinaryOp{ const char *text; int level; Op op; bool is_integer; };

  static const BinaryOp *find_binary_op( const string &text, const bool allow_integer )
  {
    static const BinaryOp ops[] = {
      {"||",0,Op::OrJump,false}, {"or",0,Op::OrJump,false}, {"&&",1,Op::AndJump,false}, {"and",1,Op::AndJump,false},
      {"==",2,Op::Equal,false}, {"!=",2,Op::NotEqual,false},
      {"<",3,Op::Less,false}, {"<=",3,Op::LessEq,false}, {">",3,Op::Greater,false}, {">=",3,Op::GreaterEq,false},
      {"+",4,Op::Add,false}, {"-",4,Op::Subtract,false}, {"*",5,Op::Multiply,false}, {"/",5,Op::Divide,false},
      {"%",5,Op::Modulus,true}, {"mod",5,Op::Modulus,true}, {"//",5,Op::IntDivide,true}, {"div",5,Op::IntDivide,true}
    };//ops

    for( const BinaryOp &op : ops )
    {
      if( (text == op.text) && (!op.is_integer || allow_integer) )
        return &op;
    }

    return nullptr;
  }//const BinaryOp *find_binary_op(...)

private:
  const string &m_text;
  const Syntax &m_syntax;
  const bool m_ignore_case;
  MathFormula &m_result;

  size_t m_pos = 0;        //where the next token will be looked for
  size_t m_token_pos = 0;  //where the current one started
  Token m_token = Token::End;
  string m_token_text;
  double m_number = 0.0;

  size_t m_nesting = 0;
  size_t m_depth = 0;      //how many values are on the stack at this point


  [[noreturn]] void fail( const string &msg ) const { throw Error( msg, m_token_pos ); }

  bool is_symbol( const char *s ) const { return (m_token == Token::Symbol) && (m_token_text == s); }

  void expect( const char *symbol )
  {
    if( !is_symbol(symbol) )
      fail( string("Expected '") + symbol + "'" + ((m_token == Token::End) ? "" : (" before '" + m_token_text + "'")) );
    advance();
  }//void expect( const char *symbol )


  /** Reads the next token. */
  void advance()
  {
    const size_t len = m_text.size();
    while( (m_pos < len) && is_space(m_text[m_pos]) )
      ++m_pos;

    m_token_pos = m_pos;
    m_token_text.clear();
    m_token = Token::End;
    if( m_pos >= len )
      return;

    const auto at = [this,len]( const size_t i ) -> char { return (i < len) ? m_text[i] : '\0'; };
    const char c = m_text[m_pos];
    size_t end = m_pos + 1;

    if( is_digit(c) || ((c == '.') && is_digit(at(m_pos + 1))) )
    {
      m_token = Token::Number;
      for( end = m_pos; is_digit(at(end)); ++end )
      {
      }
      if( at(end) == '.' )
      {
        for( ++end; is_digit(at(end)); ++end )
        {
        }
      }
      if( (at(end) == 'e') || (at(end) == 'E') )
      {
        const size_t exponent = end + (((at(end + 1) == '+') || (at(end + 1) == '-')) ? 2 : 1);
        if( is_digit(at(exponent)) )
        {
          for( end = exponent; is_digit(at(end)); ++end )
          {
          }
        }
      }//if( may have an exponent )

      // Not SpecUtils::parse_double(...), as the parser it uses may not give the nearest double, and saved
      //  formulas should keep giving the values they always have.
      istringstream strm( m_text.substr(m_pos, end - m_pos) );
      strm.imbue( locale::classic() );
      strm >> m_number;
      if( !strm && (m_number != 0.0) )
        fail( "Number is out of range" );
    }else if( is_name_start(c) )
    {
      m_token = Token::Name;
      while( is_name_start(at(end)) || is_digit(at(end)) )
        ++end;
    }else if( c == '"' )
    {
      const size_t close = m_text.find( '"', m_pos + 1 );
      if( close == string::npos )
        fail( "Missing closing quote" );
      m_token = Token::Text;
      m_token_text = m_text.substr( m_pos + 1, close - m_pos - 1 );
      m_pos = close + 1;
      return;
    }else
    {
      m_token = Token::Symbol;
      for( const char * const two : {"<=", ">=", "==", "!=", "&&", "||", "//", "**"} )
      {
        if( m_text.compare(m_pos, 2, two) == 0 )
          end = m_pos + 2;
      }

      if( static_cast<unsigned char>(c) >= 0x80 )  //keep a UTF-8 character in one piece, for the error message
      {
        while( (static_cast<unsigned char>(at(end)) & 0xC0) == 0x80 )
          ++end;
      }
    }//if( number ) / else if( name ) / else if( text ) / else

    m_token_text = m_text.substr( m_pos, end - m_pos );
    m_pos = end;
  }//void advance()


  /** Adds a step; `depth_change` is how many values it adds to, or takes from, the stack. */
  Step &emit( const Op op, const int depth_change, const size_t index = 0 )
  {
    Step step;
    step.op = op;
    step.index = static_cast<uint32_t>( index );
    step.value = 0.0;
    m_result.m_steps.push_back( step );
    m_depth += depth_change;
    m_result.m_stack_size = std::max( m_result.m_stack_size, m_depth );
    return m_result.m_steps.back();
  }//Step &emit(...)


  void emit_constant( const double value ){ emit( Op::Constant, 1 ).value = value; }

  /** Adds a jump whose target is set later, by #land_here, and returns which step it is. */
  size_t emit_jump( const Op op )
  {
    emit( op, -1 );
    return m_result.m_steps.size() - 1;
  }

  void land_here( const size_t jump )
  {
    m_result.m_steps[jump].index = static_cast<uint32_t>( m_result.m_steps.size() );
  }


  struct Nest
  {
    explicit Nest( Parser &p ) : parser( p )
    {
      if( ++parser.m_nesting > ns_max_nesting )
        parser.fail( "Formula is nested too deeply" );
    }
    ~Nest(){ --parser.m_nesting; }
    Parser &parser;
  };//struct Nest


  /** A loop, rather than recursion, over the else branches, so `a ? b : c ? d : ...` can have many cases. */
  void parse_expression()
  {
    const Nest nest( *this );

    vector<size_t> to_end;
    for( parse_binary(0); is_symbol("?"); parse_binary(0) )
    {
      advance();
      const size_t to_else = emit_jump( Op::JumpIfFalse );
      parse_expression();
      to_end.push_back( emit_jump(Op::Jump) );  //only one of the two branches leaves a value
      expect( ":" );
      land_here( to_else );
    }

    for( const size_t jump : to_end )
      land_here( jump );
  }//void parse_expression()


  const BinaryOp *binary_op() const
  {
    if( (m_token != Token::Symbol) && (m_token != Token::Name) )
      return nullptr;
    return find_binary_op( m_ignore_case ? lower(m_token_text) : m_token_text, m_syntax.integer_operators );
  }//const BinaryOp *binary_op() const


  /** All the left associative operators, of at least the given level. */
  void parse_binary( const int min_level )
  {
    parse_unary();
    for( const BinaryOp *op = binary_op(); op && (op->level >= min_level); op = binary_op() )
    {
      advance();
      const bool is_logic = ((op->op == Op::AndJump) || (op->op == Op::OrJump));
      const size_t jump = is_logic ? emit_jump( op->op ) : size_t(0);
      parse_binary( op->level + 1 );
      if( is_logic )
      {
        land_here( jump );
        emit( Op::ToBool, 0 );
      }else
      {
        emit( op->op, -1 );
      }
    }//for( loop over operators )
  }//void parse_binary( const int min_level )


  void parse_unary()
  {
    bool negate = false;
    for( ; is_symbol("-") || is_symbol("+"); advance() )
      negate = (negate != is_symbol("-"));
    parse_power();
    if( negate )
      emit( Op::Negate, 0 );
  }//void parse_unary()


  void parse_power()
  {
    parse_primary();
    for( ; is_symbol("!"); advance() )
      emit( Op::Call1, 0 ).fcn1 = &factorial;

    if( !is_symbol("^") && !is_symbol("**") )
      return;

    const Nest nest( *this );
    advance();
    parse_unary();  //which comes back here, so it is right associative
    emit( Op::Power, -1 );
  }//void parse_power()


  void parse_primary()
  {
    switch( m_token )
    {
      case Token::Number:
        emit_constant( m_number );
        advance();
        return;

      case Token::Name:
      {
        const string name = m_token_text;
        const size_t name_pos = m_token_pos;
        advance();
        if( is_symbol("(") )
          parse_call( name, name_pos );
        else
          emit_value( name, name_pos );
        return;
      }//case Token::Name:

      case Token::Symbol:
        if( is_symbol("(") )
        {
          advance();
          parse_expression();
          expect( ")" );
          return;
        }
        fail( "Expected a value before '" + m_token_text + "'" );

      case Token::Text:
        fail( "\"" + m_token_text + "\" is text, but a number is needed here" );

      case Token::End:
        fail( m_result.m_steps.empty() ? "Formula is empty" : "Formula ends too early" );
    }//switch( m_token )
  }//void parse_primary()


  void emit_value( const string &name, const size_t name_pos )
  {
    // `E` and `e` stay different even when ignoring case; see #of_one_variable.
    const string known_name = (m_ignore_case && (name != "E")) ? lower(name) : name;

    for( size_t i = 0; i < m_syntax.variables.size(); ++i )
    {
      const string &variable = m_syntax.variables[i];
      if( (name == variable) || (m_ignore_case && (lower(name) != "e") && (lower(name) == lower(variable))) )
      {
        emit( Op::Variable, 1, i );
        return;
      }
    }//for( loop over variables )

    const map<string,double>::const_iterator constant = m_syntax.constants.find( name );
    if( constant != end(m_syntax.constants) )
    {
      emit_constant( constant->second );
      return;
    }

    if( const BuiltinConstant * const builtin = builtin_constant( known_name ) )
    {
      emit_constant( builtin->value );
      return;
    }

    if( is_builtin_function(known_name) || m_syntax.functions.count(name) )
      throw Error( "Function '" + name + "' needs its arguments in parentheses", name_pos );

    if( m_syntax.string_constants.count(name) )
      throw Error( "'" + name + "' is text, but a number is needed here", name_pos );

    throw Error( "Unknown name '" + name + "'", name_pos );
  }//void emit_value(...)


  [[noreturn]] static void wrong_num_args( const string &name, const size_t want, const size_t name_pos )
  {
    throw Error( name + "() takes " + (want ? to_string(want) : string("no")) + " argument" + ((want == 1) ? "" : "s"),
                 name_pos );
  }//void wrong_num_args(...)


  /** The current token is the opening parenthesis. */
  void parse_call( const string &name, const size_t name_pos )
  {
    advance();

    const map<string,Function>::const_iterator supplied = m_syntax.functions.find( name );
    if( supplied != end(m_syntax.functions) )
      parse_supplied_args( name, supplied->second, name_pos );
    else if( is_builtin_function( m_ignore_case ? lower(name) : name ) )
      parse_builtin_args( name, name_pos );
    else
      throw Error( "Unknown function '" + name + "'", name_pos );
  }//void parse_call(...)


  /** Returns the index, into the functions arguments, of the next one that is a number, having read any text ones
   before it - or if there are no more, the number of arguments.
   */
  size_t read_text_args( const string &name, vector<Argument> &args, const Function &function, const size_t name_pos )
  {
    const size_t num_args = function.args.size();
    for( ; args.size() < num_args; advance() )
    {
      if( is_symbol(")") )
        wrong_num_args( name, num_args, name_pos );
      if( !args.empty() )
        expect( "," );
      if( function.args[args.size()] == ArgType::Number )
        break;

      const map<string,string>::const_iterator text = m_syntax.string_constants.find( m_token_text );
      if( m_token == Token::Text )
        args.emplace_back( m_token_text );
      else if( (m_token == Token::Name) && (text != end(m_syntax.string_constants)) )
        args.emplace_back( text->second );
      else
        fail( "Argument " + to_string(args.size() + 1) + " of " + name + "() must be text, in double quotes" );
    }//for( loop over arguments )

    return args.size();
  }//size_t read_text_args(...)


  void parse_supplied_args( const string &name, const Function &function, const size_t name_pos )
  {
    const size_t num_args = function.args.size();
    vector<Argument> args;
    int num_numbers = 0;
    while( read_text_args( name, args, function, name_pos ) < num_args )
    {
      parse_expression();
      args.emplace_back( 0.0 );
      num_numbers += 1;
    }

    if( is_symbol(",") || (!num_args && !is_symbol(")")) )
      wrong_num_args( name, num_args, name_pos );
    expect( ")" );

    m_result.m_calls.push_back( SuppliedCall{ function, std::move(args) } );
    emit( Op::CallSupplied, 1 - num_numbers, m_result.m_calls.size() - 1 );
  }//void parse_supplied_args(...)


  void parse_builtin_args( const string &name, const size_t name_pos )
  {
    size_t num_args = 0;
    if( !is_symbol(")") )
    {
      parse_expression();
      for( num_args = 1; is_symbol(","); ++num_args )
      {
        advance();
        parse_expression();
      }
    }//if( there are arguments )
    expect( ")" );

    emit_builtin_call( m_ignore_case ? lower(name) : name, num_args, name_pos );
  }//void parse_builtin_args(...)


  void emit_builtin_call( const string &name, const size_t num_args, const size_t name_pos )
  {
    for( const Builtin1 &b : ns_builtin1 )
    {
      if( name == b.name )
      {
        if( num_args != 1 )
          wrong_num_args( name, 1, name_pos );
        emit( Op::Call1, 0 ).fcn1 = b.fcn;
        return;
      }
    }//for( const Builtin1 &b : ns_builtin1 )

    for( const Builtin2 &b : ns_builtin2 )
    {
      if( name == b.name )
      {
        if( num_args != 2 )
          wrong_num_args( name, 2, name_pos );
        emit( Op::Call2, -1 ).fcn2 = b.fcn;
        return;
      }
    }//for( const Builtin2 &b : ns_builtin2 )

    if( num_args < 1 )
      throw Error( name + "() needs at least one argument", name_pos );
    const Op op = (name == "min") ? Op::Min : ((name == "max") ? Op::Max : Op::Sum);
    emit( op, 1 - static_cast<int>(num_args), num_args );
  }//void emit_builtin_call(...)
};//class MathFormula::Parser


bool MathFormula::Syntax::is_reserved( const string &name ) const
{
  return is_builtin_function( name ) || builtin_constant( name ) || Parser::find_binary_op( name, integer_operators )
         || constants.count( name ) || string_constants.count( name ) || functions.count( name );
}//bool Syntax::is_reserved( const string &name ) const


MathFormula::MathFormula( const string &text, const Syntax &syntax )
{
  Parser( text, syntax, false, *this ).parse();
}//MathFormula( const string &text, const Syntax &syntax )


MathFormula MathFormula::of_one_variable( const string &text, string *variable_name )
{
  MathFormula answer;
  Syntax syntax;

  string variable;
  bool has_x = false, has_upper_e = false, has_lower_e = false;
  for( const string &name : Parser( text, syntax, true, answer ).value_names() )
  {
    if( lower(name) == "x" )
      has_x = true;
    else if( name == "E" )
      has_upper_e = true;
    else if( name == "e" )
      has_lower_e = true;
    else if( variable.empty() && !syntax.is_reserved( lower(name) ) )
      variable = name;  //if there is a second one, parsing will complain about it
  }//for( loop over names )

  if( has_x )
    variable = "x";
  else if( variable.empty() )
    variable = has_upper_e ? "E" : (has_lower_e ? "e" : "x");
  if( variable_name )
    *variable_name = variable;

  syntax.variables.push_back( variable );
  if( variable != "E" )
    syntax.constants["E"] = builtin_constant( "e" )->value;

  Parser( text, syntax, true, answer ).parse();

  return answer;
}//MathFormula of_one_variable(...)


double MathFormula::eval( const double *variables ) const
{
  array<double,32> small_stack;
  vector<double> large_stack( (m_stack_size > small_stack.size()) ? m_stack_size : size_t(0) );
  double * const stack = large_stack.empty() ? small_stack.data() : large_stack.data();
  size_t depth = 0;  //how many values are on the stack

  const size_t num_steps = m_steps.size();
  for( size_t i = 0; i < num_steps; ++i )
  {
    const Step &s = m_steps[i];

    // The last value on the stack, and for operators that take two, the one before it
    double * const last = depth ? (stack + depth - 1) : nullptr;
    double * const prev = (depth > 1) ? (last - 1) : nullptr;

    switch( s.op )
    {
      case Op::Constant:   stack[depth++] = s.value;                      break;
      case Op::Variable:   stack[depth++] = variables[s.index];           break;
      case Op::Negate:     *last = -(*last);                              break;
      case Op::ToBool:     *last = (*last != 0.0);                        break;
      case Op::Call1:      *last = s.fcn1( *last );                       break;

      case Op::Add:        *prev = *prev + *last;             --depth;    break;
      case Op::Subtract:   *prev = *prev - *last;             --depth;    break;
      case Op::Divide:     *prev = *prev / *last;             --depth;    break;
      case Op::Power:      *prev = std::pow( *prev, *last );  --depth;    break;
      case Op::Less:       *prev = (*prev < *last);           --depth;    break;
      case Op::LessEq:     *prev = (*prev <= *last);          --depth;    break;
      case Op::Greater:    *prev = (*prev > *last);           --depth;    break;
      case Op::GreaterEq:  *prev = (*prev >= *last);          --depth;    break;
      case Op::Equal:      *prev = (*prev == *last);          --depth;    break;
      case Op::NotEqual:   *prev = (*prev != *last);          --depth;    break;
      case Op::Call2:      *prev = s.fcn2( *prev, *last );    --depth;    break;

      case Op::Multiply:  //zero times anything, including NaN, is zero - see the notes in the header
        *prev = ((*prev == 0.0) || (*last == 0.0)) ? 0.0 : (*prev * *last);
        --depth;
        break;

      case Op::IntDivide:
        *prev = static_cast<double>( to_integer(*prev) / integer_divisor(*last) );
        --depth;
        break;

      case Op::Modulus:  //not negative, unless both arguments are
      {
        const int64_t divisor = integer_divisor( *last );
        const int64_t remainder = to_integer( *prev ) % std::abs( divisor );
        *prev = static_cast<double>( ((remainder < 0) && (divisor > 0)) ? (remainder + divisor) : remainder );
        --depth;
        break;
      }//case Op::Modulus:

      case Op::Jump:
        i = s.index - 1;
        break;

      case Op::JumpIfFalse:
        --depth;
        if( *last == 0.0 )
          i = s.index - 1;
        break;

      case Op::AndJump:
        if( *last == 0.0 )
          i = s.index - 1;
        else
          --depth;
        break;

      case Op::OrJump:
        if( *last != 0.0 )
          i = s.index - 1;
        else
          --depth;
        break;

      case Op::Min:
      case Op::Max:
      case Op::Sum:
      {
        depth -= (s.index - 1);
        double &answer = stack[depth - 1];
        for( size_t j = 0; j + 1 < s.index; ++j )
        {
          const double value = stack[depth + j];
          if( s.op == Op::Sum )
            answer += value;
          else if( std::isnan(value) || ((s.op == Op::Min) ? (value < answer) : (value > answer)) )
            answer = value;  //once this is NaN, the comparisons are all false, so it stays NaN
        }
        break;
      }//case Op::Min, Op::Max, Op::Sum

      case Op::CallSupplied:
      {
        const SuppliedCall &call = m_calls[s.index];
        vector<Argument> arguments = call.arguments;
        for( size_t j = arguments.size(); j > 0; --j )
        {
          if( double * const value = std::get_if<double>( &arguments[j-1] ) )
            *value = stack[--depth];
        }
        stack[depth++] = call.function.eval( arguments );
        break;
      }//case Op::CallSupplied:
    }//switch( s.op )
  }//for( loop over steps )

  assert( depth == 1 );
  return stack[0];
}//double eval( const double *variables ) const
