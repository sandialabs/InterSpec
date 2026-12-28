#ifndef MathFormula_h
#define MathFormula_h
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

#include <map>
#include <string>
#include <vector>
#include <cstdint>
#include <variant>
#include <stdexcept>
#include <functional>

/** A math formula the user typed, or that came from a file: checked and compiled once, then evaluated as
 often as needed.  Used for detector efficiency formulas, and for the Math/Command Terminal.

 Everything is a double; comparisons and logic give 0.0 or 1.0, and any value but zero counts as true.
 Text exists only as an argument to functions the caller supplies.  There is no assignment, no arrays, and
 nothing a formula can allocate, so evaluating one touches nothing but its own (pre-sized) stack of values.

 Precedence, loosest first:
   a ? b : c              (right associative)
   || or
   && and
   == !=
   < <= > >=
   + -
   * /                    (and, if Syntax::integer_operators, % mod // div)
   + -                    (signs)
   ^ **                   (right associative)
   !                      (factorial)
 So `-x^2` is -(x^2), `2^3^2` is 2^9, and `2^-1` is 0.5.

 Functions: abs acos acosh asin asinh atan atan2 atanh cbrt cos cosh exp fmod hypot ln log log10 log2 max min
 pow remainder sin sinh sqrt sum tan tanh; `log` is the natural log, and min, max, and sum take any number of
 arguments.  Constants: pi, e, true, and false.

 What has no real value (the log or square root of a negative number, 0/0, 2.5!) is NaN, and min and max of a
 NaN are NaN.  But zero times anything is zero, so that terms can be switched on and off by a comparison:
 `(x > 100)*log(x - 100)` is zero below 100.
 */
class MathFormula
{
public:
  /** What is wrong with a formula, and which byte of its text the problem is at (the length, if at its end). */
  struct Error : public std::runtime_error
  {
    Error( const std::string &msg, const size_t pos ) : std::runtime_error( msg ), position( pos ) {}
    size_t position;
  };//struct Error

  enum class ArgType{ Number, Text };
  typedef std::variant<double,std::string> Argument;

  /** A function the caller supplies.  When `eval` is called, the arguments are of the number and types stated. */
  struct Function
  {
    std::vector<ArgType> args;
    std::function<double(const std::vector<Argument> &)> eval;
  };//struct Function

  /** What a formula may use, on top of what is built in.  Upper and lower case differ. */
  struct Syntax
  {
    std::vector<std::string> variables;     //#eval is given their values, in this order
    std::map<std::string,double> constants;
    std::map<std::string,std::string> string_constants;  //names that can be used in place of quoted text
    std::map<std::string,Function> functions;
    bool integer_operators = false;         //allow % and mod, and // and div

    /** True if `name` already means something, so can not be the name of a variable. */
    bool is_reserved( const std::string &name ) const;
  };//struct Syntax

  /** Throws #Error if the text is not a complete and valid formula. */
  MathFormula( const std::string &text, const Syntax &syntax );

  /** For a formula of one variable, whose name the user chose (x, E, energy, ...).  Ignores case.

   The variable is `x` if the formula uses it, and otherwise the one name that is not known.  If there is none,
   but the formula uses `E` or `e`, then that is taken to be the variable, `E` if it uses both.  So
   `exp(-1 - 0.1*log(E))` is a function of `E`, while in `e^(-x/1000)`, and `e^(-E/1000)`, the `e` is Euler's
   number.

   Throws #Error if the text is not a complete and valid formula of at most one variable.
   */
  static MathFormula of_one_variable( const std::string &text, std::string *variable_name = nullptr );

  /** Evaluates the formula; can be called from multiple threads at once.

   Only the integer operators (division by zero, or not a whole number), and the functions the caller supplied,
   can throw; the integer operators throw std::runtime_error.
   */
  double eval( const double *variables ) const;
  double operator()( const double x ) const { return eval( &x ); }

private:
  enum class Op : std::uint8_t
  {
    Constant, Variable, Negate, Add, Subtract, Multiply, Divide, Power, IntDivide, Modulus,
    Less, LessEq, Greater, GreaterEq, Equal, NotEqual, ToBool,
    Jump, JumpIfFalse, AndJump, OrJump,    //the last two leave the value on the stack if they jump, else pop it
    Call1, Call2, Min, Max, Sum, CallSupplied
  };//enum class Op

  struct Step
  {
    Op op;
    std::uint32_t index;       //variable, jump target, number of arguments, or index into m_calls
    union{ double value; double (*fcn1)(double); double (*fcn2)(double,double); };
  };//struct Step

  struct SuppliedCall
  {
    Function function;
    std::vector<Argument> arguments; //numbers are filled in from the stack
  };//struct SuppliedCall

  class Parser;

  MathFormula() = default;

  std::vector<Step> m_steps;
  std::vector<SuppliedCall> m_calls;
  size_t m_stack_size = 0;
};//class MathFormula

#endif //MathFormula_h
