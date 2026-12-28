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

/** The Math/Command Terminal, from the user entering text, to what is displayed.

 Everything that terminal_math_commands_help.xml and terminal_interspec_commands_help.xml document should be here.
 The syntax of expressions is tested in more detail by test_MathFormula.cpp.
 */

#include "InterSpec_config.h"

#include <cmath>
#include <deque>
#include <regex>
#include <set>
#include <sstream>
#include <memory>
#include <string>
#include <vector>
#include <fstream>
#include <iterator>

#include <Wt/WLineEdit.h>
#include <Wt/WMenuItem.h>
#include <Wt/WTextArea.h>
#include <Wt/WApplication.h>
#include <Wt/WContainerWidget.h>
#include <Wt/Test/WTestEnvironment.h>

#ifdef _WIN32
#include "winsock2.h"
#include "Windows.h"
#endif

#define BOOST_TEST_MODULE Terminal_suite
#include <boost/test/included/unit_test.hpp>

#include "SpecUtils/SpecFile.h"
#include "SpecUtils/Filesystem.h"
#include "SpecUtils/StringAlgo.h"
#include "SpecUtils/EnergyCalibration.h"

#include "InterSpec/PeakDef.h"
#include "InterSpec/SpecMeas.h"
#include "InterSpec/InterSpec.h"
#include "InterSpec/PopupDiv.h"
#include "InterSpec/PeakModel.h"
#include "InterSpec/InterSpecApp.h"
#include "InterSpec/PhysicalUnits.h"
#include "InterSpec/TerminalModel.h"
#include "InterSpec/TerminalWidget.h"
#include "InterSpec/ExternalRidResult.h"
#include "InterSpec/ReferenceLineInfo.h"
#include "InterSpec/DecayDataBaseServer.h"
#include "InterSpec/DetectorPeakResponse.h"
#include "InterSpec/ReferencePhotopeakDisplay.h"

using namespace std;

namespace
{
  const double ns_peak_energy = 661.7;

  void set_data_dir()
  {
    static bool s_have_set = false;
    if( s_have_set )
      return;
    s_have_set = true;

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

    if( datadir.empty() )
    {
      for( const char * const d : { "data", "../data", "../../data", "../../../data" } )
      {
        if( SpecUtils::is_file( SpecUtils::append_path(d, "sandia.decay.xml") ) )
        {
          datadir = d;
          break;
        }
      }
    }//if( datadir.empty() )

    BOOST_REQUIRE_MESSAGE( SpecUtils::is_file( SpecUtils::append_path(datadir, "sandia.decay.xml") ),
                           "sandia.decay.xml not in '" << datadir << "'; pass --datadir=" );
    DecayDataBaseServer::setDecayXmlFile( SpecUtils::append_path(datadir, "sandia.decay.xml") );
    InterSpec::setStaticDataDirectory( datadir );
  }//void set_data_dir()


  /** A spectrum with a 661.7 keV peak on a flat continuum of `continuum` counts per 3 keV channel. */
  shared_ptr<SpecMeas> make_spectrum( const float continuum, const float live_time, const float real_time )
  {
    auto cal = make_shared<SpecUtils::EnergyCalibration>();
    cal->set_polynomial( 1024, {0.0f, 3.0f}, {} );

    auto counts = make_shared<vector<float>>( 1024, continuum );
    const double peak_channel = cal->channel_for_energy( ns_peak_energy );
    for( int channel = 0; channel < 1024; ++channel )
    {
      const double x = (channel + 0.5) - peak_channel;
      if( fabs(x) < 20 )
        (*counts)[channel] += static_cast<float>( 1000.0*exp(-0.5*x*x/4.0) );
    }

    auto m = make_shared<SpecUtils::Measurement>();
    m->set_gamma_counts( counts, live_time, real_time );
    m->set_energy_calibration( cal );
    m->set_sample_number( 1 );
    m->set_detector_name( "Aa1" );

    auto meas = make_shared<SpecMeas>();
    meas->add_measurement( m, false );
    meas->cleanup_after_load( SpecUtils::SpecFile::DontChangeOrReorderSamples );
    return meas;
  }//make_spectrum(...)


  shared_ptr<const PeakDef> make_peak()
  {
    auto continuum = make_shared<PeakContinuum>();
    continuum->setType( PeakContinuum::OffsetType::Linear );
    continuum->setRange( ns_peak_energy - 30.0, ns_peak_energy + 30.0 );

    auto peak = make_shared<PeakDef>( ns_peak_energy, 6.0, 5000.0 );
    peak->setContinuum( continuum );
    return peak;
  }//make_peak()


  shared_ptr<DetectorPeakResponse> make_drf()
  {
    auto drf = make_shared<DetectorPeakResponse>( "Test", "For the Terminal" );
    drf->setIntrinsicEfficiencyFormula( "0.4*exp(-0.001*x)", 5.0f*PhysicalUnits::cm, PhysicalUnits::keV, 0.0f, 0.0f,
                                        DetectorPeakResponse::EffGeometryType::FarFieldIntrinsic );
    drf->setFwhmCoefficients( {2.0f, 0.05f}, DetectorPeakResponse::ResolutionFnctForm::kSqrtPolynomial );
    return drf;
  }//make_drf()


  /** A headless InterSpec session, with the Terminal open; in a window, if the tool tabs arent showing. */
  class TerminalFixture
  {
  public:
    std::unique_ptr<Wt::Test::WTestEnvironment> m_env;
    InterSpecApp *m_app = nullptr;
    std::unique_ptr<Wt::WApplication::UpdateLock> m_lock;
    InterSpec *m_interspec = nullptr;
    Wt::WLineEdit *m_edit = nullptr;
    Wt::WTextArea *m_history = nullptr;

    TerminalFixture( const bool show_tool_tabs = true )
    {
      set_data_dir();

      const string app_root = SpecUtils::append_path( InterSpec::staticDataDirectory(), ".." );
      m_env.reset( new Wt::Test::WTestEnvironment( "", "", Wt::EntryPointType::Application ) );
      m_env->setAppRoot( SpecUtils::lexically_normalize_path( app_root ) );
      m_app = new InterSpecApp( *m_env );
      m_lock.reset( new Wt::WApplication::UpdateLock(m_app) );
      m_interspec = m_app->viewer();
      BOOST_REQUIRE( m_interspec );

      m_interspec->setToolTabsVisible( show_tool_tabs );
      m_interspec->createTerminalWidget();
      m_edit = dynamic_cast<Wt::WLineEdit *>( m_app->domRoot()->find( "m_edit" ) );
      m_history = dynamic_cast<Wt::WTextArea *>( m_app->domRoot()->find( "m_enteredtxt" ) );
      BOOST_REQUIRE( m_edit );
      BOOST_REQUIRE( m_history );
      BOOST_CHECK( m_history->text().empty() );
    }//TerminalFixture()

    ~TerminalFixture()
    {
      // `m_app` is owned by the environment
      m_lock.reset();
      m_env.reset();
    }//~TerminalFixture()


    void show( const shared_ptr<SpecMeas> &meas, const SpecUtils::SpectrumType type )
    {
      m_interspec->setSpectrum( meas, meas ? set<int>{1} : set<int>{}, type, {} );
      BOOST_REQUIRE( m_interspec->measurment(type) == meas );
    }//void show(...)


    shared_ptr<const SpecUtils::Measurement> displayed( const SpecUtils::SpectrumType type ) const
    {
      const shared_ptr<const SpecUtils::Measurement> answer = m_interspec->displayedHistogram( type );
      BOOST_REQUIRE( answer );
      return answer;
    }//displayed(...)


    /** Types `text`, and presses enter; checks how it is added to the history, and returns the answer displayed. */
    string enter( const string &text )
    {
      const string before = m_history->text().toUTF8();
      m_edit->setText( Wt::WString::fromUTF8(text) );
      BOOST_REQUIRE_NO_THROW( m_edit->enterPressed().emit() );
      BOOST_CHECK( m_edit->text().empty() );

      const string after = m_history->text().toUTF8();
      const string added_start = before + (before.empty() ? "" : "\n") + ">>> " + text + (text.empty() ? "" : "\n") + "  ";
      BOOST_REQUIRE_MESSAGE( SpecUtils::starts_with( after, added_start.c_str() ),
                             "After '" << text << "', history is '" << after << "'" );
      return after.substr( added_start.size() );
    }//string enter( const string &text )


    void check( const string &text, const string &expected )
    {
      const string answer = enter( text );
      BOOST_CHECK_MESSAGE( answer == expected, "'" << text << "' gave '" << answer << "', not '" << expected << "'" );
    }//void check( const string &text, const string &expected )


    /** Checks the answer is a number, that is the same as `expected` to the digits displayed. */
    void check( const string &text, const double expected )
    {
      const string answer = enter( text );
      double value = 0.0;
      const bool is_number = (stringstream(answer) >> value) && (answer.find_first_not_of("0123456789.e+-") == string::npos);
      BOOST_CHECK_MESSAGE( is_number && (fabs(value - expected) <= 1.0E-5*fabs(expected)),
                           "'" << text << "' gave '" << answer << "', not " << expected );
    }//void check( const string &text, const double expected )

    void check( const string &text, const int expected ){ check( text, static_cast<double>(expected) ); }


    /** Checks the answer is an error message, with some text in it. */
    void check_error( const string &text, const string &message )
    {
      const string answer = enter( text );
      BOOST_CHECK_MESSAGE( SpecUtils::starts_with( answer, "Error: " ) && SpecUtils::contains( answer, message.c_str() ),
                           "'" << text << "' gave '" << answer << "', not an error with '" << message << "'" );
    }//void check_error(...)
  };//class TerminalFixture


  /** The names, in bold and followed by a parenthesis, in one of the help files. */
  vector<string> documented_functions( const string &help_file )
  {
    const string dir = SpecUtils::append_path( InterSpec::staticDataDirectory(), "../InterSpec_resources/static_text" );
    ifstream input( SpecUtils::append_path( dir, help_file ).c_str(), ios::in | ios::binary );
    BOOST_REQUIRE_MESSAGE( input.is_open(), "Couldnt open " << help_file );
    string text( (std::istreambuf_iterator<char>(input)), std::istreambuf_iterator<char>() );

    // What is commented out isnt documented
    for( size_t start = text.find("<!--"); start != string::npos; start = text.find("<!--") )
    {
      const size_t end = text.find( "-->", start );
      BOOST_REQUIRE( end != string::npos );
      text.erase( start, end + 3 - start );
    }

    const regex name_regex( "<b>(\\w+)\\(" );
    vector<string> answer;
    for( sregex_iterator i( begin(text), end(text), name_regex ), last; i != last; ++i )
      answer.push_back( (*i)[1] );
    return answer;
  }//documented_functions(...)
}//namespace


BOOST_AUTO_TEST_CASE( Math )
{
  TerminalFixture terminal;

  // Each function, operator, and constant of terminal_math_commands_help.xml
  terminal.check( "sin(0.5)", sin(0.5) );
  terminal.check( "cos(0.5)", cos(0.5) );
  terminal.check( "tan(0.5)", tan(0.5) );
  terminal.check( "sinh(0.5)", sinh(0.5) );
  terminal.check( "cosh(0.5)", cosh(0.5) );
  terminal.check( "tanh(0.5)", tanh(0.5) );
  terminal.check( "asin(0.5)", asin(0.5) );
  terminal.check( "acos(0.5)", acos(0.5) );
  terminal.check( "atan(0.5)", atan(0.5) );
  terminal.check( "atan2(1,2)", atan2(1,2) );
  terminal.check( "log10(1000)", 3 );
  // `log` is the natural log, the same as `ln`; saved detector formulas rely on it, so it must stay that way
  terminal.check( "log(100)", string("4.60517") );
  terminal.check( "ln(100)", string("4.60517") );
  terminal.check( "log10(100)", string("2") );
  terminal.check( "exp(2)", exp(2.0) );
  terminal.check( "sqrt(2)", sqrt(2.0) );
  terminal.check( "pow(2,10)", 1024 );
  terminal.check( "abs(-3.5)", 3.5 );
  terminal.check( "min(3)", 3 );
  terminal.check( "min(3,1,2)", 1 );
  terminal.check( "max(3)", 3 );
  terminal.check( "max(3,1,7,2)", 7 );
  terminal.check( "sum(3)", 3 );
  terminal.check( "sum(1,2,3,4)", 10 );

  terminal.check( "5!", 120 );
  terminal.check( "2 + 3", 5 );
  terminal.check( "2 - 3", -1 );
  terminal.check( "2 * 3", 6 );
  terminal.check( "2 / 4", 0.5 );
  terminal.check( "17 // 5", 3 );
  terminal.check( "17 div 5", 3 );
  terminal.check( "17 % 5", 2 );
  terminal.check( "17 mod 5", 2 );
  terminal.check( "2 ^ 10", 1024 );
  terminal.check( "2 ** 10", 1024 );
  terminal.check( "-2^2", -4 );
  terminal.check( "(1 + 2)*3 - 4/2", 7 );

  terminal.check( "pi", 3.14159265 );
  terminal.check( "e", 2.71828183 );
  terminal.check( "_sqrt2", 1.41421356 );
  terminal.check( "sin(pi/2) + _sqrt2^2 + ln(e^3)", 6 );

  // Six digits are displayed, but never less than all the digits before the decimal point
  terminal.check( "1/3", string("0.333333") );
  terminal.check( "123456.7", string("123457") );
  terminal.check( "999999.7", string("1000000") );
  terminal.check( "12345678 + 1", string("12345679") );
  terminal.check( "-12345678.9", string("-12345679") );
  terminal.check( "2^40", string("1099511627776") );
  terminal.check( "2^60", string("1.15292e+18") );
  terminal.check( "1/0", string("inf") );
  terminal.check( "log(-1)", string("nan") );
  terminal.check( "  1 + 1  ", string("2") );
  terminal.check( "", string("") );

  // The symbols on-screen keyboards use
  terminal.check( "6 \xC3\x97 2", 12 );                  //multiplication sign
  terminal.check( "6 \xC3\xB7 2", 3 );                   //division sign
  terminal.check( "6 \xE2\x88\x92 2", 4 );               //minus sign
  terminal.check( "6 \xE2\x88\x97 2 \xE2\x88\x95 3", 4 );  //asterisk operator, and division slash
}//BOOST_AUTO_TEST_CASE( Math )


BOOST_AUTO_TEST_CASE( LogicAndIf )
{
  TerminalFixture terminal;

  terminal.check( "1 < 2", 1 );    terminal.check( "2 < 1", 0 );
  terminal.check( "2 > 1", 1 );    terminal.check( "1 > 2", 0 );
  terminal.check( "2 >= 2", 1 );   terminal.check( "1 >= 2", 0 );
  terminal.check( "2 <= 2", 1 );   terminal.check( "3 <= 2", 0 );
  terminal.check( "2 == 2", 1 );   terminal.check( "1 == 2", 0 );
  terminal.check( "1 != 2", 1 );   terminal.check( "2 != 2", 0 );
  terminal.check( "1 < 2 && 2 < 3", 1 );
  terminal.check( "1 < 2 && 3 < 2", 0 );
  terminal.check( "1 > 2 || 2 < 3", 1 );
  terminal.check( "1 > 2 || 3 < 2", 0 );
  terminal.check( "2*(1 < 2) + 5*(2 < 1)", 2 );

  terminal.check( "1 < 2 ? 10 : 20", 10 );
  terminal.check( "1 > 2 ? 10 : 20", 20 );
  terminal.check( "1 > 2 ? 10 : 2 > 3 ? 20 : 30", 30 );
  terminal.check( "(5 % 2 == 1 ? 3 : 4)^2", 9 );
}//BOOST_AUTO_TEST_CASE( LogicAndIf )


BOOST_AUTO_TEST_CASE( Variables )
{
  TerminalFixture terminal;

  terminal.check_error( "x + 1", "Unknown name 'x'" );
  terminal.check( "x = 5", string("Assigned variable x to value(5)") );
  terminal.check( "x + 1", 6 );
  terminal.check( "x=5", string("Variable x already initialized with value(5)") );
  terminal.check( "x = 2*x", string("Re-assigned variable x from old value(5) to new value(10)") );
  terminal.check( "x + 1", 11 );
  terminal.check( "rate_2 = x/4", string("Assigned variable rate_2 to value(2.5)") );
  terminal.check( "rate_2*x", 25 );

  // Comparisons and if, on the right side
  terminal.check( "is_big = x >= 10", string("Assigned variable is_big to value(1)") );
  terminal.check( "same = x == 3", string("Assigned variable same to value(0)") );
  terminal.check( "y = x != 10 ? 1 : 2", string("Assigned variable y to value(2)") );

  // These are not assignments
  terminal.check( "x == 10", 1 );
  terminal.check( "x >= 11", 0 );
  terminal.check( "x <= 10", 1 );
  terminal.check( "x != 10", 0 );

  // Case matters, and names that used to mean something else can be used
  terminal.check( "X = 7", string("Assigned variable X to value(7)") );
  terminal.check( "x + X", 17 );
  terminal.check( "k = 5", string("Assigned variable k to value(5)") );
  terminal.check( "2*k", 10 );
  terminal.check( "E = 661.7", string("Assigned variable E to value(661.7)") );
  terminal.check( "E + 0*e", 661.7 );

  terminal.check( "showDefinedVariables()",
                  string("VariableMap = {E:661.7, X:7, is_big:1, k:5, rate_2:2.5, same:0, x:10, y:2}") );
  terminal.check( "showDefinedVariables( x )", string("Current value for variable (x) = 10") );
  terminal.check( "showDefinedVariables(z)", string("\"z\" is not a declared variable in the map") );
  terminal.check( "showDefinedVariables(2z)", string("\"2z\" is not a valid variable") );

  terminal.check( "clearVariable( x )", string("Removing variable (x) that had value (10)") );
  terminal.check_error( "x + 1", "Unknown name 'x'" );
  terminal.check( "clearVariable(x)", string("\"x\" is not a declared variable in the map") );
  terminal.check( "clearVariable()", string("Error: Please enter a variable to be removed.") );
  terminal.check( "clearVariable(foregroundLiveTimeInSeconds - 1)",
                  string("\"foregroundLiveTimeInSeconds - 1\" is not a valid variable") );
  terminal.check( "showDefinedVariables(net_counts_661_keV_background_subtracted + 1)",
                  string("\"net_counts_661_keV_background_subtracted + 1\" is not a valid variable") );
  terminal.check( "x = 1", string("Assigned variable x to value(1)") );

  // Names that already mean something get a message (this used to end the session)
  for( const string name : { "pi", "e", "true", "sin", "log", "max", "mod", "div", "and", "or", "fg", "background",
                              "gamma", "liveTime", "peakArea", "drfEfficiency" } )
    terminal.check_error( name + " = 5", "'" + name + "' already has a meaning" );
  terminal.check_error( "_sqrt2 = 5", "Unexpected '='" );
  terminal.check( "pi", 3.14159265 );
  terminal.check( "showDefinedVariables(pi)", string("\"pi\" is not a declared variable in the map") );

  // Large values are not rounded
  terminal.check( "total = 12345678", string("Assigned variable total to value(12345678)") );
  terminal.check( "total = 12345679", string("Re-assigned variable total from old value(12345678) to new value(12345679)") );
  terminal.check( "total = 12345679", string("Variable total already initialized with value(12345679)") );
  terminal.check( "showDefinedVariables(total)", string("Current value for variable (total) = 12345679") );
  BOOST_CHECK( SpecUtils::contains( terminal.enter("showDefinedVariables()"), "total:12345679" ) );
  terminal.check( "clearVariable(total)", string("Removing variable (total) that had value (12345679)") );

  // If the right side is wrong, the variable keeps its value
  terminal.check( "x = 1 + * 2", string("Error: Expected a value before '*' (at character 9)") );
  terminal.check( "x = 7 // 0", string("Error: Integer division by zero") );
  terminal.check_error( "x = liveTimeOf(fg)", "Foreground" );
  terminal.check_error( "x =", "Unexpected '='" );
  terminal.check_error( "x = = 2", "Expected a value before '='" );
  terminal.check( "x", 1 );
}//BOOST_AUTO_TEST_CASE( Variables )


BOOST_AUTO_TEST_CASE( ErrorMessages )
{
  TerminalFixture terminal;

  terminal.check( "2 + * 3", string("Error: Expected a value before '*' (at character 5)") );
  terminal.check( "2 +", string("Error: Formula ends too early") );
  terminal.check( "(2 + 3", string("Error: Expected ')'") );
  terminal.check( "2 + foo(3)", string("Error: Unknown function 'foo' (at character 5)") );
  terminal.check( "7 // 0", string("Error: Integer division by zero") );
  terminal.check( "7 div 0", string("Error: Integer division by zero") );
  terminal.check( "7 % 0", string("Error: Integer division by zero") );
  terminal.check( "7 mod (1 - 1)", string("Error: Integer division by zero") );
  terminal.check_error( "7.5 % 2", "whole numbers" );
  terminal.check_error( "sin", "needs its arguments in parentheses" );
  terminal.check_error( "sin()", "sin() takes 1 argument" );
  terminal.check_error( "\"text\"", "is text, but a number is needed" );
  terminal.check_error( "fg", "'fg' is text, but a number is needed" );
  terminal.check_error( "1 + darken()", "Unknown function 'darken'" );
  terminal.check_error( "default(3)", "Unknown function 'default'" );
  terminal.check_error( "defaul(3)", "Unknown function 'defaul'" );
  terminal.check_error( "eye(65536,65537)", "Unknown function 'eye'" );
  terminal.check_error( "x[0]", "Unknown name 'x'" );
  terminal.check( "x = 1", string("Assigned variable x to value(1)") );
  terminal.check_error( "x[0]", "Unexpected '['" );
  terminal.check_error( "x[0]+(x=1)", "Unexpected '['" );
  terminal.check_error( string(3000,'(') + "1", "nested too deeply" );
  terminal.check_error( "<b>3</b>", "Expected a value before '<'" );

  // Without a spectrum, nuclide, peak, or detector
  terminal.check_error( "liveTime()", "No spectra detected" );
  terminal.check_error( "liveTimeOf(fg)", "Foreground could not be detected" );
  terminal.check_error( "gammaSumFor(bg,1,2)", "Background not detected" );
  terminal.check_error( "numGammasFor(sfg)", "Secondary foreground not detected" );
  terminal.check_error( "gammaIntegral(1,2)", "No spectra detected" );
  terminal.check_error( "nuclideIntensity(661.7)", "No nuclide" );
  terminal.check_error( "drfFWHM(661.7)", "Foreground" );
  terminal.check( "peakArea(661.7)", 0 );
  terminal.check_error( "deletePeak(661.7)", "no peaks available to delete" );
  terminal.check_error( "liveTimeOf(3)", "must be text, in double quotes" );
  terminal.check_error( "liveTimeOf(\"nonsense\")", "Invalid argument" );

  // And it still works
  terminal.check( "1 + 1", 2 );
}//BOOST_AUTO_TEST_CASE( ErrorMessages )


BOOST_AUTO_TEST_CASE( SpectrumFunctions )
{
  typedef SpecUtils::SpectrumType SpectrumType;

  TerminalFixture terminal;
  terminal.show( make_spectrum( 10.0f, 300.0f, 315.0f ), SpectrumType::Foreground );

  // With one spectrum, it doesnt need to be said which
  shared_ptr<const SpecUtils::Measurement> spectrum = terminal.displayed( SpectrumType::Foreground );
  const auto check_without_arguments = [&terminal,&spectrum](){
    terminal.check( "liveTime()", spectrum->live_time() );
    terminal.check( "realTime()", spectrum->real_time() );
    terminal.check( "numGammas()", static_cast<double>( spectrum->num_gamma_channels() ) );
    terminal.check( "gammaChannel(661.7)", 661.7/3.0 );
    terminal.check( "gammaContent(661.7)", spectrum->gamma_channel_content( spectrum->find_gamma_channel(661.7f) ) );
    terminal.check( "gammaLower(220)", 660 );
    terminal.check( "gammaCenter(220)", 661.5 );
    terminal.check( "gammaUpper(220)", 663 );
    terminal.check( "gammaWidth(220)", 3 );
    terminal.check( "gammaEnergyForChannel(220.5)", 661.5 );
    terminal.check( "gammaMin()", 0 );
    terminal.check( "gammaMax()", spectrum->gamma_energy_max() );
  };//check_without_arguments

  check_without_arguments();
  terminal.check( "gammaIntegral(600,700)", spectrum->gamma_integral( 600.0f, 700.0f ) );
  terminal.check( "gammaIntegral( 700, 600 )", spectrum->gamma_integral( 600.0f, 700.0f ) );
  terminal.check( "gammaSum(210,230)", spectrum->gamma_channels_sum( 210, 230 ) );
  terminal.check( "gammaSum(10,19)", 100 );
  terminal.check( "gammaIntegral(600,700)/liveTime() - 1", spectrum->gamma_integral( 600.0f, 700.0f )/300.0 - 1 );
  terminal.check_error( "liveTimeOf(bg)", "Background could not be detected" );

  // Channel numbers that dont make sense
  for( const string name : { "gammaLower", "gammaCenter", "gammaUpper", "gammaWidth" } )
  {
    terminal.check_error( name + "(-1)", "channel numbers start at zero" );
    terminal.check_error( name + "(gammaChannel(100) - 200)", "channel numbers start at zero" );
    terminal.check_error( name + "For(fg, -1)", "channel numbers start at zero" );
    terminal.check_error( name + "(log(-1))", "channel numbers start at zero" );
    terminal.check_error( name + "(5000)", "gamma_channel_" );  //what SpecUtils says
    terminal.check_error( name + "(1/0)", "gamma_channel_" );
  }
  terminal.check_error( "gammaSum(-5, 10)", "channel numbers start at zero" );
  terminal.check_error( "gammaSum(10, -5)", "channel numbers start at zero" );
  terminal.check_error( "gammaSumFor(fg, -5, 10)", "channel numbers start at zero" );
  terminal.check( "gammaSum(0, 9)", 100 );
  terminal.check( "gammaSum(1014, 5000)", 100 );
  terminal.check( "gammaSum(1014, 1/0)", 100 );
  terminal.check( "gammaSum(5000, 6000)", 0 );
  terminal.check( "gammaLower(220.7)", 660 );

  // With more, that are different, it does
  terminal.show( make_spectrum( 20.0f, 600.0f, 610.0f ), SpectrumType::Background );
  terminal.check_error( "liveTime()", "Multiple spectra detected" );
  terminal.check_error( "realTime()", "Multiple spectra detected" );
  terminal.check_error( "gammaSum(10,19)", "Multiple spectra detected" );
  terminal.check( "numGammas()", 1024 );

  terminal.show( make_spectrum( 30.0f, 900.0f, 950.0f ), SpectrumType::SecondForeground );
  terminal.check_error( "liveTime()", "Multiple spectra detected" );
  terminal.check( "numGammas()", 1024 );
  terminal.check( "gammaMin()", 0 );
  terminal.check( "gammaMax()", 3072 );

  // Each way to say which spectrum
  struct SpectrumNames{ SpectrumType type; double continuum; vector<string> names; };
  const SpectrumNames spectra[] = {
    { SpectrumType::Foreground, 10.0, { "fg", "foreground", "\"fg\"", "\"foreground\"", "\"Foreground\"",
                                         "\xE2\x80\x9C" "fg" "\xE2\x80\x9D" } },
    { SpectrumType::Background, 20.0, { "bg", "background", "\"bg\"", "\"background\"", "\" BG \"" } },
    { SpectrumType::SecondForeground, 30.0, { "sfg", "secondaryforeground", "\"sfg\"", "\"secondaryforeground\"" } }
  };//spectra

  for( const SpectrumNames &info : spectra )
  {
    spectrum = terminal.displayed( info.type );
    for( const string &name : info.names )
    {
      terminal.check( "liveTimeOf(" + name + ")", spectrum->live_time() );
      terminal.check( "realTimeOf( " + name + " )", spectrum->real_time() );
      terminal.check( "gammaSumFor(" + name + ",10,19)", 10.0*info.continuum );
    }

    const string name = info.names.front();
    terminal.check( "numGammasFor(" + name + ")", 1024 );
    terminal.check( "gammaChannelFor(" + name + ", 661.7)", 661.7/3.0 );
    terminal.check( "gammaContentFor(" + name + ", 100)", info.continuum );
    terminal.check( "gammaLowerFor(" + name + ", 220)", 660 );
    terminal.check( "gammaCenterFor(" + name + ", 220)", 661.5 );
    terminal.check( "gammaUpperFor(" + name + ", 220)", 663 );
    terminal.check( "gammaWidthFor(" + name + ", 220)", 3 );
    terminal.check( "gammaIntegralFor(" + name + ", 600, 700)", spectrum->gamma_integral( 600.0f, 700.0f ) );
    terminal.check( "gammaSumFor(" + name + ", 210, 230)", spectrum->gamma_channels_sum( 210, 230 ) );
    terminal.check( "gammaMinFor(" + name + ")", 0 );
    terminal.check( "gammaMaxFor(" + name + ")", 3072 );
  }//for( const SpectrumNames &info : spectra )

  // In expressions, with variables
  terminal.check( "scale = liveTimeOf(fg)/liveTimeOf(bg)", string("Assigned variable scale to value(0.5)") );
  terminal.check( "gammaSumFor(fg,10,19) - scale*gammaSumFor(\"background\",10,19)", 0 );
  terminal.check( "liveTimeOf(sfg) > liveTimeOf(bg) ? liveTimeOf(sfg) : liveTimeOf(bg)", 900 );
  terminal.check( "max( liveTimeOf(fg), liveTimeOf(bg), liveTimeOf(sfg) )", 900 );

  // Spectra with the same value, so which one doesnt matter
  terminal.show( make_spectrum( 10.0f, 300.0f, 315.0f ), SpectrumType::SecondForeground );
  terminal.show( nullptr, SpectrumType::Background );
  spectrum = terminal.displayed( SpectrumType::Foreground );
  check_without_arguments();

  // All the digits of a large number of counts; a float could not hold this sum of 323 channels
  terminal.show( nullptr, SpectrumType::SecondForeground );
  terminal.show( make_spectrum( 100003.0f, 300.0f, 315.0f ), SpectrumType::Foreground );
  terminal.check( "gammaSum(701, 1023)", string("32300969") );
  terminal.check( "gammaSumFor(fg, 701, 1023)", string("32300969") );
  terminal.check( "gammaIntegral(2103, 3072)", string("32300969") );
}//BOOST_AUTO_TEST_CASE( SpectrumFunctions )


/** A channel past the last one, and energies that are not numbers, give an error that says so. */
BOOST_AUTO_TEST_CASE( InvalidChannelsAndEnergies )
{
  TerminalFixture terminal;
  terminal.show( make_spectrum( 10.0f, 300.0f, 315.0f ), SpecUtils::SpectrumType::Foreground );

  // There are 1024 channels, so the last one is 1023
  terminal.check( "gammaUpper(1023)", 3072 );
  terminal.check( "gammaCenter(1023)", 3070.5 );
  terminal.check( "gammaWidth(1023)", 3 );
  for( const string name : { "gammaUpper", "gammaCenter", "gammaWidth" } )
  {
    for( const string channel : { "1024", "1025", "1/0" } )
    {
      const string answer = terminal.enter( name + "(" + channel + ")" );
      BOOST_CHECK_MESSAGE( SpecUtils::starts_with( answer, "Error: " ) && !SpecUtils::contains( answer, "not defined" ),
                           name << "(" << channel << ") gave '" << answer << "'" );
    }
  }

  for( const string text : { "gammaIntegral(log(-1), 200)", "gammaIntegral(200, log(-1))", "gammaIntegral(log(-1), log(-1))",
                             "gammaIntegralFor(fg, log(-1), 200)", "gammaContent(log(-1))", "gammaContentFor(fg, log(-1))" } )
    terminal.check_error( text, "nan is not an energy" );

  // Infinite is past the end, the same as for channels
  terminal.check( "gammaIntegral(3042, 1/0)", 100 );
  terminal.check( "gammaIntegral(-1/0, 30)", 100 );

  // The number of channels is right
  terminal.check_error( "gammaLower(1025)", "available (1024)" );
}//BOOST_AUTO_TEST_CASE( InvalidChannelsAndEnergies )


/** An input that is too long gives an error, whatever kind it is. */
BOOST_AUTO_TEST_CASE( TooLongInput )
{
  TerminalFixture terminal;

  string sum = "1";
  while( sum.size() < 4000 )
    sum += "+1";
  terminal.check( sum, static_cast<double>( (sum.size() + 1)/2 ) );
  terminal.check( "x = " + sum, "Assigned variable x to value(" + to_string( (sum.size() + 1)/2 ) + ")" );

  const string too_long( 100000, 'a' );
  for( const string text : { too_long, "x = " + too_long, "setNuclide(" + too_long + ")", "liveTimeOf(\"" + too_long + "\")" } )
    terminal.check_error( text, "too long" );
}//BOOST_AUTO_TEST_CASE( TooLongInput )


BOOST_AUTO_TEST_CASE( PeakAndDetectorFunctions )
{
  TerminalFixture terminal;
  const shared_ptr<SpecMeas> meas = make_spectrum( 10.0f, 300.0f, 315.0f );
  const shared_ptr<const PeakDef> peak = make_peak();
  meas->setPeaks( deque<shared_ptr<const PeakDef>>{ peak }, {1} );
  terminal.show( meas, SpecUtils::SpectrumType::Foreground );

  terminal.check( "peakArea(661.7)", 5000 );
  terminal.check( "peakArea( 660 + 1.7 )", 5000 );
  terminal.check( "peakMean(660)", 661.7 );
  terminal.check( "peakSigma(661.7)", 6 );
  terminal.check( "peakFwhm(661.7)", peak->fwhm() );
  terminal.check( "peakAmp(661.7)", 5000 );
  terminal.check( "peakChi2Dof(661.7)", peak->chi2dof() );
  terminal.check( "peakGauss(661.7, 655.7, 667.7)", 5000.0*erf(1.0/sqrt(2.0)) );
  terminal.check( "peakGauss(661.7, 660, 660)", 0 );
  terminal.check( "peakArea(100)", 0 );
  terminal.check( "peakArea(661.7)/liveTime()", 5000.0/300.0 );

  terminal.check_error( "drfFWHM(661.7)", "No detector response" );
  const shared_ptr<DetectorPeakResponse> drf = make_drf();
  meas->setDetector( drf );
  const double intrinsic = 0.4*exp(-0.6617);
  const double geometric = DetectorPeakResponse::fractionalSolidAngle( 5.0*PhysicalUnits::cm, 100.0*PhysicalUnits::cm );
  terminal.check( "drfFWHM(661.7)", drf->peakResolutionFWHM( 661.7f ) );
  terminal.check( "drfIntrinsicEff(661.7)", intrinsic );
  terminal.check( "drfGeometricEff(\"1 m\")", geometric );
  terminal.check( "drfGeometricEff(\"100 cm\")", geometric );
  terminal.check( "drfEfficiency(661.7, \"1 m\")", geometric*intrinsic );
  terminal.check( "drfEfficiency(661.7,\"1m\") / ( drfIntrinsicEff(661.7)*drfGeometricEff(\"1m\") )", 1 );
  terminal.check_error( "drfEfficiency(661.7, 1)", "Argument 2 of drfEfficiency() must be text" );
  terminal.check_error( "drfEfficiency(661.7, \"far\")", "Could not convert 'far' to a distance" );
  terminal.check_error( "drfEfficiency(661.7)", "takes 2 arguments" );

  // An energy that is not a number does not give an answer that looks valid
  for( const string text : { "peakArea(log(-1))", "peakMean(log(-1))", "peakSigma(log(-1))", "peakFwhm(log(-1))", "peakAmp(log(-1))",
                             "peakChi2Dof(log(-1))", "peakGauss(log(-1), 600, 700)", "peakGauss(661.7, log(-1), 700)",
                             "peakGauss(661.7, 600, log(-1))", "drfIntrinsicEff(log(-1))", "drfEfficiency(log(-1), \"1 m\")" } )
    terminal.check_error( text, "nan is not an energy" );
  terminal.check( "peakArea(1/0)", 0 );

  // Statistics and trigonometry
  terminal.check( "pValueFromChiSquare(3.841459, 1)", 0.05 );
  terminal.check_error( "pValueFromChiSquare(3.8, -1)", "p-value" );
  terminal.check( "toAngle(pi)", 180 );
  terminal.check( "toRadians(90)", 0.5*3.14159265 );
}//BOOST_AUTO_TEST_CASE( PeakAndDetectorFunctions )


BOOST_AUTO_TEST_CASE( NuclideFunctions )
{
  TerminalFixture terminal;
  terminal.show( make_spectrum( 10.0f, 300.0f, 315.0f ), SpecUtils::SpectrumType::Foreground );

  terminal.check( "setNuclide( Cs137 )", string("Setting nuclide (Cs137) and age (default)") );

  const ReferencePhotopeakDisplay * const display = terminal.m_interspec->referenceLinesWidget();
  BOOST_REQUIRE( display );
  const ReferenceLineInfo &lines = display->currentlyShowingNuclide();
  BOOST_REQUIRE( lines.m_validity == ReferenceLineInfo::InputValidity::Valid );
  double gamma = -1.0, xray = -1.0;
  for( const ReferenceLineInfo::RefLine &line : lines.m_ref_lines )
  {
    if( (line.m_particle_type == ReferenceLineInfo::RefLine::Particle::Gamma) && (fabs(line.m_energy - 661.657) < 0.01) )
      gamma = line.m_normalized_intensity;
    if( (line.m_particle_type == ReferenceLineInfo::RefLine::Particle::Xray) && (fabs(line.m_energy - 32.194) < 0.01) )
      xray = line.m_normalized_intensity;
  }
  BOOST_REQUIRE( gamma > 0.0 );

  terminal.check( "nuclideIntensity(661.66)", gamma );
  for( const string particle : { "gamma", "\"gamma\"", "\"Gamma\"" } )
    terminal.check( "nuclideIntensityForParticle( " + particle + ", 661.66 )", gamma );
  if( xray > 0.0 )
  {
    terminal.check( "nuclideIntensityForParticle( xray, 32.194 )", xray );
    terminal.check( "nuclideIntensityForParticle( \"x-ray\", 32.194 )", xray );
  }
  terminal.check_error( "nuclideIntensityForParticle( alpha, 661.66 )", "not found" );
  terminal.check_error( "nuclideIntensityForParticle( beta, 5 )", "not found" );
  terminal.check_error( "nuclideIntensityForParticle( \"muon\", 661.66 )", "Particle type must be one of" );
  terminal.check_error( "nuclideIntensity(500)", "not found" );

  terminal.check( "setNuclide( U238, 20 years )", string("Setting nuclide (U238) and age (20 years)") );
  BOOST_CHECK( SpecUtils::contains( display->currentlyShowingNuclide().m_input.m_input_txt, "U238" ) );
}//BOOST_AUTO_TEST_CASE( NuclideFunctions )


/** Without the tool tabs, the reference photopeak tool only exists while its window is open. */
BOOST_AUTO_TEST_CASE( SetNuclideWithoutToolTabs )
{
  TerminalFixture terminal( false );
  InterSpec * const interspec = terminal.m_interspec;
  BOOST_REQUIRE( !interspec->toolTabsVisible() );
  BOOST_REQUIRE( !interspec->referenceLinesWidget() );

  terminal.check_error( "setNuclide()", "invalid arguments" );
  BOOST_CHECK( !interspec->referenceLinesWidget() );

  for( int i = 0; i < 2; ++i )
  {
    terminal.check( "setNuclide( Cs137 )", string("Setting nuclide (Cs137) and age (default)") );
    BOOST_REQUIRE( interspec->referenceLinesWidget() );
    BOOST_CHECK( interspec->referenceLinesWidget()->currentlyShowingNuclide().m_validity
                 == ReferenceLineInfo::InputValidity::Valid );
    BOOST_CHECK( !SpecUtils::starts_with( terminal.enter( "nuclideIntensity(661.657)" ), "Error" ) );

    interspec->closeGammaLinesWindow();
    BOOST_REQUIRE( !interspec->referenceLinesWidget() );
    BOOST_CHECK_NO_THROW( interspec->externalRidResultsRecieved().emit( make_shared<ExternalRidResults>() ) );
  }
}//BOOST_AUTO_TEST_CASE( SetNuclideWithoutToolTabs )


BOOST_AUTO_TEST_CASE( CommandSearch )
{
  TerminalFixture terminal;
  Wt::WLineEdit * const search = dynamic_cast<Wt::WLineEdit *>( terminal.m_app->domRoot()->find( "m_commandsearch" ) );
  BOOST_REQUIRE( search );

  PopupDivMenu *menu = nullptr;
  for( Wt::WWidget *w = search->parent(); w && !menu; w = w->parent() )
    menu = dynamic_cast<PopupDivMenu *>( w );
  BOOST_REQUIRE( menu );

  // The names of the commands that are left, after typing `text` in the search box
  const auto found = [search,menu]( const string &text ) -> set<string> {
    search->setText( Wt::WString::fromUTF8(text) );
    BOOST_REQUIRE_NO_THROW( search->textInput().emit() );
    set<string> answer;
    for( const Wt::WMenuItem * const item : menu->items() )
    {
      const string name = item->text().toUTF8();
      if( !item->isHidden() && SpecUtils::contains( name, "(" ) )
        answer.insert( name.substr( 0, name.find('(') ) );
    }
    return answer;
  };//found

  const set<string> all = found( "" );
  BOOST_CHECK_GE( all.size(), 50 );
  BOOST_CHECK( found( "SETNUC" ) == set<string>{ "setNuclide" } );
  BOOST_CHECK( found( "zoom" ) == (set<string>{ "setRange", "setYRange", "setLogYAxisMin" }) );  //in the tags
  BOOST_CHECK( found( "peakGauss( energy" ) == set<string>{ "peakGauss" } );
  BOOST_CHECK( found( "chi^2" ) == (set<string>{ "peakChi2Dof", "pValueFromChiSquare" }) );
  for( const string text : { "\\", "\\d", "peak\\", "[", "(?", "a{2", "*", "\xC3\x97" } )
    BOOST_CHECK_MESSAGE( found( text ).empty(), "Searching for '" << text << "' found something" );
  BOOST_CHECK( found( "" ) == all );
}//BOOST_AUTO_TEST_CASE( CommandSearch )


BOOST_AUTO_TEST_CASE( Commands )
{
  TerminalFixture terminal;
  const shared_ptr<SpecMeas> meas = make_spectrum( 10.0f, 300.0f, 315.0f );
  terminal.show( meas, SpecUtils::SpectrumType::Foreground );
  const shared_ptr<PeakModel> peak_model = terminal.m_interspec->peakModel();
  BOOST_REQUIRE( peak_model );
  const auto num_peaks = [&peak_model]() -> size_t { return peak_model->peaks() ? peak_model->peaks()->size() : size_t(0); };

  // Display range; the arguments can be expressions
  double xmin = 0.0, xmax = 0.0, ymin = 0.0, ymax = 0.0;
  terminal.check( "setRange( 100, 500 + 500 )",
                  string("Now setting energy range with lower bound (100) and upper bound (1000).") );
  terminal.m_interspec->displayedSpectrumRange( xmin, xmax, ymin, ymax );
  BOOST_CHECK_CLOSE_FRACTION( xmin, 100.0, 1.0E-4 );
  BOOST_CHECK_CLOSE_FRACTION( xmax, 1000.0, 1.0E-4 );
  terminal.check( "low = 200", string("Assigned variable low to value(200)") );
  terminal.check( "setRange(5*low, low)",
                  string("Now setting energy range with lower bound (200) and upper bound (1000).") );
  terminal.check( "setRange( 100, max(200,300) )",
                  string("Now setting energy range with lower bound (100) and upper bound (300).") );
  terminal.check( "setRange( min(150,(low + 1),max(400,500)), max(200,300) )",
                  string("Now setting energy range with lower bound (150) and upper bound (300).") );
  terminal.check_error( "setRange(100, 200, 300)", "Unexpected ','" );
  terminal.check_error( "setRange(100,)", "empty" );
  terminal.check( "setRange(max(200,300))", string("The arguments (max(200,300)) are not valid arguments for the function"
                                                   " setRange( lowerBound, upperBound )") );
  terminal.check_error( "setRange(100, 100.5)", "must not have difference less than or equal to one" );
  terminal.check_error( "setRange(100, foo)", "Unknown name 'foo'" );
  terminal.check_error( "setRange(100, log(-1))", "does not give a finite number" );
  terminal.check( "setRange(100)", string("The arguments (100) are not valid arguments for the function"
                                         " setRange( lowerBound, upperBound )") );
  terminal.check( "setRange(1000, 12345678)",
                  string("Now setting energy range with lower bound (1000) and upper bound (12345678).") );
  BOOST_CHECK( SpecUtils::starts_with( terminal.enter( "setYRange( 1, 2000 )" ), "Setting y-range to [1, 2000]" ) );
  BOOST_CHECK( SpecUtils::starts_with( terminal.enter( "setYRange( min(1,2), max(5,3000) )" ), "Setting y-range to [1, 3000]" ) );
  terminal.check_error( "setYRange( 1, 2 + )", "ends too early" );

  // The limits are shown with all the digits before the decimal point, as other results are
  for( const string text : { "setYRange( 1, 12345678 )", "setYRange( 12345678, 1 )" } )
  {
    const string answer = terminal.enter( text );
    BOOST_CHECK_MESSAGE( SpecUtils::starts_with( answer, "Setting y-range to [1, 12345678]" ), answer );
  }
  terminal.check( "setLogYAxisMin( 0.1 )", string("") );
  terminal.check_error( "setLogYAxisMin( 0 )", "value must be larger than zero" );
  terminal.check_error( "setLogYAxisMin( )", "empty" );

  // Peaks
  BOOST_REQUIRE_EQUAL( num_peaks(), 0 );
  const string found = terminal.enter( "searchPeak( 660 + 2 )" );
  BOOST_CHECK_MESSAGE( SpecUtils::starts_with( found, "Successfully added peak near 662 keV; actual mean value was at 66" ), found );
  BOOST_REQUIRE_EQUAL( num_peaks(), 1 );
  terminal.check( "peakArea(661.7)", peak_model->peaks()->front()->peakArea() );
  terminal.check( "searchPeak(2000)", string("Could not find a peak near 2000 keV") );
  terminal.check_error( "searchPeak(0)", "Unable to add peak" );
  terminal.check_error( "searchPeak()", "empty" );
  terminal.check_error( "searchPeak(6 6)", "Unexpected '6'" );
  terminal.check( "refitPeak(662)", string("Peak refitting not yet implemented.") );
  terminal.check_error( "refitPeak(foo)", "Unknown name 'foo'" );
  terminal.check( "deletePeak(100)", string("Could not delete peak at 100 keV; please try a different energy level") );
  BOOST_CHECK_EQUAL( num_peaks(), 1 );
  terminal.check_error( "deletePeak(66 +)", "ends too early" );
  BOOST_CHECK( SpecUtils::starts_with( terminal.enter( "deletePeak(662)" ), "Successfully deleted peak near 662 keV" ) );
  BOOST_CHECK_EQUAL( num_peaks(), 0 );

  // Colors
  terminal.check( "darken()", string("Successfully darkened background.") );
  terminal.check( "darken()", string("Background is already darkened.") );
  terminal.check( "lighten()", string("Successfully lightened background.") );
  terminal.check( "lighten()", string("Background is already lightened.") );
}//BOOST_AUTO_TEST_CASE( Commands )


/** Every function in the help, and in the menu of commands, exists. */
BOOST_AUTO_TEST_CASE( DocumentedFunctionsExist )
{
  TerminalFixture terminal;

  vector<string> names = documented_functions( "terminal_math_commands_help.xml" );
  BOOST_CHECK_GE( names.size(), 15 );
  const vector<string> interspec_names = documented_functions( "terminal_interspec_commands_help.xml" );
  BOOST_CHECK_GE( interspec_names.size(), 45 );
  names.insert( end(names), begin(interspec_names), end(interspec_names) );

  TerminalModel model( terminal.m_interspec );
  size_t num_menu_items = 0;
  for( const TerminalModel::CommandHelperTuple &item : model.commandsFunctionsList() )
  {
    const string &description = get<0>( item );
    if( SpecUtils::starts_with( description, "<" ) )  //a header or separator
      continue;
    num_menu_items += 1;
    names.push_back( description.substr( 0, description.find('(') ) );
    BOOST_CHECK_MESSAGE( SpecUtils::contains( description, "(" ), description );
    BOOST_CHECK_MESSAGE( !get<1>(item).empty() && !get<2>(item).empty(), description << " has no tags or tool-tip" );
  }
  BOOST_CHECK_GE( num_menu_items, 50 );

  for( const string &name : names )
  {
    const string answer = terminal.enter( name + "()" );
    BOOST_CHECK_MESSAGE( !SpecUtils::contains( answer, "Unknown function" ), name << ": " << answer );
  }
}//BOOST_AUTO_TEST_CASE( DocumentedFunctionsExist )
