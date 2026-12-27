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

/** Tests of how the batch command line, and its INI file, are read.  Besides for the test of the exit code, no
 spectrum file is given, so every command ends with an error; which one it is tells if an option was used.
 */

#include "InterSpec_config.h"

#include <string>
#include <vector>
#include <fstream>
#include <map>
#include <set>
#include <regex>
#include <sstream>
#include <iostream>

#if( !defined(_WIN32) )
#include <csignal>
#include <unistd.h>
#include <sys/wait.h>
#include <sys/resource.h>
#endif

#define BOOST_TEST_MODULE BatchCommandLine_suite
#include <boost/test/included/unit_test.hpp>

#include "SpecUtils/Filesystem.h"
#include "SpecUtils/StringAlgo.h"

#include "InterSpec/InterSpec.h"
#include "InterSpec/BatchCommandLine.h"

using namespace std;
using namespace boost::unit_test;

namespace
{
struct SetDataDir
{
  SetDataDir()
  {
    const int argc = framework::master_test_suite().argc;
    char ** const argv = framework::master_test_suite().argv;

    string datadir;
    for( int i = 1; i < argc; ++i )
    {
      const string arg = argv[i];
      if( SpecUtils::istarts_with( arg, "--datadir=" ) )
        datadir = arg.substr( 10 );
    }
    SpecUtils::ireplace_all( datadir, "%20", " " );

    InterSpec::setStaticDataDirectory( datadir ); //throws exception if not valid
  }
};//struct SetDataDir


/** An INI file, that is deleted when this goes out of scope. */
struct IniFile
{
  const string m_path;

  IniFile( const string &contents )
    : m_path( SpecUtils::temp_file_name( "batch_cl_test.ini", SpecUtils::temp_dir() ) )
  {
    ofstream output( m_path.c_str(), ios::out | ios::binary );
    BOOST_REQUIRE( output.is_open() );
    output << contents;
  }

  ~IniFile(){ SpecUtils::remove_file( m_path ); }
};//struct IniFile


struct Result
{
  int code;
  string out, err;
};


/** Runs a batch command, and returns what it printed. */
Result run( vector<string> args )
{
  args.insert( begin(args), "InterSpec" );
  vector<char *> argv;
  for( string &arg : args )
    argv.push_back( &(arg[0]) );

  ostringstream out, err;
  streambuf * const orig_out = cout.rdbuf( out.rdbuf() );
  streambuf * const orig_err = cerr.rdbuf( err.rdbuf() );
  const int code = BatchCommandLine::run_batch_command( static_cast<int>(argv.size()), argv.data() );
  cout.rdbuf( orig_out );
  cerr.rdbuf( orig_err );

  return { code, out.str(), err.str() };
}//run(...)


void check_error( const vector<string> &args, const string &expected )
{
  const Result r = run( args );
  BOOST_CHECK_NE( r.code, 0 );
  BOOST_CHECK_MESSAGE( SpecUtils::icontains( r.err, expected ),
                      "Expected an error with '" << expected << "', but got '" << r.err << "'" );
}


void check_no_error( const vector<string> &args, const string &not_expected )
{
  const Result r = run( args );
  BOOST_CHECK_MESSAGE( !SpecUtils::icontains( r.err, not_expected ),
                      "Did not expect an error with '" << not_expected << "', but got '" << r.err << "'" );
}


vector<string> operator+( vector<string> lhs, const vector<string> &rhs )
{
  lhs.insert( end(lhs), begin(rhs), end(rhs) );
  return lhs;
}

const vector<string> sm_act_fit{ "--batch-act-fit", "--fit-all-peaks" };
const vector<string> sm_peak_fit{ "--batch-peak-fit", "--fit-all-peaks" };
#if( USE_REL_ACT_TOOL )
const vector<string> sm_iso_fit{ "--batch-iso-from-nucs", "--exemplar", "no_such_exemplar.n42",
                                 "--input-file", "no_such_input.n42" };
#endif
}//namespace

BOOST_GLOBAL_FIXTURE( SetDataDir );


BOOST_AUTO_TEST_CASE( SampleNumbers )
{
  const string err = "Invalid sample number";

  for( const string good : { "1", "1-3", "1-3,8", "1 3 5", "3 to 1", "2 through 4, 7", " 1 - 3 ", "" } )
    check_no_error( sm_peak_fit + vector<string>{ "--exemplar-sample-nums", good }, err );

  // Only the first number of these used to be used.
  for( const string bad : { "1;3", "1-3-5", "1\xE2\x80\x93" "3", "2:5", "1.5", "1a", "abc" } )
  {
    check_error( sm_peak_fit + vector<string>{ "--exemplar-sample-nums", bad }, err );
    check_error( sm_peak_fit + vector<string>{ "--back-sub-file", "b.n42", "--background-sample-nums", bad }, err );
  }

  // Used to put every one of the numbers into memory
  check_error( sm_peak_fit + vector<string>{ "--exemplar-sample-nums", "1-2000000000" }, err );
}//BOOST_AUTO_TEST_CASE( SampleNumbers )


/** The energy calibration of the exemplar can only be used, for the background too, if there is an exemplar. */
BOOST_AUTO_TEST_CASE( ExemplarEnergyCalNeedsExemplar )
{
  const vector<string> all_peaks{ "--batch-peak-fit", "--fit-all-peaks", "--input-file", "no_such_input.n42", "--back-sub-file", "no_such_background.n42" };
  const string err = "exemplar spectrum file path";
  check_no_error( all_peaks, err );
  check_error( all_peaks + vector<string>{ "--use-exemplar-energy-cal" }, err );
  check_error( all_peaks + vector<string>{ "--use-exemplar-energy-cal-for-background" }, err );
}//BOOST_AUTO_TEST_CASE( ExemplarEnergyCalNeedsExemplar )


BOOST_AUTO_TEST_CASE( DetEffSynonyms )
{
  vector<vector<string>> modes{ sm_act_fit };
#if( USE_REL_ACT_TOOL )
  modes.push_back( sm_iso_fit );
#endif

  for( const vector<string> &mode : modes )
  {
    BOOST_TEST_CONTEXT( mode[0] )
    {
      for( const string opt : { "--drf-file", "--det-eff-file" } )
        check_error( mode + vector<string>{ opt, "/no/such/file" }, "/no/such/file" );

      for( const string opt : { "--drf-name", "--det-eff-name" } )
        check_error( mode + vector<string>{ opt, "nosuchname" }, "nosuchname" );

      // An INI file can use either name, and does not replace what is on the command line.
      for( const string name : { "drf-file", "det-eff-file" } )
      {
        const IniFile ini( name + " = /ini/drf\n" );
        check_error( mode + vector<string>{ "--ini-file", ini.m_path }, "/ini/drf" );

        for( const string opt : { "--drf-file", "--det-eff-file" } )
        {
          const vector<string> args = mode + vector<string>{ "--ini-file", ini.m_path, opt, "/cl/drf" };
          check_error( args, "/cl/drf" );
          check_no_error( args, "/ini/drf" );
        }
      }//for( loop over option names in the INI file )
    }//BOOST_TEST_CONTEXT
  }//for( const vector<string> &mode : modes )
}//BOOST_AUTO_TEST_CASE( DetEffSynonyms )


BOOST_AUTO_TEST_CASE( IniFileActivityOptions )
{
  {
    const IniFile ini( "# A comment\n"
                       "peak-stat-threshold = 3\n"
                       "distance = not-a-distance\n" );
    check_error( sm_act_fit + vector<string>{ "--ini-file", ini.m_path }, "not a valid distance" );

    // The command line has precedence
    check_no_error( sm_act_fit + vector<string>{ "--ini-file", ini.m_path, "--distance", "50 cm" }, "distance" );

    // Activity options do not matter when fitting only peaks
    check_no_error( sm_peak_fit + vector<string>{ "--ini-file", ini.m_path }, "distance" );
  }

  {
    const string err = "must specify a background spectrum";
    const IniFile ini( "hard-background-subtract = true\n" );
    check_error( sm_act_fit + vector<string>{ "--ini-file", ini.m_path }, err );
    check_no_error( sm_peak_fit + vector<string>{ "--ini-file", ini.m_path }, err );
  }

  // Peak options are used by both modes.
  {
    const IniFile ini( "exemplar-sample-nums = abc\n" );
    check_error( sm_act_fit + vector<string>{ "--ini-file", ini.m_path }, "Invalid sample number" );
    check_error( sm_peak_fit + vector<string>{ "--ini-file", ini.m_path }, "Invalid sample number" );
  }
}//BOOST_AUTO_TEST_CASE( IniFileActivityOptions )


// A setting that can not be read ends the run, rather than all the settings being skipped.
BOOST_AUTO_TEST_CASE( BadIniFile )
{
  vector<vector<string>> modes{ sm_peak_fit, sm_act_fit };
#if( USE_REL_ACT_TOOL )
  modes.push_back( sm_iso_fit );
#endif

  // An option of a mode that is not being used is not an error, since one file can be used for all modes.
  const IniFile bad( "print = not-a-bool\n" ), good( "print = false\ndistance = 25 cm\nfwhm-form = Gadras\n" );

  for( const vector<string> &mode : modes )
  {
    BOOST_TEST_CONTEXT( mode[0] )
    {
      for( const string path : { bad.m_path, string("/no/such/file.ini") } )
      {
        const Result r = run( mode + vector<string>{ "--ini-file", path } );
        BOOST_CHECK_EQUAL( r.code, 1 );
        BOOST_CHECK_MESSAGE( SpecUtils::icontains( r.err, "reading INI file" )
                             && SpecUtils::icontains( r.err, path ), "Unexpected error: " << r.err );

        // It should not have gone on to the analysis
        BOOST_CHECK( !SpecUtils::icontains( r.err, "Error performing batch" ) );
        BOOST_CHECK( !SpecUtils::icontains( r.out, "Done with batch processing" ) );
      }

      const Result r = run( mode + vector<string>{ "--ini-file", good.m_path } );
      BOOST_CHECK( !SpecUtils::icontains( r.err, "INI file" ) );
      BOOST_CHECK( SpecUtils::icontains( r.out, "Using settings from" ) );
    }//BOOST_TEST_CONTEXT
  }//for( const vector<string> &mode : modes )
}//BOOST_AUTO_TEST_CASE( BadIniFile )


// One bad file of many is skipped, but a command that gives no result at all has failed
BOOST_AUTO_TEST_CASE( ExitCodeOfUnusableInput )
{
  const string root = SpecUtils::parent_path( InterSpec::staticDataDirectory() );
  const string spectrum = SpecUtils::append_path( root, "example_spectra/background_20100317.n42" );
  BOOST_REQUIRE_MESSAGE( SpecUtils::is_file( spectrum ), spectrum );

  vector<vector<string>> modes{ sm_peak_fit, sm_act_fit + vector<string>{ "--exemplar", spectrum } };
#if( USE_REL_ACT_TOOL )
  const string config = SpecUtils::append_path( root, "target/testing/test_data/RelActAutoBatch/Eu152"
                                                      "/isotopics_by_nuclides_Eu152_Unshielded_releff.xml" );
  BOOST_REQUIRE_MESSAGE( SpecUtils::is_file( config ), config );
  modes.push_back( { "--batch-iso-from-nucs", "--rel-eff-config-file", config } );
#endif

  const IniFile not_a_spectrum( "Not a spectrum file\n" );
  const string missing = "/no/such/input.n42", err = "None of the input files could be analyzed";

  for( const vector<string> &mode : modes )
  {
    BOOST_TEST_CONTEXT( mode[0] )
      check_error( mode + vector<string>{ "--input-file", not_a_spectrum.m_path, missing }, err );
  }

  const Result r = run( sm_peak_fit + vector<string>{ "--input-file", missing, spectrum } );
  BOOST_CHECK_EQUAL( r.code, 0 );
  BOOST_CHECK_MESSAGE( SpecUtils::icontains( r.err, "Could not access '" + missing + "'" ), r.err );
}//BOOST_AUTO_TEST_CASE( ExitCodeOfUnusableInput )


// An option that no mode has, such as a misspelled one, is not silently ignored
BOOST_AUTO_TEST_CASE( UnknownOptions )
{
  vector<vector<string>> modes{ sm_peak_fit, sm_act_fit };
#if( USE_REL_ACT_TOOL )
  modes.push_back( sm_iso_fit );
#endif

  const IniFile misspelled( "back-sub-flie = background.n42\n" );

  // One INI file can be used for all the modes, so this has an option of each
  const IniFile all_modes( "peak-stat-threshold = 3\ndistance = 25 cm\nfwhm-form = Gadras\n" );

  for( const vector<string> &mode : modes )
  {
    BOOST_TEST_CONTEXT( mode[0] )
    {
      Result r = run( mode + vector<string>{ "--back-sub-flie", "background.n42" } );
      BOOST_CHECK_MESSAGE( SpecUtils::icontains( r.err, "back-sub-flie" ), "Command line: '" << r.err << "'" );

      r = run( mode + vector<string>{ "--back-sub-flie=background.n42" } );
      BOOST_CHECK_MESSAGE( SpecUtils::icontains( r.err, "back-sub-flie" ), "Command line, with '=': '" << r.err << "'" );

      r = run( mode + vector<string>{ "--ini-file", misspelled.m_path } );
      BOOST_CHECK_MESSAGE( SpecUtils::icontains( r.err, "back-sub-flie" ), "INI file: '" << r.err << "'" );

      r = run( mode + vector<string>{ "--ini-file", all_modes.m_path } );
      for( const string name : { "peak-stat-threshold", "distance", "fwhm-form" } )
        BOOST_CHECK_MESSAGE( !SpecUtils::icontains( r.err, name ), "INI file for all modes: '" << r.err << "'" );

      // The options of the program that starts the batch mode are given to it too
      r = run( mode + vector<string>{ "--docroot", "/some/dir", "--userdatadir=/other/dir", "--http-port", "8080" } );
      for( const string name : { "docroot", "userdatadir", "http-port" } )
        BOOST_CHECK_MESSAGE( !SpecUtils::icontains( r.err, name ), "Program options: '" << r.err << "'" );
    }//BOOST_TEST_CONTEXT
  }//for( const vector<string> &mode : modes )
}//BOOST_AUTO_TEST_CASE( UnknownOptions )


// Every option that the help of a mode lists can be given to the other modes too, in an INI file or on the command line
BOOST_AUTO_TEST_CASE( OptionsOfOtherModes )
{
  vector<string> modes{ "--batch-peak-fit", "--batch-act-fit" };
#if( USE_REL_ACT_TOOL )
  modes.push_back( "--batch-iso-from-nucs" );
#endif

  map<string,set<string>> options;
  for( const string &mode : modes )
  {
    istringstream help( run( { mode, "--help" } ).out );
    const std::regex option_regex( "^  (?:-\\w \\[ )?--([a-z0-9\\-]+).*" );
    std::smatch match;
    for( string line; getline( help, line ); )
    {
      if( line.size() < 1024 && std::regex_match( line, match, option_regex ) )
        options[mode].insert( match[1] );
    }
    BOOST_CHECK_GE( options[mode].size(), 25 );
    BOOST_CHECK( options[mode].count( "ini-file" ) && options[mode].count( "input-file" ) );
  }//for( const string &mode : modes )

  for( const string &mode : modes )
  {
    for( const string &other : modes )
    {
      string contents;
      vector<string> args{ mode };
      for( const string &name : options[other] )
      {
        if( options[mode].count( name ) )
          continue;
        contents += name + " = 5\n";
        args.insert( end(args), { "--" + name, "-5" } );
      }

      const IniFile ini( contents );
      for( const vector<string> &trial : { args, vector<string>{ mode, "--ini-file", ini.m_path } } )
      {
        const Result r = run( trial );
        BOOST_CHECK_MESSAGE( !SpecUtils::icontains( r.err, "argument error" ),
                             mode << ", with the options of " << other << ": " << r.err );
      }
    }//for( const string &other : modes )
  }//for( const string &mode : modes )
}//BOOST_AUTO_TEST_CASE( OptionsOfOtherModes )


// Values that no option uses are not silently ignored either
BOOST_AUTO_TEST_CASE( ValuesWithoutAnOption )
{
  for( const vector<string> &mode : { sm_peak_fit, sm_act_fit } )
  {
    for( const vector<string> &args : { vector<string>{ "--exemplar", "a.n42", "b.n42" },
                                        vector<string>{ "--exemplar=a.n42", "b.n42" } } )
      check_error( mode + args, "'b.n42' was given without an option" );
    check_error( vector<string>{ mode[0], "b.n42" }, "'b.n42' was given without an option" );
    check_error( mode + vector<string>{ "-x" }, "unknown option '-x'" );
  }
  check_error( sm_act_fit + vector<string>{ "--drf-file", "a.csv", "b.n42" }, "'b.n42' was given without an option" );

  // Not used by the options of another mode, or of the program, either
  for( const vector<string> &args : { vector<string>{ "--docroot=/some/dir", "b.n42" }, vector<string>{ "--docroot", "/some/dir", "b.n42" },
                                      vector<string>{ "--distance", "25 cm", "b.n42" }, vector<string>{ "--use-bq", "b.n42" } } )
    check_error( sm_peak_fit + args, "'b.n42' was given without an option" );
  check_error( sm_peak_fit + vector<string>{ "--use-bq", "-back-sub-file", "b.n42" }, "unknown option '-back-sub-file'" );
  check_error( { "--batch-peak-fit", "no", "--fit-all-peaks" }, "'no' was given without an option" );

  // These are fine: several values, a switch with a value, the start of a name, a negative number, and an empty value
  const string err = "argument error";
  for( const string mode : { "--batch-peak-fit", "--batch-act-fit" } )
  {
    check_no_error( { mode, "--input-file", "a.n42", "b.n42", "--fit-all", "true", "--out-di", "/some/dir" }, err );
    check_no_error( { mode, "true", "--peak-stat-thresh", "-1.5", "--dist", "25 cm", "-c", "wt.xml", "" }, err );

    // Values that look like an option
    check_no_error( { mode, "--peak-stat-threshold", "-.5", "--drf-name", "-my det", "--docroot", "-dir" }, err );
    check_no_error( { mode, "--exemplar", "-a.n42", "--input-file", "-x.n42", "--out-dir", "-out" }, err );

    // The switches can be given any of the boolean values
    for( const string value : { "1", "yes", "on", "TRUE" } )
      check_no_error( { mode, value, "--use-bq", value, "--fit-all-peaks", value }, err );
    check_no_error( { mode, "--use-bq", "no", "--print", "off" }, err );
  }

#if( USE_REL_ACT_TOOL )
  check_no_error( sm_iso_fit + vector<string>{ "--peak-stat-threshold", "-.5", "--drf-name", "-my det", "--distance", "-x" }, err );
  check_no_error( { "--batch-iso-from-nucs", "yes", "--exemplar", "-a.n42", "--robust-solve", "on", "--use-bq", "yes" }, err );
#endif
}//BOOST_AUTO_TEST_CASE( ValuesWithoutAnOption )


// One dash is enough to ask for the help, even though "-help" is read as the one-letter options "-h" and "-e"
BOOST_AUTO_TEST_CASE( HelpWithOneDash )
{
  vector<string> modes{ "--batch-peak-fit", "--batch-act-fit" };
#if( USE_REL_ACT_TOOL )
  modes.push_back( "--batch-iso-from-nucs" );
#endif

  const IniFile ini( "print = true\n" );

  for( const string &mode : modes )
  {
    for( const vector<string> &args : { vector<string>{ "--help" }, vector<string>{ "-h" }, vector<string>{ "-help" },
                                        vector<string>{ "-hi", ini.m_path }, vector<string>{ "-help", "--back-sub-flie", "b.n42" } } )
    {
      BOOST_TEST_CONTEXT( mode << " " << args[0] )
      {
        const Result r = run( vector<string>{ mode } + args );
        BOOST_CHECK_EQUAL( r.code, 0 );
        BOOST_CHECK_EQUAL( r.err, "" );
        BOOST_CHECK( SpecUtils::icontains( r.out, "Available command-line options" ) );
        BOOST_CHECK( SpecUtils::icontains( r.out, "--exemplar-sample-nums" ) );
        BOOST_CHECK_EQUAL( SpecUtils::icontains( r.out, "Using settings from '" + ini.m_path + "'" ), (args[0] == "-hi") );
      }//BOOST_TEST_CONTEXT
    }//for( loop over ways to ask for the help )
  }//for( const string &mode : modes )

  // The letters of a value of another option do not ask for the help
  const Result r = run( { "--batch-act-fit", "--fit-all-peaks", "--drf-name", "-hnosuchname" } );
  BOOST_CHECK_MESSAGE( SpecUtils::icontains( r.err, "-hnosuchname" ), "Unexpected error: " << r.err );
}//BOOST_AUTO_TEST_CASE( HelpWithOneDash )


// Some text editors, and spreadsheet programs, start a UTF-8 file with a byte-order mark
BOOST_AUTO_TEST_CASE( IniFileByteOrderMark )
{
  const string bom = "\xEF\xBB\xBF";
  for( const string start : { "", "# A comment\n", "\n" } )
  {
    BOOST_TEST_CONTEXT( "Starting with '" << start << "'" )
    {
      const IniFile ini( bom + start + "distance = not-a-distance\npeak-stat-threshold = 3\n" );
      check_error( sm_act_fit + vector<string>{ "--ini-file", ini.m_path }, "not a valid distance" );
    }
  }
}//BOOST_AUTO_TEST_CASE( IniFileByteOrderMark )


#if( !defined(_WIN32) )
// The loop over a range that ends with the largest integer must end too.  This is run in another process, since otherwise
//  it would fill up the memory.
BOOST_AUTO_TEST_CASE( LargestSampleNumber )
{
  for( const string range : { "2147483647", "2147483640-2147483646", "2147483640-2147483647" } )
  {
    const pid_t child = fork();
    BOOST_REQUIRE( child >= 0 );
    if( child == 0 )
    {
      signal( SIGXCPU, SIG_DFL );
      const struct rlimit cpu_seconds = { 2, 2 };
      setrlimit( RLIMIT_CPU, &cpu_seconds );
      const Result r = run( sm_peak_fit + vector<string>{ "--exemplar-sample-nums", range } );
      _exit( SpecUtils::icontains( r.err, "Invalid sample number" ) ? 1 : 0 );
    }

    int status = 0;
    BOOST_REQUIRE_EQUAL( waitpid( child, &status, 0 ), child );
    BOOST_CHECK_MESSAGE( WIFEXITED(status), "'" << range << "' did not finish; ended by signal " << WTERMSIG(status) );
    BOOST_CHECK_MESSAGE( !WIFEXITED(status) || (WEXITSTATUS(status) == 0), "'" << range << "' was refused" );
  }//for( const string range : ... )
}//BOOST_AUTO_TEST_CASE( LargestSampleNumber )
#endif //#if( !defined(_WIN32) )
