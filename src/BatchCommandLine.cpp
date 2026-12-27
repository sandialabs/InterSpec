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
#include <iostream>
#include <algorithm>

#include <boost/program_options.hpp>

#include "SpecUtils/Filesystem.h"
#include "SpecUtils/StringAlgo.h"

#include "InterSpec/AppUtils.h"
#include "InterSpec/PeakDef.h"
#include "InterSpec/BatchPeak.h"
#include "InterSpec/BatchSampleSelect.h"
#include "InterSpec/BatchActivity.h"
#include "InterSpec/InterSpecUser.h"
#include "InterSpec/UserPreferences.h"
#include "InterSpec/BatchCommandLine.h"
#include "InterSpec/BatchCascadeFactors.h"
#include "InterSpec/DetectorPeakResponse.h"
#if( USE_REL_ACT_TOOL )
#include "InterSpec/RelActCalc.h"
#include "InterSpec/RelActCalcAuto.h"
#include "InterSpec/BatchRelActAuto.h"
#endif

using namespace std;


namespace
{
  const char * const sm_none_succeeded_msg = "None of the input files could be analyzed.";


  set<int> sequenceStrToSampleNums( string fulltxt )
  {
    //Lets replace numbers seperated by spaces, to be seperated by commas.
    //  We cant do a simple replace of spaces to commas, and using a regex would
    //  require using a lookahead or behind, and I dont think boost supports that
    //  always.  Note that below while loop is a little ineficient, but whatever
    std::smatch mtch;
    std::regex expr( ".*(\\d\\s+\\d).*" );
    while( std::regex_match( fulltxt, mtch, expr ) )
      fulltxt[mtch[1].first - fulltxt.begin() + 1] = ',';
    
    //Using a sregex_token_iterator doesnt work for single digit numbers, ex
    //  '1 2 3 45 983 193'  will go to '1,2 3,45,983,193'
    //  std::regex expr( "\\d\\s+\\d" );
    //  for( std::sregex_token_iterator iter(fulltxt.begin(),fulltxt.end(),expr,0);
    //      iter != std::sregex_token_iterator(); ++iter )
    //    fulltxt[iter->first - fulltxt.begin()+1] = ',';
      
    vector<string> sampleranges;
    SpecUtils::split( sampleranges, fulltxt, "," );

    set<int> sampleNumToLoad;
    
    for( string textStr : sampleranges )
    {
      SpecUtils::trim( textStr );
      if( textStr.empty() )
        continue;

      try
      {
        std::smatch matches;
        std::regex range_expression( "(\\d+)\\s*(\\-|to|through)\\s*(\\d+)",
                                    std::regex::ECMAScript | std::regex::icase );
        if( std::regex_match( textStr, matches, range_expression ) )
        {
          string firstStr = string( matches[1].first, matches[1].second );
          string lastStr = string( matches[3].first, matches[3].second );

          int first = std::stoi( firstStr );
          int last = std::stoi( lastStr );
          if( last < first )
            std::swap( last, first );

          // No file has anywhere near this many samples, but all the numbers would be put in memory.
          if( (last - first) > 1000000 )
            throw runtime_error( "Range is too large" );

          for( int64_t i = first; i <= last; ++i )  // `last` can be the largest int
            sampleNumToLoad.insert( static_cast<int>(i) );
        }else
        {
          size_t num_chars = 0;
          const int sample = std::stoi( textStr, &num_chars );
          if( num_chars != textStr.size() )
            throw runtime_error( "Not just a number" );

          sampleNumToLoad.insert( sample );
        }//if( is sample range ) / else
      }catch( std::exception & )
      {
        throw runtime_error( "Invalid sample number: '" + textStr + "'" );
      }
    }//for( string textStr : sampleranges )
    
    return sampleNumToLoad;
  }//set<int> sequenceStrToSampleNums( string fulltxt )


  /** Changes option names that are synonyms to the main name of the option.

   With both names in the variables map, which value gets used would depend on alphabetical order, so the
   (empty) default of "drf-file" would replace the value given for "det-eff-file".
   */
  void use_main_option_names( boost::program_options::parsed_options &opts )
  {
    for( boost::program_options::option &opt : opts.options )
    {
      if( opt.string_key == "det-eff-file" )
        opt.string_key = "drf-file";
      else if( opt.string_key == "det-eff-name" )
        opt.string_key = "drf-name";
    }
  }//void use_main_option_names( parsed_options &opts )


  /** The options of the program itself, and of the batch modes that can use an INI file.

   A mode is given the whole command line of the program, and the same INI file can be used for all the modes, so the
   ones of these that a mode does not have are ignored.  Any other name is a mistake, such as a misspelled option.
   */
  const char * const ns_known_options[] = {
    // The program (see main.cpp and BatchMain.cpp)
    "help", "config", "docroot", "userdatadir", "static-data-dir", "http-port", "http-address", "llm-config-dir",
    "batch-peak-fit", "batch-act-fit", "batch-iso-from-nucs", "batch-cascade-factors",
    // batch-peak-fit and batch-act-fit
    "ini-file", "exemplar", "exemplar-sample-nums", "input-file", "fit-all-peaks", "refit-energy-cal",
    "use-exemplar-energy-cal", "use-exemplar-energy-cal-for-background", "peak-stat-threshold", "peak-shape-threshold",
    "write-n42-with-results", "overwrite-output-files", "peak-csv-output", "result-json-output", "concatenate-to-n42",
    "multi-sample-handling", "print", "out-dir", "back-sub-file", "background-sample-nums",
    "use-existing-background-peaks", "include-nonfit-peaks", "not-fit-peak-mda", "mda-confidence-level",
    "mda-side-channels", "mda-roi-num-fwhm", "file-report-template", "summary-report-template",
    "report-template-include-dir",
    // batch-act-fit
    "drf-file", "det-eff-file", "drf-name", "det-eff-name", "distance", "use-bq", "hard-background-subtract",
    // batch-iso-from-nucs, besides the ones above that it has too
    "rel-eff-config-file", "energy-cal-type", "background-subtract", "fwhm-form", "skew-type",
    "auto-profile-weak-mass-fractions", "profile-mass-fraction", "robust-solve"
  };//ns_known_options


  /** The ones of #ns_known_options that do not need a value; all except "help" can be given a boolean value. */
  const char * const ns_known_switches[] = {
    "help", "batch-peak-fit", "batch-act-fit", "batch-iso-from-nucs", "batch-cascade-factors",
    "fit-all-peaks", "refit-energy-cal", "use-exemplar-energy-cal", "use-exemplar-energy-cal-for-background",
    "write-n42-with-results", "overwrite-output-files", "peak-csv-output", "result-json-output", "concatenate-to-n42",
    "print", "use-existing-background-peaks", "use-bq", "hard-background-subtract", "auto-profile-weak-mass-fractions",
    "robust-solve"
  };//ns_known_switches


  /** Checks the parts of the command line that are not for the options of a mode; `opts` is what the mode made of it,
   using all of its options at once.  Nothing is checked if the help is asked for.

   Throws exception if there is an option that is not in #ns_known_options, or a value that no option takes.
   */
  void check_unused_arguments( const boost::program_options::parsed_options &opts )
  {
    // The help is all that will be shown.  Also, "-help" is read as "-h", followed by an "-e" that no mode has.
    for( const boost::program_options::option &opt : opts.options )
    {
      if( opt.string_key == "help" )
        return;
    }

    // The start of a name will do, the same as for the options of a mode
    const auto is_start_of = []( const string &name ){
      return [&name]( const char *known ){ return SpecUtils::starts_with( known, name.c_str() ); };
    };

    string other_option;  //the option before the value, if it is not one of this mode, and does not have its value yet
    for( const boost::program_options::option &opt : opts.options )
    {
      // The first of joined one-letter switches, like the "-a" of "-ab", does not have its text
      const string &name = opt.string_key, &txt = (opt.original_tokens.empty() ? name : opt.original_tokens[0]);
      const string prev_option = other_option;
      other_option.clear();

      const bool after_switch = !prev_option.empty()
                                && std::any_of( begin(ns_known_switches), end(ns_known_switches), is_start_of(prev_option) );

      // Values like "-.5", or "-my.csv", look like options
      const bool is_number = (name.size() == 2) && (name[0] == '-') && (name.find_first_of( "0123456789." ) == 1);
      const bool is_value = name.empty()
                            || (!prev_option.empty() && (is_number || ((name[0] == '-') && !after_switch)));
      if( is_value )
      {
        bool is_used = !prev_option.empty();
        if( after_switch && !is_number )
        {
          const auto is_txt = [&txt]( const char *word ){ return SpecUtils::iequals_ascii( txt, word ); };
          const auto yes = { "true", "yes", "on", "1" }, no = { "false", "no", "off", "0" };
          is_used = std::any_of( begin(yes), end(yes), is_txt )
                    || (!SpecUtils::starts_with( prev_option, "batch-" ) && std::any_of( begin(no), end(no), is_txt ));
        }

        if( !is_used && !txt.empty() )
          throw runtime_error( "'" + txt + "' was given without an option before it that can use it" );
        continue;
      }//if( a value, and not an option )

      if( !opt.unregistered )
        continue;

      const bool is_known = (name == "-h") || (name == "-c") || (name == "-i")
                            || std::any_of( begin(ns_known_options), end(ns_known_options), is_start_of(name) );
      if( !is_known )
        throw runtime_error( "unknown option '" + txt.substr( 0, txt.find('=') ) + "'" );

      if( opt.value.empty() )  // not like "--name=value"
        other_option = name;
    }//for( loop over the options, and the values that no option took )
  }//void check_unused_arguments( const parsed_options &opts )


  /** Adds the options in the INI file to `vm`; the ones already in it (e.g., from the command line) are kept.
   The options in #ns_known_options that are not in `desc` are ignored.

   Throws exception if the file, or the value of one of its options, can not be read, or it has an unknown option.
   */
  void store_ini_file( const string &path, const boost::program_options::options_description &desc,
                       boost::program_options::variables_map &vm )
  {
    try
    {
#ifdef _WIN32
      ifstream input( SpecUtils::convert_from_utf8_to_utf16( path ).c_str() );
#else
      ifstream input( path.c_str() );
#endif
      if( !input )
        throw runtime_error( "could not open file" );

      // Some text editors start a UTF-8 file with a byte-order mark, which is not part of the first option
      if( input.peek() == 0xEF )
        input.ignore( 3 );

      boost::program_options::parsed_options opts = boost::program_options::parse_config_file( input, desc, true );
      for( const boost::program_options::option &opt : opts.options )
      {
        if( opt.unregistered && (std::find( begin(ns_known_options), end(ns_known_options), opt.string_key ) == end(ns_known_options)) )
          throw runtime_error( "unknown option '" + opt.string_key + "'" );
      }

      use_main_option_names( opts );
      boost::program_options::store( opts, vm );
    }catch( std::exception &e )
    {
      throw runtime_error( "Error reading INI file '" + path + "': " + e.what() );
    }

    cout << "Using settings from '" << path << "'" << endl;
  }//void store_ini_file(...)

}//namespace

namespace BatchCommandLine
{

int run_batch_command( int argc, char **argv )
{
  namespace po = boost::program_options;
  
  unsigned term_width = AppUtils::terminal_width();
  unsigned min_description_length = ((term_width < 80u) ? term_width/2u : 40u);
  
  po::options_description cl_desc("Allowed batch options", term_width, min_description_length);
  cl_desc.add_options()
  ("batch-peak-fit", "Batch-fit peaks.")
  ("batch-act-fit", "Batch shielding/source fit.")
  ("batch-cascade-factors", "Efficiencies and cascade-summing corrections for a detector, geometry and nuclides.")
#if( USE_REL_ACT_TOOL )
  ("batch-iso-from-nucs", "Batch isotopics-by-nuclides (RelActCalcAuto) analysis.")
#endif
  ;
  
  po::variables_map cl_vm;
  try
  {
    po::parsed_options parsed_opts
    = po::command_line_parser(argc,argv)
      .allow_unregistered()
      .options(cl_desc)
      .run();
    
    po::store( parsed_opts, cl_vm );
    po::notify( cl_vm );
  }catch( std::exception &e )
  {
    std::cerr << "Command line argument error: " << e.what() << std::endl << std::endl;
    std::cout << cl_desc << std::endl;
    return 1;
  }//try catch
  
  bool successful = true;
  
  const bool batch_peak_fit = cl_vm.count("batch-peak-fit");
  const bool batch_act_fit = cl_vm.count("batch-act-fit");
  const bool batch_cascade_factors = cl_vm.count("batch-cascade-factors");
#if( USE_REL_ACT_TOOL )
  const bool batch_iso_from_nucs = cl_vm.count("batch-iso-from-nucs");
#else
  const bool batch_iso_from_nucs = false;
#endif

  const int num_subcommands = (batch_peak_fit ? 1 : 0)
                              + (batch_act_fit ? 1 : 0)
                              + (batch_cascade_factors ? 1 : 0)
                              + (batch_iso_from_nucs ? 1 : 0);

  // Has its own options and output, and stdout is its output - so nothing else is printed there
  //  (not even "Done with batch processing.").  See BatchCascadeFactors.h.
  if( batch_cascade_factors )
  {
    if( num_subcommands > 1 )
    {
      cerr << "You may specify only one of 'batch-peak-fit', 'batch-act-fit', 'batch-cascade-factors',"
              " and 'batch-iso-from-nucs'." << endl;
      return EXIT_FAILURE;
    }

    return BatchCascadeFactors::run( vector<string>( argv + 1, argv + argc ), cout, cerr );
  }//if( batch_cascade_factors )

  if( batch_peak_fit || batch_act_fit )
  {
    try
    {
      if( num_subcommands > 1 )
        throw std::runtime_error( "You may specify only one of 'batch-peak-fit', 'batch-act-fit',"
                                  " 'batch-cascade-factors', and 'batch-iso-from-nucs'." );
      
      bool output_stdout, fit_all_peaks, refit_energy_cal, write_n42_with_results;
      bool use_exemplar_energy_cal, use_exemplar_energy_cal_for_background;
      bool show_nonfit_peaks, overwrite_output_files, create_csv_output, create_json_output;
      bool use_existing_background_peaks, concatenate_to_n42;
      double peak_stat_threshold = 0.0, peak_hypothesis_threshold = 0.0;
      double mda_confidence_percent = 95.0;
#if( ALLOW_SPECIFY_MDA_ROI_WIDTH )
      double mda_roi_num_fwhm = BatchPeak::sm_default_mda_roi_num_fwhm;
#endif
      unsigned int mda_side_channels = 4;
      vector<std::string> input_files, report_templates, summary_report_templates;
      string ini_file_path, exemplar_path, output_path, exemplar_samples, background_sub_file, background_samples, template_include_dir;
      string multi_sample_handling_str, not_fit_peak_mda_str;
      
      po::options_description peak_cl_desc("Allowed batch peak-fit, and activity-fit options", term_width, min_description_length);
      peak_cl_desc.add_options()
      ("help,h",  "Produce help message")
      ("ini-file,i", po::value<std::string>(&ini_file_path)->default_value(""),
       "Path to INI file that can specify command line option defaults.\n"
       "(so you dont have to re-type things all the time)\n"
       "If not specified, will look for \"InterSpec_batch.ini\" in the current directory.")
      ("exemplar", po::value<std::string>(&exemplar_path),
       "File containing exemplar peaks, that will try to be fitted in the input spectra."
       " Can be a N42-2012 file save from InterSpec that contains peaks, or a peaks CSV file"
       " exported from the \"Peak Manager\" tab.  You must specify this file, unless you specify the"
       " 'fit-all-peaks' option to be true."
       )
      ("exemplar-sample-nums", po::value<std::string>(&exemplar_samples),
       "Only applicable if the exemplar file is an N42 file, and there are peaks for multiple"
       " sample numbers.  This string is interpreted similar to on the \"Spectrum Files\" tab,"
       " where a value such as \"1-3,8\" would use the peaks that were fit when samples 1,2,3, and 8"
       " where shown (e.g. summed for display), and peaks fit; usually you will just specify a"
       " single sample number though."
       )
      ("input-file", po::value<vector<std::string>>(&input_files)->multitoken(),
       "One or more spectrum files to fit peaks for.  If a directory, all files in it, recursively,"
       " will attempt to be used."
       )
      ("fit-all-peaks", po::value<bool>(&fit_all_peaks)->implicit_value(true)->default_value(false),
       "Instead of fitting for peaks in an exemplar file - all peaks in the spectrum will be fit for."
       )
      ("refit-energy-cal", po::value<bool>(&refit_energy_cal)->implicit_value(true)->default_value(false),
       "After initial peak fit, uses the those peaks (and their assigned nuclides) to adjust energy"
       " gain, then refits the peaks with the updated energy calibration."
       " If you are fitting for activity/shielding, this will also apply to the background file, if being used."
       )
      ("use-exemplar-energy-cal", po::value<bool>(&use_exemplar_energy_cal)->implicit_value(true)->default_value(false),
       "Use the exemplar N42 energy calibration with the input foreground files.\n"
       " If refit-energy-cal is specified true, then the exemplar energy cal will be used for"
       " initial fit, and then refined and peaks refit.\n"
       "Only applicable if N42 file is used for exemplar."
       )
      ("use-exemplar-energy-cal-for-background",
       po::value<bool>(&use_exemplar_energy_cal_for_background)->implicit_value(true)->default_value(false),
       "Use the exemplar N42 energy calibration for the background file.\n"
       "Only applicable if N42 file is used for exemplar."
       )
      ("peak-stat-threshold",
       po::value<double>(&peak_stat_threshold)->default_value(2.0),
       "The improvement to the Chi2 of a peak fit required, over just fitting the continuum, to the ROI.\n"
       "A negative or zero value indicates no requirement (and default, since we are asserting peak"
       " is likely in the spectrum for batch analysis), and for general peak searching, reasonable"
       " values are between ~1 (a weak peak) and ~5 (a significant peak)."
       )
      ("peak-shape-threshold",
       po::value<double>(&peak_hypothesis_threshold)->default_value(1.0),
       "Requirement for how compatible the ROI must be to Gaussian peaks + continuum.\n"
       "It is the ratio of the null hypothesis chi2 (continuum only, no Gaussian),"
       "to the test hypothesis (continuum + Gaussian) chi2.\n"
       "A reasonable values for this seems to be in the 1 to 5 range.\n"
       "A zero or negative value will mean no requirement, and also no"
       "'peak-stat-threshold' requirement."
       )
      ("write-n42-with-results", po::value<bool>(&write_n42_with_results)->implicit_value(true)->default_value(false),
       "Adds the fit peaks to the input spectrum file, and then saves as a N42."
       " For activity/shielding fits, the fit source/shielding model, and the detector response"
       " function used, are also added, so the file can be opened in InterSpec, or used as the"
       " exemplar of a later batch fit."
       " You must specify 'out-dir' if you specify this option; also, will refuse to overwrite"
       " existing files."
       )
      ("overwrite-output-files", po::value<bool>(&overwrite_output_files)->implicit_value(true)->default_value(false),
       "Allows overwriting output N42, CSV, or report files.  By default will not overwrite files."
       )
      ("peak-csv-output", po::value<bool>(&create_csv_output)->implicit_value(true)->default_value(true),
       "Output peak fit CSV."
       )
      ("result-json-output", po::value<bool>(&create_json_output)->implicit_value(true)->default_value(false),
       "Writes the JSON used to create the report templates, out to file."
       )
      ("concatenate-to-n42", po::value<bool>(&concatenate_to_n42)->implicit_value(true)->default_value(false),
       "Create a N42 file that has spectra and peaks fit from all input files."
       )
      ("multi-sample-handling", po::value<string>(&multi_sample_handling_str)->default_value("auto"),
       "How to handle input files that contain more than one candidate foreground spectrum"
       " (i.e., more than one sample number not marked background, intrinsic activity, or"
       " calibration).  Passthrough/search-mode files are never affected.\n\t"
       "\"auto\" - (default) previous behaviour; a file is skipped with a warning if which"
       " spectrum to use is ambiguous.\n\t"
       "\"each\" - analyze every candidate foreground sample separately, as if each was its own"
       " input file; output file names gain a \"_sampleN\" suffix.\n\t"
       "\"sum\" - sum all candidate foreground samples into a single spectrum and perform one"
       " analysis; output file names gain a \"_summed\" suffix."
       )
      ("print", po::value<bool>(&output_stdout)->implicit_value(true)->default_value(false),
       "Print results to stdout."
       )
      ("out-dir", po::value<string>(&output_path)->default_value(""),
       "The directory to write peak CSV files (and optionally) N42 files to; if empty, CSV files will not be written.")
      ("back-sub-file", po::value<string>(&background_sub_file)->default_value(""),
       "File to use as the background.\n"
       "For activity/shielding fits, you can use the 'hard-background-subtract' option to specify if background"
       " subtraction should be on a peak-by-peak basis, or if a live-time-normalized, hard-background-subtraction (e.g., channel-by-channel).\n"
       "For peak search, a live-time-normalized, hard-background-subtraction (currently must be single record), will always be performed.")
      ("background-sample-nums", po::value<std::string>(&background_samples),
       "The sample numbers from the background file to use; if left empty will try to determine, and fail if not unique.\n\t"
       "Only applicable if the background subtraction file is specified."
       )
      ("use-existing-background-peaks", po::value<bool>(&use_existing_background_peaks)->default_value(false)->implicit_value(true),
       "Uses the fit peaks of the specified background, rather than re-fitting peaks.\n\t"
       "Peaks from InterSpec must exist in the spectrum file, and this option can not be"
       " used with hard background subtract."
       )
      ("include-nonfit-peaks", po::value<bool>(&show_nonfit_peaks)->default_value(false),
       "Include peaks that are not fit into the output CSV peak results; these peaks will have a zero amplitude set."
       )
      ("not-fit-peak-mda", po::value<string>(&not_fit_peak_mda_str)->default_value("currie"),
       "How to compute the detection limit (MDA) of exemplar peaks that could not be fit.\n\t"
       "\"none\": do not compute detection limits.\n\t"
       "\"currie\": (default) the simple ISO 11929 gross-counts (Currie-style) limit.\n\t"
       "\"currie-and-decon\": additionally compute the deconvolution-style limit; this is"
       " considerably slower, as the peak shape is fit at a range of source strengths.\n"
       "Not applicable when the 'fit-all-peaks' option is used."
       )
      ("mda-confidence-level", po::value<double>(&mda_confidence_percent)->default_value(95.0),
       "The confidence level, in percent, used for the detection limits of peaks that could not"
       " be fit; must be greater than 50 and less than 100.  Ex. 95, 99, 68.27 (i.e., one sigma)."
       )
      ("mda-side-channels", po::value<unsigned int>(&mda_side_channels)->default_value(4),
       "The number of channels on each side of the peak region used to estimate the continuum,"
       " for the Currie-style detection limit; must be between 1 and 64."
       )
#if( ALLOW_SPECIFY_MDA_ROI_WIDTH )
      ("mda-roi-num-fwhm", po::value<double>(&mda_roi_num_fwhm)->default_value(BatchPeak::sm_default_mda_roi_num_fwhm),
       "The width of the peak region used for detection limits, in multiples of the peak FWHM;"
       " must be between 0.5 and 10.\n"
       "The default of 2.5 (i.e., the peak mean +-1.25 FWHM) is what ISO 11929:2010 recommends,"
       " and holds 99.7% of a Gaussian peak.  A narrower region admits less continuum, so can"
       " give a smaller limit, but note the calculation assumes the whole peak is inside the"
       " region - a 1.0 FWHM wide region holds only 76% of it, making the limit optimistic by"
       " about a third.  See the 'SignalFractionInRoi' value in the reports."
       )
#endif //ALLOW_SPECIFY_MDA_ROI_WIDTH
      ("file-report-template", po::value<vector<string>>(&report_templates)->multitoken(),
       "One or more spectrum report template files - for each input file, a report will be produced with each template specified."
       " You can also specify \"default\" (=txt+html), \"txt\", \"html\", or \"none\"."
       )
      ("summary-report-template", po::value<vector<string>>(&summary_report_templates)->multitoken(),
       "One or more template files used to provide a summary of all input files."
       " You can also specify \"default\" (=csv+html), \"csv\", \"html\", or \"none\"."
       )
      ("report-template-include-dir", po::value<string>(&template_include_dir)->default_value("default"),
       "A directory containing report templates; specifying this allows templates to include other templates."
       " You can also specify \"default\", or \"none\"; specifying anything removes standard report template directory."
       )
      ;
      
      
      bool use_bq = false, hard_background_sub = false;
      try
      {
        use_bq = UserPreferences::preferenceValue<bool>( "DisplayBecquerel", nullptr );
      }catch( std::exception &)
      {
        assert( 0 );
      }
      
      string drf_file, drf_name, distance_override;
      po::options_description activity_cl_desc("Activity-fit options", term_width, min_description_length);
      activity_cl_desc.add_options()
      ("drf-file",  po::value<string>(&drf_file)->default_value(""),
                    "Path to a file containing DRF to use (overrides DRF contained in exemplar N42 file)."
                    "  Synonym: --det-eff-file.")
      ("det-eff-file", po::value<string>(&drf_file),
                    "Synonym for --drf-file.")
      ("drf-name",  po::value<string>(&drf_name)->default_value(""),
                    "The name of a DRF to use; either within the file specified by 'drf-file'"
                    " (which may have multiple DRFs)"
                    ", or built-in, or in the 'drfs' folder of your InterSpec data folder "
                    "(overrides DRF contained in exemplar N42 file)."
                    "  Synonym: --det-eff-name.")
      ("det-eff-name", po::value<string>(&drf_name),
                    "Synonym for --drf-name.")
      ("distance", po::value<string>(&distance_override)->default_value(""),
                  "Optional distance, from the source center to the detector face, to override the"
                  " distance in the exemplar.\n\t"
                  "Can not be specified with fixed geometry detector responses.\n\t"
                  "Ex: 100cm, 3ft, 10meters, 3.1inches, '1.1 cm + 1in', etc.")
      ("use-bq", po::value<bool>(&use_bq)->default_value(use_bq)->implicit_value(true),
       "Whether to use Curies or Becquerels for displaying activity.")
      ("hard-background-subtract", po::value<bool>(&hard_background_sub)->default_value(false)->implicit_value(true),
       "When true, the live-time normalized background is subtracted, channel-by-channel, "
       "from the foreground, before fitting for peaks.")
      ;
      
      // The options are all parsed at once, so that the value of one is never taken for another option.
      po::options_description mode_desc;
      mode_desc.add( peak_cl_desc );
      if( batch_act_fit )
        mode_desc.add( activity_cl_desc );
      
      po::variables_map cl_vm;
      try
      {
        po::parsed_options parsed_opts
        = po::command_line_parser(argc,argv)
          .allow_unregistered()
          .options(mode_desc)
          .run();
        
        check_unused_arguments( parsed_opts );
        use_main_option_names( parsed_opts );
        po::store( parsed_opts, cl_vm );
        
        // The variables bound to options arent filled out until `po::notify(...)` is called, which
        //  cant happen until after the INI file has been read, so get the INI file path straight
        //  out of the parsed options.
        if( cl_vm.count("ini-file") )
          ini_file_path = cl_vm["ini-file"].as<string>();

        if( ini_file_path.empty() && SpecUtils::is_file("InterSpec_batch.ini") )
          ini_file_path = "InterSpec_batch.ini";
        
        if( !ini_file_path.empty() )
          store_ini_file( ini_file_path, mode_desc, cl_vm );
        
        po::notify( cl_vm );
      }catch( std::exception &e )
      {
        std::cerr << "Command line argument error: " << e.what() << std::endl << std::endl;
        std::cout << peak_cl_desc << std::endl;
        if( batch_act_fit )
          std::cout << activity_cl_desc << std::endl;
        return 1;
      }//try catch
      
      if( cl_vm.count("help") )
      {
        std::cout << "Available command-line options for batch peak or activity fitting are:\n";
        std::cout << peak_cl_desc << std::endl;
        if( batch_act_fit )
          std::cout << activity_cl_desc << std::endl;
        return 0;
      }//if( cl_vm.count("help") )
      
      set<int> exemplar_sample_nums;
      if( !exemplar_samples.empty() )
        exemplar_sample_nums = sequenceStrToSampleNums( exemplar_samples );
      
      // Expand directories to be files
      vector<string> expanded_input_files;
      for( const string &filename : input_files )
      {
        if( SpecUtils::is_directory(filename) )
        {
          const vector<string> subfiles = SpecUtils::recursive_ls(filename);
          expanded_input_files.insert( end(expanded_input_files), begin(subfiles), end(subfiles) );
        }else
        {
          expanded_input_files.push_back( filename );
        }
      }//for( string filename : input_files )
      
      
      set<int> background_sample_nums;
      if( !background_samples.empty() )
        background_sample_nums = sequenceStrToSampleNums( background_samples );
      
      if( !background_sample_nums.empty() && background_sub_file.empty() )
      {
        throw runtime_error( "You can not specify background sample numbers without specifying a background file" );
      }
      
      bool templates_contain_none = false, contain_not_none = false;
      for( const string &tmplt : report_templates )
      {
        templates_contain_none |= SpecUtils::iequals_ascii(tmplt, "none");
        contain_not_none |= !SpecUtils::iequals_ascii(tmplt, "none");
      }
      
      if( report_templates.empty() && (output_stdout || !output_path.empty()) )
        report_templates.push_back( "default" );
      
      if( summary_report_templates.empty() && (output_stdout || !output_path.empty()) )
        summary_report_templates.push_back( "default" );
      
      auto set_def = []( vector<string> &args, const vector<string> def_args ){
        const auto eq = []( const string &v ){ return SpecUtils::iequals_ascii(v, "default" ); };
        const size_t num_defaults = std::count_if( begin(args), end(args), eq);
        args.erase( std::remove_if( begin(args), end(args), eq), end(args) );
        if( num_defaults )
          args.insert( end(args), begin(def_args), end(def_args) );
        
        const auto want_none = [](const string &v){ return SpecUtils::iequals_ascii(v, "none"); };
        if( std::count_if( begin(args), end(args), want_none) )
          args.clear();
      };
      
      set_def( report_templates, {"txt", "html"} );
      set_def( summary_report_templates, {"csv", "html"} );
      
      if( contain_not_none && templates_contain_none )
        throw runtime_error( "You can not specify to use no report templates, and also specify to use other templates." );
      
      if( output_path.empty() && !summary_report_templates.empty() )
        throw runtime_error( "You must provide an output directory if specifying to use any templates for results." );
      
      if( hard_background_sub && background_sub_file.empty() )
        throw runtime_error( "You must specify a background spectrum when requesting a hard background subtract." );
      
      if( hard_background_sub && use_existing_background_peaks )
        throw runtime_error( "You can no use existing background peaks, and perform a hard background subtract." );
      
      if( use_existing_background_peaks && background_sub_file.empty() )
        throw runtime_error( "You must specify a background spectrum when requesting to use existing background peaks." );
      
      if( use_exemplar_energy_cal_for_background && background_sub_file.empty() )
        throw runtime_error( "You must specify a background spectrum when requesting to use exemplar energy calibration with background." );

      if( exemplar_path.empty() && !fit_all_peaks )
        throw runtime_error( "You must specify a exemplar spectrum file path, or the 'fit-all-peaks' option to be true." );

      if( (use_exemplar_energy_cal || use_exemplar_energy_cal_for_background) && exemplar_path.empty() )
        throw runtime_error( "You must specify a exemplar spectrum file path when specifying to use the exemplar energy calibration" );

      if( fit_all_peaks && refit_energy_cal )
        throw runtime_error( "You can not specify to fit for all peaks, and to refit energy calibration"
                             " (there are no nuclides associated with peaks when you fit for all peaks,"
                             " so energy recalibration is not possible)." );

      const string norm_background_path = SpecUtils::lexically_normalize_path(background_sub_file);
      const string norm_exemplar_path = SpecUtils::lexically_normalize_path(exemplar_path);
      if( (norm_background_path == norm_exemplar_path) && use_exemplar_energy_cal_for_background )
      {
        throw runtime_error( "You can not apply exemplar energy calibration to the background file,"
                            "when background file is the same as the exemplar (this could be a no-op,"
                            " but assuming an error in configuration)." );
      }
      
      boost::optional<double> distance_override_val;
      if( !distance_override.empty() )
      {
        double distance = -1.0;
        try
        {
          distance_override = PhysicalUnits::removeThousandsCommas( distance_override );
          
          // If no units specified, default to cm
          if( distance_override.find_first_not_of( " \t0123456789.eE+-\n" ) == string::npos )
            distance_override += " cm";
          
          distance = PhysicalUnits::stringToDistance( distance_override );
        }catch( std::exception & )
        {
          throw runtime_error( "The distance string ('" + distance_override
                              + "') is not a valid distance" );
        }
        
        if( distance <= 0.0 )
          throw runtime_error( "Distance can not be negative or zero." );
        
        distance_override_val = distance;
      }//if( !distance_override.empty() )
      
      BatchActivity::BatchActivityFitOptions options;  //derived from BatchPeak::BatchPeakFitOptions
      options.to_stdout = output_stdout;
      options.fit_all_peaks = fit_all_peaks;
      options.refit_energy_cal = refit_energy_cal;
      options.use_exemplar_energy_cal = use_exemplar_energy_cal;
      options.write_n42_with_results = write_n42_with_results;
      options.show_nonfit_peaks = show_nonfit_peaks;
      options.overwrite_output_files = overwrite_output_files;
      options.create_csv_output = create_csv_output;
      options.create_json_output = create_json_output;
      options.concatenate_to_n42 = concatenate_to_n42;
      options.multi_sample_handling
                = BatchSampleSelect::multi_sample_handling_from_str( multi_sample_handling_str );
      options.output_dir = output_path;
      options.background_subtract_file = background_sub_file;
      options.background_subtract_samples = background_sample_nums;
      options.use_existing_background_peaks = use_existing_background_peaks;
      options.use_exemplar_energy_cal_for_background = use_exemplar_energy_cal_for_background;
      options.peak_stat_threshold = peak_stat_threshold;
      options.peak_hypothesis_threshold = peak_hypothesis_threshold;

      options.not_fit_peak_mda = BatchPeak::not_fit_peak_mda_method_from_str( not_fit_peak_mda_str );

      if( (mda_confidence_percent <= 50.0) || (mda_confidence_percent >= 100.0) )
        throw runtime_error( "The 'mda-confidence-level' must be greater than 50, and less than 100." );

      if( (mda_side_channels < 1) || (mda_side_channels > 64) )
        throw runtime_error( "The 'mda-side-channels' must be between 1 and 64." );

#if( ALLOW_SPECIFY_MDA_ROI_WIDTH )
      if( (mda_roi_num_fwhm < 0.5) || (mda_roi_num_fwhm > 10.0) )
        throw runtime_error( "The 'mda-roi-num-fwhm' must be between 0.5 and 10." );
#endif

      options.mda_confidence_level = 0.01*mda_confidence_percent;
      options.mda_num_side_channels = mda_side_channels;
#if( ALLOW_SPECIFY_MDA_ROI_WIDTH )
      options.mda_roi_num_fwhm = mda_roi_num_fwhm;
#endif

      if( fit_all_peaks && (options.not_fit_peak_mda != BatchPeak::NotFitPeakMdaMethod::None) )
      {
        cerr << "Warning: 'not-fit-peak-mda' is not applicable when fitting for all peaks -"
                " no detection limits will be computed." << endl;
        options.not_fit_peak_mda = BatchPeak::NotFitPeakMdaMethod::None;
      }//if( fit_all_peaks && ... )

      options.use_bq = use_bq;
      options.report_templates = report_templates;
      options.summary_report_templates = summary_report_templates;
      options.template_include_dir = template_include_dir;
      options.distance_override = distance_override_val;
      options.hard_background_sub = hard_background_sub;
      
      size_t num_succeeded = 0;
      if( batch_peak_fit )
      {
        num_succeeded = BatchPeak::fit_peaks_in_files( exemplar_path, nullptr, exemplar_sample_nums, 
                                      expanded_input_files, {}, options );
      }//if( batch_peak_fit )
      
      if( batch_act_fit )
      {
        options.drf_override = BatchActivity::init_drf_from_name( drf_file, drf_name );
        num_succeeded = BatchActivity::fit_activities_in_files( exemplar_path, nullptr, exemplar_sample_nums,
                                               expanded_input_files, {}, options, nullptr );
      }//if( batch_act_fit )
      
      if( !num_succeeded )
        throw runtime_error( sm_none_succeeded_msg );
    }catch( std::exception &e )
    {
      successful = false;
      cerr << "Error performing batch analysis: " << e.what() << endl;
    }
  }
#if( USE_REL_ACT_TOOL )
  else if( batch_iso_from_nucs )
  {
    try
    {
      if( num_subcommands > 1 )
        throw std::runtime_error( "You may specify only one of 'batch-peak-fit', 'batch-act-fit',"
                                  " 'batch-cascade-factors', and 'batch-iso-from-nucs'." );

      string ini_file_path, exemplar_path, exemplar_samples;
      string out_dir, background_sub_file, background_samples;
      string template_include_dir;
      string rel_eff_config_file, drf_file, drf_name;
      string energy_cal_type_str, fwhm_form_str, skew_type_str;
      string background_subtract_str;
      string auto_profile_weak_mass_fractions_str;
      string robust_solve_str;
      vector<string> input_files, report_templates, summary_report_templates, profile_mass_fractions;
      bool to_stdout, write_n42_with_results, overwrite_output_files, create_json_output;
      string iso_multi_sample_handling_str;

      po::options_description iso_cl_desc("Allowed batch isotopics-by-nuclides options", term_width, min_description_length);
      iso_cl_desc.add_options()
      ("help,h", "Produce help message")
      ("ini-file,i", po::value<string>(&ini_file_path)->default_value(""),
        "Path to INI file with command-line option defaults.\n"
        "If not specified, will look for \"InterSpec_batch.ini\" in the current directory.")
      ("exemplar", po::value<string>(&exemplar_path)->default_value(""),
        "N42-2012 file with stored RelActCalcAuto state and (optionally) detector"
        " response function.  May be omitted if --rel-eff-config-file is supplied.")
      ("exemplar-sample-nums", po::value<string>(&exemplar_samples)->default_value(""),
        "Sample numbers in the exemplar file to use (e.g. \"1-3,8\")."
        " Usually a single sample number.")
      ("input-file", po::value<vector<string>>(&input_files)->multitoken(),
        "One or more spectrum files to analyse.  Directories are expanded recursively.")
      ("out-dir", po::value<string>(&out_dir)->default_value(""),
        "Directory to write reports to; if empty, no files are written.")
      ("overwrite-output-files", po::value<bool>(&overwrite_output_files)->implicit_value(true)->default_value(false),
        "Allow overwriting existing report files.")
      ("write-n42-with-results", po::value<bool>(&write_n42_with_results)->implicit_value(true)->default_value(false),
        "Currently a placeholder - reserved for future use.")
      ("result-json-output", po::value<bool>(&create_json_output)->implicit_value(true)->default_value(false),
        "Write the JSON used by the report templates to a file.")
      ("print", po::value<bool>(&to_stdout)->implicit_value(true)->default_value(false),
        "Print non-HTML rendered report templates to stdout.")
      ("multi-sample-handling", po::value<string>(&iso_multi_sample_handling_str)->default_value("auto"),
        "How to handle input files that contain more than one candidate foreground spectrum"
        " (i.e., more than one sample number not marked background, intrinsic activity, or"
        " calibration).  Passthrough/search-mode files are never affected.\n\t"
        "\"auto\" - (default) previous behaviour; a file is skipped with a warning if which"
        " spectrum to use is ambiguous.\n\t"
        "\"each\" - analyze every candidate foreground sample separately, as if each was its own"
        " input file; output file names gain a \"_sampleN\" suffix.\n\t"
        "\"sum\" - sum all candidate foreground samples into a single spectrum and perform one"
        " analysis; output file names gain a \"_summed\" suffix.")
      ("back-sub-file", po::value<string>(&background_sub_file)->default_value(""),
        "Path to a background spectrum file.  Overrides any background stored in the exemplar"
        " and forces background subtraction on.")
      ("background-sample-nums", po::value<string>(&background_samples)->default_value(""),
        "Sample numbers in the background file to use; only applicable if --back-sub-file"
        " is supplied.")
      ("file-report-template", po::value<vector<string>>(&report_templates)->multitoken(),
        "Per-file report template(s) - filename, absolute path, or shorthand"
        " (\"html\"/\"txt\"/\"json\"/\"default\"/\"none\").")
      ("summary-report-template", po::value<vector<string>>(&summary_report_templates)->multitoken(),
        "Summary report template(s) - same accepted values as --file-report-template.")
      ("report-template-include-dir", po::value<string>(&template_include_dir)->default_value("default"),
        "Directory containing report templates.  Special values \"default\" and \"none\".")
      ("rel-eff-config-file", po::value<string>(&rel_eff_config_file)->default_value(""),
        "Path to a stand-alone <RelActCalcAuto> XML file (e.g. exported from the GUI"
        " or written by hand) describing the rel-eff configuration.  When supplied,"
        " fully replaces the RelActAutoGuiState that would otherwise be loaded from"
        " the exemplar.")
      ("drf-file", po::value<string>(&drf_file)->default_value(""),
        "Path to a file containing a DRF to use (overrides any DRF inside the exemplar)."
        " Synonym: --det-eff-file.")
      ("det-eff-file", po::value<string>(&drf_file),
        "Synonym for --drf-file.")
      ("drf-name", po::value<string>(&drf_name)->default_value(""),
        "Name of a DRF to use (within --drf-file, built-in, or in the 'drfs' folder of"
        " your InterSpec data folder).  Synonym: --det-eff-name.")
      ("det-eff-name", po::value<string>(&drf_name),
        "Synonym for --drf-name.")
      ("energy-cal-type", po::value<string>(&energy_cal_type_str)->default_value(""),
        "Override the exemplar's energy-cal fit type.  One of \"none\", \"linear\", \"nonlinear\".")
      ("background-subtract", po::value<string>(&background_subtract_str)->default_value(""),
        "Override whether background subtraction is performed.  One of \"true\", \"false\".")
      ("fwhm-form", po::value<string>(&fwhm_form_str)->default_value(""),
        "Override the exemplar's FWHM form.  See RelActCalcAuto::FwhmForm for accepted values"
        " (e.g. \"Gadras\", \"Polynomial_2\", \"Berstein_4\").")
      ("skew-type", po::value<string>(&skew_type_str)->default_value(""),
        "Override the exemplar's peak skew type.  See PeakDef::SkewType for accepted values.")
      ("auto-profile-weak-mass-fractions",
       po::value<string>(&auto_profile_weak_mass_fractions_str)->implicit_value("true")->default_value(""),
        "Enable or disable automatic bounded profile-likelihood intervals for weak mass fractions."
        "  Only has effect together with --robust-solve; without it, automatic profiling is skipped"
        "  (an explicit --profile-mass-fraction request is always honored).")
      ("profile-mass-fraction", po::value<vector<string>>(&profile_mass_fractions)->composing(),
        "Always profile a nuclide mass fraction. Repeat for multiple values; accepts Nuclide or [curve:]Nuclide, where curve is a one-based index or configured name.")
      ("robust-solve", po::value<string>(&robust_solve_str)->implicit_value("true")->default_value(""),
        "Spend substantially more computation defending against a bad local minimum: run the"
        " deterministic multi-start basin search and compute automatic bounded profile-likelihood"
        " intervals for weak mass fractions.  Off by default because it can take a solve from"
        " seconds to many minutes.")
      ;

      try
      {
        po::parsed_options parsed_iso_opts
            = po::command_line_parser(argc,argv)
              .allow_unregistered()
              .options(iso_cl_desc)
              .run();
        check_unused_arguments( parsed_iso_opts );
        use_main_option_names( parsed_iso_opts );
        po::store( parsed_iso_opts, cl_vm );

        // The variables bound to options arent filled out until `po::notify(...)` is called, which
        //  cant happen until after the INI file has been read, so get the INI file path straight
        //  out of the parsed options.
        if( cl_vm.count("ini-file") )
          ini_file_path = cl_vm["ini-file"].as<string>();

        if( ini_file_path.empty() && SpecUtils::is_file("InterSpec_batch.ini") )
          ini_file_path = "InterSpec_batch.ini";

        if( !ini_file_path.empty() )
          store_ini_file( ini_file_path, iso_cl_desc, cl_vm );

        po::notify( cl_vm );
      }catch( std::exception &e )
      {
        std::cerr << "Command-line argument error: " << e.what() << std::endl << std::endl;
        std::cout << iso_cl_desc << std::endl;
        return 1;
      }

      if( cl_vm.count("help") )
      {
        std::cout << "Available command-line options for batch isotopics-by-nuclides analysis:\n";
        std::cout << iso_cl_desc << std::endl;
        return 0;
      }

      if( exemplar_path.empty() && rel_eff_config_file.empty() )
        throw runtime_error( "You must specify either --exemplar or --rel-eff-config-file." );

      if( input_files.empty() )
        throw runtime_error( "No input files specified." );

      // Expand directories
      vector<string> expanded_input_files;
      for( const string &f : input_files )
      {
        if( SpecUtils::is_directory(f) )
        {
          const vector<string> sub = SpecUtils::recursive_ls(f);
          expanded_input_files.insert( end(expanded_input_files), begin(sub), end(sub) );
        }else
        {
          expanded_input_files.push_back( f );
        }
      }

      set<int> exemplar_sample_nums;
      if( !exemplar_samples.empty() )
        exemplar_sample_nums = sequenceStrToSampleNums( exemplar_samples );

      set<int> background_sample_nums;
      if( !background_samples.empty() )
        background_sample_nums = sequenceStrToSampleNums( background_samples );
      if( !background_sample_nums.empty() && background_sub_file.empty() )
        throw runtime_error( "You can not specify background sample numbers without specifying --back-sub-file." );

      // Default to a sensible HTML report when output target is set but no template was given.
      if( report_templates.empty() && (to_stdout || !out_dir.empty()) )
        report_templates.push_back( "default" );
      if( summary_report_templates.empty() && (to_stdout || !out_dir.empty()) )
        summary_report_templates.push_back( "default" );

      auto resolve_default = [](vector<string> &args, const vector<string> &def_args){
        const auto eq = []( const string &v ){ return SpecUtils::iequals_ascii(v, "default"); };
        const size_t num_defaults = std::count_if( begin(args), end(args), eq );
        args.erase( std::remove_if( begin(args), end(args), eq), end(args) );
        if( num_defaults )
          args.insert( end(args), begin(def_args), end(def_args) );

        const auto want_none = [](const string &v){ return SpecUtils::iequals_ascii(v, "none"); };
        if( std::count_if( begin(args), end(args), want_none) )
          args.clear();
      };
      resolve_default( report_templates, {"html"} );
      resolve_default( summary_report_templates, {"html"} );

      if( out_dir.empty() && !summary_report_templates.empty() )
        throw runtime_error( "You must provide an output directory if specifying any summary report templates." );

      // Build options
      BatchRelActAuto::Options options;
      options.output_dir = out_dir;
      options.overwrite_output_files = overwrite_output_files;
      options.to_stdout = to_stdout;
      options.write_n42_with_results = write_n42_with_results;
      options.create_json_output = create_json_output;
      options.report_templates = report_templates;
      options.summary_report_templates = summary_report_templates;
      options.template_include_dir = template_include_dir;
      options.background_subtract_file = background_sub_file;
      options.background_subtract_samples = background_sample_nums;
      options.multi_sample_handling
            = BatchSampleSelect::multi_sample_handling_from_str( iso_multi_sample_handling_str );
      options.profile_mass_fractions = profile_mass_fractions;

      // DRF override (loaded via the same helper used by batch-act-fit)
      options.drf_override = BatchActivity::init_drf_from_name( drf_file, drf_name );

      // Rel-eff config (state) override
      if( !rel_eff_config_file.empty() )
        options.state_override = BatchRelActAuto::load_state_from_xml_file( rel_eff_config_file );

      // Scalar overrides
      if( !energy_cal_type_str.empty() )
      {
        const string lower = SpecUtils::to_lower_ascii_copy( energy_cal_type_str );
        if( lower == "none" || lower == "nofit" )
          options.energy_cal_type = RelActCalcAuto::EnergyCalFitType::NoFit;
        else if( lower == "linear" || lower == "linearfit" )
          options.energy_cal_type = RelActCalcAuto::EnergyCalFitType::LinearFit;
        else if( lower == "nonlinear" || lower == "nonlinearfit" )
          options.energy_cal_type = RelActCalcAuto::EnergyCalFitType::NonLinearFit;
        else
          throw runtime_error( "Invalid --energy-cal-type '" + energy_cal_type_str
                               + "'.  Use 'none', 'linear', or 'nonlinear'." );
      }

      if( !fwhm_form_str.empty() )
      {
        try
        {
          options.fwhm_form = RelActCalcAuto::fwhm_form_from_str( fwhm_form_str.c_str() );
        }catch( std::exception &e )
        {
          throw runtime_error( "Invalid --fwhm-form '" + fwhm_form_str + "': " + e.what() );
        }
      }

      if( !skew_type_str.empty() )
      {
        try
        {
          options.skew_type = PeakDef::skew_from_string( skew_type_str );
        }catch( std::exception &e )
        {
          throw runtime_error( "Invalid --skew-type '" + skew_type_str + "': " + e.what() );
        }
      }

      if( !background_subtract_str.empty() )
      {
        const string lower = SpecUtils::to_lower_ascii_copy( background_subtract_str );
        if( lower == "true" || lower == "1" || lower == "yes" || lower == "on" )
          options.background_subtract = true;
        else if( lower == "false" || lower == "0" || lower == "no" || lower == "off" )
          options.background_subtract = false;
        else
          throw runtime_error( "Invalid --background-subtract '" + background_subtract_str
                               + "'.  Use 'true' or 'false'." );
      }

      if( !auto_profile_weak_mass_fractions_str.empty() )
      {
        const string lower = SpecUtils::to_lower_ascii_copy( auto_profile_weak_mass_fractions_str );
        if( lower == "true" || lower == "1" || lower == "yes" || lower == "on" )
          options.auto_profile_weak_mass_fractions = true;
        else if( lower == "false" || lower == "0" || lower == "no" || lower == "off" )
          options.auto_profile_weak_mass_fractions = false;
        else
          throw runtime_error( "Invalid --auto-profile-weak-mass-fractions '"
                               + auto_profile_weak_mass_fractions_str + "'. Use 'true' or 'false'." );
      }

      if( !robust_solve_str.empty() )
      {
        const string lower = SpecUtils::to_lower_ascii_copy( robust_solve_str );
        if( lower == "true" || lower == "1" || lower == "yes" || lower == "on" )
          options.robust_solve = true;
        else if( lower == "false" || lower == "0" || lower == "no" || lower == "off" )
          options.robust_solve = false;
        else
          throw runtime_error( "Invalid --robust-solve '" + robust_solve_str
                               + "'. Use 'true' or 'false'." );
      }

      const size_t num_succeeded = BatchRelActAuto::run_in_files( exemplar_path, nullptr, exemplar_sample_nums,
                                     expanded_input_files, {}, options, nullptr );
      if( !num_succeeded )
        throw runtime_error( sm_none_succeeded_msg );
    }catch( std::exception &e )
    {
      successful = false;
      cerr << "Error performing batch isotopics-by-nuclides analysis: " << e.what() << endl;
    }
  }
#endif //USE_REL_ACT_TOOL
  else
  {
    successful = false;
    cerr << "Please specify one of 'batch-peak-fit', 'batch-act-fit', 'batch-cascade-factors',"
            " or 'batch-iso-from-nucs'" << endl;
  }//if( batch_peak_fit || batch_act_fit )
  

  cout << "Done with batch processing." << endl;
  
  return successful ? EXIT_SUCCESS : EXIT_FAILURE;
}//int run_batch_command( int argc, const char **argv )
  
  
}//namespace BatchCommandLine
