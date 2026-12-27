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
 */

// Must be defined before Windows.h (or any header that includes it) is included
#ifdef _WIN32
  #define WIN32_LEAN_AND_MEAN
  #include <winsock2.h>
  #include <windows.h>
#endif

#include "InterSpec_config.h"

#include <cmath>
#include <deque>
#include <algorithm>
#include <fstream>
#include <filesystem>
#include <memory>
#include <random>
#include <string>
#include <vector>
#include <filesystem>

#define BOOST_TEST_MODULE BatchPeakMda_suite
#include <boost/test/included/unit_test.hpp>


#include "SpecUtils/SpecFile.h"
#include "SpecUtils/Filesystem.h"
#include "SpecUtils/StringAlgo.h"
#include "SpecUtils/EnergyCalibration.h"

#include "SandiaDecay/SandiaDecay.h"

#include "InterSpec/PeakDef.h"
#include "InterSpec/PeakFit.h"
#include "InterSpec/SpecMeas.h"
#include "InterSpec/PeakFitLM.h"
#include "InterSpec/BatchPeak.h"
#include "InterSpec/BatchActivity.h"
#include "InterSpec/InterSpec.h"
#include "InterSpec/BatchInfoLog.h"
#include "InterSpec/PhysicalUnits.h"
#include "InterSpec/ReactionGamma.h"
#include "InterSpec/DetectionLimitCalc.h"
#include "InterSpec/DecayDataBaseServer.h"
#include "InterSpec/DetectorPeakResponse.h"
#include "InterSpec/GammaInteractionCalc.h"
#include "InterSpec/ShieldingSourceFitCalc.h"

using namespace std;
using namespace boost::unit_test;


namespace
{
/** Sets the static data directory, so `sandia.decay.xml` and friends can be found. */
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
    for( const char *d : { "data", "../data", "../../data", "../../../data" } )
    {
      if( SpecUtils::is_file( SpecUtils::append_path(d, "sandia.decay.xml") ) )
      {
        datadir = d;
        break;
      }
    }
  }//if( datadir.empty() )

  const string decay_file = SpecUtils::append_path( datadir, "sandia.decay.xml" );
  BOOST_REQUIRE_MESSAGE( SpecUtils::is_file(decay_file), "sandia.decay.xml not at '" << decay_file << "'" );
  BOOST_REQUIRE_NO_THROW( InterSpec::setStaticDataDirectory( datadir ) );
}//void set_data_dir()


const size_t sm_num_channels = 1024;
const float sm_channel_width = 2.0f;    //keV per channel
const float sm_live_time = 300.0f;      //seconds
const float sm_continuum_cps = 0.5f;    //counts per channel, per second
const double sm_fwhm = 8.0;             //keV; ~3 keV sigma

/** Returns the FWHM the synthetic spectrum peaks are made with. */
double peak_fwhm(){ return sm_fwhm; }


/** Builds a spectrum with a flat continuum, and Gaussian peaks of the requested areas. */
shared_ptr<SpecMeas> make_spec_meas( const vector<pair<double,double>> &energy_and_area,
                                     const double fwhm = sm_fwhm )
{
  auto counts = make_shared<vector<float>>( sm_num_channels, sm_continuum_cps*sm_live_time );

  auto cal = make_shared<SpecUtils::EnergyCalibration>();
  cal->set_polynomial( sm_num_channels, { 0.0f, sm_channel_width }, {} );

  const double sigma = fwhm / PhysicalUnits::fwhm_nsigma;

  for( const pair<double,double> &ea : energy_and_area )
  {
    for( size_t i = 0; i < sm_num_channels; ++i )
    {
      const double lower = cal->energy_for_channel( i );
      const double upper = cal->energy_for_channel( i + 1 );
      const double frac = 0.5*( erf( (upper - ea.first)/(sqrt(2.0)*sigma) )
                                - erf( (lower - ea.first)/(sqrt(2.0)*sigma) ) );
      (*counts)[i] += static_cast<float>( ea.second * frac );
    }
  }//for( const pair<double,double> &ea : energy_and_area )

  auto m = make_shared<SpecUtils::Measurement>();
  m->set_gamma_counts( counts, sm_live_time, sm_live_time );
  m->set_energy_calibration( cal );
  m->set_sample_number( 1 );
  m->set_detector_name( "Det1" );
  m->set_source_type( SpecUtils::SourceType::Foreground );

  auto answer = make_shared<SpecMeas>();
  answer->add_measurement( m, false );
  answer->cleanup_after_load();

  return answer;
}//shared_ptr<SpecMeas> make_spec_meas(...)


/** Returns a spectrum file with peaks at the requested energies set into it, so it can be used
 as an exemplar.  The peak amplitudes only matter for being non-zero.
 */
shared_ptr<SpecMeas> make_exemplar( const vector<double> &energies )
{
  vector<pair<double,double>> energy_and_area;
  for( const double energy : energies )
    energy_and_area.push_back( { energy, 5000.0 } );

  shared_ptr<SpecMeas> answer = make_spec_meas( energy_and_area );

  const double sigma = sm_fwhm / PhysicalUnits::fwhm_nsigma;

  deque<shared_ptr<const PeakDef>> peaks;
  for( const double energy : energies )
  {
    auto peak = make_shared<PeakDef>( energy, sigma, 5000.0 );
    peak->continuum()->setType( PeakContinuum::OffsetType::Linear );
    peak->continuum()->setRange( energy - 3.0*sigma, energy + 3.0*sigma );
    peaks.push_back( peak );
  }

  answer->setPeaks( peaks, answer->sample_numbers() );

  return answer;
}//shared_ptr<SpecMeas> make_exemplar(...)


/** Splits one line of CSV, honoring double-quoted fields; enough to check field counts. */
vector<string> split_csv_line( const string &line )
{
  vector<string> fields;
  string current;
  bool in_quote = false;

  for( size_t i = 0; i < line.size(); ++i )
  {
    const char c = line[i];
    // RFC 4180: a quote only opens a quoted field when it immediately follows the delimiter.
    //  A quote preceded by anything else (e.g. a space) is a literal character, and the field is
    //  NOT quoted - which is exactly the mistake this helper exists to catch.
    if( in_quote && (c == '"') && ((i + 1) < line.size()) && (line[i + 1] == '"') )
      current += line[++i];  //two quotes, in a quoted field, are for one
    else if( (c == '"') && (in_quote || current.empty()) )
      in_quote = !in_quote;
    else if( (c == ',') && !in_quote )
    {
      fields.push_back( current );
      current.clear();
    }else
    {
      current += c;
    }
  }//for( loop over characters )

  fields.push_back( current );

  return fields;
}//vector<string> split_csv_line( const string & )


/** The lines of `text` that are not blank, without spaces at their ends. */
vector<string> filled_lines( const string &text )
{
  vector<string> lines, answer;
  SpecUtils::split( lines, text, "\n" );
  for( string &line : lines )
  {
    SpecUtils::trim( line );
    if( !line.empty() )
      answer.push_back( line );
  }
  return answer;
}//filled_lines(...)


/** A copy of a supplied text or CSV template, in an include directory or the calculation log, is rendered with trim_blocks on,
 while the batch tools render the supplied ones with it off; both must give the same lines. */
void check_same_lines_with_trimming( const string &filename, const string &batch_text, const nlohmann::json &data )
{
  string trimmed;
  try
  {
    inja::Environment env = BatchInfoLog::get_default_inja_env( BatchInfoLog::default_template_dir() );
    trimmed = env.render_file( filename, data );
  }catch( std::exception &e )
  {
    BOOST_ERROR( "Failed to render '" << filename << "': " << e.what() );
  }

  const vector<string> expected = filled_lines( batch_text ), lines = filled_lines( trimmed );
  BOOST_CHECK( expected.size() > 5 );
  BOOST_TEST_CONTEXT( filename )
    BOOST_CHECK_EQUAL_COLLECTIONS( begin(lines), end(lines), begin(expected), end(expected) );
}//check_same_lines_with_trimming(...)


/** The template of the README that is in the code block after "Filename: `name`". */
string readme_template( const string &name )
{
  vector<char> contents;
  SpecUtils::load_file_data( SpecUtils::append_path( BatchInfoLog::default_template_dir(), "README.md" ).c_str(), contents );
  const string readme( begin(contents), end(contents) );
  const string start = "```jinja\n";
  const size_t name_pos = readme.find( "Filename: `" + name + "`" );
  const size_t start_pos = readme.find( start, name_pos );
  const size_t end_pos = readme.find( "\n```\n", start_pos );
  BOOST_REQUIRE_MESSAGE( (name_pos != string::npos) && (start_pos != string::npos) && (end_pos != string::npos), name );
  return readme.substr( start_pos + start.size(), end_pos + 1 - start_pos - start.size() );
}//readme_template(...)


/** Renders a template of the README like the calculation log does (`trim` is true), or as the batch tools do when given its path. */
string render_readme_template( const string &name, const nlohmann::json &data, const bool trim )
{
  try
  {
    inja::Environment env = BatchInfoLog::get_default_inja_env( "" );
    env.set_trim_blocks( trim );
    return env.render( readme_template( name ), data );
  }catch( std::exception &e )
  {
    BOOST_ERROR( "Failed to render '" << name << "' of the README: " << e.what() );
  }
  return "";
}//render_readme_template(...)


BatchPeak::BatchPeakFitOptions default_options()
{
  BatchPeak::BatchPeakFitOptions options;
  options.fit_all_peaks = false;
  options.to_stdout = false;
  options.refit_energy_cal = false;
  options.use_exemplar_energy_cal = false;
  options.write_n42_with_results = false;
  options.show_nonfit_peaks = false;
  options.overwrite_output_files = false;
  options.create_csv_output = false;
  options.create_json_output = false;
  options.concatenate_to_n42 = false;
  options.use_existing_background_peaks = false;
  options.use_exemplar_energy_cal_for_background = false;
  options.peak_stat_threshold = 2.0;
  options.peak_hypothesis_threshold = 1.0;
  options.template_include_dir = "none";

  return options;
}//BatchPeak::BatchPeakFitOptions default_options()


/** Runs a peak fit of `exemplar_energies` against a spectrum that only contains peaks at
 `present_energies`.
 */
BatchPeak::BatchPeakFitResult run_fit( const vector<double> &exemplar_energies,
                                       const vector<pair<double,double>> &present_energies,
                                       const BatchPeak::BatchPeakFitOptions &options,
                                       const double measurement_fwhm = sm_fwhm )
{
  const shared_ptr<SpecMeas> exemplar = make_exemplar( exemplar_energies );
  const shared_ptr<SpecMeas> measurement
                              = make_spec_meas( present_energies, measurement_fwhm );

  return BatchPeak::fit_peaks_in_file( "exemplar.n42", {}, exemplar, "input.n42", measurement,
                                       {}, options );
}//BatchPeak::BatchPeakFitResult run_fit(...)


/** A Poisson replica of a spectrum with a 661 keV peak of `area` counts on `continuum_per_channel`
 counts per channel; Knuth's product method on `std::mt19937`, so the draw is the same on every platform. */
shared_ptr<SpecMeas> sparse_spec_meas( const double area, const double continuum_per_channel, const unsigned seed )
{
  const shared_ptr<SpecMeas> noise_free = make_spec_meas( { { 661.0, area } } );
  const shared_ptr<const SpecUtils::Measurement> m0 = noise_free->measurements().front();

  std::mt19937 rng( seed );
  auto counts = make_shared<vector<float>>( *m0->gamma_counts() );
  for( float &c : *counts )
  {
    const double mean = (c - sm_continuum_cps*sm_live_time) + continuum_per_channel;
    const double limit = std::exp( -mean );
    double product = 1.0;
    int n = 0;
    for( ; n < 100000; ++n )
    {
      product *= (static_cast<double>( rng() ) + 0.5) / 4294967296.0;
      if( product <= limit )
        break;
    }
    c = static_cast<float>( n );
  }//for( float &c : *counts )

  auto m = make_shared<SpecUtils::Measurement>( *m0 );
  m->set_gamma_counts( counts, sm_live_time, sm_live_time );
  auto answer = make_shared<SpecMeas>();
  answer->add_measurement( m, false );
  answer->cleanup_after_load();
  return answer;
}//sparse_spec_meas(...)


/** Returns an energy calibration with `gain` keV per channel. */
shared_ptr<const SpecUtils::EnergyCalibration> linear_cal( const size_t num_channels, const float gain,
                                                           const bool as_lower_channel_energies = false )
{
  auto cal = make_shared<SpecUtils::EnergyCalibration>();
  if( as_lower_channel_energies )
  {
    vector<float> energies( num_channels + 1 );
    for( size_t i = 0; i < energies.size(); ++i )
      energies[i] = gain * i;
    cal->set_lower_channel_energy( num_channels, energies );
  }else
  {
    cal->set_polynomial( num_channels, { 0.0f, gain }, {} );
  }
  return cal;
}//linear_cal(...)


// The areas of the 661 keV peak in the tests of the background subtraction
const double sm_foreground_area = 20000.0, sm_background_area = 5000.0;

/** Returns the counts in the region of the 661 keV peak, after the background subtraction. */
double background_subtracted_area( const BatchPeak::BatchPeakFitResult &result )
{
  BOOST_REQUIRE( result.spectrum );
  return result.spectrum->gamma_integral( 641.0f, 681.0f );
}
}//namespace


/** Applying an energy calibration also moves the peaks of the file, once, however many samples are used. */
BOOST_AUTO_TEST_CASE( PropagateEnergyCal )
{
  for( const int num_samples : { 1, 2 } )
  {
    shared_ptr<SpecMeas> file = make_exemplar( { 661.0 } );
    const deque<shared_ptr<const PeakDef>> orig_peaks = *file->peaks( { 1 } );
    set<int> samples = { 1 };
    vector<set<int>> samples_with_peaks = { { 1 } };
    if( num_samples == 2 )
    {
      auto second = make_shared<SpecUtils::Measurement>( *file->measurements().front() );
      second->set_sample_number( 2 );
      file->add_measurement( second, true );
      samples.insert( 2 );
      samples_with_peaks = { { 1 }, { 2 }, { 1, 2 } };
      file->setPeaks( orig_peaks, { 2 } );
      file->setPeaks( orig_peaks, samples );
    }//if( num_samples == 2 )

    shared_ptr<SpecUtils::Measurement> spec = file->sum_measurements( samples, file->detector_names(), nullptr );
    BatchPeak::propagate_energy_cal( linear_cal( sm_num_channels, 1.5f*sm_channel_width ), spec, file, samples );

    BOOST_CHECK_CLOSE( spec->gamma_energy_max(), 1.5*sm_channel_width*sm_num_channels, 0.001 );
    for( const shared_ptr<const SpecUtils::Measurement> &m : file->measurements() )
      BOOST_CHECK_CLOSE( m->gamma_energy_max(), 1.5*sm_channel_width*sm_num_channels, 0.001 );
    for( const set<int> &peak_samples : samples_with_peaks )
    {
      BOOST_REQUIRE_EQUAL( file->peaks( peak_samples )->size(), 1 );
      BOOST_CHECK_CLOSE( file->peaks( peak_samples )->front()->mean(), 1.5*661.0, 0.01 );
    }
  }//for( const int num_samples : { 1, 2 } )
}//BOOST_AUTO_TEST_CASE( PropagateEnergyCal )


/** Lower channel energies can be used for a spectrum with fewer channels, but not for one with more. */
BOOST_AUTO_TEST_CASE( PropagateLowerChannelEnergies )
{
  shared_ptr<SpecMeas> file = make_spec_meas( {} );
  auto spec = make_shared<SpecUtils::Measurement>( *file->measurements().front() );
  BOOST_CHECK_THROW( BatchPeak::propagate_energy_cal( linear_cal( sm_num_channels/2, 3.0f, true ), spec, file, { 1 } ), std::exception );

  BatchPeak::propagate_energy_cal( linear_cal( 2*sm_num_channels, 3.0f, true ), spec, file, { 1 } );
  for( const shared_ptr<const SpecUtils::Measurement> m : { shared_ptr<const SpecUtils::Measurement>(spec), file->measurements().front() } )
  {
    BOOST_CHECK( m->energy_calibration_model() == SpecUtils::EnergyCalType::LowerChannelEdge );
    BOOST_CHECK_EQUAL( m->num_gamma_channels(), sm_num_channels );
    BOOST_CHECK_CLOSE( m->gamma_energy_max(), 3.0f*sm_num_channels, 0.001f );
  }
}//BOOST_AUTO_TEST_CASE( PropagateLowerChannelEnergies )


/** The energy calibration of the exemplar is used for the background, if asked for. */
BOOST_AUTO_TEST_CASE( BackgroundUsesExemplarEnergyCal )
{
  set_data_dir();
  const shared_ptr<SpecMeas> exemplar = make_exemplar( { 661.0 } );

  for( const bool fit_all_peaks : { false, true } )
  {
    for( const int num_records : { 1, 2 } )
    {
      // The background has the same peak, but its file gives half of the energy for each channel
      auto background = make_spec_meas( { { 661.0, sm_background_area } } );
      background->set_energy_calibration( linear_cal( sm_num_channels, 0.5f*sm_channel_width ), background->measurements().front() );
      if( num_records == 2 )
      {
        auto second = make_shared<SpecUtils::Measurement>( *background->measurements().front() );
        second->set_sample_number( 2 );
        background->add_measurement( second, true );
      }

      BatchPeak::BatchPeakFitOptions options = default_options();
      options.fit_all_peaks = fit_all_peaks;
      options.use_exemplar_energy_cal_for_background = true;
      options.cached_background_subtract_spec = background;
      options.background_subtract_samples = { 1 };

      if( fit_all_peaks ) //There is no calibration to use, which has to be an error, and not a crash
        BOOST_CHECK_THROW( BatchPeak::fit_peaks_in_file( "", {}, nullptr, "input.n42", make_spec_meas( {} ), {}, options ), std::exception );

      const BatchPeak::BatchPeakFitResult result
        = BatchPeak::fit_peaks_in_file( "exemplar.n42", {}, exemplar, "input.n42", make_spec_meas( { { 661.0, sm_foreground_area } } ), {}, options );
      BOOST_REQUIRE( result.success );
      BOOST_REQUIRE( result.background );
      BOOST_CHECK_CLOSE( result.background->gamma_energy_max(), sm_channel_width*sm_num_channels, 0.001f );
      BOOST_CHECK_CLOSE( background_subtracted_area( result ), sm_foreground_area - sm_background_area, 0.1 );
    }//for( const int num_records : { 1, 2 } )
  }//for( const bool fit_all_peaks : { false, true } )
}//BOOST_AUTO_TEST_CASE( BackgroundUsesExemplarEnergyCal )


/** A background that can not be used gives a warning, for a file with a single record too. */
BOOST_AUTO_TEST_CASE( UnusableBackground )
{
  set_data_dir();
  const shared_ptr<SpecMeas> exemplar = make_exemplar( { 661.0 } );
  const shared_ptr<const vector<float>> counts = make_spec_meas( { { 661.0, sm_background_area } } )->measurements().front()->gamma_counts();

  const auto fit_with_background = [&]( const shared_ptr<SpecUtils::Measurement> &m, const bool use_exemplar_cal ) {
    m->set_sample_number( 1 );
    BatchPeak::BatchPeakFitOptions options = default_options();
    options.use_exemplar_energy_cal_for_background = use_exemplar_cal;
    options.cached_background_subtract_spec = make_shared<SpecMeas>();
    options.cached_background_subtract_spec->add_measurement( m, false );
    return BatchPeak::fit_peaks_in_file( "exemplar.n42", {}, exemplar, "input.n42",
                                         make_spec_meas( { { 661.0, sm_foreground_area } } ), {}, options );
  };//fit_with_background

  for( const bool use_exemplar_cal : { false, true } )
  {
    auto neutron_only = make_shared<SpecUtils::Measurement>();
    neutron_only->set_neutron_counts( { 5.0f }, sm_live_time );
    const BatchPeak::BatchPeakFitResult neutron_result = fit_with_background( neutron_only, use_exemplar_cal );
    BOOST_CHECK( !neutron_result.success );
    BOOST_CHECK( !neutron_result.warnings.empty() );

    // Without an energy calibration, the background can only be used with the one of the exemplar
    auto no_cal = make_shared<SpecUtils::Measurement>();
    no_cal->set_gamma_counts( counts, sm_live_time, sm_live_time );
    const BatchPeak::BatchPeakFitResult no_cal_result = fit_with_background( no_cal, use_exemplar_cal );
    BOOST_CHECK_EQUAL( no_cal_result.success, use_exemplar_cal );
    BOOST_CHECK_EQUAL( no_cal_result.warnings.empty(), use_exemplar_cal );
    if( use_exemplar_cal )
      BOOST_CHECK_CLOSE( background_subtracted_area( no_cal_result ), sm_foreground_area - sm_background_area, 0.1 );
  }//for( const bool use_exemplar_cal : { false, true } )

  // Without a live time, the background is not scaled
  auto no_time = make_shared<SpecUtils::Measurement>();
  no_time->set_gamma_counts( counts, 0.0f, 0.0f );
  no_time->set_energy_calibration( linear_cal( sm_num_channels, sm_channel_width ) );
  const BatchPeak::BatchPeakFitResult no_time_result = fit_with_background( no_time, false );
  BOOST_CHECK( no_time_result.success );
  BOOST_CHECK_EQUAL( no_time_result.warnings.size(), 1 );
  BOOST_CHECK_CLOSE( background_subtracted_area( no_time_result ), sm_foreground_area - sm_background_area, 0.1 );
}//BOOST_AUTO_TEST_CASE( UnusableBackground )


/** Without a live time of the foreground, the background can not be scaled; this must not leave it out without a warning. */
BOOST_AUTO_TEST_CASE( ForegroundWithoutLiveTime )
{
  set_data_dir();
  const shared_ptr<SpecMeas> exemplar = make_exemplar( { 661.0 } );

  for( const float background_live_time : { 0.0f, sm_live_time } )
  {
    const auto without_time = make_spec_meas( { { 661.0, sm_foreground_area } } );
    const auto background = make_spec_meas( { { 661.0, sm_background_area } } );
    without_time->set_live_time( 0.0f, without_time->measurements().front() );
    background->set_live_time( background_live_time, background->measurements().front() );

    BatchPeak::BatchPeakFitOptions options = default_options();
    options.cached_background_subtract_spec = background;
    const BatchPeak::BatchPeakFitResult result
      = BatchPeak::fit_peaks_in_file( "exemplar.n42", {}, exemplar, "input.n42", without_time, {}, options );
    BOOST_CHECK_MESSAGE( !result.warnings.empty(), "No warning, for a background with a live time of " << background_live_time << " s" );
    if( result.success )
    {
      const double area = background_subtracted_area( result );
      BOOST_CHECK_MESSAGE( fabs( area - (sm_foreground_area - sm_background_area) ) < 0.01*sm_background_area,
                           "The region of the peak has " << area << " counts, instead of " << (sm_foreground_area - sm_background_area)
                           << ", with a background with a live time of " << background_live_time << " s" );
    }
  }//for( const float background_live_time : { 0.0f, sm_live_time } )
}//BOOST_AUTO_TEST_CASE( ForegroundWithoutLiveTime )


/** The N42 file that is written has the peaks that were fit, also when fitting all peaks, and not ones from before. */
BOOST_AUTO_TEST_CASE( WrittenN42HasFitPeaks )
{
  set_data_dir();
  const string dir = SpecUtils::temp_file_name( "batch_peaks_n42", SpecUtils::temp_dir() );
  std::filesystem::create_directories( dir );

  for( const bool fit_all_peaks : { false, true } )
  {
    for( const bool subtract_background : { false, true } )
    {
      for( const bool has_previous_peak : { false, true } )
      {
        const shared_ptr<SpecMeas> input = make_spec_meas( { { 661.0, 20000.0 }, { 1173.0, 10000.0 } } );
        if( has_previous_peak ) //of a region without a peak in the data
          input->setPeaks( *make_exemplar( { 900.0 } )->peaks( { 1 } ), input->sample_numbers() );

        BatchPeak::BatchPeakFitOptions options = default_options();
        options.fit_all_peaks = fit_all_peaks;
        options.write_n42_with_results = options.overwrite_output_files = true;
        options.output_dir = dir;
        if( subtract_background )
          options.cached_background_subtract_spec = make_spec_meas( {} );

        BatchPeak::BatchPeakFitSummary results;
        BatchPeak::fit_peaks_in_files( "exemplar.n42", make_exemplar( { 661.0, 1173.0 } ), {}, { "input.n42" }, { input }, options, &results );
        BOOST_REQUIRE_EQUAL( results.file_results.size(), 1 );
        const deque<shared_ptr<const PeakDef>> &fit_peaks = results.file_results.front().fit_peaks;
        BOOST_REQUIRE_GE( fit_peaks.size(), 2 );

        SpecMeas written;
        BOOST_REQUIRE( written.load_N42_file( SpecUtils::append_path( dir, "input.n42" ) ) );
        const auto written_peaks = written.peaks( written.sample_numbers() );
        string energies;
        for( const auto &p : (written_peaks ? *written_peaks : deque<shared_ptr<const PeakDef>>{}) )
          energies += " " + std::to_string( p->mean() );
        BOOST_CHECK_MESSAGE( written_peaks && (written_peaks->size() == fit_peaks.size())
                             && (fabs( written_peaks->front()->mean() - fit_peaks.front()->mean() ) < 0.1),
                             (fit_all_peaks ? "Fit all peaks" : "Exemplar peaks") << (subtract_background ? ", background subtracted" : "")
                             << (has_previous_peak ? ", input has a peak at 900 keV" : "") << ": fit " << fit_peaks.size()
                             << " peaks, but the file has the peaks:" << (energies.empty() ? string(" none") : energies) );
      }//for( const bool has_previous_peak : { false, true } )
    }//for( const bool subtract_background : { false, true } )
  }//for( const bool fit_all_peaks : { false, true } )

  std::error_code ec;
  std::filesystem::remove_all( dir, ec );
}//BOOST_AUTO_TEST_CASE( WrittenN42HasFitPeaks )


/** Text in a spectrum file that is not UTF-8 must not stop the analysis of the files. */
BOOST_AUTO_TEST_CASE( TextThatIsNotUtf8 )
{
  set_data_dir();

  const shared_ptr<SpecMeas> input = make_spec_meas( { { 661.0, 5000.0 } } );
  input->set_remarks( { "M\xFCnchen Boden 0.12 \xB5Sv/h" }, input->measurements().front() );
  input->set_remarks( { "Stra\xDF" "e" } );

  const string dir = SpecUtils::temp_file_name( "batch_not_utf8", SpecUtils::temp_dir() );
  BOOST_REQUIRE_EQUAL( SpecUtils::create_directory( dir ), 1 );
  BatchPeak::BatchPeakFitOptions options = default_options();
  options.output_dir = dir;
  options.create_json_output = true;
  options.template_include_dir = "default";
  options.report_templates = { "html" };
  options.summary_report_templates = { "html" };

  BatchPeak::BatchPeakFitSummary summary;
  BOOST_CHECK_NO_THROW( BatchPeak::fit_peaks_in_files( "Vergleich_f\xFCr_Cs137.n42", make_exemplar( { 661.0 } ), {}, { "a.n42", "b.n42" },
                                                       { input, make_spec_meas( { { 661.0, 5000.0 } } ) }, options, &summary ) );
  BOOST_CHECK_MESSAGE( summary.warnings.empty(), "Warning: " << (summary.warnings.empty() ? string() : summary.warnings.front()) );
  BOOST_REQUIRE_EQUAL( summary.file_json.size(), 2 );
  BOOST_CHECK( nlohmann::json::accept( summary.summary_json ) );

  vector<char> written_json;
  BOOST_CHECK_NO_THROW( SpecUtils::load_file_data( SpecUtils::append_path( dir, "a_results.json" ).c_str(), written_json ) );
  for( const string &json : { summary.file_json[0], string( begin(written_json), end(written_json) ) } )
  {
    nlohmann::json data;
    BOOST_REQUIRE_NO_THROW( data = nlohmann::json::parse( json.c_str() ) );
    BOOST_CHECK_EQUAL( data["foreground"]["SpectrumRemarks"].at( 0 ).get<string>(), "M\xC3\xBCnchen Boden 0.12 \xC2\xB5Sv/h" );
    BOOST_CHECK_EQUAL( data["foreground"]["RemarksInFile"].at( 0 ).get<string>(), "Stra\xC3\x9F" "e" );
  }

  for( const string &file : SpecUtils::ls_files_in_directory( dir ) )
    SpecUtils::remove_file( file );
  std::error_code ec;
  std::filesystem::remove( dir, ec );
}//BOOST_AUTO_TEST_CASE( TextThatIsNotUtf8 )


BOOST_AUTO_TEST_CASE( UnfitExemplarPeaksAreReported )
{
  set_data_dir();

  // The exemplar has peaks at 661 and 1173 keV, but only the 661 keV peak is in the spectrum.
  //  Before the fix to the shadowed `unused_exemplar_peaks`, `unfit_exemplar_peaks` was always
  //  empty on a successful fit, so `NotFitPeaks` never made it into any report.
  BatchPeak::BatchPeakFitOptions options = default_options();
  options.not_fit_peak_mda = BatchPeak::NotFitPeakMdaMethod::None;

  const BatchPeak::BatchPeakFitResult result = run_fit( {661.0, 1173.0}, {{661.0, 5000.0}}, options );

  BOOST_REQUIRE( result.success );
  BOOST_CHECK_EQUAL( result.exemplar_peaks.size(), 2 );

  BOOST_REQUIRE_EQUAL( result.fit_peaks.size(), 1 );
  BOOST_CHECK_CLOSE( result.fit_peaks.front()->mean(), 661.0, 1.0 );

  BOOST_REQUIRE_EQUAL( result.unfit_exemplar_peaks.size(), 1 );
  BOOST_CHECK_CLOSE( result.unfit_exemplar_peaks.front()->mean(), 1173.0, 1.0 );

  // Limits were turned off for this case
  BOOST_CHECK( result.not_fit_peak_mdas.empty() );
}//BOOST_AUTO_TEST_CASE( UnfitExemplarPeaksAreReported )


// A region ("data defined") peak of the exemplar has no FWHM, which made the analysis of every file fail
BOOST_AUTO_TEST_CASE( RegionPeakInExemplar )
{
  set_data_dir();

  const shared_ptr<SpecMeas> exemplar = make_exemplar( {661.0, 1173.0} );
  deque<shared_ptr<const PeakDef>> peaks = *exemplar->peaks( exemplar->sample_numbers() );
  const shared_ptr<PeakDef> region = make_shared<PeakDef>( *peaks[1] );
  region->m_type = PeakDef::DataDefined;
  region->continuum()->setRange( 1150.0, 1196.0 );
  region->continuum()->setParameters( 1173.0, vector<double>{ sm_continuum_cps*sm_live_time/sm_channel_width, 0.0 }, vector<double>{} );
  peaks[1] = region;
  exemplar->setPeaks( peaks, exemplar->sample_numbers() );

  // The areas of the exemplar are 5000
  const shared_ptr<SpecMeas> measurement = make_spec_meas( {{661.0, 2000.0}, {1173.0, 3000.0}} );
  BatchPeak::BatchPeakFitResult result;
  BOOST_REQUIRE_NO_THROW( result = BatchPeak::fit_peaks_in_file( "exemplar.n42", {}, exemplar, "input.n42", measurement, {}, default_options() ) );
  BOOST_REQUIRE( result.success );
  BOOST_REQUIRE_EQUAL( result.fit_peaks.size(), 2 );
  BOOST_CHECK_CLOSE( result.fit_peaks[0]->peakArea(), 2000.0, 5.0 );
  BOOST_CHECK( result.fit_peaks[1]->type() == PeakDef::DataDefined );
  BOOST_CHECK_CLOSE( result.fit_peaks[1]->peakArea(), 3000.0, 5.0 );

  // An exemplar with only a region peak, and with detection limits, which also go in the report
  exemplar->setPeaks( {region}, exemplar->sample_numbers() );
  BatchPeak::BatchPeakFitOptions options = default_options();
  options.not_fit_peak_mda = BatchPeak::NotFitPeakMdaMethod::Currie;
  BOOST_REQUIRE_NO_THROW( result = BatchPeak::fit_peaks_in_file( "exemplar.n42", {}, exemplar, "input.n42", measurement, {}, options ) );
  BOOST_REQUIRE_EQUAL( result.fit_peaks.size(), 1 );
  BOOST_CHECK_CLOSE( result.fit_peaks[0]->peakArea(), 3000.0, 5.0 );
  BOOST_REQUIRE_EQUAL( result.exemplar_peak_mdas.size(), 1 );
  BOOST_CHECK( result.exemplar_peak_mdas[0].peak_was_fit );
  nlohmann::json report;  //the width of the peak is in it too
  BOOST_CHECK_NO_THROW( BatchInfoLog::add_peak_fit_results_to_json( report, result ) );
}//BOOST_AUTO_TEST_CASE( RegionPeakInExemplar )


// A peak whose ROI goes to the end of the spectrum, or past it, is fit, and can be reported, also when the energy calibration
//  is given by channel edges
BOOST_AUTO_TEST_CASE( RoiToEndOfSpectrum )
{
  set_data_dir();

  const double end_energy = sm_num_channels*sm_channel_width, mean = end_energy - 6.0;
  const shared_ptr<SpecMeas> exemplar = make_exemplar( {661.0, mean} );
  const shared_ptr<PeakDef> last_peak = make_shared<PeakDef>( *exemplar->peaks( exemplar->sample_numbers() )->back() );

  for( const double roi_upper : { end_energy, end_energy + 5.0 } )
  {
    last_peak->continuum()->setRange( mean - 15.0, roi_upper );
    exemplar->setPeaks( { exemplar->peaks( exemplar->sample_numbers() )->front(), last_peak }, exemplar->sample_numbers() );

    for( const bool channel_edges : { false, true } )
    {
      const shared_ptr<SpecMeas> measurement = make_spec_meas( {{661.0, 2000.0}, {mean, 3000.0}} );
      if( channel_edges )
      {
        const shared_ptr<const SpecUtils::Measurement> m = measurement->measurements().at( 0 );
        const auto cal = make_shared<SpecUtils::EnergyCalibration>();
        cal->set_lower_channel_energy( m->num_gamma_channels(), *m->channel_energies() );
        measurement->set_energy_calibration( cal, m );
      }

      BOOST_TEST_CONTEXT( "ROI to " << roi_upper << " keV" << (channel_edges ? ", channel edges" : ", polynomial") )
      {
        BatchPeak::BatchPeakFitResult result;
        BOOST_REQUIRE_NO_THROW( result = BatchPeak::fit_peaks_in_file( "exemplar.n42", {}, exemplar, "input.n42", measurement, {}, default_options() ) );
        BOOST_REQUIRE_EQUAL( result.fit_peaks.size(), 2 );
        BOOST_CHECK_CLOSE( result.fit_peaks[1]->amplitude(), 3000.0, 5.0 );
        nlohmann::json report;
        BOOST_CHECK_NO_THROW( BatchInfoLog::add_peak_fit_results_to_json( report, result ) );
      }//BOOST_TEST_CONTEXT
    }//for( const bool channel_edges : { false, true } )
  }//for( const double roi_upper : ... )
}//BOOST_AUTO_TEST_CASE( RoiToEndOfSpectrum )


BOOST_AUTO_TEST_CASE( AllPeaksFitLeavesNoLimits )
{
  set_data_dir();

  BatchPeak::BatchPeakFitOptions options = default_options();

  const BatchPeak::BatchPeakFitResult result
        = run_fit( {661.0, 1173.0}, {{661.0, 5000.0}, {1173.0, 5000.0}}, options );

  BOOST_REQUIRE( result.success );
  BOOST_CHECK_EQUAL( result.fit_peaks.size(), 2 );
  BOOST_CHECK( result.unfit_exemplar_peaks.empty() );
  BOOST_CHECK( result.not_fit_peak_mdas.empty() );
}//BOOST_AUTO_TEST_CASE( AllPeaksFitLeavesNoLimits )


BOOST_AUTO_TEST_CASE( CurrieLimitMatchesDirectCalculation )
{
  set_data_dir();

  BatchPeak::BatchPeakFitOptions options = default_options();
  options.not_fit_peak_mda = BatchPeak::NotFitPeakMdaMethod::Currie;
  options.mda_confidence_level = 0.95;
  options.mda_num_side_channels = 4;

  const BatchPeak::BatchPeakFitResult result = run_fit( {661.0, 1173.0}, {{661.0, 5000.0}}, options );

  BOOST_REQUIRE( result.success );
  BOOST_REQUIRE_EQUAL( result.unfit_exemplar_peaks.size(), 1 );
  BOOST_REQUIRE_EQUAL( result.not_fit_peak_mdas.size(), 1 );

  const BatchPeak::NotFitPeakMda &mda = result.not_fit_peak_mdas.front();
  BOOST_CHECK( mda.exemplar_peak == result.unfit_exemplar_peaks.front() );
  BOOST_REQUIRE( mda.currie.computed );
  BOOST_CHECK( mda.currie.result_type == DetectionLimitCalc::PeakCurrieCheck::ResultType::NotDetected );

  // There should be no activity information for a plain peak fit
  BOOST_CHECK( !mda.has_activity );
  BOOST_CHECK( !mda.decon_attempted );

  // The limit should match a calculation done directly, with the same inputs
  DetectionLimitCalc::CurrieMdaInput input;
  input.spectrum = result.spectrum;
  input.gamma_energy = 1173.0f;
  input.roi_lower_energy = static_cast<float>( 1173.0 - 1.25*peak_fwhm() );
  input.roi_upper_energy = static_cast<float>( 1173.0 + 1.25*peak_fwhm() );
  input.num_lower_side_channels = 4;
  input.num_upper_side_channels = 4;
  input.detection_probability = 0.95;
  input.additional_uncertainty = 0.0f;

  const DetectionLimitCalc::CurrieMdaResult expected = DetectionLimitCalc::currie_mda_calc( input );

  BOOST_CHECK_CLOSE( mda.currie.result.decision_threshold, expected.decision_threshold, 0.01 );
  BOOST_CHECK_CLOSE( mda.currie.result.detection_limit, expected.detection_limit, 0.01 );
  BOOST_CHECK_CLOSE( mda.currie.result.upper_limit, expected.upper_limit, 0.01 );

  // A flat continuum of 150 counts/channel over ~10 channels; the limit should be a few hundred
  //  counts - a sanity check that we are not off by orders of magnitude.
  BOOST_CHECK( mda.currie.result.detection_limit > 10.0f );
  BOOST_CHECK( mda.currie.result.detection_limit < 1000.0f );

  // The description should be usable directly in a report
  BOOST_CHECK( mda.description.find("Not detected") != string::npos );
  BOOST_CHECK( mda.description.find("Lc") != string::npos );
  BOOST_CHECK( mda.description.find("95%") != string::npos );

  // ...and there should be a brief phrase, short enough for a table cell
  BOOST_CHECK_EQUAL( mda.currie.short_description, string("Less than Lc") );
}//BOOST_AUTO_TEST_CASE( CurrieLimitMatchesDirectCalculation )


BOOST_AUTO_TEST_CASE( ConfidenceLevelAndSideChannelsAreUsed )
{
  set_data_dir();

  BatchPeak::BatchPeakFitOptions options = default_options();
  options.not_fit_peak_mda = BatchPeak::NotFitPeakMdaMethod::Currie;
  options.mda_confidence_level = 0.99;
  options.mda_num_side_channels = 8;

  const BatchPeak::BatchPeakFitResult result = run_fit( {661.0, 1173.0}, {{661.0, 5000.0}}, options );

  BOOST_REQUIRE_EQUAL( result.not_fit_peak_mdas.size(), 1 );
  const BatchPeak::NotFitPeakMda &mda = result.not_fit_peak_mdas.front();

  BOOST_REQUIRE( mda.currie.computed );
  BOOST_CHECK_CLOSE( mda.currie.result.input.detection_probability, 0.99, 1.0E-6 );
  BOOST_CHECK_EQUAL( mda.currie.result.input.num_lower_side_channels, 8 );
  BOOST_CHECK_EQUAL( mda.currie.result.input.num_upper_side_channels, 8 );
  BOOST_CHECK( mda.description.find("99%") != string::npos );

  // A higher confidence level must give a larger limit
  BatchPeak::BatchPeakFitOptions ninety_five = options;
  ninety_five.mda_confidence_level = 0.95;
  const BatchPeak::BatchPeakFitResult result_95
        = run_fit( {661.0, 1173.0}, {{661.0, 5000.0}}, ninety_five );

  BOOST_REQUIRE_EQUAL( result_95.not_fit_peak_mdas.size(), 1 );
  BOOST_CHECK( result_95.not_fit_peak_mdas.front().currie.result.detection_limit
               < mda.currie.result.detection_limit );

  BOOST_CHECK( DetectionLimitCalc::confidence_level_str(0.95) == "95%" );
  BOOST_CHECK( DetectionLimitCalc::confidence_level_str(0.99) == "99%" );
}//BOOST_AUTO_TEST_CASE( ConfidenceLevelAndSideChannelsAreUsed )


BOOST_AUTO_TEST_CASE( RoiWidthOption )
{
  set_data_dir();

  // The fraction of a Gaussian inside a region of the given width, in FWHM
  BOOST_CHECK_CLOSE( DetectionLimitCalc::gaussian_fraction_in_roi(2.5), 0.996755, 0.01 );
  BOOST_CHECK_CLOSE( DetectionLimitCalc::gaussian_fraction_in_roi(2.0), 0.981468, 0.01 );
  BOOST_CHECK_CLOSE( DetectionLimitCalc::gaussian_fraction_in_roi(1.0), 0.760968, 0.01 );
  BOOST_CHECK( DetectionLimitCalc::gaussian_fraction_in_roi(0.0) == 0.0 );

  BatchPeak::BatchPeakFitOptions wide = default_options();
  wide.not_fit_peak_mda = BatchPeak::NotFitPeakMdaMethod::Currie;
  wide.mda_roi_num_fwhm = 2.5;  // the default

  BatchPeak::BatchPeakFitOptions narrow = wide;
  narrow.mda_roi_num_fwhm = 1.0;

  const BatchPeak::BatchPeakFitResult wide_result
        = run_fit( {661.0, 1173.0}, {{661.0, 5000.0}}, wide );
  const BatchPeak::BatchPeakFitResult narrow_result
        = run_fit( {661.0, 1173.0}, {{661.0, 5000.0}}, narrow );

  BOOST_REQUIRE_EQUAL( wide_result.not_fit_peak_mdas.size(), 1 );
  BOOST_REQUIRE_EQUAL( narrow_result.not_fit_peak_mdas.size(), 1 );

  const BatchPeak::NotFitPeakMda &w = wide_result.not_fit_peak_mdas.front();
  const BatchPeak::NotFitPeakMda &n = narrow_result.not_fit_peak_mdas.front();
  BOOST_REQUIRE( w.currie.computed && n.currie.computed );

  // The peak region should be the requested number of FWHM wide, centered on the peak
  const double fwhm = peak_fwhm();
  BOOST_CHECK_CLOSE( w.currie.result.input.roi_upper_energy - w.currie.result.input.roi_lower_energy,
                    2.5*fwhm, 0.1 );
  BOOST_CHECK_CLOSE( n.currie.result.input.roi_upper_energy - n.currie.result.input.roi_lower_energy,
                    1.0*fwhm, 0.1 );

  // Less continuum in the region means a smaller limit...
  BOOST_CHECK( n.currie.result.detection_limit < w.currie.result.detection_limit );

  // ...but the narrow region only holds part of the peak, which must be reported
  BOOST_CHECK_CLOSE( w.currie.signal_fraction_in_roi, 0.996755, 0.01 );
  BOOST_CHECK_CLOSE( n.currie.signal_fraction_in_roi, 0.760968, 0.01 );
  BOOST_CHECK_MESSAGE( n.description.find("holds only") != string::npos,
                      "Narrow-region caveat missing from: " << n.description );
  BOOST_CHECK_MESSAGE( w.description.find("holds only") == string::npos,
                      "Caveat should not appear at the default width: " << w.description );

  // Caveats belong at the end of the paragraph, after the result and any activity information
  BOOST_CHECK( n.description == (n.currie.result_summary + "  " + n.caveats) );
  BOOST_CHECK( n.currie.short_description == "Less than Lc" );

  // The width used, and the fraction of the peak it holds, must reach templates
  nlohmann::json data;
  BatchInfoLog::add_peak_fit_results_to_json( data, narrow_result );
  BatchInfoLog::add_peak_fit_options_to_json( data, narrow );

#if( ALLOW_SPECIFY_MDA_ROI_WIDTH )
  BOOST_CHECK_CLOSE( data["PeakFitOptions"]["MdaRoiNumFwhm"].get<double>(), 1.0, 1.0E-6 );
#else
  // The width isnt a user option, so it isnt reported as one
  BOOST_CHECK( !data["PeakFitOptions"].contains("MdaRoiNumFwhm") );
#endif

  const nlohmann::json &mda_json = data["NotFitPeaks"]["Peaks"][0]["Mda"];
  BOOST_CHECK_CLOSE( mda_json["SignalFractionInRoi"].get<double>(), 0.760968, 0.01 );
  BOOST_CHECK_CLOSE( mda_json["RoiWidth_keV"].get<double>(), fwhm, 0.1 );
}//BOOST_AUTO_TEST_CASE( RoiWidthOption )


BOOST_AUTO_TEST_CASE( PeakOffSpectrumGivesErrorResult )
{
  set_data_dir();

  // The spectrum starts at 0 keV, so a peak at 2 keV has no room for the lower side channels
  BatchPeak::BatchPeakFitOptions options = default_options();
  options.not_fit_peak_mda = BatchPeak::NotFitPeakMdaMethod::Currie;

  const BatchPeak::BatchPeakFitResult result = run_fit( {2.0, 661.0}, {{661.0, 5000.0}}, options );

  BOOST_REQUIRE( result.success );
  BOOST_REQUIRE_EQUAL( result.not_fit_peak_mdas.size(), 1 );

  const BatchPeak::NotFitPeakMda &mda = result.not_fit_peak_mdas.front();
  BOOST_CHECK( !mda.currie.computed );
  BOOST_CHECK( mda.currie.result_type == DetectionLimitCalc::PeakCurrieCheck::ResultType::Error );
  BOOST_CHECK( !mda.currie.error_message.empty() );
  BOOST_CHECK( mda.description.find("could not be computed") != string::npos );
  BOOST_CHECK_EQUAL( mda.currie.short_description, string("Not computed") );
}//BOOST_AUTO_TEST_CASE( PeakOffSpectrumGivesErrorResult )


BOOST_AUTO_TEST_CASE( DeconLimitInCounts )
{
  set_data_dir();

  BatchPeak::BatchPeakFitOptions options = default_options();
  options.not_fit_peak_mda = BatchPeak::NotFitPeakMdaMethod::CurrieAndDecon;

  const BatchPeak::BatchPeakFitResult result = run_fit( {661.0, 1173.0}, {{661.0, 5000.0}}, options );

  BOOST_REQUIRE_EQUAL( result.not_fit_peak_mdas.size(), 1 );
  const BatchPeak::NotFitPeakMda &mda = result.not_fit_peak_mdas.front();

  BOOST_CHECK( mda.decon_attempted );
  BOOST_CHECK( mda.decon_quantity_is_counts );
  BOOST_REQUIRE_MESSAGE( mda.decon_computed, "Deconvolution limit failed: " << mda.decon_error );
  BOOST_REQUIRE( mda.decon_result );
  BOOST_REQUIRE( mda.decon_result->foundUpperCl );

  // The two methods should agree to within a factor of a few
  const double currie_limit = mda.currie.result.upper_limit;
  const double decon_limit = mda.decon_result->upperLimit;
  cout << "DECON_DIAGNOSTIC_CASE,clean_flat," << currie_limit << ',' << decon_limit << ','
       << mda.decon_over_currie_ratio << ',' << mda.methods_disagree << '\n';
  BOOST_CHECK_MESSAGE( (decon_limit > 0.2*currie_limit) && (decon_limit < 5.0*currie_limit),
                      "Deconvolution limit of " << decon_limit << " counts is not comparable to the"
                      " Currie limit of " << currie_limit << " counts." );

  // This spectrum is an isolated Gaussian on a flat continuum - the case both methods model
  //  exactly - so the "these two disagree" diagnostic must not fire.  If it does here, the
  //  threshold is too tight to be useful on real data.
  BOOST_CHECK_CLOSE( mda.decon_over_currie_ratio, decon_limit/currie_limit, 0.01 );
  BOOST_CHECK_MESSAGE( !mda.methods_disagree,
                      "Methods flagged as disagreeing on a clean, isolated peak: decon/currie = "
                      << mda.decon_over_currie_ratio << " (" << mda.caveats << ")" );

  // Pin the absolute value.  The spectrum is deterministic and the peak width is exactly known,
  //  so this catches a change to the FWHM<->sigma conversion inside `decon_compute_peaks`
  //  (`sigma = fwhm/PhysicalUnits::fwhm_nsigma`); the loose ratio band above does not - reverting
  //  that constant to
  //  the old, wrong 2.634 moves this number by ~11% but keeps the ratio inside the band.
  //
  // 2026-08: moved from 74.51 to 81.51 when the deconvolution profile changed from a
  //  modified-Neyman chi-square (whose observed-count weights bias fitted counts low, and whose
  //  continuum was solved against a different, clipped objective) to a Poisson/Cash likelihood
  //  with the continuum profiled against that same likelihood.  The limit loosens by 9.4%, and
  //  decon/Currie moves from 0.780 to 0.853.
  BOOST_CHECK_CLOSE( decon_limit, 81.51, 3.0 );
}//BOOST_AUTO_TEST_CASE( DeconLimitInCounts )


BOOST_AUTO_TEST_CASE( DeconDiagnosticFlagsNonidealSpectra )
{
  set_data_dir();

  BatchPeak::BatchPeakFitOptions options = default_options();
  options.not_fit_peak_mda = BatchPeak::NotFitPeakMdaMethod::CurrieAndDecon;
  options.peak_stat_threshold = 1.0E9;
  options.peak_hypothesis_threshold = 1.0E9;

  struct Case
  {
    const char *name;
    double energy;
    double area;
    double fwhm;
  };

  // A broad hump is a reproducible curved-continuum surrogate; the displaced narrow peak is an
  // unmodelled interference.  Both are deliberately kept out of the accepted peak fit so the
  // batch detection-limit diagnostic sees them.
  const Case cases[] = {
    { "curved_continuum", 1173.0, 12000.0, 60.0 },
    { "interfering_peak", 1181.0, 6000.0, sm_fwhm }
  };

  for( const Case &test : cases )
  {
    const BatchPeak::BatchPeakFitResult result
                     = run_fit( {1173.0}, {{test.energy, test.area}}, options, test.fwhm );
    BOOST_REQUIRE_MESSAGE( result.success, "Batch fit failed for " << test.name );
    BOOST_REQUIRE_EQUAL( result.not_fit_peak_mdas.size(), 1 );
    const BatchPeak::NotFitPeakMda &mda = result.not_fit_peak_mdas.front();
    BOOST_REQUIRE_MESSAGE( mda.decon_computed, test.name << ": " << mda.decon_error );
    BOOST_REQUIRE( mda.decon_result && mda.decon_result->foundUpperCl );
    cout << "DECON_DIAGNOSTIC_CASE," << test.name << ',' << mda.currie.result.upper_limit << ','
         << mda.decon_result->upperLimit << ',' << mda.decon_over_currie_ratio << ','
         << mda.methods_disagree << '\n';
    BOOST_CHECK_MESSAGE( mda.methods_disagree,
                         test.name << " did not trigger the diagnostic; decon/currie="
                                   << mda.decon_over_currie_ratio );
  }
}//BOOST_AUTO_TEST_CASE( DeconDiagnosticFlagsNonidealSpectra )


BOOST_AUTO_TEST_CASE( DetectedButNotFitPeak )
{
  set_data_dir();

  // A peak that is present in the data, but which we make the fit reject by demanding an
  //  unreachable improvement to the chi2.
  BatchPeak::BatchPeakFitOptions options = default_options();
  options.not_fit_peak_mda = BatchPeak::NotFitPeakMdaMethod::Currie;
  options.peak_stat_threshold = 1000.0;
  options.peak_hypothesis_threshold = 1000.0;

  const BatchPeak::BatchPeakFitResult result
        = run_fit( {1173.0}, {{1173.0, 5000.0}}, options );

  BOOST_REQUIRE( result.success );
  BOOST_REQUIRE_EQUAL( result.unfit_exemplar_peaks.size(), 1 );
  BOOST_REQUIRE_EQUAL( result.not_fit_peak_mdas.size(), 1 );

  const BatchPeak::NotFitPeakMda &mda = result.not_fit_peak_mdas.front();
  BOOST_REQUIRE( mda.currie.computed );
  BOOST_CHECK( mda.currie.result_type == DetectionLimitCalc::PeakCurrieCheck::ResultType::Detected );
  BOOST_CHECK( mda.description.find("Signal present but peak not fit") != string::npos );
  BOOST_CHECK_EQUAL( mda.currie.short_description, string("Greater than Lc") );
}//BOOST_AUTO_TEST_CASE( DetectedButNotFitPeak )


BOOST_AUTO_TEST_CASE( JsonHasMdaOnlyForNotFitPeaks )
{
  set_data_dir();

  BatchPeak::BatchPeakFitOptions options = default_options();
  options.not_fit_peak_mda = BatchPeak::NotFitPeakMdaMethod::Currie;

  const BatchPeak::BatchPeakFitResult result = run_fit( {661.0, 1173.0}, {{661.0, 5000.0}}, options );
  BOOST_REQUIRE_EQUAL( result.not_fit_peak_mdas.size(), 1 );

  nlohmann::json data;
  BOOST_REQUIRE_NO_THROW( BatchInfoLog::add_peak_fit_results_to_json( data, result ) );
  BOOST_REQUIRE_NO_THROW( BatchInfoLog::add_peak_fit_options_to_json( data, options ) );

  BOOST_REQUIRE( data.contains("NotFitPeaks") );
  BOOST_CHECK_EQUAL( data["FitAllPeaks"].get<bool>(), false );
  BOOST_CHECK_EQUAL( data["AnyNotFitPeakMda"].get<bool>(), true );
  BOOST_CHECK_EQUAL( data["NotFitPeaks"]["HasMdas"].get<bool>(), true );

  const nlohmann::json &peak = data["NotFitPeaks"]["Peaks"][0];
  BOOST_REQUIRE( peak.contains("Mda") );
  BOOST_CHECK_EQUAL( peak["HasMda"].get<bool>(), true );

  const nlohmann::json &mda = peak["Mda"];
  BOOST_CHECK_EQUAL( mda["ResultType"].get<string>(), string("NotDetected") );
  BOOST_CHECK_EQUAL( mda["ShortDescription"].get<string>(), string("Less than Lc") );
  BOOST_CHECK_EQUAL( mda["HasCaveats"].get<bool>(), false );
  BOOST_CHECK_EQUAL( mda["CurrieComputed"].get<bool>(), true );
  BOOST_CHECK_EQUAL( mda["HasActivity"].get<bool>(), false );

  // "MdaActivity" was a duplicate of "DetectionLimitActivity"; only the latter is emitted, so it
  //  pairs with the "DetectionLimit_counts" field the way every other activity key does.
  BOOST_CHECK( !mda.contains("MdaActivity") );
  BOOST_CHECK( !mda.contains("HasMdaActivity") );
  BOOST_CHECK_EQUAL( mda["DeconAttempted"].get<bool>(), false );
  BOOST_CHECK_EQUAL( mda["ConfidenceLevelStr"].get<string>(), string("95%") );
  BOOST_CHECK_EQUAL( mda["NumSideChannels"].get<int>(), 4 );
  BOOST_CHECK( mda["DetectionLimit_counts"].get<double>() > 0.0 );
  BOOST_CHECK( !mda["Description"].get<string>().empty() );

  // The `FitPeaks` collection must not gain any new entries, so that reports written before
  //  detection limits existed see no change at all.
  BOOST_REQUIRE( data.contains("FitPeaks") );
  BOOST_CHECK( !data["FitPeaks"].contains("HasMdas") );
  BOOST_CHECK( !data["FitPeaks"]["Peaks"][0].contains("HasMda") );
  BOOST_CHECK( !data["FitPeaks"]["Peaks"][0].contains("Mda") );

  // `ExemplarPeaks`, by contrast, carries a limit for *every* exemplar peak - including the ones
  //  that were fit, where the limit is a quality check.  `PeakWasFit` tells the cases apart.
  BOOST_REQUIRE( data.contains("ExemplarPeaks") );
  BOOST_CHECK( data["ExemplarPeaks"]["HasMdas"].get<bool>() );
  for( const nlohmann::json &exemplar_peak : data["ExemplarPeaks"]["Peaks"] )
  {
    BOOST_REQUIRE( exemplar_peak.contains("HasMda") );
    BOOST_REQUIRE( exemplar_peak.contains("Mda") );
    BOOST_CHECK( exemplar_peak["Mda"].contains("PeakWasFit") );
  }

  // The options used must be available to templates
  const nlohmann::json &opts = data["PeakFitOptions"];
  BOOST_CHECK_EQUAL( opts["NotFitPeakMdaMethod"].get<string>(), string("currie") );
  BOOST_CHECK_EQUAL( opts["MdaNumSideChannels"].get<int>(), 4 );
  BOOST_CHECK_CLOSE( opts["MdaConfidenceLevel"].get<double>(), 0.95, 1.0E-6 );
  BOOST_CHECK_CLOSE( opts["MdaConfidenceLevelPercent"].get<double>(), 95.0, 1.0E-6 );
}//BOOST_AUTO_TEST_CASE( JsonHasMdaOnlyForNotFitPeaks )


BOOST_AUTO_TEST_CASE( UnbracketedDeconLimitIsReported )
{
  BatchPeak::NotFitPeakMda mda;
  mda.decon_attempted = true;
  mda.decon_computed = true;
  mda.decon_quantity_is_counts = true;
  mda.decon_error = "the profile scan did not bracket an upper confidence limit";
  shared_ptr<DetectionLimitCalc::DeconActivityOrDistanceLimitResult> decon
                      = make_shared<DetectionLimitCalc::DeconActivityOrDistanceLimitResult>();
  decon->foundUpperCl = false;
  decon->overallBestChi2 = 1.0;
  decon->overallBestQuantity = 2.0;
  mda.decon_result = decon;

  nlohmann::json json;
  BatchInfoLog::add_mda_to_json( json, mda );
  BOOST_CHECK( json["DeconComputed"].get<bool>() );
  BOOST_CHECK( !json["DeconFoundUpperLimit"].get<bool>() );
  BOOST_REQUIRE( json.contains("DeconError") );
  BOOST_CHECK_EQUAL( json["DeconError"].get<string>(), mda.decon_error );

  // The statistic keys keep these exact names.  They are a published template contract, and the
  //  deliberate decision is to keep labelling the Cash statistic "chi2" for users - so a rename
  //  here would silently break every existing report template.
  BOOST_REQUIRE( json.contains("DeconBestChi2") );
  BOOST_REQUIRE( json.contains("DeconLimitChi2") );
  BOOST_CHECK_CLOSE( json["DeconBestChi2"].get<double>(), 1.0, 1.0E-6 );
}//BOOST_AUTO_TEST_CASE( UnbracketedDeconLimitIsReported )


/** The semantic keys added in Increment C: without them a report cannot tell an upper bound on the
 measured spectrum from a predicted sensitivity for a future one.
 */
BOOST_AUTO_TEST_CASE( DeconLimitSemanticsAreReported )
{
  using namespace DetectionLimitCalc;

  const auto make_mda = []( const DeconMeasurementModel model, const DeconLimitType limit_type,
                            const bool predicted, const double sample_exposure )
                                                          -> BatchPeak::NotFitPeakMda {
    BatchPeak::NotFitPeakMda mda;
    mda.decon_attempted = true;
    mda.decon_computed = true;
    mda.decon_quantity_is_counts = true;

    auto decon = make_shared<DeconActivityOrDistanceLimitResult>();
    decon->foundUpperCl = true;
    decon->upperLimit = 42.0;
    decon->upperLimitChi2 = 3.5;
    decon->overallBestChi2 = 1.0;
    decon->overallBestQuantity = 2.0;
    decon->limitType = limit_type;
    decon->is_predicted_sensitivity = predicted;

    // Deliberately different values.  `sampleExposure` is the LIVE time the likelihood used and
    //  `sampleRealTime` is what the user entered; reports must quote the latter, and setting them
    //  apart is what makes this test able to tell.  A 5% dead-time fraction here.
    decon->sampleExposure = 0.95 * sample_exposure;
    decon->sampleRealTime = sample_exposure;
    decon->baseInput.measurement_model = model;

    DeconRoiInfo roi;
    roi.cont_norm_method = DeconContinuumNorm::FixedByEdges;
    decon->baseInput.roi_info.push_back( roi );

    auto best = make_shared<DeconComputeResults>();
    best->statistic_name = "Cash";
    best->num_continuum_iterations = 7;
    best->num_continuum_restarts = 0;
    decon->overallBestResults = best;

    mda.decon_result = decon;
    return mda;
  };//make_mda lambda

  // An ordinary one-sided upper limit on the spectrum in hand.
  {
    const BatchPeak::NotFitPeakMda mda = make_mda( DeconMeasurementModel::CurrentSpectrum,
                                                  DeconLimitType::OneSidedUpperLimit, false, 0.0 );
    nlohmann::json json;
    BatchInfoLog::add_mda_to_json( json, mda );

    BOOST_CHECK_EQUAL( json["DeconContinuumNorm"].get<string>(), "FixedByEdges" );
    BOOST_CHECK_EQUAL( json["DeconMeasurementModel"].get<string>(), "CurrentSpectrum" );
    BOOST_CHECK_EQUAL( json["DeconLimitType"].get<string>(), "OneSidedUpperLimit" );
    BOOST_CHECK( !json["DeconIsPredictedSensitivity"].get<bool>() );
    BOOST_CHECK_EQUAL( json["DeconStatisticName"].get<string>(), "Cash" );
    BOOST_CHECK_EQUAL( json["DeconOptimizerIterations"].get<size_t>(), 7 );
    BOOST_CHECK_EQUAL( json["DeconOptimizerRestarts"].get<size_t>(), 0 );

    // Absent, not zero: a template testing for its presence must not see an exposure for a limit
    //  that describes no future measurement.
    BOOST_CHECK( !json.contains("DeconSampleExposure_s") );
  }

  // A predicted sensitivity for a future measurement.
  {
    const BatchPeak::NotFitPeakMda mda = make_mda( DeconMeasurementModel::BackgroundReference,
                                                  DeconLimitType::OneSidedUpperLimit, true, 300.0 );
    nlohmann::json json;
    BatchInfoLog::add_mda_to_json( json, mda );

    BOOST_CHECK_EQUAL( json["DeconMeasurementModel"].get<string>(), "BackgroundReference" );
    BOOST_CHECK( json["DeconIsPredictedSensitivity"].get<bool>() );
    // The real time, not the live time the likelihood used - matching the GUI and every result
    //  string.  Quoting `sampleExposure` here would give 285.
    BOOST_REQUIRE( json.contains("DeconSampleExposure_s") );
    BOOST_CHECK_CLOSE( json["DeconSampleExposure_s"].get<double>(), 300.0, 1.0E-6 );
  }

  // A central interval, which is a different product from a one-sided bound.
  {
    const BatchPeak::NotFitPeakMda mda = make_mda( DeconMeasurementModel::CurrentSpectrum,
                                                  DeconLimitType::CentralInterval, false, 0.0 );
    nlohmann::json json;
    BatchInfoLog::add_mda_to_json( json, mda );
    BOOST_CHECK_EQUAL( json["DeconLimitType"].get<string>(), "CentralInterval" );
  }

  // Regions of interest that disagree are reported as "mixed" rather than an arbitrary one.
  {
    BatchPeak::NotFitPeakMda mda = make_mda( DeconMeasurementModel::CurrentSpectrum,
                                             DeconLimitType::OneSidedUpperLimit, false, 0.0 );
    auto decon = make_shared<DeconActivityOrDistanceLimitResult>( *mda.decon_result );
    DeconRoiInfo other;
    other.cont_norm_method = DeconContinuumNorm::Floating;
    decon->baseInput.roi_info.push_back( other );
    mda.decon_result = decon;

    nlohmann::json json;
    BatchInfoLog::add_mda_to_json( json, mda );
    BOOST_CHECK_EQUAL( json["DeconContinuumNorm"].get<string>(), "mixed" );
  }
}//BOOST_AUTO_TEST_CASE( DeconLimitSemanticsAreReported )


BOOST_AUTO_TEST_CASE( DefaultTemplatesRender )
{
  set_data_dir();

  // The default report templates must render both with, and without, the detection limit
  //  information - the latter being what a user re-rendering older results, or using the "none"
  //  method, will have.
  BatchPeak::BatchPeakFitOptions with_mda = default_options();
  with_mda.not_fit_peak_mda = BatchPeak::NotFitPeakMdaMethod::Currie;
  with_mda.template_include_dir = "default";

  BatchPeak::BatchPeakFitOptions without_mda = with_mda;
  without_mda.not_fit_peak_mda = BatchPeak::NotFitPeakMdaMethod::None;

  // The deconvolution blocks in the templates were never exercised by any test, so a wrong key name
  //  inside one of their `{% if %}`s would not have been caught.  One not-fit peak, so the scan is
  //  a single region of interest and stays cheap.
  BatchPeak::BatchPeakFitOptions with_decon = with_mda;
  with_decon.not_fit_peak_mda = BatchPeak::NotFitPeakMdaMethod::CurrieAndDecon;

  const string tmplt_dir = BatchInfoLog::template_include_dir( with_mda );
  BOOST_REQUIRE_MESSAGE( SpecUtils::is_directory(tmplt_dir),
                        "Report template directory not at '" << tmplt_dir << "'" );

  inja::Environment env = BatchInfoLog::get_default_inja_env( tmplt_dir );

  for( const BatchPeak::BatchPeakFitOptions &options : { with_mda, without_mda, with_decon } )
  {
    const BatchPeak::BatchPeakFitResult result
          = run_fit( {661.0, 1173.0}, {{661.0, 5000.0}}, options );
    BOOST_REQUIRE( result.success );
    BOOST_REQUIRE_EQUAL( result.unfit_exemplar_peaks.size(), 1 );

    nlohmann::json data;
    BatchInfoLog::add_peak_fit_results_to_json( data, result );
    BatchInfoLog::add_peak_fit_options_to_json( data, options );
    BatchInfoLog::add_exe_info_to_json( data );
    data["Filename"] = "input.n42";
    data["ExemplarFile"] = "exemplar.n42";

    // The HTML reports embed the spectrum chart
    for( const pair<string,string> &key_val : BatchInfoLog::load_spectrum_chart_js_and_css() )
      data[key_val.first] = key_val.second;

    // The summary templates loop over a "Files" array of the per-file data
    nlohmann::json summary = data;
    summary["Files"] = nlohmann::json::array( { data } );

    const auto render = [&env,&options]( const char *type,
                                        const BatchInfoLog::TemplateRenderType render_type,
                                        const nlohmann::json &json ) -> string {
      try
      {
        return BatchInfoLog::render_template( type, env, render_type, options, json );
      }catch( std::exception &e )
      {
        BOOST_ERROR( "Failed to render '" << type << "' template: " << e.what() );
      }
      return string();
    };//render lambda

    for( const char *type : { "txt", "html" } )
      render( type, BatchInfoLog::TemplateRenderType::PeakFitIndividual, data );

    for( const char *type : { "csv", "html" } )
      render( type, BatchInfoLog::TemplateRenderType::PeakFitSummary, summary );

    // The activity/shielding templates also render the not-fit peaks, and are guarded separately.
    //  These templates need a little more scaffolding than the peak-fit ones; `BatchActivity`
    //  always provides it.
    nlohmann::json act_data = data;
    BatchInfoLog::add_not_fit_peaks_to_act_shield_json( act_data, result );
    act_data["HasFitResults"] = false;
    act_data["HasErrorMessage"] = false;
    act_data["Success"] = true;
    for( const pair<string,string> &key_val : BatchInfoLog::load_shielding_fit_plot_js_and_css() )
      act_data[key_val.first] = key_val.second;

    nlohmann::json act_summary = act_data;
    act_summary["Files"] = nlohmann::json::array( { act_data } );

    for( const char *type : { "txt", "html" } )
      render( type, BatchInfoLog::TemplateRenderType::ActShieldIndividual, act_data );

    // The GUI calculation-log dialog renders the template files directly, which (unlike the
    //  batch includes) parses them with trim_blocks on; the text report must come out the same.
    {
      inja::Environment gui_env = BatchInfoLog::get_default_inja_env( tmplt_dir );
      string gui_txt;
      BOOST_CHECK_NO_THROW( gui_txt = gui_env.render_file( "std_fit_log.tmplt.txt", act_data ) );
      const string batch_txt = render( "txt", BatchInfoLog::TemplateRenderType::ActShieldIndividual, act_data );
      BOOST_CHECK_MESSAGE( gui_txt == batch_txt, "GUI text report differs from batch:\n" << gui_txt
                           << "\n---- vs ----\n" << batch_txt );
    }

    for( const char *type : { "csv", "html" } )
      render( type, BatchInfoLog::TemplateRenderType::ActShieldSummary, act_summary );

    check_same_lines_with_trimming( "std_peak_fit_log.tmplt.txt",
                                    render( "txt", BatchInfoLog::TemplateRenderType::PeakFitIndividual, data ), data );
    check_same_lines_with_trimming( "std_peak_fit_summary.tmplt.csv",
                                    render( "csv", BatchInfoLog::TemplateRenderType::PeakFitSummary, summary ), summary );
    check_same_lines_with_trimming( "std_summary.tmplt.csv",
                                    render( "csv", BatchInfoLog::TemplateRenderType::ActShieldSummary, act_summary ), act_summary );

    // The limit information should actually make it into the rendered reports
    if( options.not_fit_peak_mda != BatchPeak::NotFitPeakMdaMethod::None )
    {
      const string txt = render( "txt", BatchInfoLog::TemplateRenderType::PeakFitIndividual, data );
      BOOST_CHECK_MESSAGE( txt.find("Not detected") != string::npos,
                          "Detection limit description missing from txt report:\n" << txt );

      const string html = render( "html", BatchInfoLog::TemplateRenderType::PeakFitIndividual, data );
      BOOST_CHECK( html.find("Not detected") != string::npos );

      const string summary_csv = render( "csv", BatchInfoLog::TemplateRenderType::PeakFitSummary, summary );
      BOOST_CHECK_MESSAGE( summary_csv.find("could not be fit") != string::npos,
                          "Not-fit peak section missing from summary CSV:\n" << summary_csv );

      const string summary_html = render( "html", BatchInfoLog::TemplateRenderType::PeakFitSummary, summary );
      BOOST_CHECK( summary_html.find("Not detected") != string::npos );

      // The deconvolution blocks are guarded on `DeconAttempted`, so they only render for the
      //  `currie-and-decon` method.  Check the wording actually names which quantity it is - a
      //  limit reported without saying whether it bounds this spectrum or predicts a future one is
      //  exactly the ambiguity Increment C removes.
      if( options.not_fit_peak_mda == BatchPeak::NotFitPeakMdaMethod::CurrieAndDecon )
      {
        const string act_html = render( "html", BatchInfoLog::TemplateRenderType::ActShieldIndividual,
                                        act_data );
        BOOST_CHECK_MESSAGE( act_html.find("The deconvolution method") != string::npos,
                            "Deconvolution block missing from activity report:\n" << act_html );

        // Either it produced a limit and said which kind, or it said why it could not.
        const bool describes_limit = (act_html.find("one-sided upper limit") != string::npos)
                                     || (act_html.find("central-interval") != string::npos)
                                     || (act_html.find("predicts a sensitivity") != string::npos);
        const bool explains_absence = (act_html.find("did not give a limit") != string::npos);
        BOOST_CHECK_MESSAGE( describes_limit || explains_absence,
                            "Deconvolution block named neither the limit kind nor a reason:\n"
                            << act_html );
      }//if( the deconvolution method was used )
    }//if( limits were computed )
  }//for( const BatchPeak::BatchPeakFitOptions &options : { with_mda, without_mda } )
}//BOOST_AUTO_TEST_CASE( DefaultTemplatesRender )


BOOST_AUTO_TEST_CASE( SummaryCsvIsWellFormed )
{
  set_data_dir();

  // Descriptions contain commas (the caveat sentences do), so the field must be quoted with the
  //  quote immediately after the delimiter - a space before it defeats CSV quoting, and every row
  //  whose description has a comma then gets extra fields.
  BatchPeak::BatchPeakFitOptions options = default_options();
  options.not_fit_peak_mda = BatchPeak::NotFitPeakMdaMethod::Currie;
  options.template_include_dir = "default";

  // Put two exemplar peaks close enough that one lands in the other's evaluated region, so the
  //  "a fit peak overlaps..." caveat - which contains a comma - is emitted.
  const BatchPeak::BatchPeakFitResult result
        = run_fit( {661.0, 673.0, 1173.0}, {{661.0, 5000.0}}, options );
  BOOST_REQUIRE( !result.not_fit_peak_mdas.empty() );

  bool any_comma_in_description = false;
  for( const BatchPeak::NotFitPeakMda &mda : result.not_fit_peak_mdas )
    any_comma_in_description |= (mda.description.find(',') != string::npos);
  BOOST_REQUIRE_MESSAGE( any_comma_in_description,
                        "Test needs a description containing a comma to be meaningful." );

  nlohmann::json data;
  BatchInfoLog::add_peak_fit_results_to_json( data, result );
  BatchInfoLog::add_peak_fit_options_to_json( data, options );
  BatchInfoLog::add_exe_info_to_json( data );
  data["Filename"] = "input.n42";

  nlohmann::json summary = data;
  summary["Files"] = nlohmann::json::array( { data } );
  summary["ExemplarFile"] = "exemplar.n42";

  inja::Environment env = BatchInfoLog::get_default_inja_env( BatchInfoLog::template_include_dir(options) );
  const string csv = BatchInfoLog::render_template( "csv", env,
                          BatchInfoLog::TemplateRenderType::PeakFitSummary, options, summary );

  vector<string> lines;
  SpecUtils::split( lines, csv, "\n" );

  // Find the not-fit section, then check every row has the same number of fields as its header
  size_t header_index = lines.size();
  for( size_t i = 0; i < lines.size(); ++i )
  {
    if( lines[i].find("could not be fit") != string::npos )
      header_index = i + 1;
  }

  BOOST_REQUIRE_MESSAGE( header_index < lines.size(), "Not-fit peak section missing from CSV" );

  const size_t num_columns = split_csv_line( lines[header_index] ).size();
  BOOST_CHECK( num_columns > 5 );

  size_t num_rows = 0;
  for( size_t i = header_index + 1; i < lines.size(); ++i )
  {
    const string &line = lines[i];
    if( line.empty() || (line.find(',') == string::npos) )
      break;

    num_rows += 1;
    BOOST_CHECK_MESSAGE( split_csv_line(line).size() == num_columns,
                        "CSV row " << num_rows << " has " << split_csv_line(line).size()
                        << " fields, but the header has " << num_columns << ": " << line );
  }//for( loop over rows )

  BOOST_CHECK_MESSAGE( num_rows == result.not_fit_peak_mdas.size(),
                      "Expected " << result.not_fit_peak_mdas.size() << " CSV rows, got " << num_rows
                      << " - rows may have run together onto one line." );
}//BOOST_AUTO_TEST_CASE( SummaryCsvIsWellFormed )


// Names of reactions, peak labels, and file names may have commas or quotes in them
BOOST_AUTO_TEST_CASE( CsvTextFieldsAreQuoted )
{
  set_data_dir();

  BatchPeak::BatchPeakFitOptions options = default_options();
  options.not_fit_peak_mda = BatchPeak::NotFitPeakMdaMethod::Currie;
  options.template_include_dir = "default";

  vector<ReactionGamma::ReactionPhotopeak> photopeaks;
  BOOST_REQUIRE_NO_THROW( ReactionGammaServer::database()->gammas( "H(n,g)", photopeaks ) );
  BOOST_REQUIRE( !photopeaks.empty() );
  const string label = "5\" pipe, \"wet\"";

  BatchPeak::BatchPeakFitResult result = run_fit( {661.0, 1173.0, 1500.0}, {{661.0, 5000.0}, {1173.0, 5000.0}}, options );
  BOOST_REQUIRE_EQUAL( result.fit_peaks.size(), 2 );
  BOOST_REQUIRE_EQUAL( result.unfit_exemplar_peaks.size(), 1 );
  const auto with_source = [&]( const shared_ptr<const PeakDef> &peak ) -> shared_ptr<const PeakDef> {
    auto answer = make_shared<PeakDef>( *peak );
    answer->setReaction( photopeaks[0].reaction, photopeaks[0].energy, PeakDef::SourceGammaType::NormalGamma );
    answer->setUserLabel( label );
    return answer;
  };//with_source
  result.fit_peaks[1] = with_source( result.fit_peaks[1] );
  result.unfit_exemplar_peaks[0] = with_source( result.unfit_exemplar_peaks[0] );
  result.warnings = { "First warning.", "Second warning, with a comma." };

  nlohmann::json data;
  BatchInfoLog::add_peak_fit_results_to_json( data, result );
  BatchInfoLog::add_peak_fit_options_to_json( data, options );
  BatchInfoLog::add_exe_info_to_json( data );
  data["Filename"] = "lot 5, bay 2.n42";

  nlohmann::json summary = data;
  summary["Files"] = nlohmann::json::array( { data } );
  summary["ExemplarFile"] = "exemplar.n42";

  inja::Environment env = BatchInfoLog::get_default_inja_env( BatchInfoLog::template_include_dir(options) );

  // Returns the fields of each row that follows the header line starting with `header_start`
  const auto rows_after = []( const string &csv, const string &header_start ) -> vector<vector<string>> {
    vector<string> lines;
    SpecUtils::split( lines, csv, "\n" );
    vector<vector<string>> answer;
    bool in_table = false;
    for( const string &line : lines )
    {
      if( in_table && (line.find(',') == string::npos) )
        break;
      if( in_table )
        answer.push_back( split_csv_line( line ) );
      in_table |= SpecUtils::starts_with( line, header_start.c_str() );
    }
    return answer;
  };//rows_after

  const string csv = BatchInfoLog::render_template( "csv", env, BatchInfoLog::TemplateRenderType::PeakFitSummary,
                                                    options, summary );

  // The rows, after the end-of-line comma of the header, have 22 fields; the peak without a source is as before.
  const vector<vector<string>> fit_rows = rows_after( csv, "Filename, Mean, Amplitude" );
  BOOST_REQUIRE_EQUAL( fit_rows.size(), 2 );
  for( const vector<string> &row : fit_rows )
  {
    BOOST_REQUIRE_EQUAL( row.size(), 22 );
    BOOST_CHECK_EQUAL( row[0], "lot 5, bay 2.n42" );
    BOOST_CHECK_EQUAL( row[9], " Linear" );
  }
  BOOST_CHECK_EQUAL( fit_rows[0][10], " " );
  BOOST_CHECK_EQUAL( fit_rows[1][10], "H(n,g)" );
  BOOST_CHECK_EQUAL( fit_rows[1][11], " Reaction" );
  BOOST_CHECK_EQUAL( fit_rows[1][14], label );

  const vector<vector<string>> unfit_rows = rows_after( csv, "Filename, Mean, FWHM" );
  BOOST_REQUIRE_EQUAL( unfit_rows.size(), 1 );
  BOOST_CHECK_EQUAL( unfit_rows[0].size(), 11 );
  BOOST_CHECK_EQUAL( unfit_rows[0][3], "H(n,g)" );

  // Each warning is given once
  BOOST_CHECK( csv.find( "Warning (lot 5, bay 2.n42), First warning.\n" ) != string::npos );
  BOOST_CHECK( csv.find( "Warning (lot 5, bay 2.n42),\"Second warning, with a comma.\"\n" ) != string::npos );
  BOOST_CHECK( csv.find( "[\"First" ) == string::npos );

  const string txt = BatchInfoLog::render_template( "txt", env, BatchInfoLog::TemplateRenderType::PeakFitIndividual,
                                                    options, data );
  const size_t txt_header_pos = txt.find( "Mean, Amplitude" );
  BOOST_REQUIRE( txt_header_pos != string::npos );
  const vector<string> txt_header = split_csv_line( txt.substr( txt_header_pos, txt.find( '\n', txt_header_pos ) - txt_header_pos ) );
  BOOST_REQUIRE_EQUAL( txt_header.size(), 18 );
  BOOST_CHECK_EQUAL( txt_header[8], " ContinuumType" );
  BOOST_CHECK_EQUAL( txt_header[9], " SourceName" );
  BOOST_CHECK_EQUAL( txt_header[13], " UserLabel" );
  const vector<vector<string>> txt_rows = rows_after( txt, "Mean, Amplitude" );
  BOOST_REQUIRE_EQUAL( txt_rows.size(), 2 );
  BOOST_CHECK_EQUAL( txt_rows[0].size(), 18 );
  BOOST_CHECK_EQUAL( txt_rows[1].size(), 18 );
  BOOST_CHECK_EQUAL( txt_rows[1][9], "H(n,g)" );
  BOOST_CHECK_EQUAL( txt_rows[1][13], label );

  // The activity summary has the same peaks
  nlohmann::json act_data = data;
  act_data.erase( "NotFitPeaks" );
  BatchInfoLog::add_not_fit_peaks_to_act_shield_json( act_data, result );
  act_data["HasErrorMessage"] = false;
  nlohmann::json act_summary = act_data;
  act_summary["Files"] = nlohmann::json::array( { act_data } );
  act_summary["ExemplarFile"] = "exemplar.n42";
  const string act_csv = BatchInfoLog::render_template( "csv", env, BatchInfoLog::TemplateRenderType::ActShieldSummary,
                                                        options, act_summary );
  const vector<vector<string>> act_rows = rows_after( act_csv, "Filename, Energy (keV), Nuclide, Result" );
  BOOST_REQUIRE_EQUAL( act_rows.size(), 1 );
  BOOST_CHECK_EQUAL( act_rows[0].size(), 10 );
  BOOST_CHECK_EQUAL( act_rows[0][0], "lot 5, bay 2.n42" );
  BOOST_CHECK_EQUAL( act_rows[0][2], "H(n,g)" );
}//BOOST_AUTO_TEST_CASE( CsvTextFieldsAreQuoted )


// `PeakSortIndex_*` are the indexes of the peaks, in the order named
BOOST_AUTO_TEST_CASE( PeakSortIndexesGiveOrderOfPeaks )
{
  set_data_dir();

  const BatchPeak::BatchPeakFitOptions options = default_options();
  const BatchPeak::BatchPeakFitResult result = run_fit( {400.0, 661.0, 1173.0, 1500.0},
                          {{400.0, 5000.0}, {661.0, 8000.0}, {1173.0, 3000.0}, {1500.0, 12000.0}}, options );
  BOOST_REQUIRE_EQUAL( result.fit_peaks.size(), 4 );

  nlohmann::json data;
  BatchInfoLog::add_peak_fit_results_to_json( data, result );
  const nlohmann::json &fit_peaks = data["FitPeaks"];
  BOOST_CHECK( fit_peaks["PeakSortIndex_Amp_Ascend"] == nlohmann::json::array( {2, 0, 1, 3} ) );
  BOOST_CHECK( fit_peaks["PeakSortIndex_Amp_Descend"] == nlohmann::json::array( {3, 1, 0, 2} ) );
  BOOST_CHECK( fit_peaks["PeakSortIndex_Energy_Ascend"] == nlohmann::json::array( {0, 1, 2, 3} ) );
  BOOST_CHECK( fit_peaks["PeakSortIndex_Energy_Descend"] == nlohmann::json::array( {3, 2, 1, 0} ) );

  // As in the README
  inja::Environment env = BatchInfoLog::get_default_inja_env( "" );
  const string energies = env.render( "{% for i in FitPeaks.PeakSortIndex_Amp_Descend %}{% set peak = at(FitPeaks.Peaks, i) %}"
                                      "{{ printFixed(peak.PeakMean, 0) }} {% endfor %}", data );
  BOOST_CHECK_EQUAL( energies, "1500 661 400 1173 " );
}//BOOST_AUTO_TEST_CASE( PeakSortIndexesGiveOrderOfPeaks )


// A template given by its path can include the default reports, and files beside it or in the include directory
BOOST_AUTO_TEST_CASE( TemplateGivenByPathCanInclude )
{
  set_data_dir();

  const string dir = SpecUtils::temp_file_name( "batch_tmplt", SpecUtils::temp_dir() );
  const string parts_dir = SpecUtils::append_path( dir, "parts" );
  BOOST_REQUIRE_EQUAL( SpecUtils::create_directory( dir ), 1 );
  BOOST_REQUIRE_EQUAL( SpecUtils::create_directory( parts_dir ), 1 );

  const auto write_file = [&dir]( const string &name, const string &contents ) -> string {
    const string path = SpecUtils::append_path( dir, name );
    std::ofstream( path.c_str(), ios::binary ) << contents;
    return path;
  };//write_file

  const string with_default = write_file( "with_default.tmplt.txt", "Mine\n{% include \"default-peak-fit-txt-results\" %}" );
  const string with_sibling = write_file( "with_sibling.tmplt.txt", "Mine, {% include \"sibling.txt\" %}" );
  const string with_part = write_file( "with_part.tmplt.txt", "Mine, {% include \"part.txt\" %}" );
  const string with_missing = write_file( "with_missing.tmplt.txt", "Mine, {% include \"not_there.txt\" %}" );
  const string row_end = write_file( "row_end.tmplt.txt", "{{ Filename }}{% if Success %}, yes{% endif %}\nlast row\n" );
  write_file( "sibling.txt", "the sibling {{ printFixed(Value, 1) }}" );
  write_file( "parts/part.txt", "a part {% include \"sub_part.txt\" %}" );
  write_file( "parts/sub_part.txt", "of {{ Filename }}" );

  BatchPeak::BatchPeakFitOptions options = default_options();
  const BatchPeak::BatchPeakFitResult result = run_fit( {661.0}, {{661.0, 5000.0}}, options );
  nlohmann::json data;
  BatchInfoLog::add_peak_fit_results_to_json( data, result );
  BatchInfoLog::add_peak_fit_options_to_json( data, options );
  data["Filename"] = "input.n42";
  data["Success"] = true;
  data["Value"] = 1.25;

  // `include_dir` is what the user gives for "--report-template-include-dir"
  const auto render = [&options,&data]( const string &tmplt, const string &include_dir ) -> string {
    options.template_include_dir = include_dir;
    try
    {
      inja::Environment env = BatchInfoLog::get_default_inja_env( BatchInfoLog::template_include_dir( options ) );
      const BatchInfoLog::TemplateRenderType type = BatchInfoLog::TemplateRenderType::PeakFitIndividual;
      const string answer = BatchInfoLog::render_template( tmplt, env, type, options, data );
      BOOST_CHECK_EQUAL( answer, BatchInfoLog::render_template( tmplt, env, type, options, data ) ); //e.g., for the next file
      return answer;
    }catch( std::exception &e )
    {
      return string("Error: ") + e.what();
    }
  };//render

  const string default_txt = render( "txt", "default" );
  BOOST_REQUIRE( default_txt.find( "Mean, Amplitude" ) != string::npos );
  for( const string include_dir : { "default", parts_dir.c_str() } )
  {
    BOOST_CHECK_EQUAL( render( with_default, include_dir ), "Mine\n" + default_txt );
    BOOST_CHECK_EQUAL( render( with_sibling, include_dir ), "Mine, the sibling 1.2" );

    // Lines that end with a "{% %}" stay separate lines, so existing templates for tables keep working
    BOOST_CHECK_EQUAL( render( row_end, include_dir ), "input.n42, yes\nlast row\n" );
  }

  // The GUI does not give an include directory
  BOOST_CHECK_EQUAL( render( with_default, "" ), "Mine\n" + default_txt );
  BOOST_CHECK_EQUAL( render( with_sibling, "" ), "Mine, the sibling 1.2" );
  BOOST_CHECK_EQUAL( render( with_part, parts_dir ), "Mine, a part of input.n42" );

  // "none" is for no files at all
  BOOST_CHECK_EQUAL( render( with_default, "none" ), "Mine\n" + default_txt );
  for( const string &rendered : { render( with_sibling, "none" ), render( with_part, "default" ),
                                  render( with_missing, "default" ), render( with_missing, parts_dir ) } )
    BOOST_CHECK_MESSAGE( SpecUtils::starts_with( rendered, "Error: " ), "Rendered '" << rendered << "'" );
  BOOST_CHECK( render( with_missing, "default" ).find( "not_there.txt" ) != string::npos );

  // By name, from the include directory, or by a path relative to the working directory
  BOOST_CHECK_EQUAL( render( "with_sibling.tmplt.txt", dir ), "Mine, the sibling 1.2" );
  std::error_code ec;
  const string relative = std::filesystem::relative( with_sibling, ec ).string();
  if( !ec && !relative.empty() )
    BOOST_CHECK_EQUAL( render( relative, "default" ), "Mine, the sibling 1.2" );

  std::filesystem::remove_all( dir, ec );
}//BOOST_AUTO_TEST_CASE( TemplateGivenByPathCanInclude )


// A file that can not be read is skipped, but the reports of it, and the summaries of all files, are still made
BOOST_AUTO_TEST_CASE( ReportsWithSkippedFile )
{
  set_data_dir();

  const string bad_file = SpecUtils::temp_file_name( "not_a_spectrum", SpecUtils::temp_dir() );
  std::ofstream( bad_file.c_str() ) << "This is not a spectrum";
  const vector<string> files = { "input.n42", bad_file };
  const vector<shared_ptr<SpecMeas>> cached_files = { make_spec_meas( {{661.0, 5000.0}} ), nullptr };
  const shared_ptr<SpecMeas> exemplar = make_exemplar( {661.0} );

  BatchActivity::BatchActivityFitOptions options;
  static_cast<BatchPeak::BatchPeakFitOptions &>( options ) = default_options();
  options.hard_background_sub = false;
  options.template_include_dir = "default";
  options.report_templates = { "txt", "html" };
  options.summary_report_templates = { "csv", "html" };

  const auto check = [&]( const vector<vector<string>> &file_reports, const vector<string> &summaries, const vector<string> &warnings ){
    for( const string &warning : warnings )
      BOOST_CHECK_MESSAGE( warning.find( "templating" ) == string::npos, warning );
    BOOST_REQUIRE_EQUAL( file_reports.size(), 2 );
    for( const vector<string> &reports : file_reports )
    {
      BOOST_REQUIRE_EQUAL( reports.size(), 2 );
      BOOST_CHECK( !reports[0].empty() && !reports[1].empty() );
    }
    BOOST_REQUIRE_EQUAL( summaries.size(), 2 );
    for( const string &name : files )
      BOOST_CHECK( summaries[1].find( "for " + SpecUtils::filename( name ) ) != string::npos );
  };//check

  BatchPeak::BatchPeakFitSummary peak_summary;
  BOOST_REQUIRE_NO_THROW( BatchPeak::fit_peaks_in_files( "exemplar.n42", exemplar, {}, files, cached_files, options, &peak_summary ) );
  BOOST_REQUIRE_EQUAL( peak_summary.file_results.size(), 2 );
  BOOST_CHECK( peak_summary.file_results[0].success && !peak_summary.file_results[1].success );
  BOOST_TEST_CONTEXT( "Peak fits" )
    check( peak_summary.file_reports, peak_summary.summary_reports, peak_summary.warnings );

  // The exemplar has no shielding and sources to fit, so there are no activities for the first file either
  BatchActivity::BatchActivityFitSummary act_summary;
  BOOST_REQUIRE_NO_THROW( BatchActivity::fit_activities_in_files( "exemplar.n42", exemplar, {}, files, cached_files, options, &act_summary ) );
  BOOST_REQUIRE_EQUAL( act_summary.file_results.size(), 2 );
  BOOST_CHECK( act_summary.file_results[1].m_result_code == BatchActivity::BatchActivityFitResult::ResultCode::CouldntOpenInputFile );
  BOOST_TEST_CONTEXT( "Activity fits" )
    check( act_summary.file_reports, act_summary.summary_reports, act_summary.warnings );

  SpecUtils::remove_file( bad_file );
}//BOOST_AUTO_TEST_CASE( ReportsWithSkippedFile )


// Text from the files, or the user, must be shown as it is
BOOST_AUTO_TEST_CASE( HtmlReportsShowTextAsIs )
{
  set_data_dir();

  BatchPeak::BatchPeakFitOptions options = default_options();
  options.template_include_dir = "default";

  BatchPeak::BatchPeakFitResult result = run_fit( {661.0}, {{661.0, 5000.0}}, options );
  BOOST_REQUIRE_EQUAL( result.fit_peaks.size(), 1 );
  auto peak = make_shared<PeakDef>( *result.fit_peaks[0] );
  peak->setUserLabel( "<script>alert(1)</script> a < b" );
  peak->setLineColor( Wt::WColor( Wt::WString::fromUTF8( "red\"><b>" ) ) );
  result.fit_peaks[0] = peak;
  BOOST_REQUIRE( result.spectrum );
  result.spectrum->set_position( -78.7654321, 35.1234567, {} );

  nlohmann::json data;
  BatchInfoLog::add_peak_fit_results_to_json( data, result );
  BatchInfoLog::add_peak_fit_options_to_json( data, options );
  BatchInfoLog::add_exe_info_to_json( data );
  data["Filename"] = "input.n42";
  data["ExemplarFile"] = "<b>A & B</b>.n42";
  data["HasFitResults"] = false;
  data["HasErrorMessage"] = true;
  data["ErrorMessage"] = "No <b>good</b> peaks";
  for( const char *asset : { "D3_JS", "SpectrumChart_JS", "SpectrumChart_CSS", "ShieldingSourceFitPlot_JS", "ShieldingSourceFitPlot_CSS" } )
    data[asset] = "";

  nlohmann::json summary = data;
  summary["Files"] = nlohmann::json::array( { data } );

  inja::Environment env = BatchInfoLog::get_default_inja_env( BatchInfoLog::template_include_dir( options ) );
  const auto html_report = [&]( const BatchInfoLog::TemplateRenderType type, const nlohmann::json &json ) -> string {
    const string html = BatchInfoLog::render_template( "html", env, type, options, json );
    for( const string bad : { "<script>alert", "red\"><b>", "<b>good", "<b>A" } )
      BOOST_CHECK_MESSAGE( html.find( bad ) == string::npos, "Report type " << static_cast<int>(type) << " has '" << bad << "'" );
    BOOST_CHECK( html.find( "&lt;b&gt;A &amp; B&lt;/b&gt;.n42" ) != string::npos );
    BOOST_CHECK( html.find( ">35.1234567,-78.7654321</a>" ) != string::npos );
    return html;
  };//html_report

  const string label_cell = "<td>&lt;script&gt;alert(1)&lt;/script&gt; a &lt; b</td>";
  const string error_text = "No &lt;b&gt;good&lt;/b&gt; peaks";

  BOOST_CHECK( html_report( BatchInfoLog::TemplateRenderType::PeakFitIndividual, data ).find( label_cell ) != string::npos );
  BOOST_CHECK( html_report( BatchInfoLog::TemplateRenderType::PeakFitSummary, summary ).find( label_cell ) != string::npos );
  BOOST_CHECK( html_report( BatchInfoLog::TemplateRenderType::ActShieldIndividual, data ).find( error_text ) != string::npos );
  BOOST_CHECK( html_report( BatchInfoLog::TemplateRenderType::ActShieldSummary, summary ).find( error_text ) != string::npos );
}//BOOST_AUTO_TEST_CASE( HtmlReportsShowTextAsIs )


// The peak fit template of the README, for files where all, some, and none, of the peaks were fit
BOOST_AUTO_TEST_CASE( ReadmePeakFitTemplate )
{
  set_data_dir();

  const BatchPeak::BatchPeakFitOptions options = default_options();
  for( const vector<double> &energies : { vector<double>{661.0, 1173.0}, vector<double>{661.0}, vector<double>{} } )
  {
    vector<pair<double,double>> present;
    for( const double energy : energies )
      present.push_back( { energy, 5000.0 } );
    const BatchPeak::BatchPeakFitResult result = run_fit( {661.0, 1173.0}, present, options );
    BOOST_REQUIRE_EQUAL( result.fit_peaks.size(), energies.size() );

    nlohmann::json data;
    BatchInfoLog::add_peak_fit_results_to_json( data, result );
    BatchInfoLog::add_exe_info_to_json( data );
    data["Filename"] = "input.n42";
    data["ExemplarFile"] = "exemplar.n42";

    for( const bool trim : { false, true } )
    {
      const string text = render_readme_template( "peak_fit_summary.tmplt.md", data, trim );
      BOOST_CHECK_MESSAGE( text.find( "- Exemplar: `exemplar.n42`\n- Spectrum: " ) != string::npos, text );

      // The rows of the table must be right after its two heading lines
      const size_t table_start = text.find( "| Energy (keV) |" );
      const string table = (table_start == string::npos) ? "" : text.substr( table_start, text.find( "\n\n", table_start ) - table_start );
      const size_t num_line_ends = std::count( begin(table), end(table), '\n' );
      BOOST_CHECK_MESSAGE( num_line_ends == (energies.empty() ? 0 : (1 + energies.size())), text );

      size_t num_unfit = 0;
      for( const string &line : filled_lines( text ) )
        num_unfit += (line.find( " keV (exemplar)" ) != string::npos);
      BOOST_CHECK_MESSAGE( num_unfit == (2 - energies.size()), text );
    }//for( const bool trim : { false, true } )
  }//for( loop over which peaks are in the spectrum )
}//BOOST_AUTO_TEST_CASE( ReadmePeakFitTemplate )


BOOST_AUTO_TEST_CASE( CsvSplitterMatchesRfc4180 )
{
  // The helper `SummaryCsvIsWellFormed` relies on must treat a field whose quote does not
  //  immediately follow the delimiter as UNQUOTED - that leading space is exactly the mistake the
  //  test exists to catch, and a lenient splitter would pass either way.
  BOOST_CHECK_EQUAL( split_csv_line("a,b,c").size(), 3 );
  BOOST_CHECK_EQUAL( split_csv_line("a,b,\"x, y\"").size(), 3 );          //correctly quoted
  BOOST_CHECK_MESSAGE( split_csv_line("a,b, \"x, y\"").size() == 4,       //space before the quote
                      "The splitter treats ', \"x, y\"' as a quoted field, so it cannot catch the"
                      " CSV-quoting bug it was written to guard against." );
}//BOOST_AUTO_TEST_CASE( CsvSplitterMatchesRfc4180 )


BOOST_AUTO_TEST_CASE( EmptyPeakRegion )
{
  set_data_dir();

  // A peak region holding no counts makes the Gaussian statistics degenerate: Lc and the upper
  //  limit both collapse to zero.  Left unguarded that reports "less than 0 counts", and a single
  //  stray count reads as a detection.
  BatchPeak::BatchPeakFitOptions options = default_options();
  options.not_fit_peak_mda = BatchPeak::NotFitPeakMdaMethod::Currie;

  // Counts below 1000 keV, nothing above it - so the 661 keV peak fits normally while the
  //  1173 keV region is empty.  (An entirely empty spectrum instead trips a pre-existing
  //  assertion in the peak fitter, which is a separate issue.)
  auto counts = make_shared<vector<float>>( sm_num_channels, 0.0f );
  auto cal = make_shared<SpecUtils::EnergyCalibration>();
  cal->set_polynomial( sm_num_channels, { 0.0f, sm_channel_width }, {} );

  const double sigma = sm_fwhm / PhysicalUnits::fwhm_nsigma;
  for( size_t i = 0; i < sm_num_channels; ++i )
  {
    const double lower = cal->energy_for_channel( i );
    const double upper = cal->energy_for_channel( i + 1 );
    if( upper > 1000.0 )
      break;

    const double frac = 0.5*( erf( (upper - 661.0)/(sqrt(2.0)*sigma) )
                              - erf( (lower - 661.0)/(sqrt(2.0)*sigma) ) );
    (*counts)[i] = sm_continuum_cps*sm_live_time + static_cast<float>( 5000.0*frac );
  }

  auto m = make_shared<SpecUtils::Measurement>();
  m->set_gamma_counts( counts, sm_live_time, sm_live_time );
  m->set_energy_calibration( cal );
  m->set_sample_number( 1 );
  m->set_detector_name( "Det1" );
  m->set_source_type( SpecUtils::SourceType::Foreground );

  auto measurement = make_shared<SpecMeas>();
  measurement->add_measurement( m, false );
  measurement->cleanup_after_load();

  const shared_ptr<SpecMeas> exemplar = make_exemplar( {661.0, 1173.0} );
  const BatchPeak::BatchPeakFitResult result
        = BatchPeak::fit_peaks_in_file( "exemplar.n42", {}, exemplar, "empty.n42", measurement,
                                        {}, options );

  BOOST_REQUIRE( result.success );
  BOOST_REQUIRE( !result.not_fit_peak_mdas.empty() );

  for( const BatchPeak::NotFitPeakMda &mda : result.not_fit_peak_mdas )
  {
    BOOST_REQUIRE( mda.currie.computed );
    BOOST_CHECK_MESSAGE( mda.currie.region_is_empty,
                        "Empty region not flagged at " << mda.exemplar_peak->mean() << " keV" );

    // Never a detection, whatever the classification arithmetic says
    BOOST_CHECK( mda.currie.result_type == DetectionLimitCalc::PeakCurrieCheck::ResultType::NotDetected );
    BOOST_CHECK_EQUAL( mda.currie.short_description, string("No counts in region") );

    // Must not claim "less than 0 counts"; Ld is still meaningful and should be quoted
    BOOST_CHECK( mda.description.find("less than 0 counts") == string::npos );
    BOOST_CHECK( mda.description.find("Minimum reliably detectable") != string::npos );
    BOOST_CHECK( mda.currie.result.detection_limit > 0.0f );
  }//for( const BatchPeak::NotFitPeakMda &mda : result.not_fit_peak_mdas )
}//BOOST_AUTO_TEST_CASE( EmptyPeakRegion )


BOOST_AUTO_TEST_CASE( OptionsReportedEvenWhenLimitFails )
{
  set_data_dir();

  // A peak too close to the start of the spectrum for the side channels to fit; the options that
  //  were used must still be reported, rather than the zeros of a default-constructed result.
  BatchPeak::BatchPeakFitOptions options = default_options();
  options.not_fit_peak_mda = BatchPeak::NotFitPeakMdaMethod::Currie;
  options.mda_confidence_level = 0.99;
  options.mda_num_side_channels = 6;

  const BatchPeak::BatchPeakFitResult result = run_fit( {2.0, 661.0}, {{661.0, 5000.0}}, options );
  BOOST_REQUIRE_EQUAL( result.not_fit_peak_mdas.size(), 1 );
  BOOST_REQUIRE( !result.not_fit_peak_mdas.front().currie.computed );

  nlohmann::json data;
  BatchInfoLog::add_peak_fit_results_to_json( data, result );

  const nlohmann::json &mda = data["NotFitPeaks"]["Peaks"][0]["Mda"];
  BOOST_CHECK_EQUAL( mda["ResultType"].get<string>(), string("Error") );
  BOOST_CHECK_EQUAL( mda["ConfidenceLevelStr"].get<string>(), string("99%") );
  BOOST_CHECK_CLOSE( mda["ConfidenceLevel"].get<double>(), 0.99, 1.0E-6 );
  BOOST_CHECK_EQUAL( mda["NumSideChannels"].get<int>(), 6 );
}//BOOST_AUTO_TEST_CASE( OptionsReportedEvenWhenLimitFails )


BOOST_AUTO_TEST_CASE( MdaMethodStringRoundTrip )
{
  BOOST_CHECK_EQUAL( string(BatchPeak::to_str(BatchPeak::NotFitPeakMdaMethod::None)), string("none") );
  BOOST_CHECK_EQUAL( string(BatchPeak::to_str(BatchPeak::NotFitPeakMdaMethod::Currie)), string("currie") );
  BOOST_CHECK_EQUAL( string(BatchPeak::to_str(BatchPeak::NotFitPeakMdaMethod::CurrieAndDecon)),
                    string("currie-and-decon") );

  BOOST_CHECK( BatchPeak::not_fit_peak_mda_method_from_str("none") == BatchPeak::NotFitPeakMdaMethod::None );
  BOOST_CHECK( BatchPeak::not_fit_peak_mda_method_from_str("Currie") == BatchPeak::NotFitPeakMdaMethod::Currie );
  BOOST_CHECK( BatchPeak::not_fit_peak_mda_method_from_str(" currie-and-decon " )
              == BatchPeak::NotFitPeakMdaMethod::CurrieAndDecon );

  BOOST_CHECK_THROW( BatchPeak::not_fit_peak_mda_method_from_str("bogus"), std::exception );
}//BOOST_AUTO_TEST_CASE( MdaMethodStringRoundTrip )


BOOST_AUTO_TEST_CASE( FitPeakGetsCurrieCheck )
{
  set_data_dir();

  // Both exemplar peaks are present in the spectrum, so both are fit.  Every exemplar peak should
  //  still get a Currie-style limit - for a peak that was fit it is a quality check.
  BatchPeak::BatchPeakFitOptions options = default_options();
  options.not_fit_peak_mda = BatchPeak::NotFitPeakMdaMethod::CurrieAndDecon;

  const BatchPeak::BatchPeakFitResult result = run_fit( {661.0, 1173.0},
                                                        {{661.0, 5000.0}, {1173.0, 4000.0}},
                                                        options );

  BOOST_REQUIRE( result.success );
  BOOST_CHECK( result.unfit_exemplar_peaks.empty() );
  BOOST_CHECK( result.not_fit_peak_mdas.empty() );

  BOOST_REQUIRE_EQUAL( result.exemplar_peak_mdas.size(), 2 );

  for( const BatchPeak::NotFitPeakMda &mda : result.exemplar_peak_mdas )
  {
    BOOST_CHECK( mda.peak_was_fit );
    BOOST_REQUIRE( mda.fit_peak );
    BOOST_REQUIRE( mda.currie.computed );

    // Strong peaks on a modest continuum must land above the decision threshold
    BOOST_CHECK( mda.currie.result_type == DetectionLimitCalc::PeakCurrieCheck::ResultType::Detected );
    BOOST_CHECK_EQUAL( mda.currie.short_description, string("Greater than Lc") );

    // The deconvolution scan answers the "what can be excluded" question, which only makes sense
    //  for a peak that was not fit - and it is the expensive path.  Never run for a fit peak,
    //  and it must not leave a spurious error behind either.
    BOOST_CHECK_MESSAGE( !mda.decon_attempted,
              "Deconvolution should never be attempted for a peak that was fit." );
    BOOST_CHECK( mda.decon_error.empty() );

    // The limit is evaluated at the fit peaks mean, not the exemplars
    BOOST_CHECK_CLOSE( mda.currie.result.input.gamma_energy, mda.fit_peak->mean(), 0.01 );
  }//for( const BatchPeak::NotFitPeakMda &mda : result.exemplar_peak_mdas )
}//BOOST_AUTO_TEST_CASE( FitPeakGetsCurrieCheck )


BOOST_AUTO_TEST_CASE( ExemplarMdasIncludeNotFitSubset )
{
  set_data_dir();

  // 661 keV is present, 1173 keV is not.
  BatchPeak::BatchPeakFitOptions options = default_options();
  options.not_fit_peak_mda = BatchPeak::NotFitPeakMdaMethod::Currie;

  const BatchPeak::BatchPeakFitResult result = run_fit( {661.0, 1173.0}, {{661.0, 5000.0}}, options );

  BOOST_REQUIRE( result.success );
  BOOST_REQUIRE_EQUAL( result.not_fit_peak_mdas.size(), 1 );
  BOOST_REQUIRE_EQUAL( result.exemplar_peak_mdas.size(), 2 );

  const BatchPeak::NotFitPeakMda &not_fit = result.not_fit_peak_mdas.front();

  // The full-set list must reuse the not-fit entry verbatim, so the two lists agree, and so the
  //  limit is not computed twice.
  const BatchPeak::NotFitPeakMda *matched = nullptr;
  for( const BatchPeak::NotFitPeakMda &mda : result.exemplar_peak_mdas )
  {
    if( mda.exemplar_peak == not_fit.exemplar_peak )
      matched = &mda;
  }

  BOOST_REQUIRE( matched );
  BOOST_CHECK( !matched->peak_was_fit );
  BOOST_CHECK_EQUAL( matched->currie.short_description, not_fit.currie.short_description );
  BOOST_CHECK_EQUAL( matched->description, not_fit.description );
  BOOST_CHECK_CLOSE( matched->currie.result.upper_limit, not_fit.currie.result.upper_limit, 1.0E-6 );

  // ...and the other entry is for the peak that was fit
  size_t num_fit = 0;
  for( const BatchPeak::NotFitPeakMda &mda : result.exemplar_peak_mdas )
    num_fit += mda.peak_was_fit;
  BOOST_CHECK_EQUAL( num_fit, 1 );
}//BOOST_AUTO_TEST_CASE( ExemplarMdasIncludeNotFitSubset )


BOOST_AUTO_TEST_CASE( ExemplarPeakMdasInJson )
{
  set_data_dir();

  BatchPeak::BatchPeakFitOptions options = default_options();
  options.not_fit_peak_mda = BatchPeak::NotFitPeakMdaMethod::Currie;

  const BatchPeak::BatchPeakFitResult result = run_fit( {661.0, 1173.0}, {{661.0, 5000.0}}, options );
  BOOST_REQUIRE( result.success );

  nlohmann::json data;
  BatchInfoLog::add_peak_fit_results_to_json( data, result );

  BOOST_REQUIRE( data.contains("ExemplarPeaks") );
  BOOST_REQUIRE( data["ExemplarPeaks"].contains("HasMdas") );
  BOOST_CHECK( data["ExemplarPeaks"]["HasMdas"].get<bool>() );
  BOOST_CHECK( data.contains("AnyExemplarPeakMda") );
  BOOST_CHECK( data["AnyExemplarPeakMda"].get<bool>() );

  const nlohmann::json &exemplar_peaks = data["ExemplarPeaks"]["Peaks"];
  BOOST_REQUIRE_EQUAL( exemplar_peaks.size(), 2 );

  size_t num_was_fit = 0;
  for( const nlohmann::json &peak : exemplar_peaks )
  {
    BOOST_REQUIRE( peak.contains("HasMda") );
    BOOST_REQUIRE( peak.contains("Mda") );
    BOOST_REQUIRE( peak["Mda"].contains("PeakWasFit") );

    if( peak["Mda"]["PeakWasFit"].get<bool>() )
    {
      num_was_fit += 1;

      // A fit peak carries its fit area alongside the limit, so a report can show both
      BOOST_CHECK( peak["Mda"].contains("FitPeakMean") );
      BOOST_CHECK( peak["Mda"].contains("FitPeakArea") );
      BOOST_CHECK( peak["Mda"].contains("FitPeakAreaStr") );
    }else
    {
      BOOST_CHECK( !peak["Mda"].contains("FitPeakMean") );
    }
  }//for( const nlohmann::json &peak : exemplar_peaks )

  BOOST_CHECK_EQUAL( num_was_fit, 1 );

  // Peaks that were fit are reported through `FitPeaks` without limits, exactly as before
  BOOST_REQUIRE( data.contains("FitPeaks") );
  BOOST_CHECK( !data["FitPeaks"].contains("HasMdas") );
  for( const nlohmann::json &peak : data["FitPeaks"]["Peaks"] )
  {
    BOOST_CHECK( !peak.contains("HasMda") );
    BOOST_CHECK( !peak.contains("Mda") );
  }
}//BOOST_AUTO_TEST_CASE( ExemplarPeakMdasInJson )


namespace
{
/** Assigns the strongest gamma of `nuclide` within 1 keV of `energy` to `peak`. */
void assign_nuclide_gamma( PeakDef &peak, const SandiaDecay::Nuclide * const parent,
                           const SandiaDecay::Nuclide * const emitter, const double energy )
{
  BOOST_REQUIRE( parent && emitter );

  int rad_particle = -1;
  const SandiaDecay::Transition *transition = nullptr;

  for( size_t i = 0; !transition && (i < emitter->decaysToChildren.size()); ++i )
  {
    const SandiaDecay::Transition * const trans = emitter->decaysToChildren[i];
    for( size_t j = 0; !transition && (j < trans->products.size()); ++j )
    {
      if( (trans->products[j].type == SandiaDecay::GammaParticle)
         && (fabs(trans->products[j].energy - energy) < 1.0) )
      {
        transition = trans;
        rad_particle = static_cast<int>( j );
      }
    }
  }//for( loop over decays )

  BOOST_REQUIRE_MESSAGE( transition && (rad_particle >= 0),
                         "Could not find a " << energy << " keV gamma for " << emitter->symbol );

  peak.setNuclearTransition( parent, transition, rad_particle, PeakDef::SourceGammaType::NormalGamma );
}//void assign_nuclide_gamma(...)


/** Builds a Co60 activity/shielding fit where the 1173 keV peak is used, and the 1332 keV peak is
 fit but not used - the case the nominal-activity computation exists for.

 Peak areas are constructed from a known activity through the same efficiency and branching ratio
 the model uses, so the fit, and the activity the unused peak implies, both have a known answer.
 */
struct NominalActivityFixture
{
  const SandiaDecay::SandiaDecayDataBase *db = nullptr;
  const SandiaDecay::Nuclide *co60 = nullptr;
  const SandiaDecay::Nuclide *cs137 = nullptr;
  double distance = 100*PhysicalUnits::cm;
  double live_time = 100*PhysicalUnits::second;
  double true_activity = 5.0*PhysicalUnits::microCi;
  shared_ptr<DetectorPeakResponse> detector;
  shared_ptr<SpecUtils::Measurement> foreground;
  deque<shared_ptr<const PeakDef>> foreground_peaks;
  shared_ptr<ShieldingSourceFitCalc::ModelFitResults> results;
  shared_ptr<GammaInteractionCalc::ShieldingSourceChi2Fcn> chi2_fcn;

  /** @param extra_unused_cs137_peak Adds a 661 keV peak assigned to Cs137, which is not one of the
             fitted sources - it must be reported, but excluded from the evaluation.
      @param background_1332 If positive, a background peak at 1332 keV, with this many times the counts of the foreground one, is
             subtracted.
   */
  void run( const bool extra_unused_cs137_peak, const double background_1332 = 0.0 )
  {
    db = DecayDataBaseServer::database();
    BOOST_REQUIRE_MESSAGE( db, "Error initing SandiaDecayDataBase" );

    co60 = db->nuclide( "Co60" );
    cs137 = db->nuclide( "Cs137" );
    BOOST_REQUIRE( co60 && cs137 );

    detector = make_shared<DetectorPeakResponse>();
    detector->fromExpOfLogPowerSeries( {0.0f, 0.0f}, {}, distance, 5*PhysicalUnits::cm,
                                       PhysicalUnits::keV, 0, 3000*PhysicalUnits::keV,
                                       DetectorPeakResponse::EffGeometryType::FarFieldAbsolute );

    foreground = make_shared<SpecUtils::Measurement>();
    auto spec = make_shared<vector<float>>( 128, 1.0f );
    foreground->set_gamma_counts( spec, live_time, live_time );

    // Co60 emits both gammas essentially once per decay
    const double br_1173 = 0.9985, br_1332 = 0.999826;
    const double eff = detector->efficiency( 1173.0f, distance );

    const double area_1173 = true_activity * br_1173 * live_time * eff;
    const double area_1332 = true_activity * br_1332 * live_time
                             * detector->efficiency( 1332.0f, distance );

    {// The peak the fit uses
      auto peak = make_shared<PeakDef>( 1173.228, 10.0, area_1173 );
      peak->setPeakAreaUncert( sqrt(area_1173) );
      assign_nuclide_gamma( *peak, co60, co60, 1173.228 );
      peak->useForShieldingSourceFit( true );
      foreground_peaks.push_back( peak );
    }

    {// The peak that is fit, but not used by the model
      auto peak = make_shared<PeakDef>( 1332.492, 10.0, area_1332 );
      peak->setPeakAreaUncert( sqrt(area_1332) );
      assign_nuclide_gamma( *peak, co60, co60, 1332.492 );
      peak->useForShieldingSourceFit( false );
      foreground_peaks.push_back( peak );
    }

    if( extra_unused_cs137_peak )
    {
      const double area = 1000.0;
      auto peak = make_shared<PeakDef>( 661.657, 10.0, area );
      peak->setPeakAreaUncert( sqrt(area) );
      assign_nuclide_gamma( *peak, cs137, db->nuclide("Ba137m"), 661.657 );
      peak->useForShieldingSourceFit( false );
      foreground_peaks.push_back( peak );
    }//if( extra_unused_cs137_peak )

    ShieldingSourceFitCalc::SourceFitDef co60_src;
    co60_src.nuclide = co60;
    co60_src.activity = 2.0*true_activity;   //deliberately off, so the fit has to work
    co60_src.fitActivity = true;
    co60_src.age = 0.0;
    co60_src.fitAge = false;
    co60_src.ageDefiningNuc = nullptr;
    co60_src.sourceType = ShieldingSourceFitCalc::ModelSourceType::Point;

    ShieldingSourceFitCalc::ShieldingSourceFitOptions options;
    options.attenuate_for_air = false;
    // The DRF above states no efficiency uncertainty, so asking for one would (correctly) warn -
    //  callers pass None in that case, as SimpleActivityCalc does.
    options.drf_uncert_method = ShieldingSourceFitCalc::DrfUncertaintyMethod::None;

    GammaInteractionCalc::ShieldingSourceChi2Fcn::ShieldSourceInput chi_input;
    if( background_1332 > 0.0 )
    {
      options.background_peak_subtract = true;
      auto peak = make_shared<PeakDef>( 1332.492, 10.0, background_1332*area_1332 );
      peak->setPeakAreaUncert( sqrt(background_1332*area_1332) );
      chi_input.background = foreground;
      chi_input.background_peaks = make_shared<deque<shared_ptr<const PeakDef>>>( 1, peak );
    }//if( background_1332 > 0.0 )
    chi_input.config.distance = distance;
    chi_input.config.geometry = GammaInteractionCalc::GeometryType::Spherical;
    chi_input.config.sources = { co60_src };
    chi_input.config.options = options;
    chi_input.detector = detector;
    chi_input.foreground = foreground;
    chi_input.foreground_peaks = foreground_peaks;

    pair<shared_ptr<GammaInteractionCalc::ShieldingSourceChi2Fcn>, ShieldingSourceFitCalc::FitParameters>
                fcn_pars = GammaInteractionCalc::ShieldingSourceChi2Fcn::create( chi_input );

    chi2_fcn = fcn_pars.first;

    const shared_ptr<ShieldingSourceFitCalc::FitParameters> inputPrams
                    = make_shared<ShieldingSourceFitCalc::FitParameters>( fcn_pars.second );

    auto progress = make_shared<ShieldingSourceFitCalc::ModelFitProgress>();
    results = make_shared<ShieldingSourceFitCalc::ModelFitResults>();

    bool finished = false;
    ShieldingSourceFitCalc::fit_model( "", fcn_pars.first, inputPrams, progress,
                                       [](){}, results, [&finished](){ finished = true; } );

    BOOST_REQUIRE( finished );
    BOOST_REQUIRE( results->successful == ShieldingSourceFitCalc::ModelFitResults::FitStatus::Final );
  }//void run( const bool )

  /** Returns the supplemental entry for the peak at `energy`, or null. */
  const ShieldingSourceFitCalc::SupplementalPeakInfo *entry_for( const double energy ) const
  {
    for( const ShieldingSourceFitCalc::SupplementalPeakInfo &info : results->supplemental_peak_info )
    {
      if( info.peak && (fabs(info.peak->mean() - energy) < 1.0) )
        return &info;
    }
    return nullptr;
  }//entry_for(...)
};//struct NominalActivityFixture
}//namespace


BOOST_AUTO_TEST_CASE( NominalActivityRoundTrip )
{
  set_data_dir();

  NominalActivityFixture fixture;
  fixture.run( false );

  // The fit should recover the activity the peak areas were built from
  BOOST_REQUIRE_EQUAL( fixture.results->fit_src_info.size(), 1 );
  const double fit_activity = fixture.results->fit_src_info[0].activity;
  BOOST_CHECK_CLOSE( fit_activity, fixture.true_activity, 0.5 );

  // One entry per peak given to the fit
  BOOST_REQUIRE_EQUAL( fixture.results->supplemental_peak_info.size(), 2 );

  const ShieldingSourceFitCalc::SupplementalPeakInfo * const used = fixture.entry_for( 1173.228 );
  const ShieldingSourceFitCalc::SupplementalPeakInfo * const unused = fixture.entry_for( 1332.492 );
  BOOST_REQUIRE( used && unused );

  BOOST_CHECK( used->used_for_fit );
  BOOST_CHECK( !unused->used_for_fit );
  BOOST_CHECK( !used->synthetic && !unused->synthetic );

  // A used peak already contributed its answer, so it gets no implied activity
  BOOST_CHECK( !used->has_implied_activity );

  BOOST_REQUIRE_MESSAGE( unused->model_evaluated,
                         "The 1332 keV peak was not evaluated: " << unused->not_evaluated_reason );
  BOOST_REQUIRE( unused->has_implied_activity );

  // The strongest available check that the evaluation is consistent with the nominal answer: a
  //  peak that agrees with the model must reproduce the fitted activity.
  BOOST_CHECK_MESSAGE( fabs(unused->implied_activity - fit_activity) < 0.01*fit_activity,
        "Implied activity ("
        << PhysicalUnits::printToBestActivityUnits(unused->implied_activity,6)
        << ") did not reproduce the fitted activity ("
        << PhysicalUnits::printToBestActivityUnits(fit_activity,6) << ")" );

  BOOST_CHECK_CLOSE( unused->ratio_to_fit, 1.0, 1.0 );
  BOOST_CHECK( fabs(unused->num_sigma_off) < 3.0 );
  BOOST_CHECK( unused->counts_per_bq > 0.0 );
  BOOST_CHECK( !unused->shared_with_other_sources );
  BOOST_CHECK( !unused->is_volumetric_source );
  BOOST_CHECK( !unused->description.empty() );
  BOOST_CHECK( !unused->short_description.empty() );

  // Adding the unused peak must not change what the model predicts for the peaks the fit used;
  //  if it did, the gamma lines got re-clustered and the numbers above are not the nominal answer.
  BOOST_REQUIRE( fixture.results->peak_calc_details );
  BOOST_REQUIRE_EQUAL( fixture.results->peak_calc_details->size(), 1 );
  BOOST_CHECK_CLOSE( used->expected_counts,
                     fixture.results->peak_calc_details->front().expectedCounts, 1.0E-4 );

  // ...which is also what `compute_supplemental_peak_info` warns about, so there should be no
  //  warnings at all for this well separated pair.
  BOOST_CHECK_MESSAGE( fixture.results->warnings.empty(),
                       "Unexpected warning: "
                       << (fixture.results->warnings.empty() ? string() : fixture.results->warnings.front()) );

  // Every peak gets a detection-limit check, even though there is no real spectrum behind these
  //  peaks - it must fail cleanly rather than throw.
  for( const ShieldingSourceFitCalc::SupplementalPeakInfo &info : fixture.results->supplemental_peak_info )
    BOOST_CHECK( info.currie.computed || !info.currie.error_message.empty() );
}//BOOST_AUTO_TEST_CASE( NominalActivityRoundTrip )


BOOST_AUTO_TEST_CASE( NuclideNotFittedExcluded )
{
  set_data_dir();

  NominalActivityFixture fixture;
  fixture.run( true );  //adds a Cs137 peak, and Cs137 is not a fitted source

  BOOST_REQUIRE_EQUAL( fixture.results->supplemental_peak_info.size(), 3 );

  const ShieldingSourceFitCalc::SupplementalPeakInfo * const cs137 = fixture.entry_for( 661.657 );
  BOOST_REQUIRE( cs137 );

  // Adding a peak with a nuclide the fit does not have would shift every fit parameter, so it must
  //  be excluded from the evaluation - but still reported, with the reason.
  BOOST_CHECK( !cs137->model_evaluated );
  BOOST_CHECK( !cs137->has_implied_activity );
  BOOST_CHECK_MESSAGE( cs137->not_evaluated_reason.find("Cs137") != string::npos,
                       "Expected the reason to name Cs137, got: " << cs137->not_evaluated_reason );

  // ...and its presence must not disturb the peak that can be evaluated
  const ShieldingSourceFitCalc::SupplementalPeakInfo * const unused = fixture.entry_for( 1332.492 );
  BOOST_REQUIRE( unused );
  BOOST_REQUIRE( unused->has_implied_activity );

  const double fit_activity = fixture.results->fit_src_info[0].activity;
  BOOST_CHECK( fabs(unused->implied_activity - fit_activity) < 0.01*fit_activity );
}//BOOST_AUTO_TEST_CASE( NuclideNotFittedExcluded )


BOOST_AUTO_TEST_CASE( SupplementalPeakInfoJson )
{
  set_data_dir();

  NominalActivityFixture fixture;
  fixture.run( false );

  nlohmann::json data;
  BatchInfoLog::shield_src_fit_results_to_json( *fixture.results, fixture.detector, false, data );

  BOOST_REQUIRE( data.contains("SupplementalPeakInfo") );
  const nlohmann::json &supp = data["SupplementalPeakInfo"];

  // Every conditional key has a `Has*` sibling that is always present
  BOOST_REQUIRE( supp.contains("HasCurrieChecks") );
  BOOST_REQUIRE( supp.contains("HasNominalActivities") );
  BOOST_REQUIRE( supp.contains("AnyPeakNotUsedForFit") );
  BOOST_CHECK( supp["HasNominalActivities"].get<bool>() );
  BOOST_CHECK( supp["AnyPeakNotUsedForFit"].get<bool>() );

  BOOST_REQUIRE( supp.contains("AllPeaks") );
  BOOST_REQUIRE( supp["AllPeaks"].contains("Peaks") );
  BOOST_CHECK_EQUAL( supp["AllPeaks"]["Peaks"].size(), 2 );

  BOOST_REQUIRE( supp.contains("PeaksNotUsedForFit") );
  BOOST_REQUIRE_EQUAL( supp["PeaksNotUsedForFit"]["Peaks"].size(), 1 );

  const nlohmann::json &unused = supp["PeaksNotUsedForFit"]["Peaks"][0];
  BOOST_REQUIRE( unused.contains("HasNominalActivity") );
  BOOST_REQUIRE( unused["HasNominalActivity"].get<bool>() );
  BOOST_CHECK( unused.contains("ImpliedActivity") );
  BOOST_CHECK( unused.contains("ImpliedActivity_bq") );
  BOOST_CHECK( unused.contains("ImpliedActivity_uCi") );
  BOOST_CHECK( unused.contains("FitActivity_bq") );
  BOOST_CHECK( unused.contains("RatioToFitActivityStr") );
  BOOST_CHECK( unused.contains("NumSigmaOffStr") );
  BOOST_CHECK( unused.contains("CountsPerBq") );
  BOOST_CHECK( unused.contains("HasCaveats") );
  BOOST_CHECK( unused.contains("UsedForFit") );
  BOOST_CHECK( !unused["UsedForFit"].get<bool>() );
  BOOST_CHECK( unused.contains("SourceName") );
  BOOST_CHECK_EQUAL( unused["SourceName"].get<string>(), string("Co60") );

  // The whole object is absent when there is nothing to report, so reports written before this
  //  existed render unchanged.
  nlohmann::json empty_data;
  ShieldingSourceFitCalc::ModelFitResults no_supp;
  no_supp.successful = ShieldingSourceFitCalc::ModelFitResults::FitStatus::Final;
  no_supp.distance = fixture.distance;
  no_supp.geometry = GammaInteractionCalc::GeometryType::Spherical;
  BatchInfoLog::add_supplemental_peak_info_to_json( empty_data, no_supp.supplemental_peak_info,
                                                    fixture.detector, false );
  BOOST_CHECK( !empty_data.contains("SupplementalPeakInfo") );
}//BOOST_AUTO_TEST_CASE( SupplementalPeakInfoJson )


// A peak two nuclides contribute to, a generic shielding with no areal density, and warnings of the batch
BOOST_AUTO_TEST_CASE( ActivityReportDetails )
{
  set_data_dir();

  NominalActivityFixture fixture;
  fixture.run( false );
  BOOST_REQUIRE( fixture.results->source_calc_details && fixture.results->peak_calc_details );

  ShieldingSourceFitCalc::ModelFitResults &results = *fixture.results;
  results.warnings = { "A warning of the fit." };

  // Give the 1173 keV peak of Co60 a contribution from Cs137
  vector<GammaInteractionCalc::SourceDetails> sources = *results.source_calc_details;
  BOOST_REQUIRE_EQUAL( sources.size(), 1 );
  GammaInteractionCalc::SourceDetails cs137_src = sources[0];
  cs137_src.nuclide = fixture.cs137;
  cs137_src.activity = 5.0*PhysicalUnits::bq;
  cs137_src.activityUncertainty = 1.0*PhysicalUnits::bq;
  sources.push_back( cs137_src );
  results.source_calc_details.reset( new vector<GammaInteractionCalc::SourceDetails>( sources ) );

  vector<GammaInteractionCalc::PeakDetail> peaks = *results.peak_calc_details;
  BOOST_REQUIRE_EQUAL( peaks.size(), 1 );
  BOOST_REQUIRE_EQUAL( peaks[0].m_sources.size(), 1 );
  GammaInteractionCalc::PeakDetailSrc cs137_line = peaks[0].m_sources[0];
  cs137_line.nuclide = fixture.cs137;
  cs137_line.energy = 1174.0;
  peaks[0].m_sources.push_back( cs137_line );
  results.peak_calc_details.reset( new vector<GammaInteractionCalc::PeakDetail>( peaks ) );

  GammaInteractionCalc::ShieldingDetails shield;
  shield.m_name = "Generic";
  shield.m_is_generic = true;
  shield.m_an = 26.0;
  shield.m_ad = 0.0;
  shield.m_geometry = GammaInteractionCalc::GeometryType::Spherical;
  results.shield_calc_details.reset( new vector<GammaInteractionCalc::ShieldingDetails>( 1, shield ) );

  // The batch puts in all the warnings of a file, which include those of the fit, before the fit results
  nlohmann::json data;
  data["Warnings"] = vector<string>{ "Not fitting for a nuclide.", "A warning of the fit." };
  data["HasWarnings"] = true;
  BatchInfoLog::shield_src_fit_results_to_json( results, fixture.detector, true, data );
  BOOST_CHECK( data["HasWarnings"].get<bool>() );
  BOOST_CHECK( data["Warnings"] == nlohmann::json::array( {"Not fitting for a nuclide.", "A warning of the fit."} ) );

  // The calculation log only has the warnings of the fit
  nlohmann::json gui_data;
  BatchInfoLog::shield_src_fit_results_to_json( results, fixture.detector, true, gui_data );
  BOOST_CHECK( gui_data["HasWarnings"].get<bool>() );
  BOOST_CHECK( gui_data["Warnings"] == nlohmann::json::array( {"A warning of the fit."} ) );
  results.warnings.clear();
  gui_data = nlohmann::json();
  BatchInfoLog::shield_src_fit_results_to_json( results, fixture.detector, true, gui_data );
  BOOST_CHECK( !gui_data["HasWarnings"].get<bool>() );
  BOOST_CHECK( gui_data["Warnings"] == nlohmann::json::array() );

  // Each source of the peak has its own name and activity
  const nlohmann::json &peak_srcs = data["PeaksUsedForActivityFitting"]["Peaks"][0]["Sources"];
  BOOST_REQUIRE_EQUAL( peak_srcs.size(), 2 );
  BOOST_CHECK_EQUAL( peak_srcs[0]["Nuclide"].get<string>(), "Co60" );
  BOOST_CHECK_CLOSE( peak_srcs[0]["Activity_bq"].get<double>(), sources[0].activity/PhysicalUnits::bq, 1.0E-6 );
  BOOST_CHECK_CLOSE( peak_srcs[1]["Energy_keV"].get<double>(), 1174.0, 1.0E-6 );
  BOOST_CHECK_EQUAL( peak_srcs[1]["Nuclide"].get<string>(), "Cs137" );
  BOOST_CHECK_CLOSE( peak_srcs[1]["Activity_bq"].get<double>(), 5.0, 1.0E-6 );

  const nlohmann::json &shield_json = data["Shieldings"]["Shields"][0];
  BOOST_CHECK_EQUAL( shield_json.value( "AN", string() ), "26" );
  BOOST_CHECK_EQUAL( shield_json.value( "AD", string() ), "0" );

  // The reports are made
  BatchInfoLog::add_exe_info_to_json( data );
  data["Filename"] = "input.n42";
  data["HasFitResults"] = true;
  data["HasErrorMessage"] = false;
  data["Success"] = true;
  for( const pair<string,string> &key_val : BatchInfoLog::load_spectrum_chart_js_and_css() )
    data[key_val.first] = key_val.second;
  for( const pair<string,string> &key_val : BatchInfoLog::load_shielding_fit_plot_js_and_css() )
    data[key_val.first] = key_val.second;

  BatchPeak::BatchPeakFitOptions options = default_options();
  options.template_include_dir = "default";
  inja::Environment env = BatchInfoLog::get_default_inja_env( BatchInfoLog::template_include_dir(options) );
  for( const string type : { "txt", "html" } )
  {
    string rpt;
    try
    {
      rpt = BatchInfoLog::render_template( type, env, BatchInfoLog::TemplateRenderType::ActShieldIndividual, options, data );
    }catch( std::exception &e )
    {
      BOOST_ERROR( "Failed to make the " << type << " report: " << e.what() );
    }
    BOOST_CHECK( rpt.find( "Not fitting for a nuclide." ) != string::npos );
    if( type == "txt" )
      BOOST_CHECK_MESSAGE( rpt.find( "Generic: AN=26, AD=0 g/cm2." ) != string::npos, "Shielding not in:\n" << rpt );
  }//for( loop over reports )
}//BOOST_AUTO_TEST_CASE( ActivityReportDetails )


namespace
{
/** The JSON of the results of the fit, with what the batch tools add to it. */
nlohmann::json act_report_json( const NominalActivityFixture &fixture )
{
  nlohmann::json data;
  BatchInfoLog::shield_src_fit_results_to_json( *fixture.results, fixture.detector, false, data );
  BatchInfoLog::add_exe_info_to_json( data );
  data["Filename"] = "input.n42";
  data["HasFitResults"] = true;
  data["HasErrorMessage"] = false;
  data["Success"] = true;
  for( const char *asset : { "D3_JS", "SpectrumChart_JS", "SpectrumChart_CSS", "ShieldingSourceFitPlot_JS", "ShieldingSourceFitPlot_CSS" } )
    data[asset] = "";

  // Any spectrum will do, as it is only shown
  nlohmann::json peak_fit;
  BatchInfoLog::add_peak_fit_results_to_json( peak_fit, run_fit( {661.0}, {{661.0, 5000.0}}, default_options() ) );
  data["foreground"] = peak_fit["foreground"];
  return data;
}//act_report_json(...)
}//namespace


// If the background has more counts than the foreground, the activity a peak implies is negative
BOOST_AUTO_TEST_CASE( NegativeImpliedActivity )
{
  set_data_dir();

  NominalActivityFixture fixture;
  fixture.run( false, 1.5 );

  const ShieldingSourceFitCalc::SupplementalPeakInfo * const unused = fixture.entry_for( 1332.492 );
  BOOST_REQUIRE( unused && unused->has_implied_activity );
  BOOST_CHECK_CLOSE( unused->implied_activity, -0.5*fixture.true_activity, 1.0 );
  BOOST_CHECK_MESSAGE( unused->result_summary.find( "implies a Co60 activity of -2.500 uCi +- " ) != string::npos, unused->result_summary );

  const nlohmann::json data = act_report_json( fixture );
  const nlohmann::json &peak = data["SupplementalPeakInfo"]["PeaksNotUsedForFit"]["Peaks"][0];
  BOOST_CHECK_EQUAL( peak.value( "ImpliedActivity", string() ), "-2.5000 uCi" );
  BOOST_CHECK_CLOSE( peak.value( "ImpliedActivity_uCi", 0.0 ), -2.5, 1.0 );

  nlohmann::json summary = data;
  summary["Files"] = nlohmann::json::array( { data } );
  summary["ExemplarFile"] = "exemplar.n42";

  BatchPeak::BatchPeakFitOptions options = default_options();
  options.template_include_dir = "default";
  inja::Environment env = BatchInfoLog::get_default_inja_env( BatchInfoLog::template_include_dir( options ) );
  const auto check_report = [&]( const string &type, const BatchInfoLog::TemplateRenderType render_type, const nlohmann::json &json ){
    string rpt;
    try
    {
      rpt = BatchInfoLog::render_template( type, env, render_type, options, json );
    }catch( std::exception &e )
    {
      BOOST_ERROR( "Failed to make the " << type << " report: " << e.what() );
    }
    BOOST_CHECK_MESSAGE( rpt.find( "-2.5000 uCi" ) != string::npos, "No activity in the " << type << " report." );
  };//check_report
  check_report( "html", BatchInfoLog::TemplateRenderType::ActShieldIndividual, data );
  check_report( "html", BatchInfoLog::TemplateRenderType::ActShieldSummary, summary );
  check_report( "csv", BatchInfoLog::TemplateRenderType::ActShieldSummary, summary );
}//BOOST_AUTO_TEST_CASE( NegativeImpliedActivity )


// The number of parameters fit, the rows of the CSV with more than one file, and the activity templates of the README
BOOST_AUTO_TEST_CASE( ActivitySummaryReports )
{
  set_data_dir();

  NominalActivityFixture fixture;
  fixture.run( false );
  nlohmann::json data = act_report_json( fixture );
  BOOST_REQUIRE_EQUAL( data["NumFitParameters"].get<int>(), 1 );
  BOOST_REQUIRE_EQUAL( data["NumDof"].get<int>(), 0 );

  nlohmann::json summary = data;
  summary["Files"] = nlohmann::json::array( { data, data } );
  summary["Files"][1]["Filename"] = "other.n42";
  summary["ExemplarFile"] = "exemplar.n42";

  BatchPeak::BatchPeakFitOptions options = default_options();
  options.template_include_dir = "default";
  inja::Environment env = BatchInfoLog::get_default_inja_env( BatchInfoLog::template_include_dir( options ) );
  const BatchInfoLog::TemplateRenderType type = BatchInfoLog::TemplateRenderType::ActShieldSummary;
  const string html = BatchInfoLog::render_template( "html", env, type, options, summary );
  BOOST_CHECK( html.find( "<li>1 parameter&#32;fit, with 0 degrees of freedom</li>" ) != string::npos );

  const string csv = BatchInfoLog::render_template( "csv", env, type, options, summary );
  BOOST_CHECK( csv.find( "\nother.n42, Co60, " ) != string::npos );
  check_same_lines_with_trimming( "std_summary.tmplt.csv", csv, summary );

  // Without, and with, shielding
  for( const bool shielded : { false, true } )
  {
    if( shielded )
    {
      GammaInteractionCalc::ShieldingDetails shield;
      shield.m_name = "Generic";
      shield.m_is_generic = true;
      shield.m_an = 26.0;
      shield.m_ad = 0.0;
      shield.m_geometry = GammaInteractionCalc::GeometryType::Spherical;
      fixture.results->shield_calc_details.reset( new vector<GammaInteractionCalc::ShieldingDetails>( 2, shield ) );
      data = act_report_json( fixture );
    }//if( shielded )

    for( const string name : { "act_summary.tmplt.csv", "act_onepager.tmplt.txt" } )
    {
      const string text = render_readme_template( name, data, false );
      const vector<string> lines = filled_lines( text ), trimmed_lines = filled_lines( render_readme_template( name, data, true ) );
      BOOST_CHECK( lines.size() > 1 );
      BOOST_TEST_CONTEXT( name )
        BOOST_CHECK_EQUAL_COLLECTIONS( begin(trimmed_lines), end(trimmed_lines), begin(lines), end(lines) );
      if( shielded && (name == "act_onepager.tmplt.txt") )
        BOOST_CHECK_MESSAGE( text.find( "[2] Generic: AN = 26, AD = 0 g/cm2\n" ) != string::npos, text );
    }
  }//for( const bool shielded : { false, true } )
}//BOOST_AUTO_TEST_CASE( ActivitySummaryReports )


// If another source also contributes to a peak, the activity the peak implies, and the ratio said to be of this activity, must agree
BOOST_AUTO_TEST_CASE( ImpliedActivityOfSharedPeak )
{
  set_data_dir();

  const SandiaDecay::SandiaDecayDataBase * const db = DecayDataBaseServer::database();
  BOOST_REQUIRE( db );
  const SandiaDecay::Nuclide * const cs134 = db->nuclide( "Cs134" );
  const SandiaDecay::Nuclide * const bi207 = db->nuclide( "Bi207" );
  BOOST_REQUIRE( cs134 && bi207 );

  // Fits the activities of Cs134 and Bi207 to a peak of each.  The peak of Cs134 at 569.3 keV isnt used; most of it is the 569.7 keV of Bi207.
  const auto fit_with_unused_area = [&]( const double unused_area ) -> shared_ptr<ShieldingSourceFitCalc::ModelFitResults> {
    const double distance = 100*PhysicalUnits::cm, live_time = 100*PhysicalUnits::second;
    auto detector = make_shared<DetectorPeakResponse>();
    detector->fromExpOfLogPowerSeries( {0.0f, 0.0f}, {}, distance, 5*PhysicalUnits::cm, PhysicalUnits::keV, 0, 3000*PhysicalUnits::keV,
                                       DetectorPeakResponse::EffGeometryType::FarFieldAbsolute );
    auto foreground = make_shared<SpecUtils::Measurement>();
    foreground->set_gamma_counts( make_shared<vector<float>>( 128, 1.0f ), live_time, live_time );

    GammaInteractionCalc::ShieldingSourceChi2Fcn::ShieldSourceInput input;
    const auto add_peak = [&]( const SandiaDecay::Nuclide * const nuc, const double energy, const double area, const bool use ){
      const SandiaDecay::Transition *transition = nullptr;
      size_t index = 0;
      PeakDef::SourceGammaType type = PeakDef::NormalGamma;
      PeakDef::findNearestPhotopeak( nuc, energy, 0.2, false, -1.0, transition, index, type );
      BOOST_REQUIRE( transition );
      auto peak = make_shared<PeakDef>( energy, 1.0, area );
      peak->setPeakAreaUncert( sqrt(area) );
      peak->setNuclearTransition( nuc, transition, static_cast<int>(index), type );
      peak->useForShieldingSourceFit( use );
      input.foreground_peaks.push_back( peak );
    };//add_peak
    add_peak( cs134, 569.33, unused_area, false );
    add_peak( cs134, 795.86, 10000.0, true );
    add_peak( bi207, 1063.66, 8000.0, true );

    for( const SandiaDecay::Nuclide * const nuc : { cs134, bi207 } )
    {
      ShieldingSourceFitCalc::SourceFitDef src;
      src.nuclide = nuc;
      src.activity = 5.0*PhysicalUnits::microCi;
      src.fitActivity = true;
      src.age = 1.0*PhysicalUnits::year;
      src.fitAge = false;
      src.ageDefiningNuc = nullptr;
      src.sourceType = ShieldingSourceFitCalc::ModelSourceType::Point;
      input.config.sources.push_back( src );
    }//for( loop over the two sources )

    ShieldingSourceFitCalc::ShieldingSourceFitOptions options;
    options.attenuate_for_air = false;
    options.drf_uncert_method = ShieldingSourceFitCalc::DrfUncertaintyMethod::None;
    input.config.distance = distance;
    input.config.geometry = GammaInteractionCalc::GeometryType::Spherical;
    input.config.options = options;
    input.detector = detector;
    input.foreground = foreground;

    pair<shared_ptr<GammaInteractionCalc::ShieldingSourceChi2Fcn>, ShieldingSourceFitCalc::FitParameters> fcn_pars
                                                                  = GammaInteractionCalc::ShieldingSourceChi2Fcn::create( input );
    const auto params = make_shared<ShieldingSourceFitCalc::FitParameters>( fcn_pars.second );
    auto progress = make_shared<ShieldingSourceFitCalc::ModelFitProgress>();
    auto results = make_shared<ShieldingSourceFitCalc::ModelFitResults>();
    ShieldingSourceFitCalc::fit_model( "", fcn_pars.first, params, progress, [](){}, results, [](){} );
    BOOST_REQUIRE( results->successful == ShieldingSourceFitCalc::ModelFitResults::FitStatus::Final );
    return results;
  };//fit_with_unused_area

  const auto unused_info = []( const ShieldingSourceFitCalc::ModelFitResults &results ) -> ShieldingSourceFitCalc::SupplementalPeakInfo {
    for( const ShieldingSourceFitCalc::SupplementalPeakInfo &info : results.supplemental_peak_info )
    {
      if( !info.used_for_fit )
        return info;
    }
    BOOST_REQUIRE( false );
    return {};
  };//unused_info

  const ShieldingSourceFitCalc::SupplementalPeakInfo expected = unused_info( *fit_with_unused_area( 10000.0 ) );
  BOOST_REQUIRE( expected.has_implied_activity && expected.shared_with_other_sources );
  BOOST_REQUIRE( expected.other_srcs_expected_counts > 3.0*expected.nuclide_expected_counts );

  // Now with only half of the counts that are expected from Cs134
  const double area = expected.other_srcs_expected_counts + 0.5*expected.nuclide_expected_counts;
  const ShieldingSourceFitCalc::SupplementalPeakInfo info = unused_info( *fit_with_unused_area( area ) );
  BOOST_REQUIRE( info.has_implied_activity );
  BOOST_CHECK_CLOSE( info.implied_activity, 0.5*info.fit_activity, 0.1 );
  BOOST_CHECK_MESSAGE( info.result_summary.find( "which is 0.50 times the fitted activity" ) != string::npos, info.result_summary );
}//BOOST_AUTO_TEST_CASE( ImpliedActivityOfSharedPeak )


// The example of the README for templates that are used for single files, as well as for the summary of a batch
BOOST_AUTO_TEST_CASE( ReadmeSingleFileOrBatchExample )
{
  set_data_dir();

  vector<char> contents;
  SpecUtils::load_file_data( SpecUtils::append_path( BatchInfoLog::default_template_dir(), "README.md" ).c_str(), contents );
  const string readme( begin(contents), end(contents) ), start = "```jinja\n";
  const size_t start_pos = readme.find( start, readme.find( "\n### 10.6 " ) );
  BOOST_REQUIRE( start_pos != string::npos );
  const string tmplt = readme.substr( start_pos + start.size(), readme.find( "\n```\n", start_pos ) + 1 - start_pos - start.size() );
  BOOST_REQUIRE( tmplt.find( "exists(\"Files\")" ) != string::npos );

  const nlohmann::json single = nlohmann::json::parse( R"({"Filename": "a.n42", "Success": true})" );
  const nlohmann::json batch = nlohmann::json::parse( R"({"Files": [ {"Filename": "a.n42", "Success": true}, {"Filename": "b.n42", "Success": false} ]})" );

  for( const bool trim : { false, true } )
  {
    inja::Environment env = BatchInfoLog::get_default_inja_env( "" );
    env.set_trim_blocks( trim );
    const auto lines = [&]( const nlohmann::json &data ) -> vector<string> {
      try
      {
        return filled_lines( env.render( tmplt, data ) );
      }catch( std::exception &e )
      {
        BOOST_ERROR( "Failed to render the example: " << e.what() );
      }
      return {};
    };//lines
    const vector<string> single_lines = lines( single ), batch_lines = lines( batch );
    BOOST_REQUIRE_EQUAL( single_lines.size(), 1 );
    BOOST_CHECK( single_lines[0].find( "Single file: a.n42" ) != string::npos );
    BOOST_CHECK_EQUAL( batch_lines.size(), 3 );
    if( batch_lines.size() == 3 )
    {
      BOOST_CHECK( batch_lines[0].find( "Batch run: 2 files" ) != string::npos );
      BOOST_CHECK( batch_lines[1].find( "- a.n42: true" ) != string::npos );
      BOOST_CHECK( batch_lines[2].find( "- b.n42: false" ) != string::npos );
    }
  }//for( const bool trim : { false, true } )
}//BOOST_AUTO_TEST_CASE( ReadmeSingleFileOrBatchExample )


// The calculation log window makes the supplied text report with trim_blocks on, and the batch tools with it off
BOOST_AUTO_TEST_CASE( TextLogOfAgeLowerLimit )
{
  set_data_dir();

  NominalActivityFixture fixture;
  fixture.run( false );
  BOOST_REQUIRE_EQUAL( fixture.results->fit_src_info.size(), 1 );
  nlohmann::json data = act_report_json( fixture );
  BOOST_REQUIRE_EQUAL( data["Sources"].size(), 1 );
  data["Sources"][0]["AgeIsLowerLimit"] = true;
  data["Sources"][0]["AgeDisplay"] = "60+ y";
  data["Sources"][0]["AgeNote"] = "The peaks used can't determine the age past about 60 y.";

  BatchPeak::BatchPeakFitOptions options = default_options();
  options.template_include_dir = "default";
  inja::Environment env = BatchInfoLog::get_default_inja_env( BatchInfoLog::template_include_dir( options ) );
  const string batch = BatchInfoLog::render_template( "txt", env, BatchInfoLog::TemplateRenderType::ActShieldIndividual, options, data );
  const string window = env.render_file( "std_fit_log.tmplt.txt", data );
  BOOST_CHECK( batch.find( "at fit age 60+ y (The peaks used can't determine" ) != string::npos );
  BOOST_CHECK_MESSAGE( window.find( "at fit age 60+ y (The peaks used can't determine" ) != string::npos,
                       window.substr( (std::min)( window.find( "fit activity" ), window.size() ), 250 ) );
}//BOOST_AUTO_TEST_CASE( TextLogOfAgeLowerLimit )


BOOST_AUTO_TEST_CASE( InjaStringCallbacks )
{
  set_data_dir();

  inja::Environment env = BatchInfoLog::get_default_inja_env( "" );

  const auto render = [&env]( const string &fcn, const string &arg ) -> string {
    return env.render( "{{ " + fcn + "(\"" + arg + "\") }}", nlohmann::json::object() );
  };

  const vector<pair<string,string>> nuc_cases{
    {"Co60", "CO-60"}, {"Tc99m", "TC-99M"}, {"tc-99m", "TC-99M"}, {"U235", "U-235"},
    {"238U", "U-238"}, {"Pa234m", "PA-234M"},
    {"Pb", "PB"}, {"u", "U"}, {"uranium", "U"}, {"lead x-ray", "PB"}, {"Pb-xray", "PB"},
    {"Co-600", "Co-600"}, {"H(n,g)", "H(n,g)"}, {"Al27(a,a)", "Al27(a,a)"}, {"", ""}
  };

  for( const pair<string,string> &c : nuc_cases )
    BOOST_CHECK_MESSAGE( render( "nuclideUpper", c.first ) == c.second,
                         "nuclideUpper(\"" << c.first << "\") gave '"
                         << render( "nuclideUpper", c.first ) << "', expected '" << c.second << "'" );

  const vector<pair<string,string>> file_cases{
    {"some_file.n42", "some_file"}, {"/a/b.c/some_file.n42", "/a/b.c/some_file"},
    {"some.file.n42", "some.file"}, {"no_ext", "no_ext"}, {".profile", ".profile"},
    {"dir.d/", "dir.d/"}, {"", ""}
  };

  for( const pair<string,string> &c : file_cases )
    BOOST_CHECK_MESSAGE( render( "removeExtension", c.first ) == c.second,
                         "removeExtension(\"" << c.first << "\") gave '"
                         << render( "removeExtension", c.first ) << "', expected '" << c.second << "'" );

  // Works on JSON values, as templates will actually use it
  nlohmann::json data;
  data["Filename"] = "input.n42";
  data["Nuclide"] = "Cs137";
  BOOST_CHECK_EQUAL( env.render( "{{ removeExtension(Filename) }}_{{ nuclideUpper(Nuclide) }}", data ),
                     string("input_CS-137") );
}//BOOST_AUTO_TEST_CASE( InjaStringCallbacks )




// A weak real peak in sparse data is fit by Poisson likelihood, so its shape test (`peak_hypothesis_threshold`)
//  must judge it by Poisson deviance.  Judged by modified-Neyman chi2 instead, the null's least-squares
//  refit beats the likelihood fit on that statistic: this draw (one of ~3% at this area) was dropped.
BOOST_AUTO_TEST_CASE( SparsePeakShapeTestUsesDeviance )
{
  set_data_dir();
  const shared_ptr<SpecMeas> meas = sparse_spec_meas( 22.0, 0.6, 24 );
  const shared_ptr<const SpecUtils::Measurement> data = meas->measurements().front();
  const shared_ptr<SpecMeas> exemplar = make_exemplar( { 661.0 } );

  // The fitted peak without the shape test: in a sparse ROI; the Neyman test rejects it, the deviance test keeps it.
  BatchPeak::BatchPeakFitOptions no_shape_test = default_options();
  no_shape_test.peak_hypothesis_threshold = 0.0;
  const BatchPeak::BatchPeakFitResult untested
                 = BatchPeak::fit_peaks_in_file( "exemplar.n42", {}, exemplar, "input.n42", meas, {}, no_shape_test );
  BOOST_REQUIRE_EQUAL( untested.fit_peaks.size(), 1 );
  const PeakDef &peak = *untested.fit_peaks.front();
  BOOST_CHECK( PeakFitLM::is_sparse_roi( { untested.fit_peaks.front() }, data ) );
  BOOST_CHECK( !chi2_significance_test( peak, 0.0, 1.0, {}, data, false ) );
  BOOST_CHECK( chi2_significance_test( peak, 0.0, 1.0, {}, data, true ) );

  // With the default thresholds the peak is kept.
  const BatchPeak::BatchPeakFitResult result
                 = BatchPeak::fit_peaks_in_file( "exemplar.n42", {}, exemplar, "input.n42", meas, {}, default_options() );
  BOOST_REQUIRE_EQUAL( result.fit_peaks.size(), 1 );
  BOOST_CHECK_CLOSE( result.fit_peaks.front()->mean(), 661.0, 1.0 );
}//BOOST_AUTO_TEST_CASE( SparsePeakShapeTestUsesDeviance )
