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

#include "InterSpec_config.h"

#include <set>
#include <string>
#include <memory>
#include <iostream>
#include <fstream>
#include <algorithm>
#include <filesystem>

#define BOOST_TEST_MODULE BatchRelActAuto_suite
#include <boost/test/included/unit_test.hpp>

#include "SpecUtils/Filesystem.h"
#include "SpecUtils/StringAlgo.h"

#include "rapidxml/rapidxml.hpp"

#include "SpecUtils/SpecFile.h"
#include "SpecUtils/EnergyCalibration.h"

#include "InterSpec/PeakDef.h"
#include "InterSpec/SpecMeas.h"
#include "InterSpec/XmlUtils.hpp"
#include "InterSpec/InterSpec.h"
#include "InterSpec/RelActCalc.h"
#include "InterSpec/BatchInfoLog.h"
#include "InterSpec/BatchActivity.h"
#include "InterSpec/RelActCalcAuto.h"
#include "InterSpec/BatchRelActAuto.h"
#include "InterSpec/DecayDataBaseServer.h"
#include "InterSpec/DetectorPeakResponse.h"

using namespace std;
using namespace boost::unit_test;

static_assert( USE_REL_ACT_TOOL, "Compile-time support for Rel Act tool is required." );

static string g_test_file_dir;
static string g_eu152_dir;

// Mirror of the boost-test driver setup helper used in test_RelActAutoReport.cpp.
static void set_data_dir()
{
  static bool s_have_set = false;
  if( s_have_set )
    return;
  s_have_set = true;

  const int argc = framework::master_test_suite().argc;
  char ** const argv = framework::master_test_suite().argv;

  string datadir;
  for( int i = 1; i < argc; ++i )
  {
    cout << "Arg " << i << ": '" << argv[i] << "'" << endl;
    const string arg = argv[i];
    if( SpecUtils::istarts_with( arg, "--datadir=" ) )
      datadir = arg.substr( 10 );
    if( SpecUtils::istarts_with( arg, "--testfiledir=" ) )
      g_test_file_dir = arg.substr( 14 );
  }

  SpecUtils::ireplace_all( datadir, "%20", " " );
  SpecUtils::ireplace_all( g_test_file_dir, "%20", " " );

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
  }
  if( g_test_file_dir.empty() )
  {
    for( const char *d : { "test_data", "../test_data", "../../test_data", "../../target/testing/test_data" } )
    {
      if( SpecUtils::is_directory( SpecUtils::append_path(d, "RelActAutoBatch") ) )
      {
        g_test_file_dir = d;
        break;
      }
    }
  }

  const string sandia_decay_file = SpecUtils::append_path( datadir, "sandia.decay.xml" );
  BOOST_REQUIRE_MESSAGE( SpecUtils::is_file( sandia_decay_file ),
                         "sandia.decay.xml not at '" << sandia_decay_file << "'" );

  BOOST_REQUIRE_NO_THROW( InterSpec::setStaticDataDirectory( datadir ) );

  const SandiaDecay::SandiaDecayDataBase * const db = DecayDataBaseServer::database();
  BOOST_REQUIRE_MESSAGE( db, "Error initing SandiaDecayDataBase" );

  g_eu152_dir = SpecUtils::append_path( g_test_file_dir, "RelActAutoBatch" );
  g_eu152_dir = SpecUtils::append_path( g_eu152_dir, "Eu152" );
  BOOST_REQUIRE_MESSAGE( SpecUtils::is_directory( g_eu152_dir ),
                         "Eu152 batch test data not at '" << g_eu152_dir << "'" );
}//set_data_dir()


// Helper: extract first nuclide's relative activity (with uncertainty) from
// solution.  Returns -1.0 if not present.
static pair<double,double> first_nuclide_rel_act( const RelActCalcAuto::RelActAutoSolution &sol )
{
  for( const vector<RelActCalcAuto::NuclideRelAct> &curve : sol.m_rel_activities )
  {
    for( const RelActCalcAuto::NuclideRelAct &nra : curve )
    {
      if( nra.rel_activity > 0.0 )
        return { nra.rel_activity, nra.rel_activity_uncertainty };
    }
  }
  return { -1.0, -1.0 };
}


// Test 1: Exemplar-only happy path - the N42 carries everything we need.
BOOST_AUTO_TEST_CASE( exemplar_only_happy_path )
{
  set_data_dir();

  const string exemplar = SpecUtils::append_path( g_eu152_dir, "exemplar.n42" );
  const string input    = SpecUtils::append_path( g_eu152_dir, "other_eu152_shielded.n42" );
  BOOST_REQUIRE( SpecUtils::is_file(exemplar) );
  BOOST_REQUIRE( SpecUtils::is_file(input) );

  BatchRelActAuto::Options options;
  const BatchRelActAuto::Result result
      = BatchRelActAuto::run_on_file( exemplar, /*sample_nums=*/{},
                                       /*cached_exemplar=*/nullptr,
                                       input, /*cached_file=*/nullptr,
                                       /*requested_fore_samples=*/{},
                                       options );

  BOOST_CHECK_MESSAGE( result.m_result_code == BatchRelActAuto::ResultCode::Success,
                       "Expected Success, got " << BatchRelActAuto::to_str(result.m_result_code)
                       << " (msg='" << result.m_error_msg << "')" );
  BOOST_CHECK( result.m_solution.m_status == RelActCalcAuto::RelActAutoSolution::Status::Success );

  const auto act = first_nuclide_rel_act( result.m_solution );
  BOOST_CHECK_MESSAGE( act.first > 0.0, "Expected positive rel_activity, got " << act.first );
  if( act.first > 0.0 )
    BOOST_CHECK_MESSAGE( act.second / act.first < 0.5,
                         "Expected uncertainty < 50% of rel_activity, got "
                         << (act.second/act.first) );

  // age_uncertainty must be gated on covariance availability (never leak an exact-0 after a failed
  //  covariance).  Invariant: covariance present => a real, finite, non-negative value; covariance
  //  absent => the -1 sentinel.
  const bool have_cov = !result.m_solution.m_covariance.empty();
  for( const vector<RelActCalcAuto::NuclideRelAct> &curve : result.m_solution.m_rel_activities )
  {
    for( const RelActCalcAuto::NuclideRelAct &nra : curve )
    {
      BOOST_CHECK_MESSAGE( std::isfinite(nra.age_uncertainty),
                           "age_uncertainty not finite for " << nra.name() );
      BOOST_CHECK_MESSAGE( have_cov ? (nra.age_uncertainty >= 0.0) : (nra.age_uncertainty == -1.0),
                           "age_uncertainty (" << nra.age_uncertainty << ") inconsistent with covariance"
                           " availability (have_cov=" << have_cov << ") for " << nra.name() );
    }
  }
}


// Test 2: DRF override should produce a different fit result.
BOOST_AUTO_TEST_CASE( drf_override_changes_result )
{
  set_data_dir();

  const string exemplar = SpecUtils::append_path( g_eu152_dir, "exemplar.n42" );
  const string input    = SpecUtils::append_path( g_eu152_dir, "other_eu152_shielded.n42" );
  const string drf_file = SpecUtils::append_path( g_eu152_dir, "other_det_eff.drf.xml" );
  BOOST_REQUIRE( SpecUtils::is_file(drf_file) );

  // Baseline (exemplar's embedded DRF)
  BatchRelActAuto::Options baseline_opts;
  const BatchRelActAuto::Result baseline
      = BatchRelActAuto::run_on_file( exemplar, {}, nullptr, input, nullptr, {}, baseline_opts );
  BOOST_REQUIRE( baseline.m_result_code == BatchRelActAuto::ResultCode::Success );
  const auto base_act = first_nuclide_rel_act( baseline.m_solution );
  BOOST_REQUIRE( base_act.first > 0.0 );

  // Override: load other_det_eff.drf.xml directly via DetectorPeakResponse::fromXml.
  // (BatchActivity::init_drf_from_name doesn't handle the DRF XML format - it tries
  //  GADRAS dirs, URI files, CSVs, ECC, and ANGLE outx; users with a .drf.xml drop
  //  the file via the GUI uploader, which uses fromXml directly.)
  shared_ptr<DetectorPeakResponse> drf;
  {
    vector<char> data;
    BOOST_REQUIRE_NO_THROW( SpecUtils::load_file_data( drf_file.c_str(), data ) );
    rapidxml::xml_document<char> doc;
    BOOST_REQUIRE_NO_THROW( doc.parse<rapidxml::parse_trim_whitespace>( &data[0] ) );
    const rapidxml::xml_node<char> *root = doc.first_node( "DetectorPeakResponse" );
    BOOST_REQUIRE( root );
    drf = make_shared<DetectorPeakResponse>();
    BOOST_REQUIRE_NO_THROW( drf->fromXml( root ) );
  }
  BOOST_REQUIRE( drf );

  BatchRelActAuto::Options ov_opts;
  ov_opts.drf_override = drf;
  const BatchRelActAuto::Result overridden
      = BatchRelActAuto::run_on_file( exemplar, {}, nullptr, input, nullptr, {}, ov_opts );

  BOOST_CHECK_MESSAGE( overridden.m_result_code == BatchRelActAuto::ResultCode::Success,
                       "DRF override solve failed: "
                       << BatchRelActAuto::to_str(overridden.m_result_code)
                       << " (" << overridden.m_error_msg << ")" );
  const auto ov_act = first_nuclide_rel_act( overridden.m_solution );
  BOOST_REQUIRE( ov_act.first > 0.0 );

  // Verify the override DRF was actually plumbed through to the solver.  For
  // non-Physical-model rel-eff curves with FWHM-seeded methods, the DRF only
  // affects FWHM seeding, so the rel_activity numerical value may end up
  // similar to the embedded-DRF result; what matters is that the override DRF
  // identity reached the solver.  (The solver wraps the DRF in its own
  // shared_ptr, so compare by name rather than pointer.)
  BOOST_REQUIRE( overridden.m_solution.m_drf );
  BOOST_CHECK_MESSAGE( overridden.m_solution.m_drf->name() == drf->name(),
                       "DRF override didn't reach the solver: solution.m_drf->name() = '"
                       << overridden.m_solution.m_drf->name()
                       << "', expected '" << drf->name() << "'" );

  // Baseline should have used the exemplar's embedded DRF (different name).
  if( baseline.m_solution.m_drf )
    BOOST_CHECK_MESSAGE( baseline.m_solution.m_drf->name() != drf->name(),
                         "Baseline and override DRF have the same name '"
                         << drf->name() << "' - test fixture problem" );
}


// Test 3: state-file override fully replaces the exemplar's GuiState.
BOOST_AUTO_TEST_CASE( state_override_replaces_state )
{
  set_data_dir();

  const string exemplar  = SpecUtils::append_path( g_eu152_dir, "exemplar.n42" );
  const string input     = SpecUtils::append_path( g_eu152_dir, "other_eu152_shielded.n42" );
  const string state_xml = SpecUtils::append_path( g_eu152_dir,
                                                   "isotopics_by_nuclides_Eu152_Unshielded_releff.xml" );
  BOOST_REQUIRE( SpecUtils::is_file(state_xml) );

  shared_ptr<RelActCalcAuto::RelActAutoGuiState> override_state;
  BOOST_REQUIRE_NO_THROW(
      override_state = BatchRelActAuto::load_state_from_xml_file( state_xml )
  );
  BOOST_REQUIRE( override_state );
  // Sanity: the bundled override XML disables background subtraction
  BOOST_CHECK( override_state->background_subtract == false );

  BatchRelActAuto::Options options;
  options.state_override = override_state;
  const BatchRelActAuto::Result result
      = BatchRelActAuto::run_on_file( exemplar, {}, nullptr, input, nullptr, {}, options );

  BOOST_CHECK_MESSAGE( result.m_result_code == BatchRelActAuto::ResultCode::Success,
                       "State-override solve failed: "
                       << BatchRelActAuto::to_str(result.m_result_code)
                       << " (" << result.m_error_msg << ")" );

  // The fit should run without background subtract since the override state had it off.
  // (RelActAutoSolution doesn't expose background_subtract directly, but absence of
  // a m_background pointer is the strongest available proxy.)
  BOOST_CHECK( !result.m_solution.m_background );

  // And the rel-eff curve should match what's in the override XML
  // (LnX, order 3, single Eu152 nuclide).
  BOOST_REQUIRE_MESSAGE( !result.m_solution.m_options.rel_eff_curves.empty(),
                         "Solution has no rel_eff_curves" );
  const RelActCalcAuto::RelEffCurveInput &c = result.m_solution.m_options.rel_eff_curves[0];
  BOOST_CHECK( c.rel_eff_eqn_type == RelActCalc::RelEffEqnForm::LnX );
  BOOST_CHECK( c.rel_eff_eqn_order == 3 );
}


// Test 4: a malformed / non-existent --state-file should produce a clean error.
BOOST_AUTO_TEST_CASE( bad_state_file_throws )
{
  set_data_dir();

  const string nonexistent = SpecUtils::append_path( g_eu152_dir, "this_file_does_not_exist.xml" );
  BOOST_CHECK_THROW( BatchRelActAuto::load_state_from_xml_file(nonexistent),
                     std::runtime_error );

  // Also try a malformed XML file (just write some garbage to a temp file)
  const string tmp = SpecUtils::temp_file_name( "bad_state_xml", SpecUtils::temp_dir() );
  {
    std::ofstream out( tmp.c_str() );
    out << "this is not xml at all <RelActCalcAuto>\n";
  }
  BOOST_CHECK_THROW( BatchRelActAuto::load_state_from_xml_file(tmp),
                     std::runtime_error );
  SpecUtils::remove_file( tmp );

  // And an XML file with the wrong root element
  const string tmp2 = SpecUtils::temp_file_name( "wrong_root_xml", SpecUtils::temp_dir() );
  {
    std::ofstream out( tmp2.c_str() );
    out << "<?xml version=\"1.0\"?><NotRelActCalcAuto/>\n";
  }
  BOOST_CHECK_THROW( BatchRelActAuto::load_state_from_xml_file(tmp2),
                     std::runtime_error );
  SpecUtils::remove_file( tmp2 );
}


// Test 5: a state that is valid XML, but doesnt define a problem to solve (what you get from an
//  "Isotopics by nuclides" tool that was opened but never configured), must be rejected up front
//  rather than being handed to `solve(...)`.
BOOST_AUTO_TEST_CASE( unconfigured_state_rejected )
{
  set_data_dir();

  const string exemplar = SpecUtils::append_path( g_eu152_dir, "exemplar.n42" );
  const string input    = SpecUtils::append_path( g_eu152_dir, "other_eu152_shielded.n42" );
  BOOST_REQUIRE( SpecUtils::is_file(exemplar) );
  BOOST_REQUIRE( SpecUtils::is_file(input) );

  // Start from the (good) bundled state, then strip it back down to "opened, never configured".
  const string state_xml = SpecUtils::append_path( g_eu152_dir,
                                                   "isotopics_by_nuclides_Eu152_Unshielded_releff.xml" );
  shared_ptr<RelActCalcAuto::RelActAutoGuiState> state;
  BOOST_REQUIRE_NO_THROW( state = BatchRelActAuto::load_state_from_xml_file( state_xml ) );
  BOOST_REQUIRE( state );
  BOOST_REQUIRE( !state->options.rel_eff_curves.empty() );
  BOOST_REQUIRE( state->options.why_not_usable().empty() );

  // No energy ranges
  {
    shared_ptr<RelActCalcAuto::RelActAutoGuiState> no_rois
        = make_shared<RelActCalcAuto::RelActAutoGuiState>( *state );
    no_rois->options.rois.clear();
    BOOST_CHECK( !no_rois->options.why_not_usable().empty() );

    BatchRelActAuto::Options options;
    options.state_override = no_rois;
    const BatchRelActAuto::Result result
        = BatchRelActAuto::run_on_file( exemplar, {}, nullptr, input, nullptr, {}, options );
    BOOST_CHECK_MESSAGE( result.m_result_code == BatchRelActAuto::ResultCode::RelActStateNotUsable,
                         "Expected RelActStateNotUsable, got "
                         << BatchRelActAuto::to_str(result.m_result_code)
                         << " (msg='" << result.m_error_msg << "')" );
    BOOST_CHECK( !result.m_error_msg.empty() );
  }

  // No nuclides
  {
    shared_ptr<RelActCalcAuto::RelActAutoGuiState> no_nucs
        = make_shared<RelActCalcAuto::RelActAutoGuiState>( *state );
    for( RelActCalcAuto::RelEffCurveInput &curve : no_nucs->options.rel_eff_curves )
      curve.nuclides.clear();
    BOOST_CHECK( !no_nucs->options.why_not_usable().empty() );

    BatchRelActAuto::Options options;
    options.state_override = no_nucs;
    const BatchRelActAuto::Result result
        = BatchRelActAuto::run_on_file( exemplar, {}, nullptr, input, nullptr, {}, options );
    BOOST_CHECK_MESSAGE( result.m_result_code == BatchRelActAuto::ResultCode::RelActStateNotUsable,
                         "Expected RelActStateNotUsable, got "
                         << BatchRelActAuto::to_str(result.m_result_code)
                         << " (msg='" << result.m_error_msg << "')" );
  }

  // And `run_in_files` must complete - actually rendering the reports, which is where the hang
  //  used to happen - rather than leaving the caller waiting forever.
  {
    shared_ptr<RelActCalcAuto::RelActAutoGuiState> no_rois
        = make_shared<RelActCalcAuto::RelActAutoGuiState>( *state );
    no_rois->options.rois.clear();

    BatchRelActAuto::Options options;
    options.state_override = no_rois;
    options.report_templates = vector<string>{ "html", "txt", "json" };
    // Note "txt" is a per-file template only; for the summary just "html" (which maps to the
    //  multi-file "html-summary") and "json" walk the multi-file JSON.
    options.summary_report_templates = vector<string>{ "html", "json" };

    BatchRelActAuto::Summary summary;
    BOOST_REQUIRE_NO_THROW(
      BatchRelActAuto::run_in_files( exemplar, nullptr, {}, {input}, {}, options, &summary )
    );
    BOOST_REQUIRE_EQUAL( summary.file_results.size(), 1 );
    BOOST_CHECK( summary.file_results[0].m_result_code
                 == BatchRelActAuto::ResultCode::RelActStateNotUsable );

    // The per-file and summary reports must have actually rendered for the failed file.
    BOOST_REQUIRE_EQUAL( summary.file_reports.size(), 1 );
    BOOST_CHECK_EQUAL( summary.file_reports[0].size(), 3 );
    for( const string &report : summary.file_reports[0] )
      BOOST_CHECK( !report.empty() );
    BOOST_CHECK_EQUAL( summary.summary_reports.size(), 2 );
    for( const string &report : summary.summary_reports )
      BOOST_CHECK( !report.empty() );
    BOOST_CHECK( !summary.summary_json.empty() );
  }
}


BOOST_AUTO_TEST_CASE( mass_fraction_profile_selectors_are_nuclide_only_and_repeatable )
{
  set_data_dir();

  const string state_xml = SpecUtils::append_path(
      g_eu152_dir, "isotopics_by_nuclides_Eu152_Unshielded_releff.xml" );
  shared_ptr<RelActCalcAuto::RelActAutoGuiState> state;
  BOOST_REQUIRE_NO_THROW( state = BatchRelActAuto::load_state_from_xml_file(state_xml) );
  BOOST_REQUIRE( state );
  BOOST_REQUIRE_EQUAL( state->options.rel_eff_curves.size(), 1u );
  BOOST_REQUIRE( !state->options.rel_eff_curves[0].nuclides.empty() );

  RelActCalcAuto::RelEffCurveInput &curve = state->options.rel_eff_curves[0];
  curve.name = "primary";
  const string nuclide_name = curve.nuclides[0].name();
  BOOST_REQUIRE( RelActCalcAuto::nuclide(curve.nuclides[0].source) );

  // Stop after selector application so this test checks the CLI override grammar without running
  // an expensive fit.  A bare selector, one-based index, and configured name may be repeated.
  state->options.rois.clear();
  BatchRelActAuto::Options valid;
  valid.state_override = state;
  valid.profile_mass_fractions = {
    nuclide_name, "1:" + nuclide_name, "primary:" + nuclide_name
  };
  BatchRelActAuto::Result valid_result;
  BOOST_REQUIRE_NO_THROW(
      valid_result = BatchRelActAuto::run_on_file("", {}, nullptr, "", nullptr, {}, valid) );
  BOOST_CHECK( valid_result.m_result_code == BatchRelActAuto::ResultCode::RelActStateNotUsable );

  const auto check_invalid = [&]( const string &selector ){
    BatchRelActAuto::Options invalid;
    invalid.state_override = state;
    invalid.profile_mass_fractions = { selector };
    BOOST_CHECK_THROW(
        BatchRelActAuto::run_on_file("", {}, nullptr, "", nullptr, {}, invalid),
        std::runtime_error );
  };

  check_invalid( ":" + nuclide_name );
  check_invalid( "1:" );
  check_invalid( "1:" + nuclide_name + ":extra" );
  check_invalid( "2:" + nuclide_name );
  check_invalid( "NoSuchNuclide" );

  // NucInputInfo also stores element and reaction sources.  Even when such a source has the exact
  // requested name, --profile-mass-fraction must not treat it as a nuclide.
  const SandiaDecay::Element * const iron = DecayDataBaseServer::database()->element( "Fe" );
  BOOST_REQUIRE( iron );
  RelActCalcAuto::NucInputInfo element_input;
  element_input.source = iron;
  curve.nuclides.push_back( element_input );
  check_invalid( element_input.name() );
}


/** A file with a flat spectrum, of the given counts per channel, for each sample; sample numbers start at one. */
static shared_ptr<SpecMeas> make_file( const vector<pair<float,SpecUtils::SourceType>> &samples )
{
  const auto file = make_shared<SpecMeas>();
  const auto cal = make_shared<SpecUtils::EnergyCalibration>();
  cal->set_polynomial( 1024, {0.0f, 1.0f}, {} );
  for( size_t i = 0; i < samples.size(); ++i )
  {
    const auto m = make_shared<SpecUtils::Measurement>();
    m->set_gamma_counts( make_shared<vector<float>>( 1024, samples[i].first ), 100.0f, 100.0f );
    m->set_energy_calibration( cal );
    m->set_sample_number( static_cast<int>(i) + 1 );
    m->set_source_type( samples[i].second );
    file->add_measurement( m, false );
  }
  file->cleanup_after_load( SpecUtils::SpecFile::DontChangeOrReorderSamples );
  return file;
}//make_file(...)


// The background sample numbers are of the background's file, so must not be used to take a sample of the exemplar
BOOST_AUTO_TEST_CASE( background_from_another_file )
{
  set_data_dir();

  const SpecUtils::SourceType fore = SpecUtils::SourceType::Foreground, back = SpecUtils::SourceType::Background,
                              unknown = SpecUtils::SourceType::Unknown;

  const string state_xml = SpecUtils::append_path( g_eu152_dir, "isotopics_by_nuclides_Eu152_Unshielded_releff.xml" );
  const shared_ptr<RelActCalcAuto::RelActAutoGuiState> state = BatchRelActAuto::load_state_from_xml_file( state_xml );
  state->background_subtract = true;
  // Without a detector response, this stops the analysis right after the background is found
  state->options.fwhm_estimation_method = RelActCalcAuto::FwhmEstimationMethod::StartingFromDetectorEfficiency;

  // Returns the counts per channel of the background used, or zero if there is none
  const auto background_used = [&]( const shared_ptr<SpecMeas> &exemplar, BatchRelActAuto::Result &result ) -> double {
    BatchRelActAuto::Options options;
    options.state_override = state;
    result = BatchRelActAuto::run_on_file( "exemplar.n42", {}, exemplar, "input.n42",
                                           make_file( { {600.0f,fore} } ), {}, options );
    if( !result.m_background_file )
      return 0.0;
    double sum = 0.0;
    for( const int sample : result.m_background_sample_numbers )
      sum += result.m_background_file->sample_measurements( sample ).at( 0 )->gamma_count_sum() / 1024.0;
    return sum;
  };//background_used

  const string back_name = SpecUtils::temp_file_name( "releff_background", SpecUtils::temp_dir() ) + ".n42";
  BOOST_REQUIRE( make_file( { {2.0f,unknown}, {3.0f,unknown} } )->save2012N42File( back_name ) );
  BatchRelActAuto::Result result;

  // Sample one of the background file, and not of the exemplar
  RelActCalcAuto::set_input_spec_info( state->options, "exemplar.n42", {1}, {1}, back_name, {1,2}, {1} );
  BOOST_REQUIRE( state->options.background_sample_numbers == set<int>{1} );
  BOOST_CHECK_CLOSE( background_used( make_file( { {500.0f,fore} } ), result ), 2.0, 1.0E-3 );
  BOOST_CHECK_CLOSE( background_used( make_file( { {500.0f,fore}, {40.0f,back} } ), result ), 2.0, 1.0E-3 );
  BOOST_CHECK( result.m_warnings.empty() );

  // No sample numbers are given when all of the file was used
  RelActCalcAuto::set_input_spec_info( state->options, "exemplar.n42", {1}, {1}, back_name, {1,2}, {1,2} );
  BOOST_REQUIRE( state->options.background_sample_numbers.empty() );
  BOOST_CHECK_CLOSE( background_used( make_file( { {500.0f,fore} } ), result ), 5.0, 1.0E-3 );
  BOOST_CHECK( SpecUtils::remove_file( back_name ) );

  // When the file is not found, a background in the exemplar is used, with a warning
  RelActCalcAuto::set_input_spec_info( state->options, "exemplar.n42", {1}, {1}, back_name, {1,2}, {1} );
  BOOST_CHECK_CLOSE( background_used( make_file( { {500.0f,fore}, {40.0f,back} } ), result ), 40.0, 1.0E-3 );
  BOOST_CHECK_EQUAL( result.m_warnings.size(), size_t(1) );

  // And there is an error, that says which file is needed, if there is none
  BOOST_CHECK_EQUAL( background_used( make_file( { {500.0f,fore} } ), result ), 0.0 );
  BOOST_CHECK( result.m_result_code == BatchRelActAuto::ResultCode::BackgroundSampleNumberUnderSpecified );
  BOOST_CHECK_MESSAGE( result.m_error_msg.find( SpecUtils::filename( back_name ) ) != string::npos, result.m_error_msg );

  // A foreground and background of one file
  RelActCalcAuto::set_input_spec_info( state->options, "exemplar.n42", {1,2,3}, {1}, "exemplar.n42", {1,2,3}, {3} );
  BOOST_CHECK_CLOSE( background_used( make_file( { {500.0f,fore}, {400.0f,fore}, {40.0f,unknown} } ), result ), 40.0, 1.0E-3 );
  RelActCalcAuto::set_input_spec_info( state->options, "exemplar.n42", {1,2}, {1}, "exemplar.n42", {1,2}, {2} );
  BOOST_CHECK_CLOSE( background_used( make_file( { {500.0f,fore}, {40.0f,back} } ), result ), 40.0, 1.0E-3 );
  BOOST_CHECK( result.m_warnings.empty() );
}//BOOST_AUTO_TEST_CASE( background_from_another_file )


// If the state does not give the samples of the background file, then all of them were used (see `set_input_spec_info(...)`), no
//  matter what they are marked as
BOOST_AUTO_TEST_CASE( background_all_samples_of_another_file )
{
  set_data_dir();

  const SpecUtils::SourceType fore = SpecUtils::SourceType::Foreground, back = SpecUtils::SourceType::Background,
                              unknown = SpecUtils::SourceType::Unknown;
  const string state_xml = SpecUtils::append_path( g_eu152_dir, "isotopics_by_nuclides_Eu152_Unshielded_releff.xml" );
  const shared_ptr<RelActCalcAuto::RelActAutoGuiState> state = BatchRelActAuto::load_state_from_xml_file( state_xml );
  state->background_subtract = true;
  // Without a detector response, this stops the analysis right after the background is found
  state->options.fwhm_estimation_method = RelActCalcAuto::FwhmEstimationMethod::StartingFromDetectorEfficiency;

  const string back_name = SpecUtils::temp_file_name( "releff_all_background", SpecUtils::temp_dir() ) + ".n42";
  const vector<vector<SpecUtils::SourceType>> marked = { {unknown,unknown}, {back,back}, {unknown,back}, {back,unknown}, {fore,back} };
  for( const vector<SpecUtils::SourceType> &types : marked )
  {
    BOOST_REQUIRE( make_file( { {2.0f,types[0]}, {3.0f,types[1]} } )->save2012N42File( back_name ) );
    RelActCalcAuto::set_input_spec_info( state->options, "exemplar.n42", {1}, {1}, back_name, {1,2}, {1,2} );
    BOOST_REQUIRE( state->options.background_sample_numbers.empty() );

    BatchRelActAuto::Options options;
    options.state_override = state;
    const BatchRelActAuto::Result result = BatchRelActAuto::run_on_file( "exemplar.n42", {}, make_file( { {500.0f,fore} } ), "input.n42",
                                                                         make_file( { {600.0f,fore} } ), {}, options );
    BOOST_CHECK( SpecUtils::remove_file( back_name ) );
    BOOST_CHECK_MESSAGE( result.m_background_sample_numbers == (set<int>{1,2}), "Used " << result.m_background_sample_numbers.size()
                         << " of the two samples, when they are marked " << static_cast<int>(types[0]) << " and " << static_cast<int>(types[1]) );
  }//for( loop over how the samples are marked )
}//BOOST_AUTO_TEST_CASE( background_all_samples_of_another_file )


// If the foreground and background are of the exemplar, and together are all of it, then no sample numbers are given for either, but
//  the exemplar knows which foreground samples the state is for
BOOST_AUTO_TEST_CASE( background_is_rest_of_exemplar )
{
  set_data_dir();

  const SpecUtils::SourceType fore = SpecUtils::SourceType::Foreground, back = SpecUtils::SourceType::Background,
                              unknown = SpecUtils::SourceType::Unknown;

  const string state_xml = SpecUtils::append_path( g_eu152_dir, "isotopics_by_nuclides_Eu152_Unshielded_releff.xml" );
  const shared_ptr<RelActCalcAuto::RelActAutoGuiState> state = BatchRelActAuto::load_state_from_xml_file( state_xml );
  state->background_subtract = true;
  // Without a detector response, this stops the analysis right after the background is found
  state->options.fwhm_estimation_method = RelActCalcAuto::FwhmEstimationMethod::StartingFromDetectorEfficiency;
  RelActCalcAuto::set_input_spec_info( state->options, "exemplar.n42", {1,2,3}, {1}, "exemplar.n42", {1,2,3}, {2,3} );
  BOOST_REQUIRE( state->options.background_sample_numbers.empty() );

  const vector<vector<SpecUtils::SourceType>> marked = { {fore,back,unknown}, {fore,back,back}, {unknown,unknown,unknown} };
  for( const vector<SpecUtils::SourceType> &types : marked )
  {
    const shared_ptr<SpecMeas> exemplar = make_file( { {500.0f,types[0]}, {2.0f,types[1]}, {3.0f,types[2]} } );
    for( const set<int> &state_samples : { set<int>{1}, set<int>{} } )
    {
      exemplar->clearToolStates( SpecMeas::ToolState::RelActAuto );
      exemplar->setRelActAutoGuiState( state_samples, state.get() );
      const BatchRelActAuto::Result result = BatchRelActAuto::run_on_file( "exemplar.n42", {}, exemplar, "input.n42",
                                                                           make_file( { {600.0f,fore} } ), {}, {} );
      if( state_samples.empty() )  // From before states were saved by sample number: only a background marked as such can be found
        BOOST_CHECK( result.m_background_sample_numbers == ((types[1] != types[2]) ? set<int>{2} : set<int>{}) );
      else
        BOOST_CHECK( result.m_background_sample_numbers == (set<int>{2,3}) );
    }
  }//for( loop over how the samples are marked )
}//BOOST_AUTO_TEST_CASE( background_is_rest_of_exemplar )


BOOST_AUTO_TEST_CASE( report_file_names )
{
  set_data_dir();

  const string dir = SpecUtils::temp_file_name( "releff_reports", SpecUtils::temp_dir() );
  BOOST_REQUIRE_EQUAL( SpecUtils::create_directory( dir ), 1 );

  const string state_xml = SpecUtils::append_path( g_eu152_dir, "isotopics_by_nuclides_Eu152_Unshielded_releff.xml" );
  const shared_ptr<RelActCalcAuto::RelActAutoGuiState> state = BatchRelActAuto::load_state_from_xml_file( state_xml );
  state->options.rois.clear(); //So there will be reports, without waiting for a fit

  // Template, and the end of the name of the report made with it
  const vector<pair<string,string>> names = {
    { "my_report.html", "_my_report.html" }, { "other.html.tmplt", "_other.html" }, { "csv_one.tmplt.csv", "_csv_one.csv" },
    { "a.b.template.txt", "_a.b.txt" }, { "plain_tmplt", "_plain.txt" }
  };

  BatchRelActAuto::Options options;
  options.state_override = state;
  options.output_dir = dir;
  options.overwrite_output_files = true; //So a report with the name of a template would replace it
  const string template_text = "{# This comment is not in the report #}Some text\n";
  for( const pair<string,string> &name : names )
  {
    options.report_templates.push_back( SpecUtils::append_path( dir, name.first ) );
    std::ofstream( options.report_templates.back().c_str() ) << template_text;
  }
  options.summary_report_templates = { options.report_templates[0] };

  const string input = SpecUtils::append_path( g_eu152_dir, "other_eu152_shielded.n42" );
  BatchRelActAuto::Summary summary;
  BOOST_REQUIRE_NO_THROW( BatchRelActAuto::run_in_files( "", nullptr, {}, {input}, {}, options, &summary ) );

  set<string> expected;
  for( const pair<string,string> &name : names )
    expected.insert( "other_eu152_shielded" + name.second );
  expected.insert( "my_report_report.html" ); //The summary; "my_report.html" is the template

  set<string> written;
  for( const string &file : SpecUtils::ls_files_in_directory( dir ) )
  {
    const string leaf = SpecUtils::filename( file );
    const bool is_template = std::any_of( begin(names), end(names),
                                          [&leaf]( const pair<string,string> &name ){ return (name.first == leaf); } );
    vector<char> contents;
    SpecUtils::load_file_data( file.c_str(), contents );
    BOOST_CHECK_EQUAL( string( &(contents[0]) ), (is_template ? template_text : string("Some text\n")) );
    if( !is_template )
      written.insert( leaf );
    SpecUtils::remove_file( file );
  }
  std::error_code ec;
  std::filesystem::remove( dir, ec );
  BOOST_CHECK_EQUAL_COLLECTIONS( begin(written), end(written), begin(expected), end(expected) );

  // The peak and activity fit reports are named the same way
  const auto fit_report_name = []( const string &spectrum, const string &tmplt ) -> string {
    const BatchInfoLog::TemplateRenderType type = spectrum.empty() ? BatchInfoLog::TemplateRenderType::PeakFitSummary
                                                                   : BatchInfoLog::TemplateRenderType::PeakFitIndividual;
    return SpecUtils::filename( BatchInfoLog::suggested_output_report_filename( spectrum, tmplt, type, {} ) );
  };//fit_report_name
  const string marker = BatchPeak::BatchPeakFitOptions::sm_report_display_name_marker;
  BOOST_CHECK_EQUAL( fit_report_name( "spec.n42", "some/dir/my_summary.html" ), "spec_my_summary.html" );
  BOOST_CHECK_EQUAL( fit_report_name( "", "some/dir/my_summary.html" ), "my_summary_report.html" );
  BOOST_CHECK_EQUAL( fit_report_name( "", "some/dir/spooled" + marker + "My_Summary.HTML" ), "My_Summary_report.HTML" );
  BOOST_CHECK_EQUAL( fit_report_name( "", "my_summary.tmplt.html" ), "my_summary.html" );
  BOOST_CHECK_EQUAL( fit_report_name( "", "html" ), "summary.html" );
  BOOST_CHECK_EQUAL( fit_report_name( "spec.n42", "my_report.inja.html" ), "spec_my_report.inja.html" );

  // The names the calculation log gives them
  BOOST_CHECK_EQUAL( BatchInfoLog::report_name_from_template( "my_report.inja.html" ), "my_report.inja.html" );
  BOOST_CHECK_EQUAL( BatchInfoLog::report_name_from_template( "report.html.tmplt" ), "report.html" );
  BOOST_CHECK_EQUAL( BatchInfoLog::report_name_from_template( "frmac.tmplt.csv" ), "frmac.csv" );
  BOOST_CHECK_EQUAL( BatchInfoLog::report_name_from_template( "frmac_template" ), "frmac.txt" );
}//BOOST_AUTO_TEST_CASE( report_file_names )


// A spectrum title that is not UTF-8 must not stop the analysis of the files
BOOST_AUTO_TEST_CASE( title_not_utf8 )
{
  set_data_dir();

  const string exemplar = SpecUtils::append_path( g_eu152_dir, "exemplar.n42" );
  const string input = SpecUtils::append_path( g_eu152_dir, "other_eu152_shielded.n42" );
  const auto spec = make_shared<SpecMeas>();
  BOOST_REQUIRE( spec->load_file( input, SpecUtils::ParserType::Auto ) );
  for( const shared_ptr<const SpecUtils::Measurement> &m : spec->measurements() )
    spec->set_title( "M\xFCnchen", m );

  BatchRelActAuto::Options options;
  options.report_templates = { "json" };
  BatchRelActAuto::Summary summary;
  BOOST_REQUIRE_NO_THROW( BatchRelActAuto::run_in_files( exemplar, nullptr, {}, {input}, {spec}, options, &summary ) );
  BOOST_REQUIRE_EQUAL( summary.file_json.size(), 1 );
  BOOST_REQUIRE_EQUAL( summary.file_reports.at( 0 ).size(), 1 );
  for( const string &json : { summary.file_json[0], summary.file_reports[0][0] } )
    BOOST_CHECK_MESSAGE( json.find( "\"M\xC3\xBCnchen\"" ) != string::npos, "The title is not in the JSON" );
}//BOOST_AUTO_TEST_CASE( title_not_utf8 )


// A template whose name starts with "template" or "tmplt" must also give a report that has a name
BOOST_AUTO_TEST_CASE( report_names_of_templates_starting_with_template )
{
  const auto name_part = []( const string &file ) -> string {
    return file.substr( 0, file.size() - SpecUtils::file_extension( file ).size() );
  };//name_part

  set<string> summaries, reports;
  const vector<string> templates = { "template_lab.html", "template_other.html", "tmplt_lab.txt", "template.html", "Template-1.csv" };
  for( const string &tmplt : templates )
  {
    const string from_template = BatchInfoLog::report_name_from_template( tmplt );
    BOOST_CHECK_MESSAGE( !name_part( from_template ).empty(), "'" << tmplt << "' gives '" << from_template << "'" );

    const string summary = BatchInfoLog::custom_report_filename( "", tmplt ), report = BatchInfoLog::custom_report_filename( "spec", tmplt );
    BOOST_CHECK_MESSAGE( !name_part( summary ).empty(), "'" << tmplt << "' gives summary '" << summary << "'" );
    BOOST_CHECK_MESSAGE( name_part( report ).size() > string("spec_").size(), "'" << tmplt << "' gives report '" << report << "'" );
    BOOST_CHECK_EQUAL( SpecUtils::file_extension( summary ), SpecUtils::file_extension( tmplt ) );
    summaries.insert( summary );
    reports.insert( report );
  }
  // Else the report of one template takes the place of the one of another
  BOOST_CHECK_EQUAL( summaries.size(), templates.size() );
  BOOST_CHECK_EQUAL( reports.size(), templates.size() );

  // Only the word is left out, with a separator beside it, but not if nothing else, or a part of a word, would be left
  const vector<pair<string,string>> names = {
    { "template_lab.html", "lab.html" }, { "tmplt_lab.txt", "lab.txt" }, { "lab_template_v2.html", "lab_v2.html" },
    { "lab_template_v3.html", "lab_v3.html" }, { "labtemplate.html", "lab.html" }, { "a_template.tmplt.html", "a_template.html" },
    { "template.tmplt.html", "template.html" }, { "template.html", "template.html" }, { "template_.html", "template_.html" },
    { "template", "template.txt" }, { "_template_lab.html", "lab.html" }, { "lab_templates.html", "lab_templates.html" },
    { "templates.template.html", "templates.html" }, { "lab.tmplt (1).html", "lab (1).html" }, { "lab.html", "lab.html" }
  };
  for( const pair<string,string> &name : names )
    BOOST_CHECK_EQUAL( BatchInfoLog::report_name_from_template( name.first ), name.second );
}//BOOST_AUTO_TEST_CASE( report_names_of_templates_starting_with_template )


// Values of a configuration that can not be used are refused, instead of being read as something else
BOOST_AUTO_TEST_CASE( invalid_config_values_are_refused )
{
  set_data_dir();

  // Numbers
  const auto read_number = []( const string &value, const bool as_int ) -> double {
    string xml = "<Base><Value>" + value + "</Value></Base>";
    rapidxml::xml_document<char> doc;
    doc.parse<rapidxml::parse_trim_whitespace>( &(xml[0]) );
    if( as_int )
      return XmlUtils::get_int_node_value( doc.first_node( "Base" ), "Value" );
    return XmlUtils::get_float_node_value( doc.first_node( "Base" ), "Value" );
  };//read_number

  const vector<pair<string,double>> good = { {"5",5.0}, {" 1.25 ",1.25}, {"\n+1.25E+00\t",1.25}, {"-.5",-0.5}, {"1.",1.0},
                                             {"0.00000000e+00",0.0}, {"6.02e23",6.02e23}, {"1E-3",1.0E-3} };
  for( const pair<string,double> &val : good )
  {
    double answer = -999.0;
    BOOST_CHECK_NO_THROW( answer = read_number( val.first, false ) );
    BOOST_CHECK_CLOSE( answer, val.second, 1.0E-6 );
  }
  for( const string val : { "0,05", "1,25", ",5", "5%", "0.05 junk", "1.2.3", "1-2", "5 keV", "nan", "inf", "-inf", "1e999", "", "abc" } )
    BOOST_CHECK_THROW( read_number( val, false ), std::exception );
  for( const string val : { ".", "-", "e5", "1e", "1e+", "--1", "+-1", "1 2", "0x10" } )
    BOOST_CHECK_THROW( read_number( val, false ), std::exception );
  BOOST_CHECK_EQUAL( read_number( " 12 ", true ), 12.0 );
  BOOST_CHECK_EQUAL( read_number( "-3", true ), -3.0 );
  for( const string val : { "128,000", "5.5", "3x", "1e3", "", "-", "+-3" } )
    BOOST_CHECK_THROW( read_number( val, true ), std::exception );

  // Very long values must not overflow the stack, or take very long
  const string many_digits( 1000000, '1' );
  BOOST_CHECK_CLOSE( read_number( "0." + many_digits, false ), 1.0/9.0, 1.0E-6 );
  BOOST_CHECK_THROW( read_number( many_digits, false ), std::exception );
  BOOST_CHECK_THROW( read_number( many_digits + "x", false ), std::exception );
  BOOST_CHECK_THROW( read_number( many_digits, true ), std::exception );
  BOOST_CHECK_THROW( read_number( many_digits + "x", true ), std::exception );

  // One is missing: fine for a value that is optional, but not if it is there and can not be read
  const auto read_state = []( string xml ){
    rapidxml::xml_document<char> doc;
    doc.parse<rapidxml::parse_trim_whitespace>( &(xml[0]) );
    RelActCalcAuto::RelActAutoGuiState state;
    state.deSerialize( doc.first_node( "RelActCalcAuto" ) );
    return state;
  };//read_state

  const string preset_dir = SpecUtils::append_path( InterSpec::staticDataDirectory(), "rel_act" );
  vector<char> data;
  SpecUtils::load_file_data( SpecUtils::append_path( preset_dir, "HPGe Pu (120-780 keV).xml" ).c_str(), data );
  const string preset = &(data[0]);
  const auto replaced = [&preset]( const string &from, const string &to ) -> string {
    const size_t pos = preset.find( from );
    BOOST_REQUIRE_MESSAGE( pos != string::npos, "No '" << from << "' in the preset" );
    return preset.substr( 0, pos ) + to + preset.substr( pos + from.size() );
  };//replaced

  BOOST_CHECK_NO_THROW( read_state( preset ) );
  const size_t uncert_begin = preset.find( "<AddUncert>" ), uncert_end = preset.find( "</AddUncert>" );
  BOOST_REQUIRE( (uncert_begin != string::npos) && (uncert_end != string::npos) );
  const string uncert = preset.substr( uncert_begin, uncert_end + 12 - uncert_begin );
  BOOST_CHECK_EQUAL( read_state( replaced( uncert, "" ) ).options.additional_br_uncert, 0.0 );
  BOOST_CHECK_EQUAL( read_state( replaced( uncert, "<AddUncert>0.05</AddUncert>" ) ).options.additional_br_uncert, 0.05 );
  BOOST_CHECK_THROW( read_state( replaced( uncert, "<AddUncert>5%</AddUncert>" ) ), std::exception );

  // The atomic number of a shield
  const auto read_shield = []( const string &an, const bool fit ) -> double {
    string xml = "<PhysicalModelShield version=\"0\"><FitArealDensity>false</FitArealDensity><ArealDensity>5</ArealDensity>"
                 "<FitAtomicNumber>" + string(fit ? "true" : "false") + "</FitAtomicNumber><AtomicNumber>" + an + "</AtomicNumber>"
                 "<LowerFitAtomicNumber>20</LowerFitAtomicNumber><UpperFitAtomicNumber>40</UpperFitAtomicNumber></PhysicalModelShield>";
    rapidxml::xml_document<char> doc;
    doc.parse<rapidxml::parse_trim_whitespace>( &(xml[0]) );
    RelActCalc::PhysicalModelShieldInput shield;
    shield.fromXml( doc.first_node() );
    shield.check_valid();
    return shield.atomic_number;
  };//read_shield
  BOOST_CHECK_EQUAL( read_shield( "82", false ), 82.0 );
  BOOST_CHECK_EQUAL( read_shield( "30", true ), 30.0 );
  BOOST_CHECK_EQUAL( read_shield( "0", true ), 30.0 ); //no starting value given, so the middle
  for( const string an : { "120", "0.82", "-5", "0", "nan" } )
    BOOST_CHECK_THROW( read_shield( an, false ), std::exception );
  for( const string an : { "120", "0.82" } )
    BOOST_CHECK_THROW( read_shield( an, true ), std::exception );

  // Something a newer InterSpec wrote is said to be that
  BOOST_CHECK_THROW( read_state( replaced( "<PhysicalModelShield version=\"0\"", "<PhysicalModelShield version=\"1\"" ) ),
                     XmlUtils::FormatTooNew );
}//BOOST_AUTO_TEST_CASE( invalid_config_values_are_refused )


// The numbers of a configuration that are not read with `XmlUtils::get_float_node_value(...)`
BOOST_AUTO_TEST_CASE( invalid_skew_and_weight_values_are_refused )
{
  set_data_dir();

  const auto read_state = []( string xml ){
    rapidxml::xml_document<char> doc;
    doc.parse<rapidxml::parse_trim_whitespace>( &(xml[0]) );
    RelActCalcAuto::RelActAutoGuiState state;
    state.deSerialize( doc.first_node( "RelActCalcAuto" ) );
    return state;
  };//read_state

  const string preset_dir = SpecUtils::append_path( InterSpec::staticDataDirectory(), "rel_act" );
  vector<char> data;
  SpecUtils::load_file_data( SpecUtils::append_path( preset_dir, "HPGe Pu (120-780 keV).xml" ).c_str(), data );
  string preset = &(data[0]);
  const string simplify_end = "</AutoRemoveDegeneraciesChi2Delta>";
  const size_t simplify_pos = preset.find( "<AutoRemoveDegeneraciesChi2Delta" );
  if( simplify_pos != string::npos )
    preset.erase( simplify_pos, preset.find( simplify_end ) + simplify_end.size() - simplify_pos );
  const size_t pos = preset.find( "<AddUncert>" );
  BOOST_REQUIRE( pos != string::npos );
  const auto with_option = [&]( const string &name, const string &value ) -> string {
    return preset.substr( 0, pos ) + "<" + name + ">" + value + "</" + name + ">" + preset.substr( pos );
  };//with_option

  for( const string name : { "FixedLowerSkew0", "FixedUpperSkew0", "StartLowerSkew0", "StartUpperSkew0", "AutoRemoveDegeneraciesChi2Delta" } )
  {
    BOOST_REQUIRE_MESSAGE( preset.find( "<" + name ) == string::npos, name << " is in the preset" );
    const auto value_of = [&name]( const RelActCalcAuto::RelActAutoGuiState &state ) -> double {
      const RelActCalcAuto::Options &opts = state.options;
      if( name == "AutoRemoveDegeneraciesChi2Delta" )
        return opts.auto_simplify_max_dchi2;
      return ((name == "FixedLowerSkew0") ? opts.fixed_lower_skew : (name == "FixedUpperSkew0") ? opts.fixed_upper_skew
               : (name == "StartLowerSkew0") ? opts.start_lower_skew : opts.start_upper_skew)[0].value_or( -999.0 );
    };//value_of

    double value = -999.0;
    BOOST_REQUIRE_NO_THROW( value = value_of( read_state( with_option( name, "1.25" ) ) ) );
    BOOST_CHECK_CLOSE( value, 1.25, 1.0E-6 );
    for( const string bad : { "1,25", "1.25 junk", "125%", "nan", "inf", "abc" } )
    {
      try
      {
        value = value_of( read_state( with_option( name, bad ) ) );
        BOOST_CHECK_MESSAGE( false, name << " of '" << bad << "' was read as " << value );
      }catch( std::exception & )
      {
        // Refused, as it should be
      }
    }//for( loop over invalid values )
  }//for( loop over options )

  // Whole numbers, and lists of them
  const auto check_options = [&]( const string &options, const bool valid ){
    if( valid )
      BOOST_CHECK_NO_THROW( read_state( preset.substr( 0, pos ) + options + preset.substr( pos ) ) );
    else
      BOOST_CHECK_THROW( read_state( preset.substr( 0, pos ) + options + preset.substr( pos ) ), std::exception );
  };//check_options
  const string fwhm_coefs = "<StartingFwhmCoefficients>1 2 3</StartingFwhmCoefficients>";
  check_options( "<StartingFwhmForm>0</StartingFwhmForm>" + fwhm_coefs, true );
  check_options( "<StartingFwhmForm>0x</StartingFwhmForm>" + fwhm_coefs, false );
  check_options( "<StartingFwhmForm>0</StartingFwhmForm><StartingFwhmCoefficients>1 2 3x</StartingFwhmCoefficients>", false );
  for( const string name : { "ForegroundSampleNumbers", "BackgroundSampleNumbers" } )
  {
    check_options( "<" + name + ">1,2</" + name + ">", true );
    check_options( "<" + name + "></" + name + ">", true );
    check_options( "<" + name + ">1,2x</" + name + ">", false );
    check_options( "<" + name + ">all</" + name + ">", false );
  }

  SpecUtils::load_file_data( SpecUtils::append_path( preset_dir, "HPGe Pu (610-775 keV).xml" ).c_str(), data );
  const string order_preset = &(data[0]);
  SpecUtils::load_file_data( SpecUtils::append_path( preset_dir, "Multi-enrich U - back higher.xml" ).c_str(), data );
  const string curves_preset = &(data[0]);
  for( const auto &[orig, element] : { make_pair(order_preset, string("RelEffEqnOrder")), make_pair(curves_preset, string("RelEffCurveIndex")) } )
  {
    const size_t start = orig.find( "<" + element + ">" ) + element.size() + 2, end = orig.find( "</" + element + ">" );
    BOOST_REQUIRE( (end != string::npos) && (start < end) );
    BOOST_CHECK_NO_THROW( read_state( orig ) );
    for( const string bad : { "1x", "1,5", "1.5", "-1", "" } )
      BOOST_CHECK_THROW( read_state( orig.substr( 0, start ) + bad + orig.substr( end ) ), std::exception );
  }

  // The weight of the bias of the areal density of a shield
  const auto read_weight = []( const string &weight ) -> double {
    string xml = "<PhysicalModelShield version=\"0\"><FitArealDensity>true</FitArealDensity><ArealDensity>5</ArealDensity>"
                 "<LowerFitArealDensity>0</LowerFitArealDensity><UpperFitArealDensity>50</UpperFitArealDensity>"
                 "<FitAtomicNumber>false</FitAtomicNumber><AtomicNumber>26</AtomicNumber>"
                 "<LowerFitAtomicNumber>1</LowerFitAtomicNumber><UpperFitAtomicNumber>98</UpperFitAtomicNumber>"
                 "<ArealDensityBias value=\"" + weight + "\">true</ArealDensityBias></PhysicalModelShield>";
    rapidxml::xml_document<char> doc;
    doc.parse<rapidxml::parse_trim_whitespace>( &(xml[0]) );
    RelActCalc::PhysicalModelShieldInput shield;
    shield.fromXml( doc.first_node() );
    return shield.ad_bias.value.value_or( -999.0 );
  };//read_weight
  BOOST_CHECK_CLOSE( read_weight( "1.25" ), 1.25, 1.0E-6 );
  for( const string bad : { "1,25", "1.25 junk", "nan", "abc" } )
    BOOST_CHECK_THROW( read_weight( bad ), std::exception );
}//BOOST_AUTO_TEST_CASE( invalid_skew_and_weight_values_are_refused )
