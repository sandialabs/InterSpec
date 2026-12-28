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

#include <set>
#include <limits>
#include <string>
#include <memory>
#include <iostream>
#include <iterator>

#define BOOST_TEST_MODULE RelActAutoReport_suite
#include <boost/test/included/unit_test.hpp>

// `<windows.h>` (pulled in transitively on MSVC) defines `min`/`max` as macros
// that break `std::min`/`std::max` calls inside the vendored inja headers.
#if ( defined( WIN32 ) )
#undef min
#undef max
#endif

#include "external_libs/SpecUtils/3rdparty/nlohmann/json.hpp"

#include "rapidxml/rapidxml.hpp"
#include "rapidxml/rapidxml_print.hpp"

#include "SpecUtils/SpecFile.h"
#include "SpecUtils/Filesystem.h"
#include "SpecUtils/StringAlgo.h"

#include "SandiaDecay/SandiaDecay.h"

#include "InterSpec/PeakDef.h"
#include "InterSpec/SpecMeas.h"
#include "InterSpec/InterSpec.h"
#include "InterSpec/MaterialDB.h"
#include "InterSpec/RelActCalc.h"
#include "InterSpec/PeakFitUtils.h"
#include "InterSpec/PhysicalUnits.h"
#include "InterSpec/RelActCalcAuto.h"
#include "InterSpec/RelActAutoReport.h"
#include "InterSpec/DecayDataBaseServer.h"
#include "InterSpec/DetectorPeakResponse.h"

using namespace std;
using namespace boost::unit_test;

static_assert( USE_REL_ACT_TOOL, "Compile-time support for Rel Act tool is required." );

static string g_test_file_dir;

// Set the static data directory and locate the test_data directory; mirrors the helper in
// test_RelEffAuto.cpp.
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

  // Best-effort fallback if the args weren't passed (running outside ctest).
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
      if( SpecUtils::is_directory( SpecUtils::append_path(d, "RelActAutoReport") ) )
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
  BOOST_REQUIRE_MESSAGE( db->nuclide("U238"), "SandiaDecayDataBase appears empty" );

  const string rel_act_test_dir = SpecUtils::append_path( g_test_file_dir, "RelActAutoReport" );
  BOOST_REQUIRE_MESSAGE( SpecUtils::is_directory( rel_act_test_dir ),
                         "RelActAutoReport test data dir not at '" << rel_act_test_dir << "'" );
}//void set_data_dir()


/** `RelActAutoSolution::print_html_report()` pulls its HTML template, plus the spectrum and
 rel-eff chart JS/CSS, out of `InterSpec_resources/` - relative to the Wt docroot, which with no
 `WApplication` is the CWD.  Non-Windows builds get a symlink to that directory in the build dir
 from CMake, but Windows builds do not (and the deployed `d3.v3.min.js`/`SpectrumChartD3.*` are
 only ever written into the binary dir), so there the HTML report simply cannot be generated.
 Returns whether every file `print_html_report()` needs is reachable, so that surface can be
 skipped rather than fail on an unrelated missing file.
 */
static bool html_report_resources_available()
{
  const char * const needed[] = {
    "static_text/auto_rel_act_report.tmplt.html",
    "d3.v3.min.js", "SpectrumChartD3.js", "SpectrumChartD3.css",
    "RelEffPlot.js", "RelEffPlot.css"
  };

  for( const char * const filename : needed )
  {
    if( !SpecUtils::is_file( SpecUtils::append_path( "InterSpec_resources", filename ) ) )
      return false;
  }

  return true;
}//bool html_report_resources_available()


// Returns true if any nuclide in any rel-eff curve of `sol` has a name containing `needle`.
static bool solution_has_nuclide_named( const RelActCalcAuto::RelActAutoSolution &sol,
                                        const string &needle )
{
  for( const vector<RelActCalcAuto::NuclideRelAct> &curve_acts : sol.m_rel_activities )
  {
    for( const RelActCalcAuto::NuclideRelAct &nra : curve_acts )
    {
      if( SpecUtils::icontains( nra.name(), needle ) && nra.rel_activity > 0.0 )
        return true;
    }
  }
  return false;
}


/** Loads `<n42_basename>` from `target/testing/test_data/RelActAutoReport/`, runs a full
 RelActCalcAuto solve using the embedded GUI state + DRF, and exercises the entire
 RelActAutoReport rendering pipeline (`solution_to_json` plus six templates: built-in
 `html`/`txt`/`json`, plus the three bundled README example templates).

 Asserts:
   - solve converged (`Status::Success`, `chi2/dof < 50`),
   - at least one fitted nuclide whose name contains `expected_nuclide_substring`,
   - all six templates render without throwing and produce non-empty output,
   - the JSON dump round-trips through `nlohmann::json::parse`,
   - the `expected_nuclide_substring` shows up in the rendered HTML / CSV / Markdown.
 */
static void do_one_fit_and_check( const string &n42_basename,
                                  const string &expected_nuclide_substring )
{
  set_data_dir();

  const string spec_path = SpecUtils::append_path(
      SpecUtils::append_path( g_test_file_dir, "RelActAutoReport" ), n42_basename );
  BOOST_REQUIRE_MESSAGE( SpecUtils::is_file( spec_path ),
                         "Test spectrum not at '" << spec_path << "'" );

  // 1. Load the SpecMeas.  N42 carries fg/bg, embedded DRF, and the RelActAuto GUI state.
  auto meas = make_shared<SpecMeas>();
  BOOST_REQUIRE_MESSAGE( meas->load_file( spec_path, SpecUtils::ParserType::Auto ),
                         "Failed to load '" << spec_path << "'" );

  // 2. Pull out fg / bg.  Background is optional; many of these fits are foreground-only.
  shared_ptr<const SpecUtils::Measurement> foreground;
  shared_ptr<const SpecUtils::Measurement> background;
  for( const shared_ptr<const SpecUtils::Measurement> &m : meas->measurements() )
  {
    if( !m )
      continue;
    if( m->source_type() == SpecUtils::SourceType::Background )
      background = m;
    else if( !foreground )
      foreground = m;
  }
  BOOST_REQUIRE_MESSAGE( foreground, "No foreground measurement in '" << spec_path << "'" );

  // 3. Detector (DRF must be embedded in the N42).
  shared_ptr<const DetectorPeakResponse> det = meas->detector();
  BOOST_REQUIRE_MESSAGE( det, "N42 has no embedded detector" );

  // 4. RelActAuto GUI state must also be embedded.
  unique_ptr<RelActCalcAuto::RelActAutoGuiState> state = meas->getRelActAutoGuiState();
  BOOST_REQUIRE_MESSAGE( state, "N42 missing embedded RelActAuto state" );

  // 5. Stamp filename + sample-numbers metadata onto Options so reports come out with the
  //    right "Filename, Samples: {…}" annotations.
  {
    const string fg_basename = SpecUtils::filename( spec_path );
    const set<int> fg_total = meas->sample_numbers();
    set<int> fg_samples, bg_samples;
    for( const shared_ptr<const SpecUtils::Measurement> &m : meas->measurements() )
    {
      if( !m )
        continue;
      if( m->source_type() == SpecUtils::SourceType::Background )
        bg_samples.insert( m->sample_number() );
      else if( m == foreground )
        fg_samples.insert( m->sample_number() );
    }
    const string bg_basename = background ? fg_basename : string();
    const set<int> bg_total   = background ? fg_total   : set<int>();
    RelActCalcAuto::set_input_spec_info( state->options,
                                         fg_basename, fg_total, fg_samples,
                                         bg_basename, bg_total, bg_samples );
  }

  // 6. Solve.  `solve` needs the coarse detector-resolution type (it sets FWHM limits); derive
  //    it from the file's saved prefs, falling back to data-based classification when unknown.
  const PeakFitUtils::CoarseResolutionType det_type
      = PeakFitUtils::effective_det_type( meas->peakFitDetPrefs(), foreground, meas );
  const RelActCalcAuto::RelActAutoSolution sol
      = RelActCalcAuto::solve( state->options, foreground, background, det, {}, det_type, nullptr );

  // 7. Numerical sanity.
  BOOST_CHECK_MESSAGE( sol.m_status == RelActCalcAuto::RelActAutoSolution::Status::Success,
                       "Solve did not succeed (status=" << static_cast<int>(sol.m_status)
                       << ", error='" << sol.m_error_message << "') for " << n42_basename );
  BOOST_CHECK( sol.m_dof > 0 );
  if( sol.m_dof > 0 )
    BOOST_CHECK_MESSAGE( sol.m_chi2 / sol.m_dof < 50.0,
                         "chi2/dof = " << (sol.m_chi2 / sol.m_dof)
                         << " is unreasonably large for " << n42_basename );

  // 7a. New goodness-of-fit stats: weighted R² (<= 1) and Jacobian condition number κ(J) (>= 1).
  BOOST_TEST_MESSAGE( "  " << n42_basename << ": R2 = " << sol.m_r2
                      << ", condition number kappa(J) = " << sol.m_jacobian_condition_number
                      << " (chi2/dof_data = "
                      << (sol.m_dof_data > 0 ? sol.m_chi2_data/static_cast<double>(sol.m_dof_data) : 0.0)
                      << ")" );
  BOOST_CHECK_MESSAGE( std::isnan(sol.m_r2) || (sol.m_r2 <= 1.0),
                       "R2 = " << sol.m_r2 << " exceeds 1 for " << n42_basename );
  BOOST_CHECK_MESSAGE( (sol.m_jacobian_condition_number < 0.0)
                         || (sol.m_jacobian_condition_number >= 1.0),
                       "condition number = " << sol.m_jacobian_condition_number
                       << " (< 1) for " << n42_basename );

  BOOST_CHECK_MESSAGE( solution_has_nuclide_named( sol, expected_nuclide_substring ),
                       "No nuclide with name containing '" << expected_nuclide_substring
                       << "' (and rel_activity > 0) in solution for " << n42_basename );

  // 7b. Uncertainty-reliability invariants: the data-only covariance rescale never deflates, the
  //     data-only DOF never exceeds the full DOF, and no reported enrichment uncertainty exhibits the
  //     rank-deficiency "variance collapse" (a sub-1e-4 relative uncertainty, which is now floored).
  BOOST_CHECK_MESSAGE( sol.m_cov_scale >= 1.0,
                       "m_cov_scale = " << sol.m_cov_scale << " (< 1) for " << n42_basename );
  BOOST_CHECK_MESSAGE( sol.m_dof_data <= sol.m_dof,
                       "m_dof_data (" << sol.m_dof_data << ") > m_dof (" << sol.m_dof << ") for " << n42_basename );

  if( !sol.m_covariance.empty() )
  {
    for( size_t curve = 0; curve < sol.m_rel_activities.size(); ++curve )
    {
      for( const RelActCalcAuto::NuclideRelAct &nra : sol.m_rel_activities[curve] )
      {
        const SandiaDecay::Nuclide * const nuc = RelActCalcAuto::nuclide( nra.source );
        if( !nuc || (nra.rel_activity <= 0.0) )
          continue;
        const pair<double,optional<double>> enr = sol.mass_enrichment_fraction( nuc, curve );
        if( !enr.second.has_value() || (enr.first <= 0.0) )
          continue;
        const double sigma = *enr.second;
        BOOST_CHECK_MESSAGE( std::isfinite(sigma) && (sigma >= 0.0),
                             "Enrichment uncertainty for " << nra.name() << " not finite/non-negative ("
                             << sigma << ") for " << n42_basename );
        // Skip single-isotope elements, whose fraction is legitimately ~1.0 with ~0 uncertainty.
        if( enr.first < 0.999 )
          BOOST_CHECK_MESSAGE( sigma >= 1.0e-4*enr.first,
                               "Enrichment uncertainty for " << nra.name() << " collapsed: sigma/value = "
                               << (sigma/enr.first) << " for " << n42_basename );
      }
    }
  }//if( !sol.m_covariance.empty() )

  // 8. JSON conversion.
  nlohmann::json data;
  BOOST_REQUIRE_NO_THROW( data = RelActAutoReport::solution_to_json( sol ) );
  BOOST_REQUIRE( data.contains("status") );
  BOOST_CHECK( data["status"].value("success", false) );

  // New goodness-of-fit fields must be present for the templates that reference them.
  BOOST_CHECK( data.contains("r2") );
  BOOST_CHECK( data.contains("condition_number") );
  BOOST_CHECK( data.contains("r2_str") );
  BOOST_CHECK( data.contains("condition_number_str") );

  // Structured mass-fraction uncertainty fields are additive: keep the legacy enrichment and
  // Gaussian keys for custom templates while publishing the covariance/profile classification
  // used by first-party reports.  A profile may or may not be requested for a particular fit, but
  // the schema must be stable in either case.
  BOOST_REQUIRE( data.contains("relative_activities") );
  BOOST_REQUIRE( data["relative_activities"].is_array() );
  bool saw_enrichment = false;
  size_t json_curve_index = 0;
  for( const nlohmann::json &curve_json : data["relative_activities"] )
  {
    BOOST_REQUIRE( curve_json.contains("nuclides") );
    BOOST_REQUIRE( curve_json["nuclides"].is_array() );
    for( const nlohmann::json &nuc_json : curve_json["nuclides"] )
    {
      if( !nuc_json.contains("enrichment") )
        continue;
      saw_enrichment = true;

      // Backward-compatible fields.
      BOOST_CHECK( nuc_json.contains("has_enrichment_uncert") );
      BOOST_CHECK( nuc_json.contains("enrichment") );
      const SandiaDecay::Nuclide * const json_nuc
          = DecayDataBaseServer::database()->nuclide(nuc_json.value("name",string()));
      if( json_nuc )
      {
        const pair<double,optional<double>> legacy
            = sol.mass_enrichment_fraction(json_nuc,json_curve_index);
        BOOST_CHECK_CLOSE_FRACTION( nuc_json["enrichment"].get<double>(), legacy.first, 1.0e-12 );
        BOOST_CHECK_EQUAL( nuc_json["has_enrichment_uncert"].get<bool>(), legacy.second.has_value() );
        if( legacy.second )
        {
          BOOST_REQUIRE( nuc_json.contains("enrichment_uncert") );
          BOOST_CHECK_CLOSE_FRACTION( nuc_json["enrichment_uncert"].get<double>(),
                                      *legacy.second, 1.0e-12 );
        }
      }

      // New structured fields.
      BOOST_CHECK( nuc_json.contains("enrichment_covariance_quality") );
      BOOST_CHECK( nuc_json.contains("enrichment_profile_status") );
      BOOST_CHECK( nuc_json.contains("enrichment_profile_reason") );
      BOOST_CHECK( nuc_json.contains("enrichment_profile_intervals") );
      BOOST_CHECK( nuc_json["enrichment_profile_intervals"].is_array() );
      BOOST_CHECK( nuc_json.contains("enrichment_uncertainty_kind") );
      BOOST_CHECK( nuc_json.contains("has_primary_enrichment_interval") );
      BOOST_CHECK( nuc_json.contains("pu242_correlation_extrapolated") );
      BOOST_CHECK( nuc_json.contains("uncorrected_enrichment") );
      BOOST_CHECK( nuc_json.contains("enrichment_diagnostic") );
      BOOST_CHECK( nuc_json.contains("enrichment_local_gaussian_one_sigma") );

      const string profile_status = nuc_json.value("enrichment_profile_status", "");
      BOOST_CHECK_MESSAGE(
          (profile_status == "not_requested") || (profile_status == "complete")
            || (profile_status == "boundary_limited")
            || (profile_status == "non_identifiable") || (profile_status == "failed"),
          "Unknown enrichment_profile_status '" << profile_status << "'" );

      if( profile_status != "not_requested" )
      {
        BOOST_CHECK( nuc_json["enrichment_profile_reason"].is_string() );
        const string reason = nuc_json["enrichment_profile_reason"].get<string>();
        BOOST_CHECK( (reason == "forced") || (reason == "automatic_weak") );
      }

      for( const nlohmann::json &interval : nuc_json["enrichment_profile_intervals"] )
      {
        BOOST_CHECK( interval.contains("confidence_level") );
        BOOST_CHECK( interval.contains("delta_chi2") );
        BOOST_CHECK( interval.contains("lower") );
        BOOST_CHECK( interval.contains("upper") );
        BOOST_CHECK( interval.contains("lower_endpoint") );
        BOOST_CHECK( interval.contains("upper_endpoint") );
        if( interval.contains("lower") && interval.contains("upper") )
        {
          BOOST_CHECK_GE( interval["lower"].get<double>(), 0.0 );
          BOOST_CHECK_LE( interval["upper"].get<double>(), 1.0 );
          BOOST_CHECK_LE( interval["lower"].get<double>(), interval["upper"].get<double>() );
        }
      }
    }
    ++json_curve_index;
  }
  BOOST_CHECK_MESSAGE( saw_enrichment,
                       "No structured enrichment record was produced for " << n42_basename );

  // 9. Inja env construction.  (`inja::Environment` is non-copyable, so direct-construct.)
  inja::Environment env = RelActAutoReport::get_default_inja_env( "" );

  // 10. Smoke-test every template the README documents.  The first three are built-in shorthands
  //     resolved by name; the remaining three are concrete files in this test's data directory
  //     and are passed with their `include_dir` so `render_template` resolves them by filename.
  const string examples_dir = SpecUtils::append_path( g_test_file_dir, "RelActAutoReport" );
  struct TmpltCase { string tmplt; string include_dir; };
  const vector<TmpltCase> templates = {
    { "html", "" },
    { "txt",  "" },
    { "json", "" },
    { "example_csv.tmplt.csv",   examples_dir },
    { "example_md.tmplt.md",     examples_dir },
    { "example_peaks.tmplt.txt", examples_dir },
  };
  for( const TmpltCase &tc : templates )
  {
    string rendered;
    BOOST_REQUIRE_NO_THROW( rendered = RelActAutoReport::render_template( env, data, tc.tmplt, tc.include_dir ) );
    BOOST_CHECK_MESSAGE( !rendered.empty(),
                         "Template '" << tc.tmplt << "' rendered empty for " << n42_basename );

    if( tc.tmplt == "json" )
    {
      // The JSON dump should round-trip.
      BOOST_CHECK_NO_THROW( (void)nlohmann::json::parse( rendered ) );
    }else
    {
      // Every text-bearing template should mention the primary nuclide somewhere.
      BOOST_CHECK_MESSAGE( SpecUtils::icontains( rendered, expected_nuclide_substring ),
                           "Template '" << tc.tmplt << "' did not contain '"
                           << expected_nuclide_substring << "' for " << n42_basename );
    }
  }
}//do_one_fit_and_check


BOOST_AUTO_TEST_CASE( U235_unshielded )
{
  do_one_fit_and_check( "U235_Unshielded_6000.n42", "U235" );
}


BOOST_AUTO_TEST_CASE( Lu177m_shielded )
{
  do_one_fit_and_check( "ex_for_RelActAuto_report_Lu177m_Shielded.n42", "Lu177m" );
}


/** A solve that fails during setup returns a solution with `m_rel_eff_forms` filled in (it is
 populated from the options before validation runs) but `m_rel_eff_coefficients` still empty.
 Reporting on such a solution used to index one-past-the-end of `m_rel_eff_coefficients`, and the
 resulting garbage `vector` had a bogus `size()` that sent `RelActCalc::rel_eff_eqn_text` into an
 effectively endless string-append loop - the batch GUI just sat on "Performing Work" forever.
 */
BOOST_AUTO_TEST_CASE( report_of_failed_setup_solution )
{
  set_data_dir();

  RelActCalcAuto::RelActAutoSolution sol;
  sol.m_status = RelActCalcAuto::RelActAutoSolution::Status::FailedToSetupProblem;
  sol.m_error_message = "Error initializing problem: No energy ranges defined.";

  RelActCalcAuto::RelEffCurveInput curve;
  curve.name = "Curve 0";
  curve.rel_eff_eqn_type = RelActCalc::RelEffEqnForm::LnX;
  curve.rel_eff_eqn_order = 3;
  sol.m_options.rel_eff_curves.push_back( curve );

  sol.m_rel_eff_forms.push_back( RelActCalc::RelEffEqnForm::LnX );
  BOOST_REQUIRE( sol.m_rel_eff_coefficients.empty() );

  // The accessors must refuse, rather than read out of bounds.
  BOOST_CHECK_THROW( sol.rel_eff_txt( false, 0 ), std::exception );
  BOOST_CHECK_THROW( sol.rel_eff_eqn_js_function( 0 ), std::exception );
  BOOST_CHECK_THROW( sol.relative_efficiency( 186.0, 0 ), std::exception );

  nlohmann::json data;
  BOOST_REQUIRE_NO_THROW( data = RelActAutoReport::solution_to_json( sol ) );
  BOOST_REQUIRE( data.contains("status") );
  BOOST_CHECK( !data["status"].value("success", true) );

  BOOST_REQUIRE( data.contains("rel_eff_curves") );
  BOOST_REQUIRE_EQUAL( data["rel_eff_curves"].size(), 1 );
  const nlohmann::json &curve_json = data["rel_eff_curves"][0];
  BOOST_CHECK( curve_json.contains("equation_error") );
  BOOST_CHECK( !curve_json.contains("coefficients") );
  // The equation keys must still exist (empty), so templates can reference them unconditionally.
  BOOST_REQUIRE( curve_json.contains("equation_text") );
  BOOST_REQUIRE( curve_json.contains("equation_html") );
  BOOST_CHECK( curve_json["equation_text"].get<string>().empty() );
  BOOST_CHECK( curve_json["equation_html"].get<string>().empty() );

  // A FramPhysicalModel curve builds its equation from the cost functor / phys-model results, NOT
  //  from `m_rel_eff_coefficients` (a physical model with no correction function has nothing to put
  //  there), so the missing-coefficients gate must not apply to it.
  {
    RelActCalcAuto::RelActAutoSolution phys;
    phys.m_status = RelActCalcAuto::RelActAutoSolution::Status::FailedToSetupProblem;

    RelActCalcAuto::RelEffCurveInput phys_curve;
    phys_curve.name = "Phys";
    phys_curve.rel_eff_eqn_type = RelActCalc::RelEffEqnForm::FramPhysicalModel;
    phys.m_options.rel_eff_curves.push_back( phys_curve );
    phys.m_rel_eff_forms.push_back( RelActCalc::RelEffEqnForm::FramPhysicalModel );
    BOOST_REQUIRE( phys.m_rel_eff_coefficients.empty() );

    // With no fit results there is no equation - but the complaint must be about the missing
    //  results, NOT about coefficients the physical model never uses.
    for( int is_js = 0; is_js < 2; ++is_js )
    {
      try
      {
        if( is_js )
          phys.rel_eff_eqn_js_function( 0 );
        else
          phys.rel_eff_txt( false, 0 );
        BOOST_CHECK_MESSAGE( false, "Physical model with no fit results should have thrown"
                                    " (is_js=" << is_js << ")" );
      }catch( std::exception &e )
      {
        const string msg = e.what();
        BOOST_CHECK_MESSAGE( msg.find("coefficients") == string::npos,
                             "Physical model should not be rejected for missing rel-eff"
                             " coefficients, but got: " << msg );
      }
    }//for( int is_js = 0; is_js < 2; ++is_js )

    // ...and the report must report that, not print a sentinel string into the user's equation.
    nlohmann::json phys_data;
    BOOST_REQUIRE_NO_THROW( phys_data = RelActAutoReport::solution_to_json( phys ) );
    BOOST_REQUIRE_EQUAL( phys_data["rel_eff_curves"].size(), 1 );
    BOOST_CHECK( phys_data["rel_eff_curves"][0]["equation_text"].get<string>().empty() );
    BOOST_CHECK( phys_data["rel_eff_curves"][0].contains("equation_error") );
  }

  // The report templates must still render for a failed solution.
  inja::Environment env = RelActAutoReport::get_default_inja_env( "" );
  for( const string &tmplt : vector<string>{ "html", "txt", "json" } )
  {
    string rendered, err;
    try
    {
      rendered = RelActAutoReport::render_template( env, data, tmplt, "" );
    }catch( std::exception &e )
    {
      err = e.what();
    }
    BOOST_CHECK_MESSAGE( err.empty(), "Template '" << tmplt << "' threw: " << err );
    BOOST_CHECK_MESSAGE( !rendered.empty(), "Template '" << tmplt << "' rendered empty." );
  }
}//BOOST_AUTO_TEST_CASE( report_of_failed_setup_solution )


/** End-to-end version of the above: run the real `solve(...)` with options that dont define a
 problem, then push the returned solution through every reporting entry point.  This covers the
 solution shape `solve` actually produces on an early setup failure (which differs from the
 hand-built one above), and would previously hang or read out of bounds.

 Note: against the unfixed code these checks HANG (an unbounded string append) rather than fail,
 so a CI timeout here is a real regression, not flake.
 */
BOOST_AUTO_TEST_CASE( reporting_on_unusable_solve )
{
  set_data_dir();

  const SandiaDecay::SandiaDecayDataBase * const db = DecayDataBaseServer::database();
  BOOST_REQUIRE( db );

  // A curve with a nuclide, but no energy ranges anywhere - i.e. the state of an "Isotopics by
  //  nuclides" tool that was opened and given a nuclide, but never given an energy range.
  RelActCalcAuto::Options options;
  RelActCalcAuto::RelEffCurveInput curve;
  curve.name = "Curve 0";
  curve.rel_eff_eqn_type = RelActCalc::RelEffEqnForm::LnX;
  curve.rel_eff_eqn_order = 3;
  RelActCalcAuto::NucInputInfo nuc;
  nuc.source = db->nuclide( "U235" );
  BOOST_REQUIRE( RelActCalcAuto::nuclide(nuc.source) );
  curve.nuclides.push_back( nuc );
  options.rel_eff_curves.push_back( curve );
  BOOST_REQUIRE( !options.why_not_usable().empty() );

  // Something to hand `solve` as a foreground; its contents dont matter, we never get that far.
  std::shared_ptr<SpecUtils::Measurement> foreground = std::make_shared<SpecUtils::Measurement>();
  foreground->set_gamma_counts( std::make_shared<vector<float>>( 1024, 1.0f ), 300.0f, 300.0f );

  RelActCalcAuto::RelActAutoSolution sol;
  BOOST_REQUIRE_NO_THROW( sol = RelActCalcAuto::solve( options, foreground, nullptr, nullptr,
                                                       /*all_peaks=*/{},
                                                       PeakFitUtils::CoarseResolutionType::High,
                                                       /*cancel_calc=*/nullptr ) );
  BOOST_CHECK( sol.m_status != RelActCalcAuto::RelActAutoSolution::Status::Success );
  BOOST_CHECK( !sol.m_error_message.empty() );

  // Every reporting surface must cope with the failed solution.
  std::stringstream summary_strm;
  BOOST_CHECK_NO_THROW( sol.print_summary( summary_strm ) );

  if( html_report_resources_available() )
  {
    std::stringstream html_strm;
    BOOST_CHECK_NO_THROW( sol.print_html_report( html_strm ) );
  }else
  {
    BOOST_TEST_MESSAGE( "Skipping print_html_report(): 'InterSpec_resources' is not in the CWD." );
  }

  nlohmann::json data;
  BOOST_REQUIRE_NO_THROW( data = RelActAutoReport::solution_to_json( sol ) );
  BOOST_CHECK( !data["status"].value("success", true) );

  inja::Environment env = RelActAutoReport::get_default_inja_env( "" );
  for( const string &tmplt : vector<string>{ "html", "txt", "json" } )
  {
    string rendered, err;
    try
    {
      rendered = RelActAutoReport::render_template( env, data, tmplt, "" );
    }catch( std::exception &e )
    {
      err = e.what();
    }
    BOOST_CHECK_MESSAGE( err.empty(), "Template '" << tmplt << "' threw: " << err );
  }

  // The above fails before any per-curve results are filled in, so every reporting loop is simply
  //  empty.  The more dangerous shape is a setup failure that happens AFTER `m_rel_eff_forms` is
  //  populated - then `m_rel_eff_forms` is non-empty while `m_rel_activities` /
  //  `m_rel_eff_coefficients` are still empty, and any loop bounded on the wrong vector reads out
  //  of bounds.  A zero live-time foreground fails at exactly that point.
  {
    RelActCalcAuto::Options ok_options = options;
    RelActCalcAuto::RoiRange roi;
    roi.lower_energy = 120.0;
    roi.upper_energy = 220.0;
    ok_options.rois.push_back( roi );
    BOOST_REQUIRE( ok_options.why_not_usable().empty() );

    std::shared_ptr<SpecUtils::Measurement> zero_lt = std::make_shared<SpecUtils::Measurement>();
    zero_lt->set_gamma_counts( std::make_shared<vector<float>>( 1024, 1.0f ), 0.0f, 0.0f );

    RelActCalcAuto::RelActAutoSolution late_fail;
    BOOST_REQUIRE_NO_THROW( late_fail = RelActCalcAuto::solve( ok_options, zero_lt, nullptr, nullptr,
                                                               /*all_peaks=*/{},
                                                               PeakFitUtils::CoarseResolutionType::High,
                                                               /*cancel_calc=*/nullptr ) );
    BOOST_CHECK( late_fail.m_status != RelActCalcAuto::RelActAutoSolution::Status::Success );
    BOOST_CHECK_MESSAGE( !late_fail.m_rel_eff_forms.empty(),
                         "Expected this failure to occur after m_rel_eff_forms was populated;"
                         " if solve() changed, this test no longer covers what it means to." );
    BOOST_CHECK( late_fail.m_rel_activities.empty() );
    BOOST_CHECK( late_fail.m_rel_eff_coefficients.empty() );

    std::stringstream late_summary, late_html;
    BOOST_CHECK_NO_THROW( late_fail.print_summary( late_summary ) );
    if( html_report_resources_available() )
      BOOST_CHECK_NO_THROW( late_fail.print_html_report( late_html ) );

    nlohmann::json late_data;
    BOOST_REQUIRE_NO_THROW( late_data = RelActAutoReport::solution_to_json( late_fail ) );
    BOOST_REQUIRE_EQUAL( late_data["rel_eff_curves"].size(), 1 );
    BOOST_CHECK( late_data["rel_eff_curves"][0].contains("equation_error") );

    for( const string &tmplt : vector<string>{ "html", "txt", "json" } )
    {
      string err;
      try
      {
        RelActAutoReport::render_template( env, late_data, tmplt, "" );
      }catch( std::exception &e )
      {
        err = e.what();
      }
      BOOST_CHECK_MESSAGE( err.empty(), "Template '" << tmplt << "' threw on late failure: " << err );
    }
  }
}//BOOST_AUTO_TEST_CASE( reporting_on_unusable_solve )


BOOST_AUTO_TEST_CASE( usable_with_warnings_is_successful_but_explicit_in_json )
{
  set_data_dir();

  RelActCalcAuto::RelActAutoSolution sol;
  sol.m_status = RelActCalcAuto::RelActAutoSolution::Status::UsableWithWarnings;
  sol.m_warnings.push_back( "Formal convergence was not reached; the retained point passed independent checks." );

  nlohmann::json data;
  BOOST_REQUIRE_NO_THROW( data = RelActAutoReport::solution_to_json(sol) );
  BOOST_REQUIRE( data.contains("status") );
  BOOST_CHECK( data["status"].value("success", false) );
  BOOST_CHECK( data["status"].value("usable_with_warnings", false) );
  BOOST_CHECK_EQUAL( data["status"].value("status_code", -1), 5 );
  BOOST_REQUIRE( data["status"].contains("warnings") );
  BOOST_REQUIRE_EQUAL( data["status"]["warnings"].size(), 1u );
  BOOST_CHECK_EQUAL( data["status"]["warnings"][0].get<string>(), sol.m_warnings[0] );

  inja::Environment env = RelActAutoReport::get_default_inja_env( "" );
  for( const string &tmplt : { string("html"), string("txt") } )
  {
    string rendered;
    BOOST_REQUIRE_NO_THROW( rendered = RelActAutoReport::render_template(env, data, tmplt, "") );
    BOOST_CHECK_MESSAGE(
        SpecUtils::ifind_substr_ascii(rendered, "usable with warnings") != string::npos,
        "The bundled " << tmplt << " report hid Status::UsableWithWarnings" );
  }
}


/** `Options::why_not_usable()` is what keeps an unconfigured "Isotopics by nuclides" state from
 being handed to `solve(...)` (and to the batch tools).
 */
BOOST_AUTO_TEST_CASE( options_why_not_usable )
{
  set_data_dir();

  RelActCalcAuto::Options options;
  BOOST_CHECK( !options.why_not_usable().empty() );  //no rel eff curves

  RelActCalcAuto::RelEffCurveInput curve;
  curve.rel_eff_eqn_type = RelActCalc::RelEffEqnForm::LnX;
  curve.rel_eff_eqn_order = 3;
  options.rel_eff_curves.push_back( curve );
  BOOST_CHECK( !options.why_not_usable().empty() );  //no nuclides

  const SandiaDecay::SandiaDecayDataBase * const db = DecayDataBaseServer::database();
  BOOST_REQUIRE( db );
  RelActCalcAuto::NucInputInfo nuc;
  nuc.source = db->nuclide( "U235" );
  BOOST_REQUIRE( RelActCalcAuto::nuclide(nuc.source) );
  options.rel_eff_curves[0].nuclides.push_back( nuc );
  BOOST_CHECK( !options.why_not_usable().empty() );  //no energy ranges

  RelActCalcAuto::RoiRange roi;
  roi.lower_energy = 120.0;
  roi.upper_energy = 220.0;
  options.rois.push_back( roi );
  BOOST_CHECK( options.why_not_usable().empty() );

  // Fixed skew values are constant parameter lanes, so Ceres will never apply its ordinary bounds
  // checks to them.  Setup validation must reject non-finite and out-of-domain active values while
  // ignoring stale upper-array entries for coefficients that are not energy dependent.
  options.skew_type = PeakDef::SkewType::CrystalBall;
  options.fixed_lower_skew[0] = std::numeric_limits<double>::quiet_NaN();
  BOOST_CHECK( SpecUtils::icontains(options.why_not_usable(),"finite") );
  options.fixed_lower_skew[0] = 5.01;
  BOOST_CHECK( SpecUtils::icontains(options.why_not_usable(),"allowed range") );
  options.fixed_lower_skew[0].reset();

  options.fixed_upper_skew[0] = 0.49;
  BOOST_CHECK( SpecUtils::icontains(options.why_not_usable(),"allowed range") );
  options.fixed_upper_skew[0] = 2.0;
  BOOST_CHECK( options.why_not_usable().empty() );

  // CrystalBall SkewPar1 is active but not energy dependent, so its upper slot is intentionally
  // ignored for compatibility; its lower fixed value is still checked against the n > 1 pole.
  options.fixed_upper_skew[1] = std::numeric_limits<double>::infinity();
  BOOST_CHECK( options.why_not_usable().empty() );
  options.fixed_lower_skew[1] = 1.0;
  BOOST_CHECK( SpecUtils::icontains(options.why_not_usable(),"allowed range") );
}//BOOST_AUTO_TEST_CASE( options_why_not_usable )


/** The bundled `std_rel_eff_summary` templates' multi-curve separation block is skipped for every
 solution the file-based cases above produce (single-curve fits have `curve_separation_status`
 "NotApplicable"), so its inja was previously never executed by tests - and this inja errors on
 unknown keys.  Render it against a synthetic multi-curve solution: the separation metrics are
 public members, so no fit is needed (numbers replicate the 2026-08 enriched-U-inside-lower-
 enriched-U case: marginal z's ~2 corroborated by a decisive merged-fit rejection).
 */
BOOST_AUTO_TEST_CASE( multi_curve_separation_block_renders )
{
  set_data_dir();

  const SandiaDecay::SandiaDecayDataBase * const db = DecayDataBaseServer::database();
  const SandiaDecay::Nuclide * const u235 = db->nuclide( "U235" );
  const SandiaDecay::Nuclide * const u238 = db->nuclide( "U238" );
  BOOST_REQUIRE( u235 && u238 );

  RelActCalcAuto::RelActAutoSolution sol;
  sol.m_status = RelActCalcAuto::RelActAutoSolution::Status::Success;
  sol.m_options.rel_eff_curves.resize( 2 );
  sol.m_options.rel_eff_curves[0].name = "Inner";
  sol.m_options.rel_eff_curves[1].name = "Outer";
  sol.m_chi2_data = 571.0;
  sol.m_dof_data = 383;
  sol.m_r2 = 0.999;
  sol.m_jacobian_condition_number = 148.0;

  sol.m_evidence_purity.assign( 2, {} );
  sol.m_evidence_purity[0][u235] = 0.011;
  sol.m_evidence_purity[0][u238] = 0.46;
  sol.m_evidence_purity[1][u235] = 0.94;
  sol.m_evidence_purity[1][u238] = 0.54;

  sol.m_source_model_counts.assign( 2, {} );
  sol.m_source_model_counts[0][u235] = 500.0;
  sol.m_source_model_counts[0][u238] = 30000.0;
  sol.m_source_model_counts[1][u235] = 45000.0;
  sol.m_source_model_counts[1][u238] = 35000.0;

  RelActCalcAuto::RelActAutoSolution::CrossCurveCorrelation corr;
  corr.curve_a = 0;
  corr.curve_b = 1;
  corr.param_a = corr.param_b = "Act(U235)";
  corr.correlation = 0.5;
  sol.m_cross_curve_correlations.push_back( corr );
  sol.m_cross_curve_max_corr = corr;

  RelActCalcAuto::RelActAutoSolution::EnrichmentDiffZ diff;
  diff.curve_a = 0;
  diff.curve_b = 1;
  diff.nuclide = RelActCalcAuto::SrcVariant( u235 );
  diff.enrichment_a = 0.775;
  diff.sigma_a = 0.18;
  diff.enrichment_b = 0.00896;
  diff.sigma_b = 0.33;
  diff.z = 2.05;
  diff.reliable = true;
  sol.m_enrichment_diff_z.push_back( diff );

  RelActCalcAuto::RelActAutoSolution::MergedCurveComparison merged;
  merged.valid = true;
  merged.multi_chi2_data = 571.0;
  merged.multi_dof_data = 383;
  merged.merged_chi2_data = 586.17;
  merged.merged_dof_data = 385;
  merged.delta_chi2 = 15.17;
  merged.extra_dof_of_multi = 2;
  sol.m_merged_single_curve_comparison = merged;

  sol.finalize_curve_separation_status();
  BOOST_REQUIRE( sol.curves_detected_distinct() );

  const nlohmann::json data = RelActAutoReport::solution_to_json( sol );

  // The new additive keys.
  BOOST_REQUIRE( data.contains( "curves_distinct_basis" ) );
  BOOST_CHECK_EQUAL( data["curves_distinct_basis"].get<string>(), string("z_plus_merged") );
  BOOST_REQUIRE( data.contains( "source_count_attribution" ) );
  BOOST_CHECK_EQUAL( data["source_count_attribution"].size(), size_t(2) );
  BOOST_REQUIRE( data.contains( "evidence_purity" ) );
  BOOST_REQUIRE_EQUAL( data["evidence_purity"].size(), size_t(2) );
  BOOST_REQUIRE( !data["evidence_purity"][0].empty() );
  BOOST_CHECK( data["evidence_purity"][0][0].contains( "purity_str" ) );   //pre-existing key kept
  BOOST_CHECK( data["evidence_purity"][0][0].contains( "curve_label" ) );
  BOOST_CHECK( data["evidence_purity"][0][0].contains( "model_counts" ) );

  // Locate the bundled templates directory relative to the test-data dir (repo layout), with CWD
  //  fallbacks for running by hand from the build directory.
  string tmplt_dir;
  const string candidates[] = {
    SpecUtils::append_path( g_test_file_dir, "../../../InterSpec_resources/static_text/IsotopicsByNuclidesReportTmplts" ),
    "InterSpec_resources/static_text/IsotopicsByNuclidesReportTmplts",
    "../../InterSpec_resources/static_text/IsotopicsByNuclidesReportTmplts",
  };
  for( const string &candidate : candidates )
  {
    if( SpecUtils::is_file( SpecUtils::append_path( candidate, "std_rel_eff_summary.tmplt.txt" ) ) )
    {
      tmplt_dir = candidate;
      break;
    }
  }
  BOOST_REQUIRE_MESSAGE( !tmplt_dir.empty(), "Could not locate IsotopicsByNuclidesReportTmplts dir" );

  inja::Environment env = RelActAutoReport::get_default_inja_env( "" );
  for( const string tmplt : { string("std_rel_eff_summary.tmplt.txt"),
                              string("std_rel_eff_summary.tmplt.html") } )
  {
    string rendered, err;
    try
    {
      rendered = RelActAutoReport::render_template( env, data, tmplt, tmplt_dir );
    }catch( std::exception &e )
    {
      err = e.what();
    }
    BOOST_REQUIRE_MESSAGE( err.empty(), "Template '" << tmplt << "' threw: " << err );

    BOOST_CHECK_MESSAGE( rendered.find( "Peak-count attribution per nuclide" ) != string::npos,
                         "Template '" << tmplt << "' missing attribution table" );
    BOOST_CHECK_MESSAGE( rendered.find( "'Inner'" ) != string::npos,
                         "Template '" << tmplt << "' missing curve label" );
    BOOST_CHECK_MESSAGE( rendered.find( "Attributed share" ) != string::npos,
                         "Template '" << tmplt << "' missing attributed-share legend" );
    BOOST_CHECK_MESSAGE( rendered.find( "Evidence purity" ) == string::npos,
                         "Template '" << tmplt << "' still says 'Evidence purity'" );
  }

  // The supplied text report is made without trimming the line breaks after "{% %}", but a copy of it with; the lines must be the same
  const auto filled_lines = []( const string &text ) -> vector<string> {
    vector<string> lines, answer;
    SpecUtils::split( lines, text, "\n" );
    for( string &line : lines )
    {
      SpecUtils::trim( line );
      if( !line.empty() )
        answer.push_back( line );
    }
    return answer;
  };//filled_lines
  nlohmann::json txt_data = data;
  const nlohmann::json pair = { {"numerator", "U235"}, {"denominator", "U238"}, {"activity_ratio_str", "1.5"}, {"mass_ratio_str", "2.5"},
                                {"activity_ratio_inv_str", "0.67"}, {"mass_ratio_inv_str", "0.4"} };
  const nlohmann::json pu_row = { {"nuclide", "Pu242"}, {"is_by_corr", true}, {"correlation_extrapolated", true}, {"mass_frac", 0.01},
                                  {"uncertainty_kind", "gaussian"}, {"has_primary_interval", false}, {"mass_frac_uncert", 0.001},
                                  {"profile_95_lower", 0.008}, {"profile_95_upper", 0.012} };
  const nlohmann::json curve_acts = { {"curve_index", 0}, {"nuclides", nlohmann::json::array()}, {"ratios", { {"pairs", {pair, pair}} }},
                                      {"pu", { {"rows", {pu_row, pu_row}} }} };
  txt_data["relative_activities"] = { curve_acts, curve_acts };
  const nlohmann::json adjustment = { {"type", "offset"}, {"physical_value", 0.5}, {"units", "keV"} };
  txt_data["energy_calibration"] = { {"was_fit", true}, {"deviation_pair_offsets", nlohmann::json::array()},
                                     {"adjustments", nlohmann::json::array( { adjustment } )} };
  const vector<string> txt_lines = filled_lines( RelActAutoReport::render_template( env, txt_data, "txt", "" ) );
  const vector<string> copy_lines = filled_lines( RelActAutoReport::render_template( env, txt_data, "std_rel_eff_summary.tmplt.txt", "default" ) );
  BOOST_CHECK_EQUAL_COLLECTIONS( begin(copy_lines), end(copy_lines), begin(txt_lines), end(txt_lines) );
}//BOOST_AUTO_TEST_CASE( multi_curve_separation_block_renders )


BOOST_AUTO_TEST_CASE( shared_string_callbacks_registered )
{
  set_data_dir();

  // The BatchInfoLog callbacks are shared with this tool's templates
  inja::Environment env = RelActAutoReport::get_default_inja_env( "" );
  nlohmann::json data;
  data["file"] = "dir/some_file.n42";
  data["nuc"] = "U235";
  BOOST_CHECK_EQUAL( env.render( "{{ removeExtension(file) }} {{ nuclideUpper(nuc) }} {{ printExp(18910.0, 3) }}", data ),
                     string("dir/some_file U-235 1.891E+04") );
}//BOOST_AUTO_TEST_CASE( shared_string_callbacks_registered )


BOOST_AUTO_TEST_CASE( format_and_default_callbacks )
{
  set_data_dir();

  inja::Environment env = RelActAutoReport::get_default_inja_env( "" );
  nlohmann::json data;
  data["dof"] = 12;
  data["chi2"] = 1234.5678;
  data["title"] = "A title";
  data["empty_title"] = "";
  data["r2"] = nullptr;
  data["no_items"] = nlohmann::json::array();
  data["zero"] = 0;

  const auto render = [&env,&data]( const string &expression ) -> string {
    return env.render( "{{ " + expression + " }}", data );
  };

  // What works with snprintf and a floating point number, still gives the same
  const vector<pair<string,string>> formats = {
    {"%.4f", "1234.5678"}, {"%5.2e", "1.23e+03"}, {"%G", "1234.57"}, {"%lf", "1234.567800"}, {"%.0f", "1235"},
    {"%+10.1f|", "   +1234.6|"}, {"%-10.1f|", "1234.6    |"}, {"%010.1f", "00001234.6"}, {"%#.0f", "1235."},
    {"chi2 = %.1f (100%%)", "chi2 = 1234.6 (100%)"}, {"no value", "no value"}, {"", ""}
  };
  for( const pair<string,string> &fmt : formats )
    BOOST_CHECK_EQUAL( render( "format(\"" + fmt.first + "\", chi2)" ), fmt.second );

  // Whole numbers
  BOOST_CHECK_EQUAL( render( "format(\"%d\", dof)" ), "12" );
  BOOST_CHECK_EQUAL( render( "format(\"%5i|\", dof)" ), "   12|" );
  BOOST_CHECK_EQUAL( render( "format(\"%04ld\", dof)" ), "0012" );
  BOOST_CHECK_EQUAL( render( "format(\"%u\", dof)" ), "12" );
  BOOST_CHECK_EQUAL( render( "format(\"%d\", chi2)" ), "1234" );
  BOOST_CHECK_EQUAL( render( "format(\"%d\", -9007199254740993)" ), "-9007199254740993" );

  // Everything else is refused, and not given to snprintf
  for( const string fmt : { "%", "%5", "%.", "abc %", "%y", "%x", "%c", "%p", "%Lf", "%*f", "%.*f", "%1$f", "%f %f", "%d%d",
                            "%1000000000f", "%.1000000000f" } )
    BOOST_CHECK_THROW( render( "format(\"" + fmt + "\", chi2)" ), std::exception );
  data["big"] = 1.0E300;
  BOOST_CHECK_THROW( render( "format(\"%d\", big)" ), std::exception );
  BOOST_CHECK_EQUAL( render( "format(\"%.0f\", big)" ).size(), 301 );
  for( const string fmt : { "%s", "%n", "%S", "%hhn" } )
    BOOST_CHECK_THROW( render( "format(\"" + fmt + "\", chi2)" ), std::exception );

  // Missing, null, and empty values are replaced
  BOOST_CHECK_EQUAL( render( "default(title, \"Untitled\")" ), "A title" );
  BOOST_CHECK_EQUAL( render( "default(zero, \"Untitled\")" ), "0" );
  BOOST_CHECK_EQUAL( render( "default(no_title, \"Untitled\")" ), "Untitled" );
  BOOST_CHECK_EQUAL( render( "default(empty_title, \"Untitled\")" ), "Untitled" );
  BOOST_CHECK_EQUAL( render( "default(r2, \"n/a\")" ), "n/a" );
  BOOST_CHECK_EQUAL( render( "default(no_items, \"none\")" ), "none" );
  BOOST_CHECK_EQUAL( render( "r2 | default(\"n/a\") | upper" ), "N/A" );
}//BOOST_AUTO_TEST_CASE( format_and_default_callbacks )


// The peaks in the reports: with a source or without, with an amplitude of zero, and of sources without a rel. eff.
BOOST_AUTO_TEST_CASE( peak_table_of_reports )
{
  set_data_dir();

  const SandiaDecay::SandiaDecayDataBase * const db = DecayDataBaseServer::database();
  const SandiaDecay::Nuclide * const cs137 = db->nuclide( "Cs137" );
  const SandiaDecay::Element * const lead = db->element( "Pb" );
  BOOST_REQUIRE( cs137 && lead );

  RelActCalcAuto::RelActAutoSolution sol;
  sol.m_status = RelActCalcAuto::RelActAutoSolution::Status::Success;
  sol.m_options.rel_eff_curves.resize( 1 );
  sol.m_fit_energy_cal = { false, false };
  RelActCalcAuto::NuclideRelAct cs137_act, lead_act;
  cs137_act.source = cs137;
  cs137_act.rel_activity = 1.0;
  cs137_act.rel_activity_uncertainty = 0.1;
  cs137_act.gamma_energy_br = { {661.657, 0.85} };
  lead_act.source = lead;
  lead_act.rel_activity = 1.0;
  lead_act.rel_activity_uncertainty = 0.1;
  sol.m_rel_activities = { { cs137_act, lead_act } };

  const auto make_peak = []( const double energy, const double amplitude, const double uncert ) -> PeakDef {
    PeakDef peak( energy, 1.0, amplitude );
    peak.setAmplitudeUncert( uncert );
    peak.continuum()->setType( PeakContinuum::OffsetType::Quadratic );
    peak.continuum()->setRange( energy - 5.0, energy + 5.0 );
    return peak;
  };//make_peak

  PeakDef xray_peak = make_peak( 74.97, 100.0, 5.0 );
  xray_peak.setXray( lead, 74.97f );
  sol.m_fit_peaks = { xray_peak, make_peak( 200.0, 100.0, 5.0 ), make_peak( 300.0, 0.0, 2.0 ) };
  sol.m_fit_peaks_for_each_curve = { { xray_peak } };

  RelActCalcAuto::RoiRange roi;
  roi.lower_energy = 60.0;
  roi.upper_energy = 90.0;
  roi.continuum_type = PeakContinuum::OffsetType::FlatStep;
  sol.m_options.rois.push_back( roi );
  sol.m_input_rois.push_back( roi );

  const nlohmann::json data = RelActAutoReport::solution_to_json( sol );
  BOOST_REQUIRE_EQUAL( data["peaks"].size(), 3 );
  BOOST_CHECK_EQUAL( data["peaks"][0]["continuum"]["type"].get<string>(), "Quadratic" );
  BOOST_REQUIRE_EQUAL( data["rois"].size(), 1 );
  BOOST_CHECK_EQUAL( data["rois"][0]["continuum_type"].get<string>(), "FlatStep" );
  BOOST_REQUIRE_EQUAL( data["input_rois"].size(), 1 );
  BOOST_CHECK_EQUAL( data["input_rois"][0]["continuum_type"].get<string>(), "FlatStep" );

  // Returns the cells of the row, of the table of peaks, that starts with `energy`
  const auto cells_of_row = []( const string &html, const string &energy ) -> vector<string> {
    vector<string> answer;
    const size_t start = html.find( "<tr><td>" + energy + "</td>" );
    const size_t end = (start == string::npos) ? start : html.find( "</tr>", start );
    BOOST_REQUIRE_MESSAGE( end != string::npos, "No row for " << energy << " keV" );
    for( size_t pos = html.find( "<td>", start ); pos < end; pos = html.find( "<td>", pos + 1 ) )
      answer.push_back( html.substr( pos + 4, html.find( "</td>", pos ) - pos - 4 ) );
    return answer;
  };//cells_of_row

  inja::Environment env = RelActAutoReport::get_default_inja_env( "" );
  const auto check_rows = [&]( const nlohmann::json &json ){
    string html;
    try
    {
      html = RelActAutoReport::render_template( env, json, "html", "" );
    }catch( std::exception &e )
    {
      BOOST_ERROR( "Failed to make the report: " << e.what() );
      return;
    }

    // Energy, nuclide, yield, amplitude, amp. uncert, cps/yield, rel. eff, rel. eff uncert, continuum type and range
    const auto check_row = [&]( const string &energy, const vector<string> &expected ){
      const vector<string> cells = cells_of_row( html, energy );
      BOOST_CHECK_EQUAL_COLLECTIONS( begin(cells), end(cells), begin(expected), end(expected) );
    };
    check_row( "200.00", { "200.00", "", "", "100", "5%", "", "", "", "Quadratic", "195.0-205.0" } );
    check_row( "74.97", { "74.97", "Pb", "", "100", "5%", "", "", "", "Quadratic", "70.0-80.0" } );
    if( json["peaks"].size() > 2 )
      check_row( "300.00", { "300.00", "", "", "0", "0%", "", "", "", "Quadratic", "295.0-305.0" } );
    if( json["peaks"].size() > 3 )
    {
      check_row( "661.66", { "661.66", "Cs137", "0.85", "100", "5%", "1.5", "0.75", "2%", "Linear", "650.0-670.0" } );
      check_row( "800.00", { "800.00", "Cs137", "0.85", "100", "5%", "1.5", "0.75", "", "Linear", "790.0-810.0" } );
    }
  };//check_rows

  nlohmann::json no_zero_amp = data;
  no_zero_amp["peaks"].erase( 2 );
  check_rows( no_zero_amp );
  check_rows( data );

  // A peak of a nuclide, with and without an uncertainty of the rel. eff.
  nlohmann::json with_nuc = data;
  nlohmann::json nuc_peak = data["peaks"][0];
  nuc_peak["energy"] = 661.66;
  nuc_peak["nuclide"] = "Cs137";
  nuc_peak["source_type"] = "nuclide";
  nuc_peak["yield"] = 0.85;
  nuc_peak["cps_over_yield"] = 1.5;
  nuc_peak["fit_rel_eff"] = 0.75;
  nuc_peak["fit_rel_eff_uncert_pct"] = 2.0;
  nuc_peak["continuum"] = { {"type", "Linear"}, {"lower_energy", 650.0}, {"upper_energy", 670.0} };
  with_nuc["peaks"].push_back( nuc_peak );
  nuc_peak["energy"] = 800.0;
  nuc_peak["fit_rel_eff_uncert_pct"] = -1.0;
  nuc_peak["continuum"] = { {"type", "Linear"}, {"lower_energy", 790.0}, {"upper_energy", 810.0} };
  with_nuc["peaks"].push_back( nuc_peak );
  check_rows( with_nuc );

  // The older report, for the peaks of a source
  if( html_report_resources_available() )
  {
    const SandiaDecay::Transition *transition = nullptr;
    size_t transition_index = 0;
    PeakDef::SourceGammaType gamma_type = PeakDef::NormalGamma;
    PeakDef::findNearestPhotopeak( cs137, 661.657, 1.0, false, -1.0, transition, transition_index, gamma_type );
    BOOST_REQUIRE( transition );

    PeakDef cs137_peak = make_peak( 661.66, 100.0, 5.0 );
    cs137_peak.setNuclearTransition( cs137, transition, static_cast<int>(transition_index), gamma_type );

    RelActCalcAuto::RelActAutoSolution with_sources = sol;
    with_sources.m_rel_eff_forms = { RelActCalc::RelEffEqnForm::LnY };
    with_sources.m_rel_eff_coefficients = { { 1.0, 0.0 } };
    with_sources.m_fit_peaks = { xray_peak, cs137_peak };
    with_sources.m_fit_peaks_for_each_curve = { { xray_peak, cs137_peak } };
    std::stringstream strm;
    BOOST_REQUIRE_NO_THROW( with_sources.print_html_report( strm ) );
    const vector<string> cs137_cells = cells_of_row( strm.str(), "661.66" );
    BOOST_CHECK_EQUAL( cs137_cells[1], "Cs137" );
    BOOST_CHECK_EQUAL( cs137_cells[3], "100" );
    BOOST_CHECK_EQUAL( cs137_cells[4], "5%" );
    BOOST_CHECK_EQUAL( cells_of_row( strm.str(), "74.97" )[4], "5%" );
  }//if( html_report_resources_available() )

  // The older report, for the peaks without a source
  if( html_report_resources_available() )
  {
    sol.m_options.rel_eff_curves.clear();
    sol.m_rel_activities.clear();
    sol.m_fit_peaks_for_each_curve.clear();
    for( const double energy : { 200.0, 300.0 } )
    {
      RelActCalcAuto::FloatingPeak floating;
      floating.energy = energy;
      sol.m_options.floating_peaks.push_back( floating );
    }
    std::stringstream strm;
    BOOST_REQUIRE_NO_THROW( sol.print_html_report( strm ) );
    BOOST_CHECK_EQUAL( cells_of_row( strm.str(), "200.00" )[4], "5%" );
    BOOST_CHECK_EQUAL( cells_of_row( strm.str(), "300.00" )[4], "0%" );
  }
}//BOOST_AUTO_TEST_CASE( peak_table_of_reports )


// The mass fractions in custom_summary.tmplt.html leave out nuclides that are nearly all of their element, elements, and reactions
BOOST_AUTO_TEST_CASE( custom_summary_mass_fractions )
{
  set_data_dir();

  RelActCalcAuto::RelActAutoSolution sol;
  sol.m_status = RelActCalcAuto::RelActAutoSolution::Status::Success;
  nlohmann::json data = RelActAutoReport::solution_to_json( sol );

  const auto nuclide = []( const string &name, const double enrichment ) -> nlohmann::json {
    nlohmann::json nuc = { {"name", name}, {"is_pu242_by_corr", false}, {"rel_activity", 1.0}, {"rel_activity_uncertainty", 0.1} };
    if( enrichment >= 0.0 )
    {
      nuc["enrichment"] = enrichment;
      nuc["has_enrichment_uncert"] = false;
    }
    return nuc;
  };//nuclide
  const nlohmann::json u238 = nuclide( "U238", 0.9995 ), u235 = nuclide( "U235", 0.0005 ), u234 = nuclide( "U234", 0.0001 ), lead = nuclide( "Pb", -1.0 );

  // The nuclides of each curve, and how many tables there should be
  typedef vector<nlohmann::json> Nuclides;
  const vector<pair<vector<Nuclides>,size_t>> cases = {
    { vector<Nuclides>{ Nuclides{u238, u235, u234} }, 1 }, { vector<Nuclides>{ Nuclides{u235, u234, u238} }, 1 },
    { vector<Nuclides>{ Nuclides{lead, u235, lead} }, 1 }, { vector<Nuclides>{ Nuclides{u235, u234} }, 1 },
    { vector<Nuclides>{ Nuclides{u238, lead} }, 0 },
    { vector<Nuclides>{ Nuclides{u235, u234}, Nuclides{u238, lead}, Nuclides{u238, u234} }, 2 }
  };

  const auto count = []( const string &text, const string &part ) -> size_t {
    size_t answer = 0;
    for( size_t pos = text.find( part ); pos != string::npos; pos = text.find( part, pos + 1 ) )
      ++answer;
    return answer;
  };//count

  inja::Environment env = RelActAutoReport::get_default_inja_env( "" );
  for( const pair<vector<Nuclides>,size_t> &c : cases )
  {
    data["relative_activities"] = nlohmann::json::array();
    size_t num_rows = 0;
    for( const Nuclides &nuclides : c.first )
    {
      data["relative_activities"].push_back( { {"curve_index", data["relative_activities"].size()}, {"nuclides", nuclides} } );
      for( const nlohmann::json &nuc : nuclides )
        num_rows += (nuc.value( "enrichment", 1.0 ) <= 0.999);
    }

    string html;
    BOOST_REQUIRE_NO_THROW( html = RelActAutoReport::render_template( env, data, "custom_summary.tmplt.html", "" ) );
    const size_t start = html.find( "Per-Element Mass-Fraction Breakdown" ), end = html.find( "Fitted Peaks" );
    BOOST_REQUIRE( (start != string::npos) && (end != string::npos) );
    const string part = html.substr( start, end - start );
    BOOST_CHECK_MESSAGE( count( part, "<table>" ) == c.second, part );
    BOOST_CHECK_MESSAGE( count( part, "</table>" ) == c.second, part );
    BOOST_CHECK_MESSAGE( count( part, "<tr>" ) == (num_rows + c.second), part );
    BOOST_CHECK_MESSAGE( (c.second == 0) || (part.find( "<table>" ) < part.find( "U23" )), part );
  }//for( loop over cases )
}//BOOST_AUTO_TEST_CASE( custom_summary_mass_fractions )


// If the results of a file could not be put into JSON, the batch has just its name and error in the summary
BOOST_AUTO_TEST_CASE( batch_summary_with_failed_file )
{
  set_data_dir();

  RelActCalcAuto::RelActAutoSolution sol;
  sol.m_status = RelActCalcAuto::RelActAutoSolution::Status::Success;
  nlohmann::json good = RelActAutoReport::solution_to_json( sol );
  const nlohmann::json assets = good["assets"];
  good.erase( "assets" );
  good["Filename"] = "a <b> & c.n42";
  good["Success"] = true;
  good["HasErrorMessage"] = good["HasWarnings"] = false;

  const nlohmann::json bad = { {"Filename", "bad.n42"}, {"Success", false}, {"ResultCode", "UnknownStatus"}, {"HasWarnings", false},
                               {"HasErrorMessage", true}, {"ErrorMessage", "Failed to create JSON of results"} };

  inja::Environment env = RelActAutoReport::get_default_inja_env( "" );
  for( const nlohmann::json &files : { nlohmann::json::array( { good, bad } ), nlohmann::json::array( { bad, good } ), nlohmann::json::array( { bad } ) } )
  {
    const size_t num_failed = 1, num_succeeded = files.size() - 1;
    nlohmann::json summary = { {"Files", files}, {"NumFiles", files.size()}, {"NumSucceeded", num_succeeded}, {"NumFailed", num_failed} };
    if( num_succeeded )
      summary["assets"] = assets;

    string html;
    try
    {
      html = RelActAutoReport::render_template( env, summary, "html-summary", "" );
    }catch( std::exception &e )
    {
      BOOST_ERROR( "Failed to make the summary: " << e.what() );
    }
    BOOST_CHECK( html.find( "<h2>bad.n42</h2>" ) != string::npos );
    BOOST_CHECK( html.find( "UnknownStatus: Failed to create JSON of results" ) != string::npos );
    BOOST_CHECK_EQUAL( (html.find( "<h2>a &lt;b&gt; &amp; c.n42</h2>" ) != string::npos), (num_succeeded > 0) );
    BOOST_CHECK_EQUAL( (html.find( "Analysis performed" ) != string::npos), files[0]["Success"].get<bool>() );
  }//for( loop over files in the summary )
}//BOOST_AUTO_TEST_CASE( batch_summary_with_failed_file )


// The rows of the table of peaks in the report that can be downloaded from the app
BOOST_AUTO_TEST_CASE( older_html_report_peak_rows )
{
  set_data_dir();
  if( !html_report_resources_available() )
  {
    BOOST_TEST_MESSAGE( "Skipping print_html_report(): 'InterSpec_resources' is not in the CWD." );
    return;
  }

  const SandiaDecay::SandiaDecayDataBase * const db = DecayDataBaseServer::database();
  const SandiaDecay::Nuclide * const cs137 = db->nuclide( "Cs137" );
  const SandiaDecay::Element * const lead = db->element( "Pb" );
  BOOST_REQUIRE( cs137 && lead );

  const auto make_peak = []( const double energy ) -> PeakDef {
    PeakDef peak( energy, 1.0, 100.0 );
    peak.setAmplitudeUncert( 5.0 );
    peak.continuum()->setType( PeakContinuum::OffsetType::Quadratic );
    peak.continuum()->setRange( energy - 5.0, energy + 5.0 );
    return peak;
  };//make_peak

  const SandiaDecay::Transition *transition = nullptr;
  size_t transition_index = 0;
  PeakDef::SourceGammaType gamma_type = PeakDef::NormalGamma;
  PeakDef::findNearestPhotopeak( cs137, 661.657, 1.0, false, -1.0, transition, transition_index, gamma_type );
  BOOST_REQUIRE( transition );
  PeakDef cs137_peak = make_peak( 661.66 ), xray_peak = make_peak( 74.97 );
  cs137_peak.setNuclearTransition( cs137, transition, static_cast<int>(transition_index), gamma_type );
  xray_peak.setXray( lead, 74.97f );

  RelActCalcAuto::NuclideRelAct cs137_act, lead_act;
  cs137_act.source = cs137;
  cs137_act.rel_activity = 1.0;
  cs137_act.gamma_energy_br = { {661.657, 0.85} };
  lead_act.source = lead;
  lead_act.rel_activity = 1.0;
  lead_act.gamma_energy_br = { {74.97, 1.0} };

  for( const size_t num_curves : { size_t(1), size_t(2) } )
  {
    // A solution without a covariance matrix
    RelActCalcAuto::RelActAutoSolution sol;
    sol.m_status = RelActCalcAuto::RelActAutoSolution::Status::Success;
    sol.m_options.rel_eff_curves.resize( num_curves );
    sol.m_fit_energy_cal = { false, false };
    sol.m_rel_eff_forms.assign( num_curves, RelActCalc::RelEffEqnForm::LnY );
    sol.m_rel_eff_coefficients.assign( num_curves, { 1.0, 0.0 } );
    sol.m_rel_activities.assign( num_curves, { cs137_act, lead_act } );
    sol.m_fit_peaks = { xray_peak, cs137_peak };
    sol.m_fit_peaks_for_each_curve.assign( num_curves, {} );
    sol.m_fit_peaks_for_each_curve[0] = { xray_peak, cs137_peak };
    BOOST_REQUIRE( sol.m_covariance.empty() );

    std::stringstream strm;
    BOOST_REQUIRE_NO_THROW( sol.print_html_report( strm ) );
    const string html = strm.str();

    const auto cells = []( const string &row, const string &tag ) -> vector<string> {
      vector<string> answer;
      for( size_t pos = row.find( "<" + tag ); pos != string::npos; pos = row.find( "<" + tag, pos + 1 ) )
      {
        const size_t start = row.find( ">", pos ) + 1;
        answer.push_back( row.substr( start, row.find( "</" + tag + ">", start ) - start ) );
      }
      return answer;
    };//cells
    const auto row_from = [&html]( const string &start, const size_t after ) -> string {
      const size_t pos = html.find( start, after ), end = (pos == string::npos) ? pos : html.find( "</tr>", pos );
      BOOST_REQUIRE_MESSAGE( end != string::npos, "No row for '" << start << "'" );
      return html.substr( pos, end - pos );
    };//row_from

    const size_t table = html.find( "<caption>Peaks fit in analysis.</caption>" );
    BOOST_REQUIRE( table != string::npos );
    const vector<string> heads = cells( row_from( "<tr>", table ), "th" );
    const vector<string> nuc = cells( row_from( "<tr><td>661.66</td>", table ), "td" ), xray = cells( row_from( "<tr><td>74.97</td>", table ), "td" );
    BOOST_REQUIRE_EQUAL( heads.size(), 9 + num_curves );
    BOOST_CHECK_EQUAL( nuc.size(), heads.size() );
    BOOST_CHECK_EQUAL( xray.size(), heads.size() );

    for( size_t col = 0; col < heads.size(); ++col )
    {
      const string nuc_cell = (col < nuc.size()) ? nuc[col] : "missing", xray_cell = (col < xray.size()) ? xray[col] : "missing";
      BOOST_TEST_CONTEXT( "Column '" << heads[col] << "' with " << num_curves << " curves" )
      {
        if( heads[col] == "Nuclide" )
        {
          BOOST_CHECK_EQUAL( nuc_cell, "Cs137" );
          BOOST_CHECK_EQUAL( xray_cell, "Pb" );
        }else if( heads[col] == "&Delta;Amp" )
        {
          BOOST_CHECK_EQUAL( nuc_cell, "5%" );
          BOOST_CHECK_EQUAL( xray_cell, "5%" );
        }else if( heads[col] == "&Delta;Rel Eff" )
        {
          BOOST_CHECK_EQUAL( nuc_cell, "" ); // Not known
        }else if( heads[col] == "Cont. Type" )
        {
          BOOST_CHECK_EQUAL( xray_cell, nuc_cell );
        }else if( heads[col] == "Cont. Range" )
        {
          BOOST_CHECK_EQUAL( nuc_cell, "656.7-666.7" );
          BOOST_CHECK_EQUAL( xray_cell, "70.0-80.0" );
        }
      }
    }//for( loop over columns )
  }//for( const size_t num_curves : { 1, 2 } )
}//BOOST_AUTO_TEST_CASE( older_html_report_peak_rows )


// The name of a curve may be from a file someone else made, so must be shown as text, also within the <script> with the data of the chart
BOOST_AUTO_TEST_CASE( curve_names_are_not_html )
{
  set_data_dir();

  const SandiaDecay::SandiaDecayDataBase * const db = DecayDataBaseServer::database();
  const SandiaDecay::Nuclide * const u235 = db->nuclide( "U235" );
  const SandiaDecay::Nuclide * const u238 = db->nuclide( "U238" );
  BOOST_REQUIRE( u235 && u238 );

  // The name is read as it is from a saved configuration
  RelActCalcAuto::RelEffCurveInput saved_curve;
  saved_curve.name = "a</script><script>alert(1)</script>";
  rapidxml::xml_document<char> doc;
  rapidxml::xml_node<char> * const parent = doc.allocate_node( rapidxml::node_element, "Parent" );
  doc.append_node( parent );
  saved_curve.toXml( parent );
  RelActCalcAuto::RelEffCurveInput read_curve;
  read_curve.fromXml( parent->first_node() );

  RelActCalcAuto::RelActAutoSolution sol;
  sol.m_status = RelActCalcAuto::RelActAutoSolution::Status::Success;
  sol.m_options.rel_eff_curves.resize( 2 );
  sol.m_options.rel_eff_curves[0].name = read_curve.name;
  sol.m_options.rel_eff_curves[1].name = "<img src=x onerror=alert(1)>";
  sol.m_chi2_data = 571.0;
  sol.m_dof_data = 383;
  sol.m_r2 = 0.999;
  sol.m_jacobian_condition_number = 148.0;
  sol.m_fit_energy_cal = { false, false };
  sol.m_rel_eff_forms.assign( 2, RelActCalc::RelEffEqnForm::LnY );
  sol.m_rel_eff_coefficients.assign( 2, { 1.0, 0.0 } );
  RelActCalcAuto::NuclideRelAct u235_act, u238_act;
  u235_act.source = u235;
  u238_act.source = u238;
  u235_act.rel_activity = u238_act.rel_activity = 1.0;
  sol.m_rel_activities.assign( 2, { u235_act, u238_act } );
  sol.m_fit_peaks_for_each_curve.assign( 2, {} );

  sol.m_evidence_purity = { { {u235, 0.011}, {u238, 0.46} }, { {u235, 0.94}, {u238, 0.54} } };
  sol.m_source_model_counts = { { {u235, 500.0}, {u238, 30000.0} }, { {u235, 45000.0}, {u238, 35000.0} } };

  RelActCalcAuto::RelActAutoSolution::EnrichmentDiffZ diff;
  diff.curve_a = 0;
  diff.curve_b = 1;
  diff.nuclide = RelActCalcAuto::SrcVariant( u235 );
  diff.enrichment_a = 0.775;
  diff.sigma_a = 0.18;
  diff.enrichment_b = 0.00896;
  diff.sigma_b = 0.033;
  diff.z = 4.2;
  diff.reliable = true;
  sol.m_enrichment_diff_z.push_back( diff );
  sol.finalize_curve_separation_status();

  const auto check_html = []( const string &name, const string &html ){
    BOOST_CHECK_MESSAGE( html.size() > 1000, "No " << name );
    for( const string bad : { "<script>alert(1)", "<img src=x" } )
    {
      const size_t pos = html.find( bad );
      BOOST_CHECK_MESSAGE( pos == string::npos, "The " << name << " has '" << bad << "' in: "
                           << html.substr( (pos < 60) ? size_t(0) : (std::min)(pos - 60, html.size()), (pos == string::npos) ? 0 : 160 ) );
    }
  };//check_html

  // Without the chart, to see the names elsewhere in the report, and then the data of the chart
  nlohmann::json data = RelActAutoReport::solution_to_json( sol );
  const string chart = data.value( "rel_eff_chart_json", string() );
  BOOST_CHECK( chart.find( "alert(1)" ) != string::npos );
  BOOST_CHECK_MESSAGE( chart.find( "</script" ) == string::npos, "The data of the chart has: " << chart.substr( 0, 1000 ) );
  data["rel_eff_chart_json"] = "[]";

  inja::Environment env = RelActAutoReport::get_default_inja_env( "" );
  string html;
  BOOST_REQUIRE_NO_THROW( html = RelActAutoReport::render_template( env, data, "html", "" ) );
  BOOST_CHECK( html.find( "alert(1)" ) != string::npos );
  check_html( "report from the template", html );

  if( html_report_resources_available() )
  {
    std::stringstream strm;
    BOOST_REQUIRE_NO_THROW( sol.print_html_report( strm ) );
    check_html( "report that can be downloaded in the app", strm.str() );
  }

  // The other sentences that have the names; only the ones for HTML have them escaped
  const auto check_verdict = [&sol]( const string &what ){
    sol.finalize_curve_separation_status();
    const string text = sol.curve_separation_verdict( false ), html_text = sol.curve_separation_verdict( true );
    BOOST_CHECK_MESSAGE( text.find( "'a</script><script>alert(1)</script>'" ) != string::npos, what << ": " << text );
    BOOST_CHECK_MESSAGE( html_text.find( "'a&lt;/script&gt;&lt;script&gt;alert(1)&lt;/script&gt;'" ) != string::npos, what << ": " << html_text );
    BOOST_CHECK_MESSAGE( html_text.find( "script>" ) == string::npos, what << ": " << html_text );
  };//check_verdict
  sol.m_enrichment_diff_z.clear();
  check_verdict( "A nuclide without peaks of its own on a curve" );
  sol.m_evidence_purity[0][u238] = 0.05;
  check_verdict( "A curve without peaks of its own" );

  // A failed fit, with a message that has a name
  sol.m_status = RelActCalcAuto::RelActAutoSolution::Status::FailToSolveProblem;
  sol.m_error_message = "The physical model curve '" + read_curve.name + "' doesnt have any shielding defined.";
  BOOST_REQUIRE_NO_THROW( html = RelActAutoReport::render_template( env, RelActAutoReport::solution_to_json( sol ), "html", "" ) );
  check_html( "report of a failed fit from the template", html );
  if( html_report_resources_available() )
  {
    std::stringstream strm;
    BOOST_REQUIRE_NO_THROW( sol.print_html_report( strm ) );
    check_html( "report of a failed fit that can be downloaded in the app", strm.str() );
  }
}//BOOST_AUTO_TEST_CASE( curve_names_are_not_html )


/** The name of a shielding material, which is in the relative efficiency equation, and can be from someone else's file, must
 not become HTML in the reports.
 */
BOOST_AUTO_TEST_CASE( material_names_are_not_html )
{
  set_data_dir();

  const string spec_path = SpecUtils::append_path( g_test_file_dir, "RelActAutoReport/U235_Unshielded_6000.n42" );
  SpecMeas meas;
  BOOST_REQUIRE( meas.load_file( spec_path, SpecUtils::ParserType::Auto ) );
  const unique_ptr<RelActCalcAuto::RelActAutoGuiState> state = meas.getRelActAutoGuiState();
  BOOST_REQUIRE( state && !state->options.rel_eff_curves.empty() && meas.detector() );
  shared_ptr<const SpecUtils::Measurement> foreground;
  for( const shared_ptr<const SpecUtils::Measurement> &m : meas.measurements() )
  {
    if( !foreground && m && (m->source_type() != SpecUtils::SourceType::Background) )
      foreground = m;
  }
  BOOST_REQUIRE( foreground );

  // The shielding is read from a configuration, with the definition of the material in it
  const string name = "<img src=x onerror=alert`1`>";
  const auto material = make_shared<Material>( *MaterialDB::instance()->material( "Fe (iron)" ) );
  material->name = name;
  material->description = "";
  RelActCalc::PhysicalModelShieldInput saved_shield;
  saved_shield.material = material;
  saved_shield.areal_density = 0.5 * PhysicalUnits::g_per_cm2;
  saved_shield.fit_areal_density = false;
  rapidxml::xml_document<char> doc;
  rapidxml::xml_node<char> * const parent = doc.allocate_node( rapidxml::node_element, "Parent" );
  doc.append_node( parent );
  saved_shield.toXml( parent );
  string xml;
  rapidxml::print( std::back_inserter(xml), doc, 0 );
  BOOST_REQUIRE( xml.find( "<MaterialDefinition" ) != string::npos );
  rapidxml::xml_document<char> read_doc;
  BOOST_REQUIRE_NO_THROW( read_doc.parse<rapidxml::parse_default>( &(xml[0]) ) );
  const auto shield = make_shared<RelActCalc::PhysicalModelShieldInput>();
  BOOST_REQUIRE_NO_THROW( shield->fromXml( read_doc.first_node()->first_node() ) );
  BOOST_REQUIRE( shield->material && (shield->material->name == name) );

  RelActCalcAuto::Options options = state->options;
  options.rel_eff_curves.resize( 1 );
  RelActCalcAuto::RelEffCurveInput &curve = options.rel_eff_curves[0];
  curve.rel_eff_eqn_type = RelActCalc::RelEffEqnForm::FramPhysicalModel;
  curve.rel_eff_eqn_order = 0;
  curve.phys_model_self_atten.reset();
  curve.phys_model_external_atten = { shield };

  const RelActCalcAuto::RelActAutoSolution sol = RelActCalcAuto::solve( options, foreground, nullptr, meas.detector(), {},
                                                          PeakFitUtils::CoarseResolutionType::High, nullptr );
  BOOST_REQUIRE_MESSAGE( RelActCalcAuto::RelActAutoSolution::is_usable_status( sol.m_status ), sol.m_error_message );

  const string html_eqn = sol.rel_eff_txt( true, 0 ), txt_eqn = sol.rel_eff_txt( false, 0 );
  BOOST_CHECK_MESSAGE( html_eqn.find( "<img" ) == string::npos, html_eqn );
  BOOST_CHECK_MESSAGE( html_eqn.find( "&lt;img src=x" ) != string::npos, html_eqn );
  BOOST_CHECK_MESSAGE( txt_eqn.find( name ) != string::npos, txt_eqn );  //plain text is not escaped

  const auto check_html = [&name]( const string &what, const string &html ){
    const size_t pos = html.find( name );
    BOOST_CHECK_MESSAGE( html.find( "img src=x" ) != string::npos, "The " << what << " does not have the name of the material" );
    BOOST_CHECK_MESSAGE( pos == string::npos, "The " << what << " has the name as HTML: "
                         << html.substr( (pos < 60) ? size_t(0) : (std::min)(pos - 60, html.size()), (pos == string::npos) ? 0 : 160 ) );
  };//check_html

  nlohmann::json data = RelActAutoReport::solution_to_json( sol );
  inja::Environment env = RelActAutoReport::get_default_inja_env( "" );
  string html;
  BOOST_REQUIRE_NO_THROW( html = RelActAutoReport::render_template( env, data, "html", "" ) );
  check_html( "report from the template", html );

  nlohmann::json summary = { {"NumFiles", 1}, {"NumSucceeded", 1}, {"NumFailed", 0}, {"assets", data["assets"]} };
  data.erase( "assets" );
  data["Filename"] = "a.n42";
  data["Success"] = true;
  data["HasErrorMessage"] = data["HasWarnings"] = false;
  summary["Files"] = nlohmann::json::array( { data } );
  BOOST_REQUIRE_NO_THROW( html = RelActAutoReport::render_template( env, summary, "html-summary", "" ) );
  check_html( "summary of a batch", html );

  if( html_report_resources_available() )
  {
    std::stringstream strm;
    BOOST_REQUIRE_NO_THROW( sol.print_html_report( strm ) );
    check_html( "report that can be downloaded in the app", strm.str() );
  }
}//BOOST_AUTO_TEST_CASE( material_names_are_not_html )
