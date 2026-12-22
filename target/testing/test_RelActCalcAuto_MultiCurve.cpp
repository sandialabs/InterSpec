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
 Foundation, Inc., 59 Temple Place, Suite 330, Boston, MA 02111-1307 USA
 */

#include "InterSpec_config.h"

#include <set>
#include <cmath>
#include <cstdlib>
#include <memory>
#include <string>
#include <optional>
#include <vector>
#include <fstream>
#include <iostream>
#include <algorithm>
#include <limits>

// <boost/test/included/unit_test.hpp> includes <windows.h>; pulling winsock2.h in first keeps any
//  header that later needs it consistent, and protects against a future include pulling
//  <boost/asio> (MSVC C1189 "WinSock.h has already been included" otherwise).  NOTE this TU is
//  currently "light" (nothing in its include chain pulls boost/asio, so NOMINMAX is NOT defined):
//  any std::min/std::max added here must use the parenthesized (std::max)( a, b ) form - see
//  CLAUDE.md.  Same include approach as test_DetectorPeakResponse.cpp.
#ifdef _WIN32
  #define WIN32_LEAN_AND_MEAN
  #include <winsock2.h>
  #include <windows.h>
#endif

#include "SpecUtils/SpecFile.h"
#include "SpecUtils/StringAlgo.h"
#include "SpecUtils/Filesystem.h"
#include "SpecUtils/EnergyCalibration.h"

#include "SandiaDecay/SandiaDecay.h"

#include "InterSpec/PeakDef.h"
#include "InterSpec/SpecMeas.h"
#include "InterSpec/InterSpec.h"
#include "InterSpec/RelActCalc.h"
#include "InterSpec/PeakFitUtils.h"
#include "InterSpec/PhysicalUnits.h"
#include "InterSpec/RelActCalcAuto.h"
#include "InterSpec/BatchRelActAuto.h"
#include "InterSpec/DecayDataBaseServer.h"
#include "InterSpec/DetectorPeakResponse.h"

#define BOOST_TEST_MODULE RelActCalcAuto_MultiCurve_suite
#include <boost/test/included/unit_test.hpp>

using namespace std;
using namespace boost::unit_test;

static_assert( USE_REL_ACT_TOOL, "Compile-time support for the Rel. Act. tool is required for this test." );


namespace
{
  string g_test_file_dir, g_data_dir;

  void set_data_dir()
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
      for( const char *d : { "test_data", "../test_data", "../../test_data",
                             "../../target/testing/test_data" } )
      {
        if( SpecUtils::is_directory( SpecUtils::append_path(d, "multicurve") ) )
        {
          g_test_file_dir = d;
          break;
        }
      }
    }

    g_data_dir = datadir;
    const string sandia_decay_file = SpecUtils::append_path( datadir, "sandia.decay.xml" );
    BOOST_REQUIRE_MESSAGE( SpecUtils::is_file( sandia_decay_file ),
                           "sandia.decay.xml not at '" << sandia_decay_file << "'" );

    BOOST_REQUIRE_NO_THROW( InterSpec::setStaticDataDirectory( datadir ) );

    const SandiaDecay::SandiaDecayDataBase * const db = DecayDataBaseServer::database();
    BOOST_REQUIRE_MESSAGE( db, "Error initializing SandiaDecayDataBase" );
  }//set_data_dir()


  shared_ptr<const SpecUtils::Measurement> load_meas( const string &leaf_name )
  {
    const string path = SpecUtils::append_path(
                          SpecUtils::append_path( g_test_file_dir, "multicurve" ), leaf_name );
    auto meas = make_shared<SpecMeas>();
    BOOST_REQUIRE_MESSAGE( meas->load_file( path, SpecUtils::ParserType::Auto ),
                           "Failed to load '" << path << "'" );
    BOOST_REQUIRE( !meas->measurements().empty() );
    return meas->measurements().front();
  }//load_meas(...)


  shared_ptr<DetectorPeakResponse> load_detective_x()
  {
    const string tsv_path = SpecUtils::append_path( g_data_dir, "common_drfs.tsv" );
    ifstream tsv( tsv_path.c_str(), ios::binary );
    BOOST_REQUIRE_MESSAGE( tsv.good(), "Could not open '" << tsv_path << "'" );

    vector<string> credits;
    vector<shared_ptr<DetectorPeakResponse>> drfs;
    DetectorPeakResponse::parseMultipleRelEffDrfCsv( tsv, credits, drfs );

    for( const shared_ptr<DetectorPeakResponse> &drf : drfs )
    {
      if( drf && SpecUtils::icontains( drf->name(), "Detective-X_LANL_100cm" ) )
        return drf;
    }
    BOOST_REQUIRE_MESSAGE( false, "No Detective-X_LANL_100cm DRF in common_drfs.tsv" );
    return nullptr;
  }//load_detective_x()


  RelActCalcAuto::Options load_u_inside_u_options()
  {
    const string preset = SpecUtils::append_path( g_data_dir, "rel_act/Multi-enrich U - back higher.xml" );
    shared_ptr<RelActCalcAuto::RelActAutoGuiState> state;
    // This load path also exercises the M7 headless-validity fix (the preset used to pair
    //  FwhmForm NotApplicable with a non-Fixed estimation method, which solve() rejects).
    BOOST_REQUIRE_NO_THROW( state = BatchRelActAuto::load_state_from_xml_file( preset ) );
    BOOST_REQUIRE( !!state );

    RelActCalcAuto::Options options = state->options;
    options.skew_type = PeakDef::SkewType::NoSkew;  //the simulated spectra are pure Gaussian
    return options;
  }//load_u_inside_u_options()


  /** Keep a representative low/high-energy subset of the live two-disk problem and freeze nuisance
   families.  This remains a genuine shared-source, cross-shielded two-curve solve, while making
   repeated source-order and one-channel-translation checks practical in the ordinary test suite. */
  RelActCalcAuto::Options compact_two_disk_options()
  {
    RelActCalcAuto::Options options = load_u_inside_u_options();
    options.auto_profile_weak_mass_fractions = false;
    options.auto_simplify_model = false;
    options.energy_cal_type = RelActCalcAuto::EnergyCalFitType::NoFit;
    options.fwhm_form = RelActCalcAuto::FwhmForm::Polynomial_2;
    options.fwhm_estimation_method
        = RelActCalcAuto::FwhmEstimationMethod::FixedToAllPeaksInSpectrum;
    options.skew_type = PeakDef::SkewType::NoSkew;
    options.additional_br_uncert = 0.0;

    const size_t roi_indices[] = {0,1,2,3,5,8,9,10,16};
    vector<RelActCalcAuto::RoiRange> selected_rois;
    for( const size_t index : roi_indices )
    {
      BOOST_REQUIRE_LT( index,options.rois.size() );
      RelActCalcAuto::RoiRange roi = options.rois[index];
      roi.range_limits_type = RelActCalcAuto::RoiRange::RangeLimitsType::Fixed;
      selected_rois.push_back(roi);
    }
    options.rois.swap(selected_rois);

    const auto freeze_shield = [](
        const shared_ptr<const RelActCalc::PhysicalModelShieldInput> &input ) {
      if( !input )
        return input;
      auto fixed = make_shared<RelActCalc::PhysicalModelShieldInput>(*input);
      fixed->fit_atomic_number = false;
      fixed->fit_areal_density = false;
      fixed->lower_fit_areal_density = fixed->areal_density;
      fixed->upper_fit_areal_density = fixed->areal_density;
      return shared_ptr<const RelActCalc::PhysicalModelShieldInput>(fixed);
    };

    for( RelActCalcAuto::RelEffCurveInput &curve : options.rel_eff_curves )
    {
      curve.phys_model_corr.corr_fcn = RelActCalc::PhysModelCorrFcn::None;
      curve.phys_model_self_atten = freeze_shield(curve.phys_model_self_atten);
      for( shared_ptr<const RelActCalc::PhysicalModelShieldInput> &shield
             : curve.phys_model_external_atten )
        shield = freeze_shield(shield);
      curve.mass_fraction_constraints.clear();
      curve.act_ratio_constraints.clear();
      curve.nuclides.erase( remove_if(curve.nuclides.begin(),curve.nuclides.end(),
          []( const RelActCalcAuto::NucInputInfo &source ) {
            const SandiaDecay::Nuclide * const nuclide
                                             = RelActCalcAuto::nuclide(source.source);
            return !nuclide || ((nuclide->massNumber != 235)
                                && (nuclide->massNumber != 238));
          }),curve.nuclides.end() );
      BOOST_REQUIRE_EQUAL( curve.nuclides.size(),2u );
      for( RelActCalcAuto::NucInputInfo &source : curve.nuclides )
      {
        source.fit_age = false;
        source.fit_age_min.reset();
        source.fit_age_max.reset();
        source.force_profile_mass_fraction = false;
      }
    }
    return options;
  }//compact_two_disk_options()


  RelActCalcAuto::Options translate_rois_one_measurement_channel(
                    const RelActCalcAuto::Options &input,
                    const shared_ptr<const SpecUtils::Measurement> &foreground )
  {
    BOOST_REQUIRE( foreground );
    const shared_ptr<const SpecUtils::EnergyCalibration> calibration
                                                 = foreground->energy_calibration();
    BOOST_REQUIRE( calibration && calibration->valid() );
    RelActCalcAuto::Options translated = input;
    for( RelActCalcAuto::RoiRange &roi : translated.rois )
    {
      const double lower_channel = calibration->channel_for_energy(roi.lower_energy);
      const double upper_channel = calibration->channel_for_energy(roi.upper_energy);
      roi.lower_energy = calibration->energy_for_channel(lower_channel + 1.0);
      roi.upper_energy = calibration->energy_for_channel(upper_channel + 1.0);
      BOOST_REQUIRE( std::isfinite(roi.lower_energy) && std::isfinite(roi.upper_energy) );
      BOOST_REQUIRE_LT( roi.lower_energy,roi.upper_energy );
    }
    return translated;
  }//translate_rois_one_measurement_channel(...)


  void check_fitted_areal_density_user_bounds(
                     const RelActCalcAuto::Options &options,
                     const RelActCalcAuto::RelActAutoSolution &solution )
  {
    BOOST_REQUIRE_EQUAL( solution.m_phys_model_results.size(),
                         options.rel_eff_curves.size() );
    const auto check_one = []( const RelActCalc::PhysicalModelShieldInput &configured,
                               const RelActCalcAuto::RelActAutoSolution::PhysicalModelFitInfo::ShieldInfo &fitted,
                               const string &label ) {
      if( !configured.fit_areal_density )
        return;
      BOOST_CHECK_MESSAGE( fitted.areal_density_was_fit,
                           label << " was configured to fit areal density" );
      BOOST_REQUIRE_MESSAGE( std::isfinite(fitted.areal_density),
                             label << " returned non-finite areal density" );
      // These are the exact user bounds supplied to Ceres.  Permit only physical-unit conversion
      // roundoff; a modeling-scale tolerance would hide a regression in bound construction.
      const double lower_tolerance = 64.0*std::numeric_limits<double>::epsilon()
                                  *(1.0 + std::fabs(configured.lower_fit_areal_density));
      BOOST_CHECK_MESSAGE( fitted.areal_density
                              >= configured.lower_fit_areal_density-lower_tolerance,
                           label << " areal density " << fitted.areal_density
                                 << " is below configured lower bound "
                                 << configured.lower_fit_areal_density );
      if( configured.upper_fit_areal_density > configured.lower_fit_areal_density )
      {
        const double upper_tolerance = 64.0*std::numeric_limits<double>::epsilon()
                                    *(1.0 + std::fabs(configured.upper_fit_areal_density));
        BOOST_CHECK_MESSAGE( fitted.areal_density
                                <= configured.upper_fit_areal_density+upper_tolerance,
                             label << " areal density " << fitted.areal_density
                                   << " is above configured upper bound "
                                   << configured.upper_fit_areal_density );
      }
    };

    for( size_t curve = 0; curve < options.rel_eff_curves.size(); ++curve )
    {
      const RelActCalcAuto::RelEffCurveInput &configured = options.rel_eff_curves[curve];
      BOOST_REQUIRE_MESSAGE( solution.m_phys_model_results[curve].has_value(),
                             "No physical-model result for curve " << curve );
      const RelActCalcAuto::RelActAutoSolution::PhysicalModelFitInfo &fitted
                                            = *solution.m_phys_model_results[curve];
      if( configured.phys_model_self_atten )
      {
        BOOST_REQUIRE_MESSAGE( fitted.self_atten.has_value(),
                               "No fitted self attenuator for curve " << curve );
        check_one(*configured.phys_model_self_atten,*fitted.self_atten,
                  "curve " + to_string(curve) + " self attenuator");
      }
      BOOST_REQUIRE_EQUAL( fitted.ext_shields.size(),
                           configured.phys_model_external_atten.size() );
      for( size_t shield = 0; shield < fitted.ext_shields.size(); ++shield )
      {
        BOOST_REQUIRE( configured.phys_model_external_atten[shield] );
        check_one(*configured.phys_model_external_atten[shield],fitted.ext_shields[shield],
                  "curve " + to_string(curve) + " external attenuator "
                    + to_string(shield));
      }
    }
  }//check_fitted_areal_density_user_bounds(...)
}//namespace


// Three stacked objects (e.g., a source behind an HEU layer, behind a DU layer) need one curve shielded by two
//  others, and one of those shielded by the third; any chain of curves shielding each other must be rejected.
BOOST_AUTO_TEST_CASE( three_curve_shielding_chain_and_cycle_validation )
{
  const auto make_options = []( const vector<set<size_t>> &shielded_by ) -> RelActCalcAuto::Options {
    RelActCalcAuto::Options options;
    for( const set<size_t> &shieldings : shielded_by )
    {
      auto self_atten = make_shared<RelActCalc::PhysicalModelShieldInput>();
      self_atten->atomic_number = 92.0;
      self_atten->areal_density = 1.0 * PhysicalUnits::g_per_cm2;

      RelActCalcAuto::RelEffCurveInput curve;
      curve.rel_eff_eqn_type = RelActCalc::RelEffEqnForm::FramPhysicalModel;
      curve.phys_model_self_atten = self_atten;
      curve.shielded_by_other_phys_model_curve_shieldings = shieldings;
      options.rel_eff_curves.push_back( curve );
    }
    return options;
  };//make_options

  // Curve 0 is behind curves 1 and 2, and curve 1 is behind curve 2
  BOOST_CHECK_NO_THROW( make_options( {{1,2}, {2}, {}} ).check_same_corr_fcn_and_external_shielding_specifications() );

  // Same physical arrangement, but with the outermost curve first
  BOOST_CHECK_NO_THROW( make_options( {{}, {0}, {0,1}} ).check_same_corr_fcn_and_external_shielding_specifications() );

  // Two curves shielding each other directly
  BOOST_CHECK_THROW( make_options( {{1}, {0}, {}} ).check_same_corr_fcn_and_external_shielding_specifications(),
                     std::logic_error );

  // Three curves shielding each other through a chain
  BOOST_CHECK_THROW( make_options( {{1}, {2}, {0}} ).check_same_corr_fcn_and_external_shielding_specifications(),
                     std::logic_error );
  BOOST_CHECK_THROW( make_options( {{1,2}, {2}, {0}} ).check_same_corr_fcn_and_external_shielding_specifications(),
                     std::logic_error );
}//BOOST_AUTO_TEST_CASE( three_curve_shielding_chain_and_cycle_validation )


// A curve shielded only by other curves (e.g., a Eu152 source behind HEU and DU layers) has no self-attenuation, so its
//  equation text starts with the external attenuations; and undefined external attenuations are skipped.
BOOST_AUTO_TEST_CASE( physical_model_eqn_text_separators )
{
  const auto shield = []( const double atomic_number, const double areal_density_g_cm2 ) {
    RelActCalc::PhysModelShield<double> answer;
    answer.atomic_number = atomic_number;
    answer.areal_density = areal_density_g_cm2 * PhysicalUnits::g_per_cm2;
    return answer;
  };

  const auto eqn_text = [](  const optional<RelActCalc::PhysModelShield<double>> &self_atten,
                             const vector<RelActCalc::PhysModelShield<double>> &external_attens ) -> string {
    return RelActCalc::physical_model_rel_eff_eqn_text( self_atten, external_attens, nullptr, std::nullopt, std::nullopt,
                                                        false, 0.0, 0.0, 0.0, RelActCalc::PhysModelCorrFcn::None );
  };

  BOOST_CHECK_EQUAL( eqn_text( std::nullopt, { shield(92,7.2), shield(26,0.0) } ),
                     "[exp(-7.2*μ_92) * exp(-0*μ_26)] * [Det. Eff.]" );

  // An undefined (atomic number zero, no material) first external attenuation is skipped
  BOOST_CHECK_EQUAL( eqn_text( std::nullopt, { shield(0,0.0), shield(26,1.0) } ), "[exp(-1*μ_26)] * [Det. Eff.]" );
  BOOST_CHECK_EQUAL( eqn_text( std::nullopt, { shield(0,0.0) } ), "[Det. Eff.]" );
  BOOST_CHECK_EQUAL( eqn_text( std::nullopt, {} ), "[Det. Eff.]" );

  BOOST_CHECK_EQUAL( eqn_text( shield(92,7.2), { shield(92,12.5) } ),
                     "(1 - exp(-7.2*μ_92))/(7.2*μ_92) * [exp(-12.5*μ_92)] * [Det. Eff.]" );
  BOOST_CHECK_EQUAL( eqn_text( shield(92,7.2), {} ), "(1 - exp(-7.2*μ_92))/(7.2*μ_92) * [Det. Eff.]" );
}//BOOST_AUTO_TEST_CASE( physical_model_eqn_text_separators )


// First multi-curve regression test (2026-07 review, M8e): the simulated "easy" two-disk case
//  (1 mm DU front disk, 3 mm 93.3% HEU back disk, both behind 1 g/cm2 Fe; see
//  test_data/multicurve/README.md) fit with the shipped "Multi-enrich U - back higher" preset from DEFAULT seeds
//  must reach the truth basin - this is the M1 seed-attribution fix working end-to-end (before it,
//  this exact fit crawled a false valley into a solver-budget hard failure).
//  NOTE: a full two-curve solve - takes a few tens of seconds in Release, several minutes in Debug.
BOOST_AUTO_TEST_CASE( two_disk_default_seeding_reaches_truth )
{
  set_data_dir();

  const RelActCalcAuto::Options options = load_u_inside_u_options();
  BOOST_REQUIRE_EQUAL( options.rel_eff_curves.size(), size_t(2) );

  const shared_ptr<const SpecUtils::Measurement> foreground = load_meas( "easy_two_disk_fore.n42" );
  const shared_ptr<const SpecUtils::Measurement> background = load_meas( "easy_background_long.n42" );
  const shared_ptr<DetectorPeakResponse> drf = load_detective_x();

  RelActCalcAuto::RelActAutoSolution sol;
  BOOST_REQUIRE_NO_THROW( sol = RelActCalcAuto::solve( options, foreground, background, drf, {},
                                    PeakFitUtils::coarse_det_type( foreground, nullptr ), nullptr ) );

  // Report the status and the warnings behind it: a solve downgraded to `UsableWithWarnings`
  //  carries no error message, so the bare message left this failure undiagnosable.
  string status_detail = "status=" + std::to_string(static_cast<int>(sol.m_status))
                         + " msg='" + sol.m_error_message + "'";
  for( const string &warning : sol.m_warnings )
    status_detail += "\n    warning: " + warning;

  BOOST_REQUIRE_MESSAGE( sol.m_status == RelActCalcAuto::RelActAutoSolution::Status::Success,
                         "Solve failed: " << status_detail );

  check_fitted_areal_density_user_bounds(options,sol);

  // A curve's `shields_from_other_curves` are the outer curves' own shieldings - the same fit
  //  parameters - so they must report the same areal densities and uncertainties.
  using ShieldInfo = RelActCalcAuto::RelActAutoSolution::PhysicalModelFitInfo::ShieldInfo;
  size_t num_inherited_checked = 0;
  for( size_t curve = 0; curve < options.rel_eff_curves.size(); ++curve )
  {
    vector<const ShieldInfo *> expected;
    for( const size_t outer : options.rel_eff_curves[curve].shielded_by_other_phys_model_curve_shieldings )
    {
      BOOST_REQUIRE( (outer < sol.m_phys_model_results.size()) && sol.m_phys_model_results[outer].has_value() );
      const RelActCalcAuto::RelActAutoSolution::PhysicalModelFitInfo &outer_fit = *sol.m_phys_model_results[outer];
      if( outer_fit.self_atten.has_value() )
        expected.push_back( &(*outer_fit.self_atten) );
      for( const ShieldInfo &shield : outer_fit.ext_shields )
        expected.push_back( &shield );
    }//for( loop over outer curves )

    const vector<ShieldInfo> &inherited = sol.m_phys_model_results[curve]->shields_from_other_curves;
    BOOST_REQUIRE_EQUAL( inherited.size(), expected.size() );
    for( size_t i = 0; i < inherited.size(); ++i, ++num_inherited_checked )
    {
      BOOST_CHECK_EQUAL( inherited[i].areal_density, expected[i]->areal_density );
      BOOST_CHECK_MESSAGE( inherited[i].areal_density_uncert == expected[i]->areal_density_uncert,
                           "curve " << curve << " inherited shield " << i << " areal density uncertainty "
                           << inherited[i].areal_density_uncert.value_or(-1.0) << " vs the owning curve's "
                           << expected[i]->areal_density_uncert.value_or(-1.0) );
    }
  }//for( loop over curves )
  BOOST_CHECK( num_inherited_checked > 0 );

  const double chi2_dof = (sol.m_dof_data > 0) ? sol.m_chi2_data/static_cast<double>(sol.m_dof_data) : -1.0;
  BOOST_CHECK_MESSAGE( (chi2_dof > 0.0) && (chi2_dof < 2.0),
                       "chi2/dof = " << chi2_dof << " (truth basin is ~0.76)" );

  const SandiaDecay::SandiaDecayDataBase * const db = DecayDataBaseServer::database();
  const SandiaDecay::Nuclide * const u235 = db->nuclide( "U235" );

  // The curve with `shielded_by_other_phys_model_curve_shieldings` is the inner (back, HEU) disk.
  for( size_t curve_index = 0; curve_index < options.rel_eff_curves.size(); ++curve_index )
  {
    const bool is_inner = !options.rel_eff_curves[curve_index]
                              .shielded_by_other_phys_model_curve_shieldings.empty();
    const double truth_enrich = is_inner ? 0.933 : 0.002;

    pair<double,optional<double>> enrich;
    BOOST_REQUIRE_NO_THROW( enrich = sol.mass_enrichment_fraction( u235, curve_index ) );
    BOOST_REQUIRE( enrich.second.has_value() );

    // Within the larger of 3 sigma or an absolute floor (Ceres is threaded, so exact values vary
    //  slightly run to run; the truth-basin values are 93.8 +- 3.4 and 0.13 +- 0.04 wt%).
    //  (std::max) parenthesized: this is a "light" boost-test TU (no boost/asio in its include
    //  chain), so <windows.h>'s max macro is live on MSVC - see CLAUDE.md.
    const double tolerance = (std::max)( 3.0*(*enrich.second), (is_inner ? 0.03 : 0.0015) );
    BOOST_CHECK_MESSAGE( std::fabs(enrich.first - truth_enrich) < tolerance,
                         "curve " << curve_index << (is_inner ? " (inner)" : " (outer)")
                         << " enrichment " << enrich.first << " +- " << *enrich.second
                         << " vs truth " << truth_enrich );
  }//for( each curve )

  // The separation diagnostics must be populated for a successful two-curve fit.
  BOOST_CHECK( sol.m_curve_separation_status
               != RelActCalcAuto::RelActAutoSolution::CurveSeparationStatus::NotApplicable );
  BOOST_CHECK( !sol.m_cross_curve_correlations.empty() );
  BOOST_CHECK( sol.m_cross_curve_max_corr.has_value() );
  BOOST_CHECK_EQUAL( sol.m_evidence_purity.size(), size_t(2) );
  BOOST_CHECK( !sol.m_enrichment_diff_z.empty() );

  // The per-source model counts (weight denominators of the attributed shares) are filled alongside,
  //  and the cross-curve count-attribution fractions sum to 1 per shared source.
  BOOST_CHECK_EQUAL( sol.m_source_model_counts.size(), size_t(2) );
  const vector<RelActCalcAuto::RelActAutoSolution::SourceCountAttribution> attribs
                                                                = sol.source_count_attributions();
  BOOST_CHECK( !attribs.empty() );
  for( const RelActCalcAuto::RelActAutoSolution::SourceCountAttribution &attrib : attribs )
  {
    BOOST_CHECK( attrib.total_counts > 0.0 );
    double frac_sum = 0.0;
    for( const pair<size_t,double> &curve_frac : attrib.curve_fractions )
      frac_sum += curve_frac.second;
    BOOST_CHECK_MESSAGE( std::fabs(frac_sum - 1.0) < 1.0E-9,
                         RelActCalcAuto::to_name(attrib.source) << " fractions sum to " << frac_sum );
  }

  // Retired jargon must not reach any user-facing separation text.
  const string verdict = sol.curve_separation_verdict( false );
  BOOST_CHECK_MESSAGE( (verdict.find("purity") == string::npos)
                        && (verdict.find("blended") == string::npos),
                       "verdict: " << verdict );
  for( const string &warning : sol.m_warnings )
    BOOST_CHECK_MESSAGE( (warning.find("purity") == string::npos)
                          && (warning.find("blended") == string::npos),
                         "warning: " << warning );

  // The two enrichments differ hugely, so the detection statistic must see it (review: z ~ 28).
  double max_z = 0.0;
  for( const RelActCalcAuto::RelActAutoSolution::EnrichmentDiffZ &diff : sol.m_enrichment_diff_z )
    max_z = (std::max)( max_z, diff.z );
  BOOST_CHECK_MESSAGE( max_z > 5.0, "max enrichment-difference z = " << max_z );

  // The automatic merged single-curve comparison ran, and clearly prefers two curves.
  BOOST_REQUIRE( sol.m_merged_single_curve_comparison.has_value() );
  if( sol.m_merged_single_curve_comparison->valid )
  {
    BOOST_CHECK_MESSAGE( sol.m_merged_single_curve_comparison->delta_chi2
                           > 10.0*sol.m_merged_single_curve_comparison->extra_dof_of_multi,
                         "delta chi2 = " << sol.m_merged_single_curve_comparison->delta_chi2
                         << " for " << sol.m_merged_single_curve_comparison->extra_dof_of_multi
                         << " extra DOF" );
  }

}//BOOST_AUTO_TEST_CASE( two_disk_default_seeding_reaches_truth )


// CONV-00/05/10: a source-record permutation is the same frozen mathematical problem, while a
// +1 measurement-channel translation of every ROI is intentionally a different frozen objective.
// Use the compact live two-disk configuration so the ordinary five-solve sample plus the
// translated-objective rebuild are CI practical.  Setting
// INTERSPEC_REL_ACT_AUTO_EXHAUSTIVE_VALIDATION to a nonzero value runs the literal acceptance
// matrix: five repeats of every 2x2 within-curve semantic permutation (20 equivalent solves).
BOOST_AUTO_TEST_CASE( two_disk_source_order_and_one_channel_roi_semantics )
{
  set_data_dir();
  const shared_ptr<const SpecUtils::Measurement> foreground
                                             = load_meas("easy_two_disk_fore.n42");
  const shared_ptr<const SpecUtils::Measurement> background
                                             = load_meas("easy_background_long.n42");
  const shared_ptr<DetectorPeakResponse> drf = load_detective_x();
  const PeakFitUtils::CoarseResolutionType det_type
                                  = PeakFitUtils::coarse_det_type(foreground,nullptr);

  const RelActCalcAuto::Options baseline_options = compact_two_disk_options();
  BOOST_REQUIRE_EQUAL( baseline_options.rel_eff_curves.size(),2u );
  // Curve order and the index-valued shielding graph intentionally remain untouched.
  vector<RelActCalcAuto::Options> permutations(4,baseline_options);
  reverse(permutations[1].rel_eff_curves[0].nuclides.begin(),
          permutations[1].rel_eff_curves[0].nuclides.end());
  reverse(permutations[2].rel_eff_curves[1].nuclides.begin(),
          permutations[2].rel_eff_curves[1].nuclides.end());
  for( RelActCalcAuto::RelEffCurveInput &curve : permutations[3].rel_eff_curves )
    reverse(curve.nuclides.begin(),curve.nuclides.end());

  const char * const exhaustive_env
      = std::getenv("INTERSPEC_REL_ACT_AUTO_EXHAUSTIVE_VALIDATION");
  const bool exhaustive = exhaustive_env && exhaustive_env[0]
                       && (string(exhaustive_env) != "0");
  const size_t repeats_per_permutation = exhaustive ? size_t(5) : size_t(1);
  vector<RelActCalcAuto::Options> semantic_options;
  semantic_options.reserve(repeats_per_permutation*permutations.size() + (exhaustive ? 0u : 1u));
  for( size_t repeat = 0; repeat < repeats_per_permutation; ++repeat )
    semantic_options.insert(semantic_options.end(),permutations.begin(),permutations.end());
  if( !exhaustive )
    semantic_options.push_back(baseline_options); //ordinary CI: a fifth canonical repeat
  BOOST_TEST_MESSAGE( "Running " << semantic_options.size()
                      << " semantic-permutation solves (exhaustive=" << exhaustive << ")" );
  const RelActCalcAuto::Options translated_options
             = translate_rois_one_measurement_channel(baseline_options,foreground);

  vector<RelActCalcAuto::RelActAutoSolution> semantic_solutions(semantic_options.size());
  for( size_t run = 0; run < semantic_options.size(); ++run )
  {
    BOOST_REQUIRE_NO_THROW( semantic_solutions[run] = RelActCalcAuto::solve(
        semantic_options[run],foreground,background,drf,{},det_type,nullptr) );
    BOOST_REQUIRE_MESSAGE(
        RelActCalcAuto::RelActAutoSolution::is_usable_status(semantic_solutions[run].m_status),
        "Within-curve source permutation run " << run
          << " failed: " << semantic_solutions[run].m_error_message );
  }
  const RelActCalcAuto::RelActAutoSolution &baseline = semantic_solutions.front();
  RelActCalcAuto::RelActAutoSolution translated;
  BOOST_REQUIRE_NO_THROW( translated = RelActCalcAuto::solve(
      translated_options,foreground,background,drf,{},det_type,nullptr) );
  BOOST_REQUIRE_MESSAGE( RelActCalcAuto::RelActAutoSolution::is_usable_status(translated.m_status),
                         "One-channel ROI solve failed: " << translated.m_error_message );

  BOOST_REQUIRE_NE( baseline.m_frozen_gamma_membership_hash,UINT64_C(0) );
  BOOST_REQUIRE_NE( baseline.m_frozen_layout_hash,UINT64_C(0) );
  const double full_scale = (std::max)(1.0,std::fabs(baseline.m_chi2));
  const double data_scale = (std::max)(1.0,std::fabs(baseline.m_chi2_data));
  for( size_t run = 1; run < semantic_solutions.size(); ++run )
  {
    const RelActCalcAuto::RelActAutoSolution &permuted = semantic_solutions[run];
    BOOST_CHECK_EQUAL( baseline.m_frozen_gamma_membership_hash,
                       permuted.m_frozen_gamma_membership_hash );
    BOOST_CHECK_EQUAL( baseline.m_frozen_layout_hash,permuted.m_frozen_layout_hash );
    BOOST_CHECK_SMALL( baseline.m_chi2-permuted.m_chi2,1.0e-8*full_scale );
    BOOST_CHECK_SMALL( baseline.m_chi2_data-permuted.m_chi2_data,1.0e-8*data_scale );
  }

  // Native channel windows are part of the gamma hash, and the residual/parameter layout hash
  // additionally records those frozen ROI policies.  The translated case must therefore differ;
  // its chi-square is finite but is not compared numerically with the baseline's changed objective.
  BOOST_CHECK_NE( baseline.m_frozen_gamma_membership_hash,
                  translated.m_frozen_gamma_membership_hash );
  BOOST_CHECK_NE( baseline.m_frozen_layout_hash,translated.m_frozen_layout_hash );
  BOOST_CHECK( std::isfinite(translated.m_chi2) && (translated.m_chi2 >= 0.0) );
  BOOST_CHECK( std::isfinite(translated.m_chi2_data) && (translated.m_chi2_data >= 0.0) );

  const SandiaDecay::Nuclide * const u235
                                  = DecayDataBaseServer::database()->nuclide("U235");
  const SandiaDecay::Nuclide * const u238
                                  = DecayDataBaseServer::database()->nuclide("U238");
  BOOST_REQUIRE( u235 && u238 );
  for( size_t run = 0; run < semantic_solutions.size(); ++run )
  {
    const RelActCalcAuto::RelActAutoSolution &permuted = semantic_solutions[run];
    for( size_t curve = 0; curve < baseline_options.rel_eff_curves.size(); ++curve )
    {
      BOOST_REQUIRE_EQUAL( permuted.m_rel_activities[curve].size(),
                           semantic_options[run].rel_eff_curves[curve].nuclides.size() );
      for( size_t row = 0; row < permuted.m_rel_activities[curve].size(); ++row )
        BOOST_CHECK( permuted.m_rel_activities[curve][row].source
                     == semantic_options[run].rel_eff_curves[curve].nuclides[row].source );

      for( const SandiaDecay::Nuclide * const nuclide : {u235,u238} )
      {
        const double nominal = baseline.mass_enrichment_fraction(nuclide,curve).first;
        const double fraction = permuted.mass_enrichment_fraction(nuclide,curve).first;
        BOOST_CHECK_SMALL( nominal-fraction,1.0e-7 );
      }
    }
  }

  for( size_t curve = 0; curve < baseline_options.rel_eff_curves.size(); ++curve )
  {
    for( const SandiaDecay::Nuclide * const nuclide : {u235,u238} )
    {
      const double shifted = translated.mass_enrichment_fraction(nuclide,curve).first;
      BOOST_CHECK( std::isfinite(shifted) && (shifted >= 0.0) && (shifted <= 1.0) );
    }
    const double shifted_sum = translated.mass_enrichment_fraction(u235,curve).first
                             + translated.mass_enrichment_fraction(u238,curve).first;
    BOOST_CHECK_SMALL( shifted_sum-1.0,1.0e-8 );
  }

  // The inner curve is the one shielded by the outer disk.  Its enrichment is poorly determined by this
  //  compact configuration (truth 0.933; solves have given 0.19 unshifted and 0.999, 0.749, 0.482 shifted,
  //  at chi2/dof ~50), so both solves are checked only for the physical ordering: a high-enrichment inner
  //  disk behind a low-enrichment outer one (truth 0.002).
  const RelActCalcAuto::RelActAutoSolution * const solutions[] = { &baseline, &translated };
  for( const RelActCalcAuto::RelActAutoSolution *sol : solutions )
  {
    const char * const which = (sol == &baseline) ? "Baseline" : "Translated";
    double inner_u235 = -1.0, outer_u235 = -1.0;
    for( size_t curve = 0; curve < baseline_options.rel_eff_curves.size(); ++curve )
    {
      const bool inner = !baseline_options.rel_eff_curves[curve]
                            .shielded_by_other_phys_model_curve_shieldings.empty();
      (inner ? inner_u235 : outer_u235) = sol->mass_enrichment_fraction(u235,curve).first;
    }
    BOOST_REQUIRE( (inner_u235 >= 0.0) && (outer_u235 >= 0.0) );
    BOOST_CHECK_MESSAGE( inner_u235 > outer_u235, which << " inner U-235 fraction=" << inner_u235
                         << " is not above the outer's " << outer_u235 );
    BOOST_CHECK_MESSAGE( outer_u235 < 0.10, which << " outer U-235 fraction=" << outer_u235 );
  }
}


// Mixed physical + non-physical multi-curve config with an areal-density prior enabled: developer
//  builds used to spuriously abort on the eval residual-count assert, which omitted
//  m_phys_model_param_priors (2026-07 review, M6/A29).  In addition to reaching eval, require a
//  usable independently scored result whose emitted curve forms/results match the mixed input.
BOOST_AUTO_TEST_CASE( mixed_physical_and_empirical_curves_with_ad_prior )
{
  set_data_dir();

  RelActCalcAuto::Options options = load_u_inside_u_options();
  BOOST_REQUIRE_EQUAL( options.rel_eff_curves.size(), size_t(2) );
  options.auto_profile_weak_mass_fractions = false;

  // Keep only a few ROIs so the solve is quick - this test only needs eval to run.
  if( options.rois.size() > 4 )
    options.rois.resize( 4 );

  // Find the inner (shielded) curve; it stays physical and gets the AD-bias prior; the OTHER curve
  //  becomes the non-physical LAST curve the assert needed to count priors for.
  size_t inner_index = 0;
  for( size_t i = 0; i < options.rel_eff_curves.size(); ++i )
  {
    if( !options.rel_eff_curves[i].shielded_by_other_phys_model_curve_shieldings.empty() )
      inner_index = i;
  }
  const size_t outer_index = (inner_index == 0) ? size_t(1) : size_t(0);

  // Order the curves so the non-physical one is LAST (the assert only fired on the last curve).
  if( outer_index < inner_index )
    std::swap( options.rel_eff_curves[0], options.rel_eff_curves[1] );
  RelActCalcAuto::RelEffCurveInput &phys_curve = options.rel_eff_curves[0];
  RelActCalcAuto::RelEffCurveInput &empirical_curve = options.rel_eff_curves[1];

  phys_curve.shielded_by_other_phys_model_curve_shieldings.clear();
  if( phys_curve.phys_model_self_atten )
  {
    auto self_atten = make_shared<RelActCalc::PhysicalModelShieldInput>( *phys_curve.phys_model_self_atten );
    self_atten->ad_bias.use = true;  //enables the m_phys_model_param_priors residual row(s)
    phys_curve.phys_model_self_atten = self_atten;
  }

  empirical_curve.rel_eff_eqn_type = RelActCalc::RelEffEqnForm::LnX;
  empirical_curve.rel_eff_eqn_order = 2;
  empirical_curve.phys_model_self_atten.reset();
  empirical_curve.phys_model_external_atten.clear();
  empirical_curve.shielded_by_other_phys_model_curve_shieldings.clear();
  empirical_curve.mass_fraction_constraints.clear();
  empirical_curve.act_ratio_constraints.clear();

  options.same_corr_fcn_for_all_rel_eff_curves = false;
  options.same_external_shielding_for_all_rel_eff_curves = false;

  const shared_ptr<const SpecUtils::Measurement> foreground = load_meas( "easy_two_disk_fore.n42" );
  const shared_ptr<const SpecUtils::Measurement> background = load_meas( "easy_background_long.n42" );
  const shared_ptr<DetectorPeakResponse> drf = load_detective_x();

  RelActCalcAuto::RelActAutoSolution sol;
  BOOST_REQUIRE_NO_THROW( sol = RelActCalcAuto::solve( options, foreground, background, drf, {},
                                    PeakFitUtils::coarse_det_type( foreground, nullptr ), nullptr ) );

  BOOST_REQUIRE_MESSAGE( RelActCalcAuto::RelActAutoSolution::is_usable_status(sol.m_status),
                         "Mixed physical/empirical solve failed: " << sol.m_error_message );
  BOOST_REQUIRE_NE( sol.m_frozen_gamma_membership_hash,UINT64_C(0) );
  BOOST_REQUIRE_NE( sol.m_frozen_layout_hash,UINT64_C(0) );
  BOOST_CHECK( std::isfinite(sol.m_chi2) && (sol.m_chi2 >= 0.0) );
  BOOST_CHECK( std::isfinite(sol.m_chi2_data) && (sol.m_chi2_data >= 0.0) );

  BOOST_REQUIRE_EQUAL( sol.m_rel_eff_forms.size(),2u );
  BOOST_CHECK( sol.m_rel_eff_forms[0] == RelActCalc::RelEffEqnForm::FramPhysicalModel );
  BOOST_CHECK( sol.m_rel_eff_forms[1] == RelActCalc::RelEffEqnForm::LnX );
  BOOST_REQUIRE_EQUAL( sol.m_phys_model_results.size(),2u );
  BOOST_CHECK( sol.m_phys_model_results[0].has_value() );
  BOOST_CHECK( !sol.m_phys_model_results[1].has_value() );
  BOOST_REQUIRE_EQUAL( sol.m_rel_eff_coefficients.size(),2u );
  BOOST_REQUIRE( !sol.m_rel_eff_coefficients[1].empty() );
  for( const double coefficient : sol.m_rel_eff_coefficients[1] )
    BOOST_CHECK( std::isfinite(coefficient) );
}//BOOST_AUTO_TEST_CASE( mixed_physical_and_empirical_curves_with_ad_prior )


// ---------------------------------------------------------------------------------------------
// Synthetic-solution tests of the curve-separation classification (no fits needed): populate the
//  metric members directly, run finalize_curve_separation_status(), and assert on the status /
//  detection basis / wording.  The baseline numbers replicate a real enriched-U-inside-lower-
//  enriched-U measurement (2026-08): both enrichment-difference z's ~2 (marginal), merged
//  single-curve comparison delta-chi2 = 15.17 for 2 extra DOF at chi2/dof = 571/383, inner-curve
//  U235 fully absorbed by the outer shell (attributed share 0.011) but inner U238 partially
//  resolved (share 0.46).
// ---------------------------------------------------------------------------------------------
namespace
{
  using RelActCalcAuto::RelActAutoSolution;

  RelActAutoSolution make_u_inside_u_like_solution()
  {
    set_data_dir();
    const SandiaDecay::SandiaDecayDataBase * const db = DecayDataBaseServer::database();
    const SandiaDecay::Nuclide * const u235 = db->nuclide( "U235" );
    const SandiaDecay::Nuclide * const u238 = db->nuclide( "U238" );
    BOOST_REQUIRE( u235 && u238 );

    RelActAutoSolution sol;
    sol.m_options.rel_eff_curves.resize( 2 );
    sol.m_options.rel_eff_curves[0].name = "Inner";
    sol.m_options.rel_eff_curves[1].name = "Outer";

    sol.m_chi2_data = 571.0;
    sol.m_dof_data = 383;
    sol.m_r2 = 0.999;
    sol.m_num_rank_deficient_dirs = 0;
    sol.m_jacobian_condition_number = 148.0;

    // Inner U235 is fully absorbed by the outer shell (expected physics); inner U238 is anchored.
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

    RelActAutoSolution::CrossCurveCorrelation corr;
    corr.curve_a = 0;
    corr.curve_b = 1;
    corr.param_a = corr.param_b = "Act(U235)";
    corr.correlation = 0.5;
    sol.m_cross_curve_correlations.push_back( corr );
    sol.m_cross_curve_max_corr = corr;

    RelActAutoSolution::EnrichmentDiffZ u235_diff;
    u235_diff.curve_a = 0;
    u235_diff.curve_b = 1;
    u235_diff.nuclide = RelActCalcAuto::SrcVariant( u235 );
    u235_diff.enrichment_a = 0.775;
    u235_diff.sigma_a = 0.18;
    u235_diff.enrichment_b = 0.00896;
    u235_diff.sigma_b = 0.33;
    u235_diff.z = std::fabs( u235_diff.enrichment_a - u235_diff.enrichment_b )
                  / std::sqrt( u235_diff.sigma_a*u235_diff.sigma_a + u235_diff.sigma_b*u235_diff.sigma_b );
    u235_diff.reliable = true;

    RelActAutoSolution::EnrichmentDiffZ u238_diff = u235_diff;
    u238_diff.nuclide = RelActCalcAuto::SrcVariant( u238 );
    u238_diff.enrichment_a = 0.217;
    u238_diff.enrichment_b = 0.991;
    u238_diff.z = std::fabs( u238_diff.enrichment_a - u238_diff.enrichment_b )
                  / std::sqrt( u238_diff.sigma_a*u238_diff.sigma_a + u238_diff.sigma_b*u238_diff.sigma_b );

    sol.m_enrichment_diff_z.push_back( u235_diff );
    sol.m_enrichment_diff_z.push_back( u238_diff );

    RelActAutoSolution::MergedCurveComparison merged;
    merged.valid = true;
    merged.multi_chi2_data = 571.0;
    merged.multi_dof_data = 383;
    merged.merged_chi2_data = 571.0 + 15.17;
    merged.merged_dof_data = 385;
    merged.delta_chi2 = 15.17;
    merged.extra_dof_of_multi = 2;
    sol.m_merged_single_curve_comparison = merged;

    return sol;
  }//make_u_inside_u_like_solution()

  bool contains( const string &haystack, const string &needle )
  {
    return (haystack.find(needle) != string::npos);
  }
}//namespace


// The motivating real-world case: two marginal z's (~2) plus a decisive single-curve rejection
//  (delta-chi2 = 15.17 >> the 3-sigma-scaled bar of ~11.9) must count as detected-distinct via the
//  corroborated tier, and the expected-physics blocked inner U235 must NOT drive the headline to
//  "Poorly separated" - it becomes a per-nuclide caveat.
BOOST_AUTO_TEST_CASE( marginal_z_corroborated_by_merged_rejection_is_detected )
{
  RelActAutoSolution sol = make_u_inside_u_like_solution();
  sol.finalize_curve_separation_status();

  BOOST_CHECK( sol.curves_distinct_basis()
               == RelActAutoSolution::CurveDistinctBasis::ZCorroboratedByMerged );
  BOOST_CHECK( sol.curves_detected_distinct() );
  BOOST_CHECK( sol.m_curve_separation_status
               == RelActAutoSolution::CurveSeparationStatus::WellSeparated );
  // The headline has to say a detection WAS made.  It used to be a bare "Separated", which the
  //  no-detection branch of this same status also produced - see D6 in the 2026-09 review.
  BOOST_CHECK_EQUAL( string(sol.curve_separation_display()),
                     string("Distinct curves - per-curve values usable") );

  BOOST_REQUIRE( sol.m_merged_single_curve_comparison.has_value() );
  BOOST_CHECK( !sol.m_merged_single_curve_comparison->single_curve_adequate );

  const string verdict = sol.curve_separation_verdict( false );
  BOOST_CHECK_MESSAGE( contains( verdict, "genuinely different" ), "verdict: " << verdict );
  // The blocked inner U235 gets the per-nuclide caveat, with the count attribution...
  BOOST_CHECK_MESSAGE( contains( verdict, "peaks of its own" ), "verdict: " << verdict );
  BOOST_CHECK_MESSAGE( contains( verdict, "'Inner'" ), "verdict: " << verdict );
  // ...and the retired jargon stays retired.
  BOOST_CHECK_MESSAGE( !contains( verdict, "purity" ), "verdict: " << verdict );
  BOOST_CHECK_MESSAGE( !contains( verdict, "blended" ), "verdict: " << verdict );
  BOOST_CHECK_MESSAGE( !contains( verdict, "NOT well separated" ), "verdict: " << verdict );

  for( const string &warning : sol.m_warnings )
  {
    BOOST_CHECK_MESSAGE( !contains( warning, "purity" ) && !contains( warning, "blended" ),
                         "warning: " << warning );
  }
}//BOOST_AUTO_TEST_CASE( marginal_z_corroborated_by_merged_rejection_is_detected )


// S1 guard (2026-07 validation): an inflated z = 4.85 on genuinely identical stacked disks, with
//  the merged fit doing about as well (delta-chi2 = 5.5 for 2 DOF), must stay vetoed - removing the
//  old have-reliable-z early-out must not resurrect it through the new tiers.
BOOST_AUTO_TEST_CASE( s1_inflated_z_still_vetoed_by_adequate_merged_fit )
{
  RelActAutoSolution sol = make_u_inside_u_like_solution();
  sol.m_chi2_data = 100.0;
  sol.m_dof_data = 100;
  sol.m_enrichment_diff_z.resize( 1 );
  sol.m_enrichment_diff_z[0].z = 4.85;
  sol.m_merged_single_curve_comparison->delta_chi2 = 5.5;
  // Everything blended, as in the S1 collapse minimum.
  for( auto &curve_shares : sol.m_evidence_purity )
    for( auto &src_share : curve_shares )
      src_share.second = 0.016;

  sol.finalize_curve_separation_status();

  BOOST_CHECK( sol.curves_distinct_basis() == RelActAutoSolution::CurveDistinctBasis::None );
  BOOST_CHECK( !sol.curves_detected_distinct() );
  BOOST_CHECK( sol.z_detection_vetoed_by_merged() );
  BOOST_CHECK( sol.m_curve_separation_status
               == RelActAutoSolution::CurveSeparationStatus::Degenerate );

  // The z table row must carry the veto annotation (headline-vs-evidence consistency, S8).
  const string annotation = sol.z_row_annotation( sol.m_enrichment_diff_z[0] );
  BOOST_CHECK_MESSAGE( contains( annotation, "not treated as a detection" ),
                       "annotation: " << annotation );
}//BOOST_AUTO_TEST_CASE( s1_inflated_z_still_vetoed_by_adequate_merged_fit )


// A marginal z with the merged fit adequate (delta-chi2 within the 3-sigma-scaled bar) is NOT a
//  detection; same just below the bar.
BOOST_AUTO_TEST_CASE( marginal_z_without_merged_rejection_is_not_detected )
{
  {
    RelActAutoSolution sol = make_u_inside_u_like_solution();
    sol.m_chi2_data = 100.0;
    sol.m_dof_data = 100;
    sol.m_merged_single_curve_comparison->delta_chi2 = 7.0;  //bar is 2 + 3*sqrt(4) = 8
    sol.finalize_curve_separation_status();
    BOOST_CHECK( sol.curves_distinct_basis() == RelActAutoSolution::CurveDistinctBasis::None );
    BOOST_CHECK( sol.m_merged_single_curve_comparison->single_curve_adequate );
  }

  {
    // Boundary: just below the bar still fails.
    RelActAutoSolution sol = make_u_inside_u_like_solution();
    sol.m_chi2_data = 100.0;
    sol.m_dof_data = 100;
    sol.m_merged_single_curve_comparison->delta_chi2 = 7.99;
    sol.finalize_curve_separation_status();
    BOOST_CHECK( sol.curves_distinct_basis() == RelActAutoSolution::CurveDistinctBasis::None );
  }
}//BOOST_AUTO_TEST_CASE( marginal_z_without_merged_rejection_is_not_detected )


// The pre-existing fallback: no reliable z at all, delta-chi2 above the 5-sigma-scaled bar
//  (2 + 5*sqrt(4) = 12 at chi2/dof <= 1) detects as MergedOnly.
BOOST_AUTO_TEST_CASE( merged_only_detection_without_z_table )
{
  RelActAutoSolution sol = make_u_inside_u_like_solution();
  sol.m_chi2_data = 100.0;
  sol.m_dof_data = 100;
  sol.m_enrichment_diff_z.clear();
  sol.m_merged_single_curve_comparison->delta_chi2 = 13.0;
  sol.finalize_curve_separation_status();

  BOOST_CHECK( sol.curves_distinct_basis() == RelActAutoSolution::CurveDistinctBasis::MergedOnly );
  BOOST_CHECK( sol.curves_detected_distinct() );
}//BOOST_AUTO_TEST_CASE( merged_only_detection_without_z_table )


// Part 2 (soften D10): a tied fit that could not reach the merged fit's chi2 no longer hard-vetoes.
//  Its delta-chi2 is untrustworthy (valid==false, set together with inconsistent_with_merged), so the
//  Tier-0 tied block stays skipped - but a detection may still stand on the INDEPENDENT merged
//  comparison.  The solution is still downgraded to PoorlySeparated.  With no independent merged
//  support it must return to None (the previous hard-veto behaviour, now reached by evidence).
BOOST_AUTO_TEST_CASE( inconsistent_tie_recovers_on_independent_merged )
{
  RelActAutoSolution sol = make_u_inside_u_like_solution();
  sol.m_chi2_data = 100.0;                              // model_error_scale == 1
  sol.m_dof_data = 100;
  for( RelActAutoSolution::EnrichmentDiffZ &d : sol.m_enrichment_diff_z )
    d.z = 1.0;                                          // below every z bar => isolate the merged basis

  RelActAutoSolution::TiedEnrichmentComparison tied;
  tied.valid = false;                                   // set together with inconsistent_with_merged
  tied.inconsistent_with_merged = true;
  tied.delta_chi2 = 82.0;                               // untrustworthy - must NOT be used
  tied.extra_dof_of_free = 2;
  sol.m_tied_enrichment_comparison = tied;

  sol.m_merged_single_curve_comparison->delta_chi2 = 20.0;  // clears 5-sigma bar (2 + 5*sqrt(4) = 12)
  sol.finalize_curve_separation_status();

  BOOST_CHECK( sol.curves_distinct_basis() == RelActAutoSolution::CurveDistinctBasis::MergedOnly );
  BOOST_CHECK( sol.curves_detected_distinct() );
  BOOST_CHECK( sol.curves_distinct_basis() != RelActAutoSolution::CurveDistinctBasis::TiedEnrichment );
  // The inconsistent tie keeps the status PoorlySeparated (finalize downgrade preserved).
  BOOST_CHECK( sol.m_curve_separation_status
               == RelActAutoSolution::CurveSeparationStatus::PoorlySeparated );
  BOOST_CHECK( sol.distinct_basis_none_reason().empty() );  // detected => no reason

  // Negative control: no independent merged support -> back to None (the old veto's result), with a
  //  reason naming the tied inconsistency.
  sol.m_merged_single_curve_comparison->delta_chi2 = -79.0;
  sol.finalize_curve_separation_status();
  BOOST_CHECK( sol.curves_distinct_basis() == RelActAutoSolution::CurveDistinctBasis::None );
  BOOST_CHECK( !sol.curves_detected_distinct() );
  BOOST_CHECK_MESSAGE( contains( sol.distinct_basis_none_reason(), "tied" ),
                       "reason: " << sol.distinct_basis_none_reason() );
}//BOOST_AUTO_TEST_CASE( inconsistent_tie_recovers_on_independent_merged )


// Part 2 (overfit guard): a self-atten areal density railed near the physical ceiling is the fit
//  soaking up a free composition DOF (an Outer U232 with nothing to explain drives the Inner shield to
//  376 of 500 g/cm2 on a single natural-U disk), not a real second curve.  It must suppress an
//  otherwise-firing detection, regardless of tier.  Genuine two-curve detections keep AD <= ~10 g/cm2.
BOOST_AUTO_TEST_CASE( railed_self_atten_ad_suppresses_detection )
{
  using PMFI = RelActAutoSolution::PhysicalModelFitInfo;

  RelActAutoSolution sol = make_u_inside_u_like_solution();
  sol.m_chi2_data = 100.0;
  sol.m_dof_data = 100;

  RelActAutoSolution::TiedEnrichmentComparison tied;   // a VALID tie that would detect
  tied.valid = true;
  tied.inconsistent_with_merged = false;               // Problem-1 path untouched
  tied.delta_chi2 = 82.0;                              // >> 3-sigma bar of 8
  tied.extra_dof_of_free = 2;
  sol.m_tied_enrichment_comparison = tied;
  BOOST_CHECK( sol.curves_distinct_basis()
               == RelActAutoSolution::CurveDistinctBasis::TiedEnrichment );  // baseline detects

  sol.m_phys_model_results.assign( 2, std::optional<PMFI>{} );
  PMFI inner;
  PMFI::ShieldInfo sa;
  sa.areal_density_was_fit = true;
  sa.areal_density = 376.0 * PhysicalUnits::g_per_cm2;  // ceiling is 500 g/cm2
  inner.self_atten = sa;
  sol.m_phys_model_results[0] = inner;

  BOOST_CHECK(  sol.self_atten_ad_railed( 0 ) );
  BOOST_CHECK( !sol.self_atten_ad_railed( 1 ) );        // empty optional
  BOOST_CHECK(  sol.detection_rests_on_railed_self_atten() );
  BOOST_CHECK( sol.curves_distinct_basis() == RelActAutoSolution::CurveDistinctBasis::None );
  BOOST_CHECK( !sol.curves_detected_distinct() );
  BOOST_CHECK_MESSAGE( contains( sol.distinct_basis_none_reason(), "railed" ),
                       "reason: " << sol.distinct_basis_none_reason() );

  // Boundary: a genuine thin absorber (<= 10.2 g/cm2) is NOT railed and the detection stands.
  sol.m_phys_model_results[0]->self_atten->areal_density = 10.2 * PhysicalUnits::g_per_cm2;
  BOOST_CHECK( !sol.self_atten_ad_railed( 0 ) );
  BOOST_CHECK( sol.curves_distinct_basis()
               == RelActAutoSolution::CurveDistinctBasis::TiedEnrichment );

  // A fit is railed relative to the bound it was ACTUALLY fit against, which is the curve's own
  //  `upper_fit_areal_density` whenever the caller set one - not the global ceiling.  Both directions
  //  matter, so both are pinned here: no config in the U-disk corpus sets the bound (all leave it 0,
  //  i.e. "use the global default"), so without these two checks the per-shield lookup is dead code
  //  that no test and no corpus row exercises.
  std::shared_ptr<RelActCalc::PhysicalModelShieldInput> shield
                                   = std::make_shared<RelActCalc::PhysicalModelShieldInput>();
  shield->lower_fit_areal_density = 0.0;
  shield->upper_fit_areal_density = 20.0 * PhysicalUnits::g_per_cm2;
  sol.m_options.rel_eff_curves[0].phys_model_self_atten = shield;

  // 10.2 of a user-set 20 is railed (>= half), though it is nowhere near the global 500.
  BOOST_CHECK( sol.self_atten_ad_railed( 0 ) );
  BOOST_CHECK( sol.curves_distinct_basis() == RelActAutoSolution::CurveDistinctBasis::None );

  // ...and a legitimately thick shield is NOT railed when the ceiling it was fit against is high.
  shield->upper_fit_areal_density = 400.0 * PhysicalUnits::g_per_cm2;
  BOOST_CHECK( !sol.self_atten_ad_railed( 0 ) );
  BOOST_CHECK( sol.curves_distinct_basis()
               == RelActAutoSolution::CurveDistinctBasis::TiedEnrichment );

  // A degenerate bound (upper == lower) is a FIXED value, not a fit range, so it must fall back to
  //  the global ceiling rather than declare every such shield railed at 50% of itself.
  shield->lower_fit_areal_density = shield->upper_fit_areal_density
                                  = 10.2 * PhysicalUnits::g_per_cm2;
  BOOST_CHECK( !sol.self_atten_ad_railed( 0 ) );
}//BOOST_AUTO_TEST_CASE( railed_self_atten_ad_suppresses_detection )


// The stacked short-circuit's explanation must describe the tie it actually got.  All three of its
//  wordings are reachable, and the "not rejected" one must never be printed for a REJECTED tie - the
//  report would then contradict the tied delta-chi2 printed beside it.
BOOST_AUTO_TEST_CASE( stacked_none_reason_matches_the_tie_it_got )
{
  RelActAutoSolution sol = make_u_inside_u_like_solution();
  sol.m_chi2_data = 100.0;                              // model_error_scale == 1
  sol.m_dof_data = 100;
  for( RelActAutoSolution::EnrichmentDiffZ &d : sol.m_enrichment_diff_z )
    d.z = 1.0;                                          // silence Tiers 1-2
  sol.m_merged_single_curve_comparison->delta_chi2 = 8.0;   // under its own bars

  // Stacked geometry: the inner curve is shielded by the outer curve's shielding.
  sol.m_options.rel_eff_curves[0].shielded_by_other_phys_model_curve_shieldings = { 1 };

  RelActAutoSolution::TiedEnrichmentComparison tied;
  tied.valid = true;
  tied.inconsistent_with_merged = false;
  tied.extra_dof_of_free = 2;                           // 3-sigma bar 8, 5-sigma bar 12
  tied.delta_chi2 = 3.0;                                // adequate: one composition fits
  sol.m_tied_enrichment_comparison = tied;

  BOOST_CHECK( sol.curves_distinct_basis() == RelActAutoSolution::CurveDistinctBasis::None );
  BOOST_CHECK_MESSAGE( contains( sol.distinct_basis_none_reason(), "was not rejected" ),
                       "reason: " << sol.distinct_basis_none_reason() );

  // A REJECTED-but-marginal tie must NOT be described as "not rejected".  (This one is caught by the
  //  marginal-tie clause, which is the ordering that makes the sign test accidentally correct.)
  sol.m_tied_enrichment_comparison->delta_chi2 = 10.5;
  BOOST_CHECK( sol.curves_distinct_basis() == RelActAutoSolution::CurveDistinctBasis::None );
  BOOST_CHECK_MESSAGE( !contains( sol.distinct_basis_none_reason(), "was not rejected" ),
                       "reason: " << sol.distinct_basis_none_reason() );

  // With NO valid merged comparison the marginal clause cannot intercept - and the documented rule is
  //  that the tie is then all the evidence there is, so it DETECTS rather than reaching the stacked
  //  branch at all.  Pinned here because it is what makes the branch above safe: a rejected tie can
  //  never reach the "not rejected" wording, since it either detects here or was intercepted above.
  sol.m_merged_single_curve_comparison->valid = false;
  BOOST_CHECK( sol.curves_distinct_basis()
               == RelActAutoSolution::CurveDistinctBasis::TiedEnrichment );
  BOOST_CHECK( sol.distinct_basis_none_reason().empty() );   // detected: no reason to give

  // And the fit-defect wording for a negative tied delta.
  sol.m_tied_enrichment_comparison->delta_chi2 = -5.0;
  BOOST_CHECK( sol.curves_distinct_basis() == RelActAutoSolution::CurveDistinctBasis::None );
  BOOST_CHECK_MESSAGE( contains( sol.distinct_basis_none_reason(), "LOWER chi2" ),
                       "reason: " << sol.distinct_basis_none_reason() );
}//BOOST_AUTO_TEST_CASE( stacked_none_reason_matches_the_tie_it_got )


// A tied rejection only marginally over the 3-sigma bar must be corroborated by the merged
//  single-curve comparison, which nulls something different (one curve AND one composition).  With 2
//  extra DOF the 3-sigma bar is chi2 ~8, which a two-curve fit of a SINGLE object clears on counting
//  noise alone (measured 10.5-24.0 on four homogeneous/single-disk spectra, versus 10.9 for the
//  weakest genuine two-disk detection), so the tied axis cannot separate those populations.  Inside
//  this marginal band the merged axis does: the corpus false positives sit at merged 3.56/4.28/4.41
//  sigma against 18.93 for the genuine pair.  NOT an independent test - both deltas are measured
//  against the same free-fit chi2 (corpus r ~ 0.65) - so the warrant is that measured separation, and
//  only inside the band.  A tie at or above 5 sigma keeps its documented standalone precedence.
BOOST_AUTO_TEST_CASE( marginal_tie_requires_merged_corroboration )
{
  RelActAutoSolution sol = make_u_inside_u_like_solution();
  sol.m_chi2_data = 100.0;                              // model_error_scale == 1
  sol.m_dof_data = 100;
  for( RelActAutoSolution::EnrichmentDiffZ &d : sol.m_enrichment_diff_z )
    d.z = 1.0;                                          // silence Tiers 1-2 to isolate Tier 0

  // extra_dof_of_free = 2 => 3-sigma bar 2 + 3*sqrt(4) = 8, 5-sigma bar 2 + 5*sqrt(4) = 12.
  RelActAutoSolution::TiedEnrichmentComparison tied;
  tied.valid = true;
  tied.inconsistent_with_merged = false;
  tied.delta_chi2 = 10.5;                               // marginal: over 8, under 12
  tied.extra_dof_of_free = 2;
  sol.m_tied_enrichment_comparison = tied;

  // Merged bar is likewise 12 (extra_dof_of_multi = 2).  Uncorroborated -> no Tier-0 accept, and with
  //  the z's silenced and the merged delta under its own bars, nothing else fires either.
  sol.m_merged_single_curve_comparison->delta_chi2 = 8.0;
  BOOST_CHECK( sol.curves_distinct_basis() == RelActAutoSolution::CurveDistinctBasis::None );
  BOOST_CHECK( !sol.curves_detected_distinct() );
  BOOST_CHECK_MESSAGE( contains( sol.distinct_basis_none_reason(), "marginal" ),
                       "reason: " << sol.distinct_basis_none_reason() );

  // Same marginal tie, now corroborated by the merged comparison above its 5-sigma bar.
  sol.m_merged_single_curve_comparison->delta_chi2 = 20.0;
  BOOST_CHECK( sol.curves_distinct_basis()
               == RelActAutoSolution::CurveDistinctBasis::TiedEnrichment );
  BOOST_CHECK( sol.distinct_basis_none_reason().empty() );

  // A CONFIDENT tie (>= 5 sigma) stands alone: it must still detect with the merged test silent,
  //  which is the whole point of Tier 0 taking precedence in both directions.
  sol.m_tied_enrichment_comparison->delta_chi2 = 30.0;
  sol.m_merged_single_curve_comparison->delta_chi2 = 8.0;
  BOOST_CHECK( sol.curves_distinct_basis()
               == RelActAutoSolution::CurveDistinctBasis::TiedEnrichment );

  // And a marginal tie with NO valid merged comparison to consult also stands - the tie is then the
  //  only evidence available, so requiring corroboration would silently drop those files.
  sol.m_tied_enrichment_comparison->delta_chi2 = 10.5;
  sol.m_merged_single_curve_comparison->valid = false;
  BOOST_CHECK( sol.curves_distinct_basis()
               == RelActAutoSolution::CurveDistinctBasis::TiedEnrichment );

  // A NEGATIVE merged delta must not veto either: merging only removes freedom, so delta < 0 means
  //  the multi-curve fit never reached its own optimum - a bad fit, not evidence of sameness.  Same
  //  doctrine as merged_overrules_z_detection().  Letting it read as "failed to corroborate" would
  //  suppress a genuine detection on the strength of a defective comparison.
  sol.m_merged_single_curve_comparison->valid = true;
  sol.m_merged_single_curve_comparison->delta_chi2 = -5.0;
  BOOST_CHECK( !sol.tie_marginal_and_uncorroborated() );
  BOOST_CHECK( sol.curves_distinct_basis()
               == RelActAutoSolution::CurveDistinctBasis::TiedEnrichment );

  // Exact-bar boundaries.  Tier 0 needs a STRICT excess over the 3-sigma bar, and the marginal window
  //  is open at both ends, so a delta sitting exactly on either bar must not be called marginal.
  sol.m_merged_single_curve_comparison->delta_chi2 = 8.0;   // uncorroborated, so only the tie decides
  sol.m_tied_enrichment_comparison->delta_chi2 = 8.0;       // exactly the 3-sigma bar
  BOOST_CHECK( !sol.tie_marginal_and_uncorroborated() );
  BOOST_CHECK( sol.curves_distinct_basis() == RelActAutoSolution::CurveDistinctBasis::None );

  sol.m_tied_enrichment_comparison->delta_chi2 = 12.0;      // exactly the 5-sigma bar: not marginal
  BOOST_CHECK( !sol.tie_marginal_and_uncorroborated() );
  BOOST_CHECK( sol.curves_distinct_basis()
               == RelActAutoSolution::CurveDistinctBasis::TiedEnrichment );
}//BOOST_AUTO_TEST_CASE( marginal_tie_requires_merged_corroboration )


// The bars scale with chi2/dof (model error), and the whole real corpus runs at scale > 1, so pin the
//  scaling itself: with scale = 2.5 the 3-sigma tied bar moves 8 -> 20 and the 5-sigma bar 12 -> 30.
//  A tie at 10.5 is a comfortable Tier-0 accept at scale 1 and must NOT even be marginal at 2.5.
BOOST_AUTO_TEST_CASE( marginal_tie_window_scales_with_model_error )
{
  RelActAutoSolution sol = make_u_inside_u_like_solution();
  sol.m_chi2_data = 250.0;                                // model_error_scale == 2.5
  sol.m_dof_data = 100;
  for( RelActAutoSolution::EnrichmentDiffZ &d : sol.m_enrichment_diff_z )
    d.z = 1.0;

  RelActAutoSolution::TiedEnrichmentComparison tied;
  tied.valid = true;
  tied.inconsistent_with_merged = false;
  tied.delta_chi2 = 10.5;                                 // under the scaled 3-sigma bar of 20
  tied.extra_dof_of_free = 2;
  sol.m_tied_enrichment_comparison = tied;
  sol.m_merged_single_curve_comparison->delta_chi2 = 8.0;

  BOOST_CHECK( !sol.tie_marginal_and_uncorroborated() );   // below the window, not inside it
  BOOST_CHECK( sol.curves_distinct_basis() == RelActAutoSolution::CurveDistinctBasis::None );

  // Inside the scaled window (20, 30): now marginal, and the merged delta of 8 cannot corroborate it
  //  (its own scaled 5-sigma bar is 2.5*(2 + 5*2) = 30).
  sol.m_tied_enrichment_comparison->delta_chi2 = 25.0;
  BOOST_CHECK( sol.tie_marginal_and_uncorroborated() );
  BOOST_CHECK( sol.curves_distinct_basis() == RelActAutoSolution::CurveDistinctBasis::None );

  // Corroborated at the scaled bar -> accepted.
  sol.m_merged_single_curve_comparison->delta_chi2 = 30.0;
  BOOST_CHECK( !sol.tie_marginal_and_uncorroborated() );
  BOOST_CHECK( sol.curves_distinct_basis()
               == RelActAutoSolution::CurveDistinctBasis::TiedEnrichment );
}//BOOST_AUTO_TEST_CASE( marginal_tie_window_scales_with_model_error )


// The dof arithmetic must not be hard-wired to 2 extra DOF: with 4 (two curves x two tied sources)
//  the 3-sigma bar is 4 + 3*sqrt(8) = 12.49 and the 5-sigma bar 4 + 5*sqrt(8) = 18.14.
BOOST_AUTO_TEST_CASE( marginal_tie_window_follows_extra_dof )
{
  RelActAutoSolution sol = make_u_inside_u_like_solution();
  sol.m_chi2_data = 100.0;                                // scale == 1
  sol.m_dof_data = 100;
  for( RelActAutoSolution::EnrichmentDiffZ &d : sol.m_enrichment_diff_z )
    d.z = 1.0;

  RelActAutoSolution::TiedEnrichmentComparison tied;
  tied.valid = true;
  tied.inconsistent_with_merged = false;
  tied.extra_dof_of_free = 4;
  tied.delta_chi2 = 15.0;                                 // inside (12.49, 18.14)
  sol.m_tied_enrichment_comparison = tied;
  sol.m_merged_single_curve_comparison->delta_chi2 = 8.0;  // merged bar is still 12 -> no corroboration
  BOOST_CHECK( sol.tie_marginal_and_uncorroborated() );
  BOOST_CHECK( sol.curves_distinct_basis() == RelActAutoSolution::CurveDistinctBasis::None );

  // Above the 4-dof 5-sigma bar the tie stands alone again.
  sol.m_tied_enrichment_comparison->delta_chi2 = 19.0;
  BOOST_CHECK( !sol.tie_marginal_and_uncorroborated() );
  BOOST_CHECK( sol.curves_distinct_basis()
               == RelActAutoSolution::CurveDistinctBasis::TiedEnrichment );
}//BOOST_AUTO_TEST_CASE( marginal_tie_window_follows_extra_dof )


// `single_curve_adequate` is false above the 3-sigma-scaled bar, but Tier 3 MergedOnly needs the
//  5-sigma one.  In the band between them the report prints "one merged curve cannot describe this
//  data" next to a None verdict, so distinct_basis_none_reason() must not come back empty - an
//  unexplained None beside a large delta-chi2 is the contradiction this accessor exists to prevent.
BOOST_AUTO_TEST_CASE( merged_gap_band_none_still_explains_itself )
{
  RelActAutoSolution sol = make_u_inside_u_like_solution();
  sol.m_chi2_data = 100.0;                                // model_error_scale == 1
  sol.m_dof_data = 100;
  for( RelActAutoSolution::EnrichmentDiffZ &d : sol.m_enrichment_diff_z )
    d.z = 1.0;                                            // silence Tiers 1-2
  sol.m_tied_enrichment_comparison.reset();               // no tied comparison available

  // extra_dof_of_multi = 2 => 3-sigma bar 8, 5-sigma bar 12.  10 sits in the gap.
  sol.m_merged_single_curve_comparison->delta_chi2 = 10.0;
  sol.finalize_curve_separation_status();

  BOOST_CHECK( sol.curves_distinct_basis() == RelActAutoSolution::CurveDistinctBasis::None );
  BOOST_REQUIRE( sol.m_merged_single_curve_comparison.has_value() );
  BOOST_CHECK( !sol.m_merged_single_curve_comparison->single_curve_adequate );

  const string reason = sol.distinct_basis_none_reason();
  BOOST_CHECK_MESSAGE( !reason.empty(), "gap-band None must give a reason, got an empty string" );
  BOOST_CHECK_MESSAGE( contains( reason, "not decisively enough" ), "reason: " << reason );
  // With no tie available the reason should say so, rather than implying a composition test ran.
  BOOST_CHECK_MESSAGE( contains( reason, "no common-enrichment (tied) comparison was available" ),
                       "reason: " << reason );

  // Above the 5-sigma bar it detects, and the reason goes quiet.
  sol.m_merged_single_curve_comparison->delta_chi2 = 20.0;
  sol.finalize_curve_separation_status();
  BOOST_CHECK( sol.curves_distinct_basis() == RelActAutoSolution::CurveDistinctBasis::MergedOnly );
  BOOST_CHECK( sol.distinct_basis_none_reason().empty() );

  // A NEGATIVE merged delta is a fit defect, not a two-curve claim: `single_curve_adequate` is false
  //  there too, but this fallback must not fire and dress a defect up as weak evidence.
  sol.m_merged_single_curve_comparison->delta_chi2 = -79.0;
  sol.finalize_curve_separation_status();
  BOOST_CHECK( sol.curves_distinct_basis() == RelActAutoSolution::CurveDistinctBasis::None );
  BOOST_CHECK_MESSAGE( !contains( sol.distinct_basis_none_reason(), "not decisively enough" ),
                       "reason: " << sol.distinct_basis_none_reason() );
}//BOOST_AUTO_TEST_CASE( merged_gap_band_none_still_explains_itself )


// A decisive merged rejection with only a tiny z (< 1.5) detects the CURVES as distinct, but the
//  verdict must say plainly the compositions themselves are not distinguished.
BOOST_AUTO_TEST_CASE( decisive_merged_with_tiny_z_detects_curves_not_composition )
{
  RelActAutoSolution sol = make_u_inside_u_like_solution();
  sol.m_chi2_data = 100.0;
  sol.m_dof_data = 100;
  for( RelActAutoSolution::EnrichmentDiffZ &diff : sol.m_enrichment_diff_z )
    diff.z = 1.0;
  sol.m_merged_single_curve_comparison->delta_chi2 = 20.0;
  sol.finalize_curve_separation_status();

  BOOST_CHECK( sol.curves_distinct_basis() == RelActAutoSolution::CurveDistinctBasis::MergedOnly );
  const string verdict = sol.curve_separation_verdict( false );
  BOOST_CHECK_MESSAGE( contains( verdict, "NOT distinguished" ), "verdict: " << verdict );
}//BOOST_AUTO_TEST_CASE( decisive_merged_with_tiny_z_detects_curves_not_composition )


// A whole curve with no resolved evidence (every attributed share < 0.3) still downgrades a
//  detected pair to PoorlySeparated, with the unanchored-curve trigger text.
BOOST_AUTO_TEST_CASE( unanchored_curve_downgrades_detected_pair )
{
  RelActAutoSolution sol = make_u_inside_u_like_solution();
  const SandiaDecay::SandiaDecayDataBase * const db = DecayDataBaseServer::database();
  const SandiaDecay::Nuclide * const u238 = db->nuclide( "U238" );
  sol.m_evidence_purity[0][u238] = 0.05;  //now NO source on 'Inner' reaches 0.3
  for( RelActAutoSolution::EnrichmentDiffZ &diff : sol.m_enrichment_diff_z )
    diff.z = 5.0;  //clear Tier-1 detection (delta-chi2 = 15.17 is above the veto bar of 8)
  sol.finalize_curve_separation_status();

  BOOST_CHECK( sol.curves_distinct_basis() == RelActAutoSolution::CurveDistinctBasis::ZScore );
  BOOST_CHECK( sol.m_curve_separation_status
               == RelActAutoSolution::CurveSeparationStatus::PoorlySeparated );
  BOOST_CHECK_EQUAL( string(sol.curve_separation_display()),
                     string("Distinct curves - see per-nuclide notes") );

  const string trigger = sol.curve_separation_trigger_text();
  BOOST_CHECK_MESSAGE( contains( trigger, "no nuclide on 'Inner' has individually resolved peaks" ),
                       "trigger: " << trigger );

  BOOST_REQUIRE( !sol.m_warnings.empty() );
  bool warning_names_trigger = false;
  for( const string &warning : sol.m_warnings )
    warning_names_trigger = (warning_names_trigger || contains( warning, "individually resolved" ));
  BOOST_CHECK( warning_names_trigger );
}//BOOST_AUTO_TEST_CASE( unanchored_curve_downgrades_detected_pair )


// S4 guard: a fit that does not describe the data (R^2 below the floor) can never claim more than
//  PoorlySeparated, regardless of detection evidence.
BOOST_AUTO_TEST_CASE( poor_fit_quality_overrides_detection )
{
  RelActAutoSolution sol = make_u_inside_u_like_solution();
  sol.m_r2 = 0.5;
  sol.finalize_curve_separation_status();

  BOOST_CHECK( sol.poor_fit_quality() );
  BOOST_CHECK( sol.m_curve_separation_status
               == RelActAutoSolution::CurveSeparationStatus::PoorlySeparated );
  const string trigger = sol.curve_separation_trigger_text();
  BOOST_CHECK_MESSAGE( contains( trigger, "does not describe the data" ), "trigger: " << trigger );

  // A failed fit forfeits the "distinct" label/verdict even though a detection basis exists - the
  //  evidence comes from the same fit the verdict declares meaningless.  The verdict is the failed-
  //  fit trigger alone, with no "genuinely different" claim and no endorsement of uncertainties.
  BOOST_CHECK_EQUAL( string(sol.curve_separation_display()), string("Poorly separated") );
  const string verdict = sol.curve_separation_verdict( false );
  BOOST_CHECK_MESSAGE( contains( verdict, "does not describe the data" ), "verdict: " << verdict );
  BOOST_CHECK_MESSAGE( !contains( verdict, "genuinely" ) && !contains( verdict, "uncertainties" ),
                       "verdict: " << verdict );
  bool have_cannot_assess_warning = false;
  for( const string &warning : sol.m_warnings )
    have_cannot_assess_warning = (have_cannot_assess_warning
                                  || contains( warning, "cannot be assessed" ));
  BOOST_CHECK( have_cannot_assess_warning );
}//BOOST_AUTO_TEST_CASE( poor_fit_quality_overrides_detection )


// The per-source count-attribution accessor: fractions per source sum to 1, only shared sources
//  are reported, and the fractions match the model counts.
BOOST_AUTO_TEST_CASE( source_count_attributions_fractions )
{
  RelActAutoSolution sol = make_u_inside_u_like_solution();
  const vector<RelActAutoSolution::SourceCountAttribution> attribs = sol.source_count_attributions();
  BOOST_REQUIRE_EQUAL( attribs.size(), size_t(2) );  //U235 and U238, each on both curves

  for( const RelActAutoSolution::SourceCountAttribution &attrib : attribs )
  {
    BOOST_REQUIRE_EQUAL( attrib.curve_fractions.size(), size_t(2) );
    double frac_sum = 0.0;
    for( const pair<size_t,double> &curve_frac : attrib.curve_fractions )
      frac_sum += curve_frac.second;
    BOOST_CHECK_MESSAGE( std::fabs(frac_sum - 1.0) < 1.0E-9, "fractions sum to " << frac_sum );
  }

  // U235: 500 of 45500 total on 'Inner' (index 0).
  const RelActAutoSolution::SourceCountAttribution &u235_attrib = attribs[0];
  BOOST_CHECK_EQUAL( RelActCalcAuto::to_name(u235_attrib.source), string("U235") );
  BOOST_CHECK_MESSAGE( std::fabs(u235_attrib.total_counts - 45500.0) < 1.0E-6,
                       "U235 total = " << u235_attrib.total_counts );
  for( const pair<size_t,double> &curve_frac : u235_attrib.curve_fractions )
  {
    if( curve_frac.first == 0 )
      BOOST_CHECK_MESSAGE( std::fabs(curve_frac.second - 500.0/45500.0) < 1.0E-9,
                           "Inner U235 fraction = " << curve_frac.second );
  }
}//BOOST_AUTO_TEST_CASE( source_count_attributions_fractions )
