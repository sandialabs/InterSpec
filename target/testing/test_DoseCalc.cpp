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

#include <string>
#include <memory>
#include <vector>
#include <functional>
#include <limits>
#include <iostream>

#include <Wt/WText.h>
#include <Wt/WContainerWidget.h>
#include <Wt/WLocale.h>
#include <Wt/WLineEdit.h>
#include <Wt/WComboBox.h>
#include <Wt/Test/WTestEnvironment.h>

#ifdef _WIN32
#include "winsock2.h"
#include "Windows.h"
#endif

//#define BOOST_TEST_DYN_LINK
#define BOOST_TEST_MODULE DoseCalc_suite
//#include <boost/test/unit_test.hpp>
#include <boost/test/included/unit_test.hpp>

// `<windows.h>` (pulled in transitively on MSVC) defines `min`/`max` as macros
// that break later `std::min`/`std::max` calls.
#if ( defined( WIN32 ) )
#undef min
#undef max
#endif


#include "SpecUtils/DateTime.h"
#include "SpecUtils/SpecFile.h"
#include "SpecUtils/StringAlgo.h"
#include "SpecUtils/Filesystem.h"

#include "SandiaDecay/SandiaDecay.h"

#include "InterSpec/PeakDef.h"
#include "InterSpec/DoseCalc.h"
#include "InterSpec/SpecMeas.h"
#include "InterSpec/InterSpec.h"
#include "InterSpec/MaterialDB.h"
#include "InterSpec/InterSpecApp.h"
#include "InterSpec/PhysicalUnits.h"
#include "InterSpec/PhysicalUnitsLocalized.h"
#include "InterSpec/DoseCalcWidget.h"
#include "InterSpec/ShieldingSelect.h"
#include "InterSpec/NuclideSourceEnter.h"
#include "InterSpec/UndoRedoManager.h"
#include "InterSpec/UserPreferences.h"
#include "InterSpec/NativeFloatSpinBox.h"
#include "InterSpec/GadrasShieldScatter.h"
#include "InterSpec/DecayDataBaseServer.h"
#include "InterSpec/GammaInteractionCalc.h"


using namespace std;
using namespace boost::unit_test;


static string find_data_dir( const string file )
{
  // The "InterSpec/data" directory that contains all the cross-sections, reactions, etc
  int argc = boost::unit_test::framework::master_test_suite().argc;
  char **argv = boost::unit_test::framework::master_test_suite().argv;
  
  std::string datadir;
  
  for( int i = 1; i < argc; ++i )
  {
    const std::string arg = argv[i];
    if( SpecUtils::istarts_with( arg, "--datadir=" ) )
      datadir = arg.substr( 10 );
  }//for( int arg = 1; arg < argc; ++ arg )
  
  SpecUtils::ireplace_all( datadir, "%20", " " );
  
  // Search around a little for the data directory, if it wasnt specified
  if( datadir.empty() )
  {
    const string trial_paths[] = {
      "data",
      "../data",
      "../../data",
      "../../../data",
      "external_libs/SandiaDecay/",
      "../external_libs/SandiaDecay/",
      "../../external_libs/SandiaDecay/",
      "../../../external_libs/SandiaDecay/",
      "/Users/wcjohns/rad_ana/InterSpec/data/external_libs/SandiaDecay/",
      "/Users/wcjohns/rad_ana/InterSpec/data"
    };
    
    for( const auto &d : trial_paths )
    {
      if( SpecUtils::is_file( SpecUtils::append_path(d, file) ) )
      {
        datadir = d;
        break;
      }
    }//for( loop over candidate dirs )
  }//if( datadir.empty() )
  
  return datadir;
}//void find_data_dir()


// One-time setup of the static data dir, decay DB, and scatter table.
// All test cases share a single GadrasShieldScatter instance.
static GadrasShieldScatter *get_scatter()
{
  static unique_ptr<GadrasShieldScatter> s_scatter;
  static bool s_init = false;

  if( !s_init )
  {
    s_init = true;

    const string data_dir = find_data_dir( "sandia.shieldscatter.db" );
    const string scatter_file = SpecUtils::append_path( data_dir, "sandia.shieldscatter.db" );

    const string decay_xml_dir = find_data_dir( "sandia.decay.xml" );
    const string sandia_decay_file = SpecUtils::append_path( decay_xml_dir, "sandia.decay.xml" );

    BOOST_REQUIRE_MESSAGE( !sandia_decay_file.empty()
                          && SpecUtils::is_file( sandia_decay_file ),
                          "Error finding sandia.decay.xml" );
    BOOST_REQUIRE_MESSAGE( SpecUtils::is_file( scatter_file ),
                          "Error finding sandia.shieldscatter.db at " + scatter_file );

    BOOST_REQUIRE_NO_THROW( DecayDataBaseServer::setDecayXmlFile( sandia_decay_file ) );
    BOOST_REQUIRE_NO_THROW( InterSpec::setStaticDataDirectory( data_dir ) );

    BOOST_REQUIRE_NO_THROW( s_scatter.reset( new GadrasShieldScatter( scatter_file ) ) );
  }

  return s_scatter.get();
}


// Compute dose for `nuc` aged `age`, viewed at `distance` through a slab of
// areal density `areal_density` and effective Z `atomic_number`, and return
// the relative difference vs. `expected_dose` (all in PhysicalUnits internals).
// 100 µCi source activity matches the convention used in
// DoseCalcWidget::runtime_sanity_checks.
static void check_dose( const string &nuclabel,
                        const double age,
                        const float distance,
                        const float areal_density,
                        const float atomic_number,
                        const double expected_dose )
{
  // get_scatter() sets the decay-XML path and static data dir; it MUST run before
  // the first DecayDataBaseServer::database() call, otherwise the DB initializes
  // against the default path and setDecayXmlFile() later throws — which happens
  // when a single check_dose-based case is run in isolation (--run_test=...).
  const GadrasShieldScatter * const scatter = get_scatter();
  BOOST_REQUIRE( scatter );

  const SandiaDecay::SandiaDecayDataBase *db = DecayDataBaseServer::database();
  BOOST_REQUIRE_MESSAGE( db, "Nuclide database not initiated" );

  const SandiaDecay::Nuclide *nuc = db->nuclide( nuclabel );
  BOOST_REQUIRE_MESSAGE( nuc, "Could not retrieve '" + nuclabel + "' from nuclide database" );

  SandiaDecay::NuclideMixture mix;
  mix.addAgedNuclideByActivity( nuc, 100.0E-6 * SandiaDecay::curie, age );

  vector<float> energies, intensities;
  for( const auto &p : mix.photons( 0 ) )
  {
    energies.push_back( p.energy );
    intensities.push_back( p.numPerSecond );
  }

  const double computed = DoseCalc::gamma_dose_with_shielding(
                              energies, intensities,
                              areal_density, atomic_number,
                              distance, *scatter );

  // 2% tolerance, computed relative to the larger of the two values to match
  // the in-app runtime_sanity_checks convention.
  const double denom = (std::max)( std::abs( computed ), std::abs( expected_dose ) );
  const double rel_diff = ( denom > 0.0 ) ? std::abs( computed - expected_dose ) / denom : 0.0;

  BOOST_CHECK_MESSAGE( rel_diff <= 0.02,
    nuclabel << " AN=" << atomic_number
      << " AD=" << ( areal_density * PhysicalUnits::cm2 / PhysicalUnits::gram ) << " g/cm2"
      << " age=" << PhysicalUnits::printToBestTimeUnits( age )
      << " dist=" << PhysicalUnits::printToBestLengthUnits( distance )
      << ": computed=" << PhysicalUnits::printToBestEquivalentDoseRateUnits( computed, 4, false )
      << " expected=" << PhysicalUnits::printToBestEquivalentDoseRateUnits( expected_dose, 4, false )
      << " rel_diff=" << rel_diff );
}


// End-to-end smoke check: run the same routine the widget triggers at load
// time, so a single failure here surfaces the broader "data files / build
// look broken" failure mode.
BOOST_AUTO_TEST_CASE( RuntimeSanityChecks )
{
  GadrasShieldScatter * const scatter = get_scatter();
  BOOST_REQUIRE( scatter );

  try
  {
    DoseCalcWidget::runtime_sanity_checks( scatter );
  }catch( std::exception &e )
  {
    BOOST_CHECK_MESSAGE( false, e.what() );
  }
}//BOOST_AUTO_TEST_CASE( RuntimeSanityChecks )


// ------------------------------------------------------------------------
// Per-scenario dose checks. Reference values are the InterSpec forward-model
// output and are kept in sync with DoseCalcWidget::runtime_sanity_checks. They
// reflect the current SandiaDecay data and the two-layer model (the shield,
// then the air between source and detector, each with its own attenuation and
// scatter; air at all distances). Splitting them out lets boost.test report
// exactly which scenario regresses.
// ------------------------------------------------------------------------

BOOST_AUTO_TEST_CASE( Co60_NoShield_100cm )
{
  check_dose( "Co60",
              0.5 * PhysicalUnits::year,
              100.0f * PhysicalUnits::cm,
              0.0f,
              26.0f,
              115.0899E-6 * PhysicalUnits::rem / PhysicalUnits::hour );
}

BOOST_AUTO_TEST_CASE( Cs137_NoShield_100cm )
{
  check_dose( "Cs137",
              0.5 * PhysicalUnits::year,
              100.0f * PhysicalUnits::cm,
              0.0f,
              26.0f,
              29.5969E-6 * PhysicalUnits::rem / PhysicalUnits::hour );
}

BOOST_AUTO_TEST_CASE( Cs137_5gcm2_Fe_100cm )
{
  check_dose( "Cs137",
              0.5 * PhysicalUnits::year,
              100.0f * PhysicalUnits::cm,
              5.0f * static_cast<float>( PhysicalUnits::gram / PhysicalUnits::cm2 ),
              26.0f,
              25.3814E-6 * PhysicalUnits::rem / PhysicalUnits::hour );
}

BOOST_AUTO_TEST_CASE( Cs137_50gcm2_Fe_100cm )
{
  check_dose( "Cs137",
              0.5 * PhysicalUnits::year,
              100.0f * PhysicalUnits::cm,
              50.0f * static_cast<float>( PhysicalUnits::gram / PhysicalUnits::cm2 ),
              26.0f,
              2.9420E-6 * PhysicalUnits::rem / PhysicalUnits::hour );
}

BOOST_AUTO_TEST_CASE( U238_NoShield_100cm )
{
  check_dose( "U238",
              20.0 * PhysicalUnits::year,
              100.0f * PhysicalUnits::cm,
              0.0f,
              60.0f,
              1.5378E-6 * PhysicalUnits::rem / PhysicalUnits::hour );
}

BOOST_AUTO_TEST_CASE( U238_2gcm2_100cm )
{
  check_dose( "U238",
              20.0 * PhysicalUnits::year,
              100.0f * PhysicalUnits::cm,
              2.0f * static_cast<float>( PhysicalUnits::gram / PhysicalUnits::cm2 ),
              60.0f,
              0.79429E-6 * PhysicalUnits::rem / PhysicalUnits::hour );
}

BOOST_AUTO_TEST_CASE( Na22_13gcm2_10cm )
{
  check_dose( "Na22",
              0.0,
              10.0f * PhysicalUnits::cm,
              13.0f * static_cast<float>( PhysicalUnits::gram / PhysicalUnits::cm2 ),
              5.0f,
              7.5347E-3 * PhysicalUnits::rem / PhysicalUnits::hour );
}

BOOST_AUTO_TEST_CASE( Na22_NoShield_10cm )
{
  check_dose( "Na22",
              0.0,
              10.0f * PhysicalUnits::cm,
              0.0f,
              5.0f,
              10.8142E-3 * PhysicalUnits::rem / PhysicalUnits::hour );
}

BOOST_AUTO_TEST_CASE( F18_NoShield_200cm )
{
  check_dose( "F18",
              0.0,
              200.0f * PhysicalUnits::cm,
              0.0f,
              5.0f,
              13.1929E-6 * PhysicalUnits::rem / PhysicalUnits::hour );
}

BOOST_AUTO_TEST_CASE( Ba133_NoShield_10cm )
{
  check_dose( "Ba133",
              7.0 * 24.0 * 3600.0 * PhysicalUnits::second,
              10.0f * PhysicalUnits::cm,
              0.0f,
              82.0f,
              2.4416E-3 * PhysicalUnits::rem / PhysicalUnits::hour );
}

BOOST_AUTO_TEST_CASE( Ba133_10gcm2_10cm )
{
  check_dose( "Ba133",
              7.0 * 24.0 * 3600.0 * PhysicalUnits::second,
              10.0f * PhysicalUnits::cm,
              10.0f * static_cast<float>( PhysicalUnits::gram / PhysicalUnits::cm2 ),
              82.0f,
              133.919E-6 * PhysicalUnits::rem / PhysicalUnits::hour );
}


// ------------------------------------------------------------------------
// fit_areal_density: shape-of-dose scan and round-trip tests.
//
// The inverse "find AD that yields target dose" is implemented in
// DoseCalc::fit_areal_density. Two things drive the test design:
//
//  1) Dose-rate vs AD is not guaranteed monotone — scatter buildup can
//     raise dose at small AD before attenuation drives it down. The
//     DoseMonotonicityScan test below empirically measures the shape and
//     fails if any (source, material) pair shows extra extrema past the
//     dose maximum, which would invalidate the bracket-on-the-attenuation-
//     branch strategy.
//
//  2) Round-trip tests pick ADs comfortably above the largest observed
//     dose-maximum AD (typically << 1 g/cm^2) so the input AD lies on
//     the monotone-decreasing branch and fit_areal_density's answer
//     should match.
// ------------------------------------------------------------------------

namespace
{
  // Build a 100 uCi aged source's photon list, the same convention used
  // throughout the rest of this file. The get_scatter() call ensures the
  // shared decay DB is initialized — required when running this test in
  // isolation (e.g. --run_test=FitAd_*), since the DB setup lives inside
  // get_scatter().
  static void build_source_photons( const std::string &nuclabel,
                                    const double age,
                                    std::vector<float> &energies,
                                    std::vector<float> &intensities )
  {
    (void)get_scatter();
    const SandiaDecay::SandiaDecayDataBase *db = DecayDataBaseServer::database();
    BOOST_REQUIRE_MESSAGE( db, "Nuclide database not initiated" );
    const SandiaDecay::Nuclide *nuc = db->nuclide( nuclabel );
    BOOST_REQUIRE_MESSAGE( nuc, "Could not retrieve '" + nuclabel + "'" );

    SandiaDecay::NuclideMixture mix;
    mix.addAgedNuclideByActivity( nuc, 100.0E-6 * SandiaDecay::curie, age );

    energies.clear();
    intensities.clear();
    for( const auto &p : mix.photons( 0 ) )
    {
      energies.push_back( p.energy );
      intensities.push_back( p.numPerSecond );
    }
  }

  // Round-trip helper: compute the "true" dose at (an, ad, distance) using
  // the forward model, then verify fit_areal_density recovers that ad.
  // Tolerance: 0.05 g/cm^2 absolute or 0.5% relative, whichever is looser.
  static void check_fit_ad( const std::string &nuclabel,
                            const double age,
                            const float distance,
                            const float atomic_number,
                            const float input_ad_g_cm2,
                            const double abs_tol_g_cm2 = 0.05,
                            const double rel_tol = 0.005 )
  {
    std::vector<float> energies, intensities;
    build_source_photons( nuclabel, age, energies, intensities );

    const GadrasShieldScatter * const scatter = get_scatter();
    BOOST_REQUIRE( scatter );

    const float input_ad_internal
      = input_ad_g_cm2 * static_cast<float>( PhysicalUnits::gram / PhysicalUnits::cm2 );
    const double target_dose = DoseCalc::gamma_dose_with_shielding(
                                    energies, intensities,
                                    input_ad_internal, atomic_number,
                                    distance, *scatter );

    double recovered_internal = 0.0;
    BOOST_REQUIRE_NO_THROW(
      recovered_internal = DoseCalc::fit_areal_density(
                                energies, intensities, atomic_number,
                                target_dose, distance, *scatter ) );

    const double recovered_g_cm2
      = recovered_internal * PhysicalUnits::cm2 / PhysicalUnits::gram;
    const double abs_diff = std::abs( recovered_g_cm2 - input_ad_g_cm2 );
    const double rel_diff = ( input_ad_g_cm2 > 0.0 )
                            ? abs_diff / input_ad_g_cm2 : abs_diff;

    BOOST_CHECK_MESSAGE( abs_diff <= abs_tol_g_cm2 || rel_diff <= rel_tol,
      nuclabel << " AN=" << atomic_number
        << " input_AD=" << input_ad_g_cm2 << " g/cm2"
        << " distance=" << PhysicalUnits::printToBestLengthUnits( distance )
        << ": target_dose="
        << PhysicalUnits::printToBestEquivalentDoseRateUnits( target_dose, 4, false )
        << " recovered_AD=" << recovered_g_cm2 << " g/cm2"
        << " abs_diff=" << abs_diff
        << " rel_diff=" << rel_diff );
  }
}//namespace


// Empirical study + permanent regression guard for dose(AD) shape.
// Scans dose vs AD over a fine grid for 4 sources x 4 shielding materials
// and reports:
//   - the AD at which dose is maximum (the post-buildup peak)
//   - the buildup factor dose_max / dose(0)
//   - the number of local extrema past the maximum (expect 0).
// If any (source, material) pair shows extra extrema past the maximum,
// the test fails — that would invalidate the "bisect on the descending
// branch" strategy used by fit_areal_density.
BOOST_AUTO_TEST_CASE( DoseMonotonicityScan )
{
  const GadrasShieldScatter * const scatter = get_scatter();
  BOOST_REQUIRE( scatter );

  struct Source { std::string nuclabel; double age; };
  const Source sources[] = {
    { "Cs137",  0.5 * PhysicalUnits::year },
    { "Am241",  0.0 },
    { "Ir192",  0.0 },
    { "Co60",   0.5 * PhysicalUnits::year },
  };
  const float ans[] = { 6.0f, 13.0f, 26.0f, 82.0f };  // C, Al, Fe, Pb
  const float distance = 100.0f * PhysicalUnits::cm;
  const double max_ad_g_cm2 = scatter->maxArealDensity() - 5.0;

  // Fine linear grid [0, 1] g/cm^2 in 0.005 steps, plus log grid (1, max].
  std::vector<double> ad_grid;
  for( int i = 0; i <= 200; ++i )
    ad_grid.push_back( i * 0.005 );
  for( int i = 1; i <= 100; ++i )
    ad_grid.push_back( std::exp( std::log(1.0) + (std::log(max_ad_g_cm2) - std::log(1.0)) * i / 100 ) );

  for( const auto &src : sources )
  {
    std::vector<float> energies, intensities;
    build_source_photons( src.nuclabel, src.age, energies, intensities );

    for( const float an : ans )
    {
      std::vector<double> doses; doses.reserve( ad_grid.size() );
      for( const double ad : ad_grid )
      {
        const float ad_internal = static_cast<float>(
            ad * PhysicalUnits::gram / PhysicalUnits::cm2 );
        doses.push_back( DoseCalc::gamma_dose_with_shielding(
            energies, intensities, ad_internal, an, distance, *scatter ) );
      }

      size_t i_max = 0;
      for( size_t i = 1; i < doses.size(); ++i )
        if( doses[i] > doses[i_max] ) i_max = i;

      // Every extremum past the maximum counts.  (Until 2026-11-30 the air was
      // merged into the shield as one areal-density-weighted atomic number,
      // whose sweep from air's Z to the shield's added sub-2% wiggles that had
      // to be ignored; with the shield and the air as separate layers there
      // are none.)
      int n_extrema_after_max = 0;
      for( size_t i = i_max + 1; i + 1 < doses.size(); ++i )
      {
        const bool is_extremum = ( doses[i] > doses[i-1] && doses[i] > doses[i+1] )
                              || ( doses[i] < doses[i-1] && doses[i] < doses[i+1] );
        if( is_extremum )
          ++n_extrema_after_max;
      }

      const double buildup_factor = doses[i_max] / doses[0];

      BOOST_TEST_MESSAGE( src.nuclabel << " Z=" << an
        << "  AD_of_max=" << ad_grid[i_max] << " g/cm2"
        << "  buildup=" << buildup_factor
        << "  n_extrema_after_max=" << n_extrema_after_max );

      BOOST_CHECK_MESSAGE( n_extrema_after_max == 0,
        "dose(AD) has extra extrema after the maximum for "
        << src.nuclabel << " Z=" << an
        << " (n_extrema_after_max=" << n_extrema_after_max << ")" );
    }
  }
}


// Round-trip tests: feed the "true" dose computed at (Z, AD) into
// fit_areal_density and verify it recovers AD.
//
// All chosen ADs lie comfortably above the largest expected buildup peak
// (~0.5 g/cm^2 worst case for Co60 / Cs137 through Pb), so the input AD
// is on the monotone-decreasing branch where the inverse is well-defined.

BOOST_AUTO_TEST_CASE( FitAd_Cs137_Al_2gcm2_100cm )
{
  check_fit_ad( "Cs137", 0.5 * PhysicalUnits::year,
                100.0f * PhysicalUnits::cm, 13.0f, 2.0f );
}

BOOST_AUTO_TEST_CASE( FitAd_Cs137_Fe_5gcm2_100cm )
{
  check_fit_ad( "Cs137", 0.5 * PhysicalUnits::year,
                100.0f * PhysicalUnits::cm, 26.0f, 5.0f );
}

BOOST_AUTO_TEST_CASE( FitAd_Cs137_Fe_50gcm2_100cm )
{
  check_fit_ad( "Cs137", 0.5 * PhysicalUnits::year,
                100.0f * PhysicalUnits::cm, 26.0f, 50.0f );
}

BOOST_AUTO_TEST_CASE( FitAd_Cs137_Sn_30gcm2_100cm )
{
  check_fit_ad( "Cs137", 0.5 * PhysicalUnits::year,
                100.0f * PhysicalUnits::cm, 50.0f, 30.0f );
}

BOOST_AUTO_TEST_CASE( FitAd_Cs137_Pb_150gcm2_100cm )
{
  check_fit_ad( "Cs137", 0.5 * PhysicalUnits::year,
                100.0f * PhysicalUnits::cm, 82.0f, 150.0f );
}

BOOST_AUTO_TEST_CASE( FitAd_Am241_Al_2gcm2_100cm )
{
  check_fit_ad( "Am241", 0.0, 100.0f * PhysicalUnits::cm, 13.0f, 2.0f );
}

BOOST_AUTO_TEST_CASE( FitAd_Am241_Fe_10gcm2_100cm )
{
  check_fit_ad( "Am241", 0.0, 100.0f * PhysicalUnits::cm, 26.0f, 10.0f );
}

BOOST_AUTO_TEST_CASE( FitAd_Am241_Pb_2gcm2_100cm )
{
  check_fit_ad( "Am241", 0.0, 100.0f * PhysicalUnits::cm, 82.0f, 2.0f );
}

BOOST_AUTO_TEST_CASE( FitAd_Ir192_Al_5gcm2_100cm )
{
  check_fit_ad( "Ir192", 0.0, 100.0f * PhysicalUnits::cm, 13.0f, 5.0f );
}

BOOST_AUTO_TEST_CASE( FitAd_Ir192_Fe_20gcm2_100cm )
{
  check_fit_ad( "Ir192", 0.0, 100.0f * PhysicalUnits::cm, 26.0f, 20.0f );
}

BOOST_AUTO_TEST_CASE( FitAd_Ir192_Pb_50gcm2_100cm )
{
  check_fit_ad( "Ir192", 0.0, 100.0f * PhysicalUnits::cm, 82.0f, 50.0f );
}


// Error-path tests.

BOOST_AUTO_TEST_CASE( FitAd_Throws_Target_Above_Reachable )
{
  std::vector<float> energies, intensities;
  build_source_photons( "Cs137", 0.5 * PhysicalUnits::year, energies, intensities );

  const GadrasShieldScatter * const scatter = get_scatter();
  BOOST_REQUIRE( scatter );

  const float distance = 100.0f * PhysicalUnits::cm;
  const double unshielded = DoseCalc::gamma_dose_with_shielding(
      energies, intensities, 0.0f, 26.0f, distance, *scatter );

  // Ask for 10x the unshielded dose — must throw.
  BOOST_CHECK_THROW(
    DoseCalc::fit_areal_density( energies, intensities, 26.0f,
                                 10.0 * unshielded, distance, *scatter ),
    std::runtime_error );
}

BOOST_AUTO_TEST_CASE( FitAd_Throws_Target_Below_MaxAd )
{
  std::vector<float> energies, intensities;
  build_source_photons( "Cs137", 0.5 * PhysicalUnits::year, energies, intensities );

  const GadrasShieldScatter * const scatter = get_scatter();
  BOOST_REQUIRE( scatter );

  const float distance = 100.0f * PhysicalUnits::cm;
  const double max_ad_g_cm2 = scatter->maxArealDensity() - 5.0;
  const float ad_internal = static_cast<float>(
      max_ad_g_cm2 * PhysicalUnits::gram / PhysicalUnits::cm2 );
  const double min_reachable = DoseCalc::gamma_dose_with_shielding(
      energies, intensities, ad_internal, 26.0f, distance, *scatter );

  // Ask for 0.1x the min reachable dose — must throw.
  BOOST_CHECK_THROW(
    DoseCalc::fit_areal_density( energies, intensities, 26.0f,
                                 0.1 * min_reachable, distance, *scatter ),
    std::runtime_error );
}


// ------------------------------------------------------------------------
// The shield and the air as separate layers.
//
// Until 2026-11-30 the air path was merged into the shield as one
// areal-density-weighted atomic number before transport: 1 mm of Pb plus 1 m of
// air became a single Z=74.4 shield.  Photons between the W (69.5 keV) and Pb
// (88 keV) K edges were then attenuated by a fictitious element, and the scatter
// (scaled by that same transmission) inherited the error.  Behind 1 mm of Pb,
// Xe-133's shielded/unshielded dose ratio was 0.056 at 10 cm, 0.00064 at 1 m and
// 0.0019 at 5 m; the narrow-beam value is ~0.052 at all three.
//
// These tests compare against a narrow-beam (uncollided only) dose computed
// independently of DoseCalc, with GammaInteractionCalc's material and air
// attenuation.
// ------------------------------------------------------------------------

namespace
{
  std::shared_ptr<const Material> get_material( const std::string &name )
  {
    (void)get_scatter();  // sets the static data directory MaterialDB reads from
    BOOST_REQUIRE_NO_THROW( MaterialDB::initialize() );
    const std::shared_ptr<const MaterialDB> db = MaterialDB::instance();
    BOOST_REQUIRE( db );
    const std::shared_ptr<const Material> mat = db->material( name );
    BOOST_REQUIRE_MESSAGE( mat, "No material '" + name + "' in the material database" );
    return mat;
  }

  // Photons from 100 uCi of `nuclabel` at the age the calculate_dose LLM tool defaults to.
  void build_default_age_photons( const std::string &nuclabel,
                                  std::vector<float> &energies,
                                  std::vector<float> &intensities )
  {
    (void)get_scatter();
    const SandiaDecay::Nuclide *nuc = DecayDataBaseServer::database()->nuclide( nuclabel );
    BOOST_REQUIRE_MESSAGE( nuc, "Could not retrieve '" + nuclabel + "'" );
    build_source_photons( nuclabel, PeakDef::defaultDecayTime( nuc, nullptr ), energies, intensities );
  }

  // Uncollided-only dose through `thickness` of `mat` (none if null) and `distance` of air.
  double narrow_beam_dose( const std::vector<float> &energies,
                           const std::vector<float> &intensities,
                           const Material *mat,
                           const double thickness,
                           const double distance )
  {
    double dose = 0.0;
    for( size_t i = 0; i < energies.size(); ++i )
    {
      double mu_x = GammaInteractionCalc::transmission_coefficient_air( energies[i], distance );
      if( mat && (thickness > 0.0) )
        mu_x += GammaInteractionCalc::transmition_coefficient_material( mat, energies[i], thickness );
      dose += intensities[i] * std::exp( -mu_x ) * DoseCalc::gamma_dose( energies[i] );
    }
    return dose / (4.0 * PhysicalUnits::pi * distance * distance);
  }

  double material_dose( const std::vector<float> &energies,
                        const std::vector<float> &intensities,
                        const std::shared_ptr<const Material> &mat,
                        const double thickness,
                        const double distance )
  {
    const GadrasShieldScatter * const scatter = get_scatter();
    return DoseCalc::gamma_dose_with_shielding( energies, intensities,
                                    DoseCalc::ShieldMaterial::from_material( *mat ),
                                    static_cast<float>( thickness * mat->density ),
                                    static_cast<float>( distance ), *scatter );
  }

  double unshielded_dose( const std::vector<float> &energies,
                          const std::vector<float> &intensities,
                          const double distance )
  {
    const GadrasShieldScatter * const scatter = get_scatter();
    return DoseCalc::gamma_dose_with_shielding( energies, intensities, 0.0f, 26.0f,
                                                static_cast<float>( distance ), *scatter );
  }
}//namespace


// DoseCalc keeps its own copy of the air and of the by-element attenuation sum
// (so it does not depend on GammaInteractionCalc); they must agree with what the
// Activity/Shielding fit uses.
BOOST_AUTO_TEST_CASE( AttenuationMatchesGammaInteractionCalc )
{
  (void)get_scatter();

  const double energies[] = { 10.0, 26.3, 59.5, 69.0, 70.0, 81.0, 88.5, 103.2, 115.0, 116.5,
                              186.0, 356.0, 661.7, 1332.5, 2614.5, 6000.0 };

  for( const double energy : energies )
  {
    for( const double distance : { 1.0*PhysicalUnits::cm, 100.0*PhysicalUnits::cm, 3000.0*PhysicalUnits::cm } )
    {
      const double expected = std::exp( -GammaInteractionCalc::transmission_coefficient_air( energy, distance ) );
      const double computed = DoseCalc::air_transmission( static_cast<float>(energy), static_cast<float>(distance) );
      BOOST_CHECK_MESSAGE( std::abs( computed - expected ) <= 1.0E-6 * expected,
                           "Air transmission at " << energy << " keV over "
                           << PhysicalUnits::printToBestLengthUnits( distance ) << ": DoseCalc gives "
                           << computed << ", GammaInteractionCalc " << expected );
    }

    for( const std::string name : { "Pb", "W", "U", "Fe", "Water", "Concrete", "Polyethylene" } )
    {
      const std::shared_ptr<const Material> mat = get_material( name );
      const DoseCalc::ShieldMaterial shield = DoseCalc::ShieldMaterial::from_material( *mat );
      const double expected = GammaInteractionCalc::transmition_length_coefficient( mat.get(), energy ) / mat->density;
      const double computed = shield.mass_attenuation_coefficient( static_cast<float>(energy) );
      BOOST_CHECK_MESSAGE( std::abs( computed - expected ) <= 1.0E-6 * expected,
                           name << " mu/rho at " << energy << " keV: DoseCalc gives " << computed
                           << ", GammaInteractionCalc " << expected );
      BOOST_CHECK_CLOSE( shield.effective_atomic_number(), mat->massWeightedAtomicNumber(), 1.0E-4 );
    }
  }

  // Hydrogen goes to the scatter table by mass fraction: 2*1.008/18.015 for water
  const DoseCalc::ShieldMaterial water = DoseCalc::ShieldMaterial::from_material( *get_material( "Water" ) );
  BOOST_CHECK_CLOSE( water.hydrogen_mass_fraction(), 0.1119f, 1.0 );
  BOOST_CHECK_EQUAL( DoseCalc::ShieldMaterial::generic( 7.2f ).hydrogen_mass_fraction(), 0.0f );
}//BOOST_AUTO_TEST_CASE( AttenuationMatchesGammaInteractionCalc )


// A fixed shield's transmission must not depend on where you stand, beyond the
// air between it and you.  For each case, at 10 cm, 1 m and 5 m:
//   r(d) = [D_shielded(d) / D_unshielded(d)] / [N_shielded(d) / N_unshielded(d)]
// is the broad-beam shield transmission over the narrow-beam one, so the air's
// attenuation of each line cancels.  All cases are below, or just above, a K
// edge of the shield, where lead's buildup is only 1.02-1.23 out to 20 mfp
// (NUREG/CR-5740), so r must sit just above 1 and stay put.  (What is left of
// the air is its buildup, which differs between the shielded and unshielded
// spectra: up to ~3% at 5 m here.)  The merged-Z model gave r = 0.012-2.6 for
// Xe-133 and Am-241 behind 1 mm of Pb.
BOOST_AUTO_TEST_CASE( ShieldTransmissionIndependentOfDistance )
{
  struct Case { std::string nuclide; std::string material; double thickness_mm; };
  const Case cases[] = {
    { "Xe133", "Pb", 1.0 },   // 81 keV: between the W and Pb K edges
    { "Am241", "Pb", 1.0 },   // 59.5 keV: below both
    { "Xe133", "W",  0.5 },   // 81 keV: just above the W K edge
    { "Am241", "W",  0.5 },   // 59.5 keV: below the W K edge
    { "Xe133", "U",  0.5 },   // below the U K edge (115.6 keV)
    { "Sm153", "U",  0.5 },   // 103 keV: just below the U K edge
  };

  const double distances[] = { 10.0*PhysicalUnits::cm, 100.0*PhysicalUnits::cm, 500.0*PhysicalUnits::cm };

  for( const Case &c : cases )
  {
    std::vector<float> energies, intensities;
    build_default_age_photons( c.nuclide, energies, intensities );
    const std::shared_ptr<const Material> mat = get_material( c.material );
    const double thickness = c.thickness_mm * PhysicalUnits::mm;

    double r_min = std::numeric_limits<double>::max(), r_max = 0.0;
    for( const double d : distances )
    {
      const double broad = material_dose( energies, intensities, mat, thickness, d );
      const double narrow = narrow_beam_dose( energies, intensities, mat.get(), thickness, d );
      const double r = (broad / unshielded_dose( energies, intensities, d ))
                       / (narrow / narrow_beam_dose( energies, intensities, nullptr, 0.0, d ));

      BOOST_TEST_MESSAGE( c.nuclide << " behind " << c.thickness_mm << " mm " << c.material
                          << " at " << PhysicalUnits::printToBestLengthUnits( d )
                          << ": broad/narrow dose " << (broad / narrow)
                          << ", broad/narrow shield transmission " << r );

      // Broad beam can not be below narrow beam: what reaches you is the
      //  uncollided photons plus whatever scatters to you.
      BOOST_CHECK_MESSAGE( broad >= narrow*(1.0 - 1.0E-6),
                           c.nuclide << " behind " << c.thickness_mm << " mm " << c.material
                           << " at " << PhysicalUnits::printToBestLengthUnits( d )
                           << ": broad-beam dose " << broad << " is below narrow-beam " << narrow );

      BOOST_CHECK_MESSAGE( (r > 0.97) && (r < 1.25),
                           c.nuclide << " behind " << c.thickness_mm << " mm " << c.material
                           << " at " << PhysicalUnits::printToBestLengthUnits( d )
                           << ": broad/narrow shield transmission " << r << " is outside [0.97, 1.25]" );

      r_min = std::min( r_min, r );
      r_max = std::max( r_max, r );
    }//for( const double d : distances )

    BOOST_CHECK_MESSAGE( r_max <= 1.05*r_min,
                         c.nuclide << " behind " << c.thickness_mm << " mm " << c.material
                         << ": broad/narrow shield transmission changes with distance, from "
                         << r_min << " to " << r_max );
  }//for( const Case &c : cases )
}//BOOST_AUTO_TEST_CASE( ShieldTransmissionIndependentOfDistance )


// Broad beam must not fall below narrow beam behind Pb, W and U, at thin and
// moderate thicknesses, for a spread of nuclides - and the buildup must stay
// modest at these thicknesses (it reaches 1.45 for Pb, 1.77 for W and 1.58 for U
// at 2 cm and 1 m, for the 47 shielding nuclides of the health-physics tables).
// Over those nuclides, 0.1-20 mm and 10 cm-5 m, the merged-Z model put 145 of
// 3384 cases below narrow beam, and 101 more than twice above it.
BOOST_AUTO_TEST_CASE( BroadBeamNotBelowNarrowBeamScan )
{
  const std::string nuclides[] = { "Am241", "Xe133", "Tl201", "Sm153", "Yb169", "Ba133",
                                   "Co57", "I131", "Ir192", "Cs137", "Co60", "Eu152" };
  const std::string materials[] = { "Pb", "W", "U" };
  const double thicknesses_mm[] = { 0.1, 0.5, 1.0, 2.0, 5.0, 10.0 };
  const double distance = 100.0 * PhysicalUnits::cm;

  for( const std::string &nuclide : nuclides )
  {
    std::vector<float> energies, intensities;
    build_default_age_photons( nuclide, energies, intensities );

    for( const std::string &material : materials )
    {
      const std::shared_ptr<const Material> mat = get_material( material );
      double max_buildup = 0.0;

      for( const double t_mm : thicknesses_mm )
      {
        const double thickness = t_mm * PhysicalUnits::mm;
        const double broad = material_dose( energies, intensities, mat, thickness, distance );
        const double narrow = narrow_beam_dose( energies, intensities, mat.get(), thickness, distance );
        BOOST_REQUIRE( narrow > 0.0 );
        const double buildup = broad / narrow;
        max_buildup = std::max( max_buildup, buildup );

        BOOST_CHECK_MESSAGE( (buildup >= 1.0 - 1.0E-6) && (buildup < 2.0),
                             nuclide << " behind " << t_mm << " mm " << material
                             << " at 1 m: broad/narrow dose " << buildup << " is outside [1, 2)" );
      }//for( const double t_mm : thicknesses_mm )

      BOOST_TEST_MESSAGE( nuclide << " behind " << material << ": max broad/narrow "
                          << max_buildup << " (0.1 to 10 mm, 1 m)" );
    }//for( const std::string &material : materials )
  }//for( const std::string &nuclide : nuclides )
}//BOOST_AUTO_TEST_CASE( BroadBeamNotBelowNarrowBeamScan )


// A pure-element material and a generic shield of the same atomic number must
// give the same dose: fractional-Z interpolation is exact at an integer Z, and
// neither carries hydrogen.
BOOST_AUTO_TEST_CASE( PureElementMaterialMatchesGeneric )
{
  const GadrasShieldScatter * const scatter = get_scatter();

  for( const std::string nuclide : { "Cs137", "Am241", "Ba133" } )
  {
    std::vector<float> energies, intensities;
    build_default_age_photons( nuclide, energies, intensities );

    for( const std::pair<std::string,float> &mat_z : { std::make_pair( std::string("Fe"), 26.0f ),
                                                        std::make_pair( std::string("Pb"), 82.0f ) } )
    {
      const std::shared_ptr<const Material> mat = get_material( mat_z.first );
      BOOST_REQUIRE_CLOSE( mat->massWeightedAtomicNumber(), mat_z.second, 1.0E-4 );

      const float ad = static_cast<float>( 2.0 * PhysicalUnits::g / PhysicalUnits::cm2 );
      const float distance = static_cast<float>( 100.0 * PhysicalUnits::cm );
      const double from_mat = DoseCalc::gamma_dose_with_shielding( energies, intensities,
                                  DoseCalc::ShieldMaterial::from_material( *mat ), ad, distance, *scatter );
      const double generic = DoseCalc::gamma_dose_with_shielding( energies, intensities,
                                  ad, mat_z.second, distance, *scatter );

      BOOST_CHECK_MESSAGE( std::abs( from_mat - generic ) <= 1.0E-4 * generic,
                           nuclide << " behind 2 g/cm2 " << mat_z.first << ": material gives "
                           << from_mat << ", generic Z=" << mat_z.second << " gives " << generic );
    }
  }
}//BOOST_AUTO_TEST_CASE( PureElementMaterialMatchesGeneric )


// fit_areal_density with a real material recovers the thickness the forward
// model was run with - here in the 60-88 keV region the merged-Z model got wrong.
BOOST_AUTO_TEST_CASE( FitAd_Material_Pb )
{
  const GadrasShieldScatter * const scatter = get_scatter();
  const std::shared_ptr<const Material> pb = get_material( "Pb" );
  const DoseCalc::ShieldMaterial shield = DoseCalc::ShieldMaterial::from_material( *pb );

  for( const std::string nuclide : { "Xe133", "Am241" } )
  {
    std::vector<float> energies, intensities;
    build_default_age_photons( nuclide, energies, intensities );

    for( const double distance : { 10.0*PhysicalUnits::cm, 100.0*PhysicalUnits::cm, 500.0*PhysicalUnits::cm } )
    {
      const double input_ad = 0.1 * PhysicalUnits::cm * pb->density;  // 1 mm of Pb
      const double target = DoseCalc::gamma_dose_with_shielding( energies, intensities, shield,
                                    static_cast<float>( input_ad ), static_cast<float>( distance ), *scatter );
      double fit_ad = 0.0;
      BOOST_REQUIRE_NO_THROW( fit_ad = DoseCalc::fit_areal_density( energies, intensities, shield,
                                                                    target, distance, *scatter ) );
      BOOST_CHECK_MESSAGE( std::abs( fit_ad - input_ad ) <= 0.005 * input_ad,
                           nuclide << " at " << PhysicalUnits::printToBestLengthUnits( distance )
                           << ": fit " << fit_ad / (PhysicalUnits::g/PhysicalUnits::cm2)
                           << " g/cm2 of Pb, expected " << input_ad / (PhysicalUnits::g/PhysicalUnits::cm2) );
    }
  }
}//BOOST_AUTO_TEST_CASE( FitAd_Material_Pb )


// The scatter table's hydrogen axis stops at about polyethylene (0.144 by
// mass).  Extrapolated past it, 20 g/cm2 of pure hydrogen put Cs-137's dose at
// 1 m 19 times ABOVE the unshielded dose, and methane's buildup behind 60 g/cm2
// was 3.6 times polyethylene's for Tc-99m.  Held at the table's edge at the same
// areal density instead, pure hydrogen's buildup came out 2-4.6 times too low,
// since it has 1.74 times the electrons per gram.  A hydrogen-richer material is
// now scattered like the table's hydrogen-richest mixture at the areal density
// holding the same electrons per cm2; so its buildup lies between
// polyethylene's at the same areal density and at 1.74 times it, and pure
// hydrogen tracks the latter.  Deuterium is not ordinary hydrogen for the table
// (one electron per two nucleons), so it must not count toward the hydrogen
// fraction.
BOOST_AUTO_TEST_CASE( HydrogenRichMaterialsBounded )
{
  const GadrasShieldScatter * const scatter = get_scatter();
  BOOST_CHECK( scatter->maxHydrogenMassFraction() > 0.1 && scatter->maxHydrogenMassFraction() < 0.2 );

  const std::shared_ptr<const Material> poly = get_material( "Polyethylene" );
  const std::string hydrogen_rich[] = { "H (hydrogen)", "methane", "propane", "paraffin" };
  const double distance = 100.0 * PhysicalUnits::cm;
  const double pure_h_electron_ratio = 1.737;

  auto buildup = [&]( const std::vector<float> &energies, const std::vector<float> &intensities,
                      const std::shared_ptr<const Material> &mat, const double ad ) -> double {
    const double thickness = ad / mat->density;
    return material_dose( energies, intensities, mat, thickness, distance )
           / narrow_beam_dose( energies, intensities, mat.get(), thickness, distance );
  };

  for( const std::string nuclide : { "Cs137", "Tc99m", "Co60" } )
  {
    std::vector<float> energies, intensities;
    build_default_age_photons( nuclide, energies, intensities );
    const double unshielded = unshielded_dose( energies, intensities, distance );

    for( const double ad_g_cm2 : { 5.0, 20.0, 60.0 } )
    {
      const double ad = ad_g_cm2 * PhysicalUnits::g / PhysicalUnits::cm2;
      const double poly_same_ad = buildup( energies, intensities, poly, ad );
      const double poly_same_electrons = buildup( energies, intensities, poly, pure_h_electron_ratio * ad );

      for( const std::string &name : hydrogen_rich )
      {
        const std::shared_ptr<const Material> mat = get_material( name );
        const double thickness = ad / mat->density;
        const double broad = material_dose( energies, intensities, mat, thickness, distance );
        const double b = buildup( energies, intensities, mat, ad );

        BOOST_CHECK_MESSAGE( broad <= 1.0001 * unshielded,
                             nuclide << " behind " << ad_g_cm2 << " g/cm2 of " << name
                             << ": shielded dose " << broad << " is above the unshielded " << unshielded );
        BOOST_CHECK_MESSAGE( (b >= 0.95 * poly_same_ad) && (b <= 1.15 * poly_same_electrons),
                             nuclide << " behind " << ad_g_cm2 << " g/cm2 of " << name
                             << ": broad/narrow " << b << ", polyethylene's is " << poly_same_ad
                             << " at the same areal density and " << poly_same_electrons
                             << " at " << pure_h_electron_ratio << " times it" );

        if( name == "H (hydrogen)" )
          BOOST_CHECK_MESSAGE( std::abs( b - poly_same_electrons ) <= 0.15 * poly_same_electrons,
                               nuclide << " behind " << ad_g_cm2 << " g/cm2 of hydrogen: broad/narrow "
                               << b << ", polyethylene's at the same electrons per cm2 is "
                               << poly_same_electrons );
      }//for( const std::string &name : hydrogen_rich )
    }//for( const double ad_g_cm2 : { 5.0, 20.0, 60.0 } )
  }//for( const std::string nuclide : { "Cs137", "Tc99m", "Co60" } )

  const DoseCalc::ShieldMaterial lid = DoseCalc::ShieldMaterial::from_material( *get_material( "Lithium deuteride (nat. Li)" ) );
  const DoseCalc::ShieldMaterial lih = DoseCalc::ShieldMaterial::from_material( *get_material( "Lithium hydride (nat. Li)" ) );
  BOOST_CHECK_EQUAL( lid.hydrogen_mass_fraction(), 0.0f );
  BOOST_CHECK_CLOSE( lih.hydrogen_mass_fraction(), 0.127f, 1.0 );
}//BOOST_AUTO_TEST_CASE( HydrogenRichMaterialsBounded )


// A shield of zero areal density is no shield, whatever it is made of.  The
// "void" material has no elements, so its atomic number is zero; that used to
// make the calculate_dose LLM tool throw even with no thickness, and the Simple
// Activity tool silently drop its dose.  With areal density it is still an error.
BOOST_AUTO_TEST_CASE( ZeroArealDensityShieldIsNoShield )
{
  const GadrasShieldScatter * const scatter = get_scatter();
  std::vector<float> energies, intensities;
  build_default_age_photons( "Cs137", energies, intensities );
  const float distance = static_cast<float>( 100.0 * PhysicalUnits::cm );
  const float one_g_cm2 = static_cast<float>( PhysicalUnits::g / PhysicalUnits::cm2 );
  const double unshielded = unshielded_dose( energies, intensities, distance );

  const DoseCalc::ShieldMaterial void_shield = DoseCalc::ShieldMaterial::from_material( *get_material( "void" ) );
  BOOST_CHECK( void_shield.is_generic() );
  BOOST_CHECK_EQUAL( void_shield.effective_atomic_number(), 0.0f );

  double dose = 0.0;
  BOOST_REQUIRE_NO_THROW( dose = DoseCalc::gamma_dose_with_shielding( energies, intensities, void_shield,
                                                                      0.0f, distance, *scatter ) );
  BOOST_CHECK_CLOSE( dose, unshielded, 1.0E-6 );

  BOOST_REQUIRE_NO_THROW( dose = DoseCalc::gamma_dose_with_shielding( energies, intensities, 0.0f, 0.0f,
                                                                      distance, *scatter ) );
  BOOST_CHECK_CLOSE( dose, unshielded, 1.0E-6 );

  BOOST_CHECK_THROW( DoseCalc::gamma_dose_with_shielding( energies, intensities, void_shield, one_g_cm2,
                                                          distance, *scatter ), std::runtime_error );
  BOOST_CHECK_THROW( DoseCalc::gamma_dose_with_shielding( energies, intensities, one_g_cm2, 0.0f,
                                                          distance, *scatter ), std::runtime_error );
  BOOST_CHECK_THROW( DoseCalc::gamma_dose_with_shielding( energies, intensities, one_g_cm2, 120.0f,
                                                          distance, *scatter ), std::runtime_error );

  // Solving for a thickness of something with no atomic number is still an error.
  BOOST_CHECK_THROW( DoseCalc::fit_areal_density( energies, intensities, void_shield, 0.5*unshielded,
                                                  distance, *scatter ), std::runtime_error );
}//BOOST_AUTO_TEST_CASE( ZeroArealDensityShieldIsNoShield )


// Lighter than carbon, the table's lightest element: scattered like carbon, not
// extrapolated.  Extrapolated, beryllium's buildup behind 20 g/cm2 was ~4 times
// carbon's for 60 keV photons, and lithium's ~14 times - though below carbon
// photoabsorption is small and these have fewer electrons per gram.  Lithium
// hydride's lithium is carbon-like too, with its hydrogen on top, so it is
// bounded by polyethylene.
BOOST_AUTO_TEST_CASE( LowZMaterialsBounded )
{
  const std::shared_ptr<const Material> carbon = get_material( "C (carbon)" );
  const std::shared_ptr<const Material> poly = get_material( "Polyethylene" );
  const double distance = 100.0 * PhysicalUnits::cm;

  auto buildup = [&]( const std::vector<float> &energies, const std::vector<float> &intensities,
                      const std::shared_ptr<const Material> &mat, const double ad ) -> double {
    const double thickness = ad / mat->density;
    return material_dose( energies, intensities, mat, thickness, distance )
           / narrow_beam_dose( energies, intensities, mat.get(), thickness, distance );
  };

  for( const std::string nuclide : { "Am241", "Tc99m", "Cs137" } )
  {
    std::vector<float> energies, intensities;
    build_default_age_photons( nuclide, energies, intensities );

    for( const double ad_g_cm2 : { 5.0, 20.0, 60.0 } )
    {
      const double ad = ad_g_cm2 * PhysicalUnits::g / PhysicalUnits::cm2;
      const double carbon_buildup = buildup( energies, intensities, carbon, ad );
      const double poly_buildup = buildup( energies, intensities, poly, ad );

      for( const std::string name : { "Li (lithium)", "Be (beryllium)", "B (boron)", "Lithium hydride (nat. Li)" } )
      {
        const std::shared_ptr<const Material> mat = get_material( name );
        const bool has_hydrogen = (DoseCalc::ShieldMaterial::from_material( *mat ).hydrogen_mass_fraction() > 0.0f);
        const double reference = has_hydrogen ? poly_buildup : carbon_buildup;
        const double b = buildup( energies, intensities, mat, ad );
        BOOST_CHECK_MESSAGE( (b >= 1.0 - 1.0E-6) && (b <= 1.25 * reference),
                             nuclide << " behind " << ad_g_cm2 << " g/cm2 of " << name
                             << ": broad/narrow " << b << ", reference (carbon or polyethylene) "
                             << reference );
      }
    }//for( const double ad_g_cm2 : { 5.0, 20.0, 60.0 } )
  }//for( const std::string nuclide : { "Am241", "Tc99m", "Cs137" } )
}//BOOST_AUTO_TEST_CASE( LowZMaterialsBounded )


// ------------------------------------------------------------------------
// Dose-formatting checks. printToBestEquivalentDoseRateUnits uses snprintf
// with %.2f, whose trailing-zero behaviour can vary between platforms; the
// values below were chosen so the formatted output is platform-stable.
// ------------------------------------------------------------------------

namespace
{
  void check_print_dose( const double dose_rate_value, const string &expected, const bool use_sv )
  {
    const double scale = use_sv ? PhysicalUnits::sievert : PhysicalUnits::rem;
    const double dose_in_internal = dose_rate_value * scale / PhysicalUnits::hour;
    const string actual = PhysicalUnits::printToBestEquivalentDoseRateUnits( dose_in_internal, 2, use_sv );
    BOOST_CHECK_EQUAL( actual, expected );
  }
}

BOOST_AUTO_TEST_CASE( PrintDose_Sv_Whole )
{
  check_print_dose( 1.234, "1.23 sv/hr", true );
}

BOOST_AUTO_TEST_CASE( PrintDose_Rem_Whole )
{
  check_print_dose( 1.234, "1.23 rem/hr", false );
}

BOOST_AUTO_TEST_CASE( PrintDose_Sv_RoundUp )
{
  check_print_dose( 8.236, "8.24 sv/hr", true );
}

BOOST_AUTO_TEST_CASE( PrintDose_Sv_Nano )
{
  check_print_dose( 8.23688E-7, "823.69 nsv/hr", true );
}

BOOST_AUTO_TEST_CASE( PrintDose_Sv_Micro )
{
  check_print_dose( 8.23688E-5, "82.37 usv/hr", true );
}

BOOST_AUTO_TEST_CASE( PrintDose_Sv_Milli )
{
  check_print_dose( 8.23688E-2, "82.37 msv/hr", true );
}

BOOST_AUTO_TEST_CASE( PrintDose_Sv_Hundreds )
{
  check_print_dose( 8.23688E2, "823.69 sv/hr", true );
}

BOOST_AUTO_TEST_CASE( PrintDose_Sv_Kilo )
{
  check_print_dose( 8.23688E5, "823.69 ksv/hr", true );
}

BOOST_AUTO_TEST_CASE( PrintDose_Sv_Mega )
{
  check_print_dose( 8.23688E6, "8.24 Msv/hr", true );
}


/** The activity units of the Dose Calc tool: the ones it opens with, and that a URL (also used for undo and redo) and a typed
 in activity give the right ones. */
BOOST_AUTO_TEST_CASE( ToolActivityUnits )
{
  get_scatter();  //sets the data directory
  BOOST_REQUIRE_NO_THROW( MaterialDB::initialize() );
  
  Wt::Test::WTestEnvironment env( "", "", Wt::EntryPointType::Application );
  env.setAppRoot( SpecUtils::lexically_normalize_path( SpecUtils::append_path( InterSpec::staticDataDirectory(), ".." ) ) );
  InterSpecApp * const app = new InterSpecApp( env );
  Wt::WApplication::UpdateLock lock( app );
  InterSpec * const interspec = app->viewer();
  BOOST_REQUIRE( interspec );
  
  struct Access : public DoseCalcWidget
  {
    /** The name of the selected unit, as it is on screen. */
    static string activity_unit( const DoseCalcWidget *tool ){ return (tool->*(&Access::m_activityEnterUnits))->currentText().toUTF8(); }
  };//struct Access
  
  const string mu = "\xCE\xBC";
  const auto field = []( const string &url, const string &key ) -> string {
    const size_t start = url.find( "&" + key + "=" );
    BOOST_REQUIRE_MESSAGE( start != string::npos, "No " << key << " in " << url );
    const size_t val_start = start + key.size() + 2;
    return url.substr( val_start, url.find( '&', val_start ) - val_start );
  };
  
  // What the tool opens with
  for( const bool use_bq : { true, false } )
  {
    UserPreferences::setPreferenceValue<bool>( "DisplayBecquerel", use_bq, interspec );
    DoseCalcWidget * const tool = app->root()->addNew<DoseCalcWidget>( interspec );
    BOOST_REQUIRE_NO_THROW( tool->handleAppUrl( "dose", "VER=1&NUC=Cs137&AGE=20 y&DIST=100 cm" ) );
    BOOST_CHECK_EQUAL( Access::activity_unit( tool ), (use_bq ? string("MBq") : (mu + "Ci")) );
  }
  
  DoseCalcWidget * const tool = app->root()->addNew<DoseCalcWidget>( interspec );
  const auto url_with = []( const string &activity, const string &unit ) -> string {
    return "VER=1&NUC=Cs137&AGE=20 y&ACT=" + activity + "&ACTINUNIT=" + unit + "&ACTOUTUNIT=curies"
           "&DOSE=100&DOSEINUNIT=mR/hr&DOSEOUTUNIT=rem/hr&DIST=100 cm";
  };
  
  // "mBq" and "MBq" only differ by case
  for( const PhysicalUnits::UnitNameValuePair &unit : PhysicalUnits::sm_activityUnitHtmlNameValues )
  {
    string name = unit.first;
    SpecUtils::ireplace_all( name, "&mu;", mu.c_str() );
    BOOST_REQUIRE_NO_THROW( tool->handleAppUrl( "dose", url_with( "5", name ) ) );
    BOOST_CHECK_EQUAL( Access::activity_unit( tool ), name );
    
    // The link that is written now gives the same unit
    const string url = tool->encodeStateToUrl();
    BOOST_REQUIRE_NO_THROW( tool->handleAppUrl( "dose", url_with( "5", (name == "ci") ? "bq" : "ci" ) ) );
    BOOST_REQUIRE_NO_THROW( tool->handleAppUrl( "dose", url.substr( url.find('?') + 1 ) ) );
    BOOST_CHECK_EQUAL( Access::activity_unit( tool ), name );
  }
  
  // The case is not important, unless there is no telling which unit is meant
  BOOST_REQUIRE_NO_THROW( tool->handleAppUrl( "dose", url_with( "5", "GBQ" ) ) );
  BOOST_CHECK_EQUAL( Access::activity_unit( tool ), "GBq" );
  BOOST_CHECK_THROW( tool->handleAppUrl( "dose", url_with( "5", "MBQ" ) ), std::exception );
  
  // Typed in activities, with units; the text is split into the number, and the unit menu
  struct Case{ string text, number, unit; };
  for( const Case &c : { Case{"5 becquerel","5","bq"}, Case{"5 kilo-becquerel","5","kBq"}, Case{"5 microbq","5",mu + "Bq"},
                         Case{"5 MBq","5","MBq"}, Case{"5 curie","5","ci"}, Case{"5 microcurie","5",mu + "Ci"} } )
  {
    BOOST_TEST_CONTEXT( c.text )
    {
      BOOST_REQUIRE_NO_THROW( tool->handleAppUrl( "dose", url_with( c.text, "ci" ) ) );
      const string url = tool->encodeStateToUrl();
      BOOST_CHECK_EQUAL( field( url, "ACT" ), c.number );
      BOOST_CHECK_EQUAL( Access::activity_unit( tool ), c.unit );
    }
  }
}//BOOST_AUTO_TEST_CASE( ToolActivityUnits )


/** The units in a link do not depend on capital letters: "mBq" and "MBq" are "milliBq" and "megaBq".  This also goes for undo and redo, which use
 the same text; the names on screen, and links that were written before, stay as they are. */
BOOST_AUTO_TEST_CASE( LinkUnitsWithoutCapitals )
{
  get_scatter();  //sets the data directory
  BOOST_REQUIRE_NO_THROW( MaterialDB::initialize() );

  Wt::Test::WTestEnvironment env( "", "", Wt::EntryPointType::Application );
  env.setAppRoot( SpecUtils::lexically_normalize_path( SpecUtils::append_path( InterSpec::staticDataDirectory(), ".." ) ) );
  InterSpecApp * const app = new InterSpecApp( env );
  Wt::WApplication::UpdateLock lock( app );
  BOOST_REQUIRE( app->viewer() );
  DoseCalcWidget * const tool = app->root()->addNew<DoseCalcWidget>( app->viewer() );

  struct Access : public DoseCalcWidget
  {
    static Wt::WComboBox *activity_units( DoseCalcWidget *tool ){ return tool->*(&Access::m_activityEnterUnits); }
    static Wt::WComboBox *dose_units( DoseCalcWidget *tool ){ return tool->*(&Access::m_doseEnterUnits); }
    static string answer_units( DoseCalcWidget *tool )
    {
      return (tool->*(&Access::m_activityAnswerUnits))->currentText().toUTF8() + ", " + (tool->*(&Access::m_doseAnswerUnits))->currentText().toUTF8();
    }
  };//struct Access

  const auto field = []( const string &url, const string &key ) -> string {
    const size_t start = url.find( "&" + key + "=" );
    BOOST_REQUIRE_MESSAGE( start != string::npos, "No " << key << " in " << url );
    const size_t val_start = start + key.size() + 2;
    return url.substr( val_start, url.find( '&', val_start ) - val_start );
  };
  const auto url_with = []( const string &act_unit, const string &dose_unit ) -> string {
    return "VER=1&NUC=Cs137&AGE=20 y&ACT=5&ACTINUNIT=" + act_unit + "&ACTOUTUNIT=becquerels&DOSE=100&DOSEINUNIT=" + dose_unit
           + "&DOSEOUTUNIT=sievert/hr&DIST=100 cm";
  };
  const auto menu_texts = []( const Wt::WComboBox *menu ) -> vector<string> {
    vector<string> answer;
    for( int i = 0; i < menu->count(); ++i )
      answer.push_back( menu->itemText(i).toUTF8() );
    return answer;
  };

  // On screen, and in the links of released versions, which have to stay readable
  const string mu = "\xCE\xBC";
  const vector<string> act_units = menu_texts( Access::activity_units( tool ) ), dose_units = menu_texts( Access::dose_units( tool ) );
  BOOST_REQUIRE( act_units == vector<string>( { mu + "Bq", "mBq", "bq", "kBq", "MBq", "GBq", "TBq", "fCi", "pCi", "nCi", mu + "Ci", "mCi", "ci" } ) );
  BOOST_REQUIRE( dose_units == vector<string>( { mu + "R/hr", "mR/hr", "R/hr", mu + "Sv/hr", "mSv/hr", "Sv/hr" } ) );

  // In a new link; the units that can not be confused stay the same, so released versions can read those
  const vector<string> act_link = { "microBq", "milliBq", "bq", "kBq", "megaBq", "GBq", "TBq", "fCi", "pCi", "nCi", "microCi", "milliCi", "ci" };
  const vector<string> dose_link = { "microR/hr", "milliR/hr", "R/hr", "microSv/hr", "milliSv/hr", "Sv/hr" };

  for( const bool is_act : { true, false } )
  {
    const vector<string> &units = is_act ? act_units : dose_units, &expected = is_act ? act_link : dose_link;
    Wt::WComboBox * const menu = is_act ? Access::activity_units( tool ) : Access::dose_units( tool );
    const string key = is_act ? "ACTINUNIT" : "DOSEINUNIT";

    // Loads a link with the unit, and returns what is then selected, or a negative number if the link is refused
    const auto load = [&]( const string &unit ) -> int {
      menu->setCurrentIndex( (unit == units.front()) ? 1 : 0 );
      try
      {
        tool->handleAppUrl( "dose", is_act ? url_with( unit, "R/hr" ) : url_with( "bq", unit ) );
      }catch( std::exception & )
      {
        return -1;
      }
      BOOST_CHECK_EQUAL( Access::answer_units( tool ), "becquerels, sievert/hr" );
      return menu->currentIndex();
    };//load

    for( size_t i = 0; i < units.size(); ++i )
    {
      BOOST_TEST_CONTEXT( "Unit '" << units[i] << "'" )
      {
        const int index = static_cast<int>( i );
        BOOST_CHECK_EQUAL( load( units[i] ), index );

        const string link_unit = field( tool->encodeStateToUrl(), key );
        BOOST_CHECK_EQUAL( link_unit, expected[i] );
        BOOST_CHECK_EQUAL( menu->currentText().toUTF8(), units[i] );  //on screen it is as before
        BOOST_CHECK_EQUAL( load( link_unit ), index );
        BOOST_CHECK_EQUAL( load( SpecUtils::to_lower_ascii_copy( link_unit ) ), index );
        string upper = link_unit;
        SpecUtils::to_upper_ascii( upper );
        BOOST_CHECK_EQUAL( load( upper ), index );

        // Released versions take the first unit that is the same without regard to case, and refuse the link if there is none
        int released = -1;
        for( size_t j = 0; (released < 0) && (j < units.size()); ++j )
          released = SpecUtils::iequals_ascii( units[j], link_unit ) ? static_cast<int>(j) : -1;
        const string released_unit = (released < 0) ? string("") : units[released];
        BOOST_CHECK_MESSAGE( released_unit.empty() || (released == index), "Version 1.0.14 reads '" << link_unit << "' as '" << released_unit << "'" );
      }//BOOST_TEST_CONTEXT
    }//for( size_t i = 0; i < units.size(); ++i )
  }//for( const bool is_act : { true, false } )

  // There is no mega-curie, and so on, to select, which should not become the milli one
  for( const char * const unit : { "MCi", "MCI" } )
    BOOST_CHECK_THROW( tool->handleAppUrl( "dose", url_with( unit, "R/hr" ) ), std::exception );
  for( const char * const unit : { "MSv/hr", "MR/hr" } )
    BOOST_CHECK_THROW( tool->handleAppUrl( "dose", url_with( "bq", unit ) ), std::exception );

  // The units of the answer are words already, that released versions can read
  tool->handleAppUrl( "dose", url_with( "bq", "R/hr" ) );
  BOOST_CHECK_EQUAL( field( tool->encodeStateToUrl(), "ACTOUTUNIT" ), "becquerels" );
  BOOST_CHECK_EQUAL( field( tool->encodeStateToUrl(), "DOSEOUTUNIT" ), "sievert/hr" );
}//BOOST_AUTO_TEST_CASE( LinkUnitsWithoutCapitals )


/** "1,500" may be entered for 1500, with a unit, or with the one of the menu.  What is saved, or put in a link, has to be read by versions of
 InterSpec that refuse the comma, and by users who mean a decimal one by it. */
BOOST_AUTO_TEST_CASE( ToolThousandsSeparator )
{
  get_scatter();  //sets the data directory
  BOOST_REQUIRE_NO_THROW( MaterialDB::initialize() );

  Wt::Test::WTestEnvironment env( "", "", Wt::EntryPointType::Application );
  env.setAppRoot( SpecUtils::lexically_normalize_path( SpecUtils::append_path( InterSpec::staticDataDirectory(), ".." ) ) );
  InterSpecApp * const app = new InterSpecApp( env );
  Wt::WApplication::UpdateLock lock( app );
  BOOST_REQUIRE( app->viewer() );
  DoseCalcWidget * const tool = app->root()->addNew<DoseCalcWidget>( app->viewer() );

  const auto field = []( const string &url, const string &key ) -> string {
    const size_t start = url.find( "&" + key + "=" );
    BOOST_REQUIRE_MESSAGE( start != string::npos, "No " << key << " in " << url );
    const size_t val_start = start + key.size() + 2;
    return url.substr( val_start, url.find( '&', val_start ) - val_start );
  };
  const auto state_with = [&]( const string &activity, const string &distance ) -> string {
    BOOST_CHECK_NO_THROW( tool->handleAppUrl( "dose", "VER=1&NUC=Cs137&AGE=20 y&ACT=" + activity + "&ACTINUNIT=\xCE\xBC" "Ci&ACTOUTUNIT=curies"
                                                      "&DOSE=100&DOSEINUNIT=mR/hr&DOSEOUTUNIT=rem/hr&DIST=" + distance ) );
    return tool->encodeStateToUrl();
  };
  const auto state_activity = [&]( const string &url ) -> double {
    double activity = -1.0;
    try{ activity = PhysicalUnits::stringToActivity( field( url, "ACT" ) + " " + field( url, "ACTINUNIT" ) ); }catch( std::exception & ){}
    return activity / PhysicalUnits::microCi;
  };

  const string plain_url = state_with( "1500 uCi", "1000 cm" );
  BOOST_REQUIRE_CLOSE( state_activity( plain_url ), 1500.0, 1.0E-4 );
  BOOST_REQUIRE_EQUAL( field( plain_url, "DIST" ), "1000 cm" );

  for( const char * const activity : { "1,500 uCi", "1,500" } )
  {
    state_with( "5", "100 cm" );
    BOOST_TEST_CONTEXT( "Activity '" << activity << "'" )
    {
      const string url = state_with( activity, "1,000 cm" );
      BOOST_CHECK_CLOSE( state_activity( url ), 1500.0, 1.0E-4 );
      BOOST_CHECK_MESSAGE( !SpecUtils::contains( field( url, "ACT" ), "," ), "The link has " << field( url, "ACT" ) );
      BOOST_CHECK_MESSAGE( !SpecUtils::contains( field( url, "DIST" ), "," ), "The link has " << field( url, "DIST" ) );
    }
  }//for( loop over activities )
}//BOOST_AUTO_TEST_CASE( ToolThousandsSeparator )


/** A distance without a unit is in cm.  That has to be shown when the field is left, also if the dose can not be calculated yet; and a
 blank distance stays blank, instead of becoming just the unit. */
BOOST_AUTO_TEST_CASE( ToolDistanceWithoutUnit )
{
  get_scatter();  //sets the data directory
  BOOST_REQUIRE_NO_THROW( MaterialDB::initialize() );

  Wt::Test::WTestEnvironment env( "", "", Wt::EntryPointType::Application );
  env.setAppRoot( SpecUtils::lexically_normalize_path( SpecUtils::append_path( InterSpec::staticDataDirectory(), ".." ) ) );
  InterSpecApp * const app = new InterSpecApp( env );
  Wt::WApplication::UpdateLock lock( app );
  BOOST_REQUIRE( app->viewer() );

  struct Access : public DoseCalcWidget
  {
    static Wt::WLineEdit *distance( DoseCalcWidget *tool ){ return tool->*(&Access::m_distanceEnter); }
  };//struct Access

  const string url_start = "VER=1&NUC=Cs137&AGE=20 y&ACTINUNIT=MBq&ACTOUTUNIT=MBq&DOSE=1&DOSEINUNIT=mR/hr&DOSEOUTUNIT=rem/hr&DIST=1 m";
  for( const string activity : { "&ACT=5", "" } )
  {
    for( const string shielding : { "", "&INSHIELD=&V=1&AN=26&AD=10" } )
    {
      BOOST_TEST_CONTEXT( "Activity '" << activity << "', shielding '" << shielding << "'" )
      {
        DoseCalcWidget * const tool = app->root()->addNew<DoseCalcWidget>( app->viewer() );
        BOOST_REQUIRE_NO_THROW( tool->handleAppUrl( "dose", url_start + activity + shielding ) );
        Wt::WLineEdit * const edit = Access::distance( tool );
        BOOST_REQUIRE_EQUAL( edit->text().toUTF8(), "1 m" );

        edit->setText( "25" );
        edit->changed().emit();
        edit->blurred().emit();
        BOOST_CHECK_EQUAL( edit->text().toUTF8(), "25 cm" );

        edit->setText( "30" );
        edit->enterPressed().emit();
        BOOST_CHECK_EQUAL( edit->text().toUTF8(), "30 cm" );

        edit->setText( "" );
        edit->changed().emit();
        edit->blurred().emit();
        BOOST_CHECK_EQUAL( edit->text().toUTF8(), "" );
      }//BOOST_TEST_CONTEXT
    }//for( loop over shielding )
  }//for( loop over activity )
}//BOOST_AUTO_TEST_CASE( ToolDistanceWithoutUnit )


/** The age in a link is in English, whatever the language of the one who made it, so anybody can use the link. */
BOOST_AUTO_TEST_CASE( LinkAgeInOtherLanguage )
{
  get_scatter();  //sets the data directory
  BOOST_REQUIRE_NO_THROW( MaterialDB::initialize() );

  Wt::Test::WTestEnvironment env( "", "", Wt::EntryPointType::Application );
  env.setAppRoot( SpecUtils::lexically_normalize_path( SpecUtils::append_path( InterSpec::staticDataDirectory(), ".." ) ) );
  InterSpecApp * const app = new InterSpecApp( env );
  Wt::WApplication::UpdateLock lock( app );
  BOOST_REQUIRE( app->viewer() );
  app->setLocale( Wt::WLocale( "fr" ) );

  DoseCalcWidget * const tool = app->root()->addNew<DoseCalcWidget>( app->viewer() );
  for( const string age : { "5 ans", "400 jours", "2.5 years" } )
  {
    BOOST_REQUIRE_NO_THROW( tool->handleAppUrl( "dose", "VER=1&NUC=Th232&ACT=5&ACTINUNIT=MBq&DIST=1 m&AGE=" + age ) );
    const string url = tool->encodeStateToUrl() + "&";
    const size_t start = url.find( "&AGE=" ) + 5;
    const string url_age = url.substr( start, url.find( '&', start ) - start );
    double english = -1.0;
    BOOST_CHECK_NO_THROW( english = PhysicalUnits::stringToTimeDuration( url_age ) );
    BOOST_CHECK_CLOSE( english, PhysicalUnitsLocalized::stringToTimeDuration( age ), 1.0E-3 );
    BOOST_CHECK_MESSAGE( (url_age == age) || (age != "2.5 years"), "An age in English is changed to '" << url_age << "'" );
  }
}//BOOST_AUTO_TEST_CASE( LinkAgeInOtherLanguage )


/** Undo and redo give back an age as it was typed, whatever the language; only the age in a link is changed to English. */
BOOST_AUTO_TEST_CASE( UndoKeepsAgeInOtherLanguage )
{
  get_scatter();  //sets the data directory
  BOOST_REQUIRE_NO_THROW( MaterialDB::initialize() );

  Wt::Test::WTestEnvironment env( "", "", Wt::EntryPointType::Application );
  env.setAppRoot( SpecUtils::lexically_normalize_path( SpecUtils::append_path( InterSpec::staticDataDirectory(), ".." ) ) );
  InterSpecApp * const app = new InterSpecApp( env );
  Wt::WApplication::UpdateLock lock( app );
  InterSpec * const viewer = app->viewer();
  BOOST_REQUIRE( viewer && viewer->undoRedoManager() );
  UndoRedoManager * const undo = viewer->undoRedoManager();
  app->setLocale( Wt::WLocale( "fr" ) );

  // There is only undo and redo with a foreground
  const string spec_path = SpecUtils::append_path( InterSpec::staticDataDirectory(),
                                                   "reference_spectra/Common_Field_Nuclides/Detective X/Br82_Unshielded.txt" );
  const auto foreground = make_shared<SpecMeas>();
  BOOST_REQUIRE( foreground->load_file( spec_path, SpecUtils::ParserType::Auto, spec_path ) && foreground->num_measurements() );
  viewer->setSpectrum( foreground, { foreground->measurement_at_index(0)->sample_number() }, SpecUtils::SpectrumType::Foreground, {} );

  struct Access : public DoseCalcWidget
  {
    static Wt::WLineEdit *distance( DoseCalcWidget *tool ){ return tool->*(&Access::m_distanceEnter); }
    static NuclideSourceEnter *source( DoseCalcWidget *tool ){ return tool->*(&Access::m_gammaSource); }
  };//struct Access

  const auto tool = [viewer]() -> DoseCalcWidget * {
    DoseCalcWindow * const window = viewer->showDoseTool();
    BOOST_REQUIRE( window && window->tool() );
    return window->tool();
  };//tool
  const auto shown = [&tool]() -> string {
    return Access::distance( tool() )->text().toUTF8() + ", " + Access::source( tool() )->nuclideAgeStr().toUTF8();
  };//shown

  for( const string age : { "400 jours", "5 ans", "0.5 demi-vie", "2.5 years" } )
  {
    BOOST_TEST_CONTEXT( "Age '" << age << "'" )
    {
      BOOST_REQUIRE_NO_THROW( tool()->handleAppUrl( "dose", "VER=1&NUC=Th232&ACT=5&ACTINUNIT=MBq&DIST=1 m&AGE=" + age ) );
      BOOST_REQUIRE_EQUAL( shown(), "1 m, " + age );
      undo->clearUndoRedu();

      Access::distance( tool() )->setText( "25" );
      Access::distance( tool() )->changed().emit();
      BOOST_REQUIRE_EQUAL( shown(), "25 cm, " + age );

      BOOST_REQUIRE( undo->canUndo() );
      undo->executeUndo();
      BOOST_CHECK_EQUAL( shown(), "1 m, " + age );
      BOOST_CHECK( !undo->canUndo() );
      BOOST_REQUIRE( undo->canRedo() );
      undo->executeRedo();
      BOOST_CHECK_EQUAL( shown(), "25 cm, " + age );

      // Closing the tool can be undone too
      viewer->deleteDoseCalcTool();
      BOOST_REQUIRE( undo->canUndo() );
      undo->executeUndo();
      BOOST_CHECK_EQUAL( shown(), "25 cm, " + age );

      // A link still has it in English
      const string url = tool()->encodeStateToUrl() + "&";
      const size_t start = url.find( "&AGE=" ) + 5;
      const string url_age = url.substr( start, url.find( '&', start ) - start );
      BOOST_CHECK_NO_THROW( PhysicalUnits::stringToTimeDurationPossibleHalfLife( url_age, 1.0 ) );
    }//BOOST_TEST_CONTEXT
  }//for( loop over ages )
}//BOOST_AUTO_TEST_CASE( UndoKeepsAgeInOtherLanguage )


// Released versions wrote a shielding thickness into links as it was typed, and used just the start of, e.g., "1 cm 50"
BOOST_AUTO_TEST_CASE( LinkWithOldShieldingThickness )
{
  get_scatter();  //sets the data directory
  BOOST_REQUIRE_NO_THROW( MaterialDB::initialize() );
  
  Wt::Test::WTestEnvironment env( "", "", Wt::EntryPointType::Application );
  env.setAppRoot( SpecUtils::lexically_normalize_path( SpecUtils::append_path( InterSpec::staticDataDirectory(), ".." ) ) );
  InterSpecApp * const app = new InterSpecApp( env );
  Wt::WApplication::UpdateLock lock( app );
  InterSpec * const interspec = app->viewer();
  BOOST_REQUIRE( interspec );
  
  DoseCalcWidget * const tool = app->root()->addNew<DoseCalcWidget>( interspec );
  const auto url_with = []( const string &thickness ) -> string {
    return "VER=1&NUC=Cs137&AGE=20 y&ACT=5&ACTINUNIT=MBq&DIST=1 m&INSHIELD=&V=1&G=S&D1=" + thickness
           + "&N=Fe (iron)&NTRACE=0&NSELF=0";
  };
  
  // The field must show the thickness that is used
  const pair<string,string> cases[] = { {"1 cm 50","1 cm"}, {"5 ft 10","1.524 m"}, {"2.5 cm","2.5 cm"}, {"1 ft 2 in","1 ft 2 in"} };
  for( const pair<string,string> &val : cases )
  {
    BOOST_TEST_CONTEXT( val.first )
    {
      BOOST_REQUIRE_NO_THROW( tool->handleAppUrl( "dose", url_with( val.first ) ) );
      const string url = tool->encodeStateToUrl() + "&";
      BOOST_CHECK_MESSAGE( url.find( "&D1=" + val.second + "&" ) != string::npos, "Shows another thickness: " << url );
    }
  }
  
  BOOST_CHECK_THROW( tool->handleAppUrl( "dose", url_with( "widgets" ) ), std::exception );
}//BOOST_AUTO_TEST_CASE( LinkWithOldShieldingThickness )


// A generic shielding with only one of its two values is not the same as no shielding, so there is a message, and no dose
BOOST_AUTO_TEST_CASE( HalfEnteredGenericShielding )
{
  get_scatter();  //sets the data directory
  BOOST_REQUIRE_NO_THROW( MaterialDB::initialize() );
  
  Wt::Test::WTestEnvironment env( "", "", Wt::EntryPointType::Application );
  env.setAppRoot( SpecUtils::lexically_normalize_path( SpecUtils::append_path( InterSpec::staticDataDirectory(), ".." ) ) );
  InterSpecApp * const app = new InterSpecApp( env );
  Wt::WApplication::UpdateLock lock( app );
  InterSpec * const interspec = app->viewer();
  BOOST_REQUIRE( interspec );
  
  DoseCalcWidget * const tool = app->root()->addNew<DoseCalcWidget>( interspec );
  BOOST_REQUIRE_NO_THROW( tool->handleAppUrl( "dose", "VER=1&NUC=Cs137&AGE=20 y&ACT=5&ACTINUNIT=MBq&DIST=1 m&INSHIELD=&V=1&AN=26&AD=10" ) );
  
  ShieldingSelect *shielding = nullptr;  //the first one is that of the input
  string texts;
  const function<void(Wt::WWidget *)> visit = [&]( Wt::WWidget * const widget ){
    if( ShieldingSelect * const select = dynamic_cast<ShieldingSelect *>( widget ) )
      shielding = shielding ? shielding : select;
    if( const Wt::WText * const text = dynamic_cast<Wt::WText *>( widget ) )
      texts += text->text().toUTF8() + "\n";
    for( Wt::WWidget * const child : widget->children() )
      visit( child );
  };//visit
  visit( tool );
  BOOST_REQUIRE( shielding && shielding->isGenericMaterial() );
  
  struct Case{ string an, ad; bool valid; };
  for( const Case &c : { Case{"26","10",true}, Case{"","10",false}, Case{"26","",false}, Case{"26","0",true}, Case{"","",true} } )
  {
    BOOST_TEST_CONTEXT( "Atomic number '" << c.an << "', areal density '" << c.ad << "'" )
    {
      shielding->atomicNumberEdit()->setText( c.an );
      shielding->arealDensityEdit()->setText( c.ad );
      shielding->arealDensityEdit()->changed().emit();
      texts.clear();
      visit( tool );
      BOOST_CHECK_EQUAL( texts.find( "Invalid shielding" ) == string::npos, c.valid );
      BOOST_CHECK_EQUAL( texts.find( "rem/hr" ) != string::npos, c.valid );
    }
  }//for( loop over what is entered )
}//BOOST_AUTO_TEST_CASE( HalfEnteredGenericShielding )
