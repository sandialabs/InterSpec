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
// Fix for Windows WinSock header ordering issue
// Must be defined before Windows.h (or any header that includes it) is included
#ifdef _WIN32
  #define WIN32_LEAN_AND_MEAN
  #include <winsock2.h>
  #include <windows.h>
#endif

#define BOOST_TEST_MODULE test_DetectorPeakResponse_suite
#include <boost/test/included/unit_test.hpp>

#include <map>
#include <tuple>
#include <cmath>
#include <iomanip>
#include <string>
#include <vector>
#include <limits>
#include <memory>
#include <fstream>
#include <sstream>
#include <iostream>
#include <functional>

#include <rapidxml/rapidxml.hpp>
#include <rapidxml/rapidxml_utils.hpp>
#include <rapidxml/rapidxml_print.hpp>

#include "SpecUtils/Filesystem.h"
#include "SpecUtils/StringAlgo.h"
#include "SpecUtils/ParseUtils.h"

#include "io/DetectorResponse.h"
#include "io/EfficiencyTransfer.h"

#include "SpecUtils/SpecFile.h"
#include "SpecUtils/EnergyCalibration.h"

#include "InterSpec/SpecMeas.h"
#include "InterSpec/CeeLoUtils.h"
#include "InterSpec/MaterialDB.h"
#include "InterSpec/BatchActivity.h"
#include "InterSpec/PhysicalUnits.h"
#include "InterSpec/AngleOutxImport.h"
#include "InterSpec/DetectorEfficiency.h"
#include "InterSpec/MakeFixedGeomResponse.h"
#include "InterSpec/GammaInteractionCalc.h"
#include "InterSpec/DecayDataBaseServer.h"
#include "InterSpec/AppUtils.h"
#include "InterSpec/DetectorPeakResponse.h"
#include "InterSpec/InterSpec.h"

#include <Wt/Utils.h>

using namespace std;

// Data directory globals (set from command line)
std::string g_data_dir = "";
std::string g_test_data_dir = "";

namespace {

  // Helper function: calculate solid angle fraction
  double calc_solid_angle( const double diameter, const double distance )
  {
    const double radius = diameter / 2.0;
    const double distance_sq = distance * distance;
    const double radius_sq = radius * radius;
    return 0.5 * (1.0 - distance / sqrt(distance_sq + radius_sq));
  }

  // Helper function: compare floating point with tolerance
  bool close_enough( const double a, const double b, const double rel_tol = 1e-5 )
  {
    const double diff = fabs(a - b);
    const double max_val = (std::max)(fabs(a), fabs(b));
    return diff <= rel_tol * max_val || diff <= 1e-8;
  }

  // Helper to calculate air transmission coefficient
  double calc_air_transmission( const double energy_kev, const double distance_cm )
  {
    const double mu = GammaInteractionCalc::transmission_coefficient_air(
      energy_kev * PhysicalUnits::keV,
      distance_cm * PhysicalUnits::cm
    );
    return exp(-mu);
  }

}//namespace


BOOST_AUTO_TEST_CASE( test_read_gadras_detectors )
{
  cout << "\n\nTesting GADRAS detector reading..." << endl;

  BOOST_REQUIRE_MESSAGE( !g_data_dir.empty(), "Data directory not set (use --datadir=...)" );

  const string gadras_dir = SpecUtils::append_path( g_data_dir, "GenericGadrasDetectors" );
  BOOST_REQUIRE_MESSAGE( SpecUtils::is_directory(gadras_dir),
                        "GADRAS detector directory not found: " + gadras_dir );

  // List of expected GADRAS detectors
  const vector<string> detector_names = {
    "HPGe 10%", "HPGe 20%", "HPGe 40%",
    "LaBr 10%", "LaBr 5%",
    "NaI 10%", "NaI 12%", "NaI 1x1", "NaI 25%", "NaI 2x2", "NaI 30%", "NaI 3x3", "NaI 5%"
  };

  size_t num_read = 0;
  for( const string &det_name : detector_names )
  {
    const string det_dir = SpecUtils::append_path( gadras_dir, det_name );
    if( !SpecUtils::is_directory(det_dir) )
    {
      cout << "  Skipping " << det_name << " (directory not found)" << endl;
      continue;
    }

    cout << "  Reading " << det_name << "..." << endl;

    shared_ptr<DetectorPeakResponse> drf = make_shared<DetectorPeakResponse>();
    BOOST_CHECK_NO_THROW( drf->fromGadrasDirectory(det_dir) );

    // Verify basic properties
    BOOST_CHECK_MESSAGE( !drf->name().empty(), det_name + ": name should not be empty" );
    BOOST_CHECK_MESSAGE( drf->detectorDiameter() > 0.0, det_name + ": diameter should be positive" );
    BOOST_CHECK_MESSAGE( drf->efficiencyFcnType() == DetectorPeakResponse::EfficiencyFnctForm::kEnergyEfficiencyPairs,
                        det_name + ": efficiency form should be kEnergyEfficiencyPairs" );

    // Test efficiency can be evaluated at various energies
    const vector<float> test_energies = { 100.0f, 500.0f, 1000.0f, 1500.0f };
    for( const float energy : test_energies )
    {
      float eff = 0.0f;
      BOOST_CHECK_NO_THROW( eff = drf->farFieldIntrinsicEfficiency(energy * PhysicalUnits::keV) );
      BOOST_CHECK_MESSAGE( eff >= 0.0f, det_name + ": efficiency should be non-negative" );
    }

    ++num_read;
  }

  BOOST_CHECK_MESSAGE( num_read > 0, "Should have read at least one GADRAS detector" );
  cout << "Successfully read " << num_read << " GADRAS detectors" << endl;

  // Specific test for NaI 3x3 detector efficiency values
  cout << "\n  Testing NaI 3x3 specific efficiency values..." << endl;
  const string nai_3x3_dir = SpecUtils::append_path( gadras_dir, "NaI 3x3" );
  if( SpecUtils::is_directory(nai_3x3_dir) )
  {
    shared_ptr<DetectorPeakResponse> nai_3x3 = make_shared<DetectorPeakResponse>();
    BOOST_REQUIRE_NO_THROW( nai_3x3->fromGadrasDirectory(nai_3x3_dir) );

    // Expected efficiency values at specific energies for NaI 3x3
    const vector<pair<float, double>> expected_efficiencies = {
      {59.0f,   0.7994},
      {195.0f,  0.9079},
      {511.0f,  0.5534},
      {1300.0f, 0.2474},
      {2614.0f, 0.1387}
    };

    for( const auto &test : expected_efficiencies )
    {
      const float energy_kev = test.first;
      const double expected_eff = test.second;

      float eff = 0.0f;
      BOOST_CHECK_NO_THROW( eff = nai_3x3->farFieldIntrinsicEfficiency(energy_kev * PhysicalUnits::keV) );

      // Check against expected value with 1% tolerance
      BOOST_CHECK_MESSAGE( close_enough(eff, expected_eff, 0.01),
                          "NaI 3x3 efficiency at " + to_string(energy_kev) + " keV: " +
                          to_string(eff) + " vs expected " + to_string(expected_eff) );
    }

    // Test solid angle calculation at 25 cm
    const double distance_cm = 25.0;
    const double det_diameter_cm = nai_3x3->detectorDiameter() / PhysicalUnits::cm;
    const double solid_angle = calc_solid_angle( det_diameter_cm, distance_cm );
    const double expected_solid_angle = 0.005056;

    BOOST_CHECK_MESSAGE( close_enough(solid_angle, expected_solid_angle, 0.01),
                        "NaI 3x3 solid angle at 25 cm: " +
                        to_string(solid_angle) + " vs expected " + to_string(expected_solid_angle) );

    cout << "  NaI 3x3 efficiency and solid angle tests passed" << endl;
  }
  else
  {
    cout << "  Warning: NaI 3x3 directory not found, skipping specific tests" << endl;
  }
}


BOOST_AUTO_TEST_CASE( test_read_common_drfs_tsv )
{
  cout << "\n\nTesting common_drfs.tsv reading..." << endl;

  BOOST_REQUIRE_MESSAGE( !g_data_dir.empty(), "Data directory not set (use --datadir=...)" );

  const string tsv_file = SpecUtils::append_path( g_data_dir, "common_drfs.tsv" );
  BOOST_REQUIRE_MESSAGE( SpecUtils::is_file(tsv_file), "common_drfs.tsv not found: " + tsv_file );

  ifstream input( tsv_file.c_str() );
  BOOST_REQUIRE_MESSAGE( input.is_open(), "Failed to open common_drfs.tsv" );

  string line;
  size_t num_parsed = 0;
  vector<string> found_detector_names;

  while( SpecUtils::safe_get_line(input, line, 4096) )
  {
    SpecUtils::trim( line );
    if( line.empty() || line[0] == '#' )
      continue;

    shared_ptr<DetectorPeakResponse> drf;
    BOOST_CHECK_NO_THROW( drf = DetectorPeakResponse::parseSingleCsvLineRelEffDrf(line) );

    if( !drf )
      continue;

    ++num_parsed;
    found_detector_names.push_back( drf->name() );

    // Verify basic properties
    BOOST_CHECK_MESSAGE( !drf->name().empty(), "DRF name should not be empty" );
    // Note: some DRFs in the TSV use pairs instead of exp-of-log
    const bool is_exp_log = (drf->efficiencyFcnType() == DetectorPeakResponse::EfficiencyFnctForm::kExpOfLogPowerSeries);
    const bool is_pairs = (drf->efficiencyFcnType() == DetectorPeakResponse::EfficiencyFnctForm::kEnergyEfficiencyPairs);
    BOOST_CHECK_MESSAGE( is_exp_log || is_pairs,
                        drf->name() + ": efficiency form should be kExpOfLogPowerSeries or kEnergyEfficiencyPairs" );

    // Verify can evaluate efficiency
    const float test_energy = 661.7f * PhysicalUnits::keV; // Cs-137
    float eff = 0.0f;
    BOOST_CHECK_NO_THROW( eff = drf->farFieldIntrinsicEfficiency(test_energy) );
    BOOST_CHECK_MESSAGE( eff >= 0.0f, drf->name() + ": efficiency should be non-negative" );
  }

  BOOST_CHECK_MESSAGE( num_parsed > 50, "Should have parsed at least 50 DRFs from TSV" );
  cout << "Successfully parsed " << num_parsed << " DRFs from common_drfs.tsv" << endl;

  // Check for specific detectors
  const vector<string> expected_detectors = {
    "ORTEC Detective_LANL_025cm",
    "ORTEC Detective-X_LANL_100cm",
    "Canberra Falcon5000_LANL_025cm"
  };

  for( const string &expected : expected_detectors )
  {
    bool found = false;
    for( const string &name : found_detector_names )
    {
      if( name.find(expected) != string::npos )
      {
        found = true;
        break;
      }
    }
    BOOST_CHECK_MESSAGE( found, "Expected detector not found: " + expected );
  }

  // Specific test for ORTEC Micro Detective (9%) detector
  cout << "\n  Testing ORTEC Micro Detective (9%) specific values..." << endl;
  input.clear();
  input.seekg(0);

  shared_ptr<DetectorPeakResponse> micro_detective;
  while( SpecUtils::safe_get_line(input, line, 4096) )
  {
    SpecUtils::trim( line );
    if( line.empty() || line[0] == '#' )
      continue;

    shared_ptr<DetectorPeakResponse> drf = DetectorPeakResponse::parseSingleCsvLineRelEffDrf(line);
    if( drf && drf->name().find("ORTEC Micro Detective (9%)") != string::npos )
    {
      micro_detective = drf;
      break;
    }
  }

  if( micro_detective )
  {
    // Expected efficiency values at specific energies for ORTEC Micro Detective (9%)
    // Note that these values arent exact, as they were calculated ignoring air attenuation (i.e., InterSpec v1.0.12)
    const vector<pair<float, double>> expected_efficiencies = {
      {59.0f,   0.09147},
      {195.0f,  0.3707},
      {511.0f,  0.1211},
      {1300.0f, 0.04554},
      {2614.0f, 0.02357}
    };

    for( const auto &test : expected_efficiencies )
    {
      const float energy_kev = test.first;
      const double expected_eff = test.second;

      float eff = 0.0f;
      BOOST_CHECK_NO_THROW( eff = micro_detective->farFieldIntrinsicEfficiency(energy_kev * PhysicalUnits::keV) );

      // Check against expected value with 2% tolerance (to account for interpolation differences)
      BOOST_CHECK_MESSAGE( close_enough(eff, expected_eff, 0.02),
                          "Micro Detective efficiency at " + to_string(energy_kev) + " keV: " +
                          to_string(eff) + " vs expected " + to_string(expected_eff) );
    }

    // Test solid angle calculation at 25 cm
    const double distance_cm = 25.0;
    const double det_diameter_cm = micro_detective->detectorDiameter() / PhysicalUnits::cm;
    const double solid_angle = calc_solid_angle( det_diameter_cm, distance_cm );
    const double expected_solid_angle = 0.002357;  // Note: actual value, not 0.02357

    BOOST_CHECK_MESSAGE( close_enough(solid_angle, expected_solid_angle, 0.06),
                        "Micro Detective solid angle at 25 cm: " +
                        to_string(solid_angle) + " vs expected " + to_string(expected_solid_angle) );

    cout << "  ORTEC Micro Detective (9%) efficiency and solid angle tests passed" << endl;
  }
  else
  {
    cout << "  Warning: ORTEC Micro Detective (9%) not found in TSV, skipping specific tests" << endl;
    assert( 0 );
  }

  // Specific test for Verifinder-SN23N detector
  cout << "\n  Testing Verifinder-SN23N specific values..." << endl;
  input.clear();
  input.seekg(0);

  shared_ptr<DetectorPeakResponse> verifinder;
  while( SpecUtils::safe_get_line(input, line, 4096) )
  {
    SpecUtils::trim( line );
    if( line.empty() || line[0] == '#' )
      continue;

    shared_ptr<DetectorPeakResponse> drf = DetectorPeakResponse::parseSingleCsvLineRelEffDrf(line);
    if( drf && drf->name().find("Verifinder-SN23N") != string::npos )
    {
      verifinder = drf;
      break;
    }
  }

  if( verifinder )
  {
    // Expected efficiency values at specific energies for Verifinder-SN23N
    const vector<pair<float, double>> expected_efficiencies = {
      {59.0f,   0.822},
      {195.0f,  0.9258},
      {511.0f,  0.5773},
      {1300.0f, 0.2648},
      {2614.0f, 0.1507}
    };

    for( const auto &test : expected_efficiencies )
    {
      const float energy_kev = test.first;
      const double expected_eff = test.second;

      float eff = 0.0f;
      BOOST_CHECK_NO_THROW( eff = verifinder->farFieldIntrinsicEfficiency(energy_kev * PhysicalUnits::keV) );

      // Check against expected value with 1% tolerance
      BOOST_CHECK_MESSAGE( close_enough(eff, expected_eff, 0.01),
                          "Verifinder efficiency at " + to_string(energy_kev) + " keV: " +
                          to_string(eff) + " vs expected " + to_string(expected_eff) );
    }

    // Test solid angle calculation at 25 cm
    const double distance_cm = 25.0;
    const double det_diameter_cm = verifinder->detectorDiameter() / PhysicalUnits::cm;
    const double solid_angle = calc_solid_angle( det_diameter_cm, distance_cm );
    const double expected_solid_angle = 0.005702;

    BOOST_CHECK_MESSAGE( close_enough(solid_angle, expected_solid_angle, 0.01),
                        "Verifinder solid angle at 25 cm: " +
                        to_string(solid_angle) + " vs expected " + to_string(expected_solid_angle) );

    cout << "  Verifinder-SN23N efficiency and solid angle tests passed" << endl;
  }
  else
  {
    cout << "  Warning: Verifinder-SN23N not found in TSV, skipping specific tests" << endl;
  }
}


BOOST_AUTO_TEST_CASE( test_read_ecc_file )
{
  cout << "\n\nTesting ECC file reading..." << endl;

  BOOST_REQUIRE_MESSAGE( !g_test_data_dir.empty(), "Test data directory not set (use --testfiledir=...)" );

  const string ecc_file = SpecUtils::append_path( g_test_data_dir, "det_eff/Detective-X_in-situ.ecc" );
  BOOST_REQUIRE_MESSAGE( SpecUtils::is_file(ecc_file), "ECC file not found: " + ecc_file );

  ifstream input( ecc_file.c_str() );
  BOOST_REQUIRE_MESSAGE( input.is_open(), "Failed to open ECC file" );

  shared_ptr<DetectorPeakResponse> drf;
  double source_area = 0.0, source_mass = 0.0;
  DetectorPeakResponse::EccParseResult ecc_result;

  BOOST_CHECK_NO_THROW(
    ecc_result = DetectorPeakResponse::parseEccFile(input)
  );
  drf = ecc_result.drf;
  source_area = ecc_result.sourceArea;
  source_mass = ecc_result.sourceMass;

  BOOST_REQUIRE_MESSAGE( drf != nullptr, "ECC parsing should return valid DRF" );

  // Verify geometry type
  BOOST_CHECK_MESSAGE( drf->geometryType() == DetectorPeakResponse::EffGeometryType::FixedGeomTotalAct,
                      "ECC DRF should have FixedGeomTotalAct geometry" );

  // Verify efficiency form is pairs
  BOOST_CHECK_MESSAGE( drf->efficiencyFcnType() == DetectorPeakResponse::EfficiencyFnctForm::kEnergyEfficiencyPairs,
                      "ECC DRF should use energy-efficiency pairs" );

  // Verify source parameters are reasonable
  BOOST_CHECK_MESSAGE( source_area > 0.0, "Source area should be positive" );
  BOOST_CHECK_MESSAGE( source_mass >= 0.0, "Source mass should be non-negative" );

  cout << "  Source area: " << source_area << " cm²" << endl;
  cout << "  Source mass: " << source_mass << " g" << endl;

  // Test efficiency values at specific energies
  // Expected values for Detective-X_in-situ.ecc
  const vector<pair<float, double>> expected_efficiencies = {
    {100.0f,  3.733E-07},
    {500.0f,  2.235E-07},
    {661.7f,  1.832E-07},
    {1200.0f, 1.228E-07}
  };

  for( const auto &test : expected_efficiencies )
  {
    const float energy_kev = test.first;
    const double expected_eff = test.second;

    // For fixed-geometry DRF, use distance=0 or farFieldIntrinsicEfficiency
    float eff = 0.0f;
    BOOST_CHECK_NO_THROW( eff = drf->farFieldIntrinsicEfficiency(energy_kev * PhysicalUnits::keV) );
    BOOST_CHECK_MESSAGE( eff >= 0.0f, "Efficiency should be non-negative at " + to_string(energy_kev) + " keV" );

    // Check against expected value with 1% tolerance
    BOOST_CHECK_MESSAGE( close_enough(eff, expected_eff, 0.01),
                        "Efficiency at " + to_string(energy_kev) + " keV: " +
                        to_string(eff) + " vs expected " + to_string(expected_eff) );
  }

  cout << "Successfully parsed ECC file" << endl;
}


BOOST_AUTO_TEST_CASE( test_read_ecc_uncertainties )
{
  cout << "\n\nTesting ECC uncertainty import..." << endl;

  BOOST_REQUIRE_MESSAGE( !g_test_data_dir.empty(), "Test data directory not set (use --testfiledir=...)" );

  const string ecc_file = SpecUtils::append_path( g_test_data_dir, "det_eff/Detective-X_in-situ.ecc" );
  BOOST_REQUIRE_MESSAGE( SpecUtils::is_file(ecc_file), "ECC file not found: " + ecc_file );

  ifstream input( ecc_file.c_str() );
  BOOST_REQUIRE_MESSAGE( input.is_open(), "Failed to open ECC file" );

  DetectorPeakResponse::EccParseResult ecc;
  BOOST_CHECK_NO_THROW( ecc = DetectorPeakResponse::parseEccFile(input) );
  BOOST_REQUIRE( ecc.drf != nullptr );

  // The raw arrays should be index-aligned and non-empty.
  BOOST_REQUIRE( ecc.uncertEnergies.size() >= 2 );
  BOOST_REQUIRE_EQUAL( ecc.uncertEnergies.size(), ecc.baselineFrac.size() );
  BOOST_REQUIRE_EQUAL( ecc.uncertEnergies.size(), ecc.convergenceFrac.size() );

  // The %err column is a percent; a 15% row must become 0.15 (verifies the
  //  0.01 factor - the old code used 0.001, which was 10x too small).
  BOOST_CHECK_MESSAGE( close_enough(ecc.uncertEnergies.front(), 45.0f, 1.0e-4),
                       "First ECC node should be 45 keV" );
  BOOST_CHECK_MESSAGE( close_enough(ecc.baselineFrac.front(), 0.15f, 1.0e-4),
                       "45 keV baseline uncertainty should be 0.15, got "
                       + to_string(ecc.baselineFrac.front()) );

  // The default (parse-time) DRF should carry a (fully-correlated) uncertainty.
  const shared_ptr<const DetectorEfficiencyUncert> uncert = ecc.drf->efficiencyUncert();
  BOOST_REQUIRE_MESSAGE( uncert != nullptr, "Parsed ECC DRF should carry an efficiency uncertainty" );
  BOOST_CHECK( !uncert->isEmpty() );

  // At a node, the 1-sigma fractional uncertainty equals sqrt(base^2 + conv^2).
  for( size_t i = 0; i < ecc.uncertEnergies.size(); ++i )
  {
    const double e = ecc.uncertEnergies[i];
    const double base = ecc.baselineFrac[i];
    const double conv = ecc.convergenceFrac[i];
    const double expected = std::sqrt( base*base + conv*conv );

    const vector<double> sig = uncert->fracUncertainties( { e } );
    BOOST_REQUIRE_EQUAL( sig.size(), 1u );
    BOOST_CHECK_MESSAGE( close_enough(static_cast<float>(sig[0]), static_cast<float>(expected), 1.0e-3),
                         "Node uncertainty at " + to_string(e) + " keV: " + to_string(sig[0])
                         + " vs expected " + to_string(expected) );
  }//for( each node )

  cout << "Successfully imported ECC uncertainties" << endl;
}


BOOST_AUTO_TEST_CASE( test_from_correlated_plus_diagonal )
{
  cout << "\n\nTesting DetectorEfficiencyUncert::fromCorrelatedPlusDiagonal..." << endl;

  const vector<float> energies = { 50.0f, 200.0f, 1000.0f };
  const vector<float> baseline = { 0.15f, 0.10f, 0.08f };
  const vector<float> convergence = { 0.02f, 0.03f, 0.01f };

  // --- Gaussian correlation (finite length) ---
  const double L = 0.35;
  shared_ptr<DetectorEfficiencyUncert> u
      = DetectorEfficiencyUncert::fromCorrelatedPlusDiagonal( energies, baseline, convergence, L );
  BOOST_REQUIRE( u != nullptr );

  const vector<float> &cov = u->covarianceMatrix();
  const vector<float> &cov_e = u->covarianceEnergies();
  BOOST_REQUIRE_EQUAL( cov_e.size(), 3u );
  BOOST_REQUIRE_EQUAL( cov.size(), 9u );

  // Diagonal = base^2 + conv^2.
  for( size_t i = 0; i < 3; ++i )
  {
    const double expected = baseline[i]*baseline[i] + convergence[i]*convergence[i];
    BOOST_CHECK_MESSAGE( close_enough(cov[i*3 + i], static_cast<float>(expected), 1.0e-4),
                         "Diagonal " + to_string(i) + ": " + to_string(cov[i*3+i])
                         + " vs " + to_string(expected) );
  }

  // Off-diagonal = base_j*base_k*rho(E_j,E_k) (no diagonal convergence term).
  for( size_t j = 0; j < 3; ++j )
  {
    for( size_t k = 0; k < 3; ++k )
    {
      if( j == k )
        continue;
      const double dlne = std::log((double)energies[j]) - std::log((double)energies[k]);
      const double rho = std::exp( -0.5 * std::pow(dlne/L, 2.0) );
      const double expected = baseline[j]*baseline[k]*rho;
      BOOST_CHECK_MESSAGE( close_enough(cov[j*3 + k], static_cast<float>(expected), 1.0e-4),
                           "Off-diagonal (" + to_string(j) + "," + to_string(k) + "): "
                           + to_string(cov[j*3+k]) + " vs " + to_string(expected) );
    }
  }

  // --- Uncorrelated (L <= 0): off-diagonal must be zero ---
  shared_ptr<DetectorEfficiencyUncert> u_diag
      = DetectorEfficiencyUncert::fromCorrelatedPlusDiagonal( energies, baseline, convergence, -1.0 );
  BOOST_REQUIRE( u_diag != nullptr );
  const vector<float> &cd = u_diag->covarianceMatrix();
  for( size_t j = 0; j < 3; ++j )
    for( size_t k = 0; k < 3; ++k )
      if( j != k )
        BOOST_CHECK_MESSAGE( close_enough(cd[j*3+k], 0.0f, 1.0e-6),
                             "Uncorrelated off-diagonal should be 0" );

  // --- Fully correlated: rho ~ 1 across the span ---
  shared_ptr<DetectorEfficiencyUncert> u_full
      = DetectorEfficiencyUncert::fromCorrelatedPlusDiagonal( energies, baseline, convergence,
                                        DetectorEfficiencyUncert::sm_fullyCorrelatedLength );
  BOOST_REQUIRE( u_full != nullptr );
  const vector<float> &cf = u_full->covarianceMatrix();
  // Off-diagonal (0,2) should be ~ base_0*base_2 (rho ~ 1).
  const double expected_full = baseline[0]*baseline[2];
  BOOST_CHECK_MESSAGE( close_enough(cf[0*3 + 2], static_cast<float>(expected_full), 1.0e-3),
                       "Fully-correlated off-diagonal should approach base_j*base_k: "
                       + to_string(cf[0*3+2]) + " vs " + to_string(expected_full) );

  cout << "Successfully tested fromCorrelatedPlusDiagonal" << endl;
}


BOOST_AUTO_TEST_CASE( test_read_angle_outx_file )
{
  cout << "\n\nTesting ANGLE .outx file reading..." << endl;

  BOOST_REQUIRE_MESSAGE( !g_test_data_dir.empty(), "Test data directory not set (use --testfiledir=...)" );

  const string outx_file = SpecUtils::append_path( g_test_data_dir, "det_eff/Angle-example-efficiency.outx" );
  BOOST_REQUIRE_MESSAGE( SpecUtils::is_file(outx_file), "OUTX file not found: " + outx_file );

  ifstream input( outx_file.c_str() );
  BOOST_REQUIRE_MESSAGE( input.is_open(), "Failed to open OUTX file" );

  shared_ptr<DetectorPeakResponse> drf;

  BOOST_CHECK_NO_THROW(
    drf = DetectorPeakResponse::parseAngleOutxFile(input)
  );

  BOOST_REQUIRE_MESSAGE( drf != nullptr, "OUTX parsing should return valid DRF" );

  // Verify geometry type
  BOOST_CHECK_MESSAGE( drf->geometryType() == DetectorPeakResponse::EffGeometryType::FixedGeomTotalAct,
                      "OUTX DRF should have FixedGeomTotalAct geometry" );

  // Verify efficiency form is pairs
  BOOST_CHECK_MESSAGE( drf->efficiencyFcnType() == DetectorPeakResponse::EfficiencyFnctForm::kEnergyEfficiencyPairs,
                      "OUTX DRF should use energy-efficiency pairs" );

  // Verify DRF source
  BOOST_CHECK_MESSAGE( drf->drfSource() == DetectorPeakResponse::DrfSource::AngleOutx,
                      "OUTX DRF should have AngleOutx source" );

  // Verify detector name is populated from XML attributes
  BOOST_CHECK_MESSAGE( !drf->name().empty(), "OUTX DRF name should not be empty" );

  // Test efficiency values at energies present in the file
  const vector<pair<float, double>> expected_efficiencies = {
    {100.0f,   0.200207559471988},
    {500.0f,   0.0744367862247439},
    {661.657f, 0.0584335868503359},
    {1000.0f,  0.0415204261052124}
  };

  for( const auto &test : expected_efficiencies )
  {
    const float energy_kev = test.first;
    const double expected_eff = test.second;

    float eff = 0.0f;
    BOOST_CHECK_NO_THROW( eff = drf->farFieldIntrinsicEfficiency(energy_kev * PhysicalUnits::keV) );
    BOOST_CHECK_MESSAGE( eff >= 0.0f, "Efficiency should be non-negative at " + to_string(energy_kev) + " keV" );

    // Check against expected value with 1% tolerance
    BOOST_CHECK_MESSAGE( close_enough(eff, expected_eff, 0.01),
                        "Efficiency at " + to_string(energy_kev) + " keV: " +
                        to_string(eff) + " vs expected " + to_string(expected_eff) );
  }

  // Verify that parseAngleOutxFile rejects an ECC file
  const string ecc_file = SpecUtils::append_path( g_test_data_dir, "det_eff/Detective-X_in-situ.ecc" );
  if( SpecUtils::is_file(ecc_file) )
  {
    ifstream ecc_input( ecc_file.c_str() );
    BOOST_CHECK_THROW( DetectorPeakResponse::parseAngleOutxFile(ecc_input), std::exception );
  }

  // The XML parser must reject oversized, attacker-controlled input before
  // constructing a DOM or duplicating the input buffer.
  const string oversized_xml( (10u * 1024u * 1024u) + 1u, 'x' );
  istringstream oversized_input( oversized_xml );
  BOOST_CHECK_THROW( DetectorPeakResponse::parseAngleOutxFile(oversized_input), std::exception );

  cout << "Successfully parsed ANGLE .outx file" << endl;
}


BOOST_AUTO_TEST_CASE( test_read_angle_outx_full )
{
  cout << "\n\nTesting ANGLE .outx rich (geometry + reference) parsing..." << endl;

  BOOST_REQUIRE_MESSAGE( !g_test_data_dir.empty(), "Test data directory not set (use --testfiledir=...)" );

  const string outx_file = SpecUtils::append_path( g_test_data_dir, "det_eff/Angle-example-efficiency.outx" );
  BOOST_REQUIRE_MESSAGE( SpecUtils::is_file(outx_file), "OUTX file not found: " + outx_file );

  ifstream input( outx_file.c_str() );
  BOOST_REQUIRE_MESSAGE( input.is_open(), "Failed to open OUTX file" );

  AngleOutxContents contents;
  BOOST_CHECK_NO_THROW( contents = DetectorPeakResponse::parseAngleOutxFileFull(input) );

  // The fixed-geometry DRF must still be produced (backward compatibility).
  BOOST_REQUIRE_MESSAGE( contents.fixedGeomDrf != nullptr, "Full parse should still yield fixedGeomDrf" );
  BOOST_CHECK( contents.fixedGeomDrf->geometryType() == DetectorPeakResponse::EffGeometryType::FixedGeomTotalAct );

  // --- Geometry ---
  BOOST_REQUIRE_MESSAGE( contents.hasGeometry, "Fixture should yield a usable geometry" );

  // Lengths are stored in PhysicalUnits units (file is in mm); assert against
  //  the known GEM35-70 fixture with a loose tolerance.
  const double radius_mm = contents.crystalRadius / PhysicalUnits::mm;
  const double length_mm = contents.crystalLength / PhysicalUnits::mm;
  BOOST_CHECK_MESSAGE( close_enough(radius_mm, 29.15, 0.01), "crystal radius mm: " + to_string(radius_mm) );
  BOOST_CHECK_MESSAGE( close_enough(length_mm, 68.9, 0.01), "crystal length mm: " + to_string(length_mm) );

  // <crystal bulletizingRadius="8"> - the rounded outer front edge.
  const double bullet_mm = contents.bulletizingRadius / PhysicalUnits::mm;
  BOOST_CHECK_MESSAGE( close_enough(bullet_mm, 8.0, 0.01),
                       "bulletizing radius mm: " + to_string(bullet_mm) );

  BOOST_CHECK_MESSAGE( contents.hasCore, "Fixture crystal is coaxial (has a core/bore)" );
  BOOST_CHECK( contents.coreRadius > 0.0 );
  BOOST_CHECK( contents.coreDepth > 0.0 );
  BOOST_CHECK_MESSAGE( contents.coreRounded, "Fixture core is rounded=\"yes\"" );

  BOOST_CHECK( contents.deadLayerFront > 0.0 );
  BOOST_CHECK( contents.deadLayerSide > 0.0 );

  // Layers (endcap/housing pieces) - count is not fixed, but every layer except
  //  the cryostat vacuum gap must carry a material name so it can be resolved
  //  later.
  BOOST_REQUIRE_MESSAGE( !contents.layers.empty(), "Fixture should have endcap/housing layers" );
  for( const AngleOutxContents::Layer &layer : contents.layers )
  {
    const bool is_vacuum = (layer.role == AngleLayerRole::VacuumInner)
                           || (layer.role == AngleLayerRole::VacuumOuter);
    BOOST_CHECK_MESSAGE( is_vacuum || !layer.material.empty(),
                         string("Every non-vacuum layer should have a material name (the ")
                         + to_string(layer.role) + " does not)" );
    BOOST_CHECK_MESSAGE( (layer.front > 0.0) || (layer.side > 0.0), "Every layer should have a nonzero thickness" );
  }

  // --- Reference curve ---
  BOOST_REQUIRE_MESSAGE( contents.hasReference, "Fixture should yield a reference curve" );
  BOOST_REQUIRE_MESSAGE( contents.referencePoints.size() >= 2, "Reference curve needs >= 2 points" );
  for( size_t i = 0; i < contents.referencePoints.size(); ++i )
  {
    const pair<float,float> &pt = contents.referencePoints[i];
    BOOST_CHECK_MESSAGE( (pt.first > 0.0f) && (pt.second > 0.0f) && (pt.second <= 1.0f),
                         "Reference point in range at index " + to_string(i) );
    if( i > 0 )
      BOOST_CHECK_MESSAGE( pt.first > contents.referencePoints[i-1].first,
                           "Reference points must be strictly ascending in energy" );
  }

  // Reference distance derived from the reference curve's holder height (~25 cm).
  BOOST_CHECK_MESSAGE( (contents.referenceDistanceCm > 20.0) && (contents.referenceDistanceCm < 30.0),
                       "reference distance cm: " + to_string(contents.referenceDistanceCm) );

  // Fitted-region equations extracted from XML comments (dev-check consumes these).
  BOOST_REQUIRE_MESSAGE( !contents.fitRegions.empty(), "Fixture has fitted-region equations" );
  for( const AngleOutxContents::FitRegion &region : contents.fitRegions )
    BOOST_CHECK_MESSAGE( !region.equation.empty(), "Each fitted region should have its equation comment" );

  cout << "Successfully parsed rich ANGLE contents ("
       << contents.layers.size() << " layers, "
       << contents.referencePoints.size() << " reference points, "
       << contents.fitRegions.size() << " fit regions)" << endl;

  // --- Stage 2: map onto a CeeLo geometry + build a seed DRF ---
  // Material resolution needs the MaterialDB singleton; initialize it from the
  //  static data directory (set by GlobalFixture).  Skip the build assertions
  //  if the DB is unavailable in this environment.
  try
  {
    MaterialDB::initialize();
  }catch( std::exception & )
  {
  }

  if( MaterialDB::initialized() )
  {
    vector<string> warnings;
    ceelo::GeometryDescriptor gd;
    BOOST_CHECK_NO_THROW( gd = CeeLoUtils::buildAngleGeometry( contents, warnings ) );

    BOOST_CHECK( gd.shape == ceelo::DetectorShape::Cylinder );
    BOOST_REQUIRE_MESSAGE( gd.dimensions_cm.size() >= 2, "Cylinder needs radius+length" );
    // A radius (half) and a FULL length; see CRYSTAL DIMENSION CONVENTION in
    //  CeeLo's geometry/Geometry.h.  The ANGLE file's values are in
    //  PhysicalUnits and buildAngleGeometry divides them by PhysicalUnits::cm,
    //  so what lands here is 29.15 mm and 68.9 mm expressed in cm.
    const ceelo::CylinderDims dims = gd.cylinder_dims();
    BOOST_CHECK_MESSAGE( close_enough(dims.radius_cm, 29.15/10.0, 0.01),
                         "geom radius cm: " + to_string(dims.radius_cm) );
    BOOST_CHECK_MESSAGE( close_enough(dims.full_length_cm, 68.9/10.0, 0.01),
                         "geom length cm: " + to_string(dims.full_length_cm) );

    BOOST_CHECK_MESSAGE( close_enough(gd.bullet_radius_cm, 0.8, 0.01),
                         "geom bullet radius cm: " + to_string(gd.bullet_radius_cm) );

    BOOST_REQUIRE_MESSAGE( gd.bore.has_value(), "Coaxial fixture should yield a bore" );
    BOOST_CHECK_MESSAGE( gd.bore->rounded_tip, "Fixture core is rounded=\"yes\"" );
    BOOST_CHECK_MESSAGE( gd.dead_layer.has_value(), "Fixture should yield a dead layer" );

    // Nothing about this fixture may be relaxed away; if this fires, either the
    //  parse or relaxGeometryFeatures silently dropped a real geometry feature.
    for( const ceelo::GeometryProblem p : gd.problems() )
      cout << "  gd.problems(): " << ceelo::to_string(p) << endl;
    BOOST_CHECK_MESSAGE( gd.problems().empty(), "Fixture geometry must be CeeLo-legal" );
    BOOST_CHECK_MESSAGE( !gd.layers.empty(), "Fixture should yield endcap/housing layers" );

    // Crystal material and every layer material should have resolved.
    BOOST_CHECK_MESSAGE( gd.crystal_material_index >= 0, "Crystal material should resolve" );
    for( const string &w : warnings )
      cout << "  buildAngleGeometry warning: " << w << endl;

    // The fixture's brass contact pin fills most of the bore, which CeeLo models
    //  as empty - that warning is expected.  No MATERIAL may go unresolved,
    //  though: an unresolved one becomes a transparent spacer and stops
    //  attenuating.
    for( const ceelo::MaterialSpec &m : gd.materials )
      BOOST_CHECK_MESSAGE( m.name != "unresolved-spacer",
                           "All fixture materials should resolve to a real composition" );
    for( const string &w : warnings )
      BOOST_CHECK_MESSAGE( w.find("unresolved") == string::npos,
                           "Unexpected material-resolution warning: " + w );

    // Seed DRF from the reference points (far-field absolute).
    shared_ptr<DetectorPeakResponse> seed;
    BOOST_CHECK_NO_THROW( seed = CeeLoUtils::buildAngleSeedDrf( contents ) );
    BOOST_REQUIRE( seed != nullptr );
    BOOST_CHECK( seed->isValid() );
    BOOST_CHECK( !seed->isFixedGeometry() );
    BOOST_CHECK( seed->geometryType() == DetectorPeakResponse::EffGeometryType::FarFieldAbsolute );
    BOOST_CHECK_MESSAGE( seed->measuredPoints() && !seed->measuredPoints()->empty(),
                         "Seed DRF should carry the measured reference points" );

    // The seed DRF must be a valid EFFTRAN transfer anchor at the reference distance.
    BOOST_CHECK_NO_THROW(
      CeeLoUtils::transferAnchorForDrf( seed, gd, contents.referenceDistanceCm ) );

    cout << "Built CeeLo geometry (" << gd.layers.size() << " layers, "
         << gd.materials.size() << " materials) and seed DRF from ANGLE contents" << endl;
  }else
  {
    cout << "  (MaterialDB unavailable - skipping Stage 2 geometry-build checks)" << endl;
  }
}



/** ANGLE writes several file types off one grammar, in three different length
 units.  The parser was originally built from a single millimeter ".outx" that
 happened to contain everything, so these fixtures pin the variations: inches
 (a silent factor of 25.4 if mishandled), a calculation run without a reference
 curve (solid angles but no efficiencies), a bare detector definition, and the
 container attribute the published spec misspells.
 */
BOOST_AUTO_TEST_CASE( test_angle_file_variants )
{
  cout << "\n\nTesting ANGLE file-format variants..." << endl;

  BOOST_REQUIRE_MESSAGE( !g_test_data_dir.empty(), "Test data directory not set (use --testfiledir=...)" );

  auto open_fixture = []( const string &name ) -> string {
    const string path = SpecUtils::append_path( g_test_data_dir, "det_eff/" + name );
    BOOST_REQUIRE_MESSAGE( SpecUtils::is_file(path), "Fixture not found: " + path );
    return path;
  };//open_fixture

  // --- units="in": the same GEM35-70 geometry, written in inches ---
  {
    ifstream input( open_fixture("Angle-units-inches.outx").c_str() );
    BOOST_REQUIRE( input.is_open() );

    AngleOutxContents contents;
    BOOST_REQUIRE_NO_THROW( contents = DetectorPeakResponse::parseAngleOutxFileFull(input) );

    BOOST_CHECK_EQUAL( contents.unitsStr, string("in") );
    BOOST_CHECK_CLOSE( contents.lengthUnitPU, 25.4*PhysicalUnits::mm, 1.0e-6 );

    // Must land on the same physical size as the millimeter fixture.
    BOOST_CHECK_CLOSE( contents.crystalRadius / PhysicalUnits::mm, 29.15, 1.0e-4 );
    BOOST_CHECK_CLOSE( contents.crystalLength / PhysicalUnits::mm, 68.9, 1.0e-4 );
    BOOST_CHECK_CLOSE( contents.bulletizingRadius / PhysicalUnits::mm, 8.0, 1.0e-4 );
    BOOST_CHECK_CLOSE( contents.coreRadius / PhysicalUnits::mm, 4.95, 1.0e-4 );
    BOOST_CHECK_CLOSE( contents.deadLayerFront / PhysicalUnits::mm, 0.7, 1.0e-4 );

    BOOST_REQUIRE( contents.fixedGeomDrf != nullptr );
    BOOST_CHECK_CLOSE( contents.fixedGeomDrf->detectorDiameter() / PhysicalUnits::mm,
                       2.0*29.15, 1.0e-4 );
    // Same front stack as the mm fixture: 0.7 + 3.0 + 0.03 + 0.03 + 1.0 mm.
    BOOST_CHECK_CLOSE( contents.fixedGeomDrf->detectorSetback() / PhysicalUnits::mm, 4.76, 1.0e-3 );

    BOOST_CHECK( contents.hasGeometry );
    BOOST_CHECK( contents.hasReference );
    BOOST_CHECK( contents.modeASupported );
  }

  // --- an .outx computed with no reference curve: solid angles only ---
  {
    const string path = open_fixture("Angle-no-refcurve.outx");

    ifstream raw( path.c_str() );
    BOOST_REQUIRE( raw.is_open() );
    AngleOutxContents contents;
    BOOST_REQUIRE_NO_THROW( contents = AngleOutx::parse(raw) );

    BOOST_CHECK_MESSAGE( contents.hasGeometry, "A results-less ANGLE file still has a detector" );
    BOOST_CHECK_MESSAGE( !contents.hasReference, "This fixture has no reference curve" );
    BOOST_CHECK_MESSAGE( contents.modeASupported,
                         "The physical detector model is usable without an efficiency curve" );
    BOOST_REQUIRE( !contents.results.empty() );
    for( const AngleResultRow &row : contents.results )
    {
      BOOST_CHECK_MESSAGE( !row.hasEfficiency, "ANGLE omits efficiency without a reference curve" );
      BOOST_CHECK_MESSAGE( row.solidAngle > 0.0, "Solid angles are always written" );
    }

    // The DRF entry point must explain WHY, not just count pairs.
    ifstream again( path.c_str() );
    BOOST_REQUIRE( again.is_open() );
    try
    {
      DetectorPeakResponse::parseAngleOutxFileFull( again );
      BOOST_ERROR( "Should not build a DRF from a file with no efficiencies" );
    }catch( std::exception &e )
    {
      const string msg = e.what();
      BOOST_CHECK_MESSAGE( msg.find("reference efficiency curve") != string::npos,
                           "Error should name the missing reference curve, got: " + msg );
    }
  }

  // --- a bare ".detx" detector definition ---
  {
    const string path = open_fixture("Angle-detector-only.detx");

    ifstream raw( path.c_str() );
    BOOST_REQUIRE( raw.is_open() );
    AngleOutxContents contents;
    BOOST_REQUIRE_NO_THROW( contents = AngleOutx::parse(raw) );

    BOOST_CHECK( contents.hasGeometry );
    BOOST_CHECK( contents.modeASupported );
    BOOST_CHECK( contents.results.empty() );
    BOOST_CHECK( contents.detTypeEnum == AngleDetectorType::ClosedEndCoaxHPGe );
    BOOST_CHECK_MESSAGE( !contents.coreRounded, "This fixture's core is rounded=\"no\"" );

    ifstream again( path.c_str() );
    BOOST_REQUIRE( again.is_open() );
    try
    {
      DetectorPeakResponse::parseAngleOutxFileFull( again );
      BOOST_ERROR( "Should not build a DRF from a .detx" );
    }catch( std::exception &e )
    {
      const string msg = e.what();
      BOOST_CHECK_MESSAGE( msg.find(".detx") != string::npos,
                           "Error should say this is a detector definition, got: " + msg );
    }
  }

  // --- the container attribute the published spec spells "botomThickness" ---
  {
    ifstream input( open_fixture("Angle-container-typo.outx").c_str() );
    BOOST_REQUIRE( input.is_open() );

    AngleOutxContents contents;
    BOOST_REQUIRE_NO_THROW( contents = AngleOutx::parse(input) );

    BOOST_REQUIRE( contents.sampleContainer.present );
    BOOST_CHECK_EQUAL( contents.sampleContainer.type, string("Cylindrical") );
    BOOST_CHECK_CLOSE( contents.sampleContainer.innerRadius / PhysicalUnits::mm, 12.8, 1.0e-4 );
    BOOST_CHECK_CLOSE( contents.sampleContainer.bottomThickness / PhysicalUnits::mm, 0.5, 1.0e-4 );
    BOOST_CHECK_EQUAL( contents.sampleContainer.material.name, string("Plastic") );

    // The source sits INSIDE the container, so the container's bottom wall (and
    //  foot, and any coating on it) stand it off further than the holder alone.
    //  This fixture has no holder, so the 0.5 mm bottom is the whole standoff.
    BOOST_CHECK_SMALL( contents.sampleDistanceCm, 1.0e-9 );
    BOOST_CHECK_CLOSE( contents.sampleSourceDistanceCm, 0.05, 1.0e-3 );
  }

  // --- malformed / hostile input must fail loudly, and say why --------------
  {
    auto expect_throw = []( const string &label, const string &xml, const string &expect_in_msg )
    {
      stringstream input( xml );
      try
      {
        AngleOutx::parse( input );
        BOOST_ERROR( label + ": should have thrown" );
      }catch( std::exception &e )
      {
        const string msg = e.what();
        BOOST_CHECK_MESSAGE( msg.find(expect_in_msg) != string::npos,
                             label + ": message should mention '" + expect_in_msg
                             + "', got: " + msg );
      }
    };//expect_throw

    const string head = "<?xml version=\"1.0\" encoding=\"utf-8\"?>\n"
      "<angle generator=\"ANGLE\" version=\"5.0\" build=\"5.0.0.480\" units=\"";
    const string body = "\">\n"
      "  <detector type=\"Closed-end coaxial HPGe\" name=\"x\" description=\"\">\n"
      "    <crystal height=\"50\" radius=\"";
    const string tail = "\" />\n  </detector>\n</angle>\n";

    // A unit we do not know must never silently default to mm (a factor of 25.4).
    expect_throw( "unknown units", head + "furlong" + body + "25" + tail, "units" );

    // SpecUtils::parse_double stops at the first character it cannot use and
    //  still reports success, so a comma decimal separator would silently read
    //  "29,15" as 29 - a 0.5% crystal radius error with no diagnostic.
    expect_throw( "comma decimal separator", head + "mm" + body + "29,15" + tail,
                  "decimal separator" );
    expect_throw( "non-numeric length", head + "mm" + body + "25mm" + tail, "not a number" );
    expect_throw( "not-a-number length", head + "mm" + body + "nan" + tail, "not a number" );

    // A negative thickness would un-recess the crystal.
    expect_throw( "negative thickness",
                  head + "mm" + "\">\n"
                  "  <detector type=\"Closed-end coaxial HPGe\" name=\"x\" description=\"\">\n"
                  "    <crystal height=\"50\" radius=\"25\" />\n"
                  "    <endCap topThickness=\"-1\" sideThickness=\"1\">\n"
                  "      <material name=\"Aluminium\" />\n"
                  "    </endCap>\n  </detector>\n</angle>\n",
                  "negative thickness" );

    // The dead layer, and a contact that is counted as part of it, are not layers of their own.  A
    //  detector saved with a negative one could not be read back.
    {
      ifstream fixture( open_fixture("Angle-coatings-shield.outx").c_str() );
      BOOST_REQUIRE( fixture.is_open() );
      const string valid( (std::istreambuf_iterator<char>(fixture)), std::istreambuf_iterator<char>() );

      const string dead_layer = "<inactiveGe topThickness=\"0.6\" sideThickness=\"0.8\"";
      const string contact = "<contact topThickness=\"0.0004\" sideThickness=\"0.0004\"";
      const vector<tuple<string,string,string>> negatives = {
        { dead_layer, "<inactiveGe topThickness=\"-0.5\" sideThickness=\"0.8\"", "dead layer" },
        { dead_layer, "<inactiveGe topThickness=\"0.6\" sideThickness=\"-0.8\"", "dead layer" },
        { dead_layer, dead_layer + " bottomThickness=\"-0.1\"", "dead layer" },
        { contact, "<contact topThickness=\"-0.7\" sideThickness=\"0.0004\"", "contact" },
        { contact, "<contact topThickness=\"0.0004\" sideThickness=\"-0.9\"", "contact" }
      };

      for( const tuple<string,string,string> &negative : negatives )
      {
        string xml = valid;
        const size_t pos = xml.find( get<0>(negative) );
        BOOST_REQUIRE( pos != string::npos );
        xml.replace( pos, get<0>(negative).size(), get<1>(negative) );
        expect_throw( get<1>(negative), xml,
                      "negative thickness on the detector's " + get<2>(negative) );
      }//for( const tuple<string,string,string> &negative : negatives )
    }

    // Not an ANGLE file at all.
    {
      stringstream input( "<?xml version=\"1.0\"?>\n<somethingelse><a>1</a></somethingelse>\n"
                          "<!-- padding to clear the minimum-size check ....... -->\n" );
      try
      {
        AngleOutx::parse( input );
        BOOST_ERROR( "A non-ANGLE XML file should be rejected" );
      }catch( std::exception &e )
      {
        const string msg = e.what();
        BOOST_CHECK_MESSAGE( msg.find("not an") != string::npos,
                             "Should say it is not an ANGLE file, got: " + msg );
      }
    }

    // Too small, and too large.
    {
      stringstream tiny( "<angle/>" );
      BOOST_CHECK_THROW( AngleOutx::parse(tiny), std::exception );

      stringstream big( string(200u*1024u, 'x') );
      BOOST_CHECK_THROW( AngleOutx::parse(big, 100u*1024u), std::exception );
    }
  }

  cout << "ANGLE file-format variants parsed as expected" << endl;
}


/** The full `<detector>` grammar: an antimicrophonic shield sandwiched inside
 the cryostat vacuum, two end-cap coatings outside the end cap, and an implanted
 contact that reads as dead crystal.  None of these appear in the one ANGLE file
 the reader was originally written against, and each of them recesses the
 crystal - the failure mode that produces a flat efficiency error.
 */
BOOST_AUTO_TEST_CASE( test_angle_coatings_and_shield )
{
  cout << "\n\nTesting ANGLE end-cap coatings + antimicrophonic shield..." << endl;

  BOOST_REQUIRE_MESSAGE( !g_test_data_dir.empty(), "Test data directory not set (use --testfiledir=...)" );

  const string path = SpecUtils::append_path( g_test_data_dir, "det_eff/Angle-coatings-shield.outx" );
  BOOST_REQUIRE_MESSAGE( SpecUtils::is_file(path), "Fixture not found: " + path );

  ifstream input( path.c_str() );
  BOOST_REQUIRE( input.is_open() );

  AngleOutxContents contents;
  BOOST_REQUIRE_NO_THROW( contents = DetectorPeakResponse::parseAngleOutxFileFull(input) );

  BOOST_REQUIRE( contents.hasGeometry );
  BOOST_CHECK( contents.modeASupported );

  // The 0.4 um contact is implanted germanium, i.e. dead crystal.
  BOOST_CHECK( contents.contact.readsAsDeadCrystal );

  // The vacuum is split around the shield; the totals must still add up.
  BOOST_CHECK_CLOSE( contents.vacuumFrontInner / PhysicalUnits::mm, 2.0, 1.0e-3 );
  BOOST_CHECK_CLOSE( contents.vacuumFrontOuter / PhysicalUnits::mm, 1.5, 1.0e-3 );
  BOOST_CHECK_CLOSE( contents.vacuumFront / PhysicalUnits::mm, 3.5, 1.0e-3 );
  BOOST_CHECK_CLOSE( contents.vacuumSideInner / PhysicalUnits::mm, 2.2, 1.0e-3 );
  BOOST_CHECK_CLOSE( contents.vacuumSideOuter / PhysicalUnits::mm, 1.8, 1.0e-3 );

  // The stack must come out in physical order, innermost -> outermost, with
  //  the housing INSIDE the vacuum and the coatings OUTSIDE the end cap.
  vector<AngleLayerRole> front_roles;
  double front_sum = 0.0;
  for( const AngleOutxContents::Layer &layer : contents.layers )
  {
    BOOST_CHECK( !layer.behindCrystal );
    if( layer.front > 0.0 )
    {
      front_roles.push_back( layer.role );
      front_sum += layer.front;
    }
  }//for( const AngleOutxContents::Layer &layer : contents.layers )

  const vector<AngleLayerRole> expected_front = {
    AngleLayerRole::HousingInner, AngleLayerRole::HousingOuter,
    AngleLayerRole::VacuumInner, AngleLayerRole::AntimicrophonicShield,
    AngleLayerRole::VacuumOuter, AngleLayerRole::EndCap,
    AngleLayerRole::EndCapCoating, AngleLayerRole::EndCapCoating
  };

  BOOST_REQUIRE_EQUAL( front_roles.size(), expected_front.size() );
  for( size_t i = 0; i < expected_front.size(); ++i )
    BOOST_CHECK_MESSAGE( front_roles[i] == expected_front[i],
                         string("front layer ") + to_string(i) + " is the "
                         + to_string(front_roles[i]) + ", expected the "
                         + to_string(expected_front[i]) );

  // 0.05 + 0.10 + 2.0 + 0.6 + 1.5 + 1.2 + 0.02 + 0.15 mm
  BOOST_CHECK_CLOSE( front_sum / PhysicalUnits::mm, 5.62, 1.0e-3 );

  // The DRF setback additionally includes the front dead layer, since it is
  //  carved out of the crystal and moves the ACTIVE face.
  BOOST_REQUIRE( contents.fixedGeomDrf );
  BOOST_CHECK_CLOSE( contents.fixedGeomDrf->detectorSetback() / PhysicalUnits::mm,
                     5.62 + 0.6, 1.0e-3 );

  try
  {
    MaterialDB::initialize();
  }catch( std::exception & )
  {
  }

  if( !MaterialDB::initialized() )
  {
    cout << "  (MaterialDB unavailable - skipping geometry-build checks)" << endl;
    return;
  }

  vector<string> warnings;
  ceelo::GeometryDescriptor gd;
  BOOST_REQUIRE_NO_THROW( gd = CeeLoUtils::buildAngleGeometry( contents, warnings ) );
  for( const string &w : warnings )
    cout << "  buildAngleGeometry warning: " << w << endl;

  // The fixture uses ANGLE's generic "Plastic", for which a documented stand-in
  //  is substituted with a note - but nothing here may fall through to a
  //  transparent spacer, which would silently drop that layer's attenuation.
  for( const ceelo::MaterialSpec &m : gd.materials )
    BOOST_CHECK_MESSAGE( m.name != "unresolved-spacer",
                         "Every fixture material should resolve to a real composition" );

  // Every front-stack piece must survive into the descriptor: the crystal
  //  recess is the sum of them, and dropping one is the bug this guards.
  BOOST_CHECK_CLOSE( gd.endcap_front_offset_cm(), 0.562, 1.0e-3 );
  BOOST_CHECK_MESSAGE( gd.problems().empty(), "Fixture geometry must be CeeLo-legal" );

  BOOST_REQUIRE( gd.dead_layer.has_value() );
  BOOST_CHECK_CLOSE( gd.dead_layer->front, 0.06004, 1.0e-2 );   //0.6 mm + 0.4 um contact
  BOOST_CHECK_CLOSE( gd.dead_layer->side, 0.08004, 1.0e-2 );    //0.8 mm + 0.4 um contact
  BOOST_CHECK_SMALL( gd.dead_layer->back, 1.0e-12 );

  cout << "ANGLE coatings + shield stack parsed and mapped in physical order" << endl;
}


/** ANGLE files routinely define their own materials inline - a density plus one
 of `<elements>`, `<compound>` or `<compounds>`.  Those definitions used to be
 thrown away in favour of the material's name, and a name InterSpec's material
 database did not know became a transparent spacer: the layer kept its thickness
 but stopped attenuating anything.
 */
BOOST_AUTO_TEST_CASE( test_angle_user_defined_materials )
{
  cout << "\n\nTesting ANGLE user-defined materials..." << endl;

  BOOST_REQUIRE_MESSAGE( !g_test_data_dir.empty(), "Test data directory not set (use --testfiledir=...)" );

  const string path = SpecUtils::append_path( g_test_data_dir, "det_eff/Angle-userdefined-materials.outx" );
  BOOST_REQUIRE_MESSAGE( SpecUtils::is_file(path), "Fixture not found: " + path );

  ifstream input( path.c_str() );
  BOOST_REQUIRE( input.is_open() );

  AngleOutxContents contents;
  BOOST_REQUIRE_NO_THROW( contents = DetectorPeakResponse::parseAngleOutxFileFull(input) );
  BOOST_REQUIRE( contents.hasGeometry );

  const AngleOutxContents::Layer *endcap = nullptr, *coating = nullptr, *housing = nullptr;
  for( const AngleOutxContents::Layer &layer : contents.layers )
  {
    if( layer.role == AngleLayerRole::EndCap )
      endcap = &layer;
    else if( layer.role == AngleLayerRole::EndCapCoating )
      coating = &layer;
    else if( (layer.role == AngleLayerRole::HousingInner) && (layer.front > 0.0) )
      housing = &layer;
  }//for( const AngleOutxContents::Layer &layer : contents.layers )

  // <compound> - a single compound given by atom counts.
  BOOST_REQUIRE( endcap );
  BOOST_CHECK_EQUAL( endcap->material.name, string("Sapphire") );
  BOOST_CHECK( !endcap->material.isBareReference() );
  BOOST_CHECK_CLOSE( endcap->material.density_g_cm3, 3.98, 1.0e-6 );
  BOOST_REQUIRE_EQUAL( endcap->material.compounds.size(), 1u );
  BOOST_CHECK_EQUAL( endcap->material.compounds[0].chemicalFormula, string("Al2O3") );
  BOOST_REQUIRE_EQUAL( endcap->material.compounds[0].elements.size(), 2u );
  BOOST_CHECK_EQUAL( endcap->material.compounds[0].elements[0].atoms, 2 );
  BOOST_CHECK_EQUAL( endcap->material.compounds[0].elements[1].atoms, 3 );

  // <compounds> - a mixture, mass fractions in percent summing to 100.
  BOOST_REQUIRE( coating );
  BOOST_CHECK_EQUAL( coating->material.name, string("Brine") );
  BOOST_REQUIRE_EQUAL( coating->material.compounds.size(), 2u );
  BOOST_CHECK_CLOSE( coating->material.compounds[0].massFraction, 0.96, 1.0e-4 );
  BOOST_CHECK_CLOSE( coating->material.compounds[1].massFraction, 0.04, 1.0e-4 );

  // <elements> - mass fractions directly.
  BOOST_REQUIRE( housing );
  BOOST_CHECK_EQUAL( housing->material.name, string("Aluminized Mylar") );
  BOOST_REQUIRE_EQUAL( housing->material.elements.size(), 4u );
  BOOST_CHECK_CLOSE( housing->material.density_g_cm3, 2.035, 1.0e-6 );

  try
  {
    MaterialDB::initialize();
  }catch( std::exception & )
  {
  }

  vector<string> warnings;
  ceelo::GeometryDescriptor gd;
  BOOST_REQUIRE_NO_THROW( gd = CeeLoUtils::buildAngleGeometry( contents, warnings ) );
  for( const string &w : warnings )
    cout << "  buildAngleGeometry warning: " << w << endl;

  // Inline definitions are used as given, so nothing may degrade to a spacer -
  //  and this must hold whether or not a MaterialDB is available.
  const ceelo::MaterialSpec *sapphire = nullptr, *brine = nullptr;
  for( const ceelo::MaterialSpec &m : gd.materials )
  {
    BOOST_CHECK_MESSAGE( m.name != "unresolved-spacer",
                         "An inline ANGLE material should never become a transparent spacer" );
    if( m.name == "Sapphire" )
      sapphire = &m;
    else if( m.name == "Brine" )
      brine = &m;
  }//for( const ceelo::MaterialSpec &m : gd.materials )

  // The <elements> form: fractions must be the file's, not an even split.
  const ceelo::MaterialSpec *alu_mylar = nullptr;
  for( const ceelo::MaterialSpec &m : gd.materials )
    if( m.name == "Aluminized Mylar" )
      alu_mylar = &m;
  BOOST_REQUIRE_MESSAGE( alu_mylar, "Housing material should carry the file's own definition" );
  BOOST_CHECK_CLOSE( alu_mylar->density_g_per_cm3, 2.035, 1.0e-6 );
  BOOST_REQUIRE_EQUAL( alu_mylar->composition.size(), 4u );
  for( const ceelo::MaterialComponent &c : alu_mylar->composition )
  {
    switch( c.Z )
    {
      case 1:  BOOST_CHECK_CLOSE( c.mass_fraction, 0.0210, 0.1 ); break;  //H
      case 6:  BOOST_CHECK_CLOSE( c.mass_fraction, 0.3125, 0.1 ); break;  //C
      case 8:  BOOST_CHECK_CLOSE( c.mass_fraction, 0.1665, 0.1 ); break;  //O
      case 13: BOOST_CHECK_CLOSE( c.mass_fraction, 0.5000, 0.1 ); break;  //Al
      default: BOOST_ERROR( "Unexpected element Z=" + to_string(int(c.Z)) + " in Aluminized Mylar" );
    }
  }

  // Al2O3 by atom count -> mass fractions.
  BOOST_REQUIRE_MESSAGE( sapphire, "Endcap material should carry the file's own definition" );
  BOOST_CHECK_CLOSE( sapphire->density_g_per_cm3, 3.98, 1.0e-6 );
  BOOST_REQUIRE_EQUAL( sapphire->composition.size(), 2u );
  for( const ceelo::MaterialComponent &c : sapphire->composition )
  {
    if( c.Z == 8 )
      BOOST_CHECK_CLOSE( c.mass_fraction, 0.470739, 0.1 );
    else if( c.Z == 13 )
      BOOST_CHECK_CLOSE( c.mass_fraction, 0.529261, 0.1 );
    else
      BOOST_ERROR( "Unexpected element Z=" + to_string(int(c.Z)) + " in Al2O3" );
  }

  // 96% water + 4% salt, merged mass-weighted.
  BOOST_REQUIRE( brine );
  BOOST_REQUIRE_EQUAL( brine->composition.size(), 4u );
  for( const ceelo::MaterialComponent &c : brine->composition )
  {
    switch( c.Z )
    {
      case 1:  BOOST_CHECK_CLOSE( c.mass_fraction, 0.107430, 0.1 ); break;
      case 8:  BOOST_CHECK_CLOSE( c.mass_fraction, 0.852570, 0.1 ); break;
      case 11: BOOST_CHECK_CLOSE( c.mass_fraction, 0.015736, 0.1 ); break;
      case 17: BOOST_CHECK_CLOSE( c.mass_fraction, 0.024264, 0.1 ); break;
      default: BOOST_ERROR( "Unexpected element Z=" + to_string(int(c.Z)) + " in the brine" );
    }
  }

  cout << "ANGLE inline material definitions carried through to the geometry" << endl;
}


/** ANGLE ships 19 predefined materials, referenced by name alone.  A name that
 does not resolve becomes a transparent spacer - the layer keeps its thickness
 but stops attenuating - so every one of them has to land on a real composition.
 (https://www.angle.me/material-data-specification.html)
 */
BOOST_AUTO_TEST_CASE( test_angle_predefined_materials )
{
  cout << "\n\nTesting ANGLE's 19 predefined material names..." << endl;

  try
  {
    MaterialDB::initialize();
  }catch( std::exception & )
  {
  }

  if( !MaterialDB::initialized() )
  {
    cout << "  (MaterialDB unavailable - skipping)" << endl;
    return;
  }

  // Exactly as ANGLE spells them; the lookup is case-sensitive on its side.
  const vector<string> predefined = {
    "Air", "Aluminium", "Aluminium oxide", "Beryllium", "Brass", "Calcium carbonate",
    "Carbon fiber", "Copper", "Germanium", "Glass", "Gold", "Magnesium",
    "Magnesium oxide", "Mylar/PET", "NaI", "Nickel", "Plastic", "Silicone", "Water"
  };
  BOOST_REQUIRE_EQUAL( predefined.size(), 19u );

  // A minimal coaxial detector with one layer per predefined material, so each
  //  goes through exactly the resolution path an imported file would take.
  AngleOutxContents contents;
  contents.detType = "Closed-end coaxial HPGe";
  contents.detTypeEnum = AngleDetectorType::ClosedEndCoaxHPGe;
  contents.crystalRadius = 30.0 * PhysicalUnits::mm;
  contents.crystalLength = 60.0 * PhysicalUnits::mm;
  contents.hasGeometry = true;
  contents.modeASupported = true;

  for( const string &name : predefined )
  {
    AngleOutxContents::Layer layer;
    layer.role = AngleLayerRole::EndCap;
    layer.material.name = name;      //a bare reference, as ANGLE writes them
    layer.front = 0.1 * PhysicalUnits::mm;
    layer.side = 0.1 * PhysicalUnits::mm;
    contents.layers.push_back( layer );
  }//for( const string &name : predefined )

  vector<string> warnings;
  ceelo::GeometryDescriptor gd;
  BOOST_REQUIRE_NO_THROW( gd = CeeLoUtils::buildAngleGeometry( contents, warnings ) );

  for( const string &w : warnings )
    cout << "  buildAngleGeometry warning: " << w << endl;

  for( const ceelo::MaterialSpec &m : gd.materials )
  {
    BOOST_CHECK_MESSAGE( m.name != "unresolved-spacer",
                         "One of ANGLE's predefined materials did not resolve" );
    if( m.name != "unresolved-spacer" )
    {
      BOOST_CHECK_MESSAGE( m.density_g_per_cm3 > 0.0, m.name + " has no density" );
      BOOST_CHECK_MESSAGE( !m.composition.empty(), m.name + " has no composition" );
    }
  }//for( const ceelo::MaterialSpec &m : gd.materials )

  // Crystal + 19 layers.
  BOOST_CHECK_EQUAL( gd.materials.size(), predefined.size() + 1u );

  // ANGLE publishes no composition for its two generic trade names, so those -
  //  and only those - get a stand-in plus a note saying what was used.
  size_t n_standin = 0;
  for( const string &w : warnings )
    n_standin += (w.find("does not publish a composition") != string::npos) ? 1u : 0u;
  BOOST_CHECK_MESSAGE( n_standin == 2u,
                       "Only 'Glass' and 'Plastic' should need a stand-in, got "
                       + to_string(n_standin) );

  cout << "All 19 ANGLE predefined materials resolve to real compositions" << endl;
}


/** ANGLE defines eight detector types.  Three of them exercise parts of the
 grammar the original fixture never touched - a planar detector's back dead
 layer, a NaI detector's reflecting layer and light path, and a well detector's
 cavity - and the well is one of the shapes InterSpec's response calculation
 cannot represent at all, which it must say rather than silently approximate.
 */
BOOST_AUTO_TEST_CASE( test_angle_detector_types )
{
  cout << "\n\nTesting ANGLE detector types..." << endl;

  BOOST_REQUIRE_MESSAGE( !g_test_data_dir.empty(), "Test data directory not set (use --testfiledir=...)" );

  auto parse_fixture = []( const string &name ) -> AngleOutxContents {
    const string path = SpecUtils::append_path( g_test_data_dir, "det_eff/" + name );
    BOOST_REQUIRE_MESSAGE( SpecUtils::is_file(path), "Fixture not found: " + path );
    ifstream input( path.c_str() );
    BOOST_REQUIRE( input.is_open() );
    return AngleOutx::parse( input );
  };//parse_fixture

  try
  {
    MaterialDB::initialize();
  }catch( std::exception & )
  {
  }

  // --- Planar LEPD: no bore, a back dead layer, and a beryllium window that
  //     replaces the end-cap front over the whole crystal.
  {
    const AngleOutxContents contents = parse_fixture( "Angle-planar-lepd.outx" );

    BOOST_CHECK( contents.detTypeEnum == AngleDetectorType::PlanarLEPD );
    BOOST_CHECK( !contents.hasCore );
    BOOST_CHECK( contents.modeASupported );
    BOOST_CHECK_CLOSE( contents.deadLayerBack / PhysicalUnits::mm, 0.6, 1.0e-3 );

    vector<string> warnings;
    ceelo::GeometryDescriptor gd;
    BOOST_REQUIRE_NO_THROW( gd = CeeLoUtils::buildAngleGeometry( contents, warnings ) );

    BOOST_CHECK_MESSAGE( !gd.bore.has_value(), "A planar detector has no bore" );
    BOOST_REQUIRE( gd.dead_layer.has_value() );
    BOOST_CHECK_CLOSE( gd.dead_layer->back, 0.06, 1.0e-3 );

    // holeRadius (25 mm) covers the 19.5 mm crystal, so on-axis the front is the
    //  0.5 mm window, NOT the window plus the 1 mm end cap.  5.0 + 0.5 mm.
    BOOST_CHECK_CLOSE( gd.endcap_front_offset_cm(), 0.55, 1.0e-3 );
  }

  // --- Well detector: parses fine, but has no CeeLo shape.
  {
    const AngleOutxContents contents = parse_fixture( "Angle-well.outx" );

    BOOST_CHECK( contents.detTypeEnum == AngleDetectorType::Well );
    BOOST_CHECK_MESSAGE( contents.hasGeometry, "The well fixture still describes a crystal" );
    BOOST_CHECK( contents.well.present );
    BOOST_CHECK_CLOSE( contents.well.depth / PhysicalUnits::mm, 40.0, 1.0e-3 );
    BOOST_CHECK_CLOSE( contents.well.radius / PhysicalUnits::mm, 8.0, 1.0e-3 );

    // A well crystal is annular: `topUpper`/`sideOuter` face outward and become
    //  front/side, while `topLower`/`sideInner` line the well.  They are four
    //  different surfaces, so they must NOT be summed together.
    BOOST_CHECK_CLOSE( contents.deadLayerFront / PhysicalUnits::mm, 0.7, 1.0e-3 );
    BOOST_CHECK_CLOSE( contents.deadLayerSide / PhysicalUnits::mm, 0.7, 1.0e-3 );
    BOOST_CHECK_CLOSE( contents.deadLayerTopLower / PhysicalUnits::mm, 0.0003, 1.0e-2 );
    BOOST_CHECK_CLOSE( contents.deadLayerSideInner / PhysicalUnits::mm, 0.0003, 1.0e-2 );

    // ...and the user is told the well lining is not modeled.
    size_t n_well_notes = 0;
    for( const string &n : contents.parseNotes )
      n_well_notes += (n.find("well") != string::npos) ? 1u : 0u;
    BOOST_CHECK_MESSAGE( n_well_notes > 0,
                         "The unmodeled well dead layer should be reported to the user" );

    // The <geometry type="Well"> is the one place <absorbingLayer bottomThickness>
    //  is legal, so it should be read.
    BOOST_REQUIRE_EQUAL( contents.sampleGeometry.absorbingLayers.size(), 1u );
    BOOST_CHECK_CLOSE( contents.sampleGeometry.absorbingLayers[0].bottom / PhysicalUnits::mm,
                       0.1, 1.0e-3 );

    BOOST_CHECK_MESSAGE( !contents.modeASupported,
                         "A well cavity cannot be represented, so Mode A must be refused" );
    BOOST_CHECK_MESSAGE( SpecUtils::icontains( contents.modeAObstruction, "well" ),
                         "The refusal should say it is because of the well: "
                         + contents.modeAObstruction );

    vector<string> warnings;
    BOOST_CHECK_THROW( CeeLoUtils::buildAngleGeometry( contents, warnings ), std::exception );
  }

  // --- NaI: a reflecting layer wrapped on the crystal, plus an optical
  //     coupling and photomultiplier behind it that cannot be modeled.
  {
    const AngleOutxContents contents = parse_fixture( "Angle-nai-pmt.outx" );

    BOOST_CHECK( contents.detTypeEnum == AngleDetectorType::NaI );
    BOOST_CHECK( contents.modeASupported );

    BOOST_REQUIRE( !contents.layers.empty() );
    BOOST_CHECK_MESSAGE( contents.layers.front().role == AngleLayerRole::ReflectingLayer,
                         "The reflecting layer is wrapped directly on the crystal" );
    BOOST_CHECK_EQUAL( contents.layers.front().material.name, string("Aluminium oxide") );

    size_t n_behind = 0;
    for( const AngleOutxContents::Layer &layer : contents.layers )
      n_behind += layer.behindCrystal ? 1u : 0u;
    BOOST_CHECK_MESSAGE( n_behind == 3u,
                         "Optical coupling + PMT wall + PMT window sit behind the crystal, got "
                         + to_string(n_behind) );

    vector<string> warnings;
    ceelo::GeometryDescriptor gd;
    BOOST_REQUIRE_NO_THROW( gd = CeeLoUtils::buildAngleGeometry( contents, warnings ) );

    // The two behind-the-crystal plates become back plates and the PMT wall is dropped; each says so.
    size_t n_behind_warnings = 0;
    for( const string &w : warnings )
      n_behind_warnings += (w.find("behind the") != string::npos) ? 1u : 0u;
    BOOST_CHECK_MESSAGE( n_behind_warnings == 3u,
                         "Each dropped piece should be reported, got "
                         + to_string(n_behind_warnings) );

    BOOST_REQUIRE( gd.crystal_material_index >= 0 );
    const ceelo::MaterialSpec &crystal
              = gd.materials[static_cast<size_t>(gd.crystal_material_index)];
    BOOST_CHECK_MESSAGE( SpecUtils::icontains( crystal.name, "NaI" ),
                         "A NaI detector's crystal should be NaI, got " + crystal.name );

    // Reflecting layer 1.6 + vacuum 0.5 + end cap 0.5 mm.
    BOOST_CHECK_CLOSE( gd.endcap_front_offset_cm(), 0.26, 1.0e-3 );

    // Optical coupling 2 + PMT window 2 mm, directly behind the crystal; the housing's walls run
    //  on past them.
    BOOST_CHECK_CLOSE( gd.back_structure_extent_cm(), 0.4, 1.0e-6 );
    BOOST_REQUIRE( gd.layers.size() >= 3 );
    BOOST_CHECK_CLOSE( gd.layer_back_thickness_cm( 0 ), 0.2, 1.0e-6 );
    BOOST_CHECK_CLOSE( gd.layer_back_thickness_cm( 1 ), 0.2, 1.0e-6 );
    BOOST_CHECK_EQUAL( gd.layers[0].front_thickness_cm, 0.0 );
    BOOST_CHECK_EQUAL( gd.layers[0].side_thickness_cm, 0.0 );
    BOOST_CHECK_CLOSE( gd.layers.back().z_end_cm, gd.dimensions_cm.back() + 0.4, 1.0e-6 );
    BOOST_CHECK( gd.problems().empty() );
  }

  cout << "ANGLE detector types handled (planar, well refusal, NaI light path)" << endl;
}


/** `<container>`, `<geometry>` and `<source>` describe what sits between the
 source and the detector, and appear once for the sample and again inside the
 reference efficiency curve.  They are NOT part of the detector: putting the
 sample cup into the concentric stack would attenuate as though it wrapped the
 crystal, and would move every distance in an efficiency transfer.
 */
BOOST_AUTO_TEST_CASE( test_angle_source_side_blocks )
{
  cout << "\n\nTesting ANGLE container / holder / source parsing..." << endl;

  BOOST_REQUIRE_MESSAGE( !g_test_data_dir.empty(), "Test data directory not set (use --testfiledir=...)" );

  const string path = SpecUtils::append_path( g_test_data_dir, "det_eff/Angle-marinelli.outx" );
  BOOST_REQUIRE_MESSAGE( SpecUtils::is_file(path), "Fixture not found: " + path );

  ifstream input( path.c_str() );
  BOOST_REQUIRE( input.is_open() );

  AngleOutxContents contents;
  BOOST_REQUIRE_NO_THROW( contents = AngleOutx::parse(input) );

  // --- the Marinelli beaker ---
  BOOST_REQUIRE( contents.sampleContainer.present );
  BOOST_CHECK_EQUAL( contents.sampleContainer.type, string("Marinelli") );
  BOOST_CHECK_CLOSE( contents.sampleContainer.innerRadius / PhysicalUnits::mm, 60.0, 1.0e-3 );
  BOOST_CHECK_CLOSE( contents.sampleContainer.cavityRadius / PhysicalUnits::mm, 35.0, 1.0e-3 );
  BOOST_CHECK_CLOSE( contents.sampleContainer.cavityDepth / PhysicalUnits::mm, 80.0, 1.0e-3 );
  BOOST_CHECK_CLOSE( contents.sampleContainer.bottomUpperThickness / PhysicalUnits::mm, 2.0, 1.0e-3 );
  BOOST_CHECK_CLOSE( contents.sampleContainer.bottomLowerThickness / PhysicalUnits::mm, 2.5, 1.0e-3 );
  BOOST_REQUIRE_EQUAL( contents.sampleContainer.coatings.size(), 1u );
  BOOST_CHECK_EQUAL( contents.sampleContainer.coatings[0].material.name, string("Mylar/PET") );

  // --- the holder and its absorbing layers ---
  BOOST_REQUIRE( contents.sampleGeometry.present );
  BOOST_CHECK_EQUAL( contents.sampleGeometry.type, string("Marinelli") );
  BOOST_CHECK_CLOSE( contents.sampleGeometry.capThickness / PhysicalUnits::mm, 1.5, 1.0e-3 );
  BOOST_CHECK_EQUAL( contents.sampleGeometry.capMaterial.name, string("Plastic") );
  BOOST_CHECK_CLOSE( contents.sampleGeometry.wallThickness / PhysicalUnits::mm, 1.0, 1.0e-3 );
  BOOST_REQUIRE_EQUAL( contents.sampleGeometry.absorbingLayers.size(), 2u );
  BOOST_CHECK_EQUAL( contents.sampleGeometry.absorbingLayers[0].material.name, string("Silicone") );
  BOOST_CHECK_CLOSE( contents.sampleGeometry.absorbingLayers[1].side / PhysicalUnits::mm, 0.2, 1.0e-3 );

  // A Marinelli source wraps around the detector rather than sitting in front of
  //  it, so the container's bottom is NOT a standoff - the source distance stays
  //  the holder height.
  BOOST_CHECK_CLOSE( contents.sampleDistanceCm, 0.2, 1.0e-3 );
  BOOST_CHECK_CLOSE( contents.sampleSourceDistanceCm, 0.2, 1.0e-3 );

  // --- the source, and the reference measurement's own blocks ---
  BOOST_REQUIRE( contents.sampleSource.present );
  BOOST_CHECK_CLOSE( contents.sampleSource.radius / PhysicalUnits::mm, 55.0, 1.0e-3 );
  BOOST_CHECK_CLOSE( contents.sampleSource.height / PhysicalUnits::mm, 75.0, 1.0e-3 );
  BOOST_CHECK_EQUAL( contents.sampleSource.material.name, string("Water") );
  BOOST_CHECK( contents.sampleSource.material.isBareReference() );

  BOOST_CHECK( contents.referenceSource.present );
  BOOST_CHECK( contents.referenceGeometry.present );
  BOOST_CHECK_EQUAL( contents.referenceDetectorName, string("marinelli-test") );

  try
  {
    MaterialDB::initialize();
  }catch( std::exception & )
  {
  }

  vector<string> warnings;
  ceelo::GeometryDescriptor gd;
  BOOST_REQUIRE_NO_THROW( gd = CeeLoUtils::buildAngleGeometry( contents, warnings ) );

  // None of the source-side materials may appear in the detector's stack.
  for( const ceelo::MaterialSpec &m : gd.materials )
    BOOST_CHECK_MESSAGE( (m.name != "Silicone") && (m.name != "Polyethylene"),
                         "A source-side material ('" + m.name + "') leaked into the"
                         " detector's concentric stack" );

  // Detector stack only: vacuum gap + end cap.
  BOOST_CHECK_EQUAL( gd.layers.size(), 2u );
  BOOST_CHECK_CLOSE( gd.endcap_front_offset_cm(), 0.42, 1.0e-3 );  //3.0 + 1.2 mm

  cout << "ANGLE source-side blocks parsed, and kept out of the detector geometry" << endl;
}


/** The front-edge fillet and the rounded bore tip are refinements on top of a
 plain cylinder, and CeeLo only guards their preconditions with asserts.  An
 imported file whose values violate one must therefore lose that single feature
 (with a warning) rather than fail the import or - far worse - reach a release
 build's ray tracer and silently produce garbage.
 */
namespace
{
  bool has_warning( const vector<string> &warnings, const string &needle )
  {
    for( const string &w : warnings )
    {
      if( SpecUtils::icontains( w, needle ) )
        return true;
    }
    return false;
  }//has_warning(...)

  string join_warnings( const vector<string> &warnings )
  {
    string out;
    for( const string &w : warnings )
      out += (out.empty() ? "" : " | ") + w;
    return out.empty() ? "(none)" : out;
  }//join_warnings(...)
}//namespace


BOOST_AUTO_TEST_CASE( test_angle_geometry_relaxes_illegal_features )
{
  const string outx_file = SpecUtils::append_path( g_test_data_dir, "det_eff/Angle-example-efficiency.outx" );
  BOOST_REQUIRE_MESSAGE( SpecUtils::is_file(outx_file), "OUTX file not found: " + outx_file );

  ifstream input( outx_file.c_str() );
  BOOST_REQUIRE( input.good() );

  AngleOutxContents contents;
  BOOST_REQUIRE_NO_THROW( contents = DetectorPeakResponse::parseAngleOutxFileFull( input ) );
  BOOST_REQUIRE( contents.hasGeometry );

  // Material resolution needs the MaterialDB singleton (see the note in
  //  test_read_angle_outx_full); skip if it is unavailable in this environment.
  try
  {
    MaterialDB::initialize();
  }catch( std::exception & )
  {
  }

  if( !MaterialDB::initialized() )
  {
    cout << "  (MaterialDB unavailable - skipping relax checks)" << endl;
    return;
  }

  // A fillet wider than the crystal itself: drop it, keep everything else.
  {
    AngleOutxContents bad = contents;
    bad.bulletizingRadius = 5.0 * PhysicalUnits::cm;   //crystal radius is 2.915 cm

    vector<string> warnings;
    ceelo::GeometryDescriptor gd;
    BOOST_REQUIRE_NO_THROW( gd = CeeLoUtils::buildAngleGeometry( bad, warnings ) );

    BOOST_CHECK_MESSAGE( gd.bullet_radius_cm == 0.0,
                         "An unrepresentable fillet should fall back to a sharp edge" );
    BOOST_CHECK_MESSAGE( has_warning( warnings, "bulletizing" ),
                         "Dropping the fillet should say so; got: " + join_warnings(warnings) );
    BOOST_CHECK_MESSAGE( gd.problems().empty(), "Relaxed geometry must be CeeLo-legal" );
    // The primary content of the file must survive untouched.
    BOOST_REQUIRE_MESSAGE( gd.bore.has_value(), "Relaxing must not drop the bore" );
    BOOST_CHECK( gd.bore->rounded_tip );
    BOOST_CHECK( gd.dead_layer.has_value() );
    BOOST_CHECK( !gd.layers.empty() );
  }

  // A bore shallower than it is wide can't carry a hemispherical tip: flatten
  //  the tip, but keep the bore.
  {
    AngleOutxContents bad = contents;
    bad.coreRadius = 0.6 * PhysicalUnits::cm;
    bad.coreDepth = 0.5 * PhysicalUnits::cm;

    vector<string> warnings;
    ceelo::GeometryDescriptor gd;
    BOOST_REQUIRE_NO_THROW( gd = CeeLoUtils::buildAngleGeometry( bad, warnings ) );

    BOOST_REQUIRE_MESSAGE( gd.bore.has_value(), "Relaxing must not drop the bore" );
    BOOST_CHECK_MESSAGE( !gd.bore->rounded_tip,
                         "A tip that cannot fit its bore should flatten" );
    BOOST_CHECK_MESSAGE( has_warning( warnings, "rounded" ),
                         "Flattening the tip should say so; got: " + join_warnings(warnings) );
    BOOST_CHECK_MESSAGE( gd.problems().empty(), "Relaxed geometry must be CeeLo-legal" );
    // The fillet is legal here and must NOT be collateral damage.
    BOOST_CHECK_MESSAGE( gd.bullet_radius_cm > 0.0,
                         "Flattening the bore tip must not drop the fillet" );
  }
}


BOOST_AUTO_TEST_CASE( test_gammaquant_blank_separator_is_safe )
{
  // A blank separator is valid at this point in the format.  This truncated
  // sample should fail with a parse exception, never by indexing cols[0] on
  // the empty vector returned for the blank row.
  istringstream input(
    "Detector ID,Test Detector\n"
    "Calibration Geometry,Point\n"
    "Comments,Security regression\n"
    "Far-Field Point Source Eff Cal?,Yes\n"
    "\n" );

  vector<shared_ptr<DetectorPeakResponse>> drfs;
  vector<string> credits;
  vector<string> warnings;
  BOOST_CHECK_THROW(
    DetectorPeakResponse::parseGammaQuantRelEffDrfCsv(input, drfs, credits, warnings),
    std::exception );
  BOOST_CHECK( drfs.empty() );
}


BOOST_AUTO_TEST_CASE( test_exp_of_log_power_series )
{
  cout << "\n\nTesting exp-of-log power series efficiency..." << endl;

  // Test coefficients: exp(c0 + c1*ln(E) + c2*ln(E)^2)
  const vector<float> coeffs = { -5.0f, 0.5f, -0.01f };
  const vector<float> uncerts; // No uncertainties for this test
  const double det_diameter = 5.08 * PhysicalUnits::cm; // 2-inch detector
  const float energy_units = PhysicalUnits::keV;

  // A. Test FarFieldIntrinsic
  {
    cout << "  Testing FarFieldIntrinsic..." << endl;

    shared_ptr<DetectorPeakResponse> drf = make_shared<DetectorPeakResponse>( "TestDRF", "Test exp-of-log" );
    BOOST_CHECK_NO_THROW(
      drf->fromExpOfLogPowerSeries( coeffs, uncerts, 0.0, det_diameter, energy_units,
                                   50.0f, 3000.0f,
                                   DetectorPeakResponse::EffGeometryType::FarFieldIntrinsic )
    );

    // Test at various energies
    const vector<float> test_energies = { 50.0f, 500.0f, 1000.0f, 3000.0f };

    for( const float E : test_energies )
    {
      const float eff = drf->farFieldIntrinsicEfficiency( E * PhysicalUnits::keV );

      // Calculate expected: exp(c0 + c1*ln(E) + c2*ln(E)^2)
      const double ln_E = log(E);
      const double expected = exp( coeffs[0] + coeffs[1]*ln_E + coeffs[2]*ln_E*ln_E );

      BOOST_CHECK_MESSAGE( close_enough(eff, expected, 1e-4),
                          "Efficiency mismatch at " + to_string(E) + " keV: " +
                          to_string(eff) + " vs " + to_string(expected) );
    }

    cout << "    FarFieldIntrinsic tests passed" << endl;
  }

  // B. Test FarFieldAbsolute
  {
    cout << "  Testing FarFieldAbsolute..." << endl;

    const double char_dist = 100.0 * PhysicalUnits::cm;

    shared_ptr<DetectorPeakResponse> drf = make_shared<DetectorPeakResponse>( "TestDRF_Abs", "Test absolute" );
    BOOST_CHECK_NO_THROW(
      drf->fromExpOfLogPowerSeries( coeffs, uncerts, char_dist, det_diameter, energy_units,
                                   50.0f, 3000.0f,
                                   DetectorPeakResponse::EffGeometryType::FarFieldAbsolute )
    );

    // Verify geometry type and distance
    BOOST_CHECK( drf->geometryType() == DetectorPeakResponse::EffGeometryType::FarFieldAbsolute );

    const vector<float> test_energies = { 100.0f, 661.7f, 1460.0f };

    for( const float E : test_energies )
    {
      // For FarFieldAbsolute, the coefficients represent absolute efficiency at char_dist
      // Intrinsic efficiency = absolute_eff * (1/solid_angle) * (1/air_transmission)
      const double ln_E = log(E);
      const double absolute_eff = exp( coeffs[0] + coeffs[1]*ln_E + coeffs[2]*ln_E*ln_E );

      // Calculate geometric correction
      const double solid_angle = calc_solid_angle( det_diameter / PhysicalUnits::cm, char_dist / PhysicalUnits::cm );

      // Calculate air attenuation correction
      const double air_trans = calc_air_transmission( E, char_dist / PhysicalUnits::cm );

      const double expected_intrinsic = absolute_eff / (solid_angle * air_trans);

      const float eff = drf->farFieldIntrinsicEfficiency( E * PhysicalUnits::keV );

      BOOST_CHECK_MESSAGE( close_enough(eff, expected_intrinsic, 1e-3),
                          "Intrinsic efficiency mismatch at " + to_string(E) + " keV: " +
                          to_string(eff) + " vs " + to_string(expected_intrinsic) );
    }

    cout << "    FarFieldAbsolute tests passed" << endl;
  }

  // C. Test FarFieldAbsolute with and without air attenuation
  {
    cout << "  Testing air attenuation correction..." << endl;

    const double char_dist = 100.0 * PhysicalUnits::cm;
    const float test_energy = 100.0f; // Low energy = strong air attenuation

    // DRF with air correction
    shared_ptr<DetectorPeakResponse> drf_with_air = make_shared<DetectorPeakResponse>( "WithAir", "With air" );
    drf_with_air->fromExpOfLogPowerSeries( coeffs, uncerts, char_dist, det_diameter, energy_units,
                                          50.0f, 3000.0f,
                                          DetectorPeakResponse::EffGeometryType::FarFieldAbsolute );

    // Both should give same intrinsic efficiency (air correction is applied during conversion)
    const float eff_with = drf_with_air->farFieldIntrinsicEfficiency( test_energy * PhysicalUnits::keV );

    BOOST_CHECK_MESSAGE( eff_with > 0.0f, "Efficiency with air should be positive" );

    cout << "    Air attenuation correction tests passed" << endl;
  }
}


BOOST_AUTO_TEST_CASE( test_intrinsic_efficiency_formula )
{
  cout << "\n\nTesting intrinsic efficiency formula..." << endl;

  const double det_diameter = 5.08 * PhysicalUnits::cm;

  // Test polynomial formula: a0 + a1*Energy + a2*Energy^2
  // Using MeV for formula (InterSpec standard)
  const string formula = "1e-3 + 1e-4*Energy - 1e-5*Energy^2";

  // A. FarFieldIntrinsic
  {
    cout << "  Testing FarFieldIntrinsic with formula..." << endl;

    shared_ptr<DetectorPeakResponse> drf = make_shared<DetectorPeakResponse>( "FormulaDRF", "Formula test" );
    drf->setIntrinsicEfficiencyFormula( formula, det_diameter, PhysicalUnits::MeV, 0.05f, 3.0f,
                                       DetectorPeakResponse::EffGeometryType::FarFieldIntrinsic );

    // Test at various energies
    const vector<float> test_energies_kev = { 100.0f, 500.0f, 1000.0f };

    for( const float E_kev : test_energies_kev )
    {
      const float eff = drf->farFieldIntrinsicEfficiency( E_kev * PhysicalUnits::keV );

      // Calculate expected (formula is in MeV)
      const double E_mev = E_kev / 1000.0;
      const double expected = 1e-3 + 1e-4*E_mev - 1e-5*E_mev*E_mev;

      BOOST_CHECK_MESSAGE( close_enough(eff, expected, 1e-6),
                          "Formula efficiency mismatch at " + to_string(E_kev) + " keV" );
    }

    cout << "    FarFieldIntrinsic formula tests passed" << endl;
  }

  // B. FarFieldAbsolute with formula
  {
    cout << "  Testing FarFieldAbsolute with formula..." << endl;

    const double char_dist = 100.0 * PhysicalUnits::cm;

    // Create FarFieldIntrinsic, then reinterpret as FarFieldAbsolute
    shared_ptr<DetectorPeakResponse> drf_intrinsic = make_shared<DetectorPeakResponse>( "FormulaInt", "Formula intrinsic" );
    drf_intrinsic->setIntrinsicEfficiencyFormula( formula, det_diameter, PhysicalUnits::MeV, 0.05f, 3.0f,
                                                 DetectorPeakResponse::EffGeometryType::FarFieldIntrinsic );

    // Reinterpret as FarFieldAbsolute: the formula values now represent absolute efficiency at char_dist
    shared_ptr<DetectorPeakResponse> drf_abs = drf_intrinsic->reinterpretAsFarFieldAbsEfficiency( det_diameter, char_dist, true );

    BOOST_REQUIRE( drf_abs != nullptr );
    BOOST_CHECK( drf_abs->geometryType() == DetectorPeakResponse::EffGeometryType::FarFieldAbsolute );

    // Test that intrinsic efficiency is correctly calculated
    const float E_kev = 661.7f;

    // The formula value (which was intrinsic) is now treated as absolute
    const double E_mev = E_kev / 1000.0;
    const double absolute_eff = 1e-3 + 1e-4*E_mev - 1e-5*E_mev*E_mev;

    // Calculate geometric correction
    const double solid_angle = calc_solid_angle( det_diameter / PhysicalUnits::cm, char_dist / PhysicalUnits::cm );

    // Calculate air attenuation correction
    const double air_trans = calc_air_transmission( E_kev, char_dist / PhysicalUnits::cm );

    const double expected_intrinsic = absolute_eff / (solid_angle * air_trans);

    const float eff = drf_abs->farFieldIntrinsicEfficiency( E_kev * PhysicalUnits::keV );

    BOOST_CHECK_MESSAGE( close_enough(eff, expected_intrinsic, 1e-3),
                        "Intrinsic efficiency should be corrected: " + to_string(eff) + " vs " + to_string(expected_intrinsic) );

    cout << "    FarFieldAbsolute formula tests passed" << endl;
  }
}


BOOST_AUTO_TEST_CASE( test_efficiency_pairs )
{
  cout << "\n\nTesting efficiency pairs..." << endl;

  const double det_diameter = 5.08 * PhysicalUnits::cm;
  const double char_dist = 100.0 * PhysicalUnits::cm;

  // Define efficiency points (energy in keV, efficiency as fraction)
  const vector<pair<float,float>> intrinsic_points = {
    {50.0f, 0.01f}, {100.0f, 0.05f}, {500.0f, 0.15f},
    {1000.0f, 0.10f}, {3000.0f, 0.03f}
  };

  // A. Create FarFieldIntrinsic DRF
  shared_ptr<DetectorPeakResponse> drf_intrinsic = make_shared<DetectorPeakResponse>( "PairsDRF", "Pairs test" );

  vector<DetectorPeakResponse::EnergyEffPoint> eff_pairs;
  for( const auto &pt : intrinsic_points )
    eff_pairs.push_back( {pt.first, pt.second, {}} );

  drf_intrinsic->setEfficiencyPoints( eff_pairs, det_diameter, 0.0,
                                     DetectorPeakResponse::EffGeometryType::FarFieldIntrinsic );

  // Test interpolation at exact points
  for( const auto &pt : intrinsic_points )
  {
    const float eff = drf_intrinsic->farFieldIntrinsicEfficiency( pt.first * PhysicalUnits::keV );
    BOOST_CHECK_MESSAGE( close_enough(eff, pt.second, 1e-4),
                        "Efficiency should match at exact point " + to_string(pt.first) + " keV" );
  }

  // B. Create FarFieldAbsolute DRF with calculated absolute efficiencies
  cout << "  Testing FarFieldAbsolute with efficiency pairs..." << endl;

  // Calculate absolute efficiencies at characterization distance
  vector<DetectorPeakResponse::EnergyEffPoint> abs_eff_pairs;
  for( const auto &pt : intrinsic_points )
  {
    const double solid_angle = calc_solid_angle( det_diameter / PhysicalUnits::cm, char_dist / PhysicalUnits::cm );
    const double air_trans = calc_air_transmission( pt.first, char_dist / PhysicalUnits::cm );
    const float abs_eff = static_cast<float>( pt.second * solid_angle * air_trans );

    abs_eff_pairs.push_back( {pt.first, abs_eff, {}} );
  }

  shared_ptr<DetectorPeakResponse> drf_absolute = make_shared<DetectorPeakResponse>( "AbsPairs", "Absolute pairs" );
  drf_absolute->setEfficiencyPoints( abs_eff_pairs, det_diameter, char_dist,
                                    DetectorPeakResponse::EffGeometryType::FarFieldAbsolute );

  // Verify both DRFs give same intrinsic efficiency at various energies
  const vector<float> test_energies = { 75.0f, 300.0f, 661.7f, 1460.0f, 2000.0f };

  for( const float E : test_energies )
  {
    const float eff_intrinsic = drf_intrinsic->farFieldIntrinsicEfficiency( E * PhysicalUnits::keV );
    const float eff_absolute = drf_absolute->farFieldIntrinsicEfficiency( E * PhysicalUnits::keV );

    // Should match within tolerance
    BOOST_CHECK_MESSAGE( close_enough(eff_intrinsic, eff_absolute, 0.05), // 5% tolerance for interpolation
                        "Intrinsic efficiencies should match at " + to_string(E) + " keV: " +
                        to_string(eff_intrinsic) + " vs " + to_string(eff_absolute) );
  }

  cout << "  Efficiency pairs tests passed" << endl;
}


BOOST_AUTO_TEST_CASE( test_reinterpret_as_far_field )
{
  cout << "\n\nTesting reinterpretAsFarFieldEfficiency..." << endl;

  // Read an ECC file to get a FixedGeomTotalAct DRF
  BOOST_REQUIRE_MESSAGE( !g_test_data_dir.empty(), "Test data directory not set" );

  const string ecc_file = SpecUtils::append_path( g_test_data_dir, "det_eff/Detective-X_in-situ.ecc" );
  if( !SpecUtils::is_file(ecc_file) )
  {
    cout << "  ECC file not found, skipping test" << endl;
    return;
  }

  ifstream input( ecc_file.c_str() );
  BOOST_REQUIRE( input.is_open() );

  shared_ptr<DetectorPeakResponse> drf_fixed;
  double source_area = 0.0, source_mass = 0.0;
  {
    const DetectorPeakResponse::EccParseResult ecc_result = DetectorPeakResponse::parseEccFile(input);
    drf_fixed = ecc_result.drf;
    source_area = ecc_result.sourceArea;
    source_mass = ecc_result.sourceMass;
  }

  BOOST_REQUIRE( drf_fixed != nullptr );
  BOOST_REQUIRE( drf_fixed->geometryType() == DetectorPeakResponse::EffGeometryType::FixedGeomTotalAct );

  // Reinterpret as far-field
  const double det_diameter = 7.62 * PhysicalUnits::cm; // 3-inch
  const double distance = 100.0 * PhysicalUnits::cm;

  shared_ptr<DetectorPeakResponse> drf_farfield;
  BOOST_CHECK_NO_THROW(
    drf_farfield = drf_fixed->reinterpretAsFarFieldAbsEfficiency( det_diameter, distance, true )
  );

  BOOST_REQUIRE( drf_farfield != nullptr );

  // Verify geometry type changed
  BOOST_CHECK( drf_farfield->geometryType() == DetectorPeakResponse::EffGeometryType::FarFieldAbsolute );

  // Verify efficiency values are preserved (should be same absolute efficiency)
  const vector<float> test_energies = { 100.0f, 500.0f, 1000.0f };
  for( const float E : test_energies )
  {
    // For a fixed-geometry DRF, efficiency() ignores the distance and gives the intrinsic
    //  value - it dispatches through efficiencyEval, whose fixed-geometry short circuit says
    //  distance and angles are meaningless.  It used to reach the flat-disk product instead,
    //  which for a DRF whose diameter is -1 depended on the caller passing a NEGATIVE
    //  distance; passing 1.0, as here, silently gave a solid-angle-scaled number.
    const double eff_fixed = drf_fixed->efficiency( E * PhysicalUnits::keV, 1.0 );
    BOOST_CHECK_EQUAL( eff_fixed,
                       static_cast<double>(drf_fixed->farFieldIntrinsicEfficiency( E * PhysicalUnits::keV )) );
    BOOST_CHECK_EQUAL( eff_fixed, drf_fixed->efficiency( E * PhysicalUnits::keV, -1.0 ) );

    // Use farFieldIntrinsicEfficiency() for far-field
    const float eff_farfield = drf_farfield->farFieldIntrinsicEfficiency( E * PhysicalUnits::keV );

    // These won't be exactly equal due to different geometry assumptions, but both should be valid
    BOOST_CHECK_MESSAGE( eff_fixed >= 0.0 && eff_farfield >= 0.0f,
                        "Both efficiencies should be non-negative at " + to_string(E) + " keV" );
  }

  cout << "  reinterpretAsFarFieldEfficiency tests passed" << endl;
}


BOOST_AUTO_TEST_CASE( test_convert_fixed_to_far_field )
{
  cout << "\n\nTesting convertFixedGeometryToFarField..." << endl;

  // Read an ECC file
  BOOST_REQUIRE_MESSAGE( !g_test_data_dir.empty(), "Test data directory not set" );

  const string ecc_file = SpecUtils::append_path( g_test_data_dir, "det_eff/Detective-X_in-situ.ecc" );
  if( !SpecUtils::is_file(ecc_file) )
  {
    cout << "  ECC file not found, skipping test" << endl;
    return;
  }

  ifstream input( ecc_file.c_str() );
  BOOST_REQUIRE( input.is_open() );

  shared_ptr<DetectorPeakResponse> drf_fixed;
  double source_area = 0.0, source_mass = 0.0;
  {
    const DetectorPeakResponse::EccParseResult ecc_result = DetectorPeakResponse::parseEccFile(input);
    drf_fixed = ecc_result.drf;
    source_area = ecc_result.sourceArea;
    source_mass = ecc_result.sourceMass;
  }

  BOOST_REQUIRE( drf_fixed != nullptr );
  BOOST_REQUIRE( drf_fixed->geometryType() == DetectorPeakResponse::EffGeometryType::FixedGeomTotalAct );

  // Convert to far-field
  const double det_diameter = 7.62 * PhysicalUnits::cm;
  const double distance = 50.0 * PhysicalUnits::cm;

  shared_ptr<DetectorPeakResponse> drf_converted;
  BOOST_CHECK_NO_THROW(
    drf_converted = drf_fixed->reinterpretAsFarFieldAbsEfficiency( det_diameter, distance, true )
  );

  BOOST_REQUIRE( drf_converted != nullptr );
  BOOST_CHECK( drf_converted->geometryType() == DetectorPeakResponse::EffGeometryType::FarFieldAbsolute );

  // Test that non-FixedGeomTotalAct doesnt throw exception
  shared_ptr<DetectorPeakResponse> drf_intrinsic = make_shared<DetectorPeakResponse>( "Test", "Test" );
  const vector<float> coeffs = { -5.0f, 0.5f };
  drf_intrinsic->fromExpOfLogPowerSeries( coeffs, {}, 0.0, det_diameter, PhysicalUnits::keV,
                                         50.0f, 3000.0f,
                                         DetectorPeakResponse::EffGeometryType::FarFieldIntrinsic );

  BOOST_CHECK_NO_THROW( drf_intrinsic->reinterpretAsFarFieldAbsEfficiency( det_diameter, distance, true ) );

  cout << "  convertFixedGeometryToFarField tests passed" << endl;
}


BOOST_AUTO_TEST_CASE( test_xml_serialization_round_trip )
{
  cout << "\n\nTesting XML serialization round-trip..." << endl;

  const double det_diameter = 5.08 * PhysicalUnits::cm;
  const double char_dist = 100.0 * PhysicalUnits::cm;

  // Test different efficiency forms and geometry types
  vector<shared_ptr<DetectorPeakResponse>> test_drfs;

  // 1. Exp-of-log, FarFieldIntrinsic
  {
    auto drf = make_shared<DetectorPeakResponse>( "ExpLog_Intrinsic", "Exp-log intrinsic test" );
    const vector<float> coeffs = { -5.0f, 0.5f, -0.01f };
    drf->fromExpOfLogPowerSeries( coeffs, {}, 0.0, det_diameter, PhysicalUnits::keV,
                                 50.0f, 3000.0f,
                                 DetectorPeakResponse::EffGeometryType::FarFieldIntrinsic );
    test_drfs.push_back( drf );
  }

  // 2. Exp-of-log, FarFieldAbsolute
  {
    auto drf = make_shared<DetectorPeakResponse>( "ExpLog_Absolute", "Exp-log absolute test" );
    const vector<float> coeffs = { -4.5f, 0.3f, -0.008f };
    drf->fromExpOfLogPowerSeries( coeffs, {}, char_dist, det_diameter, PhysicalUnits::keV,
                                 50.0f, 3000.0f,
                                 DetectorPeakResponse::EffGeometryType::FarFieldAbsolute );
    test_drfs.push_back( drf );
  }

  // 3. Formula, FarFieldIntrinsic
  {
    auto drf = make_shared<DetectorPeakResponse>( "Formula_Intrinsic", "Formula intrinsic test" );
    drf->setIntrinsicEfficiencyFormula( "1e-3 + 1e-4*Energy", det_diameter, PhysicalUnits::keV, 10.0, 3000.0,
                                       DetectorPeakResponse::EffGeometryType::FarFieldIntrinsic );
    
    test_drfs.push_back( drf );
  }

  // 4. Energy-efficiency pairs, FarFieldIntrinsic
  {
    auto drf = make_shared<DetectorPeakResponse>( "Pairs_Intrinsic", "Pairs intrinsic test" );
    vector<DetectorPeakResponse::EnergyEffPoint> pairs = {
      {100.0f, 0.05f, {}}, {500.0f, 0.15f, {}}, {1000.0f, 0.12f, {}}, {2000.0f, 0.08f, {}}
    };
    drf->setEfficiencyPoints( pairs, det_diameter, 0.0, DetectorPeakResponse::EffGeometryType::FarFieldIntrinsic );
    test_drfs.push_back( drf );
  }

  // 5. Pairs, FarFieldAbsolute
  {
    auto drf = make_shared<DetectorPeakResponse>( "Pairs_Absolute", "Pairs absolute test" );
    vector<DetectorPeakResponse::EnergyEffPoint> pairs = {
      {100.0f, 0.001f, {}}, {500.0f, 0.003f, {}}, {1000.0f, 0.0025f, {}}
    };
    drf->setEfficiencyPoints( pairs, det_diameter, char_dist, DetectorPeakResponse::EffGeometryType::FarFieldAbsolute );
    test_drfs.push_back( drf );
  }

  // Test round-trip for each DRF
  for( size_t i = 0; i < test_drfs.size(); ++i )
  {
    const auto &original = test_drfs[i];
    cout << "  Testing " << original->name() << "..." << endl;

    // Serialize to XML
    rapidxml::xml_document<char> doc;
    rapidxml::xml_node<char> *root = doc.allocate_node( rapidxml::node_element, "root" );
    doc.append_node( root );

    BOOST_CHECK_NO_THROW( original->toXml( root, &doc ) );

    // Find the DetectorPeakResponse node
    rapidxml::xml_node<char> *drf_node = root->first_node( "DetectorPeakResponse" );
    BOOST_REQUIRE_MESSAGE( drf_node != nullptr, "XML should contain DetectorPeakResponse node" );

    // Deserialize from XML
    auto restored = make_shared<DetectorPeakResponse>();
    BOOST_CHECK_NO_THROW( restored->fromXml( drf_node ) );

    // Compare using equalEnough
    BOOST_CHECK_NO_THROW( DetectorPeakResponse::equalEnough( *original, *restored ) );

    // Verify specific properties
    BOOST_CHECK_EQUAL( original->name(), restored->name() );
    BOOST_CHECK_EQUAL( original->description(), restored->description() );
    BOOST_CHECK( original->geometryType() == restored->geometryType() );
    BOOST_CHECK( original->efficiencyFcnType() == restored->efficiencyFcnType() );

    // Test efficiency values match
    const vector<float> test_energies = { 100.0f, 500.0f, 1000.0f };
    for( const float E : test_energies )
    {
      const float eff_orig = original->farFieldIntrinsicEfficiency( E * PhysicalUnits::keV );
      const float eff_rest = restored->farFieldIntrinsicEfficiency( E * PhysicalUnits::keV );

      BOOST_CHECK_MESSAGE( close_enough(eff_orig, eff_rest, 1e-4),
                          original->name() + ": efficiency mismatch at " + to_string(E) + " keV" );
    }
  }

  cout << "  XML serialization tests passed for " << test_drfs.size() << " DRFs" << endl;
}


BOOST_AUTO_TEST_CASE( test_url_serialization_round_trip )
{
  cout << "\n\nTesting URL serialization round-trip..." << endl;

  const double det_diameter = 5.08 * PhysicalUnits::cm;
  const double char_dist = 100.0 * PhysicalUnits::cm;

  // Test different DRF types
  vector<shared_ptr<DetectorPeakResponse>> test_drfs;

  // 1. Exp-of-log, FarFieldIntrinsic
  {
    auto drf = make_shared<DetectorPeakResponse>( "URL_ExpLog", "URL exp-log test" );
    const vector<float> coeffs = { -5.0f, 0.5f, -0.01f };
    drf->fromExpOfLogPowerSeries( coeffs, {}, 0.0, det_diameter, PhysicalUnits::keV,
                                 50.0f, 3000.0f,
                                 DetectorPeakResponse::EffGeometryType::FarFieldIntrinsic );
    test_drfs.push_back( drf );
  }

  // 2. FarFieldAbsolute
  {
    auto drf = make_shared<DetectorPeakResponse>( "URL_Absolute", "URL absolute test" );
    const vector<float> coeffs = { -4.8f, 0.4f };
    drf->fromExpOfLogPowerSeries( coeffs, {}, char_dist, det_diameter, PhysicalUnits::keV,
                                 50.0f, 3000.0f,
                                 DetectorPeakResponse::EffGeometryType::FarFieldAbsolute );
    test_drfs.push_back( drf );
  }

  // 3. Energy-efficiency pairs
  {
    auto drf = make_shared<DetectorPeakResponse>( "URL_Pairs", "URL pairs test" );
    vector<DetectorPeakResponse::EnergyEffPoint> pairs = {
      {100.0f, 0.05f, {}}, {500.0f, 0.15f, {}}, {1000.0f, 0.12f, {}}
    };
    drf->setEfficiencyPoints( pairs, det_diameter, 0.0,
                             DetectorPeakResponse::EffGeometryType::FarFieldIntrinsic );
    test_drfs.push_back( drf );
  }

  // Test round-trip for each DRF
  for( size_t i = 0; i < test_drfs.size(); ++i )
  {
    const auto &original = test_drfs[i];
    cout << "  Testing " << original->name() << "..." << endl;

    // Serialize to URL
    string url;
    BOOST_CHECK_NO_THROW( url = original->toAppUrl() );
    BOOST_CHECK_MESSAGE( !url.empty(), "URL should not be empty" );

    cout << "    URL length: " << url.length() << " chars" << endl;

    // Deserialize from URL
    auto restored = make_shared<DetectorPeakResponse>();
    BOOST_CHECK_NO_THROW( restored->fromAppUrl( url ) );

    // Verify basic properties match
    BOOST_CHECK_EQUAL( original->name(), restored->name() );
    BOOST_CHECK( original->geometryType() == restored->geometryType() );
    BOOST_CHECK( original->efficiencyFcnType() == restored->efficiencyFcnType() );

    // Test efficiency values match (with looser tolerance for URL encoding)
    const vector<float> test_energies = { 150.0f, 661.7f, 1460.0f };
    for( const float E : test_energies )
    {
      const float eff_orig = original->farFieldIntrinsicEfficiency( E * PhysicalUnits::keV );
      const float eff_rest = restored->farFieldIntrinsicEfficiency( E * PhysicalUnits::keV );

      // URL encoding has limited precision, use 0.1% tolerance
      const double rel_diff = fabs(eff_orig - eff_rest) / (std::max)(fabs(eff_orig), fabs(eff_rest));
      BOOST_CHECK_MESSAGE( rel_diff < 0.001,
                          original->name() + ": efficiency mismatch at " + to_string(E) + " keV: " +
                          to_string(eff_orig) + " vs " + to_string(eff_rest) );
    }
  }

  cout << "  URL serialization tests passed for " << test_drfs.size() << " DRFs" << endl;
}


// Parse command-line arguments to set data directories
struct GlobalFixture
{
  GlobalFixture()
  {
    const int argc = boost::unit_test::framework::master_test_suite().argc;
    char **argv = boost::unit_test::framework::master_test_suite().argv;

    for( int i = 1; i < argc; ++i )
    {
      const string arg = argv[i];

      if( arg.find("--datadir=") == 0 )
        g_data_dir = arg.substr( 10 );
      else if( arg.find("--testfiledir=") == 0 )
        g_test_data_dir = arg.substr( 14 );
    }

    cout << "\nTest configuration:" << endl;
    cout << "  Data directory: " << (g_data_dir.empty() ? "(not set)" : g_data_dir) << endl;
    cout << "  Test data directory: " << (g_test_data_dir.empty() ? "(not set)" : g_test_data_dir) << endl;

    // Set static data directory for GammaInteractionCalc and other components
    if( !g_data_dir.empty() )
    {
      try
      {
        InterSpec::setStaticDataDirectory( g_data_dir );
        cout << "  Static data directory set successfully" << endl;
      }catch( std::exception &e )
      {
        cerr << "  Warning: Failed to set static data directory: " << e.what() << endl;
      }
    }
  }
};

BOOST_GLOBAL_FIXTURE( GlobalFixture );


BOOST_AUTO_TEST_CASE( test_detector_setback_basics )
{
  cout << "\n\nTesting detector setback basics..." << endl;

  // Default setback should be 0
  DetectorPeakResponse drf( "TestDRF", "Test DRF for setback" );
  BOOST_CHECK_CLOSE( drf.detectorSetback(), 0.0, 1e-10 );

  // Setting a positive setback should work
  const double setback = 0.5 * PhysicalUnits::cm;
  BOOST_CHECK_NO_THROW( drf.setDetectorSetback( setback ) );
  BOOST_CHECK_CLOSE( drf.detectorSetback(), setback, 1e-10 );

  // Negative setback should throw
  BOOST_CHECK_THROW( drf.setDetectorSetback( -1.0 ), std::runtime_error );

  // Zero setback should be fine
  BOOST_CHECK_NO_THROW( drf.setDetectorSetback( 0.0 ) );
  BOOST_CHECK_CLOSE( drf.detectorSetback(), 0.0, 1e-10 );

  cout << "Detector setback basics passed" << endl;
}//test_detector_setback_basics


BOOST_AUTO_TEST_CASE( test_detector_setback_efficiency )
{
  cout << "\n\nTesting detector setback effect on efficiency..." << endl;

  const double det_diameter = 5.0 * PhysicalUnits::cm;
  const double distance = 25.0 * PhysicalUnits::cm;
  const double setback = 0.5 * PhysicalUnits::cm;

  // Create two DRFs with same intrinsic efficiency
  const vector<float> coeffs = { -5.0f, 0.5f, -0.01f };

  auto drf_with_setback = make_shared<DetectorPeakResponse>( "WithSetback", "Has setback" );
  drf_with_setback->fromExpOfLogPowerSeries( coeffs, {}, 0.0, det_diameter,
    PhysicalUnits::keV, 50.0f, 3000.0f,
    DetectorPeakResponse::EffGeometryType::FarFieldIntrinsic );
  drf_with_setback->setDetectorSetback( setback );

  auto drf_no_setback = make_shared<DetectorPeakResponse>( "NoSetback", "No setback" );
  drf_no_setback->fromExpOfLogPowerSeries( coeffs, {}, 0.0, det_diameter,
    PhysicalUnits::keV, 50.0f, 3000.0f,
    DetectorPeakResponse::EffGeometryType::FarFieldIntrinsic );

  // efficiency(energy, D) with setback S should equal efficiency(energy, D+S) without setback
  const float energy = 661.0f * PhysicalUnits::keV;
  const double eff_with_setback = drf_with_setback->efficiency( energy, distance );
  const double eff_no_setback_at_further_dist = drf_no_setback->efficiency( energy, distance + setback );

  BOOST_CHECK_MESSAGE( close_enough( eff_with_setback, eff_no_setback_at_further_dist, 1e-6 ),
    "efficiency(E, D) with setback S should equal efficiency(E, D+S) without setback: "
    + to_string(eff_with_setback) + " vs " + to_string(eff_no_setback_at_further_dist) );

  // efficiency with setback should be less than without (at same distance)
  const double eff_no_setback = drf_no_setback->efficiency( energy, distance );
  BOOST_CHECK_GT( eff_no_setback, eff_with_setback );

  cout << "Detector setback efficiency test passed" << endl;
}//test_detector_setback_efficiency


BOOST_AUTO_TEST_CASE( test_detector_setback_hash_stability )
{
  cout << "\n\nTesting detector setback hash stability..." << endl;

  const vector<float> coeffs = { -5.0f, 0.5f, -0.01f };
  const double det_diameter = 5.0 * PhysicalUnits::cm;

  // DRF with setback=0 should have same hash as DRF created without setback
  auto drf1 = make_shared<DetectorPeakResponse>( "HashTest1", "hash test" );
  drf1->fromExpOfLogPowerSeries( coeffs, {}, 0.0, det_diameter,
    PhysicalUnits::keV, 50.0f, 3000.0f,
    DetectorPeakResponse::EffGeometryType::FarFieldIntrinsic );

  auto drf2 = make_shared<DetectorPeakResponse>( "HashTest1", "hash test" );
  drf2->fromExpOfLogPowerSeries( coeffs, {}, 0.0, det_diameter,
    PhysicalUnits::keV, 50.0f, 3000.0f,
    DetectorPeakResponse::EffGeometryType::FarFieldIntrinsic );
  drf2->setDetectorSetback( 0.0 );

  BOOST_CHECK_EQUAL( drf1->hashValue(), drf2->hashValue() );

  // Changing setback to non-zero should change the hash
  drf2->setDetectorSetback( 1.0 * PhysicalUnits::cm );
  BOOST_CHECK_NE( drf1->hashValue(), drf2->hashValue() );

  cout << "Detector setback hash stability test passed" << endl;
}//test_detector_setback_hash_stability


BOOST_AUTO_TEST_CASE( test_detector_setback_xml_roundtrip )
{
  cout << "\n\nTesting detector setback XML round-trip..." << endl;

  const double det_diameter = 5.0 * PhysicalUnits::cm;
  const double setback = 1.44 * PhysicalUnits::cm;
  const vector<float> coeffs = { -5.0f, 0.5f, -0.01f };

  // Create DRF with setback
  auto original = make_shared<DetectorPeakResponse>( "SetbackXML", "XML setback test" );
  original->fromExpOfLogPowerSeries( coeffs, {}, 0.0, det_diameter,
    PhysicalUnits::keV, 50.0f, 3000.0f,
    DetectorPeakResponse::EffGeometryType::FarFieldIntrinsic );
  original->setDetectorSetback( setback );

  // Serialize to XML
  rapidxml::xml_document<char> doc;
  rapidxml::xml_node<char> *root = doc.allocate_node( rapidxml::node_element, "root" );
  doc.append_node( root );
  BOOST_CHECK_NO_THROW( original->toXml( root, &doc ) );

  // Deserialize from XML
  rapidxml::xml_node<char> *drf_node = root->first_node( "DetectorPeakResponse" );
  BOOST_REQUIRE( drf_node != nullptr );

  auto restored = make_shared<DetectorPeakResponse>();
  BOOST_CHECK_NO_THROW( restored->fromXml( drf_node ) );

  // Verify setback is preserved
  BOOST_CHECK_MESSAGE( close_enough( restored->detectorSetback(), setback, 1e-4 ),
    "Setback not preserved: " + to_string(restored->detectorSetback()) + " vs " + to_string(setback) );

  // Verify equalEnough passes
  BOOST_CHECK_NO_THROW( DetectorPeakResponse::equalEnough( *original, *restored ) );

  // Test backward compat: XML without DetectorSetback should give setback=0
  auto drf_no_setback = make_shared<DetectorPeakResponse>( "NoSetbackXML", "no setback" );
  drf_no_setback->fromExpOfLogPowerSeries( coeffs, {}, 0.0, det_diameter,
    PhysicalUnits::keV, 50.0f, 3000.0f,
    DetectorPeakResponse::EffGeometryType::FarFieldIntrinsic );

  rapidxml::xml_document<char> doc2;
  rapidxml::xml_node<char> *root2 = doc2.allocate_node( rapidxml::node_element, "root" );
  doc2.append_node( root2 );
  drf_no_setback->toXml( root2, &doc2 );

  auto restored2 = make_shared<DetectorPeakResponse>();
  restored2->fromXml( root2->first_node( "DetectorPeakResponse" ) );
  BOOST_CHECK_CLOSE( restored2->detectorSetback(), 0.0, 1e-10 );

  cout << "Detector setback XML round-trip test passed" << endl;
}//test_detector_setback_xml_roundtrip


BOOST_AUTO_TEST_CASE( test_detector_setback_url_roundtrip )
{
  cout << "\n\nTesting detector setback URL round-trip..." << endl;

  const double det_diameter = 5.0 * PhysicalUnits::cm;
  const double setback = 0.5 * PhysicalUnits::cm;
  const vector<float> coeffs = { -5.0f, 0.5f, -0.01f };

  // Create DRF with setback
  auto original = make_shared<DetectorPeakResponse>( "SetbackURL", "URL setback test" );
  original->fromExpOfLogPowerSeries( coeffs, {}, 25.0 * PhysicalUnits::cm, det_diameter,
    PhysicalUnits::keV, 50.0f, 3000.0f,
    DetectorPeakResponse::EffGeometryType::FarFieldAbsolute );
  original->setDetectorSetback( setback );

  // Serialize to URL
  string url;
  BOOST_CHECK_NO_THROW( url = original->toAppUrl() );
  BOOST_CHECK_MESSAGE( url.find("SETBK") != string::npos,
    "URL should contain SETBK parameter" );

  // Deserialize from URL
  auto restored = make_shared<DetectorPeakResponse>();
  BOOST_CHECK_NO_THROW( restored->fromAppUrl( url ) );

  // Verify setback is preserved
  BOOST_CHECK_MESSAGE( close_enough( restored->detectorSetback(), setback, 1e-3 ),
    "Setback not preserved in URL: " + to_string(restored->detectorSetback()) + " vs " + to_string(setback) );

  // Test backward compat: URL without SETBK should give setback=0
  auto drf_no_setback = make_shared<DetectorPeakResponse>( "NoSetbackURL", "no setback" );
  drf_no_setback->fromExpOfLogPowerSeries( coeffs, {}, 25.0 * PhysicalUnits::cm, det_diameter,
    PhysicalUnits::keV, 50.0f, 3000.0f,
    DetectorPeakResponse::EffGeometryType::FarFieldAbsolute );

  const string url2 = drf_no_setback->toAppUrl();
  BOOST_CHECK_MESSAGE( url2.find("SETBK") == string::npos,
    "URL for setback=0 DRF should NOT contain SETBK" );

  auto restored2 = make_shared<DetectorPeakResponse>();
  restored2->fromAppUrl( url2 );
  BOOST_CHECK_CLOSE( restored2->detectorSetback(), 0.0, 1e-10 );

  cout << "Detector setback URL round-trip test passed" << endl;
}//test_detector_setback_url_roundtrip


BOOST_AUTO_TEST_CASE( test_detector_setback_outx )
{
  cout << "\n\nTesting detector setback from ANGLE .outx file..." << endl;

  BOOST_REQUIRE_MESSAGE( !g_test_data_dir.empty(), "Test data directory not set (use --testfiledir=...)" );

  const string outx_file = SpecUtils::append_path( g_test_data_dir, "det_eff/Angle-example-efficiency.outx" );
  if( !SpecUtils::is_file(outx_file) )
  {
    cout << "  Skipping - OUTX file not found: " << outx_file << endl;
    return;
  }

  ifstream input( outx_file.c_str() );
  BOOST_REQUIRE( input.is_open() );

  shared_ptr<DetectorPeakResponse> drf = DetectorPeakResponse::parseAngleOutxFile( input );
  BOOST_REQUIRE( drf != nullptr );

  // The .outx file should have a positive setback (sum of endCap + vacuum + inactiveGe + housing layers)
  BOOST_CHECK_MESSAGE( drf->detectorSetback() > 0.0,
    "OUTX file should have positive setback, got: " + to_string(drf->detectorSetback() / PhysicalUnits::mm) + " mm" );

  cout << "  Setback from .outx: " << (drf->detectorSetback() / PhysicalUnits::mm) << " mm" << endl;
  cout << "Detector setback .outx test passed" << endl;
}//test_detector_setback_outx


BOOST_AUTO_TEST_CASE( test_detector_setback_common_drfs )
{
  cout << "\n\nTesting detector setback from common_drfs.tsv..." << endl;

  BOOST_REQUIRE_MESSAGE( !g_data_dir.empty(), "Data directory not set (use --datadir=...)" );

  const string drfs_file = SpecUtils::append_path( g_data_dir, "common_drfs.tsv" );
  if( !SpecUtils::is_file(drfs_file) )
  {
    cout << "  Skipping - common_drfs.tsv not found: " << drfs_file << endl;
    return;
  }

  ifstream input( drfs_file.c_str() );
  BOOST_REQUIRE( input.is_open() );

  vector<string> credits;
  vector<shared_ptr<DetectorPeakResponse>> drfs;
  DetectorPeakResponse::parseMultipleRelEffDrfCsv( input, credits, drfs );

  BOOST_REQUIRE_MESSAGE( !drfs.empty(), "Should parse at least one DRF from common_drfs.tsv" );

  // Check that some DRFs have non-zero setback (e.g., ORTEC Detective-DX has 0.5 cm)
  int drfs_with_setback = 0;
  for( const auto &drf : drfs )
  {
    if( drf->detectorSetback() > 0.0 )
    {
      drfs_with_setback++;
      cout << "  " << drf->name() << ": setback = "
           << (drf->detectorSetback() / PhysicalUnits::cm) << " cm" << endl;
    }
  }

  BOOST_CHECK_MESSAGE( drfs_with_setback > 0,
    "At least some DRFs in common_drfs.tsv should have non-zero setback" );

  cout << "Found " << drfs_with_setback << " DRFs with setback out of " << drfs.size() << " total" << endl;
  cout << "Detector setback common_drfs.tsv test passed" << endl;
}//test_detector_setback_common_drfs


// A CSV/TSV file holding a single DRF can be selected by the DRF's name or its description (the
//  name used to have to equal both, so naming the DRF always failed).
BOOST_AUTO_TEST_CASE( test_init_drf_from_name_single_csv_drf )
{
  BOOST_REQUIRE_MESSAGE( !g_data_dir.empty(), "Data directory not set (use --datadir=...)" );
  const string drfs_file = SpecUtils::append_path( g_data_dir, "common_drfs.tsv" );
  BOOST_REQUIRE( SpecUtils::is_file( drfs_file ) );

  // The comment and header lines, plus one DRF.
  const string wanted_prefix = "ORTEC Detective_LANL_025cm\t";
  string single_drf;
  {
    ifstream input( drfs_file.c_str(), ios::binary );
    BOOST_REQUIRE( input.is_open() );
    string line;
    while( SpecUtils::safe_get_line( input, line ) )
    {
      if( line.empty() || (line[0] == '#') || (line.find_first_not_of( "\t\r" ) == string::npos)
          || SpecUtils::starts_with( line, wanted_prefix.c_str() ) )
        single_drf += line + "\n";
    }
  }

  const string tmp_file = SpecUtils::temp_file_name( "InterSpec_single_drf", SpecUtils::temp_dir() ) + ".tsv";
  {
    ofstream output( tmp_file.c_str(), ios::binary );
    output << single_drf;
  }

  vector<shared_ptr<DetectorPeakResponse>> drfs;
  {
    ifstream input( tmp_file.c_str(), ios::binary );
    vector<string> credits;
    DetectorPeakResponse::parseMultipleRelEffDrfCsv( input, credits, drfs );
  }
  BOOST_REQUIRE_EQUAL( drfs.size(), 1 );
  BOOST_REQUIRE( drfs[0] );
  const string name = drfs[0]->name(), description = drfs[0]->description();
  BOOST_REQUIRE_MESSAGE( name != description, "the test needs a DRF whose name and description differ" );

  shared_ptr<DetectorPeakResponse> by_name;
  BOOST_CHECK_NO_THROW( by_name = BatchActivity::init_drf_from_name( tmp_file, name ) );
  BOOST_CHECK( by_name && (by_name->name() == name) );

  if( !description.empty() )
  {
    shared_ptr<DetectorPeakResponse> by_description;
    BOOST_CHECK_NO_THROW( by_description = BatchActivity::init_drf_from_name( tmp_file, description ) );
    BOOST_CHECK( by_description && (by_description->name() == name) );
  }

  BOOST_CHECK_THROW( BatchActivity::init_drf_from_name( tmp_file, "not the DRF's name" ), std::exception );

  SpecUtils::remove_file( tmp_file );
}//test_init_drf_from_name_single_csv_drf


// The text in files from spreadsheet programs, or ISOCS, can be Windows-1252, where "\xE9" is an accented "e".
BOOST_AUTO_TEST_CASE( test_detector_names_not_utf8 )
{
  const string utf8_name = "D\xC3\xA9tecteur", win_name = "D\xE9tecteur";

  for( const string &name : { utf8_name, win_name } )
  {
    istringstream table( name + "\t\t" + name + "\t-3\t-0.5\t0\t0\t0\t0\t0\t0\t\t\t\t25\t2.54\n" );
    vector<string> credits;
    vector<shared_ptr<DetectorPeakResponse>> drfs;
    DetectorPeakResponse::parseMultipleRelEffDrfCsv( table, credits, drfs );
    BOOST_REQUIRE_EQUAL( drfs.size(), 1 );
    BOOST_CHECK_EQUAL( drfs[0]->name(), utf8_name );
    BOOST_CHECK_EQUAL( drfs[0]->description(), utf8_name + " - from Relative Eff. File" );

    istringstream make_drf( "# Detector Response Function generated by InterSpec 20260930T120000\n# Name," + name + "\n"
              "# Description," + name + "\n# Efficiency equation, where x is energy in keV\n"
              "# Name,Relative Eff,eff.c name,c0,c1,c2,c3,c4,c5,c6,c7,p0,p1,p2,Calib Distance,Radius (cm),G factor,GeometryType\n"
              + name + " Intrinsic,,,2,-1,,,,,,,,,,0.0,3.81,0.5,FarField\n" );
    const shared_ptr<DetectorPeakResponse> from_make_drf = DetectorPeakResponse::parseInterSpecRelEffCsv( make_drf );
    BOOST_REQUIRE( from_make_drf );
    BOOST_CHECK_EQUAL( from_make_drf->name(), utf8_name );
    BOOST_CHECK_EQUAL( from_make_drf->description(), utf8_name );

    istringstream ecc( "ISOCS_file_name: PointSource.gis\nDetector_name: " + name + "\nComment: " + name + "\n"
              "keV_eff_%err_effw_%cnvrg(i)_%cnvrg(i-1)_pntsN:    45.00    1.07165e-4   15.0    5.61115e-13   0.0   0.0  1022\n"
              "keV_eff_%err_effw_%cnvrg(i)_%cnvrg(i-1)_pntsN:    60.00    1.64972e-4   10.0    8.63793e-13   0.0   0.0  1022\n"
              "keV_eff_%err_effw_%cnvrg(i)_%cnvrg(i-1)_pntsN:    80.00    1.97791e-4   10.0    1.03563e-12   0.0   0.0  1022\n"
              "keV_eff_%err_effw_%cnvrg(i)_%cnvrg(i-1)_pntsN:   100.00    2.03584e-4   10.0    1.06596e-12   0.0   0.0  1022\n" );
    const shared_ptr<DetectorPeakResponse> from_ecc = DetectorPeakResponse::parseEccFile( ecc ).drf;
    BOOST_REQUIRE( from_ecc );
    BOOST_CHECK_EQUAL( from_ecc->name(), utf8_name + " - PointSource.gis" );
    BOOST_CHECK_MESSAGE( SpecUtils::contains( from_ecc->description(), utf8_name.c_str() ), from_ecc->description() );
  }//for( const string &name : { utf8_name, win_name } )
}//test_detector_names_not_utf8


// Earlier versions wrote a name that is not UTF-8 to links, and to the XML in N42 files and saved states, as it was.
BOOST_AUTO_TEST_CASE( test_saved_detector_names_not_utf8 )
{
  const string utf8_name = "D\xC3\xA9tecteur", utf8_description = "\xC3\x89talon";
  DetectorPeakResponse original( "Detecteur", "Etalon" );
  original.setIntrinsicEfficiencyFormula( "0.5", 5.08*PhysicalUnits::cm, PhysicalUnits::keV, 0.0f, 0.0f,
                                          DetectorPeakResponse::EffGeometryType::FarFieldIntrinsic );

  string url = original.toAppUrl();
  BOOST_REQUIRE( SpecUtils::contains( url, "Detecteur" ) && SpecUtils::contains( url, "Etalon" ) );
  string utf8_url = url;
  SpecUtils::ireplace_all( url, "Detecteur", "D%E9tecteur" );
  SpecUtils::ireplace_all( url, "Etalon", "%C9talon" );
  SpecUtils::ireplace_all( utf8_url, "Detecteur", "D%C3%A9tecteur" );
  SpecUtils::ireplace_all( utf8_url, "Etalon", "%C3%89talon" );
  for( const string &link : { utf8_url, url } )
  {
    shared_ptr<DetectorPeakResponse> from_url;
    BOOST_REQUIRE_NO_THROW( from_url = DetectorPeakResponse::parseFromAppUrl( link ) );
    BOOST_CHECK_EQUAL( from_url->name(), utf8_name );
    BOOST_CHECK_EQUAL( from_url->description(), utf8_description );
    BOOST_CHECK_EQUAL( from_url->hashValue(), original.hashValue() );
  }

  rapidxml::xml_document<char> doc;
  original.toXml( &doc, &doc );
  string xml;
  rapidxml::print( std::back_inserter(xml), doc, 0 );
  BOOST_REQUIRE( SpecUtils::contains( xml, "Detecteur" ) && SpecUtils::contains( xml, "Etalon" ) );
  string utf8_xml = xml;
  SpecUtils::ireplace_all( xml, "Detecteur", "D\xE9tecteur" );
  SpecUtils::ireplace_all( xml, "Etalon", "\xC9talon" );
  SpecUtils::ireplace_all( utf8_xml, "Detecteur", utf8_name.c_str() );
  SpecUtils::ireplace_all( utf8_xml, "Etalon", utf8_description.c_str() );
  for( string text : { utf8_xml, xml } )
  {
    rapidxml::xml_document<char> read_doc;
    read_doc.parse<rapidxml::parse_trim_whitespace>( &(text[0]) );
    DetectorPeakResponse from_xml;
    BOOST_REQUIRE_NO_THROW( from_xml.fromXml( read_doc.first_node() ) );
    BOOST_CHECK_EQUAL( from_xml.name(), utf8_name );
    BOOST_CHECK_EQUAL( from_xml.description(), utf8_description );
    BOOST_CHECK_EQUAL( from_xml.hashValue(), original.hashValue() );
  }
}//test_saved_detector_names_not_utf8


BOOST_AUTO_TEST_CASE( test_detector_setback_gadras )
{
  cout << "\n\nTesting detector setback from GADRAS Detector.dat..." << endl;

  BOOST_REQUIRE_MESSAGE( !g_data_dir.empty(), "Data directory not set (use --datadir=...)" );

  // Find a GADRAS detector that has field 40 (det setback) > 0
  const string gadras_dir = SpecUtils::append_path( g_data_dir, "GenericGadrasDetectors" );
  if( !SpecUtils::is_directory(gadras_dir) )
  {
    cout << "  Skipping - GenericGadrasDetectors directory not found" << endl;
    return;
  }

  // Try to find a detector with a non-zero setback
  // NaI 1x1 has setback of 0.5 cm per the data
  const vector<string> detectors_to_try = { "NaI 1x1", "NaI 2x2", "NaI 3x3" };

  for( const string &det_name : detectors_to_try )
  {
    const string det_dir = SpecUtils::append_path( gadras_dir, det_name );
    const string det_dat = SpecUtils::append_path( det_dir, "Detector.dat" );
    const string eff_csv = SpecUtils::append_path( det_dir, "Efficiency.csv" );

    if( !SpecUtils::is_file(det_dat) || !SpecUtils::is_file(eff_csv) )
      continue;

    ifstream dat_input( det_dat.c_str() );
    ifstream csv_input( eff_csv.c_str() );

    if( !dat_input.is_open() || !csv_input.is_open() )
      continue;

    DetectorPeakResponse drf;
    try
    {
      drf.fromGadrasDefinition( csv_input, dat_input );
    }catch( std::exception &e )
    {
      cout << "  Failed to parse " << det_name << ": " << e.what() << endl;
      continue;
    }

    cout << "  " << det_name << " setback: " << (drf.detectorSetback() / PhysicalUnits::cm) << " cm" << endl;

    // The NaI 1x1 should have setback of 0.5 cm
    if( det_name == "NaI 1x1" )
    {
      BOOST_CHECK_MESSAGE( close_enough( drf.detectorSetback(), 0.5 * PhysicalUnits::cm, 0.01 ),
        "NaI 1x1 should have setback of ~0.5 cm, got: "
        + to_string(drf.detectorSetback() / PhysicalUnits::cm) + " cm" );
    }
  }//for( const string &det_name : detectors_to_try )

  cout << "Detector setback GADRAS test passed" << endl;
}//test_detector_setback_gadras


BOOST_AUTO_TEST_CASE( test_read_gameff_csv )
{
  cout << "\n\nTesting gamEff CSV file reading..." << endl;

  BOOST_REQUIRE_MESSAGE( !g_test_data_dir.empty(), "Test data directory not set" );

  const string csv_file = SpecUtils::append_path( g_test_data_dir,
    "det_eff/25-163U01_ES2502_23003-1-F-1_gamEff.csv" );
  BOOST_REQUIRE_MESSAGE( SpecUtils::is_file( csv_file ), "gamEff CSV not found: " + csv_file );

  ifstream input( csv_file.c_str() );
  BOOST_REQUIRE_MESSAGE( input.is_open(), "Failed to open gamEff CSV" );

  DetectorPeakResponse::EffCsvParseResult result;
  BOOST_CHECK_NO_THROW( result = DetectorPeakResponse::parseEfficiencyCsvFile( input ) );

  BOOST_REQUIRE_MESSAGE( result.drf != nullptr, "gamEff parsing should return valid DRF" );
  BOOST_CHECK_MESSAGE( result.drf->isValid(), "gamEff DRF should be valid" );
  BOOST_CHECK_MESSAGE( !result.is_gadras_format, "gamEff should NOT be detected as GADRAS format" );

  BOOST_CHECK_MESSAGE( result.drf->geometryType() == DetectorPeakResponse::EffGeometryType::FixedGeomTotalAct,
                       "gamEff DRF should have FixedGeomTotalAct geometry" );
  BOOST_CHECK_MESSAGE( result.drf->efficiencyFcnType() == DetectorPeakResponse::EfficiencyFnctForm::kEnergyEfficiencyPairs,
                       "gamEff DRF should use energy-efficiency pairs" );
  BOOST_CHECK_MESSAGE( result.drf->drfSource() == DetectorPeakResponse::DrfSource::UserImportedEfficiencyCsvDrf,
                       "gamEff DRF should have UserImportedEfficiencyCsvDrf source" );

  // Check first data point: 48.814 keV, 3.098e-03
  const float eff_first = result.drf->farFieldIntrinsicEfficiency( 48.814f * static_cast<float>(PhysicalUnits::keV) );
  BOOST_CHECK_MESSAGE( close_enough( eff_first, 3.098e-03, 0.01 ),
    "gamEff first point efficiency: " + to_string( eff_first ) + " vs expected 3.098e-03" );

  // All efficiencies should be < 1.0 (fractional, not percentage)
  BOOST_CHECK_MESSAGE( eff_first < 1.0f, "gamEff efficiencies should be fractional (< 1.0)" );

  cout << "Successfully parsed gamEff CSV file" << endl;
}//test_read_gameff_csv


BOOST_AUTO_TEST_CASE( test_read_run_effoutput_csv )
{
  cout << "\n\nTesting Run_effoutput CSV file reading..." << endl;

  BOOST_REQUIRE_MESSAGE( !g_test_data_dir.empty(), "Test data directory not set" );

  const string csv_file = SpecUtils::append_path( g_test_data_dir,
    "det_eff/Run_effoutput_BIG8_Foil_86mm_110p_Abs-1.csv" );
  BOOST_REQUIRE_MESSAGE( SpecUtils::is_file( csv_file ), "Run_effoutput CSV not found: " + csv_file );

  ifstream input( csv_file.c_str() );
  BOOST_REQUIRE_MESSAGE( input.is_open(), "Failed to open Run_effoutput CSV" );

  DetectorPeakResponse::EffCsvParseResult result;
  BOOST_CHECK_NO_THROW( result = DetectorPeakResponse::parseEfficiencyCsvFile( input ) );

  BOOST_REQUIRE_MESSAGE( result.drf != nullptr, "Run_effoutput parsing should return valid DRF" );
  BOOST_CHECK_MESSAGE( result.drf->isValid(), "Run_effoutput DRF should be valid" );
  BOOST_CHECK_MESSAGE( !result.is_gadras_format, "Run_effoutput should NOT be detected as GADRAS format" );

  BOOST_CHECK_MESSAGE( result.drf->geometryType() == DetectorPeakResponse::EffGeometryType::FixedGeomTotalAct,
                       "Run_effoutput DRF should have FixedGeomTotalAct geometry" );
  BOOST_CHECK_MESSAGE( result.drf->drfSource() == DetectorPeakResponse::DrfSource::UserImportedEfficiencyCsvDrf,
                       "Run_effoutput DRF should have UserImportedEfficiencyCsvDrf source" );

  // Check first data point: Energy=34.9731 keV, Eff=2.93E-06 (column 4, "Eff")
  const float eff_first = result.drf->farFieldIntrinsicEfficiency( 34.9731f * static_cast<float>(PhysicalUnits::keV) );
  BOOST_CHECK_MESSAGE( close_enough( eff_first, 2.93e-06, 0.02 ),
    "Run_effoutput first point efficiency: " + to_string( eff_first ) + " vs expected 2.93e-06" );

  // All efficiencies should be < 1.0 (fractional, not percentage)
  BOOST_CHECK_MESSAGE( eff_first < 1.0f, "Run_effoutput efficiencies should be fractional (< 1.0)" );

  cout << "Successfully parsed Run_effoutput CSV file" << endl;
}//test_read_run_effoutput_csv


BOOST_AUTO_TEST_CASE( test_read_gadras_csv_standalone )
{
  cout << "\n\nTesting standalone GADRAS Efficiency.csv reading..." << endl;

  BOOST_REQUIRE_MESSAGE( !g_data_dir.empty(), "Data directory not set" );

  const string csv_file = SpecUtils::append_path( g_data_dir,
    "GenericGadrasDetectors/HPGe 40%/Efficiency.csv" );
  BOOST_REQUIRE_MESSAGE( SpecUtils::is_file( csv_file ), "GADRAS Efficiency.csv not found: " + csv_file );

  ifstream input( csv_file.c_str() );
  BOOST_REQUIRE_MESSAGE( input.is_open(), "Failed to open GADRAS Efficiency.csv" );

  DetectorPeakResponse::EffCsvParseResult result;
  BOOST_CHECK_NO_THROW( result = DetectorPeakResponse::parseEfficiencyCsvFile( input ) );

  BOOST_REQUIRE_MESSAGE( result.drf != nullptr, "GADRAS CSV parsing should return valid DRF" );
  BOOST_CHECK_MESSAGE( result.drf->isValid(), "GADRAS CSV DRF should be valid" );
  BOOST_CHECK_MESSAGE( result.is_gadras_format, "GADRAS CSV should be detected as GADRAS format" );

  BOOST_CHECK_MESSAGE( result.drf->geometryType() == DetectorPeakResponse::EffGeometryType::FixedGeomTotalAct,
                       "GADRAS CSV DRF should have FixedGeomTotalAct geometry (before reinterpretation)" );

  // Efficiency at ~100 keV should be around 0.49899 (from file: 49.899%)
  // The exact energy may not be in the file, so use farFieldIntrinsicEfficiency which interpolates
  const float eff_100 = result.drf->farFieldIntrinsicEfficiency( 100.0f * static_cast<float>(PhysicalUnits::keV) );
  BOOST_CHECK_MESSAGE( (eff_100 > 0.0f) && (eff_100 <= 1.0f),
    "GADRAS CSV efficiency should be in [0, 1] after percentage conversion, got: " + to_string( eff_100 ) );

  cout << "Successfully parsed standalone GADRAS Efficiency.csv" << endl;
}//test_read_gadras_csv_standalone


BOOST_AUTO_TEST_CASE( test_gadras_ptot_total_efficiency )
{
  cout << "\n\nTesting GADRAS PTOT -> total efficiency..." << endl;

  BOOST_REQUIRE_MESSAGE( !g_data_dir.empty(), "Data directory not set" );

  const string csv_file = SpecUtils::append_path( g_data_dir,
    "GenericGadrasDetectors/HPGe 40%/Efficiency.csv" );
  BOOST_REQUIRE_MESSAGE( SpecUtils::is_file( csv_file ), "GADRAS Efficiency.csv not found: " + csv_file );

  ifstream input( csv_file.c_str() );
  BOOST_REQUIRE( input.is_open() );

  DetectorPeakResponse::EffCsvParseResult result;
  BOOST_REQUIRE_NO_THROW( result = DetectorPeakResponse::parseEfficiencyCsvFile( input ) );
  BOOST_REQUIRE( result.drf && result.drf->isValid() );

  // The GADRAS Efficiency.csv has a "PTOT" column -> a total efficiency curve.
  BOOST_REQUIRE_MESSAGE( result.drf->hasTotalEfficiency(),
                         "GADRAS CSV with a PTOT column should populate total efficiency" );

  // Total efficiency should be finite, non-negative, and >= the full-energy
  //  efficiency at every (mid-range) energy.  Note: GADRAS efficiencies can
  //  legitimately exceed 100% (see the comment in parseEfficiencyCsvFile), so
  //  there is no tight upper bound.
  for( const float energy : { 200.0f, 500.0f, 661.7f, 1332.5f, 2000.0f } )
  {
    const float full = result.drf->farFieldIntrinsicEfficiency( energy * static_cast<float>(PhysicalUnits::keV) );
    const float total = result.drf->totalIntrinsicEfficiency( energy * static_cast<float>(PhysicalUnits::keV) );
    BOOST_CHECK_MESSAGE( (total >= 0.0f) && std::isfinite(total),
      "Total efficiency invalid at " + to_string(energy) + " keV: " + to_string(total) );
    BOOST_CHECK_MESSAGE( total >= (full - 1.0E-4f),
      "Total efficiency (" + to_string(total) + ") should be >= full-energy ("
      + to_string(full) + ") at " + to_string(energy) + " keV" );
  }

  // Reading total efficiency must change the DRF hash relative to one without
  //  it (this is the accepted lineage break) - confirm by clearing it.
  auto drf_no_total = make_shared<DetectorPeakResponse>( *result.drf );
  const uint64_t hash_with_total = drf_no_total->hashValue();
  drf_no_total->setTotalEfficiencyCurve( nullptr );
  BOOST_CHECK_NE( hash_with_total, drf_no_total->hashValue() );

  // The full GADRAS read path (Efficiency.csv + Detector.dat) carries the
  //  total efficiency across into the far-field-intrinsic DRF.
  const string det_dir = SpecUtils::append_path( g_data_dir, "GenericGadrasDetectors/HPGe 40%" );
  DetectorPeakResponse gadras_drf;
  BOOST_REQUIRE_NO_THROW( gadras_drf.fromGadrasDirectory( det_dir ) );
  BOOST_CHECK_MESSAGE( gadras_drf.hasTotalEfficiency(),
                       "fromGadrasDirectory should carry the PTOT total efficiency across" );

  // And it must survive an XML round-trip.
  rapidxml::xml_document<char> doc;
  rapidxml::xml_node<char> *parent = doc.allocate_node( rapidxml::node_element, "Parent" );
  doc.append_node( parent );
  gadras_drf.toXml( parent, &doc );

  auto restored = make_shared<DetectorPeakResponse>();
  BOOST_REQUIRE_NO_THROW( restored->fromXml( parent->first_node("DetectorPeakResponse") ) );
  BOOST_CHECK( restored->hasTotalEfficiency() );
  BOOST_CHECK_EQUAL( restored->hashValue(), gadras_drf.hashValue() );

  cout << "GADRAS PTOT total efficiency passed" << endl;
}//test_gadras_ptot_total_efficiency


BOOST_AUTO_TEST_CASE( test_parseDetectorDatGeometry )
{
  cout << "\n\nTesting Detector.dat geometry parsing..." << endl;

  BOOST_REQUIRE_MESSAGE( !g_data_dir.empty(), "Data directory not set" );

  const string dat_file = SpecUtils::append_path( g_data_dir,
    "GenericGadrasDetectors/HPGe 40%/Detector.dat" );
  BOOST_REQUIRE_MESSAGE( SpecUtils::is_file( dat_file ), "Detector.dat not found: " + dat_file );

  ifstream input( dat_file.c_str() );
  BOOST_REQUIRE_MESSAGE( input.is_open(), "Failed to open Detector.dat" );

  float diameter = 0.0f, setback = 0.0f;
  BOOST_CHECK_NO_THROW(
    DetectorPeakResponse::parseDetectorDatGeometry( input, diameter, setback )
  );

  BOOST_CHECK_MESSAGE( diameter > 0.0f,
    "Detector diameter should be positive, got: " + to_string( diameter / static_cast<float>(PhysicalUnits::cm) ) + " cm" );

  // Compare with the diameter from fromGadrasDirectory
  const string det_dir = SpecUtils::append_path( g_data_dir, "GenericGadrasDetectors/HPGe 40%" );
  DetectorPeakResponse drf_full;
  BOOST_CHECK_NO_THROW( drf_full.fromGadrasDirectory( det_dir ) );

  BOOST_CHECK_MESSAGE( close_enough( diameter, drf_full.detectorDiameter(), 0.01 ),
    "parseDetectorDatGeometry diameter (" + to_string( diameter / static_cast<float>(PhysicalUnits::cm) ) +
    " cm) should match fromGadrasDirectory (" +
    to_string( drf_full.detectorDiameter() / static_cast<float>(PhysicalUnits::cm) ) + " cm)" );

  cout << "Successfully parsed Detector.dat geometry" << endl;
}//test_parseDetectorDatGeometry


BOOST_AUTO_TEST_CASE( test_total_efficiency_basics )
{
  cout << "\n\nTesting total efficiency basics..." << endl;

  const double det_diameter = 5.0 * PhysicalUnits::cm;
  const vector<float> coeffs = { -5.0f, 0.5f, -0.01f };

  auto drf = make_shared<DetectorPeakResponse>( "TotalEffTest", "total eff test" );
  drf->fromExpOfLogPowerSeries( coeffs, {}, 0.0, det_diameter, PhysicalUnits::keV,
                               50.0f, 3000.0f,
                               DetectorPeakResponse::EffGeometryType::FarFieldIntrinsic );

  BOOST_CHECK( !drf->hasTotalEfficiency() );
  BOOST_CHECK( !drf->totalEfficiencyCurve() );
  BOOST_CHECK_THROW( drf->totalIntrinsicEfficiency( 661.0f ), std::runtime_error );
  BOOST_CHECK_THROW( drf->totalEfficiency( 661.0f, 100.0*PhysicalUnits::cm ), std::runtime_error );

  // Set a pairs-based total efficiency curve
  vector<DetectorPeakResponse::EnergyEfficiencyPair> pairs;
  for( size_t i = 0; i < 10; ++i )
  {
    DetectorPeakResponse::EnergyEfficiencyPair p;
    p.energy = 50.0f + 300.0f*i;
    p.efficiency = 0.9f * exp( -0.0005f * p.energy ) + 0.02f;
    pairs.push_back( p );
  }

  auto curve = make_shared<DetectorEfficiencyCurve>();
  curve->setFromPairs( pairs, static_cast<float>(PhysicalUnits::keV) );

  const uint64_t hash_before = drf->hashValue();
  drf->setTotalEfficiencyCurve( curve );
  BOOST_CHECK( drf->hasTotalEfficiency() );
  BOOST_CHECK_NE( drf->hashValue(), hash_before );

  // Total intrinsic efficiency matches akima interpolation of the pairs
  for( const float energy : { 75.0f, 661.0f, 2000.0f } )
  {
    const float expected = DetectorPeakResponse::akimaInterpolate( energy, pairs );
    BOOST_CHECK( close_enough( drf->totalIntrinsicEfficiency(energy), expected, 1e-6 ) );
  }

  // totalEfficiency(energy,dist) applies the same solid angle as efficiency(energy,dist)
  const double dist = 50.0 * PhysicalUnits::cm;
  const double frac_solid = DetectorPeakResponse::fractionalSolidAngle( det_diameter, dist );
  BOOST_CHECK( close_enough( drf->totalEfficiency( 661.0f, dist ),
                             frac_solid * drf->totalIntrinsicEfficiency(661.0f), 1e-6 ) );

  // Total efficiency should be >= full-energy efficiency for a real detector
  BOOST_CHECK_GT( drf->totalIntrinsicEfficiency(661.0f), drf->farFieldIntrinsicEfficiency(661.0f) );

  // Clearing restores the original hash
  drf->setTotalEfficiencyCurve( nullptr );
  BOOST_CHECK( !drf->hasTotalEfficiency() );
  BOOST_CHECK_EQUAL( drf->hashValue(), hash_before );

  cout << "Total efficiency basics passed" << endl;
}//test_total_efficiency_basics


namespace
{
  // Builds a DRF with both new optional fields set, for round-trip tests.
  shared_ptr<DetectorPeakResponse> make_drf_with_new_fields()
  {
    const double det_diameter = 5.0 * PhysicalUnits::cm;
    const vector<float> coeffs = { -5.0f, 0.5f, -0.01f };

    auto drf = make_shared<DetectorPeakResponse>( "NewFieldsTest", "new fields test" );
    drf->fromExpOfLogPowerSeries( coeffs, {}, 0.0, det_diameter, PhysicalUnits::keV,
                                 50.0f, 3000.0f,
                                 DetectorPeakResponse::EffGeometryType::FarFieldIntrinsic );

    // Full-energy efficiency uncertainty: node covariance + coef covariance
    const vector<float> uncert_energies = { 59.5f, 122.0f, 661.7f, 1332.5f };
    const vector<float> uncert_vals = { 0.09f, 0.06f, 0.045f, 0.055f };
    shared_ptr<DetectorEfficiencyUncert> tmp
                = DetectorEfficiencyUncert::fromPointUncerts( uncert_energies, uncert_vals );
    auto uncert = make_shared<DetectorEfficiencyUncert>( *tmp );

    uncert->setCoefficientCovariance( { 1.0E-4f, -2.0E-5f, 0.0f,
                                        -2.0E-5f, 4.0E-5f, 0.0f,
                                        0.0f, 0.0f, 9.0E-6f }, PhysicalUnits::keV );
    drf->setEfficiencyUncert( uncert );

    // Total efficiency with its own uncertainty
    auto total = make_shared<DetectorEfficiencyCurve>();
    total->setFromExpOfLogPowerSeries( { -1.5f, 0.4f, -0.08f }, {},
                                       static_cast<float>(PhysicalUnits::keV) );
    total->setUncertainty( DetectorEfficiencyUncert::fromPointUncerts(
                            { 60.0f, 700.0f, 2300.0f }, { 0.1f, 0.05f, 0.07f } ) );
    drf->setTotalEfficiencyCurve( total );

    return drf;
  }//make_drf_with_new_fields()
}//namespace


BOOST_AUTO_TEST_CASE( test_xml_v5_roundtrip )
{
  cout << "\n\nTesting XML v5 round-trip..." << endl;

  shared_ptr<DetectorPeakResponse> orig = make_drf_with_new_fields();

  rapidxml::xml_document<char> doc;
  rapidxml::xml_node<char> *parent = doc.allocate_node( rapidxml::node_element, "Parent" );
  doc.append_node( parent );
  orig->toXml( parent, &doc );

  const rapidxml::xml_node<char> *drf_node = parent->first_node( "DetectorPeakResponse" );
  BOOST_REQUIRE( drf_node );

  // Version attribute should be 5, since the new fields are present
  const rapidxml::xml_attribute<char> *version_attr = drf_node->first_attribute( "version" );
  BOOST_REQUIRE( version_attr );
  BOOST_CHECK_EQUAL( string(version_attr->value()), "5" );

  auto restored = make_shared<DetectorPeakResponse>();
  BOOST_REQUIRE_NO_THROW( restored->fromXml( drf_node ) );

  // Float parsing may differ in the last ULP, so use the tolerant comparisons
  BOOST_REQUIRE( restored->efficiencyUncert() );
  BOOST_CHECK_NO_THROW( DetectorEfficiencyUncert::equalEnough( *restored->efficiencyUncert(),
                                                          *orig->efficiencyUncert() ) );
  BOOST_REQUIRE( restored->hasTotalEfficiency() );
  BOOST_CHECK_NO_THROW( DetectorEfficiencyCurve::equalEnough( *restored->totalEfficiencyCurve(),
                                                         *orig->totalEfficiencyCurve() ) );
  BOOST_REQUIRE( restored->totalEfficiencyCurve()->uncertainty() );

#if( PERFORM_DEVELOPER_CHECKS )
  BOOST_CHECK_NO_THROW( DetectorPeakResponse::equalEnough( *orig, *restored ) );
#endif

  // A DRF without the new fields must keep writing a version <= 4
  {
    const double det_diameter = 5.0 * PhysicalUnits::cm;
    auto plain = make_shared<DetectorPeakResponse>( "Plain", "plain test" );
    plain->fromExpOfLogPowerSeries( { -5.0f, 0.5f }, {}, 0.0, det_diameter, PhysicalUnits::keV,
                                   50.0f, 3000.0f,
                                   DetectorPeakResponse::EffGeometryType::FarFieldIntrinsic );

    rapidxml::xml_document<char> doc2;
    rapidxml::xml_node<char> *parent2 = doc2.allocate_node( rapidxml::node_element, "Parent" );
    doc2.append_node( parent2 );
    plain->toXml( parent2, &doc2 );

    const rapidxml::xml_node<char> *plain_node = parent2->first_node( "DetectorPeakResponse" );
    BOOST_REQUIRE( plain_node );
    const rapidxml::xml_attribute<char> *plain_version = plain_node->first_attribute( "version" );
    BOOST_REQUIRE( plain_version );
    const int version_num = atoi( plain_version->value() );
    BOOST_CHECK_MESSAGE( version_num <= 4,
      "DRF without new fields wrote version " + string(plain_version->value()) );
  }

  cout << "XML v5 round-trip passed" << endl;
}//test_xml_v5_roundtrip


/** A list of numbers with something else in it must not be read up to there: it would be another detector. */
BOOST_AUTO_TEST_CASE( test_xml_unreadable_numbers_are_refused )
{
  const DetectorPeakResponse::EffGeometryType far_field = DetectorPeakResponse::EffGeometryType::FarFieldIntrinsic;
  const float diameter = static_cast<float>( 5.0*PhysicalUnits::cm );
  const float keV = static_cast<float>( PhysicalUnits::keV );

  DetectorPeakResponse equation( "Equation", "" );
  equation.fromExpOfLogPowerSeries( { -3.0f, -0.8f, -0.1f }, { 0.0123456791f, 0.02f, 0.03f }, 0.0, diameter, keV,
                                    50.0f, 3000.0f, far_field );
  equation.setFwhmCoefficients( { 1.5f, 0.25f, 0.5f }, DetectorPeakResponse::kGadrasResolutionFcn, { 0.1f, 0.01f, 0.02f } );

  DetectorPeakResponse pairs( "Pairs", "" );
  vector<DetectorPeakResponse::EnergyEffPoint> points( 4 );
  for( size_t i = 0; i < points.size(); ++i )
  {
    points[i].energy = 100.0f*(i + 1);
    points[i].efficiency = 0.5f/(i + 1);
  }
  pairs.setEfficiencyPoints( points, diameter, 0.0, far_field );

  // Reads the detector back from XML, after replacing the text of one element
  const auto read_back = []( const DetectorPeakResponse &drf, const char *name, const char *value ) -> DetectorPeakResponse {
    rapidxml::xml_document<char> doc;
    drf.toXml( &doc, &doc );
    rapidxml::xml_node<char> *base_node = doc.first_node( "DetectorPeakResponse" );
    if( name )
    {
      rapidxml::xml_node<char> *node = base_node->first_node( name );
      BOOST_REQUIRE( node );
      node->value( value );
    }
    DetectorPeakResponse answer;
    answer.fromXml( base_node );
    return answer;
  };//read_back

  BOOST_CHECK( read_back( equation, nullptr, nullptr ) == equation );  //also the last digits of the uncertainties
  BOOST_CHECK( read_back( pairs, nullptr, nullptr ) == pairs );
  BOOST_CHECK_NO_THROW( read_back( pairs, "EnergyEfficiencies", "\n 100 0.5\n 200 0.25, 300 0.125 \n" ) );

  BOOST_CHECK_THROW( read_back( pairs, "EnergyEfficiencies", "100 0.5 200 0.25 300 0.O833 400 0.0714" ), std::exception );
  BOOST_CHECK_THROW( read_back( equation, "ExpOfLogPowerSeriesCoeffs", "-3 -0.8 x" ), std::exception );
  BOOST_CHECK_THROW( read_back( equation, "ExpOfLogPowerSeriesUncerts", "0.01 0.02 0.O3" ), std::exception );
  BOOST_CHECK_THROW( read_back( equation, "ResolutionCoefficients", "1.5 0.25 0.O5" ), std::exception );
  BOOST_CHECK_THROW( read_back( equation, "ResolutionCoefficientUncerts", "0.1 0.01 0.O2" ), std::exception );
}//test_xml_unreadable_numbers_are_refused


/** Numbers are written to XML with nine digits, which is enough to give back the same float, so what is read must be equal to
 what was written, and be the same detector, also after both get another name (which makes a new hash). */
BOOST_AUTO_TEST_CASE( test_xml_numbers_are_exact )
{
  size_t num_curves = 0, num_fwhm = 0, num_diameters = 0, num_hashes = 0;
  const size_t num_detectors = 100;
  for( size_t i = 0; i < num_detectors; ++i )
  {
    const float vary = 1.0f + 0.00123457f*i;
    DetectorPeakResponse drf( "Det", "" );
    drf.fromExpOfLogPowerSeries( { -1.6789f*vary, -0.65432f*vary, -0.098765f*vary }, { 0.0123457f*vary, 0.0234568f*vary, 0.0345679f*vary },
                                 0.0, 76.2f*vary, static_cast<float>(PhysicalUnits::MeV), 50.0f, 3000.0f,
                                 DetectorPeakResponse::EffGeometryType::FarFieldIntrinsic );
    drf.setFwhmCoefficients( { 1.54321f*vary, 0.254321f*vary, 0.512345f*vary }, DetectorPeakResponse::kGadrasResolutionFcn );

    rapidxml::xml_document<char> doc;
    drf.toXml( &doc, &doc );
    DetectorPeakResponse from_xml;
    BOOST_REQUIRE_NO_THROW( from_xml.fromXml( doc.first_node( "DetectorPeakResponse" ) ) );
    BOOST_CHECK_EQUAL( from_xml.hashValue(), drf.hashValue() );  //this is saved

    num_curves += !(*from_xml.efficiencyCurve() == *drf.efficiencyCurve());
    num_fwhm += (from_xml.resolutionFcnCoefficients() != drf.resolutionFcnCoefficients());
    num_diameters += (from_xml.detectorDiameter() != drf.detectorDiameter());

    from_xml.setName( "Renamed" );
    drf.setName( "Renamed" );
    num_hashes += (from_xml.hashValue() != drf.hashValue());
  }//for( size_t i = 0; i < num_detectors; ++i )

  BOOST_CHECK_MESSAGE( num_curves == 0, num_curves << " of " << num_detectors << " detectors have another efficiency curve after they are read" );
  BOOST_CHECK_MESSAGE( num_fwhm == 0, num_fwhm << " of " << num_detectors << " detectors have another FWHM after they are read" );
  BOOST_CHECK_MESSAGE( num_diameters == 0, num_diameters << " of " << num_detectors << " detectors have another diameter after they are read" );
  BOOST_CHECK_MESSAGE( num_hashes == 0, num_hashes << " of " << num_detectors << " detectors have another hash after they are renamed" );
}//test_xml_numbers_are_exact


/** Same, for the energy range, the setback, and the distance of an absolute efficiency, which have the precision of a double. */
BOOST_AUTO_TEST_CASE( test_xml_doubles_are_exact )
{
  using GeomType = DetectorPeakResponse::EffGeometryType;

  vector<DetectorPeakResponse> drfs;

  // The energy range is the one of the points
  vector<DetectorPeakResponse::EnergyEffPoint> points( 3 );
  points[0].energy = 59.541f;
  points[0].efficiency = 0.3f;
  points[1].energy = 661.657f;
  points[1].efficiency = 0.15f;
  points[2].energy = 1332.49f;
  points[2].efficiency = 0.08f;
  drfs.emplace_back( "Points", "" );
  drfs.back().setEfficiencyPoints( points, 76.2f, 0.0, GeomType::FarFieldIntrinsic );

  drfs.emplace_back( "Setback", "" );
  drfs.back().fromExpOfLogPowerSeries( { -1.6789f, -0.65432f, -0.098765f }, {}, 0.0, 76.2f, static_cast<float>(PhysicalUnits::MeV),
                                       50.0f, 3000.0f, GeomType::FarFieldIntrinsic );
  drfs.back().setDetectorSetback( 1.44*PhysicalUnits::cm );

  drfs.emplace_back( "Distance", "" );
  drfs.back().fromExpOfLogPowerSeries( { -1.6789f, -0.65432f, -0.098765f }, {}, 33.33*PhysicalUnits::cm, 76.2f,
                                       static_cast<float>(PhysicalUnits::MeV), 50.0f, 3000.0f, GeomType::FarFieldAbsolute );

  // As a table of detectors gives it: the distance in cm is first rounded to a float
  string line = "Row,50%,,-9.2,-0.66,-0.096,0.0009,0,0,0,0,0,0,0,33.33,3.81,0,,,,,1.44,,59.541,1332.49";
  const shared_ptr<DetectorPeakResponse> row = DetectorPeakResponse::parseSingleCsvLineRelEffDrf( line );
  BOOST_REQUIRE( row );
  BOOST_CHECK_CLOSE( row->detectorSetback(), 1.44*PhysicalUnits::cm, 1.0E-4 );
  BOOST_CHECK_CLOSE( row->upperEnergy(), 1332.49, 1.0E-4 );
  drfs.push_back( *row );

  for( DetectorPeakResponse &drf : drfs )
  {
    BOOST_TEST_CONTEXT( drf.name() )
    {
      rapidxml::xml_document<char> doc;
      drf.toXml( &doc, &doc );
      DetectorPeakResponse from_xml;
      BOOST_REQUIRE_NO_THROW( from_xml.fromXml( doc.first_node( "DetectorPeakResponse" ) ) );
      BOOST_CHECK_EQUAL( from_xml.hashValue(), drf.hashValue() );  //this is saved
      BOOST_CHECK_EQUAL( from_xml.lowerEnergy(), drf.lowerEnergy() );
      BOOST_CHECK_EQUAL( from_xml.upperEnergy(), drf.upperEnergy() );
      BOOST_CHECK_EQUAL( from_xml.detectorSetback(), drf.detectorSetback() );
      BOOST_CHECK_EQUAL( from_xml.absoluteEfficiencyDistance(), drf.absoluteEfficiencyDistance() );

      from_xml.setName( "Renamed" );
      drf.setName( "Renamed" );
      BOOST_CHECK_EQUAL( from_xml.hashValue(), drf.hashValue() );
    }//BOOST_TEST_CONTEXT
  }//for( DetectorPeakResponse &drf : drfs )
}//test_xml_doubles_are_exact


/** The energies of the points may be in MeV, but the range of the chart is always in keV. */
BOOST_AUTO_TEST_CASE( test_json_for_chart )
{
  DetectorPeakResponse drf;
  BOOST_REQUIRE_NO_THROW( drf.fromAppUrl( "VER=1&NAME=MeV&DIAM=60&EUNIT=1000&EFFT=P&EFFX=0.06*0.122*0.662*2.614&EFFY=0.4*0.5*0.15*0.05" ) );
  BOOST_CHECK_CLOSE( drf.farFieldIntrinsicEfficiency( 662.0f ), 0.15f, 1.0E-3 );
  BOOST_CHECK( drf.toJSON().find( "\"extent\":[60,2614]" ) != string::npos );

  // The terms of an equation in keV largely cancel, so all digits of its coefficients matter for the chart
  const vector<float> coefs{ -343.6330974237f, 269.1023287277f, -83.8077567526f, 12.9980559362f, -1.0068649823f, 0.0311640084f };
  drf.fromExpOfLogPowerSeries( coefs, {}, 0.0, 60.0f, static_cast<float>(PhysicalUnits::keV), 50.0f, 3000.0f,
                               DetectorPeakResponse::EffGeometryType::FarFieldIntrinsic );
  const string json = drf.toJSON(), label = "\"coefficients\":[";
  const size_t start = json.find( label ) + label.size();
  vector<float> json_coefs;
  BOOST_REQUIRE( start < json.size() );
  BOOST_CHECK( SpecUtils::split_to_floats( json.substr( start, json.find( ']', start ) - start ), json_coefs ) );
  BOOST_CHECK( json_coefs == coefs );
}//test_json_for_chart


BOOST_AUTO_TEST_CASE( test_xml_v4_backcompat )
{
  cout << "\n\nTesting back-compat reading of pre-version-5 XML..." << endl;

  // A literal version-1 era DRF XML (exp-of-log series, far-field intrinsic)
  const char *old_xml =
    "<DetectorPeakResponse version=\"1\">"
      "<Name>OldDrf</Name>"
      "<Description>old format</Description>"
      "<DetectorDiameter>5.00000000E+00</DetectorDiameter>"
      "<EfficiencySource>UserAddedRelativeEfficiencyDrf</EfficiencySource>"
      "<EfficiencyEnergyUnits>1</EfficiencyEnergyUnits>"
      "<ResolutionForm>Undefined</ResolutionForm>"
      "<EfficiencyForm>ExpOfLogPowerSeries</EfficiencyForm>"
      "<ExpOfLogPowerSeriesCoeffs>-5.0 0.5 -0.01</ExpOfLogPowerSeriesCoeffs>"
      "<Hash>123456789</Hash>"
      "<ParentHash>0</ParentHash>"
      "<Flags>0</Flags>"
      "<Geometry>FAR-FIELD</Geometry>"
    "</DetectorPeakResponse>";

  vector<char> xml_buf( old_xml, old_xml + strlen(old_xml) );
  xml_buf.push_back( '\0' );

  rapidxml::xml_document<char> doc;
  BOOST_REQUIRE_NO_THROW( doc.parse<rapidxml::parse_trim_whitespace>( xml_buf.data() ) );

  auto drf = make_shared<DetectorPeakResponse>();
  BOOST_REQUIRE_NO_THROW( drf->fromXml( doc.first_node("DetectorPeakResponse") ) );

  BOOST_CHECK( drf->isValid() );
  BOOST_CHECK_EQUAL( drf->name(), "OldDrf" );
  BOOST_CHECK( !drf->efficiencyUncert() );
  BOOST_CHECK( !drf->hasTotalEfficiency() );

  cout << "Pre-version-5 XML back-compat passed" << endl;
}//test_xml_v4_backcompat


BOOST_AUTO_TEST_CASE( test_url_roundtrip_with_uncert )
{
  cout << "\n\nTesting URL round-trip with uncertainties..." << endl;

  shared_ptr<DetectorPeakResponse> orig = make_drf_with_new_fields();

  string url;
  BOOST_REQUIRE_NO_THROW( url = orig->toAppUrl() );
  BOOST_CHECK( !url.empty() );

  auto restored = make_shared<DetectorPeakResponse>();
  BOOST_REQUIRE_NO_THROW( restored->fromAppUrl( url ) );

  // The uncertainty should have made it across (values to URL float precision)
  BOOST_REQUIRE( restored->efficiencyUncert() );
  BOOST_CHECK( restored->efficiencyUncert()->hasNodeCovariance() );

  const vector<double> test_energies_for_coef = { 80.0, 661.0, 1332.0 };

  // The coefficient covariance survives too (as its Cholesky factor - see
  //  DetectorEfficiencyUncert::toUrlParts), which for an equation curve is the uncertainty every
  //  query actually uses; a shared DRF used to come back with effectively none.
  const vector<double> &orig_coef_cov = orig->efficiencyUncert()->coefficientCovariance();
  const vector<double> rest_coef_cov
      = DetectorEfficiencyUncert::coefCovarianceInUnits( restored->efficiencyUncert()->coefficientCovariance(),
                                                         restored->efficiencyUncert()->coefficientCovarianceUnits(),
                                                         orig->efficiencyUncert()->coefficientCovarianceUnits() );
  BOOST_REQUIRE_EQUAL( rest_coef_cov.size(), orig_coef_cov.size() );
  for( size_t i = 0; i < orig_coef_cov.size(); ++i )
    BOOST_CHECK( close_enough( rest_coef_cov[i], orig_coef_cov[i], 1e-3 ) );

  // And what it is there for: the fractional efficiency uncertainty the curve propagates from it.
  {
    const vector<double> orig_curve = orig->efficiencyCurve()->fracUncertainties( test_energies_for_coef );
    const vector<double> rest_curve = restored->efficiencyCurve()->fracUncertainties( test_energies_for_coef );
    BOOST_REQUIRE_EQUAL( rest_curve.size(), orig_curve.size() );
    for( size_t i = 0; i < orig_curve.size(); ++i )
      BOOST_CHECK( close_enough( rest_curve[i], orig_curve[i], 1e-3 ) );
  }

  // Rebuilding from a Cholesky factor cannot produce an impossible matrix, whatever the rounding did.
  BOOST_CHECK( DetectorEfficiencyUncert::covarianceIsUsable( rest_coef_cov ) );

  const vector<double> test_energies = { 80.0, 661.0, 1332.0 };
  const vector<double> orig_uncerts = orig->efficiencyUncert()->fracUncertainties( test_energies );
  const vector<double> rest_uncerts = restored->efficiencyUncert()->fracUncertainties( test_energies );
  for( size_t i = 0; i < test_energies.size(); ++i )
    BOOST_CHECK( close_enough( orig_uncerts[i], rest_uncerts[i], 1e-3 ) );

  // Total efficiency curve too
  BOOST_REQUIRE( restored->hasTotalEfficiency() );
  BOOST_REQUIRE( restored->totalEfficiencyCurve()->uncertainty() );
  for( const float energy : { 100.0f, 661.0f, 2000.0f } )
    BOOST_CHECK( close_enough( restored->totalIntrinsicEfficiency(energy),
                               orig->totalIntrinsicEfficiency(energy), 1e-4 ) );

  cout << "URL round-trip with uncertainties passed" << endl;
}//test_url_roundtrip_with_uncert


/** How big is a DRF app URL, and what does the fitted equation's coefficient covariance cost in it?

 QR codes hold 2953 bytes in binary mode; `toAppUrl` budgets 2923 for the query string and drops
 payload in a fixed order when it does not fit.  Measured 2026-09-13 for the realistic detector below
 (6-term equation, 11 calibration energies, FWHM, name, description): the whole URL 921 chars, the
 node covariance `EFUE`+`EFUC` 683 of them, the six coefficients `EFFC` 41 - so about 2000 chars of
 headroom.

 The coefficient covariance (`EFCM`, the Cholesky factor at 5 significant figures) costs about 200 of
 that, i.e. roughly a third of what the node covariance already shipped, which is why it is now
 written and is the LAST uncertainty the ladder gives up: for an equation curve it is the
 authoritative one, while the node covariance is the fallback for the other representations.
 */
BOOST_AUTO_TEST_CASE( test_url_size_budget )
{
  cout << "\n\nMeasuring DRF app-URL sizes..." << endl;

  // A detector the size the Create DRF tool actually produces: a 6-term equation fitted to 11
  //  calibration energies, with the fit covariance and the measured-point node covariance.
  const size_t ncoef = 6;
  const vector<float> coeffs = { -5.2f, 0.83f, -0.21f, 0.031f, -0.0042f, 0.00019f };
  const vector<float> cal_energies = { 59.5f, 81.0f, 121.8f, 276.4f, 302.9f, 356.0f,
                                       383.8f, 661.7f, 1173.2f, 1332.5f, 1408.0f };
  vector<float> node_sigmas;
  for( size_t i = 0; i < cal_energies.size(); ++i )
    node_sigmas.push_back( 0.03f + 0.01f*float(i % 3) );

  auto drf = make_shared<DetectorPeakResponse>( "SizeTest", "url size measurement" );
  drf->fromExpOfLogPowerSeries( coeffs, {}, 0.0, 7.62*PhysicalUnits::cm, PhysicalUnits::keV,
                                50.0f, 3000.0f,
                                DetectorPeakResponse::EffGeometryType::FarFieldIntrinsic );
  shared_ptr<DetectorEfficiencyUncert> tmp
              = DetectorEfficiencyUncert::fromPointUncerts( cal_energies, node_sigmas );
  BOOST_REQUIRE( tmp );
  auto uncert = make_shared<DetectorEfficiencyUncert>( *tmp );

  // A plausible fit covariance: sigmas falling with the term order, and neighbouring coefficients
  //  strongly anti-correlated with the correlation decaying with separation - rho(i,j) =
  //  (-0.82)^|i-j|, which is what a log-power-series fit actually looks like, and (unlike an
  //  outer-product-with-a-sign-flip) is a matrix that can describe real errors.  It has to be: the
  //  setter refuses one that cannot (DetectorEfficiencyUncert::covarianceIsUsable).
  vector<double> coefcov( ncoef*ncoef, 0.0 );
  for( size_t i = 0; i < ncoef; ++i )
  {
    for( size_t j = 0; j < ncoef; ++j )
    {
      const double sigma_i = sqrt(1.0e-3) * std::pow( 0.35, double(i) );
      const double sigma_j = sqrt(1.0e-3) * std::pow( 0.35, double(j) );
      const double rho = std::pow( -0.82, fabs( double(i) - double(j) ) );
      coefcov[i*ncoef + j] = static_cast<float>( sigma_i * sigma_j * rho );
    }
  }
  uncert->setCoefficientCovariance( coefcov, PhysicalUnits::keV );
  drf->setEfficiencyUncert( uncert );
  drf->setFwhmCoefficients( { 2.1f, 0.031f, 0.0f }, DetectorPeakResponse::kGadrasResolutionFcn );

  const string url = drf->toAppUrl();
  cout << "  full DRF app URL: " << url.size() << " chars (QR binary budget 2923)" << endl;

  // Break it down by part
  size_t node_cov_chars = 0, coef_chars = 0, coef_cov_chars = 0;
  {
    vector<string> fields;
    SpecUtils::split( fields, url, "&" );
    for( const string &f : fields )
    {
      cout << "    " << std::setw(8) << f.substr( 0, f.find('=') ) << " : "
           << f.size() << " chars" << endl;
      if( SpecUtils::istarts_with( f, "EFUC=" ) || SpecUtils::istarts_with( f, "EFUE=" ) )
        node_cov_chars += f.size();
      if( SpecUtils::istarts_with( f, "EFFC=" ) )
        coef_chars = f.size();
      if( SpecUtils::istarts_with( f, "EFCM=" ) )
        coef_cov_chars = f.size();
    }
  }
  cout << "  node covariance (EFUE+EFUC) costs " << node_cov_chars << " chars" << endl;
  cout << "  the " << ncoef << " coefficients themselves cost " << coef_chars << " chars" << endl;
  cout << "  the coefficient covariance (EFCM) costs " << coef_cov_chars << " chars" << endl;

  // The coefficient covariance is encoded, and is the cheaper of the two covariances.
  BOOST_CHECK_MESSAGE( coef_cov_chars > 0, "the coefficient covariance is not in the URL" );
  BOOST_CHECK_MESSAGE( coef_cov_chars < node_cov_chars,
                       "the coefficient covariance (" << coef_cov_chars << " chars) is expected to be"
                       " cheaper than the node covariance (" << node_cov_chars << ")" );

  // "EFFU" (the legacy per-coefficient sigmas) is the covariance's diagonal, so dropping it alongside
  //  EFCM looks like free space.  It is not: `computeHash` folds that field in, and a decode could not
  //  tell "dropped because EFCM carries it" from "this DRF never stated one", so it would have to
  //  fabricate the field and the DRF would come back with a different identity than it was sent with.
  //  The rule is therefore simply that the URL says what the DRF says - which for this fixture (a
  //  covariance set directly, no legacy sigmas) means no EFFU at all.
  //  `test_url_roundtrip_preserves_identity` is what pins the identity itself.
  BOOST_REQUIRE( drf->efficiencyCurve() );
  const bool has_legacy_sigmas = !drf->efficiencyCurve()->expOfLogPowerSeriesUncerts().empty();
  BOOST_CHECK_MESSAGE( (url.find("EFFU=") != string::npos) == has_legacy_sigmas,
                       "the URL " << (has_legacy_sigmas ? "dropped" : "invented")
                       << " the legacy per-coefficient sigmas, which computeHash folds in" );

  // Headroom
  BOOST_CHECK_MESSAGE( url.size() < 2923, "DRF URL already at the QR limit: " << url.size() );
  cout << "  headroom after the current URL: " << (2923 - url.size()) << " chars" << endl;
}//test_url_size_budget


BOOST_AUTO_TEST_CASE( test_url_drop_order )
{
  cout << "\n\nTesting URL drop order when over the QR budget..." << endl;

  // Build a pairs-form DRF with many points plus a large node covariance, so
  //  the URL exceeds the QR budget and the new keys must get dropped first.
  auto drf = make_shared<DetectorPeakResponse>( "DropOrderTest", "drop order test" );

  // Enough points that the base URL is large (but still within the QR budget
  //  once the new keys are dropped) - the node covariance then pushes it over.
  vector<DetectorPeakResponse::EnergyEffPoint> points;
  for( size_t i = 0; i < 120; ++i )
  {
    DetectorPeakResponse::EnergyEffPoint p;
    p.energy = 20.0f + 24.5f*i;
    p.efficiency = 0.5f * exp( -0.0005f * p.energy ) + 0.01f;
    points.push_back( p );
  }

  drf->setEfficiencyPoints( points, 5.0*PhysicalUnits::cm, 0.0,
                           DetectorPeakResponse::EffGeometryType::FarFieldIntrinsic );
  drf->setDetectorSetback( 0.5 * PhysicalUnits::cm );

  // Large node covariance (40 nodes -> 820 upper-triangle entries)
  vector<float> uncert_energies, uncert_vals;
  for( size_t i = 0; i < 40; ++i )
  {
    uncert_energies.push_back( 30.0f + 70.0f*i );
    uncert_vals.push_back( 0.05f + 0.001f*i );
  }
  auto big_uncert = make_shared<DetectorEfficiencyUncert>(
            *DetectorEfficiencyUncert::fromPointUncerts( uncert_energies, uncert_vals ) );
  drf->setEfficiencyUncert( big_uncert );

  string url;
  BOOST_REQUIRE_NO_THROW( url = drf->toAppUrl() );

  // The URL must parse, and the covariance keys must have been dropped before
  //  any of the pre-existing keys (like SETBK).
  auto restored = make_shared<DetectorPeakResponse>();
  BOOST_REQUIRE_NO_THROW( restored->fromAppUrl( url ) );
  BOOST_CHECK( restored->isValid() );

  BOOST_CHECK_MESSAGE( url.find("EFUC=") == string::npos,
                       "Node covariance should have been dropped from oversized URL" );
  BOOST_CHECK_MESSAGE( url.find("SETBK=") != string::npos,
                       "SETBK should not be dropped before the new keys" );

  cout << "  URL length after drops: " << url.size() << " chars" << endl;
  cout << "URL drop order passed" << endl;
}//test_url_drop_order


/** When an equation DRF's URL is over budget, the node covariance goes and the coefficient covariance
 stays: for an equation curve the coefficient matrix is the uncertainty every query uses (see
 DetectorEfficiencyCurve::fracCovariance), while the node covariance is the fallback for the other
 representations - and it is three times the size.
 */
/** A DRF shared by URL or QR has to come back as the SAME detector - same content, same
 `hashValue()`.  `computeHash` folds in the legacy per-coefficient uncertainties, so anything the
 decode infers rather than reads (e.g. filling that field in from the coefficient covariance's
 diagonal because the encode dropped it as redundant) silently gives the recipient a different
 identity: a new row in their database, and a broken `parentHashValue` lineage.
 */
/** `fromEnergyEfficiencyCsv`'s `energyUnits` argument says what units to STORE the curve in.  A pair's
 energy field is the physical energy divided by those units (DetectorEfficiencyCurve::efficiency
 evaluates at energy/m_energyUnits), and `m_lowerEnergy`/`m_upperEnergy` are keV regardless - so the
 same CSV asked for in keV and in MeV has to describe the same detector.

 Every caller passes keV, which made both halves of this a no-op and hid an inverted conversion (a
 59 keV point stored as 59000 MeV) and a range taken from the unit-dependent numbers.
 */
BOOST_AUTO_TEST_CASE( test_efficiency_csv_energy_units )
{
  cout << "\n\nTesting efficiency-CSV energy units..." << endl;

  const vector<pair<float,float>> points = {
    { 59.5f, 0.31f }, { 122.0f, 0.24f }, { 356.0f, 0.13f },
    { 661.7f, 0.082f }, { 1332.5f, 0.045f }
  };

  auto make_csv = []( const vector<pair<float,float>> &pts ) -> string {
    stringstream csv;
    csv << "energy,efficiency\n";
    for( const pair<float,float> &p : pts )
      csv << p.first << "," << p.second << "\n";
    return csv.str();
  };//make_csv lambda

  const float diam = static_cast<float>( 7.62*PhysicalUnits::cm );

  auto in_kev = make_shared<DetectorPeakResponse>( "csv keV", "units test" );
  {
    stringstream csv( make_csv(points) );
    BOOST_REQUIRE_NO_THROW( in_kev->fromEnergyEfficiencyCsv( csv, diam, -1.0,
                                static_cast<float>(PhysicalUnits::keV),
                                DetectorPeakResponse::EffGeometryType::FarFieldIntrinsic ) );
  }

  auto in_mev = make_shared<DetectorPeakResponse>( "csv MeV", "units test" );
  {
    stringstream csv( make_csv(points) );
    BOOST_REQUIRE_NO_THROW( in_mev->fromEnergyEfficiencyCsv( csv, diam, -1.0,
                                static_cast<float>(PhysicalUnits::MeV),
                                DetectorPeakResponse::EffGeometryType::FarFieldIntrinsic ) );
  }

  BOOST_REQUIRE( in_kev->isValid() && in_mev->isValid() );
  BOOST_CHECK_EQUAL( in_kev->efficiencyEnergyUnits(), static_cast<float>(PhysicalUnits::keV) );
  BOOST_CHECK_EQUAL( in_mev->efficiencyEnergyUnits(), static_cast<float>(PhysicalUnits::MeV) );

  // The stored numbers differ by the units; the detector does not.
  const vector<DetectorPeakResponse::EnergyEfficiencyPair> &kev_pairs
      = in_kev->efficiencyCurve()->energyEfficiencies();
  const vector<DetectorPeakResponse::EnergyEfficiencyPair> &mev_pairs
      = in_mev->efficiencyCurve()->energyEfficiencies();
  BOOST_REQUIRE_EQUAL( kev_pairs.size(), points.size() );
  BOOST_REQUIRE_EQUAL( mev_pairs.size(), points.size() );

  for( size_t i = 0; i < points.size(); ++i )
  {
    BOOST_CHECK_CLOSE( kev_pairs[i].energy, points[i].first, 1.0E-3 );
    BOOST_CHECK_MESSAGE( fabs( mev_pairs[i].energy - 0.001*points[i].first ) < 1.0E-6,
                         "a " << points[i].first << " keV point stored in an MeV curve came out as "
                         << mev_pairs[i].energy << ", expected " << 0.001*points[i].first );
  }

  // Asked at the same PHYSICAL energy, both give the same efficiency.
  for( const pair<float,float> &p : points )
  {
    BOOST_CHECK_MESSAGE( close_enough( in_mev->farFieldIntrinsicEfficiency(p.first),
                                       in_kev->farFieldIntrinsicEfficiency(p.first), 1.0E-4 ),
                         "at " << p.first << " keV the MeV-stored curve gives "
                         << in_mev->farFieldIntrinsicEfficiency(p.first) << " and the keV-stored one "
                         << in_kev->farFieldIntrinsicEfficiency(p.first) );
  }

  // And the stated validity range is keV in both.
  BOOST_CHECK_CLOSE( in_kev->lowerEnergy(), points.front().first, 1.0E-3 );
  BOOST_CHECK_CLOSE( in_kev->upperEnergy(), points.back().first, 1.0E-3 );
  BOOST_CHECK_MESSAGE( fabs( in_mev->lowerEnergy() - points.front().first ) < 1.0E-3,
                       "an MeV-stored curve reported a lower energy of " << in_mev->lowerEnergy()
                       << " keV, expected " << points.front().first );
  BOOST_CHECK_MESSAGE( fabs( in_mev->upperEnergy() - points.back().first ) < 1.0E-3,
                       "an MeV-stored curve reported an upper energy of " << in_mev->upperEnergy()
                       << " keV, expected " << points.back().first );

  cout << "Efficiency-CSV energy units passed" << endl;
}//test_efficiency_csv_energy_units


BOOST_AUTO_TEST_CASE( test_url_roundtrip_preserves_identity )
{
  cout << "\n\nTesting URL round-trip preserves DRF identity..." << endl;

  // The interesting case is a fitted equation with a covariance but NO legacy per-coefficient
  //  uncertainties - exactly what MakeDrfCalc::assembleDrf produces when the fit reports none.
  const size_t ncoef = 4;
  const vector<float> coeffs = { -5.2f, 0.83f, -0.21f, 0.031f };

  auto drf = make_shared<DetectorPeakResponse>( "IdentityTest", "url identity" );
  drf->fromExpOfLogPowerSeries( coeffs, {}, 0.0, 7.62*PhysicalUnits::cm, PhysicalUnits::keV,
                                50.0f, 3000.0f,
                                DetectorPeakResponse::EffGeometryType::FarFieldIntrinsic );

  vector<double> coefcov( ncoef*ncoef, 0.0 );
  for( size_t i = 0; i < ncoef; ++i )
  {
    for( size_t j = 0; j < ncoef; ++j )
    {
      const double sigma_i = sqrt(1.0e-3) * std::pow( 0.35, double(i) );
      const double sigma_j = sqrt(1.0e-3) * std::pow( 0.35, double(j) );
      coefcov[i*ncoef + j] = static_cast<float>( sigma_i * sigma_j
                                                 * std::pow( -0.82, fabs(double(i) - double(j)) ) );
    }
  }
  auto uncert = make_shared<DetectorEfficiencyUncert>();
  uncert->setCoefficientCovariance( coefcov, PhysicalUnits::keV );
  drf->setEfficiencyUncert( uncert );

  BOOST_REQUIRE( drf->efficiencyCurve()->expOfLogPowerSeriesUncerts().empty() );

  string url;
  BOOST_REQUIRE_NO_THROW( url = drf->toAppUrl() );

  auto restored = make_shared<DetectorPeakResponse>();
  BOOST_REQUIRE_NO_THROW( restored->fromAppUrl( url ) );

  BOOST_CHECK_MESSAGE( restored->efficiencyCurve()->expOfLogPowerSeriesUncerts().empty(),
                       "the decode invented per-coefficient uncertainties this DRF never had" );
  BOOST_CHECK_MESSAGE( restored->hashValue() == drf->hashValue(),
                       "a URL round trip changed the DRF's identity: " << drf->hashValue()
                       << " -> " << restored->hashValue() );
  BOOST_CHECK_EQUAL( restored->efficiencyUncert()->coefficientCovariance().size(), ncoef*ncoef );

  // And a DRF that DOES carry legacy sigmas keeps them, rather than having them dropped as
  //  "redundant" with the covariance.
  {
    vector<float> legacy( ncoef, 0.0f );
    for( size_t i = 0; i < ncoef; ++i )
      legacy[i] = std::sqrt( coefcov[i*ncoef + i] );

    auto with_legacy = make_shared<DetectorPeakResponse>( "IdentityTest2", "url identity" );
    with_legacy->fromExpOfLogPowerSeries( coeffs, legacy, 0.0, 7.62*PhysicalUnits::cm,
                                PhysicalUnits::keV, 50.0f, 3000.0f,
                                DetectorPeakResponse::EffGeometryType::FarFieldIntrinsic );
    with_legacy->setEfficiencyUncert( uncert );

    string url2;
    BOOST_REQUIRE_NO_THROW( url2 = with_legacy->toAppUrl() );
    auto restored2 = make_shared<DetectorPeakResponse>();
    BOOST_REQUIRE_NO_THROW( restored2->fromAppUrl( url2 ) );

    BOOST_CHECK_EQUAL( restored2->efficiencyCurve()->expOfLogPowerSeriesUncerts().size(), ncoef );
    BOOST_CHECK_MESSAGE( restored2->hashValue() == with_legacy->hashValue(),
                         "a URL round trip changed the identity of a DRF with legacy uncertainties" );
  }

  cout << "URL round-trip identity passed" << endl;
}//test_url_roundtrip_preserves_identity


/** What an app-URL has to carry for its receiver to get the same efficiencies and peak widths. */
BOOST_AUTO_TEST_CASE( test_url_keeps_values )
{
  const DetectorPeakResponse::EffGeometryType far_field = DetectorPeakResponse::EffGeometryType::FarFieldIntrinsic;
  const float diameter = static_cast<float>( 6.0*PhysicalUnits::cm );
  const float keV = static_cast<float>( PhysicalUnits::keV );

  // The setback is part of every efficiency at a distance, so shortening the URL must not drop it.
  for( const pair<size_t,size_t> &npoint_ndesc : vector<pair<size_t,size_t>>{ {300,10}, {223,900} } )
  {
    vector<DetectorPeakResponse::EnergyEffPoint> points;
    for( size_t i = 0; i < npoint_ndesc.first; ++i )
    {
      DetectorPeakResponse::EnergyEffPoint p;
      p.energy = 40.0f + 9.13f*i;
      p.efficiency = 0.6f*std::exp( -0.0011f*p.energy ) + 0.01234f;
      points.push_back( p );
    }

    DetectorPeakResponse drf( "Dense", string( npoint_ndesc.second, 'd' ) );
    drf.setEfficiencyPoints( points, diameter, 0.0, far_field );
    drf.setDetectorSetback( 0.5*PhysicalUnits::cm );

    DetectorPeakResponse received;
    BOOST_CHECK_NO_THROW( received.fromAppUrl( drf.toAppUrl() ) );
    BOOST_CHECK_CLOSE( received.detectorSetback(), drf.detectorSetback(), 1.0E-3 );
    BOOST_CHECK_CLOSE( received.efficiency( 661.0f, 5.0*PhysicalUnits::cm ),
                       drf.efficiency( 661.0f, 5.0*PhysicalUnits::cm ), 0.1 );
  }//for( number of points, and length of description )

  // The terms of an equation in keV largely cancel, so all digits of its coefficients matter.
  {
    const vector<float> coefs{ -343.6330974237f, 269.1023287277f, -83.8077567526f, 12.9980559362f, -1.0068649823f, 0.0311640084f };
    DetectorPeakResponse drf( "keV", "equation" );
    drf.fromExpOfLogPowerSeries( coefs, {}, 0.0, diameter, keV, 50.0f, 3000.0f, far_field );
    auto total = make_shared<DetectorEfficiencyCurve>();
    total->setFromExpOfLogPowerSeries( coefs, {}, keV );
    drf.setTotalEfficiencyCurve( total );

    DetectorPeakResponse received;
    BOOST_CHECK_NO_THROW( received.fromAppUrl( drf.toAppUrl() ) );
    BOOST_CHECK( received.efficiencyExpOfLogsCoeffs() == coefs );
    BOOST_REQUIRE( received.totalEfficiencyCurve() );
    BOOST_CHECK( received.totalEfficiencyCurve()->expOfLogPowerSeriesCoeffs() == coefs );
  }

  // Make Detector Response can fit an FWHM with one term: the same width at all energies.
  {
    DetectorPeakResponse drf( "OneTerm", "constant FWHM" );
    drf.fromExpOfLogPowerSeries( { -5.0f, 0.5f }, {}, 0.0, diameter, keV, 50.0f, 3000.0f, far_field );
    drf.setFwhmCoefficients( { 4.0f }, DetectorPeakResponse::kSqrtPolynomial );
    BOOST_CHECK( drf.hasResolutionInfo() );

    DetectorPeakResponse received;
    BOOST_CHECK_NO_THROW( received.fromAppUrl( drf.toAppUrl() ) );
    BOOST_CHECK( received.isValid() && received.hasResolutionInfo() );
    BOOST_CHECK( received.resolutionFcnCoefficients() == vector<float>( 1, 4.0f ) );
  }
}//test_url_keeps_values


/** The QR "Alphanumeric" mode holds 5.5 bits per character where byte mode costs 8, and Nayuki's
 encoder (QrSegment::makeSegments) picks one mode for the *whole* text - so a single character
 outside this set pushes the entire DRF into byte mode.  `toAppUrlQr` therefore has to escape
 everything, including the lower-case in the scheme and in the detector's own name.
 */
BOOST_AUTO_TEST_CASE( test_url_qr_is_alphanumeric )
{
  cout << "\n\nTesting DRF QR URI is entirely QR-alphanumeric..." << endl;

  const string qr_alnum = "0123456789ABCDEFGHIJKLMNOPQRSTUVWXYZ $%*+-./:";
  const vector<float> coeffs = { -5.2f, 0.83f, -0.21f, 0.031f };

  // Names/descriptions chosen to exercise the characters that break either the QR charset or the
  //  query grammar: lower-case, space, '&', '=', '%', '+', '/' and non-ASCII.
  const vector<pair<string,string>> names = {
    { "Detective X", "a plain name with a space" },
    { "Det A&B=C", "separators that would otherwise split the query" },
    { "100% efficient", "a literal percent sign" },
    { "a+b/c:d", "the QR-alphanumeric punctuation that is still URL-unsafe" },
    { "D\xc3\xa9tecteur \xc3\xa0 germanium", "non-ASCII UTF-8" }
  };

  for( const pair<string,string> &nd : names )
  {
    auto drf = make_shared<DetectorPeakResponse>( nd.first, nd.second );
    drf->fromExpOfLogPowerSeries( coeffs, {}, 0.0, 7.62*PhysicalUnits::cm, PhysicalUnits::keV,
                                  50.0f, 3000.0f,
                                  DetectorPeakResponse::EffGeometryType::FarFieldIntrinsic );
    drf->setFwhmCoefficients( { 2.1f, 0.031f, 0.0f }, DetectorPeakResponse::kGadrasResolutionFcn );

    string qr;
    BOOST_REQUIRE_NO_THROW( qr = drf->toAppUrlQr() );

    BOOST_CHECK_MESSAGE( SpecUtils::istarts_with( qr, "INTERSPEC://DRF/SPECIFY%3F" ),
                         "QR URI does not start with the escaped app-URI prefix: "
                         << qr.substr(0, 40) );

    string offenders;
    for( const char c : qr )
    {
      if( qr_alnum.find(c) == string::npos )
        offenders += c;
    }

    BOOST_CHECK_MESSAGE( offenders.empty(),
                         "'" << nd.first << "' produced a QR URI with non-alphanumeric character(s) '"
                         << offenders << "' - the whole code falls back to byte mode" );
  }//for( const pair<string,string> &nd : names )
}//test_url_qr_is_alphanumeric


/** Walks the exact path a scanned QR code takes in the app: `InterSpec::handleAppUrl` url-decodes
 the whole URI once, `AppUtils::split_uri` splits it, and `DrfSelect::handle_app_url_drf` hands the
 query to `fromAppUrl`.  The escaping `toAppUrlQr` adds must be precisely the one layer that decode
 removes - one too few and the '&' separators arrive already split, one too many and every value
 keeps a stray "%25".
 */
BOOST_AUTO_TEST_CASE( test_url_qr_matches_app_dispatch_path )
{
  cout << "\n\nTesting DRF QR URI survives the app's decode path..." << endl;

  const vector<float> coeffs = { -5.2f, 0.83f, -0.21f, 0.031f };
  auto drf = make_shared<DetectorPeakResponse>( "Det A&B", "50% eff, 2 m\xc2\xb3 crystal" );
  drf->fromExpOfLogPowerSeries( coeffs, {}, 0.0, 7.62*PhysicalUnits::cm, PhysicalUnits::keV,
                                50.0f, 3000.0f,
                                DetectorPeakResponse::EffGeometryType::FarFieldIntrinsic );
  drf->setFwhmCoefficients( { 2.1f, 0.031f, 0.0f }, DetectorPeakResponse::kGadrasResolutionFcn );

  const string qr = drf->toAppUrlQr();

  // 1) What InterSpec::handleAppUrl does first.
  const string decoded = Wt::Utils::urlDecode( qr );

  // 2) The one decode must land exactly on the canonical query string.
  BOOST_CHECK_EQUAL( decoded, "INTERSPEC://DRF/SPECIFY?" + drf->toAppUrl() );

  // 3) AppUtils::split_uri matches host/path case-insensitively, so the upper-casing is safe.
  string host, path, query, frag;
  AppUtils::split_uri( decoded, host, path, query, frag );
  BOOST_CHECK( SpecUtils::iequals_ascii( host, "drf" ) );
  BOOST_CHECK( SpecUtils::iequals_ascii( path, "specify" ) );
  BOOST_REQUIRE( !query.empty() );

  // 4) ...and the query that falls out is the one fromAppUrl documents.
  auto restored = make_shared<DetectorPeakResponse>();
  BOOST_REQUIRE_NO_THROW( restored->fromAppUrl( query ) );

  BOOST_CHECK_EQUAL( restored->name(), drf->name() );
  BOOST_CHECK_EQUAL( restored->description(), drf->description() );
  BOOST_CHECK_MESSAGE( restored->hashValue() == drf->hashValue(),
                       "a QR round trip changed the DRF's identity: " << drf->hashValue()
                       << " -> " << restored->hashValue() );

  // The whole point of the exercise: the QR payload is alphanumeric, so it is 5.5 bits per
  //  character rather than 8.  Report both so a regression is visible in the log.
  cout << "  QR URI: " << qr.size() << " chars alphanumeric = " << ((qr.size()*11 + 1)/2)
       << " bits (byte mode would be " << (8*qr.size()) << ")" << endl;
}//test_url_qr_matches_app_dispatch_path


/** URLs made by shipped builds - and the examples in the FAQ - are bare "KEY=value&..." queries.
 Nothing about going QR-alphanumeric may stop those being read.
 */
BOOST_AUTO_TEST_CASE( test_url_legacy_query_still_reads )
{
  cout << "\n\nTesting a pre-existing DRF URL still imports..." << endl;

  const string legacy = "VER=1&NAME=Legacy%20Det&DESC=made%20by%20an%20older%20build"
                        "&DIAM=7.62&EFFT=E&EFFC=-5.2*0.83*-0.21&FWHMT=GAD&FWHMC=2.1*0.031*0"
                        "&LOWE=50&HIGHE=3000&ORIGIN=0";

  auto drf = make_shared<DetectorPeakResponse>();
  BOOST_REQUIRE_NO_THROW( drf->fromAppUrl( legacy ) );

  BOOST_CHECK( drf->isValid() );
  BOOST_CHECK_EQUAL( drf->name(), "Legacy Det" );
  BOOST_CHECK_EQUAL( drf->description(), "made by an older build" );
  BOOST_CHECK( drf->hasResolutionInfo() );

  // And the static helper takes it too, since that is what the batch "--drf" option uses.
  BOOST_CHECK_NO_THROW( DetectorPeakResponse::parseFromAppUrl( legacy ) );
}//test_url_legacy_query_still_reads


/** `--drf` on the command line gets whatever the user pasted, which is as likely to be the whole
 URI off a QR code as the bare query.
 */
BOOST_AUTO_TEST_CASE( test_parse_from_app_url_accepts_qr_uri )
{
  cout << "\n\nTesting parseFromAppUrl accepts a full QR URI..." << endl;

  const vector<float> coeffs = { -5.2f, 0.83f, -0.21f };
  auto drf = make_shared<DetectorPeakResponse>( "PasteMe", "from a QR code" );
  drf->fromExpOfLogPowerSeries( coeffs, {}, 0.0, 7.62*PhysicalUnits::cm, PhysicalUnits::keV,
                                50.0f, 3000.0f,
                                DetectorPeakResponse::EffGeometryType::FarFieldIntrinsic );

  // Each of the three forms a user could plausibly hand us.
  const string bare_query = drf->toAppUrl();
  const string qr_uri     = drf->toAppUrlQr();
  const string plain_uri  = "interspec://drf/specify?" + bare_query;

  for( const string &form : { bare_query, qr_uri, plain_uri } )
  {
    shared_ptr<DetectorPeakResponse> parsed;
    BOOST_REQUIRE_NO_THROW( parsed = DetectorPeakResponse::parseFromAppUrl( form ) );
    BOOST_REQUIRE( parsed );
    BOOST_CHECK_EQUAL( parsed->name(), drf->name() );
    BOOST_CHECK_MESSAGE( parsed->hashValue() == drf->hashValue(),
                         "identity lost parsing form: " << form.substr(0,32) );
  }
}//test_parse_from_app_url_accepts_qr_uri


namespace
{
  /** A coaxial HPGe: fillet, rounded bore, dead layer, two Al layers - the richest shape the
   descriptor supports, so the URL round trip has something to lose.
   */
  ceelo::GeometryDescriptor hpge_coax_geometry()
  {
    ceelo::LayerSpec can;
    can.material_index = 1;
    can.front_thickness_cm = 0.15;
    can.side_thickness_cm = 0.15;
    can.z_start_cm = 0.0;
    can.z_end_cm = 6.0;

    ceelo::GeometryDescriptor gd;
    gd.set_dimensions( ceelo::CylinderDims{ 3.0, 6.0 } );
    gd.materials = { ceelo::MaterialSpec::from( ceelo::make_HPGe() ),
                     ceelo::MaterialSpec::from( ceelo::make_Aluminum() ) };
    gd.crystal_material_index = 0;
    gd.bullet_radius_cm = 0.8;
    gd.bore = ceelo::BoreHoleConfig{ 0.5, 5.0, true };
    gd.dead_layer = ceelo::DeadLayerConfig{ 0.07, 0.07, 0.0 };
    gd.layers.push_back( can );
    return gd;
  }

  std::shared_ptr<DetectorPeakResponse> plain_hpge_drf( const string &name )
  {
    const vector<float> coeffs = { -5.2f, 0.83f, -0.21f, 0.031f };
    auto drf = make_shared<DetectorPeakResponse>( name, "url geometry test" );
    drf->fromExpOfLogPowerSeries( coeffs, {}, 0.0, 6.0*PhysicalUnits::cm, PhysicalUnits::keV,
                                  50.0f, 3000.0f,
                                  DetectorPeakResponse::EffGeometryType::FarFieldIntrinsic );
    drf->setFwhmCoefficients( { 1.0f, 0.02f, 0.0f }, DetectorPeakResponse::kGadrasResolutionFcn );
    return drf;
  }
}//namespace


BOOST_AUTO_TEST_CASE( test_base32_round_trip )
{
  cout << "\n\nTesting base32 codec..." << endl;

  // Every length modulo 5 exercises a different trailing partial group.
  for( size_t len = 0; len < 64; ++len )
  {
    vector<uint8_t> data( len );
    for( size_t i = 0; i < len; ++i )
      data[i] = static_cast<uint8_t>( (i*37 + len*11) & 0xFF );

    const string encoded = AppUtils::base32_encode( data );

    // Alphabet must be QR-alphanumeric and need no url-escaping - that is the whole reason we are
    //  not using base45 or base64url here.
    for( const char c : encoded )
      BOOST_REQUIRE_MESSAGE( ((c >= 'A') && (c <= 'Z')) || ((c >= '2') && (c <= '7')),
                             "base32 emitted '" << c << "', which is outside its alphabet" );

    const vector<uint8_t> decoded = AppUtils::base32_decode( encoded );
    BOOST_REQUIRE_EQUAL( decoded.size(), data.size() );
    BOOST_CHECK( decoded == data );
  }//for( size_t len = 0; len < 64; ++len )

  // Lower-case is accepted...
  BOOST_CHECK( AppUtils::base32_decode("mzxw6") == AppUtils::base32_decode("MZXW6") );

  // ...but junk is not.
  BOOST_CHECK_THROW( AppUtils::base32_decode("MZXW1"), std::runtime_error );   //'1' not in alphabet
  BOOST_CHECK_THROW( AppUtils::base32_decode("A"), std::runtime_error );       //impossible length
  BOOST_CHECK_THROW( AppUtils::base32_decode("ABC"), std::runtime_error );     //impossible length
}//test_base32_round_trip


/** The point of the feature: a detector that knows its shape keeps it through a QR code, so the
 receiver can re-run the Monte-Carlo characterization instead of starting from a flat disk.
 */
BOOST_AUTO_TEST_CASE( test_url_geometry_round_trip )
{
  cout << "\n\nTesting detector geometry survives the app-URL..." << endl;

  auto drf = plain_hpge_drf( "GeomDet" );
  const ceelo::GeometryDescriptor gd = hpge_coax_geometry();
  BOOST_REQUIRE( gd.problems().empty() );
  drf->setGeometry( make_shared<const ceelo::GeometryDescriptor>( gd ) );
  BOOST_REQUIRE( drf->geometry() );

  const string url = drf->toAppUrl();
  BOOST_REQUIRE_MESSAGE( url.find("DETGEOM=") != string::npos, "the geometry is not in the URL" );
  cout << "  URL with geometry: " << url.size() << " chars" << endl;

  auto restored = make_shared<DetectorPeakResponse>();
  BOOST_REQUIRE_NO_THROW( restored->fromAppUrl( url ) );

  BOOST_REQUIRE_MESSAGE( restored->geometry(), "the geometry did not survive the round trip" );
  BOOST_CHECK_EQUAL( restored->geometry()->to_xml_string(), gd.to_xml_string() );

  // Identity is preserved: computeHash folds the geometry XML in, and the URL carries the hash.
  BOOST_CHECK_MESSAGE( restored->hashValue() == drf->hashValue(),
                       "a geometry round trip changed the DRF's identity: " << drf->hashValue()
                       << " -> " << restored->hashValue() );

  // ...and the hash the receiver ends up with is one it could have computed itself.
  auto recomputed = make_shared<DetectorPeakResponse>( *restored );
  recomputed->setGeometry( make_shared<const ceelo::GeometryDescriptor>( *restored->geometry() ) );
  BOOST_CHECK_MESSAGE( recomputed->hashValue() == restored->hashValue(),
                       "the transmitted hash does not describe the DRF that was rebuilt" );

  // The whole thing still fits a QR code, alphanumerically.
  const string qr = drf->toAppUrlQr();
  const string qr_alnum = "0123456789ABCDEFGHIJKLMNOPQRSTUVWXYZ $%*+-./:";
  for( const char c : qr )
    BOOST_REQUIRE_MESSAGE( qr_alnum.find(c) != string::npos,
                           "geometry-carrying QR URI has non-alphanumeric '" << c << "'" );
  cout << "  QR URI with geometry: " << qr.size() << " chars" << endl;
}//test_url_geometry_round_trip


/** A URL with no geometry key - every URL made before this existed - must still import, and must
 leave the DRF saying it does not know its shape rather than inventing one.
 */
BOOST_AUTO_TEST_CASE( test_url_without_geometry_key_imports )
{
  cout << "\n\nTesting a URL with no geometry still imports..." << endl;

  auto drf = plain_hpge_drf( "NoGeomDet" );
  const string url = drf->toAppUrl();
  BOOST_REQUIRE( url.find("DETGEOM=") == string::npos );

  auto restored = make_shared<DetectorPeakResponse>();
  BOOST_REQUIRE_NO_THROW( restored->fromAppUrl( url ) );
  BOOST_CHECK( !restored->geometry() );
  BOOST_CHECK( restored->isValid() );

  // A DRF object being reused must not keep a geometry from a previous decode.
  restored->setGeometry( make_shared<const ceelo::GeometryDescriptor>( hpge_coax_geometry() ) );
  BOOST_REQUIRE( restored->geometry() );
  BOOST_REQUIRE_NO_THROW( restored->fromAppUrl( url ) );
  BOOST_CHECK_MESSAGE( !restored->geometry(),
                       "decoding a geometry-less URL left a stale geometry on the DRF" );
}//test_url_without_geometry_key_imports


/** A malformed geometry payload costs the shape, not the detector.  The efficiency curve is the
 part the user actually needs.
 */
BOOST_AUTO_TEST_CASE( test_url_bad_geometry_is_ignored )
{
  cout << "\n\nTesting a corrupt geometry payload does not fail the import..." << endl;

  auto drf = plain_hpge_drf( "CorruptGeom" );
  drf->setGeometry( make_shared<const ceelo::GeometryDescriptor>( hpge_coax_geometry() ) );

  string url = drf->toAppUrl();
  const string::size_type pos = url.find( "DETGEOM=" );
  BOOST_REQUIRE( pos != string::npos );

  // Corrupt the payload without changing its length, so it is still well-formed base32.
  url[pos + 10] = (url[pos + 10] == 'A') ? 'B' : 'A';
  url[pos + 11] = (url[pos + 11] == 'A') ? 'B' : 'A';

  auto restored = make_shared<DetectorPeakResponse>();
  BOOST_REQUIRE_NO_THROW( restored->fromAppUrl( url ) );
  BOOST_CHECK_MESSAGE( restored->isValid(), "a corrupt geometry cost us the whole detector" );
  BOOST_CHECK( !restored->geometry() );
}//test_url_bad_geometry_is_ignored


/** A geometry with values it can not have - no number, negative, or a material that is not there - gave wrong
 efficiencies.  A URL leaves it off, and the XML of a detector is refused, as for other damage to its geometry.
 */
BOOST_AUTO_TEST_CASE( test_impossible_geometry_is_not_used )
{
  const double nan = std::numeric_limits<double>::quiet_NaN();
  vector<ceelo::GeometryDescriptor> impossible( 6, hpge_coax_geometry() );
  impossible[0].layers[0].front_thickness_cm = nan;
  impossible[1].layers[0].side_thickness_cm = -0.15;
  impossible[2].layers[0].material_index = 7;
  impossible[3].dead_layer = ceelo::DeadLayerConfig{ -1.0, 0.07, 0.0 };
  impossible[4].dead_layer = ceelo::DeadLayerConfig{ nan, 0.07, 0.0 };
  impossible[5].crystal_material_index = 7;

  const auto read_xml = []( const DetectorPeakResponse &drf ) -> shared_ptr<DetectorPeakResponse> {
    rapidxml::xml_document<char> doc;
    drf.toXml( &doc, &doc );
    string xml;
    rapidxml::print( std::back_inserter(xml), doc, 0 );
    vector<char> buffer( begin(xml), end(xml) );
    buffer.push_back( '\0' );
    rapidxml::xml_document<char> read_doc;
    read_doc.parse<rapidxml::parse_trim_whitespace>( buffer.data() );
    auto answer = make_shared<DetectorPeakResponse>();
    answer->fromXml( read_doc.first_node() );
    return answer;
  };//read_xml

  const shared_ptr<DetectorPeakResponse> drf = plain_hpge_drf( "ImpossibleGeom" );
  for( size_t i = 0; i < impossible.size(); ++i )
  {
    drf->setGeometry( make_shared<const ceelo::GeometryDescriptor>( impossible[i] ) );

    auto from_url = make_shared<DetectorPeakResponse>();
    BOOST_REQUIRE_NO_THROW( from_url->fromAppUrl( drf->toAppUrl() ) );
    BOOST_CHECK( from_url->isValid() );
    BOOST_CHECK_MESSAGE( !from_url->geometry(), "Geometry " << i << " was used" );

    BOOST_CHECK_THROW( read_xml( *drf ), std::exception );

    // From the database, only the geometry is left off
    auto from_db = plain_hpge_drf( "ImpossibleGeom" );
    from_db->setDrfExtraFromXmlString( drf->drfExtraToXmlString() );
    BOOST_CHECK( !from_db->geometry() );
  }//for( size_t i = 0; i < impossible.size(); ++i )

  // A shape that can not be modeled, but that a file InterSpec imported may have given, is kept, so it can be corrected
  ceelo::GeometryDescriptor wide_bore = hpge_coax_geometry();
  wide_bore.bore->radius = 3.5;
  BOOST_CHECK( !wide_bore.problems().empty() );
  drf->setGeometry( make_shared<const ceelo::GeometryDescriptor>( wide_bore ) );
  BOOST_CHECK( read_xml( *drf )->geometry() );
}//test_impossible_geometry_is_not_used




/** A `<CeeLoGeometry>` element is version-7 content, so a DRF that carries one must not declare an
 older format version - a reader that gates v7 features on the declared version would drop exactly
 the geometry this serialization exists to preserve.
 */
BOOST_AUTO_TEST_CASE( test_xml_version_covers_geometry_beside_response )
{
  cout << "\n\nTesting XML version when a geometry sits beside a response..." << endl;

  auto drf = make_shared<DetectorPeakResponse>( "VersionTest", "version test" );
  drf->fromExpOfLogPowerSeries( { -5.0f, 0.5f, -0.01f }, {}, 0.0, 7.62*PhysicalUnits::cm,
                                PhysicalUnits::keV, 50.0f, 3000.0f,
                                DetectorPeakResponse::EffGeometryType::FarFieldIntrinsic );

  ceelo::GeometryDescriptor gd;
  gd.shape = ceelo::DetectorShape::Cylinder;
  gd.dimensions_cm = { 3.81, 7.62 };
  gd.materials = { ceelo::MaterialSpec::from( ceelo::make_NaI() ) };
  gd.crystal_material_index = 0;
  gd.reference_point = ceelo::ReferencePoint::EndcapFront;
  drf->setGeometry( make_shared<const ceelo::GeometryDescriptor>( gd ) );

  BOOST_REQUIRE( CeeLoUtils::attachCurveTransferResponse( *drf ) );
  BOOST_REQUIRE( drf->ceeloResponse() );

  rapidxml::xml_document<char> doc;
  BOOST_REQUIRE_NO_THROW( drf->toXml( &doc, &doc ) );

  const rapidxml::xml_node<char> *node = doc.first_node( "DetectorPeakResponse" );
  BOOST_REQUIRE( node );
  const rapidxml::xml_attribute<char> *ver = node->first_attribute( "version" );
  BOOST_REQUIRE( ver );
  const int version = atoi( ver->value() );

  const bool has_geom_node = !!node->first_node( "CeeLoGeometry" );
  BOOST_CHECK_MESSAGE( has_geom_node, "the geometry was not written beside the response" );
  BOOST_CHECK_MESSAGE( version >= 7, "a document containing <CeeLoGeometry> declared version "
                       << version );

  // And it reads back, with the geometry surviving a detach.
  DetectorPeakResponse restored;
  BOOST_REQUIRE_NO_THROW( restored.fromXml( node ) );
  restored.setCeeloResponse( nullptr );
  BOOST_CHECK_MESSAGE( restored.geometry(), "the geometry did not survive the round trip + detach" );

  cout << "XML version/geometry check passed" << endl;
}//test_xml_version_covers_geometry_beside_response


BOOST_AUTO_TEST_CASE( test_url_keeps_coef_covariance_over_node )
{
  cout << "\n\nTesting that an oversized URL keeps the coefficient covariance..." << endl;

  const size_t ncoef = 5;
  const vector<float> coeffs = { -5.2f, 0.83f, -0.21f, 0.031f, -0.0042f };

  auto drf = make_shared<DetectorPeakResponse>( "CoefCovKept",
                        string(1500,'d') );  //a long description, so the URL starts out oversized
  drf->fromExpOfLogPowerSeries( coeffs, {}, 0.0, 7.62*PhysicalUnits::cm, PhysicalUnits::keV,
                                50.0f, 3000.0f,
                                DetectorPeakResponse::EffGeometryType::FarFieldIntrinsic );

  // 40 nodes -> 820 upper-triangle entries, which alone is most of the QR budget.
  vector<float> node_energies, node_sigmas;
  for( size_t i = 0; i < 40; ++i )
  {
    node_energies.push_back( 30.0f + 70.0f*i );
    node_sigmas.push_back( 0.05f + 0.001f*i );
  }
  auto uncert = make_shared<DetectorEfficiencyUncert>(
            *DetectorEfficiencyUncert::fromPointUncerts( node_energies, node_sigmas ) );

  vector<double> coefcov( ncoef*ncoef, 0.0 );
  for( size_t i = 0; i < ncoef; ++i )
  {
    for( size_t j = 0; j < ncoef; ++j )
    {
      const double sigma_i = sqrt(1.0e-3) * std::pow( 0.35, double(i) );
      const double sigma_j = sqrt(1.0e-3) * std::pow( 0.35, double(j) );
      const double rho = std::pow( -0.82, fabs( double(i) - double(j) ) );
      coefcov[i*ncoef + j] = static_cast<float>( sigma_i * sigma_j * rho );
    }
  }
  uncert->setCoefficientCovariance( coefcov, PhysicalUnits::keV );
  drf->setEfficiencyUncert( uncert );

  string url;
  BOOST_REQUIRE_NO_THROW( url = drf->toAppUrl() );
  BOOST_CHECK( url.size() < 2923 );

  BOOST_CHECK_MESSAGE( url.find("EFUC=") == string::npos,
                       "the node covariance should have been dropped first" );
  BOOST_CHECK_MESSAGE( url.find("EFCM=") != string::npos,
                       "the coefficient covariance should outlive the node covariance" );

  auto restored = make_shared<DetectorPeakResponse>();
  BOOST_REQUIRE_NO_THROW( restored->fromAppUrl( url ) );
  BOOST_REQUIRE( restored->efficiencyUncert() );
  BOOST_CHECK_EQUAL( restored->efficiencyUncert()->coefficientCovariance().size(), ncoef*ncoef );

  // The DRF still reports an efficiency uncertainty - which is the whole point.
  const vector<double> uncerts = restored->efficiencyCurve()->fracUncertainties( { 661.7 } );
  BOOST_REQUIRE_EQUAL( uncerts.size(), 1 );
  BOOST_CHECK( uncerts[0] > 0.0 );

  cout << "  URL " << url.size() << " chars, coefficient covariance kept" << endl;
}//test_url_keeps_coef_covariance_over_node


BOOST_AUTO_TEST_CASE( test_hash_stability_with_uncert )
{
  cout << "\n\nTesting hash stability with new optional fields..." << endl;

  const double det_diameter = 5.0 * PhysicalUnits::cm;
  const vector<float> coeffs = { -5.0f, 0.5f, -0.01f };

  auto drf = make_shared<DetectorPeakResponse>( "HashTest", "hash test" );
  drf->fromExpOfLogPowerSeries( coeffs, {}, 0.0, det_diameter, PhysicalUnits::keV,
                               50.0f, 3000.0f,
                               DetectorPeakResponse::EffGeometryType::FarFieldIntrinsic );

  const uint64_t hash_plain = drf->hashValue();

  // Adding the uncertainty changes the hash; removing it restores it.
  auto uncert = make_shared<DetectorEfficiencyUncert>(
        *DetectorEfficiencyUncert::fromPointUncerts( {60.0f, 661.0f}, {0.05f, 0.04f} ) );
  drf->setEfficiencyUncert( uncert );
  const uint64_t hash_uncert = drf->hashValue();
  BOOST_CHECK_NE( hash_plain, hash_uncert );

  drf->setEfficiencyUncert( nullptr );
  BOOST_CHECK_EQUAL( drf->hashValue(), hash_plain );

  // Setting an empty uncertainty is the same as no uncertainty.
  drf->setEfficiencyUncert( make_shared<DetectorEfficiencyUncert>() );
  BOOST_CHECK_EQUAL( drf->hashValue(), hash_plain );
  BOOST_CHECK( !drf->efficiencyUncert() );

  cout << "Hash stability with new fields passed" << endl;
}//test_hash_stability_with_uncert


BOOST_AUTO_TEST_CASE( test_angle_outx_precision_covariance )
{
  cout << "\n\nTesting ANGLE .outx efficiencyPrecision -> covariance..." << endl;

  BOOST_REQUIRE_MESSAGE( !g_test_data_dir.empty(), "Test data directory not set (use --testfiledir=...)" );

  const string outx_path = SpecUtils::append_path( g_test_data_dir,
                                          "det_eff/Angle-example-efficiency.outx" );
  BOOST_REQUIRE_MESSAGE( SpecUtils::is_file(outx_path), "Missing " + outx_path );

  ifstream input( outx_path.c_str(), ios::in | ios::binary );
  BOOST_REQUIRE( input.is_open() );

  shared_ptr<DetectorPeakResponse> drf;
  BOOST_REQUIRE_NO_THROW( drf = DetectorPeakResponse::parseAngleOutxFile( input ) );
  BOOST_REQUIRE( drf && drf->isValid() );

  shared_ptr<const DetectorEfficiencyUncert> uncert = drf->efficiencyUncert();
  BOOST_REQUIRE_MESSAGE( uncert, "ANGLE .outx with precision attributes should give uncertainty" );
  BOOST_REQUIRE( uncert->hasNodeCovariance() );

  // First result in the example file: energy=30, efficiencyPrecision=1.41419957134595.
  //
  //  That attribute is the precision ANGLE ACHIEVED at this energy, in PERCENT -
  //  the same unit as the requested <precision>, which this file sets to 1.  All
  //  75 of its results come back between 1.028 and 1.414, i.e. a hair worse than
  //  the 1% asked for; reading them as a multiplicative factor instead would
  //  claim a 1%-precision calculation achieved 2.8% to 41%.
  //  -> fractional uncert ~0.01414, variance ~2.0e-4
  const vector<float> &node_energies = uncert->covarianceEnergies();
  const vector<float> &cov = uncert->covarianceMatrix();
  const size_t n = node_energies.size();
  BOOST_REQUIRE_GT( n, 4u );

  BOOST_CHECK( close_enough( node_energies[0], 30.0, 1e-4 ) );
  const double expected_frac = 1.41419957134595 / 100.0;

  // Guard the reading itself: the old factor-minus-one interpretation would put
  //  this at ~0.414, so anything above a few percent means it has come back.
  BOOST_CHECK_MESSAGE( expected_frac < 0.05,
                       "efficiencyPrecision should be read as a percent" );
  BOOST_CHECK_MESSAGE( close_enough( cov[0], expected_frac*expected_frac, 1e-3 ),
    "Variance at 30 keV: got " + to_string(cov[0]) + ", expected "
    + to_string(expected_frac*expected_frac) );

  // Off-diagonal between first two nodes follows the default-corr-length kernel
  {
    const double corr_len = DetectorEfficiencyUncert::sm_defaultLogEnergyCorrLength;
    BOOST_CHECK( close_enough( uncert->correlationLength(), corr_len, 1e-6 ) );

    const double u0 = sqrt( double(cov[0]) );
    const double u1 = sqrt( double(cov[1*n + 1]) );
    const double dlne = log(double(node_energies[0])) - log(double(node_energies[1]));
    const double rho = exp( -0.5 * pow(dlne/corr_len, 2.0) );
    BOOST_CHECK( close_enough( cov[1], rho*u0*u1, 1e-3 ) );
  }

  cout << "ANGLE .outx precision covariance passed (" << n << " nodes)" << endl;
}//test_angle_outx_precision_covariance


BOOST_AUTO_TEST_CASE( test_eff_csv_uncert_column )
{
  cout << "\n\nTesting efficiency CSV with uncertainty column..." << endl;

  // Synthetic Run_effoutput-style CSV with an "Eff. Unc" column
  const char *csv =
    "Energy[keV],Emitted,Peak,Eff,Eff. Unc\n"
    "59.5,100000,500,0.005,0.0005\n"
    "122.0,100000,2000,0.02,0.001\n"
    "661.7,100000,1500,0.015,0.0006\n"
    "1332.5,100000,800,0.008,0.0004\n";

  stringstream input( csv );
  DetectorPeakResponse::EffCsvParseResult result;
  BOOST_REQUIRE_NO_THROW( result = DetectorPeakResponse::parseEfficiencyCsvFile( input ) );
  BOOST_REQUIRE( result.drf && result.drf->isValid() );
  BOOST_CHECK( !result.is_gadras_format );

  shared_ptr<const DetectorEfficiencyUncert> uncert = result.drf->efficiencyUncert();
  BOOST_REQUIRE_MESSAGE( uncert, "CSV with uncertainty column should give an uncertainty" );
  BOOST_REQUIRE( uncert->hasNodeCovariance() );
  BOOST_REQUIRE_EQUAL( uncert->covarianceEnergies().size(), 4u );

  // Fractional uncertainty at 59.5 keV: 0.0005/0.005 = 0.1
  const vector<double> fracs = uncert->fracUncertainties( { 59.5 } );
  BOOST_CHECK_MESSAGE( close_enough( fracs[0], 0.1, 1e-3 ),
    "Fractional uncert at 59.5 keV: got " + to_string(fracs[0]) + ", expected 0.1" );

  // A 2-column CSV must not gain an uncertainty
  const char *plain_csv =
    "Energy[keV],Eff\n"
    "59.5,0.005\n"
    "122.0,0.02\n"
    "661.7,0.015\n";

  stringstream plain_input( plain_csv );
  DetectorPeakResponse::EffCsvParseResult plain_result;
  BOOST_REQUIRE_NO_THROW( plain_result = DetectorPeakResponse::parseEfficiencyCsvFile( plain_input ) );
  BOOST_REQUIRE( plain_result.drf && plain_result.drf->isValid() );
  BOOST_CHECK( !plain_result.drf->efficiencyUncert() );

  cout << "Efficiency CSV uncertainty column passed" << endl;
}//test_eff_csv_uncert_column


BOOST_AUTO_TEST_CASE( test_eff_csv_duplicate_energies )
{
  cout << "\n\nTesting efficiency CSV with duplicated energies..." << endl;

  // Real-world files sometimes repeat their first data row.  The sort direction must not be
  //  taken from that (equal) pair, and the duplicate must be dropped before the curve is
  //  built, else the Akima interpolator divides by a zero-width interval and gives NaN.
  const char *csv =
    "Energy (keV),Efficiency\n"
    "53.268,1.24E-03\n"
    "53.268,1.24E-03\n"
    "58.268,1.84E-03\n"
    "63.268,2.49E-03\n"
    "68.268,3.15E-03\n"
    "73.268,3.78E-03\n"
    "78.268,4.37E-03\n"
    "83.268,4.88E-03\n"
    "88.268,5.01E-03\n";

  stringstream input( csv );
  DetectorPeakResponse::EffCsvParseResult result;
  BOOST_REQUIRE_NO_THROW( result = DetectorPeakResponse::parseEfficiencyCsvFile( input ) );
  BOOST_REQUIRE( result.drf && result.drf->isValid() );

  // Nine data rows, one of which is a duplicate energy
  BOOST_CHECK_EQUAL( result.drf->getEnergyEfficiencyPair().size(), 8u );
  BOOST_CHECK( close_enough( result.drf->lowerEnergy(), 53.268, 1.0e-4 ) );
  BOOST_CHECK( close_enough( result.drf->upperEnergy(), 88.268, 1.0e-4 ) );

  // The duplicate used to make calcA(...) compute 0/0, giving NaN over [58.268, 63.268)
  for( const float energy : { 54.0f, 56.0f, 58.268f, 60.0f, 62.0f, 63.268f, 70.0f, 85.0f } )
  {
    const float eff = result.drf->farFieldIntrinsicEfficiency( energy );
    BOOST_CHECK_MESSAGE( std::isfinite(eff),
      "Efficiency at " + to_string(energy) + " keV is not finite: " + to_string(eff) );
    BOOST_CHECK_MESSAGE( (eff > 1.0e-4f) && (eff < 1.0e-2f),
      "Efficiency at " + to_string(energy) + " keV out of expected range: " + to_string(eff) );
  }//for( each test energy )

  // Same file in decreasing energy order, again with the first row duplicated: the direction
  //  scan must look past the equal pair, and the result must come out ascending.
  const char *decreasing_csv =
    "Energy (keV),Efficiency\n"
    "88.268,5.01E-03\n"
    "88.268,5.01E-03\n"
    "83.268,4.88E-03\n"
    "78.268,4.37E-03\n"
    "73.268,3.78E-03\n"
    "68.268,3.15E-03\n"
    "63.268,2.49E-03\n"
    "58.268,1.84E-03\n"
    "53.268,1.24E-03\n";

  stringstream dec_input( decreasing_csv );
  DetectorPeakResponse::EffCsvParseResult dec_result;
  BOOST_REQUIRE_NO_THROW( dec_result = DetectorPeakResponse::parseEfficiencyCsvFile( dec_input ) );
  BOOST_REQUIRE( dec_result.drf && dec_result.drf->isValid() );

  BOOST_CHECK_EQUAL( dec_result.drf->getEnergyEfficiencyPair().size(), 8u );
  BOOST_CHECK( close_enough( dec_result.drf->lowerEnergy(), 53.268, 1.0e-4 ) );
  BOOST_CHECK( close_enough( dec_result.drf->upperEnergy(), 88.268, 1.0e-4 ) );

  // Both orderings describe the same curve, so they must evaluate the same
  for( const float energy : { 54.0f, 60.0f, 70.0f, 85.0f } )
  {
    const float inc_eff = result.drf->farFieldIntrinsicEfficiency( energy );
    const float dec_eff = dec_result.drf->farFieldIntrinsicEfficiency( energy );
    BOOST_CHECK_MESSAGE( close_enough( inc_eff, dec_eff, 1.0e-4 ),
      "Ascending vs descending CSV disagree at " + to_string(energy) + " keV: "
      + to_string(inc_eff) + " vs " + to_string(dec_eff) );
  }//for( each test energy )

  // A file whose energies are all the same has no curve in it at all
  const char *same_csv =
    "Energy (keV),Efficiency\n"
    "100.0,1.0E-03\n"
    "100.0,1.0E-03\n"
    "100.0,1.0E-03\n";

  stringstream same_input( same_csv );
  BOOST_CHECK_THROW( DetectorPeakResponse::parseEfficiencyCsvFile( same_input ), std::exception );

  cout << "Efficiency CSV duplicate-energy handling passed" << endl;
}//test_eff_csv_duplicate_energies


BOOST_AUTO_TEST_CASE( test_drfextra_blob_roundtrip )
{
  cout << "\n\nTesting DrfExtra database-blob round-trip..." << endl;

  shared_ptr<DetectorPeakResponse> orig = make_drf_with_new_fields();

  const string blob = orig->drfExtraToXmlString();
  BOOST_CHECK( !blob.empty() );
  BOOST_CHECK( blob.find("<DrfExtra>") != string::npos );

  auto restored = make_shared<DetectorPeakResponse>( *orig );
  restored->setDrfExtraFromXmlString( "" );  //clears
  BOOST_CHECK( !restored->efficiencyUncert() );
  BOOST_CHECK( !restored->hasTotalEfficiency() );

  restored->setDrfExtraFromXmlString( blob );
  BOOST_REQUIRE( restored->efficiencyUncert() );
  BOOST_CHECK_NO_THROW( DetectorEfficiencyUncert::equalEnough( *restored->efficiencyUncert(),
                                                          *orig->efficiencyUncert() ) );
  BOOST_REQUIRE( restored->hasTotalEfficiency() );
  BOOST_CHECK_NO_THROW( DetectorEfficiencyCurve::equalEnough( *restored->totalEfficiencyCurve(),
                                                         *orig->totalEfficiencyCurve() ) );

  // A DRF without the new fields produces an empty blob
  auto plain = make_shared<DetectorPeakResponse>( "Plain", "plain" );
  plain->fromExpOfLogPowerSeries( { -5.0f, 0.5f }, {}, 0.0, 5.0*PhysicalUnits::cm,
                                 PhysicalUnits::keV, 50.0f, 3000.0f,
                                 DetectorPeakResponse::EffGeometryType::FarFieldIntrinsic );
  BOOST_CHECK( plain->drfExtraToXmlString().empty() );

  // Garbage must not throw, just clear
  BOOST_CHECK_NO_THROW( restored->setDrfExtraFromXmlString( "<not really &xml" ) );
  BOOST_CHECK( !restored->efficiencyUncert() );
  BOOST_CHECK( !restored->hasTotalEfficiency() );

  cout << "DrfExtra blob round-trip passed" << endl;
}//test_drfextra_blob_roundtrip


BOOST_AUTO_TEST_CASE( test_set_efficiency_points_uncerts )
{
  cout << "\n\nTesting setEfficiencyPoints with per-point uncertainties..." << endl;

  vector<DetectorPeakResponse::EnergyEffPoint> points = {
    { 100.0f, 0.05f, 0.005f },
    { 500.0f, 0.15f, 0.012f },
    { 1000.0f, 0.12f, 0.011f },
    { 2000.0f, 0.08f, {} }       //no uncertainty for this point
  };

  auto drf = make_shared<DetectorPeakResponse>( "PointUncertTest", "point uncert test" );
  drf->setEfficiencyPoints( points, 5.0*PhysicalUnits::cm, 0.0,
                           DetectorPeakResponse::EffGeometryType::FarFieldIntrinsic );

  shared_ptr<const DetectorEfficiencyUncert> uncert = drf->efficiencyUncert();
  BOOST_REQUIRE( uncert );
  BOOST_REQUIRE( uncert->hasNodeCovariance() );
  BOOST_CHECK_EQUAL( uncert->covarianceEnergies().size(), 3u );  //only points with uncerts

  // Fractional uncertainty at 100 keV: 0.005/0.05 = 0.1
  const vector<double> fracs = uncert->fracUncertainties( { 100.0 } );
  BOOST_CHECK( close_enough( fracs[0], 0.1, 1e-4 ) );

  // Without uncertainties: no uncert object (and same hash as before the
  //  uncertainty support was added)
  vector<DetectorPeakResponse::EnergyEffPoint> plain_points = {
    { 100.0f, 0.05f, {} }, { 500.0f, 0.15f, {} }, { 1000.0f, 0.12f, {} }
  };
  auto plain = make_shared<DetectorPeakResponse>( "PlainPoints", "plain points" );
  plain->setEfficiencyPoints( plain_points, 5.0*PhysicalUnits::cm, 0.0,
                             DetectorPeakResponse::EffGeometryType::FarFieldIntrinsic );
  BOOST_CHECK( !plain->efficiencyUncert() );

  cout << "setEfficiencyPoints per-point uncertainties passed" << endl;
}//test_set_efficiency_points_uncerts


BOOST_AUTO_TEST_CASE( test_uncert_component_split )
{
  cout << "\n\nTesting DetectorEfficiencyUncert component-split provenance..." << endl;

  const vector<float> energies = { 50.0f, 200.0f, 1000.0f };
  const vector<float> baseline = { 0.15f, 0.10f, 0.08f };
  const vector<float> convergence = { 0.02f, 0.03f, 0.01f };

  // fromCorrelatedPlusDiagonal retains both components.
  {
    shared_ptr<DetectorEfficiencyUncert> u
      = DetectorEfficiencyUncert::fromCorrelatedPlusDiagonal( energies, baseline, convergence, 0.35 );
    BOOST_REQUIRE( u );
    BOOST_CHECK( u->hasComponentSplit() );
    BOOST_REQUIRE_EQUAL( u->correlatedComponent().size(), 3u );
    BOOST_REQUIRE_EQUAL( u->uncorrelatedComponent().size(), 3u );
    for( size_t i = 0; i < 3; ++i )
    {
      BOOST_CHECK( close_enough( u->correlatedComponent()[i], baseline[i], 1.0e-5 ) );
      BOOST_CHECK( close_enough( u->uncorrelatedComponent()[i], convergence[i], 1.0e-5 ) );
    }
  }

  // The split must follow the SORTED nodes, not the argument order.
  {
    const vector<float> unsorted_e = { 1000.0f, 50.0f, 200.0f };
    const vector<float> unsorted_b = { 0.08f, 0.15f, 0.10f };
    const vector<float> unsorted_c = { 0.01f, 0.02f, 0.03f };
    shared_ptr<DetectorEfficiencyUncert> u
      = DetectorEfficiencyUncert::fromCorrelatedPlusDiagonal( unsorted_e, unsorted_b, unsorted_c, 0.35 );
    BOOST_REQUIRE( u );
    BOOST_REQUIRE_EQUAL( u->covarianceEnergies().size(), 3u );
    for( size_t i = 0; i < 3; ++i )
    {
      BOOST_CHECK( close_enough( u->covarianceEnergies()[i], energies[i], 1.0e-5 ) );
      BOOST_CHECK_MESSAGE( close_enough( u->correlatedComponent()[i], baseline[i], 1.0e-5 ),
        "Split is not index-aligned with the sorted node energies" );
      BOOST_CHECK( close_enough( u->uncorrelatedComponent()[i], convergence[i], 1.0e-5 ) );
    }
  }

  // An empty uncorrelated vector still counts as having a split.
  {
    shared_ptr<DetectorEfficiencyUncert> u
      = DetectorEfficiencyUncert::fromCorrelatedPlusDiagonal( energies, baseline, {}, 0.35 );
    BOOST_REQUIRE( u );
    BOOST_CHECK( u->hasComponentSplit() );
    BOOST_CHECK_EQUAL( u->correlatedComponent().size(), 3u );
    BOOST_CHECK( u->uncorrelatedComponent().empty() );
  }

  // fromPointUncerts is a purely correlated model, so it has a correlated component and no other.
  {
    shared_ptr<DetectorEfficiencyUncert> u
      = DetectorEfficiencyUncert::fromPointUncerts( energies, baseline, 0.5 );
    BOOST_REQUIRE( u );
    BOOST_CHECK( u->hasComponentSplit() );
    BOOST_CHECK_EQUAL( u->correlatedComponent().size(), 3u );
    BOOST_CHECK( u->uncorrelatedComponent().empty() );
  }

  // Setting a covariance directly clears the split - it has no such provenance.
  {
    shared_ptr<DetectorEfficiencyUncert> u
      = DetectorEfficiencyUncert::fromCorrelatedPlusDiagonal( energies, baseline, convergence, 0.35 );
    BOOST_REQUIRE( u );
    const vector<float> cov = u->covarianceMatrix();
    u->setNodeCovariance( u->covarianceEnergies(), cov );
    BOOST_CHECK( !u->hasComponentSplit() );
  }

  // Mismatched sizes are rejected.
  {
    auto u = make_shared<DetectorEfficiencyUncert>();
    u->setNodeCovariance( energies, vector<float>( 9, 0.01f ) );
    BOOST_CHECK_THROW( u->setComponentSplit( { 0.1f, 0.2f }, {} ), std::exception );
    BOOST_CHECK_THROW( u->setComponentSplit( { 0.1f, 0.2f, -0.3f }, {} ), std::exception );
  }

  cout << "Component-split provenance passed" << endl;
}//test_uncert_component_split


BOOST_AUTO_TEST_CASE( test_uncert_component_split_roundtrip )
{
  cout << "\n\nTesting component-split serialization round-trips..." << endl;

  BOOST_REQUIRE_MESSAGE( !g_test_data_dir.empty(), "Test data directory not set (use --testfiledir=...)" );

  const string ecc_file = SpecUtils::append_path( g_test_data_dir, "det_eff/Detective-X_in-situ.ecc" );
  BOOST_REQUIRE_MESSAGE( SpecUtils::is_file(ecc_file), "ECC file not found: " + ecc_file );

  ifstream input( ecc_file.c_str() );
  DetectorPeakResponse::EccParseResult ecc;
  BOOST_REQUIRE_NO_THROW( ecc = DetectorPeakResponse::parseEccFile(input) );
  BOOST_REQUIRE( ecc.drf );

  // The .ecc DRF carries the split the Anchor tab shows: %err correlated, %cnvrg uncorrelated.
  const shared_ptr<const DetectorEfficiencyUncert> orig = ecc.drf->efficiencyUncert();
  BOOST_REQUIRE( orig );
  BOOST_REQUIRE( orig->hasComponentSplit() );
  BOOST_REQUIRE_EQUAL( orig->correlatedComponent().size(), ecc.baselineFrac.size() );
  BOOST_CHECK_MESSAGE( close_enough( orig->correlatedComponent().front(), 0.15f, 1.0e-4 ),
    "45 keV correlated component should be the 15% baseline, got "
    + to_string(orig->correlatedComponent().front()) );
  for( size_t i = 0; i < ecc.baselineFrac.size(); ++i )
  {
    BOOST_CHECK( close_enough( orig->correlatedComponent()[i], ecc.baselineFrac[i], 1.0e-4 ) );
    BOOST_CHECK( close_enough( orig->uncorrelatedComponent()[i], ecc.convergenceFrac[i], 1.0e-4 ) );
  }

  // --- XML: the split survives, and the version is NOT bumped -----------------
  {
    rapidxml::xml_document<char> doc;
    rapidxml::xml_node<char> *parent = doc.allocate_node( rapidxml::node_element, "Parent" );
    doc.append_node( parent );
    ecc.drf->toXml( parent, &doc );

    const rapidxml::xml_node<char> *drf_node = parent->first_node( "DetectorPeakResponse" );
    BOOST_REQUIRE( drf_node );
    const rapidxml::xml_attribute<char> *version_attr = drf_node->first_attribute( "version" );
    BOOST_REQUIRE( version_attr );
    BOOST_CHECK_MESSAGE( string(version_attr->value()) == "5",
      "Adding the split must not bump the serialization version; got "
      + string(version_attr->value()) );

    auto restored = make_shared<DetectorPeakResponse>();
    BOOST_REQUIRE_NO_THROW( restored->fromXml( drf_node ) );
    BOOST_REQUIRE( restored->efficiencyUncert() );
    BOOST_CHECK( restored->efficiencyUncert()->hasComponentSplit() );
    BOOST_CHECK_NO_THROW( DetectorEfficiencyUncert::equalEnough( *restored->efficiencyUncert(),
                                                                 *orig ) );
  }

  // --- DrfExtra blob (the database path): the split survives ------------------
  {
    const string blob = ecc.drf->drfExtraToXmlString();
    BOOST_REQUIRE( !blob.empty() );

    auto restored = make_shared<DetectorPeakResponse>( *ecc.drf );
    restored->setEfficiencyUncert( nullptr );
    BOOST_REQUIRE( !restored->efficiencyUncert() );
    BOOST_REQUIRE_NO_THROW( restored->setDrfExtraFromXmlString( blob ) );
    BOOST_REQUIRE( restored->efficiencyUncert() );
    BOOST_CHECK( restored->efficiencyUncert()->hasComponentSplit() );
    BOOST_CHECK_NO_THROW( DetectorEfficiencyUncert::equalEnough( *restored->efficiencyUncert(),
                                                                 *orig ) );
  }

  // --- Old XML with no <CorrFrac>: parses fine, simply has no split -----------
  {
    const char * const xml =
      "<EfficiencyUncert>"
      "<CovEnergies>100 500 1000</CovEnergies>"
      "<CovMatrix>0.01 0.005 0.002 0.005 0.01 0.004 0.002 0.004 0.01</CovMatrix>"
      "</EfficiencyUncert>";
    vector<char> buffer( xml, xml + strlen(xml) + 1 );
    rapidxml::xml_document<char> doc;
    BOOST_REQUIRE_NO_THROW( doc.parse<0>( &buffer[0] ) );

    DetectorEfficiencyUncert u;
    BOOST_REQUIRE_NO_THROW( u.fromXml( doc.first_node("EfficiencyUncert"), PhysicalUnits::keV ) );
    BOOST_CHECK( u.hasNodeCovariance() );
    BOOST_CHECK( !u.hasComponentSplit() );
  }

  // --- A wrong-length <CorrFrac> is an error, not silently ignored ------------
  {
    const char * const xml =
      "<EfficiencyUncert>"
      "<CovEnergies>100 500 1000</CovEnergies>"
      "<CovMatrix>0.01 0.005 0.002 0.005 0.01 0.004 0.002 0.004 0.01</CovMatrix>"
      "<CorrFrac>0.1 0.1</CorrFrac>"
      "</EfficiencyUncert>";
    vector<char> buffer( xml, xml + strlen(xml) + 1 );
    rapidxml::xml_document<char> doc;
    BOOST_REQUIRE_NO_THROW( doc.parse<0>( &buffer[0] ) );

    DetectorEfficiencyUncert u;
    BOOST_CHECK_THROW( u.fromXml( doc.first_node("EfficiencyUncert"), PhysicalUnits::keV ), std::exception );
  }

  cout << "Component-split round-trips passed" << endl;
}//test_uncert_component_split_roundtrip


BOOST_AUTO_TEST_CASE( test_replace_efficiency_curve_preserves_geometry )
{
  cout << "\n\nTesting DetectorPeakResponse::replaceEfficiencyCurve..." << endl;

  BOOST_REQUIRE_MESSAGE( !g_test_data_dir.empty(), "Test data directory not set (use --testfiledir=...)" );

  const string ecc_file = SpecUtils::append_path( g_test_data_dir, "det_eff/Detective-X_in-situ.ecc" );
  BOOST_REQUIRE_MESSAGE( SpecUtils::is_file(ecc_file), "ECC file not found: " + ecc_file );

  ifstream input( ecc_file.c_str() );
  DetectorPeakResponse::EccParseResult ecc;
  BOOST_REQUIRE_NO_THROW( ecc = DetectorPeakResponse::parseEccFile(input) );
  BOOST_REQUIRE( ecc.drf );

  shared_ptr<DetectorPeakResponse> drf = ecc.drf;

  const DetectorPeakResponse::EffGeometryType orig_geom = drf->geometryType();
  const float orig_diam = drf->detectorDiameter();
  const DetectorPeakResponse::DrfSource orig_source = drf->drfSource();
  const size_t orig_hash = drf->hashValue();
  const float test_energy = 661.0f;
  const double orig_eff = drf->farFieldIntrinsicEfficiency( test_energy );

  BOOST_REQUIRE( drf->isFixedGeometry() );
  BOOST_REQUIRE_MESSAGE( orig_diam <= 0.0f, "An .ecc DRF is expected to have no diameter" );

  // This is exactly why replaceEfficiencyCurve exists: setEfficiencyPoints cannot be used on an
  //  .ecc DRF at all - it demands a positive diameter and would force a far-field geometry.
  {
    vector<DetectorPeakResponse::EnergyEffPoint> pts;
    for( const DetectorPeakResponse::EnergyEfficiencyPair &p : drf->efficiencyCurve()->energyEfficiencies() )
    {
      DetectorPeakResponse::EnergyEffPoint e;
      e.energy = p.energy;
      e.efficiency = p.efficiency;
      pts.push_back( e );
    }
    auto copy = make_shared<DetectorPeakResponse>( *drf );
    BOOST_CHECK_THROW( copy->setEfficiencyPoints( pts, copy->detectorDiameter(), -1.0,
                            DetectorPeakResponse::EffGeometryType::FarFieldIntrinsic ),
                       std::exception );
  }

  // --- Replace the pairs with the same curve scaled by 2 ----------------------
  vector<DetectorPeakResponse::EnergyEfficiencyPair> pairs
                                      = drf->efficiencyCurve()->energyEfficiencies();
  for( DetectorPeakResponse::EnergyEfficiencyPair &p : pairs )
    p.efficiency *= 2.0f;

  const vector<float> node_e = { 100.0f, 1000.0f };
  const vector<float> node_corr = { 0.05f, 0.04f };
  const vector<float> node_uncorr = { 0.01f, 0.01f };
  shared_ptr<DetectorEfficiencyUncert> new_uncert
      = DetectorEfficiencyUncert::fromCorrelatedPlusDiagonal( node_e, node_corr, node_uncorr,
                                DetectorEfficiencyUncert::sm_fullyCorrelatedLength );

  {
    auto curve = make_shared<DetectorEfficiencyCurve>();
    curve->setFromPairs( pairs, PhysicalUnits::keV );
    curve->setUncertainty( new_uncert );
    BOOST_REQUIRE_NO_THROW( drf->replaceEfficiencyCurve( curve ) );
  }

  BOOST_CHECK( drf->geometryType() == orig_geom );
  BOOST_CHECK( drf->isFixedGeometry() );
  BOOST_CHECK_EQUAL( drf->detectorDiameter(), orig_diam );
  BOOST_CHECK( drf->drfSource() == orig_source );
  BOOST_CHECK_MESSAGE( close_enough( static_cast<float>(drf->farFieldIntrinsicEfficiency(test_energy)),
                                     static_cast<float>(2.0*orig_eff), 1.0e-4 ),
                       "Efficiency should have doubled" );
  BOOST_CHECK( close_enough( drf->lowerEnergy(), pairs.front().energy, 1.0e-4 ) );
  BOOST_CHECK( close_enough( drf->upperEnergy(), pairs.back().energy, 1.0e-4 ) );
  BOOST_REQUIRE( drf->efficiencyUncert() );
  BOOST_CHECK( drf->efficiencyUncert()->hasComponentSplit() );
  BOOST_CHECK_MESSAGE( drf->hashValue() != orig_hash, "Replacing the curve must change the hash" );

  // --- Invalid input throws, leaving the DRF untouched -----------------------
  {
    const size_t before = drf->hashValue();

    BOOST_CHECK_THROW( drf->replaceEfficiencyCurve( nullptr ), std::exception );

    auto empty = make_shared<DetectorEfficiencyCurve>();
    BOOST_CHECK_THROW( drf->replaceEfficiencyCurve( empty ), std::exception );

    auto one_pt = make_shared<DetectorEfficiencyCurve>();
    BOOST_CHECK_THROW( one_pt->setFromPairs( { pairs.front() }, PhysicalUnits::keV ), std::exception );

    BOOST_CHECK_EQUAL( drf->hashValue(), before );
  }

  // --- A formula curve keeps the energy range it cannot define ---------------
  {
    auto formula_drf = make_shared<DetectorPeakResponse>( *ecc.drf );
    const float lower = formula_drf->lowerEnergy(), upper = formula_drf->upperEnergy();

    auto curve = make_shared<DetectorEfficiencyCurve>();
    curve->setFromFormula( "exp(-5.0 - 0.5*log(x))", PhysicalUnits::keV );
    curve->setUncertainty( new_uncert );
    BOOST_REQUIRE_NO_THROW( formula_drf->replaceEfficiencyCurve( curve ) );

    BOOST_CHECK( formula_drf->geometryType() == orig_geom );
    BOOST_CHECK_EQUAL( formula_drf->lowerEnergy(), lower );
    BOOST_CHECK_EQUAL( formula_drf->upperEnergy(), upper );
    // Unlike setIntrinsicEfficiencyFormula, the attached uncertainty is not dropped.
    BOOST_REQUIRE( formula_drf->efficiencyUncert() );
    BOOST_CHECK( formula_drf->efficiencyUncert()->hasNodeCovariance() );
  }

  // --- An exp-of-log curve likewise, and it can carry a coefficient covariance
  {
    auto eqn_drf = make_shared<DetectorPeakResponse>( *ecc.drf );
    const float lower = eqn_drf->lowerEnergy(), upper = eqn_drf->upperEnergy();

    auto uncert = make_shared<DetectorEfficiencyUncert>();
    uncert->setCoefficientCovariance( { 0.04f, 0.01f, 0.01f, 0.09f }, PhysicalUnits::keV );

    auto curve = make_shared<DetectorEfficiencyCurve>();
    curve->setFromExpOfLogPowerSeries( { -5.0f, -0.5f }, { 0.2f, 0.3f }, PhysicalUnits::keV );
    curve->setUncertainty( uncert );
    BOOST_REQUIRE_NO_THROW( eqn_drf->replaceEfficiencyCurve( curve ) );

    BOOST_CHECK( eqn_drf->geometryType() == orig_geom );
    BOOST_CHECK_EQUAL( eqn_drf->lowerEnergy(), lower );
    BOOST_CHECK_EQUAL( eqn_drf->upperEnergy(), upper );
    BOOST_REQUIRE( eqn_drf->efficiencyUncert() );
    BOOST_CHECK_EQUAL( eqn_drf->efficiencyUncert()->coefficientCovariance().size(), 4u );
  }

  cout << "replaceEfficiencyCurve passed" << endl;
}//test_replace_efficiency_curve_preserves_geometry


BOOST_AUTO_TEST_CASE( test_single_node_flat_uncert )
{
  cout << "\n\nTesting the single-node (flat) uncertainty the Anchor tab stores..." << endl;

  // A flat "Default uncertainty" is stored as a one-node covariance; nodeFracCovariance
  //  extrapolates constantly, so it is the same fractional uncertainty at every energy, fully
  //  correlated between any two.
  const float flat = 0.07f;
  shared_ptr<DetectorEfficiencyUncert> u
      = DetectorEfficiencyUncert::fromPointUncerts( { 661.7f }, { flat },
                              DetectorEfficiencyUncert::sm_fullyCorrelatedLength );
  BOOST_REQUIRE( u );
  BOOST_REQUIRE_EQUAL( u->covarianceEnergies().size(), 1u );

  const vector<double> energies = { 45.0, 661.7, 3000.0 };
  const vector<double> sig = u->fracUncertainties( energies );
  BOOST_REQUIRE_EQUAL( sig.size(), energies.size() );
  for( size_t i = 0; i < sig.size(); ++i )
  {
    BOOST_CHECK_MESSAGE( close_enough( static_cast<float>(sig[i]), flat, 1.0e-4 ),
      "Flat uncertainty at " + to_string(energies[i]) + " keV: " + to_string(sig[i]) );
  }

  // Fully correlated: rho == 1 between any pair.
  const vector<double> cov = u->efficiencyFracCovariance( energies );
  BOOST_REQUIRE_EQUAL( cov.size(), energies.size()*energies.size() );
  for( size_t i = 0; i < energies.size(); ++i )
  {
    for( size_t j = 0; j < energies.size(); ++j )
    {
      const double rho = cov[i*energies.size() + j] / (sig[i]*sig[j]);
      BOOST_CHECK_MESSAGE( close_enough( static_cast<float>(rho), 1.0f, 1.0e-4 ),
        "Flat uncertainty should be fully correlated; rho(" + to_string(i) + "," + to_string(j)
        + ") = " + to_string(rho) );
    }
  }

  cout << "Single-node flat uncertainty passed" << endl;
}//test_single_node_flat_uncert


BOOST_AUTO_TEST_CASE( test_single_node_corr_plus_diagonal )
{
  cout << "\n\nTesting fromCorrelatedPlusDiagonal with a single node..." << endl;

  // The Anchor tab builds its uncertainty from the point rows through this factory.  One row is a
  //  legitimate (flat, fully-correlated) uncertainty, so it must NOT come back null - returning
  //  null there would silently clear the DRF's uncertainty.
  const vector<float> energies = { 661.7f };
  const vector<float> corr = { 0.07f };
  const vector<float> uncorr = { 0.02f };

  shared_ptr<DetectorEfficiencyUncert> u
      = DetectorEfficiencyUncert::fromCorrelatedPlusDiagonal( energies, corr, uncorr,
                                DetectorEfficiencyUncert::sm_fullyCorrelatedLength );
  BOOST_REQUIRE( u != nullptr );
  BOOST_CHECK( !u->isEmpty() );
  BOOST_CHECK( u->hasNodeCovariance() );
  BOOST_REQUIRE_EQUAL( u->covarianceEnergies().size(), 1u );
  BOOST_CHECK( u->hasComponentSplit() );

  // Flat at every energy, at sqrt(corr^2 + uncorr^2).
  const double expected = std::sqrt( 0.07*0.07 + 0.02*0.02 );
  const vector<double> sig = u->fracUncertainties( { 45.0, 661.7, 3000.0 } );
  BOOST_REQUIRE_EQUAL( sig.size(), 3u );
  for( size_t i = 0; i < sig.size(); ++i )
    BOOST_CHECK( close_enough( static_cast<float>(sig[i]), static_cast<float>(expected), 1.0e-4 ) );

  cout << "Single-node correlated+diagonal passed" << endl;
}//test_single_node_corr_plus_diagonal


BOOST_AUTO_TEST_CASE( test_replace_curve_keeps_curve_energy_units )
{
  cout << "\n\nTesting replaceEfficiencyCurve with a non-keV curve..." << endl;

  // A GADRAS CSV may be in MeV; the Anchor tab edits those numbers in the curve's own units, so a
  //  round-trip through replaceEfficiencyCurve must not rescale the efficiency.
  const double det_diameter = 5.0 * PhysicalUnits::cm;
  auto drf = make_shared<DetectorPeakResponse>( "MeV curve", "test" );
  vector<DetectorPeakResponse::EnergyEffPoint> pts;
  for( const float mev : { 0.05f, 0.1f, 0.5f, 1.0f, 2.0f } )
  {
    DetectorPeakResponse::EnergyEffPoint e;
    e.energy = mev;
    e.efficiency = 0.5f / (1.0f + mev);
    pts.push_back( e );
  }
  BOOST_REQUIRE_NO_THROW( drf->setEfficiencyPoints( pts, det_diameter, -1.0,
                              DetectorPeakResponse::EffGeometryType::FarFieldIntrinsic ) );
  BOOST_REQUIRE( drf->efficiencyCurve() );
  // setEfficiencyPoints() writes keV-unit pairs; re-make the curve in MeV to model the CSV case.
  {
    vector<DetectorPeakResponse::EnergyEfficiencyPair> pairs;
    for( const DetectorPeakResponse::EnergyEffPoint &e : pts )
      pairs.push_back( DetectorPeakResponse::EnergyEfficiencyPair{ e.energy, e.efficiency } );
    auto curve = make_shared<DetectorEfficiencyCurve>();
    curve->setFromPairs( pairs, static_cast<float>(PhysicalUnits::MeV) );
    BOOST_REQUIRE_NO_THROW( drf->replaceEfficiencyCurve( curve ) );
  }

  BOOST_CHECK_EQUAL( drf->efficiencyCurve()->energyUnits(), static_cast<float>(PhysicalUnits::MeV) );

  // 1 MeV == 1000 keV should give the efficiency written for the 1.0 (MeV) pair.
  const double eff_1mev = drf->farFieldIntrinsicEfficiency( 1000.0f );
  BOOST_CHECK_MESSAGE( close_enough( static_cast<float>(eff_1mev), 0.25f, 1.0e-3 ),
    "Efficiency at 1 MeV should be 0.25, got " + to_string(eff_1mev) );

  cout << "Non-keV curve round-trip passed" << endl;
}//test_replace_curve_keeps_curve_energy_units


BOOST_AUTO_TEST_CASE( test_coef_covariance_propagation )
{
  cout << "\n\nTesting coefficient-covariance propagation (J*Sigma*J^T)..." << endl;

  // eff(E) = exp( a0 + a1*ln(x) ),  x = E/energyUnits.  d ln(eff)/d a_k = ln(x)^k, so the
  //  fractional variance at E is  s00 + 2*L*s01 + L^2*s11  with L = ln(x).
  const double det_diameter = 5.0 * PhysicalUnits::cm;
  const float a0 = -5.0f, a1 = -0.5f;
  const float s00 = 0.04f, s11 = 0.0009f, s01 = -0.002f;

  auto drf = make_shared<DetectorPeakResponse>( "eqn", "test" );
  drf->fromExpOfLogPowerSeries( { a0, a1 }, {}, 0.0, det_diameter, PhysicalUnits::keV,
                                50.0f, 3000.0f,
                                DetectorPeakResponse::EffGeometryType::FarFieldIntrinsic );

  auto uncert = make_shared<DetectorEfficiencyUncert>();
  uncert->setCoefficientCovariance( { s00, s01, s01, s11 }, PhysicalUnits::keV );
  drf->setEfficiencyUncert( uncert );

  const vector<double> energies = { 100.0, 661.7, 2000.0 };
  const vector<double> cov = drf->efficiencyFracCovariance( energies );
  BOOST_REQUIRE_EQUAL( cov.size(), energies.size()*energies.size() );

  for( size_t i = 0; i < energies.size(); ++i )
  {
    const double L = std::log( energies[i] );   //energyUnits == keV
    const double expected = s00 + 2.0*L*s01 + L*L*s11;
    BOOST_CHECK_MESSAGE( close_enough( static_cast<float>(cov[i*3 + i]),
                                       static_cast<float>(expected), 1.0e-4 ),
      "Frac variance at " + to_string(energies[i]) + " keV: " + to_string(cov[i*3+i])
      + " vs expected " + to_string(expected) );
  }

  // Off-diagonal: s00 + (Li+Lj)*s01 + Li*Lj*s11, and the matrix must be symmetric.
  {
    const double Li = std::log(energies[0]), Lj = std::log(energies[2]);
    const double expected = s00 + (Li+Lj)*s01 + Li*Lj*s11;
    BOOST_CHECK( close_enough( static_cast<float>(cov[0*3 + 2]),
                               static_cast<float>(expected), 1.0e-4 ) );
    BOOST_CHECK_EQUAL( cov[0*3 + 2], cov[2*3 + 0] );
  }

  // intrinsicEfficiencyEval's sigma comes from the same place.
  {
    const DetectorPeakResponse::EffEval ev = drf->intrinsicEfficiencyEval( 661.7f );
    const double L = std::log( 661.7 );
    const double frac = std::sqrt( s00 + 2.0*L*s01 + L*L*s11 );
    BOOST_CHECK_MESSAGE( close_enough( static_cast<float>(ev.sigma),
                                       static_cast<float>(ev.value * frac), 1.0e-4 ),
      "EffEval sigma " + to_string(ev.sigma) + " vs expected " + to_string(ev.value*frac) );
  }

  // MeV units: the Jacobian must use ln(E/units), not ln(E_keV).
  {
    auto mev = make_shared<DetectorPeakResponse>( "eqn MeV", "test" );
    mev->fromExpOfLogPowerSeries( { a0, a1 }, {}, 0.0, det_diameter, PhysicalUnits::MeV,
                                  50.0f, 3000.0f,
                                  DetectorPeakResponse::EffGeometryType::FarFieldIntrinsic );
    auto u2 = make_shared<DetectorEfficiencyUncert>();
    u2->setCoefficientCovariance( { s00, s01, s01, s11 }, PhysicalUnits::MeV );
    mev->setEfficiencyUncert( u2 );

    const vector<double> c = mev->efficiencyFracCovariance( { 661.7 } );
    BOOST_REQUIRE_EQUAL( c.size(), 1u );
    const double L = std::log( 661.7 / 1000.0 );
    const double expected = s00 + 2.0*L*s01 + L*L*s11;
    BOOST_CHECK_MESSAGE( close_enough( static_cast<float>(c[0]), static_cast<float>(expected), 1.0e-4 ),
      "MeV-unit curve variance " + to_string(c[0]) + " vs expected " + to_string(expected) );
  }

  cout << "Coefficient-covariance propagation passed" << endl;
}//test_coef_covariance_propagation


BOOST_AUTO_TEST_CASE( test_uncert_store_precedence )
{
  cout << "\n\nTesting which uncertainty store each representation uses..." << endl;

  const double det_diameter = 5.0 * PhysicalUnits::cm;
  const vector<double> energies = { 100.0, 661.7 };

  const vector<float> node_e = { 100.0f, 661.7f };
  const vector<float> node_u = { 0.30f, 0.30f };   //deliberately large, so it is unmistakable

  // --- An equation with BOTH stores uses the coefficient covariance --------------
  {
    auto drf = make_shared<DetectorPeakResponse>( "both", "test" );
    drf->fromExpOfLogPowerSeries( { -5.0f, -0.5f }, {}, 0.0, det_diameter, PhysicalUnits::keV,
                                  50.0f, 3000.0f,
                                  DetectorPeakResponse::EffGeometryType::FarFieldIntrinsic );

    shared_ptr<DetectorEfficiencyUncert> u
        = DetectorEfficiencyUncert::fromPointUncerts( node_e, node_u,
                          DetectorEfficiencyUncert::sm_fullyCorrelatedLength );
    BOOST_REQUIRE( u );
    u->setCoefficientCovariance( { 1.0e-4f, 0.0f, 0.0f, 1.0e-8f }, PhysicalUnits::keV );  //tiny, vs the 30% nodes
    drf->setEfficiencyUncert( u );

    const vector<double> cov = drf->efficiencyFracCovariance( energies );
    BOOST_REQUIRE_EQUAL( cov.size(), 4u );
    const double sigma0 = std::sqrt( (std::max)(0.0, cov[0]) );
    BOOST_CHECK_MESSAGE( sigma0 < 0.10,
      "An equation carrying both stores must use the coefficient covariance (expected a small"
      " sigma, got " + to_string(sigma0) + " - the 0.30 node value leaked through)" );
  }

  // --- A pairs curve with BOTH stores uses the node covariance -------------------
  {
    auto drf = make_shared<DetectorPeakResponse>( "pairs", "test" );
    vector<DetectorPeakResponse::EnergyEffPoint> pts;
    for( const float e : { 50.0f, 661.7f, 3000.0f } )
    {
      DetectorPeakResponse::EnergyEffPoint p;
      p.energy = e; p.efficiency = 0.1f;
      pts.push_back( p );
    }
    drf->setEfficiencyPoints( pts, det_diameter, -1.0,
                              DetectorPeakResponse::EffGeometryType::FarFieldIntrinsic );

    shared_ptr<DetectorEfficiencyUncert> u
        = DetectorEfficiencyUncert::fromPointUncerts( node_e, node_u,
                          DetectorEfficiencyUncert::sm_fullyCorrelatedLength );
    BOOST_REQUIRE( u );
    u->setCoefficientCovariance( { 1.0e-8f }, PhysicalUnits::keV );   //must be ignored for a pairs curve
    drf->setEfficiencyUncert( u );

    const vector<double> cov = drf->efficiencyFracCovariance( energies );
    BOOST_REQUIRE_EQUAL( cov.size(), 4u );
    BOOST_CHECK_MESSAGE( close_enough( static_cast<float>(std::sqrt(cov[0])), 0.30f, 1.0e-3 ),
      "A pairs curve must use its node covariance; got sigma " + to_string(std::sqrt(cov[0])) );
  }

  // --- An equation whose matrix no longer matches the coefficient count falls back
  {
    auto drf = make_shared<DetectorPeakResponse>( "stale", "test" );
    drf->fromExpOfLogPowerSeries( { -5.0f, -0.5f, 0.01f }, {}, 0.0, det_diameter,
                                  PhysicalUnits::keV, 50.0f, 3000.0f,
                                  DetectorPeakResponse::EffGeometryType::FarFieldIntrinsic );
    shared_ptr<DetectorEfficiencyUncert> u
        = DetectorEfficiencyUncert::fromPointUncerts( node_e, node_u,
                          DetectorEfficiencyUncert::sm_fullyCorrelatedLength );
    BOOST_REQUIRE( u );
    u->setCoefficientCovariance( { 1.0e-4f, 0.0f, 0.0f, 1.0e-8f }, PhysicalUnits::keV );  //2x2 for a 3-coef equation
    drf->setEfficiencyUncert( u );

    const vector<double> cov = drf->efficiencyFracCovariance( energies );
    BOOST_REQUIRE_EQUAL( cov.size(), 4u );
    BOOST_CHECK_MESSAGE( close_enough( static_cast<float>(std::sqrt(cov[0])), 0.30f, 1.0e-3 ),
      "A mismatched coefficient covariance must be ignored in favour of the node covariance" );
  }

  // --- An equation with ONLY a node covariance still works (todays MakeDrf) ------
  {
    auto drf = make_shared<DetectorPeakResponse>( "nodes only", "test" );
    drf->fromExpOfLogPowerSeries( { -5.0f, -0.5f }, {}, 0.0, det_diameter, PhysicalUnits::keV,
                                  50.0f, 3000.0f,
                                  DetectorPeakResponse::EffGeometryType::FarFieldIntrinsic );
    shared_ptr<DetectorEfficiencyUncert> u
        = DetectorEfficiencyUncert::fromPointUncerts( node_e, node_u,
                          DetectorEfficiencyUncert::sm_fullyCorrelatedLength );
    BOOST_REQUIRE( u );
    drf->setEfficiencyUncert( u );

    const vector<double> cov = drf->efficiencyFracCovariance( energies );
    BOOST_REQUIRE_EQUAL( cov.size(), 4u );
    BOOST_CHECK( close_enough( static_cast<float>(std::sqrt(cov[0])), 0.30f, 1.0e-3 ) );
  }

  cout << "Uncertainty-store precedence passed" << endl;
}//test_uncert_store_precedence


BOOST_AUTO_TEST_CASE( test_measured_points_are_kev )
{
  cout << "\n\nTesting that measured points are keV regardless of the equation's units..." << endl;

  // A MakeDrf detector can be an MeV-unit exp-of-log equation fitted to points that are keV by
  //  contract (MeasuredEffPoint::energy).  The Anchor tab seeds its Energy column from those
  //  points, so the column - and anything rebuilt from it - must be keV, not the curve's units.
  //  Getting this wrong reinterprets every energy 1000x and destroys the curve.
  const double det_diameter = 5.0 * PhysicalUnits::cm;
  auto drf = make_shared<DetectorPeakResponse>( "MeV eqn, keV points", "test" );
  drf->fromExpOfLogPowerSeries( { -5.0f, -0.5f }, {}, 25.0*PhysicalUnits::cm, det_diameter,
                                PhysicalUnits::MeV, 50.0f, 3000.0f,
                                DetectorPeakResponse::EffGeometryType::FarFieldAbsolute );
  BOOST_REQUIRE( drf->efficiencyCurve() );
  BOOST_CHECK_EQUAL( drf->efficiencyCurve()->energyUnits(), static_cast<float>(PhysicalUnits::MeV) );

  vector<MeasuredEffPoint> pts;
  for( const float kev : { 122.0f, 661.7f, 1332.0f } )
  {
    MeasuredEffPoint p;
    p.energy = kev;                 //keV by contract
    p.efficiency = 0.01f;
    p.fracStatUncert = 0.02f;
    p.fracCertUncert = 0.03f;
    p.sourceKey = "Eu152/SRS-1";
    p.distance = static_cast<float>( 25.0 * PhysicalUnits::cm );
    pts.push_back( p );
  }
  auto meas = make_shared<MeasuredDrfPoints>();
  meas->setPoints( pts );
  drf->setMeasuredPoints( meas );

  // The node covariance those points imply is indexed by the SAME keV energies.
  const shared_ptr<DetectorEfficiencyUncert> uncert = meas->toEfficiencyUncert();
  BOOST_REQUIRE( uncert );
  BOOST_REQUIRE_EQUAL( uncert->covarianceEnergies().size(), 3u );
  BOOST_CHECK_MESSAGE( close_enough( uncert->covarianceEnergies()[0], 122.0f, 1.0e-3 ),
    "Node energies from measured points must be keV, got "
    + to_string(uncert->covarianceEnergies()[0]) );

  // And a curve rebuilt from those rows must be built as keV, so the efficiency lands where the
  //  points said it does.
  {
    vector<DetectorPeakResponse::EnergyEfficiencyPair> pairs;
    for( const MeasuredEffPoint &p : pts )
      pairs.push_back( DetectorPeakResponse::EnergyEfficiencyPair{ p.energy, p.efficiency } );

    auto curve = make_shared<DetectorEfficiencyCurve>();
    curve->setFromPairs( pairs, static_cast<float>(PhysicalUnits::keV) );
    auto rebuilt = make_shared<DetectorPeakResponse>( *drf );
    BOOST_REQUIRE_NO_THROW( rebuilt->replaceEfficiencyCurve( curve ) );

    BOOST_CHECK( close_enough( rebuilt->lowerEnergy(), 122.0f, 1.0e-3 ) );
    BOOST_CHECK( close_enough( rebuilt->upperEnergy(), 1332.0f, 1.0e-3 ) );
    BOOST_REQUIRE( rebuilt->efficiencyCurve() );
    BOOST_CHECK_EQUAL( rebuilt->efficiencyCurve()->energyUnits(),
                       static_cast<float>(PhysicalUnits::keV) );
    BOOST_CHECK_MESSAGE( close_enough( rebuilt->efficiencyCurve()->efficiency(661.7f), 0.01f, 1.0e-4 ),
      "Rebuilt curve should give the measured efficiency at 661.7 keV, got "
      + to_string(rebuilt->efficiencyCurve()->efficiency(661.7f))
      + " - a 1000x energy reinterpretation looks exactly like this" );
  }

  cout << "Measured-point energy units passed" << endl;
}//test_measured_points_are_kev


namespace
{
  /** A 3"x3" NaI in a thin Al can, as a stand-alone geometry descriptor. */
  std::shared_ptr<const ceelo::GeometryDescriptor> make_test_geometry()
  {
    ceelo::GeometryDescriptor gd;
    gd.shape = ceelo::DetectorShape::Cylinder;
    gd.dimensions_cm = { 3.81, 7.62 };
    gd.materials = { ceelo::MaterialSpec::from( ceelo::make_NaI() ),
                     ceelo::MaterialSpec::from( ceelo::make_Aluminum() ) };
    gd.crystal_material_index = 0;
    ceelo::LayerSpec can;
    can.material_index = 1;
    can.front_thickness_cm = 0.05;
    can.side_thickness_cm = 0.05;
    can.z_end_cm = 7.62;
    gd.layers.push_back( can );
    gd.reference_point = ceelo::ReferencePoint::EndcapFront;
    return make_shared<const ceelo::GeometryDescriptor>( gd );
  }//make_test_geometry()


  /** toXml -> fromXml, returning the restored DRF and the version attribute written. */
  shared_ptr<DetectorPeakResponse> drf_xml_roundtrip( const DetectorPeakResponse &orig, int &version )
  {
    rapidxml::xml_document<char> doc;
    rapidxml::xml_node<char> *parent = doc.allocate_node( rapidxml::node_element, "Parent" );
    doc.append_node( parent );
    orig.toXml( parent, &doc );

    string xml;
    rapidxml::print( std::back_inserter(xml), doc, rapidxml::print_no_indenting );
    vector<char> buf( xml.begin(), xml.end() );
    buf.push_back( '\0' );

    rapidxml::xml_document<char> doc2;
    doc2.parse<rapidxml::parse_trim_whitespace>( buf.data() );
    const rapidxml::xml_node<char> *drf_node = doc2.first_node( "Parent" )->first_node( "DetectorPeakResponse" );
    BOOST_REQUIRE( drf_node );
    const rapidxml::xml_attribute<char> *version_attr = drf_node->first_attribute( "version" );
    BOOST_REQUIRE( version_attr );
    version = atoi( version_attr->value() );

    auto restored = make_shared<DetectorPeakResponse>();
    restored->fromXml( drf_node );
    return restored;
  }//drf_xml_roundtrip(...)
}//namespace


BOOST_AUTO_TEST_CASE( test_fwhm_uncerts_xml_roundtrip )
{
  cout << "\n\nTesting FWHM coefficient uncertainties round-trip..." << endl;

  const double det_diameter = 5.0 * PhysicalUnits::cm;
  auto drf = make_shared<DetectorPeakResponse>( "FwhmUncerts", "test" );
  drf->fromExpOfLogPowerSeries( { -5.0f, 0.5f }, {}, 0.0, det_diameter, PhysicalUnits::keV,
                                50.0f, 3000.0f,
                                DetectorPeakResponse::EffGeometryType::FarFieldIntrinsic );

  // Without uncertainties the DRF stays at the old version, and the hash is what it always was
  drf->setFwhmCoefficients( { 1.2f, 7.5f, 0.45f }, DetectorPeakResponse::kGadrasResolutionFcn );
  BOOST_CHECK( drf->resolutionFcnUncertainties().empty() );
  const uint64_t hash_without = drf->hashValue();
  int version = -1;
  shared_ptr<DetectorPeakResponse> restored = drf_xml_roundtrip( *drf, version );
  BOOST_CHECK_LE( version, 6 );
  BOOST_CHECK( restored->resolutionFcnUncertainties().empty() );

  // Size mismatch is rejected
  BOOST_CHECK_THROW( drf->setFwhmCoefficients( { 1.2f, 7.5f, 0.45f },
                                               DetectorPeakResponse::kGadrasResolutionFcn,
                                               { 0.1f } ), std::runtime_error );

  drf->setFwhmCoefficients( { 1.2f, 7.5f, 0.45f }, DetectorPeakResponse::kGadrasResolutionFcn,
                            { 0.1f, 0.2f, 0.03f } );
  BOOST_REQUIRE_EQUAL( drf->resolutionFcnUncertainties().size(), 3u );

  // v1.0.14 stored FWHM uncertainties without hashing them, so they leave a v1.0.14-storable detector
  //  on its v1.0.14 hash (a10ce641) - else re-importing it would not match its database row.  Once
  //  the detector has newer content (a total-efficiency curve here), its hash does cover them.
  BOOST_CHECK_EQUAL( drf->hashValue(), hash_without );
  {
    DetectorPeakResponse with_total = *drf;
    with_total.setTotalEfficiencyCurve( drf->efficiencyCurve() );
    DetectorPeakResponse with_total_no_uncerts = with_total;
    with_total_no_uncerts.setFwhmCoefficients( { 1.2f, 7.5f, 0.45f },
                                               DetectorPeakResponse::kGadrasResolutionFcn );
    BOOST_CHECK_NE( with_total.hashValue(), with_total_no_uncerts.hashValue() );
  }

  restored = drf_xml_roundtrip( *drf, version );
  BOOST_CHECK_EQUAL( version, 7 );
  BOOST_REQUIRE_EQUAL( restored->resolutionFcnUncertainties().size(), 3u );
  BOOST_CHECK( close_enough( restored->resolutionFcnUncertainties()[1], 0.2f, 1.0e-5 ) );
  BOOST_CHECK_EQUAL( restored->hashValue(), drf->hashValue() );
#if( PERFORM_DEVELOPER_CHECKS )
  BOOST_CHECK_NO_THROW( DetectorPeakResponse::equalEnough( *drf, *restored ) );
#endif

  cout << "FWHM coefficient uncertainties round-trip passed" << endl;
}//test_fwhm_uncerts_xml_roundtrip


BOOST_AUTO_TEST_CASE( test_geometry_xml_symmetry )
{
  cout << "\n\nTesting stand-alone geometry survives toXml/fromXml..." << endl;

  const double det_diameter = 2.0 * 3.81 * PhysicalUnits::cm;
  auto drf = make_shared<DetectorPeakResponse>( "GeomOnly", "test" );
  drf->fromExpOfLogPowerSeries( { -5.0f, 0.5f }, {}, 0.0, det_diameter, PhysicalUnits::keV,
                                50.0f, 3000.0f,
                                DetectorPeakResponse::EffGeometryType::FarFieldIntrinsic );
  const std::shared_ptr<const ceelo::GeometryDescriptor> gd = make_test_geometry();
  drf->setGeometry( gd );
  BOOST_REQUIRE( drf->geometry() );
  BOOST_CHECK( !drf->ceeloResponse() );

  int version = -1;
  shared_ptr<DetectorPeakResponse> restored = drf_xml_roundtrip( *drf, version );
  BOOST_CHECK_EQUAL( version, 7 );
  BOOST_REQUIRE_MESSAGE( restored->geometry(), "Geometry without a response was lost in XML" );
  BOOST_CHECK( !restored->ceeloResponse() );
  BOOST_CHECK_EQUAL( restored->geometry()->to_xml_string(), gd->to_xml_string() );
  BOOST_CHECK_EQUAL( restored->hashValue(), drf->hashValue() );
#if( PERFORM_DEVELOPER_CHECKS )
  BOOST_CHECK_NO_THROW( DetectorPeakResponse::equalEnough( *drf, *restored ) );
#endif

  cout << "Stand-alone geometry XML symmetry passed" << endl;
}//test_geometry_xml_symmetry


BOOST_AUTO_TEST_CASE( test_xml_v7_roundtrip )
{
  cout << "\n\nTesting XML v7 round-trip (measured-point provenance)..." << endl;

  shared_ptr<DetectorPeakResponse> orig = make_drf_with_new_fields();

  // Plain measured points (no provenance) keep version 6
  vector<MeasuredEffPoint> pts;
  for( const float kev : { 122.0f, 661.7f, 1332.0f } )
  {
    MeasuredEffPoint p;
    p.energy = kev;
    p.efficiency = 0.01f;
    p.fracStatUncert = 0.02f;
    p.fracCertUncert = 0.03f;
    p.sourceKey = "Eu152#0";
    p.distance = static_cast<float>( 25.0 * PhysicalUnits::cm );
    pts.push_back( p );
  }
  {
    auto meas = make_shared<MeasuredDrfPoints>();
    meas->setPoints( pts );
    orig->setMeasuredPoints( meas );
    int version = -1;
    shared_ptr<DetectorPeakResponse> restored = drf_xml_roundtrip( *orig, version );
    BOOST_CHECK_EQUAL( version, 6 );
    BOOST_REQUIRE( restored->measuredPoints() );
    BOOST_CHECK( !restored->measuredPoints()->hasProvenance() );
  }

  // Provenance and a source table need version 7, and come back intact
  pts[0].peakArea = 5000.0f;
  pts[0].peakAreaUncert = 75.0f;
  pts[0].liveTime = 300.0f;
  pts[0].distanceUncert = static_cast<float>( 0.5 * PhysicalUnits::cm );
  pts[0].fileName = "cal.n42";
  pts[0].sampleNumbers = "1";
  MeasuredSourceInfo src;
  src.sourceKey = "Eu152#0";
  src.nuclide = "Eu152";
  src.activity = 10.0 * PhysicalUnits::microCi;
  src.fracActivityUncert = 0.03f;
  src.distance = static_cast<float>( 25.0 * PhysicalUnits::cm );
  src.distanceUncert = static_cast<float>( 0.5 * PhysicalUnits::cm );

  auto meas = make_shared<MeasuredDrfPoints>();
  meas->setPoints( pts );
  meas->setSources( { src } );
  orig->setMeasuredPoints( meas );
  BOOST_CHECK( orig->measuredPoints()->hasProvenance() );

  int version = -1;
  shared_ptr<DetectorPeakResponse> restored = drf_xml_roundtrip( *orig, version );
  BOOST_CHECK_EQUAL( version, 7 );
  BOOST_REQUIRE( restored->measuredPoints() );
  BOOST_CHECK( restored->measuredPoints()->hasProvenance() );
  BOOST_REQUIRE_EQUAL( restored->measuredPoints()->sources().size(), 1u );
  BOOST_CHECK_EQUAL( restored->measuredPoints()->sources()[0].nuclide, "Eu152" );
  BOOST_CHECK_EQUAL( restored->measuredPoints()->points()[0].fileName, "cal.n42" );
  BOOST_CHECK( close_enough( restored->measuredPoints()->points()[0].peakArea, 5000.0f, 1.0e-5 ) );
  BOOST_CHECK_EQUAL( restored->hashValue(), orig->hashValue() );
  BOOST_REQUIRE( restored->efficiencyUncert() );
  BOOST_CHECK_NO_THROW( DetectorEfficiencyUncert::equalEnough( *restored->efficiencyUncert(),
                                                          *orig->efficiencyUncert() ) );
#if( PERFORM_DEVELOPER_CHECKS )
  BOOST_CHECK_NO_THROW( DetectorPeakResponse::equalEnough( *orig, *restored ) );
#endif

  // The DB blob path carries the same content
  {
    auto via_blob = make_shared<DetectorPeakResponse>( *orig );
    via_blob->setMeasuredPoints( nullptr );
    via_blob->setDrfExtraFromXmlString( orig->drfExtraToXmlString() );
    BOOST_REQUIRE( via_blob->measuredPoints() );
    BOOST_CHECK( *via_blob->measuredPoints() == *orig->measuredPoints() );
  }

  cout << "XML v7 round-trip passed" << endl;
}//test_xml_v7_roundtrip



/** Field-by-field comparison of two point sets, tolerant of float printing (relative 1e-6), that
 names the first difference. */
std::string points_difference( const MeasuredDrfPoints &a, const MeasuredDrfPoints &b )
{
  if( a.points().size() != b.points().size() )
    return "point count " + std::to_string(a.points().size()) + " vs " + std::to_string(b.points().size());
  auto close = []( const double x, const double y ){ return fabs(x - y) <= 1.0e-6*std::max(fabs(x),fabs(y)) + 1.0e-12; };
  for( size_t i = 0; i < a.points().size(); ++i )
  {
    const MeasuredEffPoint &p = a.points()[i], &q = b.points()[i];
    const std::pair<const char *,std::pair<double,double>> fields[] = {
      {"energy",{p.energy,q.energy}}, {"efficiency",{p.efficiency,q.efficiency}},
      {"fracStatUncert",{p.fracStatUncert,q.fracStatUncert}}, {"fracCertUncert",{p.fracCertUncert,q.fracCertUncert}},
      {"distance",{p.distance,q.distance}}, {"distanceUncert",{p.distanceUncert,q.distanceUncert}},
      {"peakArea",{p.peakArea,q.peakArea}}, {"peakAreaUncert",{p.peakAreaUncert,q.peakAreaUncert}},
      {"liveTime",{p.liveTime,q.liveTime}}, {"bkgPeakArea",{p.bkgPeakArea,q.bkgPeakArea}},
      {"bkgPeakAreaUncert",{p.bkgPeakAreaUncert,q.bkgPeakAreaUncert}} };
    for( const auto &f : fields )
      if( !close( f.second.first, f.second.second ) )
        return std::string("point ") + std::to_string(i) + " " + f.first + ": " + std::to_string(f.second.first) + " vs " + std::to_string(f.second.second);
    if( (p.sourceKey != q.sourceKey) || (p.fileName != q.fileName) || (p.sampleNumbers != q.sampleNumbers) )
      return "point " + std::to_string(i) + " strings differ";
  }
  if( a.sources().size() != b.sources().size() )
    return "source count differs";
  for( size_t i = 0; i < a.sources().size(); ++i )
  {
    const MeasuredSourceInfo &p = a.sources()[i], &q = b.sources()[i];
    if( (p.sourceKey != q.sourceKey) || (p.nuclide != q.nuclide) || !close(p.activity,q.activity)
        || !close(p.fracActivityUncert,q.fracActivityUncert) || !close(p.age,q.age)
        || !close(p.distance,q.distance) || !close(p.distanceUncert,q.distanceUncert) )
      return "source " + std::to_string(i) + " differs";
  }
  return "";
}//points_difference(...)


BOOST_AUTO_TEST_CASE( test_n42_embeds_drf_with_measured_points )
{
  cout << "\n\nTesting that an N42 file carries a provenance-rich DRF..." << endl;

  shared_ptr<DetectorPeakResponse> drf = make_drf_with_new_fields();
  drf->setFwhmCoefficients( { 1.2f, 7.5f, 0.45f }, DetectorPeakResponse::kGadrasResolutionFcn,
                            { 0.1f, 0.2f, 0.03f } );
  vector<MeasuredEffPoint> pts;
  for( const float kev : { 122.0f, 661.7f, 1332.0f } )
  {
    MeasuredEffPoint p;
    p.energy = kev;
    p.efficiency = 0.01f;
    p.fracStatUncert = 0.02f;
    p.fracCertUncert = 0.03f;
    p.sourceKey = "Eu152#0";
    p.distance = static_cast<float>( (kev < 500.0f ? 25.0 : 50.0) * PhysicalUnits::cm );
    p.peakArea = 1000.0f * kev;
    p.peakAreaUncert = 30.0f;
    p.liveTime = 300.0f;
    p.fileName = "cal.n42";
    pts.push_back( p );
  }
  MeasuredSourceInfo src;
  src.sourceKey = "Eu152#0";
  src.nuclide = "Eu152";
  src.activity = 10.0 * PhysicalUnits::microCi;
  src.fracActivityUncert = 0.03f;
  auto meas_pts = make_shared<MeasuredDrfPoints>();
  meas_pts->setPoints( pts );
  meas_pts->setSources( { src } );
  drf->setMeasuredPoints( meas_pts );

  auto meas = make_shared<SpecMeas>();
  auto m = make_shared<SpecUtils::Measurement>();
  auto counts = make_shared<vector<float>>( 128, 1.0f );
  m->set_gamma_counts( counts, 100.0f, 100.0f );
  auto cal = make_shared<SpecUtils::EnergyCalibration>();
  cal->set_polynomial( 128, { 0.0f, 10.0f }, {} );
  m->set_energy_calibration( cal );
  meas->add_measurement( m, true );
  meas->setDetector( drf );

  stringstream out;
  BOOST_REQUIRE( meas->write_2012_N42( out ) );

  SpecMeas loaded;
  stringstream in( out.str() );
  BOOST_REQUIRE( loaded.load_from_N42( in ) );
  BOOST_REQUIRE( loaded.detector() );
  BOOST_REQUIRE( loaded.detector()->measuredPoints() );
  BOOST_CHECK_MESSAGE( points_difference( *loaded.detector()->measuredPoints(), *drf->measuredPoints() ).empty(),
                       points_difference( *loaded.detector()->measuredPoints(), *drf->measuredPoints() ) );
  BOOST_REQUIRE_EQUAL( loaded.detector()->measuredPoints()->sources().size(), 1u );
  BOOST_CHECK_EQUAL( loaded.detector()->measuredPoints()->sources()[0].nuclide, "Eu152" );
  BOOST_CHECK( close_enough( loaded.detector()->measuredPoints()->points()[2].distance, 50.0*PhysicalUnits::cm, 1.0e-5 ) );
  BOOST_REQUIRE_EQUAL( loaded.detector()->resolutionFcnUncertainties().size(), 3u );
  BOOST_CHECK_EQUAL( loaded.detector()->hashValue(), drf->hashValue() );
  BOOST_REQUIRE( loaded.detector()->efficiencyUncert() );
  BOOST_CHECK_NO_THROW( DetectorEfficiencyUncert::equalEnough( *loaded.detector()->efficiencyUncert(),
                                                          *drf->efficiencyUncert() ) );

  cout << "N42 DRF embedding passed" << endl;
}//test_n42_embeds_drf_with_measured_points


// DetectorPeakResponse::convertFixedGeometryType: a per-area (or per-mass) efficiency is the
//  total-activity efficiency times the area (or mass) of the source, in those units.  Converting
//  *to* total activity used to assert (and in release builds, divide by the area in mm2).
BOOST_AUTO_TEST_CASE( test_convert_fixed_geometry_type )
{
  typedef DetectorPeakResponse::EffGeometryType GeomType;

  auto total = make_shared<DetectorPeakResponse>( "FixedGeomTotal", "fixed geometry" );
  total->setIntrinsicEfficiencyFormula( "0.01", 2.54f*PhysicalUnits::cm, PhysicalUnits::keV,
                                        0.0f, 0.0f, GeomType::FixedGeomTotalAct );
  BOOST_REQUIRE( total->isValid() );

  const float energy = 661.66f;
  const double dist = 1.0*PhysicalUnits::meter;  //not used for fixed geometry
  const double area = 250.0*PhysicalUnits::cm2;
  const double mass = 100.0*PhysicalUnits::gram;
  const double tol_percent = 1.0E-4;

  const double eff_total = total->efficiency( energy, dist );
  BOOST_CHECK_CLOSE( eff_total, 0.01, tol_percent );

  // From total activity (the direction DrfImport uses) - unchanged behavior
  const shared_ptr<DetectorPeakResponse> per_cm2 = total->convertFixedGeometryType( area, GeomType::FixedGeomActPerCm2 );
  BOOST_REQUIRE( per_cm2 && (per_cm2->geometryType() == GeomType::FixedGeomActPerCm2) );
  BOOST_CHECK_CLOSE( per_cm2->efficiency( energy, dist ), 0.01*250.0, tol_percent );

  const shared_ptr<DetectorPeakResponse> per_m2 = total->convertFixedGeometryType( area, GeomType::FixedGeomActPerM2 );
  BOOST_REQUIRE( per_m2 && (per_m2->geometryType() == GeomType::FixedGeomActPerM2) );
  BOOST_CHECK_CLOSE( per_m2->efficiency( energy, dist ), 0.01*0.025, tol_percent );

  const shared_ptr<DetectorPeakResponse> per_gram = total->convertFixedGeometryType( mass, GeomType::FixedGeomActPerGram );
  BOOST_REQUIRE( per_gram && (per_gram->geometryType() == GeomType::FixedGeomActPerGram) );
  BOOST_CHECK_CLOSE( per_gram->efficiency( energy, dist ), 0.01*100.0, tol_percent );

  // Back to total activity
  const shared_ptr<DetectorPeakResponse> from_cm2 = per_cm2->convertFixedGeometryType( area, GeomType::FixedGeomTotalAct );
  BOOST_REQUIRE( from_cm2 && (from_cm2->geometryType() == GeomType::FixedGeomTotalAct) );
  BOOST_CHECK_CLOSE( from_cm2->efficiency( energy, dist ), eff_total, tol_percent );

  const shared_ptr<DetectorPeakResponse> from_m2 = per_m2->convertFixedGeometryType( area, GeomType::FixedGeomTotalAct );
  BOOST_CHECK_CLOSE( from_m2->efficiency( energy, dist ), eff_total, tol_percent );

  const shared_ptr<DetectorPeakResponse> from_gram = per_gram->convertFixedGeometryType( mass, GeomType::FixedGeomTotalAct );
  BOOST_CHECK_CLOSE( from_gram->efficiency( energy, dist ), eff_total, tol_percent );

  // Between the two per-area types the area doesnt matter - any valid value gives the same answer
  const shared_ptr<DetectorPeakResponse> cm2_to_m2 = per_cm2->convertFixedGeometryType( 1.0, GeomType::FixedGeomActPerM2 );
  BOOST_REQUIRE( cm2_to_m2 && (cm2_to_m2->geometryType() == GeomType::FixedGeomActPerM2) );
  BOOST_CHECK_CLOSE( cm2_to_m2->efficiency( energy, dist ), per_m2->efficiency( energy, dist ), tol_percent );

  const shared_ptr<DetectorPeakResponse> m2_to_cm2 = per_m2->convertFixedGeometryType( 1.0, GeomType::FixedGeomActPerCm2 );
  BOOST_CHECK_CLOSE( m2_to_cm2->efficiency( energy, dist ), per_cm2->efficiency( energy, dist ), tol_percent );

  // Between per-area and per-mass needs both the area and the mass, so isnt allowed
  BOOST_CHECK_THROW( per_m2->convertFixedGeometryType( mass, GeomType::FixedGeomActPerGram ), std::exception );
  BOOST_CHECK_THROW( per_gram->convertFixedGeometryType( area, GeomType::FixedGeomActPerCm2 ), std::exception );

  // Same type is an unchanged copy
  const shared_ptr<DetectorPeakResponse> same = total->convertFixedGeometryType( area, GeomType::FixedGeomTotalAct );
  BOOST_REQUIRE( same && (same.get() != total.get()) );
  BOOST_CHECK_EQUAL( same->efficiency( energy, dist ), eff_total );

  // Far-field types, and invalid quantities, are rejected
  BOOST_CHECK_THROW( total->convertFixedGeometryType( area, GeomType::FarFieldIntrinsic ), std::exception );
  BOOST_CHECK_THROW( total->convertFixedGeometryType( 0.0, GeomType::FixedGeomActPerCm2 ), std::exception );

  // An embedded Monte Carlo scene's FepScale (how the FEP curve relates to per-decay efficiency) follows
  //  the curve there and back.
  {
    auto embedded = make_shared<DetectorPeakResponse>( *total );
    MakeFixedGeomResponse::Setup setup;
    setup.distance = 10.0*PhysicalUnits::cm;
    setup.fep_scale = 1.0;
    embedded->setFixedGeometrySetupXml( setup.toXmlString() );

    const shared_ptr<DetectorPeakResponse> embedded_gram
                         = embedded->convertFixedGeometryType( mass, GeomType::FixedGeomActPerGram );
    BOOST_CHECK_CLOSE( MakeFixedGeomResponse::perDecayFepScale( *embedded_gram ), 100.0, 1.0E-4 );

    const shared_ptr<DetectorPeakResponse> embedded_back
                         = embedded_gram->convertFixedGeometryType( mass, GeomType::FixedGeomTotalAct );
    MakeFixedGeomResponse::Setup back_setup;
    back_setup.fromXmlString( embedded_back->fixedGeometrySetupXml() );
    BOOST_CHECK_CLOSE( back_setup.fep_scale, 1.0, 1.0E-4 );
  }
}//test_convert_fixed_geometry_type


BOOST_AUTO_TEST_CASE( test_efficiency_multiple )
{
  // The efficiency scalar multiple: GADRAS's parameter 18 on import, stored on the CeeLo response
  //  while one is attached and on the DRF otherwise, and multiplying every efficiency either way.
  BOOST_REQUIRE_MESSAGE( !g_data_dir.empty(), "Data directory not set (use --datadir=...)" );

  const string src_dir = SpecUtils::append_path( g_data_dir, "GenericGadrasDetectors/NaI 3x3" );
  BOOST_REQUIRE( SpecUtils::is_directory( src_dir ) );

  // The same detector, but four of it summed: parameter 18 set to 4.
  const string tmp_dir = SpecUtils::temp_file_name( "InterSpec_eff_multiple", SpecUtils::temp_dir() );
  BOOST_REQUIRE( SpecUtils::create_directory( tmp_dir ) == 1 );
  {
    ifstream csv_in( SpecUtils::append_path( src_dir, "Efficiency.csv" ).c_str(), ios::binary );
    ofstream csv_out( SpecUtils::append_path( tmp_dir, "Efficiency.csv" ).c_str(), ios::binary );
    csv_out << csv_in.rdbuf();

    ifstream dat_in( SpecUtils::append_path( src_dir, "Detector.dat" ).c_str(), ios::binary );
    ofstream dat_out( SpecUtils::append_path( tmp_dir, "Detector.dat" ).c_str(), ios::binary );
    string line;
    bool replaced = false;
    while( std::getline( dat_in, line ) )
    {
      string first;
      istringstream( line ) >> first;
      const size_t pos = line.find( "1.00000" );
      if( (first == "18") && (pos != string::npos) )
      {
        line.replace( pos, 7, "4.00000" );
        replaced = true;
      }
      dat_out << line << "\n";
    }
    BOOST_REQUIRE( replaced );
  }

  DetectorPeakResponse one, four;
  BOOST_REQUIRE_NO_THROW( one.fromGadrasDirectory( src_dir ) );
  BOOST_REQUIRE_NO_THROW( four.fromGadrasDirectory( tmp_dir ) );
  SpecUtils::remove_file( SpecUtils::append_path( tmp_dir, "Efficiency.csv" ) );
  SpecUtils::remove_file( SpecUtils::append_path( tmp_dir, "Detector.dat" ) );
  SpecUtils::remove_file( tmp_dir );

  BOOST_CHECK_EQUAL( one.efficiencyMultiple(), 1.0 );
  BOOST_CHECK_CLOSE( four.efficiencyMultiple(), 4.0, 1.0E-6 );
  BOOST_REQUIRE( one.ceeloResponse() && four.ceeloResponse() );
  BOOST_CHECK_EQUAL( one.ceeloResponse()->efficiency_scale, 1.0 );
  BOOST_CHECK_CLOSE( four.ceeloResponse()->efficiency_scale, 4.0, 1.0E-6 );

  // The stored curve is the one element's - the unscaled import's - and everything evaluated is four times it.
  BOOST_CHECK( *four.efficiencyCurve() == *one.efficiencyCurve() );
  const function<float(float)> one_fcn = one.farFieldIntrinsicEfficiencyFcn();
  const function<float(float)> four_fcn = four.farFieldIntrinsicEfficiencyFcn();
  for( const float energy : { 100.0f, 661.7f, 1332.5f } )
  {
    BOOST_CHECK_CLOSE( four.farFieldIntrinsicEfficiency( energy ), 4.0*one.farFieldIntrinsicEfficiency( energy ), 1.0E-4 );
    BOOST_CHECK_CLOSE( four_fcn( energy ), 4.0*one_fcn( energy ), 1.0E-4 );
    BOOST_CHECK_CLOSE( four.intrinsicEfficiencyEval( energy ).value, 4.0*one.intrinsicEfficiencyEval( energy ).value, 1.0E-4 );
    if( one.hasTotalEfficiency() )
      BOOST_CHECK_CLOSE( four.totalIntrinsicEfficiency( energy ), 4.0*one.totalIntrinsicEfficiency( energy ), 1.0E-4 );

    for( const double dist : { 5.0*PhysicalUnits::cm, 25.0*PhysicalUnits::cm, 100.0*PhysicalUnits::cm } )
    {
      BOOST_CHECK_CLOSE( four.efficiency( energy, dist ), 4.0*one.efficiency( energy, dist ), 1.0E-4 );
      BOOST_CHECK_CLOSE( four.flatDiskEfficiency( energy, dist ), 4.0*one.flatDiskEfficiency( energy, dist ), 1.0E-4 );
      if( one.hasAnyTotalEfficiencyInfo() )
        BOOST_CHECK_CLOSE( four.totalEfficiency( energy, dist ), 4.0*one.totalEfficiency( energy, dist ), 1.0E-4 );
    }
  }//for( energies )

  // Detaching a response keeps its scale on the DRF; a producer re-attaching one gives it the multiple.
  DetectorPeakResponse detached( four );
  detached.setCeeloResponse( nullptr );
  BOOST_CHECK( !detached.ceeloResponse() );
  BOOST_CHECK_CLOSE( detached.efficiencyMultiple(), 4.0, 1.0E-6 );
  BOOST_CHECK_CLOSE( detached.efficiency( 661.7f, 25.0*PhysicalUnits::cm ),
                     4.0*one.flatDiskEfficiency( 661.7f, 25.0*PhysicalUnits::cm ), 1.0E-4 );
  BOOST_CHECK_CLOSE( four.ceeloResponse()->efficiency_scale, 4.0, 1.0E-6 );  //the copy shared, not changed, it

  DetectorPeakResponse reattached( detached );
  BOOST_REQUIRE( CeeLoUtils::attachCurveTransferResponse( reattached ) );
  BOOST_CHECK_CLOSE( reattached.ceeloResponse()->efficiency_scale, 4.0, 1.0E-6 );
  BOOST_CHECK_CLOSE( reattached.efficiency( 661.7f, 10.0*PhysicalUnits::cm ),
                     four.efficiency( 661.7f, 10.0*PhysicalUnits::cm ), 1.0E-4 );

  // Setting it with a response attached rescales a copy of the response, not the shared one.
  DetectorPeakResponse two( four );
  two.setEfficiencyMultiple( 2.0 );
  BOOST_CHECK_CLOSE( two.efficiencyMultiple(), 2.0, 1.0E-9 );
  BOOST_CHECK_CLOSE( two.ceeloResponse()->efficiency_scale, 2.0, 1.0E-9 );
  BOOST_CHECK_CLOSE( four.ceeloResponse()->efficiency_scale, 4.0, 1.0E-6 );
  BOOST_CHECK_CLOSE( two.efficiency( 661.7f, 10.0*PhysicalUnits::cm ),
                     0.5*four.efficiency( 661.7f, 10.0*PhysicalUnits::cm ), 1.0E-4 );
  BOOST_CHECK_NE( two.hashValue(), four.hashValue() );
  for( const double bad : { 0.0, -1.0, std::numeric_limits<double>::quiet_NaN(), std::numeric_limits<double>::infinity() } )
    BOOST_CHECK_THROW( two.setEfficiencyMultiple( bad ), std::invalid_argument );

  // Without a response, 1 is not stored: back at 1, a DRF hashes as it did before having a multiple.
  {
    DetectorPeakResponse plain( one );
    plain.setCeeloResponse( nullptr );
    const uint64_t plain_hash = plain.hashValue();
    plain.setEfficiencyMultiple( 3.0 );
    BOOST_CHECK_NE( plain.hashValue(), plain_hash );
    plain.setEfficiencyMultiple( 1.0 );
    BOOST_CHECK_EQUAL( plain.hashValue(), plain_hash );
  }

  // XML, DB extras and URL all keep it - on the response when there is one, on the DRF otherwise.
  for( const DetectorPeakResponse *drf : { &four, &detached } )
  {
    rapidxml::xml_document<char> doc;
    rapidxml::xml_node<char> *parent = doc.allocate_node( rapidxml::node_element, "Parent" );
    doc.append_node( parent );
    drf->toXml( parent, &doc );
    string xml;
    rapidxml::print( std::back_inserter(xml), doc, 0 );
    BOOST_CHECK( xml.find( "version=\"8\"" ) != string::npos );
    BOOST_CHECK_EQUAL( xml.find( "<EfficiencyMultiple>" ) != string::npos, !drf->ceeloResponse() );

    DetectorPeakResponse restored;
    BOOST_REQUIRE_NO_THROW( restored.fromXml( parent->first_node( "DetectorPeakResponse" ) ) );
    BOOST_CHECK_CLOSE( restored.efficiencyMultiple(), 4.0, 1.0E-6 );
    BOOST_CHECK_EQUAL( restored.hashValue(), drf->hashValue() );
    BOOST_CHECK_CLOSE( restored.efficiency( 661.7f, 10.0*PhysicalUnits::cm ),
                       drf->efficiency( 661.7f, 10.0*PhysicalUnits::cm ), 1.0E-6 );

    DetectorPeakResponse from_db( restored );
    from_db.setDrfExtraFromXmlString( drf->drfExtraToXmlString() );
    BOOST_CHECK_CLOSE( from_db.efficiencyMultiple(), 4.0, 1.0E-6 );
    BOOST_CHECK_EQUAL( !!from_db.ceeloResponse(), !!drf->ceeloResponse() );

    DetectorPeakResponse from_url;
    BOOST_REQUIRE_NO_THROW( from_url.fromAppUrl( drf->toAppUrl() ) );
    BOOST_CHECK_CLOSE( from_url.efficiencyMultiple(), 4.0, 1.0E-6 );
    BOOST_CHECK_CLOSE( from_url.flatDiskEfficiency( 661.7f, 25.0*PhysicalUnits::cm ),
                       4.0*one.flatDiskEfficiency( 661.7f, 25.0*PhysicalUnits::cm ), 1.0E-3 );
  }//for( with and without a response )

  // A part of the DB extras that can not be read does not take the others with it, least of all the multiple.
  {
    detached.setTotalEfficiencyCurve( detached.efficiencyCurve() );
    const string extras = detached.drfExtraToXmlString();
    const double eff = detached.efficiency( 661.7f, 25.0*PhysicalUnits::cm );

    const auto replaced = []( string xml, const char *from, const char *to ) -> string {
      BOOST_REQUIRE( xml.find( from ) != string::npos );
      SpecUtils::ireplace_all( xml, from, to );
      return xml;
    };

    // The elements can be in any order, but the ones that have the multiple must not have changed
    const auto check_same_parts = []( string lhs, string rhs ){
      map<string,string> parts[2];
      for( const size_t i : { 0, 1 } )
      {
        rapidxml::xml_document<char> doc;
        doc.parse<rapidxml::parse_trim_whitespace>( &((i ? rhs : lhs)[0]) );
        BOOST_REQUIRE( doc.first_node( "DrfExtra" ) );
        for( const rapidxml::xml_node<char> *node = doc.first_node( "DrfExtra" )->first_node(); node; node = node->next_sibling() )
        {
          string &part = parts[i][string( node->name(), node->name_size() )];
          BOOST_CHECK( part.empty() );
          rapidxml::print( std::back_inserter(part), *node, rapidxml::print_no_indenting );
        }
      }//for( both )

      BOOST_CHECK_EQUAL( parts[0].size(), parts[1].size() );
      for( const pair<const string,string> &part : parts[1] )
        BOOST_CHECK_MESSAGE( parts[0].count( part.first ), "Missing " << part.first );
      for( const char * const name : { "CeeLoResponse", "EfficiencyMultiple" } )
        BOOST_CHECK( parts[0][name] == parts[1][name] );
    };//check_same_parts

    BOOST_REQUIRE( extras.find( "<TotalEfficiency" ) != string::npos );
    const size_t total_start = extras.find( '>', extras.find( "<TotalEfficiency" ) ) + 1;
    string bad_total = extras;
    bad_total.erase( total_start, bad_total.find( "</TotalEfficiency>" ) - total_start );

    for( const string &xml : { extras, bad_total, replaced( extras, "</DrfExtra>", "<CeeLoGeometry>abc</CeeLoGeometry></DrfExtra>" ) } )
    {
      DetectorPeakResponse from_db( detached );
      BOOST_REQUIRE_NO_THROW( from_db.setDrfExtraFromXmlString( xml ) );
      BOOST_CHECK_CLOSE( from_db.efficiencyMultiple(), 4.0, 1.0E-6 );
      BOOST_CHECK_CLOSE( from_db.efficiency( 661.7f, 25.0*PhysicalUnits::cm ), eff, 1.0E-4 );
      BOOST_CHECK_EQUAL( from_db.hasTotalEfficiency(), (xml != bad_total) );
    }

    // A response from a later version is not used, but the multiple it has still is.
    const string unknown_version = replaced( four.drfExtraToXmlString(), "<CeeLoResponse version=\"", "<CeeLoResponse version=\"99" );
    DetectorPeakResponse no_response( four );
    BOOST_REQUIRE_NO_THROW( no_response.setDrfExtraFromXmlString( unknown_version ) );
    BOOST_CHECK( no_response.isValid() && !no_response.ceeloResponse() );
    BOOST_CHECK_CLOSE( no_response.efficiencyMultiple(), 4.0, 1.0E-6 );

    // Saving the detector does not lose that response, unless the detector was changed
    check_same_parts( no_response.drfExtraToXmlString(), unknown_version );
    no_response.setEfficiencyMultiple( 3.0 );
    BOOST_CHECK( no_response.drfExtraToXmlString().find( "CeeLoResponse" ) == string::npos );
    BOOST_CHECK( no_response.drfExtraToXmlString().find( "<EfficiencyMultiple>3<" ) != string::npos );

    // Without knowing the multiple, the efficiencies would be wrong
    for( const string &xml : { replaced( extras, "<EfficiencyMultiple>", "<EfficiencyMultiple>x" ),
                               replaced( unknown_version, "<EfficiencyScale>", "<EfficiencyScale>-" ) } )
    {
      DetectorPeakResponse unusable( detached );
      BOOST_REQUIRE_NO_THROW( unusable.setDrfExtraFromXmlString( xml ) );
      BOOST_CHECK( !unusable.isValid() );

      // It can still be handled like any other detector that is not valid
      const DetectorPeakResponse same( unusable );
      BOOST_CHECK( unusable == same );
      unusable.setName( "Renamed" );
      unusable.setDrfSource( DetectorPeakResponse::DrfSource::UserCreatedDrf );
      BOOST_CHECK( !(unusable == same) );
      BOOST_CHECK( unusable.efficiencyFcnType() == DetectorPeakResponse::kNumEfficiencyFnctForms );
      BOOST_CHECK_THROW( unusable.farFieldIntrinsicEfficiency( 661.7f ), std::exception );
      rapidxml::xml_document<char> doc;
      BOOST_CHECK_NO_THROW( unusable.toXml( &doc, &doc ) );
      DetectorPeakResponse from_xml;
      BOOST_CHECK_NO_THROW( from_xml.fromXml( doc.first_node( "DetectorPeakResponse" ) ) );
      BOOST_CHECK( !from_xml.isValid() );

      // And saving it keeps everything it was read from
      check_same_parts( unusable.drfExtraToXmlString(), xml );
      DetectorPeakResponse::EfficiencyFnctForm form;
      float units = 0.0f;
      vector<DetectorPeakResponse::EnergyEfficiencyPair> pairs;
      string formula;
      vector<float> coefs, coef_uncerts;
      unusable.efficiencyToDbFields( form, units, pairs, formula, coefs, coef_uncerts );
      BOOST_CHECK( form == detached.efficiencyFcnType() );
      BOOST_CHECK( !coefs.empty() || !pairs.empty() || !formula.empty() );
      BOOST_CHECK( coefs == detached.efficiencyExpOfLogsCoeffs() );

      // Until it is given an efficiency
      unusable.setIntrinsicEfficiencyFormula( "0.5", 5.0*PhysicalUnits::cm, PhysicalUnits::keV, 0.0f, 0.0f,
                                              DetectorPeakResponse::EffGeometryType::FarFieldIntrinsic );
      BOOST_CHECK( unusable.isValid() );
      BOOST_CHECK( unusable.drfExtraToXmlString().find( "<EfficiencyMultiple>x" ) == string::npos );
      BOOST_CHECK( unusable.drfExtraToXmlString().find( "<EfficiencyScale>-" ) == string::npos );
    }
  }

  // A DRF without a multiple still writes what it always did.
  {
    rapidxml::xml_document<char> doc;
    rapidxml::xml_node<char> *parent = doc.allocate_node( rapidxml::node_element, "Parent" );
    doc.append_node( parent );
    one.toXml( parent, &doc );
    string xml;
    rapidxml::print( std::back_inserter(xml), doc, 0 );
    BOOST_CHECK( xml.find( "version=\"8\"" ) == string::npos );
    BOOST_CHECK( xml.find( "EfficiencyMultiple" ) == string::npos );
    BOOST_CHECK( xml.find( "EfficiencyScale" ) == string::npos );
  }

  // Curves sampled from a scaled response are the one element's, so the DRF still reports the whole.
  {
    DetectorPeakResponse resampled( four );
    CeeLoUtils::setLegacyEfficiencyFromResponse( resampled, four.ceeloResponse() );
    BOOST_CHECK_CLOSE( resampled.farFieldIntrinsicEfficiency( 661.7f ),
                       four.intrinsicEfficiencyEval( 661.7f ).value, 0.5 );

    const shared_ptr<const DetectorPeakResponse> four_ptr = make_shared<DetectorPeakResponse>( four );
    const shared_ptr<const DetectorPeakResponse> snapshot
                                = CeeLoUtils::flatDiskSnapshotAt( four_ptr, 25.0*PhysicalUnits::cm );
    BOOST_REQUIRE( snapshot && (snapshot != four_ptr) );
    BOOST_CHECK_CLOSE( snapshot->efficiencyMultiple(), 4.0, 1.0E-6 );
    BOOST_CHECK_CLOSE( snapshot->efficiency( 661.7f, 25.0*PhysicalUnits::cm ),
                       four.efficiency( 661.7f, 25.0*PhysicalUnits::cm ), 0.5 );
  }
}//test_efficiency_multiple
