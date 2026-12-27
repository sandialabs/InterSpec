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

#include <cmath>
#include <limits>
#include <random>
#include <string>
#include <vector>
#include <memory>
#include <iostream>

#include "Eigen/Dense"

#include "SpecUtils/SpecFile.h"
#include "SpecUtils/EnergyCalibration.h"

#include "GlobalFitCore.h"

#define BOOST_TEST_MODULE GlobalFitCore_suite
#include <boost/test/included/unit_test.hpp>

using namespace std;
using namespace GlobalFit;

namespace
{
  /** NaI-like resolution: 7 % at 662 keV, FWHM ~ E^0.6. */
  double nai_fwhm( const double e )
  {
    return 46.0 * std::pow( std::max( e, 1.0 ) / 662.0, 0.6 );
  }

  /** A spectrum of 1 keV channels holding `counts`. */
  shared_ptr<SpecUtils::Measurement> make_spectrum( const vector<double> &counts )
  {
    auto meas = make_shared<SpecUtils::Measurement>();
    auto c = make_shared<vector<float>>( counts.size() );
    for( size_t i = 0; i < counts.size(); ++i )
      (*c)[i] = static_cast<float>( counts[i] );
    meas->set_gamma_counts( c, 300.0f, 300.0f );
    auto cal = make_shared<SpecUtils::EnergyCalibration>();
    cal->set_polynomial( counts.size(), { 0.0f, 1.0f }, {} );
    meas->set_energy_calibration( cal );
    return meas;
  }

  double smooth_continuum( const double e )
  {
    return 2000.0 * std::exp( -e / 400.0 ) + 50.0;
  }
}//namespace


BOOST_AUTO_TEST_CASE( nnls_matches_brute_force )
{
  // min 1/2 x'Ax - b'x, x >= 0, on small problems: compare with every active-set combination.
  std::mt19937 rng( 7 );
  std::normal_distribution<double> norm( 0.0, 1.0 );
  for( int trial = 0; trial < 50; ++trial )
  {
    const size_t n = 4;
    vector<double> X( 8*n ), A( n*n, 0.0 ), b( n, 0.0 );
    for( double &v : X )
      v = norm( rng );
    vector<double> y( 8 );
    for( double &v : y )
      v = norm( rng );
    for( size_t r = 0; r < 8; ++r )
    {
      for( size_t i = 0; i < n; ++i )
      {
        b[i] += X[r*n + i] * y[r];
        for( size_t j = 0; j < n; ++j )
          A[i*n + j] += X[r*n + i] * X[r*n + j];
      }
    }
    vector<bool> nonneg( n, true ), passive( n, true );
    nonneg[0] = false;   // one free coefficient
    const vector<double> x = nnls_bpp( A, b, nonneg, passive );

    const auto objective = [&]( const vector<double> &v ) -> double {
      double f = 0.0;
      for( size_t i = 0; i < n; ++i )
      {
        f -= b[i] * v[i];
        for( size_t j = 0; j < n; ++j )
          f += 0.5 * v[i] * A[i*n + j] * v[j];
      }
      return f;
    };

    double best = std::numeric_limits<double>::infinity();
    for( unsigned mask = 0; mask < (1u << n); ++mask )
    {
      if( !(mask & 1u) )
        continue;   // the free coefficient is always in the set
      vector<size_t> idx;
      for( size_t i = 0; i < n; ++i )
      {
        if( mask & (1u << i) )
          idx.push_back( i );
      }
      Eigen::MatrixXd M( idx.size(), idx.size() );
      Eigen::VectorXd r( idx.size() );
      for( size_t a = 0; a < idx.size(); ++a )
      {
        r(a) = b[idx[a]];
        for( size_t c = 0; c < idx.size(); ++c )
          M(a,c) = A[idx[a]*n + idx[c]];
      }
      const Eigen::VectorXd s = M.ldlt().solve( r );
      vector<double> v( n, 0.0 );
      bool feasible = true;
      for( size_t a = 0; a < idx.size(); ++a )
      {
        v[idx[a]] = s(a);
        feasible = feasible && ((idx[a] == 0) || (s(a) >= 0.0));
      }
      if( feasible )
        best = std::min( best, objective( v ) );
    }
    for( size_t i = 1; i < n; ++i )
      BOOST_CHECK_GE( x[i], 0.0 );
    BOOST_CHECK_SMALL( objective( x ) - best, 1.0E-8 * (1.0 + std::fabs( best )) );
  }
}//nnls_matches_brute_force


BOOST_AUTO_TEST_CASE( recovers_peak_areas_on_smooth_continuum )
{
  // Noise-free: smooth continuum plus three Gaussians; the spline + line columns give back the areas.
  const size_t nchannel = 2000;
  const double energies[3] = { 186.0, 662.0, 1173.0 };
  const double areas[3] = { 20000.0, 50000.0, 8000.0 };
  vector<double> counts( nchannel, 0.0 );
  for( size_t i = 0; i < nchannel; ++i )
    counts[i] = smooth_continuum( i + 0.5 );
  for( int k = 0; k < 3; ++k )
  {
    const double sigma = nai_fwhm( energies[k] ) / 2.354820045;
    for( size_t i = 0; i < nchannel; ++i )
      counts[i] += areas[k] * 0.5 * (std::erf( (i + 1.0 - energies[k]) / (sigma*std::sqrt(2.0)) )
                                     - std::erf( (i - energies[k]) / (sigma*std::sqrt(2.0)) ));
  }
  const shared_ptr<SpecUtils::Measurement> spec = make_spectrum( counts );

  Problem problem;
  problem.ch = make_channels( *spec, 50, 1900, nai_fwhm );
  problem.data.assign( begin(counts) + 50, begin(counts) + 1901 );
  for( int k = 0; k < 3; ++k )
  {
    Line l;
    l.energy = energies[k];
    l.sigma = nai_fwhm( energies[k] ) / 2.354820045;
    problem.columns.push_back( gaussian_column( problem.ch, { l }, "line" + std::to_string( k ) ) );
  }
  problem.spline_first = problem.columns.size();
  const vector<Column> spline = spline_columns( problem.ch, 0.5 );
  problem.columns.insert( end(problem.columns), begin(spline), end(spline) );
  problem.spline_count = spline.size();
  problem.knot_spacing = 0.5;
  problem.smoothing_length = 1.0;

  const Solution sol = solve( problem );
  BOOST_REQUIRE( sol.ok );
  for( int k = 0; k < 3; ++k )
  {
    BOOST_CHECK_CLOSE( sol.coef[k], areas[k], 1.0 );
    BOOST_CHECK_GT( sol.coef_sigma[k], 0.0 );
  }
  // Without the lines the deviance is far worse: the spline cannot pass for a peak.
  const Solution null_sol = solve( problem, 8, &sol, { 1 } );
  BOOST_CHECK_GT( null_sol.deviance - sol.deviance, 1000.0 );
}//recovers_peak_areas_on_smooth_continuum


BOOST_AUTO_TEST_CASE( spline_absorption_versus_smoothing_length )
{
  // A lone Gaussian on a flat continuum, fit with the spline only.  What decides whether the spline
  // competes with a peak is how much of the peak's chi2 it can explain (a smoother conserves area, so
  // the counts it takes are not the measure): 1 - chi2(spline) / chi2(flat).  It falls as the smoothing
  // length grows; printed so the L choice can be read off.
  const size_t nchannel = 1500;
  const double e0 = 600.0, area = 20000.0, flat = 200.0;
  const double sigma = nai_fwhm( e0 ) / 2.354820045;
  vector<double> counts( nchannel, flat );
  for( size_t i = 0; i < nchannel; ++i )
    counts[i] += area * 0.5 * (std::erf( (i + 1.0 - e0) / (sigma*std::sqrt(2.0)) )
                               - std::erf( (i - e0) / (sigma*std::sqrt(2.0)) ));
  const shared_ptr<SpecUtils::Measurement> spec = make_spectrum( counts );

  for( const int order : { 2, 3 } )
  {
  double prev = 2.0;
  for( const double L : { 0.5, 0.75, 1.0, 1.5, 2.0, 3.0 } )
  {
    Problem problem;
    problem.penalty_order = order;
    problem.ch = make_channels( *spec, 100, 1400, nai_fwhm );
    problem.data.assign( begin(counts) + 100, begin(counts) + 1401 );
    problem.columns = spline_columns( problem.ch, 0.5 );
    problem.spline_first = 0;
    problem.spline_count = problem.columns.size();
    problem.knot_spacing = 0.5;
    problem.smoothing_length = L;
    const Solution sol = solve( problem );
    BOOST_REQUIRE( sol.ok );
    double chi2_spline = 0.0, chi2_flat = 0.0;
    for( size_t i = 0; i < problem.ch.n; ++i )
    {
      chi2_spline += std::pow( problem.data[i] - sol.model[i], 2.0 ) / problem.data[i];
      chi2_flat += std::pow( problem.data[i] - flat, 2.0 ) / problem.data[i];
    }
    const double explained = 1.0 - chi2_spline / chi2_flat;
    cout << "penalty order " << order << ", smoothing_length " << L << " FWHM: the spline explains "
         << 100.0*explained << " % of a 1-FWHM peak's chi2" << endl;
    BOOST_CHECK_LT( explained, prev + 1.0E-6 );
    prev = explained;
  }
  }
}//spline_absorption_versus_smoothing_length
