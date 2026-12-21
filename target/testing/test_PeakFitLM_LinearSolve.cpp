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

/** Tests of the linear (peak amplitude + polynomial continuum) solve PeakFitLM does inside every
 residual evaluation: that what it returns for `ceres::Jet` scalars - the values, and the derivatives
 with respect to the non-linear parameters (means, widths, skew, peak-CDF step coefficients) - is what
 the `double` solve gives, and its (central finite-difference) derivative.

 Ceres' Jacobian is built from these derivatives, so an error in them slows, or stalls, convergence.
 */

#include "InterSpec_config.h"

#include <cmath>
#include <limits>
#include <random>
#include <string>
#include <vector>
#include <iostream>
#include <algorithm>

#define BOOST_TEST_MODULE PeakFitLM_LinearSolve_suite
#include <boost/test/included/unit_test.hpp>

#include "ceres/jet.h"

#include "InterSpec/PeakDef.h"
#include "InterSpec/PeakFit.h"
#include "InterSpec/PeakDists.h"
#include "InterSpec/PeakFit_imp.hpp"
#include "InterSpec/PeakDists_imp.hpp"
#include "InterSpec/RelActCalcAuto_imp.hpp"
#include "InterSpec/PeakFitLMObjective_imp.hpp"

using namespace std;
using namespace boost::unit_test;

namespace
{
const size_t sm_num_deriv = 12;
using Jet = ceres::Jet<double,12>;

const size_t sm_nbin = 64;
const double sm_roi_lower = 80.25;
const double sm_chan_width = 0.5;


/** One linear-solve setup; the non-linear parameters are, in order: the mean and sigma of each peak
 being fit (one shared pair if `coincident`), the skew parameters, the peak-CDF step coefficients,
 and (if `fixed_peak`) the mean of a peak of fixed amplitude.
 */
struct SolveCase
{
  string name;
  PeakContinuum::OffsetType cont_type = PeakContinuum::OffsetType::Linear;
  PeakDef::SkewType skew_type = PeakDef::SkewType::NoSkew;
  vector<double> skew_pars;
  size_t num_fit_peaks = 2;
  bool fixed_peak = false;

  /** The two peaks share a mean and sigma, so the design matrix is rank deficient at every
   parameter value (the solve then returns the minimum-norm amplitudes). */
  bool coincident = false;

  /** Use the weighted (IRLS) solve, `PeakFitLMObjective::fit_amp_and_offset_weighted(...)`. */
  bool weighted = false;

  /** Scale of the continuum the data is generated with. */
  double continuum_density = 120.0;

  /** Do not let the amplitudes be negative. */
  bool nonneg_amplitudes = false;

  /** Generate the data with a dip, rather than a peak, where the second peak is fit - so the
   amplitude the data would give it is negative. */
  bool dip_at_second_peak = false;
};//struct SolveCase


template<typename T>
struct SolveOutput
{
  vector<T> amplitudes, continuum, counts;
};


vector<float> channel_energies()
{
  vector<float> energies( sm_nbin + 1 );
  for( size_t i = 0; i <= sm_nbin; ++i )
    energies[i] = static_cast<float>( sm_roi_lower + sm_chan_width*i );
  return energies;
}


vector<double> starting_parameters( const SolveCase &c )
{
  vector<double> pars;
  if( c.coincident )
  {
    pars = { 95.3, 1.15 };
  }else
  {
    pars = { 93.1, 1.1 };
    if( c.num_fit_peaks > 1 )
    {
      pars.push_back( 99.4 );
      pars.push_back( 1.2 );
    }
  }

  pars.insert( end(pars), begin(c.skew_pars), end(c.skew_pars) );

  const size_t num_step = PeakContinuum::num_cdf_step_pars( c.cont_type );
  if( num_step > 0 )
    pars.push_back( -0.0046 );
  if( num_step > 1 )
    pars.push_back( 1.0E-4 );

  if( c.fixed_peak )
    pars.push_back( 105.2 );

  BOOST_REQUIRE( pars.size() <= sm_num_deriv );
  return pars;
}//starting_parameters(...)


/** The linear solve for the given non-linear parameters. */
template<typename T>
SolveOutput<T> solve( const SolveCase &c, const vector<T> &pars, const vector<float> &energies,
                      const vector<float> &data )
{
  using PeakType = RelActCalcAuto::PeakDefImp<T>;

  size_t index = 0;
  vector<T> means, sigmas;
  if( c.coincident )
  {
    means = { pars[0], pars[0] };
    sigmas = { pars[1], pars[1] };
    index = 2;
  }else
  {
    for( size_t i = 0; i < c.num_fit_peaks; ++i )
    {
      means.push_back( pars[index++] );
      sigmas.push_back( pars[index++] );
    }
  }

  const vector<T> skew( begin(pars) + index, begin(pars) + index + c.skew_pars.size() );
  index += c.skew_pars.size();

  const size_t num_step = PeakContinuum::num_cdf_step_pars( c.cont_type );
  const vector<T> step_coeffs( begin(pars) + index, begin(pars) + index + num_step );
  index += num_step;

  vector<PeakType> fixed_peaks;
  if( c.fixed_peak )
  {
    PeakType peak;
    peak.setMean( pars[index++] );
    peak.setSigma( T(1.15) );
    peak.setAmplitude( T(800.0) );
    peak.setSkewType( c.skew_type );
    for( size_t i = 0; i < skew.size(); ++i )
      peak.set_coefficient( skew[i], PeakDef::CoefficientType( PeakDef::SkewPar0 + i ) );
    fixed_peaks.push_back( peak );
  }

  SolveOutput<T> out;
  out.counts.assign( sm_nbin, T(0.0) );
  vector<T> amp_uncerts, cont_uncerts;

  const T * const skew_ptr = skew.empty() ? nullptr : skew.data();
  const T * const step_ptr = step_coeffs.empty() ? nullptr : step_coeffs.data();

  if( c.weighted )
  {
    // Variances that are not just the data, as an IRLS pass uses.
    vector<double> variances( sm_nbin );
    for( size_t i = 0; i < sm_nbin; ++i )
      variances[i] = std::max( 1.0, 0.8*data[i] + 3.0 );

    PeakFitLMObjective::fit_amp_and_offset_weighted<PeakType,T>( energies.data(), data.data(),
                           variances.data(), nullptr, sm_nbin, c.cont_type, step_ptr, T(sm_roi_lower),
                           means, sigmas, fixed_peaks, c.skew_type, skew_ptr,
                           out.amplitudes, out.continuum, amp_uncerts, cont_uncerts, out.counts.data(),
                           c.nonneg_amplitudes );
  }else
  {
    PeakFit::fit_amp_and_offset_imp<PeakType,T>( energies.data(), data.data(), nullptr, sm_nbin,
                           c.cont_type, step_ptr, T(sm_roi_lower), means, sigmas, fixed_peaks,
                           c.skew_type, skew_ptr,
                           out.amplitudes, out.continuum, amp_uncerts, cont_uncerts, out.counts.data(),
                           nullptr, c.nonneg_amplitudes );
  }

  return out;
}//solve(...)


/** Poisson data from peaks near (but not at) the starting parameters, on a sloped continuum. */
vector<float> make_data( const SolveCase &c, const vector<float> &energies )
{
  vector<double> expected( sm_nbin, 0.0 );
  const double *skew = c.skew_pars.empty() ? nullptr : c.skew_pars.data();

  const vector<pair<double,double>> mean_amps = c.coincident
        ? vector<pair<double,double>>{ { 95.2, 6500.0 } }
        : ((c.num_fit_peaks > 1) ? vector<pair<double,double>>{ { 93.2, 4000.0 },
                                                                 { 99.3, (c.dip_at_second_peak ? -150.0 : 2500.0) } }
                                 : vector<pair<double,double>>{ { 93.2, 4000.0 } });

  for( const pair<double,double> &ma : mean_amps )
    PeakDists::photopeak_function_integral<double>( ma.first, 1.12, ma.second, c.skew_type, skew,
                                                     sm_nbin, energies.data(), expected.data() );
  if( c.fixed_peak )
    PeakDists::photopeak_function_integral<double>( 105.0, 1.15, 900.0, c.skew_type, skew,
                                                     sm_nbin, energies.data(), expected.data() );

  mt19937 rng( 20261125u );
  vector<float> data( sm_nbin );
  for( size_t i = 0; i < sm_nbin; ++i )
  {
    const double x = 0.5*(energies[i] + energies[i+1]) - sm_roi_lower;
    // A step down under the peaks, on a slope
    const double step = (x < 14.0) ? 1.25 : 1.0;
    const double continuum = c.continuum_density * sm_chan_width * step * (1.0 - 0.012*x);
    const double mu = std::max( 0.0, expected[i] + continuum );
    data[i] = static_cast<float>( std::poisson_distribution<int>( std::max( mu, 1.0E-6 ) )( rng ) );
  }

  return data;
}//make_data(...)


/** Compares the Jet solve's derivatives to central finite differences of the double solve; returns
 the largest disagreement, relative to the largest magnitude of that quantity's derivative.
 */
double check_case( const SolveCase &c, const double tolerance )
{
  const vector<float> energies = channel_energies();
  const vector<float> data = make_data( c, energies );
  const vector<double> pars = starting_parameters( c );
  const size_t npar = pars.size();

  vector<Jet> jet_pars( npar );
  for( size_t i = 0; i < npar; ++i )
    jet_pars[i] = Jet( pars[i], static_cast<int>(i) );

  const SolveOutput<double> value = solve<double>( c, pars, energies, data );
  const SolveOutput<Jet> jets = solve<Jet>( c, jet_pars, energies, data );

  BOOST_REQUIRE_EQUAL( value.amplitudes.size(), jets.amplitudes.size() );
  BOOST_REQUIRE_EQUAL( value.continuum.size(), jets.continuum.size() );

  // The values: the Jet path must be solving the same problem the double path does.
  const auto check_values = [&]( const vector<double> &v, const vector<Jet> &j, const char *what ){
    double scale = 1.0;
    for( const double x : v )
      scale = std::max( scale, fabs(x) );
    for( size_t i = 0; i < v.size(); ++i )
    {
      BOOST_CHECK_MESSAGE( fabs(v[i] - j[i].a) <= 1.0E-8*scale,
                           c.name << ": " << what << "[" << i << "] value " << j[i].a
                           << " (Jet) vs " << v[i] << " (double)" );
    }
  };
  check_values( value.amplitudes, jets.amplitudes, "amplitude" );
  check_values( value.continuum, jets.continuum, "continuum" );
  check_values( value.counts, jets.counts, "counts" );

  double worst = 0.0;

  for( size_t par = 0; par < npar; ++par )
  {
    // Means move on the scale of a peak width; everything else on its own scale.
    const double h = 1.0E-5 * std::max( 1.0E-2, (pars[par] > 50.0) ? 1.0 : fabs(pars[par]) );
    vector<double> up = pars, down = pars;
    up[par] += h;
    down[par] -= h;
    const SolveOutput<double> fup = solve<double>( c, up, energies, data );
    const SolveOutput<double> fdown = solve<double>( c, down, energies, data );

    const auto check_derivs = [&]( const vector<double> &u, const vector<double> &d, const vector<Jet> &j,
                                    const char *what ){
      vector<double> fd( u.size() );
      double scale = 0.0;
      for( size_t i = 0; i < u.size(); ++i )
      {
        fd[i] = (u[i] - d[i]) / (2.0*h);
        scale = std::max( scale, std::max( fabs(fd[i]), fabs(j[i].v[par]) ) );
      }

      if( scale <= 0.0 )
        return;

      for( size_t i = 0; i < u.size(); ++i )
      {
        const double diff = fabs(fd[i] - j[i].v[par]) / scale;
        worst = std::max( worst, std::isfinite(diff) ? diff : 1.0E300 );
        BOOST_CHECK_MESSAGE( diff <= tolerance,
                             c.name << ": d " << what << "[" << i << "] / d par" << par << " = "
                             << j[i].v[par] << " (Jet) vs " << fd[i] << " (finite difference)" );
      }
    };//check_derivs lambda

    check_derivs( fup.amplitudes, fdown.amplitudes, jets.amplitudes, "amplitude" );
    check_derivs( fup.continuum, fdown.continuum, jets.continuum, "continuum" );
    check_derivs( fup.counts, fdown.counts, jets.counts, "counts" );
  }//for( size_t par = 0; par < npar; ++par )

  BOOST_TEST_MESSAGE( c.name << ": largest relative derivative error " << worst );

  return worst;
}//check_case(...)


const double sm_deriv_tolerance = 1.0E-6;
}//namespace


BOOST_AUTO_TEST_CASE( LinearSolveDerivativesEveryContinuum )
{
  const vector<pair<PeakContinuum::OffsetType,const char *>> cont_types{
    { PeakContinuum::OffsetType::NoOffset, "NoOffset" },
    { PeakContinuum::OffsetType::Constant, "Constant" },
    { PeakContinuum::OffsetType::Linear, "Linear" },
    { PeakContinuum::OffsetType::Quadratic, "Quadratic" },
    { PeakContinuum::OffsetType::Cubic, "Cubic" },
    { PeakContinuum::OffsetType::FlatStep, "FlatStep" },
    { PeakContinuum::OffsetType::LinearStep, "LinearStep" },
    { PeakContinuum::OffsetType::BiLinearStep, "BiLinearStep" },
    { PeakContinuum::OffsetType::FlatStepCDF, "FlatStepCDF" },
    { PeakContinuum::OffsetType::LinearStepCDF, "LinearStepCDF" },
    { PeakContinuum::OffsetType::BiLinearStepCDF, "BiLinearStepCDF" }
  };

  for( const pair<PeakContinuum::OffsetType,const char *> &ct : cont_types )
  {
    for( const bool weighted : { false, true } )
    {
      SolveCase c;
      c.name = string(ct.second) + (weighted ? " weighted" : "");
      c.cont_type = ct.first;
      c.weighted = weighted;
      // With no continuum to take it up, generate data without one
      if( ct.first == PeakContinuum::OffsetType::NoOffset )
        c.continuum_density = 0.0;
      check_case( c, sm_deriv_tolerance );
    }
  }
}//LinearSolveDerivativesEveryContinuum


BOOST_AUTO_TEST_CASE( LinearSolveDerivativesEverySkew )
{
  struct SkewCase
  {
    PeakDef::SkewType type;
    const char *name;
    vector<double> pars;
  };
  const vector<SkewCase> skews{
    { PeakDef::SkewType::Bortel, "Bortel", { 0.6 } },
    { PeakDef::SkewType::GaussExp, "GaussExp", { 1.2 } },
    { PeakDef::SkewType::CrystalBall, "CrystalBall", { 1.2, 3.0 } },
    { PeakDef::SkewType::ExpGaussExp, "ExpGaussExp", { 1.2, 1.8 } },
    { PeakDef::SkewType::DoubleSidedCrystalBall, "DoubleSidedCrystalBall", { 1.0, 3.0, 2.0, 6.0 } },
    { PeakDef::SkewType::GaussPlusBortel, "GaussPlusBortel", { 0.3, 1.0 } },
    { PeakDef::SkewType::DoubleBortel, "DoubleBortel", { 0.4, 1.5, 0.2 } },
    { PeakDef::SkewType::VoigtPlusBortel, "VoigtPlusBortel", { 0.15, 0.2, 0.8 } },
    { PeakDef::SkewType::GadrasGeneric, "GadrasGeneric", { 8.0, 2.0, 0.3, 0.2, 1.0, 1.5 } },
    { PeakDef::SkewType::GadrasCZT, "GadrasCZT", { 8.0, 2.0, 0.3, 0.2, 1.0, 1.5 } }
  };

  for( const SkewCase &skew : skews )
  {
    for( const PeakContinuum::OffsetType cont : { PeakContinuum::OffsetType::Linear,
                                                  PeakContinuum::OffsetType::FlatStepCDF } )
    {
      SolveCase c;
      c.name = string(skew.name) + ((cont == PeakContinuum::OffsetType::Linear) ? " Linear" : " FlatStepCDF");
      c.cont_type = cont;
      c.skew_type = skew.type;
      c.skew_pars = skew.pars;
      check_case( c, sm_deriv_tolerance );
    }
  }
}//LinearSolveDerivativesEverySkew


BOOST_AUTO_TEST_CASE( LinearSolveDerivativesFixedAmplitudePeak )
{
  for( const PeakContinuum::OffsetType cont : { PeakContinuum::OffsetType::Linear,
                                                PeakContinuum::OffsetType::LinearStep,
                                                PeakContinuum::OffsetType::LinearStepCDF } )
  {
    for( const bool weighted : { false, true } )
    {
      SolveCase c;
      c.name = string("fixed peak, continuum ") + std::to_string( static_cast<int>(cont) )
               + (weighted ? " weighted" : "");
      c.cont_type = cont;
      c.fixed_peak = true;
      c.weighted = weighted;
      c.skew_type = PeakDef::SkewType::GaussExp;
      c.skew_pars = { 1.4 };
      check_case( c, sm_deriv_tolerance );
    }
  }
}//LinearSolveDerivativesFixedAmplitudePeak


// Two peaks that share a mean and width: identical design-matrix columns at every parameter value.
BOOST_AUTO_TEST_CASE( LinearSolveDerivativesRankDeficient )
{
  for( const bool weighted : { false, true } )
  {
    SolveCase c;
    c.name = string("coincident peaks") + (weighted ? " weighted" : "");
    c.coincident = true;
    c.weighted = weighted;
    check_case( c, sm_deriv_tolerance );
  }
}//LinearSolveDerivativesRankDeficient


/** A design matrix and data that are smooth functions of three parameters `t`; `kind`:
 0: full column rank, with two leading columns that do not depend on `t`;
 1: rank deficient, with one column a multiple of another, by a factor depending on `t`;
 2: fewer rows than columns.
 Rank deficiency like that of the coincident peaks above does not test the solve's `(I - A^+ A)`
 term: identical columns, with identical derivatives, make it zero.  These two kinds do not.
 */
template<typename T>
void lls_test_problem( const int kind, const vector<T> &t, Eigen::MatrixX<T> &A, Eigen::VectorX<T> &y )
{
  using std::exp;
  using std::sin;
  using std::cos;

  if( kind == 2 )
  {
    A.resize( 3, 5 );
    y.resize( 3 );
    for( int row = 0; row < 3; ++row )
    {
      for( int col = 0; col < 5; ++col )
        A(row,col) = sin( (row + 1.0)*t[0] + static_cast<double>(col)*t[1] ) + ((row == col) ? t[2] : T(0.0));
      y(row) = cos( static_cast<double>(row)*t[2] ) + T( 1.0 + row );
    }
    return;
  }//if( fewer rows than columns )

  const int nrow = 40;
  A.resize( nrow, 3 );
  y.resize( nrow );
  for( int row = 0; row < nrow; ++row )
  {
    const double x = -4.0 + 0.2*row;
    const T z = (x - t[0]) / t[1];
    const T gauss = exp( -0.5*z*z );
    A(row,0) = T( 1.0 );
    if( kind == 0 )
    {
      A(row,1) = T( x );
      A(row,2) = gauss;
      const T z2 = (x - t[0] - 0.3) / t[1];
      y(row) = 5.0 + 0.2*x + 30.0*exp( -0.5*z2*z2 ) + t[2]*sin( x );
    }else
    {
      A(row,1) = gauss;
      A(row,2) = (2.0 + t[2]) * gauss;
      y(row) = T( 5.0 + 30.0*std::exp( -0.5*(x - 0.3)*(x - 0.3) ) + 0.1*std::cos( 3.0*x ) );
    }
  }//for( loop over rows )
}//lls_test_problem(...)


// `PeakFit::lls_solve` on its own: Jet values against the double solve, and Jet derivatives against
//  central finite differences of it - for full rank, rank-deficient, and under-determined problems.
BOOST_AUTO_TEST_CASE( LinearSolveDerivativesDirect )
{
  const vector<double> t0{ 0.2, 1.1, 0.7 };

  for( const int kind : { 0, 1, 2 } )
  {
    BOOST_TEST_CONTEXT( "problem kind " << kind )
    {
      vector<Jet> t_jet( t0.size() );
      for( size_t i = 0; i < t0.size(); ++i )
        t_jet[i] = Jet( t0[i], static_cast<int>(i) );

      Eigen::MatrixX<Jet> A_jet;
      Eigen::VectorX<Jet> y_jet;
      lls_test_problem( kind, t_jet, A_jet, y_jet );
      const Eigen::VectorX<Jet> c_jet = PeakFit::lls_solve( A_jet, y_jet );

      Eigen::MatrixXd A;
      Eigen::VectorXd y;
      lls_test_problem( kind, t0, A, y );
      const Eigen::VectorXd c = PeakFit::lls_solve( A, y );
      BOOST_REQUIRE_EQUAL( c.size(), c_jet.size() );

      if( kind == 0 )
      {
        // Saying the two leading columns are constant must not change anything
        const Eigen::VectorX<Jet> c_const = PeakFit::lls_solve( A_jet, y_jet, Eigen::Index(2) );
        for( Eigen::Index i = 0; i < c.size(); ++i )
        {
          BOOST_CHECK_SMALL( fabs( c_const(i).a - c_jet(i).a ), 1.0E-12 );
          for( size_t j = 0; j < t0.size(); ++j )
            BOOST_CHECK_SMALL( fabs( c_const(i).v[j] - c_jet(i).v[j] ), 1.0E-9 );
        }
      }//if( kind == 0 )

      double max_deriv = 0.0;
      vector<vector<double>> fd( t0.size(), vector<double>( static_cast<size_t>(c.size()), 0.0 ) );
      for( size_t j = 0; j < t0.size(); ++j )
      {
        const double h = 1.0E-5 * std::max( 1.0, fabs( t0[j] ) );
        vector<double> t_up = t0, t_down = t0;
        t_up[j] += h;
        t_down[j] -= h;
        lls_test_problem( kind, t_up, A, y );
        const Eigen::VectorXd c_up = PeakFit::lls_solve( A, y );
        lls_test_problem( kind, t_down, A, y );
        const Eigen::VectorXd c_down = PeakFit::lls_solve( A, y );
        for( Eigen::Index i = 0; i < c.size(); ++i )
        {
          fd[j][i] = (c_up(i) - c_down(i)) / (2.0*h);
          max_deriv = std::max( max_deriv, fabs( fd[j][i] ) );
        }
      }//for( loop over parameters )

      BOOST_REQUIRE( max_deriv > 0.0 );
      for( Eigen::Index i = 0; i < c.size(); ++i )
      {
        BOOST_CHECK_SMALL( fabs( c_jet(i).a - c(i) ), 1.0E-12 * std::max( 1.0, fabs( c(i) ) ) );
        for( size_t j = 0; j < t0.size(); ++j )
        {
          BOOST_CHECK_MESSAGE( fabs( c_jet(i).v[j] - fd[j][i] ) <= 1.0E-6*max_deriv,
                               "dc" << i << "/dt" << j << ": Jet " << c_jet(i).v[j]
                               << ", finite difference " << fd[j][i] );
        }
      }
    }//BOOST_TEST_CONTEXT
  }//for( loop over problem kinds )
}//LinearSolveDerivativesDirect


// A single peak, so a constant continuum under a single peak etc. are covered too.
BOOST_AUTO_TEST_CASE( LinearSolveDerivativesSinglePeak )
{
  for( const PeakContinuum::OffsetType cont : { PeakContinuum::OffsetType::Constant,
                                                PeakContinuum::OffsetType::Linear,
                                                PeakContinuum::OffsetType::Quadratic,
                                                PeakContinuum::OffsetType::BiLinearStepCDF } )
  {
    SolveCase c;
    c.name = "single peak, continuum " + std::to_string( static_cast<int>(cont) );
    c.cont_type = cont;
    c.num_fit_peaks = 1;
    check_case( c, sm_deriv_tolerance );
  }
}//LinearSolveDerivativesSinglePeak



// With amplitudes not allowed to be negative: a peak where the data has a dip gets no amplitude, and
//  the rest of the solution is that of the fit without it; and nothing changes when no amplitude
//  would have been negative.
BOOST_AUTO_TEST_CASE( LinearSolveNonNegativeAmplitudes )
{
  const vector<float> energies = channel_energies();

  for( const bool weighted : { false, true } )
  {
    for( const PeakContinuum::OffsetType cont : { PeakContinuum::OffsetType::Linear,
                                                  PeakContinuum::OffsetType::FlatStepCDF } )
    {
      SolveCase c;
      c.name = string("non-negative, dip at second peak") + (weighted ? ", weighted" : "")
               + ", continuum " + std::to_string( static_cast<int>(cont) );
      c.cont_type = cont;
      c.weighted = weighted;
      c.dip_at_second_peak = true;

      const vector<float> data = make_data( c, energies );
      const vector<double> pars = starting_parameters( c );

      // Left to itself, the second peak fits the dip
      const SolveOutput<double> free = solve<double>( c, pars, energies, data );
      BOOST_REQUIRE_EQUAL( free.amplitudes.size(), 2 );
      BOOST_REQUIRE_MESSAGE( free.amplitudes[1] < 0.0, c.name << ": the unconstrained amplitude, "
                             << free.amplitudes[1] << ", was to be negative" );

      c.nonneg_amplitudes = true;
      const SolveOutput<double> held = solve<double>( c, pars, energies, data );
      BOOST_REQUIRE_EQUAL( held.amplitudes.size(), 2 );
      BOOST_CHECK_EQUAL( held.amplitudes[1], 0.0 );
      BOOST_CHECK( held.amplitudes[0] > 0.0 );

      // The same as fitting only the first peak (the step coefficients come after the peaks)
      SolveCase single = c;
      single.num_fit_peaks = 1;
      vector<double> single_pars( begin(pars), begin(pars) + 2 );
      single_pars.insert( end(single_pars), begin(pars) + 4, end(pars) );
      const SolveOutput<double> one = solve<double>( single, single_pars, energies, data );
      BOOST_CHECK_CLOSE( held.amplitudes[0], one.amplitudes[0], 1.0E-8 );
      for( size_t i = 0; i < one.continuum.size(); ++i )
        BOOST_CHECK_CLOSE( held.continuum[i], one.continuum[i], 1.0E-7 );
      for( size_t i = 0; i < one.counts.size(); ++i )
        BOOST_CHECK_CLOSE( held.counts[i], one.counts[i], 1.0E-7 );

      // And the derivatives are those of that solution
      check_case( c, sm_deriv_tolerance );
    }//for( continuum types )

    // No amplitude negative: the constraint changes nothing
    SolveCase c;
    c.name = string("non-negative, nothing to hold") + (weighted ? ", weighted" : "");
    c.weighted = weighted;
    const vector<float> data = make_data( c, energies );
    const vector<double> pars = starting_parameters( c );
    const SolveOutput<double> free = solve<double>( c, pars, energies, data );
    c.nonneg_amplitudes = true;
    const SolveOutput<double> held = solve<double>( c, pars, energies, data );
    BOOST_REQUIRE_EQUAL( free.amplitudes.size(), held.amplitudes.size() );
    for( size_t i = 0; i < free.amplitudes.size(); ++i )
      BOOST_CHECK_EQUAL( free.amplitudes[i], held.amplitudes[i] );
    for( size_t i = 0; i < free.counts.size(); ++i )
      BOOST_CHECK_EQUAL( free.counts[i], held.counts[i] );
  }//for( weighted )
}//LinearSolveNonNegativeAmplitudes


// `PeakFit::lls_solve_nonneg` against every way of holding some of the non-negative coefficients at
//  zero (the constrained minimum is the best of those whose solution has the rest non-negative), on
//  random problems, including ones with fewer rows than columns; and its Jet values against its double.
BOOST_AUTO_TEST_CASE( LinearSolveNonNegativeBruteForce )
{
  std::mt19937 rng( 20261126 );
  std::normal_distribution<double> normal( 0.0, 1.0 );
  std::uniform_int_distribution<int> num_free_dist( 0, 3 ), num_nonneg_dist( 1, 5 ), nrow_dist( 2, 14 );

  const auto sum_sq_resid = []( const Eigen::MatrixXd &A, const Eigen::VectorXd &y, const Eigen::VectorXd &c ){
    return (y - A*c).squaredNorm();
  };

  size_t num_with_held = 0;
  for( int trial = 0; trial < 4000; ++trial )
  {
    const Eigen::Index num_free = num_free_dist( rng ), num_nonneg = num_nonneg_dist( rng );
    const Eigen::Index ncol = num_free + num_nonneg, nrow = nrow_dist( rng );

    Eigen::MatrixXd A( nrow, ncol );
    Eigen::VectorXd y( nrow );
    for( Eigen::Index row = 0; row < nrow; ++row )
    {
      y(row) = normal( rng );
      for( Eigen::Index col = 0; col < ncol; ++col )
        A(row,col) = normal( rng );
    }

    // Now and then, two columns the same - rank deficient
    if( (ncol >= 2) && ((trial % 7) == 0) )
      A.col( ncol - 1 ) = A.col( ncol - 2 );

    const Eigen::VectorXd c = PeakFit::lls_solve_nonneg( A, y, num_nonneg );
    BOOST_REQUIRE_EQUAL( c.size(), ncol );

    bool any_held = false;
    for( Eigen::Index col = ncol - num_nonneg; col < ncol; ++col )
    {
      BOOST_CHECK_GE( c(col), 0.0 );
      any_held |= (c(col) == 0.0);
    }
    num_with_held += any_held ? 1 : 0;

    double best = std::numeric_limits<double>::infinity();
    for( unsigned int mask = 0; mask < (1u << num_nonneg); ++mask )
    {
      vector<Eigen::Index> cols;
      for( Eigen::Index col = 0; col < ncol; ++col )
      {
        if( (col < num_free) || (mask & (1u << (col - num_free))) )
          cols.push_back( col );
      }

      Eigen::MatrixXd A_sub( nrow, static_cast<Eigen::Index>( cols.size() ) );
      for( size_t i = 0; i < cols.size(); ++i )
        A_sub.col( static_cast<Eigen::Index>(i) ) = A.col( cols[i] );
      const Eigen::VectorXd c_sub = cols.empty() ? Eigen::VectorXd() : PeakFit::lls_solve( A_sub, y );

      Eigen::VectorXd candidate = Eigen::VectorXd::Zero( ncol );
      bool feasible = true;
      for( size_t i = 0; i < cols.size(); ++i )
      {
        candidate( cols[i] ) = c_sub( static_cast<Eigen::Index>(i) );
        feasible = feasible && ((cols[i] < num_free) || (c_sub( static_cast<Eigen::Index>(i) ) >= -1.0E-12));
      }

      if( feasible )
        best = std::min( best, sum_sq_resid( A, y, candidate ) );
    }//for( loop over which columns are held )

    const double found = sum_sq_resid( A, y, c );
    BOOST_CHECK_MESSAGE( found <= best + 1.0E-9*std::max( 1.0, best ),
                         "trial " << trial << " (" << nrow << "x" << ncol << ", " << num_nonneg
                         << " non-negative): sum of squares " << found << ", minimum " << best );

    // The Jet solve gives the same values
    const Eigen::MatrixX<Jet> A_jet = A.cast<Jet>();
    const Eigen::VectorX<Jet> y_jet = y.cast<Jet>();
    const Eigen::VectorX<Jet> c_jet = PeakFit::lls_solve_nonneg( A_jet, y_jet, num_nonneg );
    for( Eigen::Index col = 0; col < ncol; ++col )
      BOOST_CHECK_SMALL( fabs( c_jet(col).a - c(col) ), 1.0E-9 * std::max( 1.0, fabs( c(col) ) ) );
  }//for( loop over trials )

  // Most of the problems have a coefficient held, so the active-set search is what was tested
  BOOST_CHECK_GT( num_with_held, 2000 );
}//LinearSolveNonNegativeBruteForce

/** The derivatives the peak shapes give a `ceres::Jet` - with respect to the mean, the width, and
 each skew parameter - against finite differences of the same shapes evaluated with `double`, for
 every skew type; at each skew parameter's starting value, and with each, in turn, on its lower and
 upper limits (where a fit often puts them, and where only a one-sided difference can be taken).
 */
BOOST_AUTO_TEST_CASE( PeakShapeDerivatives )
{
  const vector<float> energies = channel_energies();
  const double mean = 97.3, sigma = 1.1;

  const auto shape = [&energies]( const PeakDef::SkewType type, const double m, const double s,
                                  const vector<double> &skew ) -> vector<double> {
    vector<double> counts( sm_nbin, 0.0 );
    PeakDists::photopeak_function_integral<double>( m, s, 1.0, type, skew.data(), sm_nbin, energies.data(), counts.data() );
    return counts;
  };

  const PeakDef::SkewType types[] = { PeakDef::SkewType::NoSkew, PeakDef::SkewType::Bortel,
    PeakDef::SkewType::GaussExp, PeakDef::SkewType::CrystalBall, PeakDef::SkewType::ExpGaussExp,
    PeakDef::SkewType::DoubleSidedCrystalBall, PeakDef::SkewType::VoigtPlusBortel,
    PeakDef::SkewType::GaussPlusBortel, PeakDef::SkewType::DoubleBortel,
    PeakDef::SkewType::GadrasGeneric, PeakDef::SkewType::GadrasCZT };

  for( const PeakDef::SkewType type : types )
  {
    const size_t num_skew = PeakDef::num_skew_parameters( type );
    vector<double> lower( num_skew ), upper( num_skew ), start( num_skew );
    for( size_t i = 0; i < num_skew; ++i )
    {
      double step = 0.0;
      const PeakDef::CoefficientType coef
                 = static_cast<PeakDef::CoefficientType>( static_cast<int>(PeakDef::CoefficientType::SkewPar0) + static_cast<int>(i) );
      BOOST_REQUIRE( PeakDef::skew_parameter_range( type, coef, lower[i], upper[i], start[i], step ) );
    }

    // The skew parameter sets to check: all at their starting values, and then each on a limit
    vector<pair<string,vector<double>>> settings( 1, { "start", start } );
    for( size_t i = 0; i < num_skew; ++i )
    {
      vector<double> at_lower = start, at_upper = start;
      at_lower[i] = lower[i];
      at_upper[i] = upper[i];
      settings.push_back( { "par" + to_string(i) + "=lower", at_lower } );
      settings.push_back( { "par" + to_string(i) + "=upper", at_upper } );
    }

    for( const pair<string,vector<double>> &setting : settings )
    {
      const vector<double> &skew = setting.second;
      const string where = string( PeakDef::to_string(type) ) + " " + setting.first;

      // The Jet evaluation: derivative 0 is the mean, 1 the sigma, then the skew parameters
      BOOST_REQUIRE( (2 + num_skew) <= sm_num_deriv );
      vector<Jet> jet_skew( num_skew );
      for( size_t i = 0; i < num_skew; ++i )
        jet_skew[i] = Jet( skew[i], static_cast<int>(2 + i) );
      vector<Jet> jet_counts( sm_nbin, Jet(0.0) );
      PeakDists::photopeak_function_integral<Jet>( Jet(mean, 0), Jet(sigma, 1), Jet(1.0), type, jet_skew.data(),
                                                   sm_nbin, energies.data(), jet_counts.data() );

      const vector<double> counts = shape( type, mean, sigma, skew );
      double max_value_diff = 0.0;
      for( size_t bin = 0; bin < sm_nbin; ++bin )
        max_value_diff = std::max( max_value_diff, fabs(jet_counts[bin].a - counts[bin]) );
      BOOST_CHECK_MESSAGE( max_value_diff < 1.0E-12, where << ": Jet and double values differ by " << max_value_diff );

      for( size_t par = 0; par < (2 + num_skew); ++par )
      {
        // A second-order difference: central, or one sided for a skew parameter on a limit
        const double value = (par == 0) ? mean : ((par == 1) ? sigma : skew[par-2]);
        //  (a step small against the parameter, since some shapes change quickly near a limit -
        //   e.g., a Crystal Ball power law of 1.05 is 0.05 from where the shape diverges)
        const double range = (par < 2) ? 1.0 : (upper[par-2] - lower[par-2]);
        const double h = 1.0E-6 * std::max( fabs(value), 1.0E-2*range );
        const bool on_lower = (par >= 2) && ((value - h) < lower[par-2]);
        const bool on_upper = (par >= 2) && ((value + h) > upper[par-2]);

        const auto at = [&]( const double x ) -> vector<double> {
          vector<double> s = skew;
          if( par >= 2 )
            s[par-2] = x;
          return shape( type, (par == 0) ? x : mean, (par == 1) ? x : sigma, s );
        };

        vector<double> deriv( sm_nbin );
        if( on_lower || on_upper )
        {
          const double dir = on_lower ? 1.0 : -1.0;
          const vector<double> f0 = at( value ), f1 = at( value + dir*h ), f2 = at( value + 2.0*dir*h );
          for( size_t bin = 0; bin < sm_nbin; ++bin )
            deriv[bin] = dir * (-3.0*f0[bin] + 4.0*f1[bin] - f2[bin]) / (2.0*h);
        }else
        {
          const vector<double> fp = at( value + h ), fm = at( value - h );
          for( size_t bin = 0; bin < sm_nbin; ++bin )
            deriv[bin] = (fp[bin] - fm[bin]) / (2.0*h);
        }

        double max_deriv = 0.0, max_diff = 0.0;
        for( size_t bin = 0; bin < sm_nbin; ++bin )
        {
          max_deriv = std::max( max_deriv, fabs(deriv[bin]) );
          max_diff = std::max( max_diff, fabs(jet_counts[bin].v[par] - deriv[bin]) );
        }

        const string par_name = (par == 0) ? string("mean") : ((par == 1) ? string("sigma") : ("skew par " + to_string(par-2)));
        BOOST_CHECK_MESSAGE( max_diff <= (2.0E-5*max_deriv + 1.0E-9),
                             where << ", d/d(" << par_name << "): Jet derivative is off by " << max_diff
                             << " of a largest (finite difference) derivative of " << max_deriv );
      }//for( size_t par = 0; par < (2 + num_skew); ++par )
    }//for( const pair<string,vector<double>> &setting : settings )
  }//for( const PeakDef::SkewType type : types )
}//PeakShapeDerivatives
