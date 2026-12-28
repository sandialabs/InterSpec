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

#include <map>
#include <set>
#include <array>
#include <cmath>
#include <tuple>
#include <cstdio>
#include <limits>
#include <memory>
#include <string>
#include <vector>
#include <cassert>
#include <cstdint>
#include <cstring>
#include <fstream>
#include <numeric>
#include <algorithm>
#include <stdexcept>
#include <functional>

#include "Eigen/Dense"

#include "SpecUtils/SpecFile.h"
#include "SpecUtils/Filesystem.h"
#include "SpecUtils/EnergyCalibration.h"

#include "SandiaDecay/SandiaDecay.h"

#include "InterSpec/PeakDef.h"
#include "InterSpec/SceneFit.h"
#include "InterSpec/InterSpec.h"
#include "InterSpec/PhysicalUnits.h"
#include "InterSpec/ReactionGamma.h"
#include "InterSpec/JointPeakPlanner.h"
#include "InterSpec/DecayDataBaseServer.h"
#include "InterSpec/MassAttenuationTool.h"
#include "InterSpec/FitPeaksForNuclides.h"
#include "InterSpec/DetectorPeakResponse.h"

using namespace std;

using Eigen::MatrixXd;
using Eigen::VectorXd;

namespace
{
using SceneFit::Options;
using SceneFit::detail::Input;
using SceneFit::detail::Source;
using SceneFit::detail::Photon;
using SceneFit::detail::SearchPeak;

const double sk_fwhm_per_sigma = 2.354820045;

// ---- What the model may do.  Lengths are in units of the resolution; fractions are one standard deviation ----

/** The continuum's Gaussian-process deviation from the scenes: (fraction of the continuum, correlation length). */
const array<pair<double,double>,3> sk_continuum_deviation{ { {0.03,1.5}, {0.06,4.0}, {0.2,12.0} } };
/** How far a line's area may leave what its scenes predict, and the scenes' own amounts in the loosened fit. */
const double sk_line_spread = 0.3, sk_scene_spread = 0.02;
/** Priors of ln(width) = a0 + a1 x + a2 x^2 and of the lines' shift (b0 + b1 x) FWHM, x = ln( E / 300 keV ). */
const array<double,5> sk_shape_sigma{ { 0.25, 0.15, 0.05, 0.15, 0.05 } };
/** How far (FWHM) a peak found in the background record may be from where it was first seen. */
const double sk_found_line_shift = 0.1;
/** Low-energy tail: its lengths in FWHM, and the prior of the fraction of a peak in each. */
const array<double,2> sk_tail_length{ { 0.4, 1.2 } };
const double sk_tail_sigma = 0.12, sk_max_tail = 0.7;
/** Relative error allowed under the lines, whose shape is only roughly known: tied fit, loosened fit. */
const double sk_tied_shape_error = 0.05, sk_loose_shape_error = 0.03;
/** Search peaks at this z measure the resolution: one narrower than the starting curve says the curve is too wide (a
 fit that starts much too wide gives the lines no area, and then has nothing to correct the width by); a wider one says
 nothing, it may be a blend. */
const double sk_width_z = 10.0, sk_min_width_scale = 0.2;
/** Some detectors' widths do not grow with energy like their class's: an H3D CZT is four times narrower than its class
 at 150 keV, and half again as wide at 2.6 MeV.  When this many plain peaks of a single line are this much wider (ratio) than
 the fit has them, it starts anew from a curve through the widths of all such peaks: with too narrow lines the continuum's
 deviation takes the peaks' sides, and the fit's quality does not tell. */
const size_t sk_min_wide_peaks = 2;
const double sk_wide_peak = 1.25;
/** A peak is of a single line if others within its FWHM have no more than this fraction of its area, and it is above this
 energy (keV): below, it may be of x-rays, close together, of a material the fit does not know. */
const double sk_single_line = 0.1, sk_min_single_line_energy = 120.0;
/** Priors of ln( width / the class's ) of any one, and of its change over a factor e in energy; how well (relative) a peak
 tells it; and what the fit may add to the curve, as sk_shape_sigma. */
const double sk_width_sigma = 1.0, sk_width_step = 0.7, sk_width_error = 0.1;
const array<double,3> sk_seen_width_sigma{ { 0.1, 0.05, 0.02 } };
/** Lines of one source closer than this share one area. */
const double sk_group_separation = 0.75;
/** A line is reported at this presence z, and when its area is this many times the data's own uncertainty. */
const double sk_present_z = 3.0, sk_visible_z = 3.0;
/** A line this much of its source's strongest (bare) is a strong one. */
const double sk_strong_line = 0.15;
/** Counts of the smallest line reported. */
const double sk_min_line_area = 5.0;
/** With more requested sources than this, a coarse fit first sorts out which matter. */
const size_t sk_many_sources = 4;
/** Lines of different sources closer than this (FWHM) are one peak. */
const double sk_same_place_fwhm = 0.5;
/** Presence is tested exactly (refit without the line) between these approximate z. */
const double sk_exact_z_low = 1.5, sk_exact_z_high = 7.0;
/** Hidden sources: how many to look for, and the gain in fit quality, per unit misfit, for one to be accepted (true hidden
 nuclides gave 190 and more, false ones 58 and less); an anonymous line must do this much better than a nuclide. */
const size_t sk_max_hidden = 3, sk_max_candidates = 6;
const double sk_hidden_gain = 100.0, sk_anonymous_handicap = 4.0;
/** Mean squared deviation (over the variance, which includes 3 % of the counts) of a fit that is clearly wrong. */
const double sk_clear_misfit = 4.0;
/** A requested nuclide's support (loss of fit quality without it, per unit misfit): absent ones gave 27 and less,
 present ones hundreds and more; an isotope of a supported nuclide's element needs less.  Clearly negative: the fit
 with the nuclide is stuck, which says nothing about the nuclide. */
const double sk_min_support = 30.0, sk_min_isotope_support = 9.0, sk_stuck_support = -5.0;
/** A line this significant (z squared, per unit misfit) that no other source has near it proves its nuclide without
 the test, which takes as many fits as there are nuclides. */
const double sk_sure_support = 4.0*sk_min_support;

/** The energy scale may be curved: right at 600 keV, real scintillators read -1 to +3 % off at 2.6 MeV.  Lines this plain are
 paired with search peaks this plain, up to this far off (FWHM; fraction of the energy); a curve is tried if one of them is
 this far (FWHM) from where the fit has it, ... */
const double sk_curve_min_z = 8.0, sk_curve_max_fwhm = 2.0, sk_curve_max_fraction = 0.04, sk_curve_min_miss = 0.25;
/** ... and used if it gains this much fit quality, per unit misfit: real curved scales gained 40 to 300; of 2105 simulated
 spectra, on scales that are right, 9 gained this much (by curves of 0.3 %, or 1.6 % at an x-ray blend: a better start). */
const double sk_curve_gain = 35.0;
/** Priors of the deviation from the scale as calibrated (fractions of the energy): of any one, and of its change over a
 factor e in energy; and how well (FWHM; fraction) a peak tells it. */
const double sk_curve_sigma = 0.03, sk_curve_step = 0.015, sk_curve_peak_fwhm = 0.1, sk_curve_peak_fraction = 0.002;
/** A curve that puts a line this far (FWHM) off is worth telling the user. */
const double sk_curve_worth_a_note = 0.25;
/** Lines of the background record (keV) that no common peak is close to. */
const array<double,3> sk_curve_background_lines{ { 1460.8, 1764.5, 2614.5 } };

/** The tabulated responses end just above this. */
const double sk_max_energy = 3000.0;

/** A line that is not reported is handed over for the refit of a reported one beside it: at this z, and this far from
 it (FWHM).  A line of the background closer than that is under the peak, and part of it. */
const double sk_neighbor_z = 5.0, sk_neighbor_min_fwhm = 0.3, sk_neighbor_max_fwhm = 2.0;

/** Common background lines (keV): fit in the background record, and held there under the foreground. */
const array<double,23> sk_background_lines{ { 74.97, 84.9, 92.6, 186.1, 238.6, 295.2, 338.3, 351.9, 511.0, 583.2, 609.3,
  727.3, 768.4, 911.2, 969.0, 1120.3, 1238.1, 1377.7, 1460.8, 1729.6, 1764.5, 2204.2, 2614.5 } };
/** The crystal's own radioactivity, LaBr3. */
const array<double,2> sk_labr_self_lines{ { 37.4, 1472.0 } };
/** What La138 inside the crystal shows of its 1435.8 keV line (keV, share): never alone, but with what its electron capture
 leaves in the Ba atom, 37.4 keV (a K hole) or about 5 (others).  Together a peak where K40 has one, but a third wider. */
const array<pair<double,double>,2> sk_labr_own_pair{ { {1440.3,0.36}, {1472.0,0.64} } };

// ---- Small numerical helpers ----

/** Linear interpolation of (xs, ys), held flat beyond the ends. */
double interp( const double x, const double * const xs, const double * const ys, const size_t n )
{
  assert( n >= 1 );
  if( !(x > xs[0]) )
    return ys[0];
  if( x >= xs[n-1] )
    return ys[n-1];
  const size_t i = static_cast<size_t>( std::upper_bound( xs, xs + n, x ) - xs );
  const double t = (x - xs[i-1]) / (xs[i] - xs[i-1]);
  return ys[i-1] + t*(ys[i] - ys[i-1]);
}

double interp( const double x, const vector<double> &xs, const vector<double> &ys )
{
  assert( xs.size() == ys.size() );
  return interp( x, xs.data(), ys.data(), xs.size() );
}

vector<double> geometric_grid( const double lower, const double upper, const size_t n )
{
  vector<double> g( n );
  for( size_t i = 0; i < n; ++i )
    g[i] = std::exp( std::log( lower ) + (std::log( upper ) - std::log( lower ))*i/(n - 1.0) );
  g.front() = lower;
  g.back() = upper;
  return g;
}

vector<double> geometric_centers( const vector<double> &edges )
{
  vector<double> c( edges.size() - 1 );
  for( size_t i = 0; i < c.size(); ++i )
    c[i] = std::sqrt( edges[i]*edges[i+1] );
  return c;
}

/** Bin integrals of a unit Gaussian, times `scale`, added to `out` (edges.size() - 1 values). */
void add_gaussian( const vector<double> &edges, const double mean, const double fwhm, const double scale,
                   double * const out )
{
  // Beyond 9 in the error function's argument it is -1 or 1 to double precision
  const double k = sk_fwhm_per_sigma / (std::sqrt( 2.0 ) * fwhm);
  const size_t above = static_cast<size_t>( std::upper_bound( begin(edges), end(edges), mean - 9.0/k ) - begin(edges) );
  if( above >= edges.size() )
    return;
  size_t i = above ? above - 1 : 0;
  double prev = std::erf( std::max( -9.0, (edges[i] - mean)*k ) );
  for( ; ((i + 1) < edges.size()) && (prev < 1.0); ++i )
  {
    const double next = std::erf( std::min( 9.0, (edges[i+1] - mean)*k ) );
    out[i] += 0.5*scale*(next - prev);
    prev = next;
  }
}

/** Density at `d` of a unit Gaussian with a one-sided exponential (decay length `tau`, to lower energies) folded in. */
double tailed_gaussian( const double d, const double sigma, const double tau )
{
  const double root2 = std::sqrt( 2.0 );
  return std::exp( std::min( d/tau + 0.5*std::pow( sigma/tau, 2 ), 60.0 ) )
         * std::erfc( d/(root2*sigma) + sigma/(root2*tau) ) / (2.0*tau);
}

/** The Gaussian to draw for a peak with a tail: same position and width at half maximum (in FWHM of the peak's Gaussian
 core), and same height, which makes `area` of the peak's. */
struct DrawnPeak
{
  double center = 0.0, width = 1.0, area = 1.0;
};//struct DrawnPeak

DrawnPeak drawn_peak( const array<double,2> &tail )
{
  const double sigma = 1.0/sk_fwhm_per_sigma, step = 0.005;
  vector<double> x, y;
  for( double d = -5.0; d < 1.5; d += step )
  {
    double density = (1.0 - tail[0] - tail[1]) * std::exp( -0.5*std::pow( d/sigma, 2 ) ) / (std::sqrt( 2.0*PhysicalUnits::pi )*sigma);
    for( size_t k = 0; k < tail.size(); ++k )
      density += (tail[k] > 0.0) ? tail[k]*tailed_gaussian( d, sigma, sk_tail_length[k] ) : 0.0;
    x.push_back( d );
    y.push_back( density );
  }
  const size_t top = std::max_element( begin(y), end(y) ) - begin(y);
  size_t left = top, right = top;
  while( (left > 0) && (y[left] > 0.5*y[top]) )
    --left;
  while( ((right + 1) < y.size()) && (y[right] > 0.5*y[top]) )
    ++right;
  DrawnPeak drawn;
  drawn.center = 0.5*(x[left] + x[right]);
  drawn.width = std::max( 1.0, x[right] - x[left] - step );
  drawn.area = std::min( 1.0, y[top] * drawn.width * std::sqrt( 2.0*PhysicalUnits::pi ) / sk_fwhm_per_sigma );
  return drawn;
}

/** The coordinate u with du = dE / width(E), 0 at energies.front(). */
vector<double> warp( const vector<double> &energies, const function<double(double)> &width )
{
  const size_t npoint = 4000;
  vector<double> g( npoint ), c( npoint, 0.0 );
  double prev = 0.0;
  for( size_t i = 0; i < npoint; ++i )
  {
    g[i] = energies.front() + (energies.back() - energies.front())*i/(npoint - 1.0);
    const double inv = 1.0 / width( g[i] );
    if( i )
      c[i] = c[i-1] + 0.5*(inv + prev)*(g[i] - g[i-1]);
    prev = inv;
  }
  vector<double> u( energies.size() );
  for( size_t i = 0; i < u.size(); ++i )
    u[i] = interp( energies[i], g, c );
  return u;
}

VectorXd smoothed( const VectorXd &y )
{
  const Eigen::Index n = y.size();
  const array<double,5> k{ { 0.1, 0.2, 0.4, 0.2, 0.1 } };
  VectorXd s = VectorXd::Zero( n );
  for( Eigen::Index i = 0; i < n; ++i )
  {
    for( int d = -2; d <= 2; ++d )
      s[i] += k[d+2]*y[ std::min( n - 1, std::max( Eigen::Index(0), i + d ) ) ];
  }
  return s;
}

MatrixXd submatrix( const MatrixXd &A, const vector<int> &rows, const vector<int> &cols )
{
  MatrixXd s( rows.size(), cols.size() );
  for( size_t j = 0; j < cols.size(); ++j )
  {
    for( size_t i = 0; i < rows.size(); ++i )
      s(i,j) = A( rows[i], cols[j] );
  }
  return s;
}

VectorXd subvector( const VectorXd &v, const vector<int> &rows )
{
  VectorXd s( rows.size() );
  for( size_t i = 0; i < rows.size(); ++i )
    s[i] = v[rows[i]];
  return s;
}


// ---- Non-negative quadratic programs ----

/** min 1/2 x'Ax - b'x with x_i >= 0 where nonneg[i]. */
class NonNegQp
{
public:
  /** `guess` (may be empty): the entries expected to be positive. */
  static VectorXd solve( const MatrixXd &A, const VectorXd &b, const vector<char> &nonneg, const vector<char> &guess )
  {
    // On unit-diagonal variables, so that tolerances mean something
    const Eigen::Index n = b.size();
    if( !n )
      return VectorXd();
    const VectorXd d = A.diagonal().cwiseMax( 1.0E-300 ).cwiseSqrt().cwiseInverse();
    const MatrixXd S = d.asDiagonal() * A * d.asDiagonal();
    const VectorXd r = d.cwiseProduct( b );
    if( !S.allFinite() || !r.allFinite() )
      throw std::runtime_error( "SceneFit: the normal equations are not finite" );
    VectorXd x;
    if( guess.empty() || !pivot( S, r, nonneg, guess, x ) )
      x = lawson_hanson( S, r, nonneg );
    for( Eigen::Index i = 0; i < n; ++i )
    {
      if( nonneg[i] )
        x[i] = std::max( x[i], 0.0 );
    }
    return x.cwiseProduct( d );
  }//solve(...)

private:
  static constexpr double sk_ridge = 1.0E-10;

  /** Cholesky solve, with as much added to the (unit) diagonal as it takes. */
  static VectorXd positive_solve( MatrixXd A, const VectorXd &b )
  {
    double ridge = sk_ridge;
    A.diagonal().array() += ridge;
    while( true )
    {
      const Eigen::LLT<MatrixXd> llt( A );
      if( llt.info() == Eigen::Success )
        return llt.solve( b );
      if( ridge > 1.0 )
        throw std::runtime_error( "SceneFit: the normal equations are not positive definite" );
      A.diagonal().array() += 99.0*ridge;
      ridge *= 100.0;
    }
  }

  /** Block principal pivoting from a guess of the positive entries; false if it does not settle quickly. */
  static bool pivot( const MatrixXd &A, const VectorXd &b, const vector<char> &nonneg, const vector<char> &guess, VectorXd &x )
  {
    const int n = static_cast<int>( b.size() );
    vector<char> free_set( guess );
    for( int i = 0; i < n; ++i )
      free_set[i] = free_set[i] || !nonneg[i];
    int best = n + 1, tries = 3;
    const double dual_tol = 1.0E-9 * b.cwiseAbs().maxCoeff();
    for( int iter = 0; iter < 25; ++iter )
    {
      vector<int> I;
      for( int i = 0; i < n; ++i )
      {
        if( free_set[i] )
          I.push_back( i );
      }
      x = VectorXd::Zero( n );
      if( !I.empty() )
      {
        MatrixXd H = submatrix( A, I, I );
        H.diagonal().array() += sk_ridge;
        const Eigen::LLT<MatrixXd> llt( H );
        if( llt.info() != Eigen::Success )
          return false;
        const VectorXd xi = llt.solve( subvector( b, I ) );
        for( size_t k = 0; k < I.size(); ++k )
          x[I[k]] = xi[k];
      }
      const VectorXd y = A*x - b;
      const double primal_tol = 1.0E-9 * x.cwiseAbs().maxCoeff();
      vector<int> bad;
      for( int i = 0; i < n; ++i )
      {
        if( free_set[i] ? (nonneg[i] && (x[i] < -primal_tol)) : (y[i] < -dual_tol) )
          bad.push_back( i );
      }
      if( bad.empty() )
        return true;
      if( static_cast<int>( bad.size() ) < best )
      {
        best = static_cast<int>( bad.size() );
        tries = 3;
      }else if( tries > 0 )
      {
        --tries;
      }else
      {
        bad = { bad.back() };   // one at a time: slow, but can not cycle
      }
      for( const int i : bad )
        free_set[i] = !free_set[i];
    }//for( iterations )
    return false;
  }//pivot(...)

  /** The free entries are eliminated, then Lawson and Hanson's active set on the rest. */
  static VectorXd lawson_hanson( const MatrixXd &A, const VectorXd &b, const vector<char> &nonneg )
  {
    vector<int> I, J;
    for( int i = 0; i < static_cast<int>( b.size() ); ++i )
      (nonneg[i] ? I : J).push_back( i );
    VectorXd x = VectorXd::Zero( b.size() );
    MatrixXd S = submatrix( A, I, I ), Q;
    VectorXd r = subvector( b, I ), q;
    if( !J.empty() )
    {
      MatrixXd Ajj = submatrix( A, J, J );
      double ridge = sk_ridge;
      Ajj.diagonal().array() += ridge;
      Eigen::LLT<MatrixXd> llt( Ajj );
      while( llt.info() != Eigen::Success )
      {
        if( ridge > 1.0 )
          throw std::runtime_error( "SceneFit: the normal equations are not positive definite" );
        Ajj.diagonal().array() += 99.0*ridge;
        ridge *= 100.0;
        llt.compute( Ajj );
      }
      const MatrixXd Aji = submatrix( A, J, I );
      Q = llt.solve( Aji );
      q = llt.solve( subvector( b, J ) );
      S -= Aji.transpose() * Q;
      r -= Aji.transpose() * q;
      S = (0.5*(S + S.transpose())).eval();
    }

    const int m = static_cast<int>( I.size() );
    VectorXd z = VectorXd::Zero( m );
    vector<char> passive( m, 0 );
    S.diagonal().array() += sk_ridge;
    const double tol = m ? 1.0E-10 * std::max( r.cwiseAbs().maxCoeff(), 1.0E-300 ) : 0.0;
    const auto solve_passive = [&]() -> VectorXd {
      vector<int> P;
      for( int i = 0; i < m; ++i )
      {
        if( passive[i] )
          P.push_back( i );
      }
      VectorXd s = VectorXd::Zero( m );
      if( P.empty() )
        return s;
      const VectorXd sp = positive_solve( submatrix( S, P, P ), subvector( r, P ) );
      for( size_t k = 0; k < P.size(); ++k )
        s[P[k]] = sp[k];
      return s;
    };
    vector<char> refused( m, 0 );   // entering gave no positive value: round-off; not until something else changed
    for( int iter = 0; iter < 30*(m + 1); ++iter )
    {
      const VectorXd w = r - S*z;
      int enter = -1;
      for( int i = 0; i < m; ++i )
      {
        if( !passive[i] && !refused[i] && (w[i] > tol) && ((enter < 0) || (w[i] > w[enter])) )
          enter = i;
      }
      if( enter < 0 )
        break;
      passive[enter] = 1;
      VectorXd s = solve_passive();
      if( s[enter] <= 0.0 )
      {
        passive[enter] = 0;
        refused[enter] = 1;
        continue;
      }
      std::fill( begin(refused), end(refused), 0 );
      while( true )
      {
        double alpha = 1.0;
        bool feasible = true;
        for( int i = 0; i < m; ++i )
        {
          if( passive[i] && (s[i] <= 0.0) )
          {
            feasible = false;
            alpha = std::min( alpha, z[i]/(z[i] - s[i]) );
          }
        }
        if( feasible )
          break;
        z += alpha*(s - z);
        for( int i = 0; i < m; ++i )
        {
          if( passive[i] && (z[i] <= 1.0E-15) )
          {
            passive[i] = 0;
            z[i] = 0.0;
          }
        }
        s = solve_passive();
      }//while( stepping back to the boundary )
      z = s;
    }//for( iterations )

    for( int k = 0; k < m; ++k )
      x[I[k]] = z[k];
    if( !J.empty() )
    {
      const VectorXd xj = q - Q*z;
      for( size_t k = 0; k < J.size(); ++k )
        x[J[k]] = xj[k];
    }
    return x;
  }//lawson_hanson(...)
};//class NonNegQp


/** A penalized Poisson fit of mu = offset + X c, with penalty 1/2 (c - mean)' P (c - mean). */
struct PoissonFit
{
  VectorXd coef, model;
  /** X' W X + P at the solution. */
  MatrixXd information;
};//struct PoissonFit

PoissonFit fit_poisson( const VectorXd &y, const MatrixXd &X, const vector<char> &nonneg, const MatrixXd &P,
                        const VectorXd &mean, const VectorXd &offset, const VectorXd * const extra_variance,
                        const VectorXd * const start, const int max_iterations,
                        const shared_ptr<atomic_bool> &cancel )
{
  const Eigen::Index n = X.rows(), k = X.cols();
  const VectorXd none = VectorXd::Zero( n );
  const VectorXd &xvar = extra_variance ? *extra_variance : none;

  const auto objective = [&]( const VectorXd &c, const VectorXd &mu ) -> double {
    double chi2 = 0.0;
    for( Eigen::Index i = 0; i < n; ++i )
    {
      if( extra_variance )
      {
        const double v = std::max( mu[i], 0.5 ) + xvar[i], d = y[i] - mu[i];
        chi2 += d*d/v + std::log( v );
      }else
      {
        const double m = std::max( mu[i], 1.0E-9 );
        chi2 += 2.0*(m - y[i] + ((y[i] > 0.0) ? y[i]*std::log( y[i]/m ) : 0.0));
      }
    }
    const VectorXd r = c - mean;
    return chi2 + r.dot( P*r );
  };
  const auto weights = [&]( const VectorXd &mu ) -> VectorXd {
    return (mu.cwiseMax( 0.3 ) + xvar).cwiseInverse();
  };
  const auto normal_matrix = [&]( const VectorXd &w ) -> MatrixXd {
    const MatrixXd Xw = w.cwiseSqrt().asDiagonal() * X;
    MatrixXd H = MatrixXd::Zero( k, k );
    H.selfadjointView<Eigen::Lower>().rankUpdate( Xw.transpose() );
    H.triangularView<Eigen::StrictlyUpper>() = H.transpose();
    H += P;
    return H;
  };

  PoissonFit fit;
  VectorXd mu;
  vector<char> guess;
  if( start )
  {
    fit.coef = *start;
    mu = (offset + X*fit.coef).cwiseMax( 0.3 );
    guess.resize( k );
    for( Eigen::Index i = 0; i < k; ++i )
      guess[i] = ((fit.coef[i] > 0.0) || !nonneg[i]);
  }else
  {
    mu = y.cwiseMax( 1.0 );
  }

  double obj = std::numeric_limits<double>::infinity();
  for( int iter = 0; iter < max_iterations; ++iter )
  {
    if( cancel && cancel->load() )
      throw std::runtime_error( "cancelled" );
    const VectorXd w = weights( mu );
    const MatrixXd H = normal_matrix( w );
    const VectorXd g = X.transpose() * w.cwiseProduct( y - offset ) + P*mean;
    VectorXd c1 = NonNegQp::solve( H, g, nonneg, guess );
    guess.resize( k );
    for( Eigen::Index i = 0; i < k; ++i )
      guess[i] = ((c1[i] > 0.0) || !nonneg[i]);
    VectorXd m1 = (offset + X*c1).cwiseMax( 1.0E-6 );
    double o1 = objective( c1, m1 );
    if( fit.coef.size() && (o1 > (obj + 1.0E-9)) )
    {
      double t = 0.5;
      bool improved = false;
      while( !improved && (t > 0.05) )
      {
        const VectorXd c2 = fit.coef + t*(c1 - fit.coef);
        const VectorXd m2 = (offset + X*c2).cwiseMax( 1.0E-6 );
        const double o2 = objective( c2, m2 );
        if( o2 < obj )
        {
          c1 = c2;
          m1 = m2;
          o1 = o2;
          improved = true;
        }
        t *= 0.5;
      }
      if( !improved )
        break;
    }
    const bool done = std::isfinite( obj ) && ((obj - o1) < 1.0E-4);
    fit.coef = c1;
    mu = m1;
    obj = o1;
    if( done && (iter > 1) )
      break;
  }//for( iterations )

  fit.model = mu;
  fit.information = normal_matrix( weights( mu ) );
  return fit;
}//fit_poisson(...)


// ---- Tabulated physics: crystal responses, scatter through shields and off walls ----

enum class CrystalClass : int { Low = 0, LaBr = 1, CZT = 2 };
enum class Shield : int { None = -2, Window = -1, Water = 0, Iron = 1, Lead = 2, Concrete = 3 };

struct Scene
{
  Shield shield;
  double thickness;    // g/cm2
};//struct Scene

/** The shields every requested nuclide may be behind.  "Window": an entrance window and housing, which absorbs but
 scatters next to nothing. */
const array<Scene,24> sk_scenes{ { { Shield::None, 0.0 },
  { Shield::Window, 0.05 }, { Shield::Window, 0.15 }, { Shield::Window, 0.4 },
  { Shield::Water, 3.0 }, { Shield::Water, 8.0 }, { Shield::Water, 20.0 }, { Shield::Water, 40.0 },
  { Shield::Iron, 1.0 }, { Shield::Iron, 4.0 }, { Shield::Iron, 12.0 }, { Shield::Iron, 30.0 }, { Shield::Iron, 60.0 }, { Shield::Iron, 100.0 },
  { Shield::Lead, 0.5 }, { Shield::Lead, 2.0 }, { Shield::Lead, 6.0 }, { Shield::Lead, 15.0 }, { Shield::Lead, 30.0 }, { Shield::Lead, 55.0 },
  // Shipping casks and radiography cameras; last, as the constants below count from the first
  { Shield::Iron, 160.0 }, { Shield::Iron, 250.0 }, { Shield::Lead, 90.0 }, { Shield::Lead, 140.0 } } };

const size_t sk_no_shield = 0, sk_iron_4 = 9, sk_lead_2 = 15, sk_lead_30 = 18, sk_water_20 = 6, sk_water_8 = 5, sk_iron_12 = 10;

/** Background scenes, and the wider choice for a hidden source. */
bool is_background_scene( const size_t i ) { return (i == sk_no_shield) || (i == sk_water_20); }
bool is_hidden_scene( const size_t i )
{
  return is_background_scene( i ) || (i == 2) || (i == sk_water_8) || (i == sk_iron_4) || (i == 11) || (i == sk_lead_2) || (i == 17);
}
/** An element's x-rays come from near the surface: no lead, nothing thick. */
bool is_xray_scene( const size_t i )
{
  const Scene &s = sk_scenes[i];
  return (s.shield != Shield::Lead) && !((s.shield == Shield::Water) && (s.thickness > 10.0))
         && !((s.shield == Shield::Iron) && (s.thickness > 10.0));
}

double element_mu( const int z, const double energy )
{
  static const double cm2_per_g = PhysicalUnits::cm2 / PhysicalUnits::gram;
  return MassAttenuation::massAttenuationCoefficientElement( z, static_cast<float>( energy ) ) / cm2_per_g;
}

double element_mu( const int z, const double energy, const MassAttenuation::GammaEmProcces process )
{
  static const double cm2_per_g = PhysicalUnits::cm2 / PhysicalUnits::gram;
  return MassAttenuation::massAttenuationCoefficientElement( z, static_cast<float>( energy ), process ) / cm2_per_g;
}

double shield_mu( const Shield shield, const double energy )
{
  switch( shield )
  {
    case Shield::None:     return 0.0;
    case Shield::Water:    return 0.112*element_mu( 1, energy ) + 0.888*element_mu( 8, energy );
    case Shield::Window:
    case Shield::Iron:     return element_mu( 26, energy );
    case Shield::Lead:     return element_mu( 82, energy );
    case Shield::Concrete: break;
  }
  assert( 0 );
  return 0.0;
}

/** Whether the detector shows its own La138.  (The other scintillator with LaBr3's response here, CeBr3, does not.) */
bool has_lanthanum( const PeakFitUtils::CoarseResolutionType type )
{
  return type == PeakFitUtils::CoarseResolutionType::LaBr;
}

CrystalClass crystal_class( const PeakFitUtils::CoarseResolutionType type )
{
  switch( type )
  {
    case PeakFitUtils::CoarseResolutionType::LaBr:
    case PeakFitUtils::CoarseResolutionType::MedRes:
      return CrystalClass::LaBr;
    case PeakFitUtils::CoarseResolutionType::CZT:
      return CrystalClass::CZT;
    case PeakFitUtils::CoarseResolutionType::High:
      throw std::runtime_error( "SceneFit: not for high-resolution detectors" );
    case PeakFitUtils::CoarseResolutionType::Low:
    case PeakFitUtils::CoarseResolutionType::LowOrMedRes:
    case PeakFitUtils::CoarseResolutionType::Unknown:
      break;
  }
  return CrystalClass::Low;
}

/** The shape of an unshielded full-energy efficiency of a generic crystal: photo-absorption plus a share of the
 scatter.  Only ranks and groups lines; areas come from the tabulated responses. */
double generic_efficiency( const CrystalClass cls, const double energy )
{
  struct Crystal { vector<pair<int,double>> mass_fractions; double density, length; };
  static const array<Crystal,3> sk_crystals{ {
    { { {11,0.1534}, {53,0.8466} }, 3.67, 3.8 },
    { { {57,0.3669}, {35,0.6331} }, 5.08, 3.8 },
    { { {48,0.44}, {30,0.03}, {52,0.53} }, 5.8, 1.0 } } };
  const Crystal &c = sk_crystals[static_cast<int>( cls )];
  double total = 0.0, photo = 0.0, compton = 0.0, photo_after = 0.0;
  const double after = std::max( 0.55*energy, 20.0 );
  for( const pair<int,double> &z : c.mass_fractions )
  {
    total += z.second * element_mu( z.first, energy );
    photo += z.second * element_mu( z.first, energy, MassAttenuation::GammaEmProcces::PhotoElectric );
    compton += z.second * element_mu( z.first, energy, MassAttenuation::GammaEmProcces::ComptonScatter );
    photo_after += z.second * element_mu( z.first, after, MassAttenuation::GammaEmProcces::PhotoElectric );
  }
  const double multiple = 1.0 - std::exp( -0.5*c.density*c.length*photo_after );
  return (1.0 - std::exp( -total*c.density*c.length )) * (photo + 0.8*compton*multiple) / total;
}


/** The tables of data/scene_fit_tables.dat, expanded onto common grids.  Photon energies (sources, and what reaches
 the crystal) are on `photon_edges`, energy deposits on `deposit_edges`. */
class Tables
{
public:
  static constexpr int sk_num_photon = 240, sk_num_deposit = 600;

  struct Crystal
  {
    VectorXd full_energy;   // [photon] probability to deposit all, per photon that reaches the crystal
    MatrixXd partial;       // [deposit][photon] probability of a partial deposit
  };//struct Crystal

  vector<double> photon_edges, photon_centers, deposit_edges, deposit_centers;
  array<vector<Crystal>,3> crystals;     // by CrystalClass, smallest first
  vector<MatrixXd> scatter;              // [scene] (empty if it does not scatter): [photon out][photon in]
  array<MatrixXd,3> walls;               // concrete near normal, concrete grazing, iron: the same
  vector<VectorXd> transmission;         // [scene][photon]
  vector<int> deposit_of_photon;         // the deposit bin holding each photon bin's centre

  static const Tables &instance()
  {
    static const Tables sk_tables;       // a throw in the constructor is retried on the next call
    return sk_tables;
  }

private:
  template<class T> static T read( istream &in )
  {
    // The file is little-endian, as every platform InterSpec runs on
    T value;
    in.read( reinterpret_cast<char *>( &value ), sizeof(T) );
    if( !in )
      throw std::runtime_error( "SceneFit: scene_fit_tables.dat is truncated" );
    return value;
  }

  static vector<double> read_scaled( istream &in, const size_t n )
  {
    const double scale = read<float>( in );
    vector<double> v( n );
    for( double &x : v )
      x = scale * read<uint16_t>( in );
    return v;
  }

  Tables()
    : photon_edges( geometric_grid( 10.0, 3050.0, sk_num_photon + 1 ) ),
      photon_centers( geometric_centers( photon_edges ) ),
      deposit_edges( geometric_grid( 4.0, 3060.0, sk_num_deposit + 1 ) ),
      deposit_centers( geometric_centers( deposit_edges ) )
  {
    const string data_dir = InterSpec::staticDataDirectory().empty() ? string( "./data" ) : InterSpec::staticDataDirectory();
    const string path = SpecUtils::append_path( data_dir, "scene_fit_tables.dat" );
#ifdef _WIN32
    ifstream in( SpecUtils::convert_from_utf8_to_utf16( path ).c_str(), ios::in | ios::binary );
#else
    ifstream in( path.c_str(), ios::in | ios::binary );
#endif
    char magic[8] = { 0 };
    in.read( magic, sizeof(magic) );
    if( !in || std::memcmp( magic, "SCNFIT01", sizeof(magic) ) )
      throw std::runtime_error( "SceneFit: could not read '" + path + "'" );

    const int num_crystal = read<int32_t>( in );
    for( int i = 0; i < num_crystal; ++i )
      read_crystal( in );
    for( vector<Crystal> &list : crystals )
    {
      if( list.empty() )
        throw std::runtime_error( "SceneFit: scene_fit_tables.dat lacks a crystal class" );
      std::sort( begin(list), end(list), []( const Crystal &a, const Crystal &b ){ return a.full_energy[150] < b.full_energy[150]; } );
    }

    scatter.resize( sk_scenes.size() );
    const int num_scatter = read<int32_t>( in );
    for( int i = 0; i < num_scatter; ++i )
      read_scatter( in );

    for( const Scene &scene : sk_scenes )
    {
      VectorXd t( sk_num_photon );
      for( int j = 0; j < sk_num_photon; ++j )
        t[j] = std::exp( -scene.thickness * shield_mu( scene.shield, photon_centers[j] ) );
      transmission.push_back( t );
    }
    for( const double e : photon_centers )
    {
      const ptrdiff_t bin = (std::lower_bound( begin(deposit_edges), end(deposit_edges), e ) - begin(deposit_edges)) - 1;
      deposit_of_photon.push_back( static_cast<int>( std::min<ptrdiff_t>( std::max<ptrdiff_t>( bin, 0 ), sk_num_deposit - 1 ) ) );
    }
    for( size_t i = 0; i < sk_scenes.size(); ++i )
    {
      const bool scatters = (sk_scenes[i].shield != Shield::None) && (sk_scenes[i].shield != Shield::Window);
      if( scatters != (scatter[i].size() > 0) )
        throw std::runtime_error( "SceneFit: scene_fit_tables.dat lacks a shield" );
    }
  }//Tables()

  void read_crystal( istream &in )
  {
    const int cls = read<int32_t>( in );
    read<float>( in );  // radius and length, cm: for people
    read<float>( in );
    const int num_energy = read<int32_t>( in ), num_bin = read<int32_t>( in );
    if( (cls < 0) || (cls > 2) || (num_energy < 2) || (num_energy > 1000) || (num_bin < 2) || (num_bin > 10000) )
      throw std::runtime_error( "SceneFit: scene_fit_tables.dat has an invalid crystal" );
    vector<double> energy, ln_energy, full;
    for( int i = 0; i < num_energy; ++i )
    {
      energy.push_back( read<float>( in ) );
      ln_energy.push_back( std::log( energy.back() ) );
    }
    for( int i = 0; i < num_energy; ++i )
      full.push_back( read<float>( in ) );

    // Deposits are interpolated between source energies in a coordinate that keeps the Compton edge at 1 and the full
    // energy at 2
    const auto edge = []( const double e ) -> double { const double a = 2.0*e/510.999; return a/(1.0 + a); };
    const auto scaled = []( const double t, const double c ) -> double { return (t < c) ? t/c : 1.0 + (t - c)/(1.0 - c); };
    vector<vector<double>> cumulative, abscissa;
    for( int i = 0; i < num_energy; ++i )
    {
      const vector<double> h = read_scaled( in, num_bin );
      vector<double> c( num_bin + 1, 0.0 ), x( num_bin + 1, 0.0 );
      for( int k = 0; k <= num_bin; ++k )
      {
        c[k] = k ? c[k-1] + h[k-1] : 0.0;
        x[k] = scaled( k/static_cast<double>( num_bin ), edge( energy[i] ) );
      }
      cumulative.push_back( std::move( c ) );
      abscissa.push_back( std::move( x ) );
    }

    Crystal crystal;
    crystal.full_energy.resize( sk_num_photon );
    crystal.partial = MatrixXd::Zero( sk_num_deposit, sk_num_photon );
    for( int j = 0; j < sk_num_photon; ++j )
    {
      const double e = photon_centers[j];
      crystal.full_energy[j] = interp( std::log( e ), ln_energy, full );
      const ptrdiff_t below = (std::lower_bound( begin(energy), end(energy), e ) - begin(energy)) - 1;
      const size_t i = static_cast<size_t>( std::min<ptrdiff_t>( std::max<ptrdiff_t>( below, 0 ), num_energy - 2 ) );
      const double u = std::min( 1.0, std::max( 0.0, std::log( e/energy[i] ) / std::log( energy[i+1]/energy[i] ) ) );
      double prev = 0.0;
      for( int k = 0; k <= sk_num_deposit; ++k )
      {
        const double x = scaled( std::min( deposit_edges[k]/e, 1.0 ), edge( e ) );
        const double c = (1.0 - u)*interp( x, abscissa[i], cumulative[i] ) + u*interp( x, abscissa[i+1], cumulative[i+1] );
        if( k )
          crystal.partial(k-1,j) = std::max( c - prev, 0.0 );
        prev = c;
      }
    }//for( photon energies )
    crystals[cls].push_back( std::move( crystal ) );
  }//read_crystal(...)

  void read_scatter( istream &in )
  {
    const int material = read<int32_t>( in ), kind = read<int32_t>( in );
    const double thickness = read<float>( in );
    MatrixXd raw = MatrixXd::Zero( sk_num_photon, sk_num_photon );
    for( int j = 0; j < sk_num_photon; j += 2 )
    {
      const vector<double> v = read_scaled( in, j + 1 );
      for( int i = 0; i <= j; ++i )
        raw(i,j) = v[i];
    }
    // Only every second source energy is tabulated: fill in, and smooth the Monte Carlo noise, along constant E'/E
    MatrixXd filled = MatrixXd::Zero( sk_num_photon, sk_num_photon );
    VectorXd weight = VectorXd::Zero( sk_num_photon );
    const array<pair<int,double>,5> kernel{ { {0,1.0}, {-1,0.8}, {1,0.8}, {-2,0.5}, {2,0.5} } };
    for( const pair<int,double> &k : kernel )
    {
      for( int j = 0; j < sk_num_photon; ++j )
      {
        const int from = j + k.first;
        if( (from < 0) || (from >= sk_num_photon) || (from % 2) )
          continue;
        weight[j] += k.second;
        for( int i = std::max( 0, -k.first ); i < std::min( sk_num_photon, sk_num_photon - k.first ); ++i )
          filled(i,j) += k.second * raw( i + k.first, from );
      }
    }
    for( int j = 0; j < sk_num_photon; ++j )
      filled.col( j ) /= weight[j];

    if( (kind < 0) || (kind > 2) )
      throw std::runtime_error( "SceneFit: scene_fit_tables.dat is damaged" );
    if( kind )
    {
      const bool concrete = (material == static_cast<int>( Shield::Concrete ));
      walls[ concrete ? (kind - 1) : 2 ] = filled;
      return;
    }
    for( size_t i = 0; i < sk_scenes.size(); ++i )
    {
      if( (static_cast<int>( sk_scenes[i].shield ) == material) && (std::fabs( sk_scenes[i].thickness - thickness ) < 1.0E-3) )
      {
        scatter[i] = filled;
        return;
      }
    }
    throw std::runtime_error( "SceneFit: scene_fit_tables.dat has an unknown shield" );
  }//read_scatter(...)
};//class Tables


// ---- The spectrum model ----

/** Lines of one source close enough to share an area. */
struct Feature
{
  size_t source = 0;     // index in Model::m_sources
  double energy = 0.0, weight = 0.0, dominant_energy = 0.0;
  vector<double> energies, weights, yields;   // of its lines; weights sum to 1
};//struct Feature


/** The continuum's basis: cubic B-splines on the axis u with du = dE / resolution. */
class ContinuumBasis
{
public:
  MatrixXd columns;       // [bin][knot]

  ContinuumBasis() = default;

  ContinuumBasis( const vector<double> &edges, const function<double(double)> &resolution )
  {
    const vector<double> u = warp( edges, resolution );
    const size_t nbin = edges.size() - 1;
    const double span = u.back() - u.front();
    const int num = std::max( static_cast<int>( std::ceil( span ) ), 4 );
    m_spacing = span / num;
    columns = MatrixXd::Zero( nbin, num + 3 );
    for( size_t i = 0; i < nbin; ++i )
    {
      const double t = (0.5*(u[i] + u[i+1]) - u.front()) / m_spacing;
      const int k = std::min( num - 1, std::max( 0, static_cast<int>( std::floor( t ) ) ) );
      const double z = t - k, du = u[i+1] - u[i];
      columns(i,k)   = du * std::pow( 1.0 - z, 3 ) / 6.0;
      columns(i,k+1) = du * (3.0*z*z*z - 6.0*z*z + 4.0) / 6.0;
      columns(i,k+2) = du * (-3.0*z*z*z + 3.0*z*z + 3.0*z + 1.0) / 6.0;
      columns(i,k+3) = du * z*z*z / 6.0;
    }
    m_deviation_inverse = inverse_covariance( vector<pair<double,double>>( begin(sk_continuum_deviation), end(sk_continuum_deviation) ) );
    m_no_deviation_inverse = inverse_covariance( { { 1.0E-4, 3.0 } } );
  }

  Eigen::Index size() const { return columns.cols(); }

  /** Counts per resolution element about each knot: the average of the counts' density under the knot's spline. */
  VectorXd level( const VectorXd &counts ) const
  {
    const VectorXd density = counts.cwiseQuotient( columns.rowwise().sum() );   // the splines sum to one
    const VectorXd weight = columns.colwise().sum();
    return (columns.transpose() * density).cwiseQuotient( weight.cwiseMax( 1.0E-12 ) ).cwiseMax( 0.5 );
  }

  /** Precision of a signed deviation of `level`-proportional size; `none`: next to no deviation. */
  MatrixXd deviation_precision( const VectorXd &level, const bool none ) const
  {
    const VectorXd g = level.cwiseMax( 1.0 ).cwiseInverse();
    return g.asDiagonal() * (none ? m_no_deviation_inverse : m_deviation_inverse) * g.asDiagonal();
  }

  /** A second-difference penalty that smooths over one resolution element, whatever the counts. */
  MatrixXd smoothness_precision( const VectorXd &level ) const
  {
    const Eigen::Index n = level.size();
    MatrixXd P = MatrixXd::Zero( n, n );
    for( Eigen::Index i = 0; (i + 2) < n; ++i )
    {
      const double g = std::max( 0.25*(level[i] + 2.0*level[i+1] + level[i+2]), 1.0 );
      const double lambda = std::pow( m_spacing, -3 ) / g;
      const double d[3] = { 1.0, -2.0, 1.0 };
      for( int a = 0; a < 3; ++a )
      {
        for( int b = 0; b < 3; ++b )
          P(i+a,i+b) += lambda*d[a]*d[b];
      }
    }
    for( Eigen::Index i = 0; i < n; ++i )
      P(i,i) += 1.0E-9 / std::pow( std::max( level[i], 1.0 ), 2 );
    return P;
  }

private:
  double m_spacing = 1.0;
  MatrixXd m_deviation_inverse, m_no_deviation_inverse;

  MatrixXd inverse_covariance( const vector<pair<double,double>> &scales ) const
  {
    const Eigen::Index n = columns.cols();
    MatrixXd R = MatrixXd::Zero( n, n );
    for( Eigen::Index i = 0; i < n; ++i )
    {
      for( Eigen::Index j = 0; j < n; ++j )
      {
        for( const pair<double,double> &s : scales )
          R(i,j) += s.first*s.first*std::exp( -0.5*std::pow( (i - j)*m_spacing/s.second, 2 ) );
      }
      R(i,i) += 1.0E-6;
    }
    return R.llt().solve( MatrixXd::Identity( n, n ) );
  }
};//class ContinuumBasis


/** A curved energy scale: what a detector shows of a line at `energy` is at energy*(1 + deviation), the deviation linear in
 ln( energy ) between the knots, and constant beyond them.  No knots: the scale is right. */
struct ScaleCurve
{
  vector<double> ln_energy, deviation;
  double price = 0.0;   // of its deviation and its bends, as a chi2

  double measured( const double energy ) const
  {
    return ln_energy.empty() ? energy : energy*(1.0 + interp( std::log( std::max( energy, 1.0 ) ), ln_energy, deviation ));
  }
  double energy( const double measured_energy ) const
  {
    double e = measured_energy;
    for( int i = 0; !ln_energy.empty() && (i < 20); ++i )
      e = measured_energy / (1.0 + interp( std::log( std::max( e, 1.0 ) ), ln_energy, deviation ));
    return e;
  }
  /** The width a detector shows of a peak at `energy`. */
  double measured_width( const double at, const double width ) const
  {
    return measured( at + 0.5*width ) - measured( at - 0.5*width );
  }
};//struct ScaleCurve


/** A line the fit expects to be plain, and the search peak that may be it. */
struct SeenLine
{
  double energy = 0.0, fwhm = 0.0, fit_mean = 0.0, seen_mean = 0.0, seen_fwhm = 0.0;
  double drawn_fwhm = 0.0;     // of the fit's whole peak, tail included, as the search has it
  bool tells_width = false;    // a plain peak of this line alone
};//struct SeenLine


/** ln( energy ) as the corrections of the lines' widths and positions use it. */
double shape_x( const double e ) { return std::log( std::max( e, 10.0 ) / 300.0 ); }


/** What a smooth curve is made through: `y`, known to `precision`, in order of `x`.  A random walk in x, with a prior for any
 one value and for its change per unit of x (one standard deviation each).  A point far off the curve through the others is
 a mistaken one, and loses its weight (Student's t, 2 degrees of freedom).  `price`, if not null: the priors' chi2. */
VectorXd smooth_curve( const VectorXd &x, const VectorXd &y, const VectorXd &precision, const double value_sigma,
                       const double step_sigma, double * const price )
{
  const Eigen::Index n = x.size();
  VectorXd weight = VectorXd::Ones( n ), d;
  MatrixXd prior = MatrixXd::Zero( n, n );
  for( Eigen::Index i = 0; i < n; ++i )
  {
    prior(i,i) += 1.0/(n*value_sigma*value_sigma);
    if( !i )
      continue;
    const double step = 1.0 / (step_sigma*step_sigma*std::max( 0.01, x[i] - x[i-1] ));
    prior(i,i) += step;
    prior(i-1,i-1) += step;
    prior(i,i-1) -= step;
    prior(i-1,i) -= step;
  }
  for( int pass = 0; pass < 10; ++pass )
  {
    const VectorXd p = precision.cwiseProduct( weight );
    MatrixXd P = prior;
    P.diagonal() += p;
    d = P.ldlt().solve( VectorXd( p.cwiseProduct( y ) ) );
    weight = (1.0 + 0.5*precision.array()*(y - d).array().square()).inverse().matrix();
  }
  if( price )
    *price = d.dot( prior*d );
  return d;
}//smooth_curve(...)


/** The lines' widths to start from: Input::start_fwhm times `scale`, or times a curve through the widths seen. */
struct WidthCurve
{
  double scale = 1.0;
  vector<double> x, ln_ratio;    // of the curve, if there is one; x = shape_x( energy ); constant beyond its ends
  /** How far the fit's own corrections (the first three of Shape) may go. */
  array<double,3> sigma{ { sk_shape_sigma[0], sk_shape_sigma[1], sk_shape_sigma[2] } };

  bool is_seen() const { return !x.empty(); }
  double ratio( const double e ) const { return x.empty() ? scale : std::exp( interp( shape_x( e ), x, ln_ratio ) ); }
};//struct WidthCurve


/** The detector class's widths, scaled down to the narrowest plain search peak. */
WidthCurve class_widths( const Input &input )
{
  WidthCurve answer;
  for( const SearchPeak &p : input.search_peaks )
  {
    if( (p.z >= sk_width_z) && (p.mean > 20.0) && (p.fwhm > 0.0) )
      answer.scale = std::min( answer.scale, std::max( sk_min_width_scale, p.fwhm/input.start_fwhm( p.mean ) ) );
  }
  return answer;
}//class_widths(...)


/** A curve through the widths of the lines that tell theirs. */
WidthCurve widths_through( const vector<SeenLine> &lines, const Input &input )
{
  WidthCurve answer;
  vector<double> ln_ratio;
  for( const SeenLine &l : lines )
  {
    if( !l.tells_width )
      continue;
    answer.x.push_back( shape_x( l.energy ) );
    ln_ratio.push_back( std::log( l.seen_fwhm/input.start_fwhm( l.energy ) ) );
  }
  const Eigen::Index n = static_cast<Eigen::Index>( ln_ratio.size() );
  const VectorXd curve = smooth_curve( Eigen::Map<const VectorXd>( answer.x.data(), n ), Eigen::Map<const VectorXd>( ln_ratio.data(), n ),
                                       VectorXd::Constant( n, 1.0/(sk_width_error*sk_width_error) ), sk_width_sigma, sk_width_step, nullptr );
  answer.ln_ratio.assign( curve.data(), curve.data() + n );
  answer.sigma = sk_seen_width_sigma;
  return answer;
}//widths_through(...)


/** Which sources a fit has: indices in Model::m_sources. */
struct Hypothesis
{
  vector<size_t> requested, hidden;
  bool coarse = false;   // with one crystal size only: faster, to see which of many sources matter
  bool operator<( const Hypothesis &rhs ) const
  {
    return std::tie( requested, hidden, coarse ) < std::tie( rhs.requested, rhs.hidden, rhs.coarse );
  }
};//struct Hypothesis


/** A reported or tested line of the loosened fit. */
struct FittedLine
{
  const Feature *feature = nullptr;
  bool is_alone = true;         // no other source has a line near it
  double mean = 0.0, fwhm = 0.0, net_area = 0.0, area = 0.0, sigma = 0.0, z = 0.0, predicted = 0.0;
  /** The part of `area` that is of a peak found in the background record, which neither natural background nor a strong
   line of this source explains. */
  double foreign_background = 0.0;
};//struct FittedLine

/** A line that is not reported, beside one that is. */
struct Neighbor
{
  bool background = false;   // else of a hidden source
  bool certain = false;      // whether or not the search saw it
  bool crystal = false;      // LaBr3's own
  double mean = 0.0, fwhm = 0.0, area = 0.0, sigma = 0.0;
};//struct Neighbor

struct FullFit
{
  double drawn_area = 1.0;       // see DrawnPeak
  vector<FittedLine> lines;
  vector<Neighbor> neighbors;
  VectorXd model, continuum;     // per bin
};//struct FullFit


/** One spectrum, and the fits of hypotheses about its sources. */
class Model
{
public:
  Model( const Input &input, const WidthCurve &widths, const Options &options )
    : m_input( input ), m_options( options ), m_tables( Tables::instance() ), m_class( crystal_class( input.det_type ) ),
      m_sources( input.sources ), m_widths( widths )
  {
    const vector<double> &x = input.edges;
    if( (x.size() < 17) || (input.counts.size() != (x.size() - 1))
        || (!input.background.empty() && (input.background.size() != input.counts.size())) || !input.start_fwhm )
      throw std::runtime_error( "SceneFit: invalid input" );
    // The first channel may hold all counts below the range, as the last one those above: then it has far more than the second
    vector<double> inside = input.counts;
    const double second = input.counts[1]*(x[1] - x[0])/(x[2] - x[1]);
    const bool piled_up = (input.counts[0] > (2.0*second + 10.0));
    m_first_usable = piled_up ? 1 : 0;
    if( m_first_usable )
      inside.front() = 0.0;
    m_cumulative = cumulative( inside );
    if( !(m_cumulative.back() > 0.0) )
      throw std::runtime_error( "SceneFit: the spectrum is empty" );
    m_lower = turn_on_energy();
    set_bins();
    m_basis = ContinuumBasis( m_edges, [this]( const double e ){ return resolution( e ); } );
    m_counts = binned( input.counts );
    m_deposit_shapes = MatrixXd::Zero( nbin(), Tables::sk_num_deposit );
    for( int k = 0; k < Tables::sk_num_deposit; ++k )
    {
      const double e = m_tables.deposit_centers[k];
      add_gaussian( m_edges, e, start_fwhm( e ), 1.0, m_deposit_shapes.col( k ).data() );
    }
    if( !input.background.empty() )
      fit_background();
    else
      set_background_sources();
    set_in_line_scatter();
    set_common_columns();
  }//Model(...)

  double lower_energy() const { return m_lower; }
  size_t first_channel() const { return m_bins.front(); }
  size_t last_channel() const { return m_bins.back(); }
  size_t nbin() const { return m_edges.size() - 1; }
  double upper_energy() const { return m_edges.back(); }
  bool in_range( const double e ) const { return (e > std::max( m_edges.front(), m_lower )) && (e < m_edges.back()); }
  double misfit_scale( const double quality ) const { return std::max( 1.0, quality / nbin() ); }
  double start_fwhm( const double e ) const { return m_widths.ratio( e ) * m_input.start_fwhm( e ); }
  const Source &source( const size_t i ) const { return m_sources[i]; }
  bool has_background() const { return !m_input.background.empty(); }
  /** Natural background that is in every fit anyway (when there is no background record). */
  bool is_natural_background( const string &name ) const
  {
    return !has_background() && ((name == "K40") || (name == "Ra226") || (name == "Th232"));
  }
  const vector<Photon> &relevant_photons( const size_t i ) { return block( i, Role::Requested, false ).relevant; }
  const Input &input() const { return m_input; }
  CrystalClass crystal() const { return m_class; }

  size_t add_source( const Source &s )
  {
    for( size_t i = 0; i < m_sources.size(); ++i )
    {
      if( m_sources[i].name == s.name )
        return i;
    }
    m_sources.push_back( s );
    return m_sources.size() - 1;
  }

  /** Forgets the fits of all hypotheses but one: they are large. */
  void keep_only( const Hypothesis &h )
  {
    for( map<Hypothesis,TiedFit>::iterator i = begin(m_tied_fits); i != end(m_tied_fits); )
      i = ((i->first < h) || (h < i->first)) ? m_tied_fits.erase( i ) : std::next( i );
  }

  /** The tied fit's quality (a chi2 plus the price of every deviation from the priors), on a variance common to all
   hypotheses. */
  double quality( const Hypothesis &h ) { return tied_fit( h ).quality; }

  /** Counts the tied fit gives each requested source: lines and the continuum they cause. */
  vector<double> counts_by_source( const Hypothesis &h )
  {
    const TiedFit &t = tied_fit( h );
    vector<double> answer;
    Eigen::Index column = 0;
    for( const size_t s : h.requested )
    {
      const Eigen::Index num = block( s, Role::Requested, h.coarse ).scenes.cols();
      answer.push_back( t.coef.segment( column, num ).sum() );   // each scene is of one count
      column += num;
    }
    return answer;
  }

  /** The lines (or blends) the tied fit expects to be plain, of its sources and of the background record, that have a plain
   search peak near: each with its nearest one, if it is that peak's nearest as well.  In order of energy. */
  vector<SeenLine> seen_lines( const Hypothesis &h )
  {
    const TiedFit &t = tied_fit( h );
    struct Expected { double energy, area; };
    vector<Expected> lines;
    const VectorXd areas = t.areas * t.coef.head( t.scenes.cols() );
    for( size_t i = 0; i < t.features.size(); ++i )
      lines.push_back( { t.features[i]->energy, areas[i] } );
    const VectorXd record = t.coef.tail( m_line_columns.cols() );
    for( size_t i = 0; i < m_line_energies.size(); ++i )
    {
      if( std::find( begin(sk_curve_background_lines), end(sk_curve_background_lines), m_line_energies[i] ) != end(sk_curve_background_lines) )
        lines.push_back( { m_line_energies[i], record[i] } );
    }
    std::sort( begin(lines), end(lines), []( const Expected &a, const Expected &b ){ return a.energy < b.energy; } );

    vector<SeenLine> blends;
    for( size_t i = 0, j = 0; i < lines.size(); i = j )
    {
      // Lines that follow each other this closely show as one peak
      double area = 0.0, sum = 0.0;
      for( j = i; (j < lines.size()) && ((j == i) || ((lines[j].energy - lines[j-1].energy) < 0.7*start_fwhm( lines[j].energy ))); ++j )
      {
        area += lines[j].area;
        sum += lines[j].area * lines[j].energy;
      }
      if( !(area > 0.0) )
        continue;
      SeenLine b;
      b.energy = sum / area;
      b.fwhm = line_fwhm( t.shape, b.energy );
      b.fit_mean = line_position( t.shape, b.energy );
      if( in_range( b.energy ) && (visibility( b.fit_mean, b.fwhm, area, m_counts ) > sk_curve_min_z) )
        blends.push_back( b );
    }

    vector<SeenLine> answer;
    for( SeenLine &b : blends )
    {
      const SearchPeak *nearest = nullptr;
      for( const SearchPeak &p : m_input.search_peaks )
      {
        if( (p.z > sk_curve_min_z) && (!nearest || (std::fabs( p.mean - b.energy ) < std::fabs( nearest->mean - b.energy ))) )
          nearest = &p;
      }
      if( !nearest )
        continue;
      // The wider of the two widths: the fit's own may be far too narrow (an H3D CZT at 2.6 MeV), and only a paired peak corrects it
      const double reach = std::min( sk_curve_max_fwhm*std::max( b.fwhm, nearest->fwhm ), sk_curve_max_fraction*b.energy );
      if( std::fabs( nearest->mean - b.energy ) > reach )
        continue;
      const bool is_its_nearest = std::none_of( begin(blends), end(blends), [&]( const SeenLine &other ){
        return std::fabs( nearest->mean - other.energy ) < std::fabs( nearest->mean - b.energy );
      } );
      if( !is_its_nearest )
        continue;
      b.seen_mean = nearest->mean;
      b.seen_fwhm = nearest->fwhm;
      b.drawn_fwhm = drawn_peak( t.tail ).width * b.fwhm;
      double own = 0.0, others = 0.0;
      for( const Expected &l : lines )
      {
        const double distance = std::fabs( l.energy - b.energy );
        (distance < 0.1*b.seen_fwhm ? own : others) += (distance < b.seen_fwhm) ? l.area : 0.0;
      }
      // (the annihilation line is broadened)
      b.tells_width = (nearest->z >= sk_width_z) && (others < sk_single_line*own) && (b.energy > sk_min_single_line_energy)
                      && (std::fabs( b.energy - 511.0 ) > 1.0);
      answer.push_back( b );
    }
    return answer;
  }//seen_lines(...)

  /** How much worse the fit is with `without` than with `with`, per unit misfit: `with`'s where the evidence is, if that is
   less than overall.  A strong line elsewhere that is not described well says nothing about this evidence. */
  double support( const Hypothesis &with, const Hypothesis &without )
  {
    const TiedFit &a = tied_fit( with ), &b = tied_fit( without );
    const int reach = 10;     // bins: two FWHM
    const int n = static_cast<int>( nbin() );
    const double overall = misfit_scale( a.quality );
    double sum = ((b.quality - b.deviations.sum()) - (a.quality - a.deviations.sum())) / overall;   // the priors' part
    for( int i = 0; i < n; ++i )
    {
      const int from = std::max( 0, i - reach ), num = std::min( n, i + reach + 1 ) - from;
      sum += (b.deviations[i] - a.deviations[i]) / std::min( overall, std::max( 1.0, a.deviations.segment( from, num ).mean() ) );
    }
    return sum;
  }

  /** Mean squared deviation of the tied fit, in units of its variance, within half a FWHM of an energy. */
  double misfit_at( const Hypothesis &h, const double energy, const double fwhm )
  {
    const TiedFit &t = tied_fit( h );
    double sum = 0.0, num = 0.0;
    for( size_t i = 0; i < nbin(); ++i )
    {
      if( std::fabs( 0.5*(m_edges[i] + m_edges[i+1]) - energy ) < 0.5*fwhm )
      {
        sum += t.deviations[i];
        num += 1.0;
      }
    }
    return sum / std::max( num, 1.0 );
  }

  /** Redoes the tied fit of `h` from the peak shape a fit of fewer sources found, if that one is better: with more
   sources the best fit can only be better, so this one is stuck.  Returns if it helped. */
  bool improve( const Hypothesis &h, const Hypothesis &fewer )
  {
    if( quality( h ) <= (quality( fewer ) + 1.0) )
      return false;
    TiedFit again = fit_tied( h, &tied_fit( fewer ) );
    if( again.quality >= (quality( h ) - 1.0) )
      return false;
    m_tied_fits[h] = std::move( again );
    return true;
  }

  FullFit fit( const Hypothesis &h );

  /** Net counts of a peak-like excess in the background record, scaled to the foreground's live time. */
  double background_excess( const double energy, const double fwhm ) const
  {
    const vector<double> c = cumulative( m_input.background );
    const auto counts = [&]( const double a, const double b ) -> double {
      return interp( b, m_input.edges, c ) - interp( a, m_input.edges, c );
    };
    const double net = counts( energy - 0.6*fwhm, energy + 0.6*fwhm )
                 - 0.5*(counts( energy - 1.8*fwhm, energy - 0.6*fwhm ) + counts( energy + 0.6*fwhm, energy + 1.8*fwhm ));
    return m_input.background_scale * net;
  }

  /** Per channel over [first_channel(), last_channel()), from per-bin counts. */
  vector<double> to_channels( const VectorXd &bins ) const
  {
    vector<double> centers, density, answer;
    for( size_t i = 0; i < nbin(); ++i )
    {
      centers.push_back( 0.5*(m_edges[i] + m_edges[i+1]) );
      density.push_back( bins[i] / (m_edges[i+1] - m_edges[i]) );
    }
    for( size_t i = 0; i < nbin(); ++i )
    {
      const size_t from = answer.size();
      double sum = 0.0;
      for( size_t ch = m_bins[i]; ch < m_bins[i+1]; ++ch )
      {
        const double a = m_input.edges[ch], b = m_input.edges[ch+1];
        answer.push_back( std::max( 0.0, interp( 0.5*(a + b), centers, density ) ) * (b - a) );
        sum += answer.back();
      }
      // The bin keeps its counts
      for( size_t k = from; (k < answer.size()) && (sum > 0.0); ++k )
        answer[k] *= std::max( 0.0, bins[i] ) / sum;
    }
    return answer;
  }

private:
  /** A source's features and columns: what does not depend on the other sources. */
  struct SourceBlock
  {
    vector<Photon> relevant;       // photons that could matter behind some shield
    vector<Feature> features;
    MatrixXd scenes;               // [bin][scene] continuum
    MatrixXd areas;                // [feature][scene] predicted line areas; a scene's continuum and areas sum to 1
    MatrixXd walls;                // [bin][wall] continuum, each summing to 1
  };//struct SourceBlock

  /** ln( width ) and shift corrections of the lines; see sk_shape_sigma. */
  typedef array<double,5> Shape;

  struct TiedFit
  {
    vector<const Feature *> features;
    MatrixXd scenes, extras, areas, lines;   // columns; lines [bin][feature] of unit area
    VectorXd coef;                           // scenes, extras, deviation, background lines
    Shape shape{ { 0.0, 0.0, 0.0, 0.0, 0.0 } };
    array<double,2> tail{ { 0.0, 0.0 } };
    VectorXd deviations;                     // per bin: squared, over the variance
    double quality = 0.0;
  };//struct TiedFit

  const Input &m_input;
  const Options &m_options;
  const Tables &m_tables;
  const CrystalClass m_class;
  vector<Source> m_sources;
  size_t m_first_usable = 0;     // 1 if the first channel holds the counts below the range
  vector<double> m_cumulative;
  const WidthCurve m_widths;
  double m_lower = 0.0;
  vector<size_t> m_bins;       // channel index of each bin edge
  vector<double> m_edges;
  VectorXd m_counts;
  ContinuumBasis m_basis;
  MatrixXd m_deposit_shapes;   // [bin][deposit bin] broadened
  vector<Eigen::Index> m_in_line_from;   // [photon] scattered photons from this bin up are part of its line
  vector<size_t> m_background_sources;   // when there is no background record
  // The background record (or, without one, just the annihilation and self-activity lines)
  VectorXd m_offset;           // its continuum
  vector<double> m_line_energies;
  Shape m_line_shape{ { 0.0, 0.0, 0.0, 0.0, 0.0 } };   // of these lines, as the record shows it
  MatrixXd m_line_columns;
  VectorXd m_line_means, m_line_precisions;
  MatrixXd m_common_columns;   // annihilation scatter and smooth terms, each summing to 1
  map<array<size_t,3>,SourceBlock> m_blocks;
  map<Hypothesis,TiedFit> m_tied_fits;

  static vector<double> cumulative( const vector<double> &counts )
  {
    vector<double> c( counts.size() + 1, 0.0 );
    for( size_t i = 0; i < counts.size(); ++i )
      c[i+1] = c[i] + counts[i];
    return c;
  }

  /** What the spectrum resolves: the FWHM, but no finer than the channels. */
  double resolution( const double e ) const
  {
    const vector<double> &x = m_input.edges;
    const size_t last = x.size() - 2;
    size_t i = static_cast<size_t>( std::upper_bound( begin(x), end(x), e ) - begin(x) );
    i = std::min( last, i ? i - 1 : 0 );
    const double w = start_fwhm( e ), ch = x[i+1] - x[i];
    return std::sqrt( w*w + ch*ch );
  }

  /** Where the detector starts to respond: the first energy above which the rate grows by less than a factor e per
   FWHM; or two peak widths below, if what rises there is a peak - after one the rate falls again, after a turn-on not
   (an x-ray peak of I125 or Pd103 is the first thing its spectrum shows). */
  double turn_on_energy() const
  {
    const vector<double> &x = m_input.edges;
    const auto counts = [&]( const double a, const double b ) -> double {
      return interp( b, x, m_cumulative ) - interp( a, x, m_cumulative );
    };
    double turn_on = 0.0;
    // (below 150 keV, unless a threshold was set higher)
    for( double top = 150.0; !(turn_on > 0.0) && (top < 2.0*x.back()); top *= 2.0 )
    {
      vector<double> rate, above;
      double max_rate = 0.0;
      for( double e = 5.0; e < top; e += 0.5 )
      {
        const double w = start_fwhm( e );
        rate.push_back( counts( e - 0.25*w, e + 0.25*w ) );
        above.push_back( counts( e + 0.75*w, e + 1.25*w ) );
        max_rate = std::max( max_rate, rate.back() );
      }
      for( size_t i = 0; !(turn_on > 0.0) && (i < rate.size()); ++i )
      {
        if( (rate[i] > std::max( 5.0, 1.0E-3*max_rate )) && (above[i] < (rate[i]*std::exp( 1.0 ) + 2.0*std::sqrt( rate[i] ))) )
          turn_on = 5.0 + 0.5*i;
      }
    }
    if( !(turn_on > 0.0) )
      turn_on = 15.0;    // next to no counts anywhere

    const double w = resolution( turn_on );
    double top = turn_on, top_rate = 0.0;
    for( double e = turn_on; e < (turn_on + 1.5*w); e += 0.25 )
    {
      const double here = counts( e - 0.25*w, e + 0.25*w );
      if( here > top_rate )
      {
        top_rate = here;
        top = e;
      }
    }
    const bool is_peak = (top_rate > 50.0) && (counts( top + 1.75*w, top + 2.25*w ) < 0.5*top_rate);
    return is_peak ? std::min( turn_on, std::max( 0.0, top - 2.0*w ) ) : turn_on;
  }//turn_on_energy()

  /** Channels grouped to about five bins per FWHM, from the turn-on to where the counts end. */
  void set_bins()
  {
    const vector<double> &x = m_input.edges;
    double upper = x.back();
    for( size_t i = m_input.counts.size(); i-- > 0; )
    {
      if( (m_cumulative.back() - m_cumulative[i]) > 5.0 )
      {
        upper = std::min( { upper, x[i+1] + 2.0*start_fwhm( x[i+1] ), sk_max_energy } );
        break;
      }
    }
    // Never the last channel: it may hold the counts beyond
    const size_t first = std::max<size_t>( m_first_usable, std::lower_bound( begin(x), end(x), m_lower ) - begin(x) );
    const size_t above = static_cast<size_t>( std::upper_bound( begin(x), end(x), upper ) - begin(x) );
    const size_t last = std::min( above ? above - 1 : 0, x.size() - 2 );
    if( (first + 8) > last )
      throw std::runtime_error( "SceneFit: too few channels" );
    m_bins.push_back( first );
    while( m_bins.back() < last )
    {
      const double e = x[m_bins.back()], w = start_fwhm( e ) / 5.0;
      const size_t j = static_cast<size_t>( std::lower_bound( begin(x), end(x), e + 1.0001*w ) - begin(x) );
      m_bins.push_back( std::min( std::max( j - 1, m_bins.back() + 1 ), last ) );
    }
    for( const size_t i : m_bins )
      m_edges.push_back( x[i] );
  }

  VectorXd binned( const vector<double> &counts ) const
  {
    VectorXd b = VectorXd::Zero( m_bins.size() - 1 );
    for( size_t i = 0; (i + 1) < m_bins.size(); ++i )
    {
      for( size_t ch = m_bins[i]; ch < m_bins[i+1]; ++ch )
        b[i] += counts[ch];
    }
    return b;
  }

  VectorXd line_column( const double energy, const Shape &shape ) const
  {
    VectorXd c = VectorXd::Zero( nbin() );
    add_gaussian( m_edges, line_position( shape, energy ), line_fwhm( shape, energy ), 1.0, c.data() );
    return c;
  }

  void set_line_columns( const vector<double> &energies, const Shape &shape )
  {
    m_line_energies = energies;
    m_line_shape = shape;
    m_line_columns.resize( nbin(), energies.size() );
    for( size_t i = 0; i < energies.size(); ++i )
      m_line_columns.col( i ) = line_column( energies[i], shape );
  }

  /** The background record on its own: a smooth continuum, the common background lines, and any other peak it shows.
   The peaks' widths and positions are fit too: a detector's own 662 keV peak must not become two lines. */
  void fit_background()
  {
    vector<double> energies;
    for( const double e : sk_background_lines )
    {
      if( in_range( e ) )
        energies.push_back( e );
    }
    if( has_lanthanum( m_input.det_type ) )
    {
      for( const double e : sk_labr_self_lines )
      {
        if( in_range( e ) )
          energies.push_back( e );
      }
    }
    const size_t num_known = energies.size();
    vector<double> seen_at;    // where the others were first seen
    Shape shape{ { 0.0, 0.0, 0.0, 0.0, 0.0 } };
    set_line_columns( energies, shape );

    const VectorXd counts = binned( m_input.background );
    const Eigen::Index num_knot = m_basis.size();
    const VectorXd zero = VectorXd::Zero( nbin() );

    // Where a peak could be: every tenth of a resolution element
    const vector<double> u = warp( m_edges, [this]( const double e ){ return resolution( e ); } );
    vector<double> test_energies;
    for( double t = 0.3; t < (u.back() - 0.3); t += 0.1 )
      test_energies.push_back( interp( t, u, m_edges ) );

    VectorXd level = m_basis.level( counts.cwiseMax( 0.3 ) );
    PoissonFit fit;
    for( int found = 0; found < 9; ++found )
    {
      const Eigen::Index num_line = m_line_columns.cols(), num = num_knot + num_line;
      // The peaks' shape, and the energies of the lines found here, are corrected in the middle passes
      for( int pass = 0; pass < 4; ++pass )
      {
        const bool fit_shape = (pass == 1) || (pass == 2);
        const Eigen::Index num_found = num_line - static_cast<Eigen::Index>( num_known ), num_all = num + (fit_shape ? 5 + num_found : 0);
        MatrixXd X = MatrixXd::Zero( nbin(), num_all ), P = MatrixXd::Zero( num_all, num_all );
        VectorXd mean = VectorXd::Zero( num_all );
        vector<char> nonneg( num_all, 0 );
        std::fill( begin(nonneg), begin(nonneg) + num, 1 );
        X.leftCols( num ) << m_basis.columns, m_line_columns;
        P.topLeftCorner( num_knot, num_knot ) = m_basis.smoothness_precision( level );
        if( fit_shape )
        {
          MatrixXd D = MatrixXd::Zero( nbin(), 5 );
          for( Eigen::Index i = 0; i < num_line; ++i )
          {
            const double area = fit.coef[num_knot+i];
            add_shape_derivatives( shape, energies[i], area, D );
            if( i >= static_cast<Eigen::Index>( num_known ) )
            {
              const Eigen::Index column = num + 5 + i - static_cast<Eigen::Index>( num_known );
              VectorXd by_width = zero, by_shift = zero;
              add_line_derivatives( shape, energies[i], area, by_width, by_shift );
              X.col( column ) = by_shift;
              mean[column] = (seen_at[i-num_known] - energies[i])/start_fwhm( energies[i] );
              P( column, column ) = 1.0 / (sk_found_line_shift*sk_found_line_shift);
            }
          }
          X.middleCols( num, 5 ) = D;
          for( int k = 0; k < 5; ++k )
          {
            mean[num+k] = -shape[k];
            P( num+k, num+k ) = 1.0 / (shape_sigma( k )*shape_sigma( k ));
          }
        }//if( fit_shape )
        VectorXd start;
        if( fit.coef.size() )
        {
          start = VectorXd::Zero( num_all );
          start.head( num ) = fit.coef.head( num );
        }
        fit = fit_poisson( counts, X, nonneg, P, mean, zero, nullptr, start.size() ? &start : nullptr, 25, m_options.cancel_flag );
        if( !pass )
          level = m_basis.level( m_basis.columns * fit.coef.head( num_knot ) );
        if( fit_shape )
        {
          for( int k = 0; k < 5; ++k )
            shape[k] += std::min( 0.25, std::max( -0.25, fit.coef[num+k] ) );
          for( Eigen::Index i = 0; i < num_found; ++i )
            energies[num_known+i] += std::min( 0.2, std::max( -0.2, fit.coef[num+5+i] ) ) * start_fwhm( energies[num_known+i] );
          set_line_columns( energies, shape );
          fit.coef.conservativeResize( num );
        }
      }//for( passes )

      MatrixXd test_columns( nbin(), test_energies.size() );
      for( size_t i = 0; i < test_energies.size(); ++i )
        test_columns.col( i ) = line_column( test_energies[i], shape );
      const VectorXd w = fit.model.cwiseMax( 0.3 ).cwiseInverse();
      const VectorXd excess = test_columns.transpose() * w.cwiseProduct( counts - fit.model );
      const VectorXd variance = test_columns.cwiseAbs2().transpose() * w;
      double best = 5.0;
      int which = -1;
      for( size_t i = 0; i < test_energies.size(); ++i )
      {
        const double e = test_energies[i], z = excess[i] / std::sqrt( std::max( variance[i], 1.0E-300 ) );
        const bool is_new = std::all_of( begin(energies), end(energies), [&]( const double known ){
          return std::fabs( known - e ) > 0.4*start_fwhm( e );
        } );
        if( is_new && (z > best) )
        {
          best = z;
          which = static_cast<int>( i );
        }
      }
      if( (which < 0) || (found == 8) )
        break;
      energies.push_back( test_energies[which] );
      seen_at.push_back( test_energies[which] );
      set_line_columns( energies, shape );
      fit.coef.conservativeResize( num + 1 );
      fit.coef[num] = 1.0;
    }//for( peaks found in the record )

    const Eigen::Index num_line = m_line_columns.cols(), num = num_knot + num_line;
    MatrixXd H = fit.information;
    H.diagonal().array() += 1.0E-12;
    const MatrixXd V = H.llt().solve( MatrixXd::Identity( num, num ) );
    const double scale = m_input.background_scale;
    m_offset = scale * (m_basis.columns * fit.coef.head( num_knot ));
    m_line_means = scale * fit.coef.tail( num_line );
    m_line_precisions.resize( num_line );
    for( Eigen::Index i = 0; i < num_line; ++i )
      m_line_precisions[i] = 1.0 / (scale*scale*std::max( V( num_knot + i, num_knot + i ), 1.0 ));
  }//fit_background()

  /** Without a background record: natural background as sources, at whatever amount the spectrum shows.  Nothing tells
   a requested source's line from the same line of the background, so the source takes it: Th228 leaves the natural
   Th232 only the lines of Ac228, and Na22 takes the 511 keV peak.  (LaBr3's own lines are always there.) */
  void set_background_sources()
  {
    m_offset = VectorXd::Zero( nbin() );
    vector<double> requested_lines;
    bool annihilation_requested = false;
    for( const Source &s : m_input.sources )
    {
      double strongest = 0.0;
      for( const Photon &p : s.photons )
        strongest = std::max( strongest, p.xray ? 0.0 : p.yield );
      for( const Photon &p : find_relevant( s ) )
      {
        requested_lines.push_back( p.energy );
        annihilation_requested = annihilation_requested
                          || ((std::fabs( p.energy - 511.0 ) < 0.5*start_fwhm( 511.0 )) && (p.yield > 0.01*strongest));
      }
    }

    vector<double> lines, candidates;
    if( !annihilation_requested )
      candidates.push_back( 511.0 );
    vector<string> names{ "K40", "Ra226", "Th232" };
    if( has_lanthanum( m_input.det_type ) )
    {
      candidates.push_back( sk_labr_self_lines[0] );
      Source own;
      own.name = "LaBr3 crystal";
      own.fixed_ratios = true;
      for( const pair<double,double> &line : sk_labr_own_pair )
        own.photons.push_back( { line.first, line.second, false } );
      m_background_sources.push_back( add_source( own ) );
    }
    for( const double e : candidates )
    {
      if( in_range( e ) )
        lines.push_back( e );
    }
    set_line_columns( lines, m_line_shape );
    m_line_means = VectorXd::Zero( lines.size() );
    m_line_precisions = VectorXd::Constant( lines.size(), 1.0E-12 );

    const SandiaDecay::SandiaDecayDataBase * const db = DecayDataBaseServer::database();
    for( const string &name : names )
    {
      const bool requested = std::any_of( begin(m_input.sources), end(m_input.sources), [&name]( const Source &s ){ return s.name == name; } );
      const SandiaDecay::Nuclide * const nuclide = (requested || !db) ? nullptr : db->nuclide( name );
      if( !nuclide )
        continue;
      Source natural = SceneFit::detail::make_source( nuclide );
      natural.photons.erase( std::remove_if( begin(natural.photons), end(natural.photons), [&requested_lines]( const Photon &p ){
        return std::any_of( begin(requested_lines), end(requested_lines), [&p]( const double e ){ return std::fabs( e - p.energy ) < 0.05; } );
      } ), end(natural.photons) );
      if( !natural.photons.empty() )
        m_background_sources.push_back( add_source( natural ) );
    }
  }//set_background_sources()

  /** Where even a photon scattered straight back stays within half a peak width of its line (below ~30 keV; more with
   coarse channels), nothing tells scatter from the line: it counts as the line, not as continuum.  Else a lone x-ray
   peak could be explained as all scatter. */
  void set_in_line_scatter()
  {
    const vector<double> &c = m_tables.photon_centers;
    for( const double e : c )
    {
      const double half_width = 0.5*resolution( e ), backscattered = e / (1.0 + 2.0*e/510.999);
      const bool all_in_line = ((e - backscattered) < half_width);
      m_in_line_from.push_back( all_in_line ? (std::upper_bound( begin(c), end(c), e - half_width ) - begin(c)) : Tables::sk_num_photon );
    }
  }

  /** Counts per bin of a photon spectrum that reaches a crystal: its partial deposits, and the full energy of those of
   its photons that are not part of a line (may be empty). */
  VectorXd deposits( const Tables::Crystal &crystal, const VectorXd &photons, const VectorXd &not_in_line ) const
  {
    VectorXd d = crystal.partial * photons;
    for( Eigen::Index j = 0; j < not_in_line.size(); ++j )
      d[m_tables.deposit_of_photon[j]] += crystal.full_energy[j] * not_in_line[j];
    return m_deposit_shapes * d;
  }

  VectorXd scatter_deposits( const Tables::Crystal &crystal, const MatrixXd &scatter, const VectorXd &photons ) const
  {
    VectorXd not_in_line = VectorXd::Zero( Tables::sk_num_photon );
    for( Eigen::Index j = 0; j < photons.size(); ++j )
    {
      if( photons[j] > 0.0 )
        not_in_line.head( m_in_line_from[j] ) += photons[j] * scatter.col( j ).head( m_in_line_from[j] );
    }
    return deposits( crystal, scatter * photons, not_in_line );
  }

  const Tables::Crystal &middle_crystal() const
  {
    const vector<Tables::Crystal> &list = m_tables.crystals[static_cast<int>( m_class )];
    return list[list.size()/2];
  }

  VectorXd photon_spectrum( const vector<Photon> &photons ) const
  {
    VectorXd s = VectorXd::Zero( Tables::sk_num_photon );
    const vector<double> &g = m_tables.photon_edges;
    for( const Photon &p : photons )
    {
      if( (p.energy > g.front()) && (p.energy < g.back()) )
        s[(std::lower_bound( begin(g), end(g), p.energy ) - begin(g)) - 1] += p.yield;
    }
    return s;
  }

  void set_common_columns()
  {
    const Tables::Crystal &crystal = middle_crystal();
    vector<VectorXd> columns;
    const VectorXd annihilation = photon_spectrum( { { 511.0, 1.0, false } } );
    columns.push_back( deposits( crystal, annihilation, VectorXd() ) );
    columns.push_back( scatter_deposits( crystal, m_tables.scatter[sk_water_8], annihilation ) );
    columns.push_back( scatter_deposits( crystal, m_tables.scatter[sk_iron_12], annihilation ) );
    columns.push_back( scatter_deposits( crystal, m_tables.walls[0], annihilation ) );

    // Smooth, bremsstrahlung-like terms: falling exponentials seen by the crystal
    vector<double> total( Tables::sk_num_photon );
    for( int j = 0; j < Tables::sk_num_photon; ++j )
      total[j] = crystal.full_energy[j] + crystal.partial.col( j ).sum();
    for( const double slope : { 15.0, 40.0, 100.0, 250.0, 700.0, 2500.0 } )
    {
      VectorXd d( Tables::sk_num_deposit );
      for( int k = 0; k < Tables::sk_num_deposit; ++k )
      {
        const double e = m_tables.deposit_centers[k];
        d[k] = std::exp( -e/slope ) * interp( e, m_tables.photon_centers, total )
               * (m_tables.deposit_edges[k+1] - m_tables.deposit_edges[k]);
      }
      columns.push_back( m_deposit_shapes * d );
    }
    m_common_columns = normalized( columns );
  }//set_common_columns()

  MatrixXd normalized( const vector<VectorXd> &columns ) const
  {
    vector<const VectorXd *> used;
    for( const VectorXd &c : columns )
    {
      if( c.sum() > 1.0E-30 )
        used.push_back( &c );
    }
    MatrixXd m( nbin(), used.size() );
    for( size_t i = 0; i < used.size(); ++i )
      m.col( i ) = *used[i] / used[i]->sum();
    return m;
  }

  /** The photons that are at least 1E-4 of the strongest gamma's area (x-rays: of the strongest line's) bare, or 1E-3
   behind some shield: a weak line may be all that a thick one lets through. */
  vector<Photon> find_relevant( const Source &source ) const
  {
    const size_t n = source.photons.size();
    vector<char> keep( n, 0 );
    vector<double> efficiency( n );
    for( size_t i = 0; i < n; ++i )
      efficiency[i] = generic_efficiency( m_class, source.photons[i].energy );
    vector<Scene> shields{ { Shield::None, 0.0 } };
    for( const double x : { 4.0, 12.0, 30.0, 60.0, 100.0, 250.0 } )
      shields.push_back( { Shield::Iron, x } );
    for( const double x : { 0.5, 2.0, 6.0, 15.0, 30.0, 55.0, 140.0 } )
      shields.push_back( { Shield::Lead, x } );
    for( const Scene &shield : shields )
    {
      const bool bare = (shield.shield == Shield::None);
      vector<double> area( n );
      double max_gamma = 0.0, max_any = 0.0;
      for( size_t i = 0; i < n; ++i )
      {
        const Photon &p = source.photons[i];
        area[i] = p.yield * (bare ? 1.0 : efficiency[i]*std::exp( -shield.thickness*shield_mu( shield.shield, p.energy ) ));
        max_any = std::max( max_any, area[i] );
        if( !p.xray )
          max_gamma = std::max( max_gamma, area[i] );
      }
      for( size_t i = 0; i < n; ++i )
      {
        const double needed = source.photons[i].xray ? (bare ? 1.0E-5 : 1.0E-4)*max_any : (bare ? 1.0E-4 : 1.0E-3)*max_gamma;
        keep[i] = keep[i] || ((area[i] > 0.0) && (area[i] >= needed));
      }
    }
    vector<Photon> answer;
    for( size_t i = 0; i < n; ++i )
    {
      if( keep[i] )
        answer.push_back( source.photons[i] );
    }
    return answer;
  }//find_relevant(...)

  vector<Feature> make_features( const size_t source_index, vector<Photon> photons, const bool is_background ) const
  {
    const double below = m_lower - 1.5*start_fwhm( m_lower ), above = upper_energy() + 1.5*start_fwhm( upper_energy() );
    photons.erase( std::remove_if( begin(photons), end(photons), [=]( const Photon &p ){
      return !(p.energy > below) || !(p.energy < above) || !(p.yield > 0.0);
    } ), end(photons) );
    std::stable_sort( begin(photons), end(photons), []( const Photon &a, const Photon &b ){ return a.energy < b.energy; } );
    vector<Feature> features;
    if( photons.empty() )
      return features;

    // Lines within 0.08 FWHM become one (nuclides with thousands of lines)
    struct Line { double energy, yield, weight, strongest, strongest_yield; };
    vector<Line> lines;
    {
      vector<double> energies{ below };
      for( const Photon &p : photons )
        energies.push_back( p.energy );
      const vector<double> u = warp( energies, [this]( const double e ){ return start_fwhm( e ); } );
      long previous = -1;
      double sum_e = 0.0;
      for( size_t i = 0; i < photons.size(); ++i )
      {
        const long cell = static_cast<long>( std::floor( u[i+1]/0.08 ) );
        if( lines.empty() || (cell != previous) )
        {
          lines.push_back( { 0.0, 0.0, 0.0, 0.0, 0.0 } );
          sum_e = 0.0;
        }
        previous = cell;
        lines.back().yield += photons[i].yield;
        sum_e += photons[i].yield * photons[i].energy;
        lines.back().energy = sum_e / lines.back().yield;
        if( photons[i].yield > lines.back().strongest_yield )
        {
          lines.back().strongest_yield = photons[i].yield;
          lines.back().strongest = photons[i].energy;
        }
      }
      for( Line &l : lines )
        l.weight = l.yield * std::max( generic_efficiency( m_class, l.energy ), 1.0E-12 );
    }

    struct Group { vector<Line> lines; double energy, fwhm; };
    const auto center = []( const vector<Line> &v ) -> double {
      double we = 0.0, w = 0.0;
      for( const Line &l : v )
      {
        we += l.weight*l.energy;
        w += l.weight;
      }
      return we / std::max( w, 1.0E-300 );
    };
    vector<Group> groups;
    for( const Line &l : lines )
    {
      if( !groups.empty() && ((l.energy - groups.back().lines.front().energy) < 0.04*resolution( l.energy )) )
        groups.back().lines.push_back( l );
      else
        groups.push_back( { { l }, 0.0, 0.0 } );
    }
    for( Group &g : groups )
    {
      g.energy = center( g.lines );
      g.fwhm = resolution( g.energy );
    }
    while( groups.size() > 1 )
    {
      size_t closest = 0;
      double least = std::numeric_limits<double>::infinity();
      for( size_t i = 0; (i + 1) < groups.size(); ++i )
      {
        const double d = (groups[i+1].energy - groups[i].energy) / groups[i].fwhm;
        if( d < least )
        {
          least = d;
          closest = i;
        }
      }
      if( (least >= sk_group_separation) && !m_sources[source_index].fixed_ratios )
        break;
      Group &g = groups[closest];
      g.lines.insert( end(g.lines), begin(groups[closest+1].lines), end(groups[closest+1].lines) );
      groups.erase( begin(groups) + closest + 1 );
      g.energy = center( g.lines );
      g.fwhm = resolution( g.energy );
    }//while( merging )

    double max_weight = 0.0;
    for( const Group &g : groups )
    {
      Feature f;
      f.source = source_index;
      f.energy = g.energy;
      double strongest = -1.0;
      for( const Line &l : g.lines )
      {
        f.weight += l.weight;
        f.energies.push_back( l.energy );
        f.weights.push_back( l.weight );
        f.yields.push_back( l.yield );
        if( l.weight > strongest )
        {
          strongest = l.weight;
          f.dominant_energy = l.strongest;
        }
      }
      if( !(f.weight > 0.0) )
        continue;
      for( double &w : f.weights )
        w /= f.weight;
      if( in_range( f.energy ) )
      {
        max_weight = std::max( max_weight, f.weight );
        features.push_back( std::move( f ) );
      }
    }
    if( is_background )
    {
      features.erase( std::remove_if( begin(features), end(features), [max_weight]( const Feature &f ){
        return f.weight <= 3.0E-3*max_weight;
      } ), end(features) );
    }
    return features;
  }//make_features(...)

  /** Natural background and hidden sources get fewer scenes than requested ones. */
  enum class Role : size_t { Requested, Background, Hidden };

  const SourceBlock &block( const size_t source_index, const Role role, const bool coarse )
  {
    const bool background = (role != Role::Requested), hidden = (role == Role::Hidden);
    const array<size_t,3> key{ { source_index, static_cast<size_t>( role ), static_cast<size_t>( coarse ) } };
    const auto pos = m_blocks.find( key );
    if( pos != end(m_blocks) )
      return pos->second;

    const Source source = m_sources[source_index];
    SourceBlock b;
    b.relevant = find_relevant( source );
    b.features = make_features( source_index, b.relevant, background );
    const VectorXd emitted = photon_spectrum( source.photons );
    vector<double> ln_photon;
    for( const double e : m_tables.photon_centers )
      ln_photon.push_back( std::log( e ) );

    const vector<Tables::Crystal> &all_crystals = m_tables.crystals[static_cast<int>( m_class )];
    vector<const Tables::Crystal *> crystals;
    if( background || coarse )
      crystals.push_back( &middle_crystal() );
    else
      for( const Tables::Crystal &c : all_crystals )
        crystals.push_back( &c );

    vector<VectorXd> continua, areas;
    for( size_t s = 0; s < sk_scenes.size(); ++s )
    {
      if( background && !(hidden ? is_hidden_scene( s ) : is_background_scene( s )) )
        continue;
      if( source.is_element && !is_xray_scene( s ) )
        continue;
      const VectorXd uncollided = m_tables.transmission[s].cwiseProduct( emitted );
      const MatrixXd &scatter = m_tables.scatter[s];
      VectorXd in_line = VectorXd::Zero( Tables::sk_num_photon );   // scattered photons that are, per emitted one
      for( Eigen::Index j = 0; j < scatter.cols(); ++j )
        in_line[j] = scatter.col( j ).tail( Tables::sk_num_photon - m_in_line_from[j] ).sum();
      for( const Tables::Crystal * const crystal : crystals )
      {
        VectorXd continuum = deposits( *crystal, uncollided, VectorXd() );
        if( scatter.size() )
          continuum += scatter_deposits( *crystal, scatter, emitted );
        VectorXd area = VectorXd::Zero( b.features.size() );
        for( size_t i = 0; i < b.features.size(); ++i )
        {
          const Feature &f = b.features[i];
          for( size_t l = 0; l < f.energies.size(); ++l )
          {
            const double ln_e = std::log( f.energies[l] );
            const double reaching = std::exp( interp_log_transmission( s, ln_e, ln_photon ) )
                                    + interp( ln_e, ln_photon.data(), in_line.data(), ln_photon.size() );
            area[i] += f.yields[l] * reaching * interp( ln_e, ln_photon.data(), crystal->full_energy.data(), ln_photon.size() );
          }
        }
        continua.push_back( std::move( continuum ) );
        areas.push_back( std::move( area ) );
      }//for( crystals )
    }//for( scenes )

    // Scenes that show next to nothing are left out; the others are scaled to one count
    double most = 0.0;
    vector<double> sums;
    for( size_t i = 0; i < continua.size(); ++i )
    {
      sums.push_back( continua[i].sum() + areas[i].sum() );
      most = std::max( most, sums.back() );
    }
    vector<size_t> used;
    for( size_t i = 0; i < sums.size(); ++i )
    {
      if( (sums[i] > 1.0E-9*most) && (sums[i] > 0.0) )
        used.push_back( i );
    }
    b.scenes.resize( nbin(), used.size() );
    b.areas.resize( b.features.size(), used.size() );
    for( size_t i = 0; i < used.size(); ++i )
    {
      b.scenes.col( i ) = continua[used[i]] / sums[used[i]];
      b.areas.col( i ) = areas[used[i]] / sums[used[i]];
    }

    // Photons scattered back by walls and ground, bare or through a shield
    vector<VectorXd> walls;
    vector<size_t> wall_scenes{ sk_no_shield };
    if( !background )
      wall_scenes = { sk_no_shield, sk_iron_4, sk_lead_2, sk_lead_30 };
    for( const MatrixXd &wall : m_tables.walls )
    {
      for( const size_t s : wall_scenes )
        walls.push_back( scatter_deposits( middle_crystal(), wall, m_tables.transmission[s].cwiseProduct( emitted ) ) );
    }
    b.walls = normalized( walls );
    return m_blocks.emplace( key, std::move( b ) ).first->second;
  }//block(...)

  double interp_log_transmission( const size_t scene, const double ln_energy, const vector<double> &ln_photon ) const
  {
    const VectorXd &t = m_tables.transmission[scene];
    const size_t n = ln_photon.size();
    if( !(ln_energy > ln_photon.front()) )
      return std::log( std::max( t[0], 1.0E-300 ) );
    if( ln_energy >= ln_photon.back() )
      return std::log( std::max( t[n-1], 1.0E-300 ) );
    const size_t i = static_cast<size_t>( std::upper_bound( begin(ln_photon), end(ln_photon), ln_energy ) - begin(ln_photon) );
    const double a = std::log( std::max( t[i-1], 1.0E-300 ) ), b = std::log( std::max( t[i], 1.0E-300 ) );
    return a + (b - a)*(ln_energy - ln_photon[i-1])/(ln_photon[i] - ln_photon[i-1]);
  }

  // The lines' shape: width and shift corrections, and the tail
  double shape_sigma( const int k ) const { return (k < 3) ? m_widths.sigma[k] : sk_shape_sigma[k]; }
  double line_fwhm( const Shape &shape, const double e ) const
  {
    const double x = shape_x( e );
    return start_fwhm( e ) * std::exp( std::min( 1.0, std::max( -1.0, shape[0] + shape[1]*x + shape[2]*x*x ) ) );
  }
  double line_position( const Shape &shape, const double e ) const
  {
    return e + (shape[3] + shape[4]*shape_x( e )) * start_fwhm( e );
  }

  MatrixXd gaussian_lines( const TiedFit &t ) const
  {
    MatrixXd m = MatrixXd::Zero( nbin(), t.features.size() );
    for( size_t i = 0; i < t.features.size(); ++i )
    {
      const Feature &f = *t.features[i];
      for( size_t l = 0; l < f.energies.size(); ++l )
      {
        const double mean = line_position( t.shape, f.energies[l] );
        add_gaussian( m_edges, mean, line_fwhm( t.shape, mean ), f.weights[l], m.col( i ).data() );
      }
    }
    return m;
  }

  /** The lines with a one-sided exponential of `length` FWHM folded in. */
  MatrixXd tailed_lines( const TiedFit &t, const double length ) const
  {
    MatrixXd m = MatrixXd::Zero( nbin(), t.features.size() );
    for( size_t i = 0; i < t.features.size(); ++i )
    {
      const Feature &f = *t.features[i];
      for( size_t l = 0; l < f.energies.size(); ++l )
      {
        const double mean = line_position( t.shape, f.energies[l] ), w = line_fwhm( t.shape, f.energies[l] );
        const double sigma = w / sk_fwhm_per_sigma, tau = length*w;
        for( size_t b = 0; b < nbin(); ++b )
        {
          const double d = 0.5*(m_edges[b] + m_edges[b+1]) - mean;
          if( (d > 8.0*sigma) || (d < -40.0*tau) )
            continue;
          m(b,i) += f.weights[l] * tailed_gaussian( d, sigma, tau ) * (m_edges[b+1] - m_edges[b]);
        }
      }
    }
    return m;
  }

  MatrixXd shaped_lines( const TiedFit &t ) const
  {
    MatrixXd m = (1.0 - t.tail[0] - t.tail[1]) * gaussian_lines( t );
    for( size_t k = 0; k < sk_tail_length.size(); ++k )
    {
      if( t.tail[k] > 0.0 )
        m += t.tail[k] * tailed_lines( t, sk_tail_length[k] );
    }
    return m;
  }

  /** Adds a line's derivatives by its ln( width ), and by its shift in starting FWHM. */
  void add_line_derivatives( const Shape &shape, const double energy, const double area, VectorXd &by_width, VectorXd &by_shift ) const
  {
    const double norm = 1.0 / std::sqrt( 2.0*PhysicalUnits::pi );
    const double k = sk_fwhm_per_sigma / line_fwhm( shape, energy ), mean = line_position( shape, energy ), start = start_fwhm( energy );
    double prev_u = (m_edges[0] - mean)*k, prev_p = norm*std::exp( -0.5*prev_u*prev_u );
    for( size_t b = 0; b < nbin(); ++b )
    {
      const double u = (m_edges[b+1] - mean)*k, p = (std::fabs( u ) < 38.0) ? norm*std::exp( -0.5*u*u ) : 0.0;
      by_width[b] += area*(prev_u*prev_p - u*p);
      by_shift[b] += area*(prev_p - p)*k*start;
      prev_u = u;
      prev_p = p;
    }
  }

  /** Adds a line's derivatives by the parameters of `shape`. */
  void add_shape_derivatives( const Shape &shape, const double energy, const double area, MatrixXd &D ) const
  {
    VectorXd by_width = VectorXd::Zero( nbin() ), by_shift = VectorXd::Zero( nbin() );
    add_line_derivatives( shape, energy, area, by_width, by_shift );
    const double x = shape_x( energy );
    D.col( 0 ) += by_width;
    D.col( 1 ) += x*by_width;
    D.col( 2 ) += x*x*by_width;
    D.col( 3 ) += by_shift;
    D.col( 4 ) += x*by_shift;
  }

  /** Derivatives of the lines' part of the model with respect to `TiedFit::shape`, for the given areas. */
  MatrixXd shape_derivatives( const TiedFit &t, const VectorXd &areas ) const
  {
    MatrixXd D = MatrixXd::Zero( nbin(), 5 );
    for( size_t i = 0; i < t.features.size(); ++i )
    {
      const Feature &f = *t.features[i];
      for( size_t l = 0; (areas[i] > 0.0) && (l < f.energies.size()); ++l )
        add_shape_derivatives( t.shape, f.energies[l], areas[i]*f.weights[l], D );
    }
    return D;
  }//shape_derivatives(...)

  void assemble( const Hypothesis &h, TiedFit &t )
  {
    vector<const SourceBlock *> blocks;
    for( const size_t i : h.requested )
      blocks.push_back( &block( i, Role::Requested, h.coarse ) );
    const auto is_hidden = [&h]( const size_t i ){ return std::find( begin(h.hidden), end(h.hidden), i ) != end(h.hidden); };
    for( const size_t i : m_background_sources )
    {
      if( !is_hidden( i ) )
        blocks.push_back( &block( i, Role::Background, false ) );
    }
    for( const size_t i : h.hidden )
      blocks.push_back( &block( i, Role::Hidden, false ) );
    Eigen::Index num_scene = 0, num_wall = 0, num_feature = 0;
    for( const SourceBlock * const b : blocks )
    {
      num_scene += b->scenes.cols();
      num_wall += b->walls.cols();
      num_feature += b->areas.rows();
    }
    t.features.clear();
    t.scenes.resize( nbin(), num_scene );
    t.areas = MatrixXd::Zero( num_feature, num_scene );
    t.extras.resize( nbin(), num_wall + m_common_columns.cols() );
    Eigen::Index scene = 0, wall = 0, feature = 0;
    for( const SourceBlock * const b : blocks )
    {
      t.scenes.middleCols( scene, b->scenes.cols() ) = b->scenes;
      t.areas.block( feature, scene, b->areas.rows(), b->areas.cols() ) = b->areas;
      t.extras.middleCols( wall, b->walls.cols() ) = b->walls;
      for( const Feature &f : b->features )
        t.features.push_back( &f );
      scene += b->scenes.cols();
      wall += b->walls.cols();
      feature += b->areas.rows();
    }
    t.extras.rightCols( m_common_columns.cols() ) = m_common_columns;
  }//assemble(...)

  /** How plainly a peak stands out of all counts at its place, `model`. */
  double visibility( const double mean, const double fwhm, const double area, const VectorXd &model ) const
  {
    double counts = 0.0;
    for( size_t i = 0; i < nbin(); ++i )
      counts += model[i] * std::max( 0.0, std::min( m_edges[i+1], mean + 0.6*fwhm ) - std::max( m_edges[i], mean - 0.6*fwhm ) )
                / (m_edges[i+1] - m_edges[i]);
    // 84 % of a Gaussian is within 0.6 FWHM
    return 0.84*area / std::sqrt( std::max( counts, 1.0 ) );
  }

  /** Next to no prior, only to keep unused columns finite. */
  VectorXd weak_precision( const MatrixXd &X ) const
  {
    const VectorXd w = m_counts.cwiseMax( 1.0 ).cwiseInverse();
    return (1.0E-10 * (X.cwiseAbs2().transpose() * w)).array() + 1.0E-14;
  }

  const TiedFit &tied_fit( const Hypothesis &h )
  {
    const auto pos = m_tied_fits.find( h );
    return (pos != end(m_tied_fits)) ? pos->second : m_tied_fits.emplace( h, fit_tied( h, nullptr ) ).first->second;
  }

  void widen_beside_crystal( const TiedFit &t, const MatrixXd &X, const PoissonFit &fit, const VectorXd &spread,
                             const vector<int> &active, const Eigen::Index i_area, VectorXd &sigma ) const;

  /** Corrects the lines' shape with everything but them and the continuum's deviation held, and the areas of the plain ones
   free: with the areas held to the sources' predictions, a line predicted too small is made narrower to reach its peak's
   top, and the others with it. */
  void fit_shape( TiedFit &t ) const;

  /** `start`: where to start the lines' shape from (null: the starting widths, no shift or tail). */
  TiedFit fit_tied( const Hypothesis &h, const TiedFit * const start );
};//class Model


void Model::fit_shape( TiedFit &t ) const
{
  const Eigen::Index num_scene = t.scenes.cols(), num_extra = t.extras.cols(), num_knot = m_basis.size();
  const Eigen::Index num_tail = static_cast<Eigen::Index>( sk_tail_length.size() );
  VectorXd areas = t.areas * t.coef.head( num_scene );
  vector<Eigen::Index> plain;
  for( Eigen::Index i = 0; i < areas.size(); ++i )
  {
    const double mean = line_position( t.shape, t.features[i]->energy );
    if( in_range( mean ) && (visibility( mean, line_fwhm( t.shape, mean ), areas[i], m_counts ) > sk_visible_z) )
      plain.push_back( i );
  }
  if( plain.empty() )
    return;
  const Eigen::Index num_plain = static_cast<Eigen::Index>( plain.size() ), i_shape = num_knot + num_plain, i_tail = i_shape + 5, num = i_tail + num_tail;
  VectorXd held = m_offset + t.scenes*t.coef.head( num_scene ) + t.extras*t.coef.segment( num_scene, num_extra )
                  + m_line_columns*t.coef.tail( m_line_columns.cols() );
  VectorXd plain_areas = VectorXd::Zero( areas.size() ), start = VectorXd::Zero( num );
  start.head( num_knot ) = t.coef.segment( num_scene + num_extra, num_knot );
  for( Eigen::Index k = 0; k < num_plain; ++k )
  {
    plain_areas[plain[k]] = start[num_knot+k] = areas[plain[k]];
    areas[plain[k]] = 0.0;
  }
  held += t.lines*areas;
  const VectorXd level = m_basis.level( (held + m_basis.columns*start.head( num_knot )).cwiseMax( 0.3 ) );

  for( int pass = 0; pass < 3; ++pass )
  {
    // As in fit_tied(): the tail is estimated anew, on lines without one
    const MatrixXd gauss = gaussian_lines( t );
    MatrixXd X( nbin(), num ), P = MatrixXd::Zero( num, num );
    X.leftCols( num_knot ) = m_basis.columns;
    for( Eigen::Index k = 0; k < num_plain; ++k )
      X.col( num_knot+k ) = gauss.col( plain[k] );
    X.middleCols( i_shape, 5 ) = shape_derivatives( t, plain_areas );
    for( Eigen::Index k = 0; k < num_tail; ++k )
      X.col( i_tail+k ) = (tailed_lines( t, sk_tail_length[k] ) - gauss) * plain_areas;

    vector<char> nonneg( num, 1 );
    std::fill( begin(nonneg), begin(nonneg) + num_knot, 0 );
    std::fill( begin(nonneg) + i_shape, begin(nonneg) + i_tail, 0 );
    VectorXd mean = VectorXd::Zero( num );
    P.diagonal() = weak_precision( X );
    P.topLeftCorner( num_knot, num_knot ) = m_basis.deviation_precision( level, false );
    for( int k = 0; k < 5; ++k )
    {
      const bool held = (k >= 3) && !m_options.fit_energy_scale;
      mean[i_shape+k] = -t.shape[k];
      P( i_shape+k, i_shape+k ) = held ? 1.0E12 : 1.0/(shape_sigma( k )*shape_sigma( k ));
    }
    for( Eigen::Index k = 0; k < num_tail; ++k )
      P( i_tail+k, i_tail+k ) = 1.0/(sk_tail_sigma*sk_tail_sigma);

    const VectorXd extra_variance = (sk_tied_shape_error*(gauss*plain_areas)).cwiseAbs2();
    const PoissonFit fit = fit_poisson( m_counts, X, nonneg, P, mean, held, &extra_variance, &start, 8, m_options.cancel_flag );
    for( int k = 0; k < 5; ++k )
      t.shape[k] += std::min( 0.25, std::max( -0.25, fit.coef[i_shape+k] ) );
    double sum = 0.0;
    for( Eigen::Index k = 0; k < num_tail; ++k )
      sum += fit.coef[i_tail+k];
    for( Eigen::Index k = 0; k < num_tail; ++k )
      t.tail[k] = fit.coef[i_tail+k] * std::min( 1.0, sk_max_tail/std::max( sum, 1.0E-9 ) );
    start.head( i_shape ) = fit.coef.head( i_shape );
    for( Eigen::Index k = 0; k < num_plain; ++k )
      plain_areas[plain[k]] = fit.coef[num_knot+k];
  }//for( passes )
  t.lines = shaped_lines( t );
}//Model::fit_shape(...)


Model::TiedFit Model::fit_tied( const Hypothesis &h, const TiedFit * const start )
{
  TiedFit t;
  if( start )
  {
    t.shape = start->shape;
    t.tail = start->tail;
  }
  assemble( h, t );
  t.lines = shaped_lines( t );
  const Eigen::Index num_scene = t.scenes.cols(), num_extra = t.extras.cols(), num_knot = m_basis.size(), num_line = m_line_columns.cols();
  const Eigen::Index i_dev = num_scene + num_extra, i_line = i_dev + num_knot, num = i_line + num_line;
  MatrixXd base( nbin(), num );   // everything but the requested and hidden lines
  base << t.scenes, t.extras, m_basis.columns, m_line_columns;
  const VectorXd weak = weak_precision( base );
  const VectorXd smooth_counts = smoothed( m_counts );
  const size_t num_tail = sk_tail_length.size();

  VectorXd model;
  MatrixXd P;
  // The first passes only find the neighbourhood: large relative errors, no deviation of the continuum.  The lines'
  // widths, positions and tail are corrected from the second to the last but one.
  const array<double,6> relative_error{ { 0.1, 0.05, 0.0, 0.0, 0.0, 0.0 } };
  for( size_t pass = 0; pass < relative_error.size(); ++pass )
  {
    const bool correct_shape = (pass >= 1) && (pass <= 4), shape_pass = correct_shape && !m_widths.is_seen();
    const Eigen::Index num_shape = shape_pass ? 5 : 0, num_all = num + (shape_pass ? num_shape + static_cast<Eigen::Index>( num_tail ) : 0);
    MatrixXd X( nbin(), num_all );
    X.leftCols( num ) = base;
    if( shape_pass )
    {
      // Tail fractions are estimated anew in each pass, on lines without one
      const MatrixXd gauss = gaussian_lines( t );
      const VectorXd areas = t.areas * t.coef.head( num_scene );
      X.leftCols( num_scene ) += gauss * t.areas;
      X.middleCols( num, 5 ) = shape_derivatives( t, areas );
      for( size_t k = 0; k < num_tail; ++k )
        X.col( num + 5 + k ) = (tailed_lines( t, sk_tail_length[k] ) - gauss) * areas;
    }else
    {
      X.leftCols( num_scene ) += t.lines * t.areas;
    }

    vector<char> nonneg( num_all, 1 );
    std::fill( begin(nonneg) + i_dev, begin(nonneg) + i_line, 0 );
    VectorXd mean = VectorXd::Zero( num_all );
    mean.segment( i_line, num_line ) = m_line_means;
    P = MatrixXd::Zero( num_all, num_all );
    P.diagonal().head( num ) = weak;
    P.diagonal().segment( i_line, num_line ) = m_line_precisions;
    const VectorXd now = pass ? VectorXd( (m_offset + base*t.coef).cwiseMax( 0.3 ) ) : VectorXd( smooth_counts.cwiseMax( 0.3 ) );
    P.block( i_dev, i_dev, num_knot, num_knot ) = m_basis.deviation_precision( m_basis.level( now ), (pass < 2) );
    if( shape_pass )
    {
      for( int k = 0; k < 5; ++k )
      {
        const bool held = (k >= 3) && !m_options.fit_energy_scale;
        nonneg[num+k] = 0;
        mean[num+k] = -t.shape[k];
        P( num+k, num+k ) = held ? 1.0E12 : 1.0/(shape_sigma( k )*shape_sigma( k ));
      }
      for( size_t k = 0; k < num_tail; ++k )
        P( num+5+k, num+5+k ) = 1.0/(sk_tail_sigma*sk_tail_sigma);
    }

    VectorXd extra_variance;
    if( relative_error[pass] > 0.0 )
      extra_variance = (relative_error[pass]*smooth_counts.cwiseMax( 1.0 )).cwiseAbs2();
    else
      extra_variance = (sk_tied_shape_error*(t.lines*(t.areas*t.coef.head( num_scene )))).cwiseAbs2();
    VectorXd start;
    if( pass )
    {
      start = VectorXd::Zero( num_all );
      start.head( num ) = t.coef;
    }
    const PoissonFit fit = fit_poisson( m_counts, X, nonneg, P, mean, m_offset, &extra_variance, pass ? &start : nullptr, 8, m_options.cancel_flag );
    t.coef = fit.coef.head( num );
    model = fit.model;
    if( shape_pass )
    {
      for( int k = 0; k < 5; ++k )
        t.shape[k] += std::min( 0.25, std::max( -0.25, fit.coef[num+k] ) );
      double sum = 0.0;
      for( size_t k = 0; k < num_tail; ++k )
        sum += fit.coef[num+5+k];
      for( size_t k = 0; k < num_tail; ++k )
        t.tail[k] = fit.coef[num+5+k] * std::min( 1.0, sk_max_tail/std::max( sum, 1.0E-9 ) );
      t.lines = shaped_lines( t );
    }else if( correct_shape )
    {
      fit_shape( t );
    }
  }//for( passes )

  const VectorXd variance = (0.5*(model + smooth_counts)).cwiseMax( 1.0 ) + (0.03*smooth_counts).cwiseAbs2();
  t.deviations = (m_counts - model).cwiseAbs2().cwiseQuotient( variance );
  const VectorXd continuum = t.coef.segment( i_dev, num_knot );
  t.quality = t.deviations.sum() + continuum.dot( P.block( i_dev, i_dev, num_knot, num_knot ) * continuum );
  for( int k = 0; k < 5; ++k )
    t.quality += std::pow( t.shape[k]/shape_sigma( k ), 2 );
  for( const double f : t.tail )
    t.quality += std::pow( f/sk_tail_sigma, 2 );
  t.quality += (t.coef.segment( i_line, num_line ) - m_line_means).cwiseAbs2().dot( m_line_precisions );
  return t;
}//Model::fit_tied(...)


/** A line at the LaBr3 crystal's own peak (K40's): their sum is well known, but the shares only as well as the peaks' width
 and position there, which the fit above took as given.  So their uncertainties are worked out anew with those free, and
 with neither line tied to its prediction - also when the fit left the crystal, which always has a peak, none. */
void Model::widen_beside_crystal( const TiedFit &t, const MatrixXd &X, const PoissonFit &fit, const VectorXd &spread,
                                  const vector<int> &active, const Eigen::Index i_area, VectorXd &sigma ) const
{
  const Eigen::Index num_feature = static_cast<Eigen::Index>( t.features.size() );
  Eigen::Index crystal = 0;
  while( (crystal < num_feature) && !m_sources[t.features[crystal]->source].fixed_ratios )
    ++crystal;
  if( crystal == num_feature )
    return;
  const double energy = t.features[crystal]->energy;
  vector<Eigen::Index> blend{ crystal };
  for( Eigen::Index j = 0; j < num_feature; ++j )
  {
    const double distance = std::fabs( t.features[j]->energy - energy ) / line_fwhm( t.shape, energy );
    if( (j != crystal) && (distance < sk_same_place_fwhm) && (fit.coef[i_area+j] > 0.0) )
      blend.push_back( j );
  }
  if( blend.size() < 2 )
    return;

  vector<int> used( active );
  const int crystal_column = static_cast<int>( i_area + crystal );
  if( std::find( begin(used), end(used), crystal_column ) == end(used) )
    used.push_back( crystal_column );
  const Eigen::Index n = static_cast<Eigen::Index>( used.size() );
  const VectorXd areas = fit.coef.tail( num_feature );
  const VectorXd weight = (fit.model.cwiseMax( 0.3 ) + (sk_loose_shape_error*(t.lines*areas)).cwiseAbs2()).cwiseInverse();
  const MatrixXd by_shape = shape_derivatives( t, areas ), weighted = weight.asDiagonal() * by_shape;
  MatrixXd H = MatrixXd::Zero( n + 5, n + 5 );
  H.topLeftCorner( n, n ) = submatrix( fit.information, used, used );
  H.bottomRightCorner( 5, 5 ) = by_shape.transpose() * weighted;
  for( Eigen::Index k = 0; k < n; ++k )
  {
    H.block( k, n, 1, 5 ) = X.col( used[k] ).transpose() * weighted;
    H.block( n, k, 5, 1 ) = H.block( k, n, 1, 5 ).transpose();
    const Eigen::Index j = used[k] - i_area;
    if( std::find( begin(blend), end(blend), j ) != end(blend) )
      H(k,k) -= 1.0/(spread[j]*spread[j]);
  }
  for( int k = 0; k < 5; ++k )
    H(n+k,n+k) += 1.0/(shape_sigma( k )*shape_sigma( k ));
  H.diagonal() = (H.diagonal()*(1.0 + 1.0E-9)).array() + 1.0E-14;
  const Eigen::LLT<MatrixXd> llt( H );
  if( llt.info() != Eigen::Success )
    return;
  for( Eigen::Index k = 0; k < n; ++k )
  {
    const Eigen::Index j = used[k] - i_area;
    if( std::find( begin(blend), end(blend), j ) != end(blend) )
      sigma[used[k]] = std::max( sigma[used[k]], std::sqrt( std::max( 0.0, llt.solve( VectorXd::Unit( n + 5, k ) )[k] ) ) );
  }
}//Model::widen_beside_crystal(...)


FullFit Model::fit( const Hypothesis &h )
{
  const TiedFit &t = tied_fit( h );
  const Eigen::Index num_scene = t.scenes.cols(), num_extra = t.extras.cols(), num_knot = m_basis.size(), num_line = m_line_columns.cols();
  const Eigen::Index i_dev = num_scene + num_extra, i_line = i_dev + num_knot, i_area = i_line + num_line;
  const Eigen::Index num_feature = t.areas.rows(), num = i_area + num_feature;
  MatrixXd X( nbin(), num );
  X << t.scenes, t.extras, m_basis.columns, m_line_columns, t.lines;
  vector<char> nonneg( num, 1 );
  std::fill( begin(nonneg) + i_dev, begin(nonneg) + i_line, 0 );

  // The scenes nearly fixed, each line free around its (now fixed) prediction
  const VectorXd scenes = t.coef.head( num_scene ), predicted = t.areas * scenes;
  VectorXd mean = VectorXd::Zero( num );
  mean.head( num_scene ) = scenes;
  mean.segment( i_line, num_line ) = m_line_means;
  mean.tail( num_feature ) = predicted;
  const VectorXd weak = weak_precision( X );
  const VectorXd scene_sigma = (sk_scene_spread*scenes).array() + 1.0E-3*scenes.sum() + 1.0;
  const VectorXd base_spread = (sk_line_spread*predicted).array() + 1.0;
  const VectorXd level = m_basis.level( (m_offset + X.leftCols( i_area )*t.coef).cwiseMax( 0.3 ) );

  VectorXd spread = base_spread, coef( num );
  coef << t.coef, predicted;
  PoissonFit fit;
  for( int pass = 0; pass < 3; ++pass )
  {
    if( pass )
    {
      // Upward, the price grows with the logarithm of the ratio: ten times the prediction is implausible, not
      // unthinkable
      for( Eigen::Index j = 0; j < num_feature; ++j )
      {
        const double area = coef[i_area+j], ratio = std::max( area + 1.0, 1.0E-6 ) / (predicted[j] + 1.0);
        spread[j] = (ratio > 1.02) ? std::max( base_spread[j], (area - predicted[j])*sk_line_spread/std::log( ratio ) ) : base_spread[j];
      }
    }
    MatrixXd P = MatrixXd::Zero( num, num );
    P.diagonal() = weak;
    P.diagonal().head( num_scene ) = scene_sigma.cwiseAbs2().cwiseInverse();
    P.diagonal().segment( i_line, num_line ) = m_line_precisions;
    P.diagonal().tail( num_feature ) = spread.cwiseAbs2().cwiseInverse();
    P.block( i_dev, i_dev, num_knot, num_knot ) = m_basis.deviation_precision( level, false );
    const VectorXd extra_variance = (sk_loose_shape_error*(t.lines*coef.tail( num_feature ))).cwiseAbs2();
    fit = fit_poisson( m_counts, X, nonneg, P, mean, m_offset, &extra_variance, &coef, 25, m_options.cancel_flag );
    coef = fit.coef;
  }//for( passes )

  // Uncertainties, over what is not at zero
  const MatrixXd &H = fit.information;
  const VectorXd gradient = H * coef;
  vector<char> active( num, 0 );
  vector<int> A;
  for( Eigen::Index i = 0; i < num; ++i )
  {
    active[i] = (coef[i] > 0.0) || !nonneg[i];
    if( active[i] )
      A.push_back( static_cast<int>( i ) );
  }
  MatrixXd covariance = MatrixXd::Zero( num, num );
  {
    MatrixXd HA = submatrix( H, A, A );
    HA.diagonal() = (HA.diagonal()*(1.0 + 1.0E-12)).array() + 1.0E-14;
    const Eigen::LLT<MatrixXd> llt( HA );
    if( llt.info() != Eigen::Success )
      throw std::runtime_error( "SceneFit: singular solution" );
    const MatrixXd V = llt.solve( MatrixXd::Identity( A.size(), A.size() ) );
    for( size_t k = 0; k < A.size(); ++k )
    {
      for( size_t l = 0; l < A.size(); ++l )
        covariance(A[k],A[l]) = V(k,l);
    }
  }
  VectorXd sigma = covariance.diagonal().cwiseMax( 0.0 ).cwiseSqrt();
  widen_beside_crystal( t, X, fit, spread, A, i_area, sigma );

  FullFit answer;
  answer.model = fit.model;
  VectorXd reported = VectorXd::Zero( nbin() );
  const set<size_t> requested( begin(h.requested), end(h.requested) );
  /** How plainly the data show a line, or lines too close together to tell apart, with their own predictions ignored:
   z, or 0 if too weak to report. */
  const auto presence = [&]( const vector<Eigen::Index> &group ) -> double {
    if( m_options.cancel_flag && m_options.cancel_flag->load() )
      throw std::runtime_error( "cancelled" );
    double area = 0.0, variance = 0.0, most_information = 0.0;
    vector<char> in_group( num, 0 );
    for( const Eigen::Index j : group )
    {
      area += coef[i_area+j];
      most_information = std::max( most_information, H( i_area+j, i_area+j ) - 1.0/(spread[j]*spread[j]) );
      in_group[i_area+j] = 1;
      for( const Eigen::Index k : group )
        variance += covariance( i_area+j, i_area+k );
    }
    const double joint_sigma = std::sqrt( std::max( variance, 0.0 ) );
    if( (area < sk_min_line_area) || (area < sk_present_z*joint_sigma) )
      return 0.0;
    // The common case with many sources: it would not be visible even if everything else were known
    if( area*std::sqrt( std::max( most_information, 0.0 ) ) < sk_visible_z )
      return 0.0;

    double z = 0.0, alone = 0.0;
    if( group.size() == 1 )
    {
      // What the data alone say: the line's own prediction taken out of its marginal
      const Eigen::Index j = group.front();
      const double tie = 1.0/(spread[j]*spread[j]), own_precision = 1.0/std::max( variance, 1.0E-12 ) - tie;
      if( (own_precision > 0.0) && (variance > 0.0) )
        alone = (area/std::max( variance, 1.0E-12 ) - predicted[j]*tie)/own_precision;
      z = std::max( 0.0, alone*std::sqrt( std::max( own_precision, 0.0 ) ) );
      if( (z < sk_exact_z_low) && (area < 6.0*joint_sigma) )
        return 0.0;
    }
    if( (group.size() > 1) || (z <= sk_exact_z_high) )
    {
      // Exactly: free the lines of their predictions, solve with and without them.  Scenes and walls at zero stay out.
      vector<int> U, W;
      for( int k = 0; k < static_cast<int>( num ); ++k )
      {
        if( !active[k] && (k < i_dev) )
          continue;
        if( !in_group[k] )
          W.push_back( static_cast<int>( U.size() ) );
        U.push_back( k );
      }
      MatrixXd Hf = submatrix( H, U, U );
      VectorXd gf = subvector( gradient, U );
      vector<char> nn, guess;
      for( size_t k = 0; k < U.size(); ++k )
      {
        nn.push_back( nonneg[U[k]] );
        guess.push_back( active[U[k]] );
        if( !in_group[U[k]] )
          continue;
        const Eigen::Index j = U[k] - i_area;
        const double tie = 1.0/(spread[j]*spread[j]);
        Hf(k,k) -= tie;
        gf[k] -= predicted[j]*tie;
      }
      const VectorXd with = NonNegQp::solve( Hf, gf, nn, guess );
      const double value_with = with.dot( Hf*with ) - 2.0*gf.dot( with );
      const MatrixXd H0 = submatrix( Hf, W, W );
      const VectorXd g0 = subvector( gf, W );
      vector<char> nn0, guess0;
      for( const int k : W )
      {
        nn0.push_back( nn[k] );
        guess0.push_back( (with[k] > 0.0) );
      }
      const VectorXd without = NonNegQp::solve( H0, g0, nn0, guess0 );
      const double value_without = without.dot( H0*without ) - 2.0*g0.dot( without );
      z = std::sqrt( std::max( 0.0, value_without - value_with ) );
      alone = 0.0;
      for( size_t k = 0; k < U.size(); ++k )
        alone += in_group[U[k]] ? with[k] : 0.0;
    }//if( test exactly )

    double data_sigma = ((z > 0.0) && (alone > 0.0)) ? alone/z : std::numeric_limits<double>::infinity();
    data_sigma = std::max( data_sigma, std::sqrt( area ) );
    return ((z >= sk_present_z) && (area >= sk_visible_z*data_sigma)) ? z : 0.0;
  };//presence lambda

  const DrawnPeak drawn = drawn_peak( t.tail );
  answer.drawn_area = drawn.area;
  vector<char> is_reported( num_feature, 0 );
  const auto report = [&]( const Eigen::Index j, const double area, const double area_sigma, const double z ){
    const Feature &f = *t.features[j];
    FittedLine line;
    line.feature = &f;
    line.mean = line_position( t.shape, f.energy ) + drawn.center*line_fwhm( t.shape, f.energy );
    line.fwhm = drawn.width*line_fwhm( t.shape, f.energy );
    line.net_area = line.area = area;
    line.sigma = std::max( area_sigma, 1.0E-3 );
    line.z = z;
    line.predicted = predicted[j];
    for( const Feature * const other : t.features )
      line.is_alone = line.is_alone && ((other->source == f.source) || (std::fabs( other->energy - f.energy ) > line.fwhm));
    answer.lines.push_back( line );
  };
  vector<Eigen::Index> undecided;
  vector<char> in_failed_group( num_feature, 0 );
  for( Eigen::Index j = 0; j < num_feature; ++j )
  {
    const Feature &f = *t.features[j];
    const Eigen::Index i = i_area + j;
    if( !requested.count( f.source ) )
      continue;
    const double z = presence( { j } );
    if( z > 0.0 )
    {
      report( j, coef[i], sigma[i], z );
      is_reported[j] = 1;
      reported += coef[i] * t.lines.col( j );
    }else if( coef[i] > 0.0 )
    {
      undecided.push_back( j );
    }
  }//for( features )

  /** The reported line nearest an energy, and how far it is in FWHM. */
  const auto nearest_line = [&answer]( const double energy, double &distance ) -> FittedLine * {
    FittedLine *nearest = nullptr;
    distance = std::numeric_limits<double>::infinity();
    for( FittedLine &line : answer.lines )
    {
      const double d = std::fabs( energy - line.feature->energy ) / line.fwhm;
      if( d < distance )
      {
        distance = d;
        nearest = &line;
      }
    }
    return nearest;
  };

  // Lines of several requested sources in one place (U235 and Ra226 at 186 keV, the plutonium isotopes): none is needed
  // when the others are there, but together they may be.  The one with the most counts gets the peak.
  std::sort( begin(undecided), end(undecided), [&]( const Eigen::Index a, const Eigen::Index b ){ return coef[i_area+a] > coef[i_area+b]; } );
  for( const Eigen::Index j : undecided )
  {
    const double energy = t.features[j]->energy, reach = sk_same_place_fwhm*line_fwhm( t.shape, energy );
    double distance = 0.0, area = 0.0, variance = 0.0;
    FittedLine * const there = nearest_line( energy, distance );
    if( is_reported[j] )
      continue;
    if( there && (distance < sk_same_place_fwhm) )
    {
      // Part of that peak
      is_reported[j] = 1;
      there->area += coef[i_area+j];
      reported += coef[i_area+j] * t.lines.col( j );
      continue;
    }
    vector<Eigen::Index> group;
    for( const Eigen::Index k : undecided )
    {
      if( !is_reported[k] && (std::fabs( t.features[k]->energy - energy ) < reach) )
        group.push_back( k );
    }
    const double z = ((group.size() > 1) && !in_failed_group[j]) ? presence( group ) : 0.0;
    for( const Eigen::Index k : group )
      in_failed_group[k] = 1;
    if( !(z > 0.0) )
      continue;
    for( const Eigen::Index k : group )
    {
      is_reported[k] = 1;
      area += coef[i_area+k];
      reported += coef[i_area+k] * t.lines.col( k );
      for( const Eigen::Index l : group )
        variance += covariance( i_area+k, i_area+l );
    }
    report( j, area, std::sqrt( std::max( variance, 0.0 ) ), z );
  }//for( undecided lines )


  const auto is_beside = []( const double distance ) -> bool {
    return (distance >= sk_neighbor_min_fwhm) && (distance < sk_neighbor_max_fwhm);
  };

  // The background's lines: under a peak they are part of it (of the nearest, if of several), as its gross area is
  // wanted; beside one, its refit must know them
  for( Eigen::Index b = 0; b < num_line; ++b )
  {
    const Eigen::Index i = i_line + b;
    double distance = 0.0;
    FittedLine * const nearest = nearest_line( m_line_energies[b], distance );
    if( has_background() && nearest && (distance < sk_neighbor_min_fwhm) )
    {
      nearest->area += coef[i];
      const auto known = [this,b]( const double e ){ return e == m_line_energies[b]; };
      const Feature &f = *nearest->feature;
      const bool strong = std::none_of( begin(t.features), end(t.features), [&f]( const Feature * const other ){
        return (other->source == f.source) && (f.weight < sk_strong_line*other->weight);
      } );
      if( !strong && std::none_of( begin(sk_background_lines), end(sk_background_lines), known )
          && std::none_of( begin(sk_labr_self_lines), end(sk_labr_self_lines), known ) )
        nearest->foreign_background += coef[i];
      reported += coef[i] * m_line_columns.col( b );
    }else if( is_beside( distance ) && (coef[i] > sk_neighbor_z*sigma[i]) )
    {
      Neighbor n;
      n.background = true;
      n.mean = line_position( m_line_shape, m_line_energies[b] );
      n.fwhm = line_fwhm( m_line_shape, m_line_energies[b] );
      // One the foreground does not show can not disturb a refit
      if( visibility( n.mean, n.fwhm, coef[i], fit.model ) < sk_neighbor_z )
        continue;
      n.area = coef[i];
      n.sigma = sigma[i];
      answer.neighbors.push_back( n );
    }
  }
  for( Eigen::Index j = 0; j < num_feature; ++j )
  {
    const Feature &f = *t.features[j];
    const bool crystal = m_sources[f.source].fixed_ratios;
    double distance = 0.0;
    nearest_line( f.energy, distance );
    if( requested.count( f.source ) || !(crystal ? (distance < sk_neighbor_max_fwhm) : is_beside( distance ))
        || (presence( { j } ) < sk_neighbor_z) )
      continue;
    if( crystal )
    {
      for( size_t l = 0; l < f.energies.size(); ++l )
      {
        Neighbor n;
        n.background = n.certain = n.crystal = true;
        n.mean = line_position( t.shape, f.energies[l] ) + drawn.center*line_fwhm( t.shape, f.energies[l] );
        n.fwhm = drawn.width*line_fwhm( t.shape, f.energies[l] );
        n.area = drawn.area*coef[i_area+j]*f.weights[l];
        n.sigma = sigma[i_area+j]*f.weights[l];
        answer.neighbors.push_back( n );
      }
      continue;
    }
    Neighbor n;
    n.background = (std::find( begin(h.hidden), end(h.hidden), f.source ) == end(h.hidden));
    n.mean = line_position( t.shape, f.energy ) + drawn.center*line_fwhm( t.shape, f.energy );
    n.fwhm = drawn.width*line_fwhm( t.shape, f.energy );
    n.area = drawn.area*coef[i_area+j];
    n.sigma = sigma[i_area+j];
    answer.neighbors.push_back( n );
  }
  answer.continuum = (answer.model - reported).cwiseMax( 0.0 );
  return answer;
}//Model::fit(...)


// ---- Which sources are there ----

/** Search peaks (z > 6, above 40 keV) that no source explains without heavy shielding, and that are neither
 background, nor escapes, nor the detector's own.  A peak where the natural background has a line, but the fit (which
 has it as a source, when there is no background record) is clearly wrong, is unexplained too: the 356 keV of Ba133
 and the 364 keV of I131 are at the 352 keV of Ra226. */
vector<SearchPeak> unexplained_peaks( Model &model, const vector<SearchPeak> &peaks, const Hypothesis &h )
{
  vector<double> known{ 511.0 };
  if( has_lanthanum( model.input().det_type ) )
    known.insert( end(known), { 37.4, 1472.0, 1436.0 } );
  vector<size_t> sources = h.requested;
  sources.insert( end(sources), begin(h.hidden), end(h.hidden) );
  for( const size_t s : sources )
  {
    const vector<Photon> &photons = model.source( s ).photons;
    vector<double> weight;
    double max_gamma = 0.0, max_any = 0.0;
    for( const Photon &p : photons )
    {
      weight.push_back( p.yield * generic_efficiency( model.crystal(), p.energy ) );
      max_any = std::max( max_any, weight.back() );
      if( !p.xray )
        max_gamma = std::max( max_gamma, weight.back() );
    }
    for( size_t i = 0; i < photons.size(); ++i )
    {
      const double e = photons[i].energy;
      if( (weight[i] < 3.0E-3*max_gamma) && !(photons[i].xray && (weight[i] >= 0.03*max_any)) )
        continue;
      known.push_back( e );
      if( (model.crystal() == CrystalClass::Low) && (e < 200.0) )
        known.push_back( e - 28.6 );
      if( e > 1400.0 )
        known.insert( end(known), { e - 511.0, e - 1022.0 } );
    }
  }//for( sources )

  vector<SearchPeak> answer;
  for( const SearchPeak &p : peaks )
  {
    const double w = std::max( model.start_fwhm( p.mean ), p.fwhm );
    if( (p.z < 6.0) || (p.mean < 40.0) || !model.in_range( p.mean ) )
      continue;
    const auto near = [&p,w]( const double e ){ return std::fabs( e - p.mean ) < 0.5*w; };
    if( std::any_of( begin(known), end(known), near ) )
      continue;
    if( !model.has_background() && std::any_of( begin(sk_background_lines), end(sk_background_lines), near )
        && (model.misfit_at( h, p.mean, w ) < sk_clear_misfit) )
      continue;
    if( model.has_background() && (model.background_excess( p.mean, w ) > 0.5*0.84*p.area) )
      continue;
    answer.push_back( p );
  }
  return answer;
}//unexplained_peaks(...)


/** Library nuclides with a strong line at the strongest unexplained peak - bare or behind a shield - best first by how
 much of their strong lines the search saw; and an anonymous line, unless a requested source has a line there. */
vector<pair<Source,double>> hidden_candidates( Model &model, const SearchPeak &peak, const vector<SearchPeak> &peaks, const size_t num_requested )
{
  const double e0 = peak.mean, w0 = std::max( model.start_fwhm( e0 ), peak.fwhm );
  const array<Scene,5> shields{ { { Shield::None, 0.0 }, { Shield::Iron, 12.0 }, { Shield::Lead, 6.0 }, { Shield::Lead, 15.0 }, { Shield::Lead, 30.0 } } };
  vector<pair<double,const Source *>> ranked;
  for( const Source &s : model.input().library )
  {
    const vector<Source> &requested = model.input().sources;
    if( s.is_element || model.is_natural_background( s.name )
        || std::any_of( begin(requested), end(requested), [&s]( const Source &r ){ return r.name == s.name; } ) )
      continue;
    vector<double> energy, bare, width;
    vector<char> seen;
    bool near = false;
    for( const Photon &p : s.photons )
    {
      if( p.energy <= 40.0 )
        continue;
      energy.push_back( p.energy );
      near = near || (std::fabs( p.energy - e0 ) < 0.5*w0);
    }
    if( !near )
      continue;
    for( const Photon &p : s.photons )
    {
      if( p.energy <= 40.0 )
        continue;
      bare.push_back( p.yield * generic_efficiency( model.crystal(), p.energy ) );
      const double w = model.start_fwhm( p.energy );
      seen.push_back( std::any_of( begin(peaks), end(peaks), [&]( const SearchPeak &q ){ return (q.z > 3.0) && (std::fabs( q.mean - p.energy ) < 0.6*w); } ) );
    }
    double best = 0.0;
    for( const Scene &shield : shields )
    {
      vector<double> weight( bare );
      double strongest = 0.0;
      for( size_t i = 0; i < energy.size(); ++i )
      {
        weight[i] *= std::exp( -shield.thickness * shield_mu( shield.shield, energy[i] ) );
        strongest = std::max( strongest, weight[i] );
      }
      bool strong_here = false;
      double all = 0.0, found = 0.0;
      for( size_t i = 0; i < energy.size(); ++i )
      {
        strong_here = strong_here || ((weight[i] > sk_strong_line*strongest) && (std::fabs( energy[i] - e0 ) < 0.5*w0));
        if( weight[i] > 0.1*strongest )
        {
          all += weight[i];
          found += seen[i] ? weight[i] : 0.0;
        }
      }
      if( strong_here && (all > 0.0) )
        best = std::max( best, found/all );
    }//for( shields )
    if( best > 0.0 )
      ranked.emplace_back( -best, &s );
  }//for( library )
  std::sort( begin(ranked), end(ranked), []( const pair<double,const Source *> &a, const pair<double,const Source *> &b ){
    return (a.first != b.first) ? (a.first < b.first) : (a.second->name < b.second->name);
  } );

  vector<pair<Source,double>> answer;
  for( size_t i = 0; i < std::min( ranked.size(), sk_max_candidates ); ++i )
    answer.emplace_back( *ranked[i].second, 0.0 );
  bool own_line = false;
  for( size_t i = 0; i < num_requested; ++i )
  {
    for( const Photon &p : model.relevant_photons( i ) )
      own_line = own_line || (std::fabs( p.energy - e0 ) <= 0.6*w0);
  }
  if( !own_line )
  {
    char name[32];
    snprintf( name, sizeof(name), "%.1f keV line", e0 );
    Source anonymous;
    anonymous.name = name;
    anonymous.photons.push_back( { e0, 1.0, false } );
    answer.emplace_back( anonymous, sk_anonymous_handicap );
  }
  return answer;
}//hidden_candidates(...)


/** The smooth curve through the seen lines, whose positions are on the scale `now` straightens: a random walk in ln( energy ),
 the more probable the less it bends. */
ScaleCurve curve_through( const vector<SeenLine> &lines, const ScaleCurve &now )
{
  ScaleCurve answer;
  const Eigen::Index n = lines.size();
  VectorXd x( n ), seen( n ), precision( n );
  for( Eigen::Index i = 0; i < n; ++i )
  {
    const SeenLine &l = lines[i];
    x[i] = std::log( l.energy );
    seen[i] = now.measured( l.seen_mean )/l.energy - 1.0;
    precision[i] = 1.0 / (std::pow( sk_curve_peak_fwhm*l.fwhm/l.energy, 2 ) + sk_curve_peak_fraction*sk_curve_peak_fraction);
  }
  const VectorXd d = smooth_curve( x, seen, precision, sk_curve_sigma, sk_curve_step, &answer.price );
  answer.ln_energy.assign( x.data(), x.data() + n );
  answer.deviation.assign( d.data(), d.data() + n );
  return answer;
}//curve_through(...)


/** The input on the scale a curve straightens. */
Input straightened( const Input &input, const ScaleCurve &curve )
{
  Input answer = input;
  for( double &e : answer.edges )
    e = curve.energy( e );
  for( SearchPeak &p : answer.search_peaks )
  {
    const double upper = curve.energy( p.mean + 0.5*p.fwhm ), lower = curve.energy( p.mean - 0.5*p.fwhm );
    p.mean = curve.energy( p.mean );
    p.fwhm = upper - lower;
  }
  return answer;
}//straightened(...)

}//namespace


namespace SceneFit
{
namespace detail
{

vector<double> solve_nonneg( const vector<double> &A, const vector<double> &b, const vector<bool> &nonneg )
{
  const size_t n = b.size();
  if( (A.size() != n*n) || (nonneg.size() != n) )
    throw std::runtime_error( "solve_nonneg: inconsistent sizes" );
  MatrixXd M( n, n );
  for( size_t i = 0; i < n; ++i )
  {
    for( size_t j = 0; j < n; ++j )
      M(i,j) = A[i*n + j];
  }
  const VectorXd x = NonNegQp::solve( M, Eigen::Map<const VectorXd>( b.data(), n ), vector<char>( begin(nonneg), end(nonneg) ), {} );
  return vector<double>( x.data(), x.data() + x.size() );
}


/** Lines of different sources closer than sk_same_place_fwhm, each needed by the whole spectrum (the 375 keV line of Pu239
 and the 370 keV ones of Am241), are one peak in it, which no refit of its ROI can share out: the one with the most
 counts gets it, the closest pair first. */
void merge_lines_in_one_place( vector<FittedLine> &lines )
{
  while( true )
  {
    size_t keep = 0, merge = 0;
    double least = sk_same_place_fwhm;
    for( size_t i = 0; i < lines.size(); ++i )
    {
      for( size_t j = i + 1; j < lines.size(); ++j )
      {
        const double distance = std::fabs( lines[i].mean - lines[j].mean ) / std::max( lines[i].fwhm, lines[j].fwhm );
        if( (lines[i].feature->source == lines[j].feature->source) || (distance >= least) )
          continue;
        least = distance;
        keep = (lines[i].net_area >= lines[j].net_area) ? i : j;
        merge = i + j - keep;
      }
    }
    if( keep == merge )
      return;
    FittedLine &into = lines[keep];
    const FittedLine &other = lines[merge];
    into.mean = (into.area*into.mean + other.area*other.mean) / std::max( into.area + other.area, 1.0E-9 );
    into.area += other.area;
    into.foreign_background += other.foreign_background;
    into.sigma = std::hypot( into.sigma, other.sigma );
    into.z = std::max( into.z, other.z );
    lines.erase( begin(lines) + merge );
  }//while( true )
}//merge_lines_in_one_place(...)


/** A peak whose counts are mostly those of one in the background record is the background's: a check source's 662 keV, on
 a weak line of Eu152 or Pu241.  Not where natural background or the source itself has a strong line: who asks for K40, or
 for the Cs137 the detector has built in, wants its peak, however much of it is the background's. */
void give_lines_to_background( FullFit &fit )
{
  for( size_t i = fit.lines.size(); i-- > 0; )
  {
    const FittedLine &l = fit.lines[i];
    if( l.foreign_background <= 0.5*l.area )
      continue;
    Neighbor n;
    n.background = n.certain = true;
    n.mean = l.mean;
    n.fwhm = l.fwhm;
    n.area = fit.drawn_area * l.area;
    n.sigma = l.sigma;
    fit.neighbors.push_back( n );
    fit.lines.erase( begin(fit.lines) + i );
  }
}//give_lines_to_background(...)


Output solve( const Input &given, const Options &options )
{
  Output out;
  // The fit is made on the scale `curve` straightens, if there is evidence for one
  ScaleCurve curve;
  unique_ptr<Input> straight;
  WidthCurve widths = class_widths( given );
  unique_ptr<Model> current( new Model( given, widths, options ) );
  Hypothesis h;
  char buffer[256];

  // Of several requested sources, those the spectrum gives fewer counts than the smallest peak has are not there.  Every
  // source makes every fit slower, and a long list may be mostly of absent ones.
  const auto drop_unused = []( Model &model, Hypothesis &h, const bool coarse ){
    Hypothesis all = h;
    all.coarse = coarse;
    const vector<double> counts = model.counts_by_source( all );
    vector<size_t> used;
    for( size_t i = 0; i < counts.size(); ++i )
    {
      if( counts[i] >= sk_min_line_area )
        used.push_back( h.requested[i] );
    }
    h.requested = used;
  };
  const auto used_sources = [&]( Model &model ) -> Hypothesis {
    Hypothesis h;
    for( size_t i = 0; i < given.sources.size(); ++i )
      h.requested.push_back( i );
    if( h.requested.size() > sk_many_sources )
      drop_unused( model, h, true );
    if( h.requested.size() > 1 )
      drop_unused( model, h, false );
    return h;
  };
  h = used_sources( *current );

  // The widths first: with wrong ones, lines are not found on their peaks.  A better fit may find more of them.
  for( int round = 0; round < 3; ++round )
  {
    const vector<SeenLine> seen = current->seen_lines( h );
    const size_t num_wide = std::count_if( begin(seen), end(seen), []( const SeenLine &l ){
      return l.tells_width && (l.seen_fwhm > sk_wide_peak*l.drawn_fwhm);
    } );
    if( num_wide < (widths.is_seen() ? 1 : sk_min_wide_peaks) )
      break;
    const WidthCurve next = widths_through( seen, given );
    const bool changes = std::any_of( begin(seen), end(seen), [&]( const SeenLine &l ){
      return std::fabs( std::log( next.ratio( l.energy )/widths.ratio( l.energy ) ) ) > 0.5*sk_width_error;
    } );
    if( !changes )
      break;
    widths = next;
    current.reset( new Model( given, widths, options ) );
    h = used_sources( *current );
  }//for( rounds )
  out.widths_are_seen = widths.is_seen();
  if( widths.is_seen() )
    out.trace.push_back( "scene fit: peaks are wider than usual for this type of detector; the fit starts from the widths seen" );

  for( int round = 0; options.fit_energy_scale && (round < 2); ++round )
  {
    const vector<SeenLine> seen = current->seen_lines( h );
    const bool one_is_off = std::any_of( begin(seen), end(seen), []( const SeenLine &l ){
      return std::fabs( l.seen_mean - l.fit_mean ) > sk_curve_min_miss*l.fwhm;
    } );
    if( !one_is_off )
      break;
    const ScaleCurve candidate = curve_through( seen, curve );
    unique_ptr<Input> input( new Input( straightened( given, candidate ) ) );
    // Two lines close together, seen well apart, could fold the scale
    if( std::adjacent_find( begin(input->edges), end(input->edges), std::greater_equal<double>() ) != end(input->edges) )
      break;
    unique_ptr<Model> model( new Model( *input, widths.is_seen() ? widths : class_widths( *input ), options ) );
    const Hypothesis with = used_sources( *model );
    const double before = current->quality( h ) + curve.price, after = model->quality( with ) + candidate.price;
    const double gain = (before - after) / current->misfit_scale( before );
    if( gain < sk_curve_gain )
    {
      if( !straight )
      {
        snprintf( buffer, sizeof(buffer), "scene fit: a curved energy scale was tried, and does not fit clearly better (gain %.0f)", gain );
        out.trace.push_back( buffer );
      }
      break;
    }
    curve = candidate;
    current = std::move( model );   // before its input goes
    straight = std::move( input );
    h = with;
  }//for( rounds )
  Model &model = *current;
  const Input &input = straight ? *straight : given;
  if( straight )
  {
    string text = "scene fit: the energy scale is curved, lines are seen at (keV):";
    for( const double ln_energy : curve.ln_energy )
    {
      const double e = std::exp( ln_energy ), off = (curve.measured( e ) - e) / model.start_fwhm( e );
      snprintf( buffer, sizeof(buffer), " %.0f->%.0f", e, curve.measured( e ) );
      text += buffer;
      if( std::fabs( off ) > std::fabs( out.scale_error ) )
      {
        out.scale_error = off;
        out.scale_error_energy = e;
        out.scale_error_measured = curve.measured( e );
      }
    }
    out.trace.push_back( text );
  }

  if( options.find_hidden_nuclides )
  {
    h.coarse = (h.requested.size() > sk_many_sources);   // these fits are only compared with each other
    vector<SearchPeak> peaks = input.search_peaks;
    double quality = -1.0;
    for( size_t k = 0; k < sk_max_hidden; ++k )
    {
      const vector<SearchPeak> open = unexplained_peaks( model, peaks, h );
      if( open.empty() )
        break;
      const SearchPeak strongest = *std::max_element( begin(open), end(open), []( const SearchPeak &a, const SearchPeak &b ){ return a.z < b.z; } );
      if( quality < 0.0 )
        quality = model.quality( h );
      double best = std::numeric_limits<double>::infinity();
      size_t best_source = 0;
      for( const pair<Source,double> &candidate : hidden_candidates( model, strongest, input.search_peaks, input.sources.size() ) )
      {
        Hypothesis with = h;
        with.hidden.push_back( model.add_source( candidate.first ) );
        const double q = model.quality( with ) + candidate.second;
        if( q < best )
        {
          best = q;
          best_source = with.hidden.back();
        }
      }
      const double gain = std::isinf( best ) ? 0.0 : (quality - best) / model.misfit_scale( quality );
      if( gain < sk_hidden_gain )
      {
        model.keep_only( h );
        // Nothing explains this peak better: on to the next strongest
        peaks.erase( std::remove_if( begin(peaks), end(peaks), [&strongest]( const SearchPeak &p ){
          return (p.mean == strongest.mean) && (p.z == strongest.z);
        } ), end(peaks) );
        continue;
      }
      h.hidden.push_back( best_source );
      model.keep_only( h );
      quality = best;
      out.hidden.push_back( model.source( best_source ).name );
      snprintf( buffer, sizeof(buffer), "scene fit: the %.1f keV peak shows an unrequested source: %s (gain %.0f)",
                strongest.mean, out.hidden.back().c_str(), gain );
      out.trace.push_back( buffer );
    }//for( hidden sources )
    h.coarse = false;
  }//if( find hidden )

  FullFit fit = model.fit( h );

  if( options.test_nuclide_support && (h.requested.size() > 1) )
  {
    // Those without a line drop out as well, before the rest is tested
    vector<size_t> with_lines;
    for( const size_t s : h.requested )
    {
      if( std::any_of( begin(fit.lines), end(fit.lines), [s]( const FittedLine &l ){ return l.feature->source == s; } ) )
        with_lines.push_back( s );
    }
    if( !with_lines.empty() && (with_lines.size() < h.requested.size()) )
    {
      h.requested = with_lines;
      fit = model.fit( h );
    }
  }

  while( options.test_nuclide_support )
  {
    // The nuclides with lines.  One with a strong line where no other source has any is surely there, and needs no fit
    // without it.
    struct Tested
    {
      size_t source = 0;
      bool is_sure = false;
      double support = std::numeric_limits<double>::infinity();
    };
    vector<Tested> tested;
    const double sure_z = std::sqrt( sk_sure_support*model.misfit_scale( model.quality( h ) ) );
    for( const FittedLine &l : fit.lines )
    {
      const size_t s = l.feature->source;
      if( model.source( s ).is_element )
        continue;
      vector<Tested>::iterator pos = std::find_if( begin(tested), end(tested), [s]( const Tested &t ){ return t.source == s; } );
      if( pos == end(tested) )
      {
        tested.emplace_back();
        pos = end(tested) - 1;
        pos->source = s;
      }
      pos->is_sure = pos->is_sure || (l.is_alone && (l.z > sure_z));
    }
    // The best supported one always stays
    if( tested.size() < 2 )
      break;

    bool improved = false;
    for( Tested &t : tested )
    {
      if( t.is_sure )
        continue;
      Hypothesis without = h;
      without.requested.erase( std::remove( begin(without.requested), end(without.requested), t.source ), end(without.requested) );
      improved = model.improve( h, without ) || improved;
      t.support = model.support( h, without );
      if( tested.size() > sk_many_sources )
        model.keep_only( h );
    }
    if( improved )
    {
      fit = model.fit( h );   // maybe with lines of other sources
      continue;
    }

    vector<Tested>::iterator best = std::max_element( begin(tested), end(tested), []( const Tested &a, const Tested &b ){ return a.support < b.support; } );
    best->support = std::max( best->support, sk_min_support );
    const Tested *weakest = nullptr;
    for( const Tested &t : tested )
    {
      const int element = model.source( t.source ).atomic_number;
      const bool isotope = element && std::any_of( begin(tested), end(tested), [&]( const Tested &other ){
        return (other.support >= sk_min_support) && (model.source( other.source ).atomic_number == element);
      } );
      if( (t.support > sk_stuck_support) && (t.support < (isotope ? sk_min_isotope_support : sk_min_support))
          && (!weakest || (t.support < weakest->support)) )
        weakest = &t;
    }
    if( !weakest )
      break;
    // One at a time: two may compete for the same peak
    const size_t gone = weakest->source;
    h.requested.erase( std::remove( begin(h.requested), end(h.requested), gone ), end(h.requested) );
    out.removed.emplace_back( gone, weakest->support );
    snprintf( buffer, sizeof(buffer), "scene fit: %s is not supported by the spectrum (support %.0f)",
              model.source( gone ).name.c_str(), weakest->support );
    out.trace.push_back( buffer );
    fit = model.fit( h );
  }//while( removing unsupported nuclides )

  merge_lines_in_one_place( fit.lines );
  give_lines_to_background( fit );
  for( const FittedLine &l : fit.lines )
  {
    Line line;
    line.source = l.feature->source;
    line.energy = l.feature->energy;
    line.dominant_energy = l.feature->dominant_energy;
    line.mean = curve.measured( l.mean );
    line.fwhm = curve.measured_width( l.mean, l.fwhm );
    line.area = l.area;
    line.net_area = l.net_area;
    line.area_sigma = l.sigma;
    line.z = l.z;
    line.predicted = l.predicted;
    line.drawn_area = fit.drawn_area * l.area;
    out.lines.push_back( line );
  }
  std::sort( begin(out.lines), end(out.lines), []( const Line &a, const Line &b ){ return a.energy < b.energy; } );
  for( const Neighbor &n : fit.neighbors )
  {
    // What is hidden is only a good guess, and what sticks out of the background record's smooth part may be the edge
    // under a peak: a line that is not a known one of the background is handed over only where the search saw a peak too
    // (one that is no line's of the requested sources)
    const bool seen = std::any_of( begin(input.search_peaks), end(input.search_peaks), [&n,&fit]( const SearchPeak &p ){
      const double distance = std::fabs( p.mean - n.mean );
      return (distance < 0.5*n.fwhm)
             && std::none_of( begin(fit.lines), end(fit.lines), [&p,distance]( const FittedLine &l ){ return std::fabs( p.mean - l.mean ) < distance; } );
    } );
    const bool known = n.background && std::any_of( begin(sk_background_lines), end(sk_background_lines), [&n]( const double e ){
      return std::fabs( e - n.mean ) < 0.35*n.fwhm;
    } );
    if( !known && !seen && !n.certain )
      continue;
    Line line;
    line.source = Line::sk_not_requested;
    line.background = n.background;
    line.crystal = n.crystal;
    line.energy = line.dominant_energy = n.mean;
    line.mean = curve.measured( n.mean );
    line.fwhm = curve.measured_width( n.mean, n.fwhm );
    line.area = line.net_area = line.drawn_area = line.predicted = n.area;
    line.area_sigma = n.sigma;
    line.z = n.area / std::max( n.sigma, 1.0E-3 );
    out.neighbors.push_back( line );
  }
  out.lower_energy = curve.measured( model.lower_energy() );
  out.first_channel = model.first_channel();
  out.model = model.to_channels( fit.model );
  out.continuum = model.to_channels( fit.continuum );
  return out;
}//solve(...)


Source make_source( const RelActCalcAuto::SrcVariant &src )
{
  Source answer;
  answer.name = RelActCalcAuto::to_name( src );
  if( const SandiaDecay::Nuclide * const nuclide = RelActCalcAuto::nuclide( src ) )
  {
    answer.atomic_number = nuclide->atomicNumber;
    SandiaDecay::NuclideMixture mixture;
    mixture.addAgedNuclideByActivity( nuclide, 1.0, PeakDef::defaultDecayTime( nuclide ) );
    // Member by member, since a gamma and an x-ray of different members may share an energy
    for( const SandiaDecay::NuclideActivityPair &member : mixture.activity( 0.0 ) )
    {
      if( !member.nuclide || !(member.activity > 0.0) )
        continue;
      SandiaDecay::NuclideMixture own;
      own.addNuclideByActivity( member.nuclide, member.activity );
      set<double> gammas;
      for( const SandiaDecay::EnergyRatePair &p : own.gammas( 0.0, SandiaDecay::NuclideMixture::OrderByEnergy, true ) )
        gammas.insert( p.energy );
      for( const SandiaDecay::EnergyRatePair &p : own.photons( 0.0, SandiaDecay::NuclideMixture::OrderByEnergy ) )
      {
        if( p.numPerSecond > 1.0E-9 )
          answer.photons.push_back( { p.energy, p.numPerSecond, !gammas.count( p.energy ) } );
      }
    }
  }else if( const SandiaDecay::Element * const element = RelActCalcAuto::element( src ) )
  {
    answer.atomic_number = element->atomicNumber;
    answer.is_element = true;
    for( const SandiaDecay::EnergyIntensityPair &x : element->xrays )
      answer.photons.push_back( { x.energy, x.intensity, true } );
  }else if( const ReactionGamma::Reaction * const reaction = RelActCalcAuto::reaction( src ) )
  {
    for( const ReactionGamma::Reaction::EnergyYield &g : reaction->gammas )
      answer.photons.push_back( { g.energy, g.abundance, false } );
  }
  return answer;
}//make_source(...)


const vector<Source> &nuclide_library()
{
  static const vector<Source> sk_library = [](){
    const char * const names[] = { "Ac225", "Ag110m", "Am241", "As72", "At211", "Au198", "Ba133", "Bi207", "Bi213",
      "Br76", "Br82", "Ca47", "Cd109", "Co56", "Co57", "Co58", "Co60", "Cr51", "Cs134", "Cs137", "Cu64", "Cu67",
      "Eu152", "Eu154", "Fe59", "Ga67", "Gd153", "Ge68", "Ho166m", "I123", "I124", "I125", "I126", "I131", "In111",
      "Ir192", "K40", "Kr85", "La138", "La140", "Lu176", "Lu177", "Lu177m", "Mn54", "Mn56", "Mo99", "Na22", "Nb94",
      "Np237", "Pb203", "Pd103", "Po210", "Pu238", "Pu239", "Pu240", "Pu241", "Ra223", "Ra226", "Rb82", "Rb86",
      "Re186", "Re188", "Sb124", "Sc46", "Se75", "Sm153", "Sn117m", "Ta182", "Tc99m", "Th228", "Th231", "Th232",
      "Tl200", "Tl201", "Tl202", "Tl204", "U232", "U233", "U234", "U235", "U238", "W187", "Xe133", "Xe133m", "Y88",
      "Yb169", "Zn65", "Zr89", "Zr95" };
    const SandiaDecay::SandiaDecayDataBase * const db = DecayDataBaseServer::database();
    vector<Source> library;
    for( const char * const name : names )
    {
      const SandiaDecay::Nuclide * const nuclide = db ? db->nuclide( name ) : nullptr;
      assert( nuclide );
      if( nuclide )
        library.push_back( make_source( nuclide ) );
    }
    return library;
  }();
  return sk_library;
}//nuclide_library()

}//namespace detail


JointPeakPlanner::Result fit( const shared_ptr<const SpecUtils::Measurement> &foreground,
                              const shared_ptr<const SpecUtils::Measurement> &background,
                              const vector<RelActCalcAuto::SrcVariant> &sources,
                              const vector<shared_ptr<const PeakDef>> &auto_search_peaks,
                              const PeakFitUtils::CoarseResolutionType det_type,
                              const shared_ptr<const DetectorPeakResponse> &drf,
                              const Options &options )
{
  JointPeakPlanner::Result result;
  try
  {
    const shared_ptr<const vector<float>> energies = foreground ? foreground->channel_energies() : nullptr;
    const shared_ptr<const vector<float>> counts = foreground ? foreground->gamma_counts() : nullptr;
    if( !energies || !counts || (counts->size() < 16) || (energies->size() < counts->size()) )
      throw std::runtime_error( "SceneFit: no usable foreground" );

    detail::Input input;
    input.det_type = det_type;
    input.edges.assign( begin(*energies), begin(*energies) + std::min( energies->size(), counts->size() + 1 ) );
    if( input.edges.size() == counts->size() )
      input.edges.push_back( foreground->gamma_channel_upper( counts->size() - 1 ) );
    input.counts.assign( begin(*counts), end(*counts) );
    for( double &c : input.counts )
      c = std::isfinite( c ) ? std::max( c, 0.0 ) : 0.0;

    const bool use_background = background && background->gamma_counts() && background->channel_energies()
                                && (background->num_gamma_channels() >= 16) && (background->live_time() > 0.0f)
                                && (foreground->live_time() > 0.0f) && (background->gamma_count_sum() > 0.0);
    if( background && !use_background )
      result.notes.push_back( "The background spectrum was not used: it is empty, or the live time of one of the spectra is missing." );
    if( use_background )
    {
      const vector<float> fg_edges( begin(input.edges), end(input.edges) );
      const vector<float> &bg_energies = *background->channel_energies();
      vector<float> rebinned( *background->gamma_counts() );
      if( (bg_energies.size() != energies->size()) || (bg_energies != *energies) )
      {
        // Counts below the foreground's channels go to the first one, and must not be fit there (nor those above, but
        // the last channel is not fit)
        rebinned.assign( input.counts.size(), 0.0f );
        SpecUtils::rebin_by_lower_edge( bg_energies, *background->gamma_counts(), fg_edges, rebinned );
        rebinned.front() -= static_cast<float>( background->gamma_integral( bg_energies.front(), fg_edges.front() ) );
        result.trace.push_back( "background: rebinned onto the foreground's energy calibration" );
      }
      rebinned.resize( input.counts.size(), 0.0f );
      input.background.assign( begin(rebinned), end(rebinned) );
      for( double &c : input.background )
        c = std::isfinite( c ) ? std::max( c, 0.0 ) : 0.0;
      input.background_scale = foreground->live_time() / background->live_time();
    }

    double drf_ratio = 1.0;
    size_t drf_num_peaks = 0;
    const bool use_drf = JointPeakPlanner::drf_resolution_fits( drf, auto_search_peaks, drf_ratio, drf_num_peaks );
    if( drf && drf->hasResolutionInfo() && !use_drf )
      result.trace.push_back( "scene fit: the detector response's widths do not fit these peaks; not used" );
    input.start_fwhm = [use_drf,&drf,det_type]( const double energy ) -> double {
      return use_drf ? JointPeakPlanner::drf_fwhm( *drf, det_type, std::max( energy, 10.0 ) )
                     : FitPeaksForNuclides::detail::class_shape_fwhm( det_type, energy );
    };

    vector<RelActCalcAuto::SrcVariant> used;
    for( const RelActCalcAuto::SrcVariant &src : sources )
    {
      if( RelActCalcAuto::is_null( src ) || (std::find( begin(used), end(used), src ) != end(used)) )
        continue;
      detail::Source s = detail::make_source( src );
      if( s.photons.empty() )
        continue;
      // Lines the spectrum could show, but the tables do not reach
      double strongest = 0.0, strongest_beyond = 0.0;
      for( const detail::Photon &p : s.photons )
      {
        const double weight = p.yield * generic_efficiency( crystal_class( det_type ), p.energy );
        strongest = std::max( strongest, weight );
        if( (p.energy > sk_max_energy) && (p.energy < input.edges.back()) )
          strongest_beyond = std::max( strongest_beyond, weight );
      }
      if( strongest_beyond > 0.1*strongest )
        throw std::runtime_error( "SceneFit: " + s.name + " has strong lines above 3 MeV" );
      if( strongest_beyond > 0.01*strongest )
        result.trace.push_back( "scene fit: the lines of " + s.name + " above 3 MeV are not looked for" );
      used.push_back( src );
      input.sources.push_back( std::move( s ) );
    }
    if( input.sources.empty() )
      throw std::runtime_error( "SceneFit: no sources with photons" );

    for( const shared_ptr<const PeakDef> &p : auto_search_peaks )
    {
      if( !p || !p->gausPeak() )
        continue;
      detail::SearchPeak s;
      s.mean = p->mean();
      s.fwhm = p->fwhm();
      s.area = p->amplitude();
      const double inside = std::erf( sk_fwhm_per_sigma/std::sqrt( 2.0 ) ) * s.area;   // within one FWHM either side
      double under = 0.0;
      try
      {
        under = p->continuum() ? p->continuum()->offset_integral( s.mean - s.fwhm, s.mean + s.fwhm, foreground, { p } ) : 0.0;
      }catch( std::exception & )
      {
      }
      s.z = inside / std::sqrt( std::max( 1.0, inside + std::max( under, 0.0 ) ) );
      input.search_peaks.push_back( s );
    }
    if( options.find_hidden_nuclides )
      input.library = detail::nuclide_library();

    const detail::Output out = detail::solve( input, options );
    result.trace.insert( end(result.trace), begin(out.trace), end(out.trace) );
    // On LaBr3 the peak K40 would explain is there, whether or not K40 is
    const auto is_own_peak = [&]( const string &name ) -> bool {
      return (name == "K40") && input.background.empty() && has_lanthanum( det_type )
             && (input.edges.front() < 1400.0) && (input.edges.back() > 1520.0);
    };
    for( size_t i = 0; i < input.sources.size(); ++i )
    {
      const bool found = std::any_of( begin(out.lines), end(out.lines), [i]( const detail::Line &l ){ return l.source == i; } );
      if( !is_own_peak( input.sources[i].name ) )
      {
        if( !found )
          result.absent_sources.push_back( input.sources[i].name );
        continue;
      }
      result.notes.push_back( found ? "The area of the K40 peak is uncertain: LaBr3 crystals show one of their own La138 near 1460 keV"
                                      " as well.  A background spectrum would help."
                                    : "No peak is given for K40: LaBr3 crystals show one of their own La138 near 1460 keV, and this"
                                      " spectrum does not clearly show K40 on top of it.  A background spectrum would help." );
    }
    if( std::fabs( out.scale_error ) > sk_curve_worth_a_note )
    {
      char note[256];
      snprintf( note, sizeof(note), "The energy calibration appears curved: a %.0f keV line shows at %.0f keV.  The fit allowed for it.",
                out.scale_error_energy, out.scale_error_measured );
      result.notes.push_back( note );
    }
    result.turn_on_energy = out.lower_energy;
    result.widths_are_known = out.widths_are_seen;
    result.first_channel = out.first_channel;
    result.components["total"] = out.model;
    result.components["continuum"] = out.continuum;

    auto histogram = make_shared<vector<float>>( counts->size(), 0.0f );
    for( size_t i = 0; i < out.continuum.size(); ++i )
      (*histogram)[out.first_channel + i] = static_cast<float>( out.continuum[i] );
    const auto continuum = make_shared<SpecUtils::Measurement>();
    continuum->set_gamma_counts( histogram, foreground->live_time(), foreground->real_time() );
    continuum->set_energy_calibration( foreground->energy_calibration() );

    vector<detail::Line> lines = out.lines;
    lines.insert( end(lines), begin(out.neighbors), end(out.neighbors) );
    std::sort( begin(lines), end(lines), []( const detail::Line &a, const detail::Line &b ){ return a.mean < b.mean; } );
    for( const detail::Line &line : lines )
    {
      PeakDef peak( line.mean, line.fwhm/sk_fwhm_per_sigma, line.drawn_area );
      peak.setAmplitudeUncert( line.area_sigma );
      const bool requested = (line.source != detail::Line::sk_not_requested);
      const RelActCalcAuto::SrcVariant src = requested ? used[line.source] : RelActCalcAuto::SrcVariant();
      if( !requested )
      {
        // Known better from the whole spectrum than a refit of its ROI could tell
        peak.setFitFor( PeakDef::Mean, false );
        peak.setFitFor( PeakDef::GaussAmplitude, false );
        peak.setUserLabel( line.background ? "background" : "unidentified" );
        const SandiaDecay::SandiaDecayDataBase * const db = line.crystal ? DecayDataBaseServer::database() : nullptr;
        if( const SandiaDecay::Nuclide * const la138 = db ? db->nuclide( "La138" ) : nullptr )
        {
          const SandiaDecay::Transition *transition = nullptr;
          size_t index = 0;
          PeakDef::SourceGammaType type = PeakDef::SourceGammaType::NormalGamma;
          PeakDef::findNearestPhotopeak( la138, 1435.8, 1.0, false, -1.0, transition, index, type );
          peak.setNuclearTransition( la138, transition, transition ? static_cast<int>( index ) : -1, type );
        }
      }else if( const SandiaDecay::Nuclide * const nuclide = RelActCalcAuto::nuclide( src ) )
      {
        const SandiaDecay::Transition *transition = nullptr;
        size_t index = 0;
        PeakDef::SourceGammaType type = PeakDef::SourceGammaType::NormalGamma;
        PeakDef::findNearestPhotopeak( nuclide, line.dominant_energy, 1.0, false, -1.0, transition, index, type );
        peak.setNuclearTransition( nuclide, transition, transition ? static_cast<int>( index ) : -1, type );
      }else if( const SandiaDecay::Element * const element = RelActCalcAuto::element( src ) )
      {
        peak.setXray( element, static_cast<float>( line.dominant_energy ) );
      }else if( const ReactionGamma::Reaction * const reaction = RelActCalcAuto::reaction( src ) )
      {
        peak.setReaction( reaction, static_cast<float>( line.dominant_energy ), PeakDef::SourceGammaType::NormalGamma );
      }

      // Peaks whose cores overlap share a ROI
      const bool joins = !result.peaks.empty() && ((line.mean - result.peaks.back().mean()) < 0.75*(line.fwhm + result.peaks.back().fwhm()));
      const double lower = std::max( line.mean - 1.5*line.fwhm, input.edges.front() );
      const double upper = std::min( line.mean + 1.5*line.fwhm, input.edges.back() );
      if( joins )
      {
        const shared_ptr<PeakContinuum> shared = result.peaks.back().continuum();
        shared->setRange( std::min( lower, shared->lowerEnergy() ), std::max( upper, shared->upperEnergy() ) );
        peak.setContinuum( shared );
      }else
      {
        const auto own = make_shared<PeakContinuum>();
        own->setType( PeakContinuum::OffsetType::External );
        double from = lower;
        if( !result.peaks.empty() )
        {
          const shared_ptr<PeakContinuum> previous = result.peaks.back().continuum();
          if( previous->upperEnergy() > from )
          {
            const double middle = 0.5*(result.peaks.back().mean() + line.mean);
            previous->setRange( previous->lowerEnergy(), std::min( previous->upperEnergy(), middle ) );
            from = std::max( from, middle );
          }
        }
        own->setRange( from, upper );
        own->setExternalContinuum( continuum );
        peak.setContinuum( own );
      }
      result.peaks.push_back( peak );
    }//for( lines )

    char buffer[160];
    snprintf( buffer, sizeof(buffer), "scene fit: %zu peaks, and %zu of other sources beside them, from %.0f keV",
              out.lines.size(), out.neighbors.size(), out.lower_energy );
    result.trace.push_back( buffer );
    result.ok = true;
  }catch( std::exception &e )
  {
    result.ok = false;
    result.error = e.what();
    result.trace.push_back( string( "error: " ) + e.what() );
  }
  return result;
}//fit(...)

}//namespace SceneFit
