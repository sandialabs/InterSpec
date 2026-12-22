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
#include <string>
#include <vector>
#include <cassert>
#include <algorithm>
#include <stdexcept>

#include "Eigen/Dense"

#include "SpecUtils/SpecFile.h"

#include "InterSpec/WarpedSplineFit.h"

using namespace std;

namespace
{
  const double sk_fwhm_to_sigma = 1.0 / 2.354820045;
  const double sk_electron_mass = 510.998950;   // keV

  /** Uniform cubic B-spline of unit knot spacing, support [0, 4). */
  double cubic_bspline( const double s )
  {
    if( (s <= 0.0) || (s >= 4.0) )
      return 0.0;
    if( s < 1.0 )
      return s*s*s / 6.0;
    if( s < 2.0 )
      return (-3.0*s*s*s + 12.0*s*s - 12.0*s + 4.0) / 6.0;
    if( s < 3.0 )
      return (3.0*s*s*s - 24.0*s*s + 60.0*s - 44.0) / 6.0;
    const double t = 4.0 - s;
    return t*t*t / 6.0;
  }//cubic_bspline(...)


  /** Trims leading and trailing zeros of a column (keeps at least one value). */
  void trim_column( WarpedSplineFit::Column &col )
  {
    size_t lo = 0, hi = col.values.size();
    while( (lo < hi) && (col.values[lo] == 0.0) )
      ++lo;
    while( (hi > lo) && (col.values[hi-1] == 0.0) )
      --hi;
    if( lo >= hi )
    {
      col.values.assign( 1, 0.0 );
      return;
    }
    col.values = vector<double>( begin(col.values) + lo, begin(col.values) + hi );
    col.offset += lo;
  }//trim_column(...)
}//namespace


namespace WarpedSplineFit
{

double Channels::fwhm_eff( const double energy ) const
{
  const size_t i = index_of( energy );
  const double width = (n > 0) ? (edges[i+1] - edges[i]) : 0.0;
  const double f = fwhm( energy );
  return std::sqrt( f*f + std::pow( channel_floor * width, 2.0 ) );
}//Channels::fwhm_eff(...)


size_t Channels::index_of( const double energy ) const
{
  if( n == 0 )
    return 0;
  const size_t pos = static_cast<size_t>( std::upper_bound( begin(edges), end(edges), energy ) - begin(edges) );
  if( pos == 0 )
    return 0;
  return std::min( pos - 1, n - 1 );
}//Channels::index_of(...)


Channels make_channels( const SpecUtils::Measurement &spectrum, const size_t first, const size_t last,
                        const FwhmFcn &fwhm, const double channel_floor )
{
  const shared_ptr<const vector<float>> &energies = spectrum.channel_energies();
  if( !energies || (last < first) || ((last + 1) >= energies->size()) )
    throw runtime_error( "make_channels: invalid channel range" );

  Channels ch;
  ch.first = first;
  ch.n = last - first + 1;
  ch.fwhm = fwhm;
  ch.channel_floor = channel_floor;
  ch.edges.resize( ch.n + 1 );
  for( size_t i = 0; i <= ch.n; ++i )
    ch.edges[i] = (*energies)[first + i];
  ch.center.resize( ch.n );
  for( size_t i = 0; i < ch.n; ++i )
    ch.center[i] = 0.5*(ch.edges[i] + ch.edges[i+1]);

  // u at channel centers by the midpoint rule on each channel; a channel is far narrower than a FWHM
  ch.u.resize( ch.n );
  double u_edge = 0.0;
  for( size_t i = 0; i < ch.n; ++i )
  {
    const double width = ch.edges[i+1] - ch.edges[i];
    const double f = std::sqrt( std::pow( fwhm( ch.center[i] ), 2.0 ) + std::pow( channel_floor * width, 2.0 ) );
    const double du = width / std::max( f, 1.0E-6 );
    ch.u[i] = u_edge + 0.5*du;
    u_edge += du;
  }
  return ch;
}//make_channels(...)


Column gaussian_column( const Channels &ch, const vector<Line> &lines, const string &label )
{
  Column col;
  col.label = label;
  if( ch.n == 0 )
    return col;
  col.offset = 0;
  col.values.assign( ch.n, 0.0 );
  for( const Line &line : lines )
  {
    if( !(line.sigma > 0.0) || (line.weight == 0.0) )
      continue;
    const double lo_e = line.energy - 6.0*line.sigma, hi_e = line.energy + 6.0*line.sigma;
    if( (hi_e <= ch.edges.front()) || (lo_e >= ch.edges.back()) )
      continue;
    const size_t lo = ch.index_of( lo_e ), hi = ch.index_of( hi_e );
    const double scale = 1.0 / (line.sigma * std::sqrt( 2.0 ));
    double prev = std::erf( (ch.edges[lo] - line.energy) * scale );
    for( size_t i = lo; i <= hi; ++i )
    {
      const double next = std::erf( (ch.edges[i+1] - line.energy) * scale );
      col.values[i] += 0.5 * line.weight * (next - prev);
      prev = next;
    }
  }
  trim_column( col );
  return col;
}//gaussian_column(...)


Column compton_edge_column( const Channels &ch, const double line_energy, const string &label )
{
  Column col;
  col.label = label;
  const double edge = line_energy - line_energy / (1.0 + 2.0*line_energy/sk_electron_mass);
  if( (ch.n == 0) || (edge <= ch.edges.front()) )
  {
    col.values.assign( 1, 0.0 );
    return col;
  }
  const double sigma = ch.fwhm_eff( edge ) * sk_fwhm_to_sigma;
  const size_t hi = ch.index_of( edge + 6.0*sigma );
  col.offset = 0;
  col.values.assign( hi + 1, 0.0 );
  for( size_t i = 0; i <= hi; ++i )
    col.values[i] = 0.5 * std::erfc( (ch.center[i] - edge) / (sigma * std::sqrt( 2.0 )) );
  trim_column( col );
  return col;
}//compton_edge_column(...)


Column backscatter_column( const Channels &ch, const double line_energy, const string &label )
{
  const double e_bs = line_energy / (1.0 + 2.0*line_energy/sk_electron_mass);
  const double res_sigma = ch.fwhm_eff( e_bs ) * sk_fwhm_to_sigma;
  Line l;
  l.energy = 1.05 * e_bs;
  l.sigma = std::sqrt( res_sigma*res_sigma + std::pow( 0.1*e_bs, 2.0 ) );
  l.weight = 1.0;
  return gaussian_column( ch, { l }, label );
}//backscatter_column(...)


vector<Column> spline_columns( const Channels &ch, const double knot_spacing )
{
  vector<Column> answer;
  if( (ch.n < 2) || !(knot_spacing > 0.0) )
    return answer;
  const double h = knot_spacing;
  const double u0 = ch.u.front(), u1 = ch.u.back();
  const size_t num_basis = static_cast<size_t>( std::ceil( (u1 - u0) / h ) ) + 3;
  const double t0 = u0 - 3.0*h;   // basis j is supported on [t0 + j h, t0 + (j+4) h)
  for( size_t j = 0; j < num_basis; ++j )
  {
    Column col;
    col.label = "spline" + std::to_string( j );
    col.offset = 0;
    col.values.assign( ch.n, 0.0 );
    const double start = t0 + j*h;
    for( size_t i = 0; i < ch.n; ++i )
      col.values[i] = cubic_bspline( (ch.u[i] - start) / h );
    trim_column( col );
    answer.push_back( std::move( col ) );
  }
  return answer;
}//spline_columns(...)


double poisson_deviance( const vector<double> &data, const vector<double> &model )
{
  double d = 0.0;
  for( size_t i = 0; i < data.size(); ++i )
  {
    const double y = data[i];
    const double mu = std::max( model[i], 1.0E-9 );
    d += 2.0 * (((y > 0.0) ? (y * std::log( y / mu )) : 0.0) - (y - mu));
  }
  return d;
}//poisson_deviance(...)


namespace
{
/** Solves A x = b over the free set (x is zero elsewhere): Cholesky (blocked: 1.4x faster overall than Eigen's
 unblocked LDLT, which was 85 % of a 112 s SAM U233 fit; a sparse Cholesky was slower - the background template
 and tied columns span the spectrum); LDLT where the matrix is not numerically positive definite. */
void solve_free( const vector<double> &A, const vector<double> &b, const vector<bool> &passive, vector<double> &x )
{
  const size_t n = b.size();
  vector<size_t> free_idx;
  for( size_t i = 0; i < n; ++i )
  {
    if( passive[i] )
      free_idx.push_back( i );
  }
  x.assign( n, 0.0 );
  if( free_idx.empty() )
    return;
  const size_t m = free_idx.size();
  Eigen::MatrixXd M( m, m );
  Eigen::VectorXd r( m );
  for( size_t a = 0; a < m; ++a )
  {
    r(a) = b[free_idx[a]];
    for( size_t c = 0; c < m; ++c )
      M(a,c) = A[free_idx[a]*n + free_idx[c]];
  }
  const Eigen::LLT<Eigen::MatrixXd> llt( M );
  const Eigen::VectorXd sol = (llt.info() == Eigen::Success) ? Eigen::VectorXd( llt.solve( r ) )
                                                               : Eigen::VectorXd( M.ldlt().solve( r ) );
  for( size_t a = 0; a < m; ++a )
    x[free_idx[a]] = std::isfinite( sol(a) ) ? sol(a) : 0.0;
}//solve_free(...)


/** The gradient tolerance: a bound coefficient whose gradient is below -ytol wants to grow. */
double gradient_tolerance( const vector<double> &b )
{
  double bmax = 0.0;
  for( const double v : b )
    bmax = std::max( bmax, std::fabs( v ) );
  return 1.0E-11 * std::max( bmax, 1.0E-300 );
}


/** One block-principal-pivoting run (Kim & Park): full exchanges while they shrink the infeasible set (with three
 tries of grace), then Murty's single exchanges.  Returns whether it converged. */
bool nnls_bpp_run( const vector<double> &A, const vector<double> &b, const vector<bool> &nonneg,
                   vector<bool> &passive, vector<double> &x )
{
  const size_t n = b.size();
  const double ytol = gradient_tolerance( b );
  size_t ninf = n + 1, num_single = 0;
  int backup = 3;
  const size_t max_iter = 10*n + 20, max_single = n + 20;
  for( size_t iter = 0; (iter < max_iter) && (num_single <= max_single); ++iter )
  {
    solve_free( A, b, passive, x );

    // Infeasible: free coefficients below zero, and bound ones whose gradient wants them to grow
    vector<size_t> infeasible;
    for( size_t i = 0; i < n; ++i )
    {
      if( passive[i] )
      {
        if( nonneg[i] && (x[i] < 0.0) )
          infeasible.push_back( i );
      }else
      {
        double y = -b[i];
        for( size_t j = 0; j < n; ++j )
          y += passive[j] ? (A[i*n + j] * x[j]) : 0.0;
        if( y < -ytol )
          infeasible.push_back( i );
      }
    }
    if( infeasible.empty() )
      return true;

    if( infeasible.size() < ninf )
    {
      ninf = infeasible.size();
      backup = 3;
      for( const size_t i : infeasible )
        passive[i] = !passive[i];
    }else if( backup > 0 )
    {
      backup -= 1;
      for( const size_t i : infeasible )
        passive[i] = !passive[i];
    }else
    {
      const size_t i = infeasible.back();
      passive[i] = !passive[i];
      num_single += 1;
    }
  }//for( iterations )

  return false;
}//nnls_bpp_run(...)


/** Lawson & Hanson's active set, from the warm free set `passive`: one bound coefficient freed at a time, every
 step lowering the objective, so it ends where block pivoting cycles. */
vector<double> nnls_active_set( const vector<double> &A, const vector<double> &b, const vector<bool> &nonneg,
                                vector<bool> &passive )
{
  const size_t n = b.size();
  const double ytol = gradient_tolerance( b );

  // A feasible start: the warm set, less the coefficients its solution makes negative, until none is
  vector<double> x, z;
  for( size_t pass = 0; pass <= n; ++pass )
  {
    solve_free( A, b, passive, x );
    bool dropped = false;
    for( size_t i = 0; i < n; ++i )
    {
      if( passive[i] && nonneg[i] && (x[i] <= 0.0) )
      {
        passive[i] = false;
        dropped = true;
      }
    }
    if( !dropped )
      break;
  }
  for( size_t i = 0; i < n; ++i )
    x[i] = (nonneg[i] && (x[i] < 0.0)) ? 0.0 : x[i];

  vector<bool> skip( n, false );   // freed and at once bound again, with no step: not offered again until x moves
  const size_t max_outer = 3*n + 20;
  for( size_t outer = 0; outer < max_outer; ++outer )
  {
    // The bound coefficient whose gradient most wants it to grow
    size_t add = n;
    double most = -ytol;
    for( size_t i = 0; i < n; ++i )
    {
      if( passive[i] || skip[i] )
        continue;
      double y = -b[i];
      for( size_t j = 0; j < n; ++j )
        y += passive[j] ? (A[i*n + j] * x[j]) : 0.0;
      if( y < most )
      {
        most = y;
        add = i;
      }
    }
    if( add == n )
      break;
    passive[add] = true;

    // Step toward the free-set solution, binding the coefficients that reach zero first, until it is feasible
    for( size_t inner = 0; inner <= n; ++inner )
    {
      solve_free( A, b, passive, z );
      double alpha = 1.0;
      size_t first_zero = n;
      for( size_t i = 0; i < n; ++i )
      {
        if( passive[i] && nonneg[i] && (z[i] <= 0.0) )
        {
          const double a = x[i] / (x[i] - z[i]);
          if( a < alpha )
          {
            alpha = a;
            first_zero = i;
          }
        }
      }
      if( first_zero == n )
      {
        if( z != x )
          std::fill( begin(skip), end(skip), false );
        x = z;
        break;
      }
      for( size_t i = 0; i < n; ++i )
        x[i] += alpha * (z[i] - x[i]);
      if( alpha > 0.0 )
        std::fill( begin(skip), end(skip), false );
      else if( first_zero == add )
        skip[add] = true;
      for( size_t i = 0; i < n; ++i )
      {
        if( passive[i] && nonneg[i] && ((i == first_zero) || (x[i] <= 0.0)) )
        {
          passive[i] = false;
          x[i] = 0.0;
        }
      }
    }//for( inner )
  }//for( outer )

  return x;
}//nnls_active_set(...)
}//namespace


vector<double> nnls_bpp( const vector<double> &A, const vector<double> &b, const vector<bool> &nonneg,
                         vector<bool> &passive )
{
  const size_t n = b.size();
  assert( A.size() == n*n );
  assert( nonneg.size() == n );
  if( passive.size() != n )
    passive.assign( n, true );
  for( size_t i = 0; i < n; ++i )
  {
    if( !nonneg[i] )
      passive[i] = true;
  }

  // Block pivoting is fast, but its single exchanges can cycle (no positive-definite guarantee in floating point,
  //  near-duplicate columns): then the active set, from the same warm start
  vector<double> x;
  const vector<bool> start = passive;
  if( nnls_bpp_run( A, b, nonneg, passive, x ) )
    return x;
  passive = start;
  return nnls_active_set( A, b, nonneg, passive );
}//nnls_bpp(...)


vector<double> component( const Problem &problem, const Solution &solution, const size_t first_col,
                          const size_t last_col )
{
  vector<double> answer( problem.ch.n, 0.0 );
  for( size_t c = first_col; (c < last_col) && (c < problem.columns.size()); ++c )
  {
    const Column &col = problem.columns[c];
    const double coef = (c < solution.coef.size()) ? solution.coef[c] : 0.0;
    if( coef == 0.0 )
      continue;
    for( size_t i = 0; i < col.values.size(); ++i )
      answer[col.offset + i] += coef * col.values[i];
  }
  return answer;
}//component(...)


Solution solve( const Problem &problem, const int max_irls, const Solution *warm, const vector<size_t> &exclude,
                const bool uncertainties )
{
  Solution answer;
  const size_t n = problem.ch.n;
  const size_t ncol = problem.columns.size();
  if( (n == 0) || (problem.data.size() != n) )
  {
    answer.error = "solve: data does not match the channel range";
    return answer;
  }

  const auto offset_at = [&problem]( const size_t i ) -> double {
    return problem.offset.empty() ? 0.0 : problem.offset[i];
  };
  const auto extra_var_at = [&problem]( const size_t i ) -> double {
    return problem.extra_variance.empty() ? 0.0 : problem.extra_variance[i];
  };

  // Columns in the system: not excluded and not identically zero
  vector<bool> in_system( ncol, true );
  for( const size_t c : exclude )
  {
    if( c < ncol )
      in_system[c] = false;
  }
  for( size_t c = 0; c < ncol; ++c )
  {
    bool any = false;
    for( const double v : problem.columns[c].values )
      any = any || (v != 0.0);
    in_system[c] = in_system[c] && any;
  }
  vector<size_t> sys;         // system index -> column
  vector<long> pos( ncol, -1 );   // column -> system index
  for( size_t c = 0; c < ncol; ++c )
  {
    if( in_system[c] )
    {
      pos[c] = static_cast<long>( sys.size() );
      sys.push_back( c );
    }
  }
  const size_t p = sys.size();

  // Per-channel lists of (system index, value), for building the normal matrix
  vector<vector<pair<size_t,double>>> nonzeros( n );
  for( size_t k = 0; k < p; ++k )
  {
    const Column &col = problem.columns[sys[k]];
    for( size_t i = 0; i < col.values.size(); ++i )
    {
      if( (col.values[i] != 0.0) && ((col.offset + i) < n) )
        nonzeros[col.offset + i].emplace_back( k, col.values[i] );
    }
  }

  // Starting mean: the warm solution's model, else a lightly smoothed copy of the data
  vector<double> mu( n );
  if( warm && (warm->model.size() == n) )
  {
    mu = warm->model;
  }else
  {
    for( size_t i = 0; i < n; ++i )
    {
      double sum = 0.0;
      int count = 0;
      for( size_t j = ((i >= 2) ? (i - 2) : 0); (j <= (i + 2)) && (j < n); ++j )
      {
        sum += problem.data[j];
        count += 1;
      }
      mu[i] = sum / count;
    }
  }

  vector<bool> passive( p, true );
  if( warm && (warm->at_bound.size() == ncol) )
  {
    for( size_t k = 0; k < p; ++k )
      passive[k] = !warm->at_bound[sys[k]];
  }
  vector<bool> nonneg( p );
  for( size_t k = 0; k < p; ++k )
    nonneg[k] = problem.columns[sys[k]].nonneg;

  const double h = problem.knot_spacing;
  const int order = (problem.penalty_order == 3) ? 3 : 2;
  const double lambda = (problem.smoothing_length > 0.0) ? std::pow( problem.smoothing_length / h, 2.0*order ) : 0.0;
  const vector<double> diff_coefs = (order == 3) ? vector<double>{ -1.0, 3.0, -3.0, 1.0 } : vector<double>{ 1.0, -2.0, 1.0 };

  const auto model_of = [&]( const vector<double> &coefs ) -> vector<double> {
    vector<double> m( n );
    for( size_t i = 0; i < n; ++i )
    {
      double v = offset_at( i );
      for( const pair<size_t,double> &nz : nonzeros[i] )
        v += coefs[nz.first] * nz.second;
      m[i] = v;
    }
    return m;
  };

  // The quasi-deviance the weights 1/V(mu) minimize, V(t) = max(t, 0.5) + extra variance: 2 sum of the integral
  // of (y - t)/V(t) from mu to y (the Poisson deviance where there is no extra variance and mu >= 0.5).  Below
  // 0.5 the variance is constant, so a negative mu costs a finite quadratic.
  const auto quasi_deviance = [&]( const vector<double> &model ) -> double {
    const double c = 0.5;
    double d = 0.0;
    for( size_t i = 0; i < n; ++i )
    {
      const double y = problem.data[i], v = extra_var_at( i );
      const auto F = [y, v, c]( const double t ) -> double {   // an antiderivative of (y - t)/V(t)
        const double lo = (y*std::min( t, c ) - 0.5*std::min( t, c )*std::min( t, c )) / (c + v);
        return (t <= c) ? lo : (lo + ((y + v)*std::log( (t + v)/(c + v) ) - (t - c)));
      };
      d += 2.0 * (F( y ) - F( model[i] ));
    }
    return d;
  };
  const auto quad_form = []( const vector<double> &M, const vector<double> &v, const size_t dim ) -> double {
    double q = 0.0;
    for( size_t a = 0; a < dim; ++a )
    {
      if( v[a] == 0.0 )
        continue;
      double row = 0.0;
      for( size_t c = 0; c < dim; ++c )
        row += M[a*dim + c] * v[c];
      q += v[a] * row;
    }
    return q;
  };

  vector<double> x( p, 0.0 ), A, b, P;
  // The best iterate so far: its coefficients, model, free set, normal matrix and objective
  vector<double> best_x, best_mu, best_A;
  vector<bool> best_passive;
  double best_obj = std::numeric_limits<double>::infinity();
  int iter = 0;
  for( ; iter < std::max( 1, max_irls ); ++iter )
  {
    A.assign( p*p, 0.0 );
    b.assign( p, 0.0 );
    for( size_t i = 0; i < n; ++i )
    {
      const double w = 1.0 / (std::max( mu[i], 0.5 ) + extra_var_at( i ));
      if( w <= 0.0 )
        continue;
      const double target = problem.data[i] - offset_at( i );
      const vector<pair<size_t,double>> &nz = nonzeros[i];
      for( size_t a = 0; a < nz.size(); ++a )
      {
        b[nz[a].first] += w * nz[a].second * target;
        for( size_t c = a; c < nz.size(); ++c )
        {
          const double v = w * nz[a].second * nz[c].second;
          A[nz[a].first*p + nz[c].first] += v;
          if( c != a )
            A[nz[c].first*p + nz[a].first] += v;
        }
      }
    }

    P = A;   // the data term, so P below becomes the penalty (and ridge) alone

    // Second-difference penalty on the spline block, each row weighted by the data weight of its
    // middle basis function so the stiffness is the same in u at every count rate.
    if( (lambda > 0.0) && (problem.spline_count > static_cast<size_t>(order)) )
    {
      // Weights from the data term alone: rows share columns, so reading the diagonal as the
      // penalty accumulates would compound it knot by knot.
      vector<double> data_diag( p );
      for( size_t k = 0; k < p; ++k )
        data_diag[k] = A[k*p + k];
      const size_t width = diff_coefs.size();
      for( size_t j = 0; (j + width) <= problem.spline_count; ++j )
      {
        vector<long> ks( width );
        bool all_in = true;
        for( size_t a = 0; a < width; ++a )
        {
          ks[a] = pos[problem.spline_first + j + a];
          all_in = all_in && (ks[a] >= 0);
        }
        if( !all_in )
          continue;
        const double g = 0.5*(data_diag[ks[(width-1)/2]] + data_diag[ks[width/2]]);
        if( !(g > 0.0) )
          continue;
        for( size_t a = 0; a < width; ++a )
          for( size_t c = 0; c < width; ++c )
            A[ks[a]*p + ks[c]] += lambda * g * diff_coefs[a] * diff_coefs[c];
      }
    }

    // A whisper of ridge keeps collinear columns (e.g. coincident lines) solvable
    for( size_t k = 0; k < p; ++k )
      A[k*p + k] += 1.0E-10 * std::max( A[k*p + k], 1.0E-30 );

    for( size_t k = 0; k < (p*p); ++k )
      P[k] = A[k] - P[k];

    x = nnls_bpp( A, b, nonneg, passive );

    // The reweighted solve need not lower the objective; halve the step toward the best iterate until it does
    // (a convex combination keeps the bounds), and stop when no step helps.  Both are judged with this
    // iteration's penalty, since its weights move with the model.
    const auto objective = [&]( const vector<double> &coefs, const vector<double> &model ) -> double {
      return quasi_deviance( model ) + quad_form( P, coefs, p );
    };
    vector<double> trial_mu = model_of( x );
    double obj = objective( x, trial_mu );
    const double best_now = best_x.empty() ? std::numeric_limits<double>::infinity() : objective( best_x, best_mu );
    if( obj > best_now )
    {
      bool improved = false;
      for( double t = 0.5; !improved && (t >= (1.0/64.0)); t *= 0.5 )
      {
        vector<double> xt( p );
        for( size_t k = 0; k < p; ++k )
          xt[k] = best_x[k] + t*(x[k] - best_x[k]);
        vector<double> mt = model_of( xt );
        const double ot = objective( xt, mt );
        if( ot < best_now )
        {
          x = std::move( xt );
          trial_mu = std::move( mt );
          obj = ot;
          improved = true;
        }
      }
      if( !improved )
      {
        ++iter;
        break;
      }
      // (the free set stays the solver's: a blend of two solutions frees collinear columns together, and
      // their covariance is then near singular - Pu239's 59 keV line read 287000 +- 2000000)
    }
    const bool converged = std::isfinite( best_now ) && (std::fabs( best_now - obj ) < (1.0E-7 * std::fabs( obj ) + 1.0E-4));
    best_obj = obj;
    best_x = x;
    best_mu = trial_mu;
    best_passive = passive;
    best_A = A;
    mu = std::move( trial_mu );
    if( converged )
    {
      ++iter;
      break;
    }
  }//for( IRLS iterations )

  if( !best_x.empty() )
  {
    x = best_x;
    mu = best_mu;
    passive = best_passive;
    A = best_A;
  }

  answer.irls_iterations = iter;
  answer.model = mu;
  answer.deviance = poisson_deviance( problem.data, mu );
  answer.objective = std::isfinite( best_obj ) ? best_obj : answer.deviance;
  answer.chi2 = 0.0;
  for( size_t i = 0; i < n; ++i )
    answer.chi2 += std::pow( problem.data[i] - mu[i], 2.0 ) / std::max( mu[i], 0.5 );

  answer.coef.assign( ncol, 0.0 );
  answer.coef_sigma.assign( ncol, 0.0 );
  answer.at_bound.assign( ncol, true );
  for( size_t k = 0; k < p; ++k )
  {
    answer.coef[sys[k]] = x[k];
    answer.at_bound[sys[k]] = !passive[k];
  }

  // Uncertainties: the inverse of the penalized normal matrix restricted to the free coefficients
  vector<size_t> free_idx;
  for( size_t k = 0; k < p; ++k )
  {
    if( passive[k] )
      free_idx.push_back( k );
  }
  if( uncertainties && !free_idx.empty() && !A.empty() )
  {
    const size_t m = free_idx.size();
    Eigen::MatrixXd M( m, m );
    for( size_t a = 0; a < m; ++a )
      for( size_t c = 0; c < m; ++c )
        M(a,c) = A[free_idx[a]*p + free_idx[c]];
    // Inverted with its diagonal scaled to one: the spline's entries run ~1E4 and a peak's ~1E-6, and unscaled
    // the inverse loses more digits than a double has (Pu239's 59 keV line read 287000 +- 2000000)
    Eigen::VectorXd d( m );
    for( size_t a = 0; a < m; ++a )
      d(a) = (M(a,a) > 0.0) ? (1.0 / std::sqrt( M(a,a) )) : 1.0;
    const Eigen::MatrixXd S = d.asDiagonal() * M * d.asDiagonal();
    const Eigen::MatrixXd inv = d.asDiagonal() * S.ldlt().solve( Eigen::MatrixXd::Identity( m, m ) ) * d.asDiagonal();
    for( size_t a = 0; a < m; ++a )
    {
      const double v = inv(a,a);
      answer.coef_sigma[sys[free_idx[a]]] = (std::isfinite( v ) && (v > 0.0)) ? std::sqrt( v ) : 0.0;
    }
  }

  answer.ok = true;
  return answer;
}//solve(...)

}//namespace WarpedSplineFit
