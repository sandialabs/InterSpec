#ifndef PeakFit_imp_h
#define PeakFit_imp_h

#include <cmath>
#include <atomic>
#include <cstdio>
#include <vector>
#include <cassert>
#include <cstdint>
#include <cstdlib>
#include <algorithm>
#include <exception>
#include <type_traits>

#include "Eigen/Dense"

#include "SpecUtils/SpecUtilsAsync.h"

#include "InterSpec/PeakDists.h"
#include "InterSpec/PeakDists_imp.hpp"

namespace PeakFit
{

/** Half-width, in units of the channel uncertainty, of the smooth one-sided floor applied to the
 continuum-fit target `y = max(data - peaks, 0)/uncert` in #fit_continuum.

 The old hard `(data > peaks) ? (data - peaks)/uncert : 0` branch fired in EVERY empty channel
 carrying any model peak mass (`peaks >= 0` always, and at `data == 0` the uncertainty floors to
 1), so its zero-gradient side was the COMMON case in sparse spectra - deforming the autodiff
 Jacobian (AD-vs-finite-difference disagreements at converged fits traced here).  The quadratic
 hinge keeps the same intent (dont let overshooting peaks drag the continuum negative) while making
 the target C1: values differ from the old clamp by at most `hinge/4` (= this constant / 4, in
 sigma units) inside the +-hinge blend zone, and are exactly equal outside it.
 */
static const double ns_cont_target_hinge_nsigma = 0.25;

/** C1 smooth `max(x, 0)` with compact support (exact outside |x| >= r; quadratic blend inside;
 `>= max(x,0)` everywhere with excess <= r/4).  A local copy of RelActCalc::qmax_hinge (kept
 header-local to avoid layering PeakFit on RelActCalc) - keep the two in sync.
 */
template<typename T>
T smooth_max_zero( const T &x, const double r )
{
  assert( r > 0.0 );

  if( x >= r )
    return x;
  if( x <= -r )
    return T(0.0);
  return (x + r)*(x + r) / (4.0*r);
}//smooth_max_zero(...)


// Defined in PeakDists_imp.hpp; pulled in here so the (many) unqualified uses below still resolve.
using PeakDists::unit_pdf_to_cdf;


/** The value of a `double`, or of a `ceres::Jet<>` (i.e., without its derivatives). */
template<typename ScalarType>
double scalar_value( const ScalarType &v )
{
  if constexpr ( std::is_same_v<ScalarType,double> )
    return v;
  else
    return v.a;
}


/** Solves the linear least-squares problem `min |A*c - y|` by SVD - the slowest, but most accurate, of
 Eigen's methods (see the timing and accuracy comparison in #fit_amp_and_offset_core).

 When `ScalarType` is a `ceres::Jet<>`, only the values are factored.  With `A0`, `y0` the value
 parts, `c0 = A0^+ y0` and `r0 = y0 - A0*c0`, the solution's derivative along each derivative
 direction is that of the pseudo-inverse (Golub & Pereyra, 1973):
   dc = A0^+ (dy - dA c0)  +  (A0^T A0)^+ dA^T r0  +  (I - A0^+ A0) dA^T (A0^+)^T c0
 (the last term is zero when `A` has full column rank).  This is the derivative
 auto-differentiating through the solve gives, for an order of magnitude less work than a
 Jet-valued SVD; and it is the exact derivative, where an iterative SVD stops on its values, in
 whatever state that leaves its derivatives.

 @param num_const_cols The number of leading columns of `A` that do not depend on what is being
        differentiated with respect to (e.g., a continuum's polynomial terms), so whose derivatives
        need not be looked at; only a saving of work.
 */
template<typename ScalarType>
Eigen::VectorX<ScalarType> lls_solve( const Eigen::MatrixX<ScalarType> &A, const Eigen::VectorX<ScalarType> &y,
                                      const Eigen::Index num_const_cols = 0 )
{
#if( EIGEN_VERSION_AT_LEAST( 3, 4, 90 ) )
  using SvdType = Eigen::JacobiSVD<Eigen::MatrixXd,Eigen::ComputeThinU | Eigen::ComputeThinV>;
  const auto factor = []( const Eigen::MatrixXd &m ) -> SvdType { return SvdType( m ); };
#else
  using SvdType = Eigen::BDCSVD<Eigen::MatrixXd>;
  const auto factor = []( const Eigen::MatrixXd &m ) -> SvdType {
    return SvdType( m, Eigen::ComputeThinU | Eigen::ComputeThinV );
  };
#endif

  if constexpr ( std::is_same_v<ScalarType,double> )
  {
    return factor( A ).solve( y );
  }else
  {
    // A row per derivative direction, so each Jet's derivatives are contiguous in memory
    using DerivRows = Eigen::Matrix<double,ScalarType::DIMENSION,Eigen::Dynamic>;
    using DerivType = Eigen::Matrix<double,ScalarType::DIMENSION,1>;
    const Eigen::Index nrow = A.rows(), ncol = A.cols();
    assert( (num_const_cols >= 0) && (num_const_cols <= ncol) );

    Eigen::MatrixXd A0( nrow, ncol );
    Eigen::VectorXd y0( nrow );
    for( Eigen::Index col = 0; col < ncol; ++col )
    {
      for( Eigen::Index row = 0; row < nrow; ++row )
        A0(row,col) = A(row,col).a;
    }
    for( Eigen::Index row = 0; row < nrow; ++row )
      y0(row) = y(row).a;

    const SvdType svd = factor( A0 );
    const Eigen::VectorXd c0 = svd.solve( y0 );
    const Eigen::VectorXd r0 = y0 - A0*c0;

    // Over the numerical rank `solve(...)` used: A0^+ = V S^-1 U^T, and (A0^T A0)^+ = V S^-2 V^T
    const Eigen::Index rank = svd.rank();
    const bool full_rank = (rank == ncol);
    const Eigen::Ref<const Eigen::MatrixXd> U = svd.matrixU().leftCols( rank );
    const Eigen::Ref<const Eigen::MatrixXd> V = svd.matrixV().leftCols( rank );
    const Eigen::ArrayXd inv_s = svd.singularValues().head( rank ).array().inverse();

    // `rhs = dy - dA c0`, `g = dA^T r0` and, if rank deficient, `h = dA^T (A0^+)^T c0`; transposed.
    DerivRows rhs_t( ScalarType::DIMENSION, nrow );
    DerivRows g_t = DerivRows::Zero( ScalarType::DIMENSION, ncol );
    DerivRows h_t;
    Eigen::VectorXd pinv_t_c0;
    if( !full_rank )
    {
      h_t = DerivRows::Zero( ScalarType::DIMENSION, ncol );
      pinv_t_c0 = U * (inv_s * (V.transpose()*c0).array()).matrix();
    }

    for( Eigen::Index row = 0; row < nrow; ++row )
      rhs_t.col(row) = y(row).v;

    for( Eigen::Index col = num_const_cols; col < ncol; ++col )
    {
      for( Eigen::Index row = 0; row < nrow; ++row )
      {
        const DerivType &dA = A(row,col).v;
        rhs_t.col(row) -= c0(col) * dA;
        g_t.col(col) += r0(row) * dA;
        if( !full_rank )
          h_t.col(col) += pinv_t_c0(row) * dA;
      }
    }

    // dc^T = rhs^T U S^-1 V^T  +  g^T V S^-2 V^T  +  h^T (I - V V^T)
    DerivRows in_v = rhs_t * U;                                // (derivative directions) x rank
    in_v.array().rowwise() *= inv_s.transpose();
    in_v.noalias() += (g_t * V) * (inv_s*inv_s).matrix().asDiagonal();
    DerivRows dc_t = in_v * V.transpose();
    if( !full_rank )
      dc_t += h_t - (h_t * V) * V.transpose();

    Eigen::VectorX<ScalarType> coeffs( ncol );
    for( Eigen::Index i = 0; i < ncol; ++i )
    {
      coeffs(i).a = c0(i);
      coeffs(i).v = dc_t.col(i);
    }

    return coeffs;
  }//if( double ) / else( a Jet )
}//lls_solve(...)


/** `lls_solve(A,y)`, but with the coefficients of the last `num_nonneg` columns not allowed to be
 negative: Lawson & Hanson's active-set non-negative least squares (1974, ch. 23), with the other
 columns always free.

 A coefficient that would be negative is held at zero; the others are solved for, stepping back to
 the boundary of the allowed region (and holding the coefficient that reaches it) whenever a solve
 would leave it; and a held coefficient is freed again while the fit, with the others at their
 solution, would give it a positive value.  This ends at the constrained minimum, for any `A` (to
 the SVD's numerical rank, as `lls_solve(...)` does).  Most calls have no coefficient negative, and
 cost one solve; otherwise the search starts with the negative ones held, which usually is the
 answer, and costs a solve of the values per step of the search, and a second solve with
 derivatives at the end.

 For `A` of full column rank the solution is continuous in `A` and `y`, and the minimum reached is
 continuously differentiable, but the solution is only piecewise differentiable: for a `ceres::Jet`,
 the derivatives are those with the set of held columns kept as it is.

 `num_const_cols` is as for `lls_solve(...)`; none of them may be among the last `num_nonneg`.
 */
template<typename ScalarType>
Eigen::VectorX<ScalarType> lls_solve_nonneg( const Eigen::MatrixX<ScalarType> &A,
                                             const Eigen::VectorX<ScalarType> &y,
                                             const Eigen::Index num_nonneg,
                                             const Eigen::Index num_const_cols = 0 )
{
  const Eigen::Index nrow = A.rows(), ncol = A.cols();
  const Eigen::Index first_nonneg = ncol - num_nonneg;
  assert( (num_nonneg >= 0) && (first_nonneg >= 0) );
  assert( num_const_cols <= first_nonneg );  //so the held columns are never among them

  const Eigen::VectorX<ScalarType> unconstrained = lls_solve( A, y, num_const_cols );

  bool any_negative = false;
  for( Eigen::Index col = first_nonneg; col < ncol; ++col )
    any_negative |= (scalar_value( unconstrained(col) ) < 0.0);
  if( !any_negative )
    return unconstrained;

  Eigen::MatrixXd A0( nrow, ncol );
  Eigen::VectorXd y0( nrow );
  for( Eigen::Index row = 0; row < nrow; ++row )
  {
    y0(row) = scalar_value( y(row) );
    for( Eigen::Index col = 0; col < ncol; ++col )
      A0(row,col) = scalar_value( A(row,col) );
  }

  std::vector<bool> is_free( static_cast<size_t>(ncol), true );

  // The least-squares solution with the held columns at zero
  const auto solve_free = [&]() -> Eigen::VectorXd {
    const Eigen::Index num_free = static_cast<Eigen::Index>( std::count( begin(is_free), end(is_free), true ) );
    Eigen::MatrixXd A_free( nrow, num_free );
    for( Eigen::Index col = 0, free_col = 0; col < ncol; ++col )
    {
      if( is_free[col] )
        A_free.col( free_col++ ) = A0.col( col );
    }

    const Eigen::VectorXd free_coeffs = (num_free > 0) ? lls_solve( A_free, y0 ) : Eigen::VectorXd();
    Eigen::VectorXd answer = Eigen::VectorXd::Zero( ncol );
    for( Eigen::Index col = 0, free_col = 0; col < ncol; ++col )
    {
      if( is_free[col] )
        answer(col) = free_coeffs( free_col++ );
    }
    return answer;
  };//solve_free

  // The method needs a start where the free non-negative coefficients are all positive: holding the
  //  ones that were negative usually gives one; otherwise start with all of them held.
  for( Eigen::Index col = first_nonneg; col < ncol; ++col )
    is_free[col] = (scalar_value( unconstrained(col) ) > 0.0);
  Eigen::VectorXd x = solve_free();
  for( Eigen::Index col = first_nonneg; col < ncol; ++col )
  {
    if( is_free[col] && (x(col) <= 0.0) )
    {
      std::fill( begin(is_free) + first_nonneg, end(is_free), false );
      x = solve_free();
      break;
    }
  }

  // A held column that, on round-off, did not take a positive coefficient when freed; not tried again
  //  until another column is freed.
  std::vector<bool> rejected( static_cast<size_t>(ncol), false );

  // (a set of free columns the search settles on is never repeated - each lowers the sum of squared
  //  residuals - so it ends; the limit, never reached in 50,000 random trials, is against round-off,
  //  and if it were reached the answer is still allowed, and the least-squares fit of its free set)
  for( Eigen::Index pass = 0; pass < 3*ncol; ++pass )
  {
    // Free the held column the residuals most want back, if any does (meaningfully)
    const Eigen::VectorXd resid = y0 - A0*x;
    const Eigen::VectorXd gradient = A0.transpose() * resid;
    Eigen::Index to_free = -1;
    for( Eigen::Index col = first_nonneg; col < ncol; ++col )
    {
      if( is_free[col] || rejected[col] )
        continue;
      const double threshold = 1.0E-9 * A0.col(col).norm() * resid.norm();
      if( (gradient(col) > threshold) && ((to_free < 0) || (gradient(col) > gradient(to_free))) )
        to_free = col;
    }

    if( to_free < 0 )
      break;

    is_free[to_free] = true;

    for( Eigen::Index step = 0; step <= ncol; ++step )
    {
      const Eigen::VectorXd s = solve_free();

      if( (step == 0) && (s(to_free) <= 0.0) )
      {
        is_free[to_free] = false;
        rejected[to_free] = true;
        break;
      }

      // Step from `x` towards `s`, as far as all the free non-negative coefficients stay positive
      double alpha = 1.0;
      Eigen::Index to_hold = -1;
      for( Eigen::Index col = first_nonneg; col < ncol; ++col )
      {
        if( is_free[col] && (s(col) <= 0.0) )
        {
          const double col_alpha = x(col) / (x(col) - s(col));
          if( (to_hold < 0) || (col_alpha < alpha) )
          {
            alpha = col_alpha;
            to_hold = col;
          }
        }
      }//for( loop over the non-negative columns )

      if( to_hold < 0 )
      {
        x = s;
        std::fill( begin(rejected), end(rejected), false );
        break;
      }

      x += alpha * (s - x);
      for( Eigen::Index col = first_nonneg; col < ncol; ++col )
      {
        if( is_free[col] && ((col == to_hold) || (x(col) <= 0.0)) )
        {
          is_free[col] = false;
          x(col) = 0.0;
        }
      }
    }//for( steps back to the allowed region )
  }//for( passes )

  if constexpr ( std::is_same_v<ScalarType,double> )
  {
    return x;
  }else
  {
    // The derivatives, with the held columns kept held
    const Eigen::Index num_free = static_cast<Eigen::Index>( std::count( begin(is_free), end(is_free), true ) );
    Eigen::MatrixX<ScalarType> A_free( nrow, num_free );
    for( Eigen::Index col = 0, free_col = 0; col < ncol; ++col )
    {
      if( is_free[col] )
        A_free.col( free_col++ ) = A.col( col );
    }

    Eigen::VectorX<ScalarType> free_coeffs;
    if( num_free > 0 )
      free_coeffs = lls_solve( A_free, y, num_const_cols );

    Eigen::VectorX<ScalarType> coeffs( ncol );
    for( Eigen::Index col = 0, free_col = 0; col < ncol; ++col )
      coeffs(col) = is_free[col] ? free_coeffs( free_col++ ) : ScalarType( 0.0 );

    return coeffs;
  }//if( double ) / else
}//lls_solve_nonneg(...)


/** This function fits the polynomial continuum for a region with a number of fixed amplitude peaks.
 *
 * When `ScalarType` is a `ceres::Jet<>` and the design matrix does not depend on the fit
 * parameters (all non-peak-CDF continua, with a derivative-free `ref_energy` - e.g. RelActCalcAuto
 * with its fixed ROI channel ranges), the matrix is factored in plain `double` and the
 * factorization applied to the Jet-valued right-hand side.  The LLS solution is linear in the RHS,
 * so this is mathematically identical to solving in Jet arithmetic, but ~an order of magnitude
 * cheaper (a Jet<double,32> multiply costs ~33 double multiplies), and it sidesteps the NaN
 * derivative values the Jet-valued `svd.solve(y)` could produce for peaks with a skew.
 * The peak-CDF step continua build the design matrix from the peaks themselves, so they always
 * use the Jet-valued solve.
 */
template<typename PeakType, typename ScalarType>
void fit_continuum( const float * const x,
                    const float * const data,
                    const float * const data_uncert,
                    const size_t nbin,
                    const PeakContinuum::OffsetType cont_type,
                    const ScalarType ref_energy,
                    const std::vector<PeakType> &fixedAmpPeaks,
                    const bool multithread,
                    ScalarType *continuum_coeffs,
                    ScalarType *peak_counts )
{
  using namespace std;

  static const double MIN_CHANNEL_UNCERT = 1.0;

  const int num_polynomial_terms = static_cast<int>( PeakContinuum::num_linear_fit_pars( cont_type ) );
  const bool step_continuum = PeakContinuum::is_step_continuum( cont_type );
  const bool cdf_step = PeakContinuum::is_peak_cdf_step_continuum( cont_type );
  // Number of peak-CDF step coefficients: 1 for FlatStepCDF/LinearStepCDF, 2 for BiLinearStepCDF.
  //  Here every peak has a fixed amplitude, so these are linear and get their own LLS columns.
  const Eigen::Index num_step_terms
             = static_cast<Eigen::Index>( PeakContinuum::num_cdf_step_pars( cont_type ) );

  // Loosely following:
  //   https://eigen.tuxfamily.org/dox/group__LeastSquares.html
  // using the SVD (slowest, but most accurate) method

  const Eigen::Index num_poly_terms = static_cast<Eigen::Index>( num_polynomial_terms  );

  // The step coefficients are solved by LLS here, since the peak amplitudes are known.
  const Eigen::Index num_lls_terms = num_poly_terms + num_step_terms;

  Eigen::VectorX<ScalarType> y( static_cast<Eigen::Index>(nbin) );
  std::vector<double> uncerts( nbin, 1.0 );

  double roi_data_sum = 0.0;

#if( PEAK_CONTINUUM_DATA_STEP_SUBTRACT )
  double min_data_val = static_cast<double>( data[0] );
  for( size_t row = 0; row < nbin; ++row )
  {
    roi_data_sum += (std::max)( data[row], 0.0f );
    min_data_val = (std::min)( min_data_val, static_cast<double>( data[row] ) );
  }
  if( step_continuum && !cdf_step )
  {
    min_data_val = (std::max)( min_data_val, 0.0 );
    roi_data_sum -= min_data_val * nbin;
  }else
  {
    // The CDF step types build their step from the peaks, not from the cumulative data.
    min_data_val = 0.0;
  }
#else
  const double min_data_val = 0.0;
  for( size_t row = 0; row < nbin; ++row )
    roi_data_sum += (std::max)( data[row], 0.0f );
#endif

  // Zero out the destination count array
  for( size_t row = 0; row < nbin; ++row )
    peak_counts[row] = ScalarType(0.0);

  // Add the Gaussian + Skew component of the peaks to destination counts
  const size_t nfixedpeak = fixedAmpPeaks.size();

  if( multithread && (nfixedpeak > 8) ) //8 is arbitrary.
  {
    // TODO: multi-thread computation needs to be evaluated more hollistically both here and in #RelActAutoSolution::eval
    const unsigned nthread = (std::min)( 16, (std::min)( static_cast<int>(nfixedpeak), (std::max)( 1, static_cast<int>( std::thread::hardware_concurrency() ) ) ) );

    vector<vector<ScalarType>> results( nthread );

    SpecUtilsAsync::ThreadPool pool;

    for( size_t thread_index = 0; thread_index < nthread; ++thread_index )
    {
      pool.post( [nbin, thread_index, nfixedpeak, nthread, &results, &fixedAmpPeaks, &x](){
        results[thread_index].resize( nbin, ScalarType(0.0) );

        for( size_t peak_index = thread_index; peak_index < nfixedpeak; peak_index += nthread )
        {
          fixedAmpPeaks[peak_index].gauss_integral( x, results[thread_index].data(), nbin );
        }//for( size_t peak_index = 0; peak_index < nfixedpeak; ++peak_index )
      } );
    }//for( size_t thread_index = 0; thread_index < nthread; ++thread_index )

    pool.join();

    /*
    vector<std::thread> threads( nthread );
    for( size_t thread_index = 0; thread_index < nthread; ++thread_index )
    {
      threads[thread_index] = std::thread( [nbin, thread_index, nfixedpeak, nthread, &results, &fixedAmpPeaks, &x](){
        results[thread_index].resize( nbin, ScalarType(0.0) );

        for( size_t peak_index = thread_index; peak_index < nfixedpeak; peak_index += nthread )
        {
          fixedAmpPeaks[peak_index].gauss_integral( x, results[thread_index].data(), nbin );
        }//for( size_t peak_index = 0; peak_index < nfixedpeak; ++peak_index )
      } );
    }

    for( size_t thread_index = 0; thread_index < nthread; ++thread_index )
    {
      threads[thread_index].join();
    }
    */

    // TODO: use Eigen to vectorize these sums
    for( size_t thread_index = 0; thread_index < nthread; ++thread_index )
    {
      for( size_t i = 0; i < nbin; ++i )
        peak_counts[i] += results[thread_index][i];
    }
  }else
  {
    for( size_t peak_index = 0; peak_index < nfixedpeak; ++peak_index )
    {
      fixedAmpPeaks[peak_index].gauss_integral( x, peak_counts, nbin );
    }//for( size_t peak_index = 0; peak_index < nfixedpeak; ++peak_index )
  }//if( multithread && (nfixedpeak > 8) ) / else

  // For CDF step types, precompute the amplitude-weighted peak CDF per channel:
  //   cdf_amp_sum[row] = SUM_j( amp_j * CDFbar_j(chan_center) ) * dx
  // which is the basis the step coefficients multiply.  Step coefficient k additionally carries a
  // factor of (chan_center - ref_energy)^k, applied when the design matrix is built.
  //
  // Unit-area peak integrals come from photopeak_function_integral (templated on ScalarType, so
  // Ceres Jet derivative info is preserved), turned into a CDF by cumulative summation in
  // unit_pdf_to_cdf.  That cumulative sum starts at the ROI's first channel edge and saturates at
  // its last, i.e. it is exactly the ROI-anchored CDFbar the evaluator uses - see
  // PeakContinuum::cdf_step_anchor_energies(...).
  vector<ScalarType> cdf_amp_sum;
  if( cdf_step )
  {
    cdf_amp_sum.resize( nbin, ScalarType(0.0) );

    vector<ScalarType> pdf_per_channel( nbin );
    vector<ScalarType> cdf_per_channel( nbin );

    for( size_t peak_index = 0; peak_index < nfixedpeak; ++peak_index )
    {
      const ScalarType &amp_val = fixedAmpPeaks[peak_index].amplitude();
      const ScalarType &mean_val = fixedAmpPeaks[peak_index].mean();
      const ScalarType &sigma_val = fixedAmpPeaks[peak_index].sigma();
      const PeakDef::SkewType skew = fixedAmpPeaks[peak_index].skewType();

      // Get skew parameters as ScalarType pointer
      const ScalarType *skew_pars = nullptr;
      if constexpr ( std::is_same_v<PeakType, PeakDef> )
      {
        skew_pars = (skew != PeakDef::SkewType::NoSkew)
                    ? (fixedAmpPeaks[peak_index].coefficients() + PeakDef::CoefficientType::SkewPar0)
                    : nullptr;
      }else
      {
        skew_pars = (skew != PeakDef::SkewType::NoSkew)
                    ? fixedAmpPeaks[peak_index].skew_parameters()
                    : nullptr;
      }

      // Compute unit-area peak PDF integral per channel, then CDF at channel centers
      std::fill( pdf_per_channel.begin(), pdf_per_channel.end(), ScalarType(0.0) );
      PeakDists::photopeak_function_integral( mean_val, sigma_val, ScalarType(1.0),
                                              skew, skew_pars, nbin, x, pdf_per_channel.data() );
      unit_pdf_to_cdf( pdf_per_channel.data(), cdf_per_channel.data(), nbin );

      for( size_t row = 0; row < nbin; ++row )
      {
        const double dx = x[row+1] - x[row];
        cdf_amp_sum[row] += amp_val * cdf_per_channel[row] * dx;
      }
    }//for( peak_index )
  }//if( cdf_step )

  // Fills the LLS right-hand-side `y` (and `uncerts`), plus the design matrix `A_mat`.
  //  `A_mat`s scalar type is plain `double` when the design matrix does not depend on the fit
  //  parameters (see the function doc-comment), and `ScalarType` otherwise: the design-matrix
  //  entries depend on the fit parameters only through `ref_e` and - for the peak-CDF step
  //  continua - the peak amplitudes/shapes; the channel edges, data, and uncertainties are
  //  all constants.
  const auto fill_design_and_rhs = [&]( auto &A_mat, const auto ref_e )
  {
    // RT is `double` when the design matrix is parameter-independent, and `ScalarType` otherwise
    using RT = std::decay_t<decltype(ref_e)>;

    double step_cumulative_data = 0.0;

    for( size_t row = 0; row < nbin; ++row )
    {
      const double data_counts = data[row];
      const double data_counts_uncert = data_uncert ? data_uncert[row] : sqrt(data[row]);
      const double x0 = x[row];
      const double x1 = x[row+1];
      const RT x0_rel = x0 - ref_e;
      const RT x1_rel = x1 - ref_e;

      const double uncert = (data_counts_uncert > MIN_CHANNEL_UNCERT) ? data_counts_uncert : 1.0;

      uncerts[row] = uncert;

      if( step_continuum && !cdf_step )
        step_cumulative_data += (data_counts - min_data_val);

      // Smooth one-sided floor on the fit target - C1 in the peak parameters, same intent as the
      //  old hard `(data > peaks) ? (data - peaks)/uncert : 0` clamp (see ns_cont_target_hinge_nsigma).
      const ScalarType target_deficit = data_counts - peak_counts[row];
      y(row) = smooth_max_zero( target_deficit, ns_cont_target_hinge_nsigma*uncert ) / uncert;

#if( PERFORM_DEVELOPER_CHECKS )
      {// Opt-in activation statistics for the (former) clamp - how often the floored side is hit.
        static const bool s_clamp_stats = ( std::getenv("RELACT_CONT_CLAMP_STATS") != nullptr );
        if( s_clamp_stats )
        {
          static std::atomic<uint64_t> s_num_channels{ 0 }, s_num_floored{ 0 };
          double deficit_val;
          if constexpr ( std::is_same_v<ScalarType,double> )
            deficit_val = target_deficit;
          else
            deficit_val = target_deficit.a;
          if( deficit_val <= 0.0 )
            s_num_floored += 1;
          const uint64_t nchan = ++s_num_channels;
          if( (nchan & 0x3FFFF) == 0 )  //print every ~262k channels
            fprintf( stderr, "RELACT_CONT_CLAMP_STATS: %llu of %llu channels (%.2f%%) on the floored side\n",
                     static_cast<unsigned long long>(s_num_floored.load()),
                     static_cast<unsigned long long>(nchan),
                     (100.0*s_num_floored.load())/nchan );
        }//if( s_clamp_stats )
      }
#endif //PERFORM_DEVELOPER_CHECKS

      for( Eigen::Index col = 0; col < num_poly_terms; ++col )
      {
        const double exp = col + 1.0;

        if( !cdf_step && step_continuum
            && ((num_polynomial_terms == 2) || (num_polynomial_terms == 3))
            && (col == (num_polynomial_terms - 1)) )
        {
          // This logic mirrors that of PeakContinuum::offset_integral(...), and code
          // If you change it in one place - change it in here, below, and in offset_integral.
          const double frac_data = (roi_data_sum > 0.0)
              ? (step_cumulative_data - 0.5*(data_counts - min_data_val)) / roi_data_sum : 0.5;
          const double contribution = frac_data * (x1 - x0);

          A_mat(row,col) = RT(contribution / uncert);

          check_jet_for_NaN( A_mat(row,col) );
        }else if( !cdf_step && step_continuum && (num_polynomial_terms == 4) )
        {
          const double frac_data = (roi_data_sum > 0.0)
              ? (step_cumulative_data - 0.5*(data_counts - min_data_val)) / roi_data_sum : 0.5;

          RT contrib( 0.0 );
          switch( col )
          {
            case 0: contrib = (1.0 - frac_data) * (x1_rel - x0_rel);                     break;
            case 1: contrib = 0.5 * (1.0 - frac_data) * (x1_rel*x1_rel - x0_rel*x0_rel); break;
            case 2: contrib = frac_data * (x1_rel - x0_rel);                             break;
            case 3: contrib = 0.5 * frac_data * (x1_rel*x1_rel - x0_rel*x0_rel);         break;
            default: assert( 0 ); break;
          }//switch( col )

          A_mat(row,col) = contrib / uncert;

          check_jet_for_NaN( contrib );
          check_jet_for_NaN( uncert );
          check_jet_for_NaN( A_mat(row,col) );
        }else
        {
          const RT contribution = (1.0/exp) * (pow(x1_rel,exp) - pow(x0_rel,exp));

          A_mat(row,col) = contribution / uncert;

          check_jet_for_NaN( contribution );
          check_jet_for_NaN( uncert );
          check_jet_for_NaN( A_mat(row,col) );
        }
      }//for( int order = 0; order < maxorder; ++order )

      // Peak-CDF step columns; coefficient k multiplies cdf_amp_sum * (chan_center - ref)^k.
      //  These are built from the peaks themselves, so a CDF step continuum never takes the
      //  constant-design (RT == double) path.
      for( Eigen::Index k = 0; k < num_step_terms; ++k )
      {
        if constexpr ( std::is_same_v<RT,ScalarType> )
        {
          const ScalarType center_rel = 0.5*(x0_rel + x1_rel);
          ScalarType contrib = cdf_amp_sum[row];
          for( Eigen::Index e = 0; e < k; ++e )
            contrib *= center_rel;

          A_mat(row, num_poly_terms + k) = contrib / uncert;

          check_jet_for_NaN( contrib );
          check_jet_for_NaN( A_mat(row, num_poly_terms + k) );
        }else
        {
          assert( 0 ); //A peak-CDF continuum implies a parameter-dependent design matrix
        }
      }//for( Eigen::Index k = 0; k < num_step_terms; ++k )
    }//for( size_t row = 0; row < nbin; ++row )
  };//fill_design_and_rhs lambda


  Eigen::VectorX<ScalarType> coeffs;    //The solved continuum coefficients (num_lls_terms of them)
  Eigen::VectorX<ScalarType> cont_vals; //The continuum counts, divided by `uncerts` (i.e., A*coeffs), per channel

  // The reference solve: build the design matrix in `ScalarType` and solve the LLS problem in
  //  that arithmetic (i.e., through `ceres::Jet` when auto-differentiating).
  const auto solve_generic = [&]()
  {
    Eigen::MatrixX<ScalarType> A( static_cast<Eigen::Index>(nbin), num_lls_terms );

    fill_design_and_rhs( A, ref_energy );

#if( EIGEN_VERSION_AT_LEAST( 3, 4, 90 ) )
    const Eigen::JacobiSVD<Eigen::MatrixX<ScalarType>,Eigen::ComputeThinU | Eigen::ComputeThinV> svd(A);
#else
    const Eigen::BDCSVD<Eigen::MatrixX<ScalarType>> svd(A, Eigen::ComputeThinU | Eigen::ComputeThinV );
#endif

    coeffs = svd.solve(y); // coeffs will contain [c_0, c_1, c_2, c_3]

    check_jet_array_for_NaN( coeffs.data(), coeffs.size() );

    //If time is a real issue, we could try other methods, like:
    //Eigen::VectorX<ScalarType> coeffs = A.colPivHouseholderQr().solve(y);

    //If we wanted to get the covariance matrix and/or parameter uncertainties, we could (unchecked):
    //Calculate residuals
    //Eigen::VectorX<ScalarType> residuals = y - A * coeffs;
    //Calculate variance of residuals
    //double sigma_squared = (residuals.squaredNorm()) / (residuals.size() - A.cols());
    //Calculate covariance matrix
    //Eigen::MatrixXd covariance_matrix = sigma_squared * (A_weighted.transpose() * A_weighted).inverse();
    //Extract uncertainties (standard errors)
    //Eigen::VectorXd uncertainties = covariance_matrix.diagonal().array().sqrt();
    //Calculate correlation matrix
    //Eigen::MatrixXd correlation_matrix = covariance_matrix;
    //for (int i = 0; i < correlation_matrix.rows(); ++i) {
    //  for (int j = 0; j < correlation_matrix.cols(); ++j) {
    //    correlation_matrix(i, j) /= (uncertainties(i) * uncertainties(j));
    //  }
    //}

    cont_vals = A * coeffs;
  };//solve_generic lambda

  try
  {
    bool solved_with_const_design = false;

#if( defined(CERES_PUBLIC_JET_H_) )
    if constexpr ( !std::is_same_v<ScalarType,double> )
    {
      static_assert( std::is_same_v<ScalarType,ceres::Jet<double,ScalarType::DIMENSION>>,
                    "fit_continuum: a non-double ScalarType must be ceres::Jet<double,N>" );

      // The design matrix depends on the fit parameters only through `ref_energy` (for the
      //  non-peak-CDF continua), so when `ref_energy` carries no derivative information we can
      //  factor the matrix in plain doubles, and solve for the value and every derivative
      //  direction of the Jet RHS through that one factorization - see the function doc-comment.
      bool design_is_const = !cdf_step;
      for( int i = 0; design_is_const && (i < ScalarType::DIMENSION); ++i )
        design_is_const = (ref_energy.v[i] == 0.0);

      if( design_is_const )
      {
        constexpr int num_deriv = ScalarType::DIMENSION;

        Eigen::MatrixXd A_d( static_cast<Eigen::Index>(nbin), num_lls_terms );

        fill_design_and_rhs( A_d, ref_energy.a );

#if( EIGEN_VERSION_AT_LEAST( 3, 4, 90 ) )
        const Eigen::JacobiSVD<Eigen::MatrixXd,Eigen::ComputeThinU | Eigen::ComputeThinV> svd( A_d );
#else
        const Eigen::BDCSVD<Eigen::MatrixXd> svd( A_d, Eigen::ComputeThinU | Eigen::ComputeThinV );
#endif

        // Solve the value column and each derivative column with the same (thresholded)
        //  pseudo-inverse, so the derivative parts are the exact derivatives of the value part.
        Eigen::MatrixXd rhs( static_cast<Eigen::Index>(nbin), 1 + num_deriv );
        for( size_t row = 0; row < nbin; ++row )
        {
          rhs(row,0) = y(row).a;
          for( int j = 0; j < num_deriv; ++j )
            rhs(row,1+j) = y(row).v[j];
        }

        const Eigen::MatrixXd solved = svd.solve( rhs );
        const Eigen::MatrixXd predicted = A_d * solved;   // nbin x (1 + num_deriv)

        coeffs.resize( num_lls_terms );
        for( Eigen::Index i = 0; i < num_lls_terms; ++i )
        {
          coeffs(i).a = solved(i,0);
          for( int j = 0; j < num_deriv; ++j )
            coeffs(i).v[j] = solved(i,1+j);
        }

        cont_vals.resize( static_cast<Eigen::Index>(nbin) );
        for( size_t row = 0; row < nbin; ++row )
        {
          cont_vals(row).a = predicted(row,0);
          for( int j = 0; j < num_deriv; ++j )
            cont_vals(row).v[j] = predicted(row,1+j);
        }

        check_jet_array_for_NaN( coeffs.data(), coeffs.size() );

        solved_with_const_design = true;

#if( PERFORM_DEVELOPER_CHECKS && !defined(NDEBUG) )
        // Cross-check the double-factorization against the Jet-valued SVD solve; opt-in via
        //  environment variable, since it roughly doubles the cost of every continuum fit.
        static const bool s_check_const_design_lls = ( std::getenv("RELACT_CHECK_CONT_LLS") != nullptr );
        if( s_check_const_design_lls )
        {
          const Eigen::VectorX<ScalarType> fast_coeffs = coeffs;
          const Eigen::VectorX<ScalarType> fast_cont_vals = cont_vals;

          solve_generic(); //overwrites `coeffs` and `cont_vals` with the Jet-SVD reference values

          for( Eigen::Index i = 0; i < num_lls_terms; ++i )
          {
            // The Jet-valued SVD can produce NaN derivatives (see doc-comment); the double
            //  factorization is exact there, so only compare where the reference is finite.
            if( std::isfinite(coeffs(i).a) && std::isfinite(fast_coeffs(i).a) )
            {
              const double tol = 1.0E-6 * (std::max)( 1.0, (std::max)( fabs(coeffs(i).a), fabs(fast_coeffs(i).a) ) );
              assert( fabs(coeffs(i).a - fast_coeffs(i).a) < tol );
            }

            for( int j = 0; j < num_deriv; ++j )
            {
              if( std::isfinite(coeffs(i).v[j]) && std::isfinite(fast_coeffs(i).v[j]) )
              {
                const double tol = 1.0E-4 * (std::max)( 1.0, (std::max)( fabs(coeffs(i).v[j]), fabs(fast_coeffs(i).v[j]) ) );
                assert( fabs(coeffs(i).v[j] - fast_coeffs(i).v[j]) < tol );
              }
            }
          }//for( loop over coefficients )

          coeffs = fast_coeffs;       //keep the fast-path values, so behavior doesnt
          cont_vals = fast_cont_vals; //  depend on the environment variable
        }//if( s_check_const_design_lls )
#endif //PERFORM_DEVELOPER_CHECKS && !NDEBUG
      }//if( design_is_const )
    }//if constexpr( ScalarType is a ceres::Jet )
#endif //defined(CERES_PUBLIC_JET_H_)

    if( !solved_with_const_design )
      solve_generic();

    assert( coeffs.size() == num_lls_terms );
    assert( coeffs.rows() == num_lls_terms );

    // Copy polynomial coefficients
    for( Eigen::Index i = 0; i < num_poly_terms; ++i )
      continuum_coeffs[i] = coeffs(i);

    // The step coefficients follow the polynomial terms, matching PeakContinuum's parameter order.
    //  e.g. FlatStepCDF: [constant, step0]; LinearStepCDF: [constant, linear, step0];
    //       BiLinearStepCDF: [constant, linear, step0, step1]
    for( Eigen::Index k = 0; k < num_step_terms; ++k )
      continuum_coeffs[num_poly_terms + k] = coeffs(num_poly_terms + k);

    for( size_t bin = 0; bin < nbin; ++bin )
    {
      // NOTE: smoothing this hard clamp with the same hinge as the fit-target floor was tried
      //  (2026-07) and REVERTED: the idb_enrichment_check gate showed constrained shallow-surface
      //  fits reshuffling into worse basins (one file chi2 +135), while the unconstrained corpus
      //  slightly improved - net not neutral-or-better.  The zero-gradient side here is also far
      //  rarer than the fit-target floors was (the fitted continuum seldom dips negative).
      ScalarType y_continuum = cont_vals(bin) * uncerts[bin];
      double scalar_continuum = 0.0;
      if constexpr ( std::is_same_v<ScalarType,double> )
        scalar_continuum = y_continuum;
      else
        scalar_continuum = y_continuum.a;

      if( scalar_continuum < 0.0 )
        y_continuum = ScalarType(0.0);
      peak_counts[bin] += y_continuum;
    }
  }catch( std::exception &e )
  {
    cerr << "RelActCalcAuto::fit_continuum(...): caught: " << e.what() << endl;

    throw runtime_error( "RelActCalcAuto::fit_continuum(...): trouble finding coeffs." );
  }//try / catch
}//void fit_continuum(...)


/** The linear least-squares solve behind #fit_amp_and_offset_imp (which see for the arguments not
 described here), and PeakFitLM's reweighted (IRLS) solve: fits the amplitudes of peaks of known
 shape, and the polynomial continuum coefficients, to `data - fixed contributions`, weighting each
 channel by `1/uncerts[i]`.

 @param uncerts The uncertainty of each channel, `nbin` entries, all positive.
 @param clip_target Clip `data - fixed contributions` at zero before fitting to it.  The chi2 fit does;
        a Poisson-likelihood fit, which that would bias, does not.
 @param nonneg_amplitudes Do not let a peak's amplitude be negative: the fit is the constrained
        minimum (`lls_solve_nonneg`), where some peaks may be held at zero, and the others (and the
        continuum) are fit without them.  The uncertainties returned are still those of the
        unconstrained fit: for a held peak, how far from zero the data allow its amplitude to be;
        and for the others, not narrowed by holding a neighbour at zero.
 @param extra_fixed Optional (may be null) counts per channel that are part of the model as-is, e.g.,
        an external continuum; `nbin` entries.

 The uncertainties returned for a `ceres::Jet` `ScalarType` are zero, and the chi2 returned has no
 derivatives: nothing reads them, and they cost as much as the solve.  And `ref_energy` is taken as a
 constant, i.e., a `ceres::Jet` given for it must not carry derivatives (it is where the polynomial is
 expanded about, not a fit parameter).
 */
template<typename PeakType, typename ScalarType>
ScalarType fit_amp_and_offset_core( const float * const x,
                          const float * const data,
                          const double * const uncerts,
                          const bool clip_target,
                          const bool nonneg_amplitudes,
                          const double * const extra_fixed,
                          const size_t nbin,
                          const PeakContinuum::OffsetType cont_type,
                          const std::type_identity_t<ScalarType> * const step_coeffs,
                          const ScalarType ref_energy,
                          const std::vector<ScalarType> &means,
                          const std::vector<ScalarType> &sigmas,
                          const std::vector<PeakType> &fixedAmpPeaks,
                          const PeakDef::SkewType skew_type,
                          const ScalarType * const skew_parameters,
                          std::vector<ScalarType> &amplitudes,
                          std::vector<ScalarType> &continuum_coeffs,
                          std::vector<ScalarType> &amplitudes_uncerts,
                          std::vector<ScalarType> &continuum_coeffs_uncerts,
                          ScalarType * const peak_counts,
                          const std::vector<std::pair<PeakDef::SkewType,std::vector<ScalarType>>> * const per_peak_skews )
{
  using namespace std;

  const Eigen::Index num_poly_terms = static_cast<Eigen::Index>( PeakContinuum::num_linear_fit_pars( cont_type ) );
  const bool cdf_step = PeakContinuum::is_peak_cdf_step_continuum( cont_type );
  // A step defined by the cumulative data through the ROI (FlatStep, LinearStep, BiLinearStep)
  const bool data_step = PeakContinuum::is_step_continuum( cont_type ) && !cdf_step;
  // Number of peak-CDF step coefficients; these are bilinear with the peak amplitudes, so they are
  //  passed in as known values by the non-linear solver rather than being solved here.
  const size_t num_step_terms = PeakContinuum::num_cdf_step_pars( cont_type );

  if( sigmas.size() != means.size() )
    throw runtime_error( "fit_amp_and_offset_imp: invalid input" );

  if( per_peak_skews && (per_peak_skews->size() != means.size()) )
    throw runtime_error( "fit_amp_and_offset_imp: per-peak skews do not match the peaks" );

  assert( (skew_type == PeakDef::SkewType::NoSkew) || skew_parameters );
  if( !skew_parameters && (skew_type != PeakDef::SkewType::NoSkew) )
    throw std::logic_error( "fit_amp_and_offset_imp: skew pars not provided" );

  // A null `step_coeffs` means all step coefficients are zero; several callers deliberately fit a
  //  CDF step continuum's polynomial with no step (e.g. a null-hypothesis continuum).
  const bool have_step_coeffs = (num_step_terms > 0) && step_coeffs;

  const size_t npeaks = sigmas.size();
  const size_t nfixedpeak = fixedAmpPeaks.size();
  const Eigen::Index nrow = static_cast<Eigen::Index>( nbin );
  const Eigen::Index nfit_terms = num_poly_terms + static_cast<Eigen::Index>( npeaks );

  // The energy the polynomial is relative to is a constant of the ROI, not something being fit, so
  //  the polynomial terms are computed as plain numbers, whatever `ScalarType` is.
  const double ref_energy_val = scalar_value( ref_energy );
#ifndef NDEBUG
  if constexpr ( !std::is_same_v<ScalarType,double> )
    assert( (ref_energy.v.array() == 0.0).all() );
#endif

  // The data-step continua step by the fraction of the ROI's data (above its lowest channel) below
  //  each channel's centre.  This logic mirrors that of PeakContinuum::offset_integral(...): if you
  //  change it in one place, change it in the other.
  double roi_data_sum = 0.0;
#if( PEAK_CONTINUUM_DATA_STEP_SUBTRACT )
  double min_data_val = static_cast<double>( data[0] );
  for( size_t row = 0; row < nbin; ++row )
  {
    roi_data_sum += (std::max)( static_cast<double>( data[row] ), 0.0 );
    min_data_val = (std::min)( min_data_val, static_cast<double>( data[row] ) );
  }
  if( data_step )
  {
    min_data_val = (std::max)( min_data_val, 0.0 );
    roi_data_sum -= min_data_val * static_cast<double>( nbin );
  }else
  {
    min_data_val = 0.0;
  }
#else
  const double min_data_val = 0.0;
  for( size_t row = 0; row < nbin; ++row )
    roi_data_sum += (std::max)( static_cast<double>(data[row]), 0.0 );
#endif

  // Step coefficient at a channel's centre: s0 + s1*E' + ... , E' relative to `ref_energy`.
  //  Averaging the relative edges (rather than the absolute ones) matters: `x` is float and the
  //  absolute energies are ~1e3, so summing there loses several digits of E'.
  const auto step_coeff_for_channel = [&]( const size_t channel ) -> ScalarType {
    if( !have_step_coeffs )
      return ScalarType( 0.0 );

    const double center_rel = 0.5 * ((static_cast<double>(x[channel]) - ref_energy_val)
                                     + (static_cast<double>(x[channel+1]) - ref_energy_val));
    ScalarType step_coeff = step_coeffs[0];
    double energy_pow = center_rel;
    for( size_t k = 1; k < num_step_terms; ++k )
    {
      step_coeff += step_coeffs[k] * energy_pow;
      energy_pow *= center_rel;
    }

    return step_coeff;
  };//step_coeff_for_channel

  // The peak-CDF step a peak of unit area contributes to each channel, given the peak's counts in
  //  each channel: `(SUM_k s_k*E'^k) * CDFbar(center) * dx`.  Cumulative-summing the unit-area
  //  channel integrals gives the ROI-anchored CDF; it starts at the ROI's first channel edge and
  //  saturates at its last, matching the evaluator's `clamp(CDF, F0, F1) - F0` - see
  //  `PeakContinuum::cdf_step_anchor_energies(...)`.
  vector<ScalarType> cdf_at_centers( cdf_step ? nbin : size_t(0) );
  const auto unit_step_counts = [&]( const ScalarType * const unit_counts, ScalarType * const step_counts ){
    unit_pdf_to_cdf( unit_counts, cdf_at_centers.data(), nbin );
    for( size_t channel = 0; channel < nbin; ++channel )
    {
      const double dx = static_cast<double>( x[channel+1] ) - static_cast<double>( x[channel] );
      step_counts[channel] = step_coeff_for_channel(channel) * cdf_at_centers[channel] * dx;
    }
  };//unit_step_counts

  // The fixed-amplitude peaks' own counts, and - for the CDF step types - the step they contribute:
  //  `PeakContinuum::offset_integral(...)` and `fit_continuum(...)` both sum over every peak in the
  //  ROI, so leaving them out here would make the fitted continuum disagree with the drawn one on
  //  any ROI holding a peak amplitude fixed.  Their amplitudes are known, so these are constants per
  //  channel, rather than design-matrix columns.
  vector<ScalarType> fixed_peak_contrib( nfixedpeak ? nbin : size_t(0), ScalarType(0.0) );
  vector<ScalarType> fixed_step_contrib( (nfixedpeak && cdf_step) ? nbin : size_t(0), ScalarType(0.0) );

  for( size_t peak_index = 0; peak_index < nfixedpeak; ++peak_index )
    fixedAmpPeaks[peak_index].gauss_integral( x, fixed_peak_contrib.data(), nbin );

  if( !fixed_step_contrib.empty() )
  {
    vector<ScalarType> unit_counts( nbin ), step_counts( nbin );

    for( size_t peak_index = 0; peak_index < nfixedpeak; ++peak_index )
    {
      const PeakType &peak = fixedAmpPeaks[peak_index];
      const PeakDef::SkewType skew = peak.skewType();

      const ScalarType *fixed_skew_pars = nullptr;
      if( skew != PeakDef::SkewType::NoSkew )
      {
        if constexpr ( std::is_same_v<PeakType, PeakDef> )
          fixed_skew_pars = peak.coefficients() + PeakDef::CoefficientType::SkewPar0;
        else
          fixed_skew_pars = peak.skew_parameters();
      }

      std::fill( begin(unit_counts), end(unit_counts), ScalarType(0.0) );
      PeakDists::photopeak_function_integral( peak.mean(), peak.sigma(), ScalarType(1.0),
                                              skew, fixed_skew_pars, nbin, x, unit_counts.data() );
      unit_step_counts( unit_counts.data(), step_counts.data() );

      for( size_t channel = 0; channel < nbin; ++channel )
        fixed_step_contrib[channel] += peak.amplitude() * step_counts[channel];
    }//for( size_t peak_index = 0; peak_index < nfixedpeak; ++peak_index )
  }//if( !fixed_step_contrib.empty() )


  // The design matrix, `[polynomial terms..., peaks...]`, and the quantity being fit; each row
  //  divided by its channel's uncertainty.
  Eigen::MatrixX<ScalarType> A( nrow, nfit_terms );
  Eigen::VectorX<ScalarType> y( nrow );

  // The counts each polynomial term contributes to each channel, per unit of its coefficient
  Eigen::MatrixXd poly_counts( nrow, num_poly_terms );

  double step_cumulative_data = 0.0;

  for( size_t row = 0; row < nbin; ++row )
  {
    const double x0 = x[row];
    const double x1 = x[row+1];
    const double x0_rel = x0 - ref_energy_val;
    const double x1_rel = x1 - ref_energy_val;
    const double uncert = uncerts[row];
    assert( uncert > 0.0 );

    ScalarType target = ScalarType( static_cast<double>( data[row] ) );
    if( nfixedpeak )
      target -= fixed_peak_contrib[row];
    if( !fixed_step_contrib.empty() )
      target -= fixed_step_contrib[row];
    if( extra_fixed )
      target -= extra_fixed[row];
    if( clip_target && (target < 0.0) )
      target = ScalarType( 0.0 );

    y(static_cast<Eigen::Index>(row)) = target / uncert;

    double frac_data = 0.0;
    if( data_step )
    {
      step_cumulative_data += (data[row] - min_data_val);
      frac_data = (roi_data_sum > 0.0)
                  ? ((step_cumulative_data - 0.5*(data[row] - min_data_val)) / roi_data_sum) : 0.5;
    }

    // The integral over the channel of `E'^col` is `(x1_rel^(col+1) - x0_rel^(col+1))/(col+1)`; the
    //  powers are kept as running products (`pow(...)` here was a large part of the whole solve).
    double x0_pow = x0_rel, x1_pow = x1_rel;

    for( Eigen::Index col = 0; col < num_poly_terms; ++col )
    {
      double contribution;

      if( data_step && ((num_poly_terms == 2) || (num_poly_terms == 3)) && (col == (num_poly_terms - 1)) )
      {
        // FlatStep and LinearStep: their last term is the step
        contribution = frac_data * (x1 - x0);
      }else if( data_step && (num_poly_terms == 4) )
      {
        // BiLinearStep: a line below the step, and another above it
        switch( col )
        {
          case 0: contribution = (1.0 - frac_data) * (x1_rel - x0_rel);                     break;
          case 1: contribution = 0.5 * (1.0 - frac_data) * (x1_rel*x1_rel - x0_rel*x0_rel); break;
          case 2: contribution = frac_data * (x1_rel - x0_rel);                             break;
          case 3: contribution = 0.5 * frac_data * (x1_rel*x1_rel - x0_rel*x0_rel);         break;
          default: assert( 0 ); contribution = 0.0;                                         break;
        }//switch( col )
      }else
      {
        contribution = (x1_pow - x0_pow) / static_cast<double>( col + 1 );
      }

      poly_counts(static_cast<Eigen::Index>(row),col) = contribution;
      A(static_cast<Eigen::Index>(row),col) = ScalarType( contribution / uncert );

      x0_pow *= x0_rel;
      x1_pow *= x1_rel;
    }//for( Eigen::Index col = 0; col < num_poly_terms; ++col )
  }//for( size_t row = 0; row < nbin; ++row )

  //  TODO: multithread if we have more than X peaks, etc.
  //  (20250127: `SpecUtilsAsync::ThreadPool::join()` caused unreasonable delays on macOS when the pool
  //   was created inside another pool's worker, so this was left single threaded - which was ~20 times
  //   faster for an example problem.)
  //
  // The counts, per unit area, of each peak being fit, in each channel (a peak per column): the
  //  peak itself, and - for the CDF step types - its step.  The step is bilinear with the amplitude,
  //  so it rides inside the peak's design-matrix column, and the LLS solves both at once; it is kept
  //  apart so the fitted continuum can be clamped at zero the same way
  //  `PeakContinuum::offset_integral(...)` clamps it (the two must agree channel-by-channel).
  Eigen::MatrixX<ScalarType> unit_peak_counts = Eigen::MatrixX<ScalarType>::Constant( nrow,
                                                    static_cast<Eigen::Index>(npeaks), ScalarType(0.0) );
  Eigen::MatrixX<ScalarType> unit_peak_steps;
  if( cdf_step )
    unit_peak_steps.resize( nrow, static_cast<Eigen::Index>(npeaks) );

  for( size_t i = 0; i < npeaks; ++i )
  {
    const Eigen::Index peak_col = static_cast<Eigen::Index>( i );
    ScalarType * const peak_areas = unit_peak_counts.col(peak_col).data();
    const PeakDef::SkewType this_skew = per_peak_skews ? (*per_peak_skews)[i].first : skew_type;
    const ScalarType *this_skew_pars = !per_peak_skews ? skew_parameters
                           : ((*per_peak_skews)[i].second.empty() ? nullptr : (*per_peak_skews)[i].second.data());
    assert( (this_skew == PeakDef::SkewType::NoSkew)
            || (this_skew_pars && (!per_peak_skews
                                   || ((*per_peak_skews)[i].second.size() == PeakDef::num_skew_parameters(this_skew)))) );
    PeakDists::photopeak_function_integral( means[i], sigmas[i], ScalarType(1.0),
                                             this_skew, this_skew_pars,
                                             nbin, x, peak_areas );

    if( cdf_step )
    {
      ScalarType * const peak_steps = unit_peak_steps.col(peak_col).data();
      unit_step_counts( peak_areas, peak_steps );
      for( size_t channel = 0; channel < nbin; ++channel )
        A(static_cast<Eigen::Index>(channel),num_poly_terms + peak_col) = (peak_areas[channel] + peak_steps[channel]) / uncerts[channel];
    }else
    {
      for( size_t channel = 0; channel < nbin; ++channel )
        A(static_cast<Eigen::Index>(channel),num_poly_terms + peak_col) = peak_areas[channel] / uncerts[channel];
    }
  }//for( size_t i = 0; i < npeaks; ++i )


  // The SVD does the best job of the methods Eigen offers.  A comparison over a large number of HPGe
  //  spectra, searching for peaks and using `PeakFitLM::fit_peaks_LM(...)` to fit candidates, when
  //  the solve was still done in `ceres::Jet` arithmetic (and was ~50% of the time to fit a peak):
  // ----------------------------------------------------------------------------------------------------------------
  //  Method                            CPU Time        Score (lower is better - derived from success rate of fitting truth-known peaks, not accounting for area accuracy)
  //  BDCSVD                            40487 s         9.09444
  //  ColPivHouseholderQR               27316 s         9.1103
  //  PartialPivLU                      25234 s         9.10558
  //  LLT                               24900 s         9.10558
  //  CompleteOrthogonalDecomposition   27552 s         9.1103
  //  Minuit2-based methods               975 s         11.3892
  // -----------------------------------------------------------------------------------------------------------------
  //  (the required function_tolerance was set to 1E-9 I think, or maybe 1E-11)
  //  The coefficients are [c_0, c_1, ..., PeakAmp0, ....]
  //  (and the polynomial terms' columns come first, which are the ones that have no derivatives)
  const Eigen::VectorX<ScalarType> coeffs = nonneg_amplitudes
                             ? lls_solve_nonneg( A, y, static_cast<Eigen::Index>(npeaks), num_poly_terms )
                             : lls_solve( A, y, num_poly_terms );

  check_jet_array_for_NaN( coeffs.data(), coeffs.size() );

  assert( coeffs.size() == nfit_terms );

  continuum_coeffs.assign( coeffs.data(), coeffs.data() + num_poly_terms );
  amplitudes.assign( coeffs.data() + num_poly_terms, coeffs.data() + nfit_terms );

  // The (statistical) uncertainties, from the diagonal of the covariance matrix of the fit
  //  parameters.  A `ceres::Jet` gets zeros: it is evaluated for its residuals only.
  continuum_coeffs_uncerts.assign( static_cast<size_t>(num_poly_terms), ScalarType(0.0) );
  amplitudes_uncerts.assign( npeaks, ScalarType(0.0) );
  if constexpr ( std::is_same_v<ScalarType,double> )
  {
    const Eigen::MatrixXd covariance_matrix = (A.transpose() * A).inverse();
    const Eigen::VectorXd uncertainties = covariance_matrix.diagonal().array().sqrt();
    std::copy( uncertainties.data(), uncertainties.data() + num_poly_terms, begin(continuum_coeffs_uncerts) );
    std::copy( uncertainties.data() + num_poly_terms, uncertainties.data() + nfit_terms, begin(amplitudes_uncerts) );
  }

  double chi2 = 0.0;
  for( size_t bin = 0; bin < nbin; ++bin )
  {
    const Eigen::Index row = static_cast<Eigen::Index>( bin );

    // The continuum is the polynomial plus, for the CDF step types, the step term that rides
    //  inside the peak columns.  Both belong to the continuum, so both must be inside the
    //  non-negativity clamp - `PeakContinuum::offset_integral(...)` clamps `poly + step`, and the
    //  model fitted here has to be the one InterSpec draws and integrates.
    //  NOTE: smoothing this hard clamp was tried (2026-07) and REVERTED - see the note in
    //  `fit_continuum(...)`.  Keep it hard; just apply it to the right quantity.
    ScalarType continuum_bin( 0.0 );
    for( Eigen::Index col = 0; col < num_poly_terms; ++col )
      continuum_bin += coeffs(col) * poly_counts(row,col);

    if( cdf_step )
    {
      for( size_t i = 0; i < npeaks; ++i )
        continuum_bin += coeffs(num_poly_terms + static_cast<Eigen::Index>(i)) * unit_peak_steps(row,static_cast<Eigen::Index>(i));

      if( !fixed_step_contrib.empty() )
        continuum_bin += fixed_step_contrib[bin];
    }

    if( continuum_bin < 0.0 )
      continuum_bin = ScalarType(0.0);

    ScalarType y_pred = continuum_bin;

    for( size_t i = 0; i < npeaks; ++i )
      y_pred += coeffs(num_poly_terms + static_cast<Eigen::Index>(i)) * unit_peak_counts(row,static_cast<Eigen::Index>(i));

    if( nfixedpeak )
      y_pred += fixed_peak_contrib[bin];

    if( extra_fixed )
      y_pred += extra_fixed[bin];

    if( peak_counts )
      peak_counts[bin] += y_pred;

    const double pull = (scalar_value(y_pred) - static_cast<double>(data[bin])) / uncerts[bin];
    chi2 += pull*pull;
  }//for( size_t bin = 0; bin < nbin; ++bin )

  return ScalarType( chi2 );
}//ScalarType fit_amp_and_offset_core(...)


/** Fits the continuum and amplitude of peaks with specified means and sigmas, over the data range specified.
 Uses a matrix based linear regression fitter to perform the least linear squares

 @param energies The lower-channel energies of ROI.  ROI defined by energies[0] to energies[nbin]. Must be of at least length nbin+1.
 @param data The channel counts of the ROI.  Must be of at least length nbin.
 @param variances Optional variances (uncertainties squared) of the data.  If specified - you must make sure each value is positive and non-zero.
        If not specified, will use the square root of the data value, or 1.0, whichever is larger.
 @param nbin The number of channels in the ROI.
 @param cont_type The continuum type; determines polynomial vs step vs CDF step behavior.
 @param step_coeffs For the CDF step types, the `PeakContinuum::num_cdf_step_pars(cont_type)` step
        coefficients, in the order they appear in the continuum's parameters (constant term first,
        then the energy slope for BiLinearStepCDF).  These are bilinear with the peak amplitudes, so
        they cannot be solved here and are taken as known inputs from the non-linear solver.
        May be null, which means "all step coefficients are zero"; ignored for non-CDF types.
 @param ref_energy The energy the continuum polynomial is relative to.
 @param means The peak means, in keV
 @param sigmas The peak sigmas, in keV
 @param fixedAmpPeaks The fixed amplitude peaks in the ROI, that we are not fitting for
 @param skew_type The skew type to use for peaks that are being fit
 @param skew_parameters The parameters that specify the skew; must have `PeakDef::num_skew_parameters(SkewType)` number
        of entries; if no skew is used, may be `nullptr`.
 @param[out] amplitudes The fit peak amplitudes
 @param[out] continuum_coeffs The fit continuum coefficients
 @param[out] amplitudes_uncerts The (statistical) uncertainties for the amplitudes
 @param[out] continuum_coeffs_uncerts The (statistical) uncertainties for the continuum coefficients
 @param[out] peak_counts Optional array (at least of length `nbin`) to place the summed counts of the peaks plus continuum;
             the sums of each channel are added to each array element (i.e., the elements arent set equal to sum, so you should
             zero thier values, if you want that)
 @param per_peak_skews Optional per-peak skew type and parameters (one entry per mean), overriding `skew_type` and
        `skew_parameters`; for ROIs whose peaks do not all share a shape (e.g., Voigt x-rays among Gaussian gammas).
 @param nonneg_amplitudes Do not let a peak's amplitude be negative; see #fit_amp_and_offset_core.

 @returns The chi2 of the ROI

 Skew uncertainties are also not taken into account in determining amplitude or continuum uncertainties.

 The data remaining after the fixed-amplitude peaks are subtracted is clipped at zero before it is fit.

 Throws exception upon ill-posed input.
 */
template<typename PeakType, typename ScalarType>
ScalarType fit_amp_and_offset_imp( const float *x,
                                  const float *data,
                                  const float *variances,
                                  const size_t nbin,
                          const PeakContinuum::OffsetType cont_type,
                          const std::type_identity_t<ScalarType> * const step_coeffs,
                          const ScalarType ref_energy,
                          const std::vector<ScalarType> &means,
                          const std::vector<ScalarType> &sigmas,
                          const std::vector<PeakType> &fixedAmpPeaks,
                          const PeakDef::SkewType skew_type,
                          const ScalarType *skew_parameters,
                          std::vector<ScalarType> &amplitudes,
                          std::vector<ScalarType> &continuum_coeffs,
                          std::vector<ScalarType> &amplitudes_uncerts,
                          std::vector<ScalarType> &continuum_coeffs_uncerts,
                          ScalarType * const peak_counts,
                          const std::type_identity_t<std::vector<std::pair<PeakDef::SkewType,std::vector<ScalarType>>>> *per_peak_skews = nullptr,
                          const bool nonneg_amplitudes = false )
{
  // If we are background subtracting a spectrum, we can end up with bins with really
  //  small values, like 0.0007, which, even one of would mess the whole fit up if
  //  we take its uncertainty to be its square-root, so in this case we will, fairly arbitrarily
  //  we want to use an uncert of 1.
  //  However, there are also highly scaled spectra, whose all values are really small, so
  //  in this case we want to do something more reasonable.
  // TODO: evaluate these choices of thresholds and tradeoffs, more better
  std::vector<double> uncerts( nbin );
  for( size_t row = 0; row < nbin; ++row )
  {
    assert( !variances || (variances[row] > 0.0f) );
    const double dataval = data[row];
    uncerts[row] = variances ? static_cast<double>( std::sqrt( variances[row] ) )
                             : ((dataval > PEAK_FIT_MIN_CHANNEL_UNCERT) ? std::sqrt( dataval ) : 1.0);
  }

  const bool clip_target = true;
  const double * const extra_fixed = nullptr;

  return fit_amp_and_offset_core( x, data, uncerts.data(), clip_target, nonneg_amplitudes, extra_fixed,
                                  nbin, cont_type,
                                  step_coeffs, ref_energy, means, sigmas, fixedAmpPeaks, skew_type,
                                  skew_parameters, amplitudes, continuum_coeffs, amplitudes_uncerts,
                                  continuum_coeffs_uncerts, peak_counts, per_peak_skews );
}//ScalarType fit_amp_and_offset_imp(...)


} //namespace PeakFit


#endif //PeakFit_imp_h
