#ifndef PeakFitLMObjective_imp_hpp
#define PeakFitLMObjective_imp_hpp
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

/** The linear-parameter (amplitude + continuum) solve, and the Poisson deviance residual, for
 PeakFitLM's Poisson-likelihood fits (see `SPARSE_DATA_LIKELIHOOD_USE_CERES` in src/PeakFitLM.cpp).
 Included only by src/PeakFitLM.cpp (and its unit tests), after "InterSpec/PeakFit_imp.hpp".

 `PeakFit::fit_amp_and_offset_imp(...)` is the solve for the default modified-Neyman chi2; the IRLS
 solve here is the same linear solve (`PeakFit::fit_amp_and_offset_core(...)`), but
   - takes arbitrary per-channel variances, and
   - does not clip `data - fixed contributions` at zero, which would bias a Poisson fit.
 */

#include <cmath>
#include <vector>
#include <cassert>
#include <stdexcept>
#include <type_traits>

#include "Eigen/Dense"

#include "InterSpec/PeakDef.h"
#include "InterSpec/PeakDists.h"
#include "InterSpec/PeakDists_imp.hpp"


namespace PeakFitLMObjective
{

/** Weighted linear least squares of `data ~ A*coeffs + fixed + extra_fixed`, with weights
 `1/variances`, no clipping of the data; coefficient uncertainties (for `double`; a `ceres::Jet` gets
 zeros) from `(A^T W A)^-1`.

 `data` (which also defines any data-step continuum), `variances` and (optional) `extra_fixed` have
 `nbin` entries; all variances must be positive.  The model counts are added to `peak_counts`; the
 continuum (polynomial plus any CDF step) is clamped at zero per channel, exactly as
 `fit_amp_and_offset_imp(...)` and `PeakContinuum::offset_integral(...)` do, and `extra_fixed` is
 added as is.  Arguments otherwise as `PeakFit::fit_amp_and_offset_imp(...)`.
 Throws on invalid input.
 */
template<typename PeakType, typename ScalarType>
void fit_amp_and_offset_weighted( const float *x,
                                  const float *data,
                                  const double *variances,
                                  const double *extra_fixed,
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
                                  const bool nonneg_amplitudes = false,
                                  const std::type_identity_t<std::vector<std::pair<PeakDef::SkewType,std::vector<ScalarType>>>>
                                                                                  *per_peak_skews = nullptr )
{
  std::vector<double> uncerts( nbin );
  for( size_t bin = 0; bin < nbin; ++bin )
  {
    assert( variances[bin] > 0.0 );
    uncerts[bin] = std::sqrt( variances[bin] );
  }

  const bool clip_target = false;

  PeakFit::fit_amp_and_offset_core( x, data, uncerts.data(), clip_target, nonneg_amplitudes, extra_fixed,
                                    nbin, cont_type,
                                    step_coeffs, ref_energy, means, sigmas, fixedAmpPeaks, skew_type,
                                    skew_parameters, amplitudes, continuum_coeffs, amplitudes_uncerts,
                                    continuum_coeffs_uncerts, peak_counts, per_peak_skews );
}//fit_amp_and_offset_weighted(...)


/** Poisson deviance of one channel; `expected` must be positive. */
inline double poisson_deviance_term( const double observed, const double expected )
{
  if( observed <= 0.0 )
    return 2.0*expected;
  return 2.0*( expected - observed + observed*std::log(observed/expected) );
}


/** Signed square root of the Poisson deviance of one channel: `r*r` is the deviance, and `r` has
 the sign of `observed - expected`, so a least-squares minimizer of `r` minimizes the deviance.

 Written as `r = (n - m)/sqrt(n) * psi(m/n)`, `psi(t) = sqrt(2*(t - 1 - ln t))/|t - 1|`, using the
 series of `psi` near `t == 1`, so the derivative stays finite where the data and model agree (a
 plain `sqrt(deviance)` has an infinite derivative there).  `psi == 1` would be the Neyman residual.
 Expected counts below `floor` (> 0) are replaced by the smooth, positive continuation
 `floor^2/(2*floor - m)` (equal value and slope at `floor`, and never underflowing to zero), so the
 residual stays finite, and C1, for a model that touches or crosses zero.
 */
template<typename T>
T poisson_deviance_residual( const double observed, const T &expected, const double floor )
{
  using std::log;
  using std::sqrt;

  const T m = (expected >= floor) ? expected : T( (floor*floor) / (2.0*floor - expected) );

  if( observed <= 0.0 )
    return -sqrt( 2.0*m );

  const double n = observed;
  const T u = m/n - 1.0;
  if( (u < 1.0E-3) && (u > -1.0E-3) )
  {
    const T psi = 1.0 + u*(-1.0/3.0 + u*(7.0/36.0 - u*0.13518518518518519));
    return -sqrt( n ) * u * psi;
  }

  const T d = 2.0*n*( u - log( m/n ) );   // = deviance; positive away from u == 0
  return (u < 0.0) ? sqrt( d ) : -sqrt( d );
}//poisson_deviance_residual(...)


}//namespace PeakFitLMObjective

#endif //PeakFitLMObjective_imp_hpp
