#ifndef GammaInteractionCalc_imp_hpp
#define GammaInteractionCalc_imp_hpp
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

/** Templated (double or ceres::Jet<>) implementations of the volumetric-source
 ray-tracing and integration used by the activity/shielding fit.

 These are transcriptions of the double-valued functions in
 GammaInteractionCalc.cpp (exit_point_of_sphere_z, cylinder_line_intersection,
 rectangle_exit_location/intersections, and the volumetric eval_*), made
 generic on the scalar type so that, with T = ceres::Jet<>, the derivatives of
 the volumetric integrals with respect to fit parameters (shell dimensions,
 generic-shield AN/AD, source activity) come out of the integration
 automatically.

 Integration here is a
 self-contained h-adaptive tensor-product Gauss-Legendre scheme over the unit
 cube (#adaptive_unit_cube_integrate), with subdivision driven by the scalar
 part of T.

 Conventions match the double path: the source/shielding assembly is centered
 at the origin; shells are stored as cumulative outer dimensions; generic
 (AN/AD) shells have zero physical extent and their `trans_len_coef` is the
 total (dimensionless) attenuation; integration coordinates `xx[]` are on
 [0,1]^ndim with the Jacobian included in the integrand value.

 To use with ceres::Jet, include ceres.h (or ceres/jet.h) before this header.
 */

#include <map>
#include <array>
#include <cmath>
#include <mutex>
#include <tuple>
#include <cfloat>
#include <limits>
#include <memory>
#include <string>
#include <vector>
#include <cassert>
#include <utility>
#include <algorithm>
#include <stdexcept>
#include <functional>
#include <type_traits>

#include "SpecUtils/SpecUtilsAsync.h"

#include "InterSpec/PeakDef.h"
#include "InterSpec/MaterialDB.h"
#include "InterSpec/PhysicalUnits.h"
#include "InterSpec/DetectorPeakResponse.h"
#include "InterSpec/GammaInteractionCalc.h"
#include "InterSpec/CeeLoUtils.h"
#include "InterSpec/SumPeakUtils.h"
#include "InterSpec/CascadeSummingCalc.h"
#include "InterSpec/CascadeScatterModel.h"
#include "InterSpec/MassAttenuationTool_imp.hpp"

#include "io/ResponseKernel.h"    // ceelo::make_aperture_quadrature for the per-element aperture
#include "io/DetectorResponse.h"  // ceelo::DetectorResponse::eps_fep for the near-field/off-axis volumetric response

namespace ceres
{
  /* dummy namespace for when using this file for only doubles, and ceres.h hasnt been included */
}

namespace GammaInteractionCalc
{

/** How close (within rounding) a ray-trace source is taken to be ON a surface, or AT its target; see
 #cylinder_line_intersection_imp and #rectangle_exit_location_imp. */
const double sm_ray_contact_tol = 1.0E-9 * PhysicalUnits::mm;

/** Detector-side line set for the volumetric line integration - see
 VolumetricLineIntegration_imp.hpp (included at the end of this header). */
struct VolumetricLineCache;

/** The scalar part of a double or ceres::Jet<> value. */
template<typename T>
inline double scalar_of( const T &val )
{
  if constexpr ( std::is_same_v<T,double> )
    return val;
  else
    return val.a;
}


/** x = tau*n, the resolving time times the true pulse rate, from `tau_r` = tau*R (R the recorded
 rate) - see SumPeakUtils::pileup_tau_true_rate.  For a ceres::Jet the value is that solution, and
 the derivative the exact implicit one, dx/dy = exp(x)/(1-x) (a first-order expansion about it).
 */
template<typename T>
inline T pileup_tau_true_rate( const T &tau_r )
{
  const double y = scalar_of( tau_r );
  const double x = SumPeakUtils::pileup_tau_true_rate( y );
  return x + (tau_r - y) * (std::exp( x ) / (1.0 - x));
}


/** SumPeakUtils::pileup_sum_in_factor, exp(2x) (1 - exp(-x)) / x, for a double or ceres::Jet. */
template<typename T>
inline T pileup_sum_in_factor( const T &tau_n )
{
  if( scalar_of( tau_n ) < 1.0E-4 )
    return 1.0 + 1.5*tau_n;
  return exp( 2.0*tau_n ) * (1.0 - exp( -tau_n )) / tau_n;
}


/** True when `val` carries a non-zero derivative lane - i.e. it moves with one of the parameters
 THIS evaluation is differentiating with respect to.  Always false for `T = double`.

 Note the exact-zero comparison: `Eigen::isZero()`s default argument is a precision tolerance, and
 a tolerance here would be a correctness bug, not a convenience - a lane that is merely small still
 carries a derivative that a caller must not discard.
 */
template<typename T>
inline bool has_active_lanes( const T &val )
{
  if constexpr ( std::is_same_v<T,double> )
    return false;
  else
    return !val.v.isZero( 0.0 );
}


/** True when `val` is finite in its scalar value AND (for a ceres::Jet) in every derivative lane -
 a lane that has gone NaN/Inf poisons the whole Jacobian column, so both must be checked. */
template<typename T>
inline bool all_finite_lanes( const T &val )
{
  if( !std::isfinite( scalar_of(val) ) )
    return false;
  if constexpr ( !std::is_same_v<T,double> )
    return val.v.allFinite();
  return true;
}


#if( DEBUG_RAYTRACE_CALCS )
/** Shared lock so concurrently-traced rays dont interleave their stdout.

 A function-local static in an inline function, so there is exactly one instance across all
 translation units.  (This was a file-static in GammaInteractionCalc.cpp before the ray-trace
 tracing moved into the templates below, so that it covers the Ceres/Jet path too.)
 */
inline std::mutex &raytrace_debug_mutex()
{
  static std::mutex s_mutex;
  return s_mutex;
}
#endif //DEBUG_RAYTRACE_CALCS


/** Volumetric trace-source normalization variant (TotalActivity / in-situ
 ExponentialDistribution).  This is a core fit-path calculation, so the two
 formulations are gated behind one compile-time switch, to let us A/B variant 2
 against the original (variant 0) using the golden regression tests
 (test_ShieldingGeomGolden) and the zero-thickness limit tests
 (test_ShieldingDimLimit).

   0  Original.  actPerVol = act/vol (and act/m^2/norm for the exponential).  Exact
      and well-conditioned for healthy shell dimensions, but as a source-shell
      dimension -> 0 the volume (and exponential norm) -> 0: act/vol blows up to
      Inf/NaN (the exponential norm divide is unguarded), or, where guarded, drops
      to a constant 0 that zeroes the Jacobian (Ceres can stall on a pinned dim).
      Kept as the "obviously correct in the healthy regime" reference oracle for
      validating variant 2 during the Minuit2 -> Ceres migration.
   2  Per-geometry reformulation (the default).  Carry the numerator (act) and fold
      1/vol (and the exponential 1/norm) into a per-sample-point integrand weight
      with the vanishing dimension cancelled symbolically (see eval_*), so both
      value AND derivative stay continuous through zero thickness.  Strictly at
      least as numerically stable as variant 0 everywhere, and strictly better as
      any source dimension shrinks (and in the Jet derivative lane for thin
      multi-shell annuli).

 (A former variant 1 floored vol/norm to a small positive value; it was removed once
 variant 2 was validated, since its clamp zeroed the Jacobian below the floor and was
 therefore strictly inferior to variant 2.)

 Override at build time with -DVOL_CALC_VARIANT=n to compare. */
#ifndef VOL_CALC_VARIANT
#define VOL_CALC_VARIANT 2
#endif

/** (1 - e^{-x})/x, finite and C-infinity through x = 0 (value -> 1, slope -> -1/2);
 used by variant 2 to write the exponential-distribution normalization without a
 0/0 as the shell dimension -> 0.  The direct (1 - e^{-x})/x form is used for
 moderate x; a Taylor series covers the neighborhood of 0 (where 1 - e^{-x} would
 cancel).  ceres::Jet has no expm1, so we cannot use that here. */
template<typename T>
inline T one_minus_exp_neg_over_x( const T &x )
{
  using std::exp;   // ADL picks ceres::exp for Jet, std::exp for double
  if( std::abs( scalar_of(x) ) > 1.0e-3 )
    return ( T(1.0) - exp(-x) ) / x;
  return T(1.0) + x*( T(-1.0/2.0) + x*( T(1.0/6.0) + x*( T(-1.0/24.0) + x*T(1.0/120.0) ) ) );
}

/** (u^2 - 2u + 2 - 2 e^{-u})/u^3, finite and C-infinity through u = 0 (value -> 1/3);
 the smooth, non-vanishing factor of the spherical in-situ exponential depth-integral
 norm = 4*pi*R^3*h_sph(R/L) used by variant 2, so the R^3 cancels the integrand's
 r^2*dr Jacobian.  Direct form for |u| > 1e-2 (where the u^3 cancellation is still
 safe), a Taylor series in the neighborhood of 0. */
template<typename T>
inline T sphere_exp_norm_factor( const T &u )
{
  using std::exp;
  if( std::abs( scalar_of(u) ) > 1.0e-2 )
    return ( u*u - T(2.0)*u + T(2.0) - T(2.0)*exp(-u) ) / (u*u*u);
  return T(1.0/3.0) + u*( T(-1.0/12.0) + u*( T(1.0/60.0) + u*( T(-1.0/360.0) + u*T(1.0/2520.0) ) ) );
}

/** (u - 1 + e^{-u})/u^2, finite and C-infinity through u = 0 (value -> 1/2); the
 smooth, non-vanishing factor of the side-on-cylinder in-situ exponential depth-integral
 norm = 2*pi*R^2*h_side(R/L) used by variant 2, so the R^2 cancels the integrand's
 r*dr Jacobian.  Direct form for |u| > 1e-2, a Taylor series near 0. */
template<typename T>
inline T cyl_side_exp_norm_factor( const T &u )
{
  using std::exp;
  if( std::abs( scalar_of(u) ) > 1.0e-2 )
    return ( u - T(1.0) + exp(-u) ) / (u*u);
  return T(1.0/2.0) + u*( T(-1.0/6.0) + u*( T(1.0/24.0) + u*( T(-1.0/120.0) + u*T(1.0/720.0) ) ) );
}


/** Distance between two points.  Coincident points give an exact zero with a zero derivative: for a
 ceres::Jet the derivative of sqrt at 0 is 0/0, which makes every Jacobian lane NaN - e.g., the air
 gap when the outermost shielding touches the detector face (a fitted dimension at its distance cap).

 Accepted limitation for that air gap: its true one-sided derivative is nonzero (the gap shrinks as the
 shield grows), so at contact the ~mu_air/cos(angle) air-attenuation term is dropped (measured <= 0.2%
 of the capped parameter's derivative), and within rounding of contact that term is noise of the same
 size.  Values are exact, and a parameter on its bound only uses the gradient's sign.  The `air_arg`
 guard in eval_spherical behaves the same; the line-integration path is exact here (air = a[N-1]).

 Exact fix, if ever needed: in eval_cylinder/eval_rect/eval_spherical take the air gap as
 |detector - element| minus the summed chord lengths along the centre ray - not |exit - element|,
 whose sqrt(0) comes back for a zero-thickness, unshielded source.  Downside: ~40 lines through all
 three ray walks, and results stop being bit-identical to the current ones.
 */
template<typename T>
inline T distance_imp( const T a[3], const T b[3] )
{
  using namespace std;
  using namespace ceres;

  const T dx = a[0] - b[0];
  const T dy = a[1] - b[1];
  const T dz = a[2] - b[2];
  const T dist2 = dx*dx + dy*dy + dz*dz;

  return (scalar_of(dist2) == 0.0) ? T(0.0) : sqrt( dist2 );  //NaN stays NaN
}//distance_imp(...)


#ifndef NDEBUG
/** Distance between two (possibly ceres::Jet) points, evaluated on the scalar parts only.

 For the contract asserts in the ray-tracing routines below, so a development check costs no
 derivative arithmetic.  Debug builds only.
 */
template<typename T>
inline double scalar_distance_( const T a[3], const T b[3] )
{
  const double dx = scalar_of(a[0]) - scalar_of(b[0]);
  const double dy = scalar_of(a[1]) - scalar_of(b[1]);
  const double dz = scalar_of(a[2]) - scalar_of(b[2]);

  return std::sqrt( dx*dx + dy*dy + dz*dz );
}//scalar_distance_(...)
#endif //NDEBUG


/** Templated equivalent of DetectorPeakResponse::fractionalSolidAngle(diam,dist). */
template<typename T>
inline T fractional_solid_angle_imp( const double detector_diameter, const T &dist )
{
  using namespace std;
  using namespace ceres;

  const double r = 0.5 * detector_diameter;
  return 0.5*(1.0 - (dist/sqrt(dist*dist + r*r)));
}//fractional_solid_angle_imp(...)


/** Whether the detector response depends only on the source-to-detector
 distance (as currently), or also on the angle of incidence.

 Symmetry shortcuts that rotate coordinates - notably treating an off-axis
 sphere as an on-axis sphere at the true line-of-sight distance - are only
 valid while this returns true; when angular detector response is added, this
 must return false (or become a DetectorPeakResponse property), and those
 shortcuts will fall back to general 3D integration.
 */
constexpr bool detector_response_is_isotropic()
{
  return true;
}


/** The detector, as seen from the assembly-centered coordinate system the
 ray-tracing works in.

 `position` is templated on T so that a future option where the user-entered
 distance is measured to the assembly *face* (making the detector position
 depend on fit dimensions) works without re-templating.
 */
template<typename T>
struct DetectorGeomT
{
  /** Center of the detector face, in assembly-centered coordinates. */
  T position[3];

  /** Unit vector of the detector face normal, pointing from the detector
   toward the assembly.  Not used by the current (isotropic) response - stored
   so a future angular detector response has its data available.
   */
  double axis[3];

  /** Radius of detector face. */
  double radius;

  /** Distance from detector face to actual detection element. */
  double setback;
};//struct DetectorGeomT


/** The single place that maps the user inputs (distance, and eventually
 off-axis offsets and a distance-to-face option) to a detector location in
 assembly-centered coordinates.

 The detector is along +z, except for CylinderSideOn where it is along +x
 (matching DistributedSrcCalcT::eval_cylinder).
 */
template<typename T>
DetectorGeomT<T> detector_geom_from_config( const GeometryType geometry,
                                            const T &distance,
                                            const double detector_radius,
                                            const double detector_setback,
                                            const double offset_x = 0.0,
                                            const double offset_y = 0.0 )
{
  DetectorGeomT<T> det;
  det.radius = detector_radius;
  det.setback = detector_setback;

  const bool is_side_on = (geometry == GeometryType::CylinderSideOn);

  // The user-set offsets displace the source assembly laterally from the detector
  //  axis; in assembly-centered coordinates that puts the detector at {-dx,-dy,dist}
  //  (for CylinderSideOn, whose detector axis is +x, at {dist,-dx,-dy}).
  if( is_side_on )
  {
    det.position[0] = distance;
    det.position[1] = T( -offset_x );
    det.position[2] = T( -offset_y );
  }else
  {
    det.position[0] = T( -offset_x );
    det.position[1] = T( -offset_y );
    det.position[2] = distance;
  }//if( is_side_on ) / else

  det.axis[0] = is_side_on ? -1.0 : 0.0;
  det.axis[1] = 0.0;
  det.axis[2] = is_side_on ? 0.0 : -1.0;

  return det;
}//detector_geom_from_config(...)





/** The per-ray detector response: the probability a gamma emitted at
 `eval_point` toward the detector is incident on the detector face.

 This is the single change-point for adding an angular dependence to the
 detector efficiency: the angle of incidence is the angle between the
 (eval_point - det.position) ray and det.axis.  Until then, only the
 line-of-sight distance matters (see #detector_response_is_isotropic).
 */
template<typename T>
T detector_response_factor( const DetectorGeomT<T> &det, const T eval_point[3] )
{
  const T dist = distance_imp( eval_point, det.position );
  return fractional_solid_angle_imp( 2.0*det.radius, dist + det.setback );
}//detector_response_factor(...)



// Forward declaration; #exit_point_of_sphere_z_imp (below) validates its inputs and forwards here.
//  The default argument lives here, on the first declaration (a function template may not add a
//  default argument on a later re-declaration), so the definition below omits it.
template<typename T>
T sphere_exit_distance_scaled( const T source_over_rad[3], T exit_point[3],
                               const T &sphere_rad, const T &observation_dist,
                               const bool positiveSolution = true );


/** Templated transcription of #exit_point_of_sphere_z.

 Makes `exit_point` the intersection of the sphere of radius `sphere_rad` (centered at origin) with
 the line from `source_point` toward {0,0,observation_dist}; returns the distance from source to exit
 point.  Validates that the source is inside the sphere (with a rounding tolerance for a source on the
 surface), then forwards to #sphere_exit_distance_scaled with the source pre-divided by the radius (the
 single source-shell path calls sphere_exit_distance_scaled directly with a radius-free q, so that the
 derivative stays right as the radius vanishes).  A radius of exactly zero is handled here.  Safe to pass
 the same array for source and exit point.
 */
template<typename T>
T exit_point_of_sphere_z_imp( const T source_point[3],
                              T exit_point[3],
                              const T &sphere_rad,
                              const T &observation_dist,
                              const bool postiveSolution = true )
{
  using namespace std;
  using namespace ceres;

  const T a = source_point[0];
  const T b = source_point[1];
  const T c = source_point[2];

  // The offending values are carried in the exception message rather than printed to cerr (which is
  //  what the retired double implementation did), so they reach whoever catches this.
  const T r = sqrt( a*a + b*b + c*c );
  if( observation_dist < sphere_rad )
    throw std::runtime_error( "exit_point_of_sphere_z_imp(...): obs_dist < sphere_rad (obs_dist="
                              + std::to_string( scalar_of(observation_dist) ) + ", sphere_rad="
                              + std::to_string( scalar_of(sphere_rad) ) + ")" );

  if( r > sphere_rad )
  {
    if( ((r-sphere_rad)/sphere_rad) < 0.0001 )
    {
      exit_point[0] = source_point[0];
      exit_point[1] = source_point[1];
      exit_point[2] = source_point[2];
      return T(0.0);
    }//if( this is just a rounding error )

    throw std::runtime_error( "exit_point_of_sphere_z_imp(...): r > sphere_rad (r="
                              + std::to_string( scalar_of(r) ) + ", sphere_rad="
                              + std::to_string( scalar_of(sphere_rad) ) + ")" );
  }//if( r > sphere_rad )

  // The source, and all layers out to this one, have no size (a fit can step there), so q below would
  //  be 0/0.  The source is at the center, where the distance is, to first order, S -/+ c.
  if( scalar_of(sphere_rad) == 0.0 )
  {
    exit_point[0] = T(0.0);
    exit_point[1] = T(0.0);
    exit_point[2] = postiveSolution ? sphere_rad : -sphere_rad;
    return postiveSolution ? (sphere_rad - c) : (sphere_rad + c);
  }//if( sphere has no size )

  // Source is inside the sphere and the radius is > 0 here, so forward to the radius-scaled
  //  solver with q = source/S.  q is a local copy, so writing exit_point is safe even when it aliases
  //  source_point.  (The single source-shell path, where S can vanish, calls the scaled solver
  //  directly with a radius-free q, keeping the ceres::Jet derivative finite through S -> 0.)
  const T inv_S = T(1.0) / sphere_rad;
  const T q[3] = { a*inv_S, b*inv_S, c*inv_S };
  return sphere_exit_distance_scaled( q, exit_point, sphere_rad, observation_dist, postiveSolution );
}//exit_point_of_sphere_z_imp(...)


/** Distance from an interior source to the surface of a radius-`sphere_rad` sphere (centered at the
 origin), along the ray toward the rotated detector at (0,0,observation_dist); also writes the exit
 location to `exit_point`.  Mathematically identical to #exit_point_of_sphere_z_imp, but the source is
 supplied **pre-divided by the radius** as `source_over_rad` (= P/sphere_rad, |.| <= 1), which lets the
 radius factor out of the intersection discriminant:

   t_exit = sqrt(disc) - P.u,  disc = (P.u)^2 + S^2 - |P|^2 = S^2 * [ (q.u)^2 + 1 - |q|^2 ]

 so `t_exit = S*( sqrt(G) - q.u )` with `G = (q.u)^2 + 1 - |q|^2 >= 1 - |q|^2 >= 0` for an interior
 source.  The radical is therefore never of a quadratically-vanishing argument, so value AND ceres::Jet
 derivative stay finite and continuous as `sphere_rad -> 0` (where the un-scaled `sqrt(S^2*G)` would
 poison the derivative lane) - and likewise as the source approaches the sphere *surface* (|q| -> 1),
 which is the multi-shell thin-shell failure mode.  Callers must form `q`
 without dividing by the radius where the radius can vanish (e.g. a single source shell has source =
 x_r*S*dir, so q = x_r*dir is radius-free); for multi-shell shells the radius is bounded away from 0,
 so `q = source/radius` is safe.

 `positiveSolution` selects the forward (toward-detector) root, or the backward root behind the
 source (matching #exit_point_of_sphere_z_imp's `postiveSolution=false`); the returned distance is
 non-negative either way.  (Default argument is on the forward declaration above.) */
template<typename T>
T sphere_exit_distance_scaled( const T source_over_rad[3], T exit_point[3],
                               const T &sphere_rad, const T &observation_dist,
                               const bool positiveSolution )
{
  using namespace std;
  using namespace ceres;

  const T &S = sphere_rad;
  const T &R = observation_dist;

  // Source point P = S*q, and the unit direction toward the detector at (0,0,R).
  const T px = S*source_over_rad[0];
  const T py = S*source_over_rad[1];
  const T pz = S*source_over_rad[2];

  T u[3] = { -px, -py, R - pz };
  const T un = sqrt( u[0]*u[0] + u[1]*u[1] + u[2]*u[2] );

  // un is the source->detector distance; it vanishes only when the source point coincides with the
  //  detector at (0,0,R).  That is reached when a shell surface passes through the detector - e.g. the
  //  source-shell radius equals the observation distance, so the source-shell exit lands exactly on
  //  the detector and the next (outer) shell is handed a source already at the detector.  Then u is the
  //  zero vector and u[i]/=un is 0/0 = NaN in the value and every ceres::Jet derivative lane (and,
  //  because the NaN appears before G, the G-guard below cannot catch it: NaN <= 0.0 is false).  The
  //  emission point is at the integration endpoint, so the remaining chord is zero: return 0 with
  //  exit = source, finite in value and (zeroed) in every lane.  Mirrors the G-guard just below.
  if( scalar_of(un) <= 0.0 )
  {
    exit_point[0] = px;
    exit_point[1] = py;
    exit_point[2] = pz;
    return T(0.0);
  }//if( source point coincides with the detector: undefined direction )

  u[0] /= un;  u[1] /= un;  u[2] /= un;

  const T q_dot_u = source_over_rad[0]*u[0] + source_over_rad[1]*u[1] + source_over_rad[2]*u[2];
  const T q2 = source_over_rad[0]*source_over_rad[0]
             + source_over_rad[1]*source_over_rad[1]
             + source_over_rad[2]*source_over_rad[2];
  const T G = q_dot_u*q_dot_u + T(1.0) - q2;   // >= 1 - |q|^2 >= 0 for an interior source

  // G is >= 0 for a genuinely-interior source (|q| <= 1), but a source landing ON the next shell's
  //  surface (|q| -> 1) can round to |q| a few ULP > 1, and for a near-tangent ray (q.u ~ 0) that
  //  drives G slightly negative -> sqrt(G) = NaN in the VALUE and in every ceres::Jet derivative
  //  lane.  This is the zero-/thin-thickness-shell case: a shell whose outer radius equals the one
  //  below it, so exit_point_of_sphere_z_imp hands this solver a q on the unit sphere.  The radius
  //  scaling factors S out of the radical (so the derivative survives S -> 0), but does NOT protect
  //  against this |q| > 1 rounding.  On/outside the surface the intersection IS the source point:
  //  distance 0, exit = source - matching the surface rounding tolerance in exit_point_of_sphere_z_imp.
  //  Take T(0.0) directly; sqrt(T(0.0)) would be finite in value but its Jet lane is 0.5/0 * 0 = NaN.
  if( scalar_of(G) <= 0.0 )
  {
    exit_point[0] = px;
    exit_point[1] = py;
    exit_point[2] = pz;
    return T(0.0);
  }//if( source is on/outside the shell surface: degenerate zero-length chord )

  const T root = sqrt(G);

  // Signed ray parameter (source at t=0): forward root toward the detector, else the backward root
  //  behind the source.  S factors out of the radical, so no quadratically-vanishing sqrt.
  const T t_signed = positiveSolution ? (S*( root - q_dot_u )) : (S*( -root - q_dot_u ));

  exit_point[0] = px + t_signed*u[0];
  exit_point[1] = py + t_signed*u[1];
  exit_point[2] = pz + t_signed*u[2];

  return positiveSolution ? t_signed : -t_signed;   // non-negative distance to the intersection
}//sphere_exit_distance_scaled(...)


/** Templated transcription of #cylinder_line_intersection.

 Cylinder is along the z-axis, centered at origin.  Returns the distance from
 `source` to the exit point in the requested direction, or 0.0 if the segment
 from `source` to `detector` does not pass through the cylinder volume.
 */
template<typename T>
T cylinder_line_intersection_imp( const T &radius, const T &half_length,
                                  const T source[3],
                                  const T detector[3],
                                  const CylExitDir direction,
                                  T exit_point[3] )
{
  using namespace std;
  using namespace ceres;

// When debugging we will grab a static mutex so we dont get jumbled stdout
#if( DEBUG_RAYTRACE_CALCS )
  std::lock_guard<std::mutex> scoped_lock( raytrace_debug_mutex() );
#endif

  assert( scalar_of(radius) >= 0.0 );
  assert( scalar_of(half_length) >= 0.0 );
  assert( (direction == CylExitDir::TowardDetector)
          || (direction == CylExitDir::AwayFromDetector) );

  // A convenience function for handling case where the line never enters our volume.
  auto handle_line_outside_volume = [&exit_point,&source]() -> T {
    exit_point[0] = source[0];
    exit_point[1] = source[1];
    exit_point[2] = source[2];

#if( DEBUG_RAYTRACE_CALCS )
    cout << "\tDoes not intersect volume" << endl << endl;
#endif

    return T(0.0);
  };//handle_line_outside_volume lamda

  const bool toward_det = (direction == CylExitDir::TowardDetector);

  // A source on the surface - e.g., the exit point of the shell within a shield of zero thickness -
  //  lands up to rounding to either side of it.  Within `contact_tol` it is taken as on the surface,
  //  so its chord comes from the ray parameter t, whose derivative there is finite and one-sided.
  const double contact_tol = sm_ray_contact_tol;

  // The returned distance, from the signed distances along the ray to where it enters (`s_in`) and
  //  leaves (`s_out`): toward the detector `s_out`; away from it -s_in, back to the exit behind a
  //  source inside, else s_in, to where the ray enters.  Kept signed at contact, since abs() would
  //  take the derivative's sign from rounding.  Away from the detector a source in contact counts as
  //  outside, as in `segment_misses`, so the inner-shell walk's toward-minus-away gets the derivative
  //  of a source outside.
  const auto returned_distance = [contact_tol, toward_det]( const T &s_in, const T &s_out ) -> T {
    if( toward_det )
      return s_out;
    return (s_in > -contact_tol) ? s_in : -s_in;
  };

  if( (radius <= 0.0) || (half_length <= 0.0) )
    return handle_line_outside_volume();

#if( DEBUG_RAYTRACE_CALCS )
  cout << "Rad=" << scalar_of(radius) << ", half-z=" << scalar_of(half_length)
       << ", src={" << scalar_of(source[0]) << "," << scalar_of(source[1]) << "," << scalar_of(source[2]) << "}"
       << ", det={" << scalar_of(detector[0]) << "," << scalar_of(detector[1]) << "," << scalar_of(detector[2]) << "}" << endl;
#endif

  // Get unit direction vector from source to final position
  T unit[3] = { detector[0] - source[0], detector[1] - source[1], detector[2] - source[2] };

  // A source at the target - e.g., the exit point of a shell whose face holds the detector - has no
  //  path left toward it, and within rounding of it no meaningful direction.  The value is continuous
  //  here, but the derivative with respect to an outer shell's thickness is 0, not the 1/cos(angle) of
  //  just short of the target (see #distance_imp for what an exact one would take).
  const T ray_len2 = unit[0]*unit[0] + unit[1]*unit[1] + unit[2]*unit[2];
  if( scalar_of(ray_len2) <= (contact_tol*contact_tol) )
    return handle_line_outside_volume();

  const T ray_len = sqrt( ray_len2 );
  unit[0] /= ray_len;
  unit[1] /= ray_len;
  unit[2] /= ray_len;

  // Whether the segment from the source to the detector misses the cylinder, given the signed
  //  distances along the ray to where it enters (`s_in`) and leaves (`s_out`) the cylinder:
  //  - Leaving at or behind the source, the cylinder is behind it.  Toward the detector a source in
  //    contact still counts as a hit, to keep the derivative there.  Away from it, it does not: a ray
  //    leaving the surface at once has no path inside, and the crossing behind is not where it enters.
  //  - Entering past the detector, the cylinder is beyond it.
  const auto segment_misses = [&]( const T &s_in, const T &s_out ) -> bool {
    return (s_out <= (toward_det ? -contact_tol : contact_tol)) || (s_in >= ray_len);
  };

  // Parallel to the axis, the ray never crosses the curved side: only the end caps bound it.
  if( (abs(unit[0]) < DBL_EPSILON) && (abs(unit[1]) < DBL_EPSILON) )
  {
    assert( std::fabs(scalar_of(unit[2])) > DBL_EPSILON );

    const T r = sqrt(source[0]*source[0] + source[1]*source[1]);

    if( r > radius )
      return handle_line_outside_volume();

    const bool up = (unit[2] > 0.0);
    const T s_in = up ? (-half_length - source[2]) : (source[2] - half_length);
    const T s_out = up ? (half_length - source[2]) : (source[2] + half_length);

    if( segment_misses( s_in, s_out ) )
      return handle_line_outside_volume();

    const T dist = returned_distance( s_in, s_out );

    exit_point[0] = source[0];
    exit_point[1] = source[1];
    exit_point[2] = (up == toward_det) ? half_length : -half_length;

#if( DEBUG_RAYTRACE_CALCS )
    cout << "\tParrallel on z\n"
         << "\tExit={" << scalar_of(exit_point[0]) << "," << scalar_of(exit_point[1]) << "," << scalar_of(exit_point[2]) << "}\n"
         << "\tDistance=" << scalar_of(dist) << endl << endl;
#endif

    return dist;
  }//if( (abs(unit[0]) < DBL_EPSILON) && (abs(unit[1]) < DBL_EPSILON) )

  // Find where the ray crosses the infinite cylinder (x^2 + y^2 = radius^2), parameterizing the ray
  //  as P(t) = source + t*(detector - source).  So t==0 is the source, t==1 is the detector, and t
  //  increases monotonically toward the detector - which makes the "toward detector" crossing
  //  unambiguously the larger t, and "away from detector" the smaller one.
  //
  // Note: do *not* order the two crossings by their distance to the detector.  For end-on geometry
  //  the detector lies on the cylinder axis, so both crossings are exactly equidistant from it, and
  //  the pick becomes a rounding-noise coin flip that sends the ray out the wrong end cap.
  const T dx = detector[0] - source[0];
  const T dy = detector[1] - source[1];
  const T dz = detector[2] - source[2];

  // Substituting P(t) into x^2 + y^2 = radius^2 gives the quadratic a*t^2 + b*t + c = 0.
  //  a > 0 here, since the parallel-to-z case was already handled above.
  const T a = dx*dx + dy*dy;
  const T b = 2.0*(source[0]*dx + source[1]*dy);
  const T c = source[0]*source[0] + source[1]*source[1] - radius*radius;

  const T discriminant = b*b - 4.0*a*c;

  if( discriminant < 0.0 )
    return handle_line_outside_volume();

  // Use the numerically stable form of the quadratic formula; the textbook form loses precision in
  //  one of the two roots when |b| ~ sqrt(discriminant), i.e. for rays that just glance the cylinder.
  //  `q` itself flips sign across b==0, but the {t_root_a, t_root_b} pair - and hence the sorted
  //  t_near/t_far - is continuous there, so this is safe for Jet derivatives.
  const T sqrt_disc = sqrt( discriminant );
  const T q = -0.5*(b + ((b < 0.0) ? -sqrt_disc : sqrt_disc));
  const T t_root_a = q / a;
  const T t_root_b = (q != 0.0) ? (c / q) : t_root_a; //q is only zero when b and discriminant are
  const T t_near = (t_root_a < t_root_b) ? t_root_a : t_root_b;
  const T t_far  = (t_root_a < t_root_b) ? t_root_b : t_root_a;

  // Where the ray crosses the surface of the finite cylinder, starting from crossing `t_side` of the
  //  infinite one (the other being `t_other`): there, or, if that is past an end, through that end
  //  cap.  Returns false if both crossings are past the same end, so the line misses the cylinder.
  const auto finite_crossing = [&]( const T &t_side, const T &t_other, T &t, T pt[3] ) -> bool {
    t = t_side;
    pt[0] = source[0] + t_side*dx;
    pt[1] = source[1] + t_side*dy;
    pt[2] = source[2] + t_side*dz;

    if( abs(pt[2]) > half_length )
    {
      const T other_z = source[2] + t_other*dz;
      if( (abs(other_z) > half_length)
          && (std::signbit(scalar_of(pt[2])) == std::signbit(scalar_of(other_z))) )
        return false;

      assert( scalar_of(dz) != 0.0 );

      const T z_cap = ((pt[2] < 0.0) ? -half_length : half_length);
      t = (z_cap - source[2]) / dz;
      pt[0] = source[0] + t*dx;
      pt[1] = source[1] + t*dy;
      pt[2] = z_cap;
    }//if( past an end )

    return true;
  };//finite_crossing

  T t_in, t_out, in_pt[3], out_pt[3];
  if( !finite_crossing( t_near, t_far, t_in, in_pt ) || !finite_crossing( t_far, t_near, t_out, out_pt ) )
    return handle_line_outside_volume();

  // Signed distances along the ray as t*ray_len, not sqrt(|crossing - source|^2): a source on the
  //  surface makes that sqrt(0), whose Jet derivative is 0/0, while t's is finite and exact.
  const T s_in = t_in * ray_len;
  const T s_out = t_out * ray_len;
  if( segment_misses( s_in, s_out ) )
    return handle_line_outside_volume();

  const T dist_scaler = returned_distance( s_in, s_out );

  const T * const crossing = toward_det ? out_pt : in_pt;
  exit_point[0] = crossing[0];
  exit_point[1] = crossing[1];
  exit_point[2] = crossing[2];

#if( DEBUG_RAYTRACE_CALCS )
  cout << "\tExit={" << scalar_of(exit_point[0]) << "," << scalar_of(exit_point[1]) << "," << scalar_of(exit_point[2]) << "}\n"
       << "\tDistance=" << scalar_of(dist_scaler) << endl << endl;
#endif

  return dist_scaler;
}//cylinder_line_intersection_imp(...)


/** Distance from an **interior** source to where the ray toward `detector` exits a single
 radius-`radius`, half-length-`half_length` cylinder (axis along z, centered at origin); also writes
 `exit_point`.  Like #cylinder_line_intersection_imp for the toward-detector direction of a single
 cylinder, but reformulated so value AND ceres::Jet derivative stay finite as `radius` or
 `half_length` -> 0:

  - The source xy is supplied **pre-divided by the radius** as `src_xy_over_rad` (= {px,py}/radius,
    |.| <= 1), so the radius factors out of the curved-side intersection discriminant:
    `t_side = radius*( sqrt(D_s) - s.u )/|u_xy|^2` with `D_s = (s.u)^2 + |u_xy|^2*(1 - |s|^2) >= 0`
    (never a quadratically-vanishing root, unlike the un-normalized `sqrt(b^2-4ac)`).
  - The end-cap crossing `t_cap = (±half_length - src_z)/u_z` is linear in `half_length` (and in
    `src_z`, which itself ~ half_length for a single source shell), so it is finite as
    `half_length -> 0` instead of the zero-half-length `return 0` branch-switch.

 The exit is the nearer boundary crossing.  Intended for the single source shell (m_materialIndex==0)
 in eval_cylinder; multi-shell / shield-layer tracing keeps #cylinder_line_intersection_imp. */
template<typename T>
T cylinder_source_exit_scaled( const T src_xy_over_rad[2], const T &src_z,
                               const T &radius, const T &half_length,
                               const T detector[3], T exit_point[3] )
{
  using namespace std;
  using namespace ceres;

  const T px = radius*src_xy_over_rad[0];
  const T py = radius*src_xy_over_rad[1];
  const T &pz = src_z;

  // Unit direction toward the detector.
  T u[3] = { detector[0] - px, detector[1] - py, detector[2] - pz };
  const T un = sqrt( u[0]*u[0] + u[1]*u[1] + u[2]*u[2] );
  u[0] /= un;  u[1] /= un;  u[2] /= un;

  // Curved-side exit, with `radius` factored out of the discriminant.
  const T uxy2  = u[0]*u[0] + u[1]*u[1];
  const T s_dot_u = src_xy_over_rad[0]*u[0] + src_xy_over_rad[1]*u[1];
  const T s2    = src_xy_over_rad[0]*src_xy_over_rad[0] + src_xy_over_rad[1]*src_xy_over_rad[1];
  const T D_s   = s_dot_u*s_dot_u + uxy2*( T(1.0) - s2 );    // >= 0 for an interior source
  const T t_side = radius*( sqrt(D_s) - s_dot_u ) / uxy2;    // forward (toward-detector) root

  // End-cap exit (z = +/- half_length); +inf when the ray is parallel to the caps.
  T t_cap;
  if( std::abs( scalar_of(u[2]) ) < DBL_EPSILON )
  {
    t_cap = T(DBL_MAX);
  }else
  {
    const T z_cap = (scalar_of(u[2]) > 0.0) ? half_length : -half_length;
    t_cap = (z_cap - pz) / u[2];
  }

  // The exit is the nearer boundary the (interior-originating) ray reaches.
  const T t_exit = (scalar_of(t_side) <= scalar_of(t_cap)) ? t_side : t_cap;

  exit_point[0] = px + t_exit*u[0];
  exit_point[1] = py + t_exit*u[1];
  exit_point[2] = pz + t_exit*u[2];

  return t_exit;
}//cylinder_source_exit_scaled(...)


/** Templated transcription of #rectangle_exit_location.

 `source` must be inside (or on the surface of) the box; returns the distance
 from source to where the ray toward `detector` exits the box.  `exit_point`
 may be the same array as `source`.
 */
template<typename T>
T rectangle_exit_location_imp( const T &half_width, const T &half_height,
                               const T &half_depth,
                               const T source[3],
                               const T detector[3],
                               T exit_point[3] )
{
  using namespace std;
  using namespace ceres;

  // Contract checks ported from the retired double #rectangle_exit_location, with the half-extents
  //  taken in absolute value.  The double version asserted each half-extent was strictly positive,
  //  which this function must not: #center_ray_exit_distance deliberately calls it with a zero (or
  //  all-zero) box for a vanishing shield dimension, and the dimension-limit probes
  //  (test_ShieldingDimLimit) sweep a thickness down *through* zero to a small negative to check the
  //  derivative is continuous there.  This formulation is well-defined across all of that - it only
  //  ever divides by a ray-direction component - so the sign of a half-extent is not a contract
  //  violation, and only the "source is within the box" relation is worth checking.
  assert( std::fabs(scalar_of(source[0])) <= (std::fabs(scalar_of(half_width))  + 1.0E-12) );
  assert( std::fabs(scalar_of(source[1])) <= (std::fabs(scalar_of(half_height)) + 1.0E-12) );
  assert( std::fabs(scalar_of(source[2])) <= (std::fabs(scalar_of(half_depth))  + 1.0E-12) );

  // The detector is normally outside the box, but the point-source attenuation path can pass a
  //  detector that sits inside a (degenerate) over-thick shield; in that case the plane-intersection
  //  logic below still returns the far-surface exit (t > source-detector distance), which the caller
  //  caps at the true detector distance.  So we do not assert the detector is outside here.

  T norm[3] = { detector[0] - source[0], detector[1] - source[1], detector[2] - source[2] };

  // A source at the target - e.g., the exit point of a box whose face holds the detector - has no
  //  path left toward it, and within rounding of it no meaningful direction.
  const T total_dist2 = norm[0]*norm[0] + norm[1]*norm[1] + norm[2]*norm[2];
  if( scalar_of(total_dist2) <= (sm_ray_contact_tol*sm_ray_contact_tol) )
  {
    for( int i = 0; i < 3; ++i )
      exit_point[i] = source[i];   //may alias
    return T(0.0);
  }

#ifndef NDEBUG
  // `exit_point` may alias `source`, so snapshot the source for the post-checks below.
  const double src_copy[3] = { scalar_of(source[0]), scalar_of(source[1]), scalar_of(source[2]) };
#endif

  const T total_dist = sqrt( total_dist2 );
  norm[0] /= total_dist;
  norm[1] /= total_dist;
  norm[2] /= total_dist;

  // Find the intersection with each of the three candidate exit planes, and take the closest.
  // Line in three-space: {x,y,z} = source + t*norm.  A ray parallel to an axis' planes (a zero
  //  norm component) never exits through them, so its t is +inf - and we must short-circuit the
  //  *whole* t there, NOT form (intersect-source)*(1/norm).  Otherwise a zero half-extent makes
  //  (0 - 0)*DBL_MAX = 0, and that degenerate plane is wrongly selected as the nearest exit - the
  //  zero-transverse-dimension bug.  Note division is only ever by the ray direction component,
  //  never by a half-extent, so a zero box dimension is numerically safe here.
  const T t_intersect_x = (norm[0] == 0.0) ? T(DBL_MAX)
                          : ( ((norm[0] >= 0.0) ? half_width : -half_width) - source[0] ) / norm[0];
  const T t_intersect_y = (norm[1] == 0.0) ? T(DBL_MAX)
                          : ( ((norm[1] >= 0.0) ? half_height : -half_height) - source[1] ) / norm[1];
  const T t_intersect_z = (norm[2] == 0.0) ? T(DBL_MAX)
                          : ( ((norm[2] >= 0.0) ? half_depth : -half_depth) - source[2] ) / norm[2];

  // The post-checks below take the half-extent AND the returned ray parameter in absolute value, and
  //  use max(|half_extent|, |t|) as the length scale, rather than the raw values (which is what the
  //  retired double version did).  A negative half-extent yields a negative t, and it is |t| that is
  //  the source-to-exit distance.  With a legal zero half-extent the original form demands `0 < 0`, and with the small
  //  negative one the dimension-limit probes sweep through it demands `x < negative` - either would
  //  fire on every Debug build.
  if( (t_intersect_x <= t_intersect_y) && (t_intersect_x <= t_intersect_z) )
  {
    // We are exiting through the plane perpendicular to x-axis
    exit_point[0] = ((norm[0] >= 0.0) ? half_width : -half_width);
    exit_point[1] = source[1] + (t_intersect_x * norm[1]);
    exit_point[2] = source[2] + (t_intersect_x * norm[2]);

#ifndef NDEBUG
    const double exit_x_dbl[3] = { scalar_of(exit_point[0]), scalar_of(exit_point[1]), scalar_of(exit_point[2]) };
    assert( std::fabs( std::fabs(src_copy[0] + scalar_of(t_intersect_x)*scalar_of(norm[0]))
                       - std::fabs(scalar_of(half_width)) )
            <= 1.0E-9*std::max( std::fabs(scalar_of(half_width)), std::fabs(scalar_of(t_intersect_x)) ) );
    assert( std::fabs( std::fabs(scalar_of(t_intersect_x)) - scalar_distance_( src_copy, exit_x_dbl ) )
            < 1.0E-9*std::max( 1.0, std::fabs(scalar_of(t_intersect_x)) ) );
#endif

    return t_intersect_x;
  }else if( t_intersect_y <= t_intersect_z )
  {
    // We are exiting through the plane perpendicular to y-axis
    exit_point[0] = source[0] + (t_intersect_y * norm[0]);
    exit_point[1] = ((norm[1] >= 0.0) ? half_height : -half_height);
    exit_point[2] = source[2] + (t_intersect_y * norm[2]);

#ifndef NDEBUG
    const double exit_y_dbl[3] = { scalar_of(exit_point[0]), scalar_of(exit_point[1]), scalar_of(exit_point[2]) };
    assert( std::fabs( std::fabs(src_copy[1] + scalar_of(t_intersect_y)*scalar_of(norm[1]))
                       - std::fabs(scalar_of(half_height)) )
            <= 1.0E-9*std::max( std::fabs(scalar_of(half_height)), std::fabs(scalar_of(t_intersect_y)) ) );
    assert( std::fabs( std::fabs(scalar_of(t_intersect_y)) - scalar_distance_( src_copy, exit_y_dbl ) )
            < 1.0E-9*std::max( 1.0, std::fabs(scalar_of(t_intersect_y)) ) );
#endif

    return t_intersect_y;
  }else
  {
    // We are exiting through the plane perpendicular to z-axis
    exit_point[0] = source[0] + (t_intersect_z * norm[0]);
    exit_point[1] = source[1] + (t_intersect_z * norm[1]);
    exit_point[2] = ((norm[2] >= 0.0) ? half_depth : -half_depth);

#ifndef NDEBUG
    const double exit_z_dbl[3] = { scalar_of(exit_point[0]), scalar_of(exit_point[1]), scalar_of(exit_point[2]) };
    assert( std::fabs( std::fabs(src_copy[2] + scalar_of(t_intersect_z)*scalar_of(norm[2]))
                       - std::fabs(scalar_of(half_depth)) )
            <= 1.0E-9*std::max( std::fabs(scalar_of(half_depth)), std::fabs(scalar_of(t_intersect_z)) ) );
    assert( std::fabs( std::fabs(scalar_of(t_intersect_z)) - scalar_distance_( src_copy, exit_z_dbl ) )
            < 1.0E-9*std::max( 1.0, std::fabs(scalar_of(t_intersect_z)) ) );
#endif

    return t_intersect_z;
  }// if / else figure out where we are exiting.
}//rectangle_exit_location_imp(...)


/** Templated transcription of #rectangle_intersections.

 Both `source` and `detector` must be outside the box; fills in where the ray from `source` toward
 `detector` enters and exits the box, returning false if it misses entirely.  Any crossing along the
 ray's forward direction counts (the caller guarantees the detector lies beyond every shell).

 The slab method: along the ray each axis admits the parameter interval between its two planes, the
 box is their intersection, so the entry is the LAST near plane crossed and the exit the FIRST far
 plane.  (The earlier transcription took the first near-plane crossing and reported a miss when that
 crossing lay outside its face - which is exactly a ray clipping a corner of the box, whose true
 entry is through a later plane.  ShellWalkMatchesElementCentreRay in test_VolumetricLinePath.cpp
 caught it on a hollow box: the walk through the inner core was skipped for such rays.)
 */
template<typename T>
bool rectangle_intersections_imp( const T &half_width, const T &half_height,
                                  const T &half_depth,
                                  const T source[3],
                                  const T detector[3],
                                  T enter_point[3],
                                  T exit_point[3] )
{
  using namespace std;
  using namespace ceres;

  // The one production caller (DistributedSrcCalcT::eval_rect) always has a real box.
  assert( (scalar_of(half_width) > 0.0) && (scalar_of(half_height) > 0.0)
          && (scalar_of(half_depth) > 0.0) );

  // Dev test that both the source and detector points are outside of the box
  assert( (std::fabs(scalar_of(source[0])) >= (scalar_of(half_width) - 1.0E-12))
          || (std::fabs(scalar_of(source[1])) >= (scalar_of(half_height) - 1.0E-12))
          || (std::fabs(scalar_of(source[2])) >= (scalar_of(half_depth) - 1.0E-12)) );
  assert( (std::fabs(scalar_of(detector[0])) >= (scalar_of(half_width) - 1.0E-12))
          || (std::fabs(scalar_of(detector[1])) >= (scalar_of(half_height) - 1.0E-12))
          || (std::fabs(scalar_of(detector[2])) >= (scalar_of(half_depth) - 1.0E-12)) );

  // Make sure detector and source arent in same position.
  assert( (scalar_of(detector[0]) != scalar_of(source[0]))
          || (scalar_of(detector[1]) != scalar_of(source[1]))
          || (scalar_of(detector[2]) != scalar_of(source[2])) );

  T norm[3] = { detector[0] - source[0], detector[1] - source[1], detector[2] - source[2] };
  const T total_dist = sqrt( norm[0]*norm[0] + norm[1]*norm[1] + norm[2]*norm[2] );
  norm[0] /= total_dist;
  norm[1] /= total_dist;
  norm[2] /= total_dist;

  const T halves[3] = { half_width, half_height, half_depth };

  // Entry = the last near plane crossed, exit = the first far plane; a ray parallel to an axis's
  //  planes has to start inside that slab, and then does not constrain either.
  T t_enter( 0.0 ), t_exit( 0.0 );
  bool have_enter = false, have_exit = false;
  for( int ax = 0; ax < 3; ++ax )
  {
    if( scalar_of(norm[ax]) == 0.0 )
    {
      if( std::fabs(scalar_of(source[ax])) > scalar_of(halves[ax]) )
        return false;
      continue;
    }
    const T t1 = (-halves[ax] - source[ax]) / norm[ax];
    const T t2 = ( halves[ax] - source[ax]) / norm[ax];
    const T &t_near = (scalar_of(t1) <= scalar_of(t2)) ? t1 : t2;
    const T &t_far  = (scalar_of(t1) <= scalar_of(t2)) ? t2 : t1;
    if( !have_enter || (scalar_of(t_near) > scalar_of(t_enter)) )
    {
      t_enter = t_near;
      have_enter = true;
    }
    if( !have_exit || (scalar_of(t_far) < scalar_of(t_exit)) )
    {
      t_exit = t_far;
      have_exit = true;
    }
  }//for( axes )

  if( !have_enter || (scalar_of(t_enter) > scalar_of(t_exit)) )
    return false;   //misses the box
  if( scalar_of(t_exit) <= 0.0 )
    return false;   //the box is entirely behind the source
  if( scalar_of(t_enter) < 0.0 )
    t_enter = T(0.0);   //source on a face to round-off

  for( int i = 0; i < 3; ++i )
  {
    enter_point[i] = source[i] + t_enter*norm[i];
    exit_point[i] = source[i] + t_exit*norm[i];
  }

  assert( std::fabs(scalar_of(enter_point[0])) <= (scalar_of(half_width)  + 1.0E-9) );
  assert( std::fabs(scalar_of(enter_point[1])) <= (scalar_of(half_height) + 1.0E-9) );
  assert( std::fabs(scalar_of(enter_point[2])) <= (scalar_of(half_depth)  + 1.0E-9) );

  assert( std::fabs(scalar_of(exit_point[0])) <= (scalar_of(half_width)  + 1.0E-9) );
  assert( std::fabs(scalar_of(exit_point[1])) <= (scalar_of(half_height) + 1.0E-9) );
  assert( std::fabs(scalar_of(exit_point[2])) <= (scalar_of(half_depth)  + 1.0E-9) );

  return true;
}//rectangle_intersections_imp(...)


/** Distance from the assembly center, along the ray toward the detector, to where the
 ray exits the volume with the given cumulative outer dimensions.

 Reduces exactly to the on-axis layer dimension (radius / half-length / half-depth)
 when the detector is on the geometrys axis.

 PRECONDITION: `outer_dims` are non-negative.  The result is deliberately *signed and linear*
 through zero rather than clamped - that is exactly what keeps the ceres::Jet derivative alive at
 the `dimLowerBound = 0` bound the optimizer is allowed to sit on, and test_ShieldingDimLimit's
 chord cases sweep a dimension down through 0 to a small negative to pin it (they require
 d(chord)/d(dim) == 1 at and just past zero, so a `max(0,...)` here would be a regression, not a
 fix).  The cost is that a negative along-ray dimension yields a negative chord, and a caller that
 turns the chord into `exp(-mu*chord)` would get amplification instead of attenuation.  That is
 unreachable from the application - shielding dimension inputs validate against a positive-only
 regex (PhysicalUnits::sm_distanceUncertaintyUnitsOptionalRegex), and fitted dimensions are bounded
 to [dimLowerBound >= 0, dim_fit_upper] - so the guard belongs at any *new* caller that cannot make
 that promise, not here.
 */
template<typename T>
T center_ray_exit_distance( const GeometryType geometry,
                            const std::array<T,3> &outer_dims,
                            const DetectorGeomT<T> &det )
{
  const T origin[3] = { T(0.0), T(0.0), T(0.0) };
  const T detector_pos[3] = { det.position[0], det.position[1], det.position[2] };
  T exit_point[3];

  switch( geometry )
  {
    case GeometryType::Spherical:
      //Radial symmetry: the exit distance is the radius, whatever the direction
      return outer_dims[0];

    case GeometryType::CylinderEndOn:
      // For the on-axis center ray (the usual point-source case) the chord is exactly the along-ray
      //  half-length, and stays smooth through zero radius.  We short-circuit it rather than route
      //  through the general intersector, which (a) returns a flat T(0.0) - zero value AND zeroed
      //  Jacobian - for a ray at zero radius/length via its axis-parallel guard, and (b) for a
      //  side-on ray computes the chord via sqrt(discriminant), which is 0/0 (NaN derivative) at
      //  zero radius.  Off-axis (lateral detector offset) falls through to the intersector.
      if( (scalar_of(detector_pos[0]) == 0.0) && (scalar_of(detector_pos[1]) == 0.0) )
        return outer_dims[1];   // along-ray dimension = half-length
      return cylinder_line_intersection_imp( outer_dims[0], outer_dims[1], origin, detector_pos,
                                             CylExitDir::TowardDetector, exit_point );

    case GeometryType::CylinderSideOn:
      // Side-on detector is along +x, so the on-axis chord is exactly the radius (see CylinderEndOn
      //  for why we short-circuit instead of using the general intersector).
      if( (scalar_of(detector_pos[1]) == 0.0) && (scalar_of(detector_pos[2]) == 0.0) )
        return outer_dims[0];   // along-ray dimension = radius
      return cylinder_line_intersection_imp( outer_dims[0], outer_dims[1], origin, detector_pos,
                                             CylExitDir::TowardDetector, exit_point );

    case GeometryType::Rectangular:
      // rectangle_exit_location_imp divides only by the ray direction (never by the half-extents)
      //  and short-circuits a ray-parallel face to +inf, so it is exact and smooth even when a
      //  transverse half-extent is zero: the along-ray dimension sets the chord (derivative 1),
      //  transverse dimensions do not (derivative 0).  No clamp/nudge needed.
      return rectangle_exit_location_imp( outer_dims[0], outer_dims[1], outer_dims[2],
                                          origin, detector_pos, exit_point );

    case GeometryType::NumGeometryType:
      assert( 0 );
      break;
  }//switch( geometry )

  return T(0.0);
}//center_ray_exit_distance(...)


/** The volumetric (trace / self-attenuating) source calculator - the description of one
 volumetric source (one source nuclide at one gamma energy) and its
 surrounding shells, with everything that depends on fit parameters
 (dimensions, transmission coefficients, activity) carried as T.
 */
template<typename T>
struct DistributedSrcCalcT
{
  using ShellType = GammaInteractionCalc::ShellType;

  struct ShellInfo
  {
    /** Cumulative outer dimensions (not thicknesses); meaning per geometry
     meaning per geometry is documented on #GeometryType.
     */
    std::array<T,3> dims;

    /** Transmission length coefficient (per length) for Material shells; the
     total (dimensionless) attenuation for zero-extent Generic shells.

     This is mu_TOTAL.  It stays the coefficient used for the effective-AN/AD report and the
     cascade-summing total leg, both of which want the full removal.
     */
    T trans_len_coef;

    /** The same, but for the FULL-ENERGY-PEAK leg: the survival-removal coefficient

         mu_rem = mu_total - f_win(E, material) * mu_Compton + h(E, material, tau) * mu_Rayleigh

     Forward Compton scatters whose energy loss stays inside the peak window are still counted in
     it (plan 3.4), hence the credit.  Rayleigh is elastic, and InterSpec's
     `transmition_length_coefficient` ALREADY excludes it (`massAttenuationCoefficientElement`
     returns compton+photoelectric+pair) - i.e. the
     walk treats a coherently scattered photon as undeflected.  In a THICK layer that is wrong: the
     deflection lengthens the remaining path and a fraction h of those photons are absorbed, so
     shells OUTSIDE the source carry the loss term, evaluated at their own normal depth (see
     #fep_survival_removal_coefficient; 9% of the peak behind 0.5 cm Fe at 60 keV).  The emitting
     shell does not: its escaping signal comes from a ~1 mfp skin and the term there is ~1%.

     Known approximations of the per-shell form: h is taken at the NORMAL depth (oblique rays
     cross more), and at THIS shell's depth only (a deflection in an inner shield also lengthens
     the path through the shields outside it).  Both under-correct slightly.  Generic AN/AD shells
     have no Rayleigh sub-coefficient and get no term.

     Set equal to #trans_len_coef when no credit applies (Generic AN/AD shells).

     Defaults to a NEGATIVE SENTINEL, and #self_shielding_integration_imp replaces any unset value
     with #trans_len_coef before integrating (asserting under PERFORM_DEVELOPER_CHECKS).  There are
     several places that build shells - the fit, the NORM soil-sphere reference lines, and the test
     fixtures - and a plain uninitialised member here would feed garbage straight into the optical
     depth.  With the sentinel, a construction site that has not been taught about the survival
     credit degrades to plain mu_total, which is exactly the pre-3.4 behaviour.
     */
    T fep_trans_len_coef = T(-1.0);

    ShellType type = ShellType::Material;

    // Per-shell metadata for the effective-AN/AD/H accumulation (double-only
    //  post-fit pass); unused during fitting.
    double density = 0.0;            //Material shells (PhysicalUnits)
    double areal_density = 0.0;      //Generic shells (PhysicalUnits)
    double effective_an = 0.0;       //mass-fraction-weighted Z for materials; AN for generic
    double hydrogen_mass_frac = 0.0; //zero for generic shells

    /** Cascade-summing partner attenuation, parallel to
     CascadeBlock::partner_energies: per-length coefficient for Material
     shells, total (dimensionless) attenuation for Generic shells.  Empty when
     no cascade block is attached.
     */
    std::vector<double> cascade_mu;
  };//struct ShellInfo

  /** Per-fit constants for the per-element cascade-summing correction (see
   #cascade_correction_factor); shared across this build's calculators.
   The per-element (parameter-dependent) pieces - partner path attenuations,
   ray areal density, air path - accumulate in the mutable scratch below
   during each eval (like the effective-AN/AD scratch, at most one thread may
   evaluate a given calculator).
   */
  struct CascadeBlock
  {
    const CascadeSummingCalc *calc = nullptr;   //owned by the chi2 function
    std::vector<double> partner_energies;       //sorted; every emission energy
    std::vector<double> partner_fep_int;        //detector intrinsic FEP eff
    std::vector<double> partner_tot_int;        //detector intrinsic total eff
    std::vector<double> air_mu;                 //air atten coef per partner
  };//struct CascadeBlock

  GeometryType m_geometry = GeometryType::NumGeometryType;

  /** Index into m_shells of the shell the source is distributed in. */
  size_t m_materialIndex = 0;

  DetectorGeomT<T> m_detector;

  /** Resolved volumetric-efficiency method (never Auto during evaluation) and the resolved
   absolute-FEP-efficiency response to query per element (null for FlatDisk).  See
   #m_effMethod / #m_effResponse and
   #eff_response_factor.  Built once per problem; only const eps_fep runs in the fit threads. */
  ShieldingSourceFitCalc::VolumetricEffMethod m_effMethod
                                    = ShieldingSourceFitCalc::VolumetricEffMethod::FlatDisk;
  std::shared_ptr<const ceelo::DetectorResponse> m_effResponse;

  /** Aperture rays per source element for the per-ray kernel (#m_effResponse set) - the VALIDATION
   REFERENCE path only (VolumetricElementAperture_imp.hpp); production integrates such a source on
   the line path and never builds an aperture.  Tunable because it trades cost against the
   discretization of the inner (aperture) integral; see the convergence study in
   test_VolumetricNearField.

   128 (2026-09-03, was 512): the volume-integrated efficiency at 128 rays sits within 0.13% of an
   8192-ray reference (ApertureRayConvergence, with the active-crystal bounding cone), and the cost
   is linear in the ray count (5.8e-4 -> 1.5e-4 s per element, CostPerEnergy).  Per-element scatter
   is larger (PerElementAperturePrecision) but averages out over the outer quadrature. */
  int m_effNumRays = 128;

  /** The detector-side line set for the LINE integration path (VolumetricLineIntegration_imp.hpp);
   null keeps this calculator on the per-element path.  Set by
   ShieldingSourceChi2Fcn::build_volumetric_calculators from the fit's per-source cache. */
  std::shared_ptr<const VolumetricLineCache> m_lineCache;

  /** How far along a ray direction the shell-walk's target point is placed.  Only the direction
   matters; this just has to exceed any source/shield extent. */
  static const double sm_ray_target_dist;

  bool m_attenuateForAir = false;
  double m_airTransLenCoef = 0.0;

  bool m_isInSituExponential = false;
  double m_inSituRelaxationLength = -1.0;

  std::vector<ShellInfo> m_shells;

  /** Replaces any unset #ShellInfo::fep_trans_len_coef with #ShellInfo::trans_len_coef.

   MUST be called by every entry point that walks the shells, before it does so - there is more
   than one (`self_shielding_integration_imp` and `integrate_effective_shielding`), and an unset
   sentinel is NEGATIVE, which would turn exp(-tau) into exponential GROWTH rather than merely
   losing the survival credit.  That is precisely how `EffectiveShieldingAnalyticSlab` caught this:
   effective areal density came out 3.71 g/cm2 against an analytic 1.79.
   */
  void finalize_shell_coefficients()
  {
    for( ShellInfo &shell : m_shells )
    {
      if( scalar_of(shell.fep_trans_len_coef) < 0.0 )
      {
        assert( scalar_of(shell.fep_trans_len_coef) == -1.0 );  //sentinel, not corruption
        shell.fep_trans_len_coef = shell.trans_len_coef;
      }
    }
  }//finalize_shell_coefficients()

  T m_srcVolumetricActivity;

  /** Variant 2 (see VOL_CALC_VARIANT): when true, each eval_* folds the source-shell
   normalization - 1/vol for TotalActivity, 1/norm (the depth-integral) for an in-situ
   exponential - into the returned integrand weight, with the vanishing source dimension
   cancelled symbolically so value and Jet derivatives stay finite through zero thickness.
   m_srcVolumetricActivity then carries the un-divided numerator (act, or act/m^2), and
   `contrib = integral * m_srcVolumetricActivity` reproduces the original act/vol product.
   Left false in variants 0/1 (the integrand returns trans*dV unchanged).
   */
  bool m_normalizeByVolume = false;

  /** Gamma energy; informational only. */
  double m_energy = 0.0;
  const SandiaDecay::Nuclide *m_nuclide = nullptr;

  // Outputs of self_shielding_integration_imp
  T integral;
  size_t m_num_evals = 0;
  double m_est_rel_error = 0.0;

  /** When set, the [0,1]^ndim integration coordinates map onto this region instead of
   the source shells full extent.

   Used to split a hollow source shell (one with a non-source inner layer) into smooth
   sub-domains - see #split_source_subdomains: the inner-void indicator branch in
   eval_cylinder/eval_rect makes the integrand discontinuous, which costs the adaptive
   integration orders of magnitude more evaluations, and hides the boundary-motion
   term of d(integral)/d(inner dimensions) from automatic differentiation.  With the
   sub-domain limits carried as T, both problems go away.

   Note: a *transmission* near-discontinuity can remain in the region behind the inner
   layer, along the layers silhouette as seen from the detector, when the inner layer
   is much more transparent than the source material (e.g., an Fe core in U is a
   ~180x bright window at 661 keV) - that one is physical, isnt axis-aligned, and
   still costs the integrator (TODO.md: anisotropic cell refinement would address it).

   Meaning per geometry: cylinders {radius, z, unused}; Rectangular {x, y, z}.
   */
  bool m_has_subdomain = false;
  std::array<T,3> m_subdomain_lo;
  std::array<T,3> m_subdomain_hi;

  /** When true (only sensible for T=double), each eval_* call also accumulates the
   per-ray traversed areal density, atomic-number weightings, and hydrogen areal
   density into the scratch members below - see #integrate_effective_shielding.
   */
  bool m_accumulateEffectiveAnAd = false;

  /** Cascade-summing correction inputs (null => no correction); the
   correction multiplies each element's integrand by the per-element net
   summing factor - see #cascade_correction_factor.
   */
  std::shared_ptr<const CascadeBlock> m_cascade;
  double m_cascade_age = 0.0;

  /** The fit's held single-scatter correction of the partner totals (null: none), and the ratio per
   `CascadeBlock::partner_energies` that the next #cascade_correction_factor call applies (null: 1) -
   set per node by build_cascade_fields, or per element by #set_cascade_scatter_at.  Same
   one-thread-per-calculator rule as the scratch below. */
  std::shared_ptr<const CascadeScatterModel::Correction> m_cascadeScatter;
  mutable const std::vector<double> *m_cascade_scatter_ratio = nullptr;
  mutable std::vector<double> m_cascade_scatter_scratch;

  /** Points #m_cascade_scatter_ratio at the held correction interpolated at an element, `point` in
   the assembly frame - or, for the sphere's element walk (`det_on_z`), in its frame rotated to put
   the detector on +z, where only the radius and the polar cosine matter. */
  void set_cascade_scatter_at( const T point[3], const bool det_on_z ) const;

  /** When positive, this calculator integrates the PURE cascade sums of #m_nuclide into a window of
   this half-width (keV) at #m_energy, rather than a line: #cascade_correction_factor then returns
   the element's pure-sum rate over its full-energy efficiency at #m_energy, so the primary integrand
   (a unit-intensity line at the sum energy) carries the engine's sum rate exactly as summing-in is
   carried on a line.  #m_srcVolumetricActivity is then the parent's decay-rate density (times
   ShieldingSourceChi2Fcn::pureSumPerParent).  Needs #m_cascade.
   */
  double m_cascadePureSumTol = 0.0;

  // Per-ray accumulation scratch (reset at the top of each eval when accumulating).
  //  Only one thread may evaluate a given calculator when accumulating.
  mutable double m_ray_ad = 0.0;       //sum of density_l * dist_l (+ generic ADs)
  mutable double m_ray_an_ad = 0.0;    //sum of AN_l * (density_l * dist_l)
  mutable double m_ray_ad_h = 0.0;     //sum of fracH_l * density_l * dist_l
  mutable double m_ray_mu_d = 0.0;     //sum of mu_l * dist_l  (the attenuation exponent)
  mutable double m_ray_an_mu_d = 0.0;  //sum of AN_l * mu_l * dist_l

  // Cascade per-element scratch (same one-thread-per-calculator rule; T-valued
  //  so ceres::Jet path derivatives flow through the correction).
  mutable std::vector<T> m_ray_partner_mu_d;  //per partner: sum of mu_j * dist
  mutable T m_ray_cascade_ad{ 0.0 };          //sum density*dist (+ generic AD), PhysicalUnits
  mutable T m_ray_cascade_an_ad{ 0.0 };
  mutable T m_ray_air_dist{ 0.0 };

  /** What the most recent #cascade_correction_factor call returned, split into its parts (scalars;
   written on every call, read only by the calculation-log pass - see #VolumetricCascadeLog).
   Same one-thread-per-calculator rule as the scratch above. */
  struct CascadeEval
  {
    double net = 1.0;
    double in = 0.0;      //the summing-in part of `net` (exactly 0 for a line with no summing-in)
    bool found = false;   //the engine found this calculator's line in the nuclide's cascades
    double tot_to_peak = 0.0;  //total over full-energy efficiency at #m_energy, on the same legs (0: unknown)
  };
  mutable CascadeEval m_cascade_last;

  T eval_spherical( const double xx[], const int ndim ) const;
  T eval_cylinder( const double xx[], const int ndim ) const;
  T eval_rect( const double xx[], const int ndim ) const;

  /** Resets the per-ray accumulation scratch; called at the top of each eval. */
  void reset_ray_accumulators() const
  {
    // Only the double, accumulating pass uses these scratch members; skip the writes
    //  entirely during Jet (fitting) evaluation.
    if constexpr ( std::is_same_v<T,double> )
    {
      if( m_accumulateEffectiveAnAd )
        m_ray_ad = m_ray_an_ad = m_ray_ad_h = m_ray_mu_d = m_ray_an_mu_d = 0.0;
    }

    if( m_cascade )
    {
      if( m_ray_partner_mu_d.size() != m_cascade->partner_energies.size() )
        m_ray_partner_mu_d.resize( m_cascade->partner_energies.size() );
      std::fill( std::begin(m_ray_partner_mu_d), std::end(m_ray_partner_mu_d), T(0.0) );
      m_ray_cascade_ad = m_ray_cascade_an_ad = m_ray_air_dist = T(0.0);
    }
  }

  /** Records a path of length `dist` through a Material `shell` (no-op unless
   accumulating, and T is double).
   */
  void record_path( const ShellInfo &shell, const T &dist ) const
  {
    if constexpr ( std::is_same_v<T,double> )
    {
      if( m_accumulateEffectiveAnAd )
      {
        const double ad = shell.density * dist;
        m_ray_ad += ad;
        m_ray_an_ad += shell.effective_an * ad;
        m_ray_ad_h += shell.hydrogen_mass_frac * ad;
        m_ray_mu_d += scalar_of(shell.trans_len_coef) * dist;
        m_ray_an_mu_d += shell.effective_an * scalar_of(shell.trans_len_coef) * dist;
      }
    }

    if( m_cascade && !shell.cascade_mu.empty() )
    {
      for( size_t j = 0; j < shell.cascade_mu.size(); ++j )
        m_ray_partner_mu_d[j] += shell.cascade_mu[j] * dist;
      const T ad = shell.density * dist;
      m_ray_cascade_ad += ad;
      m_ray_cascade_an_ad += shell.effective_an * ad;
    }
  }//record_path(...)

  /** Records the ray passing through a zero-extent Generic `shell`. */
  void record_generic( const ShellInfo &shell ) const
  {
    if constexpr ( std::is_same_v<T,double> )
    {
      if( m_accumulateEffectiveAnAd )
      {
        m_ray_ad += shell.areal_density;
        m_ray_an_ad += shell.effective_an * shell.areal_density;
        //hydrogen_mass_frac is zero for generic shells
        m_ray_mu_d += scalar_of(shell.trans_len_coef);  //trans_len_coef is the total attenuation for generic
        m_ray_an_mu_d += shell.effective_an * scalar_of(shell.trans_len_coef);
      }
    }

    if( m_cascade && !shell.cascade_mu.empty() )
    {
      for( size_t j = 0; j < shell.cascade_mu.size(); ++j )
        m_ray_partner_mu_d[j] += shell.cascade_mu[j];  //total attenuation for generic
      m_ray_cascade_ad += T( shell.areal_density );
      m_ray_cascade_an_ad += T( shell.effective_an * shell.areal_density );
    }
  }//record_generic(...)

  /** The per-element cascade-summing net factor from the accumulated partner
   attenuations + air path + the elements detector geometric factor.
   The engine (CascadeSummingCalc/CeeLo) sees absolute efficiencies
     eps_fep(E_j) = det_factor * eps_int_fep(E_j) * exp(-Sum mu_j dist) * air_j
     eps_tot(E_j) = det_factor * eps_int_tot(E_j)
                      * ( exp(-Sum mu_j dist) + A(E_j; AN, AD) ) * air_j
   (A = GADRAS shield-scatter augmentation over the elements full ray).
   The detector geometric factor is energy-independent here (matches the
   isotropic detector-response assumption of these integrands).
   Defined after this struct.
   */
  /** @param det_factor the flat-disk geometric factor at this element.
   @param near_field_ratio the primary leg's R = prefactor*sum(w)/flat at this element, i.e. how
          much the real (ray-traced, near-field) response differs from the flat-disk solid angle
          here.  Pass 1.0 on the flat-disk path.  See the note in the implementation on why the
          partner legs need it and why it is applied energy-independently for now.
   */
  /** Response-based partner legs at one point: the response's ABSOLUTE FEP and total efficiency at
   each partner energy (CascadeBlock::partner_energies order), and a carrier that has value 1 and
   carries the point's position derivative (1/r^2 to the crystal) that the plain doubles cannot.
   Used beside or behind the detector, where the flat-disk, face-on legs are undefined. */
  struct CascadeLegs
  {
    std::vector<double> fep, tot;
    T carrier = T(1.0);
    /** The point's direction moments for the angular correlation: the aperture rays reaching the
     active crystal, weighted by solid angle only (energy-independent - one ray loop per point). */
    ceelo::DirectionMoments moments = ceelo::DirectionMoments::collinear();
  };

  /** `c_in`, when given, receives the summing-in part of the returned factor (T: the line path's
   cascade field shapes the two parts separately - build_cascade_fields); 0 when there is none. */
  T cascade_correction_factor( const T &det_factor, double near_field_ratio,
                               const CascadeLegs *legs = nullptr, T *c_in = nullptr ) const;

  /** Maps the flat-disk geometric factor `flat` (from #detector_response_factor at `eval_point`,
   with `det` the detector geometry that produced it) to the per-element efficiency actually applied
   to the integrand.

   FlatDisk (or null #m_effResponse): returns `flat` unchanged (post-integration farFieldIntrinsicEfficiency
   then reproduces the legacy result).  MCTransfer/EffTran: returns the absolute FEP efficiency
   `m_effResponse->eps_fep_at` at CeeLoUtils::sourcePositionFromFace( incidence-angle, dist from the
   face ) - solid angle and intrinsic
   response already folded in, so farFieldIntrinsicEfficiency must NOT be applied afterward.

   Autodiff-safe: the value equals eps_fep exactly, while the (dominant) 1/r^2 gradient is carried by
   the exact Jet-differentiated `flat`, scaled by the frozen-double near-field/off-axis correction
   ratio.  Cascade summing keeps using the geometric `flat` factor (its internal model folds intrinsic
   efficiency in separately). */
  T eff_response_factor( const T &flat, const DetectorGeomT<T> &det, const T eval_point[3] ) const;
};//struct DistributedSrcCalcT


template<typename T>
T DistributedSrcCalcT<T>::cascade_correction_factor( const T &det_factor,
                                                     const double near_field_ratio,
                                                     const CascadeLegs *legs, T *c_in ) const
{
  m_cascade_last = CascadeEval{};
  if( c_in )
    *c_in = T(0.0);

  if( !m_cascade || !m_cascade->calc || !m_nuclide )
    return T(1.0);

  const CascadeBlock &cb = *m_cascade;

  // This calculator integrates one clustered line: its window (or the pure-sum window it integrates).
  const bool pure_sum = (m_cascadePureSumTol > 0.0);
  std::vector<ceelo::PeakWindow> window;
  if( pure_sum )
  {
    ceelo::PeakWindow w;
    w.energy_keV = m_energy;
    w.tolerance_keV = m_cascadePureSumTol;
    window.push_back( w );
  }else
  {
    for( const ceelo::PeakWindow &w : cb.calc->peakWindows() )
    {
      if( std::fabs(w.energy_keV - m_energy) < 0.01 )
      {
        window.push_back( w );
        break;
      }
    }
  }
  if( window.empty() )
    return T(1.0);

  const auto idx_of = [&cb]( const double energy ) -> int {
    return CascadeSummingCalc::nearestEnergyIndex( cb.partner_energies, energy );
  };

  const ShieldScatterAugment &scatter = cb.calc->scatterAugment();

  const double ad_scalar = scalar_of( m_ray_cascade_ad );
  const T ad_gcm2 = m_ray_cascade_ad * (PhysicalUnits::cm2 / PhysicalUnits::g);
  const T eff_an = (ad_scalar > 0.0) ? T(m_ray_cascade_an_ad / m_ray_cascade_ad) : T(0.0);

  // The partner legs used the FLAT-DISK solid angle while the primary leg uses the ray-traced
  //  near-field kernel.  That inconsistency is not small: the per-ray kernel moves near-field
  //  volumetric results by 20-60% versus flat-disk, so the summing correction was being computed on
  //  a geometry model measured to be badly wrong exactly where summing matters most (contact).
  //
  //  `near_field_ratio` is the primary line's R = prefactor*sum(w)/flat at this element, applied to
  //  both legs.  It is ENERGY-INDEPENDENT here, which is a first-order fix, not the final one: R's
  //  energy dependence is real (the chord-dependent peak fraction - see the transfer validation
  //  study).  Doing it properly means per-partner-energy weights on the shared aperture, which for
  //  Eu-152 is ~100 partners x 2 legs x ~400 active rays per element against ~200 exponentials
  //  today - it needs a contribution-based partner cap first.  Applying one ratio to both legs
  //  also partly cancels in c_net, which is a ratio, so the first-order form captures most of it.
  // DO NOT scale these legs by the primary line's R = prefactor*sum(w)/flat.
  //
  //  R is eps_fep/solid_angle, i.e. it IS an intrinsic efficiency (measured 0.138 at 1332 keV
  //  against partner_fep_int = 0.169 - the same quantity).  The legs below already multiply by
  //  `partner_fep_int[j]`, so scaling by R counts the intrinsic efficiency TWICE and makes the
  //  partner efficiencies ~7x too small, which guts the summing correction (c_net -> 0.96 where
  //  truth needs ~0.83 for a Co-60 disk at 5 mm).
  //
  //  Making these legs genuinely consistent with the per-ray primary means replacing
  //  `det_factor * partner_fep_int[j]` with the response's ABSOLUTE efficiency at the partner
  //  energy - not scaling it.  That is what `legs` carries: the line path builds it per field node
  //  on one shared aperture (build_cascade_fields) wherever a response is resolved, in front of the
  //  detector as well as beside or behind it (since 2026-11-20; see sm_cascade_response_legs_front
  //  for the truth-scene numbers) - a response without a total of its own giving its full-energy
  //  legs times the DRF curves' peak-to-total.  The flat-disk legs below remain for the flat-disk
  //  model and the element path (the line path's validation reference), where they are at least
  //  self-consistent.
  //
  //  That geometry is the DRF's STATED diameter and setback, even on a response-modeled fit whose
  //  response puts the crystal elsewhere - deliberately.  Moving the legs onto the response's own
  //  crystal at its endcap offset (tried 2026-11-01) made EVERY extended truth scene in
  //  test_CascadeSummingFit worse - the Co-60 disk at 1 cm went from 2.8% to 5.5% off the Monte-Carlo
  //  summing factor - because a flat disk at the true crystal face ignores how deep in the crystal
  //  photons interact, which a stated setback partly stands in for.  The real fix was the absolute
  //  efficiency above, not a different disk.
  (void)near_field_ratio;
  const T nf = T(1.0);

  const std::function<T(double)> eps_fep = [&]( const double energy ) -> T {
    const int j = idx_of( energy );
    if( j < 0 )
      return T(0.0);
    if( legs )
    {
      // The response's own absolute efficiency here, then the shields and air along the walk.
      T v = legs->carrier * legs->fep[j] * exp( -m_ray_partner_mu_d[j] );
      if( m_attenuateForAir )
        v *= exp( -cb.air_mu[j] * m_ray_air_dist );
      return v;
    }
    T v = nf * det_factor * cb.partner_fep_int[j] * exp( -m_ray_partner_mu_d[j] );
    if( m_attenuateForAir )
      v *= exp( -cb.air_mu[j] * m_ray_air_dist );
    return v;
  };

  const std::function<T(double)> eps_tot = [&]( const double energy ) -> T {
    const int j = idx_of( energy );
    if( j < 0 )
      return T(0.0);
    T shield_part = exp( -m_ray_partner_mu_d[j] );
    if( scatter.valid() )
      shield_part += scatter.evaluate( energy, eff_an, ad_gcm2 );
    // The held single-scatter correction here (CascadeScatterModel): a constant, so the parameter
    //  dependence stays this model's own.
    if( m_cascade_scatter_ratio && (static_cast<size_t>(j) < m_cascade_scatter_ratio->size()) )
      shield_part *= (*m_cascade_scatter_ratio)[j];
    T v = legs ? (legs->carrier * legs->tot[j] * shield_part)
               : (nf * det_factor * cb.partner_tot_int[j] * shield_part);
    if( m_attenuateForAir )
      v *= exp( -cb.air_mu[j] * m_ray_air_dist );
    return v;
  };

  // The angular correlation sees this element's detector as the uniform cone of the flat-disk
  //  solid angle `det_factor` (as the flat-disk legs do); response-based legs carry their own.
  const ceelo::DirectionMoments element_cone = legs ? legs->moments
                            : ceelo::DirectionMoments::cone( 1.0 - 2.0*scalar_of(det_factor) );
  const CascadeSummingCalc::DirectionMomentsFcn eps_moments
                = [&element_cone]( double, bool, ceelo::DirectionMoments &moments ) -> bool {
    moments = element_cone;
    return true;
  };

  // The any-deposit over full-energy efficiency at this calculator's energy, on these same legs -
  //  for the calculation log (PeakDetail::cascadeTotalToPeak); it is not part of the correction.
  const T fep_here = eps_fep( m_energy );
  if( scalar_of( fep_here ) > 0.0 )
    m_cascade_last.tot_to_peak = scalar_of( eps_tot( m_energy ) ) / scalar_of( fep_here );

  const std::vector<ceelo::AnalyticPeakResultT<T>> results
        = cb.calc->template evaluateWindows<T>( m_nuclide, m_cascade_age, window, eps_fep, eps_tot, pure_sum,
                                                eps_moments );

  if( pure_sum )
  {
    // A window holding a line of the nuclide is that line's calculator's business (its summing-in).
    if( results.empty() || results[0].found || !(scalar_of( fep_here ) > 0.0) )
      return T(0.0);
    // All of it is summing-in, for the caller that wants the parts (build_cascade_fields).
    const T ratio = results[0].pure_sum_rate / fep_here;
    if( c_in )
      *c_in = ratio;
    return ratio;
  }

  if( results.empty() || !results[0].found )
    return T(1.0);

  m_cascade_last.net = scalar_of( results[0].c_net );
  m_cascade_last.in = scalar_of( results[0].c_in );
  m_cascade_last.found = true;
  if( c_in )
    *c_in = results[0].c_in;

  return results[0].c_net;
}//cascade_correction_factor(...)


template<typename T>
void DistributedSrcCalcT<T>::set_cascade_scatter_at( const T point[3], const bool det_on_z ) const
{
  m_cascade_scatter_ratio = nullptr;
  if( !m_cascadeScatter || !m_cascade )
    return;

  double p[3] = { scalar_of(point[0]), scalar_of(point[1]), scalar_of(point[2]) };
  if( det_on_z )
  {
    // Back to the assembly frame: the same radius and polar cosine about the detector direction.
    const double r = std::sqrt( p[0]*p[0] + p[1]*p[1] + p[2]*p[2] );
    const double ct = (r > 0.0) ? (p[2]/r) : 1.0, st = std::sqrt( std::max( 0.0, 1.0 - ct*ct ) );
    double dir[3] = { scalar_of(m_detector.position[0]), scalar_of(m_detector.position[1]),
                      scalar_of(m_detector.position[2]) };
    const double dn = std::sqrt( dir[0]*dir[0] + dir[1]*dir[1] + dir[2]*dir[2] );
    for( int i = 0; i < 3; ++i )
      dir[i] /= dn;
    const int k = (std::fabs( dir[0] ) < 0.6) ? 0 : 1;
    double e[3] = { 0.0, 0.0, 0.0 };
    e[k] = 1.0;
    double perp[3] = { dir[1]*e[2] - dir[2]*e[1], dir[2]*e[0] - dir[0]*e[2], dir[0]*e[1] - dir[1]*e[0] };
    const double pn = std::sqrt( perp[0]*perp[0] + perp[1]*perp[1] + perp[2]*perp[2] );
    for( int i = 0; i < 3; ++i )
      p[i] = r*(ct*dir[i] + st*perp[i]/pn);
  }//if( det_on_z )

  if( m_cascadeScatter->layerRatios( m_materialIndex, p, m_cascade_scatter_scratch ) )
    m_cascade_scatter_ratio = &m_cascade_scatter_scratch;
}//set_cascade_scatter_at(...)


template<typename T>
const double DistributedSrcCalcT<T>::sm_ray_target_dist = 1.0e4 * PhysicalUnits::cm;


// The per-element aperture fan - the VALIDATION REFERENCE for the line path, not production.  See
//  the banner in that header for what it is and which tests keep it in step.
#include "InterSpec/VolumetricElementAperture_imp.hpp"


template<typename T>
T DistributedSrcCalcT<T>::eff_response_factor( const T &flat,
                                               const DetectorGeomT<T> &det,
                                               const T eval_point[3] ) const
{
  // #m_effResponse is the SINGLE predicate for which efficiency model is in play: a non-FlatDisk
  //  method with a null response would skip the post-integration intrinsic efficiency and be
  //  wrong by exactly that factor.  resolveVolumetricEffMethod() asserts the two agree.
  assert( (m_effMethod == ShieldingSourceFitCalc::VolumetricEffMethod::FlatDisk) == !m_effResponse );
  if( !m_effResponse )
    return flat;

  // Incidence polar angle of the element as seen from the detector: the angle between the
  //  (eval_point - det.position) ray and the detector axis (which points detector -> assembly).
  //  Only the scalar geometry enters the (frozen) near-field/off-axis correction; the 1/r^2
  //  gradient is carried by `flat`.
  const T dist = distance_imp( eval_point, det.position );
  const double dscal = scalar_of( dist );
  double cos_theta = 1.0;
  if( dscal > 0.0 )
  {
    const double rx = scalar_of(eval_point[0]) - scalar_of(det.position[0]);
    const double ry = scalar_of(eval_point[1]) - scalar_of(det.position[1]);
    const double rz = scalar_of(eval_point[2]) - scalar_of(det.position[2]);
    cos_theta = (rx*det.axis[0] + ry*det.axis[1] + rz*det.axis[2]) / dscal;
    cos_theta = std::max( -1.0, std::min( 1.0, cos_theta ) );
  }

  const double theta = std::acos( cos_theta );
  const double dist_cm = dscal / PhysicalUnits::cm;
  // `dist_cm` is from the DETECTOR FACE; the position is formed face-referenced, as everywhere
  //  in InterSpec (CeeLoUtils::sourcePositionFromFace), not through the descriptor's own
  //  reference point.
  const ceelo::EffResult res = m_effResponse->eps_fep_at( m_energy,
                CeeLoUtils::sourcePositionFromFace( m_effResponse->descriptor, theta, 0.0, dist_cm ) );

  // value == res.value exactly (for T=double, flat*(res.value/flat)); for Jet the derivative is the
  //  frozen ratio times the exact 1/r^2 gradient in `flat`.
  const double flat_scalar = scalar_of( flat );
  const double ratio = (flat_scalar > 0.0) ? (res.value / flat_scalar) : 0.0;
  return flat * ratio;
}//eff_response_factor(...)


template<typename T>
T DistributedSrcCalcT<T>::eval_spherical( const double xx[], const int ndim ) const
{
  using namespace std;
  using namespace ceres;

  assert( m_geometry == GeometryType::Spherical );
  assert( m_materialIndex < m_shells.size() );
  assert( m_shells[m_materialIndex].type == ShellType::Material );
  assert( (ndim == 2) || (ndim == 3) );

  const double pi = PhysicalUnits::pi;

  // The sphere shells are rotation-invariant, and (while the detector response
  //  is isotropic - see #detector_response_is_isotropic) only the line-of-sight
  //  distance to the detector matters, so we work in a frame rotated such that
  //  the detector lies on the +z axis at its true distance.
  static_assert( detector_response_is_isotropic(),
                 "Off-axis spheres need general 3D treatment once the detector response is angular" );
  const T obs_dist = sqrt( m_detector.position[0]*m_detector.position[0]
                           + m_detector.position[1]*m_detector.position[1]
                           + m_detector.position[2]*m_detector.position[2] );

  // ...but the PER-RAY branch below queries an ANGULAR response (build_element_aperture takes an
  //  incidence cosine, and the CeeLo response is tabulated in it), so for a calculator that carries
  //  one the shortcut's premise fails: the rotation carries `m_detector.axis` along unchanged, which
  //  puts the crystal FACE-ON to the source centre whatever the real lateral offset.  Measured
  //  against the line path, which traces from the real hull at the real position
  //  (OffAxisSphereResponseRotationProbe, test_VolumetricLinePath.cpp): a 1 cm water sphere at 4 cm
  //  reads 0.98/1.02 of the truth at a 1.5 cm offset, 0.94/1.05 at 2.5 cm and 0.82/1.11 at 4 cm
  //  (60 / 661.7 keV) - the sign flips with energy because an oblique path through the crystal is a
  //  SHORTER full-energy depth at 60 keV and a LONGER one at 662.  On axis the two paths agree to
  //  0.15% at every offset, so it is purely this.
  //  NOT a production defect: production runs the line path whenever a response is attached, and
  //  flat-disk (m_effResponse null) really is isotropic, so the shortcut is exact there.  It matters
  //  because this function is the VALIDATION REFERENCE: an off-axis sphere with a response attached
  //  is a configuration this function CANNOT arbitrate, so a line-vs-element comparison there is
  //  measuring the shortcut, not the line path.  Deliberately not an assert - the two tests that
  //  reach this configuration exist to MEASURE it, and an assert they had to violate would only
  //  abort a developer's Debug build.

  const T source_inner_rad = (m_materialIndex > 0) ? m_shells[m_materialIndex-1].dims[0] : T(0.0);
  const T source_outer_rad = m_shells[m_materialIndex].dims[0];

  //integration coordinates go from 0 to one, so we have to scale the variables
  //r:     goes from source inner radius to outer radius
  //theta: goes from 0 to pi
  //phi:   goes from 0 to 2pi (or is fixed for the 2D azimuthal-symmetry case)
  const double max_theta = pi;
  const double max_phi = 2.0 * pi;

  const double x_r = xx[0];
  const double x_theta = xx[1];
  const double x_phi = (ndim < 3) ? 0.5 : xx[2];

  const T r = source_inner_rad + x_r * (source_outer_rad - source_inner_rad);
  const double theta = x_theta * max_theta;
  const double phi = x_phi * max_phi;

  const T j = (source_outer_rad - source_inner_rad) * max_theta * max_phi;
  const T dV = j * r * r * std::sin(theta);

  T source_point[3];
  source_point[0] = r * std::sin( theta ) * std::cos( phi );
  source_point[1] = r * std::sin( theta ) * std::sin( phi );
  source_point[2] = r * std::cos( theta );

  // Save the source location since 'source_point' will get modified.
  const T x = source_point[0], y = source_point[1], z = source_point[2];

  T trans(0.0);

  reset_ray_accumulators();

  // Optical depth from the emission point along an ARBITRARY direction (toward `target`), for the
  //  per-ray kernel below.  Concentric spheres make this the simplest of the geometries: with the
  //  emission point p at |p| = r and a unit direction w, the exit distance through a shell of radius
  //  R is -(p.w) + sqrt((p.w)^2 + R^2 - r^2), and the ray dips inside an inner shell exactly when it
  //  is heading inward with an impact parameter below that shell's radius, giving a chord of
  //  2*sqrt((p.w)^2 + R^2 - r^2).  Shell l's OWN material path is its chord minus the next-inner
  //  one's, the same nested subtraction eval_cylinder and eval_rect do.
  //
  //  This is DELIBERATELY a second walk, next to the centre-ray one below rather than replacing it.
  //  The centre-ray walk is written in the rotated frame that puts the detector on +z, and its
  //  single-source-shell branch factors the radius out of the discriminant
  //  (sphere_exit_distance_scaled) so that value and derivative stay finite as the radius vanishes -
  //  behaviour that TShieldingDimLimit pins and that the flat-disk goldens record bit-for-bit.  A
  //  general direction cannot use that frame, and flat-disk must not move, so the two coexist.  They
  //  are kept in step by the FAR-FIELD rows of LineVsElementSphericalSource: as the aperture
  //  collapses onto the centre direction the per-ray mean must reproduce the centre-ray attenuation,
  //  and those rows agree to 0.05%.
  //
  //  Only the centre ray fills the scratch accumulators (cascade partner mu*d, effective AN/AD), as
  //  in the other geometries - they describe "the" shielding, and letting every aperture ray
  //  accumulate into them would multiply them by the ray count.
  const auto optical_depth_along = [&]( const T target[3] ) -> T
  {
    // The EMISSION point.  `source_point` is walked forward to the outermost exit by the centre-ray
    //  block below and is long gone by the time the aperture rays run, so this reads the saved
    //  copy - the same trap eval_rect's ray-local exit point exists to avoid.
    const T p[3] = { x, y, z };

    T w[3] = { target[0] - p[0], target[1] - p[1], target[2] - p[2] };
    const T wlen = sqrt( w[0]*w[0] + w[1]*w[1] + w[2]*w[2] );
    for( int i = 0; i < 3; ++i )
      w[i] = w[i] / wlen;

    const T pw = p[0]*w[0] + p[1]*w[1] + p[2]*w[2];
    const T p2 = p[0]*p[0] + p[1]*p[1] + p[2]*p[2];
    const bool inward = (scalar_of(pw) < 0.0);

    T tau( 0.0 );

    // Inner shells, innermost first: crossed only when the ray actually dips inside them.
    T chord_inner( 0.0 );
    for( size_t l = 0; l < m_materialIndex; ++l )
    {
      const ShellInfo &shell = m_shells[l];
      const T disc = pw*pw + shell.dims[0]*shell.dims[0] - p2;
      if( !inward || (scalar_of(disc) <= 0.0) )
        continue;

      switch( shell.type )
      {
        case ShellType::Material:
        {
          const T chord = T(2.0)*sqrt( disc );
          tau += shell.fep_trans_len_coef * (chord - chord_inner);
          chord_inner = chord;
          break;
        }//case ShellType::Material:

        case ShellType::Generic:
          tau += shell.fep_trans_len_coef;
          break;
      }//switch( type )
    }//for( inner shells )

    // The source shell: out to its own surface, less whatever the core took.
    const T r_src = m_shells[m_materialIndex].dims[0];
    T t_prev;
    if( m_materialIndex == 0 )
    {
      // A single source shell from the origin has p = r_src*q, with the radius-free q = x_r*dir, so
      //  factor r_src out of the radical as sphere_exit_distance_scaled does for the centre ray:
      //  the direct form below is sqrt(0) as the radius vanishes, whose Jet lane is 0/0.
      const double st = std::sin( theta );
      const double q[3] = { x_r*st*std::cos(phi), x_r*st*std::sin(phi), x_r*std::cos(theta) };
      const T qw = q[0]*w[0] + q[1]*w[1] + q[2]*w[2];
      const T G = qw*qw + T(1.0 - x_r*x_r);
      t_prev = (scalar_of(G) > 0.0) ? (r_src * (sqrt( G ) - qw)) : T(0.0);
    }else
    {
      t_prev = -pw + sqrt( pw*pw + r_src*r_src - p2 );
    }
    tau += m_shells[m_materialIndex].fep_trans_len_coef * (t_prev - chord_inner);

    // Outer shells: each contributes the segment between its surface and the one below it.
    for( size_t l = m_materialIndex + 1; l < m_shells.size(); ++l )
    {
      const ShellInfo &shell = m_shells[l];
      switch( shell.type )
      {
        case ShellType::Material:
        {
          const T t = -pw + sqrt( pw*pw + shell.dims[0]*shell.dims[0] - p2 );
          tau += shell.fep_trans_len_coef * (t - t_prev);
          t_prev = t;
          break;
        }//case ShellType::Material:

        case ShellType::Generic:
          tau += shell.fep_trans_len_coef;
          break;
      }//switch( type )
    }//for( outer shells )

    return tau;
  };//optical_depth_along

  {//begin code-block to compute distance through source
    T exit_point[3];
    const T srcRad = m_shells[m_materialIndex].dims[0];
    const T srcTransCoef = m_shells[m_materialIndex].fep_trans_len_coef;

    T dist_in_src;
    if( m_materialIndex == 0 )
    {
      // Single source shell from the origin: source = x_r*srcRad*dir, so the radius-free normalized
      //  source q = x_r*dir lets sphere_exit_distance_scaled factor srcRad out of the discriminant -
      //  value+derivative stay finite as srcRad -> 0 (variant-2 zero-thickness limit).
      const double st = std::sin(theta);
      const T q_src[3] = { T(x_r*st*std::cos(phi)), T(x_r*st*std::sin(phi)), T(x_r*std::cos(theta)) };
      dist_in_src = sphere_exit_distance_scaled( q_src, exit_point, srcRad, obs_dist );
    }else
    {
      dist_in_src = exit_point_of_sphere_z_imp( source_point, exit_point, srcRad, obs_dist );
    }

    T min_rad(0.0);
    bool needShellCompute = false;
    T inner_shell_point[3] = { T(0.0), T(0.0), T(0.0) };

    if( m_materialIndex > 0 )
    {
      exit_point_of_sphere_z_imp( source_point, inner_shell_point, srcRad, obs_dist, false );

      //Take advantage of symmetry: move the position halfway between the positive and negative
      //  exit points, then check if this point is both in a sub shell, and closer to the
      //  detector than the source point.
      inner_shell_point[0] = 0.5*(inner_shell_point[0] + exit_point[0]);
      inner_shell_point[1] = 0.5*(inner_shell_point[1] + exit_point[1]);
      inner_shell_point[2] = 0.5*(inner_shell_point[2] + exit_point[2]);
      min_rad = sqrt( inner_shell_point[0]*inner_shell_point[0]
                      + inner_shell_point[1]*inner_shell_point[1]
                      + inner_shell_point[2]*inner_shell_point[2] );

      const T subrad = m_shells[m_materialIndex-1].dims[0];
      needShellCompute = ( (min_rad < subrad) && (inner_shell_point[2] > source_point[2]) );
    }//if( m_materialIndex > 0 )

    if( needShellCompute )
    {
      T original_point[3] = { source_point[0], source_point[1], source_point[2] };
      source_point[0] = inner_shell_point[0];
      source_point[1] = inner_shell_point[1];
      source_point[2] = inner_shell_point[2];

      //Calc how far from the gammas original position it was, to the first inner shell it hit
      const T innerRad = m_shells[m_materialIndex-1].dims[0];
      exit_point_of_sphere_z_imp( source_point, exit_point, innerRad, obs_dist, false );
      T srcDist2(0.0);
      for( int i = 0; i < 3; ++i )
      {
        const T diff = exit_point[i] - original_point[i];
        srcDist2 += diff*diff;
      }//for( int i = 0; i < 3; ++i )
      // A source point ON the inner shell's surface (every point of a zero-thickness source shell)
      //  enters the core where it starts: a zero path, whose sqrt(0) Jet lane would be 0/0 - so take
      //  it directly, as for the air path below.
      const T src_shell_dist = (scalar_of(srcDist2) > 0.0) ? sqrt(srcDist2) : T(0.0);
      trans += (srcTransCoef * src_shell_dist);
      record_path( m_shells[m_materialIndex], src_shell_dist );

      //find inner most sphere the ray passes through
      size_t start_index = 0;
      while( (start_index < m_shells.size()) && (m_shells[start_index].dims[0] < min_rad) )
        ++start_index;

      assert( m_materialIndex != 0 );
      assert( start_index < m_materialIndex );
      assert( start_index < m_shells.size() );

      if( start_index == m_shells.size() )
        throw std::runtime_error( "Logic error 1 in DistributedSrcCalcT::eval_spherical(...)" );
      if( start_index >= m_materialIndex )
        throw std::runtime_error( "Logic error 2 in DistributedSrcCalcT::eval_spherical(...)" );
      if( m_materialIndex == 0 )
        throw std::runtime_error( "Logic error 3 in DistributedSrcCalcT::eval_spherical(...)" );

      //calc distance it travels through the inner spheres
      for( size_t index = start_index; index <= m_materialIndex; ++index )
      {
        const ShellInfo &shell = m_shells[index];

        switch( shell.type )
        {
          case ShellType::Material:
          {
            const T shellRad = shell.dims[0];
            T dist = exit_point_of_sphere_z_imp( source_point, source_point, shellRad, obs_dist );
            if( index != m_materialIndex )
              dist = 2.0*dist;

            trans += (shell.fep_trans_len_coef * dist);
            record_path( shell, dist );
            break;
          }//case ShellType::Material:

          case ShellType::Generic:
          {
            trans += shell.fep_trans_len_coef;
            record_generic( shell );
            break;
          }//case ShellType::Generic:
        }//switch( type )
      }//for( loop over shells the ray dips into )
    }else
    {
      source_point[0] = exit_point[0];
      source_point[1] = exit_point[1];
      source_point[2] = exit_point[2];
      trans += (srcTransCoef * dist_in_src);
      record_path( m_shells[m_materialIndex], dist_in_src );
    }//if( line actually goes into child sphere ) / else
  }//end codeblock to compute distance through source

  for( size_t i = m_materialIndex+1; i < m_shells.size(); ++i )
  {
    const ShellInfo &shell = m_shells[i];

    switch( shell.type )
    {
      case ShellType::Material:
      {
        const T dist_in_sphere = exit_point_of_sphere_z_imp( source_point, source_point,
                                                             shell.dims[0], obs_dist );
        trans += (shell.fep_trans_len_coef * dist_in_sphere);
        record_path( shell, dist_in_sphere );
        break;
      }//case ShellType::Material:

      case ShellType::Generic:
      {
        trans += shell.fep_trans_len_coef;
        record_generic( shell );
        break;
      }//case ShellType::Generic:
    }//switch( type )
  }//for( loop over shells outside the source )

  trans = exp( -trans );

  // Everything that multiplies `trans` and is COMMON to every aperture ray, kept separately so the
  //  per-ray kernel below can rebuild from it instead of dividing exp(-centre_tau) back out (0/0
  //  once the centre ray is deeply attenuated) - see the same note in eval_cylinder.
  T common_factors( 1.0 );

  if( m_attenuateForAir )
  {
    // source_point is now the exit point on the last of the shielding, and the (rotated)
    //  detector is at {0,0,obs_dist}.  DELIBERATELY the centre ray: the aperture rays carry no
    //  element->detector distance of their own, and the spread of the air path across the aperture
    //  is negligible next to the source and shield attenuation (as in eval_rect).
    const T dx = -source_point[0];
    const T dy = -source_point[1];
    const T dz = source_point[2] - obs_dist;

    // The last shielding exit can land on the detector (source-shell radius -> observation distance),
    //  making the air path length exactly zero; sqrt(0) is a finite value but its Jet lane is 0/0.  A
    //  zero air path is unit transmission, so take it directly with a zeroed lane.  Same class as the
    //  un-guard in sphere_exit_distance_scaled.
    const T air_arg = dx*dx + dy*dy + dz*dz;
    const T air_dist = (scalar_of(air_arg) == 0.0) ? T(0.0) : sqrt( air_arg );

    const T air_atten = exp( -m_airTransLenCoef * air_dist );
    trans *= air_atten;
    common_factors *= air_atten;

    if( m_cascade )
      m_ray_air_dist = air_dist;
  }//if( m_attenuateForAir )

  if( m_isInSituExponential )
  {
    assert( m_inSituRelaxationLength > 0.0 );
    const T in_situ = exp( -(source_outer_rad - r) / m_inSituRelaxationLength );
    trans *= in_situ;
    common_factors *= in_situ;
  }

  {// begin apply detector response
    DetectorGeomT<T> rotated_det = m_detector;
    rotated_det.position[0] = T(0.0);
    rotated_det.position[1] = T(0.0);
    rotated_det.position[2] = obs_dist;

    const T eval_point[3] = { x, y, z };
    const T det_factor = detector_response_factor( rotated_det, eval_point );
    double near_field_ratio = 1.0;   //flat-disk: cascade legs keep the plain solid angle

    if( !m_effResponse )
    {
      // Legacy flat-disk: one centre ray, geometric solid angle, intrinsic efficiency folded in
      //  after the integration.  Bit-for-bit what this function has always returned.
      trans *= eff_response_factor( det_factor, rotated_det, eval_point );
    }else
    {
      // ---- VALIDATION REFERENCE, not production: the per-element aperture fan ----------------
      //  (see VolumetricElementAperture_imp.hpp and the derivation in eval_cylinder).  The centre
      //  ray asked "what fraction of photons leaving along the line to the detector centre
      //  survive?", which is wrong wherever the exit directions fan out - and for a sphere at
      //  contact it was wrong by up to a factor of two: measured against the line path
      //  (LineVsElementSphericalSource), a solid steel sphere at contact came out 52% BELOW it at
      //  60 keV and 19% below at 662 keV, a hollow one 37%/13%, water 6.6%/3.3%.  Each aperture ray
      //  now carries its own attenuation through the concentric shells.
      const double dist_scalar = scalar_of( distance_imp( eval_point, rotated_det.position ) );
      const double flat_scalar = scalar_of( det_factor );

      if( (dist_scalar > 0.0) && (flat_scalar > 0.0) )
      {
        double to_det[3] = { scalar_of(rotated_det.position[0]) - scalar_of(eval_point[0]),
                             scalar_of(rotated_det.position[1]) - scalar_of(eval_point[1]),
                             scalar_of(rotated_det.position[2]) - scalar_of(eval_point[2]) };
        for( int k = 0; k < 3; ++k )
          to_det[k] /= dist_scalar;

        // Incidence cosine, measured the same way eff_response_factor measures it.  The rotated
        //  frame puts the detector on +z, and its axis (detector -> assembly) is unchanged by that
        //  rotation, so m_detector.axis is the right one to measure against here.
        double cos_theta = -(to_det[0]*rotated_det.axis[0] + to_det[1]*rotated_det.axis[1]
                             + to_det[2]*rotated_det.axis[2]);
        cos_theta = std::max( -1.0, std::min( 1.0, cos_theta ) );

        const ElementAperture ap = build_element_aperture( *m_effResponse, m_energy, dist_scalar,
                                                           cos_theta, to_det, rotated_det.axis,
                                                           m_effNumRays );

        T kernel( 0.0 );
        for( size_t i = 0; i < ap.weights.size(); ++i )
        {
          const T ray_target[3] = { eval_point[0] + T(ap.dirs[i][0] * sm_ray_target_dist),
                                    eval_point[1] + T(ap.dirs[i][1] * sm_ray_target_dist),
                                    eval_point[2] + T(ap.dirs[i][2] * sm_ray_target_dist) };
          kernel += T(ap.weights[i]) * exp( -optical_depth_along( ray_target ) );
        }//for( loop over aperture rays )

        double sum_w = 0.0;
        for( const double w : ap.weights )
          sum_w += w;

        const double R0 = (ap.prefactor * sum_w) / flat_scalar;
        near_field_ratio = R0;   //hand the primary's near-field correction to the cascade legs

        const T mean_trans = (sum_w > 0.0) ? (kernel / T(sum_w)) : T(0.0);
        trans = common_factors * det_factor * T(R0) * mean_trans;
      }else
      {
        // Degenerate element (sits at the detector point, or a non-positive solid angle).  Keep the
        //  primary and the cascade legs on the SAME response model.
        const T eff_factor = eff_response_factor( det_factor, rotated_det, eval_point );
        trans *= eff_factor;
        near_field_ratio = (flat_scalar > 0.0) ? (scalar_of(eff_factor)/flat_scalar) : 1.0;
      }
    }//if( flat-disk ) / else

    if( m_cascade )
    {
      set_cascade_scatter_at( eval_point, true );
      trans *= cascade_correction_factor( det_factor, near_field_ratio );
    }
  }// end apply detector response

  if( m_normalizeByVolume )
  {
    // Variant 2: return trans*(dV/N) with the vanishing source dimension cancelled.
    //  vol = (4/3)pi(R_o^3 - R_i^3); norm = 4pi*R_o^3*h_sph(R_o/L) (single shell).
    T w;
    if( m_isInSituExponential )
    {
      // Per unit EMITTING AREA (the contract at GammaInteractionCalc::TraceActivityType): the
      //  sphere's is its whole surface 4 pi R_o^2, so dV * 4 pi R_o^2 / (4 pi R_o^3 h_sph) - the
      //  R_o^3 that cancelled the r^2 dr Jacobian leaves one power of R_o here.
      const T u = source_outer_rad / T(m_inSituRelaxationLength);
      w = T(2.0*pi*pi*x_r*x_r*std::sin(theta)) * source_outer_rad * source_outer_rad
          / sphere_exp_norm_factor( u );
    }else if( m_materialIndex == 0 )
    {
      w = T(1.5*pi*x_r*x_r*std::sin(theta));   // single shell: dV/vol, R_o^3 cancelled
    }else
    {
      const T Ri = source_inner_rad, Ro = source_outer_rad;
      w = (T(1.5*pi*std::sin(theta)) * (r*r)) / (Ro*Ro + Ro*Ri + Ri*Ri);
    }

    const T result = trans * w;
    // A single non-finite node (value or any ceres::Jet derivative lane) poisons the whole integral
    //  and its Jacobian column - the far-start self-atten NaN the un-guard in
    //  sphere_exit_distance_scaled (and the air-path guard above) address.
    assert( all_finite_lanes( result ) );
    return result;
  }//if( m_normalizeByVolume )

  const T result = trans * dV;
  assert( all_finite_lanes( result ) );
  return result;
}//eval_spherical(...)


template<typename T>
T DistributedSrcCalcT<T>::eval_cylinder( const double xx[], const int ndim ) const
{
  using namespace std;
  using namespace ceres;

  assert( m_materialIndex < m_shells.size() );
  assert( (m_geometry == GeometryType::CylinderSideOn)
          || (m_geometry == GeometryType::CylinderEndOn) );
  assert( m_shells[m_materialIndex].type == ShellType::Material );
  assert( ((m_geometry == GeometryType::CylinderEndOn) && ((ndim == 2) || (ndim == 3)))
         || ((m_geometry == GeometryType::CylinderSideOn) && (ndim == 3)) );

  const T source_outer_rad = m_shells[m_materialIndex].dims[0];
  const T source_half_z = m_shells[m_materialIndex].dims[1];
  const T total_height = 2.0 * source_half_z;
  const T trans_len_coef = m_shells[m_materialIndex].fep_trans_len_coef;

  //integration coordinates go from 0 to one for each dimension:
  //  r:     goes from cylindrical inner radius, to outer radius
  //  theta: goes from 0 to 2pi
  //  z:     goes from the negative half-height to positive half-height
  const double max_theta = 2.0 * PhysicalUnits::pi;

  const double theta = ((ndim==3) ? xx[1] : 0.0) * max_theta;

  T r, z, j;
  if( m_has_subdomain )
  {
    const T r_width = m_subdomain_hi[0] - m_subdomain_lo[0];
    const T z_width = m_subdomain_hi[1] - m_subdomain_lo[1];
    r = m_subdomain_lo[0] + xx[0] * r_width;
    z = m_subdomain_lo[1] + xx[((ndim==3) ? 2 : 1)] * z_width;
    j = r_width * max_theta * z_width;
  }else
  {
    r = xx[0] * source_outer_rad;
    z = total_height * (xx[((ndim==3) ? 2 : 1)] - 0.5);
    j = source_outer_rad * max_theta * total_height;
  }//if( m_has_subdomain ) / else

  // If point to evaluate is within inner-cylinder, set the source term to zero and return.
  //  (sub-domain integrations never land in the inner volume, except possibly exactly on
  //   its boundary from floating-point rounding)
  if( m_materialIndex > 0 )
  {
    const ShellInfo &inner = m_shells[m_materialIndex-1];

    if( (r < inner.dims[0]) && (abs(z) < inner.dims[1]) )
      return T(0.0);
  }//if( m_materialIndex > 0 )

  const T dV = j * r;

  const T eval_point[3] = { r * std::cos(theta), r * std::sin(theta), z };
  const T detector_pos[3] = { m_detector.position[0], m_detector.position[1], m_detector.position[2] };

  T exit_point[3];

  // Optical depth (sum of mu_l * chord_l) from `eval_point` toward `target`, through the inner
  //  shells, the source shell, and the outer shielding.  Factored out of the single centre-ray walk
  //  it used to be so the per-ray path below can call it once per aperture ray.
  //
  //  `record` gates the per-ray scratch accumulators (effective AN/AD, cascade partner mu*d).  Only
  //  the centre ray feeds those: they describe "the" shielding for diagnostics and for the cascade
  //  correction, which is still a centre-ray quantity.  Letting every aperture ray accumulate into
  //  them would silently multiply them by the ray count.
  //
  //  `exit_out` receives the point where the ray leaves the outermost material shell, for the air
  //  gap; only the centre ray needs it.
  const auto optical_depth_toward = [&]( const T target[3], const bool record,
                                         T exit_out[3] ) -> T
  {
  T dist_in_cyl;
  if( m_materialIndex == 0 )
  {
    // Single source shell: source xy = xx[0]*source_outer_rad*(cos,sin), so the radius-free
    //  normalized source s_xy = xx[0]*(cos,sin) lets cylinder_source_exit_scaled factor the radius
    //  out of the curved-side discriminant and keep the half-length linear - finite value+derivative
    //  as either source dimension -> 0 (variant-2 zero-thickness limit).
    const T s_xy[2] = { T(xx[0]*std::cos(theta)), T(xx[0]*std::sin(theta)) };
    dist_in_cyl = cylinder_source_exit_scaled( s_xy, z, source_outer_rad, source_half_z,
                                               target, exit_point );
  }else
  {
    dist_in_cyl = cylinder_line_intersection_imp( source_outer_rad, source_half_z, eval_point,
                                              target, CylExitDir::TowardDetector, exit_point );
  }

  T tau(0.0);

  if( record )
    reset_ray_accumulators();

  // Do transport through inner cylinders, and also subtract off that distance through source
  //  cylinder
  T inner_distance(0.0);
  for( size_t i = 0; i < m_materialIndex; ++i )
  {
    const ShellInfo &shell = m_shells[i];

    T local_exit_point[3];
    const T dist_to_exit = cylinder_line_intersection_imp( shell.dims[0], shell.dims[1], eval_point,
                                      target, CylExitDir::TowardDetector, local_exit_point );

    if( dist_to_exit <= 0.0 ) //Line doesnt intersect cylinder
      continue;

    T local_enter_point[3];
    const T dist_to_enter = cylinder_line_intersection_imp( shell.dims[0], shell.dims[1], eval_point,
                                   target, CylExitDir::AwayFromDetector, local_enter_point );

    const T local_distance = dist_to_exit - dist_to_enter;

    switch( shell.type )
    {
      case ShellType::Material:
        tau += (shell.fep_trans_len_coef * (local_distance - inner_distance));
        if( record )
          record_path( shell, local_distance - inner_distance );
        break;

      case ShellType::Generic:
        tau += shell.fep_trans_len_coef;
        if( record )
          record_generic( shell );
        break;
    }//switch( type )

    inner_distance = local_distance;
  }//for( size_t i = 0; i < m_materialIndex; ++i )

  tau += (trans_len_coef * (dist_in_cyl - inner_distance));
  if( record )
    record_path( m_shells[m_materialIndex], dist_in_cyl - inner_distance );

  // Do transport through outer cylinders
  for( size_t i = m_materialIndex + 1; i < m_shells.size(); ++i )
  {
    const ShellInfo &shell = m_shells[i];

    switch( shell.type )
    {
      case ShellType::Generic:
      {
        tau += shell.fep_trans_len_coef;
        if( record )
          record_generic( shell );
        break;
      }//case ShellType::Generic:

      case ShellType::Material:
      {
        T outer_exit_point[3];
        const T dist_in_shield = cylinder_line_intersection_imp( shell.dims[0], shell.dims[1],
                                                                 exit_point, target,
                                                                 CylExitDir::TowardDetector, outer_exit_point );

        tau += (shell.fep_trans_len_coef * dist_in_shield);
        if( record )
          record_path( shell, dist_in_shield );

        exit_point[0] = outer_exit_point[0];
        exit_point[1] = outer_exit_point[1];
        exit_point[2] = outer_exit_point[2];

        break;
      }//case ShellType::Material:
    }//switch( type )
  }//for( loop over outer shielding )

    if( exit_out )
    {
      exit_out[0] = exit_point[0];
      exit_out[1] = exit_point[1];
      exit_out[2] = exit_point[2];
    }

    return tau;
  };//optical_depth_toward

  T centre_exit[3];
  const T centre_tau = optical_depth_toward( detector_pos, true, centre_exit );

  T trans = exp( -centre_tau );

  // Everything that multiplies `trans` and is COMMON to every aperture ray (air, the in-situ depth
  //  weight) is accumulated here as well.  The per-ray kernel below replaces the centre-ray
  //  attenuation, and it used to recover these by dividing `trans` back by exp(-centre_tau) - which
  //  is 0/0 = NaN once centre_tau exceeds ~709 and exp() underflows, and loses precision well
  //  before that.  Deep corner elements in a dense box reach that regime.  Carrying the factors
  //  forward directly is exactly equal in value and cannot underflow.
  T common_factors( 1.0 );

  if( m_attenuateForAir )
  {
    const T air_dist = distance_imp( centre_exit, detector_pos );

    const T air_atten = exp( -m_airTransLenCoef * air_dist );
    trans *= air_atten;
    common_factors *= air_atten;

    if( m_cascade )
      m_ray_air_dist = air_dist;
  }//if( m_attenuateForAir )

  if( m_isInSituExponential )
  {
    assert( m_inSituRelaxationLength > 0.0 );
    const T in_situ = (m_geometry == GeometryType::CylinderSideOn)
                        ? exp( -(source_outer_rad - r) / m_inSituRelaxationLength )
                        : exp( -(source_half_z - z) / m_inSituRelaxationLength );
    trans *= in_situ;
    common_factors *= in_situ;
  }//if( m_isInSituExponential )

  // Finally the detector response.
  {
    const T det_factor = detector_response_factor( m_detector, eval_point );
    double near_field_ratio = 1.0;   //flat-disk: cascade legs keep the plain solid angle

    if( !m_effResponse )
    {
      // Legacy flat-disk: one centre ray, geometric solid angle, intrinsic efficiency folded in
      //  after the integration.
      trans *= eff_response_factor( det_factor, m_detector, eval_point );
    }else
    {
      // ---- VALIDATION REFERENCE, not production: the per-element aperture fan ----------------
      //  (see VolumetricElementAperture_imp.hpp).  Production integrates a source with a response
      //  on the LINE path; this branch runs only under sm_volumetric_integrator_override == Element
      //  and in the tests that cross-check the two quadratures.
      //
      // Per-ray extended-source kernel.  The centre-ray `trans` above answered "what fraction of
      //  photons leaving along the line to the detector centre survive?"; that is wrong whenever
      //  the exit directions fan out, because at depth the path length varies steeply with
      //  direction.  Here each aperture ray carries its own attenuation:
      //
      //      eps = prefactor * sum_i w_i * exp(-tau_i)
      //
      //  with w_i and prefactor from the response (parameter-free for a fixed quadrature) and
      //  tau_i traced through InterSpec's own geometry in T, so the attenuation - which is where
      //  the fit parameters actually live - keeps an exact derivative.
      //
      //  The `det_factor / scalar` ratio is not cosmetic: it carries the exact 1/r^2 Jacobian of
      //  the element position, which the (frozen, scalar) w_i cannot.  See eff_response_factor.
      //
      //  Factored, the composition is
      //
      //      contribution = flat_T * R(d, cos_theta) * < exp(-tau) >_w
      //
      //  where R = prefactor*sum(w_i)/flat is the near-field/off-axis correction to the plain
      //  solid angle.  `flat_T` and `< exp(-tau) >_w` are exact in T; R is built from a scalar
      //  quadrature and is frozen, so the autodiff gradient omits dR/d(dims).
      //
      //  KNOWN LIMITATION, measured rather than assumed - PerRayGradientVsFiniteDifference
      //  finite-differences the model against the Jet gradient at contact:
      //    - d/d(shield thickness): agrees to ~1e-7 relative.  Shield thickness does not move the
      //      elements, so R is genuinely constant and the gradient is exact.
      //    - d/d(source radius): 7.3% at 60 keV, 5.9% at 122 keV, 2.2% at 662 keV, against a
      //      finite difference verified converged over steps spanning 1e-5..3e-2 of the radius.
      //      Sign is always right, so a dimension fit converges, but dimension uncertainties are
      //      optimistic.  (Quote these only against the swept FD - a single small step measures
      //      the per-element quadrature noise, not the derivative.)
      //
      //  Expanding R to first order in (d, cos_theta) by finite differences was tried and made
      //  things WORSE at 122/662 keV (to 7.2%/6.0%), at both 1e-4 and 5e-2 relative steps: ray
      //  membership in the aperture changes discretely as the silhouette moves, so R is a
      //  staircase in position and no step size gives a trustworthy slope.  The root cause is the
      //  quadrature's discontinuity (see the n_rays/adaptive-integrator work), so the fix is to
      //  make the aperture weights continuous - or T-valued - not to difference them.
      const double dist_scalar = scalar_of( distance_imp( eval_point, m_detector.position ) );
      const double flat_scalar = scalar_of( det_factor );

      if( (dist_scalar > 0.0) && (flat_scalar > 0.0) )
      {
        double to_det[3] = { scalar_of(m_detector.position[0]) - scalar_of(eval_point[0]),
                             scalar_of(m_detector.position[1]) - scalar_of(eval_point[1]),
                             scalar_of(m_detector.position[2]) - scalar_of(eval_point[2]) };
        for( int k = 0; k < 3; ++k )
          to_det[k] /= dist_scalar;

        // Incidence cosine, measured the same way eff_response_factor measures it.
        double cos_theta = -(to_det[0]*m_detector.axis[0] + to_det[1]*m_detector.axis[1]
                             + to_det[2]*m_detector.axis[2]);
        cos_theta = std::max( -1.0, std::min( 1.0, cos_theta ) );

        const ElementAperture ap = build_element_aperture( *m_effResponse, m_energy, dist_scalar,
                                                           cos_theta, to_det, m_detector.axis,
                                                           m_effNumRays );

        T kernel(0.0);
        for( size_t i = 0; i < ap.weights.size(); ++i )
        {
          // A point far enough along the ray that the shell walk's "toward the target" tests pick
          //  the correct exit; only the direction matters.
          const T ray_target[3] = { eval_point[0] + T(ap.dirs[i][0] * sm_ray_target_dist),
                                    eval_point[1] + T(ap.dirs[i][1] * sm_ray_target_dist),
                                    eval_point[2] + T(ap.dirs[i][2] * sm_ray_target_dist) };

          kernel += T(ap.weights[i]) * exp( -optical_depth_toward( ray_target, false, nullptr ) );
        }//for( loop over aperture rays )

        // Sum of the (frozen) weights: the normalizer that turns `kernel` into the
        //  attenuation-weighted mean transmission.
        double sum_w = 0.0;
        for( const double w : ap.weights )
          sum_w += w;

        // R at the scalar element position.
        const double R0 = (ap.prefactor * sum_w) / flat_scalar;
        near_field_ratio = R0;   //hand the primary's near-field correction to the cascade legs

        // `trans` currently holds the CENTRE-ray attenuation times the common factors; the per-ray
        //  kernel REPLACES the centre-ray attenuation, so rebuild from `common_factors` rather than
        //  dividing exp(-centre_tau) back out (which underflows to 0/0 for a deeply attenuated
        //  element - see where common_factors is declared).
        const T mean_trans = (sum_w > 0.0) ? (kernel / T(sum_w)) : T(0.0);
        trans = common_factors * det_factor * T(R0) * mean_trans;
      }else
      {
        // Degenerate element (sits at the detector point, or a non-positive solid angle).  Keep
        //  the primary and the cascade legs on the SAME response model - leaving near_field_ratio
        //  at 1.0 while applying a non-unit factor to the primary would have them disagree.
        const T eff_factor = eff_response_factor( det_factor, m_detector, eval_point );
        trans *= eff_factor;
        near_field_ratio = (flat_scalar > 0.0) ? (scalar_of(eff_factor)/flat_scalar) : 1.0;
      }
    }//if( flat-disk ) / else

    if( m_cascade )
    {
      set_cascade_scatter_at( eval_point, false );
      trans *= cascade_correction_factor( det_factor, near_field_ratio );
    }
  }

  if( m_normalizeByVolume )
  {
    // Variant 2: dV/vol (TotalActivity) or dV/norm (in-situ exponential, single shell).
    //  vol = 2pi(R_o^2 L_o - R_i^2 L_i).
    const T Ro = source_outer_rad;
    const T Lo = source_half_z;
    T w;
    if( m_isInSituExponential )
    {
      const T L = T(m_inSituRelaxationLength);
      if( m_geometry == GeometryType::CylinderSideOn )
        // Per unit EMITTING AREA: the curved side, 2 pi R_o (2 L_o), over the depth integral
        //  2 pi R_o^2 h_side - so 2*L_o*x_r * (2 pi R_o) / h_side.
        w = (T(4.0*PhysicalUnits::pi*xx[0]) * Lo * Ro) / cyl_side_exp_norm_factor( Ro / L );
      else
        w = (T(2.0*PhysicalUnits::pi*xx[0]) * (Ro*Ro))
            / one_minus_exp_neg_over_x( total_height / L );             // 2pi*x_r*R_o^2 / g(2L_o/L)
    }else if( m_materialIndex == 0 )
    {
      w = T(2.0*xx[0]);   // single shell: dV/vol, R_o^2 and L_o cancelled
    }else
    {
      const T Ri = m_shells[m_materialIndex-1].dims[0];
      const T Li = m_shells[m_materialIndex-1].dims[1];
      // Annular volume 2pi(R_o^2 L_o - R_i^2 L_i), expanded via the thickness deltas dR=R_o-R_i,
      //  dL=L_o-L_i.  Algebraically identical, but it avoids catastrophic cancellation in the
      //  *autodiff derivative lane* when the source shell is thin (subtracting two nearly-equal
      //  cumulative terms otherwise blows the derivative up through the dV/vol quotient).
      const T dR = Ro - Ri, dL = Lo - Li;
      const T vol_factor = dL*(Ri*Ri) + dR*(T(2.0)*Ri*Li) + T(2.0)*Ri*dR*dL
                         + (dR*dR)*Li + (dR*dR)*dL;
      w = dV / (T(2.0*PhysicalUnits::pi) * vol_factor);
    }

    return trans * w;
  }//if( m_normalizeByVolume )

  return trans * dV;
}//eval_cylinder(...)


template<typename T>
T DistributedSrcCalcT<T>::eval_rect( const double xx[], const int ndim ) const
{
  using namespace std;
  using namespace ceres;

  assert( m_geometry == GeometryType::Rectangular );
  assert( m_materialIndex < m_shells.size() );
  assert( m_shells[m_materialIndex].type == ShellType::Material );
  assert( ndim == 3 );

  const T half_width  = m_shells[m_materialIndex].dims[0];
  const T half_height = m_shells[m_materialIndex].dims[1];
  const T half_depth  = m_shells[m_materialIndex].dims[2];

  const T trans_len_coef = m_shells[m_materialIndex].fep_trans_len_coef;

  // Translate the [0,1.0] integration coordinates to the world coordinates.
  T eval_x, eval_y, eval_z, dV;
  if( m_has_subdomain )
  {
    const T x_width = m_subdomain_hi[0] - m_subdomain_lo[0];
    const T y_width = m_subdomain_hi[1] - m_subdomain_lo[1];
    const T z_width = m_subdomain_hi[2] - m_subdomain_lo[2];
    eval_x = m_subdomain_lo[0] + xx[0] * x_width;
    eval_y = m_subdomain_lo[1] + xx[1] * y_width;
    eval_z = m_subdomain_lo[2] + xx[2] * z_width;
    dV = x_width * y_width * z_width;
  }else
  {
    eval_x = (xx[0] - 0.5) * 2.0 * half_width;
    eval_y = (xx[1] - 0.5) * 2.0 * half_height;
    eval_z = (xx[2] - 0.5) * 2.0 * half_depth;
    dV = 8.0 * half_width * half_height * half_depth;
  }//if( m_has_subdomain ) / else

  // Check to see if [eval_x,eval_y,eval_z] is inside an inner volume, and if so the source
  //  term is zero (sub-domain integrations never land in the inner volume, except possibly
  //  exactly on its boundary from floating-point rounding)
  if( m_materialIndex > 0 )
  {
    const ShellInfo &inner = m_shells[m_materialIndex-1];
    if( (abs(eval_x) < inner.dims[0]) && (abs(eval_y) < inner.dims[1]) && (abs(eval_z) < inner.dims[2]) )
      return T(0.0);
  }//if( m_materialIndex > 0 )

  const T eval_loc[3] = { eval_x, eval_y, eval_z };
  const T detector_loc[3] = { m_detector.position[0], m_detector.position[1], m_detector.position[2] };

  // Optical depth (sum of mu_l * chord_l) from `eval_loc` toward `target`, through the inner
  //  shells, the source box, and the outer shielding.  Factored out of the single centre-ray walk
  //  it used to be so the per-ray path below can call it once per aperture ray; mirrors
  //  eval_cylinder's optical_depth_toward, so keep the two in step.
  //
  //  Every rectangle_* routine takes (from_point, toward_point) and traces the FORWARD ray, so the
  //  walk is direction-agnostic - an aperture ray just passes a far target along its own direction
  //  instead of the detector.
  //
  //  `record` gates the per-ray scratch accumulators (effective AN/AD, cascade partner mu*d).  Only
  //  the centre ray feeds those: they describe "the" shielding for diagnostics and for the cascade
  //  correction, which is still a centre-ray quantity.  Letting every aperture ray accumulate into
  //  them would silently multiply them by the ray count.
  //
  //  `exit_out` (may be null) receives the point where the ray leaves the outermost material shell,
  //  for the air gap; only the centre ray needs it.
  const auto optical_depth_toward = [&]( const T target[3], const bool record,
                                         T exit_out[3] ) -> T
  {
    // Ray-LOCAL: each aperture ray leaves through its own face.  (eval_cylinder captures its exit
    //  point from the enclosing scope, which is safe there only because the centre ray copies it
    //  out through `exit_out` before the ray loop runs; do not repeat that here.)
    T ray_exit[3];
    const T dist_in_src = rectangle_exit_location_imp( half_width, half_height, half_depth,
                                                       eval_loc, target, ray_exit );

    T tau(0.0);

    if( record )
      reset_ray_accumulators();

    // Do transport through inner shieldings, and also subtract off that distance through source
    T inner_rect_dist(0.0);
    for( size_t i = 0; i < m_materialIndex; ++i )
    {
      const ShellInfo &shell = m_shells[i];

      T enter_loc[3], exit_loc[3];
      const bool intersects = rectangle_intersections_imp( shell.dims[0], shell.dims[1], shell.dims[2],
                                                           eval_loc, target, enter_loc, exit_loc );

      if( intersects )
      {
        const T dist = distance_imp( enter_loc, exit_loc );

        switch( shell.type )
        {
          case ShellType::Generic:
          {
            tau += shell.fep_trans_len_coef;
            if( record )
              record_generic( shell );
            break;
          }//case ShellType::Generic:

          case ShellType::Material:
          {
            tau += (shell.fep_trans_len_coef * (dist - inner_rect_dist));
            if( record )
              record_path( shell, dist - inner_rect_dist );
            break;
          }//case ShellType::Material:
        }//switch( type )

        inner_rect_dist = dist;
      }//if( intersects )
    }//for( size_t i = 0; i < m_materialIndex; ++i )

    tau += (trans_len_coef * (dist_in_src - inner_rect_dist));
    if( record )
      record_path( m_shells[m_materialIndex], dist_in_src - inner_rect_dist );

    // Account for additional external shieldings
    for( size_t i = m_materialIndex + 1; i < m_shells.size(); ++i )
    {
      const ShellInfo &shell = m_shells[i];

      switch( shell.type )
      {
        case ShellType::Generic:
        {
          tau += shell.fep_trans_len_coef;
          if( record )
            record_generic( shell );
          break;
        }

        case ShellType::Material:
        {
          // Aliasing the in/out point is supported - see rectangle_exit_location_imp.
          const T dist_in_shield = rectangle_exit_location_imp( shell.dims[0], shell.dims[1],
                                                    shell.dims[2], ray_exit, target, ray_exit );

          tau += (shell.fep_trans_len_coef * dist_in_shield);
          if( record )
            record_path( shell, dist_in_shield );
          break;
        }//case ShellType::Material:
      }//switch( type )
    }//for( loop over outer shieldings )

    if( exit_out )
    {
      exit_out[0] = ray_exit[0];
      exit_out[1] = ray_exit[1];
      exit_out[2] = ray_exit[2];
    }

    return tau;
  };//optical_depth_toward

  T centre_exit[3];
  const T centre_tau = optical_depth_toward( detector_loc, true, centre_exit );

  T trans = exp( -centre_tau );

  // See the note in eval_cylinder: the per-ray kernel needs these common factors on their own, and
  //  recovering them as `trans / exp(-centre_tau)` is 0/0 for a deeply attenuated element.
  T common_factors( 1.0 );

  if( m_attenuateForAir )
  {
    // DELIBERATELY the CENTRE ray.  The aperture rays below are directions aimed at
    //  sm_ray_target_dist and carry no element->detector distance of their own, and with
    //  mu_air ~ 1e-4/cm the spread of the air path across the aperture is negligible next to the
    //  source and shield attenuation.  Not an oversight.
    const T air_dist = distance_imp( centre_exit, detector_loc );
    const T air_atten = exp( -m_airTransLenCoef * air_dist );
    trans *= air_atten;
    common_factors *= air_atten;

    if( m_cascade )
      m_ray_air_dist = air_dist;
  }//if( m_attenuateForAir )

  if( m_isInSituExponential )
  {
    assert( m_inSituRelaxationLength > 0.0 );
    const T in_situ = exp( -(half_depth - eval_z) / m_inSituRelaxationLength );
    trans *= in_situ;
    common_factors *= in_situ;
  }

  // Finally the detector response.
  {
    const T det_factor = detector_response_factor( m_detector, eval_loc );
    double near_field_ratio = 1.0;   //flat-disk: cascade legs keep the plain solid angle

    if( !m_effResponse )
    {
      // Legacy flat-disk: one centre ray, geometric solid angle, intrinsic efficiency folded in
      //  after the integration.  eff_response_factor returns `flat` unchanged here, so this stays
      //  bit-identical to the pre-per-ray code and the golden/parity fixtures cannot move.
      trans *= eff_response_factor( det_factor, m_detector, eval_loc );
    }else
    {
      // ---- VALIDATION REFERENCE, not production: the per-element aperture fan ----------------
      //  (see VolumetricElementAperture_imp.hpp and the matching note in eval_cylinder).
      //
      // Per-ray extended-source kernel; the box counterpart of the one in eval_cylinder, which
      //  carries the full derivation.  The centre-ray `trans` above answered "what fraction of
      //  photons leaving along the line to the detector centre survive?", which is wrong whenever
      //  the exit directions fan out - and a box is worse than a cylinder here, because the chord
      //  changes slope discontinuously as the ray crosses from one exit face to the next.  Each
      //  aperture ray now carries its own attenuation:
      //
      //      eps = prefactor * sum_i w_i * exp(-tau_i)
      //
      //  with w_i and prefactor from the response's own aperture quadrature (parameter-free for a
      //  fixed quadrature) and tau_i ray-traced through InterSpec's geometry in T, so the
      //  attenuation - which is where the fit parameters live - keeps an exact derivative.
      //  Factored,
      //
      //      contribution = flat_T * R(d, cos_theta) * < exp(-tau) >_w ,
      //      R = prefactor*sum(w_i)/flat .
      //
      //  The `det_factor / flat_scalar` ratio is not cosmetic: it carries the exact 1/r^2 Jacobian
      //  w.r.t. the element position - i.e. w.r.t. every source dimension the fit varies - which
      //  the frozen scalar w_i cannot.  Dropping it converges to a biased dimension and reports
      //  wrong uncertainties.
      //
      //  LIMITATIONS, identical in kind to eval_cylinder's, and measured there rather than
      //  re-measured here:
      //    - R is built from a SCALAR quadrature and is frozen, so the autodiff gradient omits
      //      dR/d(dims).  d/d(shield thickness) is unaffected (the shield does not move the
      //      elements) and agrees to ~1e-7; d/d(source dimension) is off by 7.3%/5.9%/2.2% at
      //      60/122/662 keV for cylinders, against a STEP-SWEPT finite difference
      //      (PerRayGradientVsFiniteDifference sweeps 1e-5..3e-2 of the dimension).  The sign is
      //      always right, so a dimension fit converges, but dimension uncertainties are
      //      optimistic.  Never quote this against a single small FD step - that differences two
      //      nearly-equal integrals and measures per-element quadrature noise, not a derivative.
      //    - Expanding R to first order in (d, cos_theta) by finite differences was TRIED AND
      //      REJECTED: it made 122/662 keV worse (7.2%/6.0%) at both 1e-4 and 5e-2 relative steps,
      //      because ray membership in the aperture changes discretely, so R is a staircase in
      //      position.  The fix is to make the aperture weights continuous - or T-valued - not to
      //      difference them.
      //    - The air gap, and the effective-AN/AD and cascade scratch, stay on the CENTRE ray
      //      (see optical_depth_toward and the air block above).
      const double dist_scalar = scalar_of( distance_imp( eval_loc, m_detector.position ) );
      const double flat_scalar = scalar_of( det_factor );

      if( (dist_scalar > 0.0) && (flat_scalar > 0.0) )
      {
        double to_det[3] = { scalar_of(m_detector.position[0]) - scalar_of(eval_loc[0]),
                             scalar_of(m_detector.position[1]) - scalar_of(eval_loc[1]),
                             scalar_of(m_detector.position[2]) - scalar_of(eval_loc[2]) };
        for( int k = 0; k < 3; ++k )
          to_det[k] /= dist_scalar;

        // Incidence cosine, measured the same way eff_response_factor measures it.
        double cos_theta = -(to_det[0]*m_detector.axis[0] + to_det[1]*m_detector.axis[1]
                             + to_det[2]*m_detector.axis[2]);
        cos_theta = std::max( -1.0, std::min( 1.0, cos_theta ) );

        const ElementAperture ap = build_element_aperture( *m_effResponse, m_energy, dist_scalar,
                                                           cos_theta, to_det, m_detector.axis,
                                                           m_effNumRays );

        T kernel(0.0);
        for( size_t i = 0; i < ap.weights.size(); ++i )
        {
          // A point far enough along the ray that the walk's "toward the target" tests pick the
          //  correct exit faces; only the direction matters.
          const T ray_target[3] = { eval_loc[0] + T(ap.dirs[i][0] * sm_ray_target_dist),
                                    eval_loc[1] + T(ap.dirs[i][1] * sm_ray_target_dist),
                                    eval_loc[2] + T(ap.dirs[i][2] * sm_ray_target_dist) };

          kernel += T(ap.weights[i]) * exp( -optical_depth_toward( ray_target, false, nullptr ) );
        }//for( loop over aperture rays )

        // Sum of the (frozen) weights: the normalizer that turns `kernel` into the
        //  attenuation-weighted mean transmission.
        double sum_w = 0.0;
        for( const double w : ap.weights )
          sum_w += w;

        // R at the scalar element position.
        const double R0 = (ap.prefactor * sum_w) / flat_scalar;
        near_field_ratio = R0;   //hand the primary's near-field correction to the cascade legs

        // `trans` currently holds the CENTRE-ray attenuation times the common factors; the per-ray
        //  kernel REPLACES the centre-ray attenuation, so rebuild from `common_factors` rather than
        //  dividing exp(-centre_tau) back out (which underflows to 0/0 for a deeply attenuated
        //  element - see where common_factors is declared).
        const T mean_trans = (sum_w > 0.0) ? (kernel / T(sum_w)) : T(0.0);
        trans = common_factors * det_factor * T(R0) * mean_trans;
      }else
      {
        // Degenerate element (sits at the detector point, or a non-positive solid angle).  Keep
        //  the primary and the cascade legs on the SAME response model.
        const T eff_factor = eff_response_factor( det_factor, m_detector, eval_loc );
        trans *= eff_factor;
        near_field_ratio = (flat_scalar > 0.0) ? (scalar_of(eff_factor)/flat_scalar) : 1.0;
      }
    }//if( flat-disk ) / else

    if( m_cascade )
    {
      set_cascade_scatter_at( eval_loc, false );
      trans *= cascade_correction_factor( det_factor, near_field_ratio );
    }
  }

  if( m_normalizeByVolume )
  {
    // Variant 2: dV/vol (TotalActivity) or dV/norm (in-situ exponential, single shell).
    //  vol = 8(W H D - Wi Hi Di); norm = 2*D*g(2D/L) (depth-direction exponential).
    T w;
    if( m_isInSituExponential )
    {
      const T u = (T(2.0)*half_depth) / T(m_inSituRelaxationLength);   // R = 2*D
      w = (T(4.0)*half_width*half_height) / one_minus_exp_neg_over_x( u );   // 4*W*H / g(2D/L)
    }else if( m_materialIndex == 0 )
    {
      w = T(1.0);   // single shell: dV/vol = 1
    }else
    {
      const T Wi = m_shells[m_materialIndex-1].dims[0];
      const T Hi = m_shells[m_materialIndex-1].dims[1];
      const T Di = m_shells[m_materialIndex-1].dims[2];
      // Trilinear thickness-delta expansion of (W H D - Wi Hi Di) - same autodiff-derivative
      //  cancellation avoidance as the cylinder above (dW=W-Wi, etc.).
      const T dW = half_width - Wi, dH = half_height - Hi, dD = half_depth - Di;
      const T vol_factor = dW*Hi*Di + dH*Wi*Di + dD*Wi*Hi
                         + dW*dH*Di + dW*dD*Hi + dH*dD*Wi + dW*dH*dD;
      w = dV / (T(8.0) * vol_factor);
    }

    return trans * w;
  }//if( m_normalizeByVolume )

  return trans * dV;
}//eval_rect(...)


namespace QuadDetail
{
  // Gauss-Legendre nodes and weights mapped onto [0,1] (weights sum to 1).
  //  Same abscissas as boost::math::quadrature::gauss<double,N>, hard-coded to
  //  keep this header self-contained and trivially usable with ceres::Jet.
  static const double gl3_x[3] = { 0.5*(1.0 - 0.774596669241483377), 0.5, 0.5*(1.0 + 0.774596669241483377) };
  static const double gl3_w[3] = { 0.5*0.555555555555555556, 0.5*0.888888888888888889, 0.5*0.555555555555555556 };

  static const double gl5_x[5] = { 0.5*(1.0 - 0.906179845938663993), 0.5*(1.0 - 0.538469310105683091), 0.5,
                                   0.5*(1.0 + 0.538469310105683091), 0.5*(1.0 + 0.906179845938663993) };
  static const double gl5_w[5] = { 0.5*0.236926885056189088, 0.5*0.478628670499366468, 0.5*0.568888888888888889,
                                   0.5*0.478628670499366468, 0.5*0.236926885056189088 };

  /** Tensor-product Gauss-Legendre estimate of the integral of `f` over the
   axis-aligned cell [lower, lower+width] in `ndim` (2 or 3) dimensions.
   `f` takes a const double[3] of coordinates.
   */
  template<typename T, typename Fcn>
  T gl_cell_estimate( const Fcn &f, const int ndim,
                      const double lower[3], const double width[3],
                      const int npts, const double *xs, const double *ws,
                      size_t &num_evals, double *node_scalars = nullptr )
  {
    // If `node_scalars` is non-null it is filled with scalar_of() of the integrand at each node, in
    //  node order (i*npts+j)*npts+k (ndim==3) / i*npts+j (ndim==2), for the per-axis indicator - no
    //  extra evaluations (each node is evaluated once and reused).  The weighted accumulation is kept
    //  a single expression so the value (cell.fine) is unchanged by the capture (FP-contraction).
    T sum(0.0);
    double xx[3] = { 0.5, 0.5, 0.5 };
    int node_index = 0;

    for( int i = 0; i < npts; ++i )
    {
      xx[0] = lower[0] + width[0]*xs[i];
      for( int j = 0; j < npts; ++j )
      {
        xx[1] = lower[1] + width[1]*xs[j];

        if( ndim == 2 )
        {
          const T val = f( xx );
          sum += (ws[i]*ws[j]) * val;
          if( node_scalars )
            node_scalars[node_index++] = scalar_of( val );
        }else
        {
          for( int k = 0; k < npts; ++k )
          {
            xx[2] = lower[2] + width[2]*xs[k];
            const T val = f( xx );
            sum += (ws[i]*ws[j]*ws[k]) * val;
            if( node_scalars )
              node_scalars[node_index++] = scalar_of( val );
          }
        }//if( ndim == 2 ) / else
      }//for( j )
    }//for( i )

    const double vol = width[0] * width[1] * ((ndim == 3) ? width[2] : 1.0);
    num_evals += static_cast<size_t>( (ndim == 3) ? npts*npts*npts : npts*npts );

    return sum * vol;
  }//gl_cell_estimate(...)


  /** Degree-4 divided-difference weights for the fixed GL5 abscissas:
   c4[i] = 1 / prod_{j!=i}( gl5_x[i] - gl5_x[j] ).  |sum_i c4[i]*v[i]| is the magnitude of the top
   (degree-4) 1-D mode of the 5 values v[] sampled at the GL5 nodes along an axis - large only where
   the integrand is non-smooth at GL5 resolution.  This is the GL5-node analogue of the per-axis
   "fourth difference" of Genz-Malik adaptive cubature.  Computed once (thread-safe magic static).
   */
  inline const double *gl5_divdiff4()
  {
    static const std::array<double,5> c4 = []() {
      std::array<double,5> c{};
      for( int i = 0; i < 5; ++i )
      {
        double denom = 1.0;
        for( int j = 0; j < 5; ++j )
          if( j != i )
            denom *= (gl5_x[i] - gl5_x[j]);
        c[i] = 1.0 / denom;
      }
      return c;
    }();
    return c4.data();
  }//gl5_divdiff4()


  /** Fills axis_err[d] (d < ndim) with the per-axis non-smoothness indicator from the GL5 node-scalar
   grid `grid` (node order (i*npts+j)*npts+k for ndim==3, i*npts+j for ndim==2; npts=5).  For each
   axis it sums, over the transverse node lines (weighted by the transverse GL5 weights), the
   magnitude of the degree-4 divided difference of the 5 values along that axis.  Scalar-only (no
   integrand evaluations), so ceres::Jet derivative lanes are untouched.  axis_err[2]=0 for ndim==2.
   */
  inline void compute_axis_surplus( const double *grid, const int ndim, double axis_err[3] )
  {
    const int npts = 5;
    const double *c4 = gl5_divdiff4();

    axis_err[0] = axis_err[1] = axis_err[2] = 0.0;

    if( ndim == 2 )
    {
      for( int j = 0; j < npts; ++j )       // axis 0: vary i, transverse line j
      {
        double s = 0.0;
        for( int i = 0; i < npts; ++i )
          s += c4[i] * grid[i*npts + j];
        axis_err[0] += gl5_w[j] * std::fabs( s );
      }
      for( int i = 0; i < npts; ++i )       // axis 1: vary j, transverse line i
      {
        double s = 0.0;
        for( int j = 0; j < npts; ++j )
          s += c4[j] * grid[i*npts + j];
        axis_err[1] += gl5_w[i] * std::fabs( s );
      }
    }else
    {
      for( int j = 0; j < npts; ++j )       // axis 0: vary i, transverse line (j,k)
        for( int k = 0; k < npts; ++k )
        {
          double s = 0.0;
          for( int i = 0; i < npts; ++i )
            s += c4[i] * grid[(i*npts + j)*npts + k];
          axis_err[0] += gl5_w[j] * gl5_w[k] * std::fabs( s );
        }
      for( int i = 0; i < npts; ++i )       // axis 1: vary j, transverse line (i,k)
        for( int k = 0; k < npts; ++k )
        {
          double s = 0.0;
          for( int j = 0; j < npts; ++j )
            s += c4[j] * grid[(i*npts + j)*npts + k];
          axis_err[1] += gl5_w[i] * gl5_w[k] * std::fabs( s );
        }
      for( int i = 0; i < npts; ++i )       // axis 2: vary k, transverse line (i,j)
        for( int j = 0; j < npts; ++j )
        {
          double s = 0.0;
          for( int k = 0; k < npts; ++k )
            s += c4[k] * grid[(i*npts + j)*npts + k];
          axis_err[2] += gl5_w[i] * gl5_w[j] * std::fabs( s );
        }
    }//if( ndim == 2 ) / else
  }//compute_axis_surplus(...)


  /** One cell of the adaptive subdivision: its bounds, its GL5 estimate, and
   the embedded GL3/GL5 error estimate that prioritizes refinement.
   */
  template<typename T>
  struct QuadCell
  {
    double err;
    int nsplit[3];        // times each axis has been halved (per-axis subdivision depth)
    double axis_err[3];   // per-axis non-smoothness indicator (fourth difference)
    double lower[3];
    double width[3];
    T fine;

    bool operator<( const QuadCell &rhs ) const { return err < rhs.err; }
  };//struct QuadCell

  template<typename T, typename Fcn>
  QuadCell<T> make_quad_cell( const Fcn &f, const int ndim,
                              const double lower[3], const double width[3],
                              const int nsplit[3], size_t &num_evals )
  {
    QuadCell<T> cell;
    for( int i = 0; i < 3; ++i )
    {
      cell.nsplit[i] = nsplit[i];
      cell.lower[i] = lower[i];
      cell.width[i] = width[i];
    }

    double grid[125];   // GL5 node scalars (5^ndim <= 125), reused to form the per-axis indicator
    const T coarse = gl_cell_estimate<T>( f, ndim, lower, width, 3, gl3_x, gl3_w, num_evals );
    cell.fine = gl_cell_estimate<T>( f, ndim, lower, width, 5, gl5_x, gl5_w, num_evals, grid );
    cell.err = std::fabs( scalar_of(cell.fine) - scalar_of(coarse) );
    compute_axis_surplus( grid, ndim, cell.axis_err );

    return cell;
  }//make_quad_cell(...)
}//namespace QuadDetail


/** Where along each axis of the unit cube #adaptive_unit_cube_integrate cuts it to start with, in increasing order, and within (0,1);
 empty for not at all.  See #optically_thick_cuts. */
typedef std::array<std::vector<double>,3> UnitCubeCuts;


/** Globally-adaptive tensor-product Gauss-Legendre integration of `f` over the
 unit cube [0,1]^ndim (ndim = 2 or 3).

 Each cell is estimated with an embedded GL3/GL5 pair; the cell with the
 largest error estimate is repeatedly bisected until the summed error estimate
 drops below `epsrel` times the current integral estimate, or the evaluation
 budget runs out.  Refinement is anisotropic (after a brief isotropic priming
 phase): a per-axis fourth-difference indicator computed from the GL5 grid
 selects which dimension(s) to split, so a thin non-axis-aligned feature (e.g.
 a nested core's silhouette) is resolved without paying to refine the smooth
 axes too - cf. Genz-Malik adaptive cubature.  Subdivision decisions use only
 the scalar part of T, so T may be a ceres::Jet<> and the derivative
 components are integrated alongside the value.

 `f` is called as f(const double xx[3]) and must return T (the Jacobian onto
 [0,1]^ndim included).

 The error control is relative to the integral magnitude, so wildly
 near-cancelling integrands should not use this; the volumetric-source
 integrands are smooth-ish and positive.

 A cell whose points all miss what is in it looks converged, whatever `epsrel` is.  So if `f` is only non-zero in a part that is
 much smaller than the first cells, the caller has to say where that is, with `cuts`.
 */
template<typename T, typename Fcn>
T adaptive_unit_cube_integrate( const Fcn &f, const int ndim,
                                const double epsrel,
                                const size_t max_evals,
                                double *est_error = nullptr,
                                size_t *num_evals_out = nullptr,
                                const double epsabs = 0.0,
                                const UnitCubeCuts &cuts = UnitCubeCuts() )
{
  assert( (ndim == 2) || (ndim == 3) );
  if( (ndim != 2) && (ndim != 3) )
    throw std::runtime_error( "adaptive_unit_cube_integrate: ndim must be 2 or 3" );

  // Cells this small are dominated by floating-point noise; also bounds the
  //  effort spent resolving any single discontinuity.
  const int max_depth = 24;

  // Always refine at least this deep: the embedded GL3/GL5 error estimate can
  //  be deceived on a barely-sampled domain (e.g., a symmetric inner void that
  //  both rules miss the same way).
  const int min_depth = 2;

  size_t num_evals = 0;

  const int    root_nsplit[3] = { 0, 0, 0 };

  std::vector<QuadDetail::QuadCell<T>> heap;
  T total( 0.0 );
  double active_err = 0.0;
  double frozen_err = 0.0;  //error of cells at max_depth, that wont be refined further
  size_t num_below_min_depth = 0;

  // Usually a single cell, the unit cube
  for( size_t i = 0; i <= cuts[0].size(); ++i )
  {
    for( size_t j = 0; j <= cuts[1].size(); ++j )
    {
      for( size_t k = 0; k <= ((ndim == 3) ? cuts[2].size() : size_t(0)); ++k )
      {
        const size_t index[3] = { i, j, k };
        double root_lower[3] = { 0.0, 0.0, 0.0 }, root_width[3] = { 1.0, 1.0, 1.0 };
        for( int d = 0; d < ndim; ++d )
        {
          root_lower[d] = (index[d] > 0) ? cuts[d][index[d] - 1] : 0.0;
          root_width[d] = ((index[d] < cuts[d].size()) ? cuts[d][index[d]] : 1.0) - root_lower[d];
        }

        heap.push_back( QuadDetail::make_quad_cell<T>( f, ndim, root_lower, root_width, root_nsplit, num_evals ) );
        total += heap.back().fine;
        active_err += heap.back().err;
        ++num_below_min_depth;
      }//for( cells along axis 2 )
    }//for( cells along axis 1 )
  }//for( cells along axis 0 )
  std::make_heap( heap.begin(), heap.end() );

  // Smallest per-axis subdivision count over the active dimensions; drives the min_depth priming
  //  (refine every axis at least that deep) and the max_depth freeze (stop once every axis is capped).
  const auto min_active_nsplit = [ndim]( const QuadDetail::QuadCell<T> &c ) -> int {
    int m = c.nsplit[0];
    for( int d = 1; d < ndim; ++d )
      m = std::min( m, c.nsplit[d] );
    return m;
  };

  // While true, every cell splits isotropically (every dimension) - bit-identical to the original
  //  integrator.  False enables Genz-Malik-style single roughest-axis refinement above min_depth (the
  //  anisotropic optimization); the priming phase (below min_depth) stays isotropic either way, which
  //  preserves the symmetric-void defense.
  const bool force_isotropic_split = false;

  while( !heap.empty()
         && ( (num_below_min_depth > 0)
              || ((active_err + frozen_err)
                   > std::max( epsrel*std::max(std::fabs(scalar_of(total)), DBL_MIN), epsabs )) )
         && (num_evals < max_evals) )
  {
    // Pop the cell with the largest error estimate; if any cells havent reached
    //  the minimum depth yet, take those first
    if( num_below_min_depth > 0 )
    {
      // Find a below-min-depth cell (cheap linear scan; only happens for the first few dozen cells)
      size_t index = 0;
      while( (index < heap.size()) && (min_active_nsplit(heap[index]) >= min_depth) )
        ++index;
      assert( index < heap.size() );
      std::swap( heap[index], heap.back() );
      std::make_heap( heap.begin(), heap.end() - 1 );
      --num_below_min_depth;
    }else
    {
      std::pop_heap( heap.begin(), heap.end() );
    }

    const QuadDetail::QuadCell<T> cell = heap.back();
    heap.pop_back();

    const int cell_min_nsplit = min_active_nsplit( cell );

    if( cell_min_nsplit >= max_depth )
    {
      // Every active axis is at the per-axis cap; keep this cells contribution and account its error separately
      active_err -= cell.err;
      frozen_err += cell.err;
      continue;
    }//if( cell at max_depth on every axis )

    total -= cell.fine;
    active_err -= cell.err;

    // Choose which dimension(s) to bisect.  Below min_depth: split every axis (isotropic), exactly as
    //  the original.  Above: split the least-smooth axis/axes - every axis whose per-axis fourth-
    //  difference indicator is within a fraction `rho` of the largest (among axes still below the cap).
    //  A silhouette with one dominant non-smooth axis splits just that axis (the big saving); a smooth
    //  cell whose axes are comparable splits them all (isotropic-like), which keeps smooth integrands
    //  - including smooth-but-steep ones the fourth difference deliberately under-weights - converged.
    const bool isotropic = force_isotropic_split || (cell_min_nsplit < min_depth);
    const double rho = 0.05;

    bool split[3] = { false, false, false };
    int split_axis[3] = { 0, 0, 0 };
    int num_split = 0;

    if( isotropic )
    {
      for( int d = 0; d < ndim; ++d )
      {
        split[d] = true;
        split_axis[num_split++] = d;
      }
    }else
    {
      double max_axis = 0.0;
      for( int d = 0; d < ndim; ++d )
        if( cell.nsplit[d] < max_depth )
          max_axis = std::max( max_axis, cell.axis_err[d] );

      if( max_axis > 0.0 )
      {
        for( int d = 0; d < ndim; ++d )
        {
          if( (cell.nsplit[d] < max_depth) && (cell.axis_err[d] >= rho*max_axis) )
          {
            split[d] = true;
            split_axis[num_split++] = d;
          }
        }
      }//if( max_axis > 0.0 )

      if( num_split == 0 )    // flat indicator (all ~0): fall back to halving the widest axis
      {
        double widest = -1.0;
        int best = -1;
        for( int d = 0; d < ndim; ++d )
        {
          if( (cell.nsplit[d] < max_depth) && (cell.width[d] > widest) )
          {
            widest = cell.width[d];
            best = d;
          }
        }
        assert( best >= 0 );  //guaranteed: not every axis is capped (we did not freeze above)
        split[best] = true;
        split_axis[num_split++] = best;
      }//if( num_split == 0 )
    }//if( isotropic ) / else

    assert( num_split >= 1 );

    double child_width[3] = { cell.width[0], cell.width[1], cell.width[2] };
    for( int s = 0; s < num_split; ++s )
      child_width[ split_axis[s] ] = 0.5 * cell.width[ split_axis[s] ];

    const int num_children = (1 << num_split);
    for( int child = 0; child < num_children; ++child )
    {
      double child_lower[3] = { cell.lower[0], cell.lower[1], cell.lower[2] };
      int    child_nsplit[3] = { cell.nsplit[0], cell.nsplit[1], cell.nsplit[2] };
      for( int s = 0; s < num_split; ++s )
      {
        const int d = split_axis[s];
        if( (child >> s) & 0x1 )
          child_lower[d] += child_width[d];
        child_nsplit[d] = cell.nsplit[d] + 1;
      }//for( set this childs lower corner and per-axis split counts )

      heap.push_back( QuadDetail::make_quad_cell<T>( f, ndim, child_lower, child_width,
                                                     child_nsplit, num_evals ) );
      total += heap.back().fine;
      active_err += heap.back().err;
      if( min_active_nsplit( heap.back() ) < min_depth )
        ++num_below_min_depth;
      std::push_heap( heap.begin(), heap.end() );
    }//for( loop over children )
  }//while( error too large, and budget remains )

  if( est_error )
    *est_error = active_err + frozen_err;
  if( num_evals_out )
    *num_evals_out = num_evals;

#if( PERFORM_DEVELOPER_CHECKS )
  // Flag the (otherwise silent) case where we ran out of evaluation budget before reaching the
  //  requested accuracy - the returned integral and its derivatives may be under-converged.
  {
    const double final_err = active_err + frozen_err;
    const double target = std::max( epsrel*std::max(std::fabs(scalar_of(total)), DBL_MIN), epsabs );
    if( (num_evals >= max_evals) && (final_err > 10.0*target) )
    {
      const std::string msg = "exhausted " + std::to_string(num_evals)
            + " evaluations with estimated abs error " + std::to_string(final_err)
            + " vs target " + std::to_string(target)
            + " - integral/derivatives may be under-converged";
      log_developer_error( __func__, msg.c_str() );
    }
  }
#endif

  return total;
}//adaptive_unit_cube_integrate(...)


/** Splits a calculator whose source shell has a non-source inner layer into smooth
 integration sub-domains that exactly tile the source region (top/bottom slabs plus a
 radial annulus for cylinders; six boxes for rectangles), so the adaptive integration
 never crosses the inner-void discontinuity, and automatic differentiation sees the
 dependence of the integration limits on the inner dimensions.

 Returns just a copy of `calc` when no splitting applies (spherical geometry handles
 the inner radius natively in its radial coordinate range).
 */
template<typename T>
std::vector<DistributedSrcCalcT<T>> split_source_subdomains( const DistributedSrcCalcT<T> &calc )
{
  std::vector<DistributedSrcCalcT<T>> answer;

  const size_t src_index = calc.m_materialIndex;

  if( (src_index == 0) || calc.m_has_subdomain
      || (calc.m_geometry == GeometryType::Spherical)
      || (calc.m_geometry == GeometryType::NumGeometryType) )
  {
    answer.push_back( calc );
    return answer;
  }//if( nothing to split )

  // Note: if the previous shell is a zero-extent Generic one, its dims are still the
  //  cumulative extent of the layers inside the source shell, which is what we need.
  const std::array<T,3> &inner = calc.m_shells[src_index - 1].dims;
  const std::array<T,3> &outer = calc.m_shells[src_index].dims;

  const auto add_subdomain = [&answer,&calc]( const T &lo0, const T &hi0,
                                              const T &lo1, const T &hi1,
                                              const T &lo2, const T &hi2 ){
    // Skip degenerate (zero-extent) sub-domains
    if( (scalar_of(hi0) <= scalar_of(lo0))
        || (scalar_of(hi1) <= scalar_of(lo1))
        || (scalar_of(hi2) <= scalar_of(lo2)) )
      return;

    answer.push_back( calc );
    answer.back().m_has_subdomain = true;
    answer.back().m_subdomain_lo = { lo0, lo1, lo2 };
    answer.back().m_subdomain_hi = { hi0, hi1, hi2 };
  };//add_subdomain lambda

  switch( calc.m_geometry )
  {
    case GeometryType::CylinderEndOn:
    case GeometryType::CylinderSideOn:
    {
      // {radius, z} sub-domains; the third component is unused (give it unit extent)
      const T zero(0.0), one(1.0);
      add_subdomain( zero, outer[0], inner[1], outer[1], zero, one );    //top slab
      add_subdomain( zero, outer[0], -outer[1], -inner[1], zero, one );  //bottom slab
      add_subdomain( inner[0], outer[0], -inner[1], inner[1], zero, one ); //radial annulus
      break;
    }//case cylinders

    case GeometryType::Rectangular:
    {
      // Six boxes: two z-slabs (full x,y), two y-slabs (full x, inner z), two
      //  x-slabs (inner y,z)
      add_subdomain( -outer[0], outer[0], -outer[1], outer[1], inner[2], outer[2] );
      add_subdomain( -outer[0], outer[0], -outer[1], outer[1], -outer[2], -inner[2] );
      add_subdomain( -outer[0], outer[0], inner[1], outer[1], -inner[2], inner[2] );
      add_subdomain( -outer[0], outer[0], -outer[1], -inner[1], -inner[2], inner[2] );
      add_subdomain( inner[0], outer[0], -inner[1], inner[1], -inner[2], inner[2] );
      add_subdomain( -outer[0], -inner[0], -inner[1], inner[1], -inner[2], inner[2] );
      break;
    }//case GeometryType::Rectangular:

    case GeometryType::Spherical:
    case GeometryType::NumGeometryType:
      assert( 0 );
      break;
  }//switch( calc.m_geometry )

  if( answer.empty() )  //all sub-domains degenerate (inner fills the source shell)
    answer.push_back( calc );

  return answer;
}//split_source_subdomains(...)


/** Where to cut the integration of a source that is much thicker than the distance its gammas go in it, for
 #adaptive_unit_cube_integrate.

 The gammas that get out of such a source are from a thin layer under the part of its surface the detector sees.  Without cuts, the
 outermost points of the first cells are 1.2% of the thickness below the surface.  Once that is several mean free paths, the
 adaptive integration does not notice that there is anything in the cells where the surface is seen at an angle, as the way out is
 longer there, and converges - to a tight tolerance - on what is left.  For a sphere of more than about 450 mean free paths in
 radius it lost everything beyond 45 degrees from the point facing the detector, which is half of the counts from far away; and
 still thicker ones, drums, and boxes, up to 96%.

 So the layer the gammas come from gets cells of its own, along the surfaces that can be seen from the detector.

 @param sub The source, or a part of it from #split_source_subdomains; #finalize_shell_coefficients must have been called.
 @param ndim The number of dimensions it is integrated over
 */
template<typename T>
UnitCubeCuts optically_thick_cuts( const DistributedSrcCalcT<T> &sub, const int ndim )
{
  // Up to this thickness, all the first cells have points where gammas get out
  const double min_mean_free_paths = 100.0;

  // Practically nothing gets out from deeper than this; and the first cells within it see all angles
  const double layer_mean_free_paths = 20.0;

  UnitCubeCuts cuts;

  const typename DistributedSrcCalcT<T>::ShellInfo &shell = sub.m_shells[sub.m_materialIndex];
  const double mu = scalar_of( shell.fep_trans_len_coef );
  if( !(mu > 0.0) )
    return cuts;

  // The part of the source along dimension `dim` (of `dims`), which is integration axis `axis`, is from `lower` to `upper`
  const auto add_cuts = [&]( const int axis, const size_t dim, double lower, const double detector, const bool radial ){
    double upper = scalar_of( shell.dims[dim] );
    const double outer = upper;
    if( sub.m_has_subdomain )
    {
      lower = scalar_of( sub.m_subdomain_lo[dim] );
      upper = scalar_of( sub.m_subdomain_hi[dim] );
    }

    const double mean_free_paths = mu * (upper - lower);
    if( !(mean_free_paths > min_mean_free_paths) )
      return;

    // An outer surface can be seen if the detector is on the outer side of it.  A surface along the core of a drum or box might be
    //  seen through a thin end or side.  (The wall of a sphere is equally thick everywhere.)
    const double layer = layer_mean_free_paths / mean_free_paths, tolerance = 1.0E-9*outer;
    const bool is_hollow = sub.m_has_subdomain && (sub.m_geometry != GeometryType::Spherical);
    const bool lower_is_outer = !radial && (lower <= (-outer + tolerance)), upper_is_outer = (upper >= (outer - tolerance));
    if( lower_is_outer ? (detector < -outer) : (is_hollow && (!radial || (lower > 0.0))) )
      cuts[axis].push_back( layer );
    if( upper_is_outer ? (detector > outer) : is_hollow )
      cuts[axis].push_back( 1.0 - layer );
  };//add_cuts

  double det[3];
  for( int i = 0; i < 3; ++i )
    det[i] = scalar_of( sub.m_detector.position[i] );

  switch( sub.m_geometry )
  {
    case GeometryType::Spherical:
    {
      const double inner = (sub.m_materialIndex > 0) ? scalar_of( sub.m_shells[sub.m_materialIndex - 1].dims[0] ) : 0.0;
      add_cuts( 0, 0, inner, std::sqrt( det[0]*det[0] + det[1]*det[1] + det[2]*det[2] ), true );
      break;
    }

    case GeometryType::CylinderEndOn:
    case GeometryType::CylinderSideOn:
      add_cuts( 0, 0, 0.0, std::hypot( det[0], det[1] ), true );
      add_cuts( ((ndim == 3) ? 2 : 1), 1, -scalar_of( shell.dims[1] ), det[2], false );
      break;

    case GeometryType::Rectangular:
      for( int i = 0; i < 3; ++i )
        add_cuts( i, static_cast<size_t>(i), -scalar_of( shell.dims[i] ), det[i], false );
      break;

    case GeometryType::NumGeometryType:
      assert( 0 );
      break;
  }//switch( sub.m_geometry )

  return cuts;
}//optically_thick_cuts(...)


/** `N` quantities integrated together by #adaptive_unit_cube_integrate, whose refinement follows
 c[0] (#scalar_of).  See #CascadeLogComponents and #EffShieldComponents for what each holds. */
template<size_t N>
struct IntegrandComponents
{
  std::array<double,N> c;

  IntegrandComponents() { c.fill( 0.0 ); }
  explicit IntegrandComponents( const double val ) { c.fill( val ); }

  IntegrandComponents &operator+=( const IntegrandComponents &rhs )
  {
    for( size_t i = 0; i < N; ++i )
      c[i] += rhs.c[i];
    return *this;
  }

  IntegrandComponents &operator-=( const IntegrandComponents &rhs )
  {
    for( size_t i = 0; i < N; ++i )
      c[i] -= rhs.c[i];
    return *this;
  }

  friend IntegrandComponents operator*( const double lhs, const IntegrandComponents &rhs )
  {
    IntegrandComponents result( rhs );
    for( size_t i = 0; i < N; ++i )
      result.c[i] *= lhs;
    return result;
  }

  friend IntegrandComponents operator*( const IntegrandComponents &lhs, const double rhs )
  {
    return rhs * lhs;
  }
};//struct IntegrandComponents

template<size_t N>
inline double scalar_of( const IntegrandComponents<N> &val )
{
  return val.c[0];
}


/** A volumetric source's cascade-summing correction, integrated for the calculation log.  The
 correction multiplies each emission point's detected contribution t by that point's net summing
 factor C_net = C_out + C_in, so over the source
   c[0] = Int t C_net dV   (the corrected integral - the calculator's `integral`)
   c[1] = Int t dV         (the uncorrected one)
   c[2] = Int t C_in dV    (its summing-in part)
   c[3] = Int t R dV       (R = total over full-energy efficiency on the cascade legs, CascadeEval::tot_to_peak)
 and the applied multiplier is the contribution-weighted mean c[0]/c[1], of which c[2]/c[1] is
 summing in and the rest summing out (#VolumetricCascadeLog).  The summing-in part is the one carried
 because it is exactly zero for a line nothing sums into, so the log shows exactly 0 there rather
 than the rounding residue of a difference.  c[3]/c[1] is the source-averaged total-to-peak ratio.
 */
using CascadeLogComponents = IntegrandComponents<4>;


/** The cascade-summing correction a volumetric source calculator applied, for the calculation log
 (PeakDetail::cascadeNetMult, cascadeSummingOut, cascadeSummingIn): the contribution-weighted means of
 #CascadeLogComponents over the source.  As for a point source, net = out + in.  Not applied (and
 1/1/0) when the calculator carries no correction, or the engine has no line of the nuclide's cascades
 in its window.
 */
struct VolumetricCascadeLog
{
  bool applied = false;
  double net_mult = 1.0;
  double summing_out = 1.0;
  double summing_in = 0.0;
  double total_to_peak = 0.0;  //the source-averaged total over full-energy efficiency; 0 if unknown

  static VolumetricCascadeLog from( const CascadeLogComponents &comps, const bool found )
  {
    VolumetricCascadeLog answer;
    if( (comps.c[1] > 0.0) && (comps.c[3] > 0.0) )
      answer.total_to_peak = comps.c[3] / comps.c[1];

    if( !found || !(comps.c[1] > 0.0) )
      return answer;

    answer.applied = true;
    answer.net_mult = comps.c[0] / comps.c[1];
    answer.summing_in = comps.c[2] / comps.c[1];
    answer.summing_out = answer.net_mult - answer.summing_in;
    return answer;
  }//from(...)
};//struct VolumetricCascadeLog


/** The element path's integral of `calculator` over its source volume, generic in what each element
 contributes: `element_value( sub, eval )` maps the element integrand - `eval()`, evaluated on the
 source sub-domain `sub` - to the integrated quantity R: the integrand itself for
 #self_shielding_integration_imp, #CascadeLogComponents for #self_shielding_cascade_log_integration.
 Refinement follows #scalar_of(R).  `est_error` and `num_evals` receive the absolute error estimate
 and the integrand evaluation count.

 Exceptions from the integrand (e.g., inconsistent
 geometry) propagate to the caller, which decides the failure policy.
 */
template<typename R, typename T, typename ElementValue>
R integrate_source_elements( DistributedSrcCalcT<T> &calculator, const ElementValue &element_value,
                             const double epsrel, const size_t max_evals,
                             double &est_error, size_t &num_evals )
{
  calculator.finalize_shell_coefficients();

  int ndim = -1;  //the number of dimensions of the integral.

  switch( calculator.m_geometry )
  {
    case GeometryType::Spherical:
      // Off-axis spheres are handled by the rotation trick (eval_spherical uses the
      //  true source-detector distance), so the 2D azimuthal integral stays valid.
      ndim = 2;
      break;

    case GeometryType::CylinderEndOn:
      // On-axis end-on is azimuthally symmetric (2D), but a non-zero radial offset
      //  puts the detector off the cylinder axis and breaks that symmetry, so the
      //  full 3D (theta) integral is required.
      ndim = ( (scalar_of(calculator.m_detector.position[0]) != 0.0)
               || (scalar_of(calculator.m_detector.position[1]) != 0.0) ) ? 3 : 2;
      break;

    case GeometryType::CylinderSideOn:
    case GeometryType::Rectangular:
      ndim = 3;
      break;

    case GeometryType::NumGeometryType:
      assert( 0 );
      throw std::runtime_error( "integrate_source_elements: invalid geometry" );
  }//switch( calculator.m_geometry )

  // Hollow source shells get tiled into smooth sub-domains - see #split_source_subdomains
  const std::vector<DistributedSrcCalcT<T>> subdomains = split_source_subdomains( calculator );

  // An on-axis rectangular source is mirror-symmetric in x and y, so only a QUARTER of the box
  //  needs integrating.  This is the box counterpart of the CylinderEndOn ndim==2 reduction above,
  //  and it matters far more here: the per-ray kernel makes each element ~500x costlier than the
  //  old centre ray, and a box is stuck at ndim==3, so it needs far more cells than a 2D cylinder
  //  of the same size (measured ~1570 cells vs ~53 for the same source at contact, i.e. the 3D
  //  cell count - not the per-element work - is the whole cost difference).
  //
  //  In UNIT-CUBE coordinates the symmetry is just  f(u0,u1,u2) == f(1-u0,u1,u2) == f(u0,1-u1,u2),
  //  because eval_rect maps u -> (u-0.5)*2*half_extent and, with the detector on the axis, nothing
  //  downstream sees anything but |x| and |y|.  So integrating u0,u1 over [0.5,1] under the
  //  substitution u = 0.5 + 0.5v returns the FULL integral with NO correction factor: the 1/4
  //  Jacobian and the 4 mirror images cancel exactly.  Stating it in unit-cube coordinates is what
  //  makes that true regardless of what eval_rect folds into its return value (dV, the
  //  normalize-by-volume weight, the in-situ depth weight), none of which this needs to know about.
  //
  //  Guards - all three are required:
  //    - detector on the box axis; any x/y offset breaks the mirror (same guard CylinderEndOn uses),
  //    - a single sub-domain, since split_source_subdomains tiles a HOLLOW box into pieces that are
  //      not individually symmetric,
  //    - no sub-domain mapping already in play, whose lo/hi would not be symmetric either.
  //  InterSpec's Rectangular geometry has no source rotation, so there is nothing further to guard.
  const bool rect_quarter = (calculator.m_geometry == GeometryType::Rectangular)
                            && (subdomains.size() == 1)
                            && !calculator.m_has_subdomain
                            && (scalar_of(calculator.m_detector.position[0]) == 0.0)
                            && (scalar_of(calculator.m_detector.position[1]) == 0.0);

  // Integrates one sub-domain, dispatching to the right evaluator
  const auto integrate_sub = [ndim,rect_quarter,&element_value]( const DistributedSrcCalcT<T> &sub,
                                     const double sub_epsrel, const double sub_epsabs,
                                     const size_t sub_max_evals,
                                     double &sub_error, size_t &sub_evals ) -> R {
    // (With `rect_quarter` the detector is on the axis, so there are none along the folded axes.)
    const UnitCubeCuts cuts = optically_thick_cuts( sub, ndim );
    assert( !rect_quarter || (cuts[0].empty() && cuts[1].empty()) );

    switch( sub.m_geometry )
    {
      case GeometryType::Spherical:
      {
        const auto f = [&sub,ndim,&element_value]( const double xx[3] ) -> R {
          return element_value( sub, [&sub,ndim,xx]() -> T { return sub.eval_spherical( xx, ndim ); } );
        };
        return adaptive_unit_cube_integrate<R>( f, ndim, sub_epsrel, sub_max_evals, &sub_error, &sub_evals, sub_epsabs, cuts );
      }//case GeometryType::Spherical:

      case GeometryType::CylinderEndOn:
      {
        const auto f = [&sub,ndim,&element_value]( const double xx[3] ) -> R {
          return element_value( sub, [&sub,ndim,xx]() -> T { return sub.eval_cylinder( xx, ndim ); } );
        };
        return adaptive_unit_cube_integrate<R>( f, ndim, sub_epsrel, sub_max_evals, &sub_error, &sub_evals, sub_epsabs, cuts );
      }//case GeometryType::CylinderEndOn:

      case GeometryType::CylinderSideOn:
      {
        const auto f = [&sub,ndim,&element_value]( const double xx[3] ) -> R {
          return element_value( sub, [&sub,ndim,xx]() -> T { return sub.eval_cylinder( xx, ndim ); } );
        };
        return adaptive_unit_cube_integrate<R>( f, ndim, sub_epsrel, sub_max_evals, &sub_error, &sub_evals, sub_epsabs, cuts );
      }//case GeometryType::CylinderSideOn:

      case GeometryType::Rectangular:
      {
        const auto f = [&sub,ndim,rect_quarter,&element_value]( const double xx[3] ) -> R {
          return element_value( sub, [&sub,ndim,rect_quarter,xx]() -> T {
            if( !rect_quarter )
              return sub.eval_rect( xx, ndim );

            // Fold onto the +x,+y quarter; see rect_quarter above for why no factor is needed.
            const double folded[3] = { 0.5 + 0.5*xx[0], 0.5 + 0.5*xx[1], xx[2] };
            return sub.eval_rect( folded, ndim );
          } );
        };
        return adaptive_unit_cube_integrate<R>( f, ndim, sub_epsrel, sub_max_evals, &sub_error, &sub_evals, sub_epsabs, cuts );
      }//case GeometryType::Rectangular:

      case GeometryType::NumGeometryType:
        assert( 0 );
        break;
    }//switch( sub.m_geometry )

    return R(0.0);
  };//integrate_sub lambda

  R total(0.0);
  est_error = 0.0;
  num_evals = 0;

  if( subdomains.size() == 1 )
  {
    total = integrate_sub( subdomains.front(), epsrel, 0.0, max_evals, est_error, num_evals );
  }else
  {
    // The requested accuracy is relative to the TOTAL integral, so distribute the
    //  error budget across sub-domains as absolute targets: a cheap rough pass for
    //  magnitudes first, then refinement processed easiest-first so a single hard
    //  sub-domain (e.g., one behind a more-transparent core, whose silhouette is a
    //  near-discontinuity) inherits all the budget the easy ones didnt need.
    const size_t num_subs = subdomains.size();

    std::vector<R> rough_vals( num_subs, R(0.0) );
    std::vector<double> rough_errs( num_subs, 0.0 );
    double total_rough = 0.0;

    const size_t rough_max_evals = std::min( max_evals, size_t(50000) );
    for( size_t i = 0; i < num_subs; ++i )
    {
      size_t sub_evals = 0;
      rough_vals[i] = integrate_sub( subdomains[i], 0.02, 0.0, rough_max_evals, rough_errs[i], sub_evals );
      num_evals += sub_evals;
      total_rough += std::fabs( scalar_of(rough_vals[i]) );
    }//for( rough pass over sub-domains )

    // Process in order of increasing rough error
    std::vector<size_t> order( num_subs );
    for( size_t i = 0; i < num_subs; ++i )
      order[i] = i;
    std::sort( begin(order), end(order),
               [&rough_errs]( const size_t lhs, const size_t rhs ) {
                 return rough_errs[lhs] < rough_errs[rhs];
               } );

    double budget_left = epsrel * total_rough;

    for( size_t order_index = 0; order_index < num_subs; ++order_index )
    {
      const size_t i = order[order_index];
      const size_t num_remaining = num_subs - order_index;
      const double share = std::max( budget_left, 0.0 ) / static_cast<double>(num_remaining);

      if( rough_errs[i] <= share )
      {
        // The rough pass already met this sub-domains share of the error budget
        total += rough_vals[i];
        est_error += rough_errs[i];
        budget_left -= rough_errs[i];
        continue;
      }

      size_t sub_evals = 0;
      double sub_error = 0.0;
      total += integrate_sub( subdomains[i], epsrel, share, max_evals, sub_error, sub_evals );
      est_error += sub_error;
      num_evals += sub_evals;
      budget_left -= sub_error;
    }//for( final pass over sub-domains, easiest first )
  }//if( single domain ) / else

  return total;
}//integrate_source_elements(...)


/** Integrates one volumetric (trace / self-attenuating) source calculator:
 integrates `calculator` over its source volume, filling
 `calculator.integral` (plus m_num_evals / m_est_rel_error).

 Exceptions from the integrand (e.g., inconsistent
 geometry) propagate to the caller, which decides the failure policy.
 */
template<typename T>
void self_shielding_integration_imp( DistributedSrcCalcT<T> &calculator,
                                     const double epsrel = 1.0E-4,
                                     const size_t max_evals = 5000000 )
{
  double est_error = 0.0;
  size_t num_evals = 0;
  calculator.integral = integrate_source_elements<T>( calculator,
                            []( const DistributedSrcCalcT<T> &, const auto &eval ) -> T { return eval(); },
                            epsrel, max_evals, est_error, num_evals );
  calculator.m_num_evals = num_evals;
  const double integral_scalar = std::fabs( scalar_of(calculator.integral) );
  calculator.m_est_rel_error = (integral_scalar > 0.0) ? (est_error / integral_scalar) : est_error;
}//self_shielding_integration_imp(...)


/** #self_shielding_integration_imp for the calculation log of a cascade-corrected calculator: the
 same integration (same tolerances, refinement following c[0], the integrand itself), filling
 `integral` etc. from c[0] of the #CascadeLogComponents it accumulates alongside, and returning the
 correction it applied - no second integration.

 Equal to #self_shielding_integration_imp's integral to rounding, NOT bit for bit: `sum += w*val`
 contracts to an FMA for a double but not through the components' operators, so the cells' error
 estimates differ in the last bits and a rare near-tie in the refinement order or stopping test can
 move the result by up to the integration tolerance.  Only the log pass uses this, and only for a
 cascade-corrected calculator on the element path.
 */
inline VolumetricCascadeLog self_shielding_cascade_log_integration( DistributedSrcCalcT<double> &calculator,
                                                                   const double epsrel = 1.0E-4,
                                                                   const size_t max_evals = 5000000 )
{
  using CascadeEval = DistributedSrcCalcT<double>::CascadeEval;

  bool found = false;
  const auto element_value = [&found]( const DistributedSrcCalcT<double> &sub,
                                       const auto &eval ) -> CascadeLogComponents {
    // Cleared first: an element can return before applying the correction (a point in an inner core).
    sub.m_cascade_last = CascadeEval{};
    const double t = eval();
    const CascadeEval &applied = sub.m_cascade_last;
    found = (found || applied.found);

    CascadeLogComponents value;
    value.c[0] = t;
    assert( applied.net > 0.0 );   //the summing-out survival fraction plus summing-in
    if( applied.net > 0.0 )
    {
      value.c[1] = t / applied.net;
      value.c[2] = value.c[1] * applied.in;
      value.c[3] = value.c[1] * applied.tot_to_peak;
    }
    return value;
  };//element_value

  double est_error = 0.0;
  size_t num_evals = 0;
  const CascadeLogComponents comps = integrate_source_elements<CascadeLogComponents>( calculator,
                                                    element_value, epsrel, max_evals, est_error, num_evals );
  calculator.integral = comps.c[0];
  calculator.m_num_evals = num_evals;
  const double integral_scalar = std::fabs( calculator.integral );
  calculator.m_est_rel_error = (integral_scalar > 0.0) ? (est_error / integral_scalar) : est_error;

  return VolumetricCascadeLog::from( comps, found );
}//self_shielding_cascade_log_integration(...)


/** Mass-fraction-weighted average atomic number of a material (a simple Zbar; a
 cross-section-matching effective Z would be a possible refinement for better GADRAS
 shield-scatter fidelity).
 */
inline double material_mass_weighted_atomic_number( const Material &material )
{
  double frac_sum = 0.0, weighted_z = 0.0;

  for( const Material::ElementFractionPair &el_frac : material.elements )
  {
    if( el_frac.first )
    {
      frac_sum += el_frac.second;
      weighted_z += el_frac.second * el_frac.first->atomicNumber;
    }
  }//for( loop over elements )

  for( const Material::NuclideFractionPair &nuc_frac : material.nuclides )
  {
    if( nuc_frac.first )
    {
      frac_sum += nuc_frac.second;
      weighted_z += nuc_frac.second * nuc_frac.first->atomicNumber;
    }
  }//for( loop over nuclides )

  return (frac_sum > 0.0) ? (weighted_z / frac_sum) : 0.0;
}//material_mass_weighted_atomic_number(...)


/** Hydrogen mass fraction of a material. */
inline double material_hydrogen_mass_fraction( const Material &material )
{
  double frac_sum = 0.0, frac_h = 0.0;

  for( const Material::ElementFractionPair &el_frac : material.elements )
  {
    if( el_frac.first )
    {
      frac_sum += el_frac.second;
      if( el_frac.first->atomicNumber == 1 )
        frac_h += el_frac.second;
    }
  }//for( loop over elements )

  for( const Material::NuclideFractionPair &nuc_frac : material.nuclides )
  {
    if( nuc_frac.first )
    {
      frac_sum += nuc_frac.second;
      if( nuc_frac.first->atomicNumber == 1 )
        frac_h += nuc_frac.second;
    }
  }//for( loop over nuclides )

  return (frac_sum > 0.0) ? (frac_h / frac_sum) : 0.0;
}//material_hydrogen_mass_fraction(...)


/** The components of the effective-shielding integration, each integrated over the
 source volume with t = transmission*solid-angle weighting (see
 #integrate_effective_shielding):
   c[0] = t*dV                          (the plain detection-probability integral)
   c[1] = t*dV * AD_ray                 (areal density traversed by the ray)
   c[2] = t*dV * sum_l(AN_l * AD_l)     (mass-weighted atomic number numerator)
   c[3] = t*dV * AD_H,ray               (hydrogen component of the areal density)
   c[4] = t*dV * sum_l(mu_l * d_l)      (cross-section weighting normalization)
   c[5] = t*dV * sum_l(AN_l * mu_l * d_l) (cross-section-weighted AN numerator)
 */
using EffShieldComponents = IntegrandComponents<6>;

/* Refinement of the adaptive integration of #EffShieldComponents is driven by the
 plain detection-probability component (#scalar_of of #IntegrandComponents).

 TODO: refinement/convergence is driven solely by c[0] (the detection probability).
 The reported effective-AD/AN/H ratios are formed from c[1]..c[5], which ride along but
 never drive subdivision, so those ratios can be materially less accurate than c[0]'s
 relative error suggests (e.g. where the AD integrand has more structure than the
 probability integrand - a bright transparent-core silhouette).  Consider driving the
 convergence test by the max relative error across the components actually consumed.
 This is a post-fit diagnostic only, so it does not affect fit results.
 */


/** How the effective atomic number is weighted across the materials a ray traverses;
 the user may want to revisit this once cascade-summing corrections are implemented.
 */
enum class EffectiveAnWeighting : int
{
  /** <AN> = sum_l(AN_l * AD_l) / sum_l(AD_l) - weighted by traversed mass. */
  MassWeighted,

  /** <AN> = sum_l(AN_l * mu_l * d_l) / sum_l(mu_l * d_l) - weighted by each
   materials share of the attenuation.
   */
  CrossSectionWeighted
};//enum class EffectiveAnWeighting


/** Integrates the effective-shielding components for `calculator` over its source
 volume (double-valued only; this is a post-fit diagnostic pass).

 Returns the six components described at #EffShieldComponents; the
 attenuation-weighted averages are then
   <AD>    = c[1]/c[0]
   <AN>    = c[2]/c[1]  (MassWeighted)   or  c[5]/c[4]  (CrossSectionWeighted)
   <fracH> = c[3]/c[1]
 The per-shell metadata (density, areal_density, effective_an, hydrogen_mass_frac)
 must be filled in on calculator.m_shells.
 */
inline EffShieldComponents integrate_effective_shielding( DistributedSrcCalcT<double> &calculator,
                                                          const double epsrel = 1.0E-4,
                                                          const size_t max_evals = 5000000 )
{
  calculator.finalize_shell_coefficients();

  int ndim = -1;
  switch( calculator.m_geometry )
  {
    case GeometryType::Spherical:
      ndim = 2;
      break;

    case GeometryType::CylinderEndOn:
      // A non-zero radial offset breaks the azimuthal symmetry - need the full 3D
      //  integral (see #self_shielding_integration_imp).
      ndim = ( (scalar_of(calculator.m_detector.position[0]) != 0.0)
               || (scalar_of(calculator.m_detector.position[1]) != 0.0) ) ? 3 : 2;
      break;

    case GeometryType::CylinderSideOn:
    case GeometryType::Rectangular:
      ndim = 3;
      break;

    case GeometryType::NumGeometryType:
      assert( 0 );
      throw std::runtime_error( "integrate_effective_shielding: invalid geometry" );
  }//switch( calculator.m_geometry )

  // Hollow source shells get tiled into smooth sub-domains - see #split_source_subdomains
  std::vector<DistributedSrcCalcT<double>> subdomains = split_source_subdomains( calculator );

  EffShieldComponents result;
  size_t num_evals = 0;

  for( DistributedSrcCalcT<double> &sub : subdomains )
  {
    sub.m_accumulateEffectiveAnAd = true;

    const auto components_integrand = [&sub,ndim]( const double xx[3] ) -> EffShieldComponents {
      double t_dv = 0.0;

      switch( sub.m_geometry )
      {
        case GeometryType::Spherical:
          t_dv = sub.eval_spherical( xx, ndim );
          break;

        case GeometryType::CylinderEndOn:
        case GeometryType::CylinderSideOn:
          t_dv = sub.eval_cylinder( xx, ndim );
          break;

        case GeometryType::Rectangular:
          t_dv = sub.eval_rect( xx, ndim );
          break;

        case GeometryType::NumGeometryType:
          break;
      }//switch( geometry )

      EffShieldComponents components;
      components.c[0] = t_dv;
      components.c[1] = t_dv * sub.m_ray_ad;
      components.c[2] = t_dv * sub.m_ray_an_ad;
      components.c[3] = t_dv * sub.m_ray_ad_h;
      components.c[4] = t_dv * sub.m_ray_mu_d;
      components.c[5] = t_dv * sub.m_ray_an_mu_d;
      return components;
    };//components_integrand

    size_t sub_evals = 0;
    double sub_error = 0.0;
    result += adaptive_unit_cube_integrate<EffShieldComponents>(
                          components_integrand, ndim, epsrel, max_evals, &sub_error, &sub_evals, 0.0,
                          optically_thick_cuts( sub, ndim ) );
    num_evals += sub_evals;
  }//for( loop over sub-domains )

  calculator.m_num_evals = num_evals;

  return result;
}//integrate_effective_shielding(...)


/** Templated equivalent of #transmition_coefficient_generic: the total
 (dimensionless) attenuation through a generic shielding of the given atomic
 number and areal density, preserving derivative information of both.
 */
template<typename T>
T transmission_coefficient_generic_imp( const T &atomic_number, const T &areal_density,
                                        const double energy )
{
  return areal_density * MassAttenuation::mass_atten_coef_frac_an( atomic_number, energy );
}//transmission_coefficient_generic_imp(...)


// --- ShieldingSourceChi2Fcn templated parameter accessors ---

template<typename T>
T ShieldingSourceChi2Fcn::sphericalThickness_imp( const size_t materialNum, const std::vector<T> &params ) const
{
  if( isGenericMaterial( materialNum ) )
    throw std::runtime_error( "sphericalThickness_imp: cant be called for generic materials" );

  return params.at( 2*m_nuclides.size() + 3*materialNum );
}

template<typename T>
T ShieldingSourceChi2Fcn::cylindricalRadiusThickness_imp( const size_t materialNum, const std::vector<T> &params ) const
{
  assert( !isGenericMaterial( materialNum ) );
  return params.at( 2*m_nuclides.size() + 3*materialNum );
}

template<typename T>
T ShieldingSourceChi2Fcn::cylindricalLengthThickness_imp( const size_t materialNum, const std::vector<T> &params ) const
{
  assert( !isGenericMaterial( materialNum ) );
  return params.at( 2*m_nuclides.size() + 3*materialNum + 1 );
}

template<typename T>
T ShieldingSourceChi2Fcn::rectangularWidthThickness_imp( const size_t materialNum, const std::vector<T> &params ) const
{
  assert( !isGenericMaterial( materialNum ) );
  return params.at( 2*m_nuclides.size() + 3*materialNum );
}

template<typename T>
T ShieldingSourceChi2Fcn::rectangularHeightThickness_imp( const size_t materialNum, const std::vector<T> &params ) const
{
  assert( !isGenericMaterial( materialNum ) );
  return params.at( 2*m_nuclides.size() + 3*materialNum + 1 );
}

template<typename T>
T ShieldingSourceChi2Fcn::rectangularDepthThickness_imp( const size_t materialNum, const std::vector<T> &params ) const
{
  assert( !isGenericMaterial( materialNum ) );
  return params.at( 2*m_nuclides.size() + 3*materialNum + 2 );
}

template<typename T>
T ShieldingSourceChi2Fcn::arealDensity_imp( const size_t materialNum, const std::vector<T> &params ) const
{
  if( !isGenericMaterial( materialNum ) )
    throw std::runtime_error( "arealDensity_imp: only valid for generic materials" );

  return params.at( 2*m_nuclides.size() + 3*materialNum + 1 );
}

template<typename T>
T ShieldingSourceChi2Fcn::atomicNumber_imp( const size_t materialNum, const std::vector<T> &params ) const
{
  if( !isGenericMaterial( materialNum ) )
    throw std::runtime_error( "atomicNumber_imp: only valid for generic materials" );

  return params.at( 2*m_nuclides.size() + 3*materialNum );
}


template<typename T>
T ShieldingSourceChi2Fcn::age_imp( const SandiaDecay::Nuclide *nuclide, const std::vector<T> &params ) const
{
  if( params.size() != numExpectedFitParameters() )
    throw std::runtime_error( "age_imp(...) invalid params size" );

  const size_t ind = nuclideIndex( nuclide );

  //If parameter is zero or positive, we will use this age.
  const T &par = params[2*ind + 1];
  if( scalar_of(par) >= -0.00001 )
    return (scalar_of(par) > 0.0) ? par : T(0.0);

  //Else the parameter value indicates the "defining" nuclide whose age should be
  // specified (a negative, constant, parameter - so no derivative info lost here).
  const double findex = -1.0*scalar_of(par);
  const int nearFIndex = static_cast<int>( std::round(findex) );

  if( (std::fabs(findex - nearFIndex) > 0.01) || (nearFIndex < 1) )
    throw std::runtime_error( "age_imp: invalid age-defining-nuclide parameter" );

  const size_t defining_nuc_age_index = 2*(nearFIndex - 1) + 1;
  if( defining_nuc_age_index >= params.size() )
    throw std::runtime_error( "age_imp: age-defining-nuclide index to large" );

  const T &defining_age = params[defining_nuc_age_index];
  if( scalar_of(defining_age) < -0.00001 )
    throw std::runtime_error( "age_imp: defining age is also less than zero (shouldnt happen)" );

  return (scalar_of(defining_age) > 0.0) ? defining_age : T(0.0);
}//age_imp(...)


template<typename T>
T ShieldingSourceChi2Fcn::volumeOfMaterial_imp( const size_t matn, const std::vector<T> &params ) const
{
  if( matn >= m_initial_shieldings.size() )
    throw std::runtime_error( "volumeOfMaterial_imp: invalid material index" );

  if( !m_initial_shieldings[matn].m_material )
    throw std::runtime_error( "volumeOfMaterial_imp: cant be called for generic material" );

  T inner_dim_1(0.0), inner_dim_2(0.0), inner_dim_3(0.0);
  T outer_dim_1(0.0), outer_dim_2(0.0), outer_dim_3(0.0);

  for( size_t index = 0; index <= matn; ++index )
  {
    if( !m_initial_shieldings[index].m_material )  //if a generic shielding
      continue;

    inner_dim_1 = outer_dim_1;
    inner_dim_2 = outer_dim_2;
    inner_dim_3 = outer_dim_3;

    switch( m_geometry )
    {
      case GeometryType::Spherical:
        outer_dim_1 += sphericalThickness_imp( index, params );
        break;

      case GeometryType::CylinderEndOn:
      case GeometryType::CylinderSideOn:
        outer_dim_1 += cylindricalRadiusThickness_imp( index, params );
        outer_dim_2 += cylindricalLengthThickness_imp( index, params );
        break;

      case GeometryType::Rectangular:
        outer_dim_1 += rectangularWidthThickness_imp( index, params );
        outer_dim_2 += rectangularHeightThickness_imp( index, params );
        outer_dim_3 += rectangularDepthThickness_imp( index, params );
        break;

      case GeometryType::NumGeometryType:
        assert( 0 );
        break;
    }//switch( m_geometry )
  }//for( int index = 0; index < matn; ++index )

  switch( m_geometry )
  {
    case GeometryType::Spherical:
      return (4.0/3.0)*PhysicalUnits::pi*( outer_dim_1*outer_dim_1*outer_dim_1
                                           - inner_dim_1*inner_dim_1*inner_dim_1 );

    case GeometryType::CylinderEndOn:
    case GeometryType::CylinderSideOn:
    {
      const T inner_vol = PhysicalUnits::pi * inner_dim_1 * inner_dim_1 * 2.0 * inner_dim_2;
      const T outer_vol = PhysicalUnits::pi * outer_dim_1 * outer_dim_1 * 2.0 * outer_dim_2;

      return outer_vol - inner_vol;
    }

    case GeometryType::Rectangular:
    {
      const T inner_vol = 8.0 * inner_dim_1 * inner_dim_2 * inner_dim_3;
      const T outer_vol = 8.0 * outer_dim_1 * outer_dim_2 * outer_dim_3;

      return outer_vol - inner_vol;
    }

    case GeometryType::NumGeometryType:
      assert( 0 );
      break;
  }//switch( m_geometry )

  assert( 0 );
  return T(0.0);
}//volumeOfMaterial_imp(...)


template<typename T>
T ShieldingSourceChi2Fcn::massFractionOfElement_imp( const size_t material_index,
                                                     const SandiaDecay::Nuclide *nuc,
                                                     const std::vector<T> &pars ) const
{
  // Value-only transcription of the double massFractionOfElement(...) - see that
  //  function for the full commentary on the parameter layout.
  assert( nuc );
  if( !nuc )
    throw std::runtime_error( "massFractionOfElement_imp: nullptr nuc" );

  if( material_index >= m_initial_shieldings.size() )
    throw std::logic_error( "massFractionOfElement_imp: invalid material index" );

  const ShieldingSourceFitCalc::ShieldingInfo &shielding = m_initial_shieldings[material_index];

  if( !shielding.m_material )
    throw std::runtime_error( "massFractionOfElement_imp: invalid input" );

  //If we arent fitting this mass fraction, return its initial (constant) fraction
  const short int atomic_num = nuc->atomicNumber;
  for( const auto &el_nucs : shielding.m_nuclideFractions_ )
  {
    if( !el_nucs.first || (el_nucs.first->atomicNumber != atomic_num) )
      continue;

    for( const std::tuple<const SandiaDecay::Nuclide *,double,bool> &nuc_info : el_nucs.second )
    {
      if( std::get<0>(nuc_info) == nuc )
      {
        if( !std::get<2>(nuc_info) )
          return T( std::get<1>(nuc_info) );
        break;
      }
    }//for( loop over nuclide information for this Element )
  }//for( loop over to check if we are actually fitting this mass fraction )

  //Count mass-fraction parameters from materials before this one
  size_t num_pre_el_coefs = 0;
  for( size_t pre_mat_index = 0; pre_mat_index < material_index; ++pre_mat_index )
  {
    const ShieldingSourceFitCalc::ShieldingInfo &pre_shield = m_initial_shieldings[pre_mat_index];
    if( !pre_shield.m_material ) //skip if generic material
      continue;

    for( const auto &el_nucs : pre_shield.m_nuclideFractions_ )
    {
      size_t num_fit_this_el = 0;
      for( const auto &nuc_info : el_nucs.second )
        num_fit_this_el += std::get<2>(nuc_info);

      if( num_fit_this_el > 1 )
        num_pre_el_coefs += (num_fit_this_el - 1);
    }//for( loop over nuclide fractions )
  }//for( loop over materials before current one )

  const std::tuple<const SandiaDecay::Nuclide *,double,bool> *initial_nuc_info = nullptr;
  const std::vector<std::tuple<const SandiaDecay::Nuclide *,double,bool>> *initial_el_info = nullptr;

  size_t nuc_index_in_el = 0, num_variable_nucs_in_el = 0;

  for( const auto &el_nucs : shielding.m_nuclideFractions_ )
  {
    const SandiaDecay::Element * const this_el = el_nucs.first;
    if( !this_el )
      throw std::logic_error( "massFractionOfElement_imp: nullptr element" );

    if( this_el->atomicNumber != atomic_num )
    {
      size_t num_fit_fracs = 0;
      for( const auto &nuc_info : el_nucs.second )
        num_fit_fracs += std::get<2>(nuc_info);

      if( num_fit_fracs > 0 )
        num_pre_el_coefs += (num_fit_fracs - 1);

      continue;
    }//if( not the element of interest )

    initial_el_info = &el_nucs.second;

    for( const auto &nuc_info : el_nucs.second )
    {
      num_variable_nucs_in_el += std::get<2>(nuc_info);

      if( !initial_nuc_info )
      {
        if( std::get<0>(nuc_info) == nuc )
          initial_nuc_info = &nuc_info;
        else
          nuc_index_in_el += std::get<2>(nuc_info);
      }//if( !initial_nuc_info )
    }//for( const auto &nuc_info : el_nucs.second )

    break;
  }//for( const auto &el_nucs : self_atten_nucs )

  if( !initial_el_info || !initial_nuc_info )
    throw std::runtime_error( "massFractionOfElement_imp: " + nuc->symbol
                              + " was not a self-attenuating nuclide in "
                              + shielding.m_material->name );

  if( num_variable_nucs_in_el <= 1 )
    throw std::logic_error( "massFractionOfElement_imp: invalid number of variable nucs for an element" );

  // If we arent fitting mass-fraction, we can return here.
  if( !std::get<2>(*initial_nuc_info) )
    return T( std::get<1>(*initial_nuc_info) );

  double totalfrac = 0.0;  //The total mass fraction of this element being fit
  for( const std::tuple<const SandiaDecay::Nuclide *,double,bool> &i : *initial_el_info )
  {
    if( std::get<2>(i) )
      totalfrac += std::get<1>(i);
  }//for( loop over nuclides of this element )

  size_t matmassfracstart = 2*m_nuclides.size() + 3*m_initial_shieldings.size() + num_pre_el_coefs;

  const size_t numfraccoefs = num_variable_nucs_in_el - 1;
  const size_t thismatmassfrac = matmassfracstart + nuc_index_in_el;

  T frac(1.0);
  for( size_t index = matmassfracstart; index < thismatmassfrac; ++index )
    frac *= (1.0 - pars.at(index));

  if( nuc_index_in_el != numfraccoefs )
    frac *= pars.at(thismatmassfrac);

  const T massFrac = totalfrac * frac;

  if( (std::isnan)(scalar_of(massFrac)) || (std::isinf)(scalar_of(massFrac)) )
    throw std::runtime_error( "massFractionOfElement_imp: invalid parameters" );

  return massFrac;
}//massFractionOfElement_imp(...)


template<typename T>
T ShieldingSourceChi2Fcn::activityOfSelfAttenSource_imp( const SandiaDecay::Nuclide *nuclide,
                                                         const std::vector<T> &params ) const
{
  assert( nuclide );
  if( !nuclide )
    throw std::runtime_error( "activityOfSelfAttenSource_imp: called with null nuclide" );

  assert( isSelfAttenSource(nuclide) );

  bool foundSrc = false;
  T activity(0.0);

  const size_t num_materials = m_initial_shieldings.size();
  for( size_t material_index = 0; material_index < num_materials; ++material_index )
  {
    const ShieldingSourceFitCalc::ShieldingInfo &shield = m_initial_shieldings[material_index];

    const std::shared_ptr<const Material> &mat = shield.m_material;
    if( !mat )  //if a generic shielding
      continue;

    // Determine if nuclide is a self-attenuating source of this shielding
    const std::tuple<const SandiaDecay::Nuclide *,double,bool> *self_att_pos = nullptr;
    for( const auto &el_nucs : shield.m_nuclideFractions_ )
    {
      if( !el_nucs.first || (el_nucs.first->atomicNumber != nuclide->atomicNumber) )
        continue;

      for( const auto &nuc_info : el_nucs.second )
      {
        if( std::get<0>(nuc_info) == nuclide )
        {
          self_att_pos = &nuc_info;
          break;
        }
      }//for( const auto &nuc_info : el_nucs.second )
    }//for( const auto &el_nucs : shield.m_nuclideFractions_ )

    if( !self_att_pos )
      continue;

    foundSrc = true;

    T massFrac(0.0);
    if( std::get<2>(*self_att_pos) )
      massFrac = massFractionOfElement_imp( material_index, nuclide, params );
    else
      massFrac = T( std::get<1>(*self_att_pos) );

    const T vol = volumeOfMaterial_imp( material_index, params );
    const double element_density = elementFractionOfShielding( material_index, nuclide ) * mat->density;
    const T mass_grams = massFrac * element_density * vol / PhysicalUnits::gram;
    activity += mass_grams * nuclide->activityPerGram();
  }//for( loop over materials )

  if( !foundSrc )
    throw std::runtime_error( "activityOfSelfAttenSource_imp: " + nuclide->symbol
                              + " is not a self-attenuating source" );

  return activity;
}//activityOfSelfAttenSource_imp(...)


template<typename T>
T ShieldingSourceChi2Fcn::activity_imp( const SandiaDecay::Nuclide *nuclide, const std::vector<T> &params ) const
{
  if( params.size() != numExpectedFitParameters() )
    throw std::runtime_error( "activity_imp(...) invalid params size" );

  if( isSelfAttenSource(nuclide) )
    return activityOfSelfAttenSource_imp( nuclide, params );

  const size_t ind = nuclideIndex( nuclide );
  return params[2*ind] * sm_activityUnits;
}//activity_imp(...)


template<typename T>
void ShieldingSourceChi2Fcn::cluster_peak_activities_imp( std::map<double,T> &energy_count_map,
                  const std::vector<std::pair<double,double>> &energie_widths,
                  SandiaDecay::NuclideMixture &mixture,
                  const T &act, const T &age,
                  const double photopeakClusterSigma,
                  const double energyToCluster,
                  const bool accountForDecayDuringMeas,
                  const double measDuration )
{
  if( energie_widths.empty() )
    return;

  if( energy_count_map.empty() )
  {
    for( const std::pair<double,double> &dp : energie_widths )
      energy_count_map[dp.first] = T(0.0);
  }//if( energy_count_map.empty() )

  if( mixture.numInitialNuclides() != 1 )
    throw std::runtime_error( "cluster_peak_activities_imp: mixture must have exactly one parent nuclide" );

  const SandiaDecay::Nuclide * const nuclide = mixture.initialNuclide(0);
  assert( nuclide );

  const double age_val = scalar_of( age );

  // The gamma yields, and the parent-activity normalization, as a function of age - the
  //  decay calculations are not differentiable, so when the age carries derivative
  //  information (it is being fit), the derivative of each yield with respect to age is
  //  computed by numeric differencing and chained back through the age Jet
  //  (same approach as RelActCalcAuto's peaks_for_energy_range_imp).
  auto gammas_at_age = [&mixture, accountForDecayDuringMeas, measDuration]( const double an_age )
                                                  -> std::vector<SandiaDecay::EnergyRatePair> {
    if( accountForDecayDuringMeas && (measDuration > 0.0)
        && !IsNan(measDuration) && !IsInf(measDuration) )
      return decay_during_meas_corrected_gammas( mixture, an_age, measDuration );
    return mixture.photons( an_age, SandiaDecay::NuclideMixture::OrderByEnergy );
  };//gammas_at_age

  const std::vector<SandiaDecay::EnergyRatePair> gammas = gammas_at_age( age_val );

  //'gammas' have the activity of the original parent decreased by aging by 'age', but we
  //  want the parent to have 'sm_activityUnits' activity at 'age' - so a correction factor.
  //  A stable or fully-decayed parent has zero activity (would divide by zero); in that case
  //  it emits nothing, so a scale factor of 0 gives the correct (zero) contribution.
  auto safe_age_sf = []( const double parent_activity ) -> double {
    return ((parent_activity > 0.0) && !IsInf(parent_activity))
              ? (sm_activityUnits / parent_activity) : 0.0;
  };
  const double age_sf = safe_age_sf( mixture.activity( age_val, nuclide ) );

  // Decide if we need the age derivative, and if so compute forward/backward differences
  bool age_has_deriv = false;
  if constexpr ( !std::is_same_v<T,double> )
  {
    for( int i = 0; i < T::DIMENSION; ++i )
      age_has_deriv = (age_has_deriv || (age.v[i] != 0.0));
  }

  std::vector<SandiaDecay::EnergyRatePair> gammas_fwd, gammas_bwd;
  double forward_dt = -1.0, backward_dt = -1.0;
  double age_sf_fwd = 0.0, age_sf_bwd = 0.0;

  if( age_has_deriv )
  {
    // Step size heuristics, adapted from RelActCalcAuto: at large ages the yields barely
    //  change, so larger steps avoid a zero derivative from float rounding.
    const double half_life = nuclide->halfLife;
    if( age_val > 0.1*half_life )
    {
      if( age_val > 5.0*half_life )
        forward_dt = backward_dt = 0.1*age_val;
      else if( age_val > 2.5*half_life )
        forward_dt = backward_dt = 0.01*age_val;
      else
        forward_dt = backward_dt = 0.001*age_val;
    }else
    {
      forward_dt = std::min( 0.01*age_val, 0.001*half_life );
      if( forward_dt <= 0.0 )
        forward_dt = 0.001*half_life;  //age is zero
      if( age_val > 0.0 )
        backward_dt = std::min( 0.1*age_val, 0.001*half_life );
    }//if( age_val > 0.1*half_life ) / else

    gammas_fwd = gammas_at_age( age_val + forward_dt );
    age_sf_fwd = safe_age_sf( mixture.activity( age_val + forward_dt, nuclide ) );
    assert( gammas_fwd.size() == gammas.size() );

    if( backward_dt > 0.0 )
    {
      gammas_bwd = gammas_at_age( age_val - backward_dt );
      age_sf_bwd = safe_age_sf( mixture.activity( age_val - backward_dt, nuclide ) );
      assert( gammas_bwd.size() == gammas.size() );
    }
  }//if( age_has_deriv )

  for( size_t gamma_index = 0; gamma_index < gammas.size(); ++gamma_index )
  {
    const SandiaDecay::EnergyRatePair &aep = gammas[gamma_index];

    // Which fit-peak (if any) this gamma line clusters into - the same rule as the double
    //  cluster_peak_activities(...)
    const std::vector<std::pair<double,double>>::const_iterator epos
              = nearestClusterWindow( aep.energy, energie_widths, photopeakClusterSigma );
    if( epos == energie_widths.end() )
      continue;

    if( energyToCluster > 0.0 )
    {
      const double dist = std::fabs( (energyToCluster - epos->first) / epos->second );
      if( dist > photopeakClusterSigma )
        continue;
    }//if( energyToCluster > 0.0 )

    const double energy = epos->first;

    if( energy_count_map.count( energy ) == 0 )
      throw std::runtime_error( "cluster_peak_activities_imp: logic error - energy not in map" );

    // The age-dependent part of the contribution: yield(age) * age_sf(age)
    const double f_val = aep.numPerSecond * age_sf;

    T f_jet( f_val );

    if( age_has_deriv )
    {
      if constexpr ( !std::is_same_v<T,double> )
      {
        assert( gamma_index < gammas_fwd.size() );
        assert( std::fabs(gammas_fwd[gamma_index].energy - aep.energy) < 1.0E-6 );
        const double f_plus = gammas_fwd[gamma_index].numPerSecond * age_sf_fwd;

        double df_dage;
        if( backward_dt > 0.0 )
        {
          assert( gamma_index < gammas_bwd.size() );
          assert( std::fabs(gammas_bwd[gamma_index].energy - aep.energy) < 1.0E-6 );
          const double f_minus = gammas_bwd[gamma_index].numPerSecond * age_sf_bwd;

          // Second-order central difference, valid for unequal step sizes
          const double hf = forward_dt, hb = backward_dt;
          df_dage = (hb*hb*f_plus - hf*hf*f_minus + (hf*hf - hb*hb)*f_val)
                    / (hf*hb*(hf + hb));
        }else
        {
          df_dage = (f_plus - f_val) / forward_dt;
        }

        f_jet.v = df_dage * age.v;  //chain rule back through however age depends on the fit parameters
      }//if constexpr ( !std::is_same_v<T,double> )
    }//if( age_has_deriv )

    const T contribution = act * f_jet / sm_activityUnits;
    energy_count_map[energy] += contribution;
  }//for( loop over gammas )
}//cluster_peak_activities_imp(...)



/** Integrates every calculator on the line path where it applies, else the element path;
 `cascade_log` (double only) also receives the cascade-summing correction each applied.
 Defined in VolumetricLineIntegration_imp.hpp (included at the end of this header). */
template<typename T>
void integrate_volumetric_calculators( const std::vector<std::unique_ptr<DistributedSrcCalcT<T>>> &calculators,
                                       const bool multithread,
                                       std::vector<VolumetricCascadeLog> *cascade_log = nullptr );

/** The effective-shielding components of every calculator (line path where it applies, else
 #integrate_effective_shielding).  Defined in VolumetricLineIntegration_imp.hpp. */
inline std::vector<EffShieldComponents> integrate_effective_shielding_all(
                          const std::vector<std::unique_ptr<DistributedSrcCalcT<double>>> &calculators,
                          const bool multithread );


/** The FEP half-window policy (see the declaration): fitted peak, else detector resolution, else
 the fallback.

 Half-width of the full-energy-peak window at `energy`, for the survival-removal coefficient
   (plan 3.4).  CeeLo's convention is a +-half-window, so this is FWHM/2 = 1.17741*sigma - pinning
   a definition that otherwise has a factor-2.35 of ambiguity between sigma, FWHM and FWHM/2.

   Preference order: the width of the FITTED peak this model energy belongs to (that is the actual
   window the observable was integrated over), then the detector's resolution function, and finally
   a 1.0 keV fallback.

   The fallback is deliberate policy: silently applying NO credit is not the neutral choice it looks
   like, it is the choice `mu_rem = mu_total`, which is just as wrong as a slightly mis-sized window
   and is wrong in a fixed direction (always over-attenuating).  A slightly wrong answer beats a
   silently unanswered one.  1.0 keV is a half-width, matching this function's +-half-window
   convention and CeeLo's kDefaultFepWindowKeV = 0.75 keV; it is a plausible HPGe FWHM/2 across the
   range (a GEM35-70 runs ~0.40 keV at 60 keV rising to ~0.93 keV at 1332 keV), so where it is wrong
   it errs slightly generous at low energy.

   Note the credit grows steeply with the window, and too wide a one over-credits forward Compton
   scatters that really landed outside the peak - so the two measured branches above are always
   preferred, and this is only reached when the model has no width information at all.
 */
inline double ShieldingSourceChi2Fcn::fepWindowKeV( const double energy,
                          const std::vector<std::pair<double,double>> &energie_widths ) const
{
  double best_sigma = -1.0, best_dE = std::numeric_limits<double>::max();
  for( const std::pair<double,double> &ew : energie_widths )
  {
    const double dE = std::fabs( ew.first - energy );
    if( (ew.second > 0.0) && (dE < best_dE) ){ best_dE = dE; best_sigma = ew.second; }
  }

  // Only trust a peak that really is this line - a few sigma away it is a different peak.
  if( (best_sigma > 0.0) && (best_dE <= 4.0*best_sigma) )
    return 1.17741 * best_sigma;

  if( m_detector && m_detector->hasResolutionInfo() )
  {
    try
    {
      const float fwhm = m_detector->peakResolutionFWHM( static_cast<float>(energy) );
      if( fwhm > 0.0f )
        return 0.5 * fwhm;
    }catch( std::exception & ){ }
  }

  return sm_default_fep_window_keV;
}//fepWindowKeV(...)


template<typename T>
T ShieldingSourceChi2Fcn::pointLayerOpticalDepth( const Material *material, const double energy, const T &chord,
                                    const std::vector<std::pair<double,double>> &energie_widths ) const
{
  return chord * fep_survival_removal_coefficient( material, energy, fepWindowKeV( energy, energie_widths ),
                                                   std::max( 0.0, scalar_of(chord) ) );
}//pointLayerOpticalDepth(...)


template<typename T>
std::vector<std::unique_ptr<DistributedSrcCalcT<T>>> ShieldingSourceChi2Fcn::build_volumetric_calculators(
                        const std::vector<T> &params,
                        NucMixtureCache &mixturecache,
                        const std::vector<std::pair<double,double>> &energie_widths,
                        std::vector<PeakDetail> *log_info,
                        const VolumetricCalcSet which ) const
{
  using namespace std;

  using namespace ceres;

  typedef std::map<double,T> EnergyCountMapT;

  const size_t nMaterials = m_initial_shieldings.size();

  std::vector<std::unique_ptr<DistributedSrcCalcT<T>>> calculators;

  // Cascade-summing: partner-energy constants shared by every calculator this
  //  build creates; per-material partner attenuation coefficients are cached,
  //  and nuclides whose maximum possible summing effect is negligible (at the
  //  closest-approach solid angle, unattenuated - an upper bound) skip the
  //  per-element correction entirely.
  std::shared_ptr<typename DistributedSrcCalcT<T>::CascadeBlock> cascade_block;
  std::map<const Material *, std::vector<double>> cascade_mat_mu;
  std::map<const SandiaDecay::Nuclide *, bool> cascade_nuc_active;
  // The calculator only exists with the option on (which the cascade part of sum peaks needs too).
  // The held single-scatter correction, its ratios per `partner_energies` (one snapshot per build).
  std::shared_ptr<const CascadeScatterModel::Correction> cascade_scatter;
  if( m_cascadeCalc && m_options.correct_for_cascade_summing && m_detector && m_detector->isValid() )
  {
    cascade_scatter = cascadeScatterCorrection();
    cascade_block = std::make_shared<typename DistributedSrcCalcT<T>::CascadeBlock>();
    cascade_block->calc = m_cascadeCalc.get();
    cascade_block->partner_energies = m_cascadeCalc->allPartnerEnergies();
    cascade_block->partner_fep_int = m_cascadeCalc->partnerFepIntrinsic();
    cascade_block->partner_tot_int = m_cascadeCalc->partnerTotIntrinsic();
    cascade_block->air_mu = m_cascadePartnerAirMu;
    const size_t npartner = cascade_block->partner_energies.size();
    if( (cascade_block->partner_fep_int.size() != npartner)
       || (cascade_block->partner_tot_int.size() != npartner)
       || (cascade_block->air_mu.size() != npartner) )
      throw std::logic_error( "build_volumetric_calculators: cascade partner tables out of step" );
  }//if( m_cascadeCalc )

  const auto cascade_mu_for_material = [&]( const Material * const mat ) -> const std::vector<double> & {
    std::vector<double> &mus = cascade_mat_mu[mat];
    if( mus.empty() && cascade_block )
    {
      mus.reserve( cascade_block->partner_energies.size() );
      for( const double energy : cascade_block->partner_energies )
        mus.push_back( transmition_length_coefficient( mat, energy ) );
    }
    return mus;
  };

  const auto cascade_active_for_nuclide = [&]( const SandiaDecay::Nuclide * const src,
                                               const double src_age ) -> bool {
    if( !cascade_block )
      return false;
    const auto pos = cascade_nuc_active.find( src );
    if( pos != std::end(cascade_nuc_active) )
      return pos->second;

    const bool active = cascadeActiveForNuclide( src, src_age );
    cascade_nuc_active[src] = active;
    return active;
  };//cascade_active_for_nuclide


  for( size_t material_index = 0; material_index < nMaterials; ++material_index )
  {
    const ShieldingSourceFitCalc::ShieldingInfo &shield = m_initial_shieldings[material_index];
    const std::shared_ptr<const Material> material = shield.m_material;

    if( !material )
      continue;

    std::vector<const SandiaDecay::Nuclide *> combined_srcs;
    const std::vector<ShieldingSourceFitCalc::TraceSourceInfo> &trace_srcs = shield.m_traceSources;
    for( const ShieldingSourceFitCalc::TraceSourceInfo &p : trace_srcs )
      combined_srcs.push_back( p.m_nuclide );

    for( const auto &el_nucs : shield.m_nuclideFractions_ )
    {
      for( const std::tuple<const SandiaDecay::Nuclide *,double,bool> &nuc : el_nucs.second )
      {
        if( std::get<0>(nuc) )
          combined_srcs.push_back( std::get<0>(nuc) );
      }
    }//for( const auto &el_nucs : shield.m_nuclideFractions_ )

    if( combined_srcs.empty() )
      continue;

    if( m_detector && m_detector->isFixedGeometry() )
      throw std::logic_error( "Self-attenuating and trace sources are not allowed for"
                              " fixed geometry detector response functions." );

    DistributedSrcCalcT<T> baseCalculator;
    baseCalculator.m_geometry = m_geometry;
    baseCalculator.m_materialIndex = material_index;
    baseCalculator.m_attenuateForAir = m_options.attenuate_for_air;
    baseCalculator.m_isInSituExponential = false;
    baseCalculator.m_inSituRelaxationLength = -1.0;

    const double det_radius = (m_detector ? 0.5*m_detector->detectorDiameter() : 0.5*PhysicalUnits::cm);
    const double det_setback = (m_detector ? m_detector->detectorSetback() : 0.0);
    baseCalculator.m_detector = detector_geom_from_config( m_geometry, T(m_distance),
                                                           det_radius, det_setback,
                                                           m_sourceOffsets[0], m_sourceOffsets[1] );

    // Resolved once (single-threaded) in #create; null response => legacy flat-disk behavior.
    baseCalculator.m_effMethod = m_resolvedVolEffMethod;
    baseCalculator.m_effResponse = m_volEffResponse;

    for( size_t src_index = 0; src_index < combined_srcs.size(); ++src_index )
    {
      const SandiaDecay::Nuclide *src = combined_srcs[src_index];
      const bool is_trace = (src_index < trace_srcs.size());

      T actPerVol(0.0);

      // Variant 2: set true for the volumetric-normalized trace types (TotalActivity, in-situ
      //  exponential) so the created calculators fold 1/vol (or 1/norm) into the integrand
      //  instead of dividing actPerVol here.  Stays false in variants 0/1.
      bool normalizeByVolume = false;

      if( is_trace )
      {
        const T act = activity_imp( src, params );

        switch( trace_srcs[src_index].m_type )
        {
          case TraceActivityType::TotalActivity:
          {
#if( VOL_CALC_VARIANT == 2 )
            // Reformulation: carry the numerator (act) and fold 1/vol into the integrand weight
            //  (see eval_*), so value+derivative stay continuous through zero thickness.  The
            //  per-volume normalization happens inside eval_*, so the shell volume is not needed here.
            actPerVol = act;
            normalizeByVolume = true;
#elif( VOL_CALC_VARIANT == 0 )
            // Original: act/vol, guarded so an exactly-zero shell volume yields 0 (a flat,
            //  zero-derivative contribution) rather than Inf/NaN.  (Flagged by check_for_fit_warnings.)
            const T vol = volumeOfMaterial_imp( material_index, params );
            actPerVol = (scalar_of(vol) > 0.0) ? (act / vol) : T(0.0);
#else
            #error "Unknown VOL_CALC_VARIANT"
#endif
            break;
          }

          case TraceActivityType::ActivityPerCm3:
            actPerVol = act / PhysicalUnits::cm3;
            break;

          case TraceActivityType::ActivityPerGram:
            actPerVol = act * static_cast<double>(material->density) / PhysicalUnits::g;
            break;

          case TraceActivityType::ExponentialDistribution:
          {
            //actually activity of the entire soil-column, per surface area
            actPerVol = act / PhysicalUnits::m2;

#if( VOL_CALC_VARIANT == 2 )
            // Reformulation: carry act/m^2 as the numerator and fold 1/norm into the integrand
            //  weight (see eval_*), so do not divide by the depth-integral here.
            //
            // eval_* and the line path use the single (innermost) source-shell exponential forms -
            //  the physical in-situ case, where the soil column is the only/innermost layer.  A
            //  nested exponential source (any layer inside the soil, even a zero-volume generic
            //  one) would be mis-normalized, so refuse it rather than silently apply the wrong
            //  weight.  (calculator->m_inSituRelaxationLength validity is asserted below.)
            if( material_index != 0 )
              throw std::runtime_error( "An in-situ (exponentially distributed) trace source must be"
                                        " in the innermost shielding layer." );
            normalizeByVolume = true;
#elif( VOL_CALC_VARIANT == 0 )
            const double relaxation_len = trace_srcs[src_index].m_relaxationDistance;
            assert( relaxation_len > 0.0 );

            // Normalize by the depth-integral over the shell, `norm` (a volume-like factor that
            //  -> 0 as the shell dimension R -> 0).  Computed per geometry, then divided once below.
            const double L = relaxation_len;
            T norm(0.0);
            switch( m_geometry )
            {
              case GeometryType::Spherical:
              {
                const T R = sphericalThickness_imp( material_index, params );
                norm = 4*PhysicalUnits::pi * L * (L*L*(2.0 - 2.0*exp(-R/L)) - 2.0*L*R + R*R);
                break;
              }//case GeometryType::Spherical:

              case GeometryType::Rectangular:
              case GeometryType::CylinderEndOn:
              {
                T R(0.0);
                if( m_geometry == GeometryType::Rectangular )
                  R = 2.0 * rectangularDepthThickness_imp( material_index, params );
                else
                  R = 2.0 * cylindricalLengthThickness_imp( material_index, params );

                norm = L * (1.0 - exp(-R / L));
                break;
              }//case Rectangular or CylinderEndOn

              case GeometryType::CylinderSideOn:
              {
                const T R = cylindricalRadiusThickness_imp( material_index, params );
                norm = 2.0 * L * PhysicalUnits::pi * (L*(exp(-R/L) - 1.0) + R);
                break;
              }//case GeometryType::CylinderSideOn:

              case GeometryType::NumGeometryType:
                assert( 0 );
                break;
            }//switch( m_geometry )

            // Original: divide by the depth-integral.  UNGUARDED - norm -> 0 as R -> 0 gives Inf/NaN.
            actPerVol /= norm;
#else
            #error "Unknown VOL_CALC_VARIANT"
#endif

            break;
          }//case TraceActivityType::ExponentialDistribution:

          case TraceActivityType::NumTraceActivityType:
            assert( 0 );
            throw std::runtime_error( "Invalid trace activity type" );
        }//switch( trace_srcs[src_index].m_type )
      }else
      {
        const double actPerMass = src->activityPerGram() / PhysicalUnits::gram;
        const T massFract = massFractionOfElement_imp( material_index, src, params );
        const double element_density = elementFractionOfShielding( material_index, src ) * material->density;
        actPerVol = actPerMass * massFract * element_density;
      }//if( is_trace ) / else

      const T thisage = age_imp( src, params );

      if( mixturecache.find(src) == mixturecache.end() )
        mixturecache[src].addNuclideByActivity( src, sm_activityUnits );

      EnergyCountMapT local_energy_count_map;

      // Clusters this source's emissions into `local_energy_count_map`.  When a log was asked for
      //  (display path, T=double only), route through the logging overload so the PeakDetailSrc
      //  entries get filled; the arithmetic is otherwise identical.
      const auto cluster_src = [&]( const double energyToCluster ) {
        if constexpr ( std::is_same_v<T,double> )
        {
          if( log_info )
          {
            cluster_peak_activities( local_energy_count_map, energie_widths, mixturecache[src],
                                     actPerVol, thisage, m_options.photopeak_cluster_sigma,
                                     energyToCluster, m_options.account_for_decay_during_meas,
                                     m_realTime, log_info );
            return;
          }
        }

        cluster_peak_activities_imp( local_energy_count_map, energie_widths, mixturecache[src],
                                     actPerVol, thisage, m_options.photopeak_cluster_sigma,
                                     energyToCluster, m_options.account_for_decay_during_meas,
                                     m_realTime );
      };//cluster_src

      if( m_options.multiple_nucs_contribute_to_peaks )
      {
        cluster_src( -1.0 );
      }else
      {
        for( const PeakDef &peak : m_peaks )
        {
          if( (peak.parentNuclide() == src)
              && (peak.decayParticle() || (peak.sourceGammaType() == PeakDef::AnnihilationGamma)) )
          {
            cluster_src( peak.gammaParticleEnergy() );
          }
        }//for( const PeakDef &peak : m_peaks )
      }//if( m_options.multiple_nucs_contribute_to_peaks ) / else

      // What to integrate: each clustered line, and/or the pure cascade sums into each sum-peak
      //  window holding no line of this source (`pure_sum_tol` > 0; see
      //  DistributedSrcCalcT::m_cascadePureSumTol) - a unit-intensity line at the window's energy,
      //  emitted at the parent's decay rate.
      struct CalcJob
      {
        double energy;
        T activity;
        double pure_sum_tol;
      };
      std::vector<CalcJob> jobs;
      if( which != VolumetricCalcSet::PureSums )
      {
        for( const typename EnergyCountMapT::value_type &energy_count : local_energy_count_map )
          jobs.push_back( CalcJob{ energy_count.first, energy_count.second, 0.0 } );
      }

      if( (which != VolumetricCalcSet::Lines) && cascade_block )
      {
        const double per_parent = pureSumPerParent( src, scalar_of(thisage) );
        const double meas_avg = m_options.account_for_decay_during_meas
                                  ? decayDuringMeasurementFactor( src, m_realTime ) : 1.0;
        for( const std::pair<double,double> &window : m_sumPeakWindows )
        {
          // The map holds a (zero) entry for every fit peak, so a window has a line of this source
          //  only if its entry is structurally non-zero.  (The pure-sum integrand is zero anyway
          //  when the engine finds a line in the window - this just saves the integration.)
          const typename EnergyCountMapT::const_iterator line_pos = local_energy_count_map.find( window.first );
          const bool has_line = (line_pos != std::end(local_energy_count_map))
                                && ((scalar_of(line_pos->second) != 0.0) || has_active_lanes(line_pos->second));
          if( (per_parent > 0.0) && !has_line )
            jobs.push_back( CalcJob{ window.first, T(actPerVol * (per_parent * meas_avg)), window.second } );
        }
      }//if( pure cascade sums wanted )

      for( const CalcJob &job : jobs )
      {
        // Skip only a *structurally* empty energy (no emission here).  A count that is zero in
        //  value but still carries a derivative lane - e.g. a trace/self-attenuating activity (or
        //  mass fraction) sitting at exactly zero at this evaluation - must NOT be dropped: doing
        //  so zeroes that parameter's Jacobian column and strands the fit at zero, unable to move
        //  off it.  For T = double, has_active_lanes() is always false, so this prunes exactly as
        //  before.
        if( scalar_of(job.activity) == 0.0 && !has_active_lanes(job.activity) )
          continue;

        auto calculator = std::make_unique<DistributedSrcCalcT<T>>( baseCalculator );

        calculator->m_nuclide = src;
        calculator->m_energy = job.energy;
        calculator->m_srcVolumetricActivity = job.activity;
        calculator->m_normalizeByVolume = normalizeByVolume;
        calculator->m_cascadePureSumTol = job.pure_sum_tol;

        if( m_options.attenuate_for_air )
          calculator->m_airTransLenCoef = transmission_length_coefficient_air( job.energy );
        else
          calculator->m_airTransLenCoef = 0.0;

        if( is_trace && (trace_srcs[src_index].m_type == TraceActivityType::ExponentialDistribution) )
        {
          calculator->m_isInSituExponential = true;
          calculator->m_inSituRelaxationLength = trace_srcs[src_index].m_relaxationDistance;
          assert( calculator->m_inSituRelaxationLength > 0.0 );
        }//if( exponentially distributed trace source )

        std::array<T,3> outer_dims = { T(0.0), T(0.0), T(0.0) };

        for( size_t subMat = 0; subMat < nMaterials; ++subMat )
        {
          typename DistributedSrcCalcT<T>::ShellInfo shell;

          if( isGenericMaterial( subMat ) )
          {
            // A generic material at the very centre has zero volume and attenuates nothing, but it
            //  is still pushed (with zero dims) so that `m_shells` stays indexed by SHIELDING index:
            //  m_materialIndex is used both to index m_shells and, elsewhere, m_initial_shieldings
            //  (inSituEmittingArea, volumeOfMaterial).  Skipping it used to shift every later shell
            //  down by one against m_materialIndex.  Every interval/walk routine reports a zero-dim
            //  shell as never crossed, and split_source_subdomains drops the degenerate tiles.
            const T an = atomicNumber_imp( subMat, params );
            const T ad = arealDensity_imp( subMat, params );

            shell.dims = outer_dims;
            shell.trans_len_coef = transmission_coefficient_generic_imp( an, ad, calculator->m_energy );
            // No survival credit for AN/AD shells: the generic parameterization has no Compton
            //  sub-coefficient to credit, so this degrades to mu_total by construction.
            shell.fep_trans_len_coef = shell.trans_len_coef;
            shell.type = ShellType::Generic;
            shell.areal_density = scalar_of( ad );
            shell.effective_an = scalar_of( an );

            if( cascade_block )
            {
              // Total (dimensionless) attenuation per partner energy; the
              //  parameter (Jet) dependence of the primary line is carried by
              //  trans_len_coef - here we take the scalar AN/AD (a generic
              //  shield's derivative through the cascade factor is dropped).
              shell.cascade_mu.reserve( cascade_block->partner_energies.size() );
              for( const double energy : cascade_block->partner_energies )
                shell.cascade_mu.push_back( scalar_of( transmission_coefficient_generic_imp(
                                        an, ad, energy ) ) );
            }

            calculator->m_shells.push_back( shell );
            continue;
          }//if( isGenericMaterial( subMat ) )

          // `facing_thick` is this layer's thickness ALONG THE DETECTOR DIRECTION - the same
          //  dimension `pastDetector` below tests - which is the depth the Rayleigh deflection
          //  loss of an outer shield is evaluated at.
          T facing_thick( 0.0 );
          switch( m_geometry )
          {
            case GeometryType::Spherical:
              facing_thick = sphericalThickness_imp( subMat, params );
              outer_dims[0] += facing_thick;
              break;

            case GeometryType::CylinderEndOn:
            case GeometryType::CylinderSideOn:
              outer_dims[0] += cylindricalRadiusThickness_imp( subMat, params );
              outer_dims[1] += cylindricalLengthThickness_imp( subMat, params );
              facing_thick = (m_geometry == GeometryType::CylinderEndOn)
                               ? cylindricalLengthThickness_imp( subMat, params )
                               : cylindricalRadiusThickness_imp( subMat, params );
              break;

            case GeometryType::Rectangular:
              outer_dims[0] += rectangularWidthThickness_imp( subMat, params );
              outer_dims[1] += rectangularHeightThickness_imp( subMat, params );
              facing_thick = rectangularDepthThickness_imp( subMat, params );
              outer_dims[2] += facing_thick;
              break;

            case GeometryType::NumGeometryType:
              assert( 0 );
              break;
          }//switch( m_geometry )

          // Beside or behind the detector the shell faces it along whichever axis points most toward
          //  it - the one the gammas leave through - not the detector axis.  (In front this gives the
          //  same dimension as above.)
          if( m_extendedScene )
          {
            const DetectorGeomT<double> dg = detector_geom_from_config<double>( m_geometry, m_distance,
                                                    0.0, 0.0, m_sourceOffsets[0], m_sourceOffsets[1] );
            const double ax = std::fabs( dg.position[0] ), ay = std::fabs( dg.position[1] ),
                         az = std::fabs( dg.position[2] );
            switch( m_geometry )
            {
              case GeometryType::Spherical:
                break;
              case GeometryType::CylinderEndOn:
              case GeometryType::CylinderSideOn:
                facing_thick = (az >= std::hypot( ax, ay ))
                                 ? cylindricalLengthThickness_imp( subMat, params )
                                 : cylindricalRadiusThickness_imp( subMat, params );
                break;
              case GeometryType::Rectangular:
                facing_thick = ((az >= ax) && (az >= ay)) ? rectangularDepthThickness_imp( subMat, params )
                               : ((ax >= ay) ? rectangularWidthThickness_imp( subMat, params )
                                             : rectangularHeightThickness_imp( subMat, params ));
                break;
              case GeometryType::NumGeometryType:
                break;
            }//switch( m_geometry )
          }//if( m_extendedScene )

          // Every shell must stay in front of the detector-face plane, whatever the offsets: a shell
          //  reaching beside the detector is not modelled (see detector_face_plane_clearance), so
          //  this compares the extent along the axis with the ON-AXIS distance.  (It used to compare
          //  with the offset-aware distance, which accepted such shells - and, for a sphere, ones
          //  the detector body sits inside.)
          //  An extended scene (see extendedScene()) is limited by the detector's outside instead.
          const double scalar_outer[3] = { scalar_of(outer_dims[0]), scalar_of(outer_dims[1]),
                                           scalar_of(outer_dims[2]) };
          const bool pastDetector = m_extendedScene
                        ? !(detector_enclosure_clearance( m_volEffResponse->descriptor, m_geometry,
                                     scalar_outer, m_distance, m_sourceOffsets[0], m_sourceOffsets[1] ) > 0.0)
                        : (detector_face_plane_clearance( m_geometry, scalar_outer, m_distance ) < 0.0);

          if( pastDetector && !(m_detector && m_detector->isFixedGeometry()) )
            throw std::runtime_error( "expected_peak_counts_imp: radius > distance" );

          const std::shared_ptr<const Material> &sub_material = m_initial_shieldings[subMat].m_material;

          shell.dims = outer_dims;
          shell.trans_len_coef = T( transmition_length_coefficient( sub_material.get(),
                                                                    calculator->m_energy ) );
          // The Rayleigh deflection loss is applied to layers OUTSIDE the emitting one only - the
          //  matrix self-selects a skin, so its full extent would be the wrong depth.
          const double rayleigh_thick = (subMat > calculator->m_materialIndex)
                                          ? std::max( 0.0, scalar_of(facing_thick) ) : 0.0;
          shell.fep_trans_len_coef = T( fep_survival_removal_coefficient( sub_material.get(),
                                              calculator->m_energy,
                                              fepWindowKeV( calculator->m_energy, energie_widths ),
                                              rayleigh_thick ) );
          shell.type = ShellType::Material;
          shell.density = sub_material->density;
          shell.effective_an = material_mass_weighted_atomic_number( *sub_material );
          shell.hydrogen_mass_frac = material_hydrogen_mass_fraction( *sub_material );

          if( cascade_block )
            shell.cascade_mu = cascade_mu_for_material( sub_material.get() );

          calculator->m_shells.push_back( shell );
        }//for( size_t subMat = 0; subMat < nMaterials; ++subMat )

        if( calculator->m_shells.empty() )
          throw std::logic_error( "No source/shielding sphere for calculator" );

        // A pure-sum calculator IS the cascade sums, so is not subject to the negligible-summing skip.
        if( cascade_block
            && ((job.pure_sum_tol > 0.0) || cascade_active_for_nuclide( src, scalar_of(thisage) )) )
        {
          calculator->m_cascade = cascade_block;
          calculator->m_cascade_age = scalar_of( thisage );
          calculator->m_cascadeScatter = cascade_scatter;
        }

        // The line path needs the fit's detector-side line set for this source shell: built once
        //  per fit (buildDetectorSideRays) and shared by every energy and evaluation - its lines
        //  follow the current dimensions themselves (VolumetricLineIntegration_imp.hpp), so the
        //  scalar dims passed here only matter if the set has to be built afresh.
        if( calculator->m_effResponse )
        {
          const std::array<T,3> &src_dims = calculator->m_shells[material_index].dims;
          const std::array<double,3> scalar_dims = { scalar_of(src_dims[0]), scalar_of(src_dims[1]),
                                                     scalar_of(src_dims[2]) };
          try
          {
            calculator->m_lineCache = volumetricLineCache( material_index, scalar_dims );
          }catch( std::exception &e )
          {
            // An evaluation failure it reports, never a silent change of model.
            throw std::runtime_error( "The volumetric line set could not be built for the current"
                                      " source: " + std::string(e.what()) );
          }
          assert( calculator->m_lineCache );
        }

        calculators.push_back( std::move(calculator) );
      }//for( const CalcJob &job : jobs )
    }//for( loop over combined_srcs )
  }//for( loop over materials )


  return calculators;
}//build_volumetric_calculators(...)


template<typename T>
T ShieldingSourceChi2Fcn::volumetricCalculatorRate( const DistributedSrcCalcT<T> &calculator ) const
{
  T rate = calculator.integral * calculator.m_srcVolumetricActivity;

  // FlatDisk folds intrinsic efficiency in here (the integrand carried only the flat-disk solid
  //  angle); MCTransfer/EffTran already applied the absolute FEP efficiency per element, so
  //  applying farFieldIntrinsicEfficiency again would double-count it.  Keyed on the RESPONSE, not the
  //  method enum, so this can never disagree with what eff_response_factor actually did.
  assert( (calculator.m_effMethod == ShieldingSourceFitCalc::VolumetricEffMethod::FlatDisk)
          == !calculator.m_effResponse );
  if( m_detector && m_detector->isValid() && !calculator.m_effResponse )
    rate *= m_detector->farFieldIntrinsicEfficiency( static_cast<float>(calculator.m_energy) );

  return rate;
}//volumetricCalculatorRate(...)

/** Detector-side rays for the point sources of one fit - see ShieldingSourceChi2Fcn::buildDetectorSideRays. */
struct PointSourceRays
{
  std::shared_ptr<const ceelo::DetectorResponse> response;   //the resolved response the fan was traced for
  double theta = 0.0, phi = 0.0, dist_from_face_cm = 0.0;    //query geometry, fixed for the life of the fit
  Eigen::Vector3d position_cm = Eigen::Vector3d::Zero();     //crystal-face frame (CeeLoUtils::sourcePositionFromFace)
  ceelo::ApertureQuadrature quadrature;                      //response->make_quadrature( position_cm ), traced once

  // Extended scenes only (ShieldingSourceChi2Fcn::pointFanFepEfficiencies), parallel to quadrature.rays:
  std::vector<Eigen::Vector3d> dirs_assembly;   //each ray's direction, assembly frame
  std::vector<double> entry_cm;                 //distance from the source along it to the detector's outside
  Eigen::Vector3d mean_dir_assembly = Eigen::Vector3d::UnitZ();  //solid-angle-weighted mean ray direction
  Eigen::Matrix3d rotation = Eigen::Matrix3d::Identity();        //crystal -> assembly
  ceelo::ConvexSolid enclosure;                                  //the detector's outside, assembly frame, cm

  /** Per-energy memo of the response's prefactor and each ray's omega_w * p_i - neither depends on a
   fit parameter.  Entries are shared, so a caller's stays valid when another thread trims the memo. */
  struct FanWeights
  {
    double prefactor = 0.0;
    std::vector<double> w;
  };
  mutable std::mutex fan_mutex;
  mutable std::map<double,std::shared_ptr<const FanWeights>> fan_memo;

  /** The TOTAL-efficiency counterpart: the response's total prefactor and its compacted per-ray
   total-kernel weights, with each ray's assembly-frame direction and envelope entry. */
  struct TotWeights
  {
    double prefactor = 0.0;
    std::vector<double> w;
    std::vector<Eigen::Vector3d> dirs;
    std::vector<double> entry_cm;
  };
  mutable std::map<double,std::shared_ptr<const TotWeights>> tot_memo;

  std::shared_ptr<const TotWeights> tot_weights( const double energy ) const
  {
    std::lock_guard<std::mutex> lock( fan_mutex );
    const auto pos = tot_memo.find( energy );
    if( pos != std::end(tot_memo) )
      return pos->second;
    auto answer = std::make_shared<TotWeights>();
    TotWeights &tw = *answer;
    tw.prefactor = response->total_prefactor( energy, position_cm, quadrature ).value;
    std::vector<Eigen::Vector3d> dirs_c;
    response->total_ray_weights( energy, quadrature, tw.w, dirs_c );
    for( const Eigen::Vector3d &dc : dirs_c )
    {
      const Eigen::Vector3d da = (rotation * dc).normalized();
      tw.dirs.push_back( da );
      tw.entry_cm.push_back( ceelo::convex_entry_distance( enclosure, Eigen::Vector3d::Zero(), da ) );
    }
    if( tot_memo.size() >= 512 )
      tot_memo.clear();
    tot_memo[energy] = answer;
    return answer;
  }

  std::shared_ptr<const FanWeights> fan_weights( const double energy ) const
  {
    std::lock_guard<std::mutex> lock( fan_mutex );
    const auto pos = fan_memo.find( energy );
    if( pos != std::end(fan_memo) )
      return pos->second;
    auto answer = std::make_shared<FanWeights>();
    FanWeights &fw = *answer;
    fw.prefactor = response->fep_prefactor( energy, position_cm, quadrature ).value;
    std::vector<double> p;
    response->fep_line_probabilities( energy, quadrature, p );
    fw.w.resize( p.size() );
    for( size_t i = 0; i < p.size(); ++i )
      fw.w[i] = quadrature.rays[i].omega_w * p[i];
    if( fan_memo.size() >= 512 )
      fan_memo.clear();
    fan_memo[energy] = answer;
    return answer;
  }
};//struct PointSourceRays


template<typename T>
std::vector<T> ShieldingSourceChi2Fcn::pointFanFepEfficiencies( const std::vector<T> &params,
                                const std::vector<double> &energies,
                                const std::vector<std::pair<double,double>> &energie_widths ) const
{
  return pointFanEfficiencies( params, energies, energie_widths, false );
}


template<typename T>
std::vector<T> ShieldingSourceChi2Fcn::pointFanEfficiencies( const std::vector<T> &params,
                                const std::vector<double> &energies,
                                const std::vector<std::pair<double,double>> &energie_widths,
                                const bool total ) const
{
  using namespace std;
  assert( usePointFan() );
  const PointSourceRays &fan = *m_pointRays;
  const size_t nrays = fan.dirs_assembly.size();
  assert( nrays == fan.quadrature.rays.size() );

  // Exit distance from the assembly centre, along the unit direction `u`, through a shell of outer
  //  dimensions `dims` (sphere radius; cylinder radius and half-length along z; box half-extents).
  const auto exit_along = [this]( const std::array<T,3> &dims, const Eigen::Vector3d &u ) -> T {
    switch( m_geometry )
    {
      case GeometryType::Spherical:
        return dims[0];

      case GeometryType::CylinderEndOn:
      case GeometryType::CylinderSideOn:
      {
        const double uxy = std::hypot( u.x(), u.y() );
        T t( std::numeric_limits<double>::max() );
        if( uxy > 0.0 )
          t = dims[0] / uxy;
        if( std::fabs(u.z()) > 0.0 )
        {
          const T tz = dims[1] / std::fabs(u.z());
          if( scalar_of(tz) < scalar_of(t) )
            t = tz;
        }
        return t;
      }

      case GeometryType::Rectangular:
      {
        T t( std::numeric_limits<double>::max() );
        for( int i = 0; i < 3; ++i )
        {
          if( std::fabs(u[i]) > 0.0 )
          {
            const T ti = dims[i] / std::fabs(u[i]);
            if( scalar_of(ti) < scalar_of(t) )
              t = ti;
          }
        }
        return t;
      }

      case GeometryType::NumGeometryType:
        break;
    }//switch( m_geometry )
    throw std::runtime_error( "pointFanFepEfficiencies: invalid geometry" );
  };//exit_along

  // Each material shell's chord along every ray, and along the mean direction; generic shells as
  //  (AN, AD), direction-free.
  struct Layer
  {
    const Material *material = nullptr;
    T atomic_number = T(0.0), areal_density = T(0.0);
    T mean_chord = T(0.0);
    std::vector<T> chords;
    std::array<T,3> outer_dims = { T(0.0), T(0.0), T(0.0) };   //cumulative, for other ray sets
  };
  vector<Layer> layers;
  std::array<T,3> dims = { T(0.0), T(0.0), T(0.0) };
  vector<T> prev_exit( nrays, T(0.0) );
  T prev_mean_exit( 0.0 );
  for( size_t materialN = 0; materialN < m_initial_shieldings.size(); ++materialN )
  {
    const std::shared_ptr<const Material> &material = m_initial_shieldings[materialN].m_material;
    Layer layer;
    if( !material )
    {
      layer.atomic_number = atomicNumber_imp( materialN, params );
      layer.areal_density = arealDensity_imp( materialN, params );
      if( scalar_of(layer.atomic_number) < MassAttenuation::sm_min_xs_atomic_number )
        layer.atomic_number = T( static_cast<double>(MassAttenuation::sm_min_xs_atomic_number) );
      if( scalar_of(layer.atomic_number) > MassAttenuation::sm_max_xs_atomic_number )
        layer.atomic_number = T( static_cast<double>(MassAttenuation::sm_max_xs_atomic_number) );
      if( scalar_of(layer.areal_density) < 0.0 )
        layer.areal_density = T(0.0);
      layers.push_back( std::move(layer) );
      continue;
    }

    switch( m_geometry )
    {
      case GeometryType::Spherical:
        dims[0] += sphericalThickness_imp( materialN, params );
        break;
      case GeometryType::CylinderEndOn:
      case GeometryType::CylinderSideOn:
        dims[0] += cylindricalRadiusThickness_imp( materialN, params );
        dims[1] += cylindricalLengthThickness_imp( materialN, params );
        break;
      case GeometryType::Rectangular:
        dims[0] += rectangularWidthThickness_imp( materialN, params );
        dims[1] += rectangularHeightThickness_imp( materialN, params );
        dims[2] += rectangularDepthThickness_imp( materialN, params );
        break;
      case GeometryType::NumGeometryType:
        assert( 0 );
        break;
    }//switch( m_geometry )

    layer.material = material.get();
    layer.outer_dims = dims;
    layer.chords.resize( nrays );
    for( size_t i = 0; i < nrays; ++i )
    {
      const T exit = exit_along( dims, fan.dirs_assembly[i] );
      layer.chords[i] = exit - prev_exit[i];
      prev_exit[i] = exit;
    }
    const T mean_exit = exit_along( dims, fan.mean_dir_assembly );
    layer.mean_chord = mean_exit - prev_mean_exit;
    prev_mean_exit = mean_exit;
    layers.push_back( std::move(layer) );
  }//for( shells )

  // Air from the outermost shell to the detector's outside, along each ray.
  const bool do_air = m_options.attenuate_for_air;
  vector<T> air( nrays, T(0.0) );
  if( do_air )
  {
    for( size_t i = 0; i < nrays; ++i )
    {
      const double entry = fan.entry_cm[i] * PhysicalUnits::cm;
      if( std::isfinite( entry ) && (entry > scalar_of(prev_exit[i])) )
        air[i] = T(entry) - prev_exit[i];
    }
  }

  vector<T> answer;
  answer.reserve( energies.size() );
  for( const double energy : energies )
  {
    if( total )
    {
      // The total: its own (compacted) rays, plain total attenuation - a scattered photon still
      //  counts - and the chords walked here, per ray.
      const std::shared_ptr<const PointSourceRays::TotWeights> tw_entry = fan.tot_weights( energy );
      const PointSourceRays::TotWeights &tw = *tw_entry;
      const double mu_air = do_air ? transmission_length_coefficient_air( energy ) : 0.0;
      T tau_generic( 0.0 );
      for( const Layer &layer : layers )
        if( !layer.material )
          tau_generic += transmission_coefficient_generic_imp( layer.atomic_number, layer.areal_density, energy );
      T sum( 0.0 );
      for( size_t k = 0; k < tw.w.size(); ++k )
      {
        if( tw.w[k] <= 0.0 )
          continue;
        T tau = tau_generic, prev( 0.0 );
        for( const Layer &layer : layers )
        {
          if( !layer.material )
            continue;
          const T exit = exit_along( layer.outer_dims, tw.dirs[k] );
          tau += T( transmition_length_coefficient( layer.material, energy ) ) * (exit - prev);
          prev = exit;
        }
        if( do_air && std::isfinite( tw.entry_cm[k] ) && (tw.entry_cm[k]*PhysicalUnits::cm > scalar_of(prev)) )
          tau += mu_air * (T(tw.entry_cm[k]*PhysicalUnits::cm) - prev);
        sum += tw.w[k] * exp( -tau );
      }
      answer.push_back( tw.prefactor * sum );
      continue;
    }//if( total )

    const std::shared_ptr<const PointSourceRays::FanWeights> fw_entry = fan.fan_weights( energy );
    const PointSourceRays::FanWeights &fw = *fw_entry;
    assert( fw.w.size() == nrays );

    // Removal coefficient per material shell, at its mean-direction chord (the Rayleigh deflection
    //  loss depends on the chord); generic shells' optical depth is the same along every ray.
    vector<T> mu( layers.size(), T(0.0) );
    T tau_generic( 0.0 );
    for( size_t l = 0; l < layers.size(); ++l )
    {
      if( !layers[l].material )
      {
        tau_generic += transmission_coefficient_generic_imp( layers[l].atomic_number,
                                                             layers[l].areal_density, energy );
        continue;
      }
      const T c = layers[l].mean_chord;
      if( scalar_of(c) > 0.0 )
        mu[l] = pointLayerOpticalDepth( layers[l].material, energy, c, energie_widths ) / c;
      else
        mu[l] = pointLayerOpticalDepth( layers[l].material, energy, T(1.0E-6*PhysicalUnits::cm),
                                        energie_widths ) / T(1.0E-6*PhysicalUnits::cm);
    }
    const double mu_air = do_air ? transmission_length_coefficient_air( energy ) : 0.0;

    T sum( 0.0 );
    for( size_t i = 0; i < nrays; ++i )
    {
      if( fw.w[i] <= 0.0 )
        continue;
      T tau = tau_generic + mu_air * air[i];
      for( size_t l = 0; l < layers.size(); ++l )
      {
        if( layers[l].material )
          tau += mu[l] * layers[l].chords[i];
      }
      sum += fw.w[i] * exp( -tau );
    }//for( rays )

    answer.push_back( fw.prefactor * sum );
  }//for( energies )

  return answer;
}//pointFanFepEfficiencies(...)


template<typename T>
std::vector<T> ShieldingSourceChi2Fcn::expected_peak_counts_imp( const std::vector<T> &params,
                                                          NucMixtureCache &mixturecache ) const
{
  using namespace std;
  using namespace ceres;

  typedef std::map<double,T> EnergyCountMapT;

  assert( !m_options.attenuate_for_air || !m_detector || !m_detector->isFixedGeometry() );

  if( params.size() != numExpectedFitParameters() )
    throw std::runtime_error( "expected_peak_counts_imp: invalid params size" );

  // A scene beside or behind the detector must stay clear of the detector itself at every step -
  //  point sources included, whose fitted shields the volumetric check never sees.
  if( m_extendedScene )
  {
    std::vector<double> scalar_params( params.size() );
    for( size_t i = 0; i < params.size(); ++i )
      scalar_params[i] = scalar_of( params[i] );
    checkExtendedSceneClearance( scalar_params );
  }

  EnergyCountMapT energy_count_map;
  const std::vector<std::pair<double,double>> energie_widths = observedPeakEnergyWidths( m_peaks );

  // Seed a zero-count entry for every fit-peak energy so coverage is independent of which source
  //  types contribute (mirrors energy_chi_contributions).  Without this, a fit whose only sources
  //  are volumetric would leave the map empty at zero activity and trip the "peak energy not in
  //  map" check below.
  for( const std::pair<double,double> &ew : energie_widths )
    energy_count_map[ew.first] = T(0.0);

  // Cascade-summing corrections: each point-source nuclide is clustered into
  //  its own local map, multiplied by its per-peak net summing factor at the
  //  fit geometry (parameter/Jet-dependent through the shield chords), then
  //  merged.  With the option off, the shared map is filled exactly as before.
  const PointSrcAttenContext<T> cascade_atten_ctx = m_cascadeCalc
                          ? pointSourceAttenContext( params ) : PointSrcAttenContext<T>{};

  // The detected rates of the point sources' cascade sums into the sum peaks (#m_sumPeakWindows),
  //  keyed by sum-peak energy; already through shielding, air, and the detector.
  EnergyCountMapT cascade_sum_rates;
  std::set<const SandiaDecay::Nuclide *> cascade_sums_done;

  auto cluster_one_nuclide = [&]( const SandiaDecay::Nuclide *nuclide, const T &act,
                                  const T &thisage, const double energyToCluster ){
    if( !m_cascadeCalc )
    {
      cluster_peak_activities_imp( energy_count_map, energie_widths, mixturecache[nuclide],
                                   act, thisage, m_options.photopeak_cluster_sigma, energyToCluster,
                                   m_options.account_for_decay_during_meas, m_realTime );
      return;
    }

    // Once per nuclide (without multiple_nucs_contribute_to_peaks this is called once per peak)
    const bool want_sums = !m_sumPeakWindows.empty() && cascade_sums_done.insert( nuclide ).second;

    EnergyCountMapT nuc_map, nuc_sums;
    cluster_peak_activities_imp( nuc_map, energie_widths, mixturecache[nuclide],
                                 act, thisage, m_options.photopeak_cluster_sigma, energyToCluster,
                                 m_options.account_for_decay_during_meas, m_realTime );
    applyCascadeToClusterMap( nuc_map, nuclide, thisage, cascade_atten_ctx, nullptr,
                              want_sums ? &nuc_sums : nullptr );
    for( const typename EnergyCountMapT::value_type &ec : nuc_map )
      energy_count_map[ec.first] += ec.second;
    const double meas_avg = m_options.account_for_decay_during_meas
                              ? decayDuringMeasurementFactor( nuclide, m_realTime ) : 1.0;
    for( const typename EnergyCountMapT::value_type &ec : nuc_sums )
      cascade_sum_rates[ec.first] += act * ec.second * meas_avg;
  };//cluster_one_nuclide

  // 1) Un-attenuated contributions of the point sources
  if( m_options.multiple_nucs_contribute_to_peaks )
  {
    for( const SandiaDecay::Nuclide *nuclide : m_nuclides )
    {
      if( isVolumetricSource(nuclide) )
        continue;

      const T act = activity_imp( nuclide, params );
      const T thisage = age_imp( nuclide, params );

      if( mixturecache.find(nuclide) == mixturecache.end() )
        mixturecache[nuclide].addNuclideByActivity( nuclide, sm_activityUnits );

      cluster_one_nuclide( nuclide, act, thisage, -1.0 );
    }//for( const SandiaDecay::Nuclide *nuclide : m_nuclides )
  }else
  {
    for( const PeakDef &peak : m_peaks )
    {
      const SandiaDecay::Nuclide *nuclide = peak.parentNuclide();
      const SandiaDecay::RadParticle *particle = peak.decayParticle();

      if( !nuclide
          || (!particle && (peak.sourceGammaType() != PeakDef::AnnihilationGamma))
          || isVolumetricSource(nuclide) )
        continue;

      const T act = activity_imp( nuclide, params );
      const T thisage = age_imp( nuclide, params );

      if( mixturecache.find(nuclide) == mixturecache.end() )
        mixturecache[nuclide].addNuclideByActivity( nuclide, sm_activityUnits );

      const float energy = peak.gammaParticleEnergy();
      cluster_one_nuclide( nuclide, act, thisage, energy );
    }//for( const PeakDef &peak : m_peaks )
  }//if( m_options.multiple_nucs_contribute_to_peaks ) / else

  // 2) Propagate the point-source gammas through each shielding, along the ray from
  //    the assembly center to the (possibly off-axis) detector.  On-axis, the per-layer
  //    chord reduces exactly to the layer thickness the legacy path uses.
  const size_t nMaterials = m_initial_shieldings.size();

  const double det_radius_pt = (m_detector ? 0.5*m_detector->detectorDiameter() : 0.5*PhysicalUnits::cm);
  const double det_setback_pt = (m_detector ? m_detector->detectorSetback() : 0.0);
  const DetectorGeomT<T> det_geom = detector_geom_from_config( m_geometry, T(m_distance),
                                            det_radius_pt, det_setback_pt,
                                            m_sourceOffsets[0], m_sourceOffsets[1] );

  const double true_dist = trueSourceToDetectorDistance();
  const bool fixed_geom_det = (m_detector && m_detector->isFixedGeometry());
  const bool use_point_fan = usePointFan();

  std::array<T,3> cumulative_dims = { T(0.0), T(0.0), T(0.0) };
  T prev_exit_dist(0.0);

  for( size_t materialN = 0; materialN < nMaterials; ++materialN )
  {
    std::function<T(double)> att_coef_fcn;
    const ShieldingSourceFitCalc::ShieldingInfo &shielding = m_initial_shieldings[materialN];
    const std::shared_ptr<const Material> &material = shielding.m_material;

    if( !material )
    {
      // Generic material here.
      T atomic_number = atomicNumber_imp( materialN, params );
      T areal_density = arealDensity_imp( materialN, params );

      // Clamp way-out-of-bounds values (the optimizer should keep things in bounds, but the
      //  Minuit path historically hasnt always).  Replacing the value with a constant T also
      //  zeroes the derivative lanes - which is the correct derivative of a hard clamp (the
      //  clamped region is flat, so d/dparam = 0), matching mass_atten_coef_frac_an's
      //  out-of-range behavior.
      if( scalar_of(atomic_number) < MassAttenuation::sm_min_xs_atomic_number )
        atomic_number = T( static_cast<double>(MassAttenuation::sm_min_xs_atomic_number) );
      if( scalar_of(atomic_number) > MassAttenuation::sm_max_xs_atomic_number )
        atomic_number = T( static_cast<double>(MassAttenuation::sm_max_xs_atomic_number) );

      const double ad_in_gcm2 = scalar_of(areal_density) * PhysicalUnits::cm2 / PhysicalUnits::g;
      if( ad_in_gcm2 < 0.0 )
        areal_density = T(0.0);
      if( ad_in_gcm2 > sm_max_areal_density_g_cm2 )
        areal_density = T( sm_max_areal_density_g_cm2 * PhysicalUnits::g / PhysicalUnits::cm2 );

      att_coef_fcn = [atomic_number, areal_density]( const double energy ) -> T {
        return transmission_coefficient_generic_imp( atomic_number, areal_density, energy );
      };
    }else
    {
      switch( m_geometry )
      {
        case GeometryType::Spherical:
          cumulative_dims[0] += sphericalThickness_imp( materialN, params );
          break;

        case GeometryType::CylinderEndOn:
        case GeometryType::CylinderSideOn:
          cumulative_dims[0] += cylindricalRadiusThickness_imp( materialN, params );
          cumulative_dims[1] += cylindricalLengthThickness_imp( materialN, params );
          break;

        case GeometryType::Rectangular:
          cumulative_dims[0] += rectangularWidthThickness_imp( materialN, params );
          cumulative_dims[1] += rectangularHeightThickness_imp( materialN, params );
          cumulative_dims[2] += rectangularDepthThickness_imp( materialN, params );
          break;

        case GeometryType::NumGeometryType:
          assert( 0 );
          break;
      }//switch( m_geometry )

      T exit_dist = center_ray_exit_distance( m_geometry, cumulative_dims, det_geom );
      // A shielding layer can't attenuate past where the detector sits.  If a (degenerate)
      //  over-thick layer would exit beyond the detector, cap the path at the detector so
      //  the chord stays physical, the air gap below doesn't go negative, and the exit
      //  helpers aren't relied on for a detector that sits inside the volume.  A fixed-geometry
      //  DRF has no source distance (the hidden distance field means nothing), so no cap there.
      if( !fixed_geom_det && (scalar_of(exit_dist) > true_dist) )
        exit_dist = T(true_dist);
      const T chord = exit_dist - prev_exit_dist;
      prev_exit_dist = exit_dist;

      // The FULL-ENERGY-PEAK removal coefficient - the in-window Compton credit and the Rayleigh
      //  deflection loss at this layer's chord - so a point source behind a shield is attenuated
      //  exactly as a volumetric source's outer shells are (2026-09-04; before this it used plain
      //  mu_total with neither term, and read ~5% high behind 0.5 cm of Fe at 60 keV).
      att_coef_fcn = [this, mat = material.get(), chord, &energie_widths]( const double energy ) -> T {
        return pointLayerOpticalDepth( mat, energy, chord, energie_widths );
      };
    }//if( generic material ) / else

    // (A source beside or behind the detector is attenuated ray by ray instead - step 4.)
    if( !use_point_fan )
    {
      for( typename EnergyCountMapT::value_type &energy_count : energy_count_map )
        energy_count.second *= exp( -1.0 * att_coef_fcn( energy_count.first ) );
    }
  }//for( size_t materialN = 0; materialN < nMaterials; ++materialN )

  // 3) Attenuation in the air between the shielding surface and the detector
  if( m_options.attenuate_for_air && (!m_detector || !m_detector->isFixedGeometry()) && !use_point_fan )
  {
    T air_dist = true_dist - prev_exit_dist;
    if( scalar_of(air_dist) < 0.0 )
      air_dist = T(0.0);

    for( typename EnergyCountMapT::value_type &energy_count : energy_count_map )
    {
      const double coef = transmission_length_coefficient_air( energy_count.first );
      energy_count.second *= exp( -coef * air_dist );
    }
  }//if( m_options.attenuate_for_air )

  // 4) Detector response (at the true line-of-sight distance).
  //
  // One rule for a point source's efficiency, shared with the display path, the cascade legs, the
  //  DRF flags and the efficiency covariance - see pointSourceFepEff: the resolved response (the
  //  same one the volumetric integrand uses) through a ray fan traced once per fit, else flat-disk,
  //  or the intrinsic curve for a fixed geometry.  An explicit FlatDisk request forces solid-angle
  //  x intrinsic here too, so the control means what its label says and is a usable escape hatch.
  if( use_point_fan )
  {
    // Beside or behind the detector: shields, air and detector together, ray by ray.
    std::vector<double> energies;
    for( const typename EnergyCountMapT::value_type &energy_count : energy_count_map )
      energies.push_back( energy_count.first );
    const std::vector<T> effs = pointFanFepEfficiencies( params, energies, energie_widths );
    size_t index = 0;
    for( typename EnergyCountMapT::value_type &energy_count : energy_count_map )
      energy_count.second *= effs[index++];
  }else if( m_detector && m_detector->isValid() )
  {
    for( typename EnergyCountMapT::value_type &energy_count : energy_count_map )
      energy_count.second *= pointSourceFepEff( energy_count.first ).value;
  }else
  {
    const double detDiam = 1.0 * PhysicalUnits::cm;
    const double r = 0.5 * detDiam;
    const double D = true_dist;
    const double fracAngle = 0.5*(1.0 - (D/std::sqrt(D*D + r*r)));
    for( typename EnergyCountMapT::value_type &energy_count : energy_count_map )
      energy_count.second *= fracAngle;
  }//if( m_detector && m_detector->isValid() ) / else

  // 5) Contributions from self-attenuating and trace sources - their lines, and their pure cascade
  //    sums into the sum peaks (as the point sources' above).
  std::vector<std::unique_ptr<DistributedSrcCalcT<T>>> calculators
                       = build_volumetric_calculators( params, mixturecache, energie_widths, nullptr,
                                                       VolumetricCalcSet::LinesAndPureSums );

  if( !calculators.empty() )
  {
    integrate_volumetric_calculators( calculators, m_options.multithread_self_atten );

    for( const std::unique_ptr<DistributedSrcCalcT<T>> &calculator : calculators )
    {
      const T contrib = volumetricCalculatorRate( *calculator );
      if( calculator->m_cascadePureSumTol > 0.0 )
        cascade_sum_rates[calculator->m_energy] += contrib;
      else
        energy_count_map[calculator->m_energy] += contrib;
    }//for( loop over calculators )
  }//if( !calculators.empty() )

  // 6) Account for live time; then the cascade sums into the sum peaks are added, and every peak's
  //    events lose the fraction that random summing takes, 1 - exp(-2 tau R).
  for( typename EnergyCountMapT::value_type &energy_count : energy_count_map )
    energy_count.second *= m_liveTime;

  // (Only into the peaks: the extra cascade-sum windows, `ShieldSourceInput::cascade_sum_windows`,
  //  are read with cascadeSumWindowRates.)
  for( const typename EnergyCountMapT::value_type &ec : cascade_sum_rates )
  {
    const typename EnergyCountMapT::iterator pos = energy_count_map.find( ec.first );
    if( pos != std::end(energy_count_map) )
      pos->second += ec.second * m_liveTime;
  }

  // With Poisson pulses, a pulse is recorded alone with probability exp(-2 tau n), n the true rate,
  //  which the recorded rate gives - see SumPeakUtils::max_pileup_tau_rate.  The random sums into a
  //  peak are tau*K (from the observed peak areas) times the factor that makes that exact.
  const T tau = m_randomSum ? (params[randomSumParIndex()] * (1.0E-6 * PhysicalUnits::second)) : T(0.0);
  T sum_in_factor( 1.0 );
  if( m_randomSum )
  {
    const T tau_n = pileup_tau_true_rate( T(tau * m_randomSumTotalRate) );
    const T loss_mult = exp( -2.0 * tau_n );
    for( typename EnergyCountMapT::value_type &energy_count : energy_count_map )
      energy_count.second *= loss_mult;
    sum_in_factor = pileup_sum_in_factor( tau_n );
  }//if( m_randomSum )

  // 7) Map clustered energies to per-peak expected counts - same peak inclusion and
  //    matching as expected_observed_chis(...) - plus the random sums into each peak, tau*K.
  std::vector<T> answer;
  answer.reserve( m_peaks.size() );

  for( size_t peak_index = 0; peak_index < m_peaks.size(); ++peak_index )
  {
    const PeakDef &peak = m_peaks[peak_index];
    if( !peakHasModelEntry( peak ) )
      continue;

    const double energy = peak.gammaParticleEnergy();

    if( energy_count_map.count(energy) == 0 )
      throw std::runtime_error( "expected_peak_counts_imp: logic error - peak energy not in map" );

    T expected_counts(0.0);
    const double sigma = peak.gausPeak() ? peak.sigma() : 0.25*peak.roiWidth();
    for( const typename EnergyCountMapT::value_type &energy_count : energy_count_map )
    {
      if( std::fabs(energy_count.first - energy) < (0.1*sigma) )
        expected_counts += energy_count.second;
    }

    if( m_randomSum )
      expected_counts += tau * sum_in_factor * m_randomSumK[peak_index];

    answer.push_back( expected_counts );
  }//for( const PeakDef &peak : m_peaks )

  return answer;
}//expected_peak_counts_imp(...)


inline std::vector<EffectiveShieldingInfo> ShieldingSourceChi2Fcn::computeEffectiveShielding(
                                                    const std::vector<double> &params,
                                                    NucMixtureCache &mixturecache,
                                                    std::vector<std::string> *warnings ) const
{
  using namespace std;

  std::vector<EffectiveShieldingInfo> answer;

  const std::vector<std::pair<double,double>> energie_widths = observedPeakEnergyWidths( m_peaks );

  // Volumetric (self-attenuating and trace) sources: integrate the components over
  //  the source volume.  This is a best-effort, post-fit diagnostic; if the final
  //  geometry is degenerate (e.g. a shell past the detector makes build_volumetric_calculators
  //  throw), skip the volumetric contributions rather than aborting - the point-source
  //  results below are still produced.
  try
  {
  std::vector<std::unique_ptr<DistributedSrcCalcT<double>>> calculators
                = build_volumetric_calculators<double>( params, mixturecache, energie_widths );

  const std::vector<EffShieldComponents> all_comps
                = integrate_effective_shielding_all( calculators, m_options.multithread_self_atten );

  for( size_t i = 0; i < calculators.size(); ++i )
  {
    const std::unique_ptr<DistributedSrcCalcT<double>> &calc = calculators[i];
    const EffShieldComponents &comps = all_comps[i];

    EffectiveShieldingInfo info;
    info.nuclide = calc->m_nuclide;
    info.energy = calc->m_energy;
    info.is_point_source = false;

    // For in-situ exponential sources m_srcVolumetricActivity is per-area normalized,
    //  so the total emitted is not volumetric-activity * volume; leave as -1.
    if( !calc->m_isInSituExponential )
    {
      // Variant 2 (m_normalizeByVolume) already carries the total activity in
      //  m_srcVolumetricActivity, so don't multiply by the volume again.
      const double vol_factor = calc->m_normalizeByVolume
                  ? 1.0 : volumeOfMaterial_imp( calc->m_materialIndex, params );
      info.gammas_into_4pi = calc->m_srcVolumetricActivity * vol_factor * m_liveTime;
    }

    if( (comps.c[0] > 0.0) && (comps.c[1] > 0.0) )
    {
      info.effective_ad = comps.c[1] / comps.c[0];
      info.effective_an_mass = comps.c[2] / comps.c[1];
      info.hydrogen_frac_of_ad = comps.c[3] / comps.c[1];
      info.effective_an_xs = (comps.c[4] > 0.0) ? (comps.c[5] / comps.c[4]) : 0.0;
    }//if( the source has any transmission )

    answer.push_back( info );
  }//for( loop over volumetric source calculators )
  }catch( std::exception &e )
  {
    // Degenerate final geometry for the diagnostic pass - skip volumetric effective
    //  shielding and continue with the point sources below, but say so: a table that is
    //  quietly missing its volumetric rows reads as if there were none.
    if( warnings )
      warnings->push_back( "Effective shielding for the volumetric sources was not computed: "
                           + std::string(e.what()) );
  }//try / catch building+integrating volumetric calculators

  // Point sources: the ray from the assembly center to the detector crosses each
  //  layers thickness once, so the effective quantities are analytic (the mass-based
  //  ones are even energy-independent).
  bool any_point_src = false;
  for( const SandiaDecay::Nuclide *nuclide : m_nuclides )
    any_point_src = (any_point_src || !isVolumetricSource(nuclide));

  if( any_point_src )
  {
    const size_t nMaterials = m_initial_shieldings.size();

    // The chord of the center-to-detector ray through each material layer
    //  (reduces to the axial layer thickness when the source is on-axis)
    std::vector<double> layer_chords( nMaterials, 0.0 );
    {// begin compute layer_chords
      const DetectorGeomT<double> det_geom = detector_geom_from_config( m_geometry, m_distance,
                    (m_detector ? 0.5*m_detector->detectorDiameter() : 0.5*PhysicalUnits::cm),
                    (m_detector ? m_detector->detectorSetback() : 0.0),
                    m_sourceOffsets[0], m_sourceOffsets[1] );

      const double true_dist = trueSourceToDetectorDistance();
      std::array<double,3> cumulative_dims = { 0.0, 0.0, 0.0 };
      double prev_exit = 0.0;

      for( size_t materialN = 0; materialN < nMaterials; ++materialN )
      {
        if( !m_initial_shieldings[materialN].m_material )
          continue;  //generic layers have no physical extent

        switch( m_geometry )
        {
          case GeometryType::Spherical:
            cumulative_dims[0] += sphericalThickness_imp( materialN, params );
            break;
          case GeometryType::CylinderEndOn:
          case GeometryType::CylinderSideOn:
            cumulative_dims[0] += cylindricalRadiusThickness_imp( materialN, params );
            cumulative_dims[1] += cylindricalLengthThickness_imp( materialN, params );
            break;
          case GeometryType::Rectangular:
            cumulative_dims[0] += rectangularWidthThickness_imp( materialN, params );
            cumulative_dims[1] += rectangularHeightThickness_imp( materialN, params );
            cumulative_dims[2] += rectangularDepthThickness_imp( materialN, params );
            break;
          case GeometryType::NumGeometryType:
            assert( 0 );
            break;
        }//switch( m_geometry )

        double exit_dist = center_ray_exit_distance( m_geometry, cumulative_dims, det_geom );
        if( !(m_detector && m_detector->isFixedGeometry()) && (exit_dist > true_dist) )  // cap a degenerate over-thick layer at the detector (no distance for fixed geometry)
          exit_dist = true_dist;
        layer_chords[materialN] = exit_dist - prev_exit;
        prev_exit = exit_dist;
      }//for( loop over materials )
    }// end compute layer_chords

    double sum_ad = 0.0, sum_an_ad = 0.0, sum_ad_h = 0.0;
    for( size_t materialN = 0; materialN < nMaterials; ++materialN )
    {
      const std::shared_ptr<const Material> &material = m_initial_shieldings[materialN].m_material;
      if( !material )
      {
        const double an = atomicNumber_imp( materialN, params );
        const double ad = arealDensity_imp( materialN, params );
        sum_ad += ad;
        sum_an_ad += an * ad;
      }else
      {
        const double ad = material->density * layer_chords[materialN];
        sum_ad += ad;
        sum_an_ad += material_mass_weighted_atomic_number( *material ) * ad;
        sum_ad_h += material_hydrogen_mass_fraction( *material ) * ad;
      }//if( generic ) / else
    }//for( loop over materials )

    for( const SandiaDecay::Nuclide *nuclide : m_nuclides )
    {
      if( isVolumetricSource(nuclide) )
        continue;

      const double act = activity_imp( nuclide, params );
      const double thisage = age_imp( nuclide, params );

      if( mixturecache.find(nuclide) == mixturecache.end() )
        mixturecache[nuclide].addNuclideByActivity( nuclide, sm_activityUnits );

      // Source gammas per second, by clustered peak energy.
      //  Note: clusters all of this nuclides gammas to the fit peaks (i.e., like
      //  ShieldingSourceFitOptions::multiple_nucs_contribute_to_peaks) - close enough
      //  for the scattered-continuum estimation this feeds.
      std::map<double,double> rate_map;
      cluster_peak_activities_imp<double>( rate_map, energie_widths, mixturecache[nuclide],
                                  act, thisage, m_options.photopeak_cluster_sigma, -1.0,
                                  m_options.account_for_decay_during_meas, m_realTime );

      for( const std::map<double,double>::value_type &energy_rate : rate_map )
      {
        if( energy_rate.second <= 0.0 )
          continue;

        EffectiveShieldingInfo info;
        info.nuclide = nuclide;
        info.energy = energy_rate.first;
        info.is_point_source = true;
        info.gammas_into_4pi = energy_rate.second * m_liveTime;
        info.effective_ad = sum_ad;
        info.effective_an_mass = (sum_ad > 0.0) ? (sum_an_ad / sum_ad) : 0.0;
        info.hydrogen_frac_of_ad = (sum_ad > 0.0) ? (sum_ad_h / sum_ad) : 0.0;

        // The cross-section weighted atomic number is energy-dependent
        double sum_mu_d = 0.0, sum_an_mu_d = 0.0;
        const double energy = energy_rate.first;
        for( size_t materialN = 0; materialN < nMaterials; ++materialN )
        {
          const std::shared_ptr<const Material> &material = m_initial_shieldings[materialN].m_material;
          double mu_d = 0.0, an = 0.0;
          if( !material )
          {
            an = atomicNumber_imp( materialN, params );
            mu_d = transmission_coefficient_generic_imp( an, arealDensity_imp(materialN, params), energy );
          }else
          {
            an = material_mass_weighted_atomic_number( *material );
            mu_d = transmition_length_coefficient( material.get(), energy ) * layer_chords[materialN];
          }//if( generic ) / else

          sum_mu_d += mu_d;
          sum_an_mu_d += an * mu_d;
        }//for( loop over materials )

        info.effective_an_xs = (sum_mu_d > 0.0) ? (sum_an_mu_d / sum_mu_d) : 0.0;

        answer.push_back( info );
      }//for( loop over this nuclides gamma energies )
    }//for( loop over point-source nuclides )
  }//if( any_point_src )

  return answer;
}//computeEffectiveShielding(...)


template <typename T>
ShieldingSourceChi2Fcn::PointSrcAttenContext<T>
      ShieldingSourceChi2Fcn::pointSourceAttenContext( const std::vector<T> &params ) const
{
  // Replicates the point-source propagation setup of expected_peak_counts_imp
  //  steps 2-3 (per-layer chords along the center->detector ray, then air),
  //  WITHOUT applying anything to a counts map - so the cascade-correction
  //  efficiency functors see exactly the transmission the fit uses.  Also
  //  accumulates the along-ray (effective AN, areal density) the GADRAS
  //  scatter-augmentation table interpolates on.
  PointSrcAttenContext<T> ctx;

  // For a fixed-geometry DRF the layers here are additive absorbers on top of the response (a DRF
  //  that embeds its own scene is never given any - see ShieldingSourceChi2Fcn::create), so the
  //  cascade partners are attenuated by them exactly as the primary line is in
  //  expected_peak_counts_imp.  Only air is baked in (and attenuate_for_air is off).
  const bool fixed_geom_det = (m_detector && m_detector->isFixedGeometry());

  const size_t nMaterials = m_initial_shieldings.size();

  const double det_radius_pt = (m_detector ? 0.5*m_detector->detectorDiameter() : 0.5*PhysicalUnits::cm);
  const double det_setback_pt = (m_detector ? m_detector->detectorSetback() : 0.0);
  const DetectorGeomT<T> det_geom = detector_geom_from_config( m_geometry, T(m_distance),
                                            det_radius_pt, det_setback_pt,
                                            m_sourceOffsets[0], m_sourceOffsets[1] );

  const double true_dist = trueSourceToDetectorDistance();

  std::array<T,3> cumulative_dims = { T(0.0), T(0.0), T(0.0) };
  T prev_exit_dist(0.0);
  T an_weighted_ad(0.0);

  // The functors outlive this call (the cascade corrections hold them), so the peak widths the
  //  FEP window is chosen from travel with them by value.
  const std::shared_ptr<const std::vector<std::pair<double,double>>> energie_widths
        = std::make_shared<const std::vector<std::pair<double,double>>>( observedPeakEnergyWidths( m_peaks ) );

  for( size_t materialN = 0; materialN < nMaterials; ++materialN )
  {
    const ShieldingSourceFitCalc::ShieldingInfo &shielding = m_initial_shieldings[materialN];
    const std::shared_ptr<const Material> &material = shielding.m_material;

    if( !material )
    {
      T atomic_number = atomicNumber_imp( materialN, params );
      T areal_density = arealDensity_imp( materialN, params );

      if( scalar_of(atomic_number) < MassAttenuation::sm_min_xs_atomic_number )
        atomic_number = T( static_cast<double>(MassAttenuation::sm_min_xs_atomic_number) );
      if( scalar_of(atomic_number) > MassAttenuation::sm_max_xs_atomic_number )
        atomic_number = T( static_cast<double>(MassAttenuation::sm_max_xs_atomic_number) );

      const double ad_in_gcm2 = scalar_of(areal_density) * PhysicalUnits::cm2 / PhysicalUnits::g;
      if( ad_in_gcm2 < 0.0 )
        areal_density = T(0.0);
      if( ad_in_gcm2 > sm_max_areal_density_g_cm2 )
        areal_density = T( sm_max_areal_density_g_cm2 * PhysicalUnits::g / PhysicalUnits::cm2 );

      ctx.att_fcns.push_back( [atomic_number, areal_density]( const double energy ) -> T {
        return transmission_coefficient_generic_imp( atomic_number, areal_density, energy );
      } );

      ctx.note_input( atomic_number );
      ctx.note_input( areal_density );

      const T ad_gcm2 = areal_density * (PhysicalUnits::cm2 / PhysicalUnits::g);
      ctx.total_ad_gcm2 += ad_gcm2;
      an_weighted_ad += atomic_number * ad_gcm2;
    }else
    {
      switch( m_geometry )
      {
        case GeometryType::Spherical:
          cumulative_dims[0] += sphericalThickness_imp( materialN, params );
          break;

        case GeometryType::CylinderEndOn:
        case GeometryType::CylinderSideOn:
          cumulative_dims[0] += cylindricalRadiusThickness_imp( materialN, params );
          cumulative_dims[1] += cylindricalLengthThickness_imp( materialN, params );
          break;

        case GeometryType::Rectangular:
          cumulative_dims[0] += rectangularWidthThickness_imp( materialN, params );
          cumulative_dims[1] += rectangularHeightThickness_imp( materialN, params );
          cumulative_dims[2] += rectangularDepthThickness_imp( materialN, params );
          break;

        case GeometryType::NumGeometryType:
          assert( 0 );
          break;
      }//switch( m_geometry )

      T exit_dist = center_ray_exit_distance( m_geometry, cumulative_dims, det_geom );
      if( !fixed_geom_det && (scalar_of(exit_dist) > true_dist) )
        exit_dist = T(true_dist);
      const T chord = exit_dist - prev_exit_dist;
      prev_exit_dist = exit_dist;

      // Same FEP coefficient as expected_peak_counts_imp (window credit + Rayleigh deflection
      //  loss), so the cascade functors see exactly the transmission the fit uses.
      ctx.att_fcns.push_back( [this, mat = material.get(), chord, energie_widths]( const double energy ) -> T {
        return pointLayerOpticalDepth( mat, energy, chord, *energie_widths );
      } );

      // `mat` is m_initial_shieldings' material, fixed for the life of this function object, so the
      //  chord is the only thing this shell contributes to the cascade cache key.  (That also means
      //  a FITTED MASS FRACTION does not reach these functors at all - a pre-existing approximation
      //  the cache neither introduces nor worsens.)
      ctx.note_input( chord );

      const T ad_gcm2 = chord * ( static_cast<double>(material->density)
                                  * PhysicalUnits::cm2 / PhysicalUnits::g );
      ctx.total_ad_gcm2 += ad_gcm2;
      an_weighted_ad += material_mass_weighted_atomic_number( *material ) * ad_gcm2;
    }//if( generic material ) / else
  }//for( size_t materialN = 0; materialN < nMaterials; ++materialN )

  if( scalar_of(ctx.total_ad_gcm2) > 0.0 )
    ctx.eff_an = an_weighted_ad / ctx.total_ad_gcm2;

  if( m_options.attenuate_for_air )
  {
    ctx.air_dist = T(true_dist) - prev_exit_dist;
    if( scalar_of(ctx.air_dist) < 0.0 )
      ctx.air_dist = T(0.0);
  }

  // The three derived quantities the cascade functors read directly, so the signature covers every
  //  path from `params` into the correction, not just the per-shell chords.
  ctx.note_input( ctx.total_ad_gcm2 );
  ctx.note_input( ctx.eff_an );
  ctx.note_input( ctx.air_dist );

  // Beside or behind the detector the partner legs go ray by ray, like the primary.  The fan traces
  //  every material shell along every ray, so each of a shell's dimensions is an input - not only
  //  the one the central ray's chord happens to leave through (for a box or cylinder the chord
  //  above can be blind to the fitted one).  Generic shells' AN and AD are already noted above.
  if( usePointFan() )
  {
    for( size_t materialN = 0; materialN < nMaterials; ++materialN )
    {
      if( !m_initial_shieldings[materialN].m_material )
        continue;
      switch( m_geometry )
      {
        case GeometryType::Spherical:
          ctx.note_input( sphericalThickness_imp( materialN, params ) );
          break;
        case GeometryType::CylinderEndOn:
        case GeometryType::CylinderSideOn:
          ctx.note_input( cylindricalRadiusThickness_imp( materialN, params ) );
          ctx.note_input( cylindricalLengthThickness_imp( materialN, params ) );
          break;
        case GeometryType::Rectangular:
          ctx.note_input( rectangularWidthThickness_imp( materialN, params ) );
          ctx.note_input( rectangularHeightThickness_imp( materialN, params ) );
          ctx.note_input( rectangularDepthThickness_imp( materialN, params ) );
          break;
        case GeometryType::NumGeometryType:
          assert( 0 );
          break;
      }//switch( m_geometry )
    }//for( material shells )

    const std::vector<std::pair<double,double>> widths = observedPeakEnergyWidths( m_peaks );
    ctx.fan_fep_abs = [this, params, widths]( const double energy ) -> T {
      return pointFanEfficiencies<T>( params, std::vector<double>{ energy }, widths, false ).front();
    };
    // A response with no total of its own: its full-energy fan times the DRF curves' peak-to-total
    //  (see pointSourceTotEff) - the total fan would be zero, and summing-out with it.
    const bool have_total = m_volEffResponse && m_volEffResponse->tot_eff.characterized();
    ctx.fan_tot_abs = [this, params, widths, have_total]( const double energy ) -> T {
      if( have_total )
        return pointFanEfficiencies<T>( params, std::vector<double>{ energy }, widths, true ).front();
      return pointFanEfficiencies<T>( params, std::vector<double>{ energy }, widths, false ).front()
             * m_detector->curveTotalToPeak( static_cast<float>(energy) );
    };
  }

  return ctx;
}//pointSourceAttenContext(...)


template <typename T>
ShieldingSourceChi2Fcn::PointCascadeFunctors<T>
      ShieldingSourceChi2Fcn::pointCascadeFunctors( const PointSrcAttenContext<T> &atten_ctx ) const
{
  const bool do_air = (m_options.attenuate_for_air && (scalar_of(atten_ctx.air_dist) > 0.0));
  if( !m_cascadeCalc )
    throw std::logic_error( "pointCascadeFunctors: no cascade calculator" );
  // By pointer, as the functors outlive this call: `atten_ctx` must outlive them (documented), and
  //  the scatter table is owned by #m_cascadeCalc.
  const PointSrcAttenContext<T> * const ctx = &atten_ctx;
  const ShieldScatterAugment * const scatter = &m_cascadeCalc->scatterAugment();

  // Absolute FEP efficiency at the fit geometry: shields x air x detector.
  //  The parameter (Jet) dependence enters through the shield chords / AD.
  const auto fep_raw = [this,ctx,do_air]( const double energy ) -> T {
    if( ctx->fan_fep_abs )   //beside or behind the detector: ray by ray
      return ctx->fan_fep_abs( energy ) / m_cascadeFepScale;
    T att(0.0);
    for( const std::function<T(double)> &f : ctx->att_fcns )
      att += f( energy );
    T result = exp( -att );
    if( do_air )
      result *= exp( -transmission_length_coefficient_air( energy ) * ctx->air_dist );
    // The partner legs see the SAME response, model and geometry as the primary (pointSourceFepEff)
    //  - and the same memoised ray fan, so this is a lookup, not a ray trace.
    return result * std::max( 0.0, pointSourceFepEff( energy ).value ) / m_cascadeFepScale;
  };

  // The held single-scatter correction of the point at the geometry centre (CascadeScatterModel):
  //  one constant ratio per partner energy on top of the shield part below.  (Held by the functor,
  //  as it outlives this call, and a refresh may replace the function's own meanwhile.)
  const std::shared_ptr<const CascadeScatterModel::Correction> scatter_corr = cascadeScatterCorrection();
  const auto scatter_ratio = [this,scatter_corr]( const double energy ) -> double {
    if( !scatter_corr || !scatter_corr->hasCentre() )
      return 1.0;
    const std::vector<double> * const scatter_ratios = &scatter_corr->centreRatios();
    const int j = CascadeSummingCalc::nearestEnergyIndex( m_cascadeCalc->allPartnerEnergies(), energy );
    return ((j >= 0) && (static_cast<size_t>(j) < scatter_ratios->size())) ? (*scatter_ratios)[j] : 1.0;
  };

  // Absolute total (any-deposit) efficiency: the shield-scatter continuum
  //  keeps this higher than pure transmission -
  //    eps_tot = eps_tot_bare * ( T_shield + A(E; AN, AD) ) * air * R(E)
  //  (see ShieldScatterAugment / the GADRAS benchmark recipe; R the held correction above).
  const auto tot_raw = [this,ctx,do_air,scatter,scatter_ratio]( const double energy ) -> T {
    if( ctx->fan_tot_abs )
    {
      // Ray by ray, plus the shield-scatter continuum on the bare total (as below, with the
      //  central ray's AN/AD).
      T v = ctx->fan_tot_abs( energy );
      if( scatter->valid() )
      {
        T aug = scatter->evaluate( energy, ctx->eff_an, ctx->total_ad_gcm2 )
                * std::max( 0.0, pointSourceTotEff( energy ).value );
        if( do_air )
          aug *= exp( -transmission_length_coefficient_air( energy ) * ctx->air_dist );
        v += aug;
      }
      return v * scatter_ratio( energy );
    }
    T att(0.0);
    for( const std::function<T(double)> &f : ctx->att_fcns )
      att += f( energy );
    T shield_part = exp( -att );
    if( scatter->valid() )
      shield_part += scatter->evaluate( energy, ctx->eff_an, ctx->total_ad_gcm2 );
    if( do_air )
      shield_part *= exp( -transmission_length_coefficient_air( energy ) * ctx->air_dist );
    return shield_part * scatter_ratio( energy ) * std::max( 0.0, pointSourceTotEff( energy ).value );
  };

  // The cascade engine queries these once per emission of every enumerated cascade, which for a
  //  cascade-rich nuclide is thousands of calls at the ~100 distinct energies the cascades contain
  //  (`EffLookup` in CeeLo's AnalyticCascade_imp.hpp is the funnel).  Every call re-enters
  //  ceelo::DetectorResponse::eps_total, which ray-traces a FRESH aperture quadrature - sampling an
  //  Eu-152 point fit put ~80% of the entire fit in make_aperture_quadrature/intersect_cylinder
  //  underneath these two functors.  So memoise per energy for the life of this evaluation: both
  //  are pure in the energy at these parameters, so a hit returns exactly what a recompute would,
  //  Jet derivative lanes included (same call, same point, same active lanes).  The volumetric
  //  twin does not need this - DistributedSrcCalcT::cascade_correction_factor's functors index
  //  pre-integrated per-partner tables instead of querying the response.
  //  (The memos are owned by the functors, which may be copied: shared.)
  const std::shared_ptr<std::map<double,T>> fep_memo = std::make_shared<std::map<double,T>>();
  const std::shared_ptr<std::map<double,T>> tot_memo = std::make_shared<std::map<double,T>>();

  const bool eff_memo = sm_use_cascade_eff_memo;

  PointCascadeFunctors<T> answer;
  answer.fep = [fep_raw,fep_memo,eff_memo]( const double energy ) -> T {
    if( !eff_memo )
      return fep_raw( energy );
    const typename std::map<double,T>::const_iterator pos = fep_memo->find( energy );
    if( pos != std::end(*fep_memo) )
      return pos->second;
    return fep_memo->emplace( energy, fep_raw(energy) ).first->second;
  };

  answer.tot = [tot_raw,tot_memo,eff_memo]( const double energy ) -> T {
    if( !eff_memo )
      return tot_raw( energy );
    const typename std::map<double,T>::const_iterator pos = tot_memo->find( energy );
    if( pos != std::end(*tot_memo) )
      return pos->second;
    return tot_memo->emplace( energy, tot_raw(energy) ).first->second;
  };

  // The photons' acceptance-weighted direction moments, for the gamma-gamma angular correlation
  //  over the detector's finite solid angle - the same model and geometry as the efficiencies.
  answer.moments = [this]( const double energy, const bool fep, ceelo::DirectionMoments &moments ) -> bool {
    return pointSourceDirectionMoments( energy, fep, moments );
  };

  return answer;
}//pointCascadeFunctors(...)


template <typename T>
void ShieldingSourceChi2Fcn::applyCascadeToClusterMap( std::map<double,T> &cluster_map,
                                 const SandiaDecay::Nuclide *nuclide,
                                 const T &age,
                                 const PointSrcAttenContext<T> &atten_ctx,
                                 std::map<double,double> *corrected_lines,
                                 std::map<double,T> *pure_sums ) const
{
  // Lines are corrected only when correcting for cascade summing; the sum-peak windows (their lines,
  //  and the pure cascade sums into them) whenever there are any - see #m_sumPeakWindows.
  const bool correct_lines = m_options.correct_for_cascade_summing;
  const bool do_sum_windows = !m_sumPeakWindows.empty();

  if( !m_cascadeCalc || !nuclide || (!correct_lines && !do_sum_windows) )
    return;

  if( cluster_map.empty() && !pure_sums )
    return;

  if( !m_detector || !m_detector->isValid() )
    return;

  // The engine's efficiency functors at the fit geometry (shared with #pointSourceCascadeResults).
  const PointCascadeFunctors<T> functors = pointCascadeFunctors( atten_ctx );
  const std::function<T(double)> &eps_fep_abs = functors.fep;
  const std::function<T(double)> &eps_tot_abs = functors.tot;
  const CascadeSummingCalc::DirectionMomentsFcn &eps_moments = functors.moments;

  // Applies one correction to the cluster map (and notes it for the calc log).  `c_net` is `T` on
  //  the freshly-computed path, which is what carries the derivative when a shield IS being fitted,
  //  and `T(scalar)` on the cached path, where the guard below guarantees that derivative is zero.
  const auto apply_one = [&cluster_map,corrected_lines]( const double energy_keV, const T &c_net,
                                                         const double c_in )
  {
    const auto pos = cluster_map.find( energy_keV );
    if( pos == std::end(cluster_map) )
      return;

    pos->second *= c_net;

    if( corrected_lines )
    {
      assert( !corrected_lines->count( energy_keV ) );  //one correction per line
      (*corrected_lines)[energy_keV] = c_in;
    }
  };//apply_one

  // The correction never depends on activity, so when nothing it DOES depend on carries a derivative
  //  lane it is the same number on every optimizer iteration and every autodiff pass - see
  //  #m_cascadeCorrCache for the key, the guard, and why the guard is what makes storing scalars
  //  sound.  Without the guard we run the engine and apply the Jet the engine returned, exactly as
  //  before: those lanes are the correction's real derivative and must not be dropped.
  const bool use_memo = (sm_use_cascade_corr_memo && atten_ctx.constant_in_params);

  // Keyed on the age BUCKET `CascadeSummingCalc::cascades` itself uses, not the raw age: two ages
  //  in one bucket enumerate the same cascades and so give the same correction, whereas a raw-age
  //  key would miss on every iteration of an age fit AND grow the map without bound.
  const std::pair<const SandiaDecay::Nuclide *,int> nuc_key( nuclide,
                                            CascadeSummingCalc::ageCacheBucket( scalar_of(age) ) );

  // Looks up, or computes and stores, the cached entries of one of the two memos.
  const auto memoised = [&]( std::map<std::pair<const SandiaDecay::Nuclide *,int>,
                                      std::map<std::vector<double>,std::vector<CascadeCorrEntry>>> &cache,
                             const std::function<std::vector<CascadeCorrEntry>()> &compute )
                                  -> std::vector<CascadeCorrEntry> {
    {
      std::lock_guard<std::mutex> lock( m_cascadeCorrMutex );
      const auto nuc_pos = cache.find( nuc_key );
      if( nuc_pos != std::end(cache) )
      {
        const auto sig_pos = nuc_pos->second.find( atten_ctx.signature );
        if( sig_pos != std::end(nuc_pos->second) )
          return sig_pos->second;
      }
    }

    const std::vector<CascadeCorrEntry> entries = compute();

    std::lock_guard<std::mutex> lock( m_cascadeCorrMutex );
    // A concurrent evaluation may have inserted this key meanwhile; the values are identical, so
    //  either one winning is fine.  Bounded: a fit with a free shielding dimension produces a new
    //  signature on every plain-double evaluation, so the per-nuclide map is cleared when it fills
    //  rather than growing with the iteration count (see sm_cascade_corr_cache_max_signatures).
    std::map<std::vector<double>,std::vector<CascadeCorrEntry>> &by_signature = cache[nuc_key];
    if( by_signature.size() >= sm_cascade_corr_cache_max_signatures )
      by_signature.clear();
    by_signature[atten_ctx.signature] = entries;
    return entries;
  };//memoised

  // Reduces engine results to scalar entries (the memo guard held, so they are lane-free; assert it
  //  rather than trust it, since a new path from the parameters into the correction that skipped
  //  `note_input` would show up here as a silently dropped Jacobian).
  const auto to_entries = [this,&nuclide,&age]( const std::vector<ceelo::AnalyticPeakResultT<T>> &corrections,
                                                const bool keep_pure ) -> std::vector<CascadeCorrEntry> {
    std::vector<CascadeCorrEntry> entries;
    entries.reserve( corrections.size() );
    const double per_parent = keep_pure ? pureSumPerParent( nuclide, scalar_of(age) ) : 0.0;
    for( const ceelo::AnalyticPeakResultT<T> &corr : corrections )
    {
      if( !corr.found && !(keep_pure && (scalar_of(corr.pure_sum_rate) > 0.0)) )
        continue;

      assert( !has_active_lanes( corr.c_net ) );
      assert( !has_active_lanes( corr.pure_sum_rate ) );

      CascadeCorrEntry entry;
      entry.energy_keV = corr.energy_keV;
      entry.found = corr.found;
      entry.c_net = scalar_of( corr.c_net );
      entry.c_in = scalar_of( corr.c_in );
      entry.pure_sum_rate = corr.found ? 0.0 : (scalar_of( corr.pure_sum_rate ) * per_parent);
      entries.push_back( entry );
    }
    return entries;
  };//to_entries

  // 1) The lines, when correcting them for cascade summing.
  if( correct_lines && !cluster_map.empty() )
  {
    if( !use_memo )
    {
      const std::vector<ceelo::AnalyticPeakResultT<T>> corrections
            = m_cascadeCalc->evaluate<T>( nuclide, scalar_of(age), eps_fep_abs, eps_tot_abs, eps_moments );

      for( const ceelo::AnalyticPeakResultT<T> &corr : corrections )
      {
        if( corr.found )
          apply_one( corr.energy_keV, corr.c_net, scalar_of(corr.c_in) );
      }
    }else
    {
      const std::vector<CascadeCorrEntry> entries = memoised( m_cascadeCorrCache, [&](){
        return to_entries( m_cascadeCalc->evaluate<T>( nuclide, scalar_of(age), eps_fep_abs, eps_tot_abs,
                                                      eps_moments ), false );
      } );

      for( const CascadeCorrEntry &corr : entries )
        apply_one( corr.energy_keV, T(corr.c_net), corr.c_in );
    }//if( the correction moves with a fitted parameter ) / else
  }//if( correct_lines )

  // 2) The sum-peak windows: the line of this nuclide one may hold (when not already corrected
  //  above), and the pure cascade sums into it.
  if( do_sum_windows )
  {
    std::vector<ceelo::PeakWindow> windows;
    for( const std::pair<double,double> &ew : m_sumPeakWindows )
    {
      ceelo::PeakWindow win;
      win.energy_keV = ew.first;
      win.tolerance_keV = ew.second;
      windows.push_back( win );
    }

    const auto use_result = [&]( const double energy_keV, const bool found, const T &c_net,
                                 const double c_in, const T &pure_rate ){
      if( found )
      {
        if( !correct_lines )
          apply_one( energy_keV, c_net, c_in );
      }else if( pure_sums )
      {
        (*pure_sums)[energy_keV] += pure_rate;
      }
    };//use_result

    if( !use_memo )
    {
      const double per_parent = pureSumPerParent( nuclide, scalar_of(age) );
      const std::vector<ceelo::AnalyticPeakResultT<T>> results
            = m_cascadeCalc->evaluateWindows<T>( nuclide, scalar_of(age), windows, eps_fep_abs, eps_tot_abs, true,
                                                eps_moments );
      for( const ceelo::AnalyticPeakResultT<T> &res : results )
      {
        if( res.found || (scalar_of(res.pure_sum_rate) > 0.0) )
          use_result( res.energy_keV, res.found, res.c_net, scalar_of(res.c_in),
                      res.pure_sum_rate * per_parent );
      }
    }else
    {
      const std::vector<CascadeCorrEntry> entries = memoised( m_sumWindowCache, [&](){
        return to_entries( m_cascadeCalc->evaluateWindows<T>( nuclide, scalar_of(age), windows,
                                                              eps_fep_abs, eps_tot_abs, true, eps_moments ), true );
      } );

      for( const CascadeCorrEntry &entry : entries )
        use_result( entry.energy_keV, entry.found, T(entry.c_net), entry.c_in,
                    T(entry.pure_sum_rate) );
    }//if( !use_memo ) / else
  }//if( do_sum_windows )
}//applyCascadeToClusterMap(...)

}//namespace GammaInteractionCalc

// The detector-side line integration; needs everything above.
#include "InterSpec/VolumetricLineIntegration_imp.hpp"

#endif //GammaInteractionCalc_imp_hpp
