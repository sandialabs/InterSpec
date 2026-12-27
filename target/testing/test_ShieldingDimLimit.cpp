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

#include <array>
#include <cmath>
#include <string>
#include <vector>
#include <iomanip>
#include <iostream>

#ifdef _WIN32
#include "winsock2.h"
#include "Windows.h"
#endif

#define BOOST_TEST_MODULE ShieldingDimLimit_suite
#include <boost/test/included/unit_test.hpp>

#include "ceres/jet.h"

#include "InterSpec/PhysicalUnits.h"
#include "InterSpec/GammaInteractionCalc.h"
#include "InterSpec/GammaInteractionCalc_imp.hpp"

#include "io/DetectorResponse.h"
#include "io/EfficiencyTransfer.h"

using namespace std;
using namespace boost::unit_test;

namespace
{
using GammaInteractionCalc::GeometryType;
using GammaInteractionCalc::DetectorGeomT;
using GammaInteractionCalc::detector_geom_from_config;
using GammaInteractionCalc::center_ray_exit_distance;

using Jet1 = ceres::Jet<double,1>;

const double cm = PhysicalUnits::cm;

// The detector face radius / setback are irrelevant to the geometric chord, but
//  must be something sane.
const double det_radius = 2.54 * cm;
const double det_setback = 0.0;

/** The point-source center-ray chord for a cumulative box/cylinder/sphere of the
 given outer dimensions, evaluated with plain doubles. */
double exit_double( GeometryType g, const std::array<double,3> &dims, double distance )
{
  const DetectorGeomT<double> det
        = detector_geom_from_config<double>( g, distance, det_radius, det_setback );
  return center_ray_exit_distance<double>( g, dims, det );
}

/** Same chord, with `swept` dimension carrying a unit derivative seed (lane 0), so
 the returned Jet's .v[0] is d(chord)/d(that dimension). */
Jet1 exit_jet( GeometryType g, const std::array<double,3> &dimvals, int swept, double distance )
{
  const DetectorGeomT<Jet1> det
        = detector_geom_from_config<Jet1>( g, Jet1(distance), det_radius, det_setback );
  std::array<Jet1,3> dims = { Jet1(dimvals[0]), Jet1(dimvals[1]), Jet1(dimvals[2]) };
  dims[swept].v[0] = 1.0;
  return center_ray_exit_distance<Jet1>( g, dims, det );
}

bool is_finite( double v ){ return std::isfinite(v); }

/** One chord-limit scenario: as the `swept` dimension of a single shell shrinks to
 zero (the other two held fixed), assert the chord value and its autodiff derivative
 stay finite, continuous, and converge to the documented zero-thickness limit.

 `expect_value(t)` is the analytic chord as a function of the swept dimension t.
 `expect_dval`    is the analytic d(chord)/d(swept) (constant for these cases: 1 for
                  the along-ray dimension, 0 for a perpendicular one). */
struct ChordCase
{
  string name;
  GeometryType geom;
  int swept;                       // index 0/1/2 of the dimension being shrunk
  std::array<double,3> fixed;      // values of all dims; fixed[swept] is overwritten by the sweep
  double distance;
  std::function<double(double)> expect_value;
  double expect_dval;
};

void run_chord_case( const ChordCase &c )
{
  // A geometric sweep of the swept dimension toward 0, then exactly 0, then a
  //  (non-physical) tiny negative to prove the branch is smooth across the bound.
  const vector<double> sweep = { 5.0*cm, 1.0*cm, 1.0e-2*cm, 1.0e-4*cm, 1.0e-6*cm,
                                 1.0e-9*cm, 1.0e-12*cm, 0.0, -1.0e-9*cm };

  double prev_deriv = std::numeric_limits<double>::quiet_NaN();
  for( const double t : sweep )
  {
    std::array<double,3> dims = c.fixed;
    dims[c.swept] = t;

    const Jet1 jet = exit_jet( c.geom, dims, c.swept, c.distance );
    const double val = jet.a;
    const double deriv = jet.v[0];

    const double exp_val = c.expect_value( t );

    BOOST_CHECK_MESSAGE( is_finite(val) && is_finite(deriv),
      c.name << " @ t=" << t/cm << "cm: non-finite chord (val=" << val << ", d=" << deriv << ")" );

    // Value: matches the analytic chord (absolute tol scaled to cm; chords are O(cm)).
    BOOST_CHECK_MESSAGE( fabs(val - exp_val) <= 1.0e-9*cm + 1.0e-7*fabs(exp_val),
      c.name << " @ t=" << t/cm << "cm: chord value " << val/cm << "cm != expected " << exp_val/cm << "cm" );

    // Derivative: matches the analytic limit derivative at every thickness, including 0.
    BOOST_CHECK_MESSAGE( fabs(deriv - c.expect_dval) <= 1.0e-6,
      c.name << " @ t=" << t/cm << "cm: d(chord)/d(dim) " << deriv << " != expected " << c.expect_dval );

    // Continuity: the derivative at successive (shrinking) thicknesses agrees - the
    //  "derivative at epsilon ~= derivative at zero" property the fit relies on.
    if( is_finite(prev_deriv) )
      BOOST_CHECK_MESSAGE( fabs(deriv - prev_deriv) <= 1.0e-6,
        c.name << " @ t=" << t/cm << "cm: derivative jumped " << prev_deriv << " -> " << deriv );
    prev_deriv = deriv;

    // Cross-check the autodiff derivative against a central finite difference of the
    //  double path, for strictly-positive (and not too tiny) thicknesses.
    if( t > 1.0e-5*cm )
    {
      const double h = 1.0e-3 * t;
      std::array<double,3> dp = dims, dm = dims;
      dp[c.swept] = t + h;
      dm[c.swept] = t - h;
      const double fd = ( exit_double(c.geom,dp,c.distance) - exit_double(c.geom,dm,c.distance) ) / (2.0*h);
      BOOST_CHECK_MESSAGE( fabs(deriv - fd) <= 1.0e-4 + 1.0e-4*fabs(fd),
        c.name << " @ t=" << t/cm << "cm: Jet deriv " << deriv << " != finite-diff " << fd );
    }
  }//for( sweep )
}//run_chord_case


using GammaInteractionCalc::DistributedSrcCalcT;
using GammaInteractionCalc::self_shielding_integration_imp;

/** Builds a single-material-shell volumetric calculator (the source is the only, innermost
 shell), with the `swept` outer dimension carrying the lane-0 derivative seed.  A fixed,
 finite attenuation coefficient is enough - the geometry, not the material, is under test. */
DistributedSrcCalcT<Jet1> make_vol_calc( GeometryType g, const std::array<double,3> &dims,
                                         int swept, double distance, bool exponential, double L )
{
  DistributedSrcCalcT<Jet1> calc;
  calc.m_geometry = g;
  calc.m_materialIndex = 0;
  calc.m_detector = detector_geom_from_config<Jet1>( g, Jet1(distance), det_radius, det_setback );
  calc.m_attenuateForAir = false;
  calc.m_airTransLenCoef = 0.0;
  calc.m_isInSituExponential = exponential;
  calc.m_inSituRelaxationLength = exponential ? L : -1.0;

  DistributedSrcCalcT<Jet1>::ShellInfo info;
  for( int i = 0; i < 3; ++i ) info.dims[i] = Jet1( dims[i] );
  info.dims[swept].v[0] = 1.0;
  info.trans_len_coef = Jet1( 0.10 / cm );   // a sane, finite per-length attenuation
  info.type = DistributedSrcCalcT<Jet1>::ShellType::Material;
  calc.m_shells.push_back( info );

  return calc;
}

/** Builds a nested two-shell calculator: a fixed non-source inner shell (index 0) surrounded by the
 source shell (index 1, m_materialIndex=1).  The source shell's `swept` cumulative *outer* dimension
 carries the lane-0 derivative seed; sweeping its thickness toward 0 collapses the source shell onto
 the inner core (its annular volume -> 0). */
DistributedSrcCalcT<Jet1> make_nested_vol_calc( GeometryType g, const std::array<double,3> &inner_dims,
                                                const std::array<double,3> &outer_dims, int swept,
                                                double distance )
{
  DistributedSrcCalcT<Jet1> calc;
  calc.m_geometry = g;
  calc.m_materialIndex = 1;   // source is the OUTER shell
  calc.m_detector = detector_geom_from_config<Jet1>( g, Jet1(distance), det_radius, det_setback );
  calc.m_attenuateForAir = false;
  calc.m_airTransLenCoef = 0.0;
  calc.m_isInSituExponential = false;
  calc.m_inSituRelaxationLength = -1.0;

  DistributedSrcCalcT<Jet1>::ShellInfo inner;
  for( int i = 0; i < 3; ++i ) inner.dims[i] = Jet1( inner_dims[i] );
  inner.trans_len_coef = Jet1( 0.05 / cm );
  inner.type = DistributedSrcCalcT<Jet1>::ShellType::Material;
  calc.m_shells.push_back( inner );

  DistributedSrcCalcT<Jet1>::ShellInfo outer;
  for( int i = 0; i < 3; ++i ) outer.dims[i] = Jet1( outer_dims[i] );
  outer.dims[swept].v[0] = 1.0;   // seed d/d(source-shell outer dim)
  outer.trans_len_coef = Jet1( 0.10 / cm );
  outer.type = DistributedSrcCalcT<Jet1>::ShellType::Material;
  calc.m_shells.push_back( outer );

  return calc;
}

/** Builds a source shell (index 0) inside a non-source shielding shell (index 1), with the shield's
 `swept` cumulative outer dimension carrying the lane-0 derivative seed. */
DistributedSrcCalcT<Jet1> make_shielded_vol_calc( GeometryType g, const std::array<double,3> &src_dims,
                                                  const std::array<double,3> &shield_dims, int swept,
                                                  double distance )
{
  DistributedSrcCalcT<Jet1> calc = make_nested_vol_calc( g, src_dims, shield_dims, swept, distance );
  calc.m_materialIndex = 0;   // source is the INNER shell
  return calc;
}

/** Closed-form single-shell (origin) volume, as a Jet (carries the seeded dim derivative).
 Used only by the variant 0/1 reference normalization. */
[[maybe_unused]] Jet1 single_shell_vol_jet( GeometryType g, const std::array<Jet1,3> &o )
{
  const double pi = PhysicalUnits::pi;
  switch( g )
  {
    case GeometryType::Spherical:      return (4.0/3.0)*pi*o[0]*o[0]*o[0];
    case GeometryType::CylinderEndOn:
    case GeometryType::CylinderSideOn: return pi*o[0]*o[0]*2.0*o[1];
    case GeometryType::Rectangular:    return 8.0*o[0]*o[1]*o[2];
    default: return Jet1(0.0);
  }
}

/** Closed-form single-shell in-situ exponential depth-integral norm, as a Jet (mirrors the
 build switch).  Used only by the variant 0/1 reference normalization. */
[[maybe_unused]] Jet1 single_shell_exp_norm_jet( GeometryType g, const std::array<Jet1,3> &o, double L )
{
  using ceres::exp;
  const double pi = PhysicalUnits::pi;
  switch( g )
  {
    case GeometryType::Spherical:
    { const Jet1 R = o[0];        return 4.0*pi*L*(L*L*(2.0-2.0*exp(-R/L)) - 2.0*L*R + R*R); }
    case GeometryType::CylinderEndOn:
    { const Jet1 R = 2.0*o[1];    return L*(1.0 - exp(-R/L)); }
    case GeometryType::Rectangular:
    { const Jet1 R = 2.0*o[2];    return L*(1.0 - exp(-R/L)); }
    case GeometryType::CylinderSideOn:
    { const Jet1 R = o[0];        return 2.0*L*pi*(L*(exp(-R/L)-1.0)+R); }
    default: return Jet1(0.0);
  }
}

/** Emitting-surface area of an in-situ exponential source - the area its per-m^2 activity refers
 to, per the table at GammaInteractionCalc::TraceActivityType (dims are the cumulative outer dims,
 with the cylinder half-length and the box half-extents). */
double in_situ_emitting_area( GeometryType g, const std::array<double,3> &d )
{
  const double pi = PhysicalUnits::pi;
  switch( g )
  {
    case GeometryType::Spherical:      return 4.0*pi*d[0]*d[0];
    case GeometryType::CylinderEndOn:  return pi*d[0]*d[0];
    case GeometryType::CylinderSideOn: return 2.0*pi*d[0]*(2.0*d[1]);
    case GeometryType::Rectangular:    return (2.0*d[0])*(2.0*d[1]);
    default: break;
  }
  return 1.0;
}//in_situ_emitting_area(...)


struct VolCase
{
  string name;
  GeometryType geom;
  int swept;                    // source dimension shrunk toward 0
  std::array<double,3> fixed;   // values of all dims; fixed[swept] overwritten by the sweep
  bool exponential;             // false = TotalActivity, true = in-situ ExponentialDistribution
};

/** Sweeps one source dimension of a single-shell volumetric source toward (and through) zero,
 building the contribution the way the compiled VOL_CALC_VARIANT does, and - at variant 2 -
 asserting the contribution value and its autodiff derivative stay finite and continuous
 through zero.  (At variants 0/1 the near-zero blow-up / floor is only printed, not asserted,
 so A/B builds stay green.) */
void run_vol_case( const VolCase &c )
{
  const double dist = 100.0*cm;
  const double L = 1.0*cm;       // relaxation length (exponential only)
  const double act = 3.7e10;     // arbitrary positive activity
  const double m2 = PhysicalUnits::m2;
  // Positive thicknesses shrinking to (and reaching) zero - the bounded fit's operating regime.
  //  (A negative thickness is non-physical and out of the source ray-tracing's domain, so it is
  //   not swept here; the bound at 0 is the relevant edge.)
  const vector<double> sweep = { 1.0*cm, 1.0e-2*cm, 1.0e-4*cm, 1.0e-6*cm,
                                 1.0e-9*cm, 1.0e-12*cm, 0.0 };

  vector<double> vals, derivs;
  for( const double t : sweep )
  {
    std::array<double,3> dims = c.fixed;
    dims[c.swept] = t;

    DistributedSrcCalcT<Jet1> calc = make_vol_calc( c.geom, dims, c.swept, dist, c.exponential, L );
    const std::array<Jet1,3> outer = calc.m_shells[0].dims;
    const double numerator = c.exponential ? (act / m2) : act;

#if( VOL_CALC_VARIANT == 2 )
    calc.m_srcVolumetricActivity = Jet1( numerator );
    calc.m_normalizeByVolume = true;
#elif( VOL_CALC_VARIANT == 0 )
    const Jet1 N0 = c.exponential ? single_shell_exp_norm_jet(c.geom,outer,L)
                                  : single_shell_vol_jet(c.geom,outer);
    calc.m_srcVolumetricActivity = Jet1(numerator) / N0;   // unguarded; -> Inf/NaN as shell -> 0
#else
    #error "Unknown VOL_CALC_VARIANT"
#endif

    self_shielding_integration_imp( calc, 1.0e-6, 2000000 );
    const Jet1 contrib = calc.integral * calc.m_srcVolumetricActivity;

    vals.push_back( contrib.a );
    derivs.push_back( contrib.v[0] );
    BOOST_TEST_MESSAGE( "    " << c.name << " @ t=" << t/cm << "cm: contrib=" << contrib.a
                        << " d/dt=" << contrib.v[0] );
  }//for( sweep )

#if( VOL_CALC_VARIANT == 2 )
  // (a) Finite VALUE at every thickness, including exactly 0.  This is the core win of variant 2:
  //     variant 0's act/vol (or act/m^2/norm) -> Inf/NaN as the source dimension -> 0, while
  //     variant 2 folds the normalization into the integrand and stays finite throughout.
  for( size_t i = 0; i < sweep.size(); ++i )
    BOOST_CHECK_MESSAGE( std::isfinite(vals[i]),
      c.name << " @ t=" << sweep[i]/cm << "cm: non-finite contribution value " << vals[i] );

  // (b) Finite, well-conditioned DERIVATIVE at every strictly-positive thickness (down to 1e-12 cm)
  //     - the finite Jacobian Ceres needs as a bounded dimension approaches its 0 lower bound.
  //     NOTE: at *exactly* 0 the off-center sphere/cylinder source ray-trace
  //     (exit_point_of_sphere_z_imp / cylinder_line_intersection_imp) has a pre-existing
  //     sqrt(arg)-with-arg->0 Jet singularity (and a value branch-switch for a zero-half-length
  //     cylinder) that is independent of this normalization reformulation - and outside the
  //     bounded fit's operating domain - so the exact-zero derivative is intentionally not asserted
  //     (see TODO.md).  rect-along-depth, whose ray-trace is the Stage-1 rectangle_exit_location,
  //     is in fact continuous through 0.
  const size_t last_pos = sweep.size() - 2;   // smallest strictly-positive thickness (1e-12 cm)
  for( size_t i = 0; i <= last_pos; ++i )
    BOOST_CHECK_MESSAGE( std::isfinite(derivs[i]),
      c.name << " @ t=" << sweep[i]/cm << "cm: non-finite contribution derivative " << derivs[i] );

  // (c) The value and derivative settle to a finite zero-thickness limit: the smallest positive
  //     thicknesses agree - the "derivative at epsilon ~= derivative at 0" property the fit relies
  //     on (here epsilon down to 1e-12 cm stands in for the 0 the ray-trace can't differentiate at).
  //
  //     WHICH quantity settles depends on what the activity is per.  A TotalActivity source keeps
  //     its activity as it shrinks, so the CONTRIBUTION settles.  An in-situ exponential source's
  //     activity is per unit EMITTING AREA (the table at GammaInteractionCalc::TraceActivityType),
  //     so when the swept dimension scales that area - a sphere's radius, a side-on cylinder's
  //     radius - the total activity, and with it the contribution and its derivative, correctly go
  //     to ZERO.  What settles there is the contribution PER UNIT EMITTING AREA, which is the
  //     quantity the physics actually fixes, so that is what is checked.  (The other two in-situ
  //     cases sweep a DEPTH, which leaves the emitting face unchanged, so their contribution
  //     settles like a TotalActivity one.)
  std::vector<double> area( sweep.size(), 1.0 );
  if( c.exponential )
  {
    for( size_t i = 0; i < sweep.size(); ++i )
    {
      std::array<double,3> d = c.fixed;
      d[c.swept] = sweep[i];
      area[i] = in_situ_emitting_area( c.geom, d );
    }
  }
  const bool area_scales = (fabs(area[last_pos] - area[0]) > 1.0e-12*fabs(area[0]));

  const double vref_raw = vals[last_pos];
  const double vref = vref_raw / (area_scales ? area[last_pos] : 1.0);
  const double dref = derivs[last_pos];
  for( size_t i = (last_pos >= 2 ? last_pos - 2 : 0); i <= last_pos; ++i )
  {
    const double v = vals[i] / (area_scales ? area[i] : 1.0);
    BOOST_CHECK_MESSAGE( fabs(v-vref) <= 1.0e-4*fabs(vref) + 1.0e-9,
      c.name << ": contribution" << (area_scales ? " per unit emitting area" : "")
      << " not settling toward zero thickness: " << v << " vs " << vref );
    if( !area_scales )
      BOOST_CHECK_MESSAGE( fabs(derivs[i]-dref) <= 1.0e-3*fabs(dref) + 1.0e-3,
        c.name << ": contribution derivative not settling toward zero thickness: " << derivs[i] << " vs " << dref );
  }

  if( area_scales )
  {
    // The raw contribution goes to zero with the emitting area, monotonically - what a fit walking
    //  such a dimension down to its 0 bound must see.  The DERIVATIVE is not asserted to shrink:
    //  d(A f)/dt = A' f + A f', so it vanishes only when the area is quadratic in the swept
    //  dimension (a sphere's radius) and settles to a constant when the area is linear in it (a
    //  side-on cylinder's radius, measured 1498.93).  Both are finite and continuous, which is
    //  what (b) and (d) require.
    for( size_t i = 1; i <= last_pos; ++i )
      BOOST_CHECK_MESSAGE( fabs(vals[i]) <= fabs(vals[i-1]) + 1.0e-12*fabs(vals[0]),
        c.name << ": contribution should shrink with the emitting area, but " << vals[i]
        << " at t=" << sweep[i]/cm << "cm exceeds " << vals[i-1] << " at t=" << sweep[i-1]/cm << "cm" );
  }

  // (d) Geometries whose off-center source ray-trace is derivative-continuous through *exactly* zero
  //     thickness additionally require the value and derivative to be finite and continuous AT 0 (no
  //     NaN, no value jump).  Rectangular (Stage-1 rectangle_exit_location_imp) qualifies; sphere and
  //     cylinder are added here as their exit ray-traces (exit_point_of_sphere_z_imp /
  //     cylinder_line_intersection_imp) are reformulated to factor the vanishing radius out of the
  //     intersection discriminant (so sqrt() is never of a quadratically-vanishing argument).
  const bool smooth_through_zero =
        (c.geom == GeometryType::Rectangular)
      || (c.geom == GeometryType::Spherical)
      || (c.geom == GeometryType::CylinderEndOn)
      || (c.geom == GeometryType::CylinderSideOn);
  if( smooth_through_zero )
  {
    const size_t i0 = sweep.size() - 1;   // exactly 0
    BOOST_CHECK_MESSAGE( std::isfinite(derivs[i0]),
      c.name << ": non-finite contribution derivative at exactly 0: " << derivs[i0] );
    // A source whose emitting area vanishes with the swept dimension has a zero-thickness LIMIT of
    //  zero, and the smallest sampled thickness has not reached it (the value falls linearly for a
    //  side-on radius), so continuity there means "no jump to a finite value at 0" - measured
    //  against the healthy regime rather than against the last sampled point.
    if( area_scales )
      BOOST_CHECK_MESSAGE( fabs(vals[i0]) <= 1.0e-4*fabs(vals[0]),
        c.name << ": contribution should vanish with the emitting area at exactly 0, but is "
        << vals[i0] << " against " << vals[0] << " in the healthy regime" );
    else
      BOOST_CHECK_MESSAGE( fabs(vals[i0]-vref_raw) <= 1.0e-4*fabs(vref_raw) + 1.0e-9,
        c.name << ": contribution value discontinuous at exactly 0: " << vals[i0] << " vs " << vref_raw );
    BOOST_CHECK_MESSAGE( fabs(derivs[i0]-dref) <= 1.0e-3*fabs(dref) + 1.0e-3,
      c.name << ": contribution derivative discontinuous at exactly 0: " << derivs[i0] << " vs " << dref );
  }
#else
  // Variants 0/1: the reformulation is inactive; only sanity-check the healthy regime so this
  //  case stays green when A/B-testing.  The near-zero behavior is printed above for the record.
  BOOST_CHECK_MESSAGE( std::isfinite(vals.front()) && std::isfinite(derivs.front()),
    c.name << ": non-finite contribution in the healthy regime (t=1cm)" );
#endif
}//run_vol_case

}//namespace


// The point-source center-ray chord through a single shell, as one of its
//  dimensions shrinks to zero.  On-axis, the chord equals the along-ray
//  dimension and is independent of the transverse dimensions; the derivative
//  w.r.t. the along-ray dimension is 1, and 0 w.r.t. a transverse one - and all
//  of this must hold continuously through (and at) zero thickness.
BOOST_AUTO_TEST_CASE( ChordZeroThicknessLimit_OnAxis )
{
  const double dist = 100.0*cm;
  vector<ChordCase> cases;

  // Spherical: chord = thickness (trivial baseline).
  cases.push_back( { "sphere-thickness", GeometryType::Spherical, 0, {1.0*cm,0,0}, dist,
                     [](double t){ return t; }, 1.0 } );

  // Rectangular: along-ray is the depth (index 2); width/height are transverse.
  cases.push_back( { "rect-depth(along)", GeometryType::Rectangular, 2, {5.0*cm,5.0*cm,1.0*cm}, dist,
                     [](double t){ return t; }, 1.0 } );
  cases.push_back( { "rect-width(perp)", GeometryType::Rectangular, 0, {1.0*cm,5.0*cm,5.0*cm}, dist,
                     [](double){ return 5.0*cm; }, 0.0 } );
  cases.push_back( { "rect-height(perp)", GeometryType::Rectangular, 1, {5.0*cm,1.0*cm,5.0*cm}, dist,
                     [](double){ return 5.0*cm; }, 0.0 } );

  // CylinderEndOn: along-ray is the half-length (index 1); radius is transverse.
  cases.push_back( { "cylEnd-halflen(along)", GeometryType::CylinderEndOn, 1, {5.0*cm,1.0*cm,0}, dist,
                     [](double t){ return t; }, 1.0 } );
  cases.push_back( { "cylEnd-radius(perp)", GeometryType::CylinderEndOn, 0, {1.0*cm,5.0*cm,0}, dist,
                     [](double){ return 5.0*cm; }, 0.0 } );

  // CylinderSideOn: along-ray is the radius (index 0); half-length is transverse.
  cases.push_back( { "cylSide-radius(along)", GeometryType::CylinderSideOn, 0, {1.0*cm,5.0*cm,0}, dist,
                     [](double t){ return t; }, 1.0 } );
  cases.push_back( { "cylSide-halflen(perp)", GeometryType::CylinderSideOn, 1, {5.0*cm,1.0*cm,0}, dist,
                     [](double){ return 5.0*cm; }, 0.0 } );

  for( const ChordCase &c : cases )
  {
    BOOST_TEST_MESSAGE( "  chord case: " << c.name );
    run_chord_case( c );
  }
}//ChordZeroThicknessLimit_OnAxis


// The volumetric-source contribution (integral * m_srcVolumetricActivity) as a single source
//  shell's dimension shrinks to zero.  At VOL_CALC_VARIANT 2 the reformulation keeps the value
//  and its autodiff derivative finite and continuous through zero (variant 0 -> Inf/NaN).  Covers
//  TotalActivity and in-situ ExponentialDistribution across all geometries.
BOOST_AUTO_TEST_CASE( VolumetricContributionZeroThicknessLimit )
{
  vector<VolCase> cases;

  // TotalActivity: any source dimension -> 0 collapses the volume (act/vol blows up at variant 0).
  cases.push_back( { "sph-TA-radius",      GeometryType::Spherical,     0, {1.0*cm,0,0},           false } );
  cases.push_back( { "cylEnd-TA-radius",   GeometryType::CylinderEndOn, 0, {1.0*cm,2.0*cm,0},      false } );
  cases.push_back( { "cylEnd-TA-halflen",  GeometryType::CylinderEndOn, 1, {2.0*cm,1.0*cm,0},      false } );
  cases.push_back( { "cylSide-TA-radius",  GeometryType::CylinderSideOn,0, {1.0*cm,2.0*cm,0},      false } );
  cases.push_back( { "cylSide-TA-halflen", GeometryType::CylinderSideOn,1, {2.0*cm,1.0*cm,0},      false } );
  cases.push_back( { "rect-TA-depth",      GeometryType::Rectangular,   2, {2.0*cm,2.0*cm,1.0*cm}, false } );
  cases.push_back( { "rect-TA-width",      GeometryType::Rectangular,   0, {1.0*cm,2.0*cm,2.0*cm}, false } );

  // In-situ ExponentialDistribution: the depth dimension -> 0 collapses the depth-integral norm.
  cases.push_back( { "sph-Exp-radius",     GeometryType::Spherical,     0, {1.0*cm,0,0},           true } );
  cases.push_back( { "cylEnd-Exp-halflen", GeometryType::CylinderEndOn, 1, {2.0*cm,1.0*cm,0},      true } );
  cases.push_back( { "cylSide-Exp-radius", GeometryType::CylinderSideOn,0, {1.0*cm,2.0*cm,0},      true } );
  cases.push_back( { "rect-Exp-depth",     GeometryType::Rectangular,   2, {2.0*cm,2.0*cm,1.0*cm}, true } );

  for( const VolCase &c : cases )
  {
    BOOST_TEST_MESSAGE( "  vol-contrib case: " << c.name );
    run_vol_case( c );
  }
}//VolumetricContributionZeroThicknessLimit


/** A source, and the layer around it, that both have no size: a fit can get there, as for a self-attenuating source whose peaks are
 not in the spectrum.  Then the outer surface of the layer has a radius of zero too. */
BOOST_AUTO_TEST_CASE( SourceAndLayerAroundItBothZeroSize )
{
  // All of the source, and the surface of the layer, are at the center, so there is nothing left to go through.
  {
    Jet1 radius( 0.0 );
    radius.v[0] = 1.0;
    Jet1 point[3] = { Jet1(0.0), Jet1(0.0), Jet1(0.0) };
    const Jet1 dist = GammaInteractionCalc::exit_point_of_sphere_z_imp<Jet1>( point, point, radius, Jet1(15.0*cm) );
    BOOST_TEST_MESSAGE( "Exit of a sphere with no size: distance " << dist.a << ", derivative " << dist.v[0] << ", at " << point[2].a );
    BOOST_CHECK_SMALL( dist.a, 1.0E-12 );
    BOOST_CHECK( std::isfinite( dist.v[0] ) );
    for( const Jet1 &coord : point )
      BOOST_CHECK_SMALL( coord.a, 1.0E-12 );
    // An assert in the integration below would end the program
    BOOST_REQUIRE( std::isfinite( dist.a ) && std::isfinite( dist.v[0] ) );
  }

  for( const GeometryType geom : { GeometryType::Spherical, GeometryType::CylinderEndOn, GeometryType::CylinderSideOn, GeometryType::Rectangular } )
  {
    // A thin source in a thin layer, both with this size (for the radius, or the size along the way to the detector, only)
    const int ndim = (geom == GeometryType::Spherical) ? 1 : ((geom == GeometryType::Rectangular) ? 3 : 2);
    double prev_contrib = -1.0;
    for( const double t : { 1.0E-2*cm, 1.0E-5*cm, 1.0E-8*cm, 0.0 } )
    {
      std::array<double,3> dims = { 0.0, 0.0, 0.0 };
      for( int i = 0; i < ndim; ++i )
        dims[i] = t;
      DistributedSrcCalcT<Jet1> calc = make_vol_calc( geom, dims, 0, 15.0*cm, false, 0.0 );
      DistributedSrcCalcT<Jet1>::ShellInfo layer = calc.m_shells[0];
      for( int i = 0; i < ndim; ++i )
        layer.dims[i] = calc.m_shells[0].dims[i] + Jet1( t );
      calc.m_shells.push_back( layer );
      calc.m_normalizeByVolume = true;  //so that it does not go to zero with the volume
      calc.m_srcVolumetricActivity = Jet1( 1.0E6 );
      self_shielding_integration_imp( calc, 1.0E-6, 2000000 );
      const double contrib = (calc.integral * calc.m_srcVolumetricActivity).a;
      BOOST_TEST_MESSAGE( "Geometry " << static_cast<int>(geom) << ", size " << t/cm << " cm: " << contrib );
      BOOST_CHECK_MESSAGE( std::isfinite( contrib ) && (contrib > 0.0), "Geometry " << static_cast<int>(geom) << ", size " << t/cm << " cm: " << contrib );
      if( (prev_contrib > 0.0) && (t < 1.0E-6*cm) )
        BOOST_CHECK_CLOSE( contrib, prev_contrib, 0.01 );
      prev_contrib = contrib;
    }//for( loop over sizes )
  }//for( loop over geometries )
}//SourceAndLayerAroundItBothZeroSize


// Nested multi-shell probe: a non-source inner shell surrounded by the source shell, sweeping the
//  source shell's outer dimension so its (annular) volume -> 0.  This is the multi-shell
//  (m_materialIndex>0) path - NOT what the single-shell reformulation above targets (sphere uses the
//  cancelled r^2/(Ro^2+RoRi+Ri^2) weight; cylinder/rect use raw dV/vol_annular).  For POSITIVE
//  thickness the contribution value+derivative must stay finite - asserted, so this protects the
//  nested ray-trace/weight fixes against a regression to NaN.  The exactly-zero full-collapse point
//  is observe-only: it is a known degenerate corner (the sphere derivative is NaN there; cylinder/rect
//  collapse the value to 0), guarded in production by the trace-source dimension lower bound rather
//  than by the integrand (see the rect-innervoid follow-up).
/** The same zero-thickness sweep on the LINE integration path (VolumetricLineIntegration_imp.hpp).

 The line path divides a chord by a source volume, so both go to zero together as a dimension does.
 The dispatcher keeps the line path in charge of the whole domain: the intervals are computed from
 each line's closest approach (precision linear, not quadratic, in distance/extent), and below
 `sm_line_path_extent_ratio_floor` the source is integrated through a copy whose vanishing extent is
 floored at that ratio.  This case exercises exactly that: a volumetric calculator with a (synthetic,
 MC-free) transfer response attached, swept through the floor to exactly zero via
 `integrate_volumetric_calculators`, must keep a finite value and derivative all the way down, must
 not jump between neighbouring sweep points, and must give the same value at exactly zero as at the
 floor itself (both are integrated through the same floored copy).

 The response is built with ceelo::make_transfer_response from an arbitrary positive anchor curve -
 no Monte Carlo and no data files, so this stays a fast unit test.  Absolute efficiencies are
 therefore not physical; only the limit behaviour is under test.
 */
BOOST_AUTO_TEST_CASE( VolumetricLinePathZeroThicknessLimit )
{
  using namespace GammaInteractionCalc;

  // A 3"x3" NaI with a thin Al can, and a plausible decreasing anchor curve.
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

  ceelo::AnchorCurve anchor;
  anchor.energies_keV = { 60.0, 100.0, 300.0, 662.0, 1000.0 };
  anchor.eff = { 2.0e-2, 1.3e-2, 5.0e-3, 3.0e-3, 2.2e-3 };
  anchor.frac_sigma = { 0.003, 0.003, 0.003, 0.003, 0.003 };

  std::shared_ptr<const ceelo::DetectorResponse> response
        = ceelo::make_transfer_response( gd, anchor, Eigen::Vector3d( 0.0, 0.0, -25.0 ) );
  BOOST_REQUIRE( response );

  struct LineCase { string name; GeometryType geom; int swept; std::array<double,3> fixed; };
  const vector<LineCase> cases = {
    { "cylEnd-line-radius",  GeometryType::CylinderEndOn, 0, { 1.0*cm, 2.0*cm, 0 } },
    { "cylEnd-line-halflen", GeometryType::CylinderEndOn, 1, { 2.0*cm, 1.0*cm, 0 } },
    { "rect-line-depth",     GeometryType::Rectangular,   2, { 2.0*cm, 2.0*cm, 1.0*cm } },
    { "sph-line-radius",     GeometryType::Spherical,     0, { 1.0*cm, 0, 0 } },
  };

  // Down through the extent floor (1e-10 of the 100 cm standoff = 1e-8 cm) to exactly zero.
  const double dist = 100.0*cm;
  const double floor_ext = sm_line_path_extent_ratio_floor * dist;
  const vector<double> sweep = { 1.0*cm, 1.0e-2*cm, 1.0e-4*cm, 1.0e-6*cm, 1.0e-7*cm, 3.0e-8*cm,
                                 floor_ext, 1.0e-9*cm, 1.0e-11*cm, 0.0 };
  const double act = 3.7e10;
  const int num_lines = 1 << 14;

  for( const LineCase &c : cases )
  {
    BOOST_TEST_MESSAGE( "  line-path case: " << c.name );
    vector<double> vals, derivs;
    for( const double t : sweep )
    {
      std::array<double,3> dims = c.fixed;
      dims[c.swept] = t;

      DistributedSrcCalcT<Jet1> calc = make_vol_calc( c.geom, dims, c.swept, dist, false, 1.0*cm );
      calc.m_srcVolumetricActivity = Jet1( act );
      calc.m_normalizeByVolume = true;
      calc.m_energy = 661.7;
      calc.m_effResponse = response;
      calc.m_effMethod = ShieldingSourceFitCalc::VolumetricEffMethod::MCTransfer;

      // The line set is built from the SCALAR dims, as ShieldingSourceChi2Fcn::volumetricLineCache
      //  does; the proposal is floored at the same ratio the dispatcher floors the source at, so it
      //  must build even for a dimension of exactly zero.
      const std::array<double,3> scalar_dims = { scalar_of(calc.m_shells[0].dims[0]),
                                                 scalar_of(calc.m_shells[0].dims[1]),
                                                 scalar_of(calc.m_shells[0].dims[2]) };
      const std::array<double,3> det_pos = { scalar_of(calc.m_detector.position[0]),
                                             scalar_of(calc.m_detector.position[1]),
                                             scalar_of(calc.m_detector.position[2]) };
      const std::array<double,3> det_axis = { calc.m_detector.axis[0], calc.m_detector.axis[1],
                                              calc.m_detector.axis[2] };
      BOOST_REQUIRE_NO_THROW( calc.m_lineCache = build_volumetric_line_cache( response, c.geom, 0,
                                                    scalar_dims, det_pos, det_axis, 0.0, num_lines ) );
      BOOST_REQUIRE( calc.m_lineCache );

      std::vector<std::unique_ptr<DistributedSrcCalcT<Jet1>>> calcs;
      calcs.push_back( std::make_unique<DistributedSrcCalcT<Jet1>>( calc ) );
      integrate_volumetric_calculators<Jet1>( calcs, false );

      const Jet1 contrib = calcs.front()->integral * calcs.front()->m_srcVolumetricActivity;
      vals.push_back( contrib.a );
      derivs.push_back( contrib.v[0] );
      BOOST_TEST_MESSAGE( "    " << c.name << " @ t=" << t/cm << "cm: contrib=" << contrib.a
                          << " d/dt=" << contrib.v[0] );
    }//for( sweep )

    for( size_t i = 0; i < sweep.size(); ++i )
    {
      BOOST_CHECK_MESSAGE( std::isfinite(vals[i]),
        c.name << " @ t=" << sweep[i]/cm << "cm: non-finite value " << vals[i] );
      if( sweep[i] > 0.0 )
        BOOST_CHECK_MESSAGE( std::isfinite(derivs[i]),
          c.name << " @ t=" << sweep[i]/cm << "cm: non-finite derivative " << derivs[i] );
    }

    // Continuity THROUGH the floor: the value must not jump between neighbouring sweep points once
    //  the source is thin enough that the contribution is settling toward its zero-thickness limit
    //  (the last unfloored point and the first floored one included).
    for( size_t i = 3; i + 1 < sweep.size(); ++i )
    {
      const double a = vals[i], b = vals[i+1];
      const double scale = std::max( std::fabs(a), std::fabs(b) );
      BOOST_CHECK_MESSAGE( std::fabs(a - b) <= 0.05*scale + 1.0e-9,
        c.name << ": value jumps through the extent floor, " << a << " -> " << b
               << " between t=" << sweep[i]/cm << " and " << sweep[i+1]/cm << " cm" );
    }

    // Everything at or below the floor is the same floored source, so exactly zero must reproduce
    //  the value AT the floor to round-off (the sweep entry at index 6 is floor_ext itself).
    {
      const double at_floor = vals[6], at_zero = vals.back();
      BOOST_CHECK_MESSAGE( std::fabs(at_zero - at_floor) <= 1.0e-6*std::fabs(at_floor),
        c.name << ": value at t=0 (" << at_zero << ") differs from the value at the extent floor ("
               << at_floor << ")" );
    }

    // REPORTED, NOT GATED: the same sweep on the element path, for the derivative.  The line
    //  path's d/dt is a sum over a FROZEN line set, and a line grazing the shrinking source has
    //  d(chord)/dt ~ t/sqrt(t^2 - b^2): the estimator is unbiased but its variance diverges at
    //  tangency, so the derivative's sampling noise scales as (value/t)/sqrt(N) while the true
    //  derivative stays finite - measured 2026-09-03, the line derivative is noise-dominated below
    //  an extent/distance ratio of ~1e-5 (see TODO.md, "line-path derivative of a vanishing
    //  extent").  The VALUE is unaffected, which is what the floor above is for.
    {
      const ScopedVolumetricIntegratorOverride force( VolumetricIntegrator::Element );
      for( size_t i = 0; i < sweep.size(); ++i )
      {
        const double t = sweep[i];
        std::array<double,3> dims = c.fixed;
        dims[c.swept] = t;
        DistributedSrcCalcT<Jet1> calc = make_vol_calc( c.geom, dims, c.swept, dist, false, 1.0*cm );
        calc.m_srcVolumetricActivity = Jet1( act );
        calc.m_normalizeByVolume = true;
        calc.m_energy = 661.7;
        calc.m_effResponse = response;
        calc.m_effMethod = ShieldingSourceFitCalc::VolumetricEffMethod::MCTransfer;
        std::vector<std::unique_ptr<DistributedSrcCalcT<Jet1>>> calcs;
        calcs.push_back( std::make_unique<DistributedSrcCalcT<Jet1>>( calc ) );
        try
        {
          integrate_volumetric_calculators<Jet1>( calcs, false );
        }catch( std::exception &e )
        {
          BOOST_TEST_MESSAGE( "    element @ t=" << t/cm << "cm: threw " << e.what() );
          continue;
        }
        const Jet1 contrib = calcs.front()->integral * calcs.front()->m_srcVolumetricActivity;
        BOOST_TEST_MESSAGE( "    element @ t=" << t/cm << "cm: contrib=" << contrib.a
                            << " d/dt=" << contrib.v[0] << "   (line/element: value "
                            << vals[i]/contrib.a << ", d/dt " << derivs[i]/contrib.v[0] << ")" );
      }
    }
  }//for( cases )
}//VolumetricLinePathZeroThicknessLimit


BOOST_AUTO_TEST_CASE( NestedShellZeroThicknessProbe )
{
  const double dist = 100.0*cm;
  const double act = 3.7e10;

  struct NC { string name; GeometryType geom; std::array<double,3> inner; int swept; };
  const vector<NC> ncs = {
    { "sph-nested-radius",      GeometryType::Spherical,      {1.0*cm, 0,      0},      0 },
    { "cylSide-nested-radius",  GeometryType::CylinderSideOn, {1.0*cm, 1.0*cm, 0},      0 },
    { "rect-nested-width",      GeometryType::Rectangular,    {1.0*cm, 1.0*cm, 1.0*cm}, 0 },
  };

  const vector<double> sweep = { 1.0*cm, 1.0e-2*cm, 1.0e-4*cm, 1.0e-6*cm, 1.0e-9*cm, 0.0 };

  for( const NC &c : ncs )
  {
    BOOST_TEST_MESSAGE( "  nested-shell probe: " << c.name );
    for( const double t : sweep )
    {
      std::array<double,3> outer = c.inner;
      outer[c.swept] = c.inner[c.swept] + t;   // cumulative outer dim = inner + thickness t

      DistributedSrcCalcT<Jet1> calc = make_nested_vol_calc( c.geom, c.inner, outer, c.swept, dist );
#if( VOL_CALC_VARIANT == 2 )
      calc.m_srcVolumetricActivity = Jet1( act );
      calc.m_normalizeByVolume = true;
#else
      calc.m_srcVolumetricActivity = Jet1( 1.0 );
#endif
      try
      {
        // Modest eval cap: the inner-core silhouette near-discontinuity under-converges anyway (the
        //  point of the probe), and we only assert finiteness (robust to convergence), so a low cap
        //  keeps the probe fast.
        self_shielding_integration_imp( calc, 1.0e-6, 100000 );
      }catch( std::exception &e )
      {
        BOOST_TEST_MESSAGE( "    " << c.name << " @ t=" << t/cm << "cm: threw " << e.what() );
        BOOST_CHECK_MESSAGE( t <= 0.0, c.name << " @ t=" << t/cm << "cm: threw at positive thickness" );
        continue;
      }

      const Jet1 contrib = calc.integral * calc.m_srcVolumetricActivity;
      const bool ok = std::isfinite(contrib.a) && std::isfinite(contrib.v[0]);
      BOOST_TEST_MESSAGE( "    " << c.name << " @ t=" << t/cm << "cm: contrib=" << contrib.a
                          << " d/dt=" << contrib.v[0] << (ok ? "" : "   <-- NON-FINITE")
                          << "  (evals=" << calc.m_num_evals << ")" );
      if( t > 0.0 )
        BOOST_CHECK_MESSAGE( ok, c.name << " @ t=" << t/cm
                            << "cm: non-finite nested contribution at positive thickness" );
    }//for( sweep )
  }//for( nested cases )
}//NestedShellZeroThicknessProbe


// Configs where one thickness of the source shell is exactly 0 but the shell still has NON-zero
//  volume (so this is NOT the full-collapse case): a radial-only annulus (same length as the inner
//  cylinder), an endcaps-only shell (same radius), and a rectangular slab pair (zero thickness in
//  two of three dims).  Sub-domains with a zero extent are skipped, so the remaining region has a
//  real volume - value and derivative should be finite.  The NON-zero (would-be-fit) dimension is
//  seeded.
BOOST_AUTO_TEST_CASE( OneDimZeroThicknessProbe )
{
  const double dist = 100.0*cm, act = 3.7e10;

  struct OC {
    string name; GeometryType geom;
    std::array<double,3> inner, outer; int seed;   // seed = the non-zero (fit) thickness dimension
  };
  const vector<OC> cases = {
    // Same-length cylinder: outer adds radial thickness (R 1->1.5), endcap thickness exactly 0 (L=1=L).
    { "cyl-same-length(radial only)", GeometryType::CylinderSideOn, {1.0*cm,1.0*cm,0}, {1.5*cm,1.0*cm,0}, 0 },
    // Endcaps-only cylinder: radial thickness exactly 0 (R=1=1), outer adds length (L 1->1.5).
    { "cyl-endcaps-only",             GeometryType::CylinderSideOn, {1.0*cm,1.0*cm,0}, {1.0*cm,1.5*cm,0}, 1 },
    // Rect: width thickness 0.5, height & depth thickness exactly 0 (a +/- x slab pair).
    { "rect-width-slab-only",         GeometryType::Rectangular,    {1.0*cm,1.0*cm,1.0*cm}, {1.5*cm,1.0*cm,1.0*cm}, 0 },
  };

  for( const OC &c : cases )
  {
    DistributedSrcCalcT<Jet1> calc = make_nested_vol_calc( c.geom, c.inner, c.outer, c.seed, dist );
    calc.m_srcVolumetricActivity = Jet1( act );
    calc.m_normalizeByVolume = true;
    self_shielding_integration_imp( calc, 1.0e-6, 500000 );
    const Jet1 contrib = calc.integral * calc.m_srcVolumetricActivity;
    const bool ok = std::isfinite(contrib.a) && std::isfinite(contrib.v[0]);
    BOOST_TEST_MESSAGE( "  one-dim-zero: " << c.name << ": contrib=" << contrib.a
                        << " d/d(fit dim)=" << contrib.v[0] << (ok ? "" : "   <-- NON-FINITE")
                        << "  (evals=" << calc.m_num_evals << ")" );
    BOOST_CHECK_MESSAGE( ok, c.name << ": non-finite contribution (one thickness 0, volume non-zero)" );
  }
}//OneDimZeroThicknessProbe


// A shielding shell outside the source with one thickness exactly 0: a fitted thickness on its lower
//  bound.  Rays then start on that shell's exit face, so the chord through it is 0, and its
//  derivative must be the finite one-sided d(chord)/d(thickness) - it was 0/0 = NaN for the
//  cylinder, whose chord was sqrt(|exit - start|^2).  Checked against a forward difference.
BOOST_AUTO_TEST_CASE( OuterShieldZeroThicknessProbe )
{
  const double dist = 100.0*cm, act = 3.7e10, h = 1.0e-2*cm;

  struct SC { string name; GeometryType geom; std::array<double,3> src; int swept; };
  // (An end-on shield's radial thickness is not probed: no ray toward the on-axis detector leaves
  //  the source through its side.)
  const vector<SC> cases = {
    { "cylEnd-shield-length",  GeometryType::CylinderEndOn,  {1.0*cm, 1.0*cm, 0},      1 },
    { "cylSide-shield-radius", GeometryType::CylinderSideOn, {1.0*cm, 1.0*cm, 0},      0 },
    { "rect-shield-depth",     GeometryType::Rectangular,    {1.0*cm, 1.0*cm, 1.0*cm}, 2 },
  };

  // Shield 1 cm thick in every other dimension, `t` thick in the swept one.
  const auto contribution = [=]( const SC &c, const double t ) -> Jet1 {
    std::array<double,3> shield = c.src;
    for( double &d : shield )
      d = (d > 0.0) ? (d + 1.0*cm) : d;
    shield[c.swept] = c.src[c.swept] + t;

    DistributedSrcCalcT<Jet1> calc = make_shielded_vol_calc( c.geom, c.src, shield, c.swept, dist );
    calc.m_srcVolumetricActivity = Jet1( act );
    calc.m_normalizeByVolume = true;
    self_shielding_integration_imp( calc, 1.0e-6, 500000 );
    return calc.integral * calc.m_srcVolumetricActivity;
  };

  for( const SC &c : cases )
  {
    const Jet1 at_zero = contribution( c, 0.0 );
    const Jet1 at_h = contribution( c, h );
    const double fd = (at_h.a - at_zero.a) / h;

    BOOST_TEST_MESSAGE( "  outer-shield-zero: " << c.name << ": contrib=" << at_zero.a
                        << " d/dt=" << at_zero.v[0] << " forward-diff=" << fd );
    BOOST_CHECK_MESSAGE( std::isfinite(at_zero.a) && std::isfinite(at_zero.v[0]),
                         c.name << ": non-finite contribution at zero shield thickness" );
    BOOST_CHECK_MESSAGE( fd < 0.0, c.name << ": a thicker shield should lower the contribution" );
    BOOST_CHECK_MESSAGE( std::fabs(at_zero.v[0] - fd) <= 0.05*std::fabs(fd),
                         c.name << ": d/dt " << at_zero.v[0] << " vs forward difference " << fd );
  }//for( cases )

  // The same zero-thickness shield, with the source's face on the detector face (its along-ray
  //  dimension at the fit's distance cap): rays reach the detector as they leave the source, so the
  //  shield's chord starts at its target.
  const vector<SC> at_face = {
    { "cylEnd-at-detector-face", GeometryType::CylinderEndOn, {1.0*cm, dist, 0},      1 },
    { "cylSide-at-detector-face", GeometryType::CylinderSideOn, {dist, 1.0*cm, 0},     0 },
    { "rect-at-detector-face",   GeometryType::Rectangular,   {1.0*cm, 1.0*cm, dist}, 2 },
    { "sphere-at-detector-face", GeometryType::Spherical,     {dist, 0, 0},           0 },
  };
  for( const SC &c : at_face )
  {
    const Jet1 contrib = contribution( c, 0.0 );

    // Continuous with the source's face just short of the detector: a finite but spurious shield
    //  chord from the target (as this once gave) would show here, where a finiteness check would not.
    SC short_of_face = c;
    short_of_face.src[c.swept] *= (1.0 - 1.0E-9);
    const double contrib_short = contribution( short_of_face, 0.0 ).a;
    const double rel_diff = std::fabs(contrib.a - contrib_short) / std::fabs(contrib_short);

    BOOST_TEST_MESSAGE( "  outer-shield-zero: " << c.name << ": contrib=" << contrib.a
                        << " d/dt=" << contrib.v[0] << " rel-diff to just short of face=" << rel_diff );
    BOOST_CHECK_MESSAGE( std::isfinite(contrib.a) && std::isfinite(contrib.v[0]),
                         c.name << ": non-finite contribution" );
    BOOST_CHECK_MESSAGE( rel_diff < 1.0E-6, c.name << ": contribution " << contrib.a
                         << " vs " << contrib_short << " just short of the detector face" );
  }
}//OuterShieldZeroThicknessProbe
