/* CeeLo: a Monte Carlo photon-transport library for computing gamma-ray
 and X-ray detector efficiency - developed as part of InterSpec.

 Copyright 2026 National Technology & Engineering Solutions of Sandia, LLC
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

#include "geometry/Cylinder.h"
#include <cfloat>
#include <cmath>
#include <algorithm>
#include <limits>
#include <atomic>    // TEMP(perf)
#include <cstdio>    // TEMP(perf)
#include <cstdlib>   // TEMP(perf)
#include <string>    // TEMP(perf)

namespace ceelo {

namespace {

constexpr double kEpsilon = 1.0e-12;
constexpr double kInfinity = std::numeric_limits<double>::max();

/// Clip a ray interval [t_enter, t_exit] (currently intersecting an infinite cylinder)
/// against the z-slab [z_min, z_max].  Also checks endcap intersections.
/// Returns false if the clipped interval is empty.
bool clip_to_z_range(
    const Eigen::Vector3d& origin,
    const Eigen::Vector3d& direction,
    double z_min, double z_max,
    double& t_enter, double& t_exit)
{
    double oz = origin.z();
    double dz = direction.z();

    if (std::abs(dz) < kEpsilon) {
        // Ray is parallel to endcaps
        if (oz < z_min || oz > z_max) {
            return false; // Outside the z-range entirely
        }
        // Inside z-range, t_enter/t_exit unchanged
        return t_enter < t_exit;
    }

    // Intersect with z=z_min and z=z_max planes
    double t_z_lo = (z_min - oz) / dz;
    double t_z_hi = (z_max - oz) / dz;
    if (t_z_lo > t_z_hi) std::swap(t_z_lo, t_z_hi);

    // Intersect the cylinder interval with the z-slab interval
    t_enter = std::max(t_enter, t_z_lo);
    t_exit  = std::min(t_exit,  t_z_hi);

    return t_enter < t_exit;
}

} // anonymous namespace

std::optional<RayHit> intersect_cylinder(
    const Eigen::Vector3d& origin,
    const Eigen::Vector3d& direction,
    double radius,
    double z_min,
    double z_max)
{
    // Solve the quadratic for the infinite cylinder x² + y² = R²
    // Ray: P(t) = O + t*D
    // (Ox + t*Dx)² + (Oy + t*Dy)² = R²
    // a*t² + b*t + c = 0
    double ox = origin.x(), oy = origin.y();
    double dx = direction.x(), dy = direction.y();

    double a = dx * dx + dy * dy;
    double b = 2.0 * (ox * dx + oy * dy);
    double c = ox * ox + oy * oy - radius * radius;

    double t_enter, t_exit;

    // Mirrors InterSpec's cylinder_line_intersection_imp (GammaInteractionCalc_imp.hpp), which
    // already solved this: test the UNSQUARED direction components against DBL_EPSILON, and use
    // the stable quadratic for everything else.
    //
    // The old test was `a = dx*dx + dy*dy < 1e-12`. Because `a` is a SQUARED quantity that is
    // sin^2(theta) for a unit direction, the threshold fired for every ray within 1e-6 rad of
    // axis-parallel -- ten orders of magnitude looser than intended -- and the companion test
    // `c > kEpsilon` then counted a ray starting exactly ON the surface (c == 0) as inside,
    // reporting a FULL-LENGTH phantom chord for a ray that actually tilts straight back out.
    if (std::abs(dx) < DBL_EPSILON && std::abs(dy) < DBL_EPSILON) {
        // Genuinely parallel to the axis.
        if (c > 0.0) {
            return std::nullopt; // Outside the cylinder, moving parallel
        }
        t_enter = -kInfinity;
        t_exit  =  kInfinity;
    } else {
        const double discriminant = b * b - 4.0 * a * c;
        if (discriminant < 0.0) {
            return std::nullopt; // No intersection with infinite cylinder
        }

        // Stable form: the textbook (-b +/- sqrt)/2a loses one root to cancellation when
        // |b| ~ sqrt(discriminant), i.e. for rays that just glance the cylinder.
        const double sqrt_disc = std::sqrt(discriminant);
        const double q = -0.5 * (b + ((b < 0.0) ? -sqrt_disc : sqrt_disc));
        const double t_root_a = q / a;
        const double t_root_b = (q != 0.0) ? (c / q) : t_root_a;
        t_enter = std::min(t_root_a, t_root_b);
        t_exit  = std::max(t_root_a, t_root_b);
    }

    // Clip to the finite z-range
    if (!clip_to_z_range(origin, direction, z_min, z_max, t_enter, t_exit)) {
        return std::nullopt;
    }

    // Must have some forward intersection
    if (t_exit <= 0.0) {
        return std::nullopt;
    }

    return RayHit{t_enter, t_exit};
}


/// Subtract the bore interval from a material interval, yielding the 0-2
/// surviving pieces.  Shared by the bored-cylinder helpers below and by the
/// dead-layer subtraction in Geometry::trace_cylinder_geometry, so every place
/// that removes the bore removes exactly the same thing.  See Cylinder.h for
/// the t_enter clamping convention.
int subtract_bore_interval(const RayHit& outer_hit,
                           const std::optional<RayHit>& bore_hit,
                           RayHit segments_out[2])
{
    if (!bore_hit || !bore_hit->valid()) {
        // Ray doesn't hit the bore — single continuous segment through crystal
        segments_out[0] = outer_hit;
        return 1;
    }

    // Subtract the bore from the outer crystal.
    // The outer crystal interval is [t_enter_out, t_exit_out].
    // The bore interval is [t_enter_bore, t_exit_bore].
    // Active segments = outer_interval minus bore_interval.

    double t_eo = std::max(outer_hit.t_enter, 0.0);
    double t_xo = outer_hit.t_exit;
    double t_eb = bore_hit->t_enter;
    double t_xb = bore_hit->t_exit;

    // Clamp bore interval to outer interval
    t_eb = std::max(t_eb, t_eo);
    t_xb = std::min(t_xb, t_xo);

    if (t_eb >= t_xb) {
        // Bore interval is empty within the outer crystal — single segment
        segments_out[0] = outer_hit;
        return 1;
    }

    // We have bore [t_eb, t_xb] inside outer [t_eo, t_xo].
    // Active segments are: [t_eo, t_eb] and [t_xb, t_xo]
    int count = 0;

    if (t_eo < t_eb - kEpsilon) {
        segments_out[count].t_enter = outer_hit.t_enter;
        segments_out[count].t_exit  = t_eb;
        count++;
    }

    if (t_xb < t_xo - kEpsilon) {
        segments_out[count].t_enter = t_xb;
        segments_out[count].t_exit  = t_xo;
        count++;
    }

    return count;
}

int intersect_bored_cylinder(
    const Eigen::Vector3d& origin,
    const Eigen::Vector3d& direction,
    double outer_radius,
    double bore_radius,
    double z_min,
    double z_max,
    double bore_z_start,
    double bore_z_end,
    RayHit segments_out[2])
{
    // Step 1: Intersect ray with the outer cylinder
    auto outer_hit = intersect_cylinder(origin, direction, outer_radius, z_min, z_max);
    if (!outer_hit || !outer_hit->valid()) {
        return 0; // Ray misses the outer crystal entirely
    }

    // Step 2: Intersect ray with the bore cylinder (flat bottom at bore_z_start)
    auto bore_hit = intersect_bore(origin, direction, bore_radius,
                                   bore_z_start, bore_z_end, /*rounded_tip=*/false);

    // Step 3: Subtract the bore from the outer crystal.
    return subtract_bore_interval(*outer_hit, bore_hit, segments_out);
}


// ---- Bulletized (rounded) front outer edge ----
//
// Notation used throughout this section, for a ray P(t) = O + t*D with D
// normalized, and rho(t) = sqrt(x(t)² + y(t)²):
//
//     q(t)  = a t² + b t + c   with a, b, c the usual infinite-cylinder
//                              quadratic coefficients, so rho = sqrt(q)
//     G(t)  = (rho(t) - rho_c)² + (z(t) - z_c)² - r_b²
//
// G is the signed "outside-ness" of the fillet torus: G < 0 inside the tube,
// G > 0 outside.  Setting G = 0 and clearing the square root gives the usual
// ray-torus quartic
//
//     t⁴ + 4β t³ + (4β² + 2γ - 4ρ_c² a) t² + (4βγ - 4ρ_c² b) t + γ² - 4ρ_c² c
//
// with β = O'·D, γ = O'·O' + ρ_c² - r_b², O' = O - (0,0,z_c).  We deliberately
// do NOT solve that quartic in closed form: its coefficients cancel
// catastrophically for exactly the rays we care about (grazing corner chords,
// i.e. near-double roots), and origins sit tens of cm from a sub-cm feature.
//
// Instead we exploit two structural facts:
//
//   1. G is CONVEX wherever rho >= rho_c.  rho(t) is a norm of an affine
//      function (convex), x -> (x - rho_c)² is convex and non-decreasing for
//      x >= rho_c, and (z - z_c)² is convex.  The corner zone requires
//      rho > rho_c, so G is convex on every corner-zone sub-segment.
//   2. Brackets are guaranteed.  Every point where the ray leaves the corner
//      zone while still inside the sharp cylinder lies on rho = rho_c with
//      z in [z_c - r_b, z_c], or on z = z_c with rho <= rho_c + r_b; both are
//      within r_b of the ring centre, i.e. G <= 0 there.  Those crossings are
//      closed form (a linear and a quadratic equation), so we can always
//      produce a sign-changing bracket, and convexity makes the root in it
//      unique.
//
// Together they make Newton's method, started from the bracket end that lies
// OUTSIDE the torus (G > 0), monotone: the tangent of a convex function lies
// below it, so each iterate lands between the previous one and the root and
// never overshoots.  The root is found in a handful of steps and the iteration
// cannot land on the wrong one; the bracket is kept only as a fallback.

namespace {

/// G(t) evaluated at a point.
inline double fillet_G(const Eigen::Vector3d& p, const FrontFillet& f) {
    const double rho = std::sqrt(p.x() * p.x() + p.y() * p.y());
    const double dr  = rho - f.rho_c;
    const double dz  = p.z() - f.z_c;
    return dr * dr + dz * dz - f.r_b_sq;
}

inline double fillet_G_at(const Eigen::Vector3d& origin,
                          const Eigen::Vector3d& direction,
                          const FrontFillet& f, double t) {
    return fillet_G(origin + direction * t, f);
}

/// G(t) and dG/dt together, sharing the one square root; G is fillet_G_at()'s
/// value bit for bit.  q'(t) = 2(a t) + b; d/dt (rho - rho_c)² = q' (1 - rho_c/rho).
/// rho >= rho_c > 0 on every interval this is used, so there is no division
/// hazard.
inline void fillet_G_dG_at(const Eigen::Vector3d& origin,
                           const Eigen::Vector3d& direction,
                           const FrontFillet& f, double t,
                           double& g, double& dg) {
    const Eigen::Vector3d p = origin + direction * t;
    const double rho = std::sqrt(p.x() * p.x() + p.y() * p.y());
    const double dr  = rho - f.rho_c;
    const double dz  = p.z() - f.z_c;
    g = dr * dr + dz * dz - f.r_b_sq;
    const double dq  = 2.0 * (p.x() * direction.x() + p.y() * direction.y());
    const double drho_term = (rho > 0.0) ? dq * (1.0 - f.rho_c / rho) : 0.0;
    dg = drho_term + 2.0 * direction.z() * dz;
}

/// dG/dt and d2G/dt2 together.  With q = rho^2 (a quadratic in t, q'' = 2a):
///   G'' = q'' (1 - rho_c/rho) + rho_c q'^2 / (2 rho^3) + 2 dz^2,
/// which is >= 0 wherever rho >= rho_c -- the convexity used throughout.
inline void fillet_dG_d2G_at(const Eigen::Vector3d& origin,
                             const Eigen::Vector3d& direction,
                             const FrontFillet& f, double t,
                             double& dg, double& d2g) {
    const Eigen::Vector3d p = origin + direction * t;
    const double rho = std::sqrt(p.x() * p.x() + p.y() * p.y());
    const double dq  = 2.0 * (p.x() * direction.x() + p.y() * direction.y());
    const double a   = direction.x() * direction.x() + direction.y() * direction.y();
    const double dz  = direction.z();
    if (rho > 0.0) {
        const double ratio = f.rho_c / rho;
        dg  = dq * (1.0 - ratio) + 2.0 * dz * (p.z() - f.z_c);
        d2g = 2.0 * a * (1.0 - ratio) + 0.5 * ratio * dq * dq / (rho * rho)
            + 2.0 * dz * dz;
    } else {
        dg  = 2.0 * dz * (p.z() - f.z_c);
        d2g = 2.0 * dz * dz;
    }
}

/// True when `p` is in the material the bulletization removes: inside the
/// corner zone {rho > rho_c, z < z_c} and outside the fillet torus.  All three
/// tests are strict, so a point exactly on a surface the sharp and bulletized
/// solids share is left untouched (and therefore stays exact).
inline bool in_removed_corner(const Eigen::Vector3d& p, const FrontFillet& f) {
    if (p.z() >= f.z_c) return false;
    const double rho_sq = p.x() * p.x() + p.y() * p.y();
    if (rho_sq <= f.rho_c * f.rho_c) return false;
    return fillet_G(p, f) > 0.0;
}

/// First t > `t_from` (capped at `t_cap`) at which the ray leaves the corner
/// zone, by rising to z = z_c or by falling to rho = rho_c.
double corner_exit_forward(const Eigen::Vector3d& origin,
                           const Eigen::Vector3d& direction,
                           const FrontFillet& f, double t_from, double t_cap) {
    double t_stop = t_cap;

    if (direction.z() > kEpsilon) {
        const double tz = (f.z_c - origin.z()) / direction.z();
        if (tz > t_from && tz < t_stop) t_stop = tz;
    }

    const double a = direction.x() * direction.x() + direction.y() * direction.y();
    if (a > kEpsilon) {
        const double b = 2.0 * (origin.x() * direction.x() + origin.y() * direction.y());
        const double c = origin.x() * origin.x() + origin.y() * origin.y()
                       - f.rho_c * f.rho_c;
        const double disc = b * b - 4.0 * a * c;
        if (disc > 0.0) {
            // Entry into {rho <= rho_c}; the ray is outside it at t_from.
            const double s0 = (-b - std::sqrt(disc)) * (0.5 / a);
            if (s0 > t_from && s0 < t_stop) t_stop = s0;
        }
    }

    return t_stop;
}

/// Mirror of corner_exit_forward() walking backwards from `t_from` (floored
/// at `t_floor`).
double corner_exit_backward(const Eigen::Vector3d& origin,
                            const Eigen::Vector3d& direction,
                            const FrontFillet& f, double t_from, double t_floor) {
    double t_stop = t_floor;

    if (direction.z() < -kEpsilon) {
        const double tz = (f.z_c - origin.z()) / direction.z();
        if (tz < t_from && tz > t_stop) t_stop = tz;
    }

    const double a = direction.x() * direction.x() + direction.y() * direction.y();
    if (a > kEpsilon) {
        const double b = 2.0 * (origin.x() * direction.x() + origin.y() * direction.y());
        const double c = origin.x() * origin.x() + origin.y() * origin.y()
                       - f.rho_c * f.rho_c;
        const double disc = b * b - 4.0 * a * c;
        if (disc > 0.0) {
            const double s1 = (-b + std::sqrt(disc)) * (0.5 / a);
            if (s1 < t_from && s1 > t_stop) t_stop = s1;
        }
    }

    return t_stop;
}

/// Root of G on a bracket with G(t_out) > 0 >= G(t_in), on which G is convex.
///
/// Newton from the OUTSIDE end t_out: monotone toward the root (see the section
/// comment), so it needs no safeguard to stay in the bracket; the bracket is
/// tracked only to bisect if rounding ever throws an iterate out of it.  The
/// iteration stops when a step is below 1e-14 (1 + |t|) -- including the step
/// of exactly zero a fully converged Newton iterate takes, which must END the
/// iteration.  (Treating that iterate as "outside the bracket", because it
/// coincides with the bracket end it just became, and bisecting instead, cost
/// 20-50 iterations on a quarter of all solves.)
double solve_fillet_root(const Eigen::Vector3d& origin,
                         const Eigen::Vector3d& direction,
                         const FrontFillet& f, double t_out, double t_in) {
    double x_pos = t_out;  // G > 0
    double x_neg = t_in;   // G <= 0
    double t = t_out;
    double g = 0.0, dg = 0.0;
    fillet_G_dG_at(origin, direction, f, t, g, dg);

    for (int iter = 0; iter < 80; ++iter) {
        const double lo = std::min(x_neg, x_pos);
        const double hi = std::max(x_neg, x_pos);

        double t_next = (dg != 0.0) ? (t - g / dg) : 0.5 * (lo + hi);
        if (!(t_next >= lo && t_next <= hi)) {
            t_next = 0.5 * (lo + hi);
        }

        const double step = std::abs(t_next - t);
        t = t_next;
        const double tol = 1.0e-14 * (1.0 + std::abs(t));
        if (step <= tol) break;

        fillet_G_dG_at(origin, direction, f, t, g, dg);
        if (g > 0.0) x_pos = t; else x_neg = t;
        // Where G is quantized, Newton can hop between the two bracket ends
        // with steps just above the tolerance; the root is pinned already.
        if (std::abs(x_pos - x_neg) <= tol) break;
    }

    return t;
}

/// Minimiser of the convex G on [lo, hi].  Only reached for chords that stay
/// inside the corner zone from end to end -- a grazing corner clip, or a
/// complete miss.
///
/// Newton on the monotone derivative dG, bisecting whenever a step leaves the
/// bracket.  G is flat at its minimum -- an error dt in the minimiser changes
/// G by O(dt^2) -- so stopping at 1e-10 leaves G(t_min), the only thing the
/// caller reads besides using t_min as a bracket end, at the rounding of G
/// itself.
double minimize_fillet_G(const Eigen::Vector3d& origin,
                         const Eigen::Vector3d& direction,
                         const FrontFillet& f, double lo, double hi) {
    double dg = 0.0, d2g = 0.0;
    fillet_dG_d2G_at(origin, direction, f, lo, dg, d2g);
    if (dg >= 0.0) return lo;
    const double dg_lo = dg, d2g_lo = d2g;
    fillet_dG_d2G_at(origin, direction, f, hi, dg, d2g);
    if (dg <= 0.0) return hi;

    // dG(lo) < 0 < dG(hi).  Start from the end whose derivative is smaller in
    // magnitude: the minimiser is nearer to it.
    double t = hi;
    if (-dg_lo < dg) { t = lo; dg = dg_lo; d2g = d2g_lo; }

    for (int iter = 0; iter < 80; ++iter) {
        double t_next = (d2g > 0.0) ? (t - dg / d2g) : 0.5 * (lo + hi);
        if (!(t_next >= lo && t_next <= hi)) {
            t_next = 0.5 * (lo + hi);
        }

        const double step = std::abs(t_next - t);
        t = t_next;
        if (step <= 1.0e-10 * (1.0 + std::abs(t))) break;

        fillet_dG_d2G_at(origin, direction, f, t, dg, d2g);
        if (dg > 0.0) hi = t; else lo = t;
    }

    return t;
}

// ---------------------------------------------------------------------------
// TEMP(perf): the pre-optimization fillet solver, kept verbatim for same-binary
// A/B and shadow checking (CEELO_PERF_FILLET=legacy|shadow).  Removed once the
// new solver has passed its gates.
// ---------------------------------------------------------------------------
inline double legacy_fillet_dG_at(const Eigen::Vector3d& origin,
                                  const Eigen::Vector3d& direction,
                                  const FrontFillet& f, double t) {
    const Eigen::Vector3d p = origin + direction * t;
    const double rho = std::sqrt(p.x() * p.x() + p.y() * p.y());
    const double dq  = 2.0 * (p.x() * direction.x() + p.y() * direction.y());
    const double drho_term = (rho > 0.0) ? dq * (1.0 - f.rho_c / rho) : 0.0;
    return drho_term + 2.0 * direction.z() * (p.z() - f.z_c);
}

double legacy_solve_fillet_root(const Eigen::Vector3d& origin,
                                const Eigen::Vector3d& direction,
                                const FrontFillet& f, double t_out, double t_in,
                                int* iters = nullptr) {
    double x_pos = t_out;  // G > 0
    double x_neg = t_in;   // G <= 0
    double t = 0.5 * (x_pos + x_neg);
    int iter = 0;
    for (; iter < 80; ++iter) {
        const double g = fillet_G_at(origin, direction, f, t);
        if (g > 0.0) x_pos = t; else x_neg = t;

        const double lo = std::min(x_neg, x_pos);
        const double hi = std::max(x_neg, x_pos);

        const double dg = legacy_fillet_dG_at(origin, direction, f, t);
        double t_next = (dg != 0.0) ? (t - g / dg) : 0.5 * (lo + hi);
        if (!(t_next > lo && t_next < hi)) {
            t_next = 0.5 * (lo + hi);
        }

        const double step = std::abs(t_next - t);
        t = t_next;
        if (step <= 1.0e-14 * (1.0 + std::abs(t))) break;
    }
    if (iters) *iters = iter;
    return t;
}

double legacy_minimize_fillet_G(const Eigen::Vector3d& origin,
                                const Eigen::Vector3d& direction,
                                const FrontFillet& f, double lo, double hi) {
    if (legacy_fillet_dG_at(origin, direction, f, lo) >= 0.0) return lo;
    if (legacy_fillet_dG_at(origin, direction, f, hi) <= 0.0) return hi;

    for (int iter = 0; iter < 80; ++iter) {
        const double mid = 0.5 * (lo + hi);
        if (mid <= lo || mid >= hi) break;  // exhausted double precision
        if (legacy_fillet_dG_at(origin, direction, f, mid) > 0.0) hi = mid; else lo = mid;
    }

    return 0.5 * (lo + hi);
}

bool legacy_correct_hit_for_front_fillet(
    const Eigen::Vector3d& origin,
    const Eigen::Vector3d& direction,
    const FrontFillet& fillet,
    RayHit& hit,
    int* max_iters = nullptr)
{
    const bool fix_enter =
        in_removed_corner(origin + direction * hit.t_enter, fillet);
    const bool fix_exit =
        in_removed_corner(origin + direction * hit.t_exit, fillet);

    if (!fix_enter && !fix_exit) {
        return true;
    }

    double in_enter = hit.t_enter, in_exit = hit.t_exit;
    bool have_enter = false, have_exit = false;

    if (fix_enter) {
        const double t = corner_exit_forward(origin, direction, fillet,
                                             hit.t_enter, hit.t_exit);
        if (fillet_G_at(origin, direction, fillet, t) <= 0.0) {
            in_enter = t;
            have_enter = true;
        }
    }
    if (fix_exit) {
        const double t = corner_exit_backward(origin, direction, fillet,
                                              hit.t_exit, hit.t_enter);
        if (fillet_G_at(origin, direction, fillet, t) <= 0.0) {
            in_exit = t;
            have_exit = true;
        }
    }

    if ((fix_enter && !have_enter) || (fix_exit && !have_exit)) {
        const double t_min = legacy_minimize_fillet_G(origin, direction, fillet,
                                                      hit.t_enter, hit.t_exit);
        if (fillet_G_at(origin, direction, fillet, t_min) >= 0.0) {
            return false;
        }
        if (fix_enter && !have_enter) { in_enter = t_min; have_enter = true; }
        if (fix_exit  && !have_exit)  { in_exit  = t_min; have_exit  = true; }
    }

    int it = 0, it_max = 0;
    if (fix_enter) {
        hit.t_enter = legacy_solve_fillet_root(origin, direction, fillet,
                                               hit.t_enter, in_enter, &it);
        it_max = std::max(it_max, it);
    }
    if (fix_exit) {
        hit.t_exit = legacy_solve_fillet_root(origin, direction, fillet,
                                              hit.t_exit, in_exit, &it);
        it_max = std::max(it_max, it);
    }
    if (max_iters) *max_iters = it_max;

    return hit.t_enter < hit.t_exit;
}

// 0 = new solver, 1 = legacy solver, 2 = shadow (run both, report mismatches).
int perf_fillet_mode() {
    static const int mode = [] {
        const char* e = std::getenv("CEELO_PERF_FILLET");
        if (!e) return 0;
        const std::string v(e);
        return v == "legacy" ? 1 : (v == "shadow" ? 2 : 0);
    }();
    return mode;
}
// ---------------------------------------------------------------------------

} // anonymous namespace

static bool correct_hit_for_front_fillet_impl(   // TEMP(perf): split for the shadow mode
    const Eigen::Vector3d& origin, const Eigen::Vector3d& direction,
    const FrontFillet& fillet, RayHit& hit, bool forward_only);

bool correct_hit_for_front_fillet(
    const Eigen::Vector3d& origin,
    const Eigen::Vector3d& direction,
    const FrontFillet& fillet,
    RayHit& hit,
    bool forward_only)
{
    // forward_only: the caller keeps only t >= 0.  An entry point behind an
    // origin that is itself inside the bulletized solid (inside the sharp
    // cylinder -- t_enter < 0 < t_exit -- and not in the removed corner) then
    // clamps to 0 whatever its exact value, so it is left where it is; the
    // solid is convex, so the exit is found exactly as before.
    // TEMP(perf): legacy / shadow modes.
    if (const int mode = perf_fillet_mode()) {
        RayHit legacy_hit = hit;
        int iters = 0;
        const bool legacy_ok = legacy_correct_hit_for_front_fillet(
            origin, direction, fillet, legacy_hit, &iters);
        if (mode == 1) {
            hit = legacy_hit;
            return legacy_ok;
        }
        RayHit new_hit = hit;
        const bool new_ok = correct_hit_for_front_fillet_impl(
            origin, direction, fillet, new_hit, forward_only);
        // Compare what a forward-only caller sees: validity, and the interval
        // clamped to t >= 0.
        const bool legacy_valid = legacy_ok && legacy_hit.t_exit > 0.0;
        const bool new_valid = new_ok && new_hit.t_exit > 0.0;
        const double d_enter = std::abs(std::max(legacy_hit.t_enter, 0.0)
                                        - std::max(new_hit.t_enter, 0.0));
        const double d_exit = std::abs(legacy_hit.t_exit - new_hit.t_exit);
        static std::atomic<int> n_reported{0};
        static const double tol = [] {
            const char* e = std::getenv("CEELO_PERF_FILLET_TOL");
            return e ? std::atof(e) : 1.0e-11;
        }();
        if ((legacy_valid != new_valid
             || (legacy_valid && (d_enter > tol || d_exit > tol)))
            && n_reported.fetch_add(1) < 40) {
            std::fprintf(stderr,
                "FILLET MISMATCH legacy(ok=%d [%.17g, %.17g] iters=%d) new(ok=%d [%.17g, %.17g])"
                " sharp[%.17g, %.17g]\n  origin=(%.17g, %.17g, %.17g) dir=(%.17g, %.17g, %.17g)"
                " fillet(rho_c=%.17g z_c=%.17g r_b=%.17g) fwd=%d\n",
                int(legacy_ok), legacy_hit.t_enter, legacy_hit.t_exit, iters,
                int(new_ok), new_hit.t_enter, new_hit.t_exit, hit.t_enter, hit.t_exit,
                origin.x(), origin.y(), origin.z(),
                direction.x(), direction.y(), direction.z(),
                fillet.rho_c, fillet.z_c, fillet.r_b, int(forward_only));
        }
        hit = new_hit;
        return new_ok;
    }
    return correct_hit_for_front_fillet_impl(origin, direction, fillet, hit, forward_only);
}

static bool correct_hit_for_front_fillet_impl(
    const Eigen::Vector3d& origin,
    const Eigen::Vector3d& direction,
    const FrontFillet& fillet,
    RayHit& hit,
    bool forward_only)
{
    const bool entry_irrelevant = forward_only && hit.t_enter < 0.0
                                  && !in_removed_corner(origin, fillet);
    const bool fix_enter = !entry_irrelevant &&
        in_removed_corner(origin + direction * hit.t_enter, fillet);
    const bool fix_exit =
        in_removed_corner(origin + direction * hit.t_exit, fillet);

    if (!fix_enter && !fix_exit) {
        return true;  // both endpoints lie on shared surfaces — already exact
    }

    // Each endpoint needing correction gets its own bracket end inside the
    // solid, taken at the point where the ray leaves the corner zone.  A zone
    // exit strictly inside the chord is on the zone's boundary within the
    // sharp solid, where G <= 0 exactly (G = 0 only on the two circles where
    // the fillet meets the side wall and the front face), so it is taken
    // whatever the sign rounding gives G there: a ray through one of those
    // circles must not fall to the whole-chord minimiser below, which relies
    // on the chord staying in the zone (where G is convex).
    double in_enter = hit.t_enter, in_exit = hit.t_exit;
    bool have_enter = false, have_exit = false;

    if (fix_enter) {
        const double t = corner_exit_forward(origin, direction, fillet,
                                             hit.t_enter, hit.t_exit);
        if (t < hit.t_exit || fillet_G_at(origin, direction, fillet, t) <= 0.0) {
            in_enter = t;
            have_enter = true;
        }
    }
    if (fix_exit) {
        const double t = corner_exit_backward(origin, direction, fillet,
                                              hit.t_exit, hit.t_enter);
        if (t > hit.t_enter || fillet_G_at(origin, direction, fillet, t) <= 0.0) {
            in_exit = t;
            have_exit = true;
        }
    }

    if ((fix_enter && !have_enter) || (fix_exit && !have_exit)) {
        // The chord never leaves the corner zone: it either clips the fillet
        // as a grazing chord or misses the solid altogether.
        const double t_min = minimize_fillet_G(origin, direction, fillet,
                                               hit.t_enter, hit.t_exit);
        if (fillet_G_at(origin, direction, fillet, t_min) >= 0.0) {
            return false;  // passes through removed corner material only
        }
        if (fix_enter && !have_enter) { in_enter = t_min; have_enter = true; }
        if (fix_exit  && !have_exit)  { in_exit  = t_min; have_exit  = true; }
    }

    if (fix_enter) {
        hit.t_enter = solve_fillet_root(origin, direction, fillet,
                                        hit.t_enter, in_enter);
    }
    if (fix_exit) {
        hit.t_exit = solve_fillet_root(origin, direction, fillet,
                                       hit.t_exit, in_exit);
    }

    return hit.t_enter < hit.t_exit;
}


std::optional<RayHit> intersect_bulletized_cylinder(
    const Eigen::Vector3d& origin,
    const Eigen::Vector3d& direction,
    double radius,
    double z_min,
    double z_max,
    const FrontFillet& fillet,
    bool forward_only)
{
    auto hit = intersect_cylinder(origin, direction, radius, z_min, z_max);
    if (!hit) return std::nullopt;

    if (!correct_hit_for_front_fillet(origin, direction, fillet, *hit, forward_only)) {
        return std::nullopt;
    }
    if (hit->t_exit <= 0.0) {
        return std::nullopt;
    }

    return hit;
}


namespace {

/// Ray interval through a bore with a hemispherical ("round-tipped drill")
/// closed end: the straight part from z_tip upward, unioned with the ball
/// tangent to it, the whole thing confined to the bore's own z range.
///
/// Within [bore_z_start, bore_z_end] the radius profile rises over the cap and
/// then sits flat at bore_radius -- concave -- so the solid of revolution is
/// convex and the ray interval is simply the hull of the two pieces.
///
/// The confinement is not decoration.  For a BLUNT tip
/// (bore_z_end - bore_z_start < 2*bore_radius, which set_bore_hole permits,
/// asserting only bore_radius <= depth) the ball's top reaches past
/// bore_z_end.  There the union is NOT convex: the profile steps DOWN from
/// bore_radius to the ball's radius at bore_z_end, and the hull of the two
/// intervals then spans a gap of non-bore space -- measured at up to 0.98 cm
/// for r=0.5, depth=0.6.  Clipping the ball to z <= bore_z_end removes exactly
/// that step (the clipped-off upper cap lies inside the straight part's z range
/// anyway), restoring both convexity and the hull's exactness.
///
/// Callers do clamp the bore to the solid they are cutting, which hides the
/// overhang whenever that solid ends at bore_z_end -- true for every in-tree
/// geometry with a non-negative back dead layer.  It is NOT true for a negative
/// one, where the active cylinder extends past the crystal's back face and the
/// gap fell inside it, dropping real active material.
std::optional<RayHit> rounded_bore_interval(const Eigen::Vector3d& origin,
                                            const Eigen::Vector3d& direction,
                                            double bore_radius,
                                            double bore_z_start,
                                            double bore_z_end)
{
    const double z_tip = bore_z_start + bore_radius;

    auto straight = intersect_cylinder(origin, direction, bore_radius,
                                       z_tip, bore_z_end);

    // Ball at the tip.  Rolled out by hand rather than via intersect_sphere()
    // so an interval lying entirely behind the origin still contributes its
    // endpoints to the hull.
    const double oz = origin.z() - z_tip;
    const double b  = origin.x() * direction.x() + origin.y() * direction.y()
                    + oz * direction.z();
    const double c  = origin.x() * origin.x() + origin.y() * origin.y()
                    + oz * oz - bore_radius * bore_radius;
    const double disc = b * b - c;

    std::optional<RayHit> ball;
    if (disc >= 0.0) {
        const double sqrt_disc = std::sqrt(disc);
        ball = RayHit{-b - sqrt_disc, -b + sqrt_disc};
    }

    // Blunt tip: confine the ball to the bore's z range (see above).  A no-op
    // when z_tip + bore_radius <= bore_z_end, i.e. for every ordinary bore.
    if (ball && (z_tip + bore_radius > bore_z_end)) {
        const double dz = direction.z();
        if (std::fabs(dz) > 0.0) {
            const double t_plane = (bore_z_end - origin.z()) / dz;
            if (dz > 0.0) ball->t_exit  = std::min(ball->t_exit,  t_plane);
            else          ball->t_enter = std::max(ball->t_enter, t_plane);
            if (ball->t_enter >= ball->t_exit) ball.reset();
        } else if (origin.z() > bore_z_end) {
            ball.reset();   // ray runs parallel to the faces, above the mouth
        }
    }

    if (!straight) return ball;
    if (!ball)     return straight;

    return RayHit{std::min(straight->t_enter, ball->t_enter),
                  std::max(straight->t_exit,  ball->t_exit)};
}

} // anonymous namespace


std::optional<RayHit> intersect_bore(
    const Eigen::Vector3d& origin,
    const Eigen::Vector3d& direction,
    double bore_radius,
    double bore_z_start,
    double bore_z_end,
    bool rounded_tip)
{
    return rounded_tip
        ? rounded_bore_interval(origin, direction, bore_radius,
                                bore_z_start, bore_z_end)
        : intersect_cylinder(origin, direction, bore_radius,
                             bore_z_start, bore_z_end);
}


int intersect_shaped_bored_cylinder(
    const Eigen::Vector3d& origin,
    const Eigen::Vector3d& direction,
    double outer_radius,
    double bore_radius,
    double z_min,
    double z_max,
    double bore_z_start,
    double bore_z_end,
    const FrontFillet& fillet,
    bool rounded_bore_tip,
    RayHit segments_out[2],
    bool forward_only)
{
    auto outer_hit = intersect_cylinder(origin, direction, outer_radius, z_min, z_max);
    if (!outer_hit || !outer_hit->valid()) {
        return 0; // Ray misses the outer crystal entirely
    }

    if (fillet.r_b > 0.0) {
        if (!correct_hit_for_front_fillet(origin, direction, fillet, *outer_hit,
                                          forward_only)
            || !outer_hit->valid()) {
            return 0;
        }
    }

    auto bore_hit = intersect_bore(origin, direction, bore_radius,
                                   bore_z_start, bore_z_end, rounded_bore_tip);

    return subtract_bore_interval(*outer_hit, bore_hit, segments_out);
}

} // namespace ceelo
