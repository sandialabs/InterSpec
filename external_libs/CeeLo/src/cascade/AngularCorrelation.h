#pragma once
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

// Gamma-gamma angular correlation over a finite detector.
//
// Two coincident photons with directional correlation
//     W(theta) = 1 + a2 P2(cos theta) + a4 P4(cos theta)
// are both recorded with probability proportional to
//     g = < W(u.v) > = 1 + a2 <P2(u.v)> + a4 <P4(u.v)>,
// the average taken over each photon's direction u (v) weighted by the probability the detector
// records it (full-energy, or any deposit) from that direction.  The two directions are
// independent given the source point, so <(u.v)^n> = sum_{abcd..} <u_a u_b ..> <v_a v_b ..>: the
// pair factor needs only the second and fourth moments of each photon's acceptance-weighted
// direction distribution - DirectionMoments below.
//
// For a source on the axis of an axially symmetric detector this is the classic
//     g = 1 + a2 Q2(E1) Q2(E2) + a4 Q4(E1) Q4(E2),   Q_k = <P_k(cos beta)>
// with beta the angle to the axis (Rose 1953); the moments form is the same thing without needing
// an axis, so it is also exact off-axis, beside the detector, or through any aperture.  A distant
// detector has Q_k -> 1 and g -> W(0) = 1 + a2 + a4 (the collinear limit), which is also what is
// used when no geometry is known.

#include <array>
#include <cmath>
#include <algorithm>

namespace ceelo {

/// Second and fourth moments of the unit direction (x, y, z) of the photons a detector records
/// from one source point, weighted by the probability it records them: m2 holds <x^i y^j z^k> for
/// the six exponent triples with i+j+k = 2, m4 the fifteen with i+j+k = 4, in the orders of
/// kDirMomentExp2 / kDirMomentExp4.  Any frame - only dot products between two photons' directions
/// enter - but both photons of a pair must use the same one.
struct DirectionMoments {
    std::array<double, 6> m2{};
    std::array<double, 15> m4{};

    /// Every photon along +z (Q_k = 1): the collinear limit, W(theta) -> W(0).
    static DirectionMoments collinear() { return axisymmetric(1.0, 1.0); }

    /// A distribution axially symmetric about +z with Legendre moments q2 = <P2(cos beta)> and
    /// q4 = <P4(cos beta)>, beta the angle to +z.
    static DirectionMoments axisymmetric(double q2, double q4);

    /// Uniform acceptance over the cone about +z of half-angle acos(cos_half_angle); a cone of
    /// fractional solid angle f has cos_half_angle = 1 - 2 f.
    static DirectionMoments cone(double cos_half_angle);

    /// Uniform acceptance over the cone that a disk of radius `radius` subtends from a point on its
    /// axis at `distance` (any common length unit) - the flat-disk efficiency model.
    static DirectionMoments flat_disk(double radius, double distance);

    /// The Legendre moments <P2>, <P4> of the angle to +z (exact for axisymmetric distributions).
    double q2_about_z() const { return 0.5 * (3.0 * m2[2] - 1.0); }
    double q4_about_z() const { return 0.125 * (35.0 * m4[2] - 30.0 * m2[2] + 3.0); }
};

/// Exponent triples (i, j, k) of the DirectionMoments entries, and the multinomial coefficient
/// n!/(i! j! k!) each carries in the full tensor contraction.
struct DirMomentExp { int i, j, k, mult; };
inline constexpr DirMomentExp kDirMomentExp2[6] = {
    {2, 0, 0, 1}, {0, 2, 0, 1}, {0, 0, 2, 1}, {1, 1, 0, 2}, {1, 0, 1, 2}, {0, 1, 1, 2}};
inline constexpr DirMomentExp kDirMomentExp4[15] = {
    {4, 0, 0, 1}, {0, 4, 0, 1}, {0, 0, 4, 1},
    {3, 1, 0, 4}, {3, 0, 1, 4}, {1, 3, 0, 4}, {0, 3, 1, 4}, {1, 0, 3, 4}, {0, 1, 3, 4},
    {2, 2, 0, 6}, {2, 0, 2, 6}, {0, 2, 2, 6},
    {2, 1, 1, 12}, {1, 2, 1, 12}, {1, 1, 2, 12}};

/// Accumulates DirectionMoments from weighted unit directions (e.g. a detector's aperture rays
/// with their per-ray detection probabilities).
class DirectionMomentAccumulator {
public:
    /// Adds a direction (normalized here) with weight w >= 0.
    void add(double w, double x, double y, double z) {
        const double n2 = x * x + y * y + z * z;
        if (!(w > 0.0) || !(n2 > 0.0)) return;
        const double inv = 1.0 / std::sqrt(n2);
        x *= inv; y *= inv; z *= inv;
        const double p[3][5] = {{1.0, x, x * x, x * x * x, x * x * x * x},
                                {1.0, y, y * y, y * y * y, y * y * y * y},
                                {1.0, z, z * z, z * z * z, z * z * z * z}};
        for (int n = 0; n < 6; ++n) {
            const DirMomentExp& e = kDirMomentExp2[n];
            s2_[n] += w * p[0][e.i] * p[1][e.j] * p[2][e.k];
        }
        for (int n = 0; n < 15; ++n) {
            const DirMomentExp& e = kDirMomentExp4[n];
            s4_[n] += w * p[0][e.i] * p[1][e.j] * p[2][e.k];
        }
        w_ += w;
    }

    double weight() const { return w_; }

    /// The normalized moments; `ok` is false (and collinear() returned) when nothing was added.
    DirectionMoments result(bool* ok = nullptr) const {
        if (ok) *ok = (w_ > 0.0);
        if (!(w_ > 0.0)) return DirectionMoments::collinear();
        DirectionMoments m;
        for (int n = 0; n < 6; ++n) m.m2[n] = s2_[n] / w_;
        for (int n = 0; n < 15; ++n) m.m4[n] = s4_[n] / w_;
        return m;
    }

private:
    std::array<double, 6> s2_{};
    std::array<double, 15> s4_{};
    double w_ = 0.0;
};

inline DirectionMoments DirectionMoments::axisymmetric(double q2, double q4) {
    // <c^2> and <c^4> from P2 = (3c^2 - 1)/2, P4 = (35c^4 - 30c^2 + 3)/8; the azimuth is uniform, so
    // <cos^2 phi> = 1/2, <cos^4 phi> = 3/8, <cos^2 sin^2> = 1/8 and every odd power averages out.
    const double c2 = (2.0 * q2 + 1.0) / 3.0;
    const double c4 = (8.0 * q4 + 20.0 * q2 + 7.0) / 35.0;
    const double s2 = 1.0 - c2;
    const double s4 = 1.0 - 2.0 * c2 + c4;
    DirectionMoments m;
    m.m2 = {0.5 * s2, 0.5 * s2, c2, 0.0, 0.0, 0.0};
    m.m4 = {0.375 * s4, 0.375 * s4, c4,
            0.0, 0.0, 0.0, 0.0, 0.0, 0.0,
            0.125 * s4, 0.5 * (c2 - c4), 0.5 * (c2 - c4),
            0.0, 0.0, 0.0};
    return m;
}

inline DirectionMoments DirectionMoments::cone(double c0) {
    if (!(c0 < 1.0)) return collinear();   // also NaN
    c0 = std::max(-1.0, c0);
    // Uniform over a cone of half-angle beta0: Q_k = (P_{k-1}(c0) - P_{k+1}(c0)) / ((2k+1)(1-c0)),
    // c0 = cos(beta0), which reduces to the forms below (no 1 - c0 division to lose precision).
    const double q2 = 0.5 * c0 * (1.0 + c0);
    const double q4 = 0.125 * c0 * (1.0 + c0) * (7.0 * c0 * c0 - 3.0);
    return axisymmetric(q2, q4);
}

inline DirectionMoments DirectionMoments::flat_disk(const double radius, const double distance) {
    if (!(radius > 0.0)) return collinear();
    const double d = std::max(0.0, distance);   // at contact: the hemisphere
    return cone(d / std::sqrt(d * d + radius * radius));
}

/// {<P2(u.v)>, <P4(u.v)>} for independent directions u ~ a, v ~ b.
inline std::array<double, 2> legendre_overlap(const DirectionMoments& a, const DirectionMoments& b) {
    double s2 = 0.0, s4 = 0.0;
    for (int n = 0; n < 6; ++n) s2 += kDirMomentExp2[n].mult * a.m2[n] * b.m2[n];
    for (int n = 0; n < 15; ++n) s4 += kDirMomentExp4[n].mult * a.m4[n] * b.m4[n];
    return {0.5 * (3.0 * s2 - 1.0), 0.125 * (35.0 * s4 - 30.0 * s2 + 3.0)};
}

/// The pair's correlation factor g = 1 + a2 <P2(u.v)> + a4 <P4(u.v)>.  W(theta) is a probability
/// density, so g is never negative for physical (a2, a4); the floor at 0 only guards
/// sign-averaged or otherwise inconsistent coefficients.
inline double angular_correlation_factor(double a2, double a4, const DirectionMoments& a,
                                         const DirectionMoments& b) {
    const std::array<double, 2> p = legendre_overlap(a, b);
    return std::max(0.0, 1.0 + a2 * p[0] + a4 * p[1]);
}

/// The collinear limit W(0) = 1 + a2 + a4 (floored at 0, as above) - the pair factor when the
/// detector geometry is unknown, exact only for a distant detector.
inline double angular_correlation_factor_w0(double a2, double a4) {
    return std::max(0.0, 1.0 + a2 + a4);
}

/// max over c in [-1, 1] of W(c) = 1 + a2 P2(c) + a4 P4(c), floored at 0 - the exact envelope for
/// rejection-sampling cos(theta).  W is a quadratic in x = c^2 on [0, 1], so its maximum is at an
/// end point or at the vertex.
inline double angular_correlation_max(double a2, double a4) {
    const double A = 1.0 - 0.5 * a2 + 0.375 * a4;
    const double B = 1.5 * a2 - 3.75 * a4;
    const double C = 4.375 * a4;
    auto Wx = [&](double x) { return A + x * (B + C * x); };
    double m = std::max(Wx(0.0), Wx(1.0));
    if (C < 0.0) {
        const double xv = -B / (2.0 * C);
        if (xv > 0.0 && xv < 1.0) m = std::max(m, Wx(xv));
    }
    return std::max(0.0, m);
}

}  // namespace ceelo
