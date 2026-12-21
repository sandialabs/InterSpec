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

// Angular-correlation sampling helpers for the correlated-cascade MC.
//
// W(theta) = 1 + a2*P2(cos theta) + a4*P4(cos theta) is the gamma-gamma
// directional correlation; the coefficients a2/a4 are supplied per coincidence
// link (CascadeTypes.h, populated by the enriched SandiaDecay data). These
// helpers sample a partner direction relative to a reference direction. The pdf
// integrates to 1 over the sphere (P2,P4 average to zero), so sampling from it
// introduces no estimator weight.
//
// The FullRealization walk samples each gamma relative to the PREVIOUS gamma of
// the same walk (a Markov chain).  That reproduces every adjacent pair's W(theta)
// exactly, but a three-gamma cascade 1-2-3 also picks up an induced 1-3
// correlation with coefficients a_k(12) a_k(23) / (2k+1) (the k-th Legendre moment
// composes under rotation), where the physical 1-3 correlation is
// A_k(1) U_k(2) A_k(3), with U_k the deorientation by the unobserved 2.  The data
// carry adjacent pairs only, so neither is available exactly; the induced term
// is second order in the a_k (e.g. Ba-133 276.4-79.6-81.0 keV: 0.0013) and is
// accepted.  A transition that does not emit its gamma (internal conversion,
// E0) breaks the chain: the next gamma is drawn isotropically.

#include <algorithm>
#include <cmath>
#include <random>

#include <Eigen/Core>
#include <Eigen/Geometry>

#include "cascade/AngularCorrelation.h"

namespace ceelo {

constexpr double kAngularTwoPi = 6.283185307179586;

inline double legendre_p2(double c) { return 0.5 * (3.0 * c * c - 1.0); }
inline double legendre_p4(double c) {
    const double c2 = c * c;
    return 0.125 * (35.0 * c2 * c2 - 30.0 * c2 + 3.0);
}

/// Sample cos(theta) in [-1,1] from f(c) = (1 + a2*P2(c) + a4*P4(c)) / 2 by
/// rejection against a constant envelope: the exact maximum of W (a quadratic in
/// c^2, see angular_correlation_max).  A scanned maximum could fall short of an
/// interior peak (a4 < 0) and clip the density there.  Returns a uniform draw for
/// negligible coefficients.
inline double sample_cos_theta_W(double a2, double a4,
                                 std::uniform_real_distribution<double>& u,
                                 std::mt19937_64& rng) {
    if (std::abs(a2) < 1e-12 && std::abs(a4) < 1e-12)
        return 2.0 * u(rng) - 1.0;
    auto W = [a2, a4](double c) {
        return std::max(0.0, 1.0 + a2 * legendre_p2(c) + a4 * legendre_p4(c));
    };
    // The 1e-12 relative pad only absorbs rounding between the two evaluations of W.
    const double m = angular_correlation_max(a2, a4) * (1.0 + 1.0e-12);
    for (int tries = 0; tries < 1000; ++tries) {
        const double c = 2.0 * u(rng) - 1.0;
        if (u(rng) * m <= W(c))
            return c;
    }
    return 2.0 * u(rng) - 1.0;
}

/// Unit direction at polar angle theta (cos_theta given) about `ref`, uniform
/// azimuth phi.
inline Eigen::Vector3d direction_at_angle(const Eigen::Vector3d& ref,
                                          double cos_theta, double phi) {
    const double st = std::sqrt(std::max(0.0, 1.0 - cos_theta * cos_theta));
    // Pick a seed axis not parallel to ref to build an orthonormal basis.
    Eigen::Vector3d a = (std::abs(ref.x()) <= std::abs(ref.y()) &&
                         std::abs(ref.x()) <= std::abs(ref.z()))
                            ? Eigen::Vector3d::UnitX()
                            : (std::abs(ref.y()) <= std::abs(ref.z())
                                   ? Eigen::Vector3d::UnitY()
                                   : Eigen::Vector3d::UnitZ());
    Eigen::Vector3d e1 = a - a.dot(ref) * ref;
    if (e1.norm() < 1e-12) {
        a = Eigen::Vector3d::UnitZ();
        e1 = a - a.dot(ref) * ref;
    }
    e1.normalize();
    const Eigen::Vector3d e2 = ref.cross(e1);
    return cos_theta * ref + st * (std::cos(phi) * e1 + std::sin(phi) * e2);
}

} // namespace ceelo
