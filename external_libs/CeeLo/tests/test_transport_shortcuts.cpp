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

// The transport loops skip ray traces whose answer they already hold: an electron
// walk told the region it starts in, and a photon handed the trace of its own ray.
// Both are accelerators only.  These tests pin that down: the same random stream
// gives the same history with and without them.

#define BOOST_TEST_MODULE TransportShortcutsTest
#include <boost/test/unit_test.hpp>

#include "geometry/Cylinder.h"
#include "geometry/Geometry.h"
#include "materials/Material.h"
#include "physics/ElectronCsda.h"
#include "transport/PhotonTransport.h"

#include <cmath>
#include <random>
#include <vector>

using namespace ceelo;

namespace {

/// A bulletized, round-bored coaxial HPGe with a dead layer, a vacuum gap modelled
/// as a 1e-25 g/cm3 layer (as InterSpec does) and an aluminium endcap.
struct Detector {
    Material ge = make_HPGe();
    Material al = make_Aluminum();
    Material vacuum{"vacuum", 1.0e-25, {MaterialComponent{1, 1.0}}};
    Geometry g;

    explicit Detector(bool negative_dead_layer = false) {
        g.set_detector(&ge, CylinderDims{2.915, 6.89});
        g.set_bullet_radius(0.8);
        g.set_bore_hole(0.495, 5.54, /*rounded_tip=*/true);
        if (negative_dead_layer) g.set_dead_layer(-0.02, -0.02, 0.0);
        else                     g.set_dead_layer(0.07, 0.07, 0.0);
        g.add_attenuator(&vacuum, 0.4, 0.4, 0.0, 6.89);
        g.add_attenuator(&al, 0.1, 0.1, 0.0, 6.89);
    }
};

Eigen::Vector3d random_unit(std::mt19937_64& rng) {
    std::uniform_real_distribution<double> u(0.0, 1.0);
    const double c = 2.0 * u(rng) - 1.0;
    const double s = std::sqrt(std::max(0.0, 1.0 - c * c));
    const double phi = 6.283185307179586 * u(rng);
    return {s * std::cos(phi), s * std::sin(phi), c};
}

/// The region `p` is in, as a ray trace along `d` reports it; nullptr material
/// when it is in a gap, outside, or within the traces' tolerance of a boundary.
ElectronStartRegion region_at(const Geometry& g, const Eigen::Vector3d& p,
                              const Eigen::Vector3d& d) {
    std::vector<PathSegment> segs;
    g.trace_ray(p, d, segs);
    if (segs.empty() || segs.front().t_start > 0.0 || segs.front().t_end < 1e-6) return {};
    return {segs.front().material, segs.front().is_scoring};
}

void check_same_walk(const ElectronDepositResult& a, const ElectronDepositResult& b) {
    // Deliberate == on doubles: the claim is the SAME history, not a close one.
    BOOST_CHECK_EQUAL(a.deposited_scoring_keV, b.deposited_scoring_keV);
    BOOST_CHECK_EQUAL(a.escaped, b.escaped);
    BOOST_CHECK_EQUAL(a.exit_KE_keV, b.exit_KE_keV);
    BOOST_CHECK_EQUAL(a.annihilated_in_flight, b.annihilated_in_flight);
    BOOST_CHECK_EQUAL(a.escaped_delta_keV, b.escaped_delta_keV);
    BOOST_CHECK((a.stop_position - b.stop_position).norm() == 0.0);
    BOOST_REQUIRE_EQUAL(a.brems_photons.size(), b.brems_photons.size());
    for (size_t i = 0; i < a.brems_photons.size(); ++i) {
        BOOST_CHECK_EQUAL(a.brems_photons[i].energy_keV, b.brems_photons[i].energy_keV);
        BOOST_CHECK((a.brems_photons[i].position - b.brems_photons[i].position).norm() == 0.0);
    }
}

}  // namespace

BOOST_AUTO_TEST_SUITE(TransportShortcuts)

BOOST_AUTO_TEST_CASE(regions_overlap_only_with_a_negative_dead_layer) {
    BOOST_CHECK(Detector(false).g.regions_disjoint());
    BOOST_CHECK(!Detector(true).g.regions_disjoint());

    const Material nai = make_NaI();
    Geometry bare;
    bare.set_detector(&nai, CylinderDims{3.81, 7.62});
    BOOST_CHECK(bare.regions_disjoint());
}

BOOST_AUTO_TEST_CASE(electron_start_region_does_not_change_the_walk) {
    const Detector det;
    for (const ElectronTransport walk : {ElectronTransport::Fast, ElectronTransport::Detailed}) {
        TransportConfig config;
        config.electron_transport = walk;
        config.enable_impact_ionization = (walk == ElectronTransport::Detailed);

        std::mt19937_64 pick(20261123);
        std::uniform_real_distribution<double> u(0.0, 1.0);
        int walked = 0, in_scoring = 0, escaped = 0, near_surface = 0;
        for (int i = 0; i < 6000; ++i) {
            // Anywhere in the housing envelope -- and a third of the starts
            // within 1e-9 to 1e-6 cm of a front surface (active face, crystal
            // face, vacuum layer, endcap), inside the shortcuts' margin, where
            // only the traces' boundary tolerance decides the region.
            const double r = 3.5 * std::sqrt(u(pick));
            const double phi = 6.283185307179586 * u(pick);
            double z = -0.6 + 7.6 * u(pick);
            if (i % 3 == 0) {
                static const double kPlanes[] = {0.07, 0.0, -0.4, -0.5};
                const double offset = 1e-9 * std::pow(1e3, u(pick));
                z = kPlanes[(i / 3) % 4] + (u(pick) < 0.5 ? -offset : offset);
            }
            const Eigen::Vector3d p(r * std::cos(phi), r * std::sin(phi), z);
            const Eigen::Vector3d d = random_unit(pick);
            const double KE = std::exp(std::log(5.0) + u(pick) * std::log(3000.0 / 5.0));
            const bool positron = (i % 7 == 0);

            // As in the photon loop, the region comes from the trace of the
            // PHOTON's flight, not along the electron's direction.
            const ElectronStartRegion region = region_at(det.g, p, random_unit(pick));
            if (region.material == nullptr) continue;
            near_surface += (i % 3 == 0);

            const uint64_t seed = 77000 + static_cast<uint64_t>(i);
            std::mt19937_64 rng_a(seed), rng_b(seed);
            const ElectronDepositResult plain =
                walk_electron(p, d, KE, det.g, config, rng_a, positron);
            const ElectronDepositResult hinted =
                walk_electron(p, d, KE, det.g, config, rng_b, positron, region);

            check_same_walk(plain, hinted);
            BOOST_CHECK(rng_a == rng_b);   // and it drew exactly the same numbers
            ++walked;
            in_scoring += region.is_scoring;
            escaped += plain.escaped;
        }
        // The sample has to exercise both the contained and the boundary cases.
        BOOST_CHECK_GT(walked, 2000);
        BOOST_CHECK_GT(in_scoring, 500);
        BOOST_CHECK_GT(escaped, 20);
        BOOST_CHECK_GT(near_surface, 600);
    }
    // The bound each walk carries from flight to flight (instead of
    // re-evaluating Geometry::safety_distance) is checked against a fresh
    // evaluation by assertions in the walks themselves, in builds with them on.
}

BOOST_AUTO_TEST_CASE(a_wrong_region_is_never_trusted_near_a_boundary) {
    // Within the shortcut margin of a surface the walk must locate itself by ray
    // trace, whatever the caller said: here the caller's region is deliberately
    // wrong -- the dead layer across the active-volume face, and aluminium, a
    // material the walk would step in differently.
    const Detector det;
    TransportConfig config;
    const ElectronStartRegion lies[] = {{&det.ge, /*is_scoring=*/false},
                                        {&det.al, /*is_scoring=*/false}};
    for (const ElectronTransport walk : {ElectronTransport::Fast, ElectronTransport::Detailed}) {
        config.electron_transport = walk;
        for (const ElectronStartRegion& lie : lies) {
            const Eigen::Vector3d p(0.3, 0.2, 0.07 + 2.0e-8);   // just inside the active volume
            const Eigen::Vector3d d(0.0, 0.0, 1.0);
            std::mt19937_64 rng_a(5), rng_b(5);
            const auto plain = walk_electron(p, d, 60.0, det.g, config, rng_a, false);
            const auto lied  = walk_electron(p, d, 60.0, det.g, config, rng_b, false, lie);
            check_same_walk(plain, lied);
            BOOST_CHECK(rng_a == rng_b);
            BOOST_CHECK_GT(plain.deposited_scoring_keV, 59.0);
        }
    }
}

BOOST_AUTO_TEST_CASE(photon_started_on_its_callers_trace_has_the_same_history) {
    const Detector det;
    std::mt19937_64 pick(424242);
    std::uniform_real_distribution<double> u(0.0, 1.0);
    std::vector<PathSegment> segs;
    int transported = 0, deposited = 0;
    for (const bool forced : {false, true}) {
        TransportConfig config;
        config.force_first_interaction = forced;
        for (int i = 0; i < 4000; ++i) {
            const Eigen::Vector3d src(8.0 * (u(pick) - 0.5), 8.0 * (u(pick) - 0.5), -12.0);
            const Eigen::Vector3d aim(3.0 * (2.0 * u(pick) - 1.0), 3.0 * (2.0 * u(pick) - 1.0),
                                      7.0 * u(pick));
            const Eigen::Vector3d d = (aim - src).normalized();
            const double E = (i % 3 == 0) ? 122.06 : ((i % 3 == 1) ? 661.657 : 2614.5);

            det.g.trace_ray(src, d, segs);
            if (segs.empty()) continue;
            const double t_entry = std::max(segs.front().t_start, 0.0);
            const Eigen::Vector3d entry = src + d * t_entry;

            const uint64_t seed = 99000 + static_cast<uint64_t>(i);
            std::mt19937_64 rng_a(seed), rng_b(seed);
            const TransportResult fresh = transport_photon(entry, d, E, det.g, config, rng_a);
            const TransportResult reuse = transport_photon(entry, d, E, det.g, config, rng_b,
                                                           TracedRay{&segs, t_entry});

            // Same decisions, so the same draws; positions differ only in rounding.
            BOOST_CHECK(rng_a == rng_b);
            BOOST_CHECK_CLOSE_FRACTION(fresh.weight, reuse.weight, 1e-12);
            BOOST_CHECK_SMALL(fresh.energy_deposited_scoring - reuse.energy_deposited_scoring,
                              1e-9 * E);
            BOOST_CHECK_SMALL(fresh.energy_deposited_total - reuse.energy_deposited_total,
                              1e-9 * E);
            BOOST_CHECK_EQUAL(fresh.escaped, reuse.escaped);
            BOOST_CHECK_EQUAL(fresh.num_compton_scatters, reuse.num_compton_scatters);
            ++transported;
            deposited += fresh.energy_deposited_scoring > 0.0;
        }
    }
    BOOST_CHECK_GT(transported, 4000);
    BOOST_CHECK_GT(deposited, 1000);
}

BOOST_AUTO_TEST_CASE(overlapping_regions_still_transport) {
    // A negative dead layer switches every shortcut off (each step re-traces, as
    // it always did): the transport must still run and conserve energy.
    const Detector det(/*negative_dead_layer=*/true);
    TransportConfig config;
    std::mt19937_64 rng(31);
    std::uniform_real_distribution<double> u(0.0, 1.0);
    double deposited = 0.0;
    for (int i = 0; i < 3000; ++i) {
        const Eigen::Vector3d src(0.0, 0.0, -10.0);
        const Eigen::Vector3d d =
            (Eigen::Vector3d(2.5 * (2.0 * u(rng) - 1.0), 2.5 * (2.0 * u(rng) - 1.0), 3.0) - src)
                .normalized();
        const TransportResult r = transport_photon(src, d, 661.657, det.g, config, rng);
        BOOST_CHECK_LE(r.energy_deposited_scoring, 661.657 + 1e-6);
        BOOST_CHECK_GE(r.energy_deposited_scoring, 0.0);
        deposited += r.energy_deposited_scoring;
    }
    BOOST_CHECK_GT(deposited, 0.0);
}

BOOST_AUTO_TEST_SUITE_END()
