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

#define BOOST_TEST_MODULE FepOnlyTests
#include <boost/test/unit_test.hpp>

#include "efficiency/EfficiencyCalculator.h"
#include "test_fep_window.h"
#include "materials/Material.h"
#include "geometry/RayTrace.h"
#include "transport/ComptonScatter.h"

#include <cmath>
#include <chrono>
#include <cstdio>
#include <fstream>
#include <random>
#include <numeric>
#include <iomanip>
#include <sstream>
#include <unistd.h>

using namespace ceelo;

namespace {

/// Append a diagnostic line to fep_results.txt in the current working directory.
void log_result(const std::string& line) {
    std::ofstream f("fep_results.txt", std::ios::app);
    if (f.is_open()) f << line << "\n";
}

/// Helper: create a SimulationConfig targeting 0.5% FEP relative precision.
SimulationConfig precision_config(double energy_keV, double target = 0.005) {
    SimulationConfig config;
    config.energy_keV = energy_keV;
    config.termination.target_fep_rel_precision = target;
    config.termination.max_events = 50000000;
    config.termination.min_events = 5000;
    config.termination.max_wall_seconds = 120.0;
    config.num_threads = 0;  // auto-detect
    config.batch_size = 10000;
    return config;
}

} // anonymous namespace

// ============================================================
//  Feature 2: FEP-Only Mode
// ============================================================

BOOST_AUTO_TEST_SUITE(FepOnlyMode)

BOOST_AUTO_TEST_CASE(fep_matches_full_mode_bare_nai) {
    // FEP-only should give same FEP as full mode within stats.
    Material nai = make_NaI();

    EfficiencyCalculator calc_full;
    calc_full.set_fep_window_keV(kTestFepWindowKeV);
    calc_full.set_detector(&nai, CylinderDims{3.81, 7.62});
    calc_full.set_point_source(Eigen::Vector3d(0.0, 0.0, -10.0));
    calc_full.enable_fep_only_mode(false);
    auto res_full = calc_full.compute(precision_config(662.0));

    EfficiencyCalculator calc_fep;
    calc_fep.set_fep_window_keV(kTestFepWindowKeV);
    calc_fep.set_detector(&nai, CylinderDims{3.81, 7.62});
    calc_fep.set_point_source(Eigen::Vector3d(0.0, 0.0, -10.0));
    calc_fep.enable_fep_only_mode(true);
    auto res_fep = calc_fep.compute(precision_config(662.0));

    double sigma = std::sqrt(
        res_full.fep_uncertainty * res_full.fep_uncertainty +
        res_fep.fep_uncertainty * res_fep.fep_uncertainty);

    double diff = std::abs(res_full.full_energy_peak_efficiency -
                           res_fep.full_energy_peak_efficiency);

    double pct_diff = (res_full.full_energy_peak_efficiency > 0.0)
        ? 100.0 * (res_fep.full_energy_peak_efficiency - res_full.full_energy_peak_efficiency)
              / res_full.full_energy_peak_efficiency
        : 0.0;
    double n_sigma = (sigma > 0.0) ? diff / sigma : 0.0;

    std::ostringstream msg;
    msg << std::fixed << std::setprecision(6)
        << "bare NaI 662 keV: full=" << res_full.full_energy_peak_efficiency
        << " +/- " << res_full.fep_uncertainty
        << "  fep=" << res_fep.full_energy_peak_efficiency
        << " +/- " << res_fep.fep_uncertainty
        << std::setprecision(2)
        << "  diff=" << pct_diff << "%"
        << "  (" << n_sigma << " sigma)";
    BOOST_TEST_MESSAGE(msg.str());
    log_result(msg.str());

    // Allow 5-sigma difference
    BOOST_CHECK_LT(diff, 5.0 * sigma + 1e-6);
}

BOOST_AUTO_TEST_CASE(fep_matches_full_mode_with_attenuator) {
    // Now using 200 keV where Rayleigh scattering in the attenuator is significant.
    // Stochastic Rayleigh in FEP-only mode should handle this correctly.
    Material nai = make_NaI();
    Material al = make_Aluminum();

    EfficiencyCalculator calc_full;
    calc_full.set_fep_window_keV(kTestFepWindowKeV);
    calc_full.set_detector(&nai, CylinderDims{3.81, 7.62});
    calc_full.add_attenuator(&al, 0.1, 0.1, 0.0, 7.62);
    calc_full.set_point_source(Eigen::Vector3d(0.0, 0.0, -10.0));
    calc_full.enable_fep_only_mode(false);
    auto res_full = calc_full.compute(precision_config(200.0));

    EfficiencyCalculator calc_fep;
    calc_fep.set_fep_window_keV(kTestFepWindowKeV);
    calc_fep.set_detector(&nai, CylinderDims{3.81, 7.62});
    calc_fep.add_attenuator(&al, 0.1, 0.1, 0.0, 7.62);
    calc_fep.set_point_source(Eigen::Vector3d(0.0, 0.0, -10.0));
    calc_fep.enable_fep_only_mode(true);
    auto res_fep = calc_fep.compute(precision_config(200.0));

    double sigma = std::sqrt(
        res_full.fep_uncertainty * res_full.fep_uncertainty +
        res_fep.fep_uncertainty * res_fep.fep_uncertainty);

    double diff = std::abs(res_full.full_energy_peak_efficiency -
                           res_fep.full_energy_peak_efficiency);

    double pct_diff = (res_full.full_energy_peak_efficiency > 0.0)
        ? 100.0 * (res_fep.full_energy_peak_efficiency - res_full.full_energy_peak_efficiency)
              / res_full.full_energy_peak_efficiency
        : 0.0;
    double n_sigma = (sigma > 0.0) ? diff / sigma : 0.0;

    std::ostringstream msg;
    msg << std::fixed << std::setprecision(6)
        << "1mm Al attenuator 200 keV: full=" << res_full.full_energy_peak_efficiency
        << " +/- " << res_full.fep_uncertainty
        << "  fep=" << res_fep.full_energy_peak_efficiency
        << " +/- " << res_fep.fep_uncertainty
        << std::setprecision(2)
        << "  diff=" << pct_diff << "%"
        << "  (" << n_sigma << " sigma)";
    BOOST_TEST_MESSAGE(msg.str());
    log_result(msg.str());

    BOOST_CHECK_LT(diff, 5.0 * sigma + 1e-6);
}

BOOST_AUTO_TEST_CASE(fep_matches_full_mode_with_source_shield) {
    // FEP-only with Pb source shielding at 200 keV (see also
    // fep_matches_full_mode_scattering_in_the_source).
    Material nai = make_NaI();
    Material pb = make_Lead();

    EfficiencyCalculator calc_full;
    calc_full.set_fep_window_keV(kTestFepWindowKeV);
    calc_full.set_detector(&nai, CylinderDims{3.81, 7.62});
    calc_full.set_point_source(Eigen::Vector3d(0.0, 0.0, -10.0));
    calc_full.add_source_shield(&pb, 0.05);  // 0.5mm Pb shield
    calc_full.enable_fep_only_mode(false);
    auto res_full = calc_full.compute(precision_config(200.0));

    EfficiencyCalculator calc_fep;
    calc_fep.set_fep_window_keV(kTestFepWindowKeV);
    calc_fep.set_detector(&nai, CylinderDims{3.81, 7.62});
    calc_fep.set_point_source(Eigen::Vector3d(0.0, 0.0, -10.0));
    calc_fep.add_source_shield(&pb, 0.05);
    calc_fep.enable_fep_only_mode(true);
    auto res_fep = calc_fep.compute(precision_config(200.0));

    double sigma = std::sqrt(
        res_full.fep_uncertainty * res_full.fep_uncertainty +
        res_fep.fep_uncertainty * res_fep.fep_uncertainty);

    double diff = std::abs(res_full.full_energy_peak_efficiency -
                           res_fep.full_energy_peak_efficiency);

    double pct_diff = (res_full.full_energy_peak_efficiency > 0.0)
        ? 100.0 * (res_fep.full_energy_peak_efficiency - res_full.full_energy_peak_efficiency)
              / res_full.full_energy_peak_efficiency
        : 0.0;
    double n_sigma = (sigma > 0.0) ? diff / sigma : 0.0;

    std::ostringstream msg;
    msg << std::fixed << std::setprecision(6)
        << "0.5mm Pb source shield 200 keV: full=" << res_full.full_energy_peak_efficiency
        << " +/- " << res_full.fep_uncertainty
        << "  fep=" << res_fep.full_energy_peak_efficiency
        << " +/- " << res_fep.fep_uncertainty
        << std::setprecision(2)
        << "  diff=" << pct_diff << "%"
        << "  (" << n_sigma << " sigma)";
    BOOST_TEST_MESSAGE(msg.str());
    log_result(msg.str());

    BOOST_CHECK_LT(diff, 5.0 * sigma + 1e-6);
}

BOOST_AUTO_TEST_CASE(fep_only_is_faster) {
    Material nai = make_NaI();
    const uint64_t N = 100000;

    EfficiencyCalculator calc_full;
    calc_full.set_fep_window_keV(kTestFepWindowKeV);
    calc_full.set_detector(&nai, CylinderDims{3.81, 7.62});
    calc_full.set_point_source(Eigen::Vector3d(0.0, 0.0, -10.0));
    calc_full.enable_fep_only_mode(false);

    auto t0 = std::chrono::steady_clock::now();
    calc_full.compute(662.0, N, 1);
    auto t1 = std::chrono::steady_clock::now();
    double full_time = std::chrono::duration<double>(t1 - t0).count();

    EfficiencyCalculator calc_fep;
    calc_fep.set_fep_window_keV(kTestFepWindowKeV);
    calc_fep.set_detector(&nai, CylinderDims{3.81, 7.62});
    calc_fep.set_point_source(Eigen::Vector3d(0.0, 0.0, -10.0));
    calc_fep.enable_fep_only_mode(true);

    auto t2 = std::chrono::steady_clock::now();
    calc_fep.compute(662.0, N, 1);
    auto t3 = std::chrono::steady_clock::now();
    double fep_time = std::chrono::duration<double>(t3 - t2).count();

    BOOST_CHECK_LT(fep_time, full_time * 1.5);
}

BOOST_AUTO_TEST_CASE(fep_only_low_energy) {
    Material nai = make_NaI();

    EfficiencyCalculator calc_full;
    calc_full.set_fep_window_keV(kTestFepWindowKeV);
    calc_full.set_detector(&nai, CylinderDims{3.81, 7.62});
    calc_full.set_point_source(Eigen::Vector3d(0.0, 0.0, -10.0));
    calc_full.enable_fep_only_mode(false);
    auto res_full = calc_full.compute(precision_config(100.0));

    EfficiencyCalculator calc_fep;
    calc_fep.set_fep_window_keV(kTestFepWindowKeV);
    calc_fep.set_detector(&nai, CylinderDims{3.81, 7.62});
    calc_fep.set_point_source(Eigen::Vector3d(0.0, 0.0, -10.0));
    calc_fep.enable_fep_only_mode(true);
    auto res_fep = calc_fep.compute(precision_config(100.0));

    double sigma = std::sqrt(
        res_full.fep_uncertainty * res_full.fep_uncertainty +
        res_fep.fep_uncertainty * res_fep.fep_uncertainty);

    double diff = std::abs(res_full.full_energy_peak_efficiency -
                           res_fep.full_energy_peak_efficiency);

    double pct_diff = (res_full.full_energy_peak_efficiency > 0.0)
        ? 100.0 * (res_fep.full_energy_peak_efficiency - res_full.full_energy_peak_efficiency)
              / res_full.full_energy_peak_efficiency
        : 0.0;
    double n_sigma = (sigma > 0.0) ? diff / sigma : 0.0;

    std::ostringstream msg;
    msg << std::fixed << std::setprecision(6)
        << "bare NaI 100 keV: full=" << res_full.full_energy_peak_efficiency
        << " +/- " << res_full.fep_uncertainty
        << "  fep=" << res_fep.full_energy_peak_efficiency
        << " +/- " << res_fep.fep_uncertainty
        << std::setprecision(2)
        << "  diff=" << pct_diff << "%"
        << "  (" << n_sigma << " sigma)";
    BOOST_TEST_MESSAGE(msg.str());
    log_result(msg.str());

    BOOST_CHECK_LT(diff, 5.0 * sigma + 1e-6);
}

// Near-field unbiasedness (stage-3 generation geometry): FEP-only must match
// full mode with the source at a fraction of the detector radius, on-axis and
// near-grazing, where solid angle is large and side/can crossings dominate.
// This case guards the non-bore domain; fep_matches_full_mode_bore_hole below
// guards coaxial crystals.
BOOST_AUTO_TEST_CASE(fep_matches_full_mode_near_field) {
    Material nai = make_NaI();
    Material al = make_Aluminum();

    struct NearGeom { const char* label; Eigen::Vector3d src; };
    // a = 3.81 cm crystal radius: contact d = 0.15a on-axis; grazing
    // d = 0.5a at cos_theta = 0.2 (x = d*sin, z = -d*cos conventions).
    const NearGeom geoms[] = {
        {"contact d=0.57cm on-axis", Eigen::Vector3d(0.0, 0.0, -0.5715)},
        {"graze d=1.9cm ct=0.2",
         Eigen::Vector3d(1.9050 * 0.9798, 0.0, -1.9050 * 0.2)},
    };

    for (const NearGeom& g : geoms) {
        EfficiencyCalculator calc_full;
        calc_full.set_fep_window_keV(kTestFepWindowKeV);
        calc_full.set_detector(&nai, CylinderDims{3.81, 7.62});
        calc_full.add_attenuator(&al, 0.05, 0.05, 0.0, 7.62);
        calc_full.set_point_source(g.src);
        calc_full.enable_fep_only_mode(false);
        auto res_full = calc_full.compute(precision_config(122.0, 0.004));

        EfficiencyCalculator calc_fep;
        calc_fep.set_fep_window_keV(kTestFepWindowKeV);
        calc_fep.set_detector(&nai, CylinderDims{3.81, 7.62});
        calc_fep.add_attenuator(&al, 0.05, 0.05, 0.0, 7.62);
        calc_fep.set_point_source(g.src);
        calc_fep.enable_fep_only_mode(true);
        auto res_fep = calc_fep.compute(precision_config(122.0, 0.004));

        double sigma = std::sqrt(
            res_full.fep_uncertainty * res_full.fep_uncertainty +
            res_fep.fep_uncertainty * res_fep.fep_uncertainty);
        double diff = std::abs(res_full.full_energy_peak_efficiency -
                               res_fep.full_energy_peak_efficiency);
        double pct_diff = (res_full.full_energy_peak_efficiency > 0.0)
            ? 100.0 * (res_fep.full_energy_peak_efficiency - res_full.full_energy_peak_efficiency)
                  / res_full.full_energy_peak_efficiency
            : 0.0;
        double n_sigma = (sigma > 0.0) ? diff / sigma : 0.0;

        std::ostringstream msg;
        msg << std::fixed << std::setprecision(6)
            << "near-field NaI+can 122 keV " << g.label
            << ": full=" << res_full.full_energy_peak_efficiency
            << " +/- " << res_full.fep_uncertainty
            << "  fep=" << res_fep.full_energy_peak_efficiency
            << " +/- " << res_fep.fep_uncertainty
            << std::setprecision(2)
            << "  diff=" << pct_diff << "%"
            << "  (" << n_sigma << " sigma)";
        BOOST_TEST_MESSAGE(msg.str());
        log_result(msg.str());

        BOOST_CHECK_LT(diff, 5.0 * sigma + 1e-6);
    }
}

// Coaxial (bore-hole) crystals.  A photon that leaves the active volume into
// the bore crosses a void and re-enters the crystal on the far side with its
// full energy: leaving the scoring volume is not, in itself, the end of a
// full-energy history.  Ending it there cost 7-11% of the full-energy peak on
// these detectors.  Covers a flat and a round-tipped bore, a dead layer with a
// housing, a bulletized front edge, far and close in, and overlapping regions.
// At 0.15% per run a 1% bias is about five sigma.
BOOST_AUTO_TEST_CASE(fep_matches_full_mode_bore_hole) {
    Material ge = make_HPGe();
    Material al = make_Aluminum();

    struct Coax {
        const char* label;
        bool rounded_tip, dressed, bulletized;
        Eigen::Vector3d src;
        double energy_keV;
        double dead = 0.07;   // dead-layer thickness of the dressed variants
    };
    const Coax cases[] = {
        {"bare coax, flat bore, 5 cm, 662 keV",   false, false, false, {0.0, 0.0, -5.0}, 662.0},
        {"bare coax, flat bore, 5 cm, 1332 keV",  false, false, false, {0.0, 0.0, -5.0}, 1332.0},
        {"dressed coax, round bore, 25 cm, 1332", true,  true,  false, {0.0, 0.0, -25.0}, 1332.0},
        {"dressed bulletized coax, near, 1332",   true,  true,  true,  {2.0, 0.0, -2.0}, 1332.0},
        {"dressed bulletized coax, oblique, 662", true,  true,  true,  {4.0, 0.0, -3.0}, 662.0},
        // A NEGATIVE dead layer makes regions overlap -- the active volume
        // reaches into the housing -- which FEP-only hands to full transport
        // (it read 0.5% low with its own shortcuts there).
        {"coax, negative dead layer, 5 cm, 662",  false, true,  false, {0.0, 0.0, -5.0}, 662.0, -0.02},
    };

    for (const Coax& c : cases) {
        auto configure = [&](EfficiencyCalculator& calc, bool fep_only) {
            calc.set_fep_window_keV(kTestFepWindowKeV);
            calc.set_detector(&ge, CylinderDims{2.915, 6.89});
            if (c.bulletized) calc.set_bullet_radius(0.8);
            calc.set_bore_hole(0.495, 5.54, c.rounded_tip);
            if (c.dressed) {
                calc.set_dead_layer(c.dead, c.dead, 0.0);
                calc.add_attenuator(&al, 0.1, 0.1, 0.0, 6.89);
            }
            calc.set_point_source(c.src);
            calc.enable_fep_only_mode(fep_only);
        };

        EfficiencyCalculator calc_full, calc_fep;
        configure(calc_full, false);
        configure(calc_fep, true);
        const auto res_full = calc_full.compute(precision_config(c.energy_keV, 0.0015));
        const auto res_fep  = calc_fep.compute(precision_config(c.energy_keV, 0.0015));

        const double sigma = std::sqrt(
            res_full.fep_uncertainty * res_full.fep_uncertainty +
            res_fep.fep_uncertainty * res_fep.fep_uncertainty);
        const double diff = std::abs(res_full.full_energy_peak_efficiency -
                                     res_fep.full_energy_peak_efficiency);
        const double pct_diff = (res_full.full_energy_peak_efficiency > 0.0)
            ? 100.0 * (res_fep.full_energy_peak_efficiency - res_full.full_energy_peak_efficiency)
                  / res_full.full_energy_peak_efficiency
            : 0.0;
        const double n_sigma = (sigma > 0.0) ? diff / sigma : 0.0;

        std::ostringstream msg;
        msg << std::fixed << std::setprecision(6)
            << "bore-hole HPGe, " << c.label
            << ": full=" << res_full.full_energy_peak_efficiency
            << " +/- " << res_full.fep_uncertainty
            << "  fep=" << res_fep.full_energy_peak_efficiency
            << " +/- " << res_fep.fep_uncertainty
            << std::setprecision(2)
            << "  diff=" << pct_diff << "%"
            << "  (" << n_sigma << " sigma)";
        BOOST_TEST_MESSAGE(msg.str());
        log_result(msg.str());

        BOOST_CHECK_GT(res_fep.full_energy_peak_efficiency, 0.0);
        BOOST_CHECK_LT(diff, 5.0 * sigma + 1e-6);
    }
}

// Scattering on the way in, at low energy, through a dead layer and an endcap.
// FEP-only transport carries absorption out there as a weight and SAMPLES the
// scatters (fep_only_entry), and two things have to be right for it to match
// full transport:
//
//   * A photon that Rayleigh-scatters part-way through a layer is attenuated up
//     to the scatter point and then, re-traced along its new direction, over the
//     rest of the layer -- once.  Charging the whole layer before the scatter as
//     well costs 1.3-1.6% of the peak at 60 keV behind 0.7 mm of dead germanium,
//     where a tenth of the photons Rayleigh-scatter in a layer that absorbs half
//     of them.  The NARROW window isolates this.
//   * A Compton scatter out there is not automatically a loss: one that takes
//     less than the full-energy window still lands in the peak, and full
//     transport counts it.  Treating every such scatter as absorption costs
//     0.2-0.5% at 60-122 keV with the default 0.75 keV window and ~2% at 3 keV.
//     The WIDE window makes this the dominant effect.
BOOST_AUTO_TEST_CASE(fep_matches_full_mode_low_energy_behind_dead_layer) {
    Material ge = make_HPGe();
    Material al = make_Aluminum();

    for (const double window_keV : {0.05, 3.0}) {
        EfficiencyResult res[2];   // [0] full, [1] FEP-only
        for (int fep_only = 0; fep_only < 2; ++fep_only) {
            EfficiencyCalculator calc;
            calc.set_fep_window_keV(window_keV);
            calc.set_detector(&ge, CylinderDims{2.915, 6.89});
            calc.set_bore_hole(0.495, 5.54, /*rounded_tip=*/true);
            calc.set_dead_layer(0.07, 0.07, 0.0);
            calc.add_attenuator(&al, 0.1, 0.1, 0.0, 6.89);
            calc.set_point_source(Eigen::Vector3d(0.0, 0.0, -25.0));
            calc.enable_fep_only_mode(fep_only == 1);
            res[fep_only] = calc.compute(precision_config(59.5, 0.001));
        }

        const double sigma = std::hypot(res[0].fep_uncertainty, res[1].fep_uncertainty);
        const double diff = std::abs(res[0].full_energy_peak_efficiency -
                                     res[1].full_energy_peak_efficiency);
        const double pct_diff = 100.0 * (res[1].full_energy_peak_efficiency
                                         - res[0].full_energy_peak_efficiency)
                                / res[0].full_energy_peak_efficiency;

        std::ostringstream msg;
        msg << std::fixed << std::setprecision(7)
            << "housed HPGe 59.5 keV, " << std::setprecision(2) << window_keV
            << " keV window: full=" << std::setprecision(7)
            << res[0].full_energy_peak_efficiency << " +/- " << res[0].fep_uncertainty
            << "  fep=" << res[1].full_energy_peak_efficiency
            << " +/- " << res[1].fep_uncertainty
            << std::setprecision(2)
            << "  diff=" << pct_diff << "%"
            << "  (" << (sigma > 0.0 ? diff / sigma : 0.0) << " sigma)";
        BOOST_TEST_MESSAGE(msg.str());
        log_result(msg.str());

        BOOST_CHECK_LT(diff, 5.0 * sigma + 1e-9);
    }
}

// Scattering on the way out of the source.  A photon that Rayleigh-scatters, or
// Compton-scatters for less than the window, in a source shield or the source's
// own material still makes the peak, from a new direction and over a longer
// path out.  FEP-only follows those photons (SourceGeometry::
// fep_only_scattered_walk, emitting over the whole sphere so that photons
// turned toward the detector count); treating them as carrying straight on read
// 1.4% high at 59.5 keV behind 2 mm of iron and 2.5% behind 3 mm.  0.1% per run.
BOOST_AUTO_TEST_CASE(fep_matches_full_mode_scattering_in_the_source) {
    const Material nai = make_NaI();
    const Material fe = make_Iron();
    const Material water = make_Water();

    for (int which = 0; which < 2; ++which) {
        EfficiencyResult res[2];   // [0] full, [1] FEP-only
        for (int fep_only = 0; fep_only < 2; ++fep_only) {
            EfficiencyCalculator calc;
            calc.set_fep_window_keV(kTestFepWindowKeV);
            calc.set_detector(&nai, CylinderDims{3.81, 7.62});
            if (which == 0) {
                calc.set_point_source(Eigen::Vector3d(0.0, 0.0, -10.0));
                calc.add_source_shield(&fe, 0.2);
            } else {
                calc.set_cylindrical_source(Eigen::Vector3d(0.0, 0.0, -6.0), 4.0, 4.0);
                calc.set_source_material(&water);
            }
            calc.enable_fep_only_mode(fep_only == 1);
            res[fep_only] = calc.compute(precision_config(59.5, 0.001));
        }

        const double sigma = std::hypot(res[0].fep_uncertainty, res[1].fep_uncertainty);
        const double diff = std::abs(res[0].full_energy_peak_efficiency -
                                     res[1].full_energy_peak_efficiency);
        const double pct_diff = 100.0 * (res[1].full_energy_peak_efficiency
                                         - res[0].full_energy_peak_efficiency)
                                / res[0].full_energy_peak_efficiency;

        std::ostringstream msg;
        msg << (which == 0 ? "59.5 keV behind 2 mm Fe" : "59.5 keV, water cylinder")
            << std::fixed << std::setprecision(7)
            << ": full=" << res[0].full_energy_peak_efficiency << " +/- " << res[0].fep_uncertainty
            << "  fep=" << res[1].full_energy_peak_efficiency << " +/- " << res[1].fep_uncertainty
            << std::setprecision(2)
            << "  diff=" << pct_diff << "%"
            << "  (" << (sigma > 0.0 ? diff / sigma : 0.0) << " sigma)";
        BOOST_TEST_MESSAGE(msg.str());
        log_result(msg.str());

        BOOST_CHECK_LT(diff, 5.0 * sigma + 1e-9);
    }
}

// Validate FEP early termination optimization at 0.25% precision.
// Tests multiple energies to exercise each early-kill path:
//   100 keV — fluorescence escape path (NaI: I Ka ~28 keV)
//   662 keV — Compton scatter + electron escape path
//   2614 keV — pair production + annihilation gamma escape path
BOOST_AUTO_TEST_CASE(fep_early_kill_matches_full_mode_multi_energy) {
    Material nai = make_NaI();

    const double energies[] = {100.0, 662.0, 2614.0};
    const char* labels[] = {"100 keV (fluorescence)", "662 keV (Compton)", "2614 keV (pair prod)"};

    for (int ie = 0; ie < 3; ++ie) {
        double E = energies[ie];

        EfficiencyCalculator calc_full;
        calc_full.set_fep_window_keV(kTestFepWindowKeV);
        calc_full.set_detector(&nai, CylinderDims{3.81, 7.62});
        calc_full.set_point_source(Eigen::Vector3d(0.0, 0.0, -10.0));
        calc_full.enable_fep_only_mode(false);
        auto res_full = calc_full.compute(precision_config(E, 0.0025));

        EfficiencyCalculator calc_fep;
        calc_fep.set_fep_window_keV(kTestFepWindowKeV);
        calc_fep.set_detector(&nai, CylinderDims{3.81, 7.62});
        calc_fep.set_point_source(Eigen::Vector3d(0.0, 0.0, -10.0));
        calc_fep.enable_fep_only_mode(true);
        auto res_fep = calc_fep.compute(precision_config(E, 0.0025));

        double sigma = std::sqrt(
            res_full.fep_uncertainty * res_full.fep_uncertainty +
            res_fep.fep_uncertainty * res_fep.fep_uncertainty);

        double diff = std::abs(res_full.full_energy_peak_efficiency -
                               res_fep.full_energy_peak_efficiency);

        double pct_diff = (res_full.full_energy_peak_efficiency > 0.0)
            ? 100.0 * (res_fep.full_energy_peak_efficiency - res_full.full_energy_peak_efficiency)
                  / res_full.full_energy_peak_efficiency
            : 0.0;
        double n_sigma = (sigma > 0.0) ? diff / sigma : 0.0;

        std::ostringstream msg;
        msg << std::fixed << std::setprecision(6)
            << "FEP early-kill " << labels[ie]
            << ": full=" << res_full.full_energy_peak_efficiency
            << " +/- " << res_full.fep_uncertainty
            << "  fep=" << res_fep.full_energy_peak_efficiency
            << " +/- " << res_fep.fep_uncertainty
            << std::setprecision(2)
            << "  diff=" << pct_diff << "%"
            << "  (" << n_sigma << " sigma)";
        BOOST_TEST_MESSAGE(msg.str());
        log_result(msg.str());

        // Allow 5-sigma difference (should be well within for correct optimization)
        BOOST_CHECK_LT(diff, 5.0 * sigma + 1e-6);
    }
}

// Validate FEP early termination with CZT (thin detector where electron
// escape and fluorescence cascade escape are common).
BOOST_AUTO_TEST_CASE(fep_early_kill_czt) {
    Material czt = make_CZT();

    // 200 keV: Te/Cd fluorescence cascade escape is significant in thin CZT
    EfficiencyCalculator calc_full;
    calc_full.set_fep_window_keV(kTestFepWindowKeV);
    calc_full.set_detector(&czt, BoxDims{0.5, 0.5, 0.25});
    calc_full.set_point_source(Eigen::Vector3d(0.0, 0.0, -5.0));
    calc_full.enable_fep_only_mode(false);
    auto res_full = calc_full.compute(precision_config(200.0, 0.0025));

    EfficiencyCalculator calc_fep;
    calc_fep.set_fep_window_keV(kTestFepWindowKeV);
    calc_fep.set_detector(&czt, BoxDims{0.5, 0.5, 0.25});
    calc_fep.set_point_source(Eigen::Vector3d(0.0, 0.0, -5.0));
    calc_fep.enable_fep_only_mode(true);
    auto res_fep = calc_fep.compute(precision_config(200.0, 0.0025));

    double sigma = std::sqrt(
        res_full.fep_uncertainty * res_full.fep_uncertainty +
        res_fep.fep_uncertainty * res_fep.fep_uncertainty);
    double diff = std::abs(res_full.full_energy_peak_efficiency -
                           res_fep.full_energy_peak_efficiency);
    double pct_diff = (res_full.full_energy_peak_efficiency > 0.0)
        ? 100.0 * (res_fep.full_energy_peak_efficiency - res_full.full_energy_peak_efficiency)
              / res_full.full_energy_peak_efficiency
        : 0.0;
    double n_sigma = (sigma > 0.0) ? diff / sigma : 0.0;

    std::ostringstream msg;
    msg << std::fixed << std::setprecision(6)
        << "FEP early-kill CZT 200 keV: full=" << res_full.full_energy_peak_efficiency
        << " +/- " << res_full.fep_uncertainty
        << "  fep=" << res_fep.full_energy_peak_efficiency
        << " +/- " << res_fep.fep_uncertainty
        << std::setprecision(2)
        << "  diff=" << pct_diff << "%"
        << "  (" << n_sigma << " sigma)";
    BOOST_TEST_MESSAGE(msg.str());
    log_result(msg.str());

    BOOST_CHECK_LT(diff, 5.0 * sigma + 1e-6);
}

BOOST_AUTO_TEST_SUITE_END()

// ============================================================
//  compute_transmission_no_rayleigh
// ============================================================

BOOST_AUTO_TEST_SUITE(TransmissionNoRayleigh)

BOOST_AUTO_TEST_CASE(no_rayleigh_higher_than_total) {
    Material al = make_Aluminum();

    PathSegment seg;
    seg.t_start = 0.0;
    seg.t_end = 1.0;
    seg.material = &al;
    seg.is_scoring = false;

    std::vector<PathSegment> segments = {seg};

    double trans_total = compute_transmission(segments, 0.1);
    double trans_no_rs = compute_transmission_no_rayleigh(segments, 0.1);

    BOOST_CHECK_GE(trans_no_rs, trans_total - 1e-10);
}

BOOST_AUTO_TEST_SUITE_END()

// ============================================================
//  sample_rayleigh_cos_theta unit test
// ============================================================

BOOST_AUTO_TEST_SUITE(RayleighSampling)

BOOST_AUTO_TEST_CASE(rayleigh_mean_cos_theta_aluminum_200keV) {
    // At 200 keV for Al (Z=13), Rayleigh scatters predominantly forward.
    // Verify <cos(theta)> is positive and reasonable (form factor suppresses
    // large-angle scattering). Numerical integration of F²(x,Z)*(1+cos²θ)/2
    // gives <cos(theta)> ≈ 0.5-0.9 for typical detector materials at 200 keV.
    const int N = 100000;
    std::mt19937_64 rng(42);

    double sum_cos = 0.0;
    for (int i = 0; i < N; ++i) {
        double ct = sample_rayleigh_cos_theta(13, 200.0, rng);
        BOOST_CHECK_GE(ct, -1.0);
        BOOST_CHECK_LE(ct, 1.0);
        sum_cos += ct;
    }
    double mean_cos = sum_cos / N;

    // Rayleigh at 200 keV for Al should be forward-peaked:
    // <cos(theta)> should be positive and > 0.3
    BOOST_CHECK_GT(mean_cos, 0.3);
    BOOST_CHECK_LT(mean_cos, 1.0);
}

// Fe at 60 keV pinned to xraylib's EPDL form factors (2026-09-04): p(cos) ~ (1+cos^2) F(x,26)^2
// with x = sin(theta/2)/lambda gives <cos> = 0.801, P(theta > 20 deg) = 0.488,
// P(theta > 30 deg) = 0.330.  This is the angular law the deep-shield FEP loss hinges on, so
// a table-provenance or momentum-transfer-convention slip has to fail here, not in a truth bank.
BOOST_AUTO_TEST_CASE(rayleigh_fe_60keV_matches_xraylib) {
    const int N = 200000;
    std::mt19937_64 rng(20260904);
    const double c20 = std::cos(20.0 * M_PI / 180.0);
    const double c30 = std::cos(30.0 * M_PI / 180.0);
    double sum_cos = 0.0;
    int n20 = 0, n30 = 0;
    for (int i = 0; i < N; ++i) {
        const double ct = sample_rayleigh_cos_theta(26, 60.0, rng);
        sum_cos += ct;
        n20 += (ct < c20);
        n30 += (ct < c30);
    }
    const double mean_cos = sum_cos / N;
    const double p20 = static_cast<double>(n20) / N;
    const double p30 = static_cast<double>(n30) / N;
    BOOST_TEST_MESSAGE("Fe @60 keV Rayleigh: <cos>=" << mean_cos << " P(>20)=" << p20 << " P(>30)=" << p30);
    BOOST_CHECK_SMALL(mean_cos - 0.801, 0.006);
    BOOST_CHECK_SMALL(p20 - 0.488, 0.007);
    BOOST_CHECK_SMALL(p30 - 0.330, 0.007);
}

BOOST_AUTO_TEST_CASE(rayleigh_mean_cos_theta_lead_100keV) {
    // At 100 keV for Pb (Z=82), form factor still causes forward peaking.
    const int N = 100000;
    std::mt19937_64 rng(123);

    double sum_cos = 0.0;
    for (int i = 0; i < N; ++i) {
        double ct = sample_rayleigh_cos_theta(82, 100.0, rng);
        sum_cos += ct;
    }
    double mean_cos = sum_cos / N;

    // Pb at 100 keV: moderate forward peaking, <cos(theta)> > 0.1
    BOOST_CHECK_GT(mean_cos, 0.1);
    BOOST_CHECK_LT(mean_cos, 1.0);
}

BOOST_AUTO_TEST_SUITE_END()
